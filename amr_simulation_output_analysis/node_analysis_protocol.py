"""Runner-facing selected-CSV protocol for the existing analysis workflows."""

from __future__ import annotations

from concurrent.futures import CancelledError, Future, ThreadPoolExecutor, as_completed, wait
from contextlib import ExitStack, contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field
import hashlib
from importlib import metadata
import json
import os
from pathlib import Path
import platform
import re
import stat
import sys
import tempfile
from threading import Event

from .cache_provenance import SourceChangedError, assert_source_unchanged, source_fingerprint
from .report_inputs import ReportInputError


CSV_NAME = re.compile(r"simulation_summary_([0-9]{6,}(?:_repeat_[1-9][0-9]*)?)\.csv")
NATIVE_SCHEMA = "amr.v3-run-manifest.v1"
STATUS_SCHEMA = "amr.v3-analysis-status.v2"
CORE_PACKAGES = ("matplotlib", "numpy", "pandas", "polars", "pyarrow")


@dataclass(frozen=True)
class VerifiedPlotSource:
    """Keep the CSV and the scientific inputs bound to one verified manifest."""

    fingerprint: dict
    run_id: int
    resolved_identity_sha256: str | None
    regional_fingerprint: dict | None = field(default=None, repr=False)
    row_lengths: tuple[int, ...] | None = field(default=None, repr=False, compare=False)


# Only the plot callback may reuse the verified CSV and model identities.
verified_plot_source: ContextVar[VerifiedPlotSource | None] = ContextVar("verified_plot_source", default=None)


# Summary callbacks need the verified numeric run ID even without plots.
# Keep the wider plot projection and digest scope confined to the plot callback.
verified_summary_run_id: ContextVar[int | None] = ContextVar("verified_summary_run_id", default=None)


class NodeProtocolError(ValueError):
    """A required, job-owned analysis input or output failed verification."""


def _regular_file(path: Path) -> None:
    if path.resolve() != path or not stat.S_ISREG(path.lstat().st_mode):
        raise NodeProtocolError(f"Expected a regular nonsymlink file at {path.name}")


def _file_blocks(stream, stop: Event | None = None):
    """Hash only the initial extent, even if a writer keeps appending."""
    size = remaining = os.fstat(stream.fileno()).st_size
    block_size = 256 * 1024 if stop is not None else 1024**2
    while stop is None or not stop.is_set():
        if not remaining:
            if os.fstat(stream.fileno()).st_size != size:
                raise SourceChangedError(f"Source size changed while hashing: {stream.name}")
            return
        # Neither reader may step over an intermediate verification boundary,
        # even if its read size changes independently of the recheck range.
        count = min(block_size, remaining, _RANGE - (size - remaining) % _RANGE)
        block = stream.read(count)
        if len(block) != count:
            raise SourceChangedError(f"Short read while hashing: {stream.name}")
        remaining -= count
        yield block
    raise CancelledError


# Capture the running SHA-256 at the start of each range on the first
# verified pass. A later check reads every byte again. Independent readers
# reproduce the next prefix digest, ending at the manifest's whole-file SHA.
_RANGE = 8 * 1024**2
_first_pass = ContextVar("report_csv_checks", default=None)


@contextmanager
def csv_rechecks(enabled=True):
    """Share checks only within one reporting command, never between jobs."""
    token = _first_pass.set({} if enabled else None)
    try:
        yield
    finally:
        _first_pass.reset(token)


def _digest_cpus(minimum):
    """Leave the live validator its admitted slots and memory on each pass."""
    from . import wide_csv
    from .regional_overlap import active_reservation

    reserved_cpus, reserved_bytes = active_reservation()
    cpus = wide_csv.available_cpus() - reserved_cpus
    if cpus < minimum or (wide_csv.available_memory() or 0) - reserved_bytes < 512 * 1024**2:
        return 0
    return cpus


def _readers(size):
    # Limit parallel rereads to large CSVs with at least 16 ranges. The
    # upper bound keeps at most 8192 prefix states per file. Twelve readers
    # hold up to 96 MiB of range data within the 512 MiB admission floor.
    if not hasattr(os, "pread") or not 128 * 1024**2 <= size <= 64 * 1024**3:
        return 0
    return min(12, _digest_cpus(8))


@dataclass
class _CsvCheck:
    fingerprint: dict
    digest: str
    prefixes: list = field(default_factory=list, repr=False)
    lengths: tuple[int, ...] | None = None

    def verify(self, path, workers):
        """Return False only if no reread started. Read failures must propagate."""
        _regular_file(path)
        assert_source_unchanged(path, self.fingerprint)
        size = self.fingerprint["st_size"]
        ready, stop = Event(), Event()
        reading = False

        def check(first):
            ready.wait()
            if not reading:
                return
            for index in range(first, len(self.prefixes), workers):
                if stop.is_set():
                    return
                offset = index * _RANGE
                length = min(_RANGE, size - offset)
                data = os.pread(stream.fileno(), length, offset)
                if len(data) != length:
                    raise SourceChangedError(f"Short read while rechecking: {path.name}")
                digest = self.prefixes[index].copy()
                digest.update(data)
                del data
                expected = (self.prefixes[index + 1].hexdigest()
                            if index + 1 < len(self.prefixes) else self.digest)
                if digest.hexdigest() != expected:
                    raise SourceChangedError(f"Source changed while rechecking: {path.name}")

        try:
            pool = ThreadPoolExecutor(max_workers=workers)
        except (RuntimeError, MemoryError, OSError):
            return False
        with path.open("rb") as stream, pool:
            if os.fstat(stream.fileno()).st_size != size or len(self.prefixes) != (size + _RANGE - 1) // _RANGE:
                raise SourceChangedError(f"Source size changed while rechecking: {path.name}")
            try:
                tasks = [pool.submit(check, i) for i in range(workers)]
                reading = True
            except (RuntimeError, MemoryError, OSError):
                return False
            finally:
                ready.set()
            try:
                for task in as_completed(tasks):
                    task.result()
            finally:
                stop.set()
            if os.fstat(stream.fileno()).st_size != size:
                raise SourceChangedError(f"Source size changed while rechecking: {path.name}")
        assert_source_unchanged(path, self.fingerprint)
        return True


def _record(info, descriptor):
    if _first_pass.get() is not None and _readers(info["st_size"]):
        return _CsvCheck(info.copy(), descriptor.get("sha256"))


def _recheck(path):
    saved = (_first_pass.get() or {}).get(path)
    if saved is not None:
        workers = _readers(saved.fingerprint["st_size"])
        if workers:
            try:
                if saved.verify(path, workers):
                    return saved
            except MemoryError as error:
                raise MemoryError(
                    f"Not enough memory to recheck {path.name}. Free memory and retry the analysis."
                ) from error


def _remember(path, record, digest):
    if record is not None and record.digest == digest:
        _first_pass.get()[path] = record
    return digest


def _digest(path: Path, *, stop: Event | None = None, record=None) -> str:
    _regular_file(path)
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        offset = 0
        for block in _file_blocks(stream, stop):
            if record is not None and offset % _RANGE == 0:
                record.prefixes.append(digest.copy())
            digest.update(block)
            offset += len(block)
        return digest.hexdigest()


def _digest_and_lengths(stream, record=None):
    """Collect LF record boundaries only from bytes fed to SHA-256."""
    digest = hashlib.sha256()
    lengths = []
    offset = previous = 0
    for block in _file_blocks(stream):
        if record is not None and offset % _RANGE == 0:
            record.prefixes.append(digest.copy())
        digest.update(block)
        if lengths is not None:
            position = 0
            while (end := block.find(b"\n", position)) >= 0:
                position = end + 1
                stop = offset + position
                if len(lengths) >= 131072 or not 512 <= stop - previous <= 8 * 1024**2:
                    lengths = None
                    break
                lengths.append(stop - previous)
                previous = stop
        offset += len(block)
    return digest.hexdigest(), tuple(lengths) if lengths and previous == offset else None


# A runner that owns authenticated descriptors may supply a job-local
# verifier. Standalone calls and files outside that view hash their own bytes.
_csv_verifier = ContextVar("native_csv_verifier", default=None)


@contextmanager
def native_csv_verifier(verify):
    token = _csv_verifier.set(verify)
    try:
        yield
    finally:
        _csv_verifier.reset(token)


@dataclass
class NativeDigests:
    """One verification pass shared by the standalone and runner entry points."""

    full: Path
    outputs: dict
    row_lengths: tuple[int, ...] | None = None
    regional: tuple[Path, dict, Future, _CsvCheck | None] | None = None

    def _start_regional(self, stack):
        descriptor = self.outputs.get("regional_resistance")
        path = self.full.with_name(self.full.name.replace("simulation_summary_", "regional_resistance_"))
        if (not isinstance(descriptor, dict) or descriptor.get("name") != path.name
                or type(descriptor.get("bytes")) is not int):
            return
        try:
            _regular_file(path)
            before = source_fingerprint(path)
            if descriptor["bytes"] == before["st_size"]:
                stop = Event()
                pool = stack.enter_context(ThreadPoolExecutor(max_workers=1))
                # Always signal cancellation before joining the reader.
                stack.callback(stop.set)
                record = _record(before, descriptor)
                options = {"record": record} if record else {}
                self.regional = path, before, pool.submit(_digest, path, stop=stop, **options), record
        except (OSError, ValueError, RuntimeError, MemoryError):
            # A missing/invalid optional file or unavailable thread leaves
            # its normal serial checker responsible for the diagnostic.
            return

    def digest(self, path, fingerprint):
        verify = _csv_verifier.get()
        if verify is not None:
            result = verify(path, fingerprint)
            if result is not None:
                return result
        from . import wide_csv

        if self.regional is not None and path == self.regional[0]:
            _, before, result, record = self.regional
            _regular_file(path)
            assert_source_unchanged(path, before)
            return _remember(path, record, result.result())
        previous = _recheck(path)
        if previous is not None:
            if path == self.full:
                self.row_lengths = previous.lengths
            return previous.digest
        if (path != self.full or fingerprint["st_size"] < wide_csv._MIN_BYTES
                or not hasattr(os, "memfd_create") or not _digest_cpus(2)):
            return _digest(path)
        _regular_file(path)
        with path.open("rb") as stream, ExitStack() as stack:
            self._start_regional(stack)
            record = _record(fingerprint, self.outputs["full"])
            digest, self.row_lengths = _digest_and_lengths(stream, record)
            if record is not None:
                record.lengths = self.row_lengths
            # Cancel immediately on a bad Full file. The caller owns
            # the diagnostic and rechecks the source after the join.
            full = self.outputs["full"]
            if (self.regional is not None and full["bytes"] == fingerprint["st_size"]
                    and full.get("sha256") == digest):
                assert_source_unchanged(path, fingerprint)
                wait((self.regional[2],))
        return _remember(path, record, digest)


def _json_object(data: bytes) -> dict:
    document = json.loads(data)
    if not isinstance(document, dict):
        raise NodeProtocolError("Expected a JSON object")
    return document


def _read_json(path: Path) -> dict:
    _regular_file(path)
    return _json_object(path.read_bytes())


def _same_json(left, right) -> bool:
    # JSON comparison distinguishes true, 1 and 1.0.
    return json.dumps(left, sort_keys=True) == json.dumps(right, sort_keys=True)


@dataclass(frozen=True)
class NodePaths:
    given_csv: str
    csv: Path
    outputs: Path
    cache: Path
    artifact: str
    job: Path

    @classmethod
    def from_cli(cls, given_csv: str, outputs: Path, cache: Path, invocation_dir: Path):
        csv, outputs, cache = (
            invocation_dir / path for path in (given_csv, outputs, cache)
        )
        match = CSV_NAME.fullmatch(csv.name)
        if match is None:
            raise NodeProtocolError("The selected CSV needs the native simulation summary filename")
        artifact = match[1]
        parents = outputs.parents
        if len(parents) < 3:
            raise NodeProtocolError("Analysis requires the runner's job-owned output directory")
        job = parents[2]
        run_root = job / "run"
        if (
            outputs != job / "analysis" / artifact / "outputs"
            or cache != outputs.with_name("cache")
            or (csv.parent != run_root and csv.parent.parent != run_root)
        ):
            raise NodeProtocolError("CSV, output and cache paths differ from the job layout")
        for directory in (outputs, cache):
            if directory.resolve() != directory or not directory.is_dir():
                raise NodeProtocolError("Analysis output and cache roots must be regular job directories")
        _regular_file(csv)
        return cls(given_csv, csv.resolve(), outputs, cache, artifact, job)

    @property
    def binary(self) -> Path:
        # Verified native runs use run/ directly. Legacy jobs mirror one subdirectory in build/.
        subdirectory = self.csv.parent.relative_to(self.job / "run")
        return self.job / "build" / subdirectory / "target/release/v3_full_horizon"

    @property
    def native_manifest(self) -> Path:
        return self.csv.with_name(f"run_manifest_{self.artifact}.json")

    @property
    def receipt(self) -> Path:
        return self.job / "manifest" / f"adapter-execute-receipt-{self.artifact}.json"

    @property
    def status(self) -> Path:
        return self.outputs / f"analysis_status_{self.artifact}.json"


def _require_absent(path: Path) -> None:
    if os.path.lexists(path):
        raise NodeProtocolError(f"Undeclared native companion: {path.name}")


def _verify_native_files(
    paths: NodePaths, manifest: dict, receipt: dict,
) -> tuple[dict[Path, dict | None], tuple[int, ...] | None]:
    """Recheck bytes after runner validation, including siblings found by filename."""
    flat = paths.csv.parent == paths.job / "run"
    if flat or "native_run_summary" in receipt:
        summary = {key: manifest.get(key) for key in ("run", "identity", "outputs", "outcome")}
        if not _same_json(receipt.get("native_run_summary"), summary):
            raise NodeProtocolError("Native run summary differs from the runner's receipt")

    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict) or not isinstance(outputs.get("full"), dict):
        raise NodeProtocolError("Native manifest lacks a full CSV descriptor")
    descriptors = {paths.csv: outputs["full"]}
    for kind in ("regional_resistance", "scoped_deaths"):
        descriptors[paths.csv.with_name(f"{kind}_{paths.artifact}.csv")] = outputs.get(kind)
    planned = [path.name for path, descriptor in descriptors.items() if descriptor is not None]
    if receipt["config_check"].get("planned_outputs") != [*planned, paths.native_manifest.name]:
        raise NodeProtocolError("Native output selection differs from the runner's config check")

    effective_path = paths.csv.with_name(f"amr-v3-effective-config_{paths.artifact}.json")
    if flat or "effective_config" in manifest or "native_effective_config" in receipt:
        effective = manifest.get("effective_config")
        if not isinstance(effective, dict) or (
            (flat or "native_effective_config" in receipt)
            and not _same_json(effective, receipt.get("native_effective_config"))
        ):
            raise NodeProtocolError("Native effective config differs from the runner's receipt")
        descriptors[effective_path] = effective

    verified = {}
    digests = NativeDigests(paths.csv, outputs)
    for path, descriptor in descriptors.items():
        if descriptor is None:
            _require_absent(path)
            verified[path] = None
            continue
        if not isinstance(descriptor, dict) or descriptor.get("name") != path.name:
            raise NodeProtocolError(f"Unexpected native filename for {path.name}")
        identity = descriptor.get("file") if path == effective_path else descriptor
        if not isinstance(identity, dict) or type(identity.get("bytes")) is not int:
            raise NodeProtocolError(f"Missing native file identity for {path.name}")
        _regular_file(path)
        fingerprint = source_fingerprint(path)
        digest = digests.digest(path, fingerprint)
        assert_source_unchanged(path, fingerprint)
        if identity["bytes"] != fingerprint["st_size"] or identity.get("sha256") != digest:
            raise NodeProtocolError(f"Native descriptor differs from the selected bytes for {path.name}")
        verified[path] = {**fingerprint, "sha256": digest}
    return verified, digests.row_lengths


def matches_native_artifact(identity: dict, artifact: str) -> bool:
    """The repeat suffix is part of the artifact ID, never the CSV row run ID."""
    if (
        not isinstance(identity, dict)
        or type(identity.get("run_id")) is not int
        or type(identity.get("repeat_id")) is not int
        or not 1 <= identity["run_id"] <= 1_000_000
        or not 0 <= identity["repeat_id"] <= 0xFFFF_FFFF
    ):
        return False
    actual = f"{identity['run_id']:06d}"
    if identity["repeat_id"]:
        actual += f"_repeat_{identity['repeat_id']}"
    return identity.get("artifact_id") == actual == artifact


def _verify_native(paths: NodePaths) -> tuple[dict, dict, dict, VerifiedPlotSource]:
    """Bind the original CSV and native manifest to the runner's verified handoff."""
    _regular_file(paths.native_manifest)
    raw_manifest = paths.native_manifest.read_bytes()
    manifest = _json_object(raw_manifest)
    if manifest.get("schema") != NATIVE_SCHEMA or "schema_version" in manifest or "producer" in manifest:
        raise NodeProtocolError("The sibling manifest must be native run evidence")
    manifest_digest = hashlib.sha256(raw_manifest).hexdigest()
    receipt = _read_json(paths.receipt)
    if (
        receipt.get("schema_version") != "job-platform-amr-v3-execute-receipt/v1"
        or receipt.get("mode") != "execute"
        or receipt.get("execution_mode") != "v3_config"
        or receipt.get("phase") != "analysis"
        or receipt.get("status") != "completed"
        or receipt.get("run_root") != str(paths.csv.parent)
        or receipt.get("analysis_status") != "running"
        or receipt.get("native_config_check_required") is False
        or receipt.get("job_root") != str(paths.job)
        or receipt.get("artifact_id") != paths.artifact
        or receipt.get("native_manifest_path") != str(paths.native_manifest)
        or receipt.get("native_manifest_sha256") != manifest_digest
    ):
        raise NodeProtocolError("The runner has not attested this native manifest for analysis")
    if receipt.get("model_started") is not True or any(
        type(receipt.get(key)) is not int or receipt[key] != 0
        for key in ("model_exit_code", "exit_code")
    ):
        raise NodeProtocolError("The runner has not recorded successful model completion")
    check = receipt.get("config_check")
    if not isinstance(check, dict) or check.get("schema") != "amr.v3-run-config-check.v1":
        raise NodeProtocolError("The runner's native config-check evidence is missing")
    original = {key: value for key, value in manifest.items() if key not in {"schema", "outputs", "outcome"}}
    admitted = {key: value for key, value in check.items() if key not in {"schema", "planned_outputs"}}
    if not _same_json(original, admitted):
        raise NodeProtocolError("Native manifest provenance differs from the runner's config check")

    try:
        config = manifest["config"]
        binary_sha256 = manifest["binary_sha256"]
        source_commit = manifest["source_commit"]
        run = manifest["run"]
        identity = manifest["identity"]
        model_inputs = manifest["model_inputs"]
        passes = run["passes"]
        completed_passes = manifest["outcome"]["completed_passes"]
        inputs = {key: model_inputs[key] for key in (
            "base_identity_sha256", "resolved_identity_sha256", "compiled_program_root_sha256",
        )}
        config_sha256 = config["sha256"]
        config_bytes = config["bytes"]
    except (KeyError, TypeError, ValueError):
        raise NodeProtocolError("Native manifest provenance is incomplete") from None
    digests = (config_sha256, binary_sha256, *inputs.values())
    if any(not isinstance(value, str) or re.fullmatch("[0-9a-f]{64}", value) is None for value in digests):
        raise NodeProtocolError("Native config, binary or model identity digest is invalid")
    if not isinstance(source_commit, str) or re.fullmatch("[0-9a-f]{40}", source_commit) is None:
        raise NodeProtocolError("Native analysis requires a recorded source commit")
    if (
        not matches_native_artifact(identity, paths.artifact)
        or type(completed_passes) is not int
        or completed_passes < 1
        or not _same_json(passes, completed_passes)
    ):
        raise NodeProtocolError("Native artifact identity or completed run evidence differs")
    config_path = paths.receipt.with_name("amr-v3-run-config.json")
    if (
        config_sha256 != receipt.get("config_sha256")
        or config_sha256 != _digest(config_path)
        or type(config_bytes) is not int
        or config_bytes != config_path.stat().st_size
    ):
        raise NodeProtocolError("Native config bytes differ from the runner's recorded config")
    if binary_sha256 != receipt.get("binary_sha256") or binary_sha256 != _digest(paths.binary):
        raise NodeProtocolError("Native binary digest differs from the runner's recorded binary")

    verified, lengths = _verify_native_files(paths, manifest, receipt)
    attestation = {
        "sha256": manifest_digest, "config_sha256": config_sha256,
        "binary_sha256": binary_sha256, "source_commit": source_commit,
        "run": run, "identity": identity, **inputs,
    }
    source = VerifiedPlotSource(
        verified[paths.csv], identity["run_id"], inputs["resolved_identity_sha256"],
        verified.get(paths.csv.with_name(f"regional_resistance_{paths.artifact}.csv")), lengths,
    )
    return verified, attestation, receipt, source


def _analysis_source(project_root: Path, paths: NodePaths, receipt: dict, selection: dict) -> dict:
    """Report actual versions after checking the runner's closed environment evidence."""
    if (
        not project_root.is_relative_to(paths.job)
        or project_root.resolve() != project_root
        or (paths.csv.parent == paths.job / "run" and project_root != paths.job / "payload/verified-source")
    ):
        raise NodeProtocolError("Analysis source differs from the job layout")
    plan = receipt.get("analysis_plan")
    if not isinstance(plan, dict) or any(
        plan.get(key) != str(path) for key, path in (
            ("source_root", project_root), ("input_csv", paths.csv),
            ("outputs_root", paths.outputs), ("cache_root", paths.cache),
        )
    ):
        raise NodeProtocolError("The runner's selected CSV analysis plan is missing or differs")
    if not _same_json(plan.get("selectors"), selection):
        raise NodeProtocolError("Analysis options differ from the runner's registered selection")
    lock = project_root / "requirements-analysis.lock"
    required = [lock]
    if selection["profile"] == "all" or "global_antibiotic_activity" in selection["detail"]:
        required.extend((
            project_root / "compute_global_antibiotic_activity.py",
            project_root / "inputs/amr-config.toml",
            project_root / "src/simulation/population.rs",
        ))
    missing = [path.name for path in required if not path.is_file() or path.is_symlink()]
    if missing:
        raise NodeProtocolError("Required node analysis source artifacts are missing: " + ", ".join(missing))
    evidence = receipt.get("analysis_environment_evidence")
    if (
        not isinstance(evidence, dict)
        or evidence.get("schema") != "amr.analysis-environment-evidence.v1"
        or any(evidence.get(key) is not True for key in ("ready", "offline", "freeze_exact", "pip_check_passed"))
    ):
        raise NodeProtocolError("Verified offline analysis environment evidence is missing")
    raw_lock = lock.read_bytes()
    if hashlib.sha256(raw_lock).hexdigest() != plan.get("source_lock_sha256"):
        raise NodeProtocolError("The source analysis lock differs from the runner's plan")
    normalized_lock = raw_lock.replace(b"\r\n", b"\n")
    if hashlib.sha256(normalized_lock).hexdigest() != evidence.get("lock_sha256"):
        raise NodeProtocolError("The source analysis lock and verified offline environment differ")
    expected = dict(line.split("==") for line in normalized_lock.decode("utf-8").splitlines())
    packages = evidence.get("packages")
    if not isinstance(packages, dict) or any(not isinstance(name, str) for name in packages):
        raise NodeProtocolError("Analysis environment package evidence is malformed")
    # Match the runner's closed package map, including dependencies outside the reported core.
    actual = {
        re.sub(r"[-_.]+", "-", name).lower(): value.get("version") if isinstance(value, dict) else value
        for name, value in packages.items()
    }
    if actual != expected:
        raise NodeProtocolError("Analysis environment packages differ from the whole lock")
    versions = {package: metadata.version(package) for package in CORE_PACKAGES}
    python = platform.python_version()
    runtime = evidence.get("python")
    if (
        any(version != expected.get(package) for package, version in versions.items())
        or not isinstance(runtime, dict)
        or str(runtime.get("version_stdout", "")).strip() != f"Python {python}"
    ):
        raise NodeProtocolError("Installed analysis versions differ from the verified offline environment")
    return {"python": python, "packages": versions}


@contextmanager
def _claim_outputs(paths: NodePaths):
    """Keep retries and concurrent analysis from overwriting one job's results."""
    claim = paths.outputs / ".analysis-in-progress"
    with claim.open("xb"):
        pass
    try:
        if any(path != claim for path in paths.outputs.iterdir()):
            raise NodeProtocolError("Analysis output directory must be fresh")
        yield claim
    finally:
        claim.unlink()


def _output_files(paths: NodePaths, claim: Path) -> dict[str, dict]:
    result = {}
    for path in sorted(paths.outputs.rglob("*")):
        if path == claim:
            continue
        mode = path.lstat().st_mode
        if stat.S_ISDIR(mode) and path.resolve() == path:
            continue
        _regular_file(path)
        fingerprint = source_fingerprint(path)
        relative = path.relative_to(paths.outputs)
        if path.stat().st_nlink != 1 or any(":" in part or "\\" in part for part in relative.parts):
            raise NodeProtocolError("Analysis output cannot be indexed safely")
        digest = _digest(path)
        assert_source_unchanged(path, fingerprint)
        result[relative.as_posix()] = {
            "relative_path": relative.as_posix(), "path": str(path),
            "bytes": fingerprint["st_size"], "sha256": digest,
        }
    return result


def _workflow(
    identity: str, files=(), *, failure: str | None = None, unavailable: str | None = None,
) -> dict:
    files = list(files)
    state = "failed" if failure else "rendered" if files else "unavailable"
    reason = failure or unavailable
    if state == "unavailable" and not reason:
        reason = "The selected analysis produced no files for this workflow."
    return {"id": identity, "status": state, "reason": reason, "files": files}


def _detail_workflow(selected, results, files, failure) -> dict:
    """Keep the v2 file index unique while exposing coverage of every selector.

    Aliases may reference the same files. A mixed selection still supplies usable
    charts to existing clients, but its omissions must be visible in the reason.
    """
    rows = []
    delivered = set()
    for flag in selected:
        row = results.get(flag)
        if row is None:
            row = {
                "status": "failed", "relative_paths": [],
                "reason": "The plot workflow ended before this renderer ran.",
            }
        elif any(path not in files for path in row["relative_paths"]):
            row = {
                "status": "failed", "relative_paths": [],
                "reason": "The renderer's files were missing from the verified output index.",
            }
        rows.append({"id": flag, **row})
        delivered.update(row["relative_paths"])

    rendered = sum(row["status"] == "rendered" for row in rows)
    omitted = [row["id"] for row in rows if row["status"] == "unavailable"]
    failed = [row["id"] for row in rows if row["status"] == "failed"]
    reasons = [failure] if failure else []
    if failed:
        reasons.append("Failed or interrupted detail plots: " + ", ".join(failed) + ".")
    if omitted:
        reasons.append("Unavailable detail plots: " + ", ".join(omitted) + ".")
    if failure or failed:
        status = coverage = "failed"
    elif rendered:
        status = "rendered"
        coverage = "partial" if omitted else "complete"
    else:
        status = coverage = "unavailable"
    return {
        "id": "detail", "status": status, "coverage": coverage,
        "reason": " ".join(reasons) or None, "plots": rows,
        "files": [entry for path, entry in files.items() if path in delivered],
    }


def _write_status(path: Path, status: dict) -> None:
    """Expose one complete status file without replacing any existing result."""
    descriptor, temporary = tempfile.mkstemp(prefix=".analysis-status-", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            json.dump(status, stream, indent=2, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path)
    finally:
        Path(temporary).unlink()


def run_node_analysis(
    paths: NodePaths, project_root: Path, config, plot, summarize,
    *, selection: dict, unavailable_summary: type[Exception],
) -> int:
    """Invoke the existing selected-CSV workflows and attest their observed files."""
    from .data_loader import node_cache_directory
    from .regional_overlap import regional_overlap

    try:
        verified, attestation, receipt, plot_source = _verify_native(paths)
        source = _analysis_source(project_root, paths, receipt, selection)
    except (OSError, ValueError, RuntimeError, metadata.PackageNotFoundError) as error:
        print(f"Node analysis did not start: {error}", file=sys.stderr)
        return 2

    from .plotting.detail_plots import capture_detail_results, enabled_detail_plot_names

    grouped = selection["grouped"]
    details = enabled_detail_plot_names(config)
    workflows = []
    try:
        with _claim_outputs(paths) as claim, node_cache_directory(paths.cache):
            with regional_overlap(enabled=grouped and selection["summary"]):
                plot_failure = None
                detail_results = {}
                if grouped or details:
                    token = verified_plot_source.set(plot_source)
                    try:
                        with capture_detail_results() as detail_results:
                            plot(config)
                    except Exception as error:
                        plot_failure = str(error) if isinstance(error, ReportInputError) else (
                            f"Plot workflow raised {type(error).__name__}."
                        )
                    finally:
                        verified_plot_source.reset(token)
                plot_files = _output_files(paths, claim)
                if grouped:
                    # Detail dispatch starts only after all grouped rendering has returned.
                    grouped_failure = None if detail_results else plot_failure
                    grouped_files = [
                        entry for path, entry in plot_files.items()
                        if Path(path).name.startswith("grouped_figure_")
                    ]
                    workflows.append(_workflow(
                        "grouped", [] if grouped_failure else grouped_files, failure=grouped_failure,
                    ))
                if details:
                    workflows.append(_detail_workflow(details, detail_results, plot_files, plot_failure))

                if selection["summary"]:
                    summary_failure = summary_unavailable = None
                    try:
                        token = verified_summary_run_id.set(attestation["identity"]["run_id"])
                        try:
                            report = summarize(config)
                        finally:
                            verified_summary_run_id.reset(token)
                    except unavailable_summary:
                        report = None
                        summary_unavailable = "The run ended before the requested observation window was complete."
                    except Exception as error:
                        report = None
                        summary_failure = str(error) if isinstance(error, ReportInputError) else (
                            f"Summary workflow raised {type(error).__name__}."
                        )

            # An early summary failure may leave a cancelled child to reap before verification.
            if selection["summary"]:
                outputs = _output_files(paths, claim)
                files = [file for name, file in outputs.items() if name not in plot_files]
                if report is not None and str(report) not in {file["path"] for file in files}:
                    summary_failure = "Summary workflow did not publish its reported file."
                if report is None or summary_failure:
                    files = []
                workflows.append(_workflow(
                    "summary", files, failure=summary_failure, unavailable=summary_unavailable,
                ))
                if any(outputs.get(name) != file for name, file in plot_files.items()):
                    raise NodeProtocolError("Summary workflow changed files written by the plot workflow")

            for path, fingerprint in verified.items():
                if fingerprint is None:
                    _require_absent(path)
                else:
                    _regular_file(path)
                    assert_source_unchanged(path, {k: v for k, v in fingerprint.items() if k != "sha256"})
            if _digest(paths.native_manifest) != attestation["sha256"]:
                raise NodeProtocolError("Native run manifest changed during analysis")
            status = {
                "schema": STATUS_SCHEMA, "layout": "amr.v3-analysis-layout.v2",
                "csv_path": str(paths.csv),
                "input": {
                    "given_path": paths.given_csv, "resolved_path": str(paths.csv),
                    "manifest_check": f"loaded: {paths.native_manifest.name}",
                },
                "source_fingerprint": verified[paths.csv], "run_manifest": attestation,
                "analysis_source": source, "workflows": workflows,
            }
            _write_status(paths.status, status)
    except (OSError, ValueError, RuntimeError) as error:
        print(f"Node analysis could not publish status: {error}", file=sys.stderr)
        return 1
    return int(any(workflow["status"] != "rendered" for workflow in workflows))
