"""Load the committed inputs for the optional global antibiotic activity plot.

The summary may outlive its source checkout. Match the model's complete
scientific identity before using any of the table values in a report.
"""

import hashlib
import math
from pathlib import Path
import re
import struct
import tomllib

import numpy as np


_ROOT = Path(__file__).resolve().parent
_MAX_CONFIG_BYTES = 4 * 1024 * 1024


def _string_array(source: str, name: str) -> tuple[str, ...]:
    match = re.search(
        rf"\bpub\s+const\s+{name}\b[^=]*=\s*&?\[(.*?)\];",
        source,
        flags=re.DOTALL,
    )
    if match is None:
        raise ValueError(f"Missing {name} array in population.rs")
    body = match.group(1)
    names = tuple(re.findall(r'"([^"\n]+)"', body))
    remainder = re.sub(r'"[^"\n]+"|[\s,]', "", body)
    if remainder or not names or len(set(names)) != len(names):
        raise ValueError(f"Invalid {name} array in population.rs")
    return names


def _axes() -> tuple[tuple[str, ...], tuple[str, ...]]:
    # These are the model's structural axes. Do not infer them from TOML order.
    population = _ROOT / "src/simulation/population.rs"
    source = re.sub(r"/\*.*?\*/|//[^\n]*", "", population.read_text(encoding="utf-8"), flags=re.DOTALL)
    return (
        _string_array(source, "BACTERIA_LIST"),
        _string_array(source, "DRUG_SHORT_NAMES"),
    )


BACTERIA_NAMES, DRUG_NAMES = _axes()


def _scientific_identity(numeric: dict[str, float], strings: dict[str, str], days: dict[str, int]) -> str:
    """Mirror ParameterStore::visit_identity_sources, including unclamped inputs."""
    digest = hashlib.sha256(b"amr-matched-baseline-inputs-v1\0")

    def text(value: str) -> None:
        raw = value.encode("utf-8")
        digest.update(struct.pack(">Q", len(raw)))
        digest.update(raw)

    for key, value in sorted(numeric.items()):
        digest.update(b"N")
        text(key)
        digest.update(struct.pack(">d", value))
    for key, value in sorted(strings.items()):
        digest.update(b"S")
        text(key)
        text(value)
    for key, day in sorted(days.items()):
        digest.update(b"D")
        text(key)
        digest.update(struct.pack(">Q", day))
    return digest.hexdigest()


def _inputs(path: Path) -> tuple[dict[str, float], dict[str, str], dict[str, int]]:
    if path.is_symlink() or path.parent.is_symlink() or not path.is_file():
        raise ValueError("Missing or invalid inputs/amr-config.toml")
    with path.open("rb") as stream:
        raw = stream.read(_MAX_CONFIG_BYTES + 1)
    if len(raw) > _MAX_CONFIG_BYTES:
        raise ValueError("inputs/amr-config.toml exceeds 4 MiB")
    config = tomllib.loads(raw.decode("utf-8"))
    # Pre-versioned runs used the same scientific tables and identity encoding.
    if "format_version" in config:
        version = config.pop("format_version")
        if type(version) is not int or version != 2:
            raise ValueError("Unsupported model configuration format_version")
    groups = config.get("parameters")
    inactive = config.get("inactive")
    days = config.get("introduction_days")
    if (
        set(config) != {"run", "parameters", "inactive", "introduction_days"}
        or not isinstance(groups, dict) or not groups
        or not isinstance(inactive, dict) or set(inactive) != {"numeric", "conditional", "text"}
        or not isinstance(days, dict) or set(days) != set(DRUG_NAMES)
    ):
        raise ValueError("Incomplete model parameter tables or introduction days")
    for drug, day in days.items():
        if type(day) is not int or not 0 <= day <= 2**32 - 1:
            raise ValueError(f"Invalid introduction day for {drug}")

    # Historical entries do not supply effects, but are part of the identity.
    strings = inactive["text"]
    if not isinstance(strings, dict) or any(not isinstance(v, str) or not v for v in strings.values()):
        raise ValueError("Invalid historical text entries")
    numeric = {}
    for group in (*groups.values(), inactive["numeric"], inactive["conditional"]):
        if not isinstance(group, dict):
            raise ValueError("Invalid numeric parameter section")
        for key, value in group.items():
            if key in numeric:
                raise ValueError(f"Duplicate parameter {key}")
            if type(value) not in (int, float) or not math.isfinite(value):
                raise ValueError(f"Invalid numeric value for {key}")
            numeric[key] = float(value)
    return numeric, strings, days


def load_activity_tables(path: Path, expected_identity: str) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Read both tables once, verified against the selected native run."""
    numeric, strings, days = _inputs(path)
    if _scientific_identity(numeric, strings, days) != expected_identity:
        raise ValueError("The scientific inputs differ from this run. Use the model revision in its manifest.")

    # DrugBacteriaMatrix clamps after reading each explicitly supplied value.
    matrix = {}
    for bacterium in BACTERIA_NAMES:
        row = []
        for drug in DRUG_NAMES:
            key = f"drug_{drug}_for_bacteria_{bacterium}_potency_when_no_r"
            if key not in numeric:
                raise ValueError(f"Missing parameter {key}")
            row.append(numeric[key])
        matrix[bacterium] = np.clip(np.asarray(row, dtype=np.float64), 0.0, 1.0)
    return matrix, days
