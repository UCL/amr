#!/usr/bin/env python3
"""Load run data and reuse caches only when their provenance matches.

The default reader selects columns with pandas. Polars can read complete
CSV files and preprocess the selected data. Plot preprocessing excludes
unmeasured native fields while calibration reads the original columns.
"""

import pandas as pd
import numpy as np
from contextlib import contextmanager
from contextvars import ContextVar
from pathlib import Path
from typing import Optional, Dict, Any, List
import logging
import gc
import re
from .config import DataConfig, PlotConfig, STANDALONE_DETAIL_PLOTS
from . import wide_csv
from .plot_provenance import (
    check_run_rows,
    native_plot_columns,
    unavailable_plot_fields,
    snapshot_projection_digest,
    verified_full_schema_digest,
    verified_source_digest,
)
from .column_selector import get_required_columns, estimate_memory_savings
from .cache_provenance import (
    SourceChangedError,
    assert_source_unchanged,
    cache_context,
    cache_matches,
    source_fingerprint,
    write_cache,
)


_FLOAT64_COLUMNS = ('run_id', 'policy_option', 'simulation_summary_schema_version')


def _frame_bytes(df: pd.DataFrame) -> int:
    """Equal to df.memory_usage(deep=True).sum() without boxing each NumPy column."""
    total = int(df.index.memory_usage(deep=True))
    others = []
    for position, dtype in enumerate(df.dtypes):
        if isinstance(dtype, np.dtype) and dtype.kind in "biufcmM":
            total += dtype.itemsize * len(df)
        else:
            others.append(position)
    if others:
        total += int(df.iloc[:, others].memory_usage(index=False, deep=True).sum())
    return total


def downcast_floats(df: pd.DataFrame, target_dtype: str = 'float32') -> pd.DataFrame:
    """
    Downcast float64 columns to float32. Other columns retain their types.

    Args:
        df: DataFrame with float64 columns
        target_dtype: Target dtype ('float32' or 'float16')

    Returns:
        DataFrame with downcasted float columns
    """
    # Distinct preview run IDs can collapse to the same float32 value.
    float_cols = df.select_dtypes(include=['float64']).columns.drop(
        list(_FLOAT64_COLUMNS), errors='ignore'
    )
    if len(float_cols) > 0:
        mem_before = df.memory_usage(deep=True).sum() / 1024**2
        # Assigning thousands of columns individually fragments the raw
        # frame and makes a later calibration column insertion expensive.
        # Keep a single converted block and restore original source order.
        if df.columns.is_unique and all(isinstance(t, np.dtype) for t in df[float_cols].dtypes):
            converted = pd.DataFrame(
                df[float_cols].to_numpy(dtype=target_dtype), index=df.index, columns=float_cols,
            )
            df = pd.concat([df.drop(columns=float_cols), converted], axis=1).loc[:, df.columns]
        else:
            df[float_cols] = df[float_cols].astype(target_dtype)
        mem_after = df.memory_usage(deep=True).sum() / 1024**2
        print(f"[MEMORY] Downcasted {len(float_cols)} float columns: {mem_before:.0f}MB -> {mem_after:.0f}MB")
    return df


def get_csv_columns(csv_path: Path) -> List[str]:
    """Read simple model headers without building thousands of empty Series."""
    csv_path = Path(csv_path)
    if csv_path.suffix.lower() == ".csv":
        # The Full header is about 4 MiB. Bound the probe even if the first
        # newline is missing. Let pandas handle quoting, blanks and duplicates.
        with csv_path.open("rb") as stream:
            header = stream.readline(8 * 1024 * 1024)
        if re.fullmatch(rb"[A-Za-z0-9_.,-]+\r?\n", header):
            names = header.rstrip(b"\r\n").decode("ascii").split(",")
            if all(names) and len(names) == len(set(names)):
                return names
    return pd.read_csv(csv_path, nrows=0).columns.tolist()


# 2,048 rows reduced time and peak memory on the full 64,704-column file.
# Limit parser working memory independently of the requested duration.
_FULL_BATCH_ROWS = wide_csv.BATCH_ROWS


def _read_simulation_subset(csv_path: Path, usecols: List[str], *, downcast: bool = False) -> pd.DataFrame:
    """Parse the wide Full projection in bounded batches before downcasting.

    With ``downcast``, the parallel reader applies downcast_floats while
    assembling its batches. The serial readers still return pandas' types.
    """
    if downcast:
        result = wide_csv.read_projection(csv_path, usecols, float32_except=_FLOAT64_COLUMNS)
    else:
        result = wide_csv.read_projection(csv_path, usecols)
    if result is not None:
        return result

    # pandas' low-memory parser infers types in very small blocks on wide
    # files. Give it a whole batch at once, keeping CSV order across batches.
    batches = []
    vector_columns = None
    with pd.read_csv(csv_path, usecols=usecols, chunksize=_FULL_BATCH_ROWS, low_memory=False) as reader:
        for batch in reader:
            # Full contains numbers and semicolon-separated vectors. For
            # ambiguous text, booleans or unsigned integers, use the original
            # parser's type inference across the entire projection.
            vectors = wide_csv.vector_columns(batch)
            if (
                not isinstance(batch.index, pd.RangeIndex)
                or vectors is None
                or (vector_columns is not None and not vectors.equals(vector_columns))
            ):
                break
            vector_columns = vectors
            batches.append(batch)
        else:
            if batches:
                return pd.concat(batches, ignore_index=True)

    batches.clear()
    return pd.read_csv(csv_path, usecols=usecols)


def _dense_projection(frame: pd.DataFrame, columns: List[str]) -> pd.DataFrame:
    """Equal to frame.loc[:, columns].copy(deep=True), moving each value once.

    A take and then a deep copy moved every value twice, and a third time to
    consolidate a fragmented source. Each NumPy dtype now gets one new block.
    """
    if (not frame.columns.is_unique or frame.columns.nlevels != 1 or frame.columns.name is not None
            or len(set(columns)) != len(columns) or not frame.index.is_unique
            or frame.attrs or not frame.flags.allows_duplicate_labels):
        return frame.loc[:, columns].copy(deep=True)
    groups: Dict[np.dtype, List[str]] = {}
    others = []
    for name, dtype in frame.dtypes.loc[columns].items():
        if isinstance(dtype, np.dtype) and dtype.kind in "biuf":
            groups.setdefault(dtype, []).append(name)
        else:
            others.append(name)
    parts = []
    for dtype, names in groups.items():
        values = np.empty((len(names), len(frame)), dtype=dtype)
        for row, name in zip(values, names):
            row[:] = frame[name].to_numpy()
        parts.append(pd.DataFrame(values.T, index=frame.index, columns=names, copy=False))
    if others:
        parts.append(frame.loc[:, others].copy(deep=True))
    if not parts:
        return frame.loc[:, columns].copy(deep=True)
    result = parts[0] if len(parts) == 1 else pd.concat(parts, axis=1)
    # Each part keeps the requested order, so pandas reorders whole blocks as views.
    return result if result.columns.tolist() == list(columns) else result.loc[:, columns]


# Import Polars loader for optimized CSV processing
try:
    from .polars_loader import (
        load_csv_with_polars,
        preprocess_with_polars,
        polars_to_pandas,
        is_polars_available,
        POLARS_AVAILABLE,
    )
except ImportError:
    POLARS_AVAILABLE = False
    def is_polars_available():
        return False

logger = logging.getLogger(__name__)

PREPROCESSING_CACHE_VERSION = 2


def _requested_source_columns(
    source_columns: List[str],
    use_column_subset: bool,
    include_detail_plots: bool,
    enabled_detail_plots: Optional[List[str]],
    *,
    omit_hospital_sums: bool = False,
) -> List[str]:
    if not use_column_subset or (include_detail_plots and not enabled_detail_plots):
        return list(source_columns)

    # The verified CLI asks for the same ordered projection at several cache
    # boundaries. Reuse only the pattern match, never a source identity check.
    batch = _batch_frames.get() if omit_hospital_sums else None
    if batch is not None:
        key = (tuple(source_columns), include_detail_plots, tuple(enabled_detail_plots or ()))
        cached = batch.selections.get(key)
        if cached is not None:
            return list(cached)

    selected = get_required_columns(
        source_columns,
        include_grouped_plots=True,
        include_calibration=True,
        include_detail_plots=include_detail_plots,
        enabled_detail_plots=enabled_detail_plots,
    )
    if omit_hospital_sums:
        # Schema 17 supplies the split positive counts (S64/S65) for every
        # snapshot pair. Only the optional hospital chart still needs S67.
        selected = [name for name in selected if "_sum_any_r_hospital_" not in name]
        if batch is not None:
            batch.selections[key] = tuple(selected)
    return selected


def _default_plot_request(options: Dict[str, Any]) -> bool:
    flags = options['enabled_detail_plots']
    if not options['use_column_subset'] or options['include_detail_plots'] or not flags:
        return False

    from .plotting.detail_plots import enabled_detail_plot_names

    defaults = set(STANDALONE_DETAIL_PLOTS).union(enabled_detail_plot_names(PlotConfig()))
    return "mean_any_r_by_drug_for_each_bacteria_hospital" not in flags and set(flags) == defaults


def _cache_identity(fingerprint: dict, projection_digest: Optional[str] = None) -> dict:
    # A verified snapshot can require every hospital sum. Its source identity
    # still distinguishes successive files with identical filesystem metadata.
    digest = projection_digest or verified_source_digest(fingerprint)
    # Invalidate old raw caches which could have narrowed identity columns.
    identity = {'preserve_row_identity': True}
    if digest:
        identity['source_sha256'] = digest
    return identity


class _BatchFrames:
    """One verified default CLI invocation. Never hold a processed frame here."""

    def __init__(self, runner_cache=None):
        self.runner_cache = runner_cache
        self.raw = None
        self.raw_bytes = 0
        self.context = None
        self.persist = False
        self.selections = {}

    def _persist_cache(self, cache_path):
        try:
            if cache_path is None:
                # Refresh an existing standalone pair, even after a partial write.
                source = Path(self.context["source"]["path"])
                return any(source.with_suffix(suffix).exists()
                           for suffix in (".subset.parquet", ".preprocessed.parquet"))
            # Only the default CLI job can omit Parquet in its own fresh cache
            # directory. Matplotlib may already have built its font cache here.
            if cache_path != self.runner_cache or cache_path != _node_cache.get():
                return True
            return any(path.suffix.lower() in (".parquet", ".pq") for path in cache_path.iterdir())
        except OSError:
            return True

    def retain(self, frame, context, digest, *, cache_path):
        # Warm disk reads and the public cache API keep their usual behavior.
        # Reserve memory for both conversions, grouped drawing and the regional
        # tokenizer. Do not make a large low-memory job depend on keeping raw.
        if (self.raw is not None or not digest or digest != verified_source_digest(context["source"])
                or not _default_plot_request(context["options"])
                or not 2048 <= len(frame) <= 65536 or wide_csv.available_cpus() < 4):
            return False
        raw_bytes = _frame_bytes(frame)
        # Once the regional plan has started its charge includes the exact
        # input sizes, tokenizer, scratch and window. Reserve five more
        # frame-equivalents through conversion. Drawing follows conversion
        # and admits its workers separately from fresh memory samples.
        floor = 32 * 1024**3
        regional = wide_csv.serial_reload.get()
        reserve = floor if regional is None else regional.memory * 3 // 4
        needed = max(floor, reserve + 5 * raw_bytes)
        if needed > (wide_csv.available_memory() or 0) * 3 // 4:
            return False
        if frame.columns.tolist() != context["options"]["selected_columns"]:
            return False
        self.context = context
        self.raw = frame
        self.raw_bytes = raw_bytes
        self.persist = self._persist_cache(cache_path)
        logger.info("Retained verified raw data for plotting and calibration")
        return True

    def matches(self, fingerprint, digest):
        return (self.raw is not None and self.context["source"] == fingerprint
                and self.context["options"].get("source_sha256") == digest)


_batch_frames = ContextVar("analysis_batch_frames", default=None)


@contextmanager
def batch_frames(*, runner_cache=None):
    """Allow the CLI to pass raw data directly from plotting to its snapshot."""
    token = _batch_frames.set(_BatchFrames(runner_cache))
    try:
        yield
    finally:
        _batch_frames.reset(token)


def retained_batch_bytes():
    """Keep the raw size for drawing admission even after projection."""
    batch = _batch_frames.get()
    return 0 if batch is None else batch.raw_bytes


def retained_batch_frame(frame):
    batch = _batch_frames.get()
    return batch is not None and batch.raw is frame


class DataCache:
    """
    Singleton cache for simulation and empirical data.
    
    Eliminates repeated CSV reads by caching loaded data in memory.
    Provides methods to reload data when needed.
    """
    
    _instance: Optional['DataCache'] = None
    
    def __new__(cls) -> 'DataCache':
        if cls._instance is None:
            cls._instance = super().__new__(cls)
            cls._instance._initialized = False
        return cls._instance
    
    def __init__(self):
        if self._initialized:
            return
            
        self._simulation_data: Optional[pd.DataFrame] = None
        self._preprocessed_data: Optional[pd.DataFrame] = None
        self._empirical_data: Dict[str, Optional[pd.DataFrame]] = {}
        self._bacteria_list: Optional[list] = None
        self._drug_list: Optional[list] = None
        self._resistance_mechanisms: Optional[list] = None
        self._simulation_csv_path: Optional[Path] = None
        self._simulation_context: Optional[Dict[str, Any]] = None
        self._preprocessed_context: Optional[Dict[str, Any]] = None
        self._load_options: Dict[str, Any] = {
            'use_column_subset': True,
            'include_detail_plots': False,
            'enabled_detail_plots': None,
        }
        self._plot_config: Optional[PlotConfig] = None
        self._preprocess_options: Dict[str, Any] = {}
        self._initialized = True
        
        logger.info("DataCache initialized")

    def _invalidate_simulation_state(self) -> None:
        self._simulation_data = None
        self._preprocessed_data = None
        self._simulation_context = None
        self._preprocessed_context = None
        self._bacteria_list = None
        self._drug_list = None
        self._resistance_mechanisms = None
        self._preprocess_options = {}
    
    def _source_path(self, csv_file: Optional[Path | str]) -> Path:
        if csv_file is not None:
            return Path(csv_file).resolve()
        if self._simulation_csv_path is None:
            raise ValueError("Select a simulation summary CSV with csv_file or --simulation-csv.")
        return self._simulation_csv_path

    def get_simulation_data(
        self,
        csv_file: Optional[Path | str] = None,
        force_reload: bool = False,
        use_column_subset: bool = True,
        include_detail_plots: bool = False,
        enabled_detail_plots: Optional[List[str]] = None,
    ) -> Optional[pd.DataFrame]:
        """
        Get cached simulation data, loading if necessary.
        
        Args:
            csv_file: CSV to load. Omit only when reusing a previously selected source.
            force_reload: Force reload even if cached
            use_column_subset: Only load columns needed for grouped plots + calibration
            include_detail_plots: DEPRECATED - use enabled_detail_plots instead
            enabled_detail_plots: List of specific detail plot names to load columns for
            
        Returns:
            DataFrame with simulation data or None if loading failed
        """
        csv_path = self._source_path(csv_file)
        try:
            fingerprint = source_fingerprint(csv_path)
            source_columns = get_csv_columns(csv_path)
        except OSError as error:
            self._invalidate_simulation_state()
            self._simulation_csv_path = csv_path
            logger.error("Cannot access simulation CSV %s: %s", csv_path, error)
            return None

        options = {
            'use_column_subset': bool(use_column_subset),
            'include_detail_plots': bool(include_detail_plots),
            'enabled_detail_plots': sorted(enabled_detail_plots or []),
        }
        projection_digest = None
        if _default_plot_request(options):
            projection_digest = verified_full_schema_digest(csv_path, fingerprint, source_columns)
        elif (
            use_column_subset and not (include_detail_plots or enabled_detail_plots or force_reload)
            and self._simulation_context is not None and self._simulation_context['source'] == fingerprint
        ):
            # Figure 12 and the following snapshot may project the same
            # verified raw read. A standalone snapshot has no such context.
            projection_digest = snapshot_projection_digest(
                fingerprint, self._simulation_context['options']['projection_digest']
            )
        required_columns = _requested_source_columns(
            source_columns, **options, omit_hospital_sums=projection_digest is not None
        )
        return self._load_raw_request(
            csv_path, fingerprint, options, required_columns, projection_digest, force_reload
        )

    def _load_raw_request(
        self,
        csv_path: Path,
        fingerprint: dict,
        options: Dict[str, Any],
        required_columns: List[str],
        projection_digest: Optional[str],
        force_reload: bool,
    ) -> Optional[pd.DataFrame]:
        """Use the same projection for the memory key, disk cache and CSV read."""
        context = cache_context(
            fingerprint,
            'memory_raw',
            {
                'load_options': options,
                'selected_columns': required_columns,
                'projection_digest': projection_digest,
                **_cache_identity(fingerprint, projection_digest),
            },
        )
        if (
            self._simulation_data is not None
            and not force_reload
            and self._simulation_context == context
            and set(required_columns).issubset(self._simulation_data.columns)
        ):
            assert_source_unchanged(csv_path, fingerprint)
            return self._simulation_data

        # Calibration follows plotting with a narrower set of source columns.
        # Keep the original wide cache available for the next plot invocation.
        loaded = None
        if options['use_column_subset'] and not (
            force_reload or options['include_detail_plots'] or options['enabled_detail_plots']
        ):
            loaded = self._read_plot_subset(
                csv_path, fingerprint, required_columns, projection_digest
            )

        self._invalidate_simulation_state()
        self._simulation_csv_path = csv_path
        self._load_options = options
        if loaded is None:
            loaded = load_simulation_data(
                str(csv_path),
                use_column_subset=options['use_column_subset'],
                include_detail_plots=options['include_detail_plots'],
                enabled_detail_plots=options['enabled_detail_plots'],
                force_reload=force_reload,
                _verified_projection=(fingerprint, projection_digest) if projection_digest else None,
            )
        assert_source_unchanged(csv_path, fingerprint)
        self._simulation_data = loaded
        self._simulation_context = context if loaded is not None else None
        if loaded is not None:
            logger.info("Simulation data loaded and cached: %d rows", len(loaded))
        return self._simulation_data
    
    def _read_plot_subset(
        self, csv_path: Path, fingerprint: Dict[str, Any], columns: List[str],
        projection_digest: Optional[str],
    ) -> Optional[pd.DataFrame]:
        """Project the preceding raw plot input without reusing masked or derived values."""
        previous = self._simulation_context
        if previous is None or previous['source'] != fingerprint:
            return None
        selection = previous['options']
        if selection['projection_digest'] != projection_digest:
            return None
        options = selection['load_options']
        if not options['use_column_subset'] or not options['enabled_detail_plots']:
            return None
        if not set(columns).issubset(selection['selected_columns']):
            return None
        config = _disk_cache_config()
        if not config.enable_parquet_cache:
            return None

        # Match the complete original request, even for a column projection.
        # A different job may have replaced the shared subset file meanwhile.
        context = cache_context(fingerprint, 'raw', {
            **options, 'selected_columns': selection['selected_columns'],
            **_cache_identity(fingerprint, projection_digest),
        })
        batch = _batch_frames.get()
        if batch is not None and batch.raw is not None and batch.context == context:
            # The singleton will own the narrower projection for the following
            # snapshot. Release the sole extra reference to the full-width input.
            frame, batch.raw = batch.raw, None
            if frame.columns.tolist() != selection['selected_columns']:
                return None
            # Concatenating mixed-type reader batches can leave many tiny
            # numeric blocks. Consolidate just the requested raw projection
            # before the snapshot adds its calendar fields. This also releases
            # the original wider backing arrays once plotting finishes.
            result = _dense_projection(frame, columns)
            logger.info("Projected original raw data for calibration")
            return result

        path = _resolve_parquet_cache_path(csv_path, config.parquet_cache_path)
        frame = _read_parquet_cache(path.with_suffix('.subset.parquet'), context=context)
        if frame is None or frame.columns.tolist() != selection['selected_columns']:
            return None
        return frame.loc[:, columns]

    def get_preprocessed_data(
        self,
        force_reload: bool = False,
        plot_config: Optional[PlotConfig] = None,
        *,
        for_plots: bool = False,
    ) -> Optional[pd.DataFrame]:
        """
        Get cached preprocessed data, processing if necessary.
        
        Args:
            force_reload: Force reprocessing even if cached
            plot_config: Optional PlotConfig used to determine derived-column requirements
            for_plots: Omit unavailable or ambiguous fields before deriving plot data
            
        Returns:
            DataFrame with preprocessed simulation data or None if failed
        """
        # Persist the latest plotting configuration so downstream calls remain consistent.
        if plot_config is not None:
            self._plot_config = plot_config
        elif self._plot_config is None:
            self._plot_config = PlotConfig()

        plot_cfg = self._plot_config or PlotConfig()
        enable_microbiome_aggregates = any(
            [
                getattr(plot_cfg, 'grouped_microbiome_acquisition_panel', True),
                getattr(plot_cfg, 'microbiome_acquisition_on_off_drug', True),
                getattr(plot_cfg, 'microbiome_clearance_on_off_drug', True),
            ]
        )
        if self._simulation_csv_path is None:
            self._simulation_csv_path = self._source_path(plot_cfg.simulation_csv)
        csv_path = self._simulation_csv_path
        try:
            fingerprint = source_fingerprint(csv_path)
            source_columns = get_csv_columns(csv_path)
        except OSError as error:
            self._invalidate_simulation_state()
            logger.error("Cannot access simulation CSV %s: %s", csv_path, error)
            return None

        load_options = {
            'use_column_subset': bool(self._load_options['use_column_subset']),
            'include_detail_plots': bool(self._load_options['include_detail_plots']),
            'enabled_detail_plots': sorted(
                self._load_options.get('enabled_detail_plots') or []
            ),
        }
        self._load_options = load_options
        native = native_plot_columns(csv_path, fingerprint, source_columns) if for_plots else None
        expected_run_id = native.run_id if native is not None else None
        # The caller may enter or leave verified plotting between a raw read
        # and preprocessing. Decide once for this request, before either cache.
        projection_digest = (
            native.sha256 if native is not None and _default_plot_request(load_options) else None
        )
        raw_columns = _requested_source_columns(
            source_columns, **load_options, omit_hospital_sums=projection_digest is not None
        )
        # A previous request's source selection must never carry over to a new file.
        unavailable = unavailable_plot_fields(
            source_columns, native, legacy_v1=getattr(plot_config, "legacy_v1", False),
        ) if for_plots else frozenset()
        required_columns = [name for name in raw_columns if name not in unavailable]
        context = cache_context(
            fingerprint,
            'preprocessed',
            {
                'preprocessing_version': PREPROCESSING_CACHE_VERSION,
                'native_plot_sha256': native.sha256 if native is not None else None,
                **(_cache_identity(fingerprint) if native is None else {}),
                'enable_microbiome_aggregates': enable_microbiome_aggregates,
                'load_options': load_options,
                'selected_columns': required_columns,
            },
        )
        if (
            self._preprocessed_data is not None
            and not force_reload
            and self._preprocessed_context == context
            and set(required_columns).issubset(self._preprocessed_data.columns)
        ):
            assert_source_unchanged(csv_path, fingerprint)
            check_run_rows(self._preprocessed_data, expected_run_id)
            return self._preprocessed_data

        self._preprocessed_data = None
        self._preprocessed_context = None
        data_cfg = _disk_cache_config()
        preprocessed_path = None
        if getattr(data_cfg, 'enable_parquet_cache', False):
            configured = getattr(data_cfg, 'parquet_cache_path', None)
            preprocessed_path = _resolve_parquet_cache_path(
                csv_path, configured
            ).with_suffix('.preprocessed.parquet')

        if not force_reload and preprocessed_path is not None:
            cached = _read_parquet_cache(preprocessed_path, context=context)
            if cached is not None and set(required_columns).issubset(cached.columns):
                assert_source_unchanged(csv_path, fingerprint)
                check_run_rows(cached, expected_run_id)
                self._preprocessed_data = cached
                self._preprocessed_context = context

        if self._preprocessed_data is None:
            sim_data = self._load_raw_request(
                csv_path, fingerprint, load_options, raw_columns, projection_digest, force_reload
            )
            if sim_data is None:
                return None
            # Validate the loaded projection, including raw cache hits, without
            # a second full CSV scan. Neither backend should see mixed runs.
            check_run_rows(sim_data, expected_run_id)
            if unavailable:
                sim_data = sim_data.loc[:, required_columns]
            elif retained_batch_frame(sim_data):
                # The pandas fallback adds and replaces columns in place.
                # Keep the snapshot's raw frame intact even without a mask.
                sim_data = sim_data.copy(deep=False)
            processed = preprocess_data(
                sim_data,
                enable_microbiome_aggregates=enable_microbiome_aggregates,
            )
            assert_source_unchanged(csv_path, fingerprint)
            self._preprocessed_data = processed
            self._preprocessed_context = context
            batch = _batch_frames.get()
            if batch is None or batch.persist or not batch.matches(fingerprint, projection_digest):
                _write_parquet_cache(
                    processed,
                    preprocessed_path,
                    getattr(data_cfg, 'parquet_cache_compression', 'snappy'),
                    context=context,
                )
            assert_source_unchanged(csv_path, fingerprint)

        self._preprocess_options['enable_microbiome_aggregates'] = enable_microbiome_aggregates
        if getattr(plot_cfg, 'drop_raw_data_after_preprocess', True):
            self._simulation_data = None
            gc.collect()
        return self._preprocessed_data

    def get_data(self, dataset: str = 'preprocessed', force_reload: bool = False) -> Optional[pd.DataFrame]:
        """Backward-compatible accessor for cached datasets."""
        key = (dataset or 'preprocessed').lower()

        if key in {'preprocessed', 'analysis', 'main'}:
            return self.get_preprocessed_data(force_reload=force_reload)
        if key in {'raw', 'simulation'}:
            return self.get_simulation_data(force_reload=force_reload)

        raise ValueError(f"Unsupported dataset key: {dataset}")

    def get_empirical_data(self, force_reload: bool = False) -> Dict[str, Optional[pd.DataFrame]]:
        """Return only observed rows, including on cache hits and injected sources."""
        from .empirical.data_loader import load_empirical_calibration_data, observed_rows

        if not self._empirical_data or force_reload:
            self._empirical_data = load_empirical_calibration_data() or {}
        return {key: observed_rows(frame) for key, frame in self._empirical_data.items()}

    def get_bacteria_list(self, force_reload: bool = False) -> list:
        """Get cached bacteria list extracted from CSV headers."""
        if self._bacteria_list is None or force_reload:
            sim_data = self.get_simulation_data()
            if sim_data is not None:
                self._bacteria_list = extract_bacteria_list_from_csv(sim_data)
                logger.info(f"Extracted {len(self._bacteria_list)} bacteria from CSV headers")
        
        return self._bacteria_list or []
    
    def get_drug_list(self, force_reload: bool = False) -> list:
        """Get cached drug list extracted from CSV headers."""
        if self._drug_list is None or force_reload:
            sim_data = self.get_simulation_data()
            if sim_data is not None:
                self._drug_list = extract_drug_list_from_csv(sim_data)
                logger.info(f"Extracted {len(self._drug_list)} drugs from CSV headers")
        
        return self._drug_list or []
    
    def get_resistance_mechanisms(self, force_reload: bool = False) -> list:
        """Get cached resistance mechanisms extracted from CSV headers.""" 
        if self._resistance_mechanisms is None or force_reload:
            sim_data = self.get_simulation_data()
            if sim_data is not None:
                self._resistance_mechanisms = extract_resistance_mechanisms_from_csv(sim_data)
                logger.info(f"Extracted {len(self._resistance_mechanisms)} resistance mechanisms")
        
        return self._resistance_mechanisms or []
    
    def clear_cache(self):
        """Clear all cached data to free memory."""
        self._simulation_data = None
        self._preprocessed_data = None
        self._empirical_data = {}
        self._bacteria_list = None
        self._drug_list = None
        self._resistance_mechanisms = None
        self._simulation_csv_path = None
        self._simulation_context = None
        self._preprocessed_context = None
        self._load_options = {
            'use_column_subset': True,
            'include_detail_plots': False,
            'enabled_detail_plots': None,
        }
        self._plot_config = None
        self._preprocess_options = {}
        logger.info("DataCache cleared")

    def get_simulation_csv_path(self) -> Optional[Path]:
        """Return the on-disk path of the cached simulation CSV, if available."""
        return self._simulation_csv_path

    def get_simulation_source_fingerprint(self) -> Optional[dict]:
        """Return the source attributes validated for the cached raw frame."""
        if self._simulation_context is None:
            return None
        return self._simulation_context["source"].copy()

# Global cache instance
_cache = DataCache()

def get_cache() -> DataCache:
    """Get the global data cache instance."""
    return _cache


_node_cache = ContextVar("amr_node_cache", default=None)


@contextmanager
def node_cache_directory(directory: Path):
    """Route all disk caches in this node analysis to the runner's cache root."""
    if any(path.is_symlink() for path in directory.rglob("*")):
        raise ValueError("The job-owned analysis cache cannot contain symlinks")
    token = _node_cache.set(directory)
    try:
        yield
    finally:
        _node_cache.reset(token)


def _disk_cache_config() -> DataConfig:
    config = DataConfig()
    directory = _node_cache.get()
    if directory is not None:
        config.parquet_cache_path = directory
    return config


def _resolve_parquet_cache_path(csv_path: Path, configured_path: Optional[Path]) -> Path:
    """Determine the on-disk path to use for the parquet cache."""
    if configured_path is None:
        return csv_path.with_suffix('.parquet')

    resolved = Path(configured_path)
    if resolved.exists() and resolved.is_dir():
        return resolved / f"{csv_path.stem}.parquet"

    if resolved.suffix.lower() in {'.parquet', '.pq'}:
        return resolved

    return resolved / f"{csv_path.stem}.parquet"


def _read_parquet_cache(
    parquet_path: Path,
    *,
    context: Dict[str, Any],
) -> Optional[pd.DataFrame]:
    """Read provenance and values from the same opened cache artifact."""
    import time as _time
    _t_start = _time.time()
    try:
        with Path(parquet_path).open('rb') as cache_file:
            if not cache_matches(cache_file, context):
                return None
            if is_polars_available():
                try:
                    import polars as pl
                    cache_file.seek(0)
                    polars_df = pl.read_parquet(cache_file)
                    return polars_df.to_pandas()
                except Exception as exc:
                    logger.warning("Polars parquet read failed, trying pandas: %s", exc)
            cache_file.seek(0)
            df = pd.read_parquet(cache_file)
    except ImportError as exc:
        logger.warning("Parquet cache unavailable; install pyarrow or fastparquet to enable it: %s", exc)
        return None
    except FileNotFoundError:
        return None
    except Exception as exc:
        logger.warning("Failed to read parquet cache %s: %s", parquet_path, exc)
        return None

    print(f"[TIME] Parquet cache read took {_time.time() - _t_start:.1f}s")
    logger.info("Loaded %s rows from parquet cache %s", len(df), parquet_path)
    return df


def _write_parquet_cache(
    df: pd.DataFrame,
    parquet_path: Optional[Path],
    compression: Optional[str],
    *,
    context: Dict[str, Any],
) -> None:
    """Publish an optional cache atomically; cache failures never fail a load."""
    if parquet_path is None:
        return
    if write_cache(df, parquet_path, context, compression=compression or None):
        logger.info("Wrote parquet cache to %s", parquet_path)

def load_simulation_data(
    csv_file: str,
    use_column_subset: bool = True,
    include_detail_plots: bool = False,
    enabled_detail_plots: Optional[List[str]] = None,
    force_reload: bool = False,
    *,
    _verified_projection: Optional[tuple[dict, str]] = None,
) -> Optional[pd.DataFrame]:
    """
    Load simulation data from CSV file with optional column subsetting.
    
    With column selection enabled, pandas reads the subset needed for
    grouped figures, calibration and any requested detail plots. Full
    reads try Polars first and can fall back to pandas.

    Args:
        csv_file: Path to the simulation summary CSV file
        use_column_subset: If True, only load columns needed for grouped plots + calibration
        include_detail_plots: DEPRECATED - use enabled_detail_plots instead
        enabled_detail_plots: List of specific detail plot names to include columns for
        
    Returns:
        DataFrame with simulation data or None if loading failed
    """
    data_cfg = _disk_cache_config()
    csv_path = Path(csv_file).resolve()

    if not csv_path.exists():
        logger.error(f"CSV file not found: {csv_file}")
        print(f"Error: {csv_file} not found. Run the Rust simulation first.")
        return None

    fingerprint = source_fingerprint(csv_path)

    parquet_path: Optional[Path] = None
    parquet_compression = getattr(data_cfg, 'parquet_cache_compression', 'snappy')
    configured_cache_path = getattr(data_cfg, 'parquet_cache_path', None)
    if configured_cache_path is not None and not isinstance(configured_cache_path, Path):
        configured_cache_path = Path(configured_cache_path)

    # Determine which columns to load
    all_columns = get_csv_columns(csv_path)
    usecols: Optional[List[str]] = None
    # Use column subset if enabled and we're not falling back to loading everything
    should_subset = use_column_subset and not (include_detail_plots and not enabled_detail_plots)
    projection_digest = None
    if should_subset:
        if _verified_projection is not None and _verified_projection[0] == fingerprint:
            projection_digest = _verified_projection[1]
        try:
            usecols = _requested_source_columns(
                all_columns,
                use_column_subset=use_column_subset,
                include_detail_plots=include_detail_plots,
                enabled_detail_plots=enabled_detail_plots,
                omit_hospital_sums=projection_digest is not None,
            )
            print(f"[MEMORY] {estimate_memory_savings(len(all_columns), len(usecols))}")
        except Exception as e:
            logger.warning(f"Could not determine column subset, loading all: {e}")
            usecols = None

    selected_columns = usecols if usecols is not None else all_columns
    context = cache_context(
        fingerprint,
        'raw',
        {
            'use_column_subset': bool(use_column_subset),
            'include_detail_plots': bool(include_detail_plots),
            'enabled_detail_plots': sorted(enabled_detail_plots or []),
            'selected_columns': selected_columns,
            **_cache_identity(fingerprint, projection_digest),
        },
    )

    if getattr(data_cfg, 'enable_parquet_cache', False):
        # Use a different cache file for subsetted vs full data
        cache_suffix = ".subset" if usecols else ""
        parquet_path = _resolve_parquet_cache_path(csv_path, configured_cache_path)
        if usecols:
            parquet_path = parquet_path.with_suffix(f'{cache_suffix}.parquet')
        
        if not force_reload:
            cache_df = _read_parquet_cache(parquet_path, context=context)
            if cache_df is not None and set(selected_columns).issubset(cache_df.columns):
                assert_source_unchanged(csv_path, fingerprint)
                return cache_df

    # Preserve the exact requested projection on subset reads.
    if is_polars_available() and usecols is None:
        try:
            polars_df = load_csv_with_polars(csv_path)
            if polars_df is not None:
                # Free up memory before conversion
                gc.collect()
                df = polars_to_pandas(polars_df)
                # Release polars dataframe explicitly
                del polars_df
                gc.collect()
                if df is not None:
                    df = downcast_floats(df)
                    assert_source_unchanged(csv_path, fingerprint)
                    _write_parquet_cache(
                        df, parquet_path, parquet_compression, context=context
                    )
                    assert_source_unchanged(csv_path, fingerprint)
                    return df
        except MemoryError:
            logger.warning("Polars ran out of memory during a full read. Retrying with pandas.")
            gc.collect()
        except SourceChangedError:
            raise
        except Exception as e:
            logger.warning(f"Polars load failed, falling back to pandas: {e}")
            gc.collect()
    
    # Pandas with column subsetting for memory efficiency
    try:
        print(f"[MEMORY] Loading CSV with pandas (usecols={len(usecols) if usecols else 'all'} columns)...")
        if usecols:
            df = _read_simulation_subset(csv_path, usecols, downcast=True)
        else:
            df = pd.read_csv(csv_file, usecols=usecols)
        logger.info(f"Loaded {len(df)} time steps, {len(df.columns)} columns from {csv_file}")
        print(f"Loaded {len(df)} time steps × {len(df.columns)} columns")
        # pandas never parses float32. Those columns were downcast while the
        # parallel reader assembled them. Report them as downcast_floats does.
        converted = sum(dtype == np.float32 for dtype in df.dtypes)
        if converted:
            after = _frame_bytes(df)
            before = after + 4 * len(df) * converted
            print(f"[MEMORY] Downcasted {converted} float columns: "
                  f"{before / 1024**2:.0f}MB -> {after / 1024**2:.0f}MB")
        df = downcast_floats(df)
        assert_source_unchanged(csv_path, fingerprint)
        batch = _batch_frames.get()
        retained = (batch is not None and not force_reload and parquet_path is not None
                    and batch.retain(df, context, projection_digest, cache_path=configured_cache_path))
        if not retained or batch.persist:
            _write_parquet_cache(df, parquet_path, parquet_compression, context=context)
        assert_source_unchanged(csv_path, fingerprint)
        return df

    except MemoryError as mem_err:
        logger.error(f"Out of memory loading {csv_file}: {mem_err}")
        print(f"\n[ERROR] OUT OF MEMORY loading CSV!")
        print("The file is too large for available RAM.")
        print("Close other applications or retry this CSV on a machine with more available memory.")
        gc.collect()
        return None

    except SourceChangedError:
        raise

    except Exception as e:
        logger.error(f"Error loading {csv_file}: {e}")
        print(f"Error loading {csv_file}: {e}")
        return None

def safe_divide(numerator, denominator, default=np.nan):
    """Safe division avoiding division by zero while suppressing runtime warnings."""
    numerator_arr = np.asarray(numerator, dtype=float)
    denominator_arr = np.asarray(denominator, dtype=float)
    result = np.full_like(numerator_arr, default, dtype=float)

    with np.errstate(divide='ignore', invalid='ignore'):
        np.divide(numerator_arr, denominator_arr, out=result, where=denominator_arr != 0)

    return result

def _join_new_columns(df: pd.DataFrame, columns: Dict[str, Any]) -> pd.DataFrame:
    """Join a small batch of derived columns without fragmenting the frame."""
    if not columns:
        return df

    new_frame = pd.DataFrame(columns, index=df.index)
    result = df.join(new_frame)
    # Free intermediate frame
    del new_frame
    gc.collect()
    return result

def preprocess_data(
    df: pd.DataFrame,
    *,
    enable_microbiome_aggregates: bool = True,
) -> pd.DataFrame:
    """
    Add calculated columns and prepare data for analysis.
    
    Uses Polars when available and falls back to pandas.
    
    Args:
        df: Raw simulation data DataFrame
        enable_microbiome_aggregates: Whether to derive high-memory microbiome acquisition/clearance totals
        
    Returns:
        DataFrame with additional calculated columns
    """
    import time as _time
    # This function is also public and can be called without DataCache.
    check_run_rows(df)
    _preprocess_start = _time.time()
    logger.info("Starting data preprocessing")
    print(f"[TIME] Preprocessing started at {_time.strftime('%H:%M:%S')}")
    
    # Prefer the vectorized path when Polars is available.
    if is_polars_available():
        try:
            import polars as pl
            print(f"[TIME] Converting pandas->polars...")
            _t = _time.time()
            # Convert pandas to polars
            polars_df = pl.from_pandas(df)
            print(f"[TIME] pandas->polars took {_time.time() - _t:.1f}s")
            # Preprocess with Polars
            print(f"[TIME] Running Polars preprocessing...")
            _t = _time.time()
            polars_result = preprocess_with_polars(polars_df, enable_microbiome_aggregates)
            print(f"[TIME] Polars preprocess took {_time.time() - _t:.1f}s")
            # Free polars_df to make room for conversion
            del polars_df
            gc.collect()
            # Convert back to pandas
            print(f"[TIME] Converting polars->pandas...")
            _t = _time.time()
            result_df = polars_to_pandas(polars_result)
            print(f"[TIME] polars->pandas took {_time.time() - _t:.1f}s")
            # Free polars_result
            del polars_result
            gc.collect()
            if result_df is not None:
                logger.info("Preprocessing completed with Polars optimization")
                print(f"[TIME] Total preprocessing: {_time.time() - _preprocess_start:.1f}s (Polars)")
                return result_df
        except MemoryError:
            logger.warning("Polars preprocessing ran out of memory, falling back to pandas")
            print("[WARN] Polars ran out of memory, falling back to pandas")
            gc.collect()
        except Exception as e:
            logger.warning(f"Polars preprocessing failed, falling back to pandas: {e}")
            print(f"[WARN] Polars failed: {e}, falling back to pandas")
            gc.collect()
    else:
        print("[WARN] Polars not available, using pandas (slower)")
    
    # Fallback to pandas preprocessing
    logger.info("Using pandas preprocessing")
    print(f"[TIME] Using pandas preprocessing (this may take a while)...")
    
    # Age group proportions
    if 'num_age_0_5' in df.columns and 'total_population' in df.columns:
        df['prop_age_0_5'] = safe_divide(df['num_age_0_5'], df['total_population'])
        df['prop_age_6_14'] = safe_divide(df['num_age_6_14'], df['total_population'])
        df['prop_age_15_49'] = safe_divide(df['num_age_15_49'], df['total_population'])
        df['prop_age_50_79'] = safe_divide(df['num_age_50_79'], df['total_population'])
        df['prop_age_80plus'] = safe_divide(df['num_age_80plus'], df['total_population'])
        
    # Proportion of currently infected who are on drug
    if 'currently_infected_and_on_drug_count' in df.columns and 'total_currently_infected' in df.columns:
        df['infected_and_on_drug_proportion'] = safe_divide(
            df['currently_infected_and_on_drug_count'], 
            df['total_currently_infected']
        )
        
    # Calculate rolling past-year newly infected proportion
    if 'newly_infected_past_year' in df.columns and 'total_population' in df.columns:
        df['newly_infected_past_year_proportion'] = safe_divide(
            df['newly_infected_past_year'],
            df['total_population']
        )
        
    # Calculate rolling past-year death proportions
    death_year_cols = [
        ('deaths_past_year', 'deaths_past_year_proportion'),
        ('deaths_background_past_year', 'deaths_background_past_year_proportion'),
        ('deaths_sepsis_past_year', 'deaths_sepsis_past_year_proportion'),
        ('deaths_infection_non_sepsis_past_year', 'deaths_infection_non_sepsis_past_year_proportion'),
        ('deaths_drug_toxicity_past_year', 'deaths_drug_toxicity_past_year_proportion')
    ]
    
    for death_col, prop_col in death_year_cols:
        if death_col in df.columns and 'total_population' in df.columns:
            df[prop_col] = safe_divide(df[death_col], df['total_population'])

    # Convert time step to years
    df['time_in_years'] = df['time_step'] / 365
    
    # Calculate basic proportions
    df['infection_proportion'] = safe_divide(df['total_currently_infected'], df['total_population'])
    df['death_proportion'] = safe_divide(df['total_deaths'], df['total_population'])
    
    # Figure 1d uses a descriptive ratio. Subtract MDR-TB counts only when
    # all three fields exist. The two totals cover different organism sets.
    tb_slug = "mdr_mycobacterium_tuberculosis"
    tb_infected_col = f"{tb_slug}_currently_infected"
    tb_res_carrier_col = f"{tb_slug}_resistant_infected_carrier_count"
    tb_res_non_carrier_col = f"{tb_slug}_resistant_infected_non_carrier_count"
    
    # Calculate TB-excluded totals
    if all(col in df.columns for col in [tb_infected_col, tb_res_carrier_col, tb_res_non_carrier_col]):
        tb_infected = df[tb_infected_col].fillna(0)
        tb_resistant = df[tb_res_carrier_col].fillna(0) + df[tb_res_non_carrier_col].fillna(0)
        infected_excl_tb = df['total_currently_infected'] - tb_infected
        resistance_excl_tb = df['total_with_resistance'] - tb_resistant
        df['resistance_among_infected'] = safe_divide(resistance_excl_tb, infected_excl_tb)
        logger.info("Calculated resistance_among_infected with MDR-TB counts subtracted")
    else:
        # Fallback to original calculation if TB columns not found
        df['resistance_among_infected'] = safe_divide(df['total_with_resistance'], df['total_currently_infected'])
    
    # Calculate infection duration proportions
    df['infected_10_days_proportion'] = safe_divide(df['infected_10_days_count'], df['total_currently_infected'])
    df['infected_21_days_proportion'] = safe_divide(df['infected_21_days_count'], df['total_currently_infected'])
    
    # Calculate sepsis proportion among infected
    if 'number_with_sepsis' in df.columns:
        df['sepsis_among_infected_proportion'] = safe_divide(
            df['number_with_sepsis'], 
            df['total_currently_infected']
        )

    # Derive carrier vs non-carrier infection metrics for each bacteria
    carrier_suffix = '_infected_carrier_count'
    for carrier_col in [col for col in df.columns if col.endswith(carrier_suffix)]:
        slug = carrier_col[:-len(carrier_suffix)]
        non_carrier_col = f"{slug}_infected_non_carrier_count"
        res_carrier_col = f"{slug}_resistant_infected_carrier_count"
        res_non_carrier_col = f"{slug}_resistant_infected_non_carrier_count"

        if not all(col in df.columns for col in [non_carrier_col, res_carrier_col, res_non_carrier_col]):
            logger.debug(
                "Skipping derived carrier metrics for %s due to missing columns", slug
            )
            continue

        carrier_total = df[carrier_col] + df[non_carrier_col]
        carrier_columns = {
            f"{slug}_carrier_share": safe_divide(df[carrier_col], carrier_total, default=np.nan),
            f"{slug}_carrier_resistance_rate": safe_divide(df[res_carrier_col], df[carrier_col], default=np.nan),
            f"{slug}_non_carrier_resistance_rate": safe_divide(df[res_non_carrier_col], df[non_carrier_col], default=np.nan),
        }
        df = _join_new_columns(df, carrier_columns)

    # Derive resistant microbiome shares and resistant infection shares for comparison plots
    resistant_microbiome_suffix = '_presence_microbiome_resistant'
    base_microbiome_suffix = '_presence_microbiome'
    resistant_columns = [col for col in df.columns if col.endswith(resistant_microbiome_suffix)]

    for resistant_col in resistant_columns:
        slug = resistant_col[:-len(resistant_microbiome_suffix)]
        base_col = f"{slug}{base_microbiome_suffix}"
        infected_carrier_col = f"{slug}_infected_carrier_count"
        infected_non_carrier_col = f"{slug}_infected_non_carrier_count"
        resistant_infected_carrier_col = f"{slug}_resistant_infected_carrier_count"
        resistant_infected_non_carrier_col = f"{slug}_resistant_infected_non_carrier_count"

        if base_col not in df.columns:
            logger.debug("Skipping resistant microbiome share for %s; missing base presence column", slug)
            continue

        carriers_total = df[base_col].astype(float)
        resistant_carriers = df[resistant_col].astype(float)
        micro_share = safe_divide(resistant_carriers.to_numpy(), carriers_total.to_numpy(), default=np.nan)

        # Require infection counts to compute resistant infection share; skip if any missing
        missing_infection_columns = [col for col in [infected_carrier_col, infected_non_carrier_col,
                                                     resistant_infected_carrier_col, resistant_infected_non_carrier_col]
                                     if col not in df.columns]
        if missing_infection_columns:
            logger.debug("Skipping resistant infection share for %s; missing columns %s", slug, missing_infection_columns)
            resistant_columns_dict = {
                f"{slug}_resistant_microbiome_share": micro_share,
            }
            df = _join_new_columns(df, resistant_columns_dict)
            continue

        infected_total = (df[infected_carrier_col].astype(float) + df[infected_non_carrier_col].astype(float)).to_numpy()
        resistant_infected_total = (df[resistant_infected_carrier_col].astype(float) +
                                    df[resistant_infected_non_carrier_col].astype(float)).to_numpy()
        infection_share = safe_divide(resistant_infected_total, infected_total, default=np.nan)
        resistant_columns_dict = {
            f"{slug}_resistant_microbiome_share": micro_share,
            f"{slug}_resistant_infection_share": infection_share,
        }
        df = _join_new_columns(df, resistant_columns_dict)
    
    # Derive carriage duration distribution proportions for each bacteria
    duration_labels = ["0_29", "30_89", "90_179", "180_359", "360_plus"]
    duration_prefix = "_carriage_duration_days_"
    base_suffix = f"{duration_prefix}{duration_labels[0]}"
    duration_base_columns = [col for col in df.columns if col.endswith(base_suffix)]

    for base_col in duration_base_columns:
        slug = base_col[:-len(base_suffix)]
        duration_cols = [f"{slug}{duration_prefix}{label}" for label in duration_labels]

        if not all(col in df.columns for col in duration_cols):
            logger.debug("Skipping carriage duration derivation for %s due to missing columns", slug)
            continue

        total_col = f"{slug}_carriage_duration_total"
        total_counts = df[duration_cols].sum(axis=1)
        duration_columns = {total_col: total_counts}
        for label, col_name in zip(duration_labels, duration_cols):
            share_col = f"{slug}_carriage_duration_share_{label}"
            duration_columns[share_col] = safe_divide(df[col_name], total_counts, default=np.nan)

        df = _join_new_columns(df, duration_columns)

    # Calculate death cause proportions (if available)
    death_cause_props = [
        ('deaths_background', 'prop_deaths_background'),
        ('deaths_sepsis', 'prop_deaths_sepsis'),
        (
            'deaths_infection_non_sepsis',
            'prop_deaths_infection_non_sepsis',
        ),
        ('deaths_drug_toxicity', 'prop_deaths_drug_toxicity'),
    ]
    if all(col in df.columns for col, _ in death_cause_props):
        denominator = df['total_deaths'] if 'total_deaths' in df.columns else df[
            [col for col, _ in death_cause_props]
        ].sum(axis=1)
        death_prop_cols = {}
        for col, prop in death_cause_props:
            death_prop_cols[prop] = safe_divide(df[col], denominator)

        if death_prop_cols:
            df = _join_new_columns(df, death_prop_cols)
    
    if enable_microbiome_aggregates:
        # Derive microbiome acquisition metrics by antibiotic exposure
        on_suffix = '_microbiome_acquisitions_on_drug'
        off_suffix = '_microbiome_acquisitions_off_drug'
        on_columns = [col for col in df.columns if col.endswith(on_suffix)]

        if on_columns:
            off_columns = [f"{col[:-len(on_suffix)]}{off_suffix}" for col in on_columns]
            missing_off = [col for col in off_columns if col not in df.columns]
            if missing_off:
                logger.warning("Missing matching off-drug acquisition columns: %s", missing_off)

            total_population = df['total_population'] if 'total_population' in df.columns else None

            for on_col in on_columns:
                slug = on_col[:-len(on_suffix)]
                off_col = f"{slug}{off_suffix}"
                if off_col not in df.columns:
                    continue

                total_col = f"{slug}_microbiome_acquisitions_total"
                share_on_col = f"{slug}_microbiome_acquisitions_share_on_drug"
                share_off_col = f"{slug}_microbiome_acquisitions_share_off_drug"

                total_values = df[on_col] + df[off_col]
                acquisition_cols = {
                    total_col: total_values,
                    share_on_col: safe_divide(df[on_col], total_values, default=np.nan),
                    share_off_col: safe_divide(df[off_col], total_values, default=np.nan),
                }

                if total_population is not None:
                    on_rate = safe_divide(df[on_col], total_population, default=0) * 1e5
                    off_rate = safe_divide(df[off_col], total_population, default=0) * 1e5
                    total_rate = safe_divide(total_values, total_population, default=0) * 1e5

                    acquisition_cols[f"{slug}_microbiome_acquisitions_on_drug_per_100k"] = on_rate
                    acquisition_cols[f"{slug}_microbiome_acquisitions_off_drug_per_100k"] = off_rate
                    acquisition_cols[f"{slug}_microbiome_acquisitions_total_per_100k"] = total_rate

                df = _join_new_columns(df, acquisition_cols)

            # Aggregate totals across bacteria for quick access
            acquisition_totals = {
                'microbiome_acquisitions_on_drug_all_bacteria': df[on_columns].sum(axis=1)
            }
            matching_off_cols = [col for col in off_columns if col in df.columns]
            if matching_off_cols:
                acquisition_totals['microbiome_acquisitions_off_drug_all_bacteria'] = df[matching_off_cols].sum(axis=1)
                acquisition_totals['microbiome_acquisitions_total_all_bacteria'] = (
                    acquisition_totals['microbiome_acquisitions_on_drug_all_bacteria'] +
                    acquisition_totals['microbiome_acquisitions_off_drug_all_bacteria']
                )

                if total_population is not None:
                    acquisition_totals['microbiome_acquisitions_on_drug_per_100k_population'] = safe_divide(acquisition_totals['microbiome_acquisitions_on_drug_all_bacteria'], total_population, default=0) * 1e5
                    acquisition_totals['microbiome_acquisitions_off_drug_per_100k_population'] = safe_divide(acquisition_totals['microbiome_acquisitions_off_drug_all_bacteria'], total_population, default=0) * 1e5
                    acquisition_totals['microbiome_acquisitions_total_per_100k_population'] = safe_divide(acquisition_totals['microbiome_acquisitions_total_all_bacteria'], total_population, default=0) * 1e5

            df = _join_new_columns(df, acquisition_totals)

        clr_on_suffix = '_microbiome_clearances_on_drug'
        clr_off_suffix = '_microbiome_clearances_off_drug'
        clr_on_columns = [col for col in df.columns if col.endswith(clr_on_suffix)]

        if clr_on_columns:
            clr_off_columns = [f"{col[:-len(clr_on_suffix)]}{clr_off_suffix}" for col in clr_on_columns]
            missing_clr_off = [col for col in clr_off_columns if col not in df.columns]
            if missing_clr_off:
                logger.warning("Missing matching off-drug clearance columns: %s", missing_clr_off)

            total_population = df['total_population'] if 'total_population' in df.columns else None

            for clr_on_col in clr_on_columns:
                slug = clr_on_col[:-len(clr_on_suffix)]
                clr_off_col = f"{slug}{clr_off_suffix}"
                if clr_off_col not in df.columns:
                    continue

                total_col = f"{slug}_microbiome_clearances_total"
                share_on_col = f"{slug}_microbiome_clearances_share_on_drug"
                share_off_col = f"{slug}_microbiome_clearances_share_off_drug"

                total_values = df[clr_on_col] + df[clr_off_col]
                clearance_cols = {
                    total_col: total_values,
                    share_on_col: safe_divide(df[clr_on_col], total_values, default=np.nan),
                    share_off_col: safe_divide(df[clr_off_col], total_values, default=np.nan),
                }

                if total_population is not None:
                    on_rate = safe_divide(df[clr_on_col], total_population, default=0) * 1e5
                    off_rate = safe_divide(df[clr_off_col], total_population, default=0) * 1e5
                    total_rate = safe_divide(total_values, total_population, default=0) * 1e5

                    clearance_cols[f"{slug}_microbiome_clearances_on_drug_per_100k"] = on_rate
                    clearance_cols[f"{slug}_microbiome_clearances_off_drug_per_100k"] = off_rate
                    clearance_cols[f"{slug}_microbiome_clearances_total_per_100k"] = total_rate

                df = _join_new_columns(df, clearance_cols)

            aggregate_clearance_cols = {
                'microbiome_clearances_on_drug_all_bacteria': df[clr_on_columns].sum(axis=1)
            }
            matching_clr_off_cols = [col for col in clr_off_columns if col in df.columns]
            if matching_clr_off_cols:
                aggregate_clearance_cols['microbiome_clearances_off_drug_all_bacteria'] = df[matching_clr_off_cols].sum(axis=1)

                aggregate_clearance_cols['microbiome_clearances_total_all_bacteria'] = (
                    aggregate_clearance_cols['microbiome_clearances_on_drug_all_bacteria'] +
                    aggregate_clearance_cols['microbiome_clearances_off_drug_all_bacteria']
                )

                if total_population is not None:
                    aggregate_clearance_cols['microbiome_clearances_on_drug_per_100k_population'] = safe_divide(aggregate_clearance_cols['microbiome_clearances_on_drug_all_bacteria'], total_population, default=0) * 1e5
                    aggregate_clearance_cols['microbiome_clearances_off_drug_per_100k_population'] = safe_divide(aggregate_clearance_cols['microbiome_clearances_off_drug_all_bacteria'], total_population, default=0) * 1e5
                    aggregate_clearance_cols['microbiome_clearances_total_per_100k_population'] = safe_divide(aggregate_clearance_cols['microbiome_clearances_total_all_bacteria'], total_population, default=0) * 1e5

            df = _join_new_columns(df, aggregate_clearance_cols)
    else:
        logger.debug("Skipping microbiome acquisition and clearance aggregates per configuration")

    # Derive annual infection incidence split by carriage status for each bacteria
    carrier_inc_suffix = '_newly_infected_carrier'
    non_carrier_inc_suffix = '_newly_infected_non_carrier'
    carrier_inc_columns = [col for col in df.columns if col.endswith(carrier_inc_suffix)]

    if carrier_inc_columns:
        total_population_series = df['total_population'] if 'total_population' in df.columns else None

        for carrier_col in carrier_inc_columns:
            slug = carrier_col[:-len(carrier_inc_suffix)]
            non_carrier_col = f"{slug}{non_carrier_inc_suffix}"
            presence_col = f"{slug}_presence_microbiome"

            if non_carrier_col not in df.columns:
                logger.debug("Skipping carrier incidence derivation for %s due to missing non-carrier column", slug)
                continue
            if presence_col not in df.columns:
                logger.debug("Skipping carrier incidence derivation for %s due to missing presence column", slug)
                continue

            carrier_rolling = df[carrier_col].rolling(window=365, min_periods=1).sum()
            non_carrier_rolling = df[non_carrier_col].rolling(window=365, min_periods=1).sum()
            total_rolling = carrier_rolling + non_carrier_rolling

            incidence_cols = {
                f"{slug}_newly_infected_carrier_rolling_year": carrier_rolling,
                f"{slug}_newly_infected_non_carrier_rolling_year": non_carrier_rolling,
                f"{slug}_new_infection_share_from_carriers": safe_divide(carrier_rolling, total_rolling, default=np.nan),
            }

            if total_population_series is not None:
                carriers_population = df[presence_col].astype(float)
                non_carrier_population = (total_population_series.astype(float) - carriers_population).clip(lower=0)

                carrier_rate = safe_divide(carrier_rolling, carriers_population, default=np.nan) * 1e5
                non_carrier_rate = safe_divide(non_carrier_rolling, non_carrier_population, default=np.nan) * 1e5

                incidence_cols[f"{slug}_newly_infected_carrier_per_100k_carriers"] = carrier_rate
                incidence_cols[f"{slug}_newly_infected_non_carrier_per_100k_non_carriers"] = non_carrier_rate

            df = _join_new_columns(df, incidence_cols)

    logger.info(f"Data preprocessing complete. Shape: {df.shape}")
    return df

def extract_bacteria_list_from_csv(df: pd.DataFrame) -> list:
    """
    Dynamically extract the list of bacteria from CSV column headers.
    This replaces hardcoded bacteria lists and automatically adapts to any BACTERIA_LIST configuration.
    """
    bacteria_list = []
    for col in df.columns:
        if col.endswith('_currently_infected'):
            bacteria_name = col.replace('_currently_infected', '')
            bacteria_list.append(bacteria_name)
    
    bacteria_list.sort()  # For consistent ordering
    return bacteria_list

def extract_drug_list_from_csv(df: pd.DataFrame) -> list:
    """
    Dynamically extract the list of drugs from CSV column headers.
    """
    drugs = []
    for col in df.columns:
        if col.endswith('_currently_on_drug'):
            drug_name = col.replace('_currently_on_drug', '')
            drugs.append(drug_name)
    
    drugs.sort()  # For consistent ordering
    return drugs

def extract_resistance_mechanisms_from_csv(df: pd.DataFrame) -> list:
    """
    Dynamically extract resistance mechanisms from CSV column headers.
    """
    # Shared with the plotting helper so both report the same mechanism names.
    from .utils import extract_resistance_mechanisms_from_headers

    return extract_resistance_mechanisms_from_headers(df.columns)
