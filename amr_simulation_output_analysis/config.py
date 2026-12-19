#!/usr/bin/env python3
"""Settings for standalone plots and Job Runner analysis.

The v3 Full CSV has 64,704 columns. The loader selects columns for grouped
figures, calibration and the requested detail plots. Memory use depends on
the chosen plots, row count and data types. A plot can be unavailable even
when its compatibility columns exist in the CSV.

Job Runner passes its own paths and selection through PlotConfig.for_node.
The standalone CLI takes --simulation-csv and adds STANDALONE_DETAIL_PLOTS
to the enabled defaults below. See docs/V3_REPORTS.md for interpretation.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Tuple, Optional
from pathlib import Path

STANDALONE_DETAIL_PLOTS = (
    "carrier_infection_share",
    "carriage_duration_distribution",
    "microbiome_resistance_microbiome_vs_infection",
)


@dataclass
class PlotConfig:
    """Configuration for individual plot types and categories."""
    
    # Main plot category controls
    grouped_plots: bool = True    # Grouped figures 1–12
    grouped_microbiome_acquisition_panel: bool = False  # Toggle grouped Figure 3 microbiome acquisition panel
    
    # Regional and infection detail plots
    drug_failure_rate_by_bacteria_region: bool = False
    incidence_of_infection: bool = True
    death_rate_by_bacteria_region: bool = False
    population_mortality_by_bacteria_region: bool = False
    death_rate_by_region: bool = True 
    age_distribution_by_region: bool = False
    death_rate_by_syndrome_region: bool = False
    infection_resolution_by_bacteria: bool = False  # Uses existing columns
    death_rate_by_bacteria: bool = False 
    
    # Additional detailed plots
    incidence_of_infection_hospital: bool = False
    proportion_of_people_taking_each_drug: bool = False  # Uses existing columns
    proportion_of_people_infected_with_each_bacteria: bool = False  # Uses existing
    mean_activity_r_by_bacteria: bool = False  # Uses existing columns
    proportion_of_population_with_microbiome_presence_bacteria: bool = False
    microbiome_acquisition_on_off_drug: bool = False
    microbiome_clearance_on_off_drug: bool = False
    proportion_of_microbiome_presence_with_resistance_by_drug: bool = False
    microbiome_resistance_microbiome_vs_infection: bool = False
    carrier_infection_share: bool = False
    carrier_vs_non_carrier_incidence: bool = False
    carriage_duration_distribution: bool = False
    proportion_share_among_drug_users: bool = False
    distribution_drug_use_by_bacteria: bool = False
    syndrome_distribution_by_bacteria: bool = False
    age_specific_death_rate_by_region: bool = False
    
    # Organism-by-drug and mechanism plots can require many extra columns.
    mean_mic_by_drug_for_each_bacteria: bool = False
    for_each_bacteria_and_each_drug_proportion_of_infected_people_with_mic_lt_2: bool = False
    drug_score_analysis_by_bacteria: bool = False
    drug_score_summary: bool = False
    mean_any_r_by_drug_for_each_bacteria: bool = False
    mean_any_r_by_drug_for_each_bacteria_hospital: bool = False
    resistance_mechanism_by_bacteria: bool = False
    source_of_new_resistance_by_drug_bacteria: bool = False
    proportion_of_people_with_any_resistance_by_drug_for_each_bacteria: bool = False
    global_antibiotic_activity: bool = False  # GAA = Σ_drugs potency×(1−mean_any_r) for each bacterium over time

    # --- OTHER DETAIL PLOTS ---
    clinical_guideline_analysis: bool = False  # Clinical appropriateness analysis
    resistance_benchmark_bar_charts: bool = False

    # Empirical data display options
    show_synthetic_fallback_data: bool = False  # Compatibility field. V3 does not generate overlays.
    show_empirical_source_attribution: bool = True  # Whether to show data source info boxes
    
    # Individual plot controls - DISABLED since they're included in grouped figures
    basic_plots: bool = False  # Proportion, duration, sepsis plots (redundant with grouped figures)
    infection_duration: bool = False  # Included in grouped figures
    sepsis_among_infected: bool = False  # Included in grouped figures
    death_causes: bool = False  # Included in grouped figures  
    resistance_among_infected: bool = False  # Included in grouped figures

    # Use organism and drug identifiers as written in the source columns.
    include_bacteria: Optional[List[str]] = None
    include_drugs: Optional[List[str]] = None

    # Policy 0 is the v3 baseline. Set None to show all policies in an older CSV.
    policies_to_plot: Optional[List[int]] = field(default_factory=lambda: [0, 1, 2, 3, 4])

    # Output settings
    output_dir: Path = field(default_factory=lambda: Path("output_graphs"))
    figure_format: str = "png"
    dpi: int = 150  # Reduced from 300 to lower memory usage (use 300 for publication quality)
    show_plots: bool = False  # Whether to display plots interactively
    empirical_overlay: bool = True  # Whether to show empirical data overlays
    simulation_run_id: Optional[str] = None  # Derived from simulation CSV filename
    
    # Retained for callers that construct configurations from older settings.
    # The loader selects columns and converts float64 fields independently.
    low_memory_mode: bool = True
    gc_after_each_figure: bool = True
    max_figures_before_gc: int = 1
    drop_raw_data_after_preprocess: bool = True  # Free raw CSV data after preprocessing
    use_float32: bool = True  # Compatibility field
    
    # Smoothing and styling
    smoothing_window_days: int = 365  
    smoothing_window: int = 365  # Alias for smoothing_window_days
    drug_score_smoothing_window_days: int = 180  # Shorter window just for drug score plots
    plot_style: str = 'seaborn-v0_8'
    bbox_inches: str = 'tight'
    
    # Figure size parameters
    fig_width: int = 12
    fig_height: int = 6
    
    # Simulation time parameters
    start_year: int = 1930  # Starting year for simulation time axis
    calibration_window_years_before: int = 3  # Years before target year to include in calibration window
    calibration_window_years_after: int = 0  # Years after target year to include in calibration window
    
    # Figure selection within the grouped workflow
    create_grouped_figure_1: bool = True
    create_grouped_figure_2: bool = True
    create_grouped_figure_3: bool = True
    create_grouped_figure_4: bool = True
    create_grouped_figure_5: bool = True
    create_grouped_figure_6: bool = True
    create_grouped_figure_7: bool = True
    create_grouped_figure_8: bool = True
    create_grouped_figure_9: bool = True
    create_grouped_figure_10: bool = True
    create_grouped_figure_11: bool = True
    create_grouped_figure_12: bool = True

    # Input override for plots and the calibration snapshot
    simulation_csv: Optional[Path] = None
    legacy_v1: bool = False  # Explicit source choice for standalone plots only.

    @classmethod
    def for_node(
        cls, simulation_csv: Path, output_dir: Path, selection: dict, detail_flags: Tuple[str, ...],
    ) -> "PlotConfig":
        """Apply the runner's profile and explicit additions to supported plot controls."""
        config = cls(
            simulation_csv=simulation_csv, output_dir=output_dir,
            grouped_plots=selection["grouped"],
        )
        requested = set(selection["detail"]) | set(STANDALONE_DETAIL_PLOTS)
        for flag in detail_flags:
            enabled = selection["profile"] == "all" or flag in requested or getattr(config, flag)
            setattr(config, flag, enabled)
        return config

    # Convenience properties
    @property
    def plot_dpi(self) -> int:
        """Alias for dpi for backward compatibility."""
        return self.dpi
    
    def should_create_plot(self, plot_type: str) -> bool:
        """Check if a specific plot type should be created based on configuration."""
        # Check if the specific plot type is enabled
        if hasattr(self, plot_type):
            return getattr(self, plot_type)
        
        # Default to True if no specific configuration found
        return True
    
    def _normalize_bacteria_name(self, name: str) -> str:
        """Normalize bacteria names for empirical data matching."""
        return name.lower().replace(' ', '_').replace('-', '_')
    
    def _normalize_drug_name(self, name: str) -> str:
        """Normalize drug names for empirical data matching."""
        return name.lower().replace(' ', '_').replace('-', '_')
    
    def _normalize_region_name(self, name: str) -> str:
        """Normalize region names for empirical data matching."""
        return name.lower().replace(' ', '_').replace('-', '_')
    
    @property 
    def output_dirs(self) -> Dict[str, Path]:
        """Get organized output directories by category."""
        return {
            'basic': self.output_dir,
            'mortality': self.output_dir,
            'resistance': self.output_dir, 
            'incidence': self.output_dir,
            'drug_usage': self.output_dir,
            'hospital': self.output_dir,
            'microbiome': self.output_dir,
            'clinical': self.output_dir,
            'regional': self.output_dir
        }

@dataclass
class EmpiricalConfig:
    """Historical overlay settings. V3 uses its verified data/v3 reference set."""
    
    enable_empirical_overlays: bool = True
    ecdc_data_path: Path = field(default_factory=lambda: Path("data/ecdc"))
    who_data_path: Path = field(default_factory=lambda: Path("data/who"))
    cdc_data_path: Path = field(default_factory=lambda: Path("data"))
    gbd_data_path: Path = field(default_factory=lambda: Path("data/gbd"))
    
    strict_matching: bool = False  # Whether to require exact name matches
    force_regenerate: bool = False  # Whether to regenerate empirical data
    
    # Empirical data file names
    drug_usage_file: str = "data/empirical/calibration_drug_usage_empirical.csv"
    resistance_file: str = "data/empirical/calibration_resistance_empirical.csv"
    incidence_file: str = "data/empirical/calibration_infection_incidence_empirical.csv"
    deaths_file: str = "data/empirical/calibration_deaths_empirical.csv"
    drug_failure_file: str = "data/empirical/calibration_drug_failure_empirical.csv"
    mic_values_file: str = "data/empirical/calibration_mic_empirical.csv"
    hospital_incidence_file: str = "data/empirical/calibration_hospital_incidence_empirical.csv"

@dataclass
class DataConfig:
    """Configuration for data loading and processing."""
    
    simulation_file: Optional[Path] = None
    # The in-memory cache and input checks are automatic.
    cache_data: bool = True  # Compatibility field
    validate_data: bool = True  # Compatibility field
    enable_parquet_cache: bool = True  # Persist a columnar cache beside the CSV
    parquet_cache_path: Optional[Path] = None  # Custom path or directory for the cache (defaults beside CSV)
    parquet_cache_compression: str = "snappy"  # Compression codec used when writing parquet caches
    
    # Data processing settings
    float_precision: str = '%.6f'
    missing_data_strategy: str = 'skip'  # 'skip', 'interpolate', 'zero'

@dataclass
class AnalysisConfig:
    """Main configuration class combining all analysis settings."""
    
    plot_config: PlotConfig = field(default_factory=PlotConfig)
    empirical_config: EmpiricalConfig = field(default_factory=EmpiricalConfig)
    data_config: DataConfig = field(default_factory=DataConfig)
    
    # Convenience properties from data_config
    @property
    def simulation_file(self) -> Optional[Path]:
        return self.data_config.simulation_file
    
    @simulation_file.setter
    def simulation_file(self, value: Optional[Path]):
        self.data_config.simulation_file = value
    
    # Logging configuration
    log_level: str = "INFO"
    log_file: Optional[Path] = None
    
    def __post_init__(self):
        """Post-initialization validation and setup."""
        # Ensure output directory is a Path object
        if isinstance(self.plot_config.output_dir, str):
            self.plot_config.output_dir = Path(self.plot_config.output_dir)
        
        # Ensure simulation file is a Path object
        if isinstance(self.data_config.simulation_file, str):
            self.data_config.simulation_file = Path(self.data_config.simulation_file)

# Create a default configuration instance
DEFAULT_CONFIG = AnalysisConfig()