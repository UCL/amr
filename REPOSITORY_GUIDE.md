<a id="v3-repository-guide"></a>

# AMR repository guide

This guide covers the AMR simulation, its shared dependencies, reporting tools, reference data and tests. It omits historical documents and tools, older targets and overlays with their builders and loaders, generated publication outputs and repository settings. Some test files keep their original names so you can trace compatibility checks to earlier revisions.

## Suggested reading order

1. **Understand the model** - [model_description/v3/MODEL_DESCRIPTION.md](model_description/v3/MODEL_DESCRIPTION.md). Read the scientific assumptions and limitations before exploring implementation.
2. **Find the settings** - [inputs/amr-config.toml](inputs/amr-config.toml). Look up the parameter you care about; src/config.rs and src/config/committed.rs show how settings are accessed.
3. **Follow a run** - [src/bin/v3_full_horizon.rs](src/bin/v3_full_horizon.rs). Continue into full_horizon.rs, then genotype_epoch.rs. Read this large runtime selectively, following calls into the relevant domain module.
4. **Explore one process** - [src/engine_v3/acquisition.rs](src/engine_v3/acquisition.rs). For example, follow acquisition; use treatment.rs, resistance.rs or mortality.rs for those processes.
5. **Understand results** - [amr_simulation_output_analysis/amr_analysis.py](amr_simulation_output_analysis/amr_analysis.py). Follow calibration_summary.py and report_inputs.py to understand reports and their reference values.

For browser reading, open **REPOSITORY_GUIDE.html**. It has section navigation, file search and print formatting. Search by filename or topic rather than reading the inventory from beginning to end.

The inventory below lists the files this guide covers. Test-only and optional diagnostic files are identified by their section or description. If you add, move or remove a file, update its entry here and in REPOSITORY_GUIDE.html. The browser version counts the files itself.

## Start and configure

Start here to see how AMR loads and checks the settings for a run.

| File | Purpose |
|---|---|
| [.python-version](.python-version) | Python interpreter version expected by the project. |
| [Cargo.lock](Cargo.lock) | Locked Rust dependency versions for reproducible builds. |
| [Cargo.toml](Cargo.toml) | Rust package, executable, feature, dependency and release-build definitions. |
| [README.md](README.md) | Main setup, simulation-running and analysis instructions. |
| [build.rs](build.rs) | Build-time source identity checks and compilation of optional native C kernels. |
| [requirements-analysis.lock](requirements-analysis.lock) | Pinned Python analysis dependencies. |
| [requirements.txt](requirements.txt) | Python analysis dependency requirements. |
| [inputs/amr-config.toml](inputs/amr-config.toml) | Committed model settings and parameter values used for shared run defaults. |
| [inputs/full-output-header.csv](inputs/full-output-header.csv) | Committed column header contract for full simulation output. |
| [src/config.rs](src/config.rs) | Parameter store, configuration access and model parameter definitions. |
| [src/config_validation.rs](src/config_validation.rs) | Checks model configuration values and consistency. |
| [src/lib.rs](src/lib.rs) | Rust library entry point exposing shared model modules. |
| [src/config/committed.rs](src/config/committed.rs) | Loads and validates the committed TOML configuration. |
| [src/rules/mod.rs](src/rules/mod.rs) | Static drug applicability rules and cached parameter lookups. |
| [src/simulation/mod.rs](src/simulation/mod.rs) | Exposes common simulation definitions; execution is in engine_v3. |
| [src/simulation/population.rs](src/simulation/population.rs) | Shared bacteria, antibiotics, resistance mechanisms, regions and population definitions. |

## Simulation engine

Follow the entry point into the runtime, then read the scientific modules for the behavior you want to understand.

| File | Purpose |
|---|---|
| [src/bin/dump_parameter_appendix.rs](src/bin/dump_parameter_appendix.rs) | Exports model parameters for the documentation appendix. |
| [src/bin/v3_full_horizon.rs](src/bin/v3_full_horizon.rs) | Command-line entry point for checking settings and running the simulation. |
| [src/main.rs](src/main.rs) | Handles the old executable name. It explains how to start a new run or replay an earlier one, then exits. |
| [src/engine_v3/acquisition.rs](src/engine_v3/acquisition.rs) | Infection and microbiome acquisition hazards, event sampling and evaluation. |
| [src/engine_v3/acquisition_avx512.c](src/engine_v3/acquisition_avx512.c) | Optional AVX-512 C acceleration for acquisition calculations. |
| [src/engine_v3/affinity.rs](src/engine_v3/affinity.rs) | Worker CPU affinity and pinning support. |
| [src/engine_v3/b17_mode_observer.rs](src/engine_v3/b17_mode_observer.rs) | Optional diagnostic observer comparing B17 counts across output modes. |
| [src/engine_v3/care.rs](src/engine_v3/care.rs) | Hospital care and admission-related model rules. |
| [src/engine_v3/carrier_reconciliation_avx512.c](src/engine_v3/carrier_reconciliation_avx512.c) | Optional AVX-512 C acceleration for infection/carriage reconciliation. |
| [src/engine_v3/clinical.rs](src/engine_v3/clinical.rs) | Clinical progression, including sepsis-related rules. |
| [src/engine_v3/clinical_episode.rs](src/engine_v3/clinical_episode.rs) | Retained clinical episode history used for reporting. |
| [src/engine_v3/comparison_identity.rs](src/engine_v3/comparison_identity.rs) | Canonical initial-state identities for comparing implementations. |
| [src/engine_v3/compiled_identity.rs](src/engine_v3/compiled_identity.rs) | Canonical identities for compiled scientific parameters and tables. |
| [src/engine_v3/current_state.rs](src/engine_v3/current_state.rs) | Incremental counts of current population state for reporting. |
| [src/engine_v3/daily_summary.rs](src/engine_v3/daily_summary.rs) | Typed daily counters and worker summary exchange structures. |
| [src/engine_v3/demography.rs](src/engine_v3/demography.rs) | Population initialization, age and demographic calculations. |
| [src/engine_v3/full_horizon.rs](src/engine_v3/full_horizon.rs) | Run configuration, simulation orchestration and output coordination. |
| [src/engine_v3/full_output.rs](src/engine_v3/full_output.rs) | Maps retained observations to the columns of the full CSV. |
| [src/engine_v3/genotype.rs](src/engine_v3/genotype.rs) | Resistance genotype/profile identifiers, interning and representation. |
| [src/engine_v3/genotype_epoch.rs](src/engine_v3/genotype_epoch.rs) | Core worker runtime coordinating daily model updates and exchanges. |
| [src/engine_v3/genotype_profile_summary_avx512.c](src/engine_v3/genotype_profile_summary_avx512.c) | Optional AVX-512 C acceleration for genotype profile summaries. |
| [src/engine_v3/genotype_reduce_avx512.c](src/engine_v3/genotype_reduce_avx512.c) | Optional AVX-512 C acceleration for genotype summary reduction. |
| [src/engine_v3/hgt_donor_index.rs](src/engine_v3/hgt_donor_index.rs) | Indexes candidate donors for horizontal gene transfer. |
| [src/engine_v3/hgt_sampler.rs](src/engine_v3/hgt_sampler.rs) | Sampling algorithms used for horizontal gene transfer. |
| [src/engine_v3/lifecycle.rs](src/engine_v3/lifecycle.rs) | Schedules and applies population lifecycle events. |
| [src/engine_v3/microbiome_lifecycle.rs](src/engine_v3/microbiome_lifecycle.rs) | Schedules microbiome lifecycle events. |
| [src/engine_v3/microbiome_store.rs](src/engine_v3/microbiome_store.rs) | Stores microbiome carriage and resistance profile records. |
| [src/engine_v3/mod.rs](src/engine_v3/mod.rs) | Declares engine modules and coordinates worker failure signalling. |
| [src/engine_v3/mortality.rs](src/engine_v3/mortality.rs) | Mortality probabilities and death-event model rules. |
| [src/engine_v3/owner_arena.rs](src/engine_v3/owner_arena.rs) | Worker-owned arena memory allocation and typed storage. |
| [src/engine_v3/person_infection.rs](src/engine_v3/person_infection.rs) | Links people to active infection records. |
| [src/engine_v3/post_infection.rs](src/engine_v3/post_infection.rs) | Stores and manages post-infection records. |
| [src/engine_v3/profile_reservoir.rs](src/engine_v3/profile_reservoir.rs) | Maintains sampled resistance profiles by reservoir and region. |
| [src/engine_v3/regional_resistance_output.rs](src/engine_v3/regional_resistance_output.rs) | Streams the regional resistance companion CSV and its metadata. |
| [src/engine_v3/resistance.rs](src/engine_v3/resistance.rs) | Resistance emergence, transfer, reversion and related updates. |
| [src/engine_v3/resistant_case_fatality.rs](src/engine_v3/resistant_case_fatality.rs) | Groups episodes by resistance at acquisition and counts deaths from any cause within 30 days for Figure 15. |
| [src/engine_v3/rng.rs](src/engine_v3/rng.rs) | Reproducible random draws keyed by person, epoch and stream. |
| [src/engine_v3/science.rs](src/engine_v3/science.rs) | Compiles configured science parameters into engine lookup tables. |
| [src/engine_v3/scoped_death_output.rs](src/engine_v3/scoped_death_output.rs) | Streams scoped infection-death observations alongside full output. |
| [src/engine_v3/state.rs](src/engine_v3/state.rs) | Aligned column storage for worker-owned simulation state. |
| [src/engine_v3/syndrome.rs](src/engine_v3/syndrome.rs) | Infection syndrome selection tables and rules. |
| [src/engine_v3/testing.rs](src/engine_v3/testing.rs) | Diagnostic testing rules and observations. |
| [src/engine_v3/treatment.rs](src/engine_v3/treatment.rs) | Antibiotic treatment selection, exposure and course management. |

## Analysis and reporting

These files turn simulation output into reports and figures.

| File | Purpose |
|---|---|
| [compute_global_antibiotic_activity.py](compute_global_antibiotic_activity.py) | Load the committed inputs for the optional global antibiotic activity plot.  |
| [amr_simulation_output_analysis/__init__.py](amr_simulation_output_analysis/__init__.py) | Package initialization and public imports for this analysis package. |
| [amr_simulation_output_analysis/amr_analysis.py](amr_simulation_output_analysis/amr_analysis.py) | Main command-line orchestration for plots and analysis. |
| [amr_simulation_output_analysis/bacterium_region_deaths.py](amr_simulation_output_analysis/bacterium_region_deaths.py) | Aggregates bacterium-specific death observations by region. |
| [amr_simulation_output_analysis/cache_provenance.py](amr_simulation_output_analysis/cache_provenance.py) | Tracks input identities and freshness of cached analysis data. |
| [amr_simulation_output_analysis/calibration_summary.py](amr_simulation_output_analysis/calibration_summary.py) | Compares simulation observations with reference targets and writes calibration reports. |
| [amr_simulation_output_analysis/calibration_target_ranges.py](amr_simulation_output_analysis/calibration_target_ranges.py) | Loads and checks the display ranges for calibration targets. |
| [amr_simulation_output_analysis/column_selector.py](amr_simulation_output_analysis/column_selector.py) | Selects the CSV columns required by enabled reports and plots. |
| [amr_simulation_output_analysis/config.py](amr_simulation_output_analysis/config.py) | Plot and analysis settings, including historical overlay settings unused in current reports. |
| [amr_simulation_output_analysis/data_loader.py](amr_simulation_output_analysis/data_loader.py) | Loads and caches simulation and empirical data for analysis. |
| [amr_simulation_output_analysis/make_paper_tables.py](amr_simulation_output_analysis/make_paper_tables.py) | Builds publication tables, figures and their provenance artifacts. |
| [amr_simulation_output_analysis/multi_run_activity_r_plot.py](amr_simulation_output_analysis/multi_run_activity_r_plot.py) | Compares antibiotic activity/resistance across multiple runs. |
| [amr_simulation_output_analysis/node_analysis_protocol.py](amr_simulation_output_analysis/node_analysis_protocol.py) | Defines analysis integration contracts for runner/node execution. |
| [amr_simulation_output_analysis/paper_reports.json](amr_simulation_output_analysis/paper_reports.json) | Lists the paper reports in order, with their names, files and reference set. Read by make_paper_tables.py and Job Runner. |
| [amr_simulation_output_analysis/parse_calibration.py](amr_simulation_output_analysis/parse_calibration.py) | Reads calibration snapshots and combines runs for the paper reports. |
| [amr_simulation_output_analysis/plot_provenance.py](amr_simulation_output_analysis/plot_provenance.py) | Records source identities and provenance for plot artifacts. |
| [amr_simulation_output_analysis/polars_loader.py](amr_simulation_output_analysis/polars_loader.py) | Loads and preprocesses wide simulation output with Polars. |
| [amr_simulation_output_analysis/regional_csv.py](amr_simulation_output_analysis/regional_csv.py) | Checks and reads the regional resistance CSV in parallel. Unfamiliar files go to the ordinary reader. |
| [amr_simulation_output_analysis/regional_incidence.py](amr_simulation_output_analysis/regional_incidence.py) | Computes and reports regional infection incidence. |
| [amr_simulation_output_analysis/regional_overlap.py](amr_simulation_output_analysis/regional_overlap.py) | Prepares the snapshot's regional resistance table in a separate process while plots are drawn. |
| [amr_simulation_output_analysis/report_inputs.py](amr_simulation_output_analysis/report_inputs.py) | Verifies and loads the pinned reference files in data/v3 for summaries and comparisons. |
| [amr_simulation_output_analysis/run_identity.py](amr_simulation_output_analysis/run_identity.py) | Parses and preserves simulation run identities and repeat suffixes. |
| [amr_simulation_output_analysis/scoped_deaths.py](amr_simulation_output_analysis/scoped_deaths.py) | Loads and interprets scoped infection-death observations. |
| [amr_simulation_output_analysis/shared_csv_columns.py](amr_simulation_output_analysis/shared_csv_columns.py) | Copies the columns that paper figures need from the main CSV to a temporary file, so each figure has less to read. |
| [amr_simulation_output_analysis/utils.py](amr_simulation_output_analysis/utils.py) | Shared analysis utility functions. |
| [amr_simulation_output_analysis/wide_csv.py](amr_simulation_output_analysis/wide_csv.py) | Reads large main CSVs with several worker processes. Unsupported layouts go to the ordinary reader. |
| [amr_simulation_output_analysis/worker_lifetime.py](amr_simulation_output_analysis/worker_lifetime.py) | Shared startup, timeout and cancellation handling for report workers. |
| [amr_simulation_output_analysis/plotting/__init__.py](amr_simulation_output_analysis/plotting/__init__.py) | Package initialization and public imports for this analysis package. |
| [amr_simulation_output_analysis/plotting/base_plots.py](amr_simulation_output_analysis/plotting/base_plots.py) | Common plotting helpers and basic plots. |
| [amr_simulation_output_analysis/plotting/detail_plots.py](amr_simulation_output_analysis/plotting/detail_plots.py) | Individual bacteria, drug, clinical and microbiome plots. |
| [amr_simulation_output_analysis/plotting/detail_render.py](amr_simulation_output_analysis/plotting/detail_render.py) | Runs detail_plots.py in worker processes to draw organism charts on large Linux jobs. |
| [amr_simulation_output_analysis/plotting/grouped_plots.py](amr_simulation_output_analysis/plotting/grouped_plots.py) | Grouped multi-panel analysis and comparison figures. |
| [amr_simulation_output_analysis/plotting/grouped_render.py](amr_simulation_output_analysis/plotting/grouped_render.py) | Runs grouped_plots.py in worker processes to draw grouped Figures 2 to 11 for a default report. |
| [scripts/prepare_job_runner_outputs.py](scripts/prepare_job_runner_outputs.py) | Verifies a Job Runner raw-output ZIP against its manifest and trusted source revision, then extracts it for standalone analysis. |

<a id="v3-reference-data"></a>

## Reference data

Reports compare simulation results with these values. The report loader checks the reference files against the manifest. Simulation parameters are set separately.

| File | Purpose |
|---|---|
| [data/v3/calibration_targets.json](data/v3/calibration_targets.json) | Calibration metrics, target values, scoring settings and paths to the reference data. |
| [data/v3/deaths_by_bacteria.csv](data/v3/deaths_by_bacteria.csv) | Annual deaths by bacterium, with ranges and sources. |
| [data/v3/drug_class_share_history_targets.csv](data/v3/drug_class_share_history_targets.csv) | Historical targets for each drug class as a share of antibiotic use. |
| [data/v3/infection_incidence_by_bacteria.csv](data/v3/infection_incidence_by_bacteria.csv) | Annual infection incidence by bacterium. |
| [data/v3/microbiome_carriage_by_bacteria.csv](data/v3/microbiome_carriage_by_bacteria.csv) | Microbiome carriage proportions by bacterium. |
| [data/v3/microbiome_resistance_resident_values.csv](data/v3/microbiome_resistance_resident_values.csv) | Resistance values for resident microbiome bacteria by antibiotic. |
| [data/v3/number_on_drug_by_class.csv](data/v3/number_on_drug_by_class.csv) | Target numbers and shares of people taking antibiotics by drug class. |
| [data/v3/resistance_targets_v2.csv](data/v3/resistance_targets_v2.csv) | Reviewed prevalence and conditional resistance targets with separate scoring decisions. |
| [data/v3/resistance_target_sources_v2.csv](data/v3/resistance_target_sources_v2.csv) | Sources for the reviewed resistance targets. |
| [data/v3/calibration_target_ranges_v1.csv](data/v3/calibration_target_ranges_v1.csv) | Display ranges for 158 calibration targets. |
| [data/v3/calibration_target_ranges_v1.schema.json](data/v3/calibration_target_ranges_v1.schema.json) | Field definitions for the target ranges. |
| [data/CALIBRATION_TARGET_RANGES.md](data/CALIBRATION_TARGET_RANGES.md) | Explains what each kind of target range means. |
| [data/v3/v3_summary_references_v2.json](data/v3/v3_summary_references_v2.json) | Sizes and checksums for the current report references from revision c437b672. |
| [data/v3/wide_v1/v3_summary_references_v1.json](data/v3/wide_v1/v3_summary_references_v1.json) | Archived manifest for replaying reports that used the earlier wide tables. |

## Documentation and examples

Read the AMR manual alongside the code.

| File | Purpose |
|---|---|
| [V3_SOURCE_GUIDE.html](V3_SOURCE_GUIDE.html) | Browser guide to a simulated day in the code, with a description of each file in src/. |
| [docs/V3_REPORTS.md](docs/V3_REPORTS.md) | Guide to plots, calibration summaries and paper reports. |
| [docs/amr-v3-run-settings-full.example.json](docs/amr-v3-run-settings-full.example.json) | Example settings for a standalone run of 10 million people over 35,040 days, with a fixed seed. The shared defaults are in inputs/amr-config.toml. |
| [docs/amr-v3-run-settings-small.example.json](docs/amr-v3-run-settings-small.example.json) | Example settings for a two-day standalone run with 1,024 people and a fixed seed. |
| [docs/syndrome_table_verification.md](docs/syndrome_table_verification.md) | Checks the syndrome table in the manual against the weights in the code. |
| [docs/v1_current_v3_full_field_mapping.tsv](docs/v1_current_v3_full_field_mapping.tsv) | Maps the current CSV columns to their sources, units and observation phases. |
| [docs/v1_v3_full_field_mapping.tsv](docs/v1_v3_full_field_mapping.tsv) | Historical mapping for the schema-1 CSV with 33,202 columns. Output tests still read it. For the current CSV, use v1_current_v3_full_field_mapping.tsv. |
| [docs/v3_full_output_reporting_reference.md](docs/v3_full_output_reporting_reference.md) | Definitions and counting rules for the full output CSV. |
| [examples/export_potency_matrix.rs](examples/export_potency_matrix.rs) | Writes the model's antibiotic potency for each bacterium and drug to CSV. |
| [examples/export_resistance_reachability_matrix.rs](examples/export_resistance_reachability_matrix.rs) | Writes a CSV showing which bacterium and drug pairs can have resistance in the model, and through which mechanisms. |
| [model_description/v3/MODEL_DESCRIPTION.md](model_description/v3/MODEL_DESCRIPTION.md) | AMR manual covering the scientific assumptions, model processes and parameters. |
| [model_description/v3/README.md](model_description/v3/README.md) | How to generate and check an offline copy of the manual. |
| [model_description/v3/_md_to_html.py](model_description/v3/_md_to_html.py) | Renders model-description Markdown into offline HTML. |
| [model_description/v3/parameter_descriptions.py](model_description/v3/parameter_descriptions.py) | Describes the configuration settings listed in the parameter appendix. |
| [model_description/v3/requirements-docs.txt](model_description/v3/requirements-docs.txt) | Python dependencies for rendering model documentation. |
| [model_description/v3/test_render.py](model_description/v3/test_render.py) | Regression tests for the offline manual renderer. |
| [model_description/v3/update_parameter_appendix.py](model_description/v3/update_parameter_appendix.py) | Refreshes the documented parameter appendix from model parameter exports. |

## Tests and build checks

Consult these when changing behavior or checking a reporting contract.

| File | Purpose |
|---|---|
| [.github/workflows/fast-guardrails.yml](.github/workflows/fast-guardrails.yml) | GitHub Actions automation for fast repository guardrail checks. |
| [amr_simulation_output_analysis/test_activity_inputs.py](amr_simulation_output_analysis/test_activity_inputs.py) | Regression tests for activity inputs. |
| [amr_simulation_output_analysis/test_age_group_exposure.py](amr_simulation_output_analysis/test_age_group_exposure.py) | Regression tests for age group exposure. |
| [amr_simulation_output_analysis/test_analysis_snapshot_compatibility.py](amr_simulation_output_analysis/test_analysis_snapshot_compatibility.py) | Checks that archived calibration snapshots stay readable and that new ones describe their targets accurately. |
| [amr_simulation_output_analysis/test_bacterium_region_deaths.py](amr_simulation_output_analysis/test_bacterium_region_deaths.py) | Regression tests for bacterium region deaths. |
| [amr_simulation_output_analysis/test_cache_provenance.py](amr_simulation_output_analysis/test_cache_provenance.py) | Regression tests for cache provenance. |
| [amr_simulation_output_analysis/test_calibration_report_contracts.py](amr_simulation_output_analysis/test_calibration_report_contracts.py) | Regression tests for calibration report contracts. |
| [amr_simulation_output_analysis/test_calibration_tail_gates.py](amr_simulation_output_analysis/test_calibration_tail_gates.py) | Regression tests for calibration tail gates. |
| [amr_simulation_output_analysis/test_calibration_target_ranges.py](amr_simulation_output_analysis/test_calibration_target_ranges.py) | Regression tests for calibration target ranges. |
| [amr_simulation_output_analysis/test_calibration_window.py](amr_simulation_output_analysis/test_calibration_window.py) | Regression tests for calibration window. |
| [amr_simulation_output_analysis/test_case_fatality.py](amr_simulation_output_analysis/test_case_fatality.py) | Checks the 30-day case fatality counts behind Figure 15. |
| [amr_simulation_output_analysis/test_detail_column_selection.py](amr_simulation_output_analysis/test_detail_column_selection.py) | Regression tests for detail column selection. |
| [amr_simulation_output_analysis/test_detail_render.py](amr_simulation_output_analysis/test_detail_render.py) | Checks that organism charts drawn by workers match ordinary drawing and that worker failures are handled. |
| [amr_simulation_output_analysis/test_detail_rendering.py](amr_simulation_output_analysis/test_detail_rendering.py) | Regression tests for detail rendering. |
| [amr_simulation_output_analysis/test_drug_classes.py](amr_simulation_output_analysis/test_drug_classes.py) | Checks drug class membership against the drug catalogue and the pinned targets. |
| [amr_simulation_output_analysis/test_figure_2_comparison.py](amr_simulation_output_analysis/test_figure_2_comparison.py) | Regression tests for figure 2 comparison. |
| [amr_simulation_output_analysis/test_figure_2_settings.py](amr_simulation_output_analysis/test_figure_2_settings.py) | Checks that Figures 2A and 2B use each run's own hospital and community counts. |
| [amr_simulation_output_analysis/test_figure_6_trends.py](amr_simulation_output_analysis/test_figure_6_trends.py) | Checks that Figure 6 trends weight runs equally and show missing counts as gaps. |
| [amr_simulation_output_analysis/test_figures_12_13.py](amr_simulation_output_analysis/test_figures_12_13.py) | Checks the Figure 12 mechanism percentages and Figure 13 infection incidence. |
| [amr_simulation_output_analysis/test_full_resistance_observations.py](amr_simulation_output_analysis/test_full_resistance_observations.py) | Regression tests for full resistance observations. |
| [amr_simulation_output_analysis/test_grouped_render.py](amr_simulation_output_analysis/test_grouped_render.py) | Checks that grouped figures drawn by workers match ordinary drawing and that worker failures are handled. |
| [amr_simulation_output_analysis/test_make_paper_tables_sf5.py](amr_simulation_output_analysis/test_make_paper_tables_sf5.py) | Regression tests for make paper tables sf5. |
| [amr_simulation_output_analysis/test_native_full_deaths.py](amr_simulation_output_analysis/test_native_full_deaths.py) | Regression tests for native full deaths. |
| [amr_simulation_output_analysis/test_node_analysis_protocol.py](amr_simulation_output_analysis/test_node_analysis_protocol.py) | Regression tests for node analysis protocol. |
| [amr_simulation_output_analysis/test_observed_overlays.py](amr_simulation_output_analysis/test_observed_overlays.py) | Regression tests for observed overlays. |
| [amr_simulation_output_analysis/test_paper_main_figures.py](amr_simulation_output_analysis/test_paper_main_figures.py) | Checks data selection, style and labels in the main paper figures. |
| [amr_simulation_output_analysis/test_paper_reports.py](amr_simulation_output_analysis/test_paper_reports.py) | Checks the paper report list against its code and reference set, the reasons for withdrawn reports and pages drawn for a single run. |
| [amr_simulation_output_analysis/test_paper_supplement.py](amr_simulation_output_analysis/test_paper_supplement.py) | Checks the inputs and charts of the supplementary paper figures. |
| [amr_simulation_output_analysis/test_parse_calibration.py](amr_simulation_output_analysis/test_parse_calibration.py) | Regression tests for parse calibration. |
| [amr_simulation_output_analysis/test_plot_contracts.py](amr_simulation_output_analysis/test_plot_contracts.py) | Regression tests for plot contracts. |
| [amr_simulation_output_analysis/test_plot_provenance.py](amr_simulation_output_analysis/test_plot_provenance.py) | Regression tests for plot provenance. |
| [amr_simulation_output_analysis/test_publication_inventory.py](amr_simulation_output_analysis/test_publication_inventory.py) | Checks that the paper report keeps its published pages and states what is missing. |
| [amr_simulation_output_analysis/test_regional_csv.py](amr_simulation_output_analysis/test_regional_csv.py) | Checks that the parallel regional CSV reader matches the ordinary reader. |
| [amr_simulation_output_analysis/test_regional_death_rates.py](amr_simulation_output_analysis/test_regional_death_rates.py) | Regression tests for regional death rates. |
| [amr_simulation_output_analysis/test_regional_incidence.py](amr_simulation_output_analysis/test_regional_incidence.py) | Regression tests for regional incidence. |
| [amr_simulation_output_analysis/test_regional_overlap.py](amr_simulation_output_analysis/test_regional_overlap.py) | Checks that the regional table prepared during plotting uses verified inputs and that its worker stops cleanly. |
| [amr_simulation_output_analysis/test_regional_resistance_sidecar.py](amr_simulation_output_analysis/test_regional_resistance_sidecar.py) | Regression tests for regional resistance sidecar. |
| [amr_simulation_output_analysis/test_repeat_identity.py](amr_simulation_output_analysis/test_repeat_identity.py) | Regression tests for repeat identity. |
| [amr_simulation_output_analysis/test_report_inputs.py](amr_simulation_output_analysis/test_report_inputs.py) | Regression tests for report inputs. |
| [amr_simulation_output_analysis/test_report_source_identity.py](amr_simulation_output_analysis/test_report_source_identity.py) | Checks that a paper report is not published if its source files change while it is being built. |
| [amr_simulation_output_analysis/test_resistance_mechanism_headers.py](amr_simulation_output_analysis/test_resistance_mechanism_headers.py) | Regression tests for resistance mechanism headers. |
| [amr_simulation_output_analysis/test_resistance_reference_score.py](amr_simulation_output_analysis/test_resistance_reference_score.py) | Regression tests for resistance reference score. |
| [amr_simulation_output_analysis/test_scoped_death_reporting.py](amr_simulation_output_analysis/test_scoped_death_reporting.py) | Regression tests for scoped death reporting. |
| [amr_simulation_output_analysis/test_scoped_deaths.py](amr_simulation_output_analysis/test_scoped_deaths.py) | Regression tests for scoped deaths. |
| [amr_simulation_output_analysis/test_shared_csv_columns.py](amr_simulation_output_analysis/test_shared_csv_columns.py) | Checks that paper figures get the same data from the temporary column copy as from the original CSV. |
| [amr_simulation_output_analysis/test_standalone_commands.py](amr_simulation_output_analysis/test_standalone_commands.py) | Regression tests for standalone commands. |
| [amr_simulation_output_analysis/test_supplementary_table_s2.py](amr_simulation_output_analysis/test_supplementary_table_s2.py) | Checks the inputs, intervals and missing-data labels in Supplementary Table S2. |
| [amr_simulation_output_analysis/test_wide_csv.py](amr_simulation_output_analysis/test_wide_csv.py) | Checks that the parallel wide CSV reader matches ordinary reads and that worker failures are handled. |
| [scripts/test_prepare_job_runner_outputs.py](scripts/test_prepare_job_runner_outputs.py) | Regression tests for prepare job runner outputs. |
| [src/engine_v3/eq01_residual_tests.rs](src/engine_v3/eq01_residual_tests.rs) | Residual equivalence, parameter-use and output-mode tests. |
| [src/engine_v3/genotype_epoch/tests/activity.rs](src/engine_v3/genotype_epoch/tests/activity.rs) | Tests genotype epoch behavior for activity. |
| [src/engine_v3/genotype_epoch/tests/admissions_and_outputs.rs](src/engine_v3/genotype_epoch/tests/admissions_and_outputs.rs) | Tests genotype epoch behavior for admissions and outputs. |
| [src/engine_v3/genotype_epoch/tests/carriage_and_prevention.rs](src/engine_v3/genotype_epoch/tests/carriage_and_prevention.rs) | Tests genotype epoch behavior for carriage and prevention. |
| [src/engine_v3/genotype_epoch/tests/clinical_care.rs](src/engine_v3/genotype_epoch/tests/clinical_care.rs) | Tests genotype epoch behavior for clinical care. |
| [src/engine_v3/genotype_epoch/tests/compiled_parameters.rs](src/engine_v3/genotype_epoch/tests/compiled_parameters.rs) | Tests genotype epoch behavior for compiled parameters. |
| [src/engine_v3/genotype_epoch/tests/context_and_deaths.rs](src/engine_v3/genotype_epoch/tests/context_and_deaths.rs) | Tests genotype epoch behavior for context and deaths. |
| [src/engine_v3/genotype_epoch/tests/current_stocks.rs](src/engine_v3/genotype_epoch/tests/current_stocks.rs) | Tests genotype epoch behavior for current stocks. |
| [src/engine_v3/genotype_epoch/tests/day_zero.rs](src/engine_v3/genotype_epoch/tests/day_zero.rs) | Tests genotype epoch behavior for day zero. |
| [src/engine_v3/genotype_epoch/tests/episodes.rs](src/engine_v3/genotype_epoch/tests/episodes.rs) | Tests genotype epoch behavior for episodes. |
| [src/engine_v3/genotype_epoch/tests/hgt.rs](src/engine_v3/genotype_epoch/tests/hgt.rs) | Tests genotype epoch behavior for hgt. |
| [src/engine_v3/genotype_epoch/tests/initialization.rs](src/engine_v3/genotype_epoch/tests/initialization.rs) | Tests genotype epoch behavior for initialization. |
| [src/engine_v3/genotype_epoch/tests/mod.rs](src/engine_v3/genotype_epoch/tests/mod.rs) | Registers the genotype epoch test modules. |
| [src/engine_v3/genotype_epoch/tests/parameter_effects.rs](src/engine_v3/genotype_epoch/tests/parameter_effects.rs) | Tests genotype epoch behavior for parameter effects. |
| [src/engine_v3/genotype_epoch/tests/persistence.rs](src/engine_v3/genotype_epoch/tests/persistence.rs) | Tests genotype epoch behavior for persistence. |
| [src/engine_v3/genotype_epoch/tests/routes.rs](src/engine_v3/genotype_epoch/tests/routes.rs) | Tests genotype epoch behavior for routes. |
| [src/engine_v3/genotype_epoch/tests/state_repair.rs](src/engine_v3/genotype_epoch/tests/state_repair.rs) | Tests genotype epoch behavior for state repair. |
| [src/engine_v3/genotype_epoch/tests/summary_exchange.rs](src/engine_v3/genotype_epoch/tests/summary_exchange.rs) | Tests genotype epoch behavior for summary exchange. |
| [src/engine_v3/genotype_epoch/tests/syndromes_and_care.rs](src/engine_v3/genotype_epoch/tests/syndromes_and_care.rs) | Tests genotype epoch behavior for syndromes and care. |
| [src/engine_v3/genotype_epoch/tests/time_boundaries.rs](src/engine_v3/genotype_epoch/tests/time_boundaries.rs) | Tests genotype epoch behavior for time boundaries. |
| [src/engine_v3/genotype_epoch/tests/treatment_courses.rs](src/engine_v3/genotype_epoch/tests/treatment_courses.rs) | Tests genotype epoch behavior for treatment courses. |
| [tests/config_invariants.rs](tests/config_invariants.rs) | Integration/invariant tests for config invariants. |
| [tests/config_validation.rs](tests/config_validation.rs) | Integration/invariant tests for config validation. |
| [tests/csv_invariants.rs](tests/csv_invariants.rs) | Integration/invariant tests for csv invariants. |
| [tests/dimension_invariants.rs](tests/dimension_invariants.rs) | Integration/invariant tests for dimension invariants. |
| [tests/engine_v3.rs](tests/engine_v3.rs) | Tests engine data layouts, parameter compilation and random number streams. |
| [tests/historical_empiric.rs](tests/historical_empiric.rs) | Integration/invariant tests for historical empiric. |
| [tests/mdr_tb_potency_invariants.rs](tests/mdr_tb_potency_invariants.rs) | Integration/invariant tests for mdr tb potency invariants. |
| [tests/potency_matrix_invariants.rs](tests/potency_matrix_invariants.rs) | Integration/invariant tests for potency matrix invariants. |
| [tests/probability_invariants.rs](tests/probability_invariants.rs) | Integration/invariant tests for probability invariants. |
| [tests/resistance_reachability_matrix_invariants.rs](tests/resistance_reachability_matrix_invariants.rs) | Integration/invariant tests for resistance reachability matrix invariants. |
| [tests/target_matrix_invariants.rs](tests/target_matrix_invariants.rs) | Integration/invariant tests for target matrix invariants. |
| [tests/test_bacterium_region_deaths.py](tests/test_bacterium_region_deaths.py) | Regression tests for bacterium region deaths. |
| [tests/test_cache_provenance.py](tests/test_cache_provenance.py) | Regression tests for cache provenance. |
| [tests/test_calibration_aggregation.py](tests/test_calibration_aggregation.py) | Regression tests for calibration aggregation. |
| [tests/test_detail_column_contracts.py](tests/test_detail_column_contracts.py) | Regression tests for detail column contracts. |
| [tests/test_fit_demographic_weights.py](tests/test_fit_demographic_weights.py) | Regression tests for fit demographic weights. |
| [tests/test_resistance_target_schema.py](tests/test_resistance_target_schema.py) | Regression tests for resistance target schema. |
| [tests/test_resistance_targets_v2.py](tests/test_resistance_targets_v2.py) | Checks the archived resistance targets against their earlier baseline. |
| [tests/v3_activity_projection.rs](tests/v3_activity_projection.rs) | Checks antibiotic activity calculations against reference values. |
| [tests/v3_resistance_substrate.rs](tests/v3_resistance_substrate.rs) | Checks the default resistance settings and the provenance of the reference fixtures. |
| [tests/v3_run_cli.rs](tests/v3_run_cli.rs) | Tests the command-line program and its exit codes. |
| [tests/fixtures/eq01-inputs.txt](tests/fixtures/eq01-inputs.txt) | Frozen regression fixture: EQ-01 model inputs. Changing the shared defaults does not update them. |
| [tests/fixtures/v1_ba6e48c_lingering_band.md](tests/fixtures/v1_ba6e48c_lingering_band.md) | Reacquisition rules for lingering infections at revision ba6e48c. |
| [tests/fixtures/r9_d01_d23_partition/contract.json](tests/fixtures/r9_d01_d23_partition/contract.json) | Frozen regression fixture: contract. |
| [tests/fixtures/v1_54513895/MANIFEST.sha256](tests/fixtures/v1_54513895/MANIFEST.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_775ab76/ENCODING.md](tests/fixtures/v1_775ab76/ENCODING.md) | Frozen regression fixture: ENCODING. |
| [tests/fixtures/v1_775ab76/EXPECTED_HASHES.json](tests/fixtures/v1_775ab76/EXPECTED_HASHES.json) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_775ab76/MANIFEST.sha256](tests/fixtures/v1_775ab76/MANIFEST.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_775ab76/SOURCE_IDENTITIES.sha256](tests/fixtures/v1_775ab76/SOURCE_IDENTITIES.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_775ab76/applicability_cube.bin.txt](tests/fixtures/v1_775ab76/applicability_cube.bin.txt) | Frozen regression fixture: applicability cube.bin. |
| [tests/fixtures/v1_775ab76/potency.tsv](tests/fixtures/v1_775ab76/potency.tsv) | Frozen regression fixture: potency. |
| [tests/fixtures/v1_ba6e48c/ENCODING.md](tests/fixtures/v1_ba6e48c/ENCODING.md) | Frozen regression fixture: ENCODING. |
| [tests/fixtures/v1_ba6e48c/EXPECTED_HASHES.json](tests/fixtures/v1_ba6e48c/EXPECTED_HASHES.json) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ba6e48c/MANIFEST.sha256](tests/fixtures/v1_ba6e48c/MANIFEST.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ba6e48c/SOURCE_IDENTITIES.sha256](tests/fixtures/v1_ba6e48c/SOURCE_IDENTITIES.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ba6e48c/emergence_overlay.tsv](tests/fixtures/v1_ba6e48c/emergence_overlay.tsv) | Frozen regression fixture: emergence overlay. |
| [tests/fixtures/v1_c2e312/ENCODING.md](tests/fixtures/v1_c2e312/ENCODING.md) | Frozen regression fixture: ENCODING. |
| [tests/fixtures/v1_c2e312/EXPECTED_HASHES.json](tests/fixtures/v1_c2e312/EXPECTED_HASHES.json) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_c2e312/MANIFEST.sha256](tests/fixtures/v1_c2e312/MANIFEST.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_c2e312/SOURCE_IDENTITIES.sha256](tests/fixtures/v1_c2e312/SOURCE_IDENTITIES.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_c2e312/applicability_cube.bin.txt](tests/fixtures/v1_c2e312/applicability_cube.bin.txt) | Frozen regression fixture: applicability cube.bin. |
| [tests/fixtures/v1_c2e312/bacteria.tsv](tests/fixtures/v1_c2e312/bacteria.tsv) | Frozen regression fixture: bacteria. |
| [tests/fixtures/v1_c2e312/config_keys_active.tsv](tests/fixtures/v1_c2e312/config_keys_active.tsv) | Frozen regression fixture: config keys active. |
| [tests/fixtures/v1_c2e312/config_keys_retired.tsv](tests/fixtures/v1_c2e312/config_keys_retired.tsv) | Frozen regression fixture: config keys retired. |
| [tests/fixtures/v1_c2e312/derived_status.tsv](tests/fixtures/v1_c2e312/derived_status.tsv) | Frozen regression fixture: derived status. |
| [tests/fixtures/v1_c2e312/drugs.tsv](tests/fixtures/v1_c2e312/drugs.tsv) | Frozen regression fixture: drugs. |
| [tests/fixtures/v1_c2e312/emergence_grid.tsv](tests/fixtures/v1_c2e312/emergence_grid.tsv) | Frozen regression fixture: emergence grid. |
| [tests/fixtures/v1_c2e312/enhancement.tsv](tests/fixtures/v1_c2e312/enhancement.tsv) | Frozen regression fixture: enhancement. |
| [tests/fixtures/v1_c2e312/environmental_floors.tsv](tests/fixtures/v1_c2e312/environmental_floors.tsv) | Frozen regression fixture: environmental floors. |
| [tests/fixtures/v1_c2e312/host_mask.tsv](tests/fixtures/v1_c2e312/host_mask.tsv) | Frozen regression fixture: host mask. |
| [tests/fixtures/v1_c2e312/mechanism_drug_routes.tsv](tests/fixtures/v1_c2e312/mechanism_drug_routes.tsv) | Frozen regression fixture: mechanism drug routes. |
| [tests/fixtures/v1_c2e312/mechanisms.tsv](tests/fixtures/v1_c2e312/mechanisms.tsv) | Frozen regression fixture: mechanisms. |
| [tests/fixtures/v1_c2e312/pathway_controls.tsv](tests/fixtures/v1_c2e312/pathway_controls.tsv) | Frozen regression fixture: pathway controls. |
| [tests/fixtures/v1_c2e312/potency.tsv](tests/fixtures/v1_c2e312/potency.tsv) | Frozen regression fixture: potency. |
| [tests/fixtures/v1_c2e312/potency_diff_13e99a3_c2e312.tsv](tests/fixtures/v1_c2e312/potency_diff_13e99a3_c2e312.tsv) | Frozen regression fixture: potency diff 13e99a3 c2e312. |
| [tests/fixtures/v1_ed0243b4/ENCODING.md](tests/fixtures/v1_ed0243b4/ENCODING.md) | Frozen regression fixture: ENCODING. |
| [tests/fixtures/v1_ed0243b4/EXPECTED_HASHES.json](tests/fixtures/v1_ed0243b4/EXPECTED_HASHES.json) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ed0243b4/MANIFEST.sha256](tests/fixtures/v1_ed0243b4/MANIFEST.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ed0243b4/SOURCE_IDENTITIES.sha256](tests/fixtures/v1_ed0243b4/SOURCE_IDENTITIES.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ed0243b4/emergence_overlay.tsv](tests/fixtures/v1_ed0243b4/emergence_overlay.tsv) | Frozen regression fixture: emergence overlay. |
| [tests/fixtures/v1_ed0243b4_activity_projection/ENCODING.md](tests/fixtures/v1_ed0243b4_activity_projection/ENCODING.md) | Frozen regression fixture: ENCODING. |
| [tests/fixtures/v1_ed0243b4_activity_projection/EXPECTED_HASHES.json](tests/fixtures/v1_ed0243b4_activity_projection/EXPECTED_HASHES.json) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ed0243b4_activity_projection/MANIFEST.sha256](tests/fixtures/v1_ed0243b4_activity_projection/MANIFEST.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ed0243b4_activity_projection/SOURCE_IDENTITIES.sha256](tests/fixtures/v1_ed0243b4_activity_projection/SOURCE_IDENTITIES.sha256) | Frozen fixture integrity/source identity records. |
| [tests/fixtures/v1_ed0243b4_activity_projection/formula_slices.md](tests/fixtures/v1_ed0243b4_activity_projection/formula_slices.md) | Frozen regression fixture: formula slices. |
| [tests/fixtures/v1_ed0243b4_activity_projection/penetration.tsv](tests/fixtures/v1_ed0243b4_activity_projection/penetration.tsv) | Frozen regression fixture: penetration. |
| [tests/fixtures/v1_ed0243b4_full_schema/families.json](tests/fixtures/v1_ed0243b4_full_schema/families.json) | Frozen regression fixture: families. |
| [tests/fixtures/v1_ed0243b4_testing_s26/s26_contract.json](tests/fixtures/v1_ed0243b4_testing_s26/s26_contract.json) | Frozen regression fixture: s26 contract. |
| [tests/fixtures/v1_ed0243b4_testing_s26/s26_formula.json](tests/fixtures/v1_ed0243b4_testing_s26/s26_formula.json) | Frozen regression fixture: s26 formula. |
| [tests/fixtures/v1_ed0243b4_testing_s26/s26_headers.txt](tests/fixtures/v1_ed0243b4_testing_s26/s26_headers.txt) | Frozen regression fixture: s26 headers. |
