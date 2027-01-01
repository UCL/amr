# AMR simulation

The AMR model follows simulated people through infection, treatment, resistance
and death. It covers 40 bacterial infection categories, 61 prescribable
antibiotics, 46 resistance mechanisms and six regions. H. pylori eradication
and treatment for drug-sensitive and resistant TB contribute antibiotic
exposure separately. The files retain 42 organism positions and 62 antibiotic
positions for compatibility. The topical-only retapamulin position is inactive.
The historical baseline (policy 0) starts in 1930 and runs for up to 35,040
days through 2025.

**Research use only.** The AMR model has never been scientifically calibrated.
The analysis compares a run with reference values. It does not fit
parameters or establish predictive accuracy. Do not use these results
for diagnosis, prescribing or individual clinical decisions. Infection
incidence is parameterised. The model does not simulate person-to-person
transmission or measure laboratory MICs. A single trajectory cannot
establish a policy effect or quantify uncertainty.

## Documentation

Start with the [AMR manual](model_description/v3/MODEL_DESCRIPTION.md).
It follows simulated people through infection, treatment and recovery or
death. The [overview](model_description/v3/MODEL_DESCRIPTION.md#11-framework-structure)
walks through one day and explains why the order of events matters.
You can also [make an offline copy](model_description/v3/README.md).

- [Repository guide](REPOSITORY_GUIDE.md) for a reading order and [searchable file inventory](REPOSITORY_GUIDE.html)
- [Source guide](V3_SOURCE_GUIDE.html) to follow a simulated day in the code
- [Report guide](docs/V3_REPORTS.md) for plots, calibration snapshots and paper pages
- [Field definitions](docs/v3_full_output_reporting_reference.md) for the main CSV
- [Model configuration](inputs/amr-config.toml) for the shared settings and parameters

## Run from Job Runner

1. Open **Job Runner** and choose **Pull latest & review**.
2. Check the Git revision, population and days against the settings in
   [the model configuration](inputs/amr-config.toml). Leave **Default** analysis selected
   for the usual plots, summary and eligible tables.
3. Choose **Add to queue**. The runner assigns resources. You do not need
   to upload settings.
4. Open the run to get the raw output as soon as it is available. Analysis
   can continue after the simulation finishes. Check the status of each
   report before using it.

The model, its inputs and its analysis come from the same Git revision.
To change the shared defaults, edit [inputs/amr-config.toml](inputs/amr-config.toml)
and [refresh Appendix B](model_description/v3/README.md#refresh-appendix-b).
Commit the settings and updated manual together and push the commit.
In Job Runner, choose **Pull latest & review** and check the revision
before submitting.

In the TOML file you can group digits with underscores, for example
`50_000_000` or `0.123_456`. Place each underscore between two digits.
Use plain numbers in JSON files.

The committed population is a default, not a maximum. A larger population
needs more memory and may need more workers. For a single submission,
**Use different settings** accepts another population and duration with an
optional fixed seed. It does not change the scientific inputs.

The default setting `base_seed = "random"` gives each new submission
a fresh base seed. To repeat a single run, set a numeric seed in the
same file. For multiple copies, each copy has its own derived seed.
Find the seed used by a particular copy under `run.seed` in the downloaded
`run_manifest_<id>.json`. Keep that number, the Git revision, the actual
worker count and the original download together for replay.
Use **No analysis** if you only want the simulation output.

<a id="standalone-v3"></a>

## Run AMR locally

For the same full run without the web interface, build the model and
preview the committed defaults first. The short example below is an
optional installation check and does not span a reporting window.

Use Bash on Linux with Git, stable Rust and Cargo. From the root of a clean
Git checkout, run the following commands. Cargo may fetch dependencies.
The build checks the revision and tracked file bytes, including line endings.

```bash
(
  set -euo pipefail
  root="$(pwd -P)"
  AMR_SOURCE_COMMIT="$(git rev-parse --verify HEAD)" \
    cargo build --locked --release --bin v3_full_horizon --target-dir target
  model="$root/target/release/v3_full_horizon"
  mkdir -p "$HOME/.local/share/amr/runs"
  cd -P "$(mktemp -d "$HOME/.local/share/amr/runs/run.XXXXXXXX")"
  pwd -P
  "$model" --check-defaults
  # To start the full simulation, uncomment the next line before running this block.
  # "$model" --run-defaults
)
```

The preview does not start the simulation or measure free memory. Check the
memory and disk available for the full run. The main CSV has 64,880 columns and one row
per day. Schema 18 adds the [first AST order cohort](docs/v3_full_output_reporting_reference.md#30-day-case-fatality)
for Figure 15. It retains the 92 daily counts for all acquisitions, diagnostic
contacts for S5, daily admissions and antibiotic use, and 50 external treatment
and recovery fields. Ten daily event counts retain every infection by primary
syndrome. Ten window vectors summarise the four
persistent STIs, [bone and joint infections](docs/v3_full_output_reporting_reference.md#bone-and-joint-window),
[CDI](docs/v3_full_output_reporting_reference.md#cdi-window), [bloodstream involvement](docs/v3_full_output_reporting_reference.md#bloodstream-window)
[clinical pathways](docs/v3_full_output_reporting_reference.md#clinical-pathways)
diagnostic contacts and 30-day mortality after first AST orders in 2022–2025.
The calibration summary includes hospital utilisation and outcomes by organism
and primary site. Figure 1 includes the sepsis plausibility range. Figure 13
compares acquisition and symptomatic incidence. Figure 16 shows the clinical
course and outcomes by bacterium and compares severity and hospital admission
with review-informed estimates and plausible ranges.
The [calibration checklist](docs/V3_CALIBRATION_CHECKLIST.md) includes the deferred simulated comparisons. See the [field definitions](docs/v3_full_output_reporting_reference.md#sti-window). A run with the defaults also writes the regional resistance
CSV, the TOML, effective configuration and a run manifest. Wait for a
successful exit. Keep the files together. The directory path and Git
revision contribute to the standalone run ID.

### Optional installation check

To check the installation with 1,024 people and two days, replace both
default commands inside the block with the following three lines.

```bash
settings="$root/docs/amr-v3-run-settings-small.example.json"
"$model" --check-settings "$settings" --workers 1
"$model" --settings "$settings" --workers 1
```

The [example](docs/amr-v3-run-settings-small.example.json) selects seed 17.
It saves the main CSV but omits the regional companion. Edit a copy outside
the checkout to override the population and duration. To fix the seed,
use `fixed_seed_value` in that file or `--seed` on both commands.
If you omit both, the committed seed setting applies. A preview of a random
seed shows a sample value. The run chooses and records its own value.
Use a new output directory for every run. `"$model" --help` lists the other
modes, explicit outputs and the optional scoped-death file.

If the preview identifies an inherited engine override, unset the named
environment variable and preview again. An old development switch can
alter a seeded trajectory or suppress required observations without
appearing in a saved configuration. This check happens before files are
created. It does not affect how Job Runner allocates workers.

## Python setup

For plots and reports, use the checkout that produced the run. From its
root, install the [analysis lock](requirements-analysis.lock) in a fresh
Python 3.13 environment. The repository specifies Python 3.13.5. Keep this
shell open for the report commands.

```bash
mkdir -p "$HOME/.local/share/amr"
work="$(mktemp -d "$HOME/.local/share/amr/report.XXXXXXXX")"
echo "$work"
python3.13 -m venv "$work/venv"
py="$work/venv/bin/python"
"$py" -m pip install --only-binary=:all: -r requirements-analysis.lock
"$py" -m pip check
"$py" -m pip freeze --all | diff -u requirements-analysis.lock -
```

Proceed when the checks pass and the comparison shows no differences.

### Reports from a Job Runner raw ZIP

For a single run, keep the original **Download raw run outputs** ZIP.
Set `raw_zip` to its absolute path. The [preparation
script](scripts/prepare_job_runner_outputs.py) compares the recorded commit
with this checkout and checks declared sizes and hashes before returning
the path of the extracted summary. Review any unchecked extra files.

```bash
raw_zip=/absolute/path/to/raw-outputs.zip
csv="$("$py" -I -B scripts/prepare_job_runner_outputs.py \
  "$raw_zip" "$work/raw" --source-commit "$(git rev-parse HEAD)")"
```

For a standalone run, skip extraction and set `csv` to the absolute path
of the summary in a working copy of the run directory. Preserve all names,
repeat suffixes, companion files and the matching manifest. Run from the
checkout root after checking that the input step succeeded.

```bash
"$py" -m amr_simulation_output_analysis.amr_analysis \
  --simulation-csv "$csv" --output-dir "$work/reports"
```

Look in `$work/reports` for plots and the calibration snapshot. Review the
exit status and any unavailable sections. A complete snapshot needs one
baseline observation per day at steps 33,580 through 35,039. The two-day
example can produce plots but returns analysis status 1 for the missing
window. Keep [the verified reference files](data/v3/v3_summary_references_v2.json)
together. Distinguish measured data from transformed targets and
expert assumptions. Compare scores within the same report definition.

Older CSVs share column names with current runs. Without a matching manifest,
plots hide the 4,285 fields the current model leaves unmeasured. A placeholder
zero provides no evidence that an event was absent. If you know that a CSV came
from the [earlier engine](#runs-from-the-earlier-engine), add `--legacy-v1` to
the plot command to include its measurements. The option cannot override a
verified run manifest. See the [report guide](docs/V3_REPORTS.md) and the
[field definitions](docs/v3_full_output_reporting_reference.md).

### Paper tables and figures

Paper reports are a separate set of numbered pages, built from the calibration
snapshot. They are not among the plots in `$work/reports`. The simplest route is
Job Runner. Choose **Pull latest & review** and leave **Default** analysis
selected. Open the analysis download and look in `paper_tables/` for the
numbered figures and tables. Start with `index.html` when available.
Keep the raw ZIP separately for replay.

The command below attempts the full set. It marks a page as unavailable or
partial when its data are missing.

First check that the 2025 snapshot is complete. Then write the report to a new
or empty directory and open `$work/paper/index.html`. That one index lists every
page. The report works offline. Keep its files together, because the pages link
to one another.

```bash
"$py" -m amr_simulation_output_analysis.make_paper_tables \
  "$work"/reports/calibration_summary_*.txt --out-dir "$work/paper"
```

If an item fails, the index marks it as an error, the other items are still saved
and the command exits with status 1.

Without `--out-dir`, the command now updates `paper_reports/`. Earlier output
folders stay where they are. In the new folder the command replaces or removes
the files of an earlier report and keeps unrelated ones. If an item fails and an
earlier report is there, that report stays as it was and nothing new is saved.
The command does not change the archived reports in the checkout's `paper_tables/`.

Paper figures have their own numbers, separate from the grouped plots. The
[report guide](docs/V3_REPORTS.md#paper-tables-and-figures) lists them and explains
their limits. It explains the optional exposure page and how the
[reference ranges](docs/V3_REPORTS.md#review-informed-reference-estimates-and-ranges)
relate to the Paper 1 score. These comparisons do not establish that the
model is calibrated.

### Reference exports

To inspect the numerical inputs used in this checkout, write the two matrix
exports to a separate working directory. The exporters use the same parameter
store as the engine. These commands do not update reference targets.

```bash
cargo run --locked --example export_potency_matrix -- "$work/potency.csv"
cargo run --locked --example export_resistance_reachability_matrix -- "$work/reachability.csv"
```

## Replay an earlier run

Replay a run from the revision recorded for it. Retain the exact source
commit, binary, build settings, inputs, effective seed, worker count and
analysis environment. Changing workers can change a seeded trajectory. Use
the matching executable and the `amr-v3-effective-config_<id>.json` file
named by the original run manifest. This is the resolved configuration.
A separate `amr-v3-run-config_<id>.json` can also be present for a
standalone run.

```bash
(
  set -euo pipefail
  model=/absolute/path/to/the/original/v3_full_horizon
  settings=/absolute/path/to/amr-v3-effective-config_164888.json
  mkdir -p "$HOME/.local/share/amr/runs"
  cd -P "$(mktemp -d "$HOME/.local/share/amr/runs/replay.XXXXXXXX")"
  pwd -P
  "$model" --check-config "$settings"
  "$model" --config "$settings"
)
```

Replace both paths with the ones for your run. The example assumes the
standard relative output directory `.`. Inspect the destination in the
preview before starting. Compare the new data file hashes with the original
manifest. Metadata such as elapsed time can vary.

<a id="optional-v3-infection-journeys"></a>

### Optional infection journeys

A local simulation can record a random sample of newly acquired infections
for clinical review. **Logging is off by default.** Enabling it adds a separate
CSV. The normal summary and regional output formats stay the same. Individual
histories cannot be recovered from an earlier aggregate CSV.

For a small stand-alone demonstration in PowerShell, run these commands
from the repository root. Choose a fresh output name for each simulation.

```powershell
cargo run --locked --bin v3_full_horizon -- --journeys infection_journeys_demo.csv --journey-count 100 --population 30000 --passes 60 --epoch-start 33580 --seed 431772 --workers 2 --output-mode state-only
python -B amr_simulation_output_analysis/infection_journeys.py infection_journeys_demo.csv
```

Open `infection_journeys_demo.html` locally. The page includes all the data
it uses, with no network or Python dependency once generated. It can filter,
step through days and print an individual case. Add `#journey-5` to a file URL
to open case 5, or `#journey-5-day-3` to select day 3 of that episode.
The renderer uses Python 3.10 or later with the standard library.

Journey format v3.5 shows which antibiotics are linked to the sampled infection,
separately from all current drugs in the person. The daily panel shows the
information available before treatment decisions, then the later observations.
A same-day test result can first inform a subsequent day's decision.
The viewer also shows whether a new admission arose from the ordinary admission
process, a hospital-required drug or the outpatient parenteral therapy rule.
For a due response assessment, it records access or deferral. A late AST panel
is shown on its report day during follow-up. `recovered_ast_stops` identifies
courses stopped at the subsequent review after clinical recovery. The viewer
still reads formats v3.1 through v3.4. The new observations are available in
both state-only and full runs.

The **Underlying model state** section uses the same selected day as the
clinical plot. Open **Activity over time** for individual drug traces. The
resistance timeline separates minority and majority status and marks carriage.
The level calculation shows the response multiplier, immune events and the
treatment assessment clock. The feature filter can locate residual drug,
multiple exposures and changes in mechanisms. Older logs show only the
information recorded by that run. For v3.5 the viewer embeds gzip-compressed
JSON as base64 in the HTML file. It works offline in a current browser.
Use `-o new.html` to choose a different path. Replacing an existing page
requires `--force`.

The demonstration uses fresh population state at the start of 2022 and skips
the preceding years. Use `--epoch-start 0` for a full historical trajectory.
For other local runs, prefix the normal simulation arguments (including
`--run-defaults`, `--settings`, `--config` or explicit run arguments) with
`--journeys NEW.csv` and any of the options below. Run from an output directory
that can accept new files. Use a distinct name for each repeat.

| Option | Default | Meaning |
|---|---|---|
| `--journey-count` | 100 | Maximum sample across all workers, from 1 to 500 |
| `--journey-from-day` | Last 1,460 days, or all of a shorter run | Earliest acquisition step to sample. Use 33580 for 2022–2025 in a standard full run |
| `--journey-days` | 60 | Maximum days of the original infection, including acquisition day, from 1 to 180. Count × days must be at most 30,000 |
| `--journey-bacterium` | All | Model name, for example `escherichia_coli` or `"Escherichia coli"` |
| `--journey-syndrome` | All | Primary site number 1–10 from [§4.1](model_description/v3/MODEL_DESCRIPTION.md#41-syndrome-assignment) |

The two optional filters are applied together before sampling. The observer
keeps at most the requested number of candidate journeys per worker. The
published sample is capped across workers. If no episodes match, the CSV
contains only the header. Increase the window or relax the filters. The
viewer cannot reconstruct a case from an empty sample.

Journey files are local diagnostic outputs, outside the run manifest and
the standard Job Runner download. Save the CSV and options separately for
reproduction. To include them in a hosted job, the runner would need to pass
the optional arguments to a build containing this feature, collect the CSV
and optionally run the viewer. No runner change is required for existing jobs.
See [Appendix C.5](model_description/v3/MODEL_DESCRIPTION.md#c5-infection-journey-logs)
for timing, follow-up and interpretation.

### Runs from the earlier engine

Some earlier runs used a different engine with its own output format. The last
revision with that engine was `c437b6721039a0a21d61745ce94d68e81a767003`. If the
run used that revision, create a separate checkout from a repository
containing it.

```bash
mkdir -p "$HOME/.local/share/amr"
git worktree add --detach "$HOME/.local/share/amr/replay-earlier" \
  c437b6721039a0a21d61745ce94d68e81a767003
```

Use the original Rust toolchain and Cargo lock, source settings, seed
(`AMR_RNG_SEED`), thread count (`RAYON_NUM_THREADS`), mode, policies,
validation records, data and Python environment. That revision specifies
Python 3.11.9 with package lower bounds. Recover the package versions
actually used. If records are incomplete, describe the result as a new
analysis. The earlier Full output retained the last 1,460 days.

Use `model_description/MODEL_DESCRIPTION.md` from the run's own revision
for its policy branches, checkpoints and individual journeys. The
[archived material](model_description/README.md#records-for-earlier-runs)
can help you interpret old files. For a guide to the quantities the model
represents, see [Appendix D.4](model_description/v3/MODEL_DESCRIPTION.md#d4-variable-index).
The current checkout's `executable_amr` exits with guidance.

## Licence and attribution

The [MIT licence](LICENSE) names University College London. Retain its
copyright and permission notices. Cite the model revision, contributors
and original data sources. Check the applicable terms for third-party
data and figures before redistributing them.
