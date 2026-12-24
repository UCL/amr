# AMR simulation

The AMR model follows simulated people through infection, treatment, resistance and
death. It covers 42 bacteria, 62 antibiotics, 46 resistance mechanisms and
six regions. The historical baseline (policy 0) starts in 1930 and runs
for up to 35,040 days through 2025.

**Research use only.** The AMR model has never been scientifically calibrated.
The analysis compares a run with reference values. It does not fit
parameters or establish predictive accuracy. Do not use these results
for diagnosis, prescribing or individual clinical decisions. Infection
incidence is parameterised. The model does not simulate person-to-person
transmission or measure laboratory MICs. A single trajectory cannot
establish a policy effect or quantify uncertainty.

Read the [model description](model_description/v3/MODEL_DESCRIPTION.md)
for assumptions and limitations. You can [build an offline HTML
copy](model_description/v3/README.md) from the Markdown source.

## Run from Job Runner

1. Open **Job Runner** and choose **Pull latest & review**.
2. Check the Git revision, population and days against the settings in
   [the model configuration](inputs/amr-config.toml). Leave **Default** analysis selected
   for the usual plots, summary and eligible tables.
3. Choose **Add to queue**. The runner assigns resources. You do not need
   to choose a model version or upload settings.
4. Open the run to get the raw output as soon as it is available. Analysis
   can continue after the simulation finishes. Check the status of each
   report before using it.

The model, its inputs and its analysis come from the same Git revision.
To change the shared defaults, edit [inputs/amr-config.toml](inputs/amr-config.toml),
commit and push, then pull the revision in Job Runner. Check that the
review shows your new commit before submitting. In this TOML file you can
group digits with underscores, for example `50_000_000` or `0.123_456`.
Place each underscore between two digits. Use plain numbers in JSON files.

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

The preview does not start the simulation. Check the memory and disk
available for the full run. The main CSV has 64,796 columns and one row
per day. Schema 7 includes 92 counts for 30-day case fatality (Figure 15)
at the end of the main CSV. A run with the defaults also writes the regional resistance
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
Use a new output directory for every run. See `"$model" --help` for explicit
outputs and the optional scoped-death file.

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

Older CSVs can have the same header as a current run. Without a matching manifest, plots hide the
4,285 fields the current model leaves unmeasured. A placeholder zero provides no evidence
that an event was absent. For a CSV known to use the earlier format, add `--legacy-v1` to the
standalone plot command to include those measurements. The option cannot
override a verified run manifest. See [report limitations](docs/V3_REPORTS.md)
and the [field definitions](docs/v3_full_output_reporting_reference.md).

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

Without `--out-dir`, the command updates `paper_tables_v3/`. It replaces or removes
the files of an earlier report and keeps unrelated ones. If an item fails and an
earlier report is there, that report stays as it was and nothing new is saved.
The command does not change the archived reports in `paper_tables/`.

Paper figures have their own numbers, separate from the grouped plots. The
[report guide](docs/V3_REPORTS.md#paper-tables-and-figures) lists them and explains
their limits. It also covers the optional antibiotic exposure page and the display-only
target ranges included with verified snapshots. These pages compare a run with reference values. They do not show
that the model is calibrated.

### Reference exports

To inspect the numerical inputs used in this checkout, write the two matrix
exports to a separate working directory. The exporters use the same parameter
store as the engine. These commands do not update reference targets.

```bash
cargo run --locked --example export_potency_matrix -- "$work/potency.csv"
cargo run --locked --example export_resistance_reachability_matrix -- "$work/reachability.csv"
```

## Replay an earlier run

For replay, retain the exact source commit, binary, build settings, inputs,
effective seed, worker count and analysis environment. Changing workers
can change a seeded trajectory. Use the matching executable and the
`amr-v3-effective-config_<id>.json` file named by the original run
manifest. This is the resolved configuration. A separate
`amr-v3-run-config_<id>.json` can also be present for a standalone run.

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

For an earlier run, use its recorded revision. The last V1 revision was
`c437b6721039a0a21d61745ce94d68e81a767003`. If the run used that
revision, create a separate checkout from a repository containing it.

```bash
mkdir -p "$HOME/.local/share/amr"
git worktree add --detach "$HOME/.local/share/amr/replay-v1" \
  c437b6721039a0a21d61745ce94d68e81a767003
```

Use the original Rust toolchain and Cargo lock, source settings, seed
(`AMR_RNG_SEED`), thread count (`RAYON_NUM_THREADS`), mode, policies,
validation records, data and Python environment. That revision specifies
Python 3.11.9 with package lower bounds. Recover the package versions
actually used. If records are incomplete, describe the result as a new
analysis. The earlier Full output retained the last 1,460 days. Policy branches, checkpoints
and individual journeys belong to the [earlier workflow](model_description/README.md).
The current checkout's `executable_amr` exits with guidance.

## Build the offline manual

From the checkout root, use a separate environment for the renderer.

```bash
python3.13 -m venv .venv-docs
.venv-docs/bin/python -m pip install --require-hashes -r model_description/v3/requirements-docs.txt
.venv-docs/bin/python model_description/v3/_md_to_html.py
.venv-docs/bin/python model_description/v3/_md_to_html.py --check
```

Open `model_description/v3/MODEL_DESCRIPTION.html` locally. See the
[manual guide](model_description/v3/README.md) for equations, links and
parameter table checks.

## Licence and attribution

The [MIT licence](LICENSE) names University College London. Retain its
copyright and permission notices. Cite the model revision, contributors
and original data sources. Check the applicable terms for third-party
data and figures before redistributing them.
