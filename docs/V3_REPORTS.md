# V3 report compatibility

## What the comparisons mean

V3 has never been scientifically calibrated. Each simulation uses the
parameters from its run configuration. The reports compare the resulting
outputs with a fixed reference set. They do not fit parameters or establish
how accurately V3 predicts observations.

The names `calibration_summary`, “Calibration Snapshot” and “Acceptance
Gates” are retained for readers of earlier results. A passing check means
only that the chosen statistic met its configured threshold. An average
can hide a large discrepancy for an individual pair. A missing reference
makes the relevant check incomplete even when the average looks good.

## Reproduce one run

Keep the full Git revision, the original raw ZIP and the files it contains
together. In Job Runner, choose **History → Outputs → Download raw run outputs**.
For standalone analysis, follow [Python setup](../README.md#python-setup)
and [raw ZIP verification](../README.md#reports-from-a-job-runner-raw-zip).
Use a new output directory and pass the verified summary CSV explicitly.
The commands below use the Python interpreter selected by the setup above.
Work from a writable copy of the extracted files. The standalone reader may
create Parquet caches next to the CSV. Those caches can be regenerated and
are not required when you share a run.

```bash
"$py" -m amr_simulation_output_analysis.amr_analysis \
  --simulation-csv "$csv" --output-dir "$work/reports"
```

Use the same two arguments with `amr_simulation_output_analysis.calibration_summary`
for the snapshot alone. Both standalone commands require `--simulation-csv`.
Older scripts could select a fixed sample run if the path was omitted. Job
Runner supplies its own `--csv`, selection and cache directory automatically.

The standard Git run produces a 64,704-column summary and a 31,504-column
regional resistance CSV. A direct run with flat settings can omit the
regional companion. Keep the native manifest beside the summary. The plot
reader uses it to exclude unmeasured compatibility fields. A zero in one
of those fields cannot establish that an event never occurred.

For published results, keep the original file names and use the verified
raw ZIP. The reader checks the native run ID, repeat and declared companion
files when the original manifest is present. V1 and V3 can produce the same full CSV header.
Without a matching manifest, plots hide any of the 4,285 fields V3 leaves
unmeasured, even in a file with fewer columns. This lets you preview the other fields without mistaking a
placeholder for a measurement. Use the original download for a verified V3
report. For a known V1 file, add `--legacy-v1` to the standalone command
to include its measurements, including genuine zeros. This option cannot
override a verified V3 manifest. The raw CSV and snapshot inputs stay intact.

The default analysis requests 12 grouped figures, five detail groups and
the calibration snapshot. A figure or group can be missing if the run did
not measure its inputs. Check the analysis status for individual reasons.
**Default** also requests eligible paper reports in Job Runner. To generate
them separately, follow [Paper Tables and Figures](../README.md#paper-tables-and-figures).
Replace sample filenames in historical examples with the actual snapshot
from your run. Use a new directory, separate from any archived paper output.

## Activity plots that read scientific inputs

The optional global activity calculation checks the scientific inputs in
`inputs/amr-config.toml` against the original native run manifest. Use
the matching checkout and keep the manifest beside the summary. This plot
is unavailable if the input identity cannot be established. Other supported
CSV-only workflows can still run. A different scientific configuration must
never be substituted for the one that produced the data.

## Reference sets and reporting windows

V3 Full retains daily observations through the complete configured run.
The default 35,040 days include the 2022–2025 calibration window at steps
33,580–35,039. A short run can produce plots while lacking the observations
for a snapshot. The [original V1 reader](../README.md#replay-an-earlier-run) was designed
for a different output contract, with a shorter Full reporting window and
a long-form resistance target set.

The V3 summary uses **amr.v3.summary.wide.v1**. The [manifest](../data/v3/v3_summary_references_v1.json)
identifies its nine files and records their exact sizes and SHA-256 digests.
The reader resolves those names inside `data/v3/`. Keep the set intact.
An update needs a new version, a verified manifest and a report review.
Use the original revision and environment for historical scores, specialist
workflows and alternative policies. Seven optional historical overlay CSVs
lack verified observations and remain disabled.

### Interpreting the resistance score

The infection-resistance p99 check asks how large the gaps are near the
upper end of the distribution. For each eligible organism and drug pair,
the report takes the absolute percentage-point difference and divides by
the configured tolerance. It calculates the 99th percentile across those
uncapped distances. At the current defaults a distance of 4 corresponds
to 40 percentage points. The weighted score uses capped distances and can
still be computed from the available comparisons.

The wide reference predates 18 prevalence revisions in the separate
[historical review](../RESISTANCE_REFERENCE_CORRECTION_REPORT.md).
That review withdrew 15 targets and changed three to explicit zero priors.
The wide reference still records the earlier values. Do not compare scores
across those definitions or treat all targets as measured observations.

In the pinned wide reference, the *M. genitalium* colistin cell contains
text instead of a number. When the pair is eligible, the infection-resistance
99th percentile is unavailable. The check reports the missing inputs and
cannot pass. This indicates an incomplete comparison. It does not establish
that the simulation overshot a measured value. The underlying observation
and the other reported counts remain available.

## Earlier paper scripts

The supported standalone entry point is the paper command in the
[user guide](../README.md). The current Figure S8 includes its detailed
infection outcome table. Older scripts that imported unused T2–T6,
S1–S4 or F-series builders directly need the original checkout. The
earlier figures and tables in the paper archive retain their original
definitions. Use the Git revision that produced them when reproducing
historical results.

## Comparing runs

To compare baseline retained antibiotic activity across several runs,
point the reader at a directory containing their full summary CSVs. Use
`--recursive` if each run has a separate subdirectory. Keep names such as
`simulation_summary_123456.csv` or `simulation_summary_123456_repeat_1.csv`.
The identifier has six or seven digits. If the file records `run_id`, it
must match the numeric part of the filename. The rolling average requires
daily observations. Check any messages about skipped or incompatible runs.

```bash
"$py" -m amr_simulation_output_analysis.multi_run_activity_r_plot \
  --csv-dir "$runs" --recursive --output-dir "$work/activity"
```

As in Figure 6, the numerator sums applied activity across organisms
excluding *H. pylori*. The denominator sums the matching maximum possible
activity. The overlay applies a centered 365-day rolling mean to the daily
fraction and caps displayed values at one. Only baseline policy 0 is
selected. Inputs without a policy column are treated as baseline. The
summary bands include only runs with matching time axes.

The reader recognizes the paired `applied_activity_sum` and
`max_possible_applied_activity_sum` fields, plus the corresponding paired
`activity_r_pure_sum` and `activity_r_sum` names in older CSVs. Keep
different activity definitions and organism sets in separate comparisons.
An earlier overlay divided activity by treated infections, which measures
activity per treated infection. For those count-based plots, use the reader
from the run's original revision. A patient count cannot replace a missing
maximum.

## Reading the infection charts

Figure 1b preserves the V1 daily sepsis proxy for each bacterium. Divide
the day's onset events by the end-of-day active infection count minus
the end-of-day sepsis flag count. An onset survives a same-day recovery
or death in the event count. A fading infection can retain its sepsis flag
after leaving the active count. This ratio cannot estimate individual risk.
Days with a zero or negative denominator are excluded before smoothing.

Regional acquisition charts use home region for events and effective
region for population, so travel makes these rates approximate. The
home-region counts already include hospital acquisitions. The separate
hospital chart groups events by the region where the acquisition occurred.

### Interpreting the resistance ratio in Figure 1d

The numerator counts people with resistant infections across all organisms.
The clinical infection denominator excludes *H. pylori*. When all three
MDR-TB fields are present, the reader subtracts resistant MDR-TB carrier
and non-carrier counts from the numerator and the MDR-TB infection count
from the denominator. These totals do not identify people with concurrent
infections. This ratio can exceed one and cannot estimate a distinct-person
probability of resistance after excluding a particular organism.

### Regional deaths

For native v3 the regional infection counts cover deaths in the model
scope. Background and toxicity counts have broader coverage. The combined
curve adds the reported causes. It does not estimate regional all-cause
mortality. The same distinction applies to the regional age charts.

The calibration snapshot and paper Figure 14 can use the native schema-6
summary without the optional scoped-death CSV. Keep its matching run manifest.
The reader checks the summary digest, run and repeat, ordered header, source
commit and executable identity. Each day, age counts must sum to their region
and regions must sum to the corresponding headline total, separately for sepsis
and other infection deaths. If the companion is present its identity and every
count must agree. A detached CSV cannot establish this scope.

The snapshot records the Full CSV digest and any companion digest separately.
Older versioned companion reports remain readable. Both panels count the same
people by effective region and age at death. Annual counts use the population
scale once. Age-specific rates use the sum of daily regional population times
the matching age share, divided by 365 for person-years. No exposure gives an
undefined rate. Zero observed deaths with positive exposure give a zero rate.
The separate bacterium and home-region report counts overlapping associations.

### Figure 12 and the calibration snapshot

Each of the two global panels counts each organism and drug pair once.
Hospital and community columns partition its total. Including these again
would count the same observations twice and repeat the denominator.

The right panel uses the eligible benchmark pairs from the snapshot.
Both the measured value and the target must be finite. A measured zero
is valid. A missing target is flagged in the summary and does not become
a zero. The calibration checks still report missing reference coverage.
It computes each pair's percentage over the trailing year. Where that
sample is missing or sparse, it uses the longer configured window when
that adds observations. The snapshot instead uses the fixed calibration
window for every pair. The plotted mean and the summary headline can differ.

## Performance and repeat reads

Default reporting reads the wide daily CSV in batches of 2,048 rows. It keeps
the columns required for the requested figures and summary. Only a verified,
ordered native schema with the default selection can omit the hospital sums
already covered by the separate count columns. Custom selections that need
these sums, earlier formats and unverified files retain their applicable
columns. Ambiguous mixed input falls back to the original parser.

The regional reader checks every day before retaining the reporting window.
A count read as a floating-point value at or above 2⁵³ may already have lost a
unit of precision. Such values are rejected. Exact integer counts are checked
as integers. Missing and non-finite observations remain invalid.

Cache entries are specific to the source and column selection. Keep the CSV,
its native manifest and any companion files together. A new output directory
keeps a replay separate from earlier results. The adapter can pass its already
verified activity rows directly to Supplementary Figure S1 during a single run.
Older approved renderers still use their original file interface.
