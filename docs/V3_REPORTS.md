# AMR report guide

This guide explains the plots, the calibration snapshot and the paper pages.
For the model itself, read the
[model description](../model_description/v3/MODEL_DESCRIPTION.md). The
[field definitions](v3_full_output_reporting_reference.md) describe the
columns of the main CSV. If you maintain the paper reports, see
[For report authors](#for-report-authors).

## What the comparisons mean

The reports compare simulated outcomes with **review-informed reference estimates**.
These draw on published studies, surveillance, estimates of disease burden
and clinical judgement. Some estimates are highly uncertain. In legends,
**review-informed estimate** is the short form.

Read each range according to its source. Published uncertainty intervals
retain the meaning given by the study. Derived estimates involve a conversion
or extrapolation. A **review-informed plausible range** expresses judgement
about the values the underlying quantity could plausibly take. We identify
provisional modelling assumptions where direct evidence is limited. Country
interquartile ranges, WHO mortality bands and variation across simulation
runs each answer different questions.

For the framework paper, the principal comparisons are Figures 1–5, 13 and
16. Inspect the size and direction of discrepancies and whether the model
reproduces patterns across organisms, drug classes and care settings.
A large proportion within broad ranges can conceal a poor pattern. Figures
6–10, 14, 15, S2 and S5 support this assessment. Figures 11–12 are
descriptive. See [the calibration approach](../model_description/v3/MODEL_DESCRIPTION.md#calibration-review-for-the-framework-paper).

The report generator does not fit parameters or establish predictive accuracy.
The existing file names, field names and score labels containing `target`
remain stable for readers of the calibration summary and CSV files.

The names `calibration_summary`, “Calibration Snapshot” and “Acceptance
Gates” are retained for readers of earlier results. A passing check means
only that the chosen statistic met its configured threshold. An average
can hide a large discrepancy for an individual pair. A missing reference
makes the relevant check incomplete even when the average looks good.

## Paper 1 calibration review

For one standard AMR baseline run covering 2022–2025, look for **Paper 1
calibration review** in the snapshot or open Figure 1. The standalone index
links directly to the review when available. Check clinical holds, missing
evidence and pending journey checks before comparing the six components and
the score out of 100. A high score never clears a clinical hold.

The internal score `paper-5B-v2` gives each of 675 direct comparisons 70% of
its weight for agreement with the plausible range and 30% for proximity to
the review-informed estimate. The six domain weights are unchanged. Direct
comparisons account for 96 points. The other four points measure the
separation of 589 resistance contrasts.

- Range agreement is full within either bound, including the endpoints.
  Outside the range, divide the smaller of the observation and nearest
  bound by the larger. For Figure 2, use `10 / (10 + gap)`, with the gap
  measured in percentage points outside the range.
- Proximity is full at the central estimate and decreases linearly to zero
  at the bound on the same side of the estimate. It stays zero beyond
  that bound. Figure 2 uses the original half-width of 20 or 30 percentage
  points, even when the displayed range stops at 0% or 100%. An exact
  match earns full credit even if the estimate itself is zero.

For example, the sepsis estimate is 70 million episodes per year with a
range of 50–100 million. A simulation with 70 million earns 5 points,
90 million earns 4 and 100 million earns 3.5. The historical diagnostic
score and the clinical checks are independent of this calculation.

The review identifies the 20 largest losses of possible points and up to ten
gains and ten deteriorations against the selected run. A missing scored
measurement makes its component and the overall score unavailable. The other
weights stay fixed. Some checks are contextual, including the WHO bands in
Figure 15. See the [scoring code](../amr_simulation_output_analysis/paper_score.py) and
the [clinical plausibility checks](../model_description/v3/MODEL_DESCRIPTION.md#clinical-plausibility-checks).

The supplementary clinical tables in this review use existing counts. They separate
symptomatic disease by organism and primary syndrome, and show episodes with a first
admission per 1,000 living person-years by route. An admission can coincide with more
than one infection. Distinct person entries appear separately in Figure 16. The
resistance table shows how many informative comparisons reproduce the expected
direction and how many also meet the minimum gap between the two ranges. These
descriptive counts add no new points or holds. Recreate the tables for an earlier
compatible snapshot with the standalone command below.

The summary stores the review once, as text and as structured tables.
Figure 1 displays the saved tables without recalculating scores. Older
snapshots can still produce the chart without a review. The standalone
command below can assess earlier snapshots with sufficient observations.

The [comparison file](../data/v3/paper_calibration_reference.json) records
675 simulated observations from run 560327 and the score definition. This
run earns **68.61/100** with the 70/30 rule. Recalculate earlier summaries
with the standalone command before comparing them with this benchmark.
The comparison file supplies no model inputs or targets. A missing, unreadable
or incompatible file prevents comparison with that run but leaves the current
score available. Check the file from the matching AMR revision before retrying.

To review existing summaries locally from the repository root, use the analysis environment and provide a new output path. Omit `--reference` to use the bundled run or `--output` to print the review.

```powershell
python -m amr_simulation_output_analysis.paper_review calibration_summary_035147.txt --reference calibration_summary_935689.txt --output review.html
```

Add `--journeys path/to/trajectories.csv` for an optional journey sample in format v3.5 from the same run. Check the original manifest and seed when matching files. The reader checks the run ID and uses only observed first reviews after acquisitions in the comparison window. The target organism and site filters must represent the population under review. A missing sample leaves this check pending.

After agreeing on a new benchmark, export its measurements with `--export-reference new_reference.json`, review the new file and replace the tracked comparison JSON in the same commit. Keep the scoring rules fixed across candidate runs and document any change to the reference estimates. Never append a snapshot from another run to a calibration file.

## Reproduce one run

Keep the full Git revision, the original raw ZIP and the files it contains
together. In Job Runner, open the run and choose **Download raw run outputs**.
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
Job Runner supplies its own `--csv`, selection and cache directory
automatically.

A run with the committed defaults produces a 64,880-column main CSV
(`simulation_summary_<id>.csv`) and a 31,504-column regional resistance CSV.
A local run from a settings JSON omits the regional file. Keep the run
manifest (`run_manifest_<id>.json`) beside the main CSV. The plot reader uses
it to exclude fields that the model does not measure. A zero in one of those
fields cannot establish that an event never occurred.

For published results, keep the original file names and use the verified
raw ZIP. When the original run manifest is present, the reader checks the
run ID, repeat and declared companion files. Older CSVs share column names
with current runs. Without a matching manifest, plots hide any of the 4,285
fields the current model leaves unmeasured, even in a file with fewer
columns. This lets you preview the other fields without mistaking a
placeholder for a measurement. Use the original download to verify the
report. If you know that a CSV came from the
[earlier engine](../README.md#runs-from-the-earlier-engine), add `--legacy-v1`
to the plot command above to include its measurements, including genuine
zeros. This option cannot override a verified run manifest. The raw CSV and
snapshot inputs stay intact.

## Reports from Job Runner and the command line

The default analysis requests 12 grouped figures, five detail groups and
the calibration snapshot. A figure or group can be missing if the run did
not measure its inputs. Check the analysis status for individual reasons.

Paper reports are a separate set of pages, built from the calibration snapshot.
Grouped figures and paper figures are numbered separately. Grouped Figure 6 shows
antibiotic activity, while paper Figure 6 shows resistance trends by bacterium.
Grouped Figure 12 shows the global rise of resistance, while paper Figure 12 shows
resistance mechanisms.

Job Runner and the paper command share one list of paper reports but deliver it
differently.

- **Job Runner.** Choose **Pull latest & review** and leave **Default** analysis
  selected. Job Runner publishes every paper report that the run is eligible for.
  The model, inputs, analysis and report list all come from the one Git revision
  you reviewed. The review gives the reason for any newly withdrawn report. It
  also says if paper reports are unavailable for that revision. The raw output
  and other eligible analysis remain available.
  In the analysis ZIP, open `paper_tables/index.html` when available.
  The same folder contains the individual figures, tables and comparisons.
  Earlier runs keep the report content produced by their recorded revisions.
  The raw ZIP contains the run files and excludes the paper pages.
- **Command line.** The [paper command](../README.md#paper-tables-and-figures)
  attempts the full set. Its index works offline. It marks items with missing
  data as unavailable or partial, and failed items as errors. Only the command
  adds the [reference ranges](#review-informed-reference-estimates-and-ranges) and, on request, the
  [antibiotic exposure page](#add-a-page-of-antibiotic-exposure).

## Activity plots that read scientific inputs

The optional global activity calculation checks the scientific inputs in
`inputs/amr-config.toml` against the original run manifest. Use the
matching checkout and keep the manifest beside the main CSV. This plot
is unavailable if the input identity cannot be established. Other supported
CSV-only workflows can still run. A different scientific configuration must
never be substituted for the one that produced the data.

## Reference sets and reporting windows

The main CSV retains daily observations through the complete configured run.
The default 35,040 days include the 2022–2025 calibration window at steps
33,580–35,039. A short run can produce plots while lacking the observations
for a snapshot. The [earlier engine](../README.md#runs-from-the-earlier-engine)
wrote a different output format with a shorter reporting window. Use the
reader from its own revision for its reports.

**Stage 5A(viii).** Use a new schema-18 run for Supplementary Figure S5.
The bars retain the eligibility cohort. The new [diagnostic tables](v3_full_output_reporting_reference.md#diagnostic-contact-window)
follow attended infections acquired in 2022–2025 and separate AST ordering,
receipt before, on and after clearance, and information at first targeted
treatment. An incomplete window has no contact estimates. The **Testing
Summary** uses infection-days consistently. The added references support
clinical interpretation and do not enter the calibration score.

**Stage 5A(vii).** Schema 16 introduced the two admission counters. The [field definitions](v3_full_output_reporting_reference.md#hospital-admissions)
distinguish actual person entries from the episode-level admissions in Figure 16.
Search the snapshot for **Hospital utilisation and clinical severity**.
This section uses the same 1,460 baseline days as the headline. It shows
person counts, annualised rates, approximate stay, occupancy, antibiotic use
and five clinical plausibility comparisons. Entries include admissions without
any modelled infection. Combining snapshots with and without these counters
is unsupported. The historical diagnostic omits the new ranges. The Paper 1 score uses selected measures.

**Stage 5A(vi).** The updated calibration snapshot includes a versioned
carriage review (5Avi-v1). The historical v2 files are unchanged. The review
applies the new all-age points to the carriage discrepancy and provides
plausibility ranges for Figure 5. Its descriptive Legionella row has no
target. The three new population markers are unscored. This analysis is included in the current schema-18 workflow.
Keep the day immediately before the calibration window when extracting a
subset. The reader omits the first day from drug-specific comparisons if
its opening counts are missing. Do not combine old and new snapshots.

**Stage 5A(iv).** The current summary has an additional versioned section
`Antibiotic use observations (5Aiv-v1)` containing the totals behind Figures
1 and 3. The frozen v2 reference files still document the historical reference estimates.
The Paper 1 score uses daily users and class shares. Use the same code
revision and complete 2022–2025 window for each run in a report.

**Stage 5A(ii)(b).** Use a fresh schema-18 baseline run for the complete
clinical comparisons. Search its calibration snapshot for **Clinical pathways
by organism and primary syndrome**. The final counts table supplies Figures 13 and 16
for local and Job Runner analysis. The episode vector precedes the four antibiotic and two admission counters. The scientific inputs, clinical decisions and regional CSV are unchanged.

[Stage 4C(ii)(c)](../model_description/v3/MODEL_DESCRIPTION.md#bloodstream-involvement-and-clinical-evidence) adds ten daily syndrome event counts and the [bloodstream window](v3_full_output_reporting_reference.md#bloodstream-window) to the main CSV. **Syndrome Incidence Breakdown** counts every accepted infection, including two organisms acquired by one person on the same day. The earlier person counts remain available. Search the calibration text for **Bloodstream involvement among infections** to see rates by organism, the distribution of primary sites among bloodstream cases and the proportion of infections at each site that spread. The latter two measures have different denominators.

[Stage 4B(iii)](../model_description/v3/MODEL_DESCRIPTION.md#cdi-report) adds the [CDI window](v3_full_output_reporting_reference.md#cdi-window) to the main CSV. The CDI section of the calibration text covers symptomatic incidence, carriage after treatment, 30- and 90-day exposure histories and three definitions of recurrence. Use a fresh simulation with the matching schema 18 analysis. The [calibration checklist](V3_CALIBRATION_CHECKLIST.md) records the planned comparisons.

[Stage 4B(ii)](../model_description/v3/MODEL_DESCRIPTION.md#bone-joint) adds one [bone and joint observation vector](v3_full_output_reporting_reference.md#bone-and-joint-window) to the main CSV. The calibration summary uses it for incidence, clinical outcomes, treatment lengths and antibiotic use in 2022–25. Use a fresh run with the schema 18 analysis code.

[Persistent infections](../model_description/v3/MODEL_DESCRIPTION.md#persistent-stis)
include all four STI categories, including acquired syphilis, among the 40 active
categories. The snapshot reads [four summary vectors](v3_full_output_reporting_reference.md#sti-window)
on day 35,039 for treatment, prevalence and susceptibility checks. The historical
diagnostic excludes STI carriage and mortality, the *M. genitalium* incidence
placeholder and syphilis resistance benchmarks. The default Paper 1 calculation
includes *M. genitalium* incidence in Figure 13.

[External treatment](v3_full_output_reporting_reference.md#external-treatment-and-recovery)
contributes to drug exposure. Two of the 42 organism positions are reserved.
The historical diagnostic gives no weight to daily antibiotic users or drug
class shares. Paper 1 scores both. Compare runs only within the same model
and reporting revision.

The current definition, `amr.v3.summary.v2`, takes its numerical references from commit
`c437b6721039a0a21d61745ce94d68e81a767003` and compares them with current
model output. The [reference manifest](../data/v3/v3_summary_references_v2.json)
pins eleven reference files in `data/v3/` by size and SHA-256. Updating the
set requires a new definition, a new manifest and a review. The
[earlier wide set](../data/v3/wide_v1/v3_summary_references_v1.json) is
archived for reproducibility. Use the original checkout for its reports.
Do not combine snapshots or compare scores across definitions.

The [frozen register](../data/v3/calibration_target_ranges_v1.csv) records the
historical points and bounds. Figure 1 uses the following comparisons by
default when the corresponding data are present. Parentheses show ranges.

| Measure | Frozen reference | Current Figure 1 | Paper 1 weight |
|---|---:|---:|---:|
| Infection deaths per year, millions | 7.7 (5.7–10.2) | 7.7 (5.7–10.2) | 8 points |
| Daily antibiotic users, millions | 100 (70–150) | 135 (100–170) | 8 points |
| Days with new infections per 100 person-years | 20 (15–30) | 35 (15–65) | 0 points |
| Bacterial sepsis episodes per year, millions | 70 (50–100) | 70 (50–100) | 5 points |

The death interval is a published 95% uncertainty interval. The daily-user
midpoint is illustrative. The other ranges reflect judgement. A person with
multiple acquisitions on one day contributes one acquisition day in Figure 1.
Figure 13 counts each episode. Its organism and clinical comparisons supply
the incidence score. The headline provides context only.

The death estimate covers 33 bacterial pathogens in GBD 2019. The model covers
a different set and excludes deaths involving only H. pylori or MDR-TB from
the headline. The organism mortality score also excludes these two rows.
Both are excluded from infection and carriage comparisons. The sepsis point and
range are assumptions about the bacterial subset of all-cause sepsis.
The [range registry](../data/v3/calibration_target_ranges_v1.csv) records
which intervals come from studies and which are derived. The seven
[historical overlay CSVs](../data/empirical/OVERLAY_PROVENANCE.md) remain
disabled.

### Interpreting the resistance score

The infection-resistance p99 check asks how large the gaps are near the
upper end of the distribution. For each eligible organism and drug pair,
the report takes the absolute percentage-point difference and divides by
the configured tolerance. It calculates the 99th percentile across those
uncapped distances. At the current defaults a distance of 4 corresponds
to 40 percentage points. The weighted score uses capped distances and can
still be computed from the available comparisons.

The [reviewed resistance targets](../data/v3/resistance_targets_v2.csv)
have separate eligibility flags for prevalence (1,161 pairs) and conditional
resistance level (1,043 pairs). These counts precede run-specific availability
checks. The [source register](../data/v3/resistance_target_sources_v2.csv)
and [review](../data/RESISTANCE_TARGETS_V2_REVIEW.md) explain the exclusions.
Fifteen withdrawn prevalence targets remain unassigned. The three explicit
zero priors for *T. pallidum* count as numeric targets. The *M. genitalium*
colistin pair is unassigned and excluded. A missing measurement for an
otherwise eligible pair can still make the tail check unavailable.

## Paper tables and figures

Run the [paper command](../README.md#paper-tables-and-figures) and open
`index.html` first. It lists the pages in the order below and marks any
that are unavailable or partial. An unavailable page means that the data were
missing. It does not mean that the value was zero. Each available figure has a web
page with PNG and SVG copies. A complete baseline run with its daily CSV can
supply every page below except 6C.

Like the snapshot, these pages compare a run with reference values. Some file
names and page titles contain “calibration”. They are retained for readers of
earlier results and do not mean that the model has been calibrated.

| Page | What it shows |
| --- | --- |
| Table 1 | Model summary |
| Supplementary Table S2 | Resistance comparison for each bacterium and drug |
| Figure 1 | Headline health and antibiotic use |
| Figures 2i, 2ii and 2iii | Resistance comparison for Gram-positive, enteric Gram-negative and other bacteria |
| Figures 2A and 2B | Diagnostic resistance comparison in hospital and in the community |
| Figure 3 | Antibiotic use by drug class |
| Figure 4 | Infection deaths by bacterium |
| Figure 5 | Carriage by bacterium |
| Figure 6 | Resistance trends by bacterium |
| Figure 7 | Serious resistance in hospital and in the community |
| Figure 8 | Infection death rate by region |
| Figure 9 | Antibiotic use by treatment context |
| Figure 10 | Sepsis onset context and time to effective therapy |
| Figure 11 | Antibiotic activity retained by bacterium |
| Figure 12 | Modelled resistance mechanisms by bacterium |
| Figure 13 | Acquisition and symptomatic incidence, plus selected clinical comparisons |
| Figure 14 | Infection deaths by region and by age group |
| Figure 15 | 30-day case fatality from the first AST order, with WHO bands and the all-acquisition comparison |
| Figure 16 | Clinical course and outcomes of bacterial infections by bacterium |
| Supplementary Figure S1 | Potential activity retained across available drugs |
| Supplementary Figure S2 | Resistance carried in the microbiome |
| Supplementary Figure S3 | Infection incidence in carriers and non-carriers |
| Supplementary Figure S5 | Diagnostic testing and targeted treatment |
| Supplementary Figure S6 | Number of new infections behind the percentages |
| Supplementary Figure S8 | Infection outcomes, with a detailed table |
| Diagnostic page 6A | Overall resistance trends |
| Diagnostic page 6C | Serious-resistance trends by bacterium (unavailable with the current output) |

The numbering has gaps. There is no Supplementary Table S1 and no Supplementary
Figure S4 or S7.

Tables are saved in `Tables/` and figures in `Figures/`. Each file name starts
with the page number, as in `Figures/Figure_6__resistance_trends_by_bacterium.html`.
The two diagnostic pages are `Figure_6A_old__resistance_trends.html` and
`Figure_6C_old__serious_r_trends_by_bacterium.html`.

When Figures 2i to 2iii, 2A and 2B have measurements, each saves the values it
shows in a CSV file ending in `_comparisons.csv`. Look for it beside the figure in
`Figures/`.

### Limits of the paper figures

- **Reports that combine runs.** Figures 2i to 2iii, 2A, 2B, 6 and 14 show means
  with approximate 95% confidence intervals. Most other charts that show a range
  use medians with the 5th to 95th percentiles. Both describe variation between
  runs. They do not cover uncertainty in parameters, reference values or model
  structure. A report on one run shows no such range.
- **Figure 1** shows the illustrative midpoint of 135 million daily antibiotic
  users with the 100–170 million sensitivity range. The Paper 1 score uses this range.
- **Figure 4** uses the registered uncertainty bounds for published mortality
  estimates and plausible ranges for derived estimates and provisional modelling assumptions.
  Lighter grey indicates less direct evidence. Outcomes without a suitable
  reference estimate remain descriptive.
- **Figure 5** divides closing carriage counts by the corresponding living
  population, summed over the observation window. Grey ranges are judgements.
  The [model description](../model_description/v3/MODEL_DESCRIPTION.md#carriage-and-resistant-carriage-in-figure-5-and-supplementary-figure-s2)
  gives the revised points, sources and interpretation.
- **Supplementary Figure S2** uses resistance among carriers in A. Panel B
  includes all eligible carriage measurements. C restricts both measures
  to organism–drug pairs with carrier-days and infection-days. D uses all
  living person-days at day start, including non-carriers. The text summary
  reports the exact inputs per run. The separate population-wide estimate
  for any resistant bacterium assumes independence across species.
- **Figure 3** counts current drug-days across the 61 prescribable antibiotics.
  A person on two drugs for one day contributes two drug-days. Nalidixic acid
  counts towards both quinolones (J01M) and the denominator. The report
  pools 2022–2025 before taking percentages. Grey bars and whiskers show
  review-informed estimates and their plausible ranges. The frozen rifamycin
  estimate predates the external TB component. The default paper comparison
  allows for TB treatment with a 3% share (1–7%). It rescales the other shares
  proportionally so all 28 sum to 100%. The footnotes compare five
  matched ATC groups with country median DDD shares and interquartile ranges
  and report AWaRe shares separately. Both comparisons exclude rifampicin.
  AWaRe is independent of the model reserve classification. The physical
  vectors retain 62 slots.
  AMR excludes the topical-only retapamulin slot from exposure totals and
  from infection, carriage and regional resistance comparisons. Fusidic
  acid represents systemic exposure. The frozen resistance reference still
  lists 61 drugs, including retapamulin. The internal reserve share uses the same drug-day
  units and the 17 drugs flagged by the model. That group overlaps several
  classes and does not add another bar to Figure 3.
- **Figures 2i, 2ii and 2iii** retain one pair of bars per class. Burgundy shows
  the mean across eligible drugs of the percentage of active infection-days
  with positive stored `any_r`. Baseline potency must be at least 0.15.
  Grey bars show review-informed estimates. The plausible ranges are ±20 percentage points for complete coverage and ±30
  for partial coverage (lighter grey), clipped to 0–100%. These ranges inform
  the Paper 1 resistance score. The historical diagnostic uses its own
  comparisons. The footnotes explain why tested isolates differ from all
  infection-days. They compare selected WHO GLASS 2023 estimates with the
  corresponding individual drug and bacterium across model infection-days.
  The CSV records contributors to each bar and the bounds.
  N/A means simulation data are missing. No grey bar means no usable reference.
  Use a fresh calibration snapshot for nalidixic acid. The simulation CSV
  layout has not changed.
- **Figures 2A and 2B** group each day of active infection by whether the person
  was in hospital at the start of that day. This is not where they acquired the
  infection. These figures retain the historical all-setting benchmarks.
  The historical benchmarks are common to both settings.
- **Figure 6** follows all 40 active bacteria in three panels with the same
  grouping and order as Figures 2i, 2ii and 2iii. Each annual percentage
  uses acquisitions for that bacterium. Years with no denominator leave a gap.
  Figure 6 and diagnostic page 6A need counts of new infections with
  resistance. The index marks them unavailable when those counts cannot be found.
- **Diagnostic page 6C** needs counts of new infections with serious resistance
  for each bacterium. The current output counts the people who acquire such
  infections each day, but not by bacterium, so this page is unavailable.
- **Figure 12** shows how often each modelled mechanism is present during active
  infection. It is not genomic surveillance data. One infection can have several
  mechanisms, so do not add the percentages. The current output does not measure
  how often at least one mechanism is present. A zero in that CSV field is not
  evidence that mechanisms were absent.
- **Figure 13** uses the [clinical cohort](v3_full_output_reporting_reference.md#clinical-pathways)
  from new snapshots. The plot shows all acquisitions and those ever symptomatic
  per 100 person-years. Grey diamonds and whiskers show 40 estimates and plausible
  ranges. Lighter grey marks provisional assumptions. For M. genitalium the
  provisional estimate is 0.4 (0.04–4.0) per 100 person-years. The all-site
  E. coli estimate includes urinary and gastrointestinal disease. The footnotes compare
  six clinical rates with their 2021 estimates and available source intervals.
  Paper 1 gives no acquisition-point weight to the eight mortality-derived
  estimates or the four organism comparisons covered by the Shigella,
  Campylobacter, typhoid and invasive Salmonella clinical checks. The historical
  diagnostic retains its own references. Earlier snapshots without the cohort
  can show acquisitions only. Mixed coverage is rejected.
- **Figure 16** uses the same episode counts as Figure 13. Summaries with
  the former Supplementary Figure S9 heading remain readable. Hospital acquired (%)
  divides episodes acquired while in hospital by all new episodes in each
  group, including asymptomatic infections. Admitted (%) counts first admissions
  among symptomatic episodes acquired outside hospital. The lower panel checks
  severe symptoms in gastrointestinal illness and first admissions during
  gastrointestinal, urinary, Campylobacter and Shigella episodes. Grey
  intervals are broad judgements. Multiple infections can share an admission.
  The upper panel retains all organisms. The colour scale shows
  percentages. A dash means no eligible denominator. The HTML includes tables
  for each organism, each site and observed combinations, plus scaled annual
  counts. For repeats, percentages are computed within each run before taking
  the median and the 5th and 95th percentiles. No site and no organism is a
  distinct-person statistic. A single admission or death can appear in more
  than one concurrent episode.
- **Figure 15** shows 30-day all-cause mortality after the first antimicrobial
  susceptibility testing (AST) order for an identified infection. Each row
  compares resistant and susceptible results for one marker. The episode
  remains eligible if it clears or the person dies before the result arrives.
  The shaded [WHO BPPL 2024 bands](https://iris.who.int/bitstream/handle/10665/376776/9789240093461-eng.pdf#page=43)
  apply to the resistant group only. The page pools counts before calculating
  percentages and unadjusted risk ratios. A dash denotes an undefined value.
  Expand **All acquisitions** to see the original comparison, including
  untested infections, from the 92 daily `cfr30_` columns. The two cohorts have
  different entry dates and resistance definitions. The page requires a new
  schema-18 run with all 1,460 baseline days in 2022–2025. See the
  [counting rules](v3_full_output_reporting_reference.md#30-day-case-fatality).
  Both comparisons remain outside the calibration score.

### Match a paper report to its run

The paper command reads the calibration snapshot and the summary CSV named inside
it. If that CSV has moved, place a copy with its original name beside the
snapshot. The command does not use another repeat in its place. If the
snapshot records a CSV checksum, the file must match it. If only different
copies are found, the command stops before publishing any results. If the
CSV is missing, pages that use only the snapshot remain available.

Snapshots combined in one report must all cover 2025 and use the same
reference set. Keep the verified files unchanged until the report is finished.

The checkout's reports in `paper_tables/` and
`paper_tables_resistance_targets_v2/` are archived. The
[resistance reference review](../RESISTANCE_REFERENCE_CORRECTION_REPORT.md)
explains the second set. Both keep their original values and definitions, and
the paper command does not change them. Earlier reports can use the same
number for a different figure, so match figures by title. To reproduce
historical results or run scripts written for them, use the Git commit that
produced them.

### Add a page of antibiotic exposure

Add `--include-exposure-diagnostic` to the paper command for an optional page
without a figure number. It shows the mix of drug classes that people infected
with each bacterium were taking in 2022–2025. The drugs were not necessarily
prescribed for that bacterium. The page needs the matching daily CSV and is
separate from Figure 12. It is saved as
`Figures/Diagnostic__antibiotic_exposure_by_bacterium.html`.

### Review-informed reference estimates and ranges

The standalone paper command checks the 158 **input** rows against the
pinned points, years and units. With complete current carriage data, the
default **display** register contains 187 rows. It omits seven carriage
references and four STI mortality references, and adds 40 hospital acquisition
comparisons. Some retained points and bounds also change. Earlier snapshots
and supplied registers can differ.

The Paper 1 calculation uses a fixed selection of reviewed ranges. The
historical diagnostic ignores those bounds. Supplying files for display
does not recalculate either score. Use both options together.

- `--target-ranges` takes a range file such as
  [the frozen CSV](../data/v3/calibration_target_ranges_v1.csv).
- `--point-targets` takes a CSV of the matching target values. You need to supply
  it, because the data directory does not include one. Its columns must be
  `target_family`, `target_key`, `target_year`, `central_value` and `unit`, in
  that order.

The command stops if the two files disagree. The page is saved in the report
directory as `supplementary/Calibration_target_plausible_ranges.html`. The
[range definitions](../data/CALIBRATION_TARGET_RANGES.md) explain what each kind
of range means.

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

As in grouped Figure 6, the numerator sums applied activity across organisms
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

From Stage 4C(i), use the [two-clear-day definition](v3_full_output_reporting_reference.md#sepsis-episodes-from-stage-4ci) for incident sepsis episodes. Figure 1 counts people entering sepsis. Figure 10 and Supplementary Figure S8 follow episodes for each organism. Figure 10 now includes effective treatment that clears the infection later on the same day. Use fresh simulations for comparisons with this definition. The CSV layout is unchanged.

Grouped Figure 1b shows a daily sepsis proxy for each bacterium, calculated
as in earlier reports. Divide the day's onset events by the end-of-day
active infection count minus the end-of-day sepsis flag count. An onset
survives a same-day recovery or death in the event count. A fading
infection can retain its sepsis flag after leaving the active count. This
ratio cannot estimate individual risk. Days with a zero or negative
denominator are excluded before smoothing.

Regional acquisition charts use home region for events and effective
region for population, so travel makes these rates approximate. The
home-region counts already include hospital acquisitions. The separate
hospital chart groups events by the region where the acquisition occurred.

### Interpreting the resistance ratio in grouped Figure 1d

The numerator counts people with resistant infections across all organisms.
The clinical infection denominator excludes *H. pylori*. When all three
MDR-TB fields are present, the reader subtracts resistant MDR-TB carrier
and non-carrier counts from the numerator and the MDR-TB infection count
from the denominator. These totals do not identify people with concurrent
infections. This ratio can exceed one and cannot estimate a distinct-person
probability of resistance after excluding a particular organism.

### Regional deaths

For current runs, the regional infection counts cover deaths in the model
scope. Background and toxicity counts have broader coverage. The combined
curve adds the reported causes. It does not estimate regional all-cause
mortality. The same distinction applies to the regional age charts.

The calibration snapshot and paper Figure 14 can use the schema-18 main CSV
without the optional scoped-death CSV. Keep its matching run manifest.
The reader checks the main CSV digest, run and repeat, ordered header, source
commit and executable identity. Each day, age counts must sum to their region
and regions must sum to the corresponding headline total, separately for sepsis
and other infection deaths. If the companion is present its identity and every
count must agree. A detached CSV cannot establish this scope.

The snapshot records the main CSV digest, labelled “Full CSV SHA-256”, and any
companion digest separately. Older versioned companion reports remain readable.
Both panels count the same people by effective region and age at death. Annual
counts use the population scale once. Age-specific rates use the sum of daily
regional population times the matching age share, divided by 365 for
person-years. No exposure gives an undefined rate. Zero observed deaths with
positive exposure give a zero rate. The separate bacterium and home-region
report counts overlapping associations.

### Grouped Figure 12 and the calibration snapshot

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

The ordinary Default reader parses the wide daily CSV in batches of 2,048
rows. The optional indexed route scans row boundaries and allocates arrays
for the selected columns across the requested days. These full-column views
and parallel renderers can require more memory. If the worker cannot reserve
the additional capacity, it uses the ordinary reader. The runner records
an eligible retry and its reason in the execution receipt. Both routes keep
the columns required for the requested figures and summary. Only a verified
current run with the default selection can omit the hospital sums already
covered by the separate count columns. Custom selections that need
these sums, earlier formats and unverified files retain their applicable
columns. Ambiguous mixed input falls back to the original parser.

The regional reader checks every day before retaining the reporting window.
A count read as a floating-point value at or above 2⁵³ may already have lost a
unit of precision. Such values are rejected. Exact integer counts are checked
as integers. Missing and non-finite observations remain invalid.

Cache entries are specific to the source and column selection. Keep the main
CSV, its run manifest and any companion files together. A new output directory
keeps a replay separate from earlier results.

## For report authors

The paper command and Job Runner read the same
[report list](../amr_simulation_output_analysis/paper_reports.json). It sets the
order, names and files of the paper reports and the reference set they use. Each
run takes the list from its reviewed Git revision. The list cannot be uploaded or
chosen separately.

### Change the report list

**No runner change needed.** Commit the list together with the matching code in
[make_paper_tables.py](../amr_simulation_output_analysis/make_paper_tables.py).
Leave `schema` as it is.

- **Add a report.** Copy a similar entry, choose a new `id` and add a call with
  that ID to `_paper_calls`. Set `group` to `projected` if the page reads selected
  daily columns. Use `indexed` if it needs complete rows or only the snapshot.
- **Change the order or wording.** Keep the entries of a section together. `label`
  and `title` appear in the results and the index. The heading on the page is set
  in the code, so change it there too.
- **Change a file name.** Edit `stem` and add the old name to `_RETIRED_PAGES`.
  Record all the old file extensions, including `_comparisons.csv` for a
  comparison. That lets the command remove the old files when it updates
  `paper_reports/` without touching unrelated files.
- **Retire a report or stop requiring it.** Remove the entry and the code that uses
  its ID, or set `required` to `false`. Give the reason under that ID in
  `withdrawals`. If the page is gone, retire its file name as above. Keep earlier
  reasons, because a Job Runner installation can skip revisions. Delete one only
  if the report becomes required again.

Keep the `id` of an existing report even if its printed number changes. For
example, the ID of Figure 8 contains `figure_7` and Figure 16 retains the
original `make_supplementary_figure_s9_clinical_pathways` ID.

**Runner change needed first.** Job Runner must support these before you use them.

- A new [reference set](#reference-sets-and-reporting-windows). Job Runner approves
  the manifest itself. A matching ID in the list is not enough.
- A new section, `kind`, field or output file type, or more files than Job Runner
  accepts.
- Different arguments or results for `validate_paper_reports` or
  `render_paper_report`.
- A new input file, an unsupported import or a dependency beyond the approved
  limits. For supported local helpers, keep the module beside the renderer,
  provide a direct import for the isolated worker and avoid circular imports.

Before you push, update the [page table](#paper-tables-and-figures) and the expected
pages in `test_publication_inventory.py` and `test_standalone_commands.py`. Do not
edit `_PRE_CATALOG_REQUIRED` in `test_paper_reports.py`. It catches a required
report that disappears without a reason. Job Runner draws pages only after the
simulation, so draw each changed page with the paper command first. Then run the
tests from the checkout root. Pull requests to `main` run the same tests.

```bash
"$py" -m unittest discover -s amr_simulation_output_analysis -t . -p 'test_*.py'
```

### Test the downloadable page

The standalone command can accept a page that Job Runner rejects. The
worker requires the exact approved stylesheet and a limited set of HTML
tags and attributes. Keep standalone styles, classes and navigation anchors
out of the worker output. Escape all displayed input values. Use the existing
plain table markup for downloads, and keep wide tables directly inside
the report section so the index can scroll each table separately.

The startup check uses a sample body. Test the actual pages before release.
In the matching Job Runner checkout, follow **Test paper reports with local
checkouts** in `workloads/amr/adapter/native-inputs.md`. Use a clean AMR
checkout with its parent commit. Confirm that the emitter tests ran, then
inspect the downloaded page and index. Check missing data too. A short
simulation cannot exercise the full 1,460-day diagnostic window in Figure S5.

### What Job Runner checks

- **At review.** The list is valid and its reference set is approved. Every report
  required by the last accepted revision is still required or has a reason. Job
  Runner reads the list as data and runs no AMR code. If a check fails, paper
  reports are unavailable for that revision. An older list is never used instead.
- **Before the simulation.** The code, list and reference files match the reviewed
  revision. Every listed report has a matching call in the code.
- **When publishing.** Each page comes from the verified CSV and snapshot of that
  run. It has all its files or says why it is unavailable.

### What a report can claim

These checks show which code, data and references produced a page. They do not show
that its method or conclusions are sound. Being listed or marked `required` is not
evidence either. New titles, labels and reasons should say what was simulated or
compared. They must not suggest that the model is calibrated or validated. Mark
missing data as unavailable or partial, never as zero.
