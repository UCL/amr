<a name="v3-full-output-reporting-reference"></a>

# AMR Full output reporting reference

This is the current native Full CSV contract. It describes output shape and
meaning, not equality of biological trajectories with another model. The
scientific model, input configuration, command, requested horizon, run identity,
source/build and binary must be recorded separately for each result.

## Exact layout and source of truth

Schema **11** has **64,859 columns**. It preserves the first 64,858 column
positions from schema 10 and appends one bone and joint window vector.
The header-line SHA-256 is
`a4eb10f4efc6cb2377a424241a04955e30a8be2151afb16652e88f06dcad5a2c`.
The [canonical header](../inputs/full-output-header.csv) gives every name in order.
The [field definitions](v1_current_v3_full_field_mapping.tsv) describe the units,
observation boundary, classification and availability of each family.
Each row covers zero-based positions `first_index + block * block_stride + offset * step`,
where `block` ranges from zero to `blocks - 1` and `offset` from zero to `width - 1`.
The example accessor refers to the first column in the family. The writer uses
the corresponding dimension indices for the remaining fields. The regional
columns interleave counts and sums. Never infer measurement status from a zero.

The 89 base columns include `diagnostic_cascade_collection_enabled` at
zero-based index 34. Families S02-S98 follow in their existing exact order.
`regional_resistance_collected` is at index 33,203, followed by 6 regions ×
42 bacteria × 125 cells: infected count, then a positive count and any-R sum
for each of 62 drugs. The regional address is
`33204 + (region * 42 + bacterium) * 125`; the two drug offsets are
`1 + 2 * drug` and `2 + 2 * drug`. Both collection flags are 1 in every
production Full row. Required collection failure is an error, not a flag-0
placeholder row.

Thirty-two cells contain semicolon-delimited vectors of 42 bacteria. Four STI fields each hold 219 nonnegative integer counts. One bone and joint field holds 150 counts.
Expanding these gives **67,192 numeric elements**. Column, expanded-element,
mapping-family and timepoint counts are different denominators.
Integer cells use integer display, other ordinary numbers use Rust Display,
elapsed years use three decimal places, S89 uses six, and rows end with LF.
Regional sums in the main file use the same formatting as their global peers.

The July schema-1 fixture, mapping and validator remain unchanged as historical
evidence. They do not define or select the current production format. A schema
version describes a reporting interface; it does not identify the underlying
biological model or guarantee matching numeric values.

## Rows, units and retention

`time_step` is the zero-based model epoch. `time_in_years` is elapsed model
time `time_step / 365.0`, not a calendar date. Policy option is 0 on this native
route; the run identifier is in `1..=1,000,000` and does not establish provenance
by itself. With explicit flags, Full mode requires `--output`. The
`--settings` and `--config` routes derive filenames from the run identity.
See the [standalone commands](../README.md#standalone-v3).

The native runner retains the exact requested contiguous epoch range. It does
not discard earlier requested rows to imitate upstream Full's [2022, 2026)
retention window. For a 1930-start run, that window is epochs 33,580–35,039.
Selecting it from a longer native file preserves the trailing-year totals
already formed from the preceding retained rows. Missing days are never
manufactured as zero rows.

A value may count people, person-bacterium memberships, person-bacterium-drug
memberships, records, events, courses, infection-days or person-days. These
units are not interchangeable. Daily flows are not cumulative totals.
Activity, resistance and MIC `*_sum` fields are sums, not means. Deriving a
rate or mean requires the correct corresponding denominator and a declared
zero-denominator rule. S89 alone contains ratios: region-age living counts
divided by the region's total living population; an empty region is
`0.000000`. `*_past_year` sums the retained row and at most 364 preceding
retained rows, so early windows may contain fewer than 365 days.

## Observation boundary and classification

The row combines start-of-day stocks, within-day flows and end-of-day stocks;
one row per day does not mean a single universal observation instant.

| Output | Boundary and membership |
| --- | --- |
| S24/S25 acquisition at-risk person-days | Start of day. Subtract every owned person-bacterium record with level > 0, including lingering episodes at or below INFECTION_EPS. Carrier and non-carrier parts are disjoint. |
| S26-S29 carriage context; S61 microbiome summaries | Keep their start-of-day observation. The model-driving resistance-profile journal also stays pre-rule. |
| S50/S51 identification and AST-ready stocks | End-of-day active infection records of living, born persons. S51 requires a result-ready panel, not just a test order. |
| S59, S62-S67, S69/S70 | End-of-day active infection records; activity means level strictly above INFECTION_EPS (0.001). |
| B06 hospital count; S44-S47, S64/S65/S67, S85 | Published membership is classified with the person's start-of-day hospital tag. This does not change live care state used by rules. |
| S68, S84/S85/S89, S90/S91/S93/S94 | Use the start-of-day effective-region tag; deaths retain their appropriate death-age boundary. Births use birth region and non-hospital status. |
| Regional resistance block | End-of-day active infection records, classified by home region, not current travel region. |
| S52/S57, S86, diagnostic entry setting | Retain their own declared tags; S86 uses acquisition region and the cascade keeps its entry setting. |

Post-rule stocks include same-day acquisitions and exclude same-day clearances,
fading inactive records and deaths as their definition requires. A blanket
one-day shift of an older pre-rule series does not reproduce these boundaries.
The current writer does not shift rows. Death context is captured before record
retirement; episode flows can be attributed back to their retained entry row.

## Resistance and MIC reporting

Reporting uses the stored-grid projection
`q = round(clamp(r, 0, 1) * 65535)` for the applicable infection or carriage
resistance lane `r` (S61 remains the D01 carriage snapshot). Positive means
`q > 0`; a sum is the exact sum of integer q numerators divided once by 65535.
Global, care-setting and regional resistance fields therefore use the same
reporting estimator. The native model keeps its original f64 resistance state,
predicates, model-read flags and feedback. No reporting conversion is written
back into that state.

S59's below-2 MIC proxy and S66's MIC sum also use `r = q / 65535` and the
native compiled pair potency `p`. S59 tests `r < 1 - 0.5/p`; none qualify for
`p <= 0.5`. S66 contributes `1 / (clamp(1-r, 1e-6, 1) * p)` when
`p > 1e-9`, otherwise `1e12`. These are model proxies, not measured laboratory
MIC concentrations. An absent or empty membership sums to zero; this does not
imply an unmeasured or unavailable value.

The regional writer uses bounded temporary storage and checked row merging,
not a dense full-horizon in-memory regional history. Epoch/length/hash errors,
truncation and non-finite data fail before publication. Optional regional
companions must read the same observations; they are not alternate definitions.

## Diagnostic cascade events (B20)

Every stage counts once per episode and is attributed to the episode's entry
day and entry care setting. This is separate from the current S50/S51 stock.

| Stage | Rule |
| --- | --- |
| 0 eligible | Open a qualifying symptomatic, active, testing-available episode after the identification delay. |
| 1 identification | Record the identified bacterium while that episode is open. |
| 2 AST | Require a result-ready panel and identification recorded in this episode. On a positive fading day (`0 < level <= INFECTION_EPS`), retain a panel that became ready at D17 before closing. Do not record stage 2 if the infection record physically retires that day. |
| 3 targeted start | Require an open episode with identification recorded in that episode, plus a genuinely new Targeted course and a selection-time event for this bacterium, identified and active when selected. A refresh or later same-day identification is not a new start. A valid selection event is not erased by later fade; no active-now observation gate is added. |
| 4 effective targeted | Keep the declared identified/start episode prerequisites and applied-activity criterion; no stage back-fill. |

The death-day observation uses the same event rules before episode closure.
These are output events, not changes to testing, prescribing or treatment rules.

## Death scope and toxicity stops

Global broad cause totals remain mutually exclusive person flows. For S90/S91,
the sepsis and non-sepsis infection cells include only deaths with a qualifying
headline model-scope contributor, as in schema 6. Their regional sums reconcile
with the corresponding S98 scalars; age cells reconcile with their regional
cells. Background and toxicity cells retain their broad cause definitions.
Other organism and syndrome attribution planes may contain several qualifying
records per dead person and must not be summed as distinct people.

`toxicity_drug_course_stop_events` counts courses stopped by the toxicity check
when the stop executes, including a stop followed by death later that day. It
is neither survivor-only nor cumulative and excludes ordinary cessation,
replacement and retirement after death. The reference revision of the earlier
engine counts the event at the same point. The older description of a count
limited to survivors is obsolete.

## 30-day case fatality

Zero-based columns 64,704 to 64,795 carry 23 groups of four counts, ordered as
[WHO BPPL 2024, Table A2.1](https://iris.who.int/bitstream/handle/10665/376776/9789240093461-eng.pdf#page=43)
read down each band from left to right. For each `cfr30_{bacterium}_{marker}_`
prefix the suffixes are `resistant_cases`, `resistant_deaths`,
`susceptible_cases` and `susceptible_deaths`. The
[observer](../src/engine_v3/resistant_case_fatality.rs) uses the stored marker
value at accepted acquisition. Values above 0.001 count as resistant.

On the row for day D+30, cases include all acquisitions on day D and deaths
include those cases whose owner died from any cause on days D+1 through D+30.
Mortality precedes acquisition within a step. Each category's case total
therefore equals its S17 count 30 rows earlier on a complete daily run.
Sum both Enterobacter categories for the genus. Repeated episodes count
separately, even after clearance, and one death may enter several rows.

For the standard run the eligible acquisition days are 33,580-35,009 inclusive.
Follow-up totals appear on days 33,610-35,039 inclusive. Zeros outside
that observation period do not estimate case fatality. A shortened run
only records completed follow-ups and cannot supply Figure 15 unless it
covers the entire baseline window.

## Hospitalisation and serious underlying illness

Zero-based columns 64,796 to 64,803 count distinct people. The first four
measure the population immediately before the mortality checks, after all
admissions and discharges that day. The remaining four count deaths on that
day using the person's location and illness status immediately before death.

| Field | People counted |
|---|---|
| `in_hospital_before_mortality` | In hospital |
| `in_hospital_with_active_infection` | In hospital with at least one infection above `INFECTION_EPS` |
| `with_serious_underlying_illness` | Serious underlying illness in any setting |
| `in_hospital_with_serious_underlying_illness` | In hospital with serious underlying illness |
| `deaths_background_in_hospital` | Background death in hospital |
| `deaths_background_in_hospital_with_active_infection` | Background death in hospital with at least one infection above `INFECTION_EPS` |
| `deaths_infection_in_hospital` | Sepsis or other infection death in hospital |
| `deaths_with_serious_underlying_illness` | Death from any cause with serious underlying illness in any setting |

Divide the sum of `deaths_background_in_hospital_with_active_infection` by
the sum of `in_hospital_with_active_infection` over the same days to estimate
the background death rate per infected inpatient-day. This includes all
organisms and residual active infections, regardless of acquisition setting.
The usual `number_in_hospital` stock has a different observation time.
For all-cause mortality during serious illness use
`deaths_with_serious_underlying_illness` and `with_serious_underlying_illness`.
These counts can overlap the inpatient counts. All deaths retain their
existing cause. A zero denominator gives an undefined rate.

## External treatment and recovery

Schema 9 introduced these zero-based ranges. The [column map](v1_current_v3_full_field_mapping.tsv) lists individual names in order. The three indications are H. pylori eradication, drug-sensitive TB and MDR/RR-TB.

| Positions | Observation |
|---|---|
| 64804–64806 | Accepted courses by indication before toxicity and mortality. |
| 64807–64809 | People receiving each treatment at the end of the day. |
| 64810–64812 | Drug discontinuations due to toxicity by indication. |
| 64813–64815 | Toxicity deaths during each continuing indication, without assigning causation to a particular component. |
| 64816–64818 | External only, both ordinary and external, and all ordinary users including those with both. Only the first and third sum to total users. The external-only group is part of Other. |
| 64819–64820 | Users after excluding rifampicin, then also excluding eradication-only components. |
| 64821 | Deaths selected only by the extra serious-illness check after ordinary mortality checks. A subset of background deaths. |
| 64822–64827 | Two groups of three counts. Symptomatic recoveries and the never-severe, never-septic subset. Each includes a total, those without a prescription for this episode and those without any concurrent exposure. |
| 64828–64840 | Drug-days by external indication and component. A component can be shared across indications. |
| 64841–64852 | Unique drug-days by component with only external indications. Subtract from the corresponding S58 field for ordinary exposure. |
| 64853 | Levofloxacin days exclusively for eradication, excluding overlap with TB or ordinary use. |

S58 continues to count each current person-drug combination once. S60 records concurrent exposure, irrespective of indication. A patient with both ordinary and external treatment contributes to the ordinary context in Figure 9. The extra summary in the calibration report shows the observed treatment window and coverage scenarios. The scenarios do not estimate DDDs. Treat the historic rifamycin share as a reference pending recalibration.

## STI window

The four STI columns (zero-based positions 64854–64857) are `sti_window_` followed by `chlamydia_trachomatis`, `neisseria_gonorrhoeae`, `mycoplasma_genitalium` or `treponema_pallidum`, in that order. Each is a vector of 219 semicolon-separated counts. Read the totals once, on step 35039 after a complete 2022–2025 window. Other rows carry zero vectors. A partial run cannot establish zero events. The model accumulates the totals per worker in fixed storage independent of population and number of days.

| Vector indices | Definition |
|---|---|
| 0–6 | New infections and the numbers of those infections ever symptomatic, specifically prescribed for, identified, with an individual susceptibility result, observed in hospital, and ever septic, respectively. Follow-up ends at clearance, death or the end of 2025. |
| 7–8 | All deaths during an active infection in the window and the subset with concurrent active infections. Includes earlier acquisitions. |
| 9–11 | New infections at ages under 15, 65+ and 15–49. These bands do not partition all ages. |
| 12–15 | Year-end samples at ages 15–49. Female cases, male cases, female population and male population summed over four samples. |
| 16–19 | Deaths in cell 7 by background, sepsis, non-sepsis infection and toxicity. These record the cause of death of the person. They do not establish attribution to the STI. |
| 20–21 | Incident episodes cleared by the end of the window and all episode-days observed during progression, including clearance days. |
| 22–28 | Indication-drug courses begun in the window with 1, 2–3, 4–7, 8–14, 15–28 or 29+ observed treatment days, then courses censored at window end. Same-day withdrawals before any observed dose are outside the duration distribution. |
| 29–32 | Planned single administrations, deaths before 15, deaths with sepsis in this episode and admission events triggered by a linked prescription. |
| 33–94 | New prescription links to this organism by drug, including a new use of an already active component. |
| 95–156 | Current drug-days for the indication, including treatment continuing after clearance. |
| 157–218 | Incidental drug-days during infection, with no prescription link to this episode. |

The three drug blocks follow the 62 S58 columns in order. A shared physical prescription can appear in more than one indication. Use S58 for totals across drugs or conditions. Treatment days are observed after the toxicity and mortality steps. Decaying residual levels can have a biological effect without adding an administration day.

## Bone and joint window

The last column (`bone_joint_window`, index 64858) contains 150 nonnegative counts separated by semicolons. As for the STI fields, only day 35039 of a run covering the whole 2022–2025 window reports totals. A partial run is insufficient. Select baseline rows before interpreting the vector.

| Zero-based cells | Meaning |
|---|---|
| 0–2 | Incident syndrome 9 episodes, the subset due to *S. aureus*, and all *S. aureus* acquisitions at any site. The incidence denominator is the sum of daily population divided by 365. |
| 3–6 | Incident episodes ever symptomatic, ever observed in hospital, ever septic and ending in death. A hospital stay or death can have another cause. |
| 7–10 | Losses of immune control and counts of returns of symptoms during linked therapy, off therapy after a linked exposure, or before any linked exposure. Multiple events per episode are possible. |
| 11–13 | Treated episode-days, indication-linked drug-days and the subset of episode-days following complete clearance. Two simultaneous drugs for one indication count as one treated day. A shared drug can have more than one indication. |
| 14–18 | New plans, then plans for 14, 28, 42 and 84 days. |
| 19–21 | Courses started during the window still open at the last observation, early interruptions drawn during the window and new courses using ordinary stopping. |
| 22–27, 28–33, 34–39 | Time from acquisition to first symptom resolution, first immune control and definitive clearance respectively. Day 1 includes acquisition. Direct clearance can bypass immune control. |
| 40–45 | Observed treatment days per closed course begun in the window. Counts include treatment after clearance. A gap contributes no treatment days. Withdrawals before the first observed dose are excluded. |
| 46–87 | Incident episodes in the same 42-organism order as the acquisition vector. |
| 88–149 | Linked drug-days in the 62-drug S58 order. |

Each six-cell distribution uses 1–7, 8–14, 15–28, 29–42, 43–84 and 85+ days. Follow-up of incident episodes stops at clearance, death or the end of 2025. The distributions include only events observed by that point. Calendar drug exposure includes earlier acquisitions and treatment after clearance. Episode-level prescribing counts are unsuitable for summing across concurrent indications to estimate unique people.

## Zeros, missingness and deliberate differences

Every row has exactly 64,859 cells. Blank, NA, null and sentinel cells are not
supported. Non-finite or missing required observations fail the write.
Exactly **4,285 specified columns** are fixed compatibility placeholders:
B27; S32-S34; S39; S48-S49; S71-S80; S92; S95-S97. Their zeros are not
observations. Other observed cells may legitimately be zero. There are 60,573
populated or derived columns; an observed zero and S89's empty-denominator
zero have separate meanings from a compatibility placeholder.

The following differences from the historical reference above are intentional.

- AMR keeps every requested row. The earlier engine filtered Full output
  and used different rules for naming files.
- Populate S03 and S35-S38 (210 columns) with real native prevention,
  microbiome acquisition and clearance event counts; upstream Full suppresses
  those counters. Their units remain per-event, not distinct people.

The B17 serious-resistance definition matches the audited reference for
the earlier engine. MDR-TB is
excluded from marker eligibility because rifampicin resistance is part of
the definition of MDR-TB (upstream `95c9a51`; DR-08, aligned 19 October
2026).

Sepsis timing is aligned with the pinned original: B06 `number_with_sepsis`
and S09 count end-of-step flags, including a same-day fading septic record
until the next onset stage. The next hospital evaluation sees the carried
flag; the early clear precedes onset, treatment and mortality. Other active
clinical memberships and physical-retirement rules are unchanged.

S35/S36 split applied microbiome-acquisition events using the above-0.1
treatment-activity snapshot. S37/S38 split actual clearance events using the
current-treatment membership snapshot after the activity rebuild and before
acquisition/clearance work. These are different declared predicates; neither
is replaced with a generic 'on antibiotics' label.

These are not permissions to change model dynamics, suppress true outputs,
invent zeros, or claim matching biological values. Differing trajectories or
parameters do not by themselves establish a column-definition defect.

## Verification and historical results

For a Job Runner archive, follow [Reports from a Job Runner Raw ZIP](../README.md#reports-from-a-job-runner-raw-zip).
The reader checks the recorded commit and the names, sizes and SHA-256
digests of declared files. The status of a plot or table also depends on
which observations the run supplies.

When checking the structure, compare the header with the
[reference CSV](../inputs/full-output-header.csv), verify
that the retained days are contiguous, and compare the run ID, row counts
and filenames with the matching manifest. These checks alone do not prove
scientific equivalence. In particular, ownership at the start of a step
for S24 and S25 cannot be recovered from post-rule observations alone.

The older schema-1 validation material describes a different exporter.
Retain its original definitions and use matching source and tools when
reviewing those results.
