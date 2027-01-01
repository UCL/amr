<a name="v3-full-output-reporting-reference"></a>

# AMR Full output reporting reference

This is the current native Full CSV contract. It describes output shape and
meaning, not equality of biological trajectories with another model. The
scientific model, input configuration, command, requested horizon, run identity,
source/build and binary must be recorded separately for each result.

## Exact layout and source of truth

Schema **18** has **64,880 columns**. It preserves the column positions
from schema 17 and appends the first-AST-order case fatality window.
The header-line SHA-256 is
`851308f970219dd05e1c13027d83a5afb3a0b029bbd7125136a548fab9c977d9`.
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

Thirty-two cells contain semicolon-delimited vectors of 42 bacteria. Four STI fields each hold 219 nonnegative integer counts. One bone and joint field holds 150 counts. The CDI field holds 628 counts on the reporting day and a two-zero marker otherwise. The bloodstream and clinical pathway fields hold 840 and 11,340 counts respectively on that day and the same two-zero marker otherwise. The diagnostic contact and first-AST-order fields hold 90 and 115 counts respectively on that day and two zeros each otherwise.
Expanding these gives **80,221 numeric elements on the complete window row (67,218 on other rows)**. Column, expanded-element,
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
| 4 effective targeted | Require recorded identification and a new targeted start. Count qualifying activity from any current targeted drug before clearance, including on the clearance day. |

The death-day observation uses the same event rules before episode closure.
These are output events, not changes to testing, prescribing or treatment rules.

## Diagnostic contact window

Column 64878, `diagnostic_contact_window`, contains ten consecutive groups of nine
counts in primary syndrome order (1–10). It is populated on day 35039 for a
complete baseline window and contains `0;0` on other rows. Count acquisitions
during 2022–2025 followed by clinical attention by window end. Include brief
episodes and sepsis-only presentations. Each episode counts once. The first
count matches the attendance cell of the clinical pathway for that site.
The separate external treatment streams for H. pylori and TB are excluded.

| Offset | Episode observation |
|---:|---|
| 0 | Clinical attention |
| 1 | Identification |
| 2 | AST ordered |
| 3 | First result before the end of active infection |
| 4 | First result on the day active infection ends |
| 5 | First result later, by window end |
| 6 | Pending order transferred to follow-up at the end of active infection |
| 7 | First targeted start with identification alone |
| 8 | First targeted start with a result available at selection |

The end of active infection means clearance or loss of activity at the
reporting threshold. Use offsets 3–5 for total observed reports and their
timing distribution. Offset 5 is a subset of 6. Subtract reports from orders
to obtain orders without observed results, including deaths and censoring.
Detached orders retain the original site even after reinfection. Only an
actual report contributes. Death before completion and follow-up past 2025
cannot add a report. Offsets 7 and 8 partition first targeted starts. The
prescribing step precedes reporting, so a new result later that day does
not qualify for offset 8. These are observations of availability only.

The bars in S5 use the separate B20 eligibility cohort, including follow-up
to the simulation horizon. The snapshot instead divides summed S50 and S51
by matching S02 infection-days over the window, excluding the two external
treatment streams. S51 divided by S50 describes result availability among
identified infection-days. Denominators of zero are undefined.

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

### First AST order cohort in Figure 15

The final column, `ast_order_cfr30_window` at zero-based index 64,879, is
`0;0` until day 35,039. A complete baseline window ends with a vector of 115
nonnegative integers. Each of the 23 groups in the order given below contributes
five values. They are eligible first orders, resistant cases, resistant deaths,
susceptible cases and susceptible deaths. The first value counts orders at
entry. The other four are accumulated only after complete follow-up. Check that
the two case counts sum to the order count, that deaths do not exceed cases,
and that markers covering the same organism agree on total cases and deaths.

Include each identified episode once on its first order day D in 33,580–35,009,
independent of when the infection was acquired. A first order before that
window cannot be replaced by a repeat order. Mortality is checked before
testing each day. Count all-cause deaths on D+1 through D+30 inclusive, even
after clearance or before the report would have reached the clinician.
For each marker classify a positive simulated AST value as resistant. Use
the specimen frozen at order and the model's reporting error for the
scheduled result day. Projecting this value changes no treatment decisions.
The cohort differs from S5, which starts from acquisition or diagnostic
eligibility. No order-based comparison can be recovered from earlier
acquisition counts or marginal testing totals.

### All acquisitions in the expandable table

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

The bone and joint column (`bone_joint_window`, index 64858) contains 150 nonnegative counts separated by semicolons. As for the STI fields, only day 35039 of a run covering the whole 2022–2025 window reports totals. A partial run is insufficient. Select baseline rows before interpreting the vector.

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

## CDI window

The field (`cdi_window`, index 64859) is a semicolon-delimited vector. Read the 628 counts once, on step 35039 of a full 2022–2025 window. Other days contain the short marker `0;0` to avoid storing over 600 unused zeros each day. A missing window cannot establish zero events. Allow at least 90 days of preceding history. The analysis reader flags a short lead-in.

**Cohorts.** A symptom onset includes a return of symptoms after clinical recovery. A symptom-free interval with continuing sepsis alone does not constitute recovery. The calendar-year numerator is the number of episodes, and several episodes can belong to one person. Incidence uses person-days divided by 365. The clinical and surveillance definitions are proxies. V3 does not store stool specimen dates, toxin results or a microbiological distinction between relapse and reinfection.

| Cells, zero-based | Contents |
|---|---|
| 0–7 | Symptom onsets, community onsets, inpatient onsets, community onsets within 84 days of discharge, cases aged under 18, 18–64 and 65+, and identifications during symptomatic episodes. |
| 8–11 | Surveillance proxy. An index identification follows a gap of over 56 days. Look for another identified symptomatic episode 14–56 days later. |
| 12–15 | Clinical proxy. Return of symptoms within 28 days from the final linked treatment day among people recovered by the first drug-free assessment after a course with a directed agent. |
| 16–19 | Symptom return 1–56 days after clinical recovery regardless of treatment or identification. |
| 20–23 | Of the returns counted at 16, same record or new acquisition, then the subset following an earlier recurrence. Cell 23 counts follow-up days with additional antibiotics. |
| 24–28 | Reviews of concomitant treatment, drugs withdrawn by review, linked courses starting, treated days and the subset on treatment for recurrent episodes. |
| 32–45 | Pairs of assessed and positive carriage counts at linked treatment start, clinical recovery, first drug-free assessment and 7, 14, 28 and 56 days after the last linked treatment day. Death and administrative end truncate observations. |
| 48–55 | Recovery and return pairs, by community under 65, community aged 65+, hospital under 65 and hospital aged 65+ at recovery. |
| 56–61 | Clinically eligible course and return pairs by first directed agent, in order oral vancomycin, fidaxomicin and metronidazole. |
| 64–71 | Starts by first linked agent, then linked drug-days after identification. Each set uses vancomycin, fidaxomicin, metronidazole and other. A linked drug can be empirical. |
| 72–76 | Courses ending during the window with fewer than 8, 8–10, 11–14, 15–28 and 29+ treatment days. Concurrent components count as one treated day per person. |
| 77–81 | Onsets in the five population age bands, 0–5, 6–14, 15–49, 50–79 and 80+. |
| 82–85 | Returns before and after the first additional antibiotic day following recovery, then person-days at risk in these groups. Exposure status changes the next day. |
| 86–88 | First directed agent starts in the three-agent order above. |
| 90–95 | Entry and return pairs with complete calendar opportunity for follow-up, in surveillance, clinical and recovery order. Death remains a competing event. |
| 96–197, 198–299 | Symptomatic episodes and exposed person-days respectively for a 30-day lookback. |
| 300–401, 402–503 | The corresponding two blocks for a 90-day lookback. |
| 504–565, 566–627 | CDI-linked drug-days and their recurrent subset in the usual 62-drug order. |

Unlisted positions are reserved zeros. Each block of 102 contains any prior antibiotic, the 62 individual drugs in catalogue order and the 39 internal classes in enum order. For each exposure, merge overlapping intervals separately within each person. A prescription active from day S up to but excluding day E contributes prior exposure on days S+1 up to but excluding E plus the lookback length. Exclude the symptom day from the lookback. Incidence without exposure uses the complement of the any-antibiotic group. A person can contribute to several drug or class rows. The onset setting uses the hospital state on the symptom day. Recent discharge does not identify the origin of infection.

Each four-cell outcome block at 8, 12 or 16 is ordered as return, death before return, completion without either event and administrative censoring. The reported headline percentages use cells 90–95 to exclude late entrants consistently, even if their outcome was already observed. Stratified descriptive counts retain all entrants. A new course can follow clearance, and follow-up of a previous course can overlap later therapy. Counts cannot establish the causal effect of an antibiotic.

## Bloodstream window

Columns 64860–64869 (zero-based indices) are `syndrome_1_infection_acquisition_events` through `syndrome_10_infection_acquisition_events`. They count every accepted organism episode by primary syndrome on each day. Their daily sum matches the sum of `infection_acquisition_events_by_bacteria`. The existing S82 `..._people_count` fields still select one valid syndrome per person-day. Use the new event fields for syndrome incidence.

Column 64870, `bloodstream_window`, contains a single semicolon-delimited vector of 840 unsigned counts at step 35039 when all 1,460 daily steps from 33580 through 35039 are present. Every other row contains `0;0`. The analysis requires the complete observation window. A missing window cannot establish a zero rate.

For zero-based bacterium index `b` in catalogue order and primary syndrome number `s` from 1 through 10, the offset is `2 * (10 * b + s - 1)`. The first count is all episodes acquired in the window in that cell. The next is the subset with bloodstream involvement by the end of the window. Both counts agree for site 4. The two inactive catalogue entries remain zero. The analysis checks the acquisition totals against both the daily syndrome and the daily organism counts.

Each cell follows incident infections to clearance, death or 31 December 2025. Prior infections are excluded even if they first spread during follow-up. Late acquisitions have less time to spread. The second count records a biological event regardless of recognition. A later return of blood involvement within one episode cannot increment it again.

- Primary, secondary and combined rates use the sum of daily living populations divided by 365 as person-years. Primary counts come from site 4. Secondary counts sum the involved subset over the other nine sites.
- For the distribution of origins, divide each involved subset by the total involved across all sites for that organism. Include primary systemic disease. Report the three Salmonella groups separately and as a subtotal because site 4 includes systemic proxies.
- For the proportion spreading, divide each secondary count by all acquisitions at that site and for that organism. The denominator includes asymptomatic infections. An empty denominator is reported as `n/a`.

## Matching carriage counts in the analysis

S30 (carriage) and S31 (carriage with any resistance) use closing stocks.
Figure 5 compares S30 with the same day's total population. S2 panel A uses
S31 divided by S30. For drug-specific resistance in S2 panels B and C, pair
each opening S61 observation with **the previous day's S30**. Panel D uses
the previous day's living population for its denominator. These are ratios
of totals over matched days. In a full baseline run, match steps 33580–35039
to 33579–35038. No earlier day is needed for the end-of-day comparisons.
S24 measures people at risk and excludes owned infections, so it cannot
replace an opening carriage count.

## Inpatient antibiotic use and course starts

Schema 15 appends these daily counts after the clinical pathway vector. Earlier
columns retain their positions. Inpatients are survivors classified by hospital
status at the start of the day, consistent with number_in_hospital. Treatments
are current at day end and include external indications.

| Index | Column | Measurement |
|---:|---|---|
| 64872 | inpatient_antibiotic_users | Distinct inpatients taking any antibiotic |
| 64873 | inpatient_antibiotic_drug_days | Current inpatient person-drug pairs |
| 64874 | inpatient_multiple_antibiotic_users | Distinct inpatients on at least two drugs |
| 64875 | antibiotic_course_starts | Current person-drug pairs newly started or restarted today in all settings |

The earlier new_drug_initiations_count counts people with one or more such
starts. A continuation or a second indication using the same physical course
does not count again. A same-day stop before the observation is excluded.
For concurrent use, taking_two_drugs_count includes people taking three or
more drugs. The old separate multiplicity bins remain compatibility zeros.

## Hospital admissions

Two daily event counts record hospital admissions, in zero-based order.

| Index | Column | Event |
|---:|---|---|
| 64876 | hospital_admissions_ordinary | Successful entry via the ordinary admission decision |
| 64877 | hospital_admissions_drug_triggered | Successful entry for antibiotic placement, including an OPAT decision that leads to admission |

An event counts once on entry regardless of concurrent infections, survival
to day end or later discharge. A readmission is another event. These are
all-person flows on every day. The episode pathway below instead records
the first linked admission during each community-acquired infection.

Divide the total entries by living person-days / 365 to obtain the annual
rate per person. Hospital person-days divided by entries approximate mean
stay. The numerator sums number_in_hospital (start-of-day status among
survivors), so window boundaries and deaths can affect this ratio. Use
the same denominator for inpatient antibiotic prevalence.

## Clinical pathways

The main-CSV column, `episode_pathway_window` (zero-based position 64871),
contains 11,340 semicolon-separated counts on step 35039 of a complete 2022–25
baseline window. Other rows and incomplete windows use `0;0`. The marker
does not represent observed zero events. No new file or daily history is needed.
The first cell for bacterium index `b` and one-based primary syndrome `s`
is `27 * (10 * b + s - 1)`. Indices use the same order as `bloodstream_window`.
The reporting code checks all 420 acquisition counts against that vector
and both independently accumulated margins before publication.

| Offsets | Episode counts, in order |
|---|---|
| 0–4 | All acquisitions, symptomatic, severe, consulted, linked to antibiotic treatment |
| 5–7 | Acquired in hospital, admitted after acquisition outside hospital, sepsis |
| 8–12 | Death from sepsis, another infection, background causes or toxicity, then still open at window end |
| 13–17 | Among symptomatic episodes, consulted, treated, hospital acquired, later admitted, septic |
| 18–22 | As for 8–12, restricted to symptomatic episodes |
| 23–25 | Among symptomatic community acquisitions, first ordinary admission, first drug-triggered admission (including the OPAT rule), admission after an earlier severe day |
| 26 | Symptomatic episodes with both a consultation and linked treatment, in either order |

Each acquisition contributes once at clearance, death or the final observation.
The active record carries only an observation tag for its initial setting and
first admission. Later symptoms or secondary spread do not create new episodes.
Episodes already present at the window start are excluded. The STI and other
longer episodes are followed to the same endpoint without the optional
journey logger's day limit. Open cases can contribute milestones already seen.

Contacts include inpatient assessments. Treatment includes an existing
course newly linked to this indication. Drug presence alone is insufficient.
Clinical events are not required to occur in any particular order. Sepsis can
occur without ordinary symptoms. A death is the person's recorded cause
while this episode was present and is not necessarily due to this organism.
The death total is the sum of cells 8–11. Do not add it to the headline
person-level death count.

For annual numbers, divide an episode count by the observed person-years
and multiply by the reporting population. Use 100 times the count divided by
person-years for the incidence rates. Figure 16 uses 5/0 for the percentage
acquired in hospital, including asymptomatic episodes. Clinical percentages
use 1/0 for symptoms, 2/1 for severe illness, 13/1 for care, 14/1 for treatment,
16/(1−15) for admission, 17/1 for sepsis and the sum of 18–21 divided by 1
for death. Here the numbers denote cell indices. Sum counts before computing
an organism or site percentage. Use an unavailable value for a zero denominator.

## Zeros, missingness and deliberate differences

Every row has exactly 64,880 cells. Blank, NA, null and sentinel cells are not
supported. Non-finite or missing required observations fail the write.
Exactly **4,285 specified columns** are fixed compatibility placeholders:
B27; S32-S34; S39; S48-S49; S71-S80; S92; S95-S97. Their zeros are not
observations. Other observed cells may legitimately be zero. There are 60,595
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

### Sepsis episodes from Stage 4C(i)

The Stage 4C(i) sepsis fields retain their earlier positions in schema 17. For comparisons across revisions, check the source commit. Earlier runs could count a one-day interruption as a new onset and miss effective therapy on the day of definitive clearance. Regenerate the simulation to use the revised definitions.

- B07 counts new episodes per person. The person's last septic flag must have been clear for two consecutive days before another onset counts. The recovery day counts as the first day. A new organism can have its own onset during the same person-level episode.
- S10 and B21–B22 use organism episodes. If the same infection resumes sepsis after one clear day, the original onset, antibiotic context, time to first effective treatment and mortality clock are retained. Clinical assessment and treatment remain immediate. The minimum time to another recovery draw uses the current uninterrupted spell.
- B22 records effective therapy for survivors after step 10 activity and before step 11 clearance. A qualifying current drug is counted once, even if it clears the infection that day. Death uses the pre-removal observation. A second clear day closes a pending recovery before new treatment can be credited. Definitive clearance closes follow-up immediately. B20 uses the same pre-clearance activity boundary from schema 17.

B06 `number_with_sepsis`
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
