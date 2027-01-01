# V3 calibration and clinical plausibility checklist

The [Stage 5A(i) review of Figure 1](calibration/v3/Stage_5A_i.html) and its
[provisional target register](calibration/v3/stage_5a_i.json) document the
proposed comparisons and the original scoring rules. Open the HTML locally
for the interactive examples. Neither file supplies inputs to the simulation
or changes how the calibration summary is scored.

The [Stage 5A(ii) review](calibration/v3/Stage_5A_ii.html) and [incidence
register](calibration/v3/stage_5a_ii.json) separate symptomatic illness from
acquisition. For new targets, update the sources and figure groups in
`amr_simulation_output_analysis/target_references.py`. Edit the explanations in
[manual section 12.1](../model_description/v3/MODEL_DESCRIPTION.md#sources-by-paper-figure)
in context. Keep the figure groups and citations in the same order as the register.
Check both with `python -m unittest amr_simulation_output_analysis.test_target_references`.

Use after structural development. Record the commit, resolved settings, calendar window, run IDs and random seeds for every comparison. This is a work list. The comparisons below have been deferred.

## Antibiotic use checks after Stage 5A(iv)

- [ ] Confirm the four daily antibiotic use counts in a full-size schema-18 run. Review inpatient treatment prevalence, drugs per treated inpatient and the proportion receiving two or more. Compare with hospital surveys only after matching population, products and observation time.
- [ ] Compare unique users, drug-days and initiations per person-year across the four coverage scenarios where supported. Check the daily DDD conversion assumptions and separate H. pylori and TB use.
- [ ] Review Figure 3's five WHO comparisons, total cephalosporin use and AWaRe shares. Separate the reported Access share from the policy objective. Keep rare classes descriptive.
- [ ] Check course lengths in journeys, including switches, shared courses and incomplete follow-up. Review 1–3, 4–7, 8–14, 15–28 and longer courses. The period ratio of drug-days to starts cannot give this distribution.
- [ ] Review Figure 9 against the inpatient subset of empirical, targeted and prophylactic treatment where those denominators can be matched. The current whole-population split alone cannot establish the inpatient mix.

## Carriage checks after Stage 5A(vi)

- [ ] In the next full-size run, compare Figure 5 with the working all-age ranges, particularly pneumococci, H. influenzae, M. catarrhalis and streptococci. Review C. difficile with symptomatic incidence, recent healthcare contact, prior antibiotics and recurrence.
- [ ] If all-age discrepancies would affect antibiotic policy conclusions, consider age-specific carriage for S. pneumoniae, H. influenzae, M. catarrhalis, S. pyogenes, S. agalactiae, N. meningitidis and C. difficile. Compare children and adults separately where possible. The current CSV cannot recover these breakdowns from population age counts.
- [ ] Check the S2 population proxies for ESBL-producing E. coli, MRSA and VRE against appropriately sampled populations. Review hospital versus community coverage and sensitivity to the marker definitions. Do not use the independence approximation as a calibration target.

## Sepsis and hospital utilisation after Stage 5A(vii)

- [ ] On a full-size run, compare sepsis onsets per person-year, occupancy, admissions by route, hospital days per admission and inpatient antibiotic use. Check overall totals alongside the mix of infections.
- [ ] During parameter calibration, assess severe symptoms per symptomatic episode separately from first hospital admission per symptomatic community episode. Check gastrointestinal and urinary infections and the individual Campylobacter and Shigella comparisons first. Review the relative frequency of ordinary and drug-triggered admissions.
- [ ] Use journeys to compare admission after the first severe day among those still outside hospital and to distinguish one-day severe episodes. The prior-severity percentage in the report conditions on admission. It cannot give the reverse probability.
- [ ] Compare Figure 15 first-order and all-acquisition denominators, 30-day fatality and risk ratios. Review small counts and the timing of specimen collection. A change in testing practice can change the case mix. Keep both comparisons outside scoring.
- [ ] Check the relationship between sepsis and clinical recognition separately. All infection deaths divided by sepsis onsets is not sepsis case fatality. Defer matched all-cause follow-up and any further structural assessment until the existing calibration checks have been evaluated.

## Diagnostic comparisons after Stage 5A(viii)

- [ ] Check each S5 attendance denominator against the same primary site in Figure 16. Compare urinary, gastrointestinal and respiratory identification and AST availability. Review admissions alongside these percentages.
- [ ] Check first targeted starts with and without an available AST panel, time of reporting relative to clearance, and orders still without results at death or the cutoff. Use journeys to check effects on continuing prescriptions.
- [ ] For a later diagnostic policy comparison, use the attended cohort and compare timing from a common clinical event. Check rapid testing with comparable stewardship against the bloodstream evidence listed under S5 in manual section 12.1. A delay from acquisition is different from laboratory turnaround time.
- [ ] Review Figure 9 background prescribing alongside inpatient targeted use, and the 2024 US CDI surveillance definitions alongside recurrence in the separately planned treatment comparison.

## Before fitting

- [ ] Establish a full-size baseline. Review the definitions and sources of the calibration targets before tuning. Distinguish infection acquisition, symptoms, clinical attendance, identification, laboratory results and antibiotic exposure.
- [ ] Compare non-severe first community contacts by syndrome and region. Check treatment that day, treatment later, subsequent severe symptoms and admission separately. Review UTI and gastrointestinal prescribing, and the balance of empirical agents across all sites. Test sensitivity to the provisional community multipliers 0.10 (odds) and 0.20 (drug score) and the sepsis term of 9.0.
- [ ] Compare empirical choices in sepsis with and without a visible focus, primary bloodstream infections, severe and ordinary urinary presentations by admission status, and gastrointestinal illness by age and region. Check targeted switches after identification again before considering a retention rule.
- [ ] Compare control before the first severe day, hospitalisation and subsequent prescribing among initially non-severe presentations. Examine Campylobacter admissions among symptomatic episodes separately from admissions among all acquisitions. Review the incidence denominator. Separate one-day severe spells and longer illness.
- [ ] Verify test order, result and next decision dates including after clearance. Compare courses still continuing at the decision, actual stops and total days of therapy. Test the provisional recovered AST stopping probability against zero and one. Keep the specimen fixed when comparing changes in turnaround time.
- [ ] Check clinical versus drug-triggered admission and the cefuroxime route assumption. Review the simplified hospital access restrictions for linezolid and tedizolid. Count simultaneous journeys for one admission only once.
- [ ] Check failure assessment, including previously supervised treatment, deferrals and later access. Recheck initiation after contact in sepsis with and without ordinary symptoms, late AST results and recurrence on unchanged therapy.
- [ ] Check that retapamulin exposure remains zero. Compare systemic fusidic acid use with systemic consumption data, excluding topical formulations. Revisit the provisional 0.05 microbiome disruption input if comparative evidence or sensitivity analyses justify it.
- [ ] Review primary and secondary bloodstream rates together by organism before changing spread, sepsis or mortality probabilities. Separate the three Salmonella groups when comparing with surveillance. Compare urinary origin among *E. coli* bloodstream cases with source studies. Check the converse fraction of UTIs developing bloodstream involvement separately. Review enteric spread, short follow-up at the end of 2025 and clinical recognition.
- [ ] Revisit the provenance, geography, age range and case definition of the provisional CDI incidence reference of 25 per 100,000 per year. The old reference counts model acquisitions. Review the 5% carriage and 50% hospital acquisition references. Match recent healthcare contact, hospital onset and post-discharge cases to the comparator where possible.
- [ ] Interpret journeys in daily step order. Compare a new diagnostic result with the next eligible decision for that infection. Separate intervening recovery, clearance, death and incomplete follow-up. For faster identification and AST policies, check sensitivity to the timing of results relative to prescribing.
- [ ] Inspect infection journeys. Include spontaneous recovery, failure, switch after AST, residual infection, secondary bloodstream involvement, CDI symptom return and prolonged treatment. Check the timing of diagnosis, treatment, discharge and clinical recovery.
- [ ] Review sepsis eligibility and mortality among enterococcal infections, background mortality during serious illness, bone and joint incidence and duration, and attribution of drug use to persistent STIs and the external TB and H. pylori indications.
- [ ] Check whether the new disruption response changes the distribution of carriage, resistance, incidence, treatment days and sepsis across organisms and settings. Examine long courses and simultaneous drugs. Vary the ceiling, decay, drug weights and post-CDI susceptibility separately.

## Simulated comparisons for clinical plausibility

- [ ] **CDI treatment comparison, deferred from Stage 4B(iii)(f).** Use comparable symptomatic, identified, treatment-eligible patients. Allocate oral vancomycin or fidaxomicin independently of severity and access, or replay matched starting states in separate arms. Reproduce the trial eligibility, response and follow-up definitions. Compare initial clinical cure, recurrent symptoms within 28 days after completing therapy among those initially cured, sustained response, competing death and loss to follow-up. Inspect subsequent antibiotic use, carriage and disruption. Compare with [Louie et al.](https://www.nejm.org/doi/full/10.1056/NEJMoa0910812) and the [IDSA/SHEA pooled analysis](https://www.idsociety.org/practice-guideline/clostridioides-difficile-2021-focused-update/). Examine uncertainty before adding any treatment-specific recurrence term.
- [ ] **Preceding antibiotic exposure.** Compare otherwise similar people eligible for alternative antibiotics or course durations. Examine symptomatic CDI over 30 and 90 days, carriage across organisms and resistance. Match indication, age, prior treatment, hospital history and the time origin. Compare directions and plausible magnitudes with observational evidence and explain residual confounding.
- [ ] **Empirical prescribing.** Check antibiotic choice and reserve use by syndrome and setting before and after identification. Review the annual cause mix, the provisional minimum of 30 symptomatic presentations and the sensitivity of escalation after failure to the ordinary-drug weights. Verify that a rare resistant cause has a proportionate effect and that small regions can borrow information without losing local resistance patterns.
- [ ] **Identification and AST.** Compare existing care, earlier bacterial identification and earlier availability of susceptibility results. Look at time to effective treatment, avoidable switches, unnecessary broad-spectrum days, treatment failure, sepsis and death. Check that unavailable information never alters prescribing.
- [ ] **Course length and clinical recovery.** Compare duration strategies in appropriately matched patient groups for uncomplicated infections and bone/joint infections. Inspect symptom resolution, immune control, eradication, return of symptoms, antibiotic-days and toxicity. Include a setting where extra days should offer little benefit.
- [ ] **Hospital care and serious illness.** Compare matched patients under alternative discharge and supportive-care assumptions. Inspect hospital-days, readmissions, infection deaths and other deaths during and after admission. Check that continuing oral treatment alone does not create an inpatient requirement.
- [ ] **Policy sensitivity.** Test changes in prescribing for unrelated illnesses and compare downstream CDI, overall drug use and resistance by organism. Distinguish within-person effects from population transmission effects outside the model.

## Assessment

- [ ] Specify the eligible population, allocation, time zero, treatment strategies, exclusions, denominator, outcomes and follow-up before each comparison. Report absolute risks and uncertainty across repeated seeds. Distinguish routine-care associations from simulated intervention effects.
- [ ] Record which evidence informed parameter choices and reserve independent checks where feasible. Investigate clinically implausible behaviour before targeting a better numerical fit.
- [ ] For the first framework paper, assess one credible reference parameter set and stochastic stability. For subsequent policy work, assess uncertainty across plausible parameter sets and structural assumptions.
