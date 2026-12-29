# V3 calibration and clinical plausibility checklist

Use after structural development. Record the commit, resolved settings, calendar window, run IDs and random seeds for every comparison. This is a work list. The comparisons below have been deferred.

## Before fitting

- [ ] Establish a full-size baseline. Review the definitions and sources of the calibration targets before tuning. Distinguish infection acquisition, symptoms, clinical attendance, identification, laboratory results and antibiotic exposure.
- [ ] Review primary and secondary bloodstream rates together by organism before changing spread, sepsis or mortality probabilities. Separate the three Salmonella groups when comparing with surveillance. Compare urinary origin among *E. coli* bloodstream cases with source studies. Check the converse fraction of UTIs developing bloodstream involvement separately. Review enteric spread, short follow-up at the end of 2025 and clinical recognition.
- [ ] Revisit the provenance, geography, age range and case definition of the provisional CDI incidence reference of 25 per 100,000 per year. The old reference counts model acquisitions. Review the 5% carriage and 50% hospital acquisition references. Match recent healthcare contact, hospital onset and post-discharge cases to the comparator where possible.
- [ ] Inspect infection journeys. Include spontaneous recovery, failure, switch after AST, residual infection, secondary bloodstream involvement, CDI symptom return and prolonged treatment. Check the timing of diagnosis, treatment, discharge and clinical recovery.
- [ ] Review sepsis eligibility and mortality among enterococcal infections, background mortality during serious illness, bone and joint incidence and duration, and attribution of drug use to persistent STIs and the external TB and H. pylori indications.
- [ ] Check whether the new disruption response changes the distribution of carriage, resistance, incidence, treatment days and sepsis across organisms and settings. Examine long courses and simultaneous drugs. Vary the ceiling, decay, drug weights and post-CDI susceptibility separately.

## Simulated comparisons for clinical plausibility

- [ ] **CDI treatment comparison, deferred from Stage 4B(iii)(f).** Use comparable symptomatic, identified, treatment-eligible patients. Allocate oral vancomycin or fidaxomicin independently of severity and access, or replay matched starting states in separate arms. Reproduce the trial eligibility, response and follow-up definitions. Compare initial clinical cure, recurrent symptoms within 28 days after completing therapy among those initially cured, sustained response, competing death and loss to follow-up. Inspect subsequent antibiotic use, carriage and disruption. Compare with [Louie et al.](https://www.nejm.org/doi/full/10.1056/NEJMoa0910812) and the [IDSA/SHEA pooled analysis](https://www.idsociety.org/practice-guideline/clostridioides-difficile-2021-focused-update/). Examine uncertainty before adding any treatment-specific recurrence term.
- [ ] **Preceding antibiotic exposure.** Compare otherwise similar people eligible for alternative antibiotics or course durations. Examine symptomatic CDI over 30 and 90 days, carriage across organisms and resistance. Match indication, age, prior treatment, hospital history and the time origin. Compare directions and plausible magnitudes with observational evidence and explain residual confounding.
- [ ] **Identification and AST.** Compare existing care, earlier bacterial identification and earlier availability of susceptibility results. Look at time to effective treatment, avoidable switches, unnecessary broad-spectrum days, treatment failure, sepsis and death. Check that unavailable information never alters prescribing.
- [ ] **Course length and clinical recovery.** Compare duration strategies in appropriately matched patient groups for uncomplicated infections and bone/joint infections. Inspect symptom resolution, immune control, eradication, return of symptoms, antibiotic-days and toxicity. Include a setting where extra days should offer little benefit.
- [ ] **Hospital care and serious illness.** Compare matched patients under alternative discharge and supportive-care assumptions. Inspect hospital-days, readmissions, infection deaths and other deaths during and after admission. Check that continuing oral treatment alone does not create an inpatient requirement.
- [ ] **Policy sensitivity.** Test changes in prescribing for unrelated illnesses and compare downstream CDI, overall drug use and resistance by organism. Distinguish within-person effects from population transmission effects outside the model.

## Assessment

- [ ] Specify the eligible population, allocation, time zero, treatment strategies, exclusions, denominator, outcomes and follow-up before each comparison. Report absolute risks and uncertainty across repeated seeds. Distinguish routine-care associations from simulated intervention effects.
- [ ] Record which evidence informed parameter choices and reserve independent checks where feasible. Investigate clinically implausible behaviour before targeting a better numerical fit.
- [ ] For the first framework paper, assess one credible reference parameter set and stochastic stability. For subsequent policy work, assess uncertainty across plausible parameter sets and structural assumptions.
