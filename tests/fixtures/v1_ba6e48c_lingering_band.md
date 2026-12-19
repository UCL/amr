# Official `ba6e48c` lingering-band reacquisition contract — source-derived oracle

This fixture records the V1 routes for the infection-level lingering band
at revision `ba6e48c`. The level is at or below `INFECTION_EPS` and has
not yet fallen below the 0.0001 physical-clearance threshold.

## How to verify the source

Use a repository containing the historical commits listed below. A shallow
checkout may omit them. For each quoted region, read the named file at the
recorded commit with `git show <commit>:<path>`, confirm its Git blob ID
and compare the indicated inclusive line range, preserving line endings.
The bundle digest identifies the archive used for the original extraction.

The Rust test `v1_lingering_band_oracle_binds_ba6e48c_source` checks the
recorded identities and region hashes using this file. It does not fetch
history, authenticate the original commits or establish that the route
table is complete. Those checks require the historical source.

## Pinned official identities (keyed)

- commit:tip = `ba6e48c225ff25314a205315f77aa2a36901b204`
- commit:direct_parent = `c2e3122816321a9147434d1400e11896f3c4252a`
- tree:tip = `a900a68410a0481b9c0b54244a869faeba36220a`
- tree:direct_parent = `52254db41fa0303939ee04844e1ed366602ae969`
- blob:tip:src/rules/mod.rs = `7818b6a2c80ca12ab17f7a0bd7ff5ad537a9d42e`
- blob:direct_parent:src/rules/mod.rs = `7818b6a2c80ca12ab17f7a0bd7ff5ad537a9d42e`
- blob:tip:src/simulation/population.rs = `5438be066ba20626e2a9e54a1614d7e9289c834f`
- blob:tip:src/simulation/simulation.rs = `ab6a407a3d5c22b7aa26321ef95baf919a9c984e`
- bundle:official-v1-ba6e48c.bundle = `ca6e534df42e069a6cfdfb905675a1363045e55b3732e6c17f3eacf7d06f59d9`

The `src/rules/mod.rs` blob is IDENTICAL at tip and direct parent (the 80-cell
retune touched `src/config.rs` only), so the route structure below is
unchanged from `c2e312`.

## Within-day order (model description, tip `MODEL_DESCRIPTION.md`)

The documented order is: sepsis onset or clearance for currently active
infections before the per-bacterium loop; then per-bacterium acquisition,
growth, clearance, and testing; sepsis recovery is evaluated after the day's
mortality draws. The documented infection-resolution rule is that the level
changes each day according to growth, host suppression, and antibiotic effect,
and resolves at a near-zero threshold or an immune-clearance event. The
blocks below bind the exact source for each step the band contract depends
on.

## Route structure (verbatim tip `src/rules/mod.rs` unless noted)

Block 1 — the observation coherence doc, the per-bacteria loop head, and the
eligibility compute (`:2204-2206`, `:5004-5009`). `is_infected =
level > INFECTION_EPS`, so a lingering-band record (level at or below
INFECTION_EPS, not yet below the 0.0001 physical clearance threshold) enters
the acquisition arm every day:

```rust
/// One active infection observed where antibiotic activity is applied to its
/// level. Every numerator and denominator uses this same within-day state.
pub(crate) struct AppliedActivityObservation {
    for (b_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
        individual.predicted_infection_risk[b_idx] = 0.0;
        let allows_microbiome = bacterium_has_separate_microbiome_compartment(b_idx);
        let mut is_infected = individual.level[b_idx] > INFECTION_EPS;

        if !is_infected {
```

Block 2 — prevention gate and the replacement assignment (`:5517-5555`). A
successful acquisition (fresh slot OR lingering record) replaces level,
date, syndrome, and mechanism masks; nothing touches the stored
`activity_r` numerator:

```rust
                    let infection_prevented = existing_therapy_prevents_incoming_infection(
                        individual,
                        b_idx,
                        incoming_any_mask,
                        param_cache,
                        store.globals.antibiotic_infection_prevention_efficacy,
                        rng,
                    );
                    if infection_prevented {
                        individual.infection_prevented_by_drug[b_idx] = true;
                    } else {
                        individual.level[b_idx] = store.bacteria.initial_infection_level(b_idx);
                        individual.date_last_infected[b_idx] = time_step as i32;
                        individual.date_last_infected_keep[b_idx] = time_step as i32;
                        individual.clearance_ready_day[b_idx] = time_step as i32;
                        individual.infectious_syndrome[b_idx] =
                            assign_syndrome_for_bacteria(bacteria, rng) as i32;
                        individual.infection_hospital_acquired[b_idx] = is_hospital_acquired;
                        individual.mechanism_any[b_idx] = incoming_any_mask;
                        individual.mechanism_majority[b_idx] = incoming_majority_mask;
                        if sampled_from_local_persistence {
                            events.local_persistence_profile_incorporations_infection += 1;
                        }

                        propagate_mechanism_resistance(
                            individual,
                            b_idx,
                            param_cache,
                            false,
                            false,
                        );

                        events
                            .infection_acquisitions
                            .push(infection_acquisition_event(
                                individual,
                                b_idx,
                                is_hospital_acquired,
                            ));
```

Block 3 — the existing-infection stored-`activity_r` recompute
(`:5791-5812`). This is the ONLY daily write of the numerator, and it runs
only in the existing-infection arm (`is_infected` true at loop head), so a
lingering record's stored value survives across a reacquisition until its
new infection's first existing-arm day:

```rust
                    if drug_current_level > 0.0 {
                        let base_potency = param_cache.potency(bacteria_full_idx, drug_index);

                        // any_r is updated when mechanism state changes; this loop only
                        // translates the current resistance state into per-drug activity.
                        let normalized_any_r =
                            load_float(resistance_data.any_r) / max_resistance_level;

                        // Apply the configured syndrome-specific site multiplier.
                        let syndrome_id =
                            individual.infectious_syndrome[bacteria_full_idx] as usize;
                        let penetration_factor =
                            store.syndrome.drug_penetration(syndrome_id, drug_index);

                        let effective_drug_level = drug_current_level * penetration_factor;

                        resistance_data.activity_r = store_float(
                            base_potency * effective_drug_level * (1.0 - normalized_any_r),
                        );
                    } else {
                        resistance_data.activity_r = store_float(0.0);
                    }
```

Block 4 — the observation emission and scientific application (`:6021-6030`,
`:6085-6088`). The emission lives inside the post-route `if is_infected`
application branch (block 7), so route B (failed lingering) emits nothing
and updates nothing, while route C (successful lingering reacquisition)
reaches it on the same day and emits and applies the STALE stored numerator
against new-state denominators:

```rust
            if let Some(observation) = applied_activity_observation(
                individual,
                b_idx,
                param_cache,
                store,
                cached_max_resistance_level,
            ) {
                total_reduction_due_to_antibiotic = observation.activity_sum;
                events.applied_activity.push(observation);
            }
            let decay = adjusted_baseline_change - adjusted_antibiotic_effect;

            let max_level = store.bacteria.max_level(b_idx);
            let new_bacteria_level = (individual.level[b_idx] + decay).max(0.0).min(max_level);
```

Block 5 — the eligibility threshold definition (verbatim tip
`src/simulation/population.rs:13-14`). `INFECTION_EPS` is the
active-infection threshold consumed by the eligibility compute in block 1:

```rust
// Values below this threshold are treated as zero in infection and drug-exposure state.
pub const INFECTION_EPS: f64 = 0.001;
```

Block 6 — the acquisition arm marks the pair infected, then the
existing-infection arm begins (`:5595-5600`). A successful fresh or
lingering-band acquisition sets `is_infected = true`, so the post-route
application/clinical path (block 7) runs on the same day; every other
outcome leaves `is_infected` false and skips it. This is the enclosing
`if !is_infected` / existing-infection branch structure:

```rust
                        is_infected = true;
                    }
                }
            }
        } else {
            // Existing infection progression.
```

Block 7 — the post-route application/clinical wrapper (`:5890-5893`).
Growth, the immune-clearance draw, the stored-numerator emission, the
scientific application, and the physical-clearance comparison (blocks 4 and
8) all live inside this `if is_infected {` branch, so a failed or
prevented lingering-band day performs no level update, no immune draw, no
emission, and no application — the v1 record is frozen in the band:

```rust

        // Infection-level growth and clearance.
        if is_infected {
            let baseline_change = store.bacteria.base_level_change(b_idx);
```

Block 8 — the physical-clearance comparison (`:6090-6093`), inside the
block 7 wrapper. Physical clearance is strict `new_bacteria_level <
0.0001`, a separate and lower threshold than `INFECTION_EPS`:

```rust
            // Check for infection clearance before updating the level
            let old_level = individual.level[b_idx];

            if new_bacteria_level < 0.0001 || immune_clearance_triggered {
```

Block 9 — physical clearance destroys the stored numerator and resets
infection state (`:6161-6174`). `any_r` and `activity_r` are zeroed for
every drug, the mechanism state is cleared, and level/syndrome/date/hazard
are reset:

```rust
                // Clear infection data after tracking resolution
                for drug_idx_clear in 0..DRUG_SHORT_NAMES.len() {
                    let resistance_data = &mut individual.resistances[b_idx][drug_idx_clear];
                    resistance_data.any_r = store_float(0.0);
                    resistance_data.activity_r = store_float(0.0);
                    // Provenance bookkeeping disabled for memory-saving runs.
                    if crate::simulation::population::TRACK_RESISTANCE_ACQUISITION_PROVENANCE {
                        individual.how_resistance_acquired[b_idx][drug_idx_clear] = None;
                    }
                }
                individual.clear_infection_mechanisms(b_idx);
                individual.level[b_idx] = 0.0;
                individual.infectious_syndrome[b_idx] = 0;
                individual.date_last_infected[b_idx] = MISSING_EVENT_DATE;
```

Block 10 — the post-route safety block and clearance arming
(`:6188-6225`). After every failed or prevented lingering-band day,
`test_identified_infection` and `infection_has_caused_symptoms` are forced
false; the clearance clock is armed only while `is_infected` and is
disarmed (`clearance_ready_day = -1`, `clearance_hazard = 0.0`) on every
lingering-band day, so a v1 lingering record cannot immune-clear:

```rust
        // Safety check: ensure test_identified_infection and symptom status are false when not infected
        if !is_infected {
            individual.test_identified_infection[b_idx] = false;
            individual.infection_has_caused_symptoms[b_idx] = false;
        }

        // Arm clearance from the acquisition day and reset clearance state when infection is absent.
        if is_infected {
            if individual.clearance_ready_day[b_idx] == -1 {
                individual.clearance_ready_day[b_idx] = individual.date_last_infected[b_idx];
            }

            // Symptom status latches after onset and remains true until infection clearance.
            if !individual.infection_has_caused_symptoms[b_idx] {
                let base_log_odds = store.bacteria.symptom_onset_base_log_odds(b_idx);
                let threshold_level = store.bacteria.symptom_onset_threshold_level(b_idx);
                let delay_days = store.bacteria.symptom_onset_delay_days(b_idx) as i32;
                let log_odds_per_level =
                    store.bacteria.symptom_onset_log_odds_per_level_unit(b_idx);

                let infection_duration = (time_step as i32) - individual.date_last_infected[b_idx];

                if infection_duration >= delay_days && individual.level[b_idx] >= threshold_level {
                    // Onset probability is logistic in the level above the configured threshold.
                    let level_above_threshold = individual.level[b_idx] - threshold_level;
                    let log_odds = base_log_odds + (level_above_threshold * log_odds_per_level);

                    let symptom_probability = 1.0 / (1.0 + (-log_odds).fast_exp());

                    if rng.gen_bool(symptom_probability) {
                        individual.infection_has_caused_symptoms[b_idx] = true;
                    }
                }
            }
        } else {
            individual.clearance_ready_day[b_idx] = -1;
            individual.clearance_hazard[b_idx] = 0.0;
        }
```

Block 11 — the sepsis-onset gate (`:2684-2690`), evaluated before the
per-bacterium acquisition route. Sepsis onset is drawn for any
`current_level > 0.0`, so a v1 lingering-band record (level at or below
`INFECTION_EPS` but positive) still draws sepsis onset and its mortality
exposure earlier in the day:

```rust
    // Sepsis onset.
    let mut under_medical_care_at_sepsis_onset = None;
    for (b_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
        let current_level = individual.level[b_idx];

        if current_level > 0.0 {
            if !individual.sepsis[b_idx] {
```

Block 12 — lingering sepsis is cleared after the day's mortality draws
(`:4942-4950`). A sepsis flag whose triggering infection is at or below
`INFECTION_EPS` is dropped unconditionally, before duration/recovery
evaluation, so sepsis cannot carry into a successful same-day replacement:

```rust
    // Sepsis recovery is evaluated only after the day's mortality draws.
    if individual.date_of_death.is_none() {
        for b_idx in 0..BACTERIA_LIST.len() {
            if individual.sepsis[b_idx] {
                // Drop lingering sepsis once the triggering infection has cleared
                if individual.level[b_idx] <= INFECTION_EPS {
                    individual.sepsis[b_idx] = false;
                    continue;
                }
```

## AMR-K3-015-C1-R2 blocks: the newly bound active-output contracts

Block 13 — the active-infection definition for admission/discharge
(`:2500-2507`): `has_active_infection = individual.level.iter().any(|&lvl|
lvl > INFECTION_EPS)`. A lingering record does not block discharge:

```rust
    // Symptomatic burden can trigger admission independently of antibiotic availability.
    let has_severe_symptomatic_infection =
        individual.level.iter().enumerate().any(|(b_idx, &lvl)| {
            lvl > hosp_symptomatic_level_threshold
                && individual.infection_has_caused_symptoms[b_idx]
        });
    let has_active_infection = individual.level.iter().any(|&lvl| lvl > INFECTION_EPS);
    let has_serious_resistance_test = has_serious_resistance_test_positive(individual);
```

Block 14 — the H. pylori co-infection gate (`:2759-2776`): H. pylori's
sepsis onset is zeroed unless ANOTHER infection is strictly above
`INFECTION_EPS`:

```rust
                // H. pylori alone cannot initiate sepsis in the model.
                let prob_sepsis_today = if bacteria == "helicobacter_pylori" {
                    let other_infections_exist = individual
                        .level
                        .iter()
                        .enumerate()
                        .any(|(idx, &level)| idx != b_idx && level > INFECTION_EPS);

                    if !other_infections_exist {
                        if individual.sepsis[b_idx] {
                            individual.sepsis[b_idx] = false;
                        }
                        0.0
                    } else {
                        1.0 / (1.0 + (-log_odds_sepsis).fast_exp())
                    }
                } else {
                    1.0 / (1.0 + (-log_odds_sepsis).fast_exp())
```

Block 15 — active-gated failure-memory selection (`:4103-4118`): the
targeted-reserve failure scan skips every bacterium whose current level is
at or below `INFECTION_EPS`, accepts a recent failure from ANY currently
active bacterium (no identified-bacterium intersection), and applies the
exact configured memory window:

```rust
                        let mut failure_documented = false;
                        let failure_memory_days = store.globals.drug_failure_memory_days;
                        for b_idx in 0..BACTERIA_LIST.len() {
                            if individual.level[b_idx] <= INFECTION_EPS {
                                continue;
                            }
                            let failure_day = individual.date_last_drug_failure[b_idx];
                            if failure_day < 0 {
                                continue;
                            }
                            let days_since_failure = (time_step as i32) - failure_day;
                            if days_since_failure >= 0 && days_since_failure <= failure_memory_days
                            {
                                failure_documented = true;
                                break;
                            }
```

Block 16 — the unique active-symptomatic syndrome collection
(`:2119-2141`): a syndrome counts only when the level is strictly above
`INFECTION_EPS` AND the symptom flag is latched, deduplicated by syndrome
id:

```rust

fn collect_active_symptomatic_syndromes<'a>(
    individual: &Individual,
    buffer: &'a mut [usize; 10],
) -> &'a [usize] {
    let mut len = 0;
    for b_idx in 0..BACTERIA_LIST.len() {
        if individual.level[b_idx] <= INFECTION_EPS
            || !individual.infection_has_caused_symptoms[b_idx]
        {
            continue;
        }

        let syndrome_id = individual.infectious_syndrome[b_idx];
        if !(1..=10).contains(&syndrome_id) {
            continue;
        }

        let syndrome_id = syndrome_id as usize;
        if !buffer[..len].contains(&syndrome_id) {
            buffer[len] = syndrome_id;
            len += 1;
        }
```

Block 17 — the strict cessation relevance threshold (`:2820-2844`): a
recognized potent infection drives infection-specific cessation only at
strict `level > 0.0001`:

```rust
            let mut relevant_infection_active_for_this_drug = false;
            let mut primary_bacteria_idx: Option<usize> = None;
            let mut highest_bacteria_level = 0.0;

            // Use the highest-level recognized infection for the cessation parameter.
            for b_idx in 0..BACTERIA_LIST.len() {
                if individual.level[b_idx] > 0.0001 {
                    let current_year = 1930.0 + (time_step as f64 / 365.0);
                    if let Some(recognition_year) = store.bacteria.treatment_recognition_year(b_idx)
                    {
                        if current_year < recognition_year {
                            continue;
                        }
                    }

                    let drug_potency = param_cache.potency(b_idx, drug_idx);
                    if drug_potency > 0.0 {
                        relevant_infection_active_for_this_drug = true;
                        if individual.level[b_idx] > highest_bacteria_level {
                            highest_bacteria_level = individual.level[b_idx];
                            primary_bacteria_idx = Some(b_idx);
                        }
                    }
                }
            }
```

Block 18 — death attribution (verbatim tip
`src/simulation/simulation.rs:5191-5209`): a bacterium receives the death
count only when its level is strictly above `INFECTION_EPS`:

```rust
                            // Count deaths by bacteria
                            if count_in_deaths_by_bacteria {
                                for b_idx in 0..num_bacteria {
                                    if individual.level[b_idx] > INFECTION_EPS {
                                        lt.deaths_by_bacteria[b_idx] += 1;
                                        lt.infection_death_count_by_bacteria[b_idx] += 1;
                                        if !lt.deaths_by_bacteria_under_5.is_empty() {
                                            if individual.age < (5.0 * 365.25) as i32 {
                                                lt.deaths_by_bacteria_under_5[b_idx] += 1;
                                            } else if individual.age >= (65.0 * 365.25) as i32 {
                                                lt.deaths_by_bacteria_over_65[b_idx] += 1;
                                            }
                                        }
                                        if !lt.deaths_by_bacteria_hospital_acquired.is_empty() {
                                            if individual.infection_hospital_acquired[b_idx] {
                                                lt.deaths_by_bacteria_hospital_acquired[b_idx] += 1;
                                            } else {
                                                lt.deaths_by_bacteria_community_acquired[b_idx] += 1;
                                            }
```

Block 19 — active resistance/MIC/hospital capture (verbatim tip
`src/simulation/simulation.rs:4510-4551`): the whole any-R, MIC,
positive, and hospital/community resistance accumulation sits inside
`individual.level[b_idx] > INFECTION_EPS`:

```rust
                            });

                            for b_idx in 0..num_bacteria {
                                if individual.level[b_idx] > INFECTION_EPS {
                                    let base = b_idx * num_drugs;
                                    let record_as_hosp =
                                        individual.hospital_status.is_hospitalized();
                                    if on_any_drug_current {
                                        lt.infected_and_on_any_drug_by_bacteria[b_idx] += 1;
                                    }
                                    for d_idx in 0..num_drugs {
                                        let resistance_data = &individual.resistances[b_idx][d_idx];
                                        let any_r = load_float(resistance_data.any_r);
                                        if need_full_summary {
                                            let threshold = mic_lt2_thresholds[base + d_idx];
                                            if any_r < threshold {
                                                lt.mic_lt2_counts[base + d_idx] += 1;
                                            }
                                            lt.any_r_sum_by_bacteria_drug[base + d_idx] += any_r;
                                            let potency = potency_matrix[base + d_idx];
                                            let mic = if potency <= 1e-9 {
                                                1e12
                                            } else {
                                                let susceptible_fraction = (1.0 - any_r).clamp(1e-6, 1.0);
                                                1.0 / (susceptible_fraction * potency)
                                            };
                                            lt.mic_sum_by_bacteria_drug[base + d_idx] += mic;
                                            if any_r > 0.0 {
                                                lt.infected_with_any_r_positive_by_bacteria_drug[base + d_idx] += 1;
                                                if !lt.infected_with_any_r_positive_hospital_by_bacteria_drug.is_empty() {
                                                    if record_as_hosp {
                                                        lt.infected_with_any_r_positive_hospital_by_bacteria_drug[base + d_idx] += 1;
                                                    } else {
                                                        lt.infected_with_any_r_positive_community_by_bacteria_drug[base + d_idx] += 1;
                                                    }
                                                }
                                            }
                                            if record_as_hosp {
                                                lt.any_r_sum_by_bacteria_drug_hospital[base + d_idx] += any_r;
                                            }
                                        }
                                    }
```

Block 20 — active mechanism stocks (verbatim tip
`src/simulation/simulation.rs:4553-4594`): mechanism and family counts
sit inside the same strict gate:

```rust
                                    let num_mechanisms = ResistanceMechanism::all().len();
                                    // Record into hospital vs community pool based on current
                                    // location (not acquisition route).  This means community-
                                    // acquired infections that are admitted to hospital feed the
                                    // hospital resistance pool, reflecting what is actually
                                    // circulating on the ward.
                                    let mut has_recorded_mechanism = false;
                                    let mut family_present =
                                        [false; RESISTANCE_MECHANISM_FAMILY_COUNT];
                                    for mech_idx in 0..num_mechanisms {
                                        if individual.has_any_mechanism(b_idx, mech_idx) {
                                            let flat_idx = b_idx * num_mechanisms + mech_idx;
                                            lt.infected_with_bacteria_and_mechanism[flat_idx] += 1;
                                            has_recorded_mechanism = true;
                                            let mechanism = ResistanceMechanism::all()[mech_idx];
                                            family_present
                                                [resistance_mechanism_family_idx(mechanism)] = true;
                                        }
                                    }
                                    if !lt
                                        .infection_days_with_any_resistance_mechanism_by_bacteria
                                        .is_empty()
                                        && has_recorded_mechanism
                                    {
                                        lt.infection_days_with_any_resistance_mechanism_by_bacteria
                                            [b_idx] += 1;
                                    }
                                    if !lt
                                        .infection_days_with_resistance_mechanism_family_by_bacteria
                                        .is_empty()
                                    {
                                        let family_base =
                                            b_idx * RESISTANCE_MECHANISM_FAMILY_COUNT;
                                        for (family_idx, present) in
                                            family_present.iter().enumerate()
                                        {
                                            if *present {
                                                lt.infection_days_with_resistance_mechanism_family_by_bacteria
                                                    [family_base + family_idx] += 1;
                                            }
                                        }
                                    }
```

Block 21 — acquisition-profile publication (verbatim tip
`src/simulation/simulation.rs:4596-4611`): majority-strain mechanism
profiles are recorded into the acquisition reservoir only inside the same
strict gate:

```rust
                                    // Record majority-strain mechanism profiles for acquisition sampling.
                                    if let Some(r_idx) = effective_region_idx_for_profiles {
                                        lt.mechanism_profiles.record(
                                            r_idx,
                                            b_idx,
                                            record_as_hosp,
                                            param_cache.sanitize_mechanism_profile(
                                                b_idx,
                                                individual.majority_mechanism_mask(b_idx),
                                            ),
                                            &mut lt.rng,
                                        );
                                    }

                                    if collect_testing_stats && individual.test_identified_infection[b_idx] {
                                        lt.infected_with_test_identified_by_bacteria[b_idx] += 1;
```

## Role coverage map

- fresh acquisition: blocks 1, 2, 5, 6, 7
- failed lingering-band day (route B): blocks 1, 3, 4, 7 (no recompute, no
  emission, no level update — all live in arms the route never reaches), 10
- prevented incoming acquisition: blocks 2, 10
- successful lingering-band reacquisition (route C): blocks 1, 2, 3, 4, 6, 7
- both thresholds: block 5 (`INFECTION_EPS = 0.001`, active-infection
  threshold, strict `>`), block 8 (physical clearance, strict `< 0.0001`),
  block 17 (cessation relevance, strict `> 0.0001`)
- physical clearance: blocks 7, 8, 9
- sepsis planes: blocks 11 (onset gate), 12 (lingering clear), 14 (H.
  pylori co-infection), 18 (death attribution)
- diagnostic/symptom planes: block 10 (safety block), block 7 (testing and
  application gating), block 16 (unique syndrome collection)
- active-output predicates: block 13 (admission/discharge), 19 (MIC/any-R/
  hospital), 20 (mechanism stocks), 21 (acquisition-profile publication)
- treatment influence: block 15 (active-gated failure selection), block 17
  (cessation)

## Adjudication (AMR-K3-015 / AMR-K3-015-C1 / AMR-K3-015-C1-R2, axis-separated)

1. **Eligibility/multiplicity — accepted v1 contract.** The eligibility
   gate is ancient and structural; the band re-rolls acquisition every day
   and the route is consumed even when acquisition fails.
2. **Replacement/re-dating — accepted v1 contract.** Successful
   reacquisition replaces level/date/syndrome/masks atomically through the
   same assignment as fresh acquisition, prevention gate active.
3. **Activity carry — confirmed defect.** The observation's own doc (block
   1) requires every numerator and denominator from the same within-day
   state; route C violates exactly that by carrying the old infection's
   stored numerator into the new infection's observation (blocks 3, 4, 6,
   7). Block 9 shows physical clearance destroys the numerator; replacement
   alone leaves it stale. V3 deviates explicitly: the retired record's
   stored numerator is destroyed and the replacement starts with a zero
   numerator, exactly like fresh acquisition.
4. **Application/observation timing — split.** Applying the stale numerator
   is the same defect (deviated); the emission timing itself (failed
   lingering emits nothing; successful emits) is accepted.
5. **Failed/no-event scientific progression — confirmed defect,
   deviated.** In v1, the level update, the immune-clearance draw, the
   emission, and the scientific application all live inside the block 7
   `if is_infected` wrapper, and block 10 disarms the clearance clock on
   every lingering-band day, so a v1 lingering-band record is frozen: no
   progression, no immune draw, no physical clearance — the only exit is
   successful reacquisition. The documented resolution rule (level changes
   each day; resolves at a near-zero threshold or an immune-clearance
   event) therefore never fires for such records. V3 deviates: a retained
   lingering record continues physical progression and scientific
   application, recomputes the stored numerator daily from the retained
   generation's current genotype and exposures (never reusing a stale
   value), keeps its immune-clearance hazard, and emits no S10-S13
   observation while the application stage begins at or below
   `INFECTION_EPS`.
6. **Sepsis onset gate — confirmed defect, deviated.** Block 11 draws
   sepsis onset for any `current_level > 0.0`, so a below-`INFECTION_EPS`
   positive level still enters sepsis-onset and mortality exposure earlier
   in the day. V3 gates onset at `level > INFECTION_EPS`.
7. **Lingering sepsis — accepted family, strengthened.** Block 12 clears
   sepsis end-of-day once the level is at or below `INFECTION_EPS`, so
   sepsis does not carry into a successful replacement. V3 clears the flag
   and its person/bacterium counters at the active-to-lingering
   down-crossing itself — the same removal, at the transition rather than
   end-of-day — and the flag cannot be re-earned until an ordinary rebound
   above `INFECTION_EPS`.
8. **Diagnostic/symptom planes in the band — accepted direction.** Block
   10's safety block forces `test_identified_infection` and
   `infection_has_caused_symptoms` false on every lingering-band day, and
   the diagnostic testing gate requires `is_infected`. V3's down-crossing
   removes the diagnostic slot, the symptom/severe/serious-resistance
   state, and their stock contributions while preserving the one physically
   lingering owner; rebound re-earns them through ordinary production rules
   (no resurrection, no re-dating, no new acquisition incidence, no new
   post-infection schedule).
9. **Output clinical-person membership — confirmed defect, repaired.**
   Official `total_currently_infected` counts a person only when a
   general-clinical-scope level is strictly above `INFECTION_EPS`
   (`src/simulation/simulation.rs:5444-5447` sets
   `individual_has_any_reportable_infection`, consumed at `:5582`). V3's
   distinct-person clinical counters were occupancy-based, so a retained
   lingering record remained output-clinically active. V3 now transitions
   the distinct-person clinical counters at the EPS crossings (down-cross
   and rebound) and at retirement/replacement, exactly like the S01/S24
   context stocks; physical occupancy remains with
   `active_infections_by_person` (its sum is asserted equal to slab
   occupancy).
10. **Treatment-episode tracking and restart frontier — accepted v1
    contract (continuity through the band).** Exact `ba6e48c` evidence:
    the failure-assessment gate is `level > 0.0` (`rules:1233`), the
    restart trigger requires `level > 0.1` with cessation state persisting
    through the band (`:1493-1552`), and the cessation/restart fields are
    reset only on a drug switch, a new course, or window expiry
    (`:4432-4465`, `:1549-1552`, `:4656-4659`) — never on a band
    transition. V1 deliberately continues the episode through the band so
    the treated-rebound trajectory is still assessed and the restart
    window still fires; deactivating at the down-cross would silently
    delete both routes. V3 matches (its tracking gate is `level <= 0.0`).
    A successful reacquisition instead starts a genuinely new episode:
    v3's per-record episode state is destroyed at retirement and
    re-initialized at push, which is the coherent new-episode rule (v1's
    per-pair fields silently carry into the new episode — the same
    cross-episode contamination family as the activity-carry defect).
11. **Treatment-failure memory — confirmed v3 defect, repaired.** V1's
    `date_last_drug_failure[b_idx]` is per person-bacterium, written on
    failure (`rules:1250`), read at drug selection (`:4109`, `:4187`), and
    never reset by clearance or reacquisition (`population.rs:1897`
    documents `-1` as never-failed). V3 stored the day per infection
    record, discarding the memory at every retirement. V3 now keeps it in
    a compact sparse per-shard arena (`TreatmentFailureHistory`, 4 bytes
    per person plus ~12 bytes per failure), read by treatment selection
    independently of record lifetime.
12. **Failure-memory influence — active-gated (block 15).** Block 15 shows
    official selection skips any bacterium at or below `INFECTION_EPS` and
    accepts a recent failure from ANY currently active bacterium. V3
    persists the history through replacement and retirement but exposes its
    influence only while the same bacterium currently has an above-EPS
    record; it returns on ordinary rebound/reacquisition and expires at the
    exact configured window. Targeted reserve consumes the active-gated
    mask without an identified-bacterium intersection (block 15 has none).
13. **Three lifecycle meanings, separated.** Physical slab occupancy
    (`active_infections_by_person`, sum asserted equal to slab length) is
    distinct from the all-bacteria above-EPS count
    (`active_above_eps_infections_by_person`, feeding discharge — block 13
    — and the H. pylori co-infection rule — block 14) and from the
    general-clinical above-EPS output count
    (`active_clinical_infections_by_person` / `clinically_infected_people`,
    official `total_currently_infected`). Each is maintained exactly at
    construction, fresh acquisition, crossings, replacement, retirement,
    and death, with slab-derived invariant oracles.
14. **Treatment syndrome context — active, symptomatic, unique (block
    16).** V3 rebuilds a transient deduplicated set in `BACTERIA_LIST` order
    from authoritative sparse infection records whenever treatment needs it.
    Only above-EPS records with a latched symptom and a valid syndrome 1..=10
    are visible, exactly as block 16 collects; no resident syndrome cache
    requires lifecycle maintenance.
15. **Mortality and death attribution — whole-route active gates.** Sepsis
    onset is EPS-gated (axis 6), the whole mortality observation is gated
    at `level > INFECTION_EPS` structurally (not by the default 0.5
    non-sepsis minimum), and death attribution follows block 18 exactly
    (strict EPS per bacterium).
16. **Cessation threshold — strict `> 0.0001` (block 17).** Exact 0.0001
    takes the no-infection cessation route; its successor drives
    infection-specific cessation.
17. **Active-only genotype/profile observation (blocks 19-21).** The
    exclusive reference classes: an above-EPS record holds one ACTIVE
    genotype reference (counts); a lingering record holds one
    lifetime-RETAINED reference (`retained_refs`); a diagnostic result
    holds an additional retained snapshot. Crossings demote/promote with
    exact-ID semantics (the retained transition shares the active
    `transition_mask` derivation, including the noncanonical raise-only
    `max(old, canonical)` rule); removal releases whichever class the
    record holds. The mechanism tracker, MIC/any-R/mechanism summaries
    (blocks 19-20), profile-reservoir publication (block 21), and
    hospitalization-context moves are active-only; the physical HGT donor
    index stays level-agnostic because its exact donor/recipient
    predicates apply strict EPS.
18. **Cessation/restart one-shot and episode continuity (axis 10, block
    17).** Continued episode tracking through the positive band is
    official; the restart frontier evaluates once per armed window and
    fires only on trigger+draw. A successful reacquisition starts a
    genuinely new episode (per-record state destroyed at retirement).

History note: the observation struct and its coherence doc were introduced by
the deliberate audit-repair commit `ec4947f9` (2026-07-22, "Complete model
correctness audit repairs"); no later commit through `ba6e48c` altered the
route structure (c2e312 removed route arms only; ba6e48c retuned 80
emergence cells only). The upstream audit brief (AMR-AUDIT-011) records
mixed activity timing elsewhere as observed-but-unclassified behavior.
