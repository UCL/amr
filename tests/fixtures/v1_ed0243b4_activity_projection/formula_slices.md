# Official ed0243b4 activity-formula slices (blob-verified)

## D16 stored-numerator write (src/rules/mod.rs)

```rust
                    resistance_data.any_r = store_float(
                        load_float(resistance_data.any_r)
                            .min(max_resistance_level)
                            .max(0.0),
                    );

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

### Normalized

```
resistance_data.any_r = store_float(
load_float(resistance_data.any_r)
.min(max_resistance_level)
.max(0.0),
);
if drug_current_level > 0.0 {
let base_potency = param_cache.potency(bacteria_full_idx, drug_index);
let normalized_any_r =
load_float(resistance_data.any_r) / max_resistance_level;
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

### Canonical operation order (derived from the normalized source)

1. clamp_any_r_to_0_max_resistance_level
2. enter_write_only_when_drug_level_positive
3. lookup_potency_by_bacteria_drug
4. normalized_any_r_div_max_resistance_level
5. resolve_syndrome_index
6. lookup_penetration_by_syndrome_drug
7. effective_drug_level_mul_penetration
8. stored_mul_potency_mul_effective_level_mul_one_minus_normalized
9. else_store_zero_when_level_nonpositive

## Applied activity observation (src/rules/mod.rs)

```rust
fn applied_activity_observation(
    individual: &Individual,
    bacteria_idx: usize,
    param_cache: &ParameterKeyCache,
    store: &ParameterStore,
    max_resistance_level: f64,
) -> Option<AppliedActivityObservation> {
    let mut observation = AppliedActivityObservation {
        bacteria_idx,
        activity_sum: 0.0,
        max_possible_activity_sum: 0.0,
        pure_activity_sum: 0.0,
        max_possible_pure_activity_sum: 0.0,
        best_activity: 0.0,
    };
    let mut has_active_exposure = false;

    for drug_idx in 0..DRUG_SHORT_NAMES.len() {
        let drug_level = individual.cur_level_drug[drug_idx];
        if drug_level <= 0.0 {
            continue;
        }

        has_active_exposure = true;
        let resistance_data = &individual.resistances[bacteria_idx][drug_idx];
        let activity = load_float(resistance_data.activity_r);
        observation.activity_sum += activity;
        observation.best_activity = observation.best_activity.max(activity);

        let base_potency = param_cache.potency(bacteria_idx, drug_idx);
        let syndrome_id = individual.infectious_syndrome[bacteria_idx] as usize;
        let penetration_factor = store.syndrome.drug_penetration(syndrome_id, drug_idx);
        observation.max_possible_activity_sum += base_potency * drug_level * penetration_factor;
        let normalized_any_r = if max_resistance_level > 0.0 {
            load_float(resistance_data.any_r) / max_resistance_level
        } else {
            0.0
        };
        observation.pure_activity_sum += base_potency * (1.0 - normalized_any_r).clamp(0.0, 1.0);
        observation.max_possible_pure_activity_sum += base_potency;
    }

    has_active_exposure.then_some(observation)
}
```

### Normalized

```
fn applied_activity_observation(
individual: &Individual,
bacteria_idx: usize,
param_cache: &ParameterKeyCache,
store: &ParameterStore,
max_resistance_level: f64,
) -> Option<AppliedActivityObservation> {
let mut observation = AppliedActivityObservation {
bacteria_idx,
activity_sum: 0.0,
max_possible_activity_sum: 0.0,
pure_activity_sum: 0.0,
max_possible_pure_activity_sum: 0.0,
best_activity: 0.0,
};
let mut has_active_exposure = false;
for drug_idx in 0..DRUG_SHORT_NAMES.len() {
let drug_level = individual.cur_level_drug[drug_idx];
if drug_level <= 0.0 {
continue;
}
has_active_exposure = true;
let resistance_data = &individual.resistances[bacteria_idx][drug_idx];
let activity = load_float(resistance_data.activity_r);
observation.activity_sum += activity;
observation.best_activity = observation.best_activity.max(activity);
let base_potency = param_cache.potency(bacteria_idx, drug_idx);
let syndrome_id = individual.infectious_syndrome[bacteria_idx] as usize;
let penetration_factor = store.syndrome.drug_penetration(syndrome_id, drug_idx);
observation.max_possible_activity_sum += base_potency * drug_level * penetration_factor;
let normalized_any_r = if max_resistance_level > 0.0 {
load_float(resistance_data.any_r) / max_resistance_level
} else {
0.0
};
observation.pure_activity_sum += base_potency * (1.0 - normalized_any_r).clamp(0.0, 1.0);
observation.max_possible_pure_activity_sum += base_potency;
}
has_active_exposure.then_some(observation)
}
```

### Canonical operation order (derived from the normalized source)

1. projection_signature_inputs
2. zero_initialize_projection_accumulators
3. default_no_active_exposure
4. iterate_all_drugs_in_roster_order
5. read_current_drug_level
6. skip_drug_when_level_nonpositive
7. mark_exposure_and_load_stored_activity
8. sum_stored_activity_and_track_best
9. lookup_potency_and_penetration
10. max_possible_mul_potency_mul_level_mul_penetration
11. normalized_any_r_guarded_division
12. pure_mul_potency_mul_clamped_one_minus_normalized
13. max_possible_pure_equals_potency
14. return_projection_only_when_exposed
