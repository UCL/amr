use super::*;

#[derive(Debug, PartialEq, Eq)]
struct VecProjection<T> {
    len: usize,
    capacity: usize,
    values: Vec<T>,
}

fn vec_projection<T: Clone>(values: &Vec<T>) -> VecProjection<T> {
    VecProjection {
        len: values.len(),
        capacity: values.capacity(),
        values: values.clone(),
    }
}

fn person_projection(
    shard: &GenotypeShard,
    person: usize,
    bacteria: usize,
) -> (Vec<u64>, Vec<VecProjection<u32>>, Vec<VecProjection<u32>>) {
    let mut projection = vec![
        u64::from(shard.active_infections_by_person[person]),
        u64::from(shard.active_above_eps_infections_by_person[person]),
        u64::from(shard.active_clinical_infections_by_person[person]),
        u64::from(shard.symptomatic_infections_by_person[person]),
        u64::from(shard.sepsis_infections_by_person[person]),
        u64::from(shard.severe_symptomatic_infections_by_person[person]),
        u64::from(shard.serious_resistance_infections_by_person[person]),
        u64::from(shard.identified_infections_by_person[person]),
        shard.clinically_infected_people as u64,
        shard.symptomatic_people as u64,
        shard.sepsis_people as u64,
        shard.symptomatic_records_by_bacteria[bacteria] as u64,
        shard.sepsis_records_by_bacteria[bacteria] as u64,
        shard.identified_records_by_bacteria[bacteria],
        shard.resistance_tested_records_by_bacteria[bacteria],
        u64::from(shard.acquisition_population.is_infected(bacteria, person)),
        u64::from(
            shard
                .acquisition_population
                .has_microbiome(bacteria, person),
        ),
    ];
    // The complete infection record roster: no extra, missing, or
    // misindexed record can hide.
    projection.extend(shard.infections.iter().map(|slab| slab.len() as u64));
    // Diagnostics contents, lengths, and capacities.
    projection.push(shard.diagnostics.initiated_day.len() as u64);
    projection.push(shard.diagnostics.initiated_day.capacity() as u64);
    projection.extend(
        shard
            .diagnostics
            .initiated_day
            .iter()
            .map(|&day| u64::from(day)),
    );
    projection.push(shard.diagnostics.result_profile.len() as u64);
    projection.push(shard.diagnostics.result_profile.capacity() as u64);
    projection.extend(
        shard
            .diagnostics
            .result_profile
            .iter()
            .map(|profile| u64::from(profile.as_u32())),
    );
    projection.push(shard.diagnostics.result_error_mask.len() as u64);
    projection.push(shard.diagnostics.result_error_mask.capacity() as u64);
    projection.extend(shard.diagnostics.result_error_mask.iter().copied());
    projection.push(shard.diagnostics.free_slots.len() as u64);
    projection.push(shard.diagnostics.free_slots.capacity() as u64);
    projection.extend(
        shard
            .diagnostics
            .free_slots
            .iter()
            .map(|&slot| u64::from(slot)),
    );
    projection.push(shard.diagnostics.active_records as u64);
    // Care and treatment-context dirty vectors (contents and capacities).
    projection.push(shard.care_dirty_by_person.len() as u64);
    projection.push(shard.care_dirty_by_person.capacity() as u64);
    projection.extend(
        shard
            .care_dirty_by_person
            .iter()
            .map(|&flag| u64::from(flag)),
    );
    projection.push(shard.care_dirty_people.len() as u64);
    projection.push(shard.care_dirty_people.capacity() as u64);
    projection.extend(
        shard
            .care_dirty_people
            .iter()
            .map(|&dirty| u64::from(dirty)),
    );
    projection.push(shard.treatment_context_dirty_by_person.len() as u64);
    projection.push(shard.treatment_context_dirty_by_person.capacity() as u64);
    projection.extend(
        shard
            .treatment_context_dirty_by_person
            .iter()
            .map(|&flag| u64::from(flag)),
    );
    projection.push(shard.treatment_context_dirty_people.len() as u64);
    projection.push(shard.treatment_context_dirty_people.capacity() as u64);
    projection.extend(
        shard
            .treatment_context_dirty_people
            .iter()
            .map(|&dirty| u64::from(dirty)),
    );
    // Mechanism tracker and progression scratch (contents and capacities).
    projection.extend(shard.infection_mechanism_tracker.counts().iter().copied());
    projection.push(shard.clearance_scratch.len() as u64);
    projection.push(shard.clearance_scratch.capacity() as u64);
    projection.extend(
        shard
            .clearance_scratch
            .iter()
            .flat_map(|candidate| [candidate.record as u64, u64::from(candidate.drug_assisted)]),
    );
    projection.push(shard.down_crossed_scratch.len() as u64);
    projection.push(shard.down_crossed_scratch.capacity() as u64);
    projection.extend(shard.down_crossed_scratch.iter().map(|&index| index as u64));
    projection.push(shard.microbiomes.len() as u64);
    let treatment_tracking_rosters = shard
        .infections
        .iter()
        .map(|slab| vec_projection(&slab.treatment_tracking_records))
        .collect();
    let restart_tracking_rosters = shard
        .infections
        .iter()
        .map(|slab| vec_projection(&slab.restart_tracking_records))
        .collect();
    (
        projection,
        treatment_tracking_rosters,
        restart_tracking_rosters,
    )
}

#[derive(Debug, PartialEq, Eq)]
struct ResistanceSummaryProjection {
    sum_by_pair: Vec<u64>,
    positive_by_pair: Vec<u64>,
    hospital_acquired_sum_q_by_pair: Vec<u64>,
    hospitalized_positive_by_pair: Vec<u64>,
    positive_records_by_bacteria: Vec<u64>,
    majority_records_by_bacteria: Vec<u64>,
    mic_sum_by_pair: Vec<u64>,
    mic_lt2_by_pair: Vec<u64>,
    context_deltas: Vec<(u32, i64, i64)>,
    mechanism_deltas: Vec<(u32, i64)>,
    records: u64,
    profile_cells: u64,
    collects_detail: bool,
}

fn summary_projection(summary: &ResistanceGenotypeSummary) -> ResistanceSummaryProjection {
    ResistanceSummaryProjection {
        sum_by_pair: summary
            .sum_by_pair
            .iter()
            .map(|value| value.to_bits())
            .collect(),
        positive_by_pair: summary.positive_by_pair.clone(),
        hospital_acquired_sum_q_by_pair: summary.hospital_acquired_sum_q_by_pair.clone(),
        hospitalized_positive_by_pair: summary.hospitalized_positive_by_pair.clone(),
        positive_records_by_bacteria: summary.positive_records_by_bacteria.clone(),
        majority_records_by_bacteria: summary.majority_records_by_bacteria.clone(),
        mic_sum_by_pair: summary
            .mic_sum_by_pair
            .iter()
            .map(|value| value.to_bits())
            .collect(),
        mic_lt2_by_pair: summary.mic_lt2_by_pair.clone(),
        context_deltas: summary
            .context_deltas
            .iter()
            .map(|delta| {
                (
                    delta.pair,
                    delta.hospital_acquired_sum_q,
                    delta.hospitalized_positive,
                )
            })
            .collect(),
        mechanism_deltas: summary
            .mechanism_deltas
            .iter()
            .map(|delta| (delta.cell, delta.change))
            .collect(),
        records: summary.records,
        profile_cells: summary.profile_cells,
        collects_detail: summary.collects_detail(),
    }
}

#[derive(Debug, PartialEq, Eq)]
struct InfectionContextStockProjection {
    active_above_eps: Vec<u64>,
    carrier: Vec<u64>,
    currently_hospitalized: Vec<u64>,
    resistant: Vec<u64>,
    resistant_carrier: Vec<u64>,
    resistant_currently_hospitalized: Vec<u64>,
    hospital_acquired_sum_q_by_pair: Vec<u64>,
    hospitalized_positive_by_pair: Vec<u64>,
}

fn context_stock_projection(shard: &GenotypeShard) -> InfectionContextStockProjection {
    let (
        active_above_eps,
        carrier,
        currently_hospitalized,
        resistant,
        resistant_carrier,
        resistant_currently_hospitalized,
        hospital_acquired_sum_q_by_pair,
        hospitalized_positive_by_pair,
    ) = shard.debug_infection_context_stocks();
    InfectionContextStockProjection {
        active_above_eps,
        carrier,
        currently_hospitalized,
        resistant,
        resistant_carrier,
        resistant_currently_hospitalized,
        hospital_acquired_sum_q_by_pair,
        hospitalized_positive_by_pair,
    }
}

#[derive(Debug, PartialEq, Eq)]
struct DailySummaryRowProjection {
    epoch: u64,
    counts: Vec<u64>,
}

fn daily_summary_row_projection(log: &DailySummaryLog) -> DailySummaryRowProjection {
    let row = log.row(0).expect("one committed daily-summary row");
    let mut counts = DAILY_SCALAR_ORDER
        .iter()
        .map(|&field| row.scalar(field))
        .collect::<Vec<_>>();
    for &field in &DAILY_BACTERIA_COUNT_ORDER {
        counts.extend_from_slice(row.by_bacteria(field));
    }
    counts.extend_from_slice(row.infection_acquisition_people_by_syndrome());
    counts.extend_from_slice(row.deaths_infected_by_bacteria_region());
    counts.extend_from_slice(row.deaths_by_region());
    counts.extend_from_slice(row.deaths_by_region_age());
    counts.extend_from_slice(row.syndrome_deaths_sepsis_by_region());
    counts.extend_from_slice(row.syndrome_deaths_infection_non_sepsis_by_region());
    counts.extend(
        DAILY_ACQUISITION_SCALAR_ORDER
            .iter()
            .map(|&field| row.acquisition_scalar(field)),
    );
    for &field in &DAILY_ACQUISITION_BACTERIA_ORDER {
        counts.extend_from_slice(row.acquisition_by_bacteria(field));
    }
    counts.extend_from_slice(row.infection_acquisition_events_by_bacteria_home_region());
    counts.extend_from_slice(row.hospital_acquisition_events_by_bacteria_region());
    DailySummaryRowProjection {
        epoch: row.epoch(),
        counts,
    }
}

/// `DailySummaryExchange::commit` intentionally replaces the S01
/// `Infections` range with the maintained above-epsilon stock after
/// worker reduction. Project that one production-owned range over the
/// otherwise exact worker-local counts before comparing the committed row.
fn committed_daily_counts_oracle(shard: &GenotypeShard) -> Vec<u64> {
    // Project only the externally persisted scalar/vector prefix. The
    // internal flattened accumulator also owns auxiliary planes that are
    // appended separately by `daily_summary_row_projection` and is not an
    // external row layout oracle.
    let mut counts = DAILY_SCALAR_ORDER
        .iter()
        .map(|&field| shard.daily_summary.scalar_for_test(field))
        .collect::<Vec<_>>();
    let bacteria_count = shard.program.bacteria_count();
    for &field in &DAILY_BACTERIA_COUNT_ORDER {
        counts.extend_from_slice(shard.daily_summary.bacteria_counts(field));
    }
    let infections_position = DAILY_BACTERIA_COUNT_ORDER
        .iter()
        .position(|&field| field == DailyBacteriaCount::Infections)
        .expect("the persisted daily projection includes infection stocks");
    let infections_start = DAILY_SCALAR_ORDER.len() + infections_position * bacteria_count;
    let stocks = context_stock_projection(shard);
    assert_eq!(stocks.active_above_eps.len(), bacteria_count);
    counts[infections_start..infections_start + bacteria_count]
        .copy_from_slice(&stocks.active_above_eps);
    counts
}

#[derive(Debug, PartialEq, Eq)]
struct CommittedResistanceSummaryProjection {
    epoch: u64,
    infection_sum_by_pair: Vec<u64>,
    infection_positive_by_pair: Vec<u64>,
    microbiome_sum_by_pair: Vec<u64>,
    microbiome_positive_by_pair: Vec<u64>,
    hospital_acquired_sum_by_pair: Vec<u64>,
    hospitalized_positive_by_pair: Vec<u64>,
    hospitalized_sum_q_by_pair: Vec<u64>,
}

fn committed_resistance_summary_projection(
    log: &DailyResistanceSummaryLog,
) -> CommittedResistanceSummaryProjection {
    let row = log.row(0).expect("one committed resistance-summary row");
    CommittedResistanceSummaryProjection {
        epoch: row.epoch(),
        infection_sum_by_pair: row
            .sum_by_pair(ResistanceCompartment::Infection)
            .iter()
            .map(|value| value.to_bits())
            .collect(),
        infection_positive_by_pair: row
            .positive_by_pair(ResistanceCompartment::Infection)
            .to_vec(),
        microbiome_sum_by_pair: row
            .sum_by_pair(ResistanceCompartment::Microbiome)
            .iter()
            .map(|value| value.to_bits())
            .collect(),
        microbiome_positive_by_pair: row
            .positive_by_pair(ResistanceCompartment::Microbiome)
            .to_vec(),
        hospital_acquired_sum_by_pair: row
            .hospital_acquired_sum_by_pair()
            .iter()
            .map(|value| value.to_bits())
            .collect(),
        hospitalized_positive_by_pair: row.hospitalized_positive_by_pair().to_vec(),
        hospitalized_sum_q_by_pair: row.hospitalized_sum_q_by_pair().to_vec(),
    }
}

#[derive(Debug, PartialEq, Eq)]
struct CommittedInfectionContextProjection {
    epoch: u64,
    carrier: Vec<u64>,
    non_carrier: Vec<u64>,
    currently_hospitalized: Vec<u64>,
    currently_community: Vec<u64>,
    resistant_carrier: Vec<u64>,
    resistant_non_carrier: Vec<u64>,
    resistant_currently_hospitalized: Vec<u64>,
    resistant_currently_community: Vec<u64>,
}

fn committed_infection_context_projection(
    log: &DailyInfectionContextSummaryLog,
) -> CommittedInfectionContextProjection {
    let row = log.row(0).expect("one committed infection-context row");
    CommittedInfectionContextProjection {
        epoch: row.epoch(),
        carrier: row
            .by_bacteria(DailyInfectionContextField::CarrierInfections)
            .to_vec(),
        non_carrier: row
            .by_bacteria(DailyInfectionContextField::NonCarrierInfections)
            .to_vec(),
        currently_hospitalized: row
            .by_bacteria(DailyInfectionContextField::CurrentlyHospitalizedInfections)
            .to_vec(),
        currently_community: row
            .by_bacteria(DailyInfectionContextField::CurrentlyCommunityInfections)
            .to_vec(),
        resistant_carrier: row
            .by_bacteria(DailyInfectionContextField::ResistantCarrierInfections)
            .to_vec(),
        resistant_non_carrier: row
            .by_bacteria(DailyInfectionContextField::ResistantNonCarrierInfections)
            .to_vec(),
        resistant_currently_hospitalized: row
            .by_bacteria(DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections)
            .to_vec(),
        resistant_currently_community: row
            .by_bacteria(DailyInfectionContextField::ResistantCurrentlyCommunityInfections)
            .to_vec(),
    }
}

struct MaterializedSummaryBoundary {
    daily: DailySummaryLog,
    resistance: DailyResistanceSummaryLog,
    infection_context: DailyInfectionContextSummaryLog,
}

/// Materialize the production daily boundary for the already-enabled,
/// already-populated day after its pre-rule calibration snapshot, in
/// production order: flow frontiers, scalar finish, daily publish,
/// resistance-summary publish, both reductions, then both commits. No new
/// day is begun (nothing is cleared).
fn materialize_summary_boundary(
    shard: &mut GenotypeShard,
    epoch: u64,
) -> MaterializedSummaryBoundary {
    shard.finish_daily_flow_frontiers();
    shard.finish_daily_summary(epoch);
    shard.daily_summary_exchange.publish(
        shard.worker_id,
        epoch,
        &shard.daily_summary,
        [
            &shard.activity_sum_by_bacteria,
            &shard.max_activity_sum_by_bacteria,
            &shard.pure_activity_sum_by_bacteria,
            &shard.max_pure_activity_sum_by_bacteria,
            &shard.potential_activity_sum_by_bacteria,
            &shard.max_potential_activity_sum_by_bacteria,
        ],
    );
    shard.summary_exchange.publish(
        shard.worker_id,
        &shard.infection_summary,
        &shard.microbiome_summary,
    );
    shard.summary_exchange.reduce(0);
    shard.daily_summary_exchange.reduce(0);
    shard.summary_exchange.commit(epoch);
    shard.daily_summary_exchange.commit(epoch);
    MaterializedSummaryBoundary {
        daily: shard.daily_summary_exchange.take_log(),
        resistance: shard.summary_exchange.take_log(),
        infection_context: shard.daily_summary_exchange.take_infection_context_log(),
    }
}

fn assert_materialized_summary_boundaries_equal(
    left: &GenotypeShard,
    left_boundary: &MaterializedSummaryBoundary,
    right: &GenotypeShard,
    right_boundary: &MaterializedSummaryBoundary,
    expected_epoch: u64,
) {
    assert_eq!(left.daily_summary.counts(), right.daily_summary.counts());
    let left_infection_summary = summary_projection(&left.infection_summary);
    let right_infection_summary = summary_projection(&right.infection_summary);
    assert_eq!(left_infection_summary, right_infection_summary);
    assert_eq!(
        summary_projection(&left.microbiome_summary),
        summary_projection(&right.microbiome_summary)
    );
    assert_eq!(
        context_stock_projection(left),
        context_stock_projection(right)
    );

    let left_daily = daily_summary_row_projection(&left_boundary.daily);
    let right_daily = daily_summary_row_projection(&right_boundary.daily);
    assert_eq!(left_daily, right_daily);
    assert_eq!(left_daily.epoch, expected_epoch);
    let left_daily_oracle = committed_daily_counts_oracle(left);
    let right_daily_oracle = committed_daily_counts_oracle(right);
    assert_eq!(
        &left_daily.counts[..left_daily_oracle.len()],
        left_daily_oracle.as_slice()
    );
    assert_eq!(
        &right_daily.counts[..right_daily_oracle.len()],
        right_daily_oracle.as_slice()
    );

    let left_resistance = committed_resistance_summary_projection(&left_boundary.resistance);
    let right_resistance = committed_resistance_summary_projection(&right_boundary.resistance);
    assert_eq!(left_resistance, right_resistance);
    assert_eq!(left_resistance.epoch, expected_epoch);

    let left_context = committed_infection_context_projection(&left_boundary.infection_context);
    let right_context = committed_infection_context_projection(&right_boundary.infection_context);
    assert_eq!(left_context, right_context);
    assert_eq!(left_context.epoch, expected_epoch);
    let left_row = left_boundary
        .infection_context
        .row(0)
        .expect("one committed left context row");
    assert_published_context_matches_oracle(left, left_row);
    let right_row = right_boundary
        .infection_context
        .row(0)
        .expect("one committed right context row");
    assert_published_context_matches_oracle(right, right_row);

    let (_, _, _, _, _, _, left_oracle_sum_q, left_oracle_positive) =
        left.debug_infection_context_stocks();
    // The committed hospital-acquired plane equals the independent fresh
    // per-record scan exactly, through the single f64 boundary.
    assert_eq!(
        left_resistance.hospital_acquired_sum_by_pair,
        left_oracle_sum_q
            .iter()
            .map(|&q| (q as f64 / u16::MAX as f64).to_bits())
            .collect::<Vec<_>>()
    );
    assert_eq!(
        left_resistance.hospitalized_positive_by_pair,
        left_oracle_positive
    );
    // Compare the committed S67 numerators exactly with an independent
    // scan of the entire slab on the same day.
    assert_eq!(
        left_resistance.hospitalized_sum_q_by_pair,
        left.debug_hospitalized_sum_q_by_pair()
    );
    let (_, _, _, _, _, _, right_oracle_sum_q, right_oracle_positive) =
        right.debug_infection_context_stocks();
    assert_eq!(
        right_resistance.hospital_acquired_sum_by_pair,
        right_oracle_sum_q
            .iter()
            .map(|&q| (q as f64 / u16::MAX as f64).to_bits())
            .collect::<Vec<_>>()
    );
    assert_eq!(
        right_resistance.hospitalized_positive_by_pair,
        right_oracle_positive
    );
    assert_eq!(
        right_resistance.hospitalized_sum_q_by_pair,
        right.debug_hospitalized_sum_q_by_pair()
    );
}

#[derive(Debug, PartialEq, Eq)]
struct MicrobiomeGenotypeTableProjection {
    summary: ResistanceSummaryProjection,
    resistant_record_counts: Vec<u64>,
    recomputed_resistant_record_count: u64,
    unique_profile_count: usize,
    active_profile_count: usize,
    resident_profile_bytes: usize,
}

fn microbiome_genotype_table_projection(
    shard: &GenotypeShard,
) -> MicrobiomeGenotypeTableProjection {
    let mut summary =
        ResistanceGenotypeSummary::new(shard.program.bacteria_count(), shard.program.drug_count());
    shard
        .microbiome_genotypes
        .collect_summary_into(&shard.program, &mut summary);
    MicrobiomeGenotypeTableProjection {
        summary: summary_projection(&summary),
        resistant_record_counts: shard
            .microbiome_genotypes
            .resistant_record_counts()
            .collect(),
        recomputed_resistant_record_count: shard
            .microbiome_genotypes
            .recomputed_resistant_record_count(&shard.program),
        unique_profile_count: shard.microbiome_genotypes.unique_profile_count(),
        active_profile_count: shard.microbiome_genotypes.active_profile_count(),
        resident_profile_bytes: shard.microbiome_genotypes.resident_profile_bytes(),
    }
}

fn independently_derived_microbiome_profile_id(
    shard: &GenotypeShard,
    bacteria: usize,
    mask: u64,
) -> GenotypeProfileId {
    let mut oracle = CanonicalMicrobiomeGenotypeTable::new(&shard.program);
    for existing_bacteria in 0..shard.program.bacteria_count() {
        for person in 0..shard.people {
            if !shard.microbiomes.contains(person, existing_bacteria) {
                continue;
            }
            let expected = oracle.activate_mask(
                &shard.program,
                existing_bacteria,
                shard.microbiomes.mask(person, existing_bacteria),
            );
            assert_eq!(
                expected,
                shard.microbiomes.profile(person, existing_bacteria),
                "the independent canonical table must reproduce every pre-route profile ID"
            );
        }
    }
    oracle.activate_mask(&shard.program, bacteria, mask)
}

#[derive(Debug, PartialEq, Eq)]
struct AcquisitionScratchProjection {
    forced_microbiome_events: VecProjection<AcquisitionEvent>,
    forced_infection_events: VecProjection<AcquisitionEvent>,
    pending_microbiome_acquisitions: VecProjection<(u64, u32, u32, u32, u8, bool, bool)>,
    microbiome_acquisition_events: VecProjection<AcquisitionEvent>,
    infection_acquisition_events: VecProjection<AcquisitionEvent>,
    microbiome_acquisition_masks: VecProjection<u64>,
    microbiome_new_pairs: VecProjection<u32>,
    microbiome_acquisition_summary_preaggregated: bool,
}

fn acquisition_scratch_projection(shard: &GenotypeShard) -> AcquisitionScratchProjection {
    AcquisitionScratchProjection {
        forced_microbiome_events: vec_projection(&shard.forced_microbiome_events_for_test),
        forced_infection_events: vec_projection(&shard.forced_infection_events_for_test),
        pending_microbiome_acquisitions: VecProjection {
            len: shard.pending_microbiome_acquisitions.len(),
            capacity: shard.pending_microbiome_acquisitions.capacity(),
            values: shard
                .pending_microbiome_acquisitions
                .iter()
                .map(|acquisition| {
                    (
                        acquisition.mask,
                        acquisition.person,
                        acquisition.clearance_due,
                        acquisition.profile.as_u32(),
                        acquisition.bacteria,
                        acquisition.resistance_dynamic,
                        acquisition.from_local_persistence,
                    )
                })
                .collect(),
        },
        microbiome_acquisition_events: vec_projection(&shard.microbiome_acquisition_events),
        infection_acquisition_events: vec_projection(&shard.infection_acquisition_events),
        microbiome_acquisition_masks: vec_projection(&shard.microbiome_acquisition_masks),
        microbiome_new_pairs: vec_projection(&shard.microbiome_new_pairs),
        microbiome_acquisition_summary_preaggregated: shard
            .microbiome_acquisition_summary_preaggregated,
    }
}

fn prepare_immune_replacement(shard: &mut GenotypeShard, bacteria: usize, record: usize) {
    // Above the resolution level, first immune control retains the episode.
    // Hold a positive burden at the boundary so the first event retires it.
    let resolution =
        course::Episode::resolution_level(shard.clinical_program.onset_threshold(bacteria));
    assert!(resolution > INFECTION_EPS);
    let infection = &mut shard.infections[bacteria];
    assert!(infection.course_centre.is_some());
    assert!(!infection.course[record].immune_controlled);
    assert_eq!(infection.antibiotic_effect[record], 0.0);
    infection.level[record] = resolution;
    infection.baseline_change[record] = 0.0;
    infection.clearance_base_log_odds[record] = f64::INFINITY;
    shard.immune_clearance = true;
    shard.steady_state_clearance_replacement = true;
}

#[test]
fn steady_state_replacement_progression_rejects_out_of_horizon_before_any_mutation() {
    let delay = normalized_post_infection_evaluation_days(
        crate::engine_v3::treatment::TreatmentProgram::from_default_store().drug_evaluation_days(),
    );
    assert!(delay > 0, "the default evaluation delay is positive");

    let setup = |setup_day: u64| {
        let (mut shard, _program) = route_test_shard(64);
        shard.acquisition_events = true;
        let bacteria = 0usize;
        let (person, context) = (0..shard.people)
            .filter_map(|person| {
                (!shard.acquisition_population.is_infected(bacteria, person)
                    && shard
                        .acquisition_program
                        .infection_human_reservoir_probability(bacteria, {
                            let context = shard.acquisition_population.context(person);
                            context.in_hospital
                        })
                        > 0.0)
                    .then_some((person, shard.acquisition_population.context(person)))
            })
            .next()
            .expect("an absent eligible pair must exist");
        let stream = 0xcb8c_242b_6a0d_1cd7u64;
        shard.forced_microbiome_events_for_test = Vec::new();
        shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
            person as u32,
            bacteria as u8,
            context,
            stream,
        )];
        shard.daily_summary.begin_day(true);
        shard.treatments.rebuild_activity_snapshot();
        let report = shard.apply_acquisition_events(setup_day, 0xA17E_5EED);
        assert_eq!(report.infection.events, 1);
        let record = shard
            .person_infections
            .find_bacteria(person, bacteria)
            .expect("one canonical owner")
            .record as usize;
        prepare_immune_replacement(&mut shard, bacteria, record);
        // Production observes the calibration/genotype stock before the
        // day's progression rules. The setup infection is fixture state,
        // not a late substitute for this pre-route boundary.
        shard.capture_pre_rule_calibration_snapshot();
        let (_, fresh_generation) = shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria)
            .expect("the setup infection must be scheduled");
        (shard, person, bacteria, record, fresh_generation)
    };

    // The setup acquisition day is separated from the progression day:
    // compact representation constrains only the former. The valid
    // progression day is the true u32 boundary in EVERY profile.
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    let setup_day = 65_534u64;
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    let setup_day = u64::from(u32::MAX) - u64::from(delay);
    let accepted_progression_day = u64::from(u32::MAX) - u64::from(delay);
    let out_of_horizon = accepted_progression_day + 1;

    // Out-of-horizon progression: the phase guard rejects before any
    // infection, profile, summary, counter, index, tracker, scratch, or
    // schedule state changes.
    let (mut rejected, person, bacteria, record, fresh_generation) = setup(setup_day);
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        rejected.progress_infections(out_of_horizon, 0xC1EA_2A11)
    }));
    let error = match result {
        Err(error) => error,
        Ok(_) => panic!("the out-of-horizon progression must be rejected"),
    };
    let message = error
        .downcast_ref::<String>()
        .cloned()
        .or_else(|| {
            error
                .downcast_ref::<&'static str>()
                .map(|text| text.to_string())
        })
        .unwrap_or_default();
    assert!(
        message.contains("v3 post-infection due-day overflow"),
        "panic message must contain the due-day overflow token: {message}"
    );

    // Immediately after the rejected call, compare the rejected shard
    // with the untouched deterministic twin on the complete accessible
    // daily-summary counts and the deterministic infection-context stock
    // projection.
    let (mut twin, twin_person, twin_bacteria, twin_record, twin_fresh_generation) =
        setup(setup_day);
    assert_eq!(person, twin_person);
    assert_eq!(bacteria, twin_bacteria);
    assert_eq!(record, twin_record);
    assert_eq!(fresh_generation, twin_fresh_generation);
    assert_eq!(
        person_projection(&rejected, person, bacteria),
        person_projection(&twin, person, bacteria)
    );
    assert_eq!(
        context_stock_projection(&rejected),
        context_stock_projection(&twin)
    );
    assert_eq!(rejected.daily_summary.counts(), twin.daily_summary.counts());

    // Retry the same valid progression call on the REJECTED shard and on
    // an untouched deterministic twin, then compare every field of the
    // report and the complete route state projection.
    let retry = rejected.progress_infections(accepted_progression_day, 0xC1EA_2A11);
    let twin_report = twin.progress_infections(accepted_progression_day, 0xC1EA_2A11);
    // This is the immediate post-route boundary, before summary
    // materialization or schedule consumption.
    assert_eq!(rejected.daily_summary.counts(), twin.daily_summary.counts());
    assert_eq!(
        context_stock_projection(&rejected),
        context_stock_projection(&twin)
    );
    assert_eq!(retry.updates, twin_report.updates);
    assert_eq!(
        retry.mechanism_evaluations,
        twin_report.mechanism_evaluations
    );
    assert_eq!(retry.clearance_candidates, twin_report.clearance_candidates);
    assert_eq!(retry.clearance_candidates, 1);
    assert_eq!(retry.immune_clearance_events, 1);
    assert_eq!(
        retry.immune_clearance_events,
        twin_report.immune_clearance_events
    );
    assert_eq!(
        retry.symptom_onset_evaluations,
        twin_report.symptom_onset_evaluations
    );
    assert_eq!(retry.symptom_onsets, twin_report.symptom_onsets);
    assert_eq!(
        retry.bacterial_test_evaluations,
        twin_report.bacterial_test_evaluations
    );
    assert_eq!(
        retry.bacterial_identifications,
        twin_report.bacterial_identifications
    );
    assert_eq!(
        retry.resistance_test_evaluations,
        twin_report.resistance_test_evaluations
    );
    assert_eq!(
        retry.resistance_tests_initiated,
        twin_report.resistance_tests_initiated
    );
    assert_eq!(
        retry.resistance_result_evaluations,
        twin_report.resistance_result_evaluations
    );
    assert_eq!(retry.resistance_results, twin_report.resistance_results);
    assert_eq!(retry.checksum, twin_report.checksum);
    // Re-read the complete person-infection owner (link, person,
    // bacteria, record) after the valid calls: the replacement keeps
    // exactly one canonical owner on both shards.
    let rejected_owner = rejected.person_infections.find_bacteria(person, bacteria);
    let twin_owner = twin.person_infections.find_bacteria(person, bacteria);
    assert_eq!(rejected_owner, twin_owner);
    let owner = rejected_owner.expect("the replacement keeps one canonical owner");
    assert_eq!(
        infection_record_projection(&rejected, bacteria, owner.record as usize),
        infection_record_projection(&twin, bacteria, owner.record as usize)
    );
    assert_eq!(
        person_projection(&rejected, person, bacteria),
        person_projection(&twin, person, bacteria)
    );
    assert_eq!(
        rejected.debug_infection_context_stocks(),
        twin.debug_infection_context_stocks()
    );
    let replacement_profile = rejected.infections[bacteria].profile[owner.record as usize];
    assert_eq!(
        rejected
            .infection_genotypes
            .active_and_retained_counts(bacteria, replacement_profile),
        twin.infection_genotypes
            .active_and_retained_counts(bacteria, replacement_profile)
    );

    // The replacement schedule stores the exact accepted progression
    // start and generation on both shards, and the exact due u32::MAX
    // evaluation fires identically on both.
    let rejected_schedule = rejected
        .post_infection_evaluations
        .scheduled_start_day_and_generation(person, bacteria)
        .expect("the rejected-then-retried shard has a replacement schedule");
    let twin_schedule = twin
        .post_infection_evaluations
        .scheduled_start_day_and_generation(person, bacteria)
        .expect("the twin has a replacement schedule");
    assert_eq!(rejected_schedule, twin_schedule);
    let (replacement_day, replacement_generation) = rejected_schedule;
    assert_eq!(
        replacement_generation,
        fresh_generation.wrapping_add(1),
        "the replacement schedule generation is the fresh generation's exact successor"
    );
    assert_eq!(
        replacement_day,
        accepted_progression_day.min(u32::MAX as u64) as u32,
        "the replacement schedules the exact accepted progression day"
    );

    // Complete both production exchange paths before the extra
    // post-infection schedule consumption, in their real order. Compare
    // exact committed rows, all local summary fields, all eight
    // context-oracle outputs, and both contextual resistance planes.
    let rejected_boundary = materialize_summary_boundary(&mut rejected, accepted_progression_day);
    let twin_boundary = materialize_summary_boundary(&mut twin, accepted_progression_day);
    assert_materialized_summary_boundaries_equal(
        &rejected,
        &rejected_boundary,
        &twin,
        &twin_boundary,
        accepted_progression_day,
    );

    let due_day = accepted_progression_day + u64::from(delay);
    assert_eq!(due_day, u64::from(u32::MAX));
    let rejected_evaluation = rejected
        .post_infection_evaluations
        .evaluate_due(due_day, |_person, start| {
            Some(start as u64 == accepted_progression_day)
        });
    let twin_evaluation = twin
        .post_infection_evaluations
        .evaluate_due(due_day, |_person, start| {
            Some(start as u64 == accepted_progression_day)
        });
    assert_eq!(rejected_evaluation, (1, 1));
    assert_eq!(rejected_evaluation, twin_evaluation);
    assert_eq!(
        rejected
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria),
        twin.post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria)
    );
}

#[test]
fn day_zero_replacement_infection_supersedes_the_fresh_event_at_the_production_writer() {
    let (mut shard, _program) = route_test_shard(64);
    shard.acquisition_events = true;
    let bacteria = 0usize;
    let (person, context) = (0..shard.people)
        .filter_map(|person| {
            (!shard.acquisition_population.is_infected(bacteria, person)
                && shard
                    .acquisition_program
                    .infection_human_reservoir_probability(bacteria, {
                        let context = shard.acquisition_population.context(person);
                        context.in_hospital
                    })
                    > 0.0)
                .then_some((person, shard.acquisition_population.context(person)))
        })
        .next()
        .expect("an absent eligible pair must exist");
    let stream = 0xcb8c_242b_6a0d_1cd7u64;
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        stream,
    )];
    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(0, 0xA17E_5EED);
    assert_eq!(report.infection.events, 1);
    let (_, fresh_generation) = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(person, bacteria)
        .expect("the fresh day-zero infection is scheduled");
    let record = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("one canonical owner")
        .record as usize;
    prepare_immune_replacement(&mut shard, bacteria, record);
    let report = shard.progress_infections(0, 0xC1EA_2A11);
    assert_eq!(report.clearance_candidates, 1);
    assert_eq!(report.immune_clearance_events, 1);
    let (replacement_day, replacement_generation) = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(person, bacteria)
        .expect("the replacement is scheduled at the production writer");
    assert_eq!(
        replacement_day, 0,
        "the production replacement writer schedules day zero"
    );
    assert_ne!(
        replacement_generation, fresh_generation,
        "the replacement supersedes the fresh event"
    );
    // Only the replacement event ever fires, exactly at the delay.
    let delay = shard.treatment_program.drug_evaluation_days().max(0) as u32;
    for day in 0..u64::from(delay) {
        assert_eq!(
            shard
                .post_infection_evaluations
                .evaluate_due(day, |_person, _start| Some(true)),
            (0, 0),
            "the superseded fresh event never fires"
        );
    }
    assert_eq!(
        shard
            .post_infection_evaluations
            .evaluate_due(u64::from(delay), |_person, start| Some(start == 0)),
        (1, 1),
        "exactly one replacement evaluation at the delay, reporting start zero"
    );
    shard.post_infection_evaluations.assert_invariants();
}

#[test]
fn day_zero_infection_evaluates_once_through_the_production_epoch_route() {
    let (mut shard, _program) = route_test_shard(64);
    shard.acquisition_events = true;
    shard.treatments.rebuild_activity_snapshot();
    let bacteria = 0usize;
    let (person, context) = (0..shard.people)
        .filter_map(|person| {
            // The evaluator route is alive-gated and prevention is
            // therapy-gated: select a young, untreated subject so the
            // forced infection commits and survives the production run.
            let young = shard.age_days_at_anchor_by_person[person] >= 0
                && shard.age_days_at_anchor_by_person[person] < 10 * 365;
            (young
                && !shard.acquisition_population.is_infected(bacteria, person)
                && shard
                    .treatments
                    .activity_exposures_for_person(person)
                    .is_empty()
                && shard
                    .acquisition_program
                    .infection_human_reservoir_probability(bacteria, {
                        let context = shard.acquisition_population.context(person);
                        context.in_hospital
                    })
                    > 0.0)
                .then_some((person, shard.acquisition_population.context(person)))
        })
        .next()
        .expect("a young untreated absent eligible pair must exist");
    let stream = 0xcb8c_242b_6a0d_1cd7u64;
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        stream,
    )];
    let delay = shard.treatment_program.drug_evaluation_days().max(0) as u32;
    let report = shard.run(GenotypeEpochRunConfig {
        passes: delay as usize + 1,
        epoch_start: 0,
        seed: 0x1234_5678,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 0,
    });
    assert_eq!(report.completed_passes, delay as usize + 1);
    assert_eq!(
        report.post_infection_evaluations, 1,
        "exactly one evaluation through the production epoch evaluator route"
    );
}

#[test]
fn runtime_terminal_day_preflight_is_checked_and_failure_atomic() {
    fn run_config(passes: usize, epoch_start: u64) -> GenotypeEpochRunConfig {
        GenotypeEpochRunConfig {
            passes,
            epoch_start,
            seed: 0xA17E_5EED,
            calibration_collect_stride: 0,
            clearance_prefetch_distance: 0,
        }
    }

    fn config_with_routes(
        people: usize,
        acquisition_events: bool,
        steady_state_clearance_replacement: bool,
    ) -> GenotypeEpochRuntimeConfig {
        let mut config = route_test_config(people);
        config.acquisition_events = acquisition_events;
        config.steady_state_clearance_replacement = steady_state_clearance_replacement;
        config
    }

    fn build_runtime(config: GenotypeEpochRuntimeConfig) -> GenotypeEpochRuntime {
        GenotypeEpochRuntime::new_with_exchange_mode_for_test(
            config,
            ExchangeModeOverride {
                lookahead: false,
                partitioned_summary: false,
                ratchet_writer_moved_for_test: false,
            },
        )
    }

    fn build_boundary_runtime(
        acquisition_events: bool,
        steady_state_clearance_replacement: bool,
    ) -> GenotypeEpochRuntime {
        let runtime = build_runtime(config_with_routes(
            0,
            acquisition_events,
            steady_state_clearance_replacement,
        ));
        assert_eq!(
            runtime.people, 0,
            "artificial high-day proofs require the public zero-population runtime"
        );
        runtime
    }

    fn build_realistic_runtime(
        acquisition_events: bool,
        steady_state_clearance_replacement: bool,
    ) -> GenotypeEpochRuntime {
        let runtime = build_runtime(config_with_routes(
            1,
            acquisition_events,
            steady_state_clearance_replacement,
        ));
        assert_eq!(
            runtime.people, 1,
            "normalization and rejected-then-valid proofs stay nonempty"
        );
        runtime
    }

    fn panic_message(error: Box<dyn std::any::Any + Send>) -> String {
        error
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| {
                error
                    .downcast_ref::<&'static str>()
                    .map(|text| text.to_string())
            })
            .unwrap_or_default()
    }

    fn run_rejected_with(
        runtime: &mut GenotypeEpochRuntime,
        config: GenotypeEpochRunConfig,
        token: &str,
    ) -> String {
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            runtime.run(config);
        }));
        let error = match result {
            Err(error) => error,
            Ok(_) => panic!("the invalid run must be rejected"),
        };
        let message = panic_message(error);
        assert!(
            message.contains(token),
            "panic message must contain {token:?}: {message}"
        );
        assert!(
            !runtime.epoch_txn_open,
            "every pre-dispatch rejection leaves the transaction closed"
        );
        assert!(
            !runtime.fault.is_set(),
            "every pre-dispatch rejection leaves the shared fault clear"
        );
        message
    }

    // The effective delay is derived independently through the
    // centralized normalization rule and the compiled treatment input —
    // never by reading the runtime's retained horizon field back.
    let effective_delay = normalized_post_infection_evaluation_days(
        crate::engine_v3::treatment::TreatmentProgram::from_default_store().drug_evaluation_days(),
    );
    assert!(
        effective_delay > 0,
        "the default evaluation delay is positive"
    );

    // Requested zero passes normalize to one on a separate, nonempty,
    // realistic-day runtime.
    let mut runtime = build_realistic_runtime(false, true);
    let report = runtime.run(run_config(0, 25_550));
    assert_eq!(report.completed_passes, 1, "zero passes normalize to one");

    // Checked terminal arithmetic really overflows and names the
    // complete required phrase. Zero population isolates this public
    // preflight proof from all worker-side person schedules.
    let mut overflowing = build_boundary_runtime(false, true);
    let message = run_rejected_with(
        &mut overflowing,
        run_config(2, u64::MAX),
        "v3 terminal-day preflight: terminal day overflows u64",
    );
    assert_eq!(
        message,
        "v3 terminal-day preflight: terminal day overflows u64"
    );

    // With a positive delay and at least one schedule-producing route,
    // the last accepted wide terminal day is u32::MAX - delay; the next
    // day is rejected by the post-infection horizon before dispatch.
    // This behavioral boundary exists only in wide (N/V/CV/NC)
    // configurations: in compact-only C the earlier u16 terminal guard
    // fires first, so the producer law is proven structurally below.
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    {
        let last_accepted = u64::from(u32::MAX) - u64::from(effective_delay);
        for (acquisition_events, steady_state_clearance_replacement) in
            [(false, true), (true, false), (true, true)]
        {
            let mut runtime =
                build_boundary_runtime(acquisition_events, steady_state_clearance_replacement);
            assert_eq!(runtime.post_infection_horizon_days, effective_delay);
            let report = runtime.run(run_config(1, last_accepted));
            assert_eq!(report.completed_passes, 1);
            assert!(!runtime.epoch_txn_open);
            assert!(!runtime.fault.is_set());
        }
        let rejected_horizon_day = last_accepted + 1 + u64::from(effective_delay);
        let expected_message = format!(
            "v3 terminal-day preflight: post-infection evaluation horizon day \
             {rejected_horizon_day} exceeds the u32 due-day representation"
        );
        for (acquisition_events, steady_state_clearance_replacement) in
            [(false, true), (true, false), (true, true)]
        {
            let mut runtime =
                build_boundary_runtime(acquisition_events, steady_state_clearance_replacement);
            assert_eq!(runtime.post_infection_horizon_days, effective_delay);
            let message = run_rejected_with(
                &mut runtime,
                run_config(1, last_accepted + 1),
                "v3 terminal-day preflight: post-infection evaluation horizon",
            );
            assert_eq!(message, expected_message);
        }

        // With no producer, the same public preflight retains only the
        // ordinary u32 representation boundary.
        let mut unreserved = build_boundary_runtime(false, false);
        assert_eq!(unreserved.post_infection_horizon_days, 0);
        let report = unreserved.run(run_config(1, u64::from(u32::MAX) - 1));
        assert_eq!(report.completed_passes, 1);
        let mut unreserved_rejected = build_boundary_runtime(false, false);
        let message = run_rejected_with(
            &mut unreserved_rejected,
            run_config(1, u64::from(u32::MAX)),
            "must be below u32::MAX",
        );
        assert_eq!(
            message,
            format!(
                "v3 terminal-day preflight: terminal day {} must be below u32::MAX",
                u32::MAX
            )
        );
    }
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    {
        // Compact-only binds the u16 ceiling before the later u32 horizon.
        // Exercise the public accepted and rejected boundary for every
        // producer combination on isolated zero-population runtimes.
        for (acquisition_events, steady_state_clearance_replacement, expected) in [
            (false, true, effective_delay),
            (true, false, effective_delay),
            (true, true, effective_delay),
            (false, false, 0),
        ] {
            let mut runtime =
                build_boundary_runtime(acquisition_events, steady_state_clearance_replacement);
            assert_eq!(
                runtime.post_infection_horizon_days, expected,
                "compact producer truth-table check"
            );
            let report = runtime.run(run_config(1, 65_534));
            assert_eq!(report.completed_passes, 1);
            assert!(!runtime.epoch_txn_open);
            assert!(!runtime.fault.is_set());

            let mut rejected =
                build_boundary_runtime(acquisition_events, steady_state_clearance_replacement);
            let message = run_rejected_with(
                &mut rejected,
                run_config(1, 65_535),
                "must be below u16::MAX",
            );
            assert_eq!(
                message,
                "v3 terminal-day preflight: terminal day 65535 must be below u16::MAX \
                 in the compact representation"
            );
        }
    }

    // Values above the compact range but below u32::MAX are valid in
    // ordinary, versioned, and combined configurations. This is another
    // artificial high-day leg and therefore remains zero-population.
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    {
        let mut above_compact = build_boundary_runtime(false, true);
        let report = above_compact.run(run_config(1, 100_000));
        assert_eq!(report.completed_passes, 1);
    }

    // After a caught intended rejection, the same runtime runs one
    // ordinary valid deterministic epoch and matches a fresh twin on
    // EVERY deterministic non-timing field of the returned epoch report
    // (a cloned projection with only the elapsed/duration fields zeroed,
    // compared through its Debug form so no report field can be
    // silently omitted), proving the rejected call neither dispatched
    // nor mutated model state.
    fn normalized_report_projection(report: &GenotypeEpochRunReport) -> String {
        let mut report = report.clone();
        report.elapsed = Duration::ZERO;
        for worker in &mut report.workers {
            worker.mechanism_elapsed = Duration::ZERO;
            worker.hgt_elapsed = Duration::ZERO;
            worker.activity_elapsed = Duration::ZERO;
            worker.progression_elapsed = Duration::ZERO;
            worker.clinical_elapsed = Duration::ZERO;
            worker.treatment_elapsed = Duration::ZERO;
            worker.mortality_elapsed = Duration::ZERO;
            worker.host_age_transition_elapsed = Duration::ZERO;
            worker.birth_elapsed = Duration::ZERO;
            worker.immunodeficiency_elapsed = Duration::ZERO;
            worker.travel_elapsed = Duration::ZERO;
            worker.hospitalization_elapsed = Duration::ZERO;
            worker.acquisition_elapsed = Duration::ZERO;
            worker.acquisition_infection_generation_elapsed = Duration::ZERO;
            worker.acquisition_microbiome_generation_elapsed = Duration::ZERO;
            worker.acquisition_microbiome_evaluation_elapsed = Duration::ZERO;
            worker.acquisition_genotype_activation_elapsed = Duration::ZERO;
            worker.acquisition_pair_commit_elapsed = Duration::ZERO;
            worker.acquisition_infection_application_elapsed = Duration::ZERO;
            worker.profile_exchange_elapsed = Duration::ZERO;
            worker.publish_barrier_elapsed = Duration::ZERO;
            worker.commit_barrier_elapsed = Duration::ZERO;
            worker.exchange_barrier_elapsed = Duration::ZERO;
            worker.calibration_elapsed = Duration::ZERO;
            worker.elapsed = Duration::ZERO;
            // Scheduler-dependent: the only non-deterministic affinity
            // field; requested_cpu and pinned are retained and compared.
            worker.affinity.observed_cpu = None;
        }
        format!("{report:?}")
    }

    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    let (rejected_terminal_day, expected_rejection_message) = (
        65_535u64,
        "v3 terminal-day preflight: terminal day 65535 must be below u16::MAX \
         in the compact representation"
            .to_string(),
    );
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    let (rejected_terminal_day, expected_rejection_message) = (
        u64::from(u32::MAX),
        format!(
            "v3 terminal-day preflight: terminal day {} must be below u32::MAX",
            u32::MAX
        ),
    );
    let mut rejected = build_realistic_runtime(false, true);
    let message = run_rejected_with(
        &mut rejected,
        run_config(1, rejected_terminal_day),
        "v3 terminal-day preflight",
    );
    assert_eq!(message, expected_rejection_message);
    let valid = run_config(1, 25_550);
    let report = rejected.run(valid);
    let mut twin = build_realistic_runtime(false, true);
    let twin_report = twin.run(valid);
    assert!(!rejected.epoch_txn_open);
    assert!(!rejected.fault.is_set());
    assert!(!twin.epoch_txn_open);
    assert!(!twin.fault.is_set());
    assert_eq!(
        normalized_report_projection(&report),
        normalized_report_projection(&twin_report),
        "every deterministic non-timing report field must match the fresh twin"
    );
}

#[test]
fn acquisition_apply_rejects_terminal_day_before_any_mutation() {
    fn assert_apply_reports_equivalent(
        left: &AcquisitionApplyReport,
        right: &AcquisitionApplyReport,
    ) {
        for (left_report, right_report) in [
            (&left.microbiome, &right.microbiome),
            (&left.infection, &right.infection),
        ] {
            assert_eq!(left_report.groups_visited, right_report.groups_visited);
            assert_eq!(
                left_report.envelope_candidates,
                right_report.envelope_candidates
            );
            assert_eq!(
                left_report.eligible_candidates,
                right_report.eligible_candidates
            );
            assert_eq!(left_report.base_candidates, right_report.base_candidates);
            assert_eq!(
                left_report.correction_candidates,
                right_report.correction_candidates
            );
            assert_eq!(
                left_report.exact_probability_evaluations,
                right_report.exact_probability_evaluations
            );
            assert_eq!(left_report.events, right_report.events);
        }
        assert_eq!(
            left.microbiome_treated_events,
            right.microbiome_treated_events
        );
        assert_eq!(
            left.treated_baseline_clearances,
            right.treated_baseline_clearances
        );
        assert_eq!(left.infection_prevented, right.infection_prevented);
        assert_eq!(
            left.same_day_microbiome_clearances,
            right.same_day_microbiome_clearances
        );
        assert_eq!(
            left.same_day_treated_microbiome_clearances,
            right.same_day_treated_microbiome_clearances
        );
        assert_eq!(
            left.local_persistence_incorporations_infection,
            right.local_persistence_incorporations_infection
        );
        assert_eq!(
            left.local_persistence_incorporations_carriage,
            right.local_persistence_incorporations_carriage
        );
        assert_eq!(
            left.local_persistence_sample_hits_infection,
            right.local_persistence_sample_hits_infection
        );
        assert_eq!(
            left.local_persistence_sample_hits_carriage,
            right.local_persistence_sample_hits_carriage
        );
        assert_eq!(left.native_full_evaluations, right.native_full_evaluations);
        assert_eq!(left.checksum, right.checksum);
    }

    /// Drain `wheel` day-by-day over `from..=to` (the production
    /// cascading order) and collect every delivered event for `target`
    /// with its exact delivery day.
    fn drain_pair_events(
        wheel: &mut MicrobiomeEventWheel,
        from: u64,
        to: u64,
        target: u32,
    ) -> Vec<(u64, MicrobiomeDueEvent)> {
        let mut collected = Vec::new();
        let mut due_events: Vec<MicrobiomeDueEvent> = Vec::new();
        for day in from..=to {
            wheel.take_due(day, &mut due_events);
            collected.extend(
                due_events
                    .iter()
                    .copied()
                    .filter(|event| microbiome_due_pair(*event) == target)
                    .map(|event| (day, event)),
            );
        }
        collected
    }

    fn plant_profile(shard: &mut GenotypeShard, mask: u64) {
        const REGION_COUNT: usize =
            crate::engine_v3::profile_reservoir::PROFILE_RESERVOIR_REGION_COUNT;
        let observations: Vec<ProfileObservation> = (0..REGION_COUNT)
            .flat_map(|region| {
                [false, true].map(|hospital| ProfileObservation {
                    region: region as u8,
                    bacteria: 0,
                    hospital,
                    mask,
                })
            })
            .collect();
        let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
            fresh_seed: 0xA9C9_5EED_00D1_5EA5,
            retention_key: 0xA9C9_5EED_00D1_5EA5,
        };
        // SAFETY: this test thread is the unique logical owner of worker
        // 0 for this fixture exchange phase; the single thread sequences
        // the whole phase, so no concurrent phase exists for the
        // fixture's lifetime.
        unsafe {
            shard
                .profile_exchange
                .synchronize_worker(0, observations, 1.0, 1.0, phase);
        }
    }

    fn build_fixture_pair() -> (
        GenotypeShard,
        GenotypeShard,
        Arc<V3ScientificProgram>,
        usize,
        u64,
    ) {
        let (mut shard, program) =
            route_test_shard_with_local_persistence(8, FORCED_PERSISTENCE_PARAMS);
        let (mut twin, twin_program) =
            route_test_shard_with_local_persistence(8, FORCED_PERSISTENCE_PARAMS);
        shard.acquisition_events = true;
        twin.acquisition_events = true;
        // Pin the deterministic deferred-commit acquisition path so the
        // pending scratch is exercised and observable; the fused
        // resistance initializer is pinned by the scoped guard in the
        // caller.
        shard.acquisition_direct_microbiome_commit_override_for_test = Some(false);
        twin.acquisition_direct_microbiome_commit_override_for_test = Some(false);
        enable_production_donor_index(&mut shard, 8, program.as_ref());
        enable_production_donor_index(&mut twin, 8, twin_program.as_ref());
        let chosen = shard
            .resistance_program
            .hgt_envelope_paths()
            .iter()
            .filter(|path| path.donor_bacteria as usize == 0)
            .map(|path| path.mechanism as usize)
            .find(|&mechanism| {
                program.host_eligible_mechanism_mask(0) & (1u64 << mechanism) != 0
                    && (0..program.drug_count()).any(|drug| {
                        program.canonical_microbiome_resistance(0, drug, 1u64 << mechanism) > 0.0
                    })
            })
            .expect("a host-eligible resistance-bearing envelope mechanism for bacterium zero");
        let twin_chosen = twin
            .resistance_program
            .hgt_envelope_paths()
            .iter()
            .filter(|path| path.donor_bacteria as usize == 0)
            .map(|path| path.mechanism as usize)
            .find(|&mechanism| {
                twin_program.host_eligible_mechanism_mask(0) & (1u64 << mechanism) != 0
                    && (0..twin_program.drug_count()).any(|drug| {
                        twin_program.canonical_microbiome_resistance(0, drug, 1u64 << mechanism)
                            > 0.0
                    })
            })
            .expect("the twin must select the same resistance-bearing mechanism");
        assert_eq!(chosen, twin_chosen);
        let chosen_mask = 1u64 << chosen;
        assert_ne!(
            chosen_mask, 0,
            "the forced fixture mask is explicitly nonzero"
        );
        plant_profile(&mut shard, chosen_mask);
        plant_profile(&mut twin, chosen_mask);
        shard.daily_summary.begin_day(true);
        shard.treatments.rebuild_activity_snapshot();
        twin.daily_summary.begin_day(true);
        twin.treatments.rebuild_activity_snapshot();
        // The calibration/genotype observer is captured at the real
        // pre-route boundary, before either the rejected or valid apply.
        shard.capture_pre_rule_calibration_snapshot();
        twin.capture_pre_rule_calibration_snapshot();
        (shard, twin, program, chosen, chosen_mask)
    }

    let _fused_route = FusedRouteOverrideGuard::fused();
    let (mut shard, mut twin, program, _chosen, chosen_mask) = build_fixture_pair();
    let delay = shard.post_infection_evaluations.evaluation_days();
    assert!(delay > 0, "the default evaluation delay is positive");

    // The true last representable start for the configured delay is
    // accepted on both shards. Select the final one-element inputs before
    // the rejection so the exact same vectors are retained and retried.
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    let accepted_start = 65_534u64;
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    let accepted_start = u64::from(u32::MAX) - u64::from(delay);
    let (person, context) = (0..shard.people)
        .filter_map(|person| {
            let context = shard.acquisition_population.context(person);
            (!shard.acquisition_population.is_infected(0, person)
                && !context.in_hospital
                && shard
                    .treatments
                    .activity_exposures_for_person(person)
                    .is_empty()
                && shard
                    .acquisition_program
                    .infection_human_reservoir_probability(0, context.in_hospital)
                    > 0.0)
                .then_some((person, context))
        })
        .next()
        .expect("an untreated absent eligible community pair must exist");
    assert!(!context.in_hospital);
    // The pinned fresh-route stream: its human-gate draw is exactly 0.0,
    // passing any positive reservoir probability.
    let stream = 0xcb8c_242b_6a0d_1cd7u64;
    let accepted_day_u32 = accepted_start.min(u32::MAX as u64) as u32;
    // The exact production same-day clearance gate: survive iff the draw
    // is at least the production probability for that day.
    let clearance_survives = |shard: &GenotypeShard, candidate: usize, day: u64| {
        let acquired = day.min(u32::MAX as u64) as u32;
        let baseline = shard
            .microbiome_clearance_program
            .probability(0, acquired, day);
        unit_f64(splitmix64(
            0xA17E_5EEDu64
                ^ day.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ (shard.global_start as u64 + candidate as u64)
                    .wrapping_mul(0xD1B5_4A32_D192_ED03)
                ^ 0u64.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ 0x3C6E_F372_FE94_F82B,
        )) >= baseline
    };
    // The expected resistance due for a candidate pair at the accepted
    // day, derived through the production scheduler with the exact
    // production seed and horizon (untreated, community, non-dynamic).
    let expected_resistance_due = |shard: &GenotypeShard, candidate: usize| {
        shard
            .resistance_program
            .schedule_microbiome_transition_on_or_after(
                0,
                chosen_mask,
                0,
                false,
                accepted_start,
                microbiome_resistance_event_seed(
                    0xA17E_5EED,
                    accepted_start,
                    shard.global_start + candidate,
                    0,
                ),
            )
    };
    // Compact-only: the boundary proof needs a representable wide due at
    // or above u16::MAX (the stored-sentinel case) with a bounded drain
    // distance. Wide profiles accept any scheduler result; a genuine
    // u32::MAX unscheduled result is proved separately below.
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    let resistance_due_usable = |due: u32| {
        due != MICROBIOME_EVENT_UNSCHEDULED
            && due >= u32::from(u16::MAX)
            && u64::from(due) - accepted_start <= 4_194_304
    };
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    let resistance_due_usable = |_due: u32| true;
    let (micro_person, micro_context) = (0..shard.people)
        .filter_map(|candidate| {
            if candidate == person
                || shard.microbiomes.contains(candidate, 0)
                || shard.acquisition_population.is_infected(0, candidate)
                || !shard
                    .treatments
                    .activity_exposures_for_person(candidate)
                    .is_empty()
                || !clearance_survives(&shard, candidate, accepted_start)
            {
                return None;
            }
            let context = shard.acquisition_population.context(candidate);
            // A community context keeps the fused resistance initializer
            // non-dynamic in every feature profile.
            if context.in_hospital {
                return None;
            }
            let inheritance = shard
                .acquisition_program
                .microbiome_profile_inheritance_probability(0, context.in_hospital, 1.0);
            (inheritance > 0.0 && resistance_due_usable(expected_resistance_due(&shard, candidate)))
                .then_some((candidate, context))
        })
        .next()
        .expect("a surviving community pair with a usable resistance due");
    let micro_inheritance = shard
        .acquisition_program
        .microbiome_profile_inheritance_probability(0, micro_context.in_hospital, 1.0);
    let clearance_due_for = |shard: &GenotypeShard, candidate_stream: u64| {
        shard
            .microbiome_clearance_program
            .schedule_new_acquisition_after_today(
                0,
                accepted_day_u32,
                accepted_start + 1,
                candidate_stream ^ 0xA0F2_EE88_DA4D_0E55,
            )
    };
    // The stream must pass the inheritance gate AND draw a representable
    // clearance due; compact additionally bounds the drain distance (any
    // representable compact boundary due is at or above u16::MAX).
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    let clearance_due_usable =
        |due: u32| due != MICROBIOME_EVENT_UNSCHEDULED && u64::from(due) - accepted_start <= 8_192;
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    let clearance_due_usable = |due: u32| due != MICROBIOME_EVENT_UNSCHEDULED;
    let micro_stream = (0u64..1_048_576)
        .find(|&candidate_stream| {
            unit_f64(splitmix64(candidate_stream ^ 0xA409_3822_299F_31D0)) < micro_inheritance
                && clearance_due_usable(clearance_due_for(&shard, candidate_stream))
        })
        .expect("an inheritance-passing stream with a representable clearance due");
    let expected_clearance_due = clearance_due_for(&shard, micro_stream);
    assert_ne!(
        expected_clearance_due, MICROBIOME_EVENT_UNSCHEDULED,
        "the selected stream must draw a representable clearance due"
    );
    let micro_resistance_due = expected_resistance_due(&shard, micro_person);
    let micro_event =
        AcquisitionEvent::new_for_test(micro_person as u32, 0, micro_context, micro_stream);
    let infection_event = AcquisitionEvent::new_for_test(person as u32, 0, context, stream);
    let expected_micro_profile =
        independently_derived_microbiome_profile_id(&shard, 0, chosen_mask);
    let twin_expected_micro_profile =
        independently_derived_microbiome_profile_id(&twin, 0, chosen_mask);
    assert_eq!(expected_micro_profile, twin_expected_micro_profile);
    shard.forced_microbiome_events_for_test = vec![micro_event];
    shard.forced_infection_events_for_test = vec![infection_event];
    twin.forced_microbiome_events_for_test = vec![micro_event];
    twin.forced_infection_events_for_test = vec![infection_event];
    let pre_total_pairs = shard.microbiomes.len();
    let pre_genotypes = microbiome_genotype_table_projection(&shard);
    let twin_pre_genotypes = microbiome_genotype_table_projection(&twin);
    assert_eq!(pre_genotypes, twin_pre_genotypes);
    assert_eq!(
        pre_genotypes.recomputed_resistant_record_count,
        pre_genotypes.resistant_record_counts.iter().sum::<u64>()
    );
    let original_scratch = acquisition_scratch_projection(&shard);
    let twin_original_scratch = acquisition_scratch_projection(&twin);
    assert_eq!(original_scratch, twin_original_scratch);
    assert_eq!(
        original_scratch.forced_microbiome_events.values,
        vec![micro_event]
    );
    assert_eq!(
        original_scratch.forced_infection_events.values,
        vec![infection_event]
    );
    assert!(original_scratch
        .pending_microbiome_acquisitions
        .values
        .is_empty());
    assert!(original_scratch
        .microbiome_acquisition_events
        .values
        .is_empty());
    assert!(original_scratch
        .infection_acquisition_events
        .values
        .is_empty());
    assert!(original_scratch
        .microbiome_acquisition_masks
        .values
        .is_empty());
    assert!(original_scratch.microbiome_new_pairs.values.is_empty());
    assert!(!original_scratch.microbiome_acquisition_summary_preaggregated);

    // The out-of-horizon direct shard call retains both exact one-element
    // inputs and every deterministic scratch vector. Compact
    // representation rejects at its acquisition-day guard first.
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    let (out_of_horizon_day, expected_message) = (
        65_535u64,
        "v3 acquisition-day representation guard: compact acquisition day 65535 \
         exceeds direct range"
            .to_string(),
    );
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    let (out_of_horizon_day, expected_message) = (
        u64::from(u32::MAX) - u64::from(delay) + 1,
        format!(
            "v3 post-infection due-day overflow: start {} plus evaluation delay {} \
             exceeds u32",
            u64::from(u32::MAX) - u64::from(delay) + 1,
            delay
        ),
    );
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        shard.apply_acquisition_events(out_of_horizon_day, 0xA17E_5EED)
    }));
    let error = match result {
        Err(error) => error,
        Ok(_) => panic!("the out-of-horizon day must be rejected"),
    };
    let message = error
        .downcast_ref::<String>()
        .cloned()
        .or_else(|| {
            error
                .downcast_ref::<&'static str>()
                .map(|text| text.to_string())
        })
        .unwrap_or_default();
    assert_eq!(message, expected_message);
    let rejected_scratch = acquisition_scratch_projection(&shard);
    assert_eq!(rejected_scratch, original_scratch);
    assert_eq!(rejected_scratch, acquisition_scratch_projection(&twin));
    assert_eq!(
        rejected_scratch.forced_microbiome_events.values,
        vec![micro_event],
        "the rejected call retains the exact microbiome input"
    );
    assert_eq!(
        rejected_scratch.forced_infection_events.values,
        vec![infection_event],
        "the rejected call retains the exact infection input"
    );
    assert_eq!(
        normalized_microbiome_state(&shard),
        normalized_microbiome_state(&twin)
    );
    assert_eq!(
        person_projection(&shard, person, 0),
        person_projection(&twin, person, 0)
    );
    assert_eq!(
        context_stock_projection(&shard),
        context_stock_projection(&twin)
    );
    assert_eq!(shard.daily_summary.counts(), twin.daily_summary.counts());
    assert_eq!(microbiome_genotype_table_projection(&shard), pre_genotypes);

    // The lower-level wide representation still accepts u32::MAX - 1;
    // the public runtime boundary is narrower, not the storage.
    #[cfg(not(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    )))]
    assert_eq!(
        acquisition_day_from_timestep(u64::from(u32::MAX) - 1),
        u32::MAX - 1
    );

    let report = shard.apply_acquisition_events(accepted_start, 0xA17E_5EED);
    let twin_report = twin.apply_acquisition_events(accepted_start, 0xA17E_5EED);
    assert_eq!(report.infection.events, 1);
    assert_eq!(report.infection_prevented, 0);
    assert_eq!(report.microbiome.events, 1);
    assert_eq!(report.same_day_microbiome_clearances, 0);
    // Every deterministic non-timing field of the apply report matches.
    assert_apply_reports_equivalent(&report, &twin_report);
    // The route's immediate maintained outputs agree before any
    // publication, wheel drain, or post-infection schedule consumption.
    assert_eq!(shard.daily_summary.counts(), twin.daily_summary.counts());
    assert_eq!(
        context_stock_projection(&shard),
        context_stock_projection(&twin)
    );

    // Complete accessible logical normalized occupied microbiome state:
    // pair identity, mask, and acquired day for every occupied pair.
    assert_eq!(
        normalized_microbiome_state(&shard),
        normalized_microbiome_state(&twin)
    );
    // The newly affected pair commits the exact nonzero mask and exact
    // accepted day on BOTH shards — no twin-equal-only vacuity.
    assert!(shard.microbiomes.contains(micro_person, 0));
    assert!(twin.microbiomes.contains(micro_person, 0));
    assert_eq!(shard.microbiomes.mask(micro_person, 0), chosen_mask);
    assert_eq!(twin.microbiomes.mask(micro_person, 0), chosen_mask);
    assert_eq!(
        shard.microbiomes.acquired_day(micro_person, 0),
        accepted_day_u32,
        "the surviving microbiome event stores the exact accepted start"
    );
    assert_eq!(
        twin.microbiomes.acquired_day(micro_person, 0),
        accepted_day_u32
    );
    assert!(shard.acquisition_population.has_microbiome(0, micro_person));
    assert!(twin.acquisition_population.has_microbiome(0, micro_person));
    let micro_profile = shard.microbiomes.profile(micro_person, 0);
    assert_eq!(micro_profile, twin.microbiomes.profile(micro_person, 0));
    assert_eq!(
        micro_profile, expected_micro_profile,
        "the committed profile ID equals the independently reconstructed canonical ID"
    );
    assert_eq!(
        twin.microbiomes.profile(micro_person, 0),
        twin_expected_micro_profile
    );
    // The canonical genotype table moves exactly by one record. Capture
    // every accessible metric without assuming that an already-interned
    // profile must increase the active or unique profile counts.
    assert_eq!(shard.microbiomes.len(), pre_total_pairs + 1);
    let post_genotypes = microbiome_genotype_table_projection(&shard);
    let twin_post_genotypes = microbiome_genotype_table_projection(&twin);
    assert_eq!(post_genotypes, twin_post_genotypes);
    assert_eq!(
        post_genotypes.summary.records,
        pre_genotypes.summary.records + 1,
        "one accepted microbiome acquisition adds exactly one genotype-table record"
    );
    assert_eq!(
        post_genotypes.recomputed_resistant_record_count,
        post_genotypes.resistant_record_counts.iter().sum::<u64>(),
        "the independently recomputed resistant count equals the maintained per-bacterium sum"
    );
    assert_eq!(
        post_genotypes.resistant_record_counts.len(),
        pre_genotypes.resistant_record_counts.len()
    );
    assert_eq!(
        post_genotypes.resistant_record_counts[0],
        pre_genotypes.resistant_record_counts[0] + 1,
        "the affected bacterium's resistant-record count increases by exactly one"
    );
    for (before, after) in pre_genotypes
        .resistant_record_counts
        .iter()
        .zip(post_genotypes.resistant_record_counts.iter())
        .skip(1)
    {
        assert_eq!(*after, *before, "no other bacterium's stock may move");
    }

    // Full infection route state projection: complete owner, affected
    // record, exact committed mask, person index/counters, profile,
    // tracker, and HGT-visible membership bound to the committed masks
    // on every indexed plane of the affected bacterium.
    let rejected_owner = shard.person_infections.find_bacteria(person, 0);
    let twin_owner = twin.person_infections.find_bacteria(person, 0);
    assert_eq!(rejected_owner, twin_owner);
    let record = rejected_owner
        .expect("one canonical owner on the rejected-then-retried shard")
        .record as usize;
    let twin_record = twin_owner.expect("one canonical owner on the twin").record as usize;
    assert_eq!(
        infection_record_projection(&shard, 0, record),
        infection_record_projection(&twin, 0, twin_record)
    );
    assert_eq!(
        person_projection(&shard, person, 0),
        person_projection(&twin, person, 0)
    );
    let infection_mask = shard.infections[0].any_mask[record];
    assert_eq!(
        infection_mask, chosen_mask,
        "the committed infection carries the exact planted archive mask"
    );
    assert_eq!(infection_mask, twin.infections[0].any_mask[twin_record]);
    let profile = shard.infections[0].profile[record];
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(0, profile),
        twin.infection_genotypes
            .active_and_retained_counts(0, profile)
    );
    assert!(shard.acquisition_population.is_infected(0, person));
    assert!(twin.acquisition_population.is_infected(0, person));
    let index = shard
        .hgt_donor_index
        .as_ref()
        .expect("the production donor index is enabled");
    let twin_index = twin
        .hgt_donor_index
        .as_ref()
        .expect("the production donor index is enabled");
    let infection_person_microbiome_mask = if shard.microbiomes.contains(person, 0) {
        assert!(twin.microbiomes.contains(person, 0));
        let mask = shard.microbiomes.mask(person, 0);
        assert_eq!(mask, twin.microbiomes.mask(person, 0));
        mask
    } else {
        assert!(!shard.microbiomes.contains(person, 0));
        assert!(!twin.microbiomes.contains(person, 0));
        0
    };
    let committed_microbiome_mask = shard.microbiomes.mask(micro_person, 0);
    assert_eq!(
        committed_microbiome_mask,
        twin.microbiomes.mask(micro_person, 0)
    );
    assert!(!shard.acquisition_population.is_infected(0, micro_person));
    assert!(!twin.acquisition_population.is_infected(0, micro_person));
    let mut true_infection_planes = 0usize;
    let mut true_microbiome_union_planes = 0usize;
    for path in shard.resistance_program.hgt_envelope_paths() {
        if path.donor_bacteria as usize != 0 {
            continue;
        }
        let mechanism = path.mechanism as usize;
        let plane = index
            .plane_of(0, mechanism)
            .expect("the indexed plane exists");
        let twin_plane = twin_index
            .plane_of(0, mechanism)
            .expect("the indexed plane exists");
        let bit = 1u64 << mechanism;
        let infection_expected = infection_mask & bit != 0;
        let infection_person_microbiome_expected = infection_person_microbiome_mask & bit != 0;
        let infection_person_union_expected =
            infection_expected || infection_person_microbiome_expected;
        let committed_microbiome_expected = committed_microbiome_mask & bit != 0;
        assert_eq!(
            index.infection_source_has(plane, person),
            infection_expected,
            "infection-source membership must equal the committed infection mask"
        );
        assert_eq!(
            twin_index.infection_source_has(twin_plane, person),
            infection_expected
        );
        assert_eq!(
            index.union_has(plane, person),
            infection_person_union_expected,
            "union membership must equal the infection/microbiome source OR"
        );
        assert_eq!(
            twin_index.union_has(twin_plane, person),
            infection_person_union_expected
        );
        // The separate microbiome pair is not infected: its source bit
        // is false and its union bit equals the committed mask.
        assert!(!index.infection_source_has(plane, micro_person));
        assert!(!twin_index.infection_source_has(twin_plane, micro_person));
        assert_eq!(
            index.union_has(plane, micro_person),
            committed_microbiome_expected
        );
        assert_eq!(
            twin_index.union_has(twin_plane, micro_person),
            committed_microbiome_expected
        );
        true_infection_planes += usize::from(infection_expected);
        true_microbiome_union_planes += usize::from(committed_microbiome_expected);
    }
    assert!(
        true_infection_planes >= 1,
        "at least one asserted-true infection-source plane is required"
    );
    assert!(
        true_microbiome_union_planes >= 1,
        "at least one asserted-true microbiome/union plane is required"
    );

    // The full scheduled (start, generation) value matches before any
    // evaluation consumes it: the first generation of a newly allocated
    // record at the exact accepted start.
    let schedule = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(person, 0)
        .expect("the accepted boundary infection must be scheduled");
    let twin_schedule = twin
        .post_infection_evaluations
        .scheduled_start_day_and_generation(person, 0)
        .expect("the twin's accepted infection must be scheduled");
    assert_eq!(schedule, twin_schedule);
    assert_eq!(
        schedule,
        (accepted_day_u32, 1),
        "the schedule records the exact accepted start and first generation"
    );

    // Scratch/event vectors after the valid apply: field-exact contents,
    // lengths, and capacities. The forced one-element inputs were
    // consumed by `mem::take`, while the deterministic event scratches
    // retain the exact events that were applied.
    let final_scratch = acquisition_scratch_projection(&shard);
    let twin_final_scratch = acquisition_scratch_projection(&twin);
    assert_eq!(final_scratch, twin_final_scratch);
    assert_eq!(
        final_scratch.forced_microbiome_events,
        VecProjection {
            len: 0,
            capacity: 0,
            values: Vec::new(),
        }
    );
    assert_eq!(
        final_scratch.forced_infection_events,
        VecProjection {
            len: 0,
            capacity: 0,
            values: Vec::new(),
        }
    );
    assert_eq!(
        final_scratch.microbiome_acquisition_events.values,
        vec![micro_event],
        "the microbiome event scratch retains the exact applied event"
    );
    assert_eq!(final_scratch.microbiome_acquisition_events.len, 1);
    let mut expected_infection_event = infection_event;
    expected_infection_event.freeze_preexisting_carrier(true);
    assert_eq!(
        final_scratch.infection_acquisition_events.values,
        vec![expected_infection_event],
        "the infection event scratch retains the exact applied event, including the frozen pre-rule carrier bit"
    );
    assert_eq!(final_scratch.infection_acquisition_events.len, 1);
    assert!(final_scratch
        .pending_microbiome_acquisitions
        .values
        .is_empty());
    assert_eq!(final_scratch.pending_microbiome_acquisitions.len, 0);
    assert!(
        final_scratch.pending_microbiome_acquisitions.capacity > 0,
        "the pinned deferred route must fill and then clear its pending scratch"
    );
    assert!(final_scratch.microbiome_acquisition_masks.values.is_empty());
    assert_eq!(final_scratch.microbiome_acquisition_masks.len, 0);
    assert!(final_scratch.microbiome_new_pairs.values.is_empty());
    assert_eq!(final_scratch.microbiome_new_pairs.len, 0);
    assert!(!final_scratch.microbiome_acquisition_summary_preaggregated);

    // Materialize this accepted day before any wheel or post-infection
    // schedule consumption, using the exact production publication,
    // reduction, and commit order.
    let shard_boundary = materialize_summary_boundary(&mut shard, accepted_start);
    let twin_boundary = materialize_summary_boundary(&mut twin, accepted_start);
    assert_materialized_summary_boundaries_equal(
        &shard,
        &shard_boundary,
        &twin,
        &twin_boundary,
        accepted_start,
    );

    // --- Clearance schedule: the exact production-derived due, the
    // representation-specific stored result, and live wheel delivery at
    // exactly that due on both twins.
    let micro_pair = microbiome_pair(micro_person, 0, program.bacteria_count());
    #[cfg(all(
        not(feature = "v3-compact-pair-state"),
        not(feature = "v3-versioned-pair-events")
    ))]
    {
        assert_eq!(
            shard
                .microbiomes
                .profile_if_clearance_due(micro_person, 0, expected_clearance_due),
            Some(micro_profile),
            "the stored clearance due matches the exact production-derived due"
        );
        assert_eq!(
            twin.microbiomes
                .profile_if_clearance_due(micro_person, 0, expected_clearance_due),
            Some(micro_profile)
        );
        let shard_events = drain_pair_events(
            &mut shard.microbiome_clearance_wheel,
            accepted_start,
            u64::from(expected_clearance_due),
            micro_pair,
        );
        let twin_events = drain_pair_events(
            &mut twin.microbiome_clearance_wheel,
            accepted_start,
            u64::from(expected_clearance_due),
            micro_pair,
        );
        assert_eq!(shard_events, twin_events);
        assert_eq!(
            shard_events,
            vec![(u64::from(expected_clearance_due), micro_pair)],
            "exactly one clearance event is delivered at the exact due"
        );
    }
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    {
        assert!(
            expected_clearance_due >= u32::from(u16::MAX),
            "the compact boundary clearance due must exceed the compact day range"
        );
        // The packed pair state round-trips the out-of-range wide due as
        // its sentinel; that stored sentinel is NOT the scheduler's
        // unscheduled result — the live wheel delivery below is the
        // positive scheduling evidence.
        assert_eq!(
            shard
                .microbiomes
                .profile_if_clearance_due(micro_person, 0, u32::MAX),
            Some(micro_profile),
            "the compact store round-trips the wide due as its sentinel"
        );
        assert_eq!(
            twin.microbiomes
                .profile_if_clearance_due(micro_person, 0, u32::MAX),
            Some(micro_profile)
        );
        assert_eq!(
            shard
                .microbiomes
                .profile_if_clearance_due(micro_person, 0, expected_clearance_due),
            None,
            "the compact sentinel must not alias the exact wide due"
        );
        assert_eq!(
            twin.microbiomes
                .profile_if_clearance_due(micro_person, 0, expected_clearance_due),
            None
        );
        let shard_events = drain_pair_events(
            &mut shard.microbiome_clearance_wheel,
            accepted_start,
            u64::from(expected_clearance_due),
            micro_pair,
        );
        let twin_events = drain_pair_events(
            &mut twin.microbiome_clearance_wheel,
            accepted_start,
            u64::from(expected_clearance_due),
            micro_pair,
        );
        assert_eq!(shard_events, twin_events);
        assert_eq!(
            shard_events,
            vec![(u64::from(expected_clearance_due), micro_pair)],
            "the wide wheel still delivers exactly one event at the exact wide due"
        );
    }
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        let shard_events = drain_pair_events(
            &mut shard.microbiome_clearance_wheel,
            accepted_start,
            u64::from(expected_clearance_due),
            micro_pair,
        );
        let twin_events = drain_pair_events(
            &mut twin.microbiome_clearance_wheel,
            accepted_start,
            u64::from(expected_clearance_due),
            micro_pair,
        );
        assert_eq!(shard_events, twin_events);
        assert_eq!(
            shard_events.len(),
            1,
            "exactly one clearance event is delivered at the due"
        );
        let (clearance_day, clearance_event) = shard_events[0];
        assert_eq!(clearance_day, u64::from(expected_clearance_due));
        assert_eq!(
            shard.microbiomes.profile_if_clearance_version(
                micro_person,
                0,
                microbiome_due_version(clearance_event),
            ),
            Some(micro_profile),
            "the delivered clearance version selects the committed profile"
        );
        assert_eq!(
            twin.microbiomes.profile_if_clearance_version(
                micro_person,
                0,
                microbiome_due_version(clearance_event),
            ),
            Some(micro_profile)
        );
    }

    // --- Resistance/reversion schedule: the fused production
    // initializer runs at commit with the apply seed/day; derive the
    // exact due from the same production inputs and prove the stored and
    // wheel results per representation.
    #[cfg(all(
        not(feature = "v3-compact-pair-state"),
        not(feature = "v3-versioned-pair-events")
    ))]
    {
        assert_eq!(
            shard.microbiomes.reversion_due(micro_person, 0),
            micro_resistance_due,
            "the stored resistance due equals the exact production draw"
        );
        assert_eq!(
            twin.microbiomes.reversion_due(micro_person, 0),
            micro_resistance_due
        );
        let last_day = if micro_resistance_due == MICROBIOME_EVENT_UNSCHEDULED {
            // A genuine unscheduled draw: drain the whole remaining day
            // domain and require complete wheel absence.
            u64::from(u32::MAX)
        } else {
            u64::from(micro_resistance_due)
        };
        let shard_events = drain_pair_events(
            &mut shard.microbiome_resistance_wheel,
            accepted_start,
            last_day,
            micro_pair,
        );
        let twin_events = drain_pair_events(
            &mut twin.microbiome_resistance_wheel,
            accepted_start,
            last_day,
            micro_pair,
        );
        assert_eq!(shard_events, twin_events);
        if micro_resistance_due == MICROBIOME_EVENT_UNSCHEDULED {
            assert!(
                shard_events.is_empty(),
                "a genuine unscheduled draw installs no wheel event"
            );
        } else {
            assert_eq!(
                shard_events,
                vec![(u64::from(micro_resistance_due), micro_pair)],
                "exactly one resistance event is delivered at the exact due"
            );
        }
    }
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    {
        assert_ne!(
            micro_resistance_due, MICROBIOME_EVENT_UNSCHEDULED,
            "the selected pair must draw a representable boundary due"
        );
        assert!(
            micro_resistance_due >= u32::from(u16::MAX),
            "the compact boundary resistance due must exceed the compact day range"
        );
        // The compact store round-trips the out-of-range wide due as its
        // sentinel; the wide wheel still delivers at the exact wide due.
        assert_eq!(
            shard.microbiomes.reversion_due(micro_person, 0),
            u32::MAX,
            "the compact store round-trips the wide resistance due as its sentinel"
        );
        assert_eq!(twin.microbiomes.reversion_due(micro_person, 0), u32::MAX);
        let shard_events = drain_pair_events(
            &mut shard.microbiome_resistance_wheel,
            accepted_start,
            u64::from(micro_resistance_due),
            micro_pair,
        );
        let twin_events = drain_pair_events(
            &mut twin.microbiome_resistance_wheel,
            accepted_start,
            u64::from(micro_resistance_due),
            micro_pair,
        );
        assert_eq!(shard_events, twin_events);
        assert_eq!(
            shard_events,
            vec![(u64::from(micro_resistance_due), micro_pair)],
            "the wide wheel still delivers exactly one event at the exact wide due"
        );
    }
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        if micro_resistance_due == MICROBIOME_EVENT_UNSCHEDULED {
            assert_eq!(
                shard
                    .microbiome_resistance_wheel
                    .pair_entry_count(micro_pair),
                0,
                "a genuine unscheduled draw installs no versioned wheel event"
            );
            assert_eq!(
                twin.microbiome_resistance_wheel
                    .pair_entry_count(micro_pair),
                0
            );
        } else {
            let shard_events = drain_pair_events(
                &mut shard.microbiome_resistance_wheel,
                accepted_start,
                u64::from(micro_resistance_due),
                micro_pair,
            );
            let twin_events = drain_pair_events(
                &mut twin.microbiome_resistance_wheel,
                accepted_start,
                u64::from(micro_resistance_due),
                micro_pair,
            );
            assert_eq!(shard_events, twin_events);
            assert_eq!(
                shard_events.len(),
                1,
                "exactly one resistance event is delivered at the due"
            );
            let (resistance_day, resistance_event) = shard_events[0];
            assert_eq!(resistance_day, u64::from(micro_resistance_due));
            assert!(
                shard.microbiomes.resistance_version_matches(
                    micro_person,
                    0,
                    microbiome_due_version(resistance_event),
                ),
                "the delivered resistance version is the live schedule version"
            );
            assert!(twin.microbiomes.resistance_version_matches(
                micro_person,
                0,
                microbiome_due_version(resistance_event),
            ));
        }
    }

    // --- Compact-only auxiliary leg at a safely earlier day. This is a
    // completely fresh twin pair: it neither reuses the terminal-boundary
    // shards nor shares their summaries, wheels, scratch, or route state.
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    {
        let (mut aux_shard, mut aux_twin, aux_program, _aux_chosen, aux_chosen_mask) =
            build_fixture_pair();
        let aux_start = 100u64;
        let aux_day_u32 = 100u32;
        let aux_resistance_due_for = |candidate: usize| {
            aux_shard
                .resistance_program
                .schedule_microbiome_transition_on_or_after(
                    0,
                    aux_chosen_mask,
                    0,
                    false,
                    aux_start,
                    microbiome_resistance_event_seed(
                        0xA17E_5EED,
                        aux_start,
                        aux_shard.global_start + candidate,
                        0,
                    ),
                )
        };
        let (aux_person, aux_context) = (0..aux_shard.people)
            .filter_map(|candidate| {
                if aux_shard.microbiomes.contains(candidate, 0)
                    || aux_shard.acquisition_population.is_infected(0, candidate)
                    || !aux_shard
                        .treatments
                        .activity_exposures_for_person(candidate)
                        .is_empty()
                    || !clearance_survives(&aux_shard, candidate, aux_start)
                {
                    return None;
                }
                let context = aux_shard.acquisition_population.context(candidate);
                if context.in_hospital {
                    return None;
                }
                let inheritance = aux_shard
                    .acquisition_program
                    .microbiome_profile_inheritance_probability(0, context.in_hospital, 1.0);
                let due = aux_resistance_due_for(candidate);
                (inheritance > 0.0
                    && due != MICROBIOME_EVENT_UNSCHEDULED
                    && due < u32::from(u16::MAX)
                    && u64::from(due) > aux_start)
                    .then_some((candidate, context))
            })
            .next()
            .expect("an auxiliary pair with a compact-representable resistance due");
        let aux_inheritance = aux_shard
            .acquisition_program
            .microbiome_profile_inheritance_probability(0, aux_context.in_hospital, 1.0);
        let aux_clearance_due_for = |candidate_stream: u64| {
            aux_shard
                .microbiome_clearance_program
                .schedule_new_acquisition_after_today(
                    0,
                    aux_day_u32,
                    aux_start + 1,
                    candidate_stream ^ 0xA0F2_EE88_DA4D_0E55,
                )
        };
        let aux_stream = (0u64..1_048_576)
            .find(|&candidate_stream| {
                unit_f64(splitmix64(candidate_stream ^ 0xA409_3822_299F_31D0)) < aux_inheritance
                    && {
                        let due = aux_clearance_due_for(candidate_stream);
                        due != MICROBIOME_EVENT_UNSCHEDULED && due < u32::from(u16::MAX)
                    }
            })
            .expect("an inheritance-passing stream with a compact-representable due");
        let aux_clearance_due = aux_clearance_due_for(aux_stream);
        let aux_resistance_due = aux_resistance_due_for(aux_person);
        let aux_event =
            AcquisitionEvent::new_for_test(aux_person as u32, 0, aux_context, aux_stream);
        let aux_expected_profile =
            independently_derived_microbiome_profile_id(&aux_shard, 0, aux_chosen_mask);
        let aux_twin_expected_profile =
            independently_derived_microbiome_profile_id(&aux_twin, 0, aux_chosen_mask);
        assert_eq!(aux_expected_profile, aux_twin_expected_profile);
        aux_shard.forced_microbiome_events_for_test = vec![aux_event];
        aux_shard.forced_infection_events_for_test = Vec::new();
        aux_twin.forced_microbiome_events_for_test = vec![aux_event];
        aux_twin.forced_infection_events_for_test = Vec::new();
        let aux_original_scratch = acquisition_scratch_projection(&aux_shard);
        assert_eq!(
            aux_original_scratch,
            acquisition_scratch_projection(&aux_twin)
        );
        assert_eq!(
            aux_original_scratch.forced_microbiome_events.values,
            vec![aux_event]
        );
        assert!(aux_original_scratch
            .forced_infection_events
            .values
            .is_empty());
        let aux_report = aux_shard.apply_acquisition_events(aux_start, 0xA17E_5EED);
        let twin_aux_report = aux_twin.apply_acquisition_events(aux_start, 0xA17E_5EED);
        assert_eq!(aux_report.microbiome.events, 1);
        assert_eq!(aux_report.infection.events, 0);
        assert_eq!(aux_report.same_day_microbiome_clearances, 0);
        assert_apply_reports_equivalent(&aux_report, &twin_aux_report);
        assert_eq!(
            aux_shard.daily_summary.counts(),
            aux_twin.daily_summary.counts()
        );
        assert_eq!(
            context_stock_projection(&aux_shard),
            context_stock_projection(&aux_twin)
        );
        assert_eq!(aux_shard.microbiomes.mask(aux_person, 0), aux_chosen_mask);
        assert_eq!(aux_twin.microbiomes.mask(aux_person, 0), aux_chosen_mask);
        assert_eq!(
            aux_shard.microbiomes.acquired_day(aux_person, 0),
            aux_day_u32
        );
        assert_eq!(
            aux_twin.microbiomes.acquired_day(aux_person, 0),
            aux_day_u32
        );
        assert!(aux_shard
            .acquisition_population
            .has_microbiome(0, aux_person));
        assert!(aux_twin
            .acquisition_population
            .has_microbiome(0, aux_person));
        assert!(!aux_shard.acquisition_population.is_infected(0, aux_person));
        assert!(!aux_twin.acquisition_population.is_infected(0, aux_person));
        let aux_profile = aux_shard.microbiomes.profile(aux_person, 0);
        assert_eq!(aux_profile, aux_twin.microbiomes.profile(aux_person, 0));
        assert_eq!(aux_profile, aux_expected_profile);
        assert_eq!(
            aux_twin.microbiomes.profile(aux_person, 0),
            aux_twin_expected_profile
        );

        let aux_final_scratch = acquisition_scratch_projection(&aux_shard);
        assert_eq!(aux_final_scratch, acquisition_scratch_projection(&aux_twin));
        assert_eq!(
            aux_final_scratch.forced_microbiome_events,
            VecProjection {
                len: 0,
                capacity: 0,
                values: Vec::new(),
            }
        );
        assert_eq!(
            aux_final_scratch.forced_infection_events,
            VecProjection {
                len: 0,
                capacity: 0,
                values: Vec::new(),
            }
        );
        assert_eq!(
            aux_final_scratch.microbiome_acquisition_events.values,
            vec![aux_event]
        );
        assert_eq!(aux_final_scratch.microbiome_acquisition_events.len, 1);
        assert!(aux_final_scratch
            .infection_acquisition_events
            .values
            .is_empty());
        assert_eq!(aux_final_scratch.infection_acquisition_events.len, 0);
        assert!(aux_final_scratch
            .pending_microbiome_acquisitions
            .values
            .is_empty());
        assert_eq!(aux_final_scratch.pending_microbiome_acquisitions.len, 0);
        assert!(
            aux_final_scratch.pending_microbiome_acquisitions.capacity > 0,
            "the fresh auxiliary must exercise the deferred pending scratch"
        );
        assert!(aux_final_scratch
            .microbiome_acquisition_masks
            .values
            .is_empty());
        assert_eq!(aux_final_scratch.microbiome_acquisition_masks.len, 0);
        assert!(aux_final_scratch.microbiome_new_pairs.values.is_empty());
        assert_eq!(aux_final_scratch.microbiome_new_pairs.len, 0);
        assert!(!aux_final_scratch.microbiome_acquisition_summary_preaggregated);

        let aux_shard_boundary = materialize_summary_boundary(&mut aux_shard, aux_start);
        let aux_twin_boundary = materialize_summary_boundary(&mut aux_twin, aux_start);
        assert_materialized_summary_boundaries_equal(
            &aux_shard,
            &aux_shard_boundary,
            &aux_twin,
            &aux_twin_boundary,
            aux_start,
        );

        assert_eq!(
            aux_shard
                .microbiomes
                .profile_if_clearance_due(aux_person, 0, aux_clearance_due),
            Some(aux_profile),
            "the compact store POSITIVELY round-trips a representable clearance due"
        );
        assert_eq!(
            aux_twin
                .microbiomes
                .profile_if_clearance_due(aux_person, 0, aux_clearance_due),
            Some(aux_profile)
        );
        assert_eq!(
            aux_shard.microbiomes.reversion_due(aux_person, 0),
            aux_resistance_due,
            "the compact store POSITIVELY stores a representable resistance due"
        );
        assert_eq!(
            aux_twin.microbiomes.reversion_due(aux_person, 0),
            aux_resistance_due
        );
        let aux_pair = microbiome_pair(aux_person, 0, aux_program.bacteria_count());
        let shard_clearance = drain_pair_events(
            &mut aux_shard.microbiome_clearance_wheel,
            aux_start,
            u64::from(aux_clearance_due),
            aux_pair,
        );
        let twin_clearance = drain_pair_events(
            &mut aux_twin.microbiome_clearance_wheel,
            aux_start,
            u64::from(aux_clearance_due),
            aux_pair,
        );
        assert_eq!(shard_clearance, twin_clearance);
        assert_eq!(
            shard_clearance,
            vec![(u64::from(aux_clearance_due), aux_pair)],
            "exactly one auxiliary clearance event is delivered at the exact due"
        );
        let shard_resistance = drain_pair_events(
            &mut aux_shard.microbiome_resistance_wheel,
            aux_start,
            u64::from(aux_resistance_due),
            aux_pair,
        );
        let twin_resistance = drain_pair_events(
            &mut aux_twin.microbiome_resistance_wheel,
            aux_start,
            u64::from(aux_resistance_due),
            aux_pair,
        );
        assert_eq!(shard_resistance, twin_resistance);
        assert_eq!(
            shard_resistance,
            vec![(u64::from(aux_resistance_due), aux_pair)],
            "exactly one auxiliary resistance event is delivered at the exact due"
        );
    }

    // The exact due day evaluates identically on both shards, and the
    // resulting schedule state matches.
    let due_day = accepted_start + u64::from(delay);
    let evaluation = shard
        .post_infection_evaluations
        .evaluate_due(due_day, |_person, start| {
            Some(start as u64 == accepted_start)
        });
    let twin_evaluation = twin
        .post_infection_evaluations
        .evaluate_due(due_day, |_person, start| {
            Some(start as u64 == accepted_start)
        });
    assert_eq!(evaluation, (1, 1));
    assert_eq!(evaluation, twin_evaluation);
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, 0),
        twin.post_infection_evaluations
            .scheduled_start_day_and_generation(person, 0)
    );
}

#[test]
fn testing_reconstructed_day_zero_start_is_eligible_through_the_real_caller() {
    let (mut shard, program) = route_test_shard(1);
    let bacteria = 0usize;
    let availability_day = 5_478u64;
    let push_symptomatic_case = |shard: &mut GenotypeShard, duration: u16| {
        reset_route_test_state(
            shard,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        let mask = route_test_infection_resistant_mask(shard, &program, bacteria);
        let record = push_route_test_infection(shard, &program, 0, bacteria, mask, 0);
        shard.infections[bacteria].clinical_flags[record] = INFECTION_CLINICAL_SYMPTOMATIC;
        shard.infections[bacteria].clearance_duration_days[record] = duration;
        shard.acquisition_population.set_infected(bacteria, 0, true);
        shard.immune_clearance = false;
    };
    // The production caller reconstructs start = day - duration: pinned
    // duration reconstructs exactly day zero at the availability day.
    push_symptomatic_case(&mut shard, 5_478);
    let report = shard.progress_infections(availability_day, 0xA17E_5EED);
    assert_eq!(
        report.bacterial_test_evaluations, 1,
        "a reconstructed day-zero start must reach the identification gate"
    );
    // Missing reconstruction (-1) stays rejected through the same caller.
    push_symptomatic_case(&mut shard, 5_479);
    let report = shard.progress_infections(availability_day, 0xA17E_5EED);
    assert_eq!(
        report.bacterial_test_evaluations, 0,
        "a reconstructed missing (-1) start must stay rejected"
    );
    // Availability still dominates a valid day-zero reconstruction.
    push_symptomatic_case(&mut shard, 5_477);
    let report = shard.progress_infections(5_477, 0xA17E_5EED);
    assert_eq!(
        report.bacterial_test_evaluations, 0,
        "the availability gate must still dominate a day-zero start"
    );
}
