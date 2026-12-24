use super::*;

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn versioned_pair_events_do_not_inherit_the_compact_day_horizon() {
    let mut runtime = GenotypeEpochRuntime::new(GenotypeEpochRuntimeConfig {
        people: 1_024,
        worker_count: 2,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 512,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 2,
        immune_clearance: true,
        steady_state_clearance_replacement: true,
        acquisition_events: true,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 8,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    });
    let report = runtime.run(GenotypeEpochRunConfig {
        passes: 3,
        epoch_start: 100_000,
        seed: 0xB17B_2026_0718,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 8,
    });

    assert_eq!(report.people, 1_024);
    assert!(report.carriage_records > 0);
    assert_eq!(report.daily_summaries.len(), 3);
    assert_ne!(report.checksum, 0);
}

#[test]
fn birth_vaccination_is_global_partition_and_order_independent() {
    const PEOPLE: usize = 4_096;
    const GLOBAL_START: usize = 90_000;
    const ACTIVE_DAY: u64 = 35_040;
    const SEED: u64 = 0xB17B_5ACC_1A7E_2026;

    let science = V3ScientificProgram::from_default_store();
    let acquisition = AcquisitionProgram::from_default_store();
    let envelopes = AcquisitionEnvelopeTable::new(&acquisition, 0.5, 64);
    let contexts = vec![AcquisitionPersonContext::new(0, 0, false); PEOPLE];
    let mut monolithic = AcquisitionPopulation::new(
        GLOBAL_START,
        contexts,
        vec![0.0; PEOPLE],
        science.bacteria_count(),
        &envelopes,
    );
    let due = (0..PEOPLE as u32).collect::<Vec<_>>();
    let expected_report =
        apply_birth_cohort_vaccination(&mut monolithic, &science, &due, ACTIVE_DAY, SEED);

    let ranges = [(0usize, 997usize), (997, 2_500), (2_500, PEOPLE)];
    let mut shards = Vec::new();
    let mut actual_report = BirthVaccinationReport::default();
    for &(start, end) in &ranges {
        let len = end - start;
        let mut shard = AcquisitionPopulation::new(
            GLOBAL_START + start,
            vec![AcquisitionPersonContext::new(0, 0, false); len],
            vec![0.0; len],
            science.bacteria_count(),
            &envelopes,
        );
        let reversed_due = (0..len as u32).rev().collect::<Vec<_>>();
        let report =
            apply_birth_cohort_vaccination(&mut shard, &science, &reversed_due, ACTIVE_DAY, SEED);
        actual_report.events = actual_report.events.wrapping_add(report.events);
        actual_report.witness_sum = actual_report.witness_sum.wrapping_add(report.witness_sum);
        actual_report.witness_xor ^= report.witness_xor;
        shards.push(shard);
    }
    assert_eq!(actual_report, expected_report);

    let mut split_counts = vec![0u64; science.bacteria_count()];
    for (bacteria, total) in split_counts.iter_mut().enumerate() {
        *total = shards
            .iter()
            .map(|shard| shard.vaccinated_counts().nth(bacteria).unwrap())
            .sum();
    }
    assert_eq!(
        split_counts,
        monolithic.vaccinated_counts().collect::<Vec<_>>()
    );

    let mut supported = vec![false; science.bacteria_count()];
    for &bacteria in science.birth_vaccination_bacteria() {
        supported[bacteria as usize] = true;
    }
    for bacteria in 0..science.bacteria_count() {
        assert_eq!(split_counts[bacteria] != 0, supported[bacteria]);
        for global_offset in 0..PEOPLE {
            let expected = monolithic.is_vaccinated(bacteria, global_offset);
            let (shard_index, local_person) = ranges
                .iter()
                .enumerate()
                .find_map(|(shard, &(start, end))| {
                    (start..end)
                        .contains(&global_offset)
                        .then_some((shard, global_offset - start))
                })
                .unwrap();
            assert_eq!(
                shards[shard_index].is_vaccinated(bacteria, local_person),
                expected,
                "bacteria={bacteria} global_person={}",
                GLOBAL_START + global_offset
            );
        }
    }

    let protected_bacteria = science.birth_vaccination_bacteria()[0] as usize;
    let protected_person = (0..PEOPLE)
        .find(|&person| monolithic.is_vaccinated(protected_bacteria, person))
        .expect("post-rollout cohort should include vaccinated people");
    let context = monolithic.context(protected_person);
    let disruption = monolithic.disruption(protected_person);
    let vaccinated_microbiome = acquisition.microbiome_probability(
        protected_bacteria,
        context,
        monolithic.is_vaccinated(protected_bacteria, protected_person),
        disruption,
        ACTIVE_DAY,
    );
    let unvaccinated_microbiome = acquisition.microbiome_probability(
        protected_bacteria,
        context,
        false,
        disruption,
        ACTIVE_DAY,
    );
    let vaccinated_infection = acquisition.infection_probability(
        protected_bacteria,
        context,
        monolithic.is_vaccinated(protected_bacteria, protected_person),
        false,
        disruption,
        ACTIVE_DAY,
    );
    let unvaccinated_infection = acquisition.infection_probability(
        protected_bacteria,
        context,
        false,
        false,
        disruption,
        ACTIVE_DAY,
    );
    assert!(vaccinated_microbiome < unvaccinated_microbiome);
    assert!(vaccinated_infection < unvaccinated_infection);
}

#[test]
fn current_demography_initialization_census_reads_actual_shards_and_is_partition_independent() {
    const PEOPLE: usize = 10_000;
    const SEED: u64 = 0xB17B_2026_0711;
    let config = |worker_count| GenotypeEpochRuntimeConfig {
        people: PEOPLE,
        worker_count,
        initialization: GenotypeEpochInitialization::CurrentDemography { seed: SEED },
        carriage_stride: 5,
        infection_stride: 1_024,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 1,
        immune_clearance: true,
        steady_state_clearance_replacement: false,
        acquisition_events: false,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 0,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    };

    let (mut one_worker_runtime, one_worker) =
        GenotypeEpochRuntime::new_with_initialization_census(config(1));
    let run_config = GenotypeEpochRunConfig {
        passes: 2,
        epoch_start: 0,
        seed: SEED,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    let observed_report = one_worker_runtime.run(run_config);
    drop(one_worker_runtime);
    let mut ordinary_runtime = GenotypeEpochRuntime::new(config(1));
    let ordinary_report = ordinary_runtime.run(run_config);
    drop(ordinary_runtime);
    assert_eq!(observed_report.checksum, ordinary_report.checksum);
    assert_eq!(
        observed_report.completed_passes,
        ordinary_report.completed_passes
    );
    assert_eq!(observed_report.alive_people, ordinary_report.alive_people);
    assert_eq!(observed_report.unborn_people, ordinary_report.unborn_people);
    assert_eq!(
        observed_report.carriage_records,
        ordinary_report.carriage_records
    );
    assert_eq!(
        observed_report.infection_records,
        ordinary_report.infection_records
    );
    assert_eq!(
        observed_report.treatment_records,
        ordinary_report.treatment_records
    );
    let (four_worker_runtime, four_worker) =
        GenotypeEpochRuntime::new_with_initialization_census(config(4));
    drop(four_worker_runtime);

    assert_eq!(one_worker, four_worker);
    assert_eq!(one_worker.population, PEOPLE as u64);
    assert_eq!(one_worker.seed, SEED);
    assert!(one_worker.alive > 0);
    assert!(one_worker.unborn > 0);
    assert_eq!(one_worker.infection_nonzero_slots, 0);
    assert_eq!(one_worker.carriage_nonzero_slots, 0);
    assert_eq!(one_worker.treatment_nonzero_slots, 0);
    assert_eq!(one_worker.infection_resistance_nonzero_slots, 0);
    assert_eq!(one_worker.carriage_resistance_nonzero_slots, 0);
    assert!(one_worker.infection_logical_slots_covered > PEOPLE as u64);
    assert!(one_worker.treatment_logical_slots_covered > PEOPLE as u64);
    one_worker.assert_complete();
}

#[test]
fn matched_baseline_initialized_state_and_full_observation_are_partition_independent() {
    const DEFAULT_PEOPLE: usize =
        crate::engine_v3::comparison_identity::INITIALIZED_STATE_CHUNK_PEOPLE * 2 + 33;
    const DEFAULT_SEED: u64 = 0xB17B_2026_0711;
    const EPOCH_START: u64 = 25_550;

    let k3_054_output = std::env::var_os("AMR_K3_054_V3_FULL_CSV");
    let k3_054_population = std::env::var("AMR_K3_054_V3_POPULATION").ok();
    let k3_054_seed = std::env::var("AMR_K3_054_V3_SEED").ok();
    let k3_054_workers = std::env::var("AMR_K3_054_V3_WORKERS").ok();
    assert_eq!(
        k3_054_population.is_some(),
        k3_054_output.is_some(),
        "AMR_K3_054_V3_POPULATION and AMR_K3_054_V3_FULL_CSV must be supplied together"
    );
    assert_eq!(
        k3_054_seed.is_some(),
        k3_054_output.is_some(),
        "AMR_K3_054_V3_SEED and AMR_K3_054_V3_FULL_CSV must be supplied together"
    );
    assert_eq!(
        k3_054_workers.is_some(),
        k3_054_output.is_some(),
        "AMR_K3_054_V3_WORKERS and AMR_K3_054_V3_FULL_CSV must be supplied together"
    );
    let people = k3_054_population
        .map(|value| {
            let people = value.parse::<usize>().unwrap_or_else(|error| {
                panic!("invalid AMR_K3_054_V3_POPULATION={value:?}: {error}")
            });
            assert!(
                (1..=1_000_000).contains(&people),
                "AMR_K3_054_V3_POPULATION must be in 1..=1000000"
            );
            people
        })
        .unwrap_or(DEFAULT_PEOPLE);
    let seed = k3_054_seed
        .map(|value| {
            value
                .parse::<u64>()
                .unwrap_or_else(|error| panic!("invalid AMR_K3_054_V3_SEED={value:?}: {error}"))
        })
        .unwrap_or(DEFAULT_SEED);
    let campaign_workers = k3_054_workers
        .map(|value| {
            let workers = value
                .parse::<usize>()
                .unwrap_or_else(|error| panic!("invalid AMR_K3_054_V3_WORKERS={value:?}: {error}"));
            assert!(
                (1..=64).contains(&workers),
                "AMR_K3_054_V3_WORKERS must be in 1..=64"
            );
            workers
        })
        .unwrap_or(4);
    let campaign_worker_weights = k3_054_output.is_none().then(|| vec![1, 7, 2, 11]);
    let epoch_start = if k3_054_output.is_some() {
        assert!(
            std::env::var_os("AMR_K3_053_V3_OBSERVATION_DAY").is_none(),
            "The full replay starts at day zero"
        );
        0
    } else {
        std::env::var("AMR_K3_053_V3_OBSERVATION_DAY")
            .map(|value| {
                value.parse::<u64>().unwrap_or_else(|error| {
                    panic!("invalid AMR_K3_053_V3_OBSERVATION_DAY={value:?}: {error}")
                })
            })
            .unwrap_or(EPOCH_START)
    };

    let inputs = crate::config::matched_baseline_inputs();
    let (one_worker_runtime, one_census, one_identity) =
        GenotypeEpochRuntime::new_with_matched_baseline_initialization_observation(
            matched_baseline_comparison_config(1, None, seed, people),
            inputs,
        );
    drop(one_worker_runtime);
    let (mut partitioned_runtime, partitioned_census, partitioned_identity) =
        GenotypeEpochRuntime::new_with_matched_baseline_initialization_observation(
            matched_baseline_comparison_config(
                campaign_workers,
                campaign_worker_weights.clone(),
                seed,
                people,
            ),
            inputs,
        );

    assert_eq!(one_census, partitioned_census);
    assert_eq!(one_identity, partitioned_identity);
    assert_eq!(one_identity.population(), people as u64);
    assert_eq!(one_identity.initialization_seed(), seed);
    assert_eq!(
        one_identity.chunk_count(),
        u64::try_from(
            people.div_ceil(crate::engine_v3::comparison_identity::INITIALIZED_STATE_CHUNK_PEOPLE,),
        )
        .unwrap()
    );
    assert!(one_identity.current_state_output_cells() > 0);
    assert_eq!(one_identity.process_contract_bits(), 0x7d);
    // Pin the input identity separately from the compiled root. Binding
    // community mechanism reversion and then resistance dilution to
    // governed-v1 ed0243b4 changed both. The 602-value alignment in the
    // unaccepted D9 candidate also updated both without establishing
    // acceptance. EQ-01 P2 adopted the original team's 775ab76 settings
    // as a whole. Two later changes affected only the compiled root.
    // EQ-01 P3 added the G2/G1 drug-effect rules and N3 added the three
    // BL-03R selection thresholds to the resistance-dynamics leaf.
    assert_eq!(
        one_identity.source_identity_sha256_hex(),
        "3fdd0d4b1418236f8cea7c079b4ce7f250c9f72c8db2664e15f0c6ab136c2385"
    );
    assert_eq!(
        one_identity.compiled_program_root_sha256_hex(),
        "157fb44bff39ba9290fb988655bf4a6c544cce53d85ea4d96aba06002aa7a1bd"
    );

    let report = partitioned_runtime.run(GenotypeEpochRunConfig {
        passes: 1,
        epoch_start,
        seed,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    });
    assert_eq!(report.completed_passes, 1);
    for rows in [
        report.daily_summaries.len(),
        report.activity_summaries.len(),
        report.testing_summaries.len(),
        report.infection_context_summaries.len(),
        report.current_state_summaries.len(),
        report.resistance_summaries.len(),
        report.genotype_detail_summaries.len(),
    ] {
        assert_eq!(rows, 1);
    }
    let final_current_state = report.current_state_summaries.row(0).unwrap();
    let current_state_scan = sum_schema6_output_scans(&report.workers);
    assert_eq!(
        report
            .daily_summaries
            .row(0)
            .unwrap()
            .scalar(DailyScalar::TotalCurrentlyInfected),
        current_state_scan.clinically_infected_people,
        "final B08 row must equal the independent final-slab scan"
    );
    assert_eq!(
        final_current_state.infected_people_by_syndrome(),
        current_state_scan.infected_people_by_syndrome,
        "final S81 row must equal the independent final-slab scan"
    );
    assert_eq!(
        final_current_state.infections_by_bacteria_syndrome(),
        current_state_scan.infections_by_bacteria_syndrome,
        "final S83 row must equal the independent final-slab scan"
    );
    let artifact = crate::engine_v3::full_output::V3FullOutputArtifact::new(
        crate::engine_v3::full_output::V3FullOutputIdentity::baseline(1).unwrap(),
        (&report).into(),
    )
    .unwrap();
    let coverage = artifact
        .validate_coverage(
            crate::engine_v3::full_output::V3FullOutputCoverageExpectation::new(
                1,
                epoch_start,
                1,
                people as u64,
            )
            .unwrap(),
        )
        .unwrap();
    assert_eq!(coverage.rows, 1);
    assert_eq!(coverage.native_base_columns, 33_203);
    let mut csv = Vec::new();
    let output_attestation = artifact.write_fixture_csv(&mut csv).unwrap();
    assert_eq!(output_attestation.rows, 1);
    assert_eq!(output_attestation.columns, 64_796);
    assert_eq!(output_attestation.bytes as usize, csv.len());
    let header = csv
        .split(|&byte| byte == b'\n')
        .next()
        .expect("Full output contains a header");
    assert_eq!(header.split(|&byte| byte == b',').count(), 64_796);

    let mut ordinary_runtime = GenotypeEpochRuntime::new_with_matched_baseline_inputs(
        matched_baseline_comparison_config(campaign_workers, campaign_worker_weights, seed, people),
        inputs,
    );
    let ordinary_report = ordinary_runtime.run(GenotypeEpochRunConfig {
        passes: 1,
        epoch_start,
        seed,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    });
    assert_eq!(report.checksum, ordinary_report.checksum);
    let ordinary_artifact = crate::engine_v3::full_output::V3FullOutputArtifact::new(
        crate::engine_v3::full_output::V3FullOutputIdentity::baseline(1).unwrap(),
        (&ordinary_report).into(),
    )
    .unwrap();
    let mut ordinary_csv = Vec::new();
    ordinary_artifact
        .write_fixture_csv(&mut ordinary_csv)
        .unwrap();
    assert_eq!(
        csv, ordinary_csv,
        "identity observation mutated runtime state"
    );

    if let Some(output) = std::env::var_os("AMR_K3_053_V3_PROJECTION_PATH") {
        one_identity
            .write_new_initialized_person_projection_for_test(std::path::Path::new(&output));
    }
    let k3_053_output = std::env::var_os("AMR_K3_053_V3_FULL_CSV");
    assert!(
        k3_053_output.is_none() || k3_054_output.is_none(),
        "Select either the daily or full run output file"
    );
    if let Some(output) = k3_053_output.or(k3_054_output) {
        use std::io::Write as _;

        let output = std::path::Path::new(&output);
        let mut file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(output)
            .unwrap_or_else(|error| panic!("cannot create {}: {error}", output.display()));
        file.write_all(&csv)
            .unwrap_or_else(|error| panic!("cannot write {}: {error}", output.display()));
        file.sync_all()
            .unwrap_or_else(|error| panic!("cannot sync {}: {error}", output.display()));
    }

    let (different_seed_runtime, _, different_seed_identity) =
        GenotypeEpochRuntime::new_with_matched_baseline_initialization_observation(
            matched_baseline_comparison_config(1, None, seed ^ 0xD1B5_4A32_D192_ED03, people),
            inputs,
        );
    drop(different_seed_runtime);
    assert_eq!(
        one_identity.source_identity_sha256(),
        different_seed_identity.source_identity_sha256()
    );
    assert_eq!(
        one_identity.compiled_program_root_sha256(),
        different_seed_identity.compiled_program_root_sha256()
    );
    assert_eq!(
        one_identity.full_output_observation_sha256(),
        different_seed_identity.full_output_observation_sha256()
    );
    assert_ne!(
        one_identity.initialized_state_root_sha256(),
        different_seed_identity.initialized_state_root_sha256()
    );
    assert_ne!(
        one_identity.binding_root_sha256(),
        different_seed_identity.binding_root_sha256()
    );

    if let Some(output) = std::env::var_os("AMR_K3_052_EXPORT_DIR") {
        one_identity.write_new_artifact_directory_for_test(std::path::Path::new(&output));
    }
    if std::env::var_os("AMR_K3_052_EMIT_IDENTITY").is_some() {
        eprintln!(
            "AMR_K3_052_IDENTITY\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            one_identity.source_identity_sha256_hex(),
            one_identity.compiled_program_root_sha256_hex(),
            one_identity.initialized_state_root_sha256_hex(),
            one_identity.full_output_observation_sha256_hex(),
            one_identity.binding_root_sha256_hex(),
            one_identity.chunk_count(),
            one_identity.current_state_output_cells(),
        );
    }
}

#[test]
fn matched_baseline_bounded_multi_day_full_output_is_complete() {
    const DEFAULT_PEOPLE: usize =
        crate::engine_v3::comparison_identity::INITIALIZED_STATE_CHUNK_PEOPLE * 2 + 33;
    const DEFAULT_SEED: u64 = 0xB17B_2026_0805;
    const DEFAULT_DAYS: usize = 3;

    let output = std::env::var_os("AMR_K3_055_V3_FULL_CSV");
    let population = std::env::var("AMR_K3_055_V3_POPULATION").ok();
    let seed = std::env::var("AMR_K3_055_V3_SEED").ok();
    let workers = std::env::var("AMR_K3_055_V3_WORKERS").ok();
    let days = std::env::var("AMR_K3_055_V3_DAYS").ok();
    for (name, supplied) in [
        ("AMR_K3_055_V3_POPULATION", population.is_some()),
        ("AMR_K3_055_V3_SEED", seed.is_some()),
        ("AMR_K3_055_V3_WORKERS", workers.is_some()),
        ("AMR_K3_055_V3_DAYS", days.is_some()),
    ] {
        assert_eq!(
            supplied,
            output.is_some(),
            "{name} and AMR_K3_055_V3_FULL_CSV must be supplied together"
        );
    }
    assert!(
        std::env::var_os("AMR_K3_053_V3_FULL_CSV").is_none()
            && std::env::var_os("AMR_K3_054_V3_FULL_CSV").is_none(),
        "The verified export requires its own destination"
    );

    let people = population
        .map(|value| {
            let people = value.parse::<usize>().unwrap_or_else(|error| {
                panic!("invalid AMR_K3_055_V3_POPULATION={value:?}: {error}")
            });
            assert!(
                (1..=1_000_000).contains(&people),
                "AMR_K3_055_V3_POPULATION must be in 1..=1000000"
            );
            people
        })
        .unwrap_or(DEFAULT_PEOPLE);
    let seed = seed
        .map(|value| {
            value
                .parse::<u64>()
                .unwrap_or_else(|error| panic!("invalid AMR_K3_055_V3_SEED={value:?}: {error}"))
        })
        .unwrap_or(DEFAULT_SEED);
    let workers = workers
        .map(|value| {
            let workers = value
                .parse::<usize>()
                .unwrap_or_else(|error| panic!("invalid AMR_K3_055_V3_WORKERS={value:?}: {error}"));
            assert!(
                (1..=64).contains(&workers),
                "AMR_K3_055_V3_WORKERS must be in 1..=64"
            );
            workers
        })
        .unwrap_or(4);
    let days = days
        .map(|value| {
            let days = value
                .parse::<usize>()
                .unwrap_or_else(|error| panic!("invalid AMR_K3_055_V3_DAYS={value:?}: {error}"));
            assert!(
                (2..=31).contains(&days),
                "AMR_K3_055_V3_DAYS must be in 2..=31"
            );
            days
        })
        .unwrap_or(DEFAULT_DAYS);

    let inputs = crate::config::matched_baseline_inputs();
    let (mut runtime, _, identity) =
        GenotypeEpochRuntime::new_with_matched_baseline_initialization_observation(
            matched_baseline_comparison_config(workers, None, seed, people),
            inputs,
        );
    assert_eq!(identity.population(), people as u64);
    assert_eq!(identity.initialization_seed(), seed);
    assert_eq!(identity.process_contract_bits(), 0x7d);
    // The bounded run replaced the retired G514 input identity when it
    // adopted governed-v1 community reversion and resistance dilution
    // from ed0243b4. The D9 alignment of 602 values remained unaccepted.
    // Both hashes below reflect EQ-01 P2 adoption of the original team's
    // 775ab76 model settings as a whole. Only the compiled root changed
    // when EQ-01 P3 added the G2/G1 drug-effect rules and N3 added the
    // BL-03R selection thresholds to resistance dynamics.
    assert_eq!(
        identity.source_identity_sha256_hex(),
        "3fdd0d4b1418236f8cea7c079b4ce7f250c9f72c8db2664e15f0c6ab136c2385"
    );
    assert_eq!(
        identity.compiled_program_root_sha256_hex(),
        "157fb44bff39ba9290fb988655bf4a6c544cce53d85ea4d96aba06002aa7a1bd"
    );
    let report = runtime.run(GenotypeEpochRunConfig {
        passes: days,
        epoch_start: 0,
        seed,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    });
    assert_eq!(report.completed_passes, days);
    for rows in [
        report.daily_summaries.len(),
        report.activity_summaries.len(),
        report.testing_summaries.len(),
        report.infection_context_summaries.len(),
        report.current_state_summaries.len(),
        report.resistance_summaries.len(),
        report.genotype_detail_summaries.len(),
    ] {
        assert_eq!(rows, days);
    }

    for day in 0..days {
        let row = report.daily_summaries.row(day).unwrap();
        let context = report.infection_context_summaries.row(day).unwrap();
        let infections = row.by_bacteria(DailyBacteriaCount::Infections);
        // S02 counts only levels strictly above EPS. Crossings do not emit
        // acquisition, resolution or death flows, so a recurrence based on
        // those flows cannot reconstruct the next day's stock. Compare
        // partitions observed on the same day instead.
        for bacterium in 0..infections.len() {
            let carrier = context.count(DailyInfectionContextField::CarrierInfections, bacterium);
            let noncarrier =
                context.count(DailyInfectionContextField::NonCarrierInfections, bacterium);
            let hospital = context.count(
                DailyInfectionContextField::CurrentlyHospitalizedInfections,
                bacterium,
            );
            let community = context.count(
                DailyInfectionContextField::CurrentlyCommunityInfections,
                bacterium,
            );
            assert_eq!(
                carrier + noncarrier,
                infections[bacterium],
                "carrier infection partition drifted at day {day}, bacterium {bacterium}"
            );
            assert_eq!(
                hospital + community,
                infections[bacterium],
                "care infection partition drifted at day {day}, bacterium {bacterium}"
            );
        }
    }

    let final_index = days - 1;
    let final_current_state = report.current_state_summaries.row(final_index).unwrap();
    let current_state_scan = sum_schema6_output_scans(&report.workers);
    assert_eq!(
        report
            .daily_summaries
            .row(final_index)
            .unwrap()
            .scalar(DailyScalar::TotalCurrentlyInfected),
        current_state_scan.clinically_infected_people,
        "final B08 row must equal the independent final-slab scan"
    );
    assert_eq!(
        final_current_state.infected_people_by_syndrome(),
        current_state_scan.infected_people_by_syndrome,
        "final S81 row must equal the independent final-slab scan"
    );
    assert_eq!(
        final_current_state.infections_by_bacteria_syndrome(),
        current_state_scan.infections_by_bacteria_syndrome,
        "final S83 row must equal the independent final-slab scan"
    );

    let artifact = crate::engine_v3::full_output::V3FullOutputArtifact::new(
        crate::engine_v3::full_output::V3FullOutputIdentity::baseline(1).unwrap(),
        (&report).into(),
    )
    .unwrap();
    let coverage = artifact
        .validate_coverage(
            crate::engine_v3::full_output::V3FullOutputCoverageExpectation::new(
                days,
                0,
                1,
                people as u64,
            )
            .unwrap(),
        )
        .unwrap();
    assert_eq!(coverage.rows, days);
    assert_eq!(coverage.native_base_columns, 33_203);
    assert_eq!(coverage.native_base_cells, days * 33_203);
    assert_eq!(coverage.first_time_step, 0);
    assert_eq!(coverage.last_time_step, u64::try_from(days - 1).unwrap());

    if let Some(output) = output {
        use std::io::Write as _;

        let output = std::path::Path::new(&output);
        let mut file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(output)
            .unwrap_or_else(|error| panic!("cannot create {}: {error}", output.display()));
        let attestation = artifact
            .write_fixture_csv(&mut file)
            .unwrap_or_else(|error| panic!("cannot write {}: {error}", output.display()));
        file.flush()
            .unwrap_or_else(|error| panic!("cannot flush {}: {error}", output.display()));
        file.sync_all()
            .unwrap_or_else(|error| panic!("cannot sync {}: {error}", output.display()));
        assert_eq!(attestation.rows, days);
        assert_eq!(attestation.columns, 64_796);
        assert_eq!(attestation.first_time_step, 0);
        assert_eq!(attestation.last_time_step, u64::try_from(days - 1).unwrap());
    } else {
        let mut csv = Vec::new();
        let attestation = artifact.write_fixture_csv(&mut csv).unwrap();
        assert_eq!(attestation.rows, days);
        assert_eq!(attestation.columns, 64_796);
        assert_eq!(attestation.bytes as usize, csv.len());
        assert_eq!(
            csv.split(|&byte| byte == b'\n')
                .next()
                .expect("Full output contains a header")
                .split(|&byte| byte == b',')
                .count(),
            64_796
        );
    }
}

#[test]
fn modern_era_current_demography_activates_treatment_testing_and_output_paths() {
    // The days 0..20 fixture covers 1930, before general bacterial
    // testing, AST and the practical antibiotic formulary. A fresh
    // bounded run in a modern model year exercises the production order
    // and retained output sources without simulating intervening decades.
    // Cover rare stages that stay at zero with separate forced fixtures.
    const DEFAULT_PEOPLE: usize = 65_569;
    const DEFAULT_DAYS: usize = 31;
    const FIRST_DAY: u64 = 25_550;
    const DEFAULT_SEED: u64 = 0xA156_2026_0805_0001;

    let output = std::env::var_os("AMR_K3_058_V3_FULL_CSV");
    let external_campaign = output.is_some();
    let population = std::env::var("AMR_K3_058_V3_POPULATION").ok();
    let seed = std::env::var("AMR_K3_058_V3_SEED").ok();
    let workers = std::env::var("AMR_K3_058_V3_WORKERS").ok();
    let days = std::env::var("AMR_K3_058_V3_DAYS").ok();
    for (name, supplied) in [
        ("AMR_K3_058_V3_POPULATION", population.is_some()),
        ("AMR_K3_058_V3_SEED", seed.is_some()),
        ("AMR_K3_058_V3_WORKERS", workers.is_some()),
        ("AMR_K3_058_V3_DAYS", days.is_some()),
    ] {
        assert_eq!(
            supplied,
            output.is_some(),
            "{name} and AMR_K3_058_V3_FULL_CSV must be supplied together"
        );
    }
    let people = population
        .map(|value| {
            let people = value.parse::<usize>().unwrap_or_else(|error| {
                panic!("invalid AMR_K3_058_V3_POPULATION={value:?}: {error}")
            });
            assert!((1..=1_000_000).contains(&people));
            people
        })
        .unwrap_or(DEFAULT_PEOPLE);
    let seed = seed
        .map(|value| {
            value
                .parse::<u64>()
                .unwrap_or_else(|error| panic!("invalid AMR_K3_058_V3_SEED={value:?}: {error}"))
        })
        .unwrap_or(DEFAULT_SEED);
    let workers = workers
        .map(|value| {
            let workers = value
                .parse::<usize>()
                .unwrap_or_else(|error| panic!("invalid AMR_K3_058_V3_WORKERS={value:?}: {error}"));
            assert!((1..=64).contains(&workers));
            workers
        })
        .unwrap_or(4);
    let days = days
        .map(|value| {
            let days = value
                .parse::<usize>()
                .unwrap_or_else(|error| panic!("invalid AMR_K3_058_V3_DAYS={value:?}: {error}"));
            assert!((2..=31).contains(&days));
            days
        })
        .unwrap_or(DEFAULT_DAYS);

    let inputs = crate::config::matched_baseline_inputs();
    let (mut runtime, _, identity) =
        GenotypeEpochRuntime::new_with_matched_baseline_initialization_observation(
            matched_baseline_comparison_config(workers, None, seed, people),
            inputs,
        );
    assert_eq!(identity.population(), people as u64);
    let report = runtime.run(GenotypeEpochRunConfig {
        passes: days,
        epoch_start: FIRST_DAY,
        seed,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    });
    assert_eq!(report.completed_passes, days);

    let mut daily_starts = 0u64;
    let mut daily_starts_infected = 0u64;
    let mut diagnostic_eligible = 0u64;
    let mut diagnostic_identified = 0u64;
    let mut diagnostic_resistance_ready = 0u64;
    let mut diagnostic_targeted = 0u64;
    let mut diagnostic_effective_targeted = 0u64;
    let mut identified_stock_days = 0u64;
    let mut resistance_ready_stock_days = 0u64;
    for day in 0..days {
        let daily = report.daily_summaries.row(day).unwrap();
        daily_starts += daily.scalar(DailyScalar::NewDrugInitiationsCount);
        daily_starts_infected += daily.scalar(DailyScalar::NewDrugInitiationsCountInfected);
        diagnostic_eligible +=
            daily.clinical_episode(DailyClinicalEpisodeCount::DiagnosticEligible);
        diagnostic_identified +=
            daily.clinical_episode(DailyClinicalEpisodeCount::DiagnosticBacterialIdentification);
        diagnostic_resistance_ready +=
            daily.clinical_episode(DailyClinicalEpisodeCount::DiagnosticResistanceTesting);
        diagnostic_targeted +=
            daily.clinical_episode(DailyClinicalEpisodeCount::DiagnosticTargetedTreatment);
        diagnostic_effective_targeted +=
            daily.clinical_episode(DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatment);

        let testing = report.testing_summaries.row(day).unwrap();
        identified_stock_days += testing
            .by_bacteria(DailyTestingField::IdentifiedInfections)
            .iter()
            .sum::<u64>();
        resistance_ready_stock_days += testing
            .by_bacteria(DailyTestingField::ResistanceTestedInfections)
            .iter()
            .sum::<u64>();
    }
    let final_daily = report.daily_summaries.row(days - 1).unwrap();
    let final_current = report.current_state_summaries.row(days - 1).unwrap();
    let empiric = final_daily.scalar(DailyScalar::CurrentlyTakingDrugCountEmpiric);
    let targeted = final_daily.scalar(DailyScalar::CurrentlyTakingDrugCountTargeted);
    let prophylaxis = final_daily.scalar(DailyScalar::CurrentlyTakingDrugCountProphylaxis);
    let other = final_daily.scalar(DailyScalar::CurrentlyTakingDrugCountOther);
    let current = final_daily.scalar(DailyScalar::CurrentlyTakingDrugCount);

    eprintln!(
        "AMR_K3_056_EXPOSED\tprimary_start_events={}\tb18_start_people={}\tb18_start_people_infected={}\tstops={}\tfailure_assessments={}\tfailures={}\tswitches={}\trestarts={}\tbacterial_identifications={}\tast_initiations={}\tast_results={}\tdiagnostic_eligible={}\tdiagnostic_identified={}\tdiagnostic_ast={}\tdiagnostic_targeted={}\tdiagnostic_effective_targeted={}\tidentified_stock_days={}\tast_stock_days={}\tcurrent={}",
        report.treatment_starts,
        daily_starts,
        daily_starts_infected,
        report.treatment_stops,
        report.treatment_failure_assessments,
        report.treatment_failures,
        report.treatment_failure_switches,
        report.treatment_restarts,
        report.bacterial_identifications,
        report.resistance_tests_initiated,
        report.resistance_results,
        diagnostic_eligible,
        diagnostic_identified,
        diagnostic_resistance_ready,
        diagnostic_targeted,
        diagnostic_effective_targeted,
        identified_stock_days,
        resistance_ready_stock_days,
        current,
    );

    // B18 is the number of distinct people with any start on each day;
    // the runtime counters are successful events split across primary
    // initiation, failure-switch and restart routes. Same-day events for
    // one person therefore collapse only in B18.
    let successful_start_events = report
        .treatment_starts
        .saturating_add(report.treatment_failure_switches)
        .saturating_add(report.treatment_restarts);
    assert!(daily_starts <= successful_start_events);
    assert!(daily_starts_infected <= daily_starts);
    assert_eq!(empiric + targeted + prophylaxis + other, current);
    assert!(diagnostic_identified <= diagnostic_eligible);
    assert!(diagnostic_resistance_ready <= diagnostic_identified);
    // Current-v1 can start targeted therapy after bacterial
    // identification, before an AST result is ready.
    assert!(diagnostic_targeted <= diagnostic_identified);
    assert!(diagnostic_effective_targeted <= diagnostic_targeted);

    // The default invocation remains a bounded top-level activation probe.
    // Its 31-day horizon retains a positive production-route assessment
    // after Q-B moved the opening boundary later. Externally parameterized
    // runs are statistical campaign members, so only their exact
    // invariants are asserted above.
    if !external_campaign {
        assert!(daily_starts > 0, "B18 treatment starts must activate");
        assert!(
            daily_starts_infected > 0,
            "infected B18 starts must activate"
        );
        assert!(report.treatment_stops > 0, "cessation must activate");
        assert!(
            report.treatment_failure_assessments > 0,
            "the top-level route must reach a completed-update assessment boundary"
        );
        assert!(current > 0, "B11 current treatment stock must activate");
        assert!(
            final_current.on_drug_by_drug().iter().sum::<u64>() > 0,
            "S58 current-drug stock must activate"
        );
        assert!(
            final_current.infected_on_drug_by_pair().iter().sum::<u64>() > 0,
            "S60 infected/current-drug stock must activate"
        );
        assert!(
            final_current.on_drug_by_region_drug().iter().sum::<u64>() > 0,
            "S68 regional current-drug stock must activate"
        );
        assert!(
            final_current.infected_and_on_drug_people() > 0,
            "B13 treated-and-infected stock must activate"
        );
        assert!(
            report.bacterial_identifications > 0,
            "D17 identification must activate"
        );
        assert!(
            report.resistance_tests_initiated > 0,
            "D17 AST initiation must activate"
        );
        assert!(
            report.resistance_results > 0,
            "delayed D17 AST results must activate"
        );
        assert!(
            identified_stock_days > 0,
            "identified S26 stock must activate"
        );
        assert!(
            resistance_ready_stock_days > 0,
            "result-ready S51 stock must activate"
        );
        assert!(
            diagnostic_eligible > 0,
            "B20 eligible episodes must activate"
        );
        assert!(
            diagnostic_identified > 0,
            "B20 identification stage must activate"
        );
        assert!(
            diagnostic_resistance_ready > 0,
            "B20 resistance-result stage must activate"
        );
    }

    let artifact = crate::engine_v3::full_output::V3FullOutputArtifact::new(
        crate::engine_v3::full_output::V3FullOutputIdentity::baseline(1).unwrap(),
        (&report).into(),
    )
    .unwrap();
    let coverage = artifact
        .validate_coverage(
            crate::engine_v3::full_output::V3FullOutputCoverageExpectation::new(
                days,
                FIRST_DAY,
                1,
                people as u64,
            )
            .unwrap(),
        )
        .unwrap();
    assert_eq!(coverage.rows, days);
    assert_eq!(coverage.native_base_columns, 33_203);
    if let Some(output) = output {
        use std::io::Write as _;

        let output = std::path::Path::new(&output);
        let mut file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(output)
            .unwrap_or_else(|error| panic!("cannot create {}: {error}", output.display()));
        let attestation = artifact
            .write_fixture_csv(&mut file)
            .unwrap_or_else(|error| panic!("cannot write {}: {error}", output.display()));
        file.flush()
            .unwrap_or_else(|error| panic!("cannot flush {}: {error}", output.display()));
        file.sync_all()
            .unwrap_or_else(|error| panic!("cannot sync {}: {error}", output.display()));
        assert_eq!(attestation.rows, days);
        assert_eq!(attestation.columns, 64_796);
        assert_eq!(attestation.first_time_step, FIRST_DAY);
        assert_eq!(
            attestation.last_time_step,
            FIRST_DAY + u64::try_from(days - 1).unwrap()
        );
    }
}

#[test]
#[should_panic(expected = "initialization census infection masks/projections diverged")]
fn current_demography_initialization_census_rejects_infection_mask_only_state() {
    const SEED: u64 = 0xCE05_1A11_2026_0719;
    let mut config = route_test_config(4);
    config.initialization = GenotypeEpochInitialization::CurrentDemography { seed: SEED };
    let program = Arc::new(V3ScientificProgram::from_default_store());
    let (mut shard, program) =
        route_test_shard_with_program_and_config(program, config, true, true);
    let (bacteria, mask) = (0..program.bacteria_count())
        .find_map(|bacteria| {
            let mask = program.host_eligible_mechanism_mask(bacteria);
            (mask != 0).then_some((bacteria, mask & mask.wrapping_neg()))
        })
        .expect("default program must expose an eligible resistance mechanism");
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    shard.infections[bacteria].any_mask[record] = mask;
    let _ = shard.initialization_census(SEED);
}

#[test]
#[should_panic(expected = "initialization census microbiome masks/cached projections diverged")]
fn current_demography_initialization_census_rejects_microbiome_mask_only_state() {
    const SEED: u64 = 0xCE05_1A11_2026_0719;
    let mut config = route_test_config(4);
    config.initialization = GenotypeEpochInitialization::CurrentDemography { seed: SEED };
    let program = Arc::new(V3ScientificProgram::from_default_store());
    let (mut shard, program) =
        route_test_shard_with_program_and_config(program, config, true, true);
    let (bacteria, mask) = (0..program.bacteria_count())
        .find_map(|bacteria| {
            let mask = program.host_eligible_mechanism_mask(bacteria);
            (mask != 0).then_some((bacteria, mask & mask.wrapping_neg()))
        })
        .expect("default program must expose an eligible resistance mechanism");
    insert_route_test_microbiome(&mut shard, &program, 0, bacteria, 0);
    shard.microbiomes.set_mask(0, bacteria, mask);
    let _ = shard.initialization_census(SEED);
}

#[test]
fn current_demography_activates_births_without_dense_population_work() {
    let people = 20_000;
    let mut runtime = GenotypeEpochRuntime::new(GenotypeEpochRuntimeConfig {
        people,
        worker_count: 4,
        initialization: GenotypeEpochInitialization::CurrentDemography {
            seed: 0xB17B_2026_0711,
        },
        carriage_stride: 5,
        infection_stride: 1_024,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 1,
        immune_clearance: true,
        steady_state_clearance_replacement: false,
        acquisition_events: false,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 0,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    });
    let report = runtime.run(GenotypeEpochRunConfig {
        passes: 4_100,
        epoch_start: 0,
        seed: 0xA17E_5EED_D15E_A5E5,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 0,
    });

    assert!(report.births > 0);
    assert_eq!(report.birth_vaccinations, 0);
    assert_eq!(report.birth_vaccination_witness_sum, 0);
    assert_eq!(report.birth_vaccination_witness_xor, 0);
    assert!(report
        .vaccinated_people_by_bacteria
        .iter()
        .all(|&count| count == 0));
    assert!(report.alive_people > report.births as usize);
    assert!(report.unborn_people > 0);
    assert_eq!(report.carriage_records, 0);
    assert_eq!(report.infection_records, 0);
    assert_eq!(report.profile_feedback_evaluations, 0);
    assert!(report.daily_summaries.is_empty());
    assert!(report.activity_summaries.is_empty());
    assert!(report.testing_summaries.is_empty());
    assert!(report.infection_context_summaries.is_empty());
    assert!(report.resistance_summaries.is_empty());
    assert_eq!(
        report.alive_people + report.unborn_people + report.deaths_total as usize,
        people
    );
}

#[test]
fn current_demography_post_rollout_vaccination_is_worker_and_split_run_independent() {
    const PEOPLE: usize = 20_000;
    const EPOCH_START: u64 = 32_850;
    const PASSES: usize = 4_100;
    const INITIALIZATION_SEED: u64 = 0xB17B_2026_0711;
    const RUN_SEED: u64 = 0xA17E_5EED_D15E_A5E5;

    fn runtime(worker_count: usize) -> GenotypeEpochRuntime {
        GenotypeEpochRuntime::new(GenotypeEpochRuntimeConfig {
            people: PEOPLE,
            worker_count,
            initialization: GenotypeEpochInitialization::CurrentDemography {
                seed: INITIALIZATION_SEED,
            },
            carriage_stride: 5,
            infection_stride: 1_024,
            mechanism_event_stride: 64,
            treatment_infection_stride: 4,
            active_drugs_per_treatment: 1,
            immune_clearance: true,
            steady_state_clearance_replacement: false,
            acquisition_events: false,
            microbiome_clearance: true,
            clinical_progression: true,
            testing: true,
            hospitalization: true,
            acquisition_disruption_tier_width: 0.5,
            acquisition_disruption_tier_count: 64,
            profile_reclaim_stride: 0,
            native_summary_reduce: false,
            pin_workers: false,
            worker_cpu_ids: None,
            worker_population_weights: None,
        })
    }

    fn run(
        runtime: &mut GenotypeEpochRuntime,
        passes: usize,
        epoch_start: u64,
    ) -> GenotypeEpochRunReport {
        runtime.run(GenotypeEpochRunConfig {
            passes,
            epoch_start,
            seed: RUN_SEED,
            calibration_collect_stride: 0,
            clearance_prefetch_distance: 0,
        })
    }

    let one_worker = run(&mut runtime(1), PASSES, EPOCH_START);
    let four_worker = run(&mut runtime(4), PASSES, EPOCH_START);

    assert!(one_worker.births > 0);
    assert!(one_worker.birth_vaccinations > 0);
    assert_eq!(one_worker.births, four_worker.births);
    assert_eq!(
        one_worker.birth_vaccinations,
        four_worker.birth_vaccinations
    );
    assert_eq!(
        one_worker.birth_vaccination_witness_sum,
        four_worker.birth_vaccination_witness_sum
    );
    assert_eq!(
        one_worker.birth_vaccination_witness_xor,
        four_worker.birth_vaccination_witness_xor
    );
    assert_eq!(
        one_worker.vaccinated_people_by_bacteria,
        four_worker.vaccinated_people_by_bacteria
    );
    assert_eq!(
        one_worker.vaccinated_people_by_bacteria.iter().sum::<u64>(),
        one_worker.birth_vaccinations
    );

    let program = V3ScientificProgram::from_default_store();
    let mut supported = vec![false; program.bacteria_count()];
    for &bacteria in program.birth_vaccination_bacteria() {
        supported[bacteria as usize] = true;
    }
    for (bacteria, &count) in one_worker.vaccinated_people_by_bacteria.iter().enumerate() {
        assert_eq!(count != 0, supported[bacteria]);
    }

    let demography = DemographyProgram::from_current_parameters();
    let split_at = (0..PEOPLE)
        .map(|person| {
            demography
                .sample(person, INITIALIZATION_SEED)
                .age_days_at_anchor
        })
        .find_map(|age| {
            (age < 0 && age.unsigned_abs() < PASSES as u32).then_some(age.unsigned_abs() as usize)
        })
        .expect("test cohort should contain a birth before the terminal day");
    assert!(split_at > 0 && split_at < PASSES);
    let split_runtime = &mut runtime(1);
    let first = run(split_runtime, split_at, EPOCH_START);
    let second = run(
        split_runtime,
        PASSES - split_at,
        EPOCH_START + split_at as u64,
    );
    assert_eq!(first.births + second.births, one_worker.births);
    assert_eq!(
        first.birth_vaccinations + second.birth_vaccinations,
        one_worker.birth_vaccinations
    );
    assert_eq!(
        first
            .birth_vaccination_witness_sum
            .wrapping_add(second.birth_vaccination_witness_sum),
        one_worker.birth_vaccination_witness_sum
    );
    assert_eq!(
        first.birth_vaccination_witness_xor ^ second.birth_vaccination_witness_xor,
        one_worker.birth_vaccination_witness_xor
    );
    assert_eq!(
        second.vaccinated_people_by_bacteria,
        one_worker.vaccinated_people_by_bacteria
    );
}

#[test]
fn current_demography_ramp_vaccination_uses_exact_first_active_day() {
    const PEOPLE: usize = 20_000;
    const EPOCH_START: u64 = 6_570;
    const PASSES: usize = 4_100;
    const INITIALIZATION_SEED: u64 = 0xB17B_2026_0711;
    const RUN_SEED: u64 = 0xA17E_5EED_D15E_A5E5;

    let mut runtime = GenotypeEpochRuntime::new(GenotypeEpochRuntimeConfig {
        people: PEOPLE,
        worker_count: 4,
        initialization: GenotypeEpochInitialization::CurrentDemography {
            seed: INITIALIZATION_SEED,
        },
        carriage_stride: 5,
        infection_stride: 1_024,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 1,
        immune_clearance: true,
        steady_state_clearance_replacement: false,
        acquisition_events: false,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 0,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    });
    let report = runtime.run(GenotypeEpochRunConfig {
        passes: PASSES,
        epoch_start: EPOCH_START,
        seed: RUN_SEED,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 0,
    });

    let demography = DemographyProgram::from_current_parameters();
    let science = V3ScientificProgram::from_default_store();
    let rng = CounterRngKey::new(RUN_SEED);
    let terminal_day = EPOCH_START + PASSES as u64;
    let mut expected = BirthVaccinationReport::default();
    let mut expected_counts = vec![0u64; science.bacteria_count()];
    let mut expected_births = 0u64;
    for global_person in 0..PEOPLE {
        let age = demography
            .sample(global_person, INITIALIZATION_SEED)
            .age_days_at_anchor;
        if age < 0 && EPOCH_START + u64::from(age.unsigned_abs().saturating_sub(1)) < terminal_day {
            expected_births += 1;
        }
        let active_day = if age == 0 {
            EPOCH_START
        } else if age < 0 {
            EPOCH_START + u64::from(age.unsigned_abs())
        } else {
            continue;
        };
        if active_day >= terminal_day {
            continue;
        }
        for &bacteria_u8 in science.birth_vaccination_bacteria() {
            let bacteria = bacteria_u8 as usize;
            let threshold = science.birth_vaccination_threshold_q32(bacteria, active_day);
            if threshold == 0 {
                continue;
            }
            let draw = rng.draw_u64(
                global_person as u64,
                active_day,
                BIRTH_VACCINATION_STREAM,
                bacteria as u64,
            );
            if (draw as u32) > threshold {
                continue;
            }
            expected.events += 1;
            expected_counts[bacteria] += 1;
            let witness =
                birth_vaccination_assignment_witness(global_person as u64, active_day, bacteria);
            expected.witness_sum = expected.witness_sum.wrapping_add(witness);
            expected.witness_xor ^= witness;
        }
    }

    assert_eq!(report.births, expected_births);
    assert!(expected.events > 0);
    assert_eq!(report.birth_vaccinations, expected.events);
    assert_eq!(report.birth_vaccination_witness_sum, expected.witness_sum);
    assert_eq!(report.birth_vaccination_witness_xor, expected.witness_xor);
    assert_eq!(report.vaccinated_people_by_bacteria, expected_counts);
}

#[test]
fn synthetic_stress_ages_remain_inside_unsigned_buckets() {
    let bounds = [
        (0, 365),
        (365, 5 * 365),
        (5 * 365, 18 * 365),
        (18 * 365, 50 * 365),
        (50 * 365, 70 * 365),
        (70 * 365, 100 * 365),
    ];
    for (bucket, &(start, end)) in bounds.iter().enumerate() {
        for sample in 0..100_000u64 {
            let age = synthetic_age_days(bucket, splitmix64(sample));
            assert!((start..end).contains(&age));
        }
    }
}
