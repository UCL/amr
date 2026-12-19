use super::*;

#[test]
fn regional_output_resolver_is_exact_stable_and_fails_closed() {
    let home = Region::Home as u8;
    for region in 0..V1_OUTPUT_REGION_COUNT as u8 {
        assert_eq!(resolved_v1_output_region(region, home, 71_003), region);
    }
    assert_eq!(resolved_v1_output_region(home, 4, 71_003), 4);

    let projected = resolved_v1_output_region(home, home, 71_003);
    assert!(usize::from(projected) < V1_OUTPUT_REGION_COUNT);
    assert_eq!(
        resolved_v1_output_region(home, home, 71_003),
        projected,
        "SyntheticStress projection must depend on stable global identity only"
    );

    assert!(
        std::panic::catch_unwind(|| { resolved_v1_output_region(home + 1, 0, 71_003) }).is_err()
    );
    assert!(
        std::panic::catch_unwind(|| { resolved_v1_output_region(home, home + 1, 71_003) }).is_err()
    );
}

#[test]
fn sepsis_onset_person_output_counts_only_the_zero_to_one_transition() {
    let layout = DailySummaryLayout::new(1);
    let mut daily = WorkerDailySummary::new(layout, 1, 1);
    daily.begin_day(true);
    let mut active_records = 0u8;
    let mut people = 0usize;

    record_sepsis_onset_person(&mut active_records, &mut people, &mut daily);
    record_sepsis_onset_person(&mut active_records, &mut people, &mut daily);

    assert_eq!(active_records, 2);
    assert_eq!(people, 1);
    assert_eq!(
        daily.scalar_for_test(DailyScalar::SepsisEpisodeOnsetPeopleCount),
        1,
        "B07 counts the person once when two bacteria become septic on one day"
    );
}

#[test]
fn sepsis_onset_person_output_ignores_onset_during_an_existing_episode() {
    let layout = DailySummaryLayout::new(1);
    let mut daily = WorkerDailySummary::new(layout, 1, 1);
    daily.begin_day(true);
    let mut active_records = 1u8;
    let mut people = 1usize;

    record_sepsis_onset_person(&mut active_records, &mut people, &mut daily);

    assert_eq!(active_records, 2);
    assert_eq!(people, 1);
    assert_eq!(
        daily.scalar_for_test(DailyScalar::SepsisEpisodeOnsetPeopleCount),
        0,
        "B07 excludes a new bacterium onset while the person already has an active episode"
    );
}

#[test]
fn acquired_profile_boundaries_strip_host_ineligible_mechanisms() {
    use crate::simulation::population::ResistanceMechanism;

    let program = V3ScientificProgram::from_default_store();
    let acquisition_program = AcquisitionProgram::from_default_store();
    let bacteria_index = |name: &str| {
        BACTERIA_LIST
            .iter()
            .position(|&bacteria| bacteria == name)
            .expect(name)
    };
    let mechanism_index = |mechanism: ResistanceMechanism| {
        ResistanceMechanism::all()
            .iter()
            .position(|&candidate| candidate == mechanism)
            .expect("mechanism should exist")
    };
    let escherichia_coli = bacteria_index("escherichia_coli");
    let klebsiella = bacteria_index("klebsiella_pneumoniae");
    let helicobacter_pylori = bacteria_index("helicobacter_pylori");
    let omp_k35_36 = mechanism_index(ResistanceMechanism::PorinLossOmpk35_36);
    let tet_16s = mechanism_index(ResistanceMechanism::Mutation16sRrnaTetracycline);
    let ctx_m = mechanism_index(ResistanceMechanism::EnzymeEsblCtxM);

    // OmpK35/36 is a Klebsiella-only host route: stripped from an E. coli
    // profile at every acquisition boundary, kept for K. pneumoniae.
    let profile = (1u64 << omp_k35_36) | (1u64 << ctx_m);
    assert_eq!(
        sanitize_acquired_profile(&program, &acquisition_program, escherichia_coli, profile),
        1u64 << ctx_m
    );
    assert_eq!(
        sanitize_acquired_profile(&program, &acquisition_program, klebsiella, profile),
        profile
    );

    // 16S rRNA tetracycline target mutation only exists in H. pylori.
    assert_eq!(
        sanitize_acquired_profile(
            &program,
            &acquisition_program,
            escherichia_coli,
            1u64 << tet_16s
        ),
        0
    );
    assert_eq!(
        sanitize_acquired_profile(
            &program,
            &acquisition_program,
            helicobacter_pylori,
            1u64 << tet_16s
        ),
        1u64 << tet_16s
    );

    // The boundary sanitize is exactly the canonical host mask everywhere.
    for bacteria in 0..program.bacteria_count() {
        assert_eq!(
            sanitize_acquired_profile(&program, &acquisition_program, bacteria, u64::MAX),
            program.host_eligible_mechanism_mask(bacteria),
            "boundary sanitize mismatch for {}",
            BACTERIA_LIST[bacteria]
        );
    }
}

#[cfg(feature = "v3-b17-mode-observer")]
fn normalized_b17_observer_report_projection(mut report: GenotypeEpochRunReport) -> String {
    report.b17_mode_observer = None;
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
        worker.affinity.observed_cpu = None;
    }
    format!("{report:?}")
}

#[cfg(feature = "v3-b17-mode-observer")]
#[test]
fn b17_observer_does_not_mutate_rng_or_model_state() {
    let config = route_test_config(64);
    let run = GenotypeEpochRunConfig {
        passes: 2,
        epoch_start: 0,
        seed: 0xB170_5EED_5A7E_0001,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 128,
    };
    let mut control = GenotypeEpochRuntime::new(config.clone());
    let control_report = control.run(run);
    let mut observed = GenotypeEpochRuntime::new(config);
    observed.enable_b17_mode_observer();
    let observed_report = observed.run(run);

    assert!(control_report.b17_mode_observer.is_none());
    assert!(observed_report.b17_mode_observer.is_some());
    assert_eq!(control_report.checksum, observed_report.checksum);
    assert_eq!(control_report.alive_people, observed_report.alive_people);
    assert_eq!(control_report.unborn_people, observed_report.unborn_people);
    assert_eq!(control_report.deaths_total, observed_report.deaths_total);
    assert_eq!(
        normalized_b17_observer_report_projection(control_report),
        normalized_b17_observer_report_projection(observed_report),
        "observer enablement changes no deterministic report, model, or RNG field"
    );
}

#[test]
fn canonical_acquisition_snapshot_waits_for_stable_bounds_and_preserves_fallback() {
    let (mut shard, _) = route_test_shard(1_024);
    shard.acquisition_canonical_group_snapshot = true;
    shard.acquisition_decomposition = true;
    shard.acquisition_native_traversal_avx512 = true;
    shard.acquisition_quad_traversal_avx512 = true;
    shard.acquisition_native_postprocess_avx512 = true;
    shard.microbiome_clearance = true;
    shard.acquisition_clearance_lower_bound = true;

    assert!(!shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());
    for timestep in [0_u64, 5_477, 5_478, 7_299] {
        let seed = 0xA17E_5EED ^ timestep.rotate_left(17);
        let mut expected_events = Vec::new();
        let expected_report = shard.acquisition_population.generate_microbiome_events(
            &shard.acquisition_program,
            &shard.acquisition_envelopes,
            timestep,
            seed,
            &mut expected_events,
        );

        shard.activate_canonical_acquisition_snapshot_if_supported(timestep);
        assert!(
            !shard
                .acquisition_population
                .canonical_microbiome_groups_enabled(),
            "changing pre-7300 sanitation epoch {timestep} must retain fallback membership"
        );

        let mut actual_events = Vec::new();
        let actual_report = shard.acquisition_population.generate_microbiome_events(
            &shard.acquisition_program,
            &shard.acquisition_envelopes,
            timestep,
            seed,
            &mut actual_events,
        );
        assert_eq!(actual_report, expected_report);
        assert_eq!(actual_events, expected_events);
        assert!(
            actual_report.groups_visited > 0,
            "pre-7300 fallback must visit live acquisition groups"
        );
    }

    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(7_299, 0xA17E_5EED);
    assert!(
        report.microbiome.groups_visited > 0,
        "the production apply path must retain pre-7300 carriage generation"
    );
    assert!(!shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());

    shard.activate_canonical_acquisition_snapshot_if_supported(7_300);
    assert!(shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());
    // Repeated preparation after the one-way transition is idempotent.
    shard.activate_canonical_acquisition_snapshot_if_supported(7_300);
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[test]
fn canonical_acquisition_snapshot_transitions_through_production_apply_at_day_7300() {
    if !cross_group_geometric_avx512_available() {
        return;
    }

    let (mut shard, _) = route_test_shard(1_024);
    shard.acquisition_canonical_group_snapshot = true;
    shard.acquisition_decomposition = true;
    shard.acquisition_native_traversal_avx512 = true;
    shard.acquisition_quad_traversal_avx512 = true;
    shard.acquisition_native_postprocess_avx512 = true;
    shard.microbiome_clearance = true;
    shard.acquisition_clearance_lower_bound = true;
    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();

    let report = shard.apply_acquisition_events(7_300, 0xA17E_5EED);
    assert!(shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());
    assert!(
        report.microbiome.groups_visited > 0,
        "the first canonical production day must visit live acquisition groups"
    );
}

#[test]
fn canonical_acquisition_snapshot_retains_fallback_when_native_route_is_disabled() {
    let (mut shard, _) = route_test_shard(256);
    shard.acquisition_canonical_group_snapshot = true;
    let disabled_routes = [
        "decomposition",
        "native traversal",
        "quad traversal",
        "native postprocess",
        "microbiome clearance",
        "clearance lower bound",
    ];
    for (disabled, name) in disabled_routes.into_iter().enumerate() {
        shard.acquisition_decomposition = true;
        shard.acquisition_native_traversal_avx512 = true;
        shard.acquisition_quad_traversal_avx512 = true;
        shard.acquisition_native_postprocess_avx512 = true;
        shard.microbiome_clearance = true;
        shard.acquisition_clearance_lower_bound = true;
        match disabled {
            0 => shard.acquisition_decomposition = false,
            1 => shard.acquisition_native_traversal_avx512 = false,
            2 => shard.acquisition_quad_traversal_avx512 = false,
            3 => shard.acquisition_native_postprocess_avx512 = false,
            4 => shard.microbiome_clearance = false,
            5 => shard.acquisition_clearance_lower_bound = false,
            _ => unreachable!(),
        }

        shard.activate_canonical_acquisition_snapshot_if_supported(25_550);
        assert!(
            !shard
                .acquisition_population
                .canonical_microbiome_groups_enabled(),
            "disabled {name} route must not discard fallback membership"
        );

        let mut events = Vec::new();
        let report = shard.acquisition_population.generate_microbiome_events(
            &shard.acquisition_program,
            &shard.acquisition_envelopes,
            25_550,
            0xA17E_5EED,
            &mut events,
        );
        assert!(
            report.groups_visited > 0,
            "disabled {name} route must retain usable scalar membership"
        );
    }
}
