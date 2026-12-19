use super::*;

/// Finds a mechanism bit with positive canonical microbiome resistance
/// for at least one drug lane of the bacterium, when one exists.
fn route_test_microbiome_resistant_mask(
    program: &V3ScientificProgram,
    bacteria: usize,
) -> Option<u64> {
    (0..program.mechanism_count())
        .find(|&mechanism| {
            (0..program.drug_count()).any(|drug| {
                program.canonical_microbiome_resistance(bacteria, drug, 1u64 << mechanism) > 0.0
            })
        })
        .map(|mechanism| 1u64 << mechanism)
}

// S18 counts resistant carriage in eligible microbiome compartments.

#[test]
fn microbiome_compartment_policy_excludes_only_h_pylori_by_name() {
    // Official `13e99a3` (`src/simulation/population.rs:613-619` at that
    // commit): `helicobacter_pylori` alone has no separate microbiome
    // compartment, by name. E. cloacae and Treponema have the ordinary
    // carriage compartment.
    use crate::simulation::population::{
        bacterium_has_microbiome_compartment, BACTERIA_WITHOUT_SEPARATE_MICROBIOME_COMPARTMENT,
    };

    assert_eq!(
        BACTERIA_WITHOUT_SEPARATE_MICROBIOME_COMPARTMENT,
        ["helicobacter_pylori"]
    );
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    assert!(!bacterium_has_microbiome_compartment(h_pylori));
    assert!(bacterium_has_microbiome_compartment(
        route_test_bacteria_idx("enterobacter_cloacae")
    ));
    assert!(bacterium_has_microbiome_compartment(
        route_test_bacteria_idx("treponema_pallidum")
    ));
    assert!(!bacterium_has_microbiome_compartment(BACTERIA_LIST.len()));
    let excluded = (0..BACTERIA_LIST.len())
        .filter(|&bacteria| !bacterium_has_microbiome_compartment(bacteria))
        .collect::<Vec<_>>();
    assert_eq!(excluded, [h_pylori]);
}

#[test]
fn microbiome_envelope_probability_is_zero_without_compartment() {
    // The official acquisition gate (13e99a3 `rules/mod.rs:5511`,
    // `5597`) makes carriage acquisition impossible for a bacterium with
    // no compartment while eligible controls keep nonzero envelopes; the
    // gate sits before the infinite-disruption saturation so no path can
    // create H. pylori carriage.
    let acquisition = AcquisitionProgram::from_default_store();
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let e_cloacae = route_test_bacteria_idx("enterobacter_cloacae");
    let treponema = route_test_bacteria_idx("treponema_pallidum");
    for context in [
        AcquisitionPersonContext::new(0, 0, false),
        AcquisitionPersonContext::new(2, 3, true),
    ] {
        for bound in [0.0f64, 1.0, f64::INFINITY] {
            assert_eq!(
                acquisition.microbiome_envelope_probability(h_pylori, context, bound),
                0.0,
                "H. pylori carriage acquisition must be impossible"
            );
        }
        assert_eq!(
            acquisition.microbiome_envelope_probability(e_cloacae, context, f64::INFINITY),
            1.0,
            "an eligible control must keep its saturated envelope"
        );
        assert_eq!(
            acquisition.microbiome_envelope_probability(treponema, context, f64::INFINITY),
            1.0,
            "treponema keeps its carriage compartment at 13e99a3"
        );
    }
}

#[test]
fn synthetic_stress_never_seeds_carriage_without_compartment() {
    // The compartment policy gates carriage seeding. The two eligible
    // controls show that the seeding path still runs.
    let people = 4_096usize;
    let (shard, _program) = route_test_shard(people);
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    assert!(
        !(0..people).any(|person| shard.microbiomes.contains(person, h_pylori)),
        "SyntheticStress must never seed H. pylori carriage"
    );
    for name in ["enterobacter_cloacae", "treponema_pallidum"] {
        let bacteria = route_test_bacteria_idx(name);
        assert!(
            (0..people).any(|person| shard.microbiomes.contains(person, bacteria)),
            "SyntheticStress must still seed {name} carriage for the control"
        );
    }
}

#[test]
fn synthetic_stress_seeds_h_pylori_infections_without_carriage() {
    // H. pylori lacks a carriage compartment but retains its clinical
    // infection seeding path. Seeding that infection must leave the
    // carrier flag clear.
    let people = 16_384usize;
    let (shard, _program) = route_test_shard(people);
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    assert!(
        !(0..people).any(|person| shard.microbiomes.contains(person, h_pylori)),
        "H. pylori must have no microbiome compartment entry"
    );
    // Mirror the production SyntheticStress seeding draw to compute the
    // exact expected infection set (route_test_shard uses
    // carriage_stride 5 and infection_stride 1_024 with global_start 0).
    let carriage_stride = 5usize;
    let infection_stride = 1_024usize;
    let offset = (h_pylori * 7_919) % carriage_stride;
    let expected = (offset..people)
        .step_by(carriage_stride)
        .filter(|&person| {
            let draw = splitmix64(
                person as u64 ^ (h_pylori as u64).rotate_left(23) ^ GENOTYPE_SYNTHETIC_STATE_SEED,
            );
            splitmix64(draw ^ 0xA076_1D64_78BD_642F) as usize % infection_stride == 0
        })
        .collect::<Vec<_>>();
    assert!(
        !expected.is_empty(),
        "fixture must contain seeded H. pylori infections"
    );
    for &person in &expected {
        let reference = shard
            .person_infections
            .find_bacteria(person, h_pylori)
            .expect("H. pylori infection seeding must be preserved");
        assert_eq!(
            shard.infections[h_pylori].clinical_flags[reference.record as usize]
                & INFECTION_CARRIER,
            0,
            "a compartmentless seeded infection must not be flagged as a carrier"
        );
    }
}

#[test]
fn resistant_microbiome_presence_counts_follow_compartment_mask() {
    // Official S18 (13e99a3): one record per living (person, bacterium)
    // with microbiome presence and any positive resistance drug lane,
    // observed post-rule. The publication mask is the named
    // microbiome-compartment policy, so even an invalidly inserted
    // resistant H. pylori record cannot reach the output; eligible
    // controls (E. cloacae and Treponema) are counted.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let e_cloacae = route_test_bacteria_idx("enterobacter_cloacae");
    let treponema = route_test_bacteria_idx("treponema_pallidum");
    let insert = |shard: &mut GenotypeShard, person, bacteria, mask| {
        insert_route_test_microbiome(shard, &program, person, bacteria, mask);
        shard
            .acquisition_population
            .set_microbiome(bacteria, person, true);
    };
    // Present but fully susceptible: contributes zero.
    insert(&mut shard, 0, e_cloacae, 0);
    // One resistant record counts once; a second record whose profile has
    // several positive drug lanes still counts exactly once (official
    // multiplicity), so the two records contribute exactly two.
    let e_cloacae_mask = route_test_microbiome_resistant_mask(&program, e_cloacae)
        .expect("fixture needs a resistance-capable E. cloacae mechanism");
    insert(&mut shard, 1, e_cloacae, e_cloacae_mask);
    let multi_mask = (0..program.mechanism_count())
        .find_map(|first| {
            (first + 1..program.mechanism_count()).find_map(|second| {
                let mask = (1u64 << first) | (1u64 << second);
                let positive_lanes = (0..program.drug_count())
                    .filter(|&drug| {
                        program.canonical_microbiome_resistance(e_cloacae, drug, mask) > 0.0
                    })
                    .count();
                (positive_lanes >= 2).then_some(mask)
            })
        })
        .expect("fixture needs a two-lane E. cloacae resistance mask");
    insert(&mut shard, 2, e_cloacae, multi_mask);
    // Treponema is included by the named policy; current canonical data
    // gives it no positive resistance lane, so its published count equals
    // its internal count either way.
    if let Some(treponema_mask) = route_test_microbiome_resistant_mask(&program, treponema) {
        insert(&mut shard, 3, treponema, treponema_mask);
    } else {
        insert(&mut shard, 3, treponema, 0);
    }
    // The invalid H. pylori record must be internally resistant so the
    // publication mask is load-bearing in this guard.
    let h_pylori_mask = route_test_microbiome_resistant_mask(&program, h_pylori)
        .expect("fixture needs a resistance-capable H. pylori mechanism");
    insert(&mut shard, 0, h_pylori, h_pylori_mask);

    let internal = shard
        .microbiome_genotypes
        .resistant_record_counts()
        .collect::<Vec<_>>();
    assert_eq!(internal[e_cloacae], 2);
    assert_eq!(
        internal[h_pylori], 1,
        "the inserted H. pylori record must be internally resistant"
    );

    shard.daily_summary.begin_day(true);
    shard.finish_daily_summary(0);
    shard.daily_summary_exchange.publish(
        0,
        0,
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
    shard.daily_summary_exchange.reduce(0);
    shard.daily_summary_exchange.commit(0);
    let log = shard.daily_summary_exchange.take_log();
    let row = log.row(0).unwrap();
    let counts = row.by_bacteria(DailyBacteriaCount::MicrobiomeResistantPresence);
    assert_eq!(counts[e_cloacae], 2, "resistant E. cloacae records count");
    assert_eq!(
        counts[treponema], internal[treponema],
        "treponema is included by the named compartment policy"
    );
    assert_eq!(
        counts[h_pylori], 0,
        "no H. pylori record may publish through the S18 mask"
    );
    assert_eq!(counts.iter().sum::<u64>(), 2 + internal[treponema]);
}

// S24 classifies active infections by current context.

#[test]
fn infection_context_stocks_apply_strict_eps_boundary() {
    // Official `13e99a3` counts an infection record only while
    // `level > INFECTION_EPS`: the exactly-at-epsilon record and the
    // retained lingering band below it are excluded.
    let people = 3usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let below = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    let exact = push_route_test_infection(&mut shard, &program, 1, bacteria, 0, 0);
    let above = push_route_test_infection(&mut shard, &program, 2, bacteria, 0, 0);
    shard.infections[bacteria].level[below] = 0.0005;
    shard.infections[bacteria].level[exact] = INFECTION_EPS;
    shard.infections[bacteria].level[above] = 0.0015;

    shard.seed_infection_context_stocks();
    let log = commit_route_test_day(&mut shard, 0);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
        1,
        "only the strictly-above-epsilon record may count"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyCommunityInfections,
            bacteria
        ),
        1
    );
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        0
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantNonCarrierInfections,
            bacteria
        ),
        0
    );
    assert_published_context_matches_oracle(&shard, row);
}

#[test]
fn infection_context_level_crossings_move_stocks_both_directions() {
    // Progression updates the entire classification at each strict
    // threshold crossing. While the record is below epsilon, changes to
    // other dimensions stay gated. On reactivation, use the current state.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let mask = route_test_infection_resistant_mask(&mut shard, &program, bacteria);
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, mask, 0);
    shard.infections[bacteria].level[record] = 0.5;
    shard.infections[bacteria].baseline_change[record] = 0.0;

    shard.seed_infection_context_stocks();
    let log = commit_route_test_day(&mut shard, 0);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantNonCarrierInfections,
            bacteria
        ),
        1,
        "the above-epsilon resistant record must count before the crossing"
    );
    assert_published_context_matches_oracle(&shard, row);

    // Down-crossing into the lingering band (above 0.0001, at or below
    // INFECTION_EPS): the record survives but leaves every plane.
    shard.infections[bacteria].baseline_change[record] = -0.4995;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(0, 0x5EED);
    assert!(shard.infections[bacteria].level[record] > 0.0001);
    assert!(shard.infections[bacteria].level[record] <= INFECTION_EPS);
    let log = commit_route_test_day(&mut shard, 1);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
        0,
        "a lingering-band record must not count"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantNonCarrierInfections,
            bacteria
        ),
        0
    );
    assert_published_context_matches_oracle(&shard, row);

    // Admission while below epsilon must not move any stock.
    assert!(shard.care_population.admit(0, 0));
    shard.set_person_infection_hospitalized(0, true);
    assert!(shard.care_population.is_hospitalized(0));
    let log = commit_route_test_day(&mut shard, 2);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyHospitalizedInfections,
            bacteria
        ),
        0,
        "a below-epsilon record must stay gated through care transitions"
    );
    assert_published_context_matches_oracle(&shard, row);

    // Up-crossing reclassifies from CURRENT state: the record returns
    // with its current hospitalized and resistant classification.
    shard.infections[bacteria].baseline_change[record] = 0.5;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(1, 0x5EED);
    assert!(shard.infections[bacteria].level[record] > INFECTION_EPS);
    let log = commit_route_test_day(&mut shard, 3);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyHospitalizedInfections,
            bacteria
        ),
        1,
        "the up-crossing must classify from current care"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections,
            bacteria
        ),
        1
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyCommunityInfections,
            bacteria
        ),
        0
    );
    assert_published_context_matches_oracle(&shard, row);
}

#[test]
fn infection_context_hospitalization_uses_current_care_not_acquisition_setting() {
    // Official `13e99a3` uses current care location to split hospital and
    // community counts. Cross the acquisition and care settings in both
    // directions and check a same-day admission/discharge round trip.
    let people = 3usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    // Community-acquired, admitted before the observation.
    let community_acquired = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    shard.infections[bacteria].level[community_acquired] = 0.5;
    assert!(shard.care_population.admit(0, 0));
    // Mirror the genotype-side hospitalized flip that
    // set_person_infection_hospitalized performs on a production
    // admission; the context stocks themselves are established by the
    // seeding below.
    let profile0 = shard.infections[bacteria].profile[community_acquired];
    shard
        .infection_genotypes
        .set_profile_hospitalized(bacteria, profile0, true);
    // Hospital-acquired, currently in the community.
    let hospital_acquired = push_route_test_infection(&mut shard, &program, 1, bacteria, 0, 0);
    shard.infections[bacteria].level[hospital_acquired] = 0.5;
    shard.infections[bacteria].clinical_flags[hospital_acquired] |= INFECTION_HOSPITAL_ACQUIRED;
    // Stays in the community throughout.
    let round_trip = push_route_test_infection(&mut shard, &program, 2, bacteria, 0, 0);
    shard.infections[bacteria].level[round_trip] = 0.5;

    shard.seed_infection_context_stocks();
    let log = commit_route_test_day(&mut shard, 0);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyHospitalizedInfections,
            bacteria
        ),
        1,
        "the community-acquired but currently-admitted record counts as hospitalized"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyCommunityInfections,
            bacteria
        ),
        2,
        "the hospital-acquired but currently-discharged record counts as community"
    );
    assert_published_context_matches_oracle(&shard, row);

    // Same-day admission and discharge net to no hospitalized movement.
    assert!(shard.care_population.admit(2, 0));
    shard.set_person_infection_hospitalized(2, true);
    assert!(shard
        .care_population
        .discharge(2, shard.age_days_at_anchor_by_person[2]));
    shard.set_person_infection_hospitalized(2, false);
    let log = commit_route_test_day(&mut shard, 1);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyHospitalizedInfections,
            bacteria
        ),
        1,
        "the same-day admission/discharge round trip must net to zero"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyCommunityInfections,
            bacteria
        ),
        2
    );
    assert_published_context_matches_oracle(&shard, row);

    // Discharging the admitted record moves it to the community plane.
    assert!(shard
        .care_population
        .discharge(0, shard.age_days_at_anchor_by_person[0]));
    shard.set_person_infection_hospitalized(0, false);
    let log = commit_route_test_day(&mut shard, 2);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyHospitalizedInfections,
            bacteria
        ),
        0
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::CurrentlyCommunityInfections,
            bacteria
        ),
        3
    );
    assert_published_context_matches_oracle(&shard, row);
}

#[test]
fn infection_context_carrier_transitions_are_eps_gated() {
    // Acquisition and clearance always update the carrier flag. Both
    // immediate (poll) and deferred reconciliation change the carrier
    // counts only when the infection level exceeds `INFECTION_EPS`.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    shard.deferred_carrier_reconciliation = false;
    shard.native_carrier_reconciliation = false;
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let mask = route_test_infection_resistant_mask(&mut shard, &program, bacteria);
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, mask, 0);
    shard.infections[bacteria].level[record] = 0.5;
    shard.acquisition_population.set_infected(bacteria, 0, true);
    shard.seed_infection_context_stocks();

    // Immediate route: acquiring carriage above epsilon counts.
    let micro_profile = shard
        .microbiome_genotypes
        .activate_mask(&program, bacteria, mask);
    shard.commit_microbiome_acquisition(
        0,
        bacteria,
        mask,
        micro_profile,
        0,
        MICROBIOME_EVENT_UNSCHEDULED,
        0,
        0x5EED,
        true,
        false,
        None,
    );
    assert_ne!(
        shard.infections[bacteria].clinical_flags[record] & INFECTION_CARRIER,
        0
    );
    let log = commit_route_test_day(&mut shard, 0);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        1
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCarrierInfections,
            bacteria
        ),
        1
    );
    assert_published_context_matches_oracle(&shard, row);

    // Clearing carriage removes the contribution again.
    shard.remove_microbiome_record(0, bacteria);
    let log = commit_route_test_day(&mut shard, 1);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        0
    );
    assert_published_context_matches_oracle(&shard, row);

    // Acquiring carriage while at or below epsilon flips the flag but
    // moves no stock. Drive the level through the real progression path
    // so the crossing adjustment keeps the stocks coherent.
    shard.infections[bacteria].baseline_change[record] = -0.4995;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(0, 0x5EED);
    assert!(shard.infections[bacteria].level[record] > 0.0001);
    assert!(shard.infections[bacteria].level[record] <= INFECTION_EPS);
    let micro_profile = shard
        .microbiome_genotypes
        .activate_mask(&program, bacteria, mask);
    shard.commit_microbiome_acquisition(
        0,
        bacteria,
        mask,
        micro_profile,
        0,
        MICROBIOME_EVENT_UNSCHEDULED,
        1,
        0x5EED,
        true,
        false,
        None,
    );
    assert_ne!(
        shard.infections[bacteria].clinical_flags[record] & INFECTION_CARRIER,
        0,
        "the carrier flag must track actual presence even below epsilon"
    );
    let log = commit_route_test_day(&mut shard, 2);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        0,
        "a below-epsilon carrier transition must not move the stocks"
    );
    assert_published_context_matches_oracle(&shard, row);

    // The later up-crossing reclassifies with the carrier flag set below
    // epsilon: the record returns to the carrier planes from current
    // state. The deferred reconciliation route's epsilon gate is covered
    // by `infection_context_deferred_reconciliation_is_eps_gated`.
    shard.infections[bacteria].baseline_change[record] = 1.0;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(0, 0x5EED);
    assert!(shard.infections[bacteria].level[record] > INFECTION_EPS);
    let log = commit_route_test_day(&mut shard, 3);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        1,
        "the up-crossing must pick up the deferred carrier state"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCarrierInfections,
            bacteria
        ),
        1
    );
    assert_published_context_matches_oracle(&shard, row);
}

#[test]
fn infection_context_deferred_reconciliation_is_eps_gated() {
    // Deferred scalar reconciliation updates the flag on every record.
    // Only above-epsilon records change the carrier stocks, with symmetric
    // updates on clearance. The AVX-512 parity check is
    // `native_carrier_reconciliation_matches_scalar_flags_and_deltas`.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    shard.deferred_carrier_reconciliation = true;
    shard.native_carrier_reconciliation = false;
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let mask = route_test_infection_resistant_mask(&mut shard, &program, bacteria);
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, mask, 0);
    shard.acquisition_population.set_infected(bacteria, 0, true);
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.seed_infection_context_stocks();
    shard.infections[bacteria].baseline_change[record] =
        LINGERING_LEVEL - shard.infections[bacteria].level[record];
    shard.progress_infections(0, 0xD1A6_0018);
    assert!(
        (0.0001..=INFECTION_EPS).contains(&shard.infections[bacteria].level[record]),
        "the fixture must enter the retained band through production"
    );
    shard.infections[bacteria].baseline_change[record] = 0.0;

    // Deferred acquisition below epsilon: the flag flips at
    // reconciliation but the stocks stay gated.
    insert_route_test_microbiome(&mut shard, &program, 0, bacteria, mask);
    shard
        .acquisition_population
        .set_microbiome(bacteria, 0, true);
    shard.reconcile_infection_carriage();
    assert_ne!(
        shard.infections[bacteria].clinical_flags[record] & INFECTION_CARRIER,
        0
    );
    let log = commit_route_test_day(&mut shard, 0);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        0,
        "the deferred reconciliation must apply the epsilon gate"
    );
    assert_published_context_matches_oracle(&shard, row);

    // The up-crossing picks up the reconciled flag.
    shard.infections[bacteria].baseline_change[record] = 1.0;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(1, 0x5EED);
    assert!(shard.infections[bacteria].level[record] > INFECTION_EPS);
    let log = commit_route_test_day(&mut shard, 1);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        1
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCarrierInfections,
            bacteria
        ),
        1
    );
    assert_published_context_matches_oracle(&shard, row);

    // Deferred clearance: the removal leaves the flag untouched, and the
    // reconciliation applies the epsilon-gated decrement.
    shard.remove_microbiome_record(0, bacteria);
    assert_ne!(
        shard.infections[bacteria].clinical_flags[record] & INFECTION_CARRIER,
        0,
        "the deferred removal must not touch the flag itself"
    );
    shard.reconcile_infection_carriage();
    assert_eq!(
        shard.infections[bacteria].clinical_flags[record] & INFECTION_CARRIER,
        0
    );
    let log = commit_route_test_day(&mut shard, 2);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        0
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCarrierInfections,
            bacteria
        ),
        0
    );
    assert_published_context_matches_oracle(&shard, row);
}

#[test]
fn infection_context_resistance_counts_once_with_multiple_positive_lanes() {
    // Official `13e99a3` counts one resistant infection once regardless
    // of how many drug lanes are positive, and different bacteria on one
    // person count independently.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    // Find a bacterium and a two-mechanism mask producing at least two
    // positive infection drug lanes.
    let mut chosen = None;
    'outer: for bacteria in 0..program.bacteria_count() {
        let host_mask = program.host_eligible_mechanism_mask(bacteria);
        for first in 0..program.mechanism_count() {
            if host_mask & (1u64 << first) == 0 {
                continue;
            }
            for second in (first + 1)..program.mechanism_count() {
                if host_mask & (1u64 << second) == 0 {
                    continue;
                }
                let mask = (1u64 << first) | (1u64 << second);
                let profile = shard
                    .infection_genotypes
                    .activate_mask(&program, bacteria, mask);
                let positive_lanes = shard
                    .infection_genotypes
                    .profile(bacteria, profile)
                    .iter()
                    .filter(|&&value| value > 0.0)
                    .count();
                if positive_lanes >= 2 {
                    chosen = Some((bacteria, mask));
                    break 'outer;
                }
            }
        }
    }
    let (b_multi, multi_mask) =
        chosen.expect("fixture needs a bacterium with a two-lane resistance mask");
    // A second, distinct resistant bacterium on the same person.
    let (b_control, control_mask) = (0..program.bacteria_count())
        .filter(|&bacteria| bacteria != b_multi)
        .find_map(|bacteria| {
            let host_mask = program.host_eligible_mechanism_mask(bacteria);
            (0..program.mechanism_count())
                .filter(|&mechanism| host_mask & (1u64 << mechanism) != 0)
                .find(|&mechanism| {
                    let profile = shard.infection_genotypes.activate_mask(
                        &program,
                        bacteria,
                        1u64 << mechanism,
                    );
                    shard
                        .infection_genotypes
                        .profile_has_any_positive(bacteria, profile)
                })
                .map(|mechanism| (bacteria, 1u64 << mechanism))
        })
        .expect("fixture needs a second resistant bacterium");

    let multi = push_route_test_infection(&mut shard, &program, 0, b_multi, multi_mask, 0);
    shard.infections[b_multi].level[multi] = 0.5;
    let control = push_route_test_infection(&mut shard, &program, 0, b_control, control_mask, 0);
    shard.infections[b_control].level[control] = 0.5;

    shard.seed_infection_context_stocks();
    let log = commit_route_test_day(&mut shard, 0);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantNonCarrierInfections,
            b_multi
        ),
        1,
        "several positive lanes must still count one infection"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantNonCarrierInfections,
            b_control
        ),
        1,
        "each bacterium on the person counts independently"
    );
    assert_eq!(
        row.count(DailyInfectionContextField::NonCarrierInfections, b_multi),
        1
    );
    assert_published_context_matches_oracle(&shard, row);
}

#[test]
fn death_output_predicates_pin_age_cause_scope_and_strict_thresholds() {
    assert_eq!(
        death_age_split_field(1_825),
        Some(DailyBacteriaCount::DeathsUnder5)
    );
    assert_eq!(death_age_split_field(1_826), None);
    assert_eq!(death_age_split_field(23_740), None);
    assert_eq!(
        death_age_split_field(23_741),
        Some(DailyBacteriaCount::DeathsOver65)
    );
    assert!(!death_cause_counts_by_bacteria(DEATH_CAUSE_NONE));
    assert!(!death_cause_counts_by_bacteria(DEATH_CAUSE_BACKGROUND));
    assert!(death_cause_counts_by_bacteria(DEATH_CAUSE_SEPSIS));
    assert!(death_cause_counts_by_bacteria(
        DEATH_CAUSE_INFECTION_NON_SEPSIS
    ));
    assert!(death_cause_counts_by_bacteria(DEATH_CAUSE_DRUG_TOXICITY));
    assert!(!death_cause_counts_by_bacteria(u8::MAX));

    let above_eps = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let non_sepsis_threshold = 0.5f64;
    let above_non_sepsis = f64::from_bits(non_sepsis_threshold.to_bits() + 1);
    // Sepsis: septic, in-scope, and strictly above EPS are all required.
    assert!(!death_model_scope_record_qualifies(
        DEATH_CAUSE_SEPSIS,
        INFECTION_EPS,
        true,
        true,
        non_sepsis_threshold,
    ));
    assert!(death_model_scope_record_qualifies(
        DEATH_CAUSE_SEPSIS,
        above_eps,
        true,
        true,
        non_sepsis_threshold,
    ));
    assert!(!death_model_scope_record_qualifies(
        DEATH_CAUSE_SEPSIS,
        above_eps,
        false,
        true,
        non_sepsis_threshold,
    ));
    assert!(!death_model_scope_record_qualifies(
        DEATH_CAUSE_SEPSIS,
        above_eps,
        true,
        false,
        non_sepsis_threshold,
    ));
    // Non-sepsis uses its configured strict threshold and the inverse
    // sepsis state. It is not replaced by an EPS test.
    assert!(!death_model_scope_record_qualifies(
        DEATH_CAUSE_INFECTION_NON_SEPSIS,
        non_sepsis_threshold,
        false,
        true,
        non_sepsis_threshold,
    ));
    assert!(death_model_scope_record_qualifies(
        DEATH_CAUSE_INFECTION_NON_SEPSIS,
        above_non_sepsis,
        false,
        true,
        non_sepsis_threshold,
    ));
    assert!(!death_model_scope_record_qualifies(
        DEATH_CAUSE_INFECTION_NON_SEPSIS,
        above_non_sepsis,
        true,
        true,
        non_sepsis_threshold,
    ));
    assert!(!death_model_scope_record_qualifies(
        DEATH_CAUSE_INFECTION_NON_SEPSIS,
        above_non_sepsis,
        false,
        false,
        non_sepsis_threshold,
    ));
    for cause in [
        DEATH_CAUSE_NONE,
        DEATH_CAUSE_BACKGROUND,
        DEATH_CAUSE_DRUG_TOXICITY,
        u8::MAX,
    ] {
        assert!(!death_model_scope_record_qualifies(
            cause,
            above_non_sepsis,
            false,
            true,
            non_sepsis_threshold,
        ));
    }
}

#[test]
fn contextual_death_predicates_pin_cause_age_and_syndrome_contracts() {
    assert_eq!(
        DAILY_DEATH_CAUSE_ORDER,
        [
            DailyDeathCause::Background,
            DailyDeathCause::Sepsis,
            DailyDeathCause::InfectionNonSepsis,
            DailyDeathCause::DrugToxicity,
        ]
    );
    assert_eq!(
        DAILY_SYNDROME_DEATH_CAUSE_ORDER,
        [
            DailySyndromeDeathCause::Sepsis,
            DailySyndromeDeathCause::InfectionNonSepsis,
        ]
    );
    for (cause, expected) in [
        (DEATH_CAUSE_NONE, DailyDeathCause::Background),
        (DEATH_CAUSE_BACKGROUND, DailyDeathCause::Background),
        (DEATH_CAUSE_SEPSIS, DailyDeathCause::Sepsis),
        (
            DEATH_CAUSE_INFECTION_NON_SEPSIS,
            DailyDeathCause::InfectionNonSepsis,
        ),
        (DEATH_CAUSE_DRUG_TOXICITY, DailyDeathCause::DrugToxicity),
        (u8::MAX, DailyDeathCause::Background),
    ] {
        assert_eq!(contextual_death_cause(cause), expected);
    }
    for (boundary, below_group, at_group) in [
        (6 * 365, 0, 1),
        (15 * 365, 1, 2),
        (50 * 365, 2, 3),
        (80 * 365, 3, 4),
    ] {
        assert_eq!(
            current_state::v1_output_age_group(boundary - 1),
            below_group
        );
        assert_eq!(current_state::v1_output_age_group(boundary), at_group);
    }

    let above_eps = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let below_eps = f64::from_bits(INFECTION_EPS.to_bits() - 1);
    assert_eq!(
        contextual_death_syndrome_cause(DEATH_CAUSE_SEPSIS, below_eps, true, 1),
        Some(DailySyndromeDeathCause::Sepsis),
        "S93 has no EPS gate"
    );
    assert_eq!(
        contextual_death_syndrome_cause(DEATH_CAUSE_SEPSIS, above_eps, true, 10),
        Some(DailySyndromeDeathCause::Sepsis)
    );
    assert_eq!(
        contextual_death_syndrome_cause(DEATH_CAUSE_SEPSIS, above_eps, false, 1),
        None
    );
    assert_eq!(
        contextual_death_syndrome_cause(DEATH_CAUSE_INFECTION_NON_SEPSIS, INFECTION_EPS, false, 1,),
        None
    );
    assert_eq!(
        contextual_death_syndrome_cause(DEATH_CAUSE_INFECTION_NON_SEPSIS, above_eps, false, 10,),
        Some(DailySyndromeDeathCause::InfectionNonSepsis)
    );
    assert_eq!(
        contextual_death_syndrome_cause(DEATH_CAUSE_INFECTION_NON_SEPSIS, above_eps, true, 10,),
        None
    );
    for syndrome_id in [0, 11] {
        assert_eq!(
            contextual_death_syndrome_cause(DEATH_CAUSE_SEPSIS, above_eps, true, syndrome_id,),
            None
        );
        assert_eq!(
            contextual_death_syndrome_cause(
                DEATH_CAUSE_INFECTION_NON_SEPSIS,
                above_eps,
                false,
                syndrome_id,
            ),
            None
        );
    }
    for cause in [DEATH_CAUSE_BACKGROUND, DEATH_CAUSE_DRUG_TOXICITY, u8::MAX] {
        assert_eq!(
            contextual_death_syndrome_cause(cause, above_eps, true, 1),
            None
        );
    }
}

#[test]
fn production_death_route_emits_all_contextual_death_planes_exactly() {
    let people = 6usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    // Every effective-current region appears once. S57 deliberately uses
    // the different living/home identity, rotated by one region.
    set_route_test_output_regions(&mut shard, &[1, 2, 3, 4, 5, 0], &[0, 1, 2, 3, 4, 5]);

    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let staph = route_test_bacteria_idx("staphylococcus_aureus");
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let e_faecium = route_test_bacteria_idx("enterococcus_faecium");
    let timestep = 25_551u64;
    let death_ages = [2_189u32, 2_190, 5_475, 18_250, 29_200, 5_474];
    shard.age_anchor_day = Some(timestep);
    for (person, &age) in death_ages.iter().enumerate() {
        shard.age_days_at_anchor_by_person[person] = age as i32 - 1;
        assert_eq!(
            age_at_delta(
                shard.age_days_at_anchor_by_person[person],
                shard.age_delta_at(timestep)
            ),
            age
        );
    }

    // Background and unknown causes contribute to S57 but never S07/S08.
    push_route_test_infection_with_context(&mut shard, &program, 0, e_coli, 0, 1, true, 0);

    // Sepsis: two syndrome-1 records and one syndrome-10 record qualify
    // S93. The E. coli and H. pylori records transition exactly onto EPS,
    // demonstrating that S93 has no strict-above-EPS gate. The non-septic
    // Staph record remains excluded from S93.
    let p1_e =
        push_route_test_infection_with_context(&mut shard, &program, 1, e_coli, 0, 1, true, 0);
    let p1_k =
        push_route_test_infection_with_context(&mut shard, &program, 1, klebsiella, 0, 1, false, 0);
    push_route_test_infection_with_context(&mut shard, &program, 1, staph, 0, 10, true, 0);
    let p1_h =
        push_route_test_infection_with_context(&mut shard, &program, 1, h_pylori, 0, 10, true, 0);

    // Non-sepsis: syndrome 1 has two qualifying records, syndrome 10 one.
    // Syndrome 0 is invalid only for S94 and remains eligible for the
    // bacterial planes. Exact-EPS Klebsiella qualifies none of them.
    push_route_test_infection_with_context(&mut shard, &program, 2, e_coli, 0, 1, true, 0);
    let p2_k = push_route_test_infection_with_context(
        &mut shard, &program, 2, klebsiella, 0, 10, false, 0,
    );
    push_route_test_infection_with_context(&mut shard, &program, 2, staph, 0, 0, false, 0);
    push_route_test_infection_with_context(&mut shard, &program, 2, h_pylori, 0, 1, false, 0);
    push_route_test_infection_with_context(&mut shard, &program, 2, e_faecium, 0, 10, false, 0);

    // Toxicity contributes to S07/S08 and S57, but no syndrome plane.
    push_route_test_infection_with_context(&mut shard, &program, 3, e_coli, 0, 1, true, 0);
    push_route_test_infection_with_context(&mut shard, &program, 3, klebsiella, 0, 10, false, 0);
    push_route_test_infection_with_context(&mut shard, &program, 4, e_coli, 0, 1, true, 0);

    // Drive the three boundary records through the real level-transition
    // route so their active/retained profile ownership and context stocks
    // agree with their exact-EPS state at the death observation boundary.
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    for (bacteria, record) in [(e_coli, p1_e), (h_pylori, p1_h), (klebsiella, p2_k)] {
        shard.infections[bacteria].level[record] = eps_successor;
        shard.infections[bacteria].baseline_change[record] = INFECTION_EPS - eps_successor;
    }
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.seed_infection_context_stocks();
    shard.progress_infections(timestep - 1, 0xC07D_EA7A_0040);
    for (bacteria, record) in [(e_coli, p1_e), (h_pylori, p1_h), (klebsiella, p2_k)] {
        assert_eq!(
            shard.infections[bacteria].level[record].to_bits(),
            INFECTION_EPS.to_bits()
        );
    }
    // The output predicate follows the authoritative record flag. Marking
    // after the down-cross prevents the lifecycle strip from erasing the
    // deliberate exact-EPS S93 boundary fixture.
    mark_route_test_infection_septic(&mut shard, 1, e_coli, p1_e);
    mark_route_test_infection_septic(&mut shard, 1, klebsiella, p1_k);
    mark_route_test_infection_septic(&mut shard, 1, h_pylori, p1_h);

    shard.daily_summary.begin_day(true);
    for (person, cause) in [
        (0, DEATH_CAUSE_BACKGROUND),
        (1, DEATH_CAUSE_SEPSIS),
        (2, DEATH_CAUSE_INFECTION_NON_SEPSIS),
        (3, DEATH_CAUSE_DRUG_TOXICITY),
        (4, u8::MAX),
        (5, DEATH_CAUSE_BACKGROUND),
    ] {
        shard.kill_person(person, timestep, cause);
    }
    let log = publish_daily_summary(&mut shard, timestep);
    let row = log.row(0).expect("one contextual death-output row");

    let hospital = row.deaths_hospital_acquired_by_bacteria();
    assert_eq!(hospital[e_coli], 2);
    assert_eq!(hospital[staph], 1);
    assert_eq!(hospital.iter().sum::<u64>(), 3);
    let community = row.deaths_community_acquired_by_bacteria();
    assert_eq!(community[klebsiella], 2);
    assert_eq!(community[staph], 1);
    assert_eq!(community[h_pylori], 1);
    assert_eq!(community[e_faecium], 1);
    assert_eq!(community.iter().sum::<u64>(), 5);

    assert_eq!(row.infected_deaths(e_coli, 1), 1);
    assert_eq!(row.infected_deaths(klebsiella, 2), 1);
    assert_eq!(row.infected_deaths(staph, 2), 1);
    assert_eq!(row.infected_deaths(e_coli, 3), 1);
    assert_eq!(row.infected_deaths(staph, 3), 1);
    assert_eq!(row.infected_deaths(h_pylori, 3), 1);
    assert_eq!(row.infected_deaths(e_faecium, 3), 1);
    assert_eq!(row.infected_deaths(e_coli, 4), 1);
    assert_eq!(row.infected_deaths(klebsiella, 4), 1);
    assert_eq!(row.infected_deaths(e_coli, 5), 1);
    assert_eq!(
        row.deaths_infected_by_bacteria_region().iter().sum::<u64>(),
        10
    );

    for (region, cause) in [
        (0, DailyDeathCause::Background),
        (1, DailyDeathCause::Sepsis),
        (2, DailyDeathCause::InfectionNonSepsis),
        (3, DailyDeathCause::DrugToxicity),
        (4, DailyDeathCause::Background),
        (5, DailyDeathCause::Background),
    ] {
        assert_eq!(row.regional_deaths(region, cause), 1);
    }
    assert_eq!(row.deaths_by_region().iter().sum::<u64>(), 6);
    for (region, age_group, cause) in [
        (0, 0, DailyDeathCause::Background),
        (1, 1, DailyDeathCause::Sepsis),
        (2, 2, DailyDeathCause::InfectionNonSepsis),
        (3, 3, DailyDeathCause::DrugToxicity),
        (4, 4, DailyDeathCause::Background),
        (5, 1, DailyDeathCause::Background),
    ] {
        assert_eq!(row.regional_age_deaths(region, age_group, cause), 1);
    }
    assert_eq!(row.deaths_by_region_age().iter().sum::<u64>(), 6);

    assert_eq!(
        row.syndrome_regional_deaths(DailySyndromeDeathCause::Sepsis, 1, 1),
        2
    );
    assert_eq!(
        row.syndrome_regional_deaths(DailySyndromeDeathCause::Sepsis, 10, 1),
        1
    );
    assert_eq!(
        row.syndrome_deaths_sepsis_by_region().iter().sum::<u64>(),
        3
    );
    assert_eq!(
        row.syndrome_regional_deaths(DailySyndromeDeathCause::InfectionNonSepsis, 1, 2),
        2
    );
    assert_eq!(
        row.syndrome_regional_deaths(DailySyndromeDeathCause::InfectionNonSepsis, 10, 2),
        1
    );
    assert_eq!(
        row.syndrome_deaths_infection_non_sepsis_by_region()
            .iter()
            .sum::<u64>(),
        3
    );
    assert!(shard.person_infections.first_for_person(0).is_none());
    assert!(shard
        .infections
        .iter()
        .all(|infection| infection.len() == 0));
}

#[test]
fn production_death_route_emits_age_split_multiplicity_and_distinct_scope() {
    let people = 9usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    assert!(shard.alive_by_person.iter().all(|&alive| alive == 1));
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let staph = route_test_bacteria_idx("staphylococcus_aureus");
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let mdr_tb = route_test_bacteria_idx("mdr_mycobacterium_tuberculosis");
    let timestep = 25_551u64;
    let death_ages = [
        1_825u32, 1_826, 23_740, 23_741, 1_825, 1_825, 1_825, 23_741, 1_825,
    ];
    shard.age_anchor_day = Some(timestep);
    for (person, &age) in death_ages.iter().enumerate() {
        shard.age_days_at_anchor_by_person[person] = age as i32 - 1;
        assert_eq!(
            age_at_delta(
                shard.age_days_at_anchor_by_person[person],
                shard.age_delta_at(timestep)
            ),
            age,
            "S05/S06 must observe the person's exact death-day age"
        );
    }

    // Person 0: two under-five bacterial attributions, but one sepsis
    // S98 death because only the E. coli record is septic.
    let p0_e = push_route_test_infection(&mut shard, &program, 0, e_coli, 0, 0);
    push_route_test_infection(&mut shard, &program, 0, klebsiella, 0, 0);
    mark_route_test_infection_septic(&mut shard, 0, e_coli, p0_e);
    // Person 1: exact age five belongs to neither split and one ordinary
    // in-scope non-septic contributor qualifies S98.
    push_route_test_infection(&mut shard, &program, 1, e_coli, 0, 0);
    // Person 2: immediately below 65 and toxicity: neither age split nor
    // S98, while the ordinary per-bacterium death output still counts.
    push_route_test_infection(&mut shard, &program, 2, e_coli, 0, 0);
    // Person 3: exact age 65, two toxicity attributions, no S98.
    push_route_test_infection(&mut shard, &program, 3, e_coli, 0, 0);
    push_route_test_infection(&mut shard, &program, 3, klebsiella, 0, 0);
    // Person 4: background death has no bacterial or S98 attribution.
    push_route_test_infection(&mut shard, &program, 4, e_coli, 0, 0);
    // People 5 and 6 pin each excluded bacterium alone: both still
    // contribute to S05, but neither makes an S98 death in scope.
    push_route_test_infection(&mut shard, &program, 5, h_pylori, 0, 0);
    push_route_test_infection(&mut shard, &program, 6, mdr_tb, 0, 0);
    // Person 7: excluded + septic included + two non-septic included
    // records. Only the two non-septic records qualify this non-sepsis
    // death, and their multiplicity still emits exactly one S98 scalar.
    push_route_test_infection(&mut shard, &program, 7, h_pylori, 0, 0);
    let p7_e = push_route_test_infection(&mut shard, &program, 7, e_coli, 0, 0);
    push_route_test_infection(&mut shard, &program, 7, klebsiella, 0, 0);
    push_route_test_infection(&mut shard, &program, 7, staph, 0, 0);
    mark_route_test_infection_septic(&mut shard, 7, e_coli, p7_e);
    // Person 8: exact non-sepsis threshold is still above EPS, so it
    // contributes to S05 but fails the strict S98 threshold.
    let p8_e = push_route_test_infection(&mut shard, &program, 8, e_coli, 0, 0);
    let non_sepsis_threshold = shard.mortality_program.infection_non_sepsis_minimum_level();
    assert!(non_sepsis_threshold > INFECTION_EPS);
    shard.infections[e_coli].level[p8_e] = non_sepsis_threshold;

    let sidecar_path = std::env::temp_dir().join(format!(
        "amr-f24b-production-{}-{}.csv",
        std::process::id(),
        timestep
    ));
    let sidecar_file = File::options()
        .write(true)
        .create_new(true)
        .open(&sidecar_path)
        .unwrap();
    shard
        .regional_resistance_exchange
        .enable_scoped_deaths(
            sidecar_file,
            ScopedDeathOutputIdentity::new(
                "b".repeat(40),
                "d".repeat(64),
                "123456".to_owned(),
                42,
                0,
            )
            .unwrap(),
        )
        .unwrap();

    // Hand-built records are now coherent with the production removal
    // stocks; every kill below uses the real pre-retirement route.
    shard.seed_infection_context_stocks();
    shard.daily_summary.begin_day(true);
    for (person, cause) in [
        (0, DEATH_CAUSE_SEPSIS),
        (1, DEATH_CAUSE_INFECTION_NON_SEPSIS),
        (2, DEATH_CAUSE_DRUG_TOXICITY),
        (3, DEATH_CAUSE_DRUG_TOXICITY),
        (4, DEATH_CAUSE_BACKGROUND),
        (5, DEATH_CAUSE_INFECTION_NON_SEPSIS),
        (6, DEATH_CAUSE_INFECTION_NON_SEPSIS),
        (7, DEATH_CAUSE_INFECTION_NON_SEPSIS),
        (8, DEATH_CAUSE_INFECTION_NON_SEPSIS),
    ] {
        shard.kill_person(person, timestep, cause);
    }
    let log = publish_daily_summary(&mut shard, timestep);
    shard.regional_resistance_exchange.commit(timestep);
    let sidecar_attestation = shard
        .regional_resistance_exchange
        .finish_scoped_deaths()
        .unwrap()
        .unwrap();
    let row = log.row(0).expect("one committed death-output row");

    assert_eq!(row.deaths_sepsis_model_scope(), 1);
    assert_eq!(row.deaths_infection_non_sepsis_model_scope(), 2);
    // R3 uses the same person-level contributor scope in both regional
    // planes: excluded-only and exact-threshold infection deaths add no
    // regional cell, while background/toxicity keep their broad counts.
    for (cause, expected) in [
        (DailyDeathCause::Background, 1),
        (DailyDeathCause::Sepsis, 1),
        (DailyDeathCause::InfectionNonSepsis, 2),
        (DailyDeathCause::DrugToxicity, 2),
    ] {
        assert_eq!(
            (0..6)
                .map(|region| row.regional_deaths(region, cause))
                .sum::<u64>(),
            expected
        );
        assert_eq!(
            (0..6)
                .flat_map(
                    |region| (0..5).map(move |age| row.regional_age_deaths(region, age, cause))
                )
                .sum::<u64>(),
            expected
        );
    }
    assert_eq!(sidecar_attestation.rows, 1);
    let sidecar = std::fs::read_to_string(&sidecar_path).unwrap();
    let mut sidecar_lines = sidecar.lines();
    let sidecar_header = sidecar_lines.next().unwrap().split(',').collect::<Vec<_>>();
    let sidecar_row = sidecar_lines.next().unwrap().split(',').collect::<Vec<_>>();
    let sidecar_value = |name: &str| {
        sidecar_row[sidecar_header
            .iter()
            .position(|field| *field == name)
            .unwrap()]
        .parse::<u64>()
        .unwrap()
    };
    assert_eq!(sidecar_value("scoped_deaths_sepsis_total"), 1);
    assert_eq!(sidecar_value("scoped_deaths_infection_non_sepsis_total"), 2);
    assert_eq!(
        sidecar_header
            .iter()
            .enumerate()
            .filter(|(_, name)| name.starts_with("scoped_deaths_")
                && name.contains("_age_")
                && !name.starts_with("scoped_deaths_age_"))
            .map(|(index, _)| sidecar_row[index].parse::<u64>().unwrap())
            .sum::<u64>(),
        3
    );
    std::fs::remove_file(sidecar_path).unwrap();
    let under_5 = row.deaths_under_5_by_bacteria();
    assert_eq!(under_5[e_coli], 2);
    assert_eq!(under_5[klebsiella], 1);
    assert_eq!(under_5[h_pylori], 1);
    assert_eq!(under_5[mdr_tb], 1);
    assert_eq!(under_5.iter().sum::<u64>(), 5);
    let over_65 = row.deaths_over_65_by_bacteria();
    assert_eq!(over_65[e_coli], 2);
    assert_eq!(over_65[klebsiella], 2);
    assert_eq!(over_65[staph], 1);
    assert_eq!(over_65[h_pylori], 1);
    assert_eq!(over_65.iter().sum::<u64>(), 6);
    let deaths = row.by_bacteria(DailyBacteriaCount::Deaths);
    assert_eq!(deaths[e_coli], 6);
    assert_eq!(deaths[klebsiella], 3);
    assert_eq!(deaths[staph], 1);
    assert_eq!(deaths[h_pylori], 2);
    assert_eq!(deaths[mdr_tb], 1);
    assert_eq!(deaths.iter().sum::<u64>(), 13);
}

#[test]
fn death_outputs_preserve_the_disabled_collection_fast_path() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    shard.seed_infection_context_stocks();
    shard.daily_summary.begin_day(false);
    shard.kill_person(0, 25_551, DEATH_CAUSE_INFECTION_NON_SEPSIS);
    assert!(!shard.daily_summary.enabled());
    assert_eq!(
        shard
            .regional_resistance_exchange
            .retained_scoped_death_u64_cells(),
        0
    );
    assert!(shard.person_infections.first_for_person(0).is_none());
}

#[test]
fn mixed_active_and_lingering_death_attributes_only_active_bacterium() {
    // A non-background infection death retires every physical record,
    // but Full output attributes it only to records whose level is
    // strictly above INFECTION_EPS at the observation boundary.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let person = (0..shard.people)
        .find(|&person| shard.treatments.current_mask(person) == 0)
        .expect("fixture requires a person with no current drug");
    let active_bacteria = 0usize;
    let exact_bacteria = 1usize;
    let below_bacteria = 2usize;
    let active = push_route_test_infection(&mut shard, &program, person, active_bacteria, 0, 0);
    let exact = push_route_test_infection(&mut shard, &program, person, exact_bacteria, 0, 0);
    let below = push_route_test_infection(&mut shard, &program, person, below_bacteria, 0, 0);
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let eps_predecessor = f64::from_bits(INFECTION_EPS.to_bits() - 1);
    shard.infections[exact_bacteria].level[exact] = eps_successor;
    shard.infections[exact_bacteria].baseline_change[exact] = INFECTION_EPS - eps_successor;
    shard.infections[below_bacteria].level[below] = eps_successor;
    shard.infections[below_bacteria].baseline_change[below] = eps_predecessor - eps_successor;
    shard.infections[active_bacteria].baseline_change[active] = 0.0;
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    // The route fixture inserted records directly. Seed its coherent
    // all-active stock state before the two production down-crossings,
    // just as construction does before the first rule.
    shard.seed_infection_context_stocks();
    shard.progress_infections(25_550, 0xD1A6_0017);
    assert_eq!(
        shard.infections[exact_bacteria].level[exact].to_bits(),
        INFECTION_EPS.to_bits()
    );
    assert_eq!(
        shard.infections[below_bacteria].level[below].to_bits(),
        eps_predecessor.to_bits()
    );
    assert_eq!(shard.active_infections_by_person[person], 3);
    assert_eq!(shard.active_above_eps_infections_by_person[person], 1);
    let active_profile = shard.infections[active_bacteria].profile[active];
    let exact_profile = shard.infections[exact_bacteria].profile[exact];
    let below_profile = shard.infections[below_bacteria].profile[below];
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(active_bacteria, active_profile),
        (1, 0)
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(exact_bacteria, exact_profile),
        (0, 1)
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(below_bacteria, below_profile),
        (0, 1)
    );

    let death_timestep = 25_551u64;
    shard.age_anchor_day = Some(death_timestep);
    shard.age_days_at_anchor_by_person[person] = 1_824;
    assert_eq!(
        age_at_delta(
            shard.age_days_at_anchor_by_person[person],
            shard.age_delta_at(death_timestep)
        ),
        1_825
    );
    shard.daily_summary.begin_day(true);
    shard.kill_person(person, death_timestep, DEATH_CAUSE_INFECTION_NON_SEPSIS);
    shard.daily_summary.finish_distinct_people();
    let log = publish_daily_summary(&mut shard, 1);
    let row = log.row(log.len() - 1).expect("one committed death row");
    assert_eq!(
        row.by_bacteria(DailyBacteriaCount::Deaths)[active_bacteria],
        1
    );
    assert_eq!(
        row.by_bacteria(DailyBacteriaCount::Deaths)[exact_bacteria],
        0
    );
    assert_eq!(
        row.by_bacteria(DailyBacteriaCount::Deaths)[below_bacteria],
        0
    );
    assert_eq!(
        row.by_bacteria(DailyBacteriaCount::Deaths)
            .iter()
            .sum::<u64>(),
        1,
        "one death is attributed only to the one active bacterium"
    );
    assert_eq!(row.deaths_under_5_by_bacteria()[active_bacteria], 1);
    assert_eq!(row.deaths_under_5_by_bacteria()[exact_bacteria], 0);
    assert_eq!(row.deaths_under_5_by_bacteria()[below_bacteria], 0);
    assert_eq!(row.deaths_under_5_by_bacteria().iter().sum::<u64>(), 1);
    assert_eq!(row.deaths_over_65_by_bacteria().iter().sum::<u64>(), 0);
    assert_eq!(shard.active_infections_by_person[person], 0);
    assert_eq!(shard.active_above_eps_infections_by_person[person], 0);
    assert!(shard.person_infections.first_for_person(person).is_none());
    assert!(shard
        .infections
        .iter()
        .all(|infection| infection.len() == 0));
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(active_bacteria, active_profile),
        (0, 0)
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(exact_bacteria, exact_profile),
        (0, 0)
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(below_bacteria, below_profile),
        (0, 0)
    );
}

#[test]
fn infection_context_death_and_clearance_remove_exactly_once() {
    // Death and clearance, with or without steady-state replacement,
    // must subtract each record's current contribution exactly once.
    // A record that never contributed must leave the count unchanged.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let mask = route_test_infection_resistant_mask(&mut shard, &program, bacteria);
    assert!(
        program.bacteria_initial_level()[bacteria] > INFECTION_EPS,
        "fixture expects an above-epsilon initial level"
    );

    // Person 0: above-epsilon resistant carrier, currently hospitalized.
    let rec0 = push_route_test_infection(&mut shard, &program, 0, bacteria, mask, 0);
    shard.infections[bacteria].level[rec0] = 0.5;
    insert_route_test_microbiome(&mut shard, &program, 0, bacteria, mask);
    shard.infections[bacteria].clinical_flags[rec0] |= INFECTION_CARRIER;
    assert!(shard.care_population.admit(0, 0));
    // Mirror the genotype-side hospitalized flip that
    // set_person_infection_hospitalized performs on a production
    // admission; the context stocks themselves are established by the
    // seeding below.
    let profile0 = shard.infections[bacteria].profile[rec0];
    shard
        .infection_genotypes
        .set_profile_hospitalized(bacteria, profile0, true);
    // Person 1: susceptible and then moved through the real production
    // active-to-retained crossing before death.
    let rec1 = push_route_test_infection(&mut shard, &program, 1, bacteria, 0, 0);
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let eps_predecessor = f64::from_bits(INFECTION_EPS.to_bits() - 1);
    shard.infections[bacteria].level[rec1] = eps_successor;
    // Person 2: above-epsilon susceptible, cleared with replacement.
    let rec2 = push_route_test_infection(&mut shard, &program, 2, bacteria, 0, 0);
    shard.infections[bacteria].level[rec2] = 0.5;
    // Person 3: above-epsilon susceptible, cleared without replacement.
    let rec3 = push_route_test_infection(&mut shard, &program, 3, bacteria, 0, 0);
    shard.infections[bacteria].level[rec3] = 0.5;
    for person in 0..people {
        shard
            .acquisition_population
            .set_infected(bacteria, person, true);
    }
    shard
        .acquisition_population
        .set_microbiome(bacteria, 0, true);
    let susceptible_profile = shard.infections[bacteria].profile[rec1];
    let susceptible_refs_before_cross = shard
        .infection_genotypes
        .active_and_retained_counts(bacteria, susceptible_profile);
    shard.clinically_infected_people = people;
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.seed_infection_context_stocks();
    shard.infections[bacteria].baseline_change[rec1] = eps_predecessor - eps_successor;
    shard.progress_infections(25_550, 0xD1A6_0013);
    assert_eq!(
        shard.infections[bacteria].level[rec1].to_bits(),
        eps_predecessor.to_bits(),
        "the death control must enter the retained band through production"
    );
    let susceptible_refs_after_cross = shard
        .infection_genotypes
        .active_and_retained_counts(bacteria, susceptible_profile);
    assert_eq!(
        susceptible_refs_after_cross.0 + 1,
        susceptible_refs_before_cross.0,
        "the down-cross releases exactly one active slab ownership"
    );
    assert_eq!(
        susceptible_refs_after_cross.1,
        susceptible_refs_before_cross.1 + 1,
        "the down-cross creates exactly one retained slab ownership"
    );
    shard.infections[bacteria].baseline_change[rec1] = 0.0;
    let log = commit_route_test_day(&mut shard, 0);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
        2
    );
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        1
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections,
            bacteria
        ),
        1
    );
    assert_published_context_matches_oracle(&shard, row);

    // Death removes the whole current contribution exactly once.
    shard.kill_person(0, 25_551, DEATH_CAUSE_BACKGROUND);
    let log = commit_route_test_day(&mut shard, 1);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::CarrierInfections, bacteria),
        0
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections,
            bacteria
        ),
        0
    );
    assert_eq!(
        row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
        2
    );
    assert_published_context_matches_oracle(&shard, row);

    // Death of a never-counted below-epsilon record changes nothing.
    shard.kill_person(1, 25_552, DEATH_CAUSE_BACKGROUND);
    let log = commit_route_test_day(&mut shard, 2);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
        2
    );
    assert_published_context_matches_oracle(&shard, row);

    // The direct death batches above invalidated treatment activity.
    // Production rebuilds this snapshot before infection progression.
    shard.treatments.rebuild_activity_snapshot();
    // Clearance with steady-state replacement: the replacement is
    // classified fresh and the count survives exactly once.
    let rec2_now = shard
        .person_infections
        .find_bacteria(2, bacteria)
        .expect("person 2 record")
        .record as usize;
    shard.infections[bacteria].baseline_change[rec2_now] = -2.0;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(25_553, 0x5EED);
    let log = commit_route_test_day(&mut shard, 3);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
        2,
        "clearance with replacement must not double-count or leak"
    );
    assert_published_context_matches_oracle(&shard, row);

    // Clearance without replacement removes the record's contribution.
    let rec2_replacement = shard
        .person_infections
        .find_bacteria(2, bacteria)
        .expect("person 2 replacement record")
        .record as usize;
    shard.infections[bacteria].baseline_change[rec2_replacement] = 0.0;
    let rec3_now = shard
        .person_infections
        .find_bacteria(3, bacteria)
        .expect("person 3 record")
        .record as usize;
    shard.infections[bacteria].baseline_change[rec3_now] = -2.0;
    shard.steady_state_clearance_replacement = false;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(25_554, 0x5EED);
    let log = commit_route_test_day(&mut shard, 4);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
        1,
        "the surviving replacement keeps exactly one contribution"
    );
    assert_published_context_matches_oracle(&shard, row);
}

#[test]
fn infection_context_hospital_acquired_integer_stock_tracks_exact_lifecycle() {
    // As in S67, accumulate exact integer numerators on the u16 grid.
    // Here membership follows the acquisition context. Compare the
    // hospital-acquired resistance sum with a fresh per-record scan after
    // activation, mask changes, below-EPS demotion, reactivation, death
    // and clearance. Each published value must use a single q/65535
    // conversion at the output boundary.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let mask = route_test_infection_resistant_mask(&mut shard, &program, bacteria);
    let first_id = shard
        .infection_genotypes
        .intern_canonical_mask(&program, bacteria, mask);
    let mut widened = None;
    for mechanism in 0..program.mechanism_count() {
        let candidate = mask | (1u64 << mechanism);
        if candidate == mask {
            continue;
        }
        let candidate_id = shard
            .infection_genotypes
            .intern_canonical_mask(&program, bacteria, candidate);
        if shard.infection_genotypes.profile(bacteria, candidate_id)
            != shard.infection_genotypes.profile(bacteria, first_id)
        {
            widened = Some(candidate);
            break;
        }
    }
    let widened = widened.expect("fixture needs a second distinct resistance mask");

    // Production-shaped hospital-acquired activation: the context-aware
    // genotype hook plus the ordinary slab/tracker/link bookkeeping.
    fn push_hospital_acquired(
        shard: &mut GenotypeShard,
        program: &V3ScientificProgram,
        person: usize,
        bacteria: usize,
        mask: u64,
    ) -> usize {
        let context = InfectionProfileContext {
            hospital_acquired: true,
            hospitalized: false,
        };
        let profile = shard
            .infection_genotypes
            .activate_mask_with_context(program, bacteria, mask, context);
        let record = shard.infections[bacteria].push(
            person as u32,
            0x5EED,
            mask,
            mask,
            profile,
            0,
            1.0,
            0.0,
            1.0,
            0,
            -30.0,
            0,
            true,
            mask != 0,
            false,
        );
        shard.infection_mechanism_tracker.activate(bacteria, mask);
        let link = shard.person_infections.insert(person, bacteria, record);
        shard.infections[bacteria].person_link[record] = link;
        shard.active_infections_by_person[person] += 1;
        shard.active_above_eps_infections_by_person[person] += 1;
        if program.included_in_clinical_population_summary(bacteria) {
            increment_person_count(
                &mut shard.active_clinical_infections_by_person[person],
                &mut shard.clinically_infected_people,
            );
        }
        let stored_positive = shard
            .infection_genotypes
            .profile_has_any_stored_positive(bacteria, profile);
        shard.current_state_infection_activated(
            person,
            bacteria,
            usize::from(0u8),
            stored_positive,
        );
        record
    }

    fn drive_resistance_commit(shard: &mut GenotypeShard, epoch: u64) {
        shard
            .infection_genotypes
            .collect_runtime_summary_into(&mut shard.infection_summary);
        shard
            .infection_mechanism_tracker
            .drain_into(&mut shard.infection_summary.mechanism_deltas);
        shard
            .microbiome_genotypes
            .collect_summary_into(&shard.program, &mut shard.microbiome_summary);
        shard
            .summary_exchange
            .publish(0, &shard.infection_summary, &shard.microbiome_summary);
        shard.summary_exchange.reduce(0);
        shard.summary_exchange.commit(epoch);
    }

    fn assert_exact(shard: &GenotypeShard, stage: &str) {
        let (_, _, _, _, _, _, scan, _) = shard.debug_infection_context_stocks();
        let maintained = shard
            .infection_genotypes
            .collect_summary()
            .hospital_acquired_sum_q_by_pair;
        assert_eq!(
            maintained, scan,
            "maintained numerator stock must equal the fresh scan exactly at {stage}"
        );
    }

    let mut stage_scans: Vec<Vec<u64>> = Vec::new();
    fn observe(
        shard: &mut GenotypeShard,
        epoch: u64,
        stage: &str,
        stage_scans: &mut Vec<Vec<u64>>,
    ) {
        assert_exact(shard, stage);
        let (_, _, _, _, _, _, scan, _) = shard.debug_infection_context_stocks();
        stage_scans.push(scan);
        drive_resistance_commit(shard, epoch);
    }

    let rec0 = push_hospital_acquired(&mut shard, &program, 0, bacteria, mask);
    let _rec1 = push_hospital_acquired(&mut shard, &program, 1, bacteria, mask);
    // A community-acquired resistant control must never enter this plane.
    let control = push_route_test_infection(&mut shard, &program, 2, bacteria, mask, 0);
    shard.infections[bacteria].level[control] = 0.5;
    shard.clinically_infected_people = people;
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.seed_infection_context_stocks();
    shard.summary_exchange.prepare_log(7);
    observe(&mut shard, 0, "activation", &mut stage_scans);

    // Two production-shaped mask transitions in both directions.
    let context = InfectionProfileContext {
        hospital_acquired: true,
        hospitalized: false,
    };
    let old_profile = shard.infections[bacteria].profile[rec0];
    let next_profile = shard.infection_genotypes.transition_mask_with_context(
        &program,
        bacteria,
        old_profile,
        widened,
        true,
        context,
    );
    shard.infections[bacteria].profile[rec0] = next_profile;
    shard.infections[bacteria].any_mask[rec0] = widened;
    shard
        .infection_mechanism_tracker
        .transition(bacteria, mask, widened);
    observe(&mut shard, 1, "raise transition", &mut stage_scans);
    let raised_profile = shard.infections[bacteria].profile[rec0];
    let back_profile = shard.infection_genotypes.transition_mask_with_context(
        &program,
        bacteria,
        raised_profile,
        mask,
        true,
        context,
    );
    shard.infections[bacteria].profile[rec0] = back_profile;
    shard.infections[bacteria].any_mask[rec0] = mask;
    shard
        .infection_mechanism_tracker
        .transition(bacteria, widened, mask);
    observe(&mut shard, 2, "return transition", &mut stage_scans);

    // Below-EPS demotion through production progression, then the
    // up-cross reactivation with the current mask and context.
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let eps_predecessor = f64::from_bits(INFECTION_EPS.to_bits() - 1);
    shard.infections[bacteria].level[rec0] = eps_successor;
    shard.infections[bacteria].baseline_change[rec0] = eps_predecessor - eps_successor;
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_550, 0xD1A6_0013);
    assert_eq!(
        shard.infections[bacteria].level[rec0].to_bits(),
        eps_predecessor.to_bits(),
        "the demotion control must enter the retained band through production"
    );
    shard.infections[bacteria].baseline_change[rec0] = 0.0;
    observe(&mut shard, 3, "below-EPS demotion", &mut stage_scans);
    shard.infections[bacteria].baseline_change[rec0] = 1.0;
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_551, 0xD1A6_0014);
    assert!(shard.infections[bacteria].level[rec0] > INFECTION_EPS);
    shard.infections[bacteria].baseline_change[rec0] = 0.0;
    observe(&mut shard, 4, "up-cross reactivation", &mut stage_scans);

    // Death removes the record's contribution exactly once.
    shard.kill_person(1, 25_552, DEATH_CAUSE_BACKGROUND);
    observe(&mut shard, 5, "death", &mut stage_scans);

    // Clearance with steady-state replacement keeps the plane exact.
    let rec0_now = shard
        .person_infections
        .find_bacteria(0, bacteria)
        .expect("person 0 record")
        .record as usize;
    shard.infections[bacteria].baseline_change[rec0_now] = -2.0;
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_553, 0xD1A6_0015);
    observe(
        &mut shard,
        6,
        "clearance with replacement",
        &mut stage_scans,
    );

    let (_, _, _, _, _, _, final_scan, _) = shard.debug_infection_context_stocks();
    assert_eq!(
        shard
            .infection_genotypes
            .collect_summary()
            .hospital_acquired_sum_q_by_pair,
        final_scan,
        "the maintained numerator stock must equal the fresh scan after the full lifecycle"
    );
    let log = shard.summary_exchange.take_log();
    let stages = [
        "activation",
        "raise transition",
        "return transition",
        "below-EPS demotion",
        "up-cross reactivation",
        "death",
        "clearance with replacement",
    ];
    assert_eq!(log.len(), stages.len());
    for (index, stage) in stages.iter().enumerate() {
        let row = log.row(index).unwrap();
        for (pair, &published) in row.hospital_acquired_sum_by_pair().iter().enumerate() {
            assert!(
                published.is_finite() && published >= 0.0,
                "published hospital-acquired sum must be finite and nonnegative at pair {pair} ({stage})"
            );
            assert_eq!(
                published.to_bits(),
                (stage_scans[index][pair] as f64 / u16::MAX as f64).to_bits(),
                "published value must be the single-boundary conversion at pair {pair} ({stage})"
            );
        }
    }
}

#[test]
fn hospital_acquired_numerator_stock_is_exact_across_owner_partitions() {
    // Distribute one fixed set of numerators per pair across 1, 2 and
    // 4 publishers. As in the S67 drain, each publisher sends at most one
    // net delta per pair. Every layout must produce the same exact
    // acquisition-context sum and identical bits after one conversion.
    // A dropped or duplicated contribution changes the sum.
    let pair_count = 5usize;
    let logical: Vec<Vec<i64>> = (0..pair_count)
        .map(|pair| vec![1 + pair as i64, 7 + pair as i64, 3, 2 * pair as i64 + 5])
        .collect();
    let expected: Vec<u64> = logical
        .iter()
        .map(|members| members.iter().map(|&q| q as u64).sum::<u64>())
        .collect();
    let mut reference_global: Option<Vec<u64>> = None;
    let mut reference_row: Option<Vec<u64>> = None;
    for workers in [1usize, 2, 4] {
        let exchange = SummaryExchange::new(
            workers, 1, pair_count, 0, false, true, true, true, false, false,
        );
        exchange.prepare_log(1);
        for worker_id in 0..workers {
            let mut infection = ResistanceGenotypeSummary::new(1, pair_count);
            let microbiome = ResistanceGenotypeSummary::new(1, pair_count);
            for pair in 0..pair_count {
                let netted: i64 = logical[pair]
                    .iter()
                    .enumerate()
                    .filter(|(index, _)| index % workers == worker_id)
                    .map(|(_, &q)| q)
                    .sum();
                if netted != 0 {
                    infection.context_deltas.push(ResistanceContextDelta {
                        pair: pair as u32,
                        hospital_acquired_sum_q: netted,
                        hospitalized_positive: 0,
                        hospitalized_sum_q: 0,
                    });
                }
            }
            exchange.publish(worker_id, &infection, &microbiome);
        }
        for worker_id in 0..workers {
            exchange.reduce(worker_id);
        }
        exchange.commit(41);
        let log = exchange.take_log();
        let row = log.row(0).unwrap();
        let global: Vec<u64> = (0..pair_count)
            .map(|pair| unsafe { *exchange.global_hospital_acquired_sum_q[pair].get() })
            .collect();
        let published: Vec<u64> = row
            .hospital_acquired_sum_by_pair()
            .iter()
            .map(|value| value.to_bits())
            .collect();
        assert_eq!(
            global, expected,
            "the fixed multiset must total exactly across {workers} owner layouts"
        );
        if let Some(reference) = &reference_global {
            assert_eq!(
                &global, reference,
                "owner layouts must not drop or duplicate a contribution ({workers} workers)"
            );
            assert_eq!(
                &published,
                reference_row.as_ref().unwrap(),
                "published row bits must be identical across owner layouts ({workers} workers)"
            );
        } else {
            reference_global = Some(global.clone());
            reference_row = Some(published.clone());
        }
        for pair in 0..pair_count {
            assert_eq!(
                published[pair],
                (expected[pair] as f64 / u16::MAX as f64).to_bits(),
                "identical single-boundary conversion across {workers} layouts"
            );
        }
    }
}

#[test]
fn hospital_acquired_integer_route_exact_zero_where_signed_f64_telescopes_negative() {
    // The retired signed-f64 route accumulated +a, +(b-a), +(c-b), -c on
    // u16-grid reload values; that telescoping can round to a tiny
    // negative residue when the true stock is exactly zero. Find a
    // deterministic grid witness, prove the signed-f64 residue is
    // negative, and prove the integer numerator route is exact zero
    // through the same logical sequence.
    let scale = u16::MAX as f64;
    let mut witness = None;
    'outer: for q1 in (40_000u32..41_000).step_by(37) {
        for q2 in (1_000u32..2_000).step_by(29) {
            for q3 in (20_000u32..21_000).step_by(31) {
                let a = f64::from(q1) / scale;
                let b = f64::from(q2) / scale;
                let c = f64::from(q3) / scale;
                let residue = (a + (b - a) + (c - b)) - c;
                if residue < 0.0 {
                    witness = Some((q1, q2, q3, residue));
                    break 'outer;
                }
            }
        }
    }
    let (q1, q2, q3, residue) =
        witness.expect("a negative signed-f64 telescoping witness must exist on the grid");
    assert!(
        residue < 0.0 && residue > -1e-12,
        "the witness is a small negative cancellation residue: {residue}"
    );

    let pair_count = 1usize;
    let exchange = SummaryExchange::new(
        2usize, 1, pair_count, 0, false, true, true, true, false, false,
    );
    exchange.prepare_log(1);
    let sequence = [
        i64::from(q1 as u16),
        i64::from(q2 as u16) - i64::from(q1 as u16),
        i64::from(q3 as u16) - i64::from(q2 as u16),
        -i64::from(q3 as u16),
    ];
    let mut first = ResistanceGenotypeSummary::new(1, pair_count);
    let mut second = ResistanceGenotypeSummary::new(1, pair_count);
    let microbiome = ResistanceGenotypeSummary::new(1, pair_count);
    first.context_deltas.push(ResistanceContextDelta {
        pair: 0,
        hospital_acquired_sum_q: sequence[0] + sequence[1],
        hospitalized_positive: 0,
        hospitalized_sum_q: 0,
    });
    second.context_deltas.push(ResistanceContextDelta {
        pair: 0,
        hospital_acquired_sum_q: sequence[2] + sequence[3],
        hospitalized_positive: 0,
        hospitalized_sum_q: 0,
    });
    exchange.publish(0, &first, &microbiome);
    exchange.publish(1, &second, &microbiome);
    exchange.reduce(0);
    exchange.reduce(1);
    exchange.commit(9);
    let log = exchange.take_log();
    let row = log.row(0).unwrap();
    assert_eq!(
        unsafe { *exchange.global_hospital_acquired_sum_q[0].get() },
        0,
        "the integer route nets to exact zero where the f64 route left {residue}"
    );
    assert_eq!(
        row.hospital_acquired_sum_by_pair()[0].to_bits(),
        0.0f64.to_bits(),
        "the published value is exactly zero where the f64 route left {residue}"
    );
}

#[test]
fn s01_and_s24_share_strict_above_eps_total() {
    // Official `13e99a3` increments S01 and the S24 planes only when
    // `level > INFECTION_EPS`. Both complement sums must equal S01 for
    // each bacterium. Raw slab occupancy is a separate diagnostic.
    let people = 3usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let below = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    let exact = push_route_test_infection(&mut shard, &program, 1, bacteria, 0, 0);
    let above = push_route_test_infection(&mut shard, &program, 2, bacteria, 0, 0);
    shard.infections[bacteria].level[below] = 0.0005;
    shard.infections[bacteria].level[exact] = INFECTION_EPS;
    shard.infections[bacteria].level[above] = 0.0015;
    shard.seed_infection_context_stocks();

    let publish_s01 = |shard: &mut GenotypeShard, epoch: u64| {
        shard.daily_summary.begin_day(true);
        shard.daily_summary_exchange.publish(
            0,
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
        shard.daily_summary_exchange.reduce(0);
        shard.daily_summary_exchange.commit(epoch);
        let log = shard.daily_summary_exchange.take_log();
        let row = log.row(0).unwrap();
        row.by_bacteria(DailyBacteriaCount::Infections)[bacteria]
    };
    assert_eq!(
        shard.infections[bacteria].len(),
        3,
        "raw slab occupancy stays the diagnostic three"
    );
    assert_eq!(
        publish_s01(&mut shard, 0),
        1,
        "S01 counts only the strictly-above-epsilon record"
    );
    let context = shard.daily_summary_exchange.take_infection_context_log();
    let crow = context.row(0).unwrap();
    assert_eq!(
        crow.count(DailyInfectionContextField::CarrierInfections, bacteria)
            + crow.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
        1,
        "carrier plus non-carrier must equal S01"
    );
    assert_eq!(
        crow.count(
            DailyInfectionContextField::CurrentlyHospitalizedInfections,
            bacteria
        ) + crow.count(
            DailyInfectionContextField::CurrentlyCommunityInfections,
            bacteria
        ),
        1,
        "hospital plus community must equal S01"
    );

    // Down- and up-crossings through the real progression path move S01.
    shard.infections[bacteria].baseline_change[above] = -0.001;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(0, 0x5EED);
    assert!(shard.infections[bacteria].level[above] > 0.0001);
    assert!(shard.infections[bacteria].level[above] <= INFECTION_EPS);
    assert_eq!(
        publish_s01(&mut shard, 1),
        0,
        "the down-crossed record leaves S01"
    );
    shard.infections[bacteria].baseline_change[above] = 0.001;
    shard.daily_summary.begin_day(true);
    shard.progress_infections(1, 0x5EED);
    assert!(shard.infections[bacteria].level[above] > INFECTION_EPS);
    assert_eq!(
        publish_s01(&mut shard, 2),
        1,
        "the up-crossed record returns to S01"
    );

    // The same projection works when the S24 detail log is disabled.
    let (mut shard, program) = route_test_shard_with_infection_context(people, false, false);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let below = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    let exact = push_route_test_infection(&mut shard, &program, 1, bacteria, 0, 0);
    let above = push_route_test_infection(&mut shard, &program, 2, bacteria, 0, 0);
    shard.infections[bacteria].level[below] = 0.0005;
    shard.infections[bacteria].level[exact] = INFECTION_EPS;
    shard.infections[bacteria].level[above] = 0.0015;
    shard.seed_infection_context_stocks();
    assert_eq!(
        publish_s01(&mut shard, 0),
        1,
        "S01 is projected even with S24 detail collection disabled"
    );
    assert!(
        shard
            .daily_summary_exchange
            .take_infection_context_log()
            .is_empty(),
        "no S24 detail rows are persisted when collection is disabled"
    );
}

#[test]
fn microbiome_resistant_counts_follow_pre_publication_transitions() {
    // S18 publishes the incrementally maintained resistant-record count.
    // Check changes in both directions between observations, including
    // removal of a resistant record.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.microbiome_genotypes = CanonicalMicrobiomeGenotypeTable::new(&program);
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = route_test_bacteria_idx("enterobacter_cloacae");
    let mask = route_test_microbiome_resistant_mask(&program, bacteria)
        .expect("fixture needs a resistance-capable E. cloacae mechanism");
    insert_route_test_microbiome(&mut shard, &program, 0, bacteria, 0);
    shard
        .acquisition_population
        .set_microbiome(bacteria, 0, true);

    let published = |shard: &mut GenotypeShard, epoch: u64| {
        shard.daily_summary.begin_day(true);
        shard.finish_daily_summary(epoch);
        shard.daily_summary_exchange.publish(
            0,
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
        shard.daily_summary_exchange.reduce(0);
        shard.daily_summary_exchange.commit(epoch);
        let log = shard.daily_summary_exchange.take_log();
        log.row(0)
            .unwrap()
            .by_bacteria(DailyBacteriaCount::MicrobiomeResistantPresence)[bacteria]
    };
    assert_eq!(
        published(&mut shard, 0),
        0,
        "present but susceptible counts zero"
    );
    let transition = |shard: &mut GenotypeShard, new_mask: u64| {
        let (old_mask, old_profile) = shard.microbiomes.mask_profile(0, bacteria);
        let new_profile = shard.microbiome_genotypes.transition_canonical_mask(
            &program,
            bacteria,
            old_profile,
            old_mask,
            new_mask,
        );
        shard
            .microbiomes
            .set_mask_profile(0, bacteria, new_mask, new_profile);
    };
    // Susceptible to resistant between observation points.
    transition(&mut shard, mask);
    assert_eq!(
        published(&mut shard, 1),
        1,
        "resistant transition counts one"
    );
    // Resistant to susceptible.
    transition(&mut shard, 0);
    assert_eq!(
        published(&mut shard, 2),
        0,
        "susceptible transition returns to zero"
    );
    // Susceptible to resistant to removal.
    transition(&mut shard, mask);
    assert_eq!(published(&mut shard, 3), 1);
    shard.remove_microbiome_record(0, bacteria);
    assert_eq!(published(&mut shard, 4), 0, "removal clears the count");
}

#[test]
fn canonical_microbiome_resistance_survives_v1_f16_projection() {
    // Each reachable positive canonical microbiome resistance value must
    // survive the official v1 f16 store and load. Otherwise the engines
    // could disagree on the S18 any-positive predicate.
    let program = V3ScientificProgram::from_default_store();
    let (_, _, values) = program.canonical_microbiome_resistance_lookup();
    let mut positive = 0usize;
    for &value in values {
        if value > 0.0 {
            positive += 1;
            assert!(
                half::f16::from_f64(value).to_f64() > 0.0,
                "positive canonical microbiome resistance {value} must survive \
                 the v1 f16 storage/load projection"
            );
        }
    }
    assert!(positive > 0, "fixture needs positive canonical values");
}

#[test]
fn infection_context_resistance_emerges_through_hgt_and_activity_hooks() {
    // Check that S24 tracks false→true resistance through both a forced
    // HGT commit and the apply_activity compartment transfer. Seeding
    // alone would miss a broken transition hook.
    let people = 2usize;
    let (mut shard, program) = route_test_shard(people);
    shard.deferred_carrier_reconciliation = false;
    shard.native_carrier_reconciliation = false;
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let mask = route_test_infection_resistant_mask(&mut shard, &program, bacteria);

    // Person 0: susceptible above-epsilon record, raised via HGT commit.
    let hgt_record = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    shard.infections[bacteria].level[hgt_record] = 0.5;
    // Person 1: susceptible above-epsilon record with a resistant carrier
    // microbiome, raised via the apply_activity compartment transfer.
    let activity_record = push_route_test_infection(&mut shard, &program, 1, bacteria, 0, 0);
    shard.infections[bacteria].level[activity_record] = 0.5;
    insert_route_test_microbiome(&mut shard, &program, 1, bacteria, mask);
    shard
        .acquisition_population
        .set_microbiome(bacteria, 1, true);
    shard.infections[bacteria].clinical_flags[activity_record] |= INFECTION_CARRIER;
    shard.seed_infection_context_stocks();

    let mut recipient = shard
        .hgt_bacteria_state(0, bacteria)
        .expect("fixture infection must be visible to the HGT recipient path");
    recipient.added_mask = mask;
    shard.hgt_state_scratch.clear();
    shard.hgt_state_scratch.push(recipient);
    shard.commit_hgt_transfers(0);
    assert_ne!(
        shard.infections[bacteria].clinical_flags[hgt_record] & INFECTION_ANY_RESISTANCE,
        0
    );
    let log = commit_route_test_day(&mut shard, 0);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantNonCarrierInfections,
            bacteria
        ),
        1,
        "the HGT hook must move the record into the resistant planes"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCarrierInfections,
            bacteria
        ),
        0
    );
    assert_published_context_matches_oracle(&shard, row);

    // Find a seed that triggers the per-day compartment-transfer draw,
    // mirroring the draw formula in apply_activity.
    let transfer_probability = shard
        .resistance_program
        .compartment_transfer_probability()
        .clamp(0.0, 1.0);
    assert!(transfer_probability > 0.0);
    let timestep = 30_000u64;
    let global_start = shard.global_start;
    let transfer_seed = (0u64..2_000_000)
        .find(|&candidate| {
            let draw = splitmix64(
                candidate
                    ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ ((global_start + 1) as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0x243F_6A88_85A3_08D3,
            );
            unit_f64(draw) < transfer_probability
        })
        .expect("fixture could not find a transfer-triggering seed");
    shard.apply_activity(timestep, transfer_seed);
    assert_ne!(
        shard.infections[bacteria].clinical_flags[activity_record] & INFECTION_ANY_RESISTANCE,
        0,
        "the compartment transfer must raise the record's resistance"
    );
    let log = commit_route_test_day(&mut shard, 1);
    let row = log.row(0).unwrap();
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantCarrierInfections,
            bacteria
        ),
        1,
        "the activity hook must move the carrier record into the resistant planes"
    );
    assert_eq!(
        row.count(
            DailyInfectionContextField::ResistantNonCarrierInfections,
            bacteria
        ),
        1
    );
    assert_published_context_matches_oracle(&shard, row);
}

#[test]
fn fresh_infection_reversion_runs_at_d18_before_hgt_and_next_day_profile_observation() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);

    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let eligible = program.host_eligible_mechanism_mask(bacteria);
    assert_ne!(eligible, 0, "fixture needs a host-eligible mechanism");
    let mechanism = eligible.trailing_zeros() as usize;
    let mask = 1u64 << mechanism;
    Arc::make_mut(&mut shard.resistance_program)
        .force_single_infection_reversion_for_test(mechanism);

    let timestep = 30_000u64;
    let seed = 0xD16D_18D1_9D01_D23Du64;
    let record = push_route_test_infection(
        &mut shard,
        &program,
        0,
        bacteria,
        mask,
        (timestep + 1) as u32,
    );

    let (_, d16_evaluations, deferred_records, _, _) = shard.apply_activity(timestep, seed);
    assert_eq!(deferred_records, 1);
    assert_eq!(d16_evaluations, 0);
    assert_eq!(
        shard.infections[bacteria].majority_mask[record], mask,
        "the fresh record must remain outside the D16 activity transition"
    );

    let d18 = shard.progress_infections(timestep, seed);
    assert_eq!(d18.mechanism_evaluations, 1);
    assert_eq!(
        shard.infections[bacteria].any_mask[record], mask,
        "fitness-cost reversion demotes majority status without erasing \
         minority mechanism carriage"
    );
    assert_eq!(
        shard.infections[bacteria].majority_mask[record], 0,
        "the fresh record must still receive its same-day D18 reversion"
    );

    let hgt_state = shard
        .hgt_bacteria_state(0, bacteria)
        .expect("the resident infection must be visible at D19");
    assert_eq!(hgt_state.infection_mask, mask);
    assert_eq!(
        hgt_state.majority_mask, 0,
        "D19 must observe the post-D18 minority state"
    );

    shard.capture_pre_rule_profile_observations();
    assert_eq!(shard.pre_rule_profile_observations.len(), 1);
    assert_eq!(
        shard.pre_rule_profile_observations[0].mask, 0,
        "the next D01 profile journal must observe the post-D18 majority mask"
    );
}

// An activity-eligible record must retain an unselected majority bit
// through D16 and demote it only at D18. Recompute with the event
// seed from the shared helper to check that both stages use the same
// keyed formula.
#[test]
fn existing_unselected_majority_survives_d16_and_demotes_at_d18() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);

    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let eligible = program.host_eligible_mechanism_mask(bacteria);
    assert_ne!(eligible, 0, "fixture needs a host-eligible mechanism");
    let mechanism = eligible.trailing_zeros() as usize;
    let mask = 1u64 << mechanism;
    Arc::make_mut(&mut shard.resistance_program)
        .force_single_infection_reversion_for_test(mechanism);

    let timestep = 30_000u64;
    let seed = 0xD16D_18D1_9D01_D23Du64;
    let record =
        push_route_test_infection(&mut shard, &program, 0, bacteria, mask, timestep as u32);

    // D16 must not prematurely demote: the unselected existing majority
    // bit is outside the activity transition after the split.
    let (_, _, deferred_records, _, _) = shard.apply_activity(timestep, seed);
    assert_eq!(deferred_records, 0);
    assert_eq!(
        shard.infections[bacteria].majority_mask[record], mask,
        "an unselected existing majority bit must not be prematurely demoted at D16"
    );

    // D18 demotes it, preserving the any/minority mask.
    let d18 = shard.progress_infections(timestep, seed);
    assert_eq!(d18.mechanism_evaluations, 1);
    assert_eq!(
        shard.infections[bacteria].any_mask[record], mask,
        "reversion must preserve minority carriage"
    );
    assert_eq!(
        shard.infections[bacteria].majority_mask[record], 0,
        "the unselected existing majority bit must demote at D18"
    );

    // Shared keyed seeding: recomputing the D18 operation with the event
    // seed from the same helper reproduces the applied result exactly.
    // BL-03R: mirror the production D18 gate derivation (the
    // site-pressure mask). This test person carries no treatment
    // exposures, so the mask is empty exactly as before.
    let site_pressure_drugs = site_pressure_drug_mask(
        &shard.resistance_program,
        &program,
        bacteria,
        0,
        shard.treatment_program.initial_levels(),
        shard
            .treatments
            .activity_exposures_for_person(0)
            .iter()
            .filter(|exposure| exposure.level > 0.0)
            .map(|exposure| (exposure.drug as usize, exposure.level)),
    );
    let recomputed = shard.resistance_program.infection_reversion_transition(
        bacteria,
        mask,
        mask,
        site_pressure_drugs,
        shard.care_population.is_hospitalized(0),
        infection_resistance_event_seed(seed, timestep, 0, bacteria),
    );
    assert_eq!(
        recomputed.majority_mask, 0,
        "the helper-derived event seed must reproduce the applied D18 result"
    );
    assert_eq!(recomputed.evaluations, 1);
}

// Publication must filter each infection majority mask for host
// eligibility before the reservoir classifies present mechanisms
// and resistance or computes annual peak and ratchet counts.
#[test]
fn profile_observations_publish_host_sanitized_masks_to_the_reservoir() {
    let people = 1_024usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );

    let escherichia_coli = route_test_bacteria_idx("escherichia_coli");
    let omp_k35_36 = route_test_mechanism_idx(ResistanceMechanism::PorinLossOmpk35_36);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let host_mask = program.host_eligible_mechanism_mask(escherichia_coli);
    let invalid_bit = 1u64 << omp_k35_36;
    let eligible_bit = 1u64 << ctx_m;
    assert_eq!(
        host_mask & invalid_bit,
        0,
        "fixture needs a known-but-host-ineligible bit"
    );
    assert_ne!(
        host_mask & eligible_bit,
        0,
        "fixture needs a host-eligible bit"
    );

    // Official `64d921a`: the annual peak update requires at least 100
    // retained profiles in ONE region's community slot (evidence is
    // never pooled across regions); park one record on each of the
    // first 120 non-hospitalized people of a single region so every
    // observation lands in that region's community slot.
    let mut community_by_region: [Vec<usize>; 7] = Default::default();
    for person in 0..people {
        let context = shard.acquisition_population.context(person);
        if !context.in_hospital {
            community_by_region[context.region as usize].push(person);
        }
    }
    let community_people = community_by_region
        .into_iter()
        .max_by_key(|members| members.len())
        .expect("fixture needs a populated community region")
        .into_iter()
        .take(120)
        .collect::<Vec<_>>();
    assert_eq!(
        community_people.len(),
        120,
        "fixture needs 120 non-hospitalized people in one region"
    );
    for &person in &community_people {
        push_route_test_infection(
            &mut shard,
            &program,
            person,
            escherichia_coli,
            invalid_bit | eligible_bit,
            0,
        );
    }

    // The publication route itself must strip the invalid bit and keep the
    // eligible one.
    let observations = shard.profile_observations().collect::<Vec<_>>();
    assert_eq!(observations.len(), community_people.len());
    for observation in &observations {
        assert_eq!(observation.bacteria as usize, escherichia_coli);
        assert!(!observation.hospital);
        assert_eq!(
            observation.mask, eligible_bit,
            "published observation must be host-sanitized"
        );
    }

    // Drive the same prepare/merge/peak sequence the epoch runs.
    // SAFETY: this test thread is the unique logical owner of worker 0
    // for this fixture exchange phase; the single thread sequences the
    // whole phase, so no concurrent phase exists for the fixture's
    // lifetime.
    shard.capture_pre_rule_profile_observations();
    unsafe {
        shard.prepare_profile_reservoir(0x5EED_5EED_5EED_5EED);
    }
    shard.profile_exchange.reset_merge_cursor();
    // SAFETY: same ownership contract.
    unsafe {
        shard
            .profile_exchange
            .merge_worker(0, 1.0, 1.0, 0x5EED_5EED_5EED_5EED, true);
    }
    // SAFETY: quiescent fixture exchange on this thread; the single
    // thread sequences the whole phase, so this call is the sole writer
    // with barred readers (contract on `update_peak_marginal_prevalences`).
    unsafe {
        shard.profile_exchange.update_peak_marginal_prevalences();
    }

    assert!(
        !shard
            .profile_exchange
            .mechanism_has_emerged_globally(escherichia_coli, omp_k35_36),
        "reservoir present-mechanisms must never see the host-ineligible bit"
    );
    assert!(
        shard
            .profile_exchange
            .mechanism_has_emerged_globally(escherichia_coli, ctx_m),
        "reservoir present-mechanisms must keep the host-eligible bit"
    );

    let mut community_regions = community_people
        .iter()
        .map(|&person| shard.acquisition_population.context(person).region as usize)
        .collect::<Vec<_>>();
    community_regions.sort_unstable();
    community_regions.dedup();
    assert_eq!(
        community_regions.len(),
        1,
        "the fixture parks every observation in one region"
    );
    // Official `64d921a`: the peak is regional and per-slot thresholded.
    // Every region with at least 100 community profiles must keep the
    // host-eligible bit and never the ineligible one; under-threshold
    // regions hold the 0.0 initialization value.
    let mut saw_qualifying_region = false;
    for &region in &community_regions {
        let count = shard
            .profile_exchange
            .slot_profile_count(region, escherichia_coli, false);
        // SAFETY: the fixture shard is quiescent on this test thread.
        if count >= 100 {
            saw_qualifying_region = true;
            assert!(
                unsafe {
                    shard.profile_exchange.peak_mechanism_prevalence(
                        region,
                        escherichia_coli,
                        ctx_m,
                    )
                } > 0.0,
                "region {region}: annual peak must keep the host-eligible bit"
            );
        }
        assert_eq!(
            unsafe {
                shard.profile_exchange.peak_mechanism_prevalence(
                    region,
                    escherichia_coli,
                    omp_k35_36,
                )
            },
            0.0,
            "region {region}: annual peak must never see the host-ineligible bit"
        );
    }
    assert!(
        saw_qualifying_region,
        "the fixture needs at least one region at the official evidence threshold"
    );

    // Sampling the community stratum can only ever return the sanitized mask.
    for &region in &community_regions {
        for draw in 0..16u64 {
            let sampled = shard.profile_exchange.sample_profile(
                region,
                escherichia_coli,
                false,
                draw.wrapping_mul(0x9E37_79B9_7F4A_7C15),
            );
            assert_eq!(sampled, Some(eligible_bit));
        }
    }
}

#[test]
fn pre_rule_profile_journal_freezes_payload_context_and_multiplicity() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let eligible = program.host_eligible_mechanism_mask(bacteria);
    let first_mechanism = eligible.trailing_zeros() as usize;
    let remaining = eligible & !(1u64 << first_mechanism);
    assert_ne!(remaining, 0, "fixture needs two host-eligible mechanisms");
    let second_mechanism = remaining.trailing_zeros() as usize;
    let mask_a = 1u64 << first_mechanism;
    let mask_b = 1u64 << second_mechanism;

    let context_a = AcquisitionPersonContext::new(1, 0, false);
    let context_zero = AcquisitionPersonContext::new(2, 0, true);
    shard.acquisition_population.update_context_and_disruption(
        0,
        context_a,
        0.0,
        &shard.acquisition_envelopes,
    );
    shard.acquisition_population.update_context_and_disruption(
        1,
        context_zero,
        0.0,
        &shard.acquisition_envelopes,
    );
    shard.acquisition_population.update_context_and_disruption(
        2,
        context_a,
        0.0,
        &shard.acquisition_envelopes,
    );
    let record_a = push_route_test_infection(&mut shard, &program, 0, bacteria, mask_a, 0);
    let record_zero = push_route_test_infection(&mut shard, &program, 1, bacteria, 0, 0);
    push_route_test_infection(&mut shard, &program, 2, bacteria, mask_a, 0);

    shard.capture_pre_rule_profile_observations();
    let frozen = shard.pre_rule_profile_observations.clone();
    assert_eq!(
        frozen,
        [
            ProfileObservation {
                region: context_a.region,
                bacteria: bacteria as u8,
                hospital: context_a.in_hospital,
                mask: mask_a,
            },
            ProfileObservation {
                region: context_zero.region,
                bacteria: bacteria as u8,
                hospital: context_zero.in_hospital,
                mask: 0,
            },
            ProfileObservation {
                region: context_a.region,
                bacteria: bacteria as u8,
                hospital: context_a.in_hospital,
                mask: mask_a,
            },
        ],
        "the pre-rule journal must retain majority masks, susceptible mask zero, \
         exact duplicate multiplicity, and the original region/care strata"
    );

    // Mutate every live input after D01: change the first profile and
    // stratum, demote the second record, and add a new same-day record.
    // D23 must still consume only the frozen D01 observations.
    shard.infections[bacteria].majority_mask[record_a] = mask_b;
    shard.infections[bacteria].level[record_zero] = INFECTION_EPS;
    let changed_context = AcquisitionPersonContext::new(3, 0, true);
    shard.acquisition_population.update_context_and_disruption(
        0,
        changed_context,
        0.0,
        &shard.acquisition_envelopes,
    );
    push_route_test_infection(&mut shard, &program, 3, bacteria, mask_b, 0);
    assert_ne!(
        shard.profile_observations().collect::<Vec<_>>(),
        frozen,
        "the fixture must materially change the live end-of-day observation set"
    );

    // SAFETY: this single test thread owns the only worker scratch and
    // sequences prepare and merge with no concurrent phase.
    unsafe {
        shard.prepare_profile_reservoir(0xD01D_23D0_1D23_D01D);
    }
    shard.profile_exchange.reset_merge_cursor();
    // SAFETY: same quiescent single-owner fixture.
    unsafe {
        shard
            .profile_exchange
            .merge_worker(0, 1.0, 1.0, 0xD01D_23D0_1D23_D01D, true);
    }
    assert_eq!(
        shard.profile_exchange.sample_profile(
            context_a.region as usize,
            bacteria,
            context_a.in_hospital,
            0,
        ),
        Some(mask_a),
        "publication must use the frozen pre-rule profile and stratum"
    );
    assert_eq!(
        shard.profile_exchange.slot_profile_count(
            context_a.region as usize,
            bacteria,
            context_a.in_hospital,
        ),
        2,
        "two identical pre-rule observations must remain two retained records"
    );
    assert_eq!(
        shard.profile_exchange.sample_profile(
            context_zero.region as usize,
            bacteria,
            context_zero.in_hospital,
            0,
        ),
        Some(0),
        "a susceptible pre-rule profile must remain a real observation"
    );
    assert_eq!(
        shard.profile_exchange.sample_profile(
            changed_context.region as usize,
            bacteria,
            changed_context.in_hospital,
            0,
        ),
        None,
        "post-rule profile/context changes and same-day additions must not leak into D23"
    );
}

#[test]
fn production_epoch_publishes_profile_observed_before_same_day_demotion() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let eligible = program.host_eligible_mechanism_mask(bacteria);
    assert_ne!(eligible, 0, "fixture needs a host-eligible mechanism");
    let mask = 1u64 << eligible.trailing_zeros();
    let context = AcquisitionPersonContext::new(1, 0, false);
    shard.acquisition_population.update_context_and_disruption(
        0,
        context,
        0.0,
        &shard.acquisition_envelopes,
    );
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, mask, 0);
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    shard.infections[bacteria].level[record] = eps_successor;
    shard.infections[bacteria].baseline_change[record] = INFECTION_EPS - eps_successor;
    shard.seed_infection_context_stocks();
    enable_production_donor_index(&mut shard, people, &program);
    reseed_hgt_index(&mut shard);

    // Keep the fixture focused on the production D01 -> progression ->
    // D23 route. Acquisition remains enabled because it owns the real
    // profile exchange; unrelated stochastic clearance and clinical
    // stages are disabled.
    shard.acquisition_events = true;
    shard.immune_clearance = false;
    shard.steady_state_clearance_replacement = false;
    shard.microbiome_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.hospitalization = false;
    let report = shard.run(GenotypeEpochRunConfig {
        passes: 1,
        epoch_start: 25_550,
        seed: 0xD01D_23D0_1D23_D01D,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 1,
    });

    assert_eq!(report.completed_passes, 1);
    assert_eq!(
        report
            .clinical_episode_output
            .activity_snapshot_capacity_bytes,
        0,
        "output-disabled execution must allocate no per-infection activity snapshot"
    );
    assert!(
        shard
            .infections
            .iter()
            .all(|infection| infection.output_effective_drug_mask.is_none()),
        "output-disabled execution must leave no activity snapshot state"
    );
    assert_eq!(
        shard.infections[bacteria].level[record].to_bits(),
        INFECTION_EPS.to_bits(),
        "the production progression stage must demote the record after D01"
    );
    assert_eq!(
        shard.profile_exchange.slot_profile_count(
            context.region as usize,
            bacteria,
            context.in_hospital,
        ),
        1,
        "D23 must publish the one profile that was active at D01"
    );
    assert_eq!(
        shard.profile_exchange.sample_profile(
            context.region as usize,
            bacteria,
            context.in_hospital,
            0,
        ),
        Some(mask),
        "the real epoch loop must publish the pre-rule mask even though \
         the live record is no longer active at D23"
    );
}

#[test]
fn active_output_projections_exclude_exact_below_and_nan_levels() {
    // The active observation contract is the positive predicate
    // `level > INFECTION_EPS`, not its NaN-unsafe `<=` inverse. Drive
    // exact and predecessor down-crossings through production, arrange
    // NaN only on an already coherent retained record, and prove
    // reservoir, genotype-detail, hospital-context, and stale-sepsis
    // projections retain only the active control.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let mechanism = (0..program.mechanism_count())
        .find(|&mechanism| {
            program.host_eligible_mechanism_mask(bacteria) & (1u64 << mechanism) != 0
                && (0..program.drug_count()).any(|drug| {
                    program.canonical_microbiome_resistance(bacteria, drug, 1u64 << mechanism) > 0.0
                })
        })
        .expect("fixture needs one resistance-capable host mechanism");
    let mask = 1u64 << mechanism;
    let records = (0..people)
        .map(|person| push_route_test_infection(&mut shard, &program, person, bacteria, mask, 0))
        .collect::<Vec<_>>();
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let eps_predecessor = f64::from_bits(INFECTION_EPS.to_bits() - 1);
    for &record in &records {
        shard.infections[bacteria].level[record] = eps_successor;
        shard.infections[bacteria].baseline_change[record] = 0.0;
    }
    shard.infections[bacteria].baseline_change[records[1]] = INFECTION_EPS - eps_successor;
    shard.infections[bacteria].baseline_change[records[2]] = eps_predecessor - eps_successor;
    shard.infections[bacteria].baseline_change[records[3]] = eps_predecessor - eps_successor;
    shard.seed_infection_context_stocks();
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.progress_infections(25_550, 0xD1A6_0018);
    assert!(shard.infections[bacteria].level[records[0]] > INFECTION_EPS);
    assert_eq!(
        shard.infections[bacteria].level[records[1]].to_bits(),
        INFECTION_EPS.to_bits()
    );
    assert_eq!(
        shard.infections[bacteria].level[records[2]].to_bits(),
        eps_predecessor.to_bits()
    );
    assert_eq!(
        shard.infections[bacteria].level[records[3]].to_bits(),
        eps_predecessor.to_bits()
    );
    // Production level arithmetic clamps non-finite calculations, so
    // NaN is an invalid-domain fixture rather than a reachable ordinary
    // step. Arrange it only after the record has coherently demoted.
    shard.infections[bacteria].level[records[3]] = f64::NAN;
    assert!(shard.infections[bacteria].level[records[3]].is_nan());
    assert_eq!(shard.active_above_eps_infections_by_person, [1, 0, 0, 0]);
    assert_eq!(
        shard.infection_mechanism_tracker.counts()
            [bacteria * program.mechanism_count() + mechanism],
        1,
        "only the active record remains in the mechanism observation plane"
    );

    let observations = shard.profile_observations().collect::<Vec<_>>();
    assert_eq!(observations.len(), 1);
    assert_eq!(observations[0].bacteria as usize, bacteria);
    assert_eq!(
        observations[0].mask, shard.infections[bacteria].majority_mask[records[0]],
        "the sole active record publishes its current majority profile"
    );
    let (_, _, mechanism_counts, _, _, _) = shard.debug_genotype_detail_stocks();
    assert_eq!(
        mechanism_counts[bacteria * program.mechanism_count() + mechanism],
        1
    );

    for person in 0..people {
        assert!(shard.care_population.admit(person, 25_551));
        shard.set_person_infection_hospitalized(person, true);
    }
    let summary = shard.infection_genotypes.collect_summary();
    let profile = shard
        .infection_genotypes
        .profile(bacteria, shard.infections[bacteria].profile[records[0]]);
    let base = bacteria * program.drug_count();
    for (drug, &value) in profile.iter().enumerate() {
        assert_eq!(
            summary.hospitalized_positive_by_pair[base + drug],
            u64::from(value > 0.0),
            "only the active profile contributes hospital context at drug {drug}"
        );
    }

    // A stale sepsis bit on the NaN record is outside the active domain
    // and must be stripped without a recovery draw.
    shard.infections[bacteria].clinical_flags[records[3]] |= INFECTION_CLINICAL_SEPSIS;
    increment_person_count(
        &mut shard.sepsis_infections_by_person[3],
        &mut shard.sepsis_people,
    );
    shard.sepsis_records_by_bacteria[bacteria] += 1;
    let (evaluations, recoveries, _) = shard.progress_sepsis_recovery(25_552, 0x5E95_1500);
    assert_eq!((evaluations, recoveries), (0, 0));
    assert_eq!(
        shard.infections[bacteria].clinical_flags[records[3]] & INFECTION_CLINICAL_SEPSIS,
        0
    );
    assert_eq!(shard.sepsis_infections_by_person[3], 0);
    assert_eq!(shard.sepsis_people, 0);
    assert_eq!(shard.sepsis_records_by_bacteria[bacteria], 0);
}

// Under official `64d921a`, otherwise identical non-human acquisitions
// in different regions must each use the local ratchet peak. Fix the
// floor and draw to isolate region selection in the acquisition path.
#[test]
fn non_human_acquisition_consumes_the_person_region_ratchet_peak() {
    let people = 1_024usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let timestep = 30_000u64;
    let year = simulation_year(timestep);
    // A host-eligible, ratchet-eligible mechanism with no static
    // environmental floor at the test year, so the regional peak is
    // the only floor source.
    let (bacteria, mechanism) = (0..program.bacteria_count())
        .flat_map(|bacteria| (0..program.mechanism_count()).map(move |m| (bacteria, m)))
        .find(|&(bacteria, mechanism)| {
            program.host_eligible_mechanism_mask(bacteria) & (1u64 << mechanism) != 0
                && shard.acquisition_program.ratchet_floor(mechanism, 0.99) > 0.0
                && shard
                    .acquisition_program
                    .environmental_mechanism_floor(bacteria, mechanism, year)
                    == 0.0
        })
        .expect("fixture needs a host/ratchet-eligible, static-floor-free mechanism");
    let mechanism_bit = 1u64 << mechanism;
    // Establish a 15/120 = 0.125 regional peak (a 0.10 floor) in one
    // region only: 105 clean plus 15 carrying community profiles.
    let mut community_by_region: [Vec<usize>; 7] = Default::default();
    for person in 0..people {
        let context = shard.acquisition_population.context(person);
        if !context.in_hospital {
            community_by_region[context.region as usize].push(person);
        }
    }
    let (region_a, region_people) = community_by_region
        .into_iter()
        .enumerate()
        .max_by_key(|(_, members)| members.len())
        .map(|(region, members)| (region, members))
        .expect("fixture needs a populated community region");
    assert!(region_people.len() >= 120);
    for (index, &person) in region_people.iter().take(120).enumerate() {
        push_route_test_infection(
            &mut shard,
            &program,
            person,
            bacteria,
            if index < 15 { mechanism_bit } else { 0 },
            0,
        );
    }
    // Drive the same prepare/merge/peak sequence the epoch runs.
    // SAFETY: this test thread is the unique logical owner of worker 0
    // for this fixture exchange phase; the single thread sequences the
    // whole phase, so no concurrent phase exists for the fixture's
    // lifetime.
    shard.capture_pre_rule_profile_observations();
    unsafe {
        shard.prepare_profile_reservoir(0x5EED_5EED_5EED_5EED);
    }
    shard.profile_exchange.reset_merge_cursor();
    // SAFETY: same ownership contract.
    unsafe {
        shard
            .profile_exchange
            .merge_worker(0, 1.0, 1.0, 0x5EED_5EED_5EED_5EED, true);
    }
    // Replay exactly the same event and stream on both sides of
    // publication so only the ratchet state changes. The fixture year
    // has no static environmental floor for this mechanism and the
    // stored peak starts at 0.0. The pre-update floor is therefore 0.0,
    // so absence cannot be explained by a failed draw. Moving the writer
    // ahead of same-epoch acquisition would expose the new floor on the
    // first attempt and fail this check.
    let human_probability = shard
        .acquisition_program
        .infection_human_reservoir_probability(bacteria, false);
    let context_a = AcquisitionPersonContext::new(region_a, 0, false);
    // SAFETY: the fixture shard is quiescent on this test thread before
    // the writer runs; no phase or restore is in flight.
    let pre_peak = unsafe {
        shard
            .profile_exchange
            .peak_mechanism_prevalence(region_a, bacteria, mechanism)
    };
    assert_eq!(
        pre_peak.to_bits(),
        0,
        "the stored peak starts at the 0.0 initialization value"
    );
    assert_eq!(
        shard.acquisition_program.ratchet_floor(mechanism, pre_peak),
        0.0,
        "a 0.0 peak yields a 0.0 ratchet floor: the pre-update probability is exactly zero"
    );
    // The post-publication floor from the fixture arithmetic (15 of 120
    // carrying community profiles -> 0.125 peak -> 0.10 floor).
    let expected_floor = shard
        .acquisition_program
        .ratchet_floor(mechanism, 15.0 / 120.0);
    assert_eq!(
        expected_floor, 0.10,
        "a 12.5% regional peak yields a 10% floor"
    );
    // One stream whose routing draw takes the non-human path and whose
    // mechanism draw passes the expected post-publication floor.
    let stream = (0u64..65_536)
        .find(|&stream| {
            unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) >= human_probability
                && unit_f64(splitmix64(
                    stream
                        ^ (mechanism as u64).wrapping_mul(0xA24B_AED4_963E_E407)
                        ^ 0x9FB2_1C65_1E98_DF25,
                )) < expected_floor
        })
        .expect("a forcing stream must exist within the bounded search");
    let (any_pre, majority_pre, _) = shard.sample_infection_acquisition_masks(
        AcquisitionEvent::new_for_test(0, bacteria as u8, context_a, stream),
        context_a,
        timestep,
    );
    assert_eq!(
        any_pre & mechanism_bit,
        0,
        "identical event before publication: the floor is exactly 0.0, so the mechanism is invisible"
    );
    assert_eq!(majority_pre & mechanism_bit, 0);
    // SAFETY: quiescent fixture exchange on this thread; the single
    // thread sequences the whole phase, so this call is the sole writer
    // with barred readers (contract on `update_peak_marginal_prevalences`).
    unsafe {
        shard.profile_exchange.update_peak_marginal_prevalences();
    }
    // SAFETY: the fixture shard is quiescent on this test thread after
    // the merge/update sequence; no phase or restore is in flight.
    let peak = unsafe {
        shard
            .profile_exchange
            .peak_mechanism_prevalence(region_a, bacteria, mechanism)
    };
    assert_eq!(peak, 15.0 / 120.0);
    let floor_a = shard.acquisition_program.ratchet_floor(mechanism, peak);
    assert_eq!(floor_a, 0.10, "a 12.5% regional peak yields a 10% floor");
    let region_b = (region_a + 1) % 7;
    assert_eq!(
        unsafe {
            shard
                .profile_exchange
                .peak_mechanism_prevalence(region_b, bacteria, mechanism)
        },
        0.0,
        "the other region holds the 0.0 initialization value"
    );
    // Post-publication leg: the SAME event/stream as the pre-publication
    // leg above — its routing draw takes the non-human path and its
    // mechanism draw passes exactly the region-A floor.
    let context_b = AcquisitionPersonContext::new(region_b, 0, false);
    let (any_a, majority_a, _) = shard.sample_infection_acquisition_masks(
        AcquisitionEvent::new_for_test(0, bacteria as u8, context_a, stream),
        context_a,
        timestep,
    );
    let (any_b, majority_b, _) = shard.sample_infection_acquisition_masks(
        AcquisitionEvent::new_for_test(0, bacteria as u8, context_b, stream),
        context_b,
        timestep,
    );
    assert!(
        any_a & mechanism_bit != 0 && majority_a & mechanism_bit != 0,
        "region A consumes its own regional peak through the real path"
    );
    assert_eq!(
        any_b & mechanism_bit,
        0,
        "region B has no such peak: the identical draw fails there"
    );
    assert_eq!(majority_b & mechanism_bit, 0);
    // After `update_context_and_disruption` changes the person's travel
    // or hospitalization context, the next acquisition must follow the
    // current region's ratchet state. Using the previous region would
    // carry its peak across the move.
    shard.acquisition_population.update_context_and_disruption(
        0,
        context_b,
        0.0,
        &shard.acquisition_envelopes,
    );
    assert_eq!(
        shard.acquisition_population.context(0).region as usize,
        region_b,
        "the real transition moved the person's stored region"
    );
    let (any_moved, majority_moved, _) = shard.sample_infection_acquisition_masks(
        AcquisitionEvent::new_for_test(0, bacteria as u8, context_b, stream),
        context_b,
        timestep,
    );
    assert_eq!(
        any_moved & mechanism_bit,
        0,
        "after the real region transition, region B's zero peak governs"
    );
    assert_eq!(majority_moved & mechanism_bit, 0);
}
