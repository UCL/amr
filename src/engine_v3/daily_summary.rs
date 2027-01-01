use std::cell::UnsafeCell;

use crate::engine_v3::genotype::ResistanceCompartment;
use crate::engine_v3::genotype_epoch::{bloodstream, pathways};

const CACHE_LINE_WORDS: usize = 64 / std::mem::size_of::<u64>();
pub const V1_OUTPUT_SYNDROME_COUNT: usize = 10;
pub const V1_OUTPUT_REGION_COUNT: usize = 6;
pub const V1_OUTPUT_AGE_GROUP_COUNT: usize = 5;
pub const V1_OUTPUT_DEATH_CAUSE_COUNT: usize = 4;

/// Exact current-v1 regional death-column ordering.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyDeathCause {
    Background,
    Sepsis,
    InfectionNonSepsis,
    DrugToxicity,
}

impl DailyDeathCause {
    pub const COUNT: usize = Self::DrugToxicity as usize + 1;
}

/// The two syndrome-by-region death planes in current-v1 Full order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailySyndromeDeathCause {
    Sepsis,
    InfectionNonSepsis,
}

impl DailySyndromeDeathCause {
    pub const COUNT: usize = Self::InfectionNonSepsis as usize + 1;
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyScalar {
    TotalPopulation,
    UnbornPopulation,
    Births,
    TotalDeaths,
    DeathsBackground,
    DeathsSepsis,
    DeathsInfectionNonSepsis,
    DeathsDrugToxicity,
    TotalCurrentlyInfected,
    CurrentlyTakingDrugCount,
    TakingTwoDrugsCount,
    NumberInHospital,
    NumberSeverelyImmunosuppressed,
    NumberWithSepsis,
    NumberWithAnyBacteriaMicrobiome,
    NewlyInfectedCount,
    NewDrugInitiationsCount,
    NewDrugInitiationsCountInfected,
    DrugStopsDueToToxicity,
    InfectionAcquisitionEvents,
    InfectionsPrevented,
    MicrobiomeAcquisitionEvents,
    MicrobiomeClearanceEvents,
    /// S98: distinct sepsis deaths with at least one in-scope septic
    /// contributor strictly above `INFECTION_EPS`.
    DeathsSepsisModelScope,
    /// S98: distinct non-sepsis infection deaths with at least one in-scope
    /// non-septic contributor strictly above the configured mortality level.
    DeathsInfectionNonSepsisModelScope,
    /// B09: distinct living people whose longest active, in-scope infection
    /// has lasted strictly more than ten days at the post-rule boundary.
    Infected10DaysCount,
    /// B09: the corresponding strict greater-than-21-day count.
    Infected21DaysCount,
    /// B12: post-rule distinct current-treatment context partition.
    CurrentlyTakingDrugCountEmpiric,
    CurrentlyTakingDrugCountTargeted,
    CurrentlyTakingDrugCountProphylaxis,
    CurrentlyTakingDrugCountOther,
    CurrentlyTakingDrugCountOtherNoActiveModelledInfection,
    CurrentlyTakingDrugCountOtherActiveAsymptomaticModelledBacterialInfection,
    CurrentlyTakingDrugCountOtherUnknownOrLegacy,
    /// B07: count the first onset per person or a return after two clear
    /// days. Overlapping organisms and brief gaps share one person episode.
    SepsisEpisodeOnsetPeopleCount,
    /// B16: accepted active-infection acquisitions that incorporated a
    /// complete profile from the local persistence reservoir.
    LocalPersistenceIncorporationsInfection,
    /// B16 counts carriage acquisitions that sampled a complete local persistence
    /// profile before clearance in V1. Same-day baseline or treatment clearance
    /// does not suppress the count.
    LocalPersistenceIncorporationsCarriage,
    /// Stage 3C. Distinct people at the start of mortality and deaths that day.
    InHospitalBeforeMortality,
    InHospitalWithActiveInfection,
    WithSeriousUnderlyingIllness,
    InHospitalWithSeriousUnderlyingIllness,
    DeathsBackgroundInHospital,
    DeathsBackgroundInHospitalWithActiveInfection,
    DeathsInfectionInHospital,
    DeathsWithSeriousUnderlyingIllness,
    /// End-of-day inpatient stocks and physical course starts across all settings.
    InpatientAntibioticUsers,
    InpatientAntibioticDrugDays,
    InpatientMultipleAntibioticUsers,
    AntibioticCourseStarts,
    /// Successful entries, not the number of concurrent infection records.
    HospitalAdmissionsOrdinary,
    HospitalAdmissionsDrugTriggered,
}

impl DailyScalar {
    pub const COUNT: usize = Self::HospitalAdmissionsDrugTriggered as usize + 1;
}

/// B19/B24 trailing-365-retained-row fields in exact current-v1 Full order.
///
/// These values are derived only after every worker's daily flow row has
/// reduced. Keeping them in a separate tail family prevents a global running
/// sum from masquerading as a worker-local scalar source.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyTrailingWindowCount {
    InfectionAcquisitionPeoplePastYear,
    DeathsPastYear,
    DeathsBackgroundPastYear,
    DeathsSepsisPastYear,
    DeathsInfectionNonSepsisPastYear,
    DeathsDrugToxicityPastYear,
}

impl DailyTrailingWindowCount {
    pub const COUNT: usize = Self::DeathsDrugToxicityPastYear as usize + 1;

    const ALL: [Self; Self::COUNT] = [
        Self::InfectionAcquisitionPeoplePastYear,
        Self::DeathsPastYear,
        Self::DeathsBackgroundPastYear,
        Self::DeathsSepsisPastYear,
        Self::DeathsInfectionNonSepsisPastYear,
        Self::DeathsDrugToxicityPastYear,
    ];
}

const V1_TRAILING_YEAR_RETAINED_ROWS: usize = 365;

/// O(1) replacement for current-v1's per-row scan of `summary_log`.
///
/// V1 adds the current row to at most 364 prior *retained* rows. Therefore
/// the ring advances only inside `DailySummaryExchange::commit`; epochs that
/// are not retained consume neither a slot nor a zero. The fixed footprint is
/// runtime-global, never per worker or per person.
struct DailyTrailingWindow {
    rows: [[u64; DailyTrailingWindowCount::COUNT]; V1_TRAILING_YEAR_RETAINED_ROWS],
    sums: [u64; DailyTrailingWindowCount::COUNT],
    next: usize,
    len: usize,
}

impl DailyTrailingWindow {
    fn new() -> Self {
        Self {
            rows: [[0; DailyTrailingWindowCount::COUNT]; V1_TRAILING_YEAR_RETAINED_ROWS],
            sums: [0; DailyTrailingWindowCount::COUNT],
            next: 0,
            len: 0,
        }
    }

    fn advance(
        &mut self,
        incoming: [u64; DailyTrailingWindowCount::COUNT],
    ) -> [u64; DailyTrailingWindowCount::COUNT] {
        let outgoing = if self.len == V1_TRAILING_YEAR_RETAINED_ROWS {
            self.rows[self.next]
        } else {
            [0; DailyTrailingWindowCount::COUNT]
        };
        let mut next_sums = [0; DailyTrailingWindowCount::COUNT];
        for field in 0..DailyTrailingWindowCount::COUNT {
            next_sums[field] = self.sums[field]
                .checked_sub(outgoing[field])
                .expect("v3 trailing-window running sum underflow")
                .checked_add(incoming[field])
                .expect("v3 trailing-window running sum overflow");
        }

        // Mutate only after every channel has passed its checked arithmetic,
        // so an impossible overflow cannot leave a partially advanced ring.
        self.rows[self.next] = incoming;
        self.sums = next_sums;
        self.next = (self.next + 1) % V1_TRAILING_YEAR_RETAINED_ROWS;
        self.len = (self.len + 1).min(V1_TRAILING_YEAR_RETAINED_ROWS);
        self.sums
    }
}

/// B20-B22 clinical episode-history fields in exact current-v1 Full order.
///
/// These are scalar daily counts, but they are kept in a distinct typed
/// family because later diagnostic/sepsis transitions are attributed to the
/// episode's retained entry/onset row rather than the transition day.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
#[repr(u8)]
pub enum DailyClinicalEpisodeCount {
    DiagnosticEligible,
    DiagnosticBacterialIdentification,
    DiagnosticResistanceTesting,
    DiagnosticTargetedTreatment,
    DiagnosticEffectiveTargetedTreatment,
    DiagnosticEligibleCommunity,
    DiagnosticBacterialIdentificationCommunity,
    DiagnosticResistanceTestingCommunity,
    DiagnosticTargetedTreatmentCommunity,
    DiagnosticEffectiveTargetedTreatmentCommunity,
    DiagnosticEligibleHospital,
    DiagnosticBacterialIdentificationHospital,
    DiagnosticResistanceTestingHospital,
    DiagnosticTargetedTreatmentHospital,
    DiagnosticEffectiveTargetedTreatmentHospital,
    SepsisOnsetNoAntibiotic,
    SepsisOnsetOtherOrProphylaxisOnly,
    SepsisOnsetEmpiricNotEffective,
    SepsisOnsetEmpiricEffective,
    SepsisOnsetTargetedNotEffective,
    SepsisOnsetTargetedEffective,
    SepsisOnsetUnknownLegacy,
    SepsisEffectiveOnOrBeforeOnset,
    SepsisEffectiveLaterSameDay,
    SepsisEffectiveOneDay,
    SepsisEffectiveTwoToThreeDays,
    SepsisEffectiveFourPlusDays,
    SepsisNoEffectiveBeforeTerminal,
    SepsisNoEffectiveBeforeRecovery,
    SepsisNoEffectiveBeforeDeath,
    SepsisNoEffectiveBeforeCensoring,
    SepsisNoEffectiveUnknown,
    SepsisEffectiveUnknownOrCensored,
}

impl DailyClinicalEpisodeCount {
    pub const COUNT: usize = Self::SepsisEffectiveUnknownOrCensored as usize + 1;

    pub const ALL: [Self; Self::COUNT] = [
        Self::DiagnosticEligible,
        Self::DiagnosticBacterialIdentification,
        Self::DiagnosticResistanceTesting,
        Self::DiagnosticTargetedTreatment,
        Self::DiagnosticEffectiveTargetedTreatment,
        Self::DiagnosticEligibleCommunity,
        Self::DiagnosticBacterialIdentificationCommunity,
        Self::DiagnosticResistanceTestingCommunity,
        Self::DiagnosticTargetedTreatmentCommunity,
        Self::DiagnosticEffectiveTargetedTreatmentCommunity,
        Self::DiagnosticEligibleHospital,
        Self::DiagnosticBacterialIdentificationHospital,
        Self::DiagnosticResistanceTestingHospital,
        Self::DiagnosticTargetedTreatmentHospital,
        Self::DiagnosticEffectiveTargetedTreatmentHospital,
        Self::SepsisOnsetNoAntibiotic,
        Self::SepsisOnsetOtherOrProphylaxisOnly,
        Self::SepsisOnsetEmpiricNotEffective,
        Self::SepsisOnsetEmpiricEffective,
        Self::SepsisOnsetTargetedNotEffective,
        Self::SepsisOnsetTargetedEffective,
        Self::SepsisOnsetUnknownLegacy,
        Self::SepsisEffectiveOnOrBeforeOnset,
        Self::SepsisEffectiveLaterSameDay,
        Self::SepsisEffectiveOneDay,
        Self::SepsisEffectiveTwoToThreeDays,
        Self::SepsisEffectiveFourPlusDays,
        Self::SepsisNoEffectiveBeforeTerminal,
        Self::SepsisNoEffectiveBeforeRecovery,
        Self::SepsisNoEffectiveBeforeDeath,
        Self::SepsisNoEffectiveBeforeCensoring,
        Self::SepsisNoEffectiveUnknown,
        Self::SepsisEffectiveUnknownOrCensored,
    ];
}

/// Compact owner-journal entry. Every production day is preflight-bounded
/// below `u32::MAX`. A count is retained so each worker can periodically
/// coalesce repeated `(epoch, field)` events instead of allowing the journal
/// to grow with raw event incidence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(C)]
pub(crate) struct DailyClinicalEpisodePatch {
    pub(crate) epoch: u32,
    pub(crate) field: DailyClinicalEpisodeCount,
    pub(crate) reserved: [u8; 3],
    pub(crate) count: u64,
}

const _: [(); 16] = [(); std::mem::size_of::<DailyClinicalEpisodePatch>()];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyBacteriaCount {
    Infections,
    MicrobiomePresence,
    MicrobiomeResistantPresence,
    SymptomaticInfections,
    SepsisInfections,
    NewlyInfected,
    InfectionsPrevented,
    NewSepsisCases,
    MicrobiomeAcquisitionsOnDrug,
    MicrobiomeAcquisitionsOffDrug,
    MicrobiomeClearancesOnDrug,
    MicrobiomeClearancesOffDrug,
    Deaths,
    /// S05: per-bacterium death multiplicity for people aged `< 1826` days.
    DeathsUnder5,
    /// S06: per-bacterium death multiplicity for people aged `>= 23741` days.
    DeathsOver65,
    /// S07: qualifying deaths split by immutable hospital acquisition setting.
    DeathsHospitalAcquired,
    /// S08: qualifying deaths split by immutable community acquisition setting.
    DeathsCommunityAcquired,
    /// S21: non-death infection resolutions (immune plus drug-assisted).
    InfectionResolutions,
    /// S23: day-five current-course failure observations, preserving
    /// per-course multiplicity for every positive-level infection.
    DrugFailures,
    /// S24: pre-rule carrier person-days at risk of infection.
    CarrierAtRiskPersonDays,
    /// S25: pre-rule non-carrier person-days at risk of infection.
    NonCarrierAtRiskPersonDays,
}

impl DailyBacteriaCount {
    pub const COUNT: usize = Self::NonCarrierAtRiskPersonDays as usize + 1;
}

/// Per-syndrome daily flow families in the current-v1 `Full` schema.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailySyndromeCount {
    /// S82: distinct people with an accepted infection acquisition, assigned
    /// to the first valid syndrome in canonical bacteria order.
    InfectionAcquisitionPeople,
}

impl DailySyndromeCount {
    pub const COUNT: usize = Self::InfectionAcquisitionPeople as usize + 1;
}

/// Distinct-person acquisition flows retained in current-v1 B17 order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyAcquisitionScalar {
    PeopleWithAnyResistance,
    PeopleWithSeriousResistance,
    PeopleSeriousResistanceMarkerEligible,
}

impl DailyAcquisitionScalar {
    pub const COUNT: usize = Self::PeopleSeriousResistanceMarkerEligible as usize + 1;
}

/// Per-bacterium acquisition-event vectors. These are ten typed 42-element
/// vectors internally; S26-S29 each serialize as one vector-valued external
/// column, while S53-S56/S87/S88 serialize as one external column per
/// bacterium.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyAcquisitionBacteriaCount {
    PreexistingCarrierEvents,
    PreexistingNonCarrierEvents,
    AnyResistancePreexistingCarrierEvents,
    AnyResistancePreexistingNonCarrierEvents,
    CarrierAtAcquisitionEvents,
    NonCarrierAtAcquisitionEvents,
    Under5Events,
    Over65Events,
    AnyResistanceHospitalEvents,
    AnyResistanceCommunityEvents,
}

impl DailyAcquisitionBacteriaCount {
    pub const COUNT: usize = Self::AnyResistanceCommunityEvents as usize + 1;
}

/// Frozen context for one accepted production infection acquisition. The
/// caller constructs this only when retained output collection is enabled;
/// recording never owns model state or contributes to RNG/fingerprint input.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct DailyAcquisitionEvent {
    pub(crate) person: usize,
    pub(crate) bacteria: usize,
    pub(crate) syndrome: usize,
    pub(crate) preexisting_carrier: bool,
    pub(crate) carrier_at_acquisition: bool,
    pub(crate) home_region: usize,
    pub(crate) acquisition_region: usize,
    pub(crate) age_days: u32,
    pub(crate) hospital_acquired: bool,
    pub(crate) has_any_resistance: bool,
    pub(crate) serious_marker_eligible: bool,
    pub(crate) has_serious_resistance: bool,
}

const ACQUISITION_UNDER_5_BOUNDARY_DAYS: u32 = 1_826;
const ACQUISITION_OVER_65_BOUNDARY_DAYS: u32 = 23_741;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DailySummaryLayout {
    bacteria_count: usize,
    count_len: usize,
}

/// Ordered schema-9 tail. Four blocks of three follow the indication order
/// in treatment::external, followed by unique users, deaths, recoveries and
/// component counts. Kept outside the earlier families to preserve offsets.
pub(crate) const EXTERNAL_NAMES: [&str; 50] = [
    "h_pylori_treatment_starts",
    "ds_tb_treatment_starts",
    "rr_tb_treatment_starts",
    "h_pylori_on_treatment",
    "ds_tb_on_treatment",
    "rr_tb_on_treatment",
    "h_pylori_toxicity_stops",
    "ds_tb_toxicity_stops",
    "rr_tb_toxicity_stops",
    "h_pylori_deaths_toxicity_during_treatment",
    "ds_tb_deaths_toxicity_during_treatment",
    "rr_tb_deaths_toxicity_during_treatment",
    "external_only_users",
    "ordinary_and_external_users",
    "ordinary_users",
    "users_excluding_rifampicin",
    "users_excluding_rifampicin_and_h_pylori",
    "deaths_background_excess_serious_illness",
    "symptomatic_recovered",
    "symptomatic_recovered_without_prescription",
    "symptomatic_recovered_without_exposure",
    "nonsevere_recovered",
    "nonsevere_recovered_without_prescription",
    "nonsevere_recovered_without_exposure",
    "h_pylori_drug_days_amoxicillin",
    "h_pylori_drug_days_clarithromycin",
    "h_pylori_drug_days_metronidazole",
    "h_pylori_drug_days_tetracycline",
    "h_pylori_drug_days_furazolidone",
    "h_pylori_drug_days_levofloxacin",
    "ds_tb_drug_days_rifampicin",
    "rr_tb_drug_days_levofloxacin",
    "rr_tb_drug_days_amikacin",
    "rr_tb_drug_days_ciprofloxacin",
    "rr_tb_drug_days_ofloxacin",
    "rr_tb_drug_days_linezolid",
    "rr_tb_drug_days_moxifloxacin",
    "external_only_drug_days_amoxicillin",
    "external_only_drug_days_clarithromycin",
    "external_only_drug_days_metronidazole",
    "external_only_drug_days_tetracycline",
    "external_only_drug_days_furazolidone",
    "external_only_drug_days_levofloxacin",
    "external_only_drug_days_rifampicin",
    "external_only_drug_days_amikacin",
    "external_only_drug_days_ciprofloxacin",
    "external_only_drug_days_ofloxacin",
    "external_only_drug_days_linezolid",
    "external_only_drug_days_moxifloxacin",
    "h_pylori_only_drug_days_levofloxacin",
];

impl DailySummaryLayout {
    pub fn new(bacteria_count: usize) -> Self {
        assert_eq!(DailyDeathCause::COUNT, V1_OUTPUT_DEATH_CAUSE_COUNT);
        let bacteria_cells = DailyBacteriaCount::COUNT
            .checked_mul(bacteria_count)
            .expect("v3 daily bacteria summary count overflowed");
        let syndrome_cells = DailySyndromeCount::COUNT
            .checked_mul(V1_OUTPUT_SYNDROME_COUNT)
            .expect("v3 daily syndrome summary count overflowed");
        let bacteria_region_death_cells = bacteria_count
            .checked_mul(V1_OUTPUT_REGION_COUNT)
            .expect("v3 bacteria-region death summary count overflowed");
        let region_cause_death_cells = V1_OUTPUT_REGION_COUNT
            .checked_mul(V1_OUTPUT_DEATH_CAUSE_COUNT)
            .expect("v3 region-cause death summary count overflowed");
        let region_age_cause_death_cells = region_cause_death_cells
            .checked_mul(V1_OUTPUT_AGE_GROUP_COUNT)
            .expect("v3 region-age-cause death summary count overflowed");
        let syndrome_region_death_cells = DailySyndromeDeathCause::COUNT
            .checked_mul(V1_OUTPUT_SYNDROME_COUNT)
            .and_then(|cells| cells.checked_mul(V1_OUTPUT_REGION_COUNT))
            .expect("v3 syndrome-region death summary count overflowed");
        let acquisition_bacteria_cells = DailyAcquisitionBacteriaCount::COUNT
            .checked_mul(bacteria_count)
            .expect("v3 acquisition-context bacteria count overflowed");
        let acquisition_region_cells = bacteria_count
            .checked_mul(V1_OUTPUT_REGION_COUNT)
            .and_then(|cells| cells.checked_mul(2))
            .expect("v3 acquisition-context region count overflowed");
        let count_len = [
            bacteria_cells,
            syndrome_cells,
            bacteria_region_death_cells,
            region_cause_death_cells,
            region_age_cause_death_cells,
            syndrome_region_death_cells,
            DailyAcquisitionScalar::COUNT,
            acquisition_bacteria_cells,
            acquisition_region_cells,
            DailyClinicalEpisodeCount::COUNT,
            DailyTrailingWindowCount::COUNT,
            super::resistant_case_fatality::CELLS,
            EXTERNAL_NAMES.len(),
            V1_OUTPUT_SYNDROME_COUNT,
        ]
        .into_iter()
        .try_fold(DailyScalar::COUNT, usize::checked_add)
        .expect("v3 daily summary count overflowed");
        Self {
            bacteria_count,
            count_len,
        }
    }

    #[inline]
    pub fn bacteria_count(self) -> usize {
        self.bacteria_count
    }

    #[inline]
    pub fn count_len(self) -> usize {
        self.count_len
    }

    #[inline]
    fn scalar_index(self, field: DailyScalar) -> usize {
        field as usize
    }

    #[inline]
    fn bacteria_range(self, field: DailyBacteriaCount) -> std::ops::Range<usize> {
        let start = DailyScalar::COUNT + field as usize * self.bacteria_count;
        start..start + self.bacteria_count
    }

    #[inline]
    fn syndrome_range(self, field: DailySyndromeCount) -> std::ops::Range<usize> {
        let start = DailyScalar::COUNT
            + DailyBacteriaCount::COUNT * self.bacteria_count
            + field as usize * V1_OUTPUT_SYNDROME_COUNT;
        start..start + V1_OUTPUT_SYNDROME_COUNT
    }

    #[inline]
    fn contextual_death_start(self) -> usize {
        self.syndrome_range(DailySyndromeCount::InfectionAcquisitionPeople)
            .end
    }

    #[inline]
    fn bacteria_region_deaths_range(self) -> std::ops::Range<usize> {
        let start = self.contextual_death_start();
        start..start + self.bacteria_count * V1_OUTPUT_REGION_COUNT
    }

    #[inline]
    fn region_cause_deaths_range(self) -> std::ops::Range<usize> {
        let start = self.bacteria_region_deaths_range().end;
        start..start + V1_OUTPUT_REGION_COUNT * V1_OUTPUT_DEATH_CAUSE_COUNT
    }

    #[inline]
    fn region_age_cause_deaths_range(self) -> std::ops::Range<usize> {
        let start = self.region_cause_deaths_range().end;
        start
            ..start
                + V1_OUTPUT_REGION_COUNT * V1_OUTPUT_AGE_GROUP_COUNT * V1_OUTPUT_DEATH_CAUSE_COUNT
    }

    #[inline]
    fn syndrome_region_deaths_range(
        self,
        cause: DailySyndromeDeathCause,
    ) -> std::ops::Range<usize> {
        let start = self.region_age_cause_deaths_range().end
            + cause as usize * V1_OUTPUT_SYNDROME_COUNT * V1_OUTPUT_REGION_COUNT;
        start..start + V1_OUTPUT_SYNDROME_COUNT * V1_OUTPUT_REGION_COUNT
    }

    #[inline]
    fn acquisition_context_start(self) -> usize {
        self.syndrome_region_deaths_range(DailySyndromeDeathCause::InfectionNonSepsis)
            .end
    }

    #[inline]
    fn acquisition_scalar_range(self) -> std::ops::Range<usize> {
        let start = self.acquisition_context_start();
        start..start + DailyAcquisitionScalar::COUNT
    }

    #[inline]
    fn acquisition_bacteria_range(
        self,
        field: DailyAcquisitionBacteriaCount,
    ) -> std::ops::Range<usize> {
        let start = self.acquisition_scalar_range().end + field as usize * self.bacteria_count;
        start..start + self.bacteria_count
    }

    #[inline]
    fn acquisition_home_region_range(self) -> std::ops::Range<usize> {
        let start = self
            .acquisition_bacteria_range(DailyAcquisitionBacteriaCount::AnyResistanceCommunityEvents)
            .end;
        start..start + self.bacteria_count * V1_OUTPUT_REGION_COUNT
    }

    #[inline]
    fn acquisition_hospital_region_range(self) -> std::ops::Range<usize> {
        let start = self.acquisition_home_region_range().end;
        start..start + self.bacteria_count * V1_OUTPUT_REGION_COUNT
    }

    #[inline]
    fn clinical_episode_range(self) -> std::ops::Range<usize> {
        let start = self.acquisition_hospital_region_range().end;
        start..start + DailyClinicalEpisodeCount::COUNT
    }

    #[inline]
    fn clinical_episode_index(self, field: DailyClinicalEpisodeCount) -> usize {
        self.clinical_episode_range().start + field as usize
    }

    #[inline]
    fn trailing_window_range(self) -> std::ops::Range<usize> {
        let start = self.clinical_episode_range().end;
        start..start + DailyTrailingWindowCount::COUNT
    }

    #[inline]
    fn case_fatality_range(self) -> std::ops::Range<usize> {
        self.trailing_window_range().end..self.external_range().start
    }

    fn external_range(self) -> std::ops::Range<usize> {
        let end = self.syndrome_event_range().start;
        end - EXTERNAL_NAMES.len()..end
    }

    fn syndrome_event_range(self) -> std::ops::Range<usize> {
        self.count_len - V1_OUTPUT_SYNDROME_COUNT..self.count_len
    }

    #[inline]
    fn trailing_window_index(self, field: DailyTrailingWindowCount) -> usize {
        self.trailing_window_range().start + field as usize
    }

    #[inline]
    fn acquisition_scalar_index(self, field: DailyAcquisitionScalar) -> usize {
        self.acquisition_scalar_range().start + field as usize
    }

    #[inline]
    fn acquisition_home_region_index(self, bacteria: usize, region: usize) -> usize {
        assert!(bacteria < self.bacteria_count);
        assert!(region < V1_OUTPUT_REGION_COUNT);
        self.acquisition_home_region_range().start + bacteria * V1_OUTPUT_REGION_COUNT + region
    }

    #[inline]
    fn acquisition_hospital_region_index(self, bacteria: usize, region: usize) -> usize {
        assert!(bacteria < self.bacteria_count);
        assert!(region < V1_OUTPUT_REGION_COUNT);
        self.acquisition_hospital_region_range().start + bacteria * V1_OUTPUT_REGION_COUNT + region
    }

    #[inline]
    fn bacteria_region_death_index(self, bacteria: usize, region: usize) -> usize {
        assert!(bacteria < self.bacteria_count);
        assert!(region < V1_OUTPUT_REGION_COUNT);
        self.bacteria_region_deaths_range().start + bacteria * V1_OUTPUT_REGION_COUNT + region
    }

    #[inline]
    fn region_cause_death_index(self, region: usize, cause: DailyDeathCause) -> usize {
        assert!(region < V1_OUTPUT_REGION_COUNT);
        self.region_cause_deaths_range().start
            + region * V1_OUTPUT_DEATH_CAUSE_COUNT
            + cause as usize
    }

    #[inline]
    fn region_age_cause_death_index(
        self,
        region: usize,
        age_group: usize,
        cause: DailyDeathCause,
    ) -> usize {
        assert!(region < V1_OUTPUT_REGION_COUNT);
        assert!(age_group < V1_OUTPUT_AGE_GROUP_COUNT);
        self.region_age_cause_deaths_range().start
            + region * V1_OUTPUT_AGE_GROUP_COUNT * V1_OUTPUT_DEATH_CAUSE_COUNT
            + age_group * V1_OUTPUT_DEATH_CAUSE_COUNT
            + cause as usize
    }

    #[inline]
    fn syndrome_region_death_index(
        self,
        cause: DailySyndromeDeathCause,
        syndrome_id: usize,
        region: usize,
    ) -> usize {
        assert!((1..=V1_OUTPUT_SYNDROME_COUNT).contains(&syndrome_id));
        assert!(region < V1_OUTPUT_REGION_COUNT);
        self.syndrome_region_deaths_range(cause).start
            + (syndrome_id - 1) * V1_OUTPUT_REGION_COUNT
            + region
    }
}

#[derive(Debug, Clone)]
pub struct DailySummaryLog {
    sti: Option<Box<super::sti::Summary>>,
    bone: Option<Box<super::bone_joint::Summary>>,
    cdi: Option<Box<super::cdi::Summary>>,
    bloodstream: Option<Box<bloodstream::Summary>>,
    pathways: Option<pathways::Summary>,
    layout: DailySummaryLayout,
    epochs: Vec<u64>,
    count_rows: Vec<u64>,
}

impl DailySummaryLog {
    pub(crate) fn new(layout: DailySummaryLayout) -> Self {
        Self {
            sti: None,
            bone: None,
            cdi: None,
            bloodstream: None,
            pathways: None,
            layout,
            epochs: Vec::new(),
            count_rows: Vec::new(),
        }
    }

    #[inline]
    pub(crate) fn merge_window(
        &mut self,
        worker: &super::sti::Summary,
        bone: &super::bone_joint::Summary,
        cdi: &super::cdi::Summary,
        blood: &bloodstream::Summary,
        episodes: &pathways::Summary,
    ) {
        // One set of totals regardless of horizon. Require the full daily window.
        let Some(last) = self
            .epochs
            .iter()
            .rposition(|&day| day == super::sti::END - 1)
        else {
            return;
        };
        let n = (super::sti::END - super::sti::FIRST) as usize;
        if last + 1 < n
            || !self.epochs[last + 1 - n..=last]
                .iter()
                .copied()
                .eq(super::sti::FIRST..super::sti::END)
        {
            return;
        }
        self.sti.get_or_insert_with(Default::default).merge(worker);
        self.bone.get_or_insert_with(Default::default).merge(bone);
        self.cdi.get_or_insert_with(Default::default).merge(cdi);
        self.bloodstream
            .get_or_insert_with(Default::default)
            .merge(blood);
        self.pathways
            .get_or_insert_with(Default::default)
            .merge(episodes);
    }

    pub fn layout(&self) -> DailySummaryLayout {
        self.layout
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.epochs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.epochs.is_empty()
    }

    #[inline]
    pub fn resident_bytes(&self) -> usize {
        self.epochs.capacity() * std::mem::size_of::<u64>()
            + self.count_rows.capacity() * std::mem::size_of::<u64>()
            + usize::from(self.pathways.is_some())
                * (pathways::WIDTH
                    + pathways::DIAGNOSTIC_WIDTH
                    + super::resistant_case_fatality::AST_WIDTH)
                * std::mem::size_of::<u64>()
            + usize::from(self.bloodstream.is_some()) * std::mem::size_of::<bloodstream::Summary>()
            + usize::from(self.cdi.is_some()) * std::mem::size_of::<super::cdi::Summary>()
            + usize::from(self.bone.is_some()) * std::mem::size_of::<super::bone_joint::Summary>()
            + usize::from(self.sti.is_some()) * std::mem::size_of::<super::sti::Summary>()
    }

    pub fn fingerprint(&self) -> u64 {
        let mut fingerprint = 0xD6E8_FEB8_6659_FD93u64;
        if let Some(episodes) = &self.pathways {
            for &n in episodes
                .0
                .iter()
                .chain(episodes.1.iter())
                .chain(episodes.2.iter())
            {
                fingerprint = fingerprint.rotate_left(7) ^ n;
            }
        }
        if let Some(blood) = &self.bloodstream {
            for &n in &blood.0 {
                fingerprint = fingerprint.rotate_left(7) ^ n;
            }
        }
        if let Some(cd) = &self.cdi {
            for &n in &cd.0 {
                fingerprint = fingerprint.rotate_left(7) ^ n;
            }
        }
        if let Some(bone) = &self.bone {
            for &n in &bone.0 {
                fingerprint = fingerprint.rotate_left(7) ^ n;
            }
        }
        if let Some(sti) = &self.sti {
            for &n in sti.0.iter().flatten() {
                fingerprint = fingerprint.rotate_left(7) ^ n;
            }
        }
        for (row, &epoch) in self.epochs.iter().enumerate() {
            fingerprint = fingerprint.rotate_left(17) ^ epoch.wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let start = row * self.layout.count_len;
            for (cell, &count) in self.count_rows[start..start + self.layout.count_len]
                .iter()
                .enumerate()
            {
                fingerprint = fingerprint.rotate_left(11)
                    ^ count.wrapping_add((cell as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9));
            }
        }
        fingerprint
    }

    pub fn row(&self, index: usize) -> Option<DailySummaryRow<'_>> {
        let epoch = *self.epochs.get(index)?;
        let start = index * self.layout.count_len;
        Some(DailySummaryRow {
            pathways: self
                .pathways
                .as_ref()
                .filter(|_| epoch == super::sti::END - 1),
            bloodstream: self
                .bloodstream
                .as_deref()
                .filter(|_| epoch == super::sti::END - 1),
            cdi: self.cdi.as_deref().filter(|_| epoch == super::sti::END - 1),
            bone: self
                .bone
                .as_deref()
                .filter(|_| epoch == super::sti::END - 1),
            sti: self.sti.as_deref().filter(|_| epoch == super::sti::END - 1),
            epoch,
            layout: self.layout,
            counts: &self.count_rows[start..start + self.layout.count_len],
        })
    }

    pub(crate) fn push(&mut self, epoch: u64, counts: &[u64]) {
        assert_eq!(counts.len(), self.layout.count_len);
        self.epochs.push(epoch);
        self.count_rows.extend_from_slice(counts);
    }

    fn reserve_rows(&mut self, rows: usize) {
        let count_cells = rows
            .checked_mul(self.layout.count_len)
            .expect("v3 daily summary row reservation overflowed");
        self.epochs.reserve_exact(rows);
        self.count_rows.reserve_exact(count_cells);
    }

    /// Deterministically fold one owner's deferred entry/onset-row journal
    /// after every worker has quiesced. Sorting coalesces repeated fields so
    /// retained-row traffic is one read/modify/write per `(epoch, field)`,
    /// independent of event insertion order.
    pub(crate) fn apply_clinical_episode_patches(
        &mut self,
        patches: &mut Vec<DailyClinicalEpisodePatch>,
    ) {
        patches.sort_unstable_by_key(|patch| (patch.epoch, patch.field));
        let mut position = 0usize;
        while position < patches.len() {
            let patch = patches[position];
            let mut end = position + 1;
            let mut count = patch.count;
            while end < patches.len()
                && patches[end].epoch == patch.epoch
                && patches[end].field == patch.field
            {
                count = count
                    .checked_add(patches[end].count)
                    .expect("clinical episode patch count overflowed");
                end += 1;
            }
            let epoch = u64::from(patch.epoch);
            let row = self.epochs.binary_search(&epoch).unwrap_or_else(|_| {
                panic!("clinical episode patch origin {epoch} is not retained")
            });
            let cell =
                row * self.layout.count_len + self.layout.clinical_episode_index(patch.field);
            self.count_rows[cell] = self.count_rows[cell]
                .checked_add(count)
                .expect("clinical episode retained count overflowed");
            position = end;
        }
        patches.clear();
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DailySummaryRow<'a> {
    pub(crate) sti: Option<&'a super::sti::Summary>,
    pub(crate) bone: Option<&'a super::bone_joint::Summary>,
    pub(crate) cdi: Option<&'a super::cdi::Summary>,
    pub(crate) bloodstream: Option<&'a bloodstream::Summary>,
    pub(crate) pathways: Option<&'a pathways::Summary>,
    epoch: u64,
    layout: DailySummaryLayout,
    counts: &'a [u64],
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DailyResistanceSummaryLayout {
    bacteria_count: usize,
    drug_count: usize,
    pair_count: usize,
    cell_count: usize,
}

impl DailyResistanceSummaryLayout {
    pub fn new(bacteria_count: usize, drug_count: usize) -> Self {
        let pair_count = bacteria_count
            .checked_mul(drug_count)
            .expect("v3 resistance summary pair count overflowed");
        let cell_count = pair_count
            .checked_mul(2)
            .expect("v3 resistance summary cell count overflowed");
        Self {
            bacteria_count,
            drug_count,
            pair_count,
            cell_count,
        }
    }

    #[inline]
    pub fn bacteria_count(self) -> usize {
        self.bacteria_count
    }

    #[inline]
    pub fn drug_count(self) -> usize {
        self.drug_count
    }

    #[inline]
    pub fn pair_count(self) -> usize {
        self.pair_count
    }

    #[inline]
    pub fn cell_count(self) -> usize {
        self.cell_count
    }

    #[inline]
    fn compartment_range(self, compartment: ResistanceCompartment) -> std::ops::Range<usize> {
        let start = match compartment {
            ResistanceCompartment::Infection => 0,
            ResistanceCompartment::Microbiome => self.pair_count,
        };
        start..start + self.pair_count
    }

    #[inline]
    fn pair_index(self, bacteria: usize, drug: usize) -> usize {
        assert!(bacteria < self.bacteria_count);
        assert!(drug < self.drug_count);
        bacteria * self.drug_count + drug
    }
}

#[derive(Debug, Clone)]
pub struct DailyResistanceSummaryLog {
    layout: DailyResistanceSummaryLayout,
    persist_context: bool,
    epochs: Vec<u64>,
    sum_rows: Vec<f64>,
    positive_rows: Vec<u64>,
    hospital_acquired_sum_rows: Vec<f64>,
    hospitalized_positive_rows: Vec<u64>,
    // S67 (`any_r_sum_by_bacteria_drug_hospital`) is a required retained
    // plane whenever the resistance log is retained at all: it stores the
    // exact u16-grid numerator sum per pair (`sum_q`, official v1
    // `BoundedResistanceU16` stored-value mathematics), never an f64
    // accumulation. The optional contextual planes above stay gated by
    // `persist_context`.
    hospitalized_sum_q_rows: Vec<u64>,
}

impl DailyResistanceSummaryLog {
    pub(crate) fn new(layout: DailyResistanceSummaryLayout, persist_context: bool) -> Self {
        Self {
            layout,
            persist_context,
            epochs: Vec::new(),
            sum_rows: Vec::new(),
            positive_rows: Vec::new(),
            hospital_acquired_sum_rows: Vec::new(),
            hospitalized_positive_rows: Vec::new(),
            hospitalized_sum_q_rows: Vec::new(),
        }
    }

    #[inline]
    pub fn layout(&self) -> DailyResistanceSummaryLayout {
        self.layout
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.epochs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.epochs.is_empty()
    }

    #[inline]
    pub fn resident_bytes(&self) -> usize {
        self.epochs.capacity() * std::mem::size_of::<u64>()
            + self.sum_rows.capacity() * std::mem::size_of::<f64>()
            + self.positive_rows.capacity() * std::mem::size_of::<u64>()
            + self.hospital_acquired_sum_rows.capacity() * std::mem::size_of::<f64>()
            + self.hospitalized_positive_rows.capacity() * std::mem::size_of::<u64>()
            + self.hospitalized_sum_q_rows.capacity() * std::mem::size_of::<u64>()
    }

    pub fn fingerprint(&self) -> u64 {
        let mut fingerprint = 0xA076_1D64_78BD_642Fu64;
        for (row, &epoch) in self.epochs.iter().enumerate() {
            fingerprint = fingerprint.rotate_left(13) ^ epoch.wrapping_mul(0xE703_7ED1_A0B4_28DB);
            let start = row * self.layout.cell_count;
            let end = start + self.layout.cell_count;
            for (cell, (&sum, &positive)) in self.sum_rows[start..end]
                .iter()
                .zip(&self.positive_rows[start..end])
                .enumerate()
            {
                fingerprint = fingerprint.rotate_left(9)
                    ^ sum.to_bits()
                    ^ positive.rotate_left((cell % 63) as u32);
            }
            // S67 fingerprinting is outside the optional-context block: the
            // required plane is retained whenever the log is.
            let s67_start = row * self.layout.pair_count;
            let s67_end = s67_start + self.layout.pair_count;
            for &sum_q in &self.hospitalized_sum_q_rows[s67_start..s67_end] {
                fingerprint = fingerprint.rotate_left(7) ^ sum_q.rotate_left(19);
            }
            if self.persist_context {
                let context_start = row * self.layout.pair_count;
                let context_end = context_start + self.layout.pair_count;
                for (cell, (&sum, &positive)) in self.hospital_acquired_sum_rows
                    [context_start..context_end]
                    .iter()
                    .zip(&self.hospitalized_positive_rows[context_start..context_end])
                    .enumerate()
                {
                    fingerprint = fingerprint.rotate_left(7)
                        ^ sum.to_bits().rotate_left(19)
                        ^ positive.rotate_left((cell * 3 % 63) as u32);
                }
            }
        }
        fingerprint
    }

    pub fn row(&self, index: usize) -> Option<DailyResistanceSummaryRow<'_>> {
        let epoch = *self.epochs.get(index)?;
        let start = index * self.layout.cell_count;
        let end = start + self.layout.cell_count;
        let s67_start = index * self.layout.pair_count;
        let s67_end = s67_start + self.layout.pair_count;
        let (hospital_acquired_sums, hospitalized_positive) = if self.persist_context {
            let context_start = index * self.layout.pair_count;
            let context_end = context_start + self.layout.pair_count;
            (
                &self.hospital_acquired_sum_rows[context_start..context_end],
                &self.hospitalized_positive_rows[context_start..context_end],
            )
        } else {
            (
                &self.hospital_acquired_sum_rows[..0],
                &self.hospitalized_positive_rows[..0],
            )
        };
        Some(DailyResistanceSummaryRow {
            epoch,
            layout: self.layout,
            sums: &self.sum_rows[start..end],
            positive: &self.positive_rows[start..end],
            hospital_acquired_sums,
            hospitalized_positive,
            hospitalized_sum_q: &self.hospitalized_sum_q_rows[s67_start..s67_end],
        })
    }

    pub(crate) fn reserve_rows(&mut self, rows: usize) {
        let cells = rows
            .checked_mul(self.layout.cell_count)
            .expect("v3 resistance summary row reservation overflowed");
        self.epochs.reserve_exact(rows);
        self.sum_rows.reserve_exact(cells);
        self.positive_rows.reserve_exact(cells);
        let s67_cells = rows
            .checked_mul(self.layout.pair_count)
            .expect("v3 S67 resistance summary row reservation overflowed");
        self.hospitalized_sum_q_rows.reserve_exact(s67_cells);
        if self.persist_context {
            let context_cells = rows
                .checked_mul(self.layout.pair_count)
                .expect("v3 contextual resistance summary row reservation overflowed");
            self.hospital_acquired_sum_rows.reserve_exact(context_cells);
            self.hospitalized_positive_rows.reserve_exact(context_cells);
        }
    }

    pub(crate) fn push(
        &mut self,
        epoch: u64,
        sums: &[f64],
        positive: &[u64],
        hospital_acquired_sums: &[f64],
        hospitalized_positive: &[u64],
        hospitalized_sum_q: &[u64],
    ) {
        assert_eq!(sums.len(), self.layout.cell_count);
        assert_eq!(positive.len(), self.layout.cell_count);
        let expected_context_cells = self
            .persist_context
            .then_some(self.layout.pair_count)
            .unwrap_or(0);
        assert_eq!(hospital_acquired_sums.len(), expected_context_cells);
        assert_eq!(hospitalized_positive.len(), expected_context_cells);
        // The required S67 plane is always full-width at push: `push` only
        // runs when the base resistance summary is retained.
        assert_eq!(hospitalized_sum_q.len(), self.layout.pair_count);
        self.epochs.push(epoch);
        self.sum_rows.extend_from_slice(sums);
        self.positive_rows.extend_from_slice(positive);
        self.hospitalized_sum_q_rows
            .extend_from_slice(hospitalized_sum_q);
        if self.persist_context {
            self.hospital_acquired_sum_rows
                .extend_from_slice(hospital_acquired_sums);
            self.hospitalized_positive_rows
                .extend_from_slice(hospitalized_positive);
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DailyResistanceSummaryRow<'a> {
    epoch: u64,
    layout: DailyResistanceSummaryLayout,
    sums: &'a [f64],
    positive: &'a [u64],
    hospital_acquired_sums: &'a [f64],
    hospitalized_positive: &'a [u64],
    hospitalized_sum_q: &'a [u64],
}

impl<'a> DailyResistanceSummaryRow<'a> {
    #[inline]
    pub fn epoch(self) -> u64 {
        self.epoch
    }

    #[inline]
    pub fn sum_by_pair(self, compartment: ResistanceCompartment) -> &'a [f64] {
        let range = self.layout.compartment_range(compartment);
        &self.sums[range]
    }

    #[inline]
    pub fn positive_by_pair(self, compartment: ResistanceCompartment) -> &'a [u64] {
        let range = self.layout.compartment_range(compartment);
        &self.positive[range]
    }

    #[inline]
    pub fn hospital_acquired_sum_by_pair(self) -> &'a [f64] {
        self.hospital_acquired_sums
    }

    #[inline]
    pub fn hospitalized_positive_by_pair(self) -> &'a [u64] {
        self.hospitalized_positive
    }

    /// Required S67 plane: exact per-pair sums of the official v1
    /// `BoundedResistanceU16` u16-grid numerators.
    #[inline]
    pub fn hospitalized_sum_q_by_pair(self) -> &'a [u64] {
        self.hospitalized_sum_q
    }

    #[inline]
    pub fn sum(self, compartment: ResistanceCompartment, bacteria: usize, drug: usize) -> f64 {
        let range = self.layout.compartment_range(compartment);
        self.sums[range.start + self.layout.pair_index(bacteria, drug)]
    }

    #[inline]
    pub fn positive(self, compartment: ResistanceCompartment, bacteria: usize, drug: usize) -> u64 {
        let range = self.layout.compartment_range(compartment);
        self.positive[range.start + self.layout.pair_index(bacteria, drug)]
    }

    #[inline]
    pub fn hospital_acquired_sum(self, bacteria: usize, drug: usize) -> f64 {
        self.hospital_acquired_sums[self.layout.pair_index(bacteria, drug)]
    }

    #[inline]
    pub fn hospitalized_positive(self, bacteria: usize, drug: usize) -> u64 {
        self.hospitalized_positive[self.layout.pair_index(bacteria, drug)]
    }

    /// Exact S67 numerator for one pair (sum of u16-grid stored values).
    #[inline]
    pub fn hospitalized_sum_q(self, bacteria: usize, drug: usize) -> u64 {
        self.hospitalized_sum_q[self.layout.pair_index(bacteria, drug)]
    }

    /// Single conversion at the external numeric boundary: official v1's
    /// loaded value is `q / 65535.0`. The v1 parsed-value
    /// comparison rule is `abs(v3 - v1) <= 1e-10 * max(1, abs(v1), abs(v3))`;
    /// byte-identical v1 CSV text is NOT claimed (v1 sums the loaded values
    /// in its own chunked f64 order before formatting).
    #[inline]
    pub fn hospitalized_sum(self, bacteria: usize, drug: usize) -> f64 {
        self.hospitalized_sum_q(bacteria, drug) as f64 / u16::MAX as f64
    }

    /// Whole-row conversion at the external numeric boundary, one exact
    /// `q as f64 / 65535.0` per cell.
    #[inline]
    pub fn hospitalized_sum_by_pair(self) -> impl Iterator<Item = f64> + 'a {
        self.hospitalized_sum_q
            .iter()
            .map(|&sum_q| sum_q as f64 / u16::MAX as f64)
    }

    #[inline]
    pub fn community_positive(self, bacteria: usize, drug: usize) -> u64 {
        self.positive(ResistanceCompartment::Infection, bacteria, drug)
            .checked_sub(self.hospitalized_positive(bacteria, drug))
            .expect("v3 hospitalized resistant count exceeds total")
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DailyGenotypeDetailSummaryLayout {
    bacteria_count: usize,
    drug_count: usize,
    mechanism_count: usize,
    pair_count: usize,
    mechanism_cell_count: usize,
}

impl DailyGenotypeDetailSummaryLayout {
    pub fn new(bacteria_count: usize, drug_count: usize, mechanism_count: usize) -> Self {
        let pair_count = bacteria_count
            .checked_mul(drug_count)
            .expect("v3 genotype-detail pair count overflowed");
        let mechanism_cell_count = bacteria_count
            .checked_mul(mechanism_count)
            .expect("v3 genotype-detail mechanism count overflowed");
        Self {
            bacteria_count,
            drug_count,
            mechanism_count,
            pair_count,
            mechanism_cell_count,
        }
    }

    #[inline]
    pub fn bacteria_count(self) -> usize {
        self.bacteria_count
    }

    #[inline]
    pub fn drug_count(self) -> usize {
        self.drug_count
    }

    #[inline]
    pub fn mechanism_count(self) -> usize {
        self.mechanism_count
    }

    #[inline]
    pub fn pair_count(self) -> usize {
        self.pair_count
    }

    #[inline]
    pub fn mechanism_cell_count(self) -> usize {
        self.mechanism_cell_count
    }

    #[inline]
    fn pair_index(self, bacteria: usize, drug: usize) -> usize {
        assert!(bacteria < self.bacteria_count);
        assert!(drug < self.drug_count);
        bacteria * self.drug_count + drug
    }

    #[inline]
    fn mechanism_index(self, bacteria: usize, mechanism: usize) -> usize {
        assert!(bacteria < self.bacteria_count);
        assert!(mechanism < self.mechanism_count);
        bacteria * self.mechanism_count + mechanism
    }
}

#[derive(Debug, Clone)]
pub struct DailyGenotypeDetailSummaryLog {
    layout: DailyGenotypeDetailSummaryLayout,
    epochs: Vec<u64>,
    mic_sum_rows: Vec<f64>,
    mic_lt2_rows: Vec<u64>,
    mechanism_rows: Vec<u64>,
    microbiome_resistant_rows: Vec<u64>,
    microbiome_minority_rows: Vec<u64>,
    microbiome_majority_rows: Vec<u64>,
}

impl DailyGenotypeDetailSummaryLog {
    pub(crate) fn new(layout: DailyGenotypeDetailSummaryLayout) -> Self {
        Self {
            layout,
            epochs: Vec::new(),
            mic_sum_rows: Vec::new(),
            mic_lt2_rows: Vec::new(),
            mechanism_rows: Vec::new(),
            microbiome_resistant_rows: Vec::new(),
            microbiome_minority_rows: Vec::new(),
            microbiome_majority_rows: Vec::new(),
        }
    }

    #[inline]
    pub fn layout(&self) -> DailyGenotypeDetailSummaryLayout {
        self.layout
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.epochs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.epochs.is_empty()
    }

    #[inline]
    pub fn resident_bytes(&self) -> usize {
        self.epochs.capacity() * std::mem::size_of::<u64>()
            + self.mic_sum_rows.capacity() * std::mem::size_of::<f64>()
            + self.mic_lt2_rows.capacity() * std::mem::size_of::<u64>()
            + self.mechanism_rows.capacity() * std::mem::size_of::<u64>()
            + self.microbiome_resistant_rows.capacity() * std::mem::size_of::<u64>()
            + self.microbiome_minority_rows.capacity() * std::mem::size_of::<u64>()
            + self.microbiome_majority_rows.capacity() * std::mem::size_of::<u64>()
    }

    pub fn fingerprint(&self) -> u64 {
        let mut fingerprint = 0x6A09_E667_F3BC_C909u64;
        for (row, &epoch) in self.epochs.iter().enumerate() {
            fingerprint = fingerprint.rotate_left(13) ^ epoch.wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let pair_start = row * self.layout.pair_count;
            let pair_end = pair_start + self.layout.pair_count;
            for (cell, (&mic, &lt2)) in self.mic_sum_rows[pair_start..pair_end]
                .iter()
                .zip(&self.mic_lt2_rows[pair_start..pair_end])
                .enumerate()
            {
                fingerprint = fingerprint.rotate_left(9)
                    ^ mic.to_bits()
                    ^ lt2.rotate_left((cell % 63) as u32);
            }
            let mechanism_start = row * self.layout.mechanism_cell_count;
            let mechanism_end = mechanism_start + self.layout.mechanism_cell_count;
            for (cell, &count) in self.mechanism_rows[mechanism_start..mechanism_end]
                .iter()
                .enumerate()
            {
                fingerprint =
                    fingerprint.rotate_left(7) ^ count.rotate_left((cell * 3 % 63) as u32);
            }
            let bacteria_start = row * self.layout.bacteria_count;
            let bacteria_end = bacteria_start + self.layout.bacteria_count;
            for (bacteria, ((&resistant, &minority), &majority)) in self.microbiome_resistant_rows
                [bacteria_start..bacteria_end]
                .iter()
                .zip(&self.microbiome_minority_rows[bacteria_start..bacteria_end])
                .zip(&self.microbiome_majority_rows[bacteria_start..bacteria_end])
                .enumerate()
            {
                fingerprint = fingerprint.rotate_left(11)
                    ^ resistant
                    ^ minority.rotate_left((bacteria * 5 % 63) as u32)
                    ^ majority.rotate_left((bacteria * 7 % 63) as u32);
            }
        }
        fingerprint
    }

    pub fn row(&self, index: usize) -> Option<DailyGenotypeDetailSummaryRow<'_>> {
        let epoch = *self.epochs.get(index)?;
        let pair_start = index * self.layout.pair_count;
        let pair_end = pair_start + self.layout.pair_count;
        let mechanism_start = index * self.layout.mechanism_cell_count;
        let mechanism_end = mechanism_start + self.layout.mechanism_cell_count;
        let bacteria_start = index * self.layout.bacteria_count;
        let bacteria_end = bacteria_start + self.layout.bacteria_count;
        Some(DailyGenotypeDetailSummaryRow {
            epoch,
            layout: self.layout,
            mic_sums: &self.mic_sum_rows[pair_start..pair_end],
            mic_lt2: &self.mic_lt2_rows[pair_start..pair_end],
            mechanism_counts: &self.mechanism_rows[mechanism_start..mechanism_end],
            microbiome_resistant: &self.microbiome_resistant_rows[bacteria_start..bacteria_end],
            microbiome_minority: &self.microbiome_minority_rows[bacteria_start..bacteria_end],
            microbiome_majority: &self.microbiome_majority_rows[bacteria_start..bacteria_end],
        })
    }

    pub(crate) fn reserve_rows(&mut self, rows: usize) {
        let pair_cells = rows
            .checked_mul(self.layout.pair_count)
            .expect("v3 genotype-detail pair reservation overflowed");
        let mechanism_cells = rows
            .checked_mul(self.layout.mechanism_cell_count)
            .expect("v3 genotype-detail mechanism reservation overflowed");
        let bacteria_cells = rows
            .checked_mul(self.layout.bacteria_count)
            .expect("v3 genotype-detail bacteria reservation overflowed");
        self.epochs.reserve_exact(rows);
        self.mic_sum_rows.reserve_exact(pair_cells);
        self.mic_lt2_rows.reserve_exact(pair_cells);
        self.mechanism_rows.reserve_exact(mechanism_cells);
        self.microbiome_resistant_rows.reserve_exact(bacteria_cells);
        self.microbiome_minority_rows.reserve_exact(bacteria_cells);
        self.microbiome_majority_rows.reserve_exact(bacteria_cells);
    }

    pub(crate) fn push(
        &mut self,
        epoch: u64,
        mic_sums: &[f64],
        mic_lt2: &[u64],
        mechanism_counts: &[u64],
        microbiome_resistant: &[u64],
        microbiome_majority: &[u64],
    ) {
        assert_eq!(mic_sums.len(), self.layout.pair_count);
        assert_eq!(mic_lt2.len(), self.layout.pair_count);
        assert_eq!(mechanism_counts.len(), self.layout.mechanism_cell_count);
        assert_eq!(microbiome_resistant.len(), self.layout.bacteria_count);
        assert_eq!(microbiome_majority.len(), self.layout.bacteria_count);
        self.epochs.push(epoch);
        self.mic_sum_rows.extend_from_slice(mic_sums);
        self.mic_lt2_rows.extend_from_slice(mic_lt2);
        self.mechanism_rows.extend_from_slice(mechanism_counts);
        self.microbiome_resistant_rows
            .extend_from_slice(microbiome_resistant);
        self.microbiome_majority_rows
            .extend_from_slice(microbiome_majority);
        self.microbiome_minority_rows.extend(
            microbiome_resistant
                .iter()
                .zip(microbiome_majority)
                .map(|(&resistant, &majority)| {
                    resistant
                        .checked_sub(majority)
                        .expect("v3 microbiome majority count exceeds resistant count")
                }),
        );
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DailyGenotypeDetailSummaryRow<'a> {
    epoch: u64,
    layout: DailyGenotypeDetailSummaryLayout,
    mic_sums: &'a [f64],
    mic_lt2: &'a [u64],
    mechanism_counts: &'a [u64],
    microbiome_resistant: &'a [u64],
    microbiome_minority: &'a [u64],
    microbiome_majority: &'a [u64],
}

impl<'a> DailyGenotypeDetailSummaryRow<'a> {
    #[inline]
    pub fn epoch(self) -> u64 {
        self.epoch
    }

    #[inline]
    pub fn mic_sum_by_pair(self) -> &'a [f64] {
        self.mic_sums
    }

    #[inline]
    pub fn mic_lt2_by_pair(self) -> &'a [u64] {
        self.mic_lt2
    }

    #[inline]
    pub fn mechanism_counts(self) -> &'a [u64] {
        self.mechanism_counts
    }

    #[inline]
    pub fn microbiome_resistant_by_bacteria(self) -> &'a [u64] {
        self.microbiome_resistant
    }

    #[inline]
    pub fn microbiome_minority_by_bacteria(self) -> &'a [u64] {
        self.microbiome_minority
    }

    #[inline]
    pub fn microbiome_majority_by_bacteria(self) -> &'a [u64] {
        self.microbiome_majority
    }

    #[inline]
    pub fn mic_sum(self, bacteria: usize, drug: usize) -> f64 {
        self.mic_sums[self.layout.pair_index(bacteria, drug)]
    }

    #[inline]
    pub fn mic_lt2(self, bacteria: usize, drug: usize) -> u64 {
        self.mic_lt2[self.layout.pair_index(bacteria, drug)]
    }

    #[inline]
    pub fn mechanism_count(self, bacteria: usize, mechanism: usize) -> u64 {
        self.mechanism_counts[self.layout.mechanism_index(bacteria, mechanism)]
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
/// Current-v1 applied-stage and post-rule potential-activity fields, in
/// public schema order.
pub enum DailyActivityField {
    AppliedActivity,
    MaxPossibleAppliedActivity,
    AppliedExposurePotencyRetained,
    AppliedExposurePotency,
    /// S15: post-rule potential activity of introduced, selection-eligible
    /// drugs against every active infection profile.
    PotentialActivityExistingDrugs,
    /// S16: the corresponding no-resistance maximum.
    MaxPossiblePotentialActivityExistingDrugs,
}

impl DailyActivityField {
    pub const COUNT: usize = Self::MaxPossiblePotentialActivityExistingDrugs as usize + 1;
    pub const ALL: [Self; Self::COUNT] = [
        Self::AppliedActivity,
        Self::MaxPossibleAppliedActivity,
        Self::AppliedExposurePotencyRetained,
        Self::AppliedExposurePotency,
        Self::PotentialActivityExistingDrugs,
        Self::MaxPossiblePotentialActivityExistingDrugs,
    ];
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DailyActivitySummaryLayout {
    bacteria_count: usize,
    value_count: usize,
}

impl DailyActivitySummaryLayout {
    pub fn new(bacteria_count: usize) -> Self {
        let value_count = bacteria_count
            .checked_mul(DailyActivityField::COUNT)
            .expect("v3 activity summary value count overflowed");
        Self {
            bacteria_count,
            value_count,
        }
    }

    #[inline]
    pub fn bacteria_count(self) -> usize {
        self.bacteria_count
    }

    #[inline]
    pub fn value_count(self) -> usize {
        self.value_count
    }

    #[inline]
    fn field_range(self, field: DailyActivityField) -> std::ops::Range<usize> {
        let start = field as usize * self.bacteria_count;
        start..start + self.bacteria_count
    }
}

#[derive(Debug, Clone)]
pub struct DailyActivitySummaryLog {
    layout: DailyActivitySummaryLayout,
    epochs: Vec<u64>,
    value_rows: Vec<f64>,
}

impl DailyActivitySummaryLog {
    pub(crate) fn new(layout: DailyActivitySummaryLayout) -> Self {
        Self {
            layout,
            epochs: Vec::new(),
            value_rows: Vec::new(),
        }
    }

    #[inline]
    pub fn layout(&self) -> DailyActivitySummaryLayout {
        self.layout
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.epochs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.epochs.is_empty()
    }

    #[inline]
    pub fn resident_bytes(&self) -> usize {
        self.epochs.capacity() * std::mem::size_of::<u64>()
            + self.value_rows.capacity() * std::mem::size_of::<f64>()
    }

    pub fn fingerprint(&self) -> u64 {
        let mut fingerprint = 0xE703_7ED1_A0B4_28DBu64;
        for (row, &epoch) in self.epochs.iter().enumerate() {
            fingerprint = fingerprint.rotate_left(13) ^ epoch.wrapping_mul(0xA076_1D64_78BD_642F);
            let start = row * self.layout.value_count;
            for (cell, &value) in self.value_rows[start..start + self.layout.value_count]
                .iter()
                .enumerate()
            {
                fingerprint = fingerprint.rotate_left(9)
                    ^ value
                        .to_bits()
                        .rotate_left((cell % u64::BITS as usize) as u32);
            }
        }
        fingerprint
    }

    pub fn row(&self, index: usize) -> Option<DailyActivitySummaryRow<'_>> {
        let epoch = *self.epochs.get(index)?;
        let start = index * self.layout.value_count;
        Some(DailyActivitySummaryRow {
            epoch,
            layout: self.layout,
            values: &self.value_rows[start..start + self.layout.value_count],
        })
    }

    fn reserve_rows(&mut self, rows: usize) {
        let values = rows
            .checked_mul(self.layout.value_count)
            .expect("v3 activity summary row reservation overflowed");
        self.epochs.reserve_exact(rows);
        self.value_rows.reserve_exact(values);
    }

    pub(crate) fn push(&mut self, epoch: u64, values: &[f64]) {
        assert_eq!(values.len(), self.layout.value_count);
        self.epochs.push(epoch);
        self.value_rows.extend_from_slice(values);
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DailyActivitySummaryRow<'a> {
    epoch: u64,
    layout: DailyActivitySummaryLayout,
    values: &'a [f64],
}

impl<'a> DailyActivitySummaryRow<'a> {
    #[inline]
    pub fn epoch(self) -> u64 {
        self.epoch
    }

    #[inline]
    pub fn by_bacteria(self, field: DailyActivityField) -> &'a [f64] {
        let range = self.layout.field_range(field);
        &self.values[range]
    }

    #[inline]
    pub fn value(self, field: DailyActivityField, bacteria: usize) -> f64 {
        assert!(bacteria < self.layout.bacteria_count);
        self.values[self.layout.field_range(field).start + bacteria]
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyTestingField {
    IdentifiedInfections,
    ResistanceTestedInfections,
}

impl DailyTestingField {
    pub const COUNT: usize = Self::ResistanceTestedInfections as usize + 1;
    pub const ALL: [Self; Self::COUNT] =
        [Self::IdentifiedInfections, Self::ResistanceTestedInfections];
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DailyTestingSummaryLayout {
    bacteria_count: usize,
    count_len: usize,
}

impl DailyTestingSummaryLayout {
    pub fn new(bacteria_count: usize) -> Self {
        let count_len = bacteria_count
            .checked_mul(DailyTestingField::COUNT)
            .expect("v3 testing summary count overflowed");
        Self {
            bacteria_count,
            count_len,
        }
    }

    #[inline]
    pub fn bacteria_count(self) -> usize {
        self.bacteria_count
    }

    #[inline]
    pub fn count_len(self) -> usize {
        self.count_len
    }

    #[inline]
    fn field_range(self, field: DailyTestingField) -> std::ops::Range<usize> {
        let start = field as usize * self.bacteria_count;
        start..start + self.bacteria_count
    }
}

#[derive(Debug, Clone)]
pub struct DailyTestingSummaryLog {
    layout: DailyTestingSummaryLayout,
    epochs: Vec<u64>,
    count_rows: Vec<u64>,
}

impl DailyTestingSummaryLog {
    pub(crate) fn new(layout: DailyTestingSummaryLayout) -> Self {
        Self {
            layout,
            epochs: Vec::new(),
            count_rows: Vec::new(),
        }
    }

    #[inline]
    pub fn layout(&self) -> DailyTestingSummaryLayout {
        self.layout
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.epochs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.epochs.is_empty()
    }

    #[inline]
    pub fn resident_bytes(&self) -> usize {
        self.epochs.capacity() * std::mem::size_of::<u64>()
            + self.count_rows.capacity() * std::mem::size_of::<u64>()
    }

    pub fn fingerprint(&self) -> u64 {
        let mut fingerprint = 0x8EBC_6AF0_9C88_C6E3u64;
        for (row, &epoch) in self.epochs.iter().enumerate() {
            fingerprint = fingerprint.rotate_left(17) ^ epoch.wrapping_mul(0x5899_65CC_7537_4CC3);
            let start = row * self.layout.count_len;
            for (cell, &count) in self.count_rows[start..start + self.layout.count_len]
                .iter()
                .enumerate()
            {
                fingerprint = fingerprint.rotate_left(11)
                    ^ count.wrapping_add((cell as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            }
        }
        fingerprint
    }

    pub fn row(&self, index: usize) -> Option<DailyTestingSummaryRow<'_>> {
        let epoch = *self.epochs.get(index)?;
        let start = index * self.layout.count_len;
        Some(DailyTestingSummaryRow {
            epoch,
            layout: self.layout,
            counts: &self.count_rows[start..start + self.layout.count_len],
        })
    }

    fn reserve_rows(&mut self, rows: usize) {
        let counts = rows
            .checked_mul(self.layout.count_len)
            .expect("v3 testing summary row reservation overflowed");
        self.epochs.reserve_exact(rows);
        self.count_rows.reserve_exact(counts);
    }

    pub(crate) fn push(&mut self, epoch: u64, counts: &[u64]) {
        assert_eq!(counts.len(), self.layout.count_len);
        self.epochs.push(epoch);
        self.count_rows.extend_from_slice(counts);
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DailyTestingSummaryRow<'a> {
    epoch: u64,
    layout: DailyTestingSummaryLayout,
    counts: &'a [u64],
}

impl<'a> DailyTestingSummaryRow<'a> {
    #[inline]
    pub fn epoch(self) -> u64 {
        self.epoch
    }

    #[inline]
    pub fn by_bacteria(self, field: DailyTestingField) -> &'a [u64] {
        let range = self.layout.field_range(field);
        &self.counts[range]
    }

    #[inline]
    pub fn count(self, field: DailyTestingField, bacteria: usize) -> u64 {
        assert!(bacteria < self.layout.bacteria_count);
        self.counts[self.layout.field_range(field).start + bacteria]
    }
}

/// Fields of the per-day current-state stock plane (official v1
/// `ed0243b4` families S58/S60/S68/S69/B13/B10/B25/S81/S83/S84/S85/S89) and the applied-exposure
/// infection-day counters (S19/S20). `OnDrugByDrug`,
/// `InfectedOnDrugByPair`, `InfectedAndOnDrugPeople`, and
/// `WithResistancePeople`, `InfectedOnAnyDrugByBacteria` (S69), and both
/// syndrome fields are post-rule current state. Regional and care stocks
/// receive the schema-6 start-of-day classification correction at publication.
/// `ExposedInfectionDays` (S19) and `EffectiveExposedInfectionDays` (S20)
/// are per-day flows accumulated once per observable infection inside the
/// `apply_activity` traversal and reset at that stage's start; they publish
/// from the live row like the post-rule stocks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyCurrentStateField {
    OnDrugByDrug,
    InfectedOnDrugByPair,
    InfectedOnAnyDrugByBacteria,
    InfectedAndOnDrugPeople,
    ExposedInfectionDays,
    EffectiveExposedInfectionDays,
    WithResistancePeople,
    /// S81: distinct living people assigned to their first valid active
    /// infection syndrome in canonical bacteria order.
    InfectedPeopleBySyndrome,
    /// S83: active (person, bacterium) records by bacterium and syndrome.
    InfectionsByBacteriaSyndrome,
    /// S68: living people by effective-current region and current drug bit,
    /// flattened region-major, drug-minor.
    OnDrugByRegionDrug,
    /// Shared B25/S84/S89 stock: living people by effective-current region
    /// and exact v1 age group, flattened region-major, age-minor.
    LivingByRegionAge,
    /// S85: currently hospitalized living people by effective-current region.
    HospitalizedByRegion,
}

impl DailyCurrentStateField {
    pub const COUNT: usize = Self::HospitalizedByRegion as usize + 1;
    pub const ALL: [Self; Self::COUNT] = [
        Self::OnDrugByDrug,
        Self::InfectedOnDrugByPair,
        Self::InfectedOnAnyDrugByBacteria,
        Self::InfectedAndOnDrugPeople,
        Self::ExposedInfectionDays,
        Self::EffectiveExposedInfectionDays,
        Self::WithResistancePeople,
        Self::InfectedPeopleBySyndrome,
        Self::InfectionsByBacteriaSyndrome,
        Self::OnDrugByRegionDrug,
        Self::LivingByRegionAge,
        Self::HospitalizedByRegion,
    ];
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DailyCurrentStateSummaryLayout {
    bacteria_count: usize,
    drug_count: usize,
    pair_count: usize,
    count_len: usize,
}

impl DailyCurrentStateSummaryLayout {
    pub fn new(bacteria_count: usize, drug_count: usize) -> Self {
        let pair_count = bacteria_count
            .checked_mul(drug_count)
            .expect("v3 current-state summary pair count overflowed");
        let count_len = drug_count
            .checked_add(pair_count)
            .and_then(|count| count.checked_add(bacteria_count))
            .and_then(|count| count.checked_add(1))
            .and_then(|count| count.checked_add(bacteria_count))
            .and_then(|count| count.checked_add(bacteria_count))
            .and_then(|count| count.checked_add(1))
            .and_then(|count| count.checked_add(V1_OUTPUT_SYNDROME_COUNT))
            .and_then(|count| {
                bacteria_count
                    .checked_mul(V1_OUTPUT_SYNDROME_COUNT)
                    .and_then(|cells| count.checked_add(cells))
            })
            .and_then(|count| {
                drug_count
                    .checked_mul(V1_OUTPUT_REGION_COUNT)
                    .and_then(|cells| count.checked_add(cells))
            })
            .and_then(|count| {
                V1_OUTPUT_REGION_COUNT
                    .checked_mul(V1_OUTPUT_AGE_GROUP_COUNT)
                    .and_then(|cells| count.checked_add(cells))
            })
            .and_then(|count| count.checked_add(V1_OUTPUT_REGION_COUNT))
            .expect("v3 current-state summary count overflowed");
        Self {
            bacteria_count,
            drug_count,
            pair_count,
            count_len,
        }
    }

    #[inline]
    pub fn bacteria_count(self) -> usize {
        self.bacteria_count
    }

    #[inline]
    pub fn drug_count(self) -> usize {
        self.drug_count
    }

    #[inline]
    pub fn pair_count(self) -> usize {
        self.pair_count
    }

    #[inline]
    pub fn count_len(self) -> usize {
        self.count_len
    }

    #[inline]
    pub fn field_range(self, field: DailyCurrentStateField) -> std::ops::Range<usize> {
        let stocks_end = self.drug_count + self.pair_count + self.bacteria_count;
        let syndrome_end = stocks_end
            + 2
            + 2 * self.bacteria_count
            + V1_OUTPUT_SYNDROME_COUNT
            + self.bacteria_count * V1_OUTPUT_SYNDROME_COUNT;
        let regional_drug_cells = V1_OUTPUT_REGION_COUNT * self.drug_count;
        let regional_age_cells = V1_OUTPUT_REGION_COUNT * V1_OUTPUT_AGE_GROUP_COUNT;
        let (start, len) = match field {
            DailyCurrentStateField::OnDrugByDrug => (0, self.drug_count),
            DailyCurrentStateField::InfectedOnDrugByPair => (self.drug_count, self.pair_count),
            DailyCurrentStateField::InfectedOnAnyDrugByBacteria => {
                (self.drug_count + self.pair_count, self.bacteria_count)
            }
            DailyCurrentStateField::InfectedAndOnDrugPeople => (stocks_end, 1),
            DailyCurrentStateField::ExposedInfectionDays => (stocks_end + 1, self.bacteria_count),
            DailyCurrentStateField::EffectiveExposedInfectionDays => {
                (stocks_end + 1 + self.bacteria_count, self.bacteria_count)
            }
            DailyCurrentStateField::WithResistancePeople => {
                (stocks_end + 1 + 2 * self.bacteria_count, 1)
            }
            DailyCurrentStateField::InfectedPeopleBySyndrome => (
                stocks_end + 2 + 2 * self.bacteria_count,
                V1_OUTPUT_SYNDROME_COUNT,
            ),
            DailyCurrentStateField::InfectionsByBacteriaSyndrome => (
                stocks_end + 2 + 2 * self.bacteria_count + V1_OUTPUT_SYNDROME_COUNT,
                self.bacteria_count * V1_OUTPUT_SYNDROME_COUNT,
            ),
            DailyCurrentStateField::OnDrugByRegionDrug => (syndrome_end, regional_drug_cells),
            DailyCurrentStateField::LivingByRegionAge => {
                (syndrome_end + regional_drug_cells, regional_age_cells)
            }
            DailyCurrentStateField::HospitalizedByRegion => (
                syndrome_end + regional_drug_cells + regional_age_cells,
                V1_OUTPUT_REGION_COUNT,
            ),
        };
        start..start + len
    }
}

#[derive(Debug, Clone)]
pub struct DailyCurrentStateSummaryLog {
    layout: DailyCurrentStateSummaryLayout,
    epochs: Vec<u64>,
    count_rows: Vec<u64>,
}

impl DailyCurrentStateSummaryLog {
    pub(crate) fn new(layout: DailyCurrentStateSummaryLayout) -> Self {
        Self {
            layout,
            epochs: Vec::new(),
            count_rows: Vec::new(),
        }
    }

    #[inline]
    pub fn layout(&self) -> DailyCurrentStateSummaryLayout {
        self.layout
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.epochs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.epochs.is_empty()
    }

    #[inline]
    pub fn resident_bytes(&self) -> usize {
        self.epochs.capacity() * std::mem::size_of::<u64>()
            + self.count_rows.capacity() * std::mem::size_of::<u64>()
    }

    pub fn fingerprint(&self) -> u64 {
        let mut fingerprint = 0xC2B2_AE3D_27D4_EB4Fu64;
        for (row, &epoch) in self.epochs.iter().enumerate() {
            fingerprint = fingerprint.rotate_left(17) ^ epoch.wrapping_mul(0x5899_65CC_7537_4CC3);
            let start = row * self.layout.count_len;
            for (cell, &count) in self.count_rows[start..start + self.layout.count_len]
                .iter()
                .enumerate()
            {
                fingerprint = fingerprint.rotate_left(11)
                    ^ count.wrapping_add((cell as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            }
        }
        fingerprint
    }

    pub fn row(&self, index: usize) -> Option<DailyCurrentStateSummaryRow<'_>> {
        let epoch = *self.epochs.get(index)?;
        let start = index * self.layout.count_len;
        Some(DailyCurrentStateSummaryRow {
            epoch,
            layout: self.layout,
            counts: &self.count_rows[start..start + self.layout.count_len],
        })
    }

    fn reserve_rows(&mut self, rows: usize) {
        let counts = rows
            .checked_mul(self.layout.count_len)
            .expect("v3 current-state summary row reservation overflowed");
        self.epochs.reserve_exact(rows);
        self.count_rows.reserve_exact(counts);
    }

    pub(crate) fn push(&mut self, epoch: u64, counts: &[u64]) {
        assert_eq!(counts.len(), self.layout.count_len);
        self.epochs.push(epoch);
        self.count_rows.extend_from_slice(counts);
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DailyCurrentStateSummaryRow<'a> {
    epoch: u64,
    layout: DailyCurrentStateSummaryLayout,
    counts: &'a [u64],
}

impl<'a> DailyCurrentStateSummaryRow<'a> {
    #[inline]
    pub fn epoch(self) -> u64 {
        self.epoch
    }

    #[inline]
    pub fn counts(self, field: DailyCurrentStateField) -> &'a [u64] {
        let range = self.layout.field_range(field);
        &self.counts[range]
    }

    #[inline]
    pub fn on_drug_by_drug(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::OnDrugByDrug)
    }

    #[inline]
    pub fn infected_on_drug_by_pair(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::InfectedOnDrugByPair)
    }

    #[inline]
    pub fn infected_on_any_drug_by_bacteria(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::InfectedOnAnyDrugByBacteria)
    }

    #[inline]
    pub fn infected_and_on_drug_people(self) -> u64 {
        self.counts[self
            .layout
            .field_range(DailyCurrentStateField::InfectedAndOnDrugPeople)
            .start]
    }

    /// S19 `antibiotic_exposed_infection_days_by_bacteria` elements.
    #[inline]
    pub fn exposed_infection_days(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::ExposedInfectionDays)
    }

    /// S20 `effective_antibiotic_exposed_infection_days_by_bacteria`
    /// elements.
    #[inline]
    pub fn effective_exposed_infection_days(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::EffectiveExposedInfectionDays)
    }

    /// B10 `total_with_resistance`.
    #[inline]
    pub fn with_resistance_people(self) -> u64 {
        self.counts[self
            .layout
            .field_range(DailyCurrentStateField::WithResistancePeople)
            .start]
    }

    /// S81 `syndrome_<1..10>_infected`.
    #[inline]
    pub fn infected_people_by_syndrome(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::InfectedPeopleBySyndrome)
    }

    /// S83 `{bacteria}_syndrome_<1..10>_infected`, flattened in canonical
    /// bacteria-major, syndrome-minor order.
    #[inline]
    pub fn infections_by_bacteria_syndrome(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::InfectionsByBacteriaSyndrome)
    }

    /// S68 `{region}_{drug}_currently_on_drug`, canonical region-major and
    /// drug-minor.
    #[inline]
    pub fn on_drug_by_region_drug(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::OnDrugByRegionDrug)
    }

    /// Shared regional-age stock behind B25/S84/S89, canonical region-major
    /// and age-minor.
    #[inline]
    pub fn living_by_region_age(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::LivingByRegionAge)
    }

    /// S85 `{region}_hospital_population`, canonical region order.
    #[inline]
    pub fn hospitalized_by_region(self) -> &'a [u64] {
        self.counts(DailyCurrentStateField::HospitalizedByRegion)
    }

    /// B25 five age counts, derived without heap allocation by summing the
    /// shared regional-age stock across canonical regions.
    pub fn living_by_age(self) -> [u64; V1_OUTPUT_AGE_GROUP_COUNT] {
        let regional = self.living_by_region_age();
        let mut result = [0u64; V1_OUTPUT_AGE_GROUP_COUNT];
        for region in 0..V1_OUTPUT_REGION_COUNT {
            for age_group in 0..V1_OUTPUT_AGE_GROUP_COUNT {
                result[age_group] = result[age_group]
                    .checked_add(regional[region * V1_OUTPUT_AGE_GROUP_COUNT + age_group])
                    .expect("v3 B25 regional-age derivation overflow");
            }
        }
        result
    }

    /// S84 six regional populations, derived without heap allocation from
    /// the same regional-age stock.
    pub fn living_by_region(self) -> [u64; V1_OUTPUT_REGION_COUNT] {
        let regional = self.living_by_region_age();
        let mut result = [0u64; V1_OUTPUT_REGION_COUNT];
        for region in 0..V1_OUTPUT_REGION_COUNT {
            let start = region * V1_OUTPUT_AGE_GROUP_COUNT;
            result[region] = regional[start..start + V1_OUTPUT_AGE_GROUP_COUNT]
                .iter()
                .try_fold(0u64, |total, &count| total.checked_add(count))
                .expect("v3 S84 regional-age derivation overflow");
        }
        result
    }

    /// One S89 regional age proportion. The caller renders the returned
    /// finite value with six decimal places; an empty region is exactly 0.0.
    #[inline]
    pub fn regional_age_proportion(self, region: usize, age_group: usize) -> f64 {
        assert!(region < V1_OUTPUT_REGION_COUNT);
        assert!(age_group < V1_OUTPUT_AGE_GROUP_COUNT);
        let regional = self.living_by_region_age();
        let start = region * V1_OUTPUT_AGE_GROUP_COUNT;
        let population = regional[start..start + V1_OUTPUT_AGE_GROUP_COUNT]
            .iter()
            .sum::<u64>();
        if population == 0 {
            0.0
        } else {
            regional[start + age_group] as f64 / population as f64
        }
    }
}

/// Public per-bacterium infection-context planes.
///
/// Official `13e99a3` semantics: each plane counts an infection
/// record once when its current level is strictly greater than
/// `INFECTION_EPS`. Carrier/non-carrier use current same-bacterium microbiome
/// presence, the hospital/community split uses the CURRENT care location (not
/// the immutable acquisition setting), and resistant planes use current
/// positive resistance in any drug lane.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub enum DailyInfectionContextField {
    CarrierInfections,
    NonCarrierInfections,
    CurrentlyHospitalizedInfections,
    CurrentlyCommunityInfections,
    ResistantCarrierInfections,
    ResistantNonCarrierInfections,
    ResistantCurrentlyHospitalizedInfections,
    ResistantCurrentlyCommunityInfections,
}

impl DailyInfectionContextField {
    pub const COUNT: usize = Self::ResistantCurrentlyCommunityInfections as usize + 1;
}

/// Incrementally maintained stocks behind the public planes.
///
/// Every stock is gated on the record's current level being strictly above
/// `INFECTION_EPS`; the eight public planes are derived from these six stocks
/// at commit time.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(usize)]
pub(crate) enum DailyInfectionContextStock {
    CarrierInfections,
    CurrentlyHospitalizedInfections,
    ResistantInfections,
    ResistantCarrierInfections,
    ResistantCurrentlyHospitalizedInfections,
    ActiveAboveEpsInfections,
}

impl DailyInfectionContextStock {
    const COUNT: usize = Self::ActiveAboveEpsInfections as usize + 1;
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DailyInfectionContextSummaryLayout {
    bacteria_count: usize,
    count_len: usize,
}

impl DailyInfectionContextSummaryLayout {
    pub fn new(bacteria_count: usize) -> Self {
        let count_len = bacteria_count
            .checked_mul(DailyInfectionContextField::COUNT)
            .expect("v3 infection-context summary count overflowed");
        Self {
            bacteria_count,
            count_len,
        }
    }

    #[inline]
    pub fn bacteria_count(self) -> usize {
        self.bacteria_count
    }

    #[inline]
    pub fn count_len(self) -> usize {
        self.count_len
    }

    #[inline]
    fn field_range(self, field: DailyInfectionContextField) -> std::ops::Range<usize> {
        let start = field as usize * self.bacteria_count;
        start..start + self.bacteria_count
    }
}

#[derive(Debug, Clone)]
pub struct DailyInfectionContextSummaryLog {
    layout: DailyInfectionContextSummaryLayout,
    epochs: Vec<u64>,
    count_rows: Vec<u64>,
}

impl DailyInfectionContextSummaryLog {
    pub(crate) fn new(layout: DailyInfectionContextSummaryLayout) -> Self {
        Self {
            layout,
            epochs: Vec::new(),
            count_rows: Vec::new(),
        }
    }

    #[inline]
    pub fn layout(&self) -> DailyInfectionContextSummaryLayout {
        self.layout
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.epochs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.epochs.is_empty()
    }

    #[inline]
    pub fn resident_bytes(&self) -> usize {
        self.epochs.capacity() * std::mem::size_of::<u64>()
            + self.count_rows.capacity() * std::mem::size_of::<u64>()
    }

    pub fn fingerprint(&self) -> u64 {
        let mut fingerprint = 0xA076_1D64_78BD_642Fu64;
        for (row, &epoch) in self.epochs.iter().enumerate() {
            fingerprint = fingerprint.rotate_left(17) ^ epoch.wrapping_mul(0x5899_65CC_7537_4CC3);
            let start = row * self.layout.count_len;
            for (cell, &count) in self.count_rows[start..start + self.layout.count_len]
                .iter()
                .enumerate()
            {
                fingerprint = fingerprint.rotate_left(11)
                    ^ count.wrapping_add((cell as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            }
        }
        fingerprint
    }

    pub fn row(&self, index: usize) -> Option<DailyInfectionContextSummaryRow<'_>> {
        let epoch = *self.epochs.get(index)?;
        let start = index * self.layout.count_len;
        Some(DailyInfectionContextSummaryRow {
            epoch,
            layout: self.layout,
            counts: &self.count_rows[start..start + self.layout.count_len],
        })
    }

    fn reserve_rows(&mut self, rows: usize) {
        let counts = rows
            .checked_mul(self.layout.count_len)
            .expect("v3 infection-context summary row reservation overflowed");
        self.epochs.reserve_exact(rows);
        self.count_rows.reserve_exact(counts);
    }

    pub(crate) fn push(&mut self, epoch: u64, counts: &[u64]) {
        assert_eq!(counts.len(), self.layout.count_len);
        self.epochs.push(epoch);
        self.count_rows.extend_from_slice(counts);
    }
}

#[derive(Debug, Clone, Copy)]
pub struct DailyInfectionContextSummaryRow<'a> {
    epoch: u64,
    layout: DailyInfectionContextSummaryLayout,
    counts: &'a [u64],
}

impl<'a> DailyInfectionContextSummaryRow<'a> {
    #[inline]
    pub fn epoch(self) -> u64 {
        self.epoch
    }

    #[inline]
    pub fn by_bacteria(self, field: DailyInfectionContextField) -> &'a [u64] {
        let range = self.layout.field_range(field);
        &self.counts[range]
    }

    #[inline]
    pub fn count(self, field: DailyInfectionContextField, bacteria: usize) -> u64 {
        assert!(bacteria < self.layout.bacteria_count);
        self.counts[self.layout.field_range(field).start + bacteria]
    }
}

impl<'a> DailySummaryRow<'a> {
    pub(crate) fn external_counts(self) -> &'a [u64] {
        &self.counts[self.layout.external_range()]
    }

    pub(crate) fn case_fatality_counts(self) -> &'a [u64] {
        &self.counts[self.layout.case_fatality_range()]
    }

    #[inline]
    pub fn epoch(self) -> u64 {
        self.epoch
    }

    #[inline]
    pub fn scalar(self, field: DailyScalar) -> u64 {
        self.counts[self.layout.scalar_index(field)]
    }

    #[inline]
    pub fn clinical_episode(self, field: DailyClinicalEpisodeCount) -> u64 {
        self.counts[self.layout.clinical_episode_index(field)]
    }

    #[inline]
    pub fn trailing_window(self, field: DailyTrailingWindowCount) -> u64 {
        self.counts[self.layout.trailing_window_index(field)]
    }

    /// B19 `infection_acquisition_people_past_year`.
    #[inline]
    pub fn infection_acquisition_people_past_year(self) -> u64 {
        self.trailing_window(DailyTrailingWindowCount::InfectionAcquisitionPeoplePastYear)
    }

    /// B24 `deaths_past_year`.
    #[inline]
    pub fn deaths_past_year(self) -> u64 {
        self.trailing_window(DailyTrailingWindowCount::DeathsPastYear)
    }

    /// B24 `deaths_background_past_year`.
    #[inline]
    pub fn deaths_background_past_year(self) -> u64 {
        self.trailing_window(DailyTrailingWindowCount::DeathsBackgroundPastYear)
    }

    /// B24 `deaths_sepsis_past_year`.
    #[inline]
    pub fn deaths_sepsis_past_year(self) -> u64 {
        self.trailing_window(DailyTrailingWindowCount::DeathsSepsisPastYear)
    }

    /// B24 `deaths_infection_non_sepsis_past_year`.
    #[inline]
    pub fn deaths_infection_non_sepsis_past_year(self) -> u64 {
        self.trailing_window(DailyTrailingWindowCount::DeathsInfectionNonSepsisPastYear)
    }

    /// B24 `deaths_drug_toxicity_past_year`.
    #[inline]
    pub fn deaths_drug_toxicity_past_year(self) -> u64 {
        self.trailing_window(DailyTrailingWindowCount::DeathsDrugToxicityPastYear)
    }

    #[inline]
    pub fn by_bacteria(self, field: DailyBacteriaCount) -> &'a [u64] {
        let range = self.layout.bacteria_range(field);
        &self.counts[range]
    }

    #[inline]
    pub fn by_syndrome(self, field: DailySyndromeCount) -> &'a [u64] {
        let range = self.layout.syndrome_range(field);
        &self.counts[range]
    }

    /// All accepted episodes, including additional infections on the same person-day.
    pub fn infection_acquisition_events_by_syndrome(self) -> &'a [u64] {
        &self.counts[self.layout.syndrome_event_range()]
    }

    /// S82 `syndrome_<1..10>_infection_acquisition_people_count`.
    #[inline]
    pub fn infection_acquisition_people_by_syndrome(self) -> &'a [u64] {
        self.by_syndrome(DailySyndromeCount::InfectionAcquisitionPeople)
    }

    /// S05 `{bacteria}_deaths_under_5` in canonical bacteria order.
    #[inline]
    pub fn deaths_under_5_by_bacteria(self) -> &'a [u64] {
        self.by_bacteria(DailyBacteriaCount::DeathsUnder5)
    }

    /// S06 `{bacteria}_deaths_over_65` in canonical bacteria order.
    #[inline]
    pub fn deaths_over_65_by_bacteria(self) -> &'a [u64] {
        self.by_bacteria(DailyBacteriaCount::DeathsOver65)
    }

    /// S07 `{bacteria}_deaths_hospital_acquired` in canonical bacteria order.
    #[inline]
    pub fn deaths_hospital_acquired_by_bacteria(self) -> &'a [u64] {
        self.by_bacteria(DailyBacteriaCount::DeathsHospitalAcquired)
    }

    /// S08 `{bacteria}_deaths_community_acquired` in canonical bacteria order.
    #[inline]
    pub fn deaths_community_acquired_by_bacteria(self) -> &'a [u64] {
        self.by_bacteria(DailyBacteriaCount::DeathsCommunityAcquired)
    }

    /// S57 bacteria-major, living/home-region-minor infected-death plane.
    #[inline]
    pub fn deaths_infected_by_bacteria_region(self) -> &'a [u64] {
        &self.counts[self.layout.bacteria_region_deaths_range()]
    }

    /// S90 region-major, cause-minor death plane.
    #[inline]
    pub fn deaths_by_region(self) -> &'a [u64] {
        &self.counts[self.layout.region_cause_deaths_range()]
    }

    /// S91 region-major, age-major, cause-minor death plane.
    #[inline]
    pub fn deaths_by_region_age(self) -> &'a [u64] {
        &self.counts[self.layout.region_age_cause_deaths_range()]
    }

    /// S93 syndrome-major, effective-current-region-minor sepsis-death plane.
    #[inline]
    pub fn syndrome_deaths_sepsis_by_region(self) -> &'a [u64] {
        &self.counts[self
            .layout
            .syndrome_region_deaths_range(DailySyndromeDeathCause::Sepsis)]
    }

    /// S94 syndrome-major, effective-current-region-minor non-sepsis-death plane.
    #[inline]
    pub fn syndrome_deaths_infection_non_sepsis_by_region(self) -> &'a [u64] {
        &self.counts[self
            .layout
            .syndrome_region_deaths_range(DailySyndromeDeathCause::InfectionNonSepsis)]
    }

    #[inline]
    pub fn infected_deaths(self, bacteria: usize, living_region: usize) -> u64 {
        self.counts[self
            .layout
            .bacteria_region_death_index(bacteria, living_region)]
    }

    #[inline]
    pub fn regional_deaths(self, region: usize, cause: DailyDeathCause) -> u64 {
        self.counts[self.layout.region_cause_death_index(region, cause)]
    }

    #[inline]
    pub fn regional_age_deaths(
        self,
        region: usize,
        age_group: usize,
        cause: DailyDeathCause,
    ) -> u64 {
        self.counts[self
            .layout
            .region_age_cause_death_index(region, age_group, cause)]
    }

    #[inline]
    pub fn syndrome_regional_deaths(
        self,
        cause: DailySyndromeDeathCause,
        syndrome_id: usize,
        region: usize,
    ) -> u64 {
        self.counts[self
            .layout
            .syndrome_region_death_index(cause, syndrome_id, region)]
    }

    /// S98 `deaths_sepsis_model_scope` distinct-person flow.
    #[inline]
    pub fn deaths_sepsis_model_scope(self) -> u64 {
        self.scalar(DailyScalar::DeathsSepsisModelScope)
    }

    /// S98 `deaths_infection_non_sepsis_model_scope` distinct-person flow.
    #[inline]
    pub fn deaths_infection_non_sepsis_model_scope(self) -> u64 {
        self.scalar(DailyScalar::DeathsInfectionNonSepsisModelScope)
    }

    #[inline]
    pub fn acquisition_scalar(self, field: DailyAcquisitionScalar) -> u64 {
        self.counts[self.layout.acquisition_scalar_index(field)]
    }

    #[inline]
    pub fn acquisition_by_bacteria(self, field: DailyAcquisitionBacteriaCount) -> &'a [u64] {
        &self.counts[self.layout.acquisition_bacteria_range(field)]
    }

    /// B17 `infection_acquisition_people_with_any_r_count`.
    #[inline]
    pub fn infection_acquisition_people_with_any_r_count(self) -> u64 {
        self.acquisition_scalar(DailyAcquisitionScalar::PeopleWithAnyResistance)
    }

    /// B17 `infection_acquisition_people_with_serious_r_count`.
    #[inline]
    pub fn infection_acquisition_people_with_serious_r_count(self) -> u64 {
        self.acquisition_scalar(DailyAcquisitionScalar::PeopleWithSeriousResistance)
    }

    /// B17 `infection_acquisition_people_serious_r_marker_eligible_count`.
    #[inline]
    pub fn infection_acquisition_people_serious_r_marker_eligible_count(self) -> u64 {
        self.acquisition_scalar(DailyAcquisitionScalar::PeopleSeriousResistanceMarkerEligible)
    }

    /// S26 vector-valued cell in canonical bacteria order.
    #[inline]
    pub fn infection_acquisition_events_in_preexisting_carriers_by_bacteria(self) -> &'a [u64] {
        self.acquisition_by_bacteria(DailyAcquisitionBacteriaCount::PreexistingCarrierEvents)
    }

    /// S27 vector-valued cell in canonical bacteria order.
    #[inline]
    pub fn infection_acquisition_events_in_preexisting_non_carriers_by_bacteria(self) -> &'a [u64] {
        self.acquisition_by_bacteria(DailyAcquisitionBacteriaCount::PreexistingNonCarrierEvents)
    }

    /// S28 vector-valued cell in canonical bacteria order.
    #[inline]
    pub fn infection_acquisition_events_with_any_r_in_preexisting_carriers_by_bacteria(
        self,
    ) -> &'a [u64] {
        self.acquisition_by_bacteria(
            DailyAcquisitionBacteriaCount::AnyResistancePreexistingCarrierEvents,
        )
    }

    /// S29 vector-valued cell in canonical bacteria order.
    #[inline]
    pub fn infection_acquisition_events_with_any_r_in_preexisting_non_carriers_by_bacteria(
        self,
    ) -> &'a [u64] {
        self.acquisition_by_bacteria(
            DailyAcquisitionBacteriaCount::AnyResistancePreexistingNonCarrierEvents,
        )
    }

    /// S52 bacteria-major, home-region-minor acquisition plane.
    #[inline]
    pub fn infection_acquisition_events_by_bacteria_home_region(self) -> &'a [u64] {
        &self.counts[self.layout.acquisition_home_region_range()]
    }

    /// S53 per-bacterium carrier-at-transition acquisition cells.
    #[inline]
    pub fn infection_acquisition_events_carrier_at_acquisition_by_bacteria(self) -> &'a [u64] {
        self.acquisition_by_bacteria(DailyAcquisitionBacteriaCount::CarrierAtAcquisitionEvents)
    }

    /// S54 per-bacterium non-carrier-at-transition acquisition cells.
    #[inline]
    pub fn infection_acquisition_events_non_carrier_at_acquisition_by_bacteria(self) -> &'a [u64] {
        self.acquisition_by_bacteria(DailyAcquisitionBacteriaCount::NonCarrierAtAcquisitionEvents)
    }

    /// S55 per-bacterium acquisition cells for age `< 1826` days.
    #[inline]
    pub fn infection_acquisition_events_under_5_by_bacteria(self) -> &'a [u64] {
        self.acquisition_by_bacteria(DailyAcquisitionBacteriaCount::Under5Events)
    }

    /// S56 per-bacterium acquisition cells for age `>= 23741` days.
    #[inline]
    pub fn infection_acquisition_events_over_65_by_bacteria(self) -> &'a [u64] {
        self.acquisition_by_bacteria(DailyAcquisitionBacteriaCount::Over65Events)
    }

    /// S86 bacteria-major, effective-acquisition-region-minor hospital plane.
    #[inline]
    pub fn hospital_acquisition_events_by_bacteria_region(self) -> &'a [u64] {
        &self.counts[self.layout.acquisition_hospital_region_range()]
    }

    /// S87 per-bacterium any-R hospital-acquisition cells.
    #[inline]
    pub fn infection_acquisition_events_with_any_r_hospital_by_bacteria(self) -> &'a [u64] {
        self.acquisition_by_bacteria(DailyAcquisitionBacteriaCount::AnyResistanceHospitalEvents)
    }

    /// S88 per-bacterium any-R community-acquisition cells.
    #[inline]
    pub fn infection_acquisition_events_with_any_r_community_by_bacteria(self) -> &'a [u64] {
        self.acquisition_by_bacteria(DailyAcquisitionBacteriaCount::AnyResistanceCommunityEvents)
    }
}

const PACKED_ACQUISITION_KEY_MASK: u64 = 0x0000_FFFF_FFFF_FFFF;
const PACKED_ACQUISITION_ANY_R: u64 = 1 << 63;
const PACKED_ACQUISITION_SERIOUS_R: u64 = 1 << 62;
const PACKED_ACQUISITION_MARKER_ELIGIBLE: u64 = 1 << 61;

pub(crate) struct WorkerDailySummary {
    layout: DailySummaryLayout,
    included_bacteria_mask: u64,
    person_words: usize,
    enabled: bool,
    counts: Vec<u64>,
    newly_infected_people: Vec<u32>,
    /// Accepted infection acquisitions packed as three B17 flag bits plus
    /// `(person << 16) | (bacteria << 8) | syndrome`. Sorting the low 48-bit
    /// key at finish makes S82/B17 independent of event insertion order
    /// without a per-person daily ledger.
    accepted_infection_acquisitions: Vec<u64>,
}

impl WorkerDailySummary {
    pub(crate) fn external_counts_mut(&mut self) -> &mut [u64] {
        &mut self.counts[self.layout.external_range()]
    }

    pub(crate) fn add_external(&mut self, index: usize, n: u64) {
        if self.enabled() {
            self.external_counts_mut()[index] += n;
        }
    }

    pub(crate) fn case_fatality_counts_mut(&mut self) -> &mut [u64] {
        &mut self.counts[self.layout.case_fatality_range()]
    }

    pub(crate) fn new(
        layout: DailySummaryLayout,
        people: usize,
        included_bacteria_mask: u64,
    ) -> Self {
        assert!(layout.bacteria_count <= u64::BITS as usize);
        assert_eq!(included_bacteria_mask >> layout.bacteria_count, 0);
        let person_words = people.div_ceil(u64::BITS as usize);
        Self {
            layout,
            included_bacteria_mask,
            person_words,
            enabled: false,
            // Three output-only bit planes: current drug (used by the
            // acquisition/clearance flow split), B09 >10 days, and B09 >21
            // days. They are never published as raw cells.
            counts: vec![0; layout.count_len + 3 * person_words],
            newly_infected_people: Vec::new(),
            accepted_infection_acquisitions: Vec::new(),
        }
    }

    pub(crate) fn begin_day(&mut self, enabled: bool) {
        self.enabled = enabled;
        self.newly_infected_people.clear();
        self.accepted_infection_acquisitions.clear();
        if enabled {
            self.counts.fill(0);
        }
    }

    #[inline]
    pub(crate) fn enabled(&self) -> bool {
        self.enabled
    }

    pub(crate) fn assert_pristine(&self) {
        assert!(!self.enabled);
        assert!(self.counts.iter().all(|&value| value == 0));
        assert!(self.newly_infected_people.is_empty());
        assert!(self.accepted_infection_acquisitions.is_empty());
    }

    #[inline]
    pub(crate) fn set_scalar(&mut self, field: DailyScalar, value: u64) {
        if self.enabled {
            self.counts[self.layout.scalar_index(field)] = value;
        }
    }

    #[inline]
    pub(crate) fn add_scalar(&mut self, field: DailyScalar, value: u64) {
        if self.enabled {
            let cell = &mut self.counts[self.layout.scalar_index(field)];
            *cell = cell.wrapping_add(value);
        }
    }

    #[inline]
    pub(crate) fn add_bacteria(&mut self, field: DailyBacteriaCount, bacteria: usize, value: u64) {
        if self.enabled {
            let index = self.layout.bacteria_range(field).start + bacteria;
            self.counts[index] = self.counts[index].wrapping_add(value);
        }
    }

    #[inline]
    fn add_acquisition_scalar(&mut self, field: DailyAcquisitionScalar, value: u64) {
        debug_assert!(self.enabled);
        let index = self.layout.acquisition_scalar_index(field);
        self.counts[index] = self.counts[index].wrapping_add(value);
    }

    #[inline]
    fn add_acquisition_bacteria(
        &mut self,
        field: DailyAcquisitionBacteriaCount,
        bacteria: usize,
        value: u64,
    ) {
        debug_assert!(self.enabled);
        let index = self.layout.acquisition_bacteria_range(field).start + bacteria;
        self.counts[index] = self.counts[index].wrapping_add(value);
    }

    #[inline]
    pub(crate) fn add_bacteria_region_death(
        &mut self,
        bacteria: usize,
        living_region: usize,
        value: u64,
    ) {
        if self.enabled {
            let index = self
                .layout
                .bacteria_region_death_index(bacteria, living_region);
            self.counts[index] = self.counts[index].wrapping_add(value);
        }
    }

    #[inline]
    pub(crate) fn add_region_cause_death(
        &mut self,
        region: usize,
        cause: DailyDeathCause,
        value: u64,
    ) {
        if self.enabled {
            let index = self.layout.region_cause_death_index(region, cause);
            self.counts[index] = self.counts[index].wrapping_add(value);
        }
    }

    #[inline]
    pub(crate) fn add_region_age_cause_death(
        &mut self,
        region: usize,
        age_group: usize,
        cause: DailyDeathCause,
        value: u64,
    ) {
        if self.enabled {
            let index = self
                .layout
                .region_age_cause_death_index(region, age_group, cause);
            self.counts[index] = self.counts[index].wrapping_add(value);
        }
    }

    #[inline]
    pub(crate) fn add_syndrome_region_death(
        &mut self,
        cause: DailySyndromeDeathCause,
        syndrome_id: usize,
        region: usize,
        value: u64,
    ) {
        if self.enabled {
            let index = self
                .layout
                .syndrome_region_death_index(cause, syndrome_id, region);
            self.counts[index] = self.counts[index].wrapping_add(value);
        }
    }

    pub(crate) fn set_bacteria_counts<I>(&mut self, field: DailyBacteriaCount, values: I)
    where
        I: IntoIterator<Item = u64>,
    {
        if !self.enabled {
            return;
        }
        let range = self.layout.bacteria_range(field);
        let mut values = values.into_iter();
        for cell in &mut self.counts[range] {
            *cell = values
                .next()
                .expect("v3 daily bacteria summary source is too short");
        }
        assert!(
            values.next().is_none(),
            "v3 daily bacteria summary source is too long"
        );
    }

    #[inline]
    #[cfg(test)]
    pub(crate) fn record_new_infection(&mut self, person: usize, bacteria: usize, syndrome: usize) {
        if self.enabled {
            self.record_new_infection_packed(person, bacteria, syndrome, 0);
        }
    }

    #[inline]
    fn record_new_infection_packed(
        &mut self,
        person: usize,
        bacteria: usize,
        syndrome: usize,
        flags: u64,
    ) {
        debug_assert!(self.enabled);
        let person = u32::try_from(person).expect("v3 daily infection person index overflow");
        let bacteria = u8::try_from(bacteria).expect("v3 daily infection bacteria index overflow");
        let syndrome = u8::try_from(syndrome).expect("v3 daily infection syndrome overflow");
        debug_assert_eq!(flags & PACKED_ACQUISITION_KEY_MASK, 0);
        // Count before the distinct-person reduction used by S82.
        if (1..=V1_OUTPUT_SYNDROME_COUNT).contains(&usize::from(syndrome)) {
            let ix = self.layout.syndrome_event_range().start + usize::from(syndrome) - 1;
            self.counts[ix] += 1;
        }
        self.newly_infected_people.push(person);
        self.accepted_infection_acquisitions.push(
            flags | (u64::from(person) << 16) | (u64::from(bacteria) << 8) | u64::from(syndrome),
        );
        self.add_scalar(DailyScalar::InfectionAcquisitionEvents, 1);
        self.add_bacteria(DailyBacteriaCount::NewlyInfected, usize::from(bacteria), 1);
    }

    /// Record one accepted production acquisition from its frozen v1
    /// observation contexts. Every vector/plane below retains event
    /// multiplicity; only the three packed B17 flags are deduplicated by
    /// person in `finish_distinct_people`.
    pub(crate) fn record_acquisition_context(&mut self, event: DailyAcquisitionEvent) {
        if !self.enabled {
            return;
        }
        assert!(event.bacteria < self.layout.bacteria_count);
        assert!(event.home_region < V1_OUTPUT_REGION_COUNT);
        assert!(event.acquisition_region < V1_OUTPUT_REGION_COUNT);
        debug_assert!(!event.has_serious_resistance || event.serious_marker_eligible);

        let flags = u64::from(event.has_any_resistance) * PACKED_ACQUISITION_ANY_R
            | u64::from(event.has_serious_resistance) * PACKED_ACQUISITION_SERIOUS_R
            | u64::from(event.serious_marker_eligible) * PACKED_ACQUISITION_MARKER_ELIGIBLE;
        self.record_new_infection_packed(event.person, event.bacteria, event.syndrome, flags);

        let preexisting = if event.preexisting_carrier {
            DailyAcquisitionBacteriaCount::PreexistingCarrierEvents
        } else {
            DailyAcquisitionBacteriaCount::PreexistingNonCarrierEvents
        };
        self.add_acquisition_bacteria(preexisting, event.bacteria, 1);
        if event.has_any_resistance {
            let resistant_preexisting = if event.preexisting_carrier {
                DailyAcquisitionBacteriaCount::AnyResistancePreexistingCarrierEvents
            } else {
                DailyAcquisitionBacteriaCount::AnyResistancePreexistingNonCarrierEvents
            };
            self.add_acquisition_bacteria(resistant_preexisting, event.bacteria, 1);
        }

        let transition_carriage = if event.carrier_at_acquisition {
            DailyAcquisitionBacteriaCount::CarrierAtAcquisitionEvents
        } else {
            DailyAcquisitionBacteriaCount::NonCarrierAtAcquisitionEvents
        };
        self.add_acquisition_bacteria(transition_carriage, event.bacteria, 1);
        if event.age_days < ACQUISITION_UNDER_5_BOUNDARY_DAYS {
            self.add_acquisition_bacteria(
                DailyAcquisitionBacteriaCount::Under5Events,
                event.bacteria,
                1,
            );
        } else if event.age_days >= ACQUISITION_OVER_65_BOUNDARY_DAYS {
            self.add_acquisition_bacteria(
                DailyAcquisitionBacteriaCount::Over65Events,
                event.bacteria,
                1,
            );
        }

        let home_index = self
            .layout
            .acquisition_home_region_index(event.bacteria, event.home_region);
        self.counts[home_index] = self.counts[home_index].wrapping_add(1);
        if event.hospital_acquired {
            let hospital_index = self
                .layout
                .acquisition_hospital_region_index(event.bacteria, event.acquisition_region);
            self.counts[hospital_index] = self.counts[hospital_index].wrapping_add(1);
        }
        if event.has_any_resistance {
            let setting = if event.hospital_acquired {
                DailyAcquisitionBacteriaCount::AnyResistanceHospitalEvents
            } else {
                DailyAcquisitionBacteriaCount::AnyResistanceCommunityEvents
            };
            self.add_acquisition_bacteria(setting, event.bacteria, 1);
        }
    }

    pub(crate) fn prepare_current_drug_people(&mut self, people: &[u32]) {
        if !self.enabled {
            return;
        }
        let start = self.layout.count_len;
        let bit_words = &mut self.counts[start..start + self.person_words];
        for &person in people {
            let person = person as usize;
            let word = person / u64::BITS as usize;
            let bit = person % u64::BITS as usize;
            debug_assert!(word < bit_words.len());
            bit_words[word] |= 1u64 << bit;
        }
    }

    /// Records one surviving post-rule clinical-scope infection for B09.
    /// Multiple bacteria collapse through the two per-person bit planes.
    #[inline]
    pub(crate) fn record_long_infection(&mut self, person: usize, duration_days: u64) {
        if !self.enabled || duration_days <= 10 {
            return;
        }
        let word = person / u64::BITS as usize;
        let bit = person % u64::BITS as usize;
        debug_assert!(word < self.person_words);
        let ten_start = self.layout.count_len + self.person_words;
        self.counts[ten_start + word] |= 1u64 << bit;
        if duration_days > 21 {
            let twenty_one_start = ten_start + self.person_words;
            self.counts[twenty_one_start + word] |= 1u64 << bit;
        }
    }

    /// Finalizes the two B09 distinct-person bit planes after D18 has
    /// visited every infection and before the row is published.
    pub(crate) fn finish_long_infection_people(&mut self) {
        if !self.enabled {
            return;
        }
        let ten_start = self.layout.count_len + self.person_words;
        let twenty_one_start = ten_start + self.person_words;
        let over_ten = self.counts[ten_start..twenty_one_start]
            .iter()
            .map(|word| u64::from(word.count_ones()))
            .sum();
        let over_twenty_one = self.counts[twenty_one_start..twenty_one_start + self.person_words]
            .iter()
            .map(|word| u64::from(word.count_ones()))
            .sum();
        self.set_scalar(DailyScalar::Infected10DaysCount, over_ten);
        self.set_scalar(DailyScalar::Infected21DaysCount, over_twenty_one);
    }

    #[inline]
    pub(crate) fn record_microbiome_clearance(&mut self, person: usize, bacteria: usize) {
        if !self.enabled {
            return;
        }
        let word = person / u64::BITS as usize;
        let bit = person % u64::BITS as usize;
        let on_drug = self.counts[self.layout.count_len + word] & (1u64 << bit) != 0;
        let scalar = self
            .layout
            .scalar_index(DailyScalar::MicrobiomeClearanceEvents);
        self.counts[scalar] = self.counts[scalar].wrapping_add(1);
        if self.included_bacteria_mask & (1u64 << bacteria) != 0 {
            let field = if on_drug {
                DailyBacteriaCount::MicrobiomeClearancesOnDrug
            } else {
                DailyBacteriaCount::MicrobiomeClearancesOffDrug
            };
            let index = self.layout.bacteria_range(field).start + bacteria;
            self.counts[index] = self.counts[index].wrapping_add(1);
        }
    }

    #[inline]
    pub(crate) fn record_microbiome_clearance_counts(
        &mut self,
        bacteria: usize,
        total: u64,
        on_drug: u64,
    ) {
        if !self.enabled || total == 0 {
            return;
        }
        debug_assert!(on_drug <= total);
        let scalar = self
            .layout
            .scalar_index(DailyScalar::MicrobiomeClearanceEvents);
        self.counts[scalar] = self.counts[scalar].wrapping_add(total);
        if self.included_bacteria_mask & (1u64 << bacteria) == 0 {
            return;
        }
        let on_index = self
            .layout
            .bacteria_range(DailyBacteriaCount::MicrobiomeClearancesOnDrug)
            .start
            + bacteria;
        let off_index = self
            .layout
            .bacteria_range(DailyBacteriaCount::MicrobiomeClearancesOffDrug)
            .start
            + bacteria;
        self.counts[on_index] = self.counts[on_index].wrapping_add(on_drug);
        self.counts[off_index] = self.counts[off_index].wrapping_add(total - on_drug);
    }

    pub(crate) fn record_microbiome_acquisitions<I, P>(
        &mut self,
        events: I,
        bacteria_count: usize,
        people_on_drug: P,
    ) where
        I: IntoIterator<Item = (u32, u8)>,
        P: IntoIterator<Item = u32>,
    {
        if !self.enabled {
            return;
        }
        self.newly_infected_people.clear();
        for person in people_on_drug {
            let person = person as usize;
            let word = person / u32::BITS as usize;
            let bit = person % u32::BITS as usize;
            if self.newly_infected_people.len() <= word {
                self.newly_infected_people.resize(word + 1, 0);
            }
            self.newly_infected_people[word] |= 1u32 << bit;
        }

        let on_drug = self
            .layout
            .bacteria_range(DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug)
            .start;
        let off_drug = self
            .layout
            .bacteria_range(DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug)
            .start;
        let mut event_count = 0u64;
        for (person, bacteria) in events {
            event_count = event_count.wrapping_add(1);
            let person = person as usize;
            let bacteria = bacteria as usize;
            debug_assert!(bacteria < bacteria_count);
            if self.included_bacteria_mask & (1u64 << bacteria) == 0 {
                continue;
            }
            let word = person / u32::BITS as usize;
            let bit = person % u32::BITS as usize;
            let acquired_on_drug = self
                .newly_infected_people
                .get(word)
                .is_some_and(|&bits| bits & (1u32 << bit) != 0);
            let index = if acquired_on_drug { on_drug } else { off_drug } + bacteria;
            self.counts[index] = self.counts[index].wrapping_add(1);
        }
        self.set_scalar(DailyScalar::MicrobiomeAcquisitionEvents, event_count);
    }

    pub(crate) fn record_microbiome_acquisition_counts(
        &mut self,
        totals_by_bacteria: &[u64],
        on_drug_by_bacteria: &[u64],
    ) {
        if !self.enabled {
            return;
        }
        assert_eq!(totals_by_bacteria.len(), self.layout.bacteria_count);
        assert_eq!(on_drug_by_bacteria.len(), self.layout.bacteria_count);
        let on_start = self
            .layout
            .bacteria_range(DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug)
            .start;
        let off_start = self
            .layout
            .bacteria_range(DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug)
            .start;
        let mut event_count = 0u64;
        for bacteria in 0..self.layout.bacteria_count {
            let total = totals_by_bacteria[bacteria];
            let on_drug = on_drug_by_bacteria[bacteria];
            debug_assert!(on_drug <= total);
            event_count = event_count.wrapping_add(total);
            if self.included_bacteria_mask & (1u64 << bacteria) == 0 {
                continue;
            }
            self.counts[on_start + bacteria] =
                self.counts[on_start + bacteria].wrapping_add(on_drug);
            self.counts[off_start + bacteria] =
                self.counts[off_start + bacteria].wrapping_add(total - on_drug);
        }
        self.set_scalar(DailyScalar::MicrobiomeAcquisitionEvents, event_count);
    }

    pub(crate) fn finish_distinct_people(&mut self) {
        if !self.enabled {
            return;
        }
        self.newly_infected_people.sort_unstable();
        self.newly_infected_people.dedup();
        self.set_scalar(
            DailyScalar::NewlyInfectedCount,
            self.newly_infected_people.len() as u64,
        );

        // S82 mirrors the current-v1 per-person canonical bacteria walk:
        // count one accepted acquisition under the first valid (1..=10)
        // syndrome, skipping invalid earlier events and all later events for
        // that person. Persons are shard-owned, so this sparse local finish
        // remains exact under worker partitioning.
        self.accepted_infection_acquisitions
            .sort_unstable_by_key(|packed| packed & PACKED_ACQUISITION_KEY_MASK);
        let syndrome_start = self
            .layout
            .syndrome_range(DailySyndromeCount::InfectionAcquisitionPeople)
            .start;
        let mut current_person = None;
        let mut current_flags = 0u64;
        let mut syndrome_counted = false;
        let mut any_r_people = 0u64;
        let mut serious_r_people = 0u64;
        let mut marker_eligible_people = 0u64;
        for event_idx in 0..self.accepted_infection_acquisitions.len() {
            let packed = self.accepted_infection_acquisitions[event_idx];
            let person = (packed >> 16) as u32;
            if current_person != Some(person) {
                if current_person.is_some() {
                    any_r_people += u64::from(current_flags & PACKED_ACQUISITION_ANY_R != 0);
                    serious_r_people +=
                        u64::from(current_flags & PACKED_ACQUISITION_SERIOUS_R != 0);
                    marker_eligible_people +=
                        u64::from(current_flags & PACKED_ACQUISITION_MARKER_ELIGIBLE != 0);
                }
                current_person = Some(person);
                current_flags = 0;
                syndrome_counted = false;
            }
            current_flags |= packed;
            if syndrome_counted {
                continue;
            }
            let syndrome = (packed & 0xff) as usize;
            if !(1..=V1_OUTPUT_SYNDROME_COUNT).contains(&syndrome) {
                continue;
            }
            let cell = &mut self.counts[syndrome_start + syndrome - 1];
            *cell = cell.wrapping_add(1);
            syndrome_counted = true;
        }
        if current_person.is_some() {
            any_r_people += u64::from(current_flags & PACKED_ACQUISITION_ANY_R != 0);
            serious_r_people += u64::from(current_flags & PACKED_ACQUISITION_SERIOUS_R != 0);
            marker_eligible_people +=
                u64::from(current_flags & PACKED_ACQUISITION_MARKER_ELIGIBLE != 0);
        }
        self.add_acquisition_scalar(
            DailyAcquisitionScalar::PeopleWithAnyResistance,
            any_r_people,
        );
        self.add_acquisition_scalar(
            DailyAcquisitionScalar::PeopleWithSeriousResistance,
            serious_r_people,
        );
        self.add_acquisition_scalar(
            DailyAcquisitionScalar::PeopleSeriousResistanceMarkerEligible,
            marker_eligible_people,
        );
    }

    #[inline]
    pub(crate) fn counts(&self) -> &[u64] {
        debug_assert!(self.enabled);
        &self.counts[..self.layout.count_len]
    }

    #[cfg(test)]
    pub(crate) fn scalar_for_test(&self, field: DailyScalar) -> u64 {
        debug_assert!(self.enabled);
        self.counts[self.layout.scalar_index(field)]
    }

    #[cfg(test)]
    #[inline]
    pub(crate) fn bacteria_counts(&self, field: DailyBacteriaCount) -> &[u64] {
        debug_assert!(self.enabled);
        &self.counts[self.layout.bacteria_range(field)]
    }

    #[cfg(test)]
    pub(crate) fn s82_scratch_resident_bytes(&self) -> usize {
        self.accepted_infection_acquisitions.capacity() * std::mem::size_of::<u64>()
    }
}

pub(crate) struct DailySummaryExchange {
    worker_count: usize,
    layout: DailySummaryLayout,
    activity_layout: DailyActivitySummaryLayout,
    testing_layout: DailyTestingSummaryLayout,
    infection_context_layout: DailyInfectionContextSummaryLayout,
    collect_activity: bool,
    track_testing: bool,
    persist_testing: bool,
    track_infection_context: bool,
    persist_infection_context: bool,
    native_activity_reduce: bool,
    slot_stride: usize,
    activity_slot_stride: usize,
    slot_epochs: Vec<UnsafeCell<u64>>,
    slot_counts: Vec<UnsafeCell<u64>>,
    slot_activity_values: Vec<UnsafeCell<f64>>,
    global_counts: Vec<UnsafeCell<u64>>,
    global_activity_values: Vec<UnsafeCell<f64>>,
    /// B19/B24 runtime-global state. Only the exchange commit owner mutates
    /// it, and only when one output row is retained.
    trailing_window: UnsafeCell<DailyTrailingWindow>,
    testing_stock_slot_stride: usize,
    testing_stock_live: Vec<UnsafeCell<u64>>,
    testing_stock_slots: Vec<UnsafeCell<u64>>,
    testing_stock_global: UnsafeCell<Vec<u64>>,
    stock_slot_stride: usize,
    infection_context_stock_live: Vec<UnsafeCell<u64>>,
    infection_context_stock_slots: Vec<UnsafeCell<u64>>,
    infection_context_stock_global: UnsafeCell<Vec<u64>>,
    infection_context_snapshot: UnsafeCell<Vec<u64>>,
    current_state_layout: DailyCurrentStateSummaryLayout,
    track_current_state: bool,
    persist_current_state: bool,
    current_state_slot_stride: usize,
    current_state_live: Vec<UnsafeCell<u64>>,
    current_state_slots: Vec<UnsafeCell<u64>>,
    current_state_global: UnsafeCell<Vec<u64>>,
    log: UnsafeCell<DailySummaryLog>,
    activity_log: UnsafeCell<DailyActivitySummaryLog>,
    testing_log: UnsafeCell<DailyTestingSummaryLog>,
    infection_context_log: UnsafeCell<DailyInfectionContextSummaryLog>,
    current_state_log: UnsafeCell<DailyCurrentStateSummaryLog>,
}

// Each worker writes exactly one padded slot. Reduction partitions global columns, and the
// existing epoch exchange serializes log commits and host-side extraction.
unsafe impl Sync for DailySummaryExchange {}

impl DailySummaryExchange {
    pub(crate) fn new(
        worker_count: usize,
        layout: DailySummaryLayout,
        collect_activity: bool,
        track_testing: bool,
        persist_testing: bool,
        track_infection_context: bool,
        persist_infection_context: bool,
        native_summary_reduce: bool,
        drug_count: usize,
        track_current_state: bool,
        persist_current_state: bool,
    ) -> Self {
        assert!(!persist_testing || track_testing);
        assert!(!persist_infection_context || track_infection_context);
        assert!(!persist_current_state || track_current_state);
        let activity_layout = DailyActivitySummaryLayout::new(layout.bacteria_count);
        let testing_layout = DailyTestingSummaryLayout::new(layout.bacteria_count);
        let infection_context_layout =
            DailyInfectionContextSummaryLayout::new(layout.bacteria_count);
        let current_state_layout =
            DailyCurrentStateSummaryLayout::new(layout.bacteria_count, drug_count);
        let slot_stride = layout.count_len.next_multiple_of(CACHE_LINE_WORDS);
        let stock_slot_stride = (DailyInfectionContextStock::COUNT * layout.bacteria_count)
            .next_multiple_of(CACHE_LINE_WORDS);
        let testing_stock_slot_stride = if track_testing {
            testing_layout.count_len.next_multiple_of(CACHE_LINE_WORDS)
        } else {
            0
        };
        let current_state_slot_stride = if track_current_state {
            current_state_layout
                .count_len
                .next_multiple_of(CACHE_LINE_WORDS)
        } else {
            0
        };
        let activity_slot_stride = collect_activity
            .then(|| {
                activity_layout
                    .value_count
                    .next_multiple_of(CACHE_LINE_WORDS)
            })
            .unwrap_or(0);
        Self {
            worker_count,
            layout,
            activity_layout,
            testing_layout,
            infection_context_layout,
            collect_activity,
            track_testing,
            persist_testing,
            track_infection_context,
            persist_infection_context,
            native_activity_reduce: native_summary_reduce
                && native_activity_summary_reduce_available(),
            slot_stride,
            activity_slot_stride,
            slot_epochs: (0..worker_count)
                .map(|_| UnsafeCell::new(u64::MAX))
                .collect(),
            slot_counts: (0..worker_count * slot_stride)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            slot_activity_values: (0..worker_count * activity_slot_stride)
                .map(|_| UnsafeCell::new(0.0))
                .collect(),
            global_counts: (0..layout.count_len).map(|_| UnsafeCell::new(0)).collect(),
            global_activity_values: (0..usize::from(collect_activity)
                * activity_layout.value_count)
                .map(|_| UnsafeCell::new(0.0))
                .collect(),
            trailing_window: UnsafeCell::new(DailyTrailingWindow::new()),
            testing_stock_slot_stride,
            // As with infection context, each worker writes only its own testing stock
            // for the people it owns. The start-of-day snapshot and the copy at
            // publication keep the committed row in its own epoch during lookahead.
            testing_stock_live: (0..worker_count * testing_stock_slot_stride)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            testing_stock_slots: (0..worker_count * testing_stock_slot_stride)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            testing_stock_global: UnsafeCell::new(vec![
                0;
                usize::from(persist_testing)
                    * testing_layout.count_len
            ]),
            // As with testing, each worker owns its live current-state row. Only S69
            // uses the start-of-day snapshot. S58, S60 and B13 use live values
            // copied at publication.
            current_state_layout,
            track_current_state,
            persist_current_state,
            current_state_slot_stride,
            current_state_live: (0..worker_count * current_state_slot_stride)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            current_state_slots: (0..worker_count * current_state_slot_stride)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            current_state_global: UnsafeCell::new(vec![
                0;
                usize::from(persist_current_state)
                    * current_state_layout.count_len
            ]),
            // The above-epsilon active stock and its carrier subset are
            // maintained unconditionally: S01 and S24/S25 need them even
            // when the optional context-detail log is disabled. Only the
            // remaining four context stocks and detail persistence are gated
            // by track_infection_context. Every owner
            // worker maintains its own live stock row (mutations are
            // person-sharded), publish freezes that row into the worker's
            // slot, and commit sums the frozen slots so a published row
            // cannot mix epochs under lookahead.
            stock_slot_stride,
            infection_context_stock_live: (0..worker_count * stock_slot_stride)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            infection_context_stock_slots: (0..worker_count * stock_slot_stride)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            infection_context_stock_global: UnsafeCell::new(vec![
                0;
                DailyInfectionContextStock::COUNT
                    * layout.bacteria_count
            ]),
            infection_context_snapshot: UnsafeCell::new(vec![
                0;
                usize::from(persist_infection_context)
                    * infection_context_layout
                        .count_len
            ]),
            log: UnsafeCell::new(DailySummaryLog::new(layout)),
            activity_log: UnsafeCell::new(DailyActivitySummaryLog::new(activity_layout)),
            testing_log: UnsafeCell::new(DailyTestingSummaryLog::new(testing_layout)),
            infection_context_log: UnsafeCell::new(DailyInfectionContextSummaryLog::new(
                infection_context_layout,
            )),
            current_state_log: UnsafeCell::new(DailyCurrentStateSummaryLog::new(
                current_state_layout,
            )),
        }
    }

    pub(crate) fn publish(
        &self,
        worker_id: usize,
        epoch: u64,
        summary: &WorkerDailySummary,
        activity_values: [&[f64]; DailyActivityField::COUNT],
    ) {
        assert!(worker_id < self.worker_count);
        // Owner-only publication order; a run-boundary reset permits epoch reuse.
        let previous = unsafe { *self.slot_epochs[worker_id].get() };
        assert!(
            previous == u64::MAX || epoch > previous,
            "duplicate or stale daily publication epoch"
        );
        assert_eq!(summary.layout, self.layout);
        assert!(summary.enabled());
        let row_start = worker_id * self.slot_stride;
        // SAFETY: the owner worker is the sole writer for this padded row until exchange publish.
        let row = unsafe {
            std::slice::from_raw_parts_mut(
                self.slot_counts.as_ptr().cast::<u64>().add(row_start) as *mut u64,
                self.layout.count_len,
            )
        };
        row.copy_from_slice(summary.counts());
        if self.collect_activity {
            let row_start = worker_id * self.activity_slot_stride;
            let row = unsafe {
                std::slice::from_raw_parts_mut(
                    self.slot_activity_values
                        .as_ptr()
                        .cast::<f64>()
                        .add(row_start) as *mut f64,
                    self.activity_layout.value_count,
                )
            };
            for field in DailyActivityField::ALL {
                let values = activity_values[field as usize];
                assert_eq!(values.len(), self.activity_layout.bacteria_count);
                row[self.activity_layout.field_range(field)].copy_from_slice(values);
            }
        }
        // Freeze the owner's six maintained context stocks for this epoch.
        // Under lookahead the pending commit happens during a later pass that
        // already mutated the live rows; reading the frozen slots keeps every
        // published S24/S01 row pinned to its own epoch.
        let stock_cells =
            DailyInfectionContextStock::COUNT * self.infection_context_layout.bacteria_count;
        unsafe {
            // SAFETY: the owner worker is the sole writer of its own live row
            // and of its frozen slot until the exchange barrier; the two
            // padded rows are disjoint by construction.
            let live = self
                .infection_context_stock_live
                .as_ptr()
                .add(worker_id * self.stock_slot_stride);
            let slot = self
                .infection_context_stock_slots
                .as_ptr()
                .add(worker_id * self.stock_slot_stride)
                .cast_mut();
            std::ptr::copy_nonoverlapping(live, slot, stock_cells);
        }
        if self.track_testing {
            // Freeze the post-rule testing stocks into the owner slot so
            // later lookahead cannot change this epoch's observation.
            let testing_cells = self.testing_layout.count_len;
            unsafe {
                // SAFETY: the owner worker is the sole writer of its own
                // live row and of its frozen slot until the exchange
                // barrier; the padded rows are disjoint by construction.
                let live = self
                    .testing_stock_live
                    .as_ptr()
                    .add(worker_id * self.testing_stock_slot_stride);
                let slot = self
                    .testing_stock_slots
                    .as_ptr()
                    .add(worker_id * self.testing_stock_slot_stride)
                    .cast_mut();
                std::ptr::copy_nonoverlapping(live, slot, testing_cells);
            }
        }
        if self.track_current_state {
            // Freeze this epoch's post-rule stocks and accumulated applied
            // exposures. Classification overrides affect only this slot;
            // model-read live counters retain their current location.
            let offset = worker_id * self.current_state_slot_stride;
            unsafe {
                // SAFETY: the owner worker is the sole writer of its own
                // live row and of its frozen slot
                // until the exchange barrier; the padded rows are disjoint
                // by construction.
                let live = self.current_state_live.as_ptr().add(offset);
                let slot = self.current_state_slots.as_ptr().add(offset).cast_mut();
                for field in [
                    DailyCurrentStateField::OnDrugByDrug,
                    DailyCurrentStateField::InfectedOnDrugByPair,
                    DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
                    DailyCurrentStateField::InfectedAndOnDrugPeople,
                    DailyCurrentStateField::ExposedInfectionDays,
                    DailyCurrentStateField::EffectiveExposedInfectionDays,
                    DailyCurrentStateField::WithResistancePeople,
                    DailyCurrentStateField::InfectedPeopleBySyndrome,
                    DailyCurrentStateField::InfectionsByBacteriaSyndrome,
                    DailyCurrentStateField::OnDrugByRegionDrug,
                    DailyCurrentStateField::LivingByRegionAge,
                    DailyCurrentStateField::HospitalizedByRegion,
                ] {
                    let range = self.current_state_layout.field_range(field);
                    std::ptr::copy_nonoverlapping(
                        live.add(range.start),
                        slot.add(range.start),
                        range.len(),
                    );
                }
            }
        }
        unsafe {
            *self.slot_epochs[worker_id].get() = epoch;
        }
    }

    pub(crate) fn prepare_log(&self, rows: usize) {
        for worker in 0..self.worker_count {
            // SAFETY: host-side run boundary; no owner is publishing.
            unsafe {
                *self.slot_epochs[worker].get() = u64::MAX;
            }
        }
        // A run cannot overlap another run on this runtime. The previous log is extracted before
        // the next command can be sent, so no worker can access this allocation while it grows.
        let log = unsafe { &mut *self.log.get() };
        assert!(log.is_empty());
        log.reserve_rows(rows);
        if self.collect_activity {
            let activity_log = unsafe { &mut *self.activity_log.get() };
            assert!(activity_log.is_empty());
            activity_log.reserve_rows(rows);
        }
        if self.persist_testing {
            let testing_log = unsafe { &mut *self.testing_log.get() };
            assert!(testing_log.is_empty());
            testing_log.reserve_rows(rows);
        }
        if self.persist_infection_context {
            let log = unsafe { &mut *self.infection_context_log.get() };
            assert!(log.is_empty());
            log.reserve_rows(rows);
        }
        if self.persist_current_state {
            let current_state_log = unsafe { &mut *self.current_state_log.get() };
            assert!(current_state_log.is_empty());
            current_state_log.reserve_rows(rows);
        }
    }

    /// Replace only the owner's published observer copies. Live model-facing
    /// reference counts keep their current care/location classification.
    pub(crate) fn publish_schema6_observation_overrides(
        &self,
        worker_id: usize,
        current: &[u64],
        infection_context: &[u64],
    ) {
        assert!(worker_id < self.worker_count);
        if self.track_current_state {
            assert_eq!(current.len(), self.current_state_layout.count_len);
            unsafe {
                std::ptr::copy_nonoverlapping(
                    current.as_ptr(),
                    self.current_state_slots
                        .as_ptr()
                        .add(worker_id * self.current_state_slot_stride)
                        .cast_mut()
                        .cast::<u64>(),
                    current.len(),
                );
            }
        }
        if self.track_infection_context {
            assert_eq!(
                infection_context.len(),
                DailyInfectionContextStock::COUNT * self.infection_context_layout.bacteria_count
            );
            unsafe {
                std::ptr::copy_nonoverlapping(
                    infection_context.as_ptr(),
                    self.infection_context_stock_slots
                        .as_ptr()
                        .add(worker_id * self.stock_slot_stride)
                        .cast_mut()
                        .cast::<u64>(),
                    infection_context.len(),
                );
            }
        }
    }

    /// Returns the owner worker's live cell for one testing stock. Mutations
    /// are person-sharded, so every owner worker writes only its own padded
    /// row; the begin-of-day freeze and the publish slot copy carry the row
    /// to the committed log.
    #[inline]
    fn testing_stock_live_cell(
        &self,
        worker_id: usize,
        field: DailyTestingField,
        bacteria: usize,
    ) -> &UnsafeCell<u64> {
        debug_assert!(worker_id < self.worker_count);
        debug_assert!(self.track_testing);
        assert!(bacteria < self.testing_layout.bacteria_count);
        let index = worker_id * self.testing_stock_slot_stride
            + self.testing_layout.field_range(field).start
            + bacteria;
        &self.testing_stock_live[index]
    }

    #[inline]
    pub(crate) fn increment_testing_stock(
        &self,
        worker_id: usize,
        field: DailyTestingField,
        bacteria: usize,
    ) {
        if !self.track_testing {
            return;
        }
        let cell = self.testing_stock_live_cell(worker_id, field, bacteria);
        // SAFETY: the owner worker is the sole writer of its own live row.
        unsafe {
            *cell.get() += 1;
        }
    }

    #[inline]
    pub(crate) fn decrement_testing_stock(
        &self,
        worker_id: usize,
        field: DailyTestingField,
        bacteria: usize,
    ) {
        if !self.track_testing {
            return;
        }
        let cell = self.testing_stock_live_cell(worker_id, field, bacteria);
        // SAFETY: the owner worker is the sole writer of its own live row.
        unsafe {
            let value = cell.get();
            assert_ne!(*value, 0, "v3 testing stock underflow");
            *value -= 1;
        }
    }

    /// Readback of one owner worker's live current-state row. Ordinary runs do
    /// not call this; the comparison-identity constructor uses it once to bind
    /// the initialized incremental output stock to the external Full surface,
    /// and scan-oracle tests use the same observation.
    pub(crate) fn current_state_live_row(&self, worker_id: usize) -> Vec<u64> {
        assert!(worker_id < self.worker_count);
        if !self.track_current_state {
            return Vec::new();
        }
        let count_len = self.current_state_layout.count_len;
        let offset = worker_id * self.current_state_slot_stride;
        (0..count_len)
            .map(|cell| unsafe { *self.current_state_live[offset + cell].get() })
            .collect()
    }

    /// Returns the owner worker's live cell for one current-state stock.
    /// Mutations are person-sharded, so every owner worker writes only its
    /// own padded row; the begin-of-day freeze and the publish slot copy
    /// carry the row to the committed log.
    #[inline]
    fn current_state_live_cell(
        &self,
        worker_id: usize,
        field: DailyCurrentStateField,
        offset: usize,
    ) -> &UnsafeCell<u64> {
        debug_assert!(worker_id < self.worker_count);
        debug_assert!(self.track_current_state);
        let range = self.current_state_layout.field_range(field);
        assert!(offset < range.len());
        let index = worker_id * self.current_state_slot_stride + range.start + offset;
        &self.current_state_live[index]
    }

    #[inline]
    pub(crate) fn increment_current_state_stock(
        &self,
        worker_id: usize,
        field: DailyCurrentStateField,
        offset: usize,
    ) {
        if !self.track_current_state {
            return;
        }
        let cell = self.current_state_live_cell(worker_id, field, offset);
        // SAFETY: the owner worker is the sole writer of its own live row.
        unsafe {
            let value = cell.get();
            *value = (*value)
                .checked_add(1)
                .expect("v3 current-state stock overflow");
        }
    }

    /// Resets the two applied-exposure daily counters (S19/S20) in the owner
    /// worker's live row. Called once per pass at the start of the shard's
    /// `apply_activity` traversal, exactly where the four f64 activity planes
    /// are refilled. The stock fields are never reset: they are
    /// running reference counts. The owner's epoch-N publish slot was already
    /// pinned before its pass N+1 traversal can run, so this reset cannot
    /// contaminate a frozen row even under lookahead.
    pub(crate) fn reset_applied_exposure_counters(&self, worker_id: usize) {
        if !self.track_current_state {
            return;
        }
        assert!(worker_id < self.worker_count);
        for field in [
            DailyCurrentStateField::ExposedInfectionDays,
            DailyCurrentStateField::EffectiveExposedInfectionDays,
        ] {
            let range = self.current_state_layout.field_range(field);
            let offset = worker_id * self.current_state_slot_stride + range.start;
            for cell in 0..range.len() {
                // SAFETY: the owner worker is the sole writer of its own
                // live row, and only ever from its own sequential pass.
                unsafe {
                    *self.current_state_live[offset + cell].get() = 0;
                }
            }
        }
    }

    #[inline]
    pub(crate) fn decrement_current_state_stock(
        &self,
        worker_id: usize,
        field: DailyCurrentStateField,
        offset: usize,
    ) {
        if !self.track_current_state {
            return;
        }
        let cell = self.current_state_live_cell(worker_id, field, offset);
        // SAFETY: the owner worker is the sole writer of its own live row.
        unsafe {
            let value = cell.get();
            assert_ne!(*value, 0, "v3 current-state stock underflow");
            *value -= 1;
        }
    }

    #[inline]
    pub(crate) fn tracks_current_state(&self) -> bool {
        self.track_current_state
    }

    /// Returns the owner worker's live cell for one maintained context stock.
    /// Mutations are person-sharded, so every owner worker writes only its
    /// own padded row; publish freezes that row into the worker's slot for
    /// the pending commit.
    #[inline]
    fn infection_context_stock_cell(
        &self,
        worker_id: usize,
        stock: DailyInfectionContextStock,
        bacteria: usize,
    ) -> &UnsafeCell<u64> {
        debug_assert!(worker_id < self.worker_count);
        assert!(bacteria < self.infection_context_layout.bacteria_count);
        let index = worker_id * self.stock_slot_stride
            + stock as usize * self.infection_context_layout.bacteria_count
            + bacteria;
        &self.infection_context_stock_live[index]
    }

    #[inline]
    pub(crate) fn increment_infection_context_stock(
        &self,
        worker_id: usize,
        stock: DailyInfectionContextStock,
        bacteria: usize,
    ) {
        if !self.track_infection_context
            && !matches!(
                stock,
                DailyInfectionContextStock::ActiveAboveEpsInfections
                    | DailyInfectionContextStock::CarrierInfections
            )
        {
            return;
        }
        let cell = self.infection_context_stock_cell(worker_id, stock, bacteria);
        // SAFETY: the owner worker is the sole writer of its own stock row.
        unsafe {
            *cell.get() += 1;
        }
    }

    #[inline]
    pub(crate) fn tracks_infection_context(&self) -> bool {
        self.track_infection_context
    }

    #[inline]
    pub(crate) fn decrement_infection_context_stock(
        &self,
        worker_id: usize,
        stock: DailyInfectionContextStock,
        bacteria: usize,
    ) {
        if !self.track_infection_context
            && !matches!(
                stock,
                DailyInfectionContextStock::ActiveAboveEpsInfections
                    | DailyInfectionContextStock::CarrierInfections
            )
        {
            return;
        }
        let cell = self.infection_context_stock_cell(worker_id, stock, bacteria);
        // SAFETY: the owner worker is the sole writer of its own stock row.
        unsafe {
            let previous = *cell.get();
            assert_ne!(previous, 0, "v3 infection-context stock underflow");
            *cell.get() = previous - 1;
        }
    }

    #[inline]
    pub(crate) fn adjust_infection_context_stock(
        &self,
        worker_id: usize,
        stock: DailyInfectionContextStock,
        bacteria: usize,
        delta: i64,
    ) {
        if (!self.track_infection_context
            && !matches!(
                stock,
                DailyInfectionContextStock::ActiveAboveEpsInfections
                    | DailyInfectionContextStock::CarrierInfections
            ))
            || delta == 0
        {
            return;
        }
        let cell = self.infection_context_stock_cell(worker_id, stock, bacteria);
        // SAFETY: the owner worker is the sole writer of its own stock row.
        unsafe {
            if delta > 0 {
                *cell.get() += delta as u64;
            } else {
                let amount = delta.unsigned_abs();
                let previous = *cell.get();
                assert!(previous >= amount, "v3 infection-context stock underflow");
                *cell.get() = previous - amount;
            }
        }
    }

    pub(crate) fn reduce(&self, worker_id: usize) {
        let start = self.layout.count_len * worker_id / self.worker_count;
        let end = self.layout.count_len * (worker_id + 1) / self.worker_count;
        self.reduce_count_range(start, end);
        if self.collect_activity {
            let block_width = if self.native_activity_reduce { 8 } else { 1 };
            let (start, end) = partition_reduction_range(
                self.activity_layout.value_count,
                worker_id,
                self.worker_count,
                block_width,
            );
            self.reduce_activity_range(start, end);
        }
    }

    pub(crate) fn reduce_all(&self) {
        self.reduce_count_range(0, self.layout.count_len);
        if self.collect_activity {
            self.reduce_activity_range(0, self.activity_layout.value_count);
        }
    }

    fn reduce_count_range(&self, start: usize, end: usize) {
        for cell in start..end {
            let mut sum = 0u64;
            for worker in 0..self.worker_count {
                let index = worker * self.slot_stride + cell;
                sum = sum.wrapping_add(unsafe { *self.slot_counts[index].get() });
            }
            unsafe {
                *self.global_counts[cell].get() = sum;
            }
        }
    }

    fn reduce_activity_range(&self, start: usize, end: usize) {
        if self.native_activity_reduce {
            native_activity_summary_reduce(
                &self.slot_activity_values,
                self.worker_count,
                self.activity_slot_stride,
                self.activity_layout.value_count,
                start,
                end,
                &self.global_activity_values,
            );
            return;
        }
        for cell in start..end {
            let mut sum = 0.0f64;
            for worker in 0..self.worker_count {
                let index = worker * self.activity_slot_stride + cell;
                sum += unsafe { *self.slot_activity_values[index].get() };
            }
            unsafe {
                *self.global_activity_values[cell].get() = sum;
            }
        }
    }

    pub(crate) fn commit(&self, epoch: u64) {
        debug_assert!((0..self.worker_count)
            .all(|worker| unsafe { *self.slot_epochs[worker].get() == epoch }));
        // Reduce only the frozen per-owner stock slots for this epoch. Under
        // lookahead the live rows already moved on to the next pass; the
        // frozen slots are the only epoch-stable source for S01 and every
        // S24 projection. Padding between the
        // semantic cells never enters the reduction.
        let stock_cells =
            DailyInfectionContextStock::COUNT * self.infection_context_layout.bacteria_count;
        {
            let global = unsafe { &mut *self.infection_context_stock_global.get() };
            debug_assert_eq!(global.len(), stock_cells);
            for (cell, value) in global.iter_mut().enumerate() {
                let mut sum = 0u64;
                for worker in 0..self.worker_count {
                    let index = worker * self.stock_slot_stride + cell;
                    // SAFETY: every owner froze its slot at publication; the
                    // exchange barrier orders those writes before this read.
                    sum = sum
                        .wrapping_add(unsafe { *self.infection_context_stock_slots[index].get() });
                }
                *value = sum;
            }
        }
        let stock_global = unsafe { &*self.infection_context_stock_global.get() };
        // Official `13e99a3` counts `<bacteria>_currently_infected` (S01)
        // only for records with `level > INFECTION_EPS`. Project the
        // maintained above-epsilon stock into the global Infections range
        // once, after worker reduction and before the base log push; raw
        // record occupancy is not a reporting source.
        {
            let infections_start = self
                .layout
                .bacteria_range(DailyBacteriaCount::Infections)
                .start;
            let active_start = DailyInfectionContextStock::ActiveAboveEpsInfections as usize
                * self.layout.bacteria_count;
            for bacteria in 0..self.layout.bacteria_count {
                let value = stock_global[active_start + bacteria];
                // SAFETY: every worker row is reduced before commit; the
                // exchange owner thread performs this single projection.
                unsafe {
                    *self.global_counts[infections_start + bacteria].get() = value;
                }
            }
        }
        // Current-v1 `ed0243b4` computes B19/B24 from the current row plus
        // at most 364 prior rows already present in `summary_log`, before
        // pushing the current retained row. `commit` is exactly v3's retained-
        // row admission point, so uncollected epochs never enter this ring.
        let source = |field: DailyScalar| {
            // SAFETY: every worker's disjoint reduction range completed
            // before the single commit owner reads the global row.
            unsafe { *self.global_counts[self.layout.scalar_index(field)].get() }
        };
        let trailing = unsafe {
            // SAFETY: commit is serialized by the exchange protocol and is
            // the only mutator of this runtime-global ring.
            (&mut *self.trailing_window.get()).advance([
                source(DailyScalar::NewlyInfectedCount),
                source(DailyScalar::TotalDeaths),
                source(DailyScalar::DeathsBackground),
                source(DailyScalar::DeathsSepsis),
                source(DailyScalar::DeathsInfectionNonSepsis),
                source(DailyScalar::DeathsDrugToxicity),
            ])
        };
        for field in DailyTrailingWindowCount::ALL {
            // SAFETY: the single commit owner writes the derived tail after
            // reduction and before the immutable retained-row copy.
            unsafe {
                *self.global_counts[self.layout.trailing_window_index(field)].get() =
                    trailing[field as usize];
            }
        }
        // SAFETY: every global column has completed before the existing exchange commit point.
        let counts = unsafe {
            std::slice::from_raw_parts(
                self.global_counts.as_ptr().cast::<u64>(),
                self.layout.count_len,
            )
        };
        unsafe {
            (*self.log.get()).push(epoch, counts);
        }
        if self.collect_activity {
            let values = unsafe {
                std::slice::from_raw_parts(
                    self.global_activity_values.as_ptr().cast::<f64>(),
                    self.activity_layout.value_count,
                )
            };
            unsafe {
                (*self.activity_log.get()).push(epoch, values);
            }
        }
        if self.persist_testing {
            // Publish the epoch's begin-of-day freeze, reduced from the
            // frozen per-owner slots — never the live stock: day-t testing
            // mutations belong to row t+1, matching current-v1 `ed0243b4`'s
            // pre-transition collection. The frozen slots are the only
            // epoch-stable source under lookahead.
            let testing_cells = self.testing_layout.count_len;
            {
                let global = unsafe { &mut *self.testing_stock_global.get() };
                debug_assert_eq!(global.len(), testing_cells);
                for (cell, value) in global.iter_mut().enumerate() {
                    let mut sum = 0u64;
                    for worker in 0..self.worker_count {
                        let index = worker * self.testing_stock_slot_stride + cell;
                        // SAFETY: every owner froze its slot at publication;
                        // the exchange barrier orders those writes before
                        // this read.
                        sum = sum.wrapping_add(unsafe { *self.testing_stock_slots[index].get() });
                    }
                    *value = sum;
                }
            }
            let counts = unsafe { &*self.testing_stock_global.get() };
            unsafe {
                (*self.testing_log.get()).push(epoch, counts);
            }
        }
        if self.persist_current_state {
            // Publish the epoch's assembled slots, reduced from the frozen
            // per-owner slots — never the live stock: the S58/S60/B13
            // planes were copied live at publish (post-rule current
            // state) and the S69 plane came from the epoch's
            // begin-of-day freeze. The frozen slots are the only
            // epoch-stable source under lookahead.
            let current_state_cells = self.current_state_layout.count_len;
            {
                let global = unsafe { &mut *self.current_state_global.get() };
                debug_assert_eq!(global.len(), current_state_cells);
                for (cell, value) in global.iter_mut().enumerate() {
                    let mut sum = 0u64;
                    for worker in 0..self.worker_count {
                        let index = worker * self.current_state_slot_stride + cell;
                        // SAFETY: every owner froze its slot at publication;
                        // the exchange barrier orders those writes before
                        // this read.
                        sum = sum
                            .checked_add(unsafe { *self.current_state_slots[index].get() })
                            .expect("v3 current-state reduction overflow");
                    }
                    *value = sum;
                }
            }
            let counts = unsafe { &*self.current_state_global.get() };
            unsafe {
                (*self.current_state_log.get()).push(epoch, counts);
            }
        }
        if self.persist_infection_context {
            let snapshot = unsafe { &mut *self.infection_context_snapshot.get() };
            let bacteria_count = self.infection_context_layout.bacteria_count;
            let carrier_start = self
                .infection_context_layout
                .field_range(DailyInfectionContextField::CarrierInfections)
                .start;
            let non_carrier_start = self
                .infection_context_layout
                .field_range(DailyInfectionContextField::NonCarrierInfections)
                .start;
            let hospital_start = self
                .infection_context_layout
                .field_range(DailyInfectionContextField::CurrentlyHospitalizedInfections)
                .start;
            let community_start = self
                .infection_context_layout
                .field_range(DailyInfectionContextField::CurrentlyCommunityInfections)
                .start;
            let resistant_carrier_start = self
                .infection_context_layout
                .field_range(DailyInfectionContextField::ResistantCarrierInfections)
                .start;
            let resistant_non_carrier_start = self
                .infection_context_layout
                .field_range(DailyInfectionContextField::ResistantNonCarrierInfections)
                .start;
            let resistant_hospital_start = self
                .infection_context_layout
                .field_range(DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections)
                .start;
            let resistant_community_start = self
                .infection_context_layout
                .field_range(DailyInfectionContextField::ResistantCurrentlyCommunityInfections)
                .start;
            let active_stock_start =
                DailyInfectionContextStock::ActiveAboveEpsInfections as usize * bacteria_count;
            let hospital_stock_start = DailyInfectionContextStock::CurrentlyHospitalizedInfections
                as usize
                * bacteria_count;
            let resistant_stock_start =
                DailyInfectionContextStock::ResistantInfections as usize * bacteria_count;
            let resistant_carrier_stock_start =
                DailyInfectionContextStock::ResistantCarrierInfections as usize * bacteria_count;
            let resistant_hospital_stock_start =
                DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections as usize
                    * bacteria_count;
            for bacteria in 0..bacteria_count {
                // Revision `13e99a3` counts records strictly above `INFECTION_EPS`. Use
                // the maintained active stock and the frozen per-epoch totals computed
                // at the start of this commit.
                let total = stock_global[active_stock_start + bacteria];
                let carrier = stock_global[bacteria];
                let hospital = stock_global[hospital_stock_start + bacteria];
                let resistant_total = stock_global[resistant_stock_start + bacteria];
                let resistant_carrier = stock_global[resistant_carrier_stock_start + bacteria];
                let resistant_hospital = stock_global[resistant_hospital_stock_start + bacteria];
                assert!(carrier <= total, "v3 carrier-infection stock exceeds total");
                assert!(
                    hospital <= total,
                    "v3 currently-hospitalized infection stock exceeds total"
                );
                assert!(
                    resistant_total <= total,
                    "v3 resistant-infection total exceeds infections"
                );
                assert!(
                    resistant_carrier <= resistant_total,
                    "v3 resistant-carrier stock exceeds resistant infections"
                );
                assert!(
                    resistant_carrier <= carrier,
                    "v3 resistant-carrier stock exceeds carrier infections"
                );
                assert!(
                    resistant_hospital <= resistant_total,
                    "v3 resistant currently-hospitalized stock exceeds resistant infections"
                );
                assert!(
                    resistant_hospital <= hospital,
                    "v3 resistant currently-hospitalized stock exceeds hospitalized infections"
                );
                snapshot[carrier_start + bacteria] = carrier;
                snapshot[non_carrier_start + bacteria] = total - carrier;
                snapshot[hospital_start + bacteria] = hospital;
                snapshot[community_start + bacteria] = total - hospital;
                snapshot[resistant_carrier_start + bacteria] = resistant_carrier;
                snapshot[resistant_non_carrier_start + bacteria] =
                    resistant_total - resistant_carrier;
                snapshot[resistant_hospital_start + bacteria] = resistant_hospital;
                snapshot[resistant_community_start + bacteria] =
                    resistant_total - resistant_hospital;
            }
            unsafe {
                (*self.infection_context_log.get()).push(epoch, snapshot);
            }
        }
    }

    pub(crate) fn take_log(&self) -> DailySummaryLog {
        // Worker replies are all received before the runtime calls this; no shard can publish or
        // commit until a later run command is sent.
        unsafe { std::mem::replace(&mut *self.log.get(), DailySummaryLog::new(self.layout)) }
    }

    pub(crate) fn take_activity_log(&self) -> DailyActivitySummaryLog {
        unsafe {
            std::mem::replace(
                &mut *self.activity_log.get(),
                DailyActivitySummaryLog::new(self.activity_layout),
            )
        }
    }

    pub(crate) fn take_testing_log(&self) -> DailyTestingSummaryLog {
        unsafe {
            std::mem::replace(
                &mut *self.testing_log.get(),
                DailyTestingSummaryLog::new(self.testing_layout),
            )
        }
    }

    pub(crate) fn take_current_state_log(&self) -> DailyCurrentStateSummaryLog {
        unsafe {
            std::mem::replace(
                &mut *self.current_state_log.get(),
                DailyCurrentStateSummaryLog::new(self.current_state_layout),
            )
        }
    }

    pub(crate) fn take_infection_context_log(&self) -> DailyInfectionContextSummaryLog {
        unsafe {
            std::mem::replace(
                &mut *self.infection_context_log.get(),
                DailyInfectionContextSummaryLog::new(self.infection_context_layout),
            )
        }
    }
}

fn partition_reduction_range(
    value_count: usize,
    worker_id: usize,
    worker_count: usize,
    block_width: usize,
) -> (usize, usize) {
    debug_assert!(worker_id < worker_count);
    debug_assert_ne!(block_width, 0);
    let blocks = value_count.div_ceil(block_width);
    let start_block = blocks * worker_id / worker_count;
    let end_block = blocks * (worker_id + 1) / worker_count;
    (
        (start_block * block_width).min(value_count),
        (end_block * block_width).min(value_count),
    )
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
extern "C" {
    fn amr_v3_reduce_f64_summary_rows_avx512(
        slot_values: *const f64,
        worker_count: usize,
        row_stride: usize,
        value_count: usize,
        start: usize,
        end: usize,
        global_values: *mut f64,
    );
}

#[inline]
fn native_activity_summary_reduce_available() -> bool {
    cfg!(all(feature = "native-c-kernels", target_arch = "x86_64"))
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
fn native_activity_summary_reduce(
    slot_values: &[UnsafeCell<f64>],
    worker_count: usize,
    row_stride: usize,
    value_count: usize,
    start: usize,
    end: usize,
    global_values: &[UnsafeCell<f64>],
) {
    // SAFETY: all worker rows are published before reduction, and each caller owns a disjoint
    // output range until the generation completion barrier.
    unsafe {
        amr_v3_reduce_f64_summary_rows_avx512(
            slot_values.as_ptr().cast::<f64>(),
            worker_count,
            row_stride,
            value_count,
            start,
            end,
            global_values.as_ptr().cast::<f64>() as *mut f64,
        );
    }
}

#[cfg(not(all(feature = "native-c-kernels", target_arch = "x86_64")))]
fn native_activity_summary_reduce(
    _slot_values: &[UnsafeCell<f64>],
    _worker_count: usize,
    _row_stride: usize,
    _value_count: usize,
    _start: usize,
    _end: usize,
    _global_values: &[UnsafeCell<f64>],
) {
    unreachable!("native v3 activity summary reduction is unavailable on this build")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn genotype_detail_log_preserves_typed_rows_and_derives_minority_counts() {
        let layout = DailyGenotypeDetailSummaryLayout::new(2, 3, 4);
        let mut log = DailyGenotypeDetailSummaryLog::new(layout);
        log.reserve_rows(2);
        let mic_sums = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let mic_lt2 = [1, 2, 3, 4, 5, 6];
        let mechanism_counts = [7, 8, 9, 10, 11, 12, 13, 14];
        log.push(
            41,
            &mic_sums,
            &mic_lt2,
            &mechanism_counts,
            &[15, 20],
            &[4, 7],
        );

        assert_eq!(log.len(), 1);
        assert!(!log.is_empty());
        assert!(log.resident_bytes() >= std::mem::size_of::<u64>());
        assert_ne!(log.fingerprint(), 0);
        let row = log.row(0).unwrap();
        assert_eq!(row.epoch(), 41);
        assert_eq!(row.mic_sum_by_pair(), mic_sums);
        assert_eq!(row.mic_lt2_by_pair(), mic_lt2);
        assert_eq!(row.mechanism_counts(), mechanism_counts);
        assert_eq!(row.microbiome_resistant_by_bacteria(), &[15, 20]);
        assert_eq!(row.microbiome_minority_by_bacteria(), &[11, 13]);
        assert_eq!(row.microbiome_majority_by_bacteria(), &[4, 7]);
        assert_eq!(row.mic_sum(1, 2), 6.0);
        assert_eq!(row.mic_lt2(0, 1), 2);
        assert_eq!(row.mechanism_count(1, 3), 14);
        assert!(log.row(1).is_none());
    }

    #[test]
    fn daily_exchange_reduces_worker_stocks_and_flows() {
        let layout = DailySummaryLayout::new(3);
        let exchange = DailySummaryExchange::new(
            4, layout, true, true, true, true, true, true, 1, false, false,
        );
        let mut frames = (0..4)
            .map(|_| WorkerDailySummary::new(layout, 16, 0b111))
            .collect::<Vec<_>>();
        // The maintained context stocks are frozen into each owner's slot at
        // publication, so build them before the
        // publish calls.
        for _ in 0..10 {
            exchange.increment_infection_context_stock(
                0,
                DailyInfectionContextStock::ActiveAboveEpsInfections,
                1,
            );
        }
        for _ in 0..4 {
            exchange.increment_infection_context_stock(
                0,
                DailyInfectionContextStock::CarrierInfections,
                1,
            );
        }
        for _ in 0..3 {
            exchange.increment_infection_context_stock(
                0,
                DailyInfectionContextStock::CurrentlyHospitalizedInfections,
                1,
            );
        }
        for _ in 0..2 {
            exchange.increment_infection_context_stock(
                0,
                DailyInfectionContextStock::ResistantCarrierInfections,
                1,
            );
        }
        for _ in 0..5 {
            exchange.increment_infection_context_stock(
                0,
                DailyInfectionContextStock::ResistantInfections,
                1,
            );
        }
        exchange.increment_infection_context_stock(
            0,
            DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections,
            1,
        );
        // The maintained testing stocks are accumulated through the previous
        // day, then frozen at this epoch's begin-of-day boundary and copied
        // into each owner's slot at publication — exactly the production
        // phase order (freeze before rules, publish after).
        for worker in 0..4 {
            for bacteria in 0..3 {
                for _ in 0..worker + 1 {
                    exchange.increment_testing_stock(
                        worker,
                        DailyTestingField::IdentifiedInfections,
                        bacteria,
                    );
                }
                for _ in 0..worker % 2 {
                    exchange.increment_testing_stock(
                        worker,
                        DailyTestingField::ResistanceTestedInfections,
                        bacteria,
                    );
                }
            }
        }
        for (worker, frame) in frames.iter_mut().enumerate() {
            frame.begin_day(true);
            frame.set_scalar(DailyScalar::TotalPopulation, 10 + worker as u64);
            let unit = worker as u64 + 1;
            frame.add_scalar(DailyScalar::NewlyInfectedCount, unit);
            frame.add_scalar(DailyScalar::TotalDeaths, 10 * unit);
            frame.add_scalar(DailyScalar::DeathsBackground, 2 * unit);
            frame.add_scalar(DailyScalar::DeathsSepsis, 3 * unit);
            frame.add_scalar(DailyScalar::DeathsInfectionNonSepsis, 4 * unit);
            frame.add_scalar(DailyScalar::DeathsDrugToxicity, unit);
            frame.add_scalar(DailyScalar::DeathsSepsisModelScope, worker as u64 + 1);
            frame.add_scalar(
                DailyScalar::DeathsInfectionNonSepsisModelScope,
                (worker as u64 + 1) * 2,
            );
            frame.add_bacteria(DailyBacteriaCount::Infections, 2, worker as u64 + 1);
            frame.add_bacteria(
                DailyBacteriaCount::MicrobiomeResistantPresence,
                1,
                worker as u64 + 2,
            );
            frame.add_bacteria(DailyBacteriaCount::DeathsUnder5, 0, worker as u64 + 1);
            frame.add_bacteria(DailyBacteriaCount::DeathsOver65, 2, (worker as u64 + 1) * 3);
            frame.add_bacteria(
                DailyBacteriaCount::DeathsHospitalAcquired,
                0,
                worker as u64 + 1,
            );
            frame.add_bacteria(
                DailyBacteriaCount::DeathsCommunityAcquired,
                2,
                (worker as u64 + 1) * 2,
            );
            frame.add_bacteria_region_death(1, 5, worker as u64 + 1);
            frame.add_region_cause_death(2, DailyDeathCause::DrugToxicity, worker as u64 + 1);
            frame.add_region_age_cause_death(
                3,
                4,
                DailyDeathCause::InfectionNonSepsis,
                (worker as u64 + 1) * 2,
            );
            frame.add_syndrome_region_death(
                DailySyndromeDeathCause::Sepsis,
                1,
                0,
                worker as u64 + 1,
            );
            frame.add_syndrome_region_death(
                DailySyndromeDeathCause::InfectionNonSepsis,
                10,
                5,
                (worker as u64 + 1) * 3,
            );
            let activity = [worker as f64 + 1.0; 3];
            let max_activity = [(worker as f64 + 1.0) * 2.0; 3];
            let pure_activity = [(worker as f64 + 1.0) * 3.0; 3];
            let max_pure_activity = [(worker as f64 + 1.0) * 4.0; 3];
            let potential_activity = [(worker as f64 + 1.0) * 5.0; 3];
            let max_potential_activity = [(worker as f64 + 1.0) * 6.0; 3];
            exchange.publish(
                worker,
                123,
                frame,
                [
                    &activity,
                    &max_activity,
                    &pure_activity,
                    &max_pure_activity,
                    &potential_activity,
                    &max_potential_activity,
                ],
            );
        }
        for worker in 0..4 {
            exchange.reduce(worker);
        }
        exchange.commit(123);

        let log = exchange.take_log();
        let row = log.row(0).unwrap();
        assert_eq!(row.epoch(), 123);
        assert_eq!(row.scalar(DailyScalar::TotalPopulation), 46);
        assert_eq!(row.infection_acquisition_people_past_year(), 10);
        assert_eq!(row.deaths_past_year(), 100);
        assert_eq!(row.deaths_background_past_year(), 20);
        assert_eq!(row.deaths_sepsis_past_year(), 30);
        assert_eq!(row.deaths_infection_non_sepsis_past_year(), 40);
        assert_eq!(row.deaths_drug_toxicity_past_year(), 10);
        assert_eq!(row.deaths_sepsis_model_scope(), 10);
        assert_eq!(row.deaths_infection_non_sepsis_model_scope(), 20);
        // The S01 range is projected from the maintained above-epsilon stock
        // at commit: bacteria 1 shows the ten stock increments, and the ten
        // worker-frame Infections additions for bacteria 2 are replaced.
        assert_eq!(row.by_bacteria(DailyBacteriaCount::Infections), &[0, 10, 0]);
        assert_eq!(
            row.by_bacteria(DailyBacteriaCount::MicrobiomeResistantPresence),
            &[0, 14, 0]
        );
        assert_eq!(row.deaths_under_5_by_bacteria(), &[10, 0, 0]);
        assert_eq!(row.deaths_over_65_by_bacteria(), &[0, 0, 30]);
        assert_eq!(row.deaths_hospital_acquired_by_bacteria(), &[10, 0, 0]);
        assert_eq!(row.deaths_community_acquired_by_bacteria(), &[0, 0, 20]);
        assert_eq!(row.infected_deaths(1, 5), 10);
        assert_eq!(
            row.deaths_infected_by_bacteria_region().iter().sum::<u64>(),
            10
        );
        assert_eq!(row.regional_deaths(2, DailyDeathCause::DrugToxicity), 10);
        assert_eq!(row.deaths_by_region().iter().sum::<u64>(), 10);
        assert_eq!(
            row.regional_age_deaths(3, 4, DailyDeathCause::InfectionNonSepsis),
            20
        );
        assert_eq!(row.deaths_by_region_age().iter().sum::<u64>(), 20);
        assert_eq!(
            row.syndrome_regional_deaths(DailySyndromeDeathCause::Sepsis, 1, 0),
            10
        );
        assert_eq!(
            row.syndrome_deaths_sepsis_by_region().iter().sum::<u64>(),
            10
        );
        assert_eq!(
            row.syndrome_regional_deaths(DailySyndromeDeathCause::InfectionNonSepsis, 10, 5,),
            30
        );
        assert_eq!(
            row.syndrome_deaths_infection_non_sepsis_by_region()
                .iter()
                .sum::<u64>(),
            30
        );
        assert!(exchange.take_log().is_empty());

        let activity_log = exchange.take_activity_log();
        let activity_row = activity_log.row(0).unwrap();
        assert_eq!(activity_row.epoch(), 123);
        assert_eq!(
            activity_row.by_bacteria(DailyActivityField::AppliedActivity),
            &[10.0; 3]
        );
        assert_eq!(
            activity_row.by_bacteria(DailyActivityField::MaxPossibleAppliedActivity),
            &[20.0; 3]
        );
        assert_eq!(
            activity_row.value(DailyActivityField::AppliedExposurePotencyRetained, 2),
            30.0
        );
        assert_eq!(
            activity_row.value(DailyActivityField::AppliedExposurePotency, 1),
            40.0
        );
        assert_eq!(
            activity_row.value(DailyActivityField::PotentialActivityExistingDrugs, 0),
            50.0
        );
        assert_eq!(
            activity_row.value(
                DailyActivityField::MaxPossiblePotentialActivityExistingDrugs,
                2,
            ),
            60.0
        );
        assert!(exchange.take_activity_log().is_empty());

        let testing_log = exchange.take_testing_log();
        let testing_row = testing_log.row(0).unwrap();
        assert_eq!(testing_row.epoch(), 123);
        assert_eq!(
            testing_row.by_bacteria(DailyTestingField::IdentifiedInfections),
            &[10; 3]
        );
        assert_eq!(
            testing_row.count(DailyTestingField::ResistanceTestedInfections, 2),
            2
        );
        assert!(exchange.take_testing_log().is_empty());

        let context_log = exchange.take_infection_context_log();
        let context_row = context_log.row(0).unwrap();
        assert_eq!(context_row.epoch(), 123);
        assert_eq!(
            context_row.by_bacteria(DailyInfectionContextField::CarrierInfections),
            &[0, 4, 0]
        );
        assert_eq!(
            context_row.by_bacteria(DailyInfectionContextField::NonCarrierInfections),
            &[0, 6, 0]
        );
        assert_eq!(
            context_row.by_bacteria(DailyInfectionContextField::CurrentlyHospitalizedInfections),
            &[0, 3, 0]
        );
        assert_eq!(
            context_row.count(DailyInfectionContextField::CurrentlyCommunityInfections, 1),
            7
        );
        assert_eq!(
            context_row.by_bacteria(DailyInfectionContextField::ResistantCarrierInfections),
            &[0, 2, 0]
        );
        assert_eq!(
            context_row.by_bacteria(DailyInfectionContextField::ResistantNonCarrierInfections),
            &[0, 3, 0]
        );
        assert_eq!(
            context_row.count(
                DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections,
                1,
            ),
            1
        );
        assert_eq!(
            context_row.count(
                DailyInfectionContextField::ResistantCurrentlyCommunityInfections,
                1,
            ),
            4
        );
        assert!(exchange.take_infection_context_log().is_empty());
    }

    #[test]
    fn trailing_year_window_matches_v1_retained_history_oracle() {
        // Official v1 `ed0243b4` scans at most 364 prior retained rows and
        // then adds the current row. This deliberately slow test oracle keeps
        // that source shape; production uses the O(1) ring.
        let mut window = DailyTrailingWindow::new();
        let mut retained = Vec::<[u64; DailyTrailingWindowCount::COUNT]>::new();
        for ordinal in 1..=366u64 {
            let incoming = [
                ordinal,
                ordinal * 10,
                ordinal * 2,
                ordinal * 3,
                ordinal * 4,
                ordinal * 5,
            ];
            let start = retained.len().saturating_sub(364);
            let mut expected = incoming;
            for prior in &retained[start..] {
                for field in 0..DailyTrailingWindowCount::COUNT {
                    expected[field] += prior[field];
                }
            }
            assert_eq!(window.advance(incoming), expected, "retained row {ordinal}");
            retained.push(incoming);
        }
        assert_eq!(window.len, 365);
        assert_eq!(window.next, 1, "row 366 evicts the first retained row");
    }

    #[test]
    fn trailing_windows_project_after_reduction_and_survive_log_drains() {
        let layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            2, layout, false, false, false, false, false, false, 1, false, false,
        );
        let activity = [0.0f64; 1];
        let commit = |epoch: u64, sources: [[u64; DailyTrailingWindowCount::COUNT]; 2]| {
            for (worker, source) in sources.into_iter().enumerate() {
                let mut frame = WorkerDailySummary::new(layout, 2, 0b1);
                frame.begin_day(true);
                frame.set_scalar(DailyScalar::NewlyInfectedCount, source[0]);
                frame.set_scalar(DailyScalar::TotalDeaths, source[1]);
                frame.set_scalar(DailyScalar::DeathsBackground, source[2]);
                frame.set_scalar(DailyScalar::DeathsSepsis, source[3]);
                frame.set_scalar(DailyScalar::DeathsInfectionNonSepsis, source[4]);
                frame.set_scalar(DailyScalar::DeathsDrugToxicity, source[5]);
                exchange.publish(
                    worker,
                    epoch,
                    &frame,
                    [
                        &activity, &activity, &activity, &activity, &activity, &activity,
                    ],
                );
            }
            exchange.reduce_all();
            exchange.commit(epoch);
        };

        exchange.prepare_log(1);
        commit(7, [[1, 10, 2, 3, 4, 1], [2, 20, 4, 6, 8, 2]]);
        let first = exchange.take_log();
        let first = first.row(0).expect("first retained row");
        assert_eq!(
            DailyTrailingWindowCount::ALL.map(|field| first.trailing_window(field)),
            [3, 30, 6, 9, 12, 3]
        );

        // Draining/allocating the transport log does not reset the model's
        // retained-row history. Epochs 8..999 have no commit and therefore
        // consume no implicit zero slots.
        exchange.prepare_log(1);
        commit(1_000, [[5, 50, 10, 15, 20, 5], [7, 70, 14, 21, 28, 7]]);
        let second = exchange.take_log();
        let second = second.row(0).expect("second retained row");
        assert_eq!(second.epoch(), 1_000);
        assert_eq!(
            DailyTrailingWindowCount::ALL.map(|field| second.trailing_window(field)),
            [15, 150, 30, 45, 60, 15]
        );
    }

    #[test]
    fn trailing_window_overflow_fails_before_ring_mutation() {
        let mut window = DailyTrailingWindow::new();
        assert_eq!(
            window.advance([u64::MAX, 0, 0, 0, 0, 0]),
            [u64::MAX, 0, 0, 0, 0, 0]
        );
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            window.advance([1, 0, 0, 0, 0, 0]);
        }));
        assert!(result.is_err());
        assert_eq!(window.sums, [u64::MAX, 0, 0, 0, 0, 0]);
        assert_eq!(window.len, 1);
        assert_eq!(window.next, 1);
        assert_eq!(window.rows[1], [0; DailyTrailingWindowCount::COUNT]);
    }

    #[test]
    fn testing_s26_layout_matches_v1_field_contract() {
        // The typed testing layout is exactly the frozen v1 S26 contract:
        // 42 `<bacteria>_infected_with_test_identified` fields in
        // BACTERIA_LIST order followed by 42
        // `<bacteria>_infected_with_test_for_resistance` fields in the same
        // order, and the second plane is result-ready by construction.
        use crate::simulation::population::BACTERIA_LIST;
        assert_eq!(BACTERIA_LIST.len(), 42);
        let layout = DailyTestingSummaryLayout::new(BACTERIA_LIST.len());
        assert_eq!(layout.count_len, 2 * BACTERIA_LIST.len());
        let identified = layout.field_range(DailyTestingField::IdentifiedInfections);
        let result_ready = layout.field_range(DailyTestingField::ResistanceTestedInfections);
        assert_eq!(identified, 0..BACTERIA_LIST.len());
        assert_eq!(result_ready, BACTERIA_LIST.len()..2 * BACTERIA_LIST.len());
        assert_eq!(
            DailyTestingField::ALL[0],
            DailyTestingField::IdentifiedInfections
        );
        assert_eq!(
            DailyTestingField::ALL[1],
            DailyTestingField::ResistanceTestedInfections
        );
        // Bind the typed layout to the frozen extractor fixture.
        let fixture = std::fs::read_to_string(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/v1_ed0243b4_testing_s26/s26_headers.txt"),
        )
        .expect("frozen S26 headers fixture");
        let headers: Vec<&str> = fixture.lines().collect();
        assert_eq!(headers.len(), 2 * BACTERIA_LIST.len());
        for (index, bacterium) in BACTERIA_LIST.iter().enumerate() {
            assert_eq!(
                headers[index],
                format!("{bacterium}_infected_with_test_identified"),
                "identified header order diverges at {index}"
            );
            assert_eq!(
                headers[BACTERIA_LIST.len() + index],
                format!("{bacterium}_infected_with_test_for_resistance"),
                "result-ready header order diverges at {index}"
            );
        }
    }

    fn publish_single_test_epoch(exchange: &DailySummaryExchange, epoch: u64) {
        let layout = DailySummaryLayout::new(1);
        let mut frame = WorkerDailySummary::new(layout, 1, 1);
        frame.begin_day(true);
        let activity = [0.0];
        exchange.publish(0, epoch, &frame, [&activity; DailyActivityField::COUNT]);
    }

    #[test]
    fn testing_rows_publish_same_day_mutations() {
        // The committed row for an epoch is its begin-of-day freeze:
        // same-day increments/decrements appear only in the next row.
        let layout = DailySummaryLayout::new(2);
        let exchange = DailySummaryExchange::new(
            1, layout, false, true, true, false, false, true, 1, false, false,
        );
        let activity = [1.0f64; 2];
        let mut frame = WorkerDailySummary::new(layout, 2, 0b11);
        // Day 7: the begin-of-day freeze runs before the day's rules, so the
        // same-day increments stay out of row 7.
        exchange.increment_testing_stock(0, DailyTestingField::IdentifiedInfections, 0);
        exchange.increment_testing_stock(0, DailyTestingField::ResistanceTestedInfections, 1);
        frame.begin_day(true);
        exchange.publish(
            0,
            7,
            &frame,
            [
                &activity, &activity, &activity, &activity, &activity, &activity,
            ],
        );
        exchange.reduce(0);
        exchange.commit(7);
        let log = exchange.take_testing_log();
        let row = log.row(0).expect("one committed testing row");
        assert_eq!(row.epoch(), 7);
        assert_eq!(
            row.by_bacteria(DailyTestingField::IdentifiedInfections),
            &[1, 0]
        );
        assert_eq!(
            row.by_bacteria(DailyTestingField::ResistanceTestedInfections),
            &[0, 1]
        );
        // Day 8: the freeze observes yesterday's increments; an additional
        // same-day increment is still excluded from its own row.
        exchange.increment_testing_stock(0, DailyTestingField::IdentifiedInfections, 0);
        let mut frame = WorkerDailySummary::new(layout, 2, 0b11);
        frame.begin_day(true);
        exchange.publish(
            0,
            8,
            &frame,
            [
                &activity, &activity, &activity, &activity, &activity, &activity,
            ],
        );
        exchange.reduce(0);
        exchange.commit(8);
        let log = exchange.take_testing_log();
        let row = log.row(0).expect("one committed testing row");
        assert_eq!(
            row.by_bacteria(DailyTestingField::IdentifiedInfections),
            &[2, 0]
        );
        assert_eq!(
            row.by_bacteria(DailyTestingField::ResistanceTestedInfections),
            &[0, 1]
        );
    }

    #[test]
    fn testing_publish_needs_no_pre_rule_freeze() {
        let layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            1, layout, false, true, true, false, false, true, 1, false, false,
        );
        let activity = [0.0f64; 1];
        let mut frame = WorkerDailySummary::new(layout, 1, 0b1);
        frame.begin_day(true);
        exchange.publish(
            0,
            9,
            &frame,
            [
                &activity, &activity, &activity, &activity, &activity, &activity,
            ],
        );
        exchange.reduce(0);
        exchange.commit(9);
        assert_eq!(exchange.take_testing_log().len(), 1);
    }

    #[test]
    #[should_panic(expected = "duplicate or stale daily publication epoch")]
    fn testing_stale_publication_fails_closed() {
        // A freeze tagged for a different epoch is not a freeze for this
        // one: publication rejects the stale boundary.
        let layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            1, layout, false, true, true, false, false, true, 1, false, false,
        );
        let activity = [0.0f64; 1];
        let mut frame = WorkerDailySummary::new(layout, 1, 0b1);
        frame.begin_day(true);
        exchange.publish(
            0,
            9,
            &frame,
            [
                &activity, &activity, &activity, &activity, &activity, &activity,
            ],
        );
        publish_single_test_epoch(&exchange, 8);
    }

    #[test]
    #[should_panic(expected = "duplicate or stale daily publication epoch")]
    fn testing_duplicate_publication_fails_closed() {
        let layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            1, layout, false, true, true, false, false, true, 1, false, false,
        );
        publish_single_test_epoch(&exchange, 7);
        publish_single_test_epoch(&exchange, 7);
    }

    #[test]
    fn daily_microbiome_events_use_precomputed_treatment_bits() {
        let layout = DailySummaryLayout::new(3);
        let mut frame = WorkerDailySummary::new(layout, 16, 0b011);
        frame.begin_day(true);
        frame.prepare_current_drug_people(&[2]);
        frame.record_microbiome_acquisitions([(1, 0), (2, 1), (2, 2)], 3, [2]);
        frame.record_microbiome_clearance(2, 1);
        frame.record_microbiome_clearance(1, 0);
        frame.record_microbiome_clearance(2, 2);

        assert_eq!(
            frame.counts()[DailyScalar::MicrobiomeAcquisitionEvents as usize],
            3
        );
        let on = layout.bacteria_range(DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug);
        let off = layout.bacteria_range(DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug);
        assert_eq!(&frame.counts()[on], &[0, 1, 0]);
        assert_eq!(&frame.counts()[off], &[1, 0, 0]);
        assert_eq!(
            frame.counts()[DailyScalar::MicrobiomeClearanceEvents as usize],
            3
        );
        let on = layout.bacteria_range(DailyBacteriaCount::MicrobiomeClearancesOnDrug);
        let off = layout.bacteria_range(DailyBacteriaCount::MicrobiomeClearancesOffDrug);
        assert_eq!(&frame.counts()[on], &[0, 1, 0]);
        assert_eq!(&frame.counts()[off], &[1, 0, 0]);

        let mut aggregated = WorkerDailySummary::new(layout, 16, 0b011);
        aggregated.begin_day(true);
        aggregated.prepare_current_drug_people(&[2]);
        aggregated.record_microbiome_acquisition_counts(&[1, 1, 1], &[0, 1, 1]);
        aggregated.record_microbiome_clearance_counts(0, 1, 0);
        aggregated.record_microbiome_clearance_counts(1, 1, 1);
        aggregated.record_microbiome_clearance_counts(2, 1, 1);
        assert_eq!(aggregated.counts(), frame.counts());
    }

    #[test]
    fn long_infection_person_bits_apply_strict_thresholds_and_reset() {
        let layout = DailySummaryLayout::new(3);
        let mut frame = WorkerDailySummary::new(layout, 130, 0b111);
        frame.begin_day(true);
        frame.record_long_infection(0, 10);
        frame.record_long_infection(1, 11);
        frame.record_long_infection(1, 22);
        frame.record_long_infection(64, 21);
        frame.record_long_infection(129, 22);
        frame.finish_long_infection_people();
        assert_eq!(frame.counts()[DailyScalar::Infected10DaysCount as usize], 3);
        assert_eq!(frame.counts()[DailyScalar::Infected21DaysCount as usize], 2);

        frame.begin_day(true);
        frame.finish_long_infection_people();
        assert_eq!(frame.counts()[DailyScalar::Infected10DaysCount as usize], 0);
        assert_eq!(frame.counts()[DailyScalar::Infected21DaysCount as usize], 0);
    }

    #[test]
    fn k3_043_activity_layout_and_exchange_memory_are_exact() {
        let layout = DailyActivitySummaryLayout::new(42);
        assert_eq!(
            layout.field_range(DailyActivityField::AppliedActivity),
            0..42
        );
        assert_eq!(
            layout.field_range(DailyActivityField::MaxPossibleAppliedActivity),
            42..84
        );
        assert_eq!(
            layout.field_range(DailyActivityField::AppliedExposurePotencyRetained),
            84..126
        );
        assert_eq!(
            layout.field_range(DailyActivityField::AppliedExposurePotency),
            126..168
        );
        assert_eq!(
            layout.field_range(DailyActivityField::PotentialActivityExistingDrugs),
            168..210
        );
        assert_eq!(
            layout.field_range(DailyActivityField::MaxPossiblePotentialActivityExistingDrugs),
            210..252
        );
        assert_eq!(layout.value_count, 252);

        let exchange = DailySummaryExchange::new(
            3,
            DailySummaryLayout::new(42),
            true,
            false,
            false,
            false,
            false,
            false,
            62,
            false,
            false,
        );
        assert_eq!(exchange.activity_slot_stride, 256);
        assert_eq!(exchange.slot_activity_values.len(), 3 * 256);
        assert_eq!(exchange.global_activity_values.len(), 252);
    }

    #[test]
    fn syndrome_acquisition_people_use_first_valid_canonical_event() {
        let layout = DailySummaryLayout::new(6);
        let events = [
            (0, 5, 9),
            (3, 1, 6),
            (1, 2, 7),
            (2, 0, 0),
            (0, 1, 0),
            (4, 4, 10),
            (1, 0, 2),
            (2, 1, 11),
            (0, 3, 4),
            (3, 0, 6),
            (4, 4, 10),
        ];
        let build = |ordered: &[(usize, usize, usize)]| {
            let mut frame = WorkerDailySummary::new(layout, 8, 0b11_1111);
            assert_eq!(frame.s82_scratch_resident_bytes(), 0);
            frame.begin_day(true);
            for &(person, bacteria, syndrome) in ordered {
                frame.record_new_infection(person, bacteria, syndrome);
            }
            frame.finish_distinct_people();
            assert!(
                frame.s82_scratch_resident_bytes() >= ordered.len() * std::mem::size_of::<u64>()
            );
            frame
        };
        let forward = build(&events);
        assert_eq!(
            &forward.counts()[layout.syndrome_event_range()],
            &[0, 1, 0, 1, 0, 2, 1, 0, 1, 2]
        );
        let reversed_events = events.into_iter().rev().collect::<Vec<_>>();
        let reversed = build(&reversed_events);
        assert_eq!(
            forward.counts(),
            reversed.counts(),
            "insertion-order invariant"
        );
        let syndrome = layout.syndrome_range(DailySyndromeCount::InfectionAcquisitionPeople);
        assert_eq!(
            &forward.counts()[syndrome],
            &[0, 1, 0, 1, 0, 1, 0, 0, 0, 1],
            "lower invalid events are skipped, all-invalid people emit zero, and each person counts once"
        );
        assert_eq!(
            forward.counts()[DailyScalar::InfectionAcquisitionEvents as usize],
            events.len() as u64,
            "the S82 distinct-person reducer does not change accepted-event incidence"
        );
        assert_eq!(
            forward.counts()[DailyScalar::NewlyInfectedCount as usize],
            5,
            "the all-invalid person remains an accepted newly infected person"
        );
    }

    #[test]
    fn sti_window_reduces_workers_once_without_duplicate_daily_storage() {
        use crate::engine_v3::sti;
        let mut log = DailySummaryLog::new(DailySummaryLayout::new(1));
        let counts = vec![0; log.layout.count_len()];
        let mut worker = sti::Summary::default();
        let mut bone = crate::engine_v3::bone_joint::Summary::default();
        bone.0[0] = 2;
        let mut cd = crate::engine_v3::cdi::Summary::default();
        let mut blood = bloodstream::Summary::default();
        blood.0[1] = 6;
        let mut episodes = pathways::Summary::default();
        episodes.0[0] = 7;
        episodes.1[0] = 3;
        episodes.2[..5].copy_from_slice(&[7, 2, 1, 5, 3]);
        cd.0[1] = 5;
        worker.0[0][0] = 3;
        for day in sti::FIRST..sti::END - 1 {
            log.push(day, &counts);
        }
        log.merge_window(&worker, &bone, &cd, &blood, &episodes);
        assert!(log.sti.is_none());
        assert!(log.bloodstream.is_none());
        assert!(log.pathways.is_none());
        log.push(sti::END - 1, &counts);
        log.merge_window(&worker, &bone, &cd, &blood, &episodes);
        log.merge_window(&worker, &bone, &cd, &blood, &episodes);
        assert!(log.row(0).unwrap().sti.is_none());
        assert!(log.row(0).unwrap().bloodstream.is_none());
        assert!(log.row(0).unwrap().pathways.is_none());
        let totals = log.row(log.len() - 1).unwrap().pathways.unwrap();
        assert_eq!(totals.0[0], 14);
        assert_eq!(totals.1[0], 6);
        assert_eq!(&totals.2[..5], &[14, 4, 2, 10, 6]);
        assert_eq!(
            log.row(log.len() - 1).unwrap().bloodstream.unwrap().0[1],
            12
        );
        assert_eq!(log.row(log.len() - 1).unwrap().cdi.unwrap().0[1], 10);
        assert_eq!(log.row(log.len() - 1).unwrap().bone.unwrap().0[0], 4);
        assert_eq!(log.row(log.len() - 1).unwrap().sti.unwrap().0[0][0], 6);
    }

    fn row_block(next: &mut usize, width: usize) -> std::ops::Range<usize> {
        let start = *next;
        *next += width;
        start..*next
    }

    // Independent row widths for 42 bacteria, ten syndromes and six regions.
    // The six care scalars cover inpatient use, course starts and admissions.
    const SYNDROME_START: usize = (45 + 6) + 21 * 42;
    const DEATH_START: usize = SYNDROME_START + 10;
    const ACQUISITION_START: usize = DEATH_START + 42 * 6 + 6 * 4 + 6 * 4 * 5 + 2 * 10 * 6;

    #[test]
    fn contextual_death_output_layout_and_exchange_memory_are_exact() {
        let layout = DailySummaryLayout::new(42);
        assert_eq!(
            layout.syndrome_range(DailySyndromeCount::InfectionAcquisitionPeople),
            SYNDROME_START..DEATH_START
        );
        let mut next = DEATH_START;
        assert_eq!(layout.contextual_death_start(), DEATH_START);
        assert_eq!(
            layout.bacteria_region_deaths_range(),
            row_block(&mut next, 42 * 6)
        );
        assert_eq!(
            layout.region_cause_deaths_range(),
            row_block(&mut next, 6 * 4)
        );
        assert_eq!(
            layout.region_age_cause_deaths_range(),
            row_block(&mut next, 6 * 4 * 5)
        );
        for cause in [
            DailySyndromeDeathCause::Sepsis,
            DailySyndromeDeathCause::InfectionNonSepsis,
        ] {
            assert_eq!(
                layout.syndrome_region_deaths_range(cause),
                row_block(&mut next, 10 * 6)
            );
        }
        assert_eq!(next, ACQUISITION_START);
        assert_eq!(layout.acquisition_context_start(), next);

        // Include both per-bacterium death counts by acquisition setting.
        let hospital = layout.bacteria_range(DailyBacteriaCount::DeathsHospitalAcquired);
        let community = layout.bacteria_range(DailyBacteriaCount::DeathsCommunityAcquired);
        assert_eq!(hospital.end, community.start);
        let contextual = layout.contextual_death_start()..layout.acquisition_context_start();
        let death_cells = hospital.len() + community.len() + contextual.len();
        assert_eq!(death_cells * std::mem::size_of::<u64>(), 4_800);
        assert!(std::panic::catch_unwind(|| {
            layout.region_cause_death_index(V1_OUTPUT_REGION_COUNT, DailyDeathCause::Background)
        })
        .is_err());
        assert!(std::panic::catch_unwind(|| {
            layout.syndrome_region_death_index(
                DailySyndromeDeathCause::Sepsis,
                V1_OUTPUT_SYNDROME_COUNT + 1,
                0,
            )
        })
        .is_err());
    }

    #[test]
    fn acquisition_context_output_layout_and_memory_are_exact() {
        use DailyAcquisitionBacteriaCount::*;
        let layout = DailySummaryLayout::new(42);
        let mut next = ACQUISITION_START;
        assert_eq!(layout.acquisition_context_start(), ACQUISITION_START);
        assert_eq!(layout.acquisition_scalar_range(), row_block(&mut next, 3));
        for field in [
            PreexistingCarrierEvents,
            PreexistingNonCarrierEvents,
            AnyResistancePreexistingCarrierEvents,
            AnyResistancePreexistingNonCarrierEvents,
            CarrierAtAcquisitionEvents,
            NonCarrierAtAcquisitionEvents,
            Under5Events,
            Over65Events,
            AnyResistanceHospitalEvents,
            AnyResistanceCommunityEvents,
        ] {
            assert_eq!(
                layout.acquisition_bacteria_range(field),
                row_block(&mut next, 42)
            );
        }
        assert_eq!(
            layout.acquisition_home_region_range(),
            row_block(&mut next, 42 * 6)
        );
        assert_eq!(
            layout.acquisition_hospital_region_range(),
            row_block(&mut next, 42 * 6)
        );
        assert_eq!(layout.clinical_episode_range(), row_block(&mut next, 33));
        assert_eq!(layout.trailing_window_range(), row_block(&mut next, 6));
        assert_eq!(layout.case_fatality_range(), row_block(&mut next, 92));
        assert_eq!(layout.external_range(), row_block(&mut next, 50));
        assert_eq!(layout.syndrome_event_range(), row_block(&mut next, 10));
        assert_eq!(layout.count_len(), next);
        assert_eq!(
            (layout.acquisition_hospital_region_range().end - ACQUISITION_START)
                * std::mem::size_of::<u64>(),
            7_416,
            "927 internal u64 cells represent 763 external columns"
        );
        assert_eq!(
            DailyClinicalEpisodeCount::COUNT * std::mem::size_of::<u64>(),
            264,
            "B20-B22 add exactly 33 scalar cells to each semantic row"
        );
        assert_eq!(
            DailyTrailingWindowCount::COUNT * std::mem::size_of::<u64>(),
            48,
            "B19/B24 retain six counts per row"
        );
        assert_eq!(
            std::mem::size_of::<DailyTrailingWindow>(),
            (V1_TRAILING_YEAR_RETAINED_ROWS * DailyTrailingWindowCount::COUNT
                + DailyTrailingWindowCount::COUNT)
                * std::mem::size_of::<u64>()
                + 2 * std::mem::size_of::<usize>(),
            "one fixed runtime-global 365x6 ring, six sums, cursor, and length"
        );
        let people = 3_328usize;
        let person_words = people.div_ceil(u64::BITS as usize);
        let frame = WorkerDailySummary::new(layout, people, u64::MAX >> (64 - 42));
        assert_eq!(
            frame.counts.len(),
            next + 3 * person_words,
            "worker storage includes current-drug and two duration bitsets"
        );
        assert_eq!(frame.s82_scratch_resident_bytes(), 0);
        let exchange = DailySummaryExchange::new(
            3, layout, false, false, false, false, false, false, 62, false, false,
        );
        // Pad worker slots to 64 bytes. The shared row has no padding.
        let stride = next.next_multiple_of(8);
        assert_eq!(exchange.slot_stride, stride);
        assert_eq!(exchange.slot_counts.len(), 3 * stride);
        assert_eq!(exchange.global_counts.len(), next);

        let mut log = DailySummaryLog::new(layout);
        log.push(7, &vec![0; layout.count_len()]);
        let mut patches = vec![
            DailyClinicalEpisodePatch {
                epoch: 7,
                field: DailyClinicalEpisodeCount::DiagnosticEligible,
                reserved: [0; 3],
                count: 2,
            },
            DailyClinicalEpisodePatch {
                epoch: 7,
                field: DailyClinicalEpisodeCount::DiagnosticEligible,
                reserved: [0; 3],
                count: 3,
            },
            DailyClinicalEpisodePatch {
                epoch: 7,
                field: DailyClinicalEpisodeCount::SepsisEffectiveOneDay,
                reserved: [0; 3],
                count: 4,
            },
        ];
        log.apply_clinical_episode_patches(&mut patches);
        assert!(patches.is_empty());
        let row = log.row(0).unwrap();
        assert_eq!(
            row.clinical_episode(DailyClinicalEpisodeCount::DiagnosticEligible),
            5
        );
        assert_eq!(
            row.clinical_episode(DailyClinicalEpisodeCount::SepsisEffectiveOneDay),
            4
        );
    }

    #[test]
    fn acquisition_context_distinct_people_and_event_multiplicity_reset_exactly() {
        let layout = DailySummaryLayout::new(3);
        let mut frame = WorkerDailySummary::new(layout, 4, 0b111);
        let event = |person,
                     bacteria,
                     preexisting_carrier,
                     carrier_at_acquisition,
                     home_region,
                     acquisition_region,
                     age_days,
                     hospital_acquired,
                     has_any_resistance,
                     serious_marker_eligible,
                     has_serious_resistance| DailyAcquisitionEvent {
            person,
            bacteria,
            syndrome: bacteria + 1,
            preexisting_carrier,
            carrier_at_acquisition,
            home_region,
            acquisition_region,
            age_days,
            hospital_acquired,
            has_any_resistance,
            serious_marker_eligible,
            has_serious_resistance,
        };

        frame.begin_day(true);
        frame.record_acquisition_context(event(
            0, 0, true, false, 5, 0, 1_826, false, false, true, false,
        ));
        frame.record_acquisition_context(event(
            0, 1, false, true, 4, 1, 1_825, false, true, false, false,
        ));
        frame.record_acquisition_context(event(
            0, 2, false, false, 3, 2, 23_741, true, true, true, true,
        ));
        frame.record_acquisition_context(event(
            1, 0, false, true, 2, 3, 23_740, true, false, false, false,
        ));
        frame.finish_distinct_people();
        let row = DailySummaryRow {
            sti: None,
            bone: None,
            cdi: None,
            bloodstream: None,
            pathways: None,
            epoch: 7,
            layout,
            counts: frame.counts(),
        };
        assert_eq!(row.scalar(DailyScalar::InfectionAcquisitionEvents), 4);
        assert_eq!(row.scalar(DailyScalar::NewlyInfectedCount), 2);
        assert_eq!(row.infection_acquisition_people_with_any_r_count(), 1);
        assert_eq!(row.infection_acquisition_people_with_serious_r_count(), 1);
        assert_eq!(
            row.infection_acquisition_people_serious_r_marker_eligible_count(),
            1
        );
        assert_eq!(
            row.infection_acquisition_events_in_preexisting_carriers_by_bacteria(),
            &[1, 0, 0]
        );
        assert_eq!(
            row.infection_acquisition_events_in_preexisting_non_carriers_by_bacteria(),
            &[1, 1, 1]
        );
        assert_eq!(
            row.infection_acquisition_events_with_any_r_in_preexisting_non_carriers_by_bacteria(),
            &[0, 1, 1]
        );
        assert_eq!(
            row.infection_acquisition_events_carrier_at_acquisition_by_bacteria(),
            &[1, 1, 0]
        );
        assert_eq!(
            row.infection_acquisition_events_non_carrier_at_acquisition_by_bacteria(),
            &[1, 0, 1]
        );
        assert_eq!(
            row.infection_acquisition_events_under_5_by_bacteria(),
            &[0, 1, 0]
        );
        assert_eq!(
            row.infection_acquisition_events_over_65_by_bacteria(),
            &[0, 0, 1]
        );
        assert_eq!(
            row.infection_acquisition_events_with_any_r_hospital_by_bacteria(),
            &[0, 0, 1]
        );
        assert_eq!(
            row.infection_acquisition_events_with_any_r_community_by_bacteria(),
            &[0, 1, 0]
        );
        let home = row.infection_acquisition_events_by_bacteria_home_region();
        assert_eq!(home.iter().sum::<u64>(), 4);
        assert_eq!(home[5], 1);
        assert_eq!(home[2], 1);
        assert_eq!(home[V1_OUTPUT_REGION_COUNT + 4], 1);
        assert_eq!(home[2 * V1_OUTPUT_REGION_COUNT + 3], 1);
        let hospital = row.hospital_acquisition_events_by_bacteria_region();
        assert_eq!(hospital.iter().sum::<u64>(), 2);
        assert_eq!(hospital[3], 1);
        assert_eq!(hospital[2 * V1_OUTPUT_REGION_COUNT + 2], 1);

        frame.begin_day(true);
        frame.record_acquisition_context(event(
            0, 1, false, false, 0, 0, 1_826, false, false, false, false,
        ));
        frame.finish_distinct_people();
        let next = DailySummaryRow {
            sti: None,
            bone: None,
            cdi: None,
            bloodstream: None,
            pathways: None,
            epoch: 8,
            layout,
            counts: frame.counts(),
        };
        assert_eq!(next.scalar(DailyScalar::InfectionAcquisitionEvents), 1);
        assert_eq!(next.scalar(DailyScalar::NewlyInfectedCount), 1);
        assert_eq!(next.infection_acquisition_people_with_any_r_count(), 0);
        assert_eq!(next.infection_acquisition_people_with_serious_r_count(), 0);
        assert_eq!(
            next.infection_acquisition_people_serious_r_marker_eligible_count(),
            0
        );
        assert_eq!(
            next.infection_acquisition_events_in_preexisting_non_carriers_by_bacteria()
                .iter()
                .sum::<u64>(),
            1,
            "per-event vectors reset and retain the next epoch's multiplicity"
        );
    }

    #[test]
    fn acquisition_context_outputs_preserve_the_disabled_collection_fast_path() {
        let layout = DailySummaryLayout::new(2);
        let mut frame = WorkerDailySummary::new(layout, 2, 0b11);
        let before = frame.counts.clone();
        frame.begin_day(false);
        frame.record_acquisition_context(DailyAcquisitionEvent {
            person: 0,
            bacteria: 1,
            syndrome: 4,
            preexisting_carrier: true,
            carrier_at_acquisition: false,
            home_region: 5,
            acquisition_region: 3,
            age_days: 1_825,
            hospital_acquired: true,
            has_any_resistance: true,
            serious_marker_eligible: true,
            has_serious_resistance: true,
        });
        assert_eq!(frame.counts, before);
        assert!(frame.newly_infected_people.is_empty());
        assert!(frame.accepted_infection_acquisitions.is_empty());
        assert_eq!(frame.s82_scratch_resident_bytes(), 0);
    }

    #[test]
    fn current_state_exchange_freeze_publish_commit() {
        // With two workers, three bacteria and four drugs, the 67 base cells
        // plus 24 regional-drug, 30 regional-age and six regional-hospital cells
        // give 127 semantic cells.
        let layout = DailySummaryLayout::new(3);
        let current_state_layout = DailyCurrentStateSummaryLayout::new(3, 4);
        assert_eq!(current_state_layout.count_len(), 127);
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::OnDrugByDrug),
            0..4
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::InfectedOnDrugByPair),
            4..16
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::InfectedOnAnyDrugByBacteria),
            16..19
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::InfectedAndOnDrugPeople),
            19..20
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::ExposedInfectionDays),
            20..23
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::EffectiveExposedInfectionDays),
            23..26
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::WithResistancePeople),
            26..27
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::InfectedPeopleBySyndrome),
            27..37
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::InfectionsByBacteriaSyndrome),
            37..67
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::OnDrugByRegionDrug),
            67..91
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::LivingByRegionAge),
            91..121
        );
        assert_eq!(
            current_state_layout.field_range(DailyCurrentStateField::HospitalizedByRegion),
            121..127
        );
        let exchange = DailySummaryExchange::new(
            2, layout, false, false, false, false, false, true, 4, true, true,
        );
        // Pre-rule (begin-of-day) stock state for both owner workers.
        for drug in 0..4 {
            for _ in 0..drug + 1 {
                exchange.increment_current_state_stock(
                    0,
                    DailyCurrentStateField::OnDrugByDrug,
                    drug,
                );
            }
            for _ in 0..drug + 3 {
                exchange.increment_current_state_stock(
                    1,
                    DailyCurrentStateField::OnDrugByDrug,
                    drug,
                );
            }
        }
        // A matched increment/decrement pair leaves the stock unchanged.
        exchange.increment_current_state_stock(0, DailyCurrentStateField::OnDrugByDrug, 0);
        exchange.decrement_current_state_stock(0, DailyCurrentStateField::OnDrugByDrug, 0);
        for pair in 0..12 {
            for _ in 0..pair % 4 + 1 {
                exchange.increment_current_state_stock(
                    0,
                    DailyCurrentStateField::InfectedOnDrugByPair,
                    pair,
                );
            }
            exchange.increment_current_state_stock(
                1,
                DailyCurrentStateField::InfectedOnDrugByPair,
                pair,
            );
        }
        for _ in 0..2 {
            exchange.increment_current_state_stock(
                0,
                DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
                0,
            );
        }
        exchange.increment_current_state_stock(
            0,
            DailyCurrentStateField::InfectedPeopleBySyndrome,
            2,
        );
        exchange.increment_current_state_stock(
            1,
            DailyCurrentStateField::InfectedPeopleBySyndrome,
            9,
        );
        for _ in 0..2 {
            exchange.increment_current_state_stock(
                0,
                DailyCurrentStateField::InfectionsByBacteriaSyndrome,
                2,
            );
        }
        exchange.increment_current_state_stock(
            1,
            DailyCurrentStateField::InfectionsByBacteriaSyndrome,
            2 * V1_OUTPUT_SYNDROME_COUNT + 9,
        );
        exchange.increment_current_state_stock(
            0,
            DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
            2,
        );
        exchange.increment_current_state_stock(
            1,
            DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
            0,
        );
        exchange.increment_current_state_stock(
            1,
            DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
            1,
        );
        for _ in 0..5 {
            exchange.increment_current_state_stock(
                0,
                DailyCurrentStateField::InfectedAndOnDrugPeople,
                0,
            );
        }
        for _ in 0..7 {
            exchange.increment_current_state_stock(
                1,
                DailyCurrentStateField::InfectedAndOnDrugPeople,
                0,
            );
        }
        // Post-freeze (post-rule) mutations: the S58/B13 planes publish the
        // live values while the S69 plane stays pinned to the freeze.
        for _ in 0..10 {
            exchange.increment_current_state_stock(1, DailyCurrentStateField::OnDrugByDrug, 0);
        }
        for _ in 0..5 {
            exchange.increment_current_state_stock(
                0,
                DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
                0,
            );
        }
        for _ in 0..2 {
            exchange.increment_current_state_stock(
                0,
                DailyCurrentStateField::InfectedAndOnDrugPeople,
                0,
            );
        }
        // Applied-exposure counters publish from the live row alongside post-rule
        // stocks. Stage start clears only the two counters.
        for _ in 0..4 {
            exchange.increment_current_state_stock(
                0,
                DailyCurrentStateField::ExposedInfectionDays,
                1,
            );
        }
        exchange.increment_current_state_stock(1, DailyCurrentStateField::ExposedInfectionDays, 2);
        exchange.increment_current_state_stock(
            0,
            DailyCurrentStateField::EffectiveExposedInfectionDays,
            1,
        );
        exchange.increment_current_state_stock(0, DailyCurrentStateField::WithResistancePeople, 0);
        for _ in 0..2 {
            exchange.increment_current_state_stock(
                1,
                DailyCurrentStateField::WithResistancePeople,
                0,
            );
        }
        let activity = [0.0f64; 3];
        for worker in 0..2 {
            let mut frame = WorkerDailySummary::new(layout, 4, 0b111);
            frame.begin_day(true);
            exchange.publish(
                worker,
                7,
                &frame,
                [
                    &activity, &activity, &activity, &activity, &activity, &activity,
                ],
            );
        }
        exchange.reduce(0);
        exchange.reduce(1);
        exchange.commit(7);

        let log = exchange.take_current_state_log();
        assert_eq!(log.len(), 1);
        assert!(!log.is_empty());
        assert!(log.resident_bytes() >= std::mem::size_of::<u64>());
        assert_ne!(log.fingerprint(), 0);
        let row = log.row(0).unwrap();
        assert_eq!(row.epoch(), 7);
        // Post-rule planes carry the live-at-publish values.
        assert_eq!(row.on_drug_by_drug(), &[14, 6, 8, 10]);
        assert_eq!(
            row.infected_on_drug_by_pair(),
            &[2, 3, 4, 5, 2, 3, 4, 5, 2, 3, 4, 5]
        );
        assert_eq!(row.infected_and_on_drug_people(), 14);
        assert_eq!(row.exposed_infection_days(), &[0, 4, 1]);
        assert_eq!(row.effective_exposed_infection_days(), &[0, 1, 0]);
        assert_eq!(row.with_resistance_people(), 3);
        assert_eq!(
            row.infected_people_by_syndrome(),
            &[0, 0, 1, 0, 0, 0, 0, 0, 0, 1]
        );
        let mut expected_bacteria_syndrome = vec![0u64; 3 * V1_OUTPUT_SYNDROME_COUNT];
        expected_bacteria_syndrome[2] = 2;
        expected_bacteria_syndrome[2 * V1_OUTPUT_SYNDROME_COUNT + 9] = 1;
        assert_eq!(
            row.infections_by_bacteria_syndrome(),
            expected_bacteria_syndrome
        );
        // The S69 plane carries the begin-of-day freeze: worker 0's five
        // post-freeze increments are excluded.
        assert_eq!(row.infected_on_any_drug_by_bacteria(), &[8, 1, 1]);
        assert_eq!(
            row.counts(DailyCurrentStateField::OnDrugByDrug),
            row.on_drug_by_drug()
        );
        assert_eq!(
            row.counts(DailyCurrentStateField::InfectedAndOnDrugPeople),
            &[14]
        );
        assert!(log.row(1).is_none());
        assert!(exchange.take_current_state_log().is_empty());
    }

    #[test]
    fn regional_demography_layout_memory_accounting_matches_the_full_shape() {
        let semantic = DailyCurrentStateSummaryLayout::new(42, 62);
        assert_eq!(semantic.count_len(), 3_632);
        assert_eq!(
            semantic.field_range(DailyCurrentStateField::WithResistancePeople),
            2_793..2_794
        );
        assert_eq!(
            semantic.field_range(DailyCurrentStateField::InfectedPeopleBySyndrome),
            2_794..2_804
        );
        assert_eq!(
            semantic.field_range(DailyCurrentStateField::InfectionsByBacteriaSyndrome),
            2_804..3_224
        );
        assert_eq!(
            semantic.field_range(DailyCurrentStateField::OnDrugByRegionDrug),
            3_224..3_596
        );
        assert_eq!(
            semantic.field_range(DailyCurrentStateField::LivingByRegionAge),
            3_596..3_626
        );
        assert_eq!(
            semantic.field_range(DailyCurrentStateField::HospitalizedByRegion),
            3_626..3_632
        );
        assert_eq!(3_224usize.next_multiple_of(CACHE_LINE_WORDS), 3_224);
        assert_eq!(
            semantic.count_len().next_multiple_of(CACHE_LINE_WORDS),
            3_632
        );
        assert_eq!((3_632 - 3_224) * std::mem::size_of::<u64>(), 3_264);

        let mut exchange = DailySummaryExchange::new(
            3,
            DailySummaryLayout::new(42),
            false,
            false,
            false,
            false,
            false,
            false,
            62,
            true,
            true,
        );
        assert_eq!(exchange.current_state_slot_stride, 3_632);
        assert_eq!(exchange.current_state_live.len(), 3 * 3_632);
        assert_eq!(exchange.current_state_slots.len(), 3 * 3_632);
        assert_eq!(exchange.current_state_global.get_mut().len(), 3_632);
        assert_eq!(
            2 * (exchange.current_state_slot_stride - 3_224) * std::mem::size_of::<u64>(),
            6_528,
            "combined live+slot fixed delta per worker"
        );
        assert_eq!((3_632 - 3_224) * std::mem::size_of::<u64>(), 3_264);
    }

    #[test]
    fn regional_demography_typed_drain_derives_b25_s84_and_s89_without_heap_rows() {
        let summary_layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            1,
            summary_layout,
            false,
            false,
            false,
            false,
            false,
            false,
            2,
            true,
            true,
        );
        let regional_drugs = [1u64, 0, 0, 2, 3, 1, 0, 0, 2, 2, 0, 4];
        for (cell, &count) in regional_drugs.iter().enumerate() {
            for _ in 0..count {
                exchange.increment_current_state_stock(
                    0,
                    DailyCurrentStateField::OnDrugByRegionDrug,
                    cell,
                );
            }
        }
        let regional_ages = [
            1u64, 2, 3, 4, 0, // North America: 10
            0, 0, 5, 0, 0, // South America: 5
            2, 2, 2, 2, 2, // Africa: 10
            9, 0, 0, 0, 1, // Asia: 10
            0, 7, 0, 3, 0, // Europe: 10
            0, 0, 0, 0, 0, // Oceania: empty
        ];
        for (cell, &count) in regional_ages.iter().enumerate() {
            for _ in 0..count {
                exchange.increment_current_state_stock(
                    0,
                    DailyCurrentStateField::LivingByRegionAge,
                    cell,
                );
            }
        }
        let hospitalized = [1u64, 0, 2, 3, 0, 0];
        for (region, &count) in hospitalized.iter().enumerate() {
            for _ in 0..count {
                exchange.increment_current_state_stock(
                    0,
                    DailyCurrentStateField::HospitalizedByRegion,
                    region,
                );
            }
        }

        exchange.prepare_log(1);
        let mut frame = WorkerDailySummary::new(summary_layout, 2, 0b1);
        frame.begin_day(true);
        let activity = [0.0f64; 1];
        exchange.publish(
            0,
            17,
            &frame,
            [
                &activity, &activity, &activity, &activity, &activity, &activity,
            ],
        );
        exchange.reduce(0);
        exchange.commit(17);
        let log = exchange.take_current_state_log();
        let row = log.row(0).expect("regional typed row");
        assert_eq!(row.on_drug_by_region_drug(), regional_drugs);
        assert_eq!(row.living_by_region_age(), regional_ages);
        assert_eq!(row.hospitalized_by_region(), hospitalized);
        assert_eq!(row.living_by_age(), [12, 11, 10, 9, 3]);
        assert_eq!(row.living_by_region(), [10, 5, 10, 10, 10, 0]);

        for region in 0..V1_OUTPUT_REGION_COUNT {
            let population = row.living_by_region()[region];
            for age_group in 0..V1_OUTPUT_AGE_GROUP_COUNT {
                let count = regional_ages[region * V1_OUTPUT_AGE_GROUP_COUNT + age_group];
                let expected = if population == 0 {
                    0.0
                } else {
                    count as f64 / population as f64
                };
                let actual = row.regional_age_proportion(region, age_group);
                assert_eq!(actual.to_bits(), expected.to_bits());
                assert_eq!(format!("{actual:.6}"), format!("{expected:.6}"));
            }
        }
        assert_eq!(
            row.regional_age_proportion(5, 4).to_bits(),
            0.0f64.to_bits()
        );
        assert_eq!(
            format!("{:.6}", row.regional_age_proportion(5, 4)),
            "0.000000"
        );
    }

    #[test]
    fn current_state_applied_exposure_counters_reset_only_their_fields() {
        // Stage start must clear only the calling owner's two applied-exposure
        // counters. Running stocks and other owners' cells must be unchanged.
        let layout = DailySummaryLayout::new(2);
        let exchange = DailySummaryExchange::new(
            2, layout, false, false, false, false, false, true, 2, true, true,
        );
        exchange.increment_current_state_stock(0, DailyCurrentStateField::OnDrugByDrug, 0);
        exchange.increment_current_state_stock(0, DailyCurrentStateField::ExposedInfectionDays, 0);
        exchange.increment_current_state_stock(0, DailyCurrentStateField::ExposedInfectionDays, 0);
        exchange.increment_current_state_stock(
            0,
            DailyCurrentStateField::EffectiveExposedInfectionDays,
            1,
        );
        exchange.increment_current_state_stock(1, DailyCurrentStateField::ExposedInfectionDays, 1);
        // A running S69 stock cell proves the reset's selectivity.
        exchange.increment_current_state_stock(
            0,
            DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
            1,
        );
        exchange.reset_applied_exposure_counters(0);
        let row0 = exchange.current_state_live_row(0);
        let row1 = exchange.current_state_live_row(1);
        assert_eq!(row0[0], 1, "the S58 stock is untouched");
        assert_eq!(&row0[6..8], &[0, 1], "S69 cells keep their stock values");
        assert_eq!(&row0[9..11], &[0, 0], "S19 cells reset for worker 0");
        assert_eq!(&row1[9..11], &[0, 1], "worker 1 is not reset");
        // After the reset the counters accumulate again from zero and publish.
        exchange.increment_current_state_stock(0, DailyCurrentStateField::ExposedInfectionDays, 1);
        let activity = [0.0f64; 2];
        for worker in 0..2 {
            let mut frame = WorkerDailySummary::new(layout, 2, 0b11);
            frame.begin_day(true);
            exchange.publish(
                worker,
                3,
                &frame,
                [
                    &activity, &activity, &activity, &activity, &activity, &activity,
                ],
            );
        }
        exchange.reduce(0);
        exchange.reduce(1);
        exchange.commit(3);
        let log = exchange.take_current_state_log();
        let row = log.row(0).unwrap();
        assert_eq!(row.exposed_infection_days(), &[0, 2]);
        assert_eq!(row.effective_exposed_infection_days(), &[0, 0]);
    }

    #[test]
    #[should_panic(expected = "current-state stock underflow")]
    fn current_state_stock_underflow_fails_closed() {
        let layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            1, layout, false, false, false, false, false, true, 2, true, true,
        );
        exchange.decrement_current_state_stock(0, DailyCurrentStateField::OnDrugByDrug, 0);
    }

    #[test]
    #[should_panic(expected = "duplicate or stale daily publication epoch")]
    fn current_state_duplicate_publication_fails_closed() {
        let layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            1, layout, false, false, false, false, false, true, 2, true, true,
        );
        publish_single_test_epoch(&exchange, 7);
        publish_single_test_epoch(&exchange, 7);
    }

    #[test]
    fn current_state_publish_needs_no_pre_rule_freeze() {
        let layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            1, layout, false, false, false, false, false, true, 2, true, true,
        );
        let activity = [0.0f64; 1];
        let mut frame = WorkerDailySummary::new(layout, 1, 0b1);
        frame.begin_day(true);
        exchange.publish(
            0,
            9,
            &frame,
            [
                &activity, &activity, &activity, &activity, &activity, &activity,
            ],
        );
        exchange.reduce(0);
        exchange.commit(9);
        assert_eq!(exchange.take_current_state_log().len(), 1);
    }

    #[test]
    fn current_state_prepare_log_resets_freeze_stamps_for_epoch_reuse() {
        // A later run may reuse epochs: prepare_log resets the per-worker
        // freeze stamps, so re-freezing a previously committed epoch must not
        // trip the duplicate-freeze guard. The live stock rows deliberately
        // persist across runs, so the second run's
        // row carries the same stock without new increments.
        let layout = DailySummaryLayout::new(1);
        let exchange = DailySummaryExchange::new(
            1, layout, false, false, false, false, false, true, 2, true, true,
        );
        let activity = [0.0f64; 1];
        let run_day = |exchange: &DailySummaryExchange, increment: bool| {
            if increment {
                exchange.increment_current_state_stock(0, DailyCurrentStateField::OnDrugByDrug, 1);
            }
            let mut frame = WorkerDailySummary::new(layout, 2, 0b1);
            frame.begin_day(true);
            exchange.publish(
                0,
                7,
                &frame,
                [
                    &activity, &activity, &activity, &activity, &activity, &activity,
                ],
            );
            exchange.reduce(0);
            exchange.commit(7);
            // Drain the main counts log too: prepare_log asserts every log is
            // empty before reserving the next run.
            let _ = exchange.take_log();
            exchange.take_current_state_log()
        };
        exchange.prepare_log(1);
        let first = run_day(&exchange, true);
        exchange.prepare_log(1);
        let second = run_day(&exchange, false);
        assert_eq!(first.len(), 1);
        assert_eq!(second.len(), 1);
        assert_eq!(
            first.row(0).unwrap().on_drug_by_drug(),
            second.row(0).unwrap().on_drug_by_drug(),
            "the live stock persists across the prepare_log reset"
        );
        assert!(exchange.take_current_state_log().is_empty());
    }
}
