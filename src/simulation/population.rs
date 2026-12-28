//! Shared catalogue for V3 inputs, output columns and analysis.
//!
//! Array order defines the indices used by the engine. The standalone
//! activity reader also extracts the drug and bacterium names from here.

use serde::{Deserialize, Serialize};
use std::fmt;

/// Shared threshold for active levels. A stored positive level can fall below it.
pub const INFECTION_EPS: f64 = 0.001;

/// The order in `ResistanceMechanism::all` determines the bits in each profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ResistanceMechanism {
    EnzymeEsblCtxM,
    EnzymeEsblTem,
    EnzymeEsblShv,
    EnzymeKpc,
    EnzymeNdmVim,
    EnzymeOxa48,
    EnzymeAmpcCmy,
    EnzymeAmpcDha,
    MutationAmpCDerepression,
    TargetSitePbp2aMecA,
    TargetSiteVanA,
    TargetSiteVanB,
    MutationGyrAPrimary,
    MutationGyrAParCSecondary,
    ProtectionQnr,
    Enzyme16sRrmt,
    TargetSiteErmB,
    TargetSiteCfr,
    EnzymeCat,
    EffluxAcrabTolc,
    EffluxMexxyOprm,
    PorinLossOmpk35_36,
    PorinLossOprd,
    ModificationMcr1,
    MutationPolymyxinRegulatory,
    GlobalEffluxPump,
    MutationFolatePathway,  // sul1/2/3 + dfrA: sulfanilamide, trim_sulf
    MutationNitroreductase, // nim genes, nfsA/B loss: metronidazole, nitrofurantoin, furazolidone
    EnzymeFos,              // fosA/B/C metalloenzymes: fosfomycin
    MutationMprF,           // mprF/liaFSR membrane modification: daptomycin
    MutationLiafsrCls,      // Enterococcal cell-envelope remodeling: daptomycin
    MutationRpoB, // RNA polymerase β-subunit mutation: fidaxomicin (rifampicin resistance modeled via MDR TB bacteria parameters)
    ProtectionFusB, // fusB/fusC protection proteins: fusidic_a
    ProtectionTetM, // tet(M)/tet(O) ribosomal protection: tetracycline, doxycycline, minocycline (NOT tigecycline)
    // --- Additional mechanisms for improved coverage ---
    EnzymeAacAph, // AAC/APH/ANT family aminoglycoside-modifying enzymes (integrons/plasmids)
    EnzymeBlaZ,   // blaZ staphylococcal penicillinase (plasmid-borne)
    EnzymeNarrowSpectrumGramNegativePenicillinase, // TEM-1/ROB-1/BRO narrow-spectrum penicillinase proxy
    EnzymeMphA, // mphA macrolide phosphotransferase (Enterobacterales/EntericPathogen, plasmid-borne; azithromycin/macrolide resistance)
    EnzymeOxaAcinetobacter, // OXA-23/40/58 carbapenemases (A. baumannii, plasmid/Tn2006)
    Mutation23sRrna, // 23S rRNA point mutation: clarithromycin/macrolide resistance (chromosomal)
    Mutation23sRrnaOxazolidinone, // 23S rRNA domain V mutation: linezolid/tedizolid resistance
    EffluxTetAbc, // TetA/B/C efflux pumps: Gram-negative tetracycline efflux (Tn10 / plasmids)
    MutationPbpMosaic, // PBP mosaic mutations: reduced β-lactam affinity (penicillins, cephalosporins, aztreonam)
    EffluxMtrCde, // mtrCDE-type broad efflux: macrolides, penicillins, tetracyclines, chloramphenicol
    Mutation16sRrnaTetracycline, // H. pylori 16S rRNA target mutation
    MutationSiderophoreUptake, // Chromosomal loss or alteration of ferric-siderophore uptake used by cefiderocol
}

impl ResistanceMechanism {
    /// Returns all resistance mechanisms as a slice
    pub fn all() -> &'static [ResistanceMechanism] {
        &[
            ResistanceMechanism::EnzymeEsblCtxM,
            ResistanceMechanism::EnzymeEsblTem,
            ResistanceMechanism::EnzymeEsblShv,
            ResistanceMechanism::EnzymeKpc,
            ResistanceMechanism::EnzymeNdmVim,
            ResistanceMechanism::EnzymeOxa48,
            ResistanceMechanism::EnzymeAmpcCmy,
            ResistanceMechanism::EnzymeAmpcDha,
            ResistanceMechanism::MutationAmpCDerepression,
            ResistanceMechanism::TargetSitePbp2aMecA,
            ResistanceMechanism::TargetSiteVanA,
            ResistanceMechanism::TargetSiteVanB,
            ResistanceMechanism::MutationGyrAPrimary,
            ResistanceMechanism::MutationGyrAParCSecondary,
            ResistanceMechanism::ProtectionQnr,
            ResistanceMechanism::Enzyme16sRrmt,
            ResistanceMechanism::TargetSiteErmB,
            ResistanceMechanism::TargetSiteCfr,
            ResistanceMechanism::EnzymeCat,
            ResistanceMechanism::EffluxAcrabTolc,
            ResistanceMechanism::EffluxMexxyOprm,
            ResistanceMechanism::PorinLossOmpk35_36,
            ResistanceMechanism::PorinLossOprd,
            ResistanceMechanism::ModificationMcr1,
            ResistanceMechanism::MutationPolymyxinRegulatory,
            ResistanceMechanism::GlobalEffluxPump,
            ResistanceMechanism::MutationFolatePathway,
            ResistanceMechanism::MutationNitroreductase,
            ResistanceMechanism::EnzymeFos,
            ResistanceMechanism::MutationMprF,
            ResistanceMechanism::MutationLiafsrCls,
            ResistanceMechanism::MutationRpoB,
            ResistanceMechanism::ProtectionFusB,
            ResistanceMechanism::ProtectionTetM,
            ResistanceMechanism::EnzymeAacAph,
            ResistanceMechanism::EnzymeBlaZ,
            ResistanceMechanism::EnzymeNarrowSpectrumGramNegativePenicillinase,
            ResistanceMechanism::EnzymeMphA,
            ResistanceMechanism::EnzymeOxaAcinetobacter,
            ResistanceMechanism::Mutation23sRrna,
            ResistanceMechanism::Mutation23sRrnaOxazolidinone,
            ResistanceMechanism::EffluxTetAbc,
            ResistanceMechanism::MutationPbpMosaic,
            ResistanceMechanism::EffluxMtrCde,
            ResistanceMechanism::Mutation16sRrnaTetracycline,
            ResistanceMechanism::MutationSiderophoreUptake,
        ]
    }

    /// Returns the mechanism name as a string for configuration lookups
    pub fn as_str(&self) -> &'static str {
        match self {
            ResistanceMechanism::EnzymeEsblCtxM => "enzyme_esbl_ctx_m",
            ResistanceMechanism::EnzymeEsblTem => "enzyme_esbl_tem",
            ResistanceMechanism::EnzymeEsblShv => "enzyme_esbl_shv",
            ResistanceMechanism::EnzymeKpc => "enzyme_kpc",
            ResistanceMechanism::EnzymeNdmVim => "enzyme_ndm_vim",
            ResistanceMechanism::EnzymeOxa48 => "enzyme_oxa_48",
            ResistanceMechanism::EnzymeAmpcCmy => "enzyme_ampc_cmy",
            ResistanceMechanism::EnzymeAmpcDha => "enzyme_ampc_dha",
            ResistanceMechanism::MutationAmpCDerepression => "mutation_ampc_derepression",
            ResistanceMechanism::TargetSitePbp2aMecA => "target_site_pbp2a_meca",
            ResistanceMechanism::TargetSiteVanA => "target_site_van_a",
            ResistanceMechanism::TargetSiteVanB => "target_site_van_b",
            ResistanceMechanism::MutationGyrAPrimary => "mutation_gyra_primary",
            ResistanceMechanism::MutationGyrAParCSecondary => "mutation_gyra_parc_secondary",
            ResistanceMechanism::ProtectionQnr => "protection_qnr",
            ResistanceMechanism::Enzyme16sRrmt => "enzyme_16s_rrmt",
            ResistanceMechanism::TargetSiteErmB => "target_site_erm_b",
            ResistanceMechanism::TargetSiteCfr => "target_site_cfr",
            ResistanceMechanism::EnzymeCat => "enzyme_cat",
            ResistanceMechanism::EffluxAcrabTolc => "efflux_acrab_tolc",
            ResistanceMechanism::EffluxMexxyOprm => "efflux_mexxy_oprm",
            ResistanceMechanism::PorinLossOmpk35_36 => "porin_loss_ompk35_36",
            ResistanceMechanism::PorinLossOprd => "porin_loss_oprd",
            ResistanceMechanism::ModificationMcr1 => "modification_mcr_1",
            ResistanceMechanism::MutationPolymyxinRegulatory => "mutation_polymyxin_regulatory",
            ResistanceMechanism::GlobalEffluxPump => "global_efflux_pump",
            ResistanceMechanism::MutationFolatePathway => "mutation_folate_pathway",
            ResistanceMechanism::MutationNitroreductase => "mutation_nitroreductase",
            ResistanceMechanism::EnzymeFos => "enzyme_fos",
            ResistanceMechanism::MutationMprF => "mutation_mpr_f",
            ResistanceMechanism::MutationLiafsrCls => "mutation_liafsr_cls",
            ResistanceMechanism::MutationRpoB => "mutation_rpo_b",
            ResistanceMechanism::ProtectionFusB => "protection_fus_b",
            ResistanceMechanism::ProtectionTetM => "protection_tet_m",
            ResistanceMechanism::EnzymeAacAph => "enzyme_aac_aph",
            ResistanceMechanism::EnzymeBlaZ => "enzyme_bla_z",
            ResistanceMechanism::EnzymeNarrowSpectrumGramNegativePenicillinase => {
                "enzyme_narrow_spectrum_gram_negative_penicillinase"
            }
            ResistanceMechanism::EnzymeMphA => "enzyme_mph_a",
            ResistanceMechanism::EnzymeOxaAcinetobacter => "enzyme_oxa_acinetobacter",
            ResistanceMechanism::Mutation23sRrna => "mutation_23s_rrna",
            ResistanceMechanism::Mutation23sRrnaOxazolidinone => "mutation_23s_rrna_oxazolidinone",
            ResistanceMechanism::EffluxTetAbc => "efflux_tet_abc",
            ResistanceMechanism::MutationPbpMosaic => "mutation_pbp_mosaic",
            ResistanceMechanism::EffluxMtrCde => "efflux_mtr_cde",
            ResistanceMechanism::Mutation16sRrnaTetracycline => "mutation_16s_rrna_tetracycline",
            ResistanceMechanism::MutationSiderophoreUptake => "mutation_siderophore_uptake",
        }
    }
}

#[inline]
pub const fn mechanism_bit(mechanism_idx: usize) -> u64 {
    1u64 << mechanism_idx
}

#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BacteriaGroup {
    Staphylococci, // bit 0 — S. aureus, S. epidermidis (mecA/blaZ capable)
    Enterobacterales,
    NonFermenter,
    EntericPathogen,
    Fastidious,
    Anaerobe,
    Spirochete,
    Helicobacter,
    Mycobacteria,
    Streptococci, // bit 9 — Streptococcus spp., Enterococcus spp., Listeria
}

const ALL_BACTERIA_GROUPS: [BacteriaGroup; 10] = [
    BacteriaGroup::Staphylococci,
    BacteriaGroup::Enterobacterales,
    BacteriaGroup::NonFermenter,
    BacteriaGroup::EntericPathogen,
    BacteriaGroup::Fastidious,
    BacteriaGroup::Anaerobe,
    BacteriaGroup::Spirochete,
    BacteriaGroup::Helicobacter,
    BacteriaGroup::Mycobacteria,
    BacteriaGroup::Streptococci,
];

impl BacteriaGroup {
    pub const fn all() -> &'static [BacteriaGroup] {
        &ALL_BACTERIA_GROUPS
    }

    #[inline]
    pub const fn bit(self) -> u32 {
        1u32 << (self as u8)
    }
}

#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CarriageCompartment {
    Gut,
    Respiratory,
    SkinSoftTissue,
    Genitourinary,
    Systemic,
}

impl CarriageCompartment {
    #[inline]
    pub const fn bit(self) -> u32 {
        1u32 << (self as u8)
    }
}

/// Canonical age cohorts used for reporting and parameter lookups.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AgeCategory {
    Prenatal,
    Age0To1,
    Age1To5,
    Age5To18,
    Age18To50,
    Age50To70,
    Age70Plus,
}

impl AgeCategory {
    const DAYS_PER_YEAR: i32 = 365;

    pub const fn from_age_days(age_days: i32) -> Self {
        if age_days < 0 {
            AgeCategory::Prenatal
        } else if age_days < Self::DAYS_PER_YEAR {
            AgeCategory::Age0To1
        } else if age_days < 5 * Self::DAYS_PER_YEAR {
            AgeCategory::Age1To5
        } else if age_days < 18 * Self::DAYS_PER_YEAR {
            AgeCategory::Age5To18
        } else if age_days < 50 * Self::DAYS_PER_YEAR {
            AgeCategory::Age18To50
        } else if age_days < 70 * Self::DAYS_PER_YEAR {
            AgeCategory::Age50To70
        } else {
            AgeCategory::Age70Plus
        }
    }

    pub const fn order(self) -> usize {
        match self {
            AgeCategory::Prenatal => 0,
            AgeCategory::Age0To1 => 0,
            AgeCategory::Age1To5 => 1,
            AgeCategory::Age5To18 => 2,
            AgeCategory::Age18To50 => 3,
            AgeCategory::Age50To70 => 4,
            AgeCategory::Age70Plus => 5,
        }
    }

    pub const fn label(self) -> &'static str {
        match self {
            AgeCategory::Prenatal => "not_yet_born",
            AgeCategory::Age0To1 => "infant",
            AgeCategory::Age1To5 => "preschool",
            AgeCategory::Age5To18 => "school",
            AgeCategory::Age18To50 => "young_adult",
            AgeCategory::Age50To70 => "middle_age",
            AgeCategory::Age70Plus => "elderly",
        }
    }

    pub const fn bucket_slug(self) -> &'static str {
        match self {
            AgeCategory::Prenatal => "not_yet_born",
            AgeCategory::Age0To1 => "0_1",
            AgeCategory::Age1To5 => "1_5",
            AgeCategory::Age5To18 => "5_18",
            AgeCategory::Age18To50 => "18_50",
            AgeCategory::Age50To70 => "50_70",
            AgeCategory::Age70Plus => "70plus",
        }
    }
}

pub const AGE_CATEGORY_SEQUENCE: [AgeCategory; 6] = [
    AgeCategory::Age0To1,
    AgeCategory::Age1To5,
    AgeCategory::Age5To18,
    AgeCategory::Age18To50,
    AgeCategory::Age50To70,
    AgeCategory::Age70Plus,
];

/// Canonical order for the engine and the organism vectors in the full CSV.
pub const BACTERIA_LIST: [&str; 42] = [
    "acinetobacter_baumannii",
    "citrobacter_spp.",
    "enterobacter_spp.",
    "enterococcus_faecalis",
    "enterococcus_faecium",
    "escherichia_coli",
    "klebsiella_pneumoniae",
    "morganella_spp.",
    "proteus_spp.",
    "serratia_spp.",
    "p_stuartii",
    "pseudomonas_aeruginosa",
    "stenotrophomonas_maltophilia",
    "staphylococcus_aureus",
    "staphylococcus_epidermidis",
    "streptococcus_pneumoniae",
    "salmonella_enterica_serovar_typhi",
    "salmonella_enterica_serovar_paratyphi_a",
    "invasive_non-typhoidal_salmonella_spp.",
    "shigella_spp.",
    "neisseria_gonorrhoeae",
    "streptococcus_pyogenes",
    "streptococcus_agalactiae",
    "haemophilus_influenzae",
    "chlamydia_trachomatis",
    "mycoplasma_genitalium",
    "vibrio_cholerae",
    "neisseria_meningitidis",
    "listeria_monocytogenes",
    "clostridioides_difficile",
    "bacteroides_fragilis",
    "campylobacter_jejuni",
    "enterobacter_cloacae",
    "yersinia_enterocolitica",
    "moraxella_catarrhalis",
    "treponema_pallidum",
    "bordetella_pertussis",
    "helicobacter_pylori",
    "mdr_mycobacterium_tuberculosis",
    "mycoplasma_pneumoniae",
    "legionella_pneumophila",
    "burkholderia_cepacia_complex",
];

pub const BACTERIA_COUNT: usize = BACTERIA_LIST.len();

/// Bacteria without a separate carriage compartment.
pub const BACTERIA_WITHOUT_SEPARATE_MICROBIOME_COMPARTMENT: [&str; 5] = [
    "helicobacter_pylori",
    "chlamydia_trachomatis",
    "neisseria_gonorrhoeae",
    "mycoplasma_genitalium",
    "treponema_pallidum",
];

/// Persistent STI presence belongs to the infection record even without symptoms.
#[inline]
pub fn bacterium_has_microbiome_compartment(bacteria_idx: usize) -> bool {
    BACTERIA_LIST
        .get(bacteria_idx)
        .is_some_and(|name| !BACTERIA_WITHOUT_SEPARATE_MICROBIOME_COMPARTMENT.contains(name))
}

/// Exclusions for distinct-person clinical counts such as `total_currently_infected`.
/// This list is independent of the carriage compartment definition.
pub const GENERAL_CLINICAL_REPORTING_EXCLUSIONS: [&str; 1] = ["helicobacter_pylori"];

/// Returns true when the bacterium is in general clinical reporting scope
/// (every bacterium except `helicobacter_pylori`).
#[inline]
pub fn bacterium_is_in_general_clinical_reporting_scope(bacteria_idx: usize) -> bool {
    BACTERIA_LIST
        .get(bacteria_idx)
        .is_some_and(|name| !GENERAL_CLINICAL_REPORTING_EXCLUSIONS.contains(name))
}

pub const BACTERIA_GROUPS: [BacteriaGroup; BACTERIA_COUNT] = [
    BacteriaGroup::NonFermenter,     // acinetobacter_baumannii
    BacteriaGroup::Enterobacterales, // citrobacter_spp.
    BacteriaGroup::Enterobacterales, // enterobacter_spp.
    BacteriaGroup::Streptococci,     // enterococcus_faecalis
    BacteriaGroup::Streptococci,     // enterococcus_faecium
    BacteriaGroup::Enterobacterales, // escherichia_coli
    BacteriaGroup::Enterobacterales, // klebsiella_pneumoniae
    BacteriaGroup::Enterobacterales, // morganella_spp.
    BacteriaGroup::Enterobacterales, // proteus_spp.
    BacteriaGroup::Enterobacterales, // serratia_spp.
    BacteriaGroup::Enterobacterales, // p_stuartii
    BacteriaGroup::NonFermenter,     // pseudomonas_aeruginosa
    BacteriaGroup::NonFermenter,     // stenotrophomonas_maltophilia
    BacteriaGroup::Staphylococci,    // staphylococcus_aureus
    BacteriaGroup::Staphylococci,    // staphylococcus_epidermidis
    BacteriaGroup::Streptococci,     // streptococcus_pneumoniae
    BacteriaGroup::Enterobacterales, // salmonella_enterica_serovar_typhi
    BacteriaGroup::Enterobacterales, // salmonella_enterica_serovar_paratyphi_a
    BacteriaGroup::Enterobacterales, // invasive_non-typhoidal_salmonella_spp.
    BacteriaGroup::Enterobacterales, // shigella_spp.
    BacteriaGroup::Fastidious,       // neisseria_gonorrhoeae
    BacteriaGroup::Streptococci,     // streptococcus_pyogenes
    BacteriaGroup::Streptococci,     // streptococcus_agalactiae
    BacteriaGroup::Fastidious,       // haemophilus_influenzae
    BacteriaGroup::Fastidious,       // chlamydia_trachomatis
    BacteriaGroup::Fastidious,       // mycoplasma_genitalium
    BacteriaGroup::EntericPathogen,  // vibrio_cholerae
    BacteriaGroup::Fastidious,       // neisseria_meningitidis
    BacteriaGroup::Streptococci,     // listeria_monocytogenes (Firmicutes Bacilli; no mecA)
    BacteriaGroup::Anaerobe,         // clostridioides_difficile
    BacteriaGroup::Anaerobe,         // bacteroides_fragilis
    BacteriaGroup::Helicobacter, // campylobacter_jejuni - Campylobacterota, excluded from Enterobacterales HGT
    BacteriaGroup::Enterobacterales, // enterobacter_cloacae
    BacteriaGroup::Enterobacterales, // yersinia_enterocolitica
    BacteriaGroup::Fastidious,   // moraxella_catarrhalis
    BacteriaGroup::Spirochete,   // treponema_pallidum
    BacteriaGroup::Fastidious,   // bordetella_pertussis
    BacteriaGroup::Helicobacter, // helicobacter_pylori
    BacteriaGroup::Mycobacteria, // mdr_mycobacterium_tuberculosis
    BacteriaGroup::Fastidious,   // mycoplasma_pneumoniae
    BacteriaGroup::Fastidious,   // legionella_pneumophila
    BacteriaGroup::NonFermenter, // burkholderia_cepacia_complex
];

pub const BACTERIA_CARRIAGE_COMPARTMENTS: [CarriageCompartment; BACTERIA_COUNT] = [
    CarriageCompartment::Respiratory,    // acinetobacter_baumannii
    CarriageCompartment::Gut,            // citrobacter_spp.
    CarriageCompartment::Gut,            // enterobacter_spp.
    CarriageCompartment::Gut,            // enterococcus_faecalis
    CarriageCompartment::Gut,            // enterococcus_faecium
    CarriageCompartment::Gut,            // escherichia_coli
    CarriageCompartment::Gut,            // klebsiella_pneumoniae
    CarriageCompartment::Gut,            // morganella_spp.
    CarriageCompartment::Gut,            // proteus_spp.
    CarriageCompartment::Gut,            // serratia_spp.
    CarriageCompartment::Genitourinary,  // p_stuartii
    CarriageCompartment::Respiratory,    // pseudomonas_aeruginosa
    CarriageCompartment::Respiratory,    // stenotrophomonas_maltophilia
    CarriageCompartment::SkinSoftTissue, // staphylococcus_aureus
    CarriageCompartment::SkinSoftTissue, // staphylococcus_epidermidis
    CarriageCompartment::Respiratory,    // streptococcus_pneumoniae
    CarriageCompartment::Gut,            // salmonella_enterica_serovar_typhi
    CarriageCompartment::Gut,            // salmonella_enterica_serovar_paratyphi_a
    CarriageCompartment::Gut,            // invasive_non-typhoidal_salmonella_spp.
    CarriageCompartment::Gut,            // shigella_spp.
    CarriageCompartment::Genitourinary,  // neisseria_gonorrhoeae
    CarriageCompartment::Respiratory,    // streptococcus_pyogenes
    CarriageCompartment::Genitourinary,  // streptococcus_agalactiae
    CarriageCompartment::Respiratory,    // haemophilus_influenzae
    CarriageCompartment::Genitourinary,  // chlamydia_trachomatis
    CarriageCompartment::Genitourinary,  // mycoplasma_genitalium
    CarriageCompartment::Gut,            // vibrio_cholerae
    CarriageCompartment::Respiratory,    // neisseria_meningitidis
    CarriageCompartment::Gut,            // listeria_monocytogenes
    CarriageCompartment::Gut,            // clostridioides_difficile
    CarriageCompartment::Gut,            // bacteroides_fragilis
    CarriageCompartment::Gut,            // campylobacter_jejuni
    CarriageCompartment::Gut,            // enterobacter_cloacae
    CarriageCompartment::Gut,            // yersinia_enterocolitica
    CarriageCompartment::Respiratory,    // moraxella_catarrhalis
    CarriageCompartment::Genitourinary,  // treponema_pallidum
    CarriageCompartment::Respiratory,    // bordetella_pertussis
    CarriageCompartment::Gut,            // helicobacter_pylori
    CarriageCompartment::Respiratory,    // mdr_mycobacterium_tuberculosis
    CarriageCompartment::Respiratory,    // mycoplasma_pneumoniae
    CarriageCompartment::Respiratory, // legionella_pneumophila (Simulated as respiratory "carriage" for initial loading, though env source)
    CarriageCompartment::Respiratory, // burkholderia_cepacia_complex
];

#[inline]
pub fn bacteria_group_mask(bacteria_idx: usize) -> u32 {
    BACTERIA_GROUPS
        .get(bacteria_idx)
        .copied()
        .map(|group| group.bit())
        .unwrap_or(0)
}

#[inline]
pub fn carriage_compartment_mask(bacteria_idx: usize) -> u32 {
    BACTERIA_CARRIAGE_COMPARTMENTS
        .get(bacteria_idx)
        .copied()
        .map(|compartment| compartment.bit())
        .unwrap_or(0)
}

fn mask_for_groups(groups: &[BacteriaGroup]) -> u32 {
    groups.iter().fold(0u32, |mask, group| mask | group.bit())
}

pub fn mechanism_allowed_group_mask(mechanism: ResistanceMechanism) -> u32 {
    use ResistanceMechanism::*;

    match mechanism {
        // Gram-Negative Focused Mechanisms
        EnzymeEsblCtxM | EnzymeEsblTem | EnzymeEsblShv |
        EnzymeKpc | EnzymeNdmVim | EnzymeOxa48 |
        EnzymeAmpcCmy | EnzymeAmpcDha | MutationAmpCDerepression |
        ModificationMcr1 | MutationPolymyxinRegulatory |
        EffluxAcrabTolc | EffluxMexxyOprm |
        PorinLossOmpk35_36 | PorinLossOprd |
        ProtectionQnr | Enzyme16sRrmt => mask_for_groups(&[
            BacteriaGroup::Enterobacterales,
            BacteriaGroup::NonFermenter,
            BacteriaGroup::EntericPathogen,
            BacteriaGroup::Fastidious,
            BacteriaGroup::Anaerobe, // Allowed for Bacteroides (Gram-Neg Anaerobe)
        ]),

        // mecA/PBP2a: staphylococci only — S. pyogenes/Streptococci do NOT carry mecA
        TargetSitePbp2aMecA => mask_for_groups(&[BacteriaGroup::Staphylococci]),

        // VanA/VanB glycopeptide resistance: Enterococcus (Streptococci group) + rarely VRSA (Staphylococci)
        TargetSiteVanA | TargetSiteVanB => mask_for_groups(&[
            BacteriaGroup::Staphylococci,
            BacteriaGroup::Streptococci,
        ]),

        // Macrolide/Lincosamide/Streptogramin (MLS) & Phenicol Resistance
        // Broader host range including Anaerobes and Fastidious/Atypicals (Mycoplasma)
        TargetSiteErmB | TargetSiteCfr => mask_for_groups(&[
            BacteriaGroup::Staphylococci,
            BacteriaGroup::Streptococci,
            BacteriaGroup::Anaerobe,
            BacteriaGroup::Fastidious,
            BacteriaGroup::Helicobacter, // Added for H. pylori Clarithromycin resistance
        ]),

        // Universal (or near universal) Mechanisms
        MutationGyrAPrimary | MutationGyrAParCSecondary |
        EnzymeCat |
        GlobalEffluxPump // Fallback if used
        => mask_for_groups(BacteriaGroup::all()),

        // Folate pathway mutations: primarily Enterobacterales, but also Staph, Strep, others
        MutationFolatePathway => mask_for_groups(BacteriaGroup::all()),

        // Nitroreductase loss: anaerobes (metronidazole), Enterobacterales (nitrofurans),
        // and Gram-positives (nfsA/B homologs in Enterococcus, Staphylococcus — nitrofurans)
        MutationNitroreductase => mask_for_groups(&[
            BacteriaGroup::Staphylococci,
            BacteriaGroup::Streptococci,
            BacteriaGroup::Enterobacterales,
            BacteriaGroup::EntericPathogen,
            BacteriaGroup::Anaerobe,
            BacteriaGroup::Fastidious,
            BacteriaGroup::Helicobacter, // Added for H. pylori Metronidazole resistance
        ]),

        // FosA (Gram-negative) and FosB (Gram-positive): both plasmid-mediated fosfomycin
        // modifying enzymes with equivalent model behaviour — grouped as EnzymeFos
        EnzymeFos => mask_for_groups(&[
            BacteriaGroup::Staphylococci,
            BacteriaGroup::Streptococci,
            BacteriaGroup::Enterobacterales,
            BacteriaGroup::NonFermenter,
            BacteriaGroup::EntericPathogen,
        ]),

        // MprF membrane modification: daptomycin resistance — staphylococci primarily
        MutationMprF => mask_for_groups(&[
            BacteriaGroup::Staphylococci,
        ]),

        // Enterococcal daptomycin resistance: liaFSR / cls remodeling
        MutationLiafsrCls => mask_for_groups(&[
            BacteriaGroup::Streptococci,
        ]),

        // RpoB mutation: universal (TB, but also Staph for rifampicin, C. diff for fidaxomicin)
        MutationRpoB => mask_for_groups(BacteriaGroup::all()),

        // FusB protection: fusidic acid resistance — staphylococci only
        ProtectionFusB => mask_for_groups(&[
            BacteriaGroup::Staphylococci,
        ]),

        // TetM/TetO ribosomal protection: universal — Tn916 conjugative transposons found across all phyla
        ProtectionTetM => mask_for_groups(BacteriaGroup::all()),

        // AAC/APH/ANT aminoglycoside-modifying enzymes: broad — all clinically relevant Gram-negatives + Gram-positives
        EnzymeAacAph => mask_for_groups(&[
            BacteriaGroup::Enterobacterales,
            BacteriaGroup::NonFermenter,
            BacteriaGroup::EntericPathogen,
            BacteriaGroup::Fastidious,
            BacteriaGroup::Staphylococci,
            BacteriaGroup::Streptococci,
        ]),

        // blaZ is the inhibitor-susceptible staphylococcal penicillinase.
        EnzymeBlaZ => mask_for_groups(&[BacteriaGroup::Staphylococci]),

        // Policy-scale inhibitor-susceptible narrow-spectrum penicillinase slot for
        // Gram-negative hosts (principally TEM-1, with ROB/BRO represented where relevant).
        EnzymeNarrowSpectrumGramNegativePenicillinase => mask_for_groups(&[
            BacteriaGroup::Enterobacterales,
            BacteriaGroup::EntericPathogen,
            BacteriaGroup::Fastidious,
        ]),

        // mphA macrolide phosphotransferase: Enterobacterales + EntericPathogen
        // Plasmid-borne (IncF/IncB/IncFII); co-selected on MDR R-plasmids with beta-lactam + FQ resistance genes
        EnzymeMphA => mask_for_groups(&[
            BacteriaGroup::Enterobacterales,
            BacteriaGroup::EntericPathogen,
        ]),

        // OXA-23/40/58 carbapenemases: A. baumannii (NonFermenter) only
        EnzymeOxaAcinetobacter => mask_for_groups(&[
            BacteriaGroup::NonFermenter,
        ]),

        // 23S rRNA point mutation: H. pylori, Campylobacter, atypicals, Streptococci, Mycobacteria
        Mutation23sRrna => mask_for_groups(&[
            BacteriaGroup::Helicobacter,
            BacteriaGroup::EntericPathogen, // Campylobacter
            BacteriaGroup::Fastidious,      // Mycoplasma, Chlamydia, Legionella, Bordetella
            BacteriaGroup::Streptococci,    // S. pneumoniae, S. pyogenes, S. agalactiae
        ]),

        // Oxazolidinone target-site mutations: staphylococci + enterococci
        Mutation23sRrnaOxazolidinone => mask_for_groups(&[
            BacteriaGroup::Staphylococci,
            BacteriaGroup::Streptococci,
        ]),

        // TetA/B/C efflux pumps: Gram-negative only (Gram-positives use ribosomal protection TetM)
        EffluxTetAbc => mask_for_groups(&[
            BacteriaGroup::Enterobacterales,
            BacteriaGroup::NonFermenter,
            BacteriaGroup::EntericPathogen,
            BacteriaGroup::Fastidious,
        ]),

        // PBP mosaic mutations: all groups (PBP targets are universal)
        MutationPbpMosaic => mask_for_groups(BacteriaGroup::all()),
        // mtrCDE-type broad efflux: Fastidious (Neisseria, Haemophilus) + EntericPathogen (Campylobacter CmeABC)
        EffluxMtrCde => mask_for_groups(&[
            BacteriaGroup::Fastidious,
            BacteriaGroup::EntericPathogen,
        ]),
        // H. pylori tetracycline target-site mutations in both 16S rRNA copies.
        Mutation16sRrnaTetracycline => mask_for_groups(&[BacteriaGroup::Helicobacter]),
        // Cefiderocol enters through ferric-siderophore uptake systems in aerobic
        // Gram-negative bacteria. Keep this compressed route to the model's core
        // Enterobacterales and non-fermenter groups.
        MutationSiderophoreUptake => mask_for_groups(&[
            BacteriaGroup::Enterobacterales,
            BacteriaGroup::NonFermenter,
        ]),
    }
}

/// Returns whether a mechanism is within scope for a specific bacterial host.
///
/// Group masks provide the broad default. Exact host restrictions that were previously
/// embedded in drug mapping live here so every acquisition and projection pathway can use
/// the same decision.
pub fn bacterium_mechanism_host_is_eligible(
    bacteria_idx: usize,
    mechanism: ResistanceMechanism,
) -> bool {
    let Some(&bacteria) = BACTERIA_LIST.get(bacteria_idx) else {
        return false;
    };
    if mechanism_allowed_group_mask(mechanism) & bacteria_group_mask(bacteria_idx) == 0 {
        return false;
    }

    match mechanism {
        ResistanceMechanism::PorinLossOmpk35_36 => bacteria == "klebsiella_pneumoniae",
        ResistanceMechanism::PorinLossOprd => bacteria == "pseudomonas_aeruginosa",
        ResistanceMechanism::MutationLiafsrCls => {
            matches!(bacteria, "enterococcus_faecalis" | "enterococcus_faecium")
        }
        ResistanceMechanism::EnzymeBlaZ => matches!(
            bacteria,
            "staphylococcus_aureus" | "staphylococcus_epidermidis"
        ),
        ResistanceMechanism::EnzymeNarrowSpectrumGramNegativePenicillinase => matches!(
            bacteria,
            "citrobacter_spp."
                | "enterobacter_spp."
                | "escherichia_coli"
                | "klebsiella_pneumoniae"
                | "morganella_spp."
                | "proteus_spp."
                | "serratia_spp."
                | "p_stuartii"
                | "salmonella_enterica_serovar_typhi"
                | "salmonella_enterica_serovar_paratyphi_a"
                | "invasive_non-typhoidal_salmonella_spp."
                | "shigella_spp."
                | "enterobacter_cloacae"
                | "yersinia_enterocolitica"
                | "vibrio_cholerae"
                | "neisseria_gonorrhoeae"
                | "haemophilus_influenzae"
                | "moraxella_catarrhalis"
        ),
        ResistanceMechanism::TargetSiteErmB | ResistanceMechanism::TargetSiteCfr => {
            bacteria != "helicobacter_pylori"
        }
        ResistanceMechanism::ProtectionTetM => bacteria != "helicobacter_pylori",
        ResistanceMechanism::Mutation16sRrnaTetracycline => bacteria == "helicobacter_pylori",
        _ => true,
    }
}

/// Returns true if the mechanism is carried on mobile genetic elements (plasmids,
/// transposons, integrons) and can therefore be horizontally transferred between
/// bacteria.  Chromosomal point mutations, efflux up-regulation, and porin loss
/// are NOT transferable — they arise only via *de novo* mutation / emergence.
pub fn mechanism_is_hgt_transferable(mechanism: ResistanceMechanism) -> bool {
    use ResistanceMechanism::*;
    match mechanism {
        // --- Plasmid / transposon-borne enzymes & protection proteins → transferable ---
        EnzymeEsblCtxM | EnzymeEsblTem | EnzymeEsblShv => true,
        EnzymeKpc | EnzymeNdmVim | EnzymeOxa48 => true,
        EnzymeAmpcCmy | EnzymeAmpcDha => true,
        TargetSitePbp2aMecA => true,             // mecA on SCCmec
        TargetSiteVanA | TargetSiteVanB => true, // vanA/vanB on Tn1546 / plasmids
        ProtectionQnr => true,                   // qnrA/B/S on plasmids
        Enzyme16sRrmt => true,                   // 16S rRNA methyltransferases on plasmids
        TargetSiteErmB => true,                  // ermB on transposons (Tn917, Tn1545)
        TargetSiteCfr => true,                   // cfr on plasmids
        EnzymeCat => true,                       // cat genes on plasmids / transposons
        ModificationMcr1 => true,                // mcr-1 on plasmids
        EnzymeFos => true,                       // fosA/B on plasmids
        ProtectionFusB => true,                  // fusB/fusC on SCC elements
        ProtectionTetM => true,                  // tetM on Tn916 conjugative transposons
        MutationFolatePathway => true,           // sul1/2/3, dfrA on integrons / plasmids
        MutationPbpMosaic => false, // PBP mosaic: chromosomal point mutations, not transferable
        EffluxMtrCde => false, // mtrCDE efflux: chromosomal regulatory mutations, not transferable
        Mutation16sRrnaTetracycline => false, // chromosomal 16S rRNA target mutation
        MutationSiderophoreUptake => false, // chromosomal iron-uptake receptor/regulatory changes
        EnzymeAacAph => true,  // AAC/APH/ANT on integrons / plasmids
        EnzymeBlaZ => true,    // blaZ on plasmids in Staphylococci
        EnzymeNarrowSpectrumGramNegativePenicillinase => true, // TEM/ROB-family mobile enzymes; BRO is represented as a policy-scale proxy
        EnzymeMphA => true, // mphA on IncF/IncB/IncFII plasmids (co-selected on MDR R-plasmids)
        EnzymeOxaAcinetobacter => true, // OXA-23/40/58 on plasmids / Tn2006
        EffluxTetAbc => true, // tetA/B/C on Tn10 and related plasmid transposons

        // --- Chromosomal mutations / regulatory changes → NOT transferable ---
        Mutation23sRrna => false, // chromosomal 23S rRNA point mutation
        Mutation23sRrnaOxazolidinone => false, // chromosomal 23S rRNA domain V mutation
        MutationGyrAPrimary => false, // point mutation in gyrA
        MutationGyrAParCSecondary => false, // point mutation in parC
        EffluxAcrabTolc => false, // chromosomal efflux up-regulation
        EffluxMexxyOprm => false, // chromosomal efflux up-regulation
        PorinLossOmpk35_36 => false, // chromosomal porin loss
        PorinLossOprd => false,   // chromosomal porin loss
        MutationAmpCDerepression => false, // chromosomal regulatory derepression of intrinsic AmpC
        MutationPolymyxinRegulatory => false, // chromosomal mgrB/pmrAB/phoPQ/lpx pathways
        GlobalEffluxPump => false, // chromosomal global efflux
        MutationNitroreductase => false, // chromosomal gene inactivation
        MutationMprF => false,    // chromosomal membrane modification
        MutationLiafsrCls => false, // chromosomal cell-envelope remodeling
        MutationRpoB => false,    // chromosomal RNA polymerase mutation
    }
}

pub const DRUG_SHORT_NAMES: &[&str] = &[
    "sulfanilamide",
    "penicillin_g",
    "ampicillin",
    "amoxicillin",
    "piperacillin",
    "ticarcillin",
    "cephalexin",
    "cefazolin",
    "cefuroxime",
    "ceftriaxone",
    "ceftazidime",
    "cefepime",
    "ceftaroline",
    "ceftolozane_tazobactam",
    "cefiderocol",
    "meropenem",
    "imipenem_c",
    "ertapenem",
    "aztreonam",
    "erythromycin",
    "azithromycin",
    "clarithromycin",
    "clindamycin",
    "gentamicin",
    "tobramycin",
    "amikacin",
    "ciprofloxacin",
    "levofloxacin",
    "moxifloxacin",
    "ofloxacin",
    "tetracycline",
    "doxycycline",
    "minocycline",
    "tigecycline",
    "vancomycin",
    "teicoplanin",
    "dalbavancin",
    "linezolid",
    "tedizolid",
    "daptomycin",
    "quinu_dalfo",
    "trim_sulf",
    "chloramphenicol",
    "nitrofurantoin",
    "fosfomycin",
    "retapamulin",
    "fusidic_a",
    "metronidazole",
    "fidaxomicin",
    "furazolidone",
    "rifampicin",
    "amoxicillin_clavulanate",
    "piperacillin_tazobactam",
    "ampicillin_sulbactam",
    "ticarcillin_clavulanate",
    "ceftazidime_avibactam",
    "meropenem_vaborbactam",
    "colistin",
    "flucloxacillin",
    "aztreonam_avibactam",
    "cefixime",
    "nalidixic_acid", // First-generation quinolone (1963); proxy for nalidixic acid era GyrA selection (1963–~1990)
];

/// Drug classes for mechanism-drug-class specific enhancement multipliers.
/// Each drug in DRUG_SHORT_NAMES maps to exactly one class.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DrugClass {
    Penicillins, // PEN: penicillin_g, ampicillin, amoxicillin, piperacillin, ticarcillin, flucloxacillin
    BliCombinations, // BLI: amox-clav, tic-clav
    BliAntiPseudomonal, // pip-tazo
    BliSulbactam, // amp-sulb
    Cephalosporins1_2, // C1-2G: cephalexin, cefazolin, cefuroxime
    Cephalosporins3, // C3G: ceftriaxone, ceftazidime, cefixime
    Cephalosporins3Bli, // ceftolozane-tazobactam
    Cephalosporins4, // C4G: cefepime
    AntiMrsaCephalosporins, // C5G: ceftaroline
    SiderophoreCephalosporins, // cefiderocol
    CeftazidimeAvibactam,
    MeropenemVaborbactam,
    AztreonamAvibactam,
    CarbapenemsGroup1,     // ertapenem (lacks non-fermenter activity)
    CarbapenemsGroup2,     // meropenem, imipenem_c
    Monobactams,           // MONO: aztreonam
    Fluoroquinolones,      // Internal fq group includes the historical quinolone nalidixic acid.
    AminoglycosidesGroup1, // gentamicin, tobramycin
    AminoglycosidesGroup2, // amikacin (resists common AMEs)
    Macrolides,            // erythromycin, azithromycin, clarithromycin
    Lincosamides,          // clindamycin (evades macrolide efflux)
    Glycopeptides,         // vancomycin
    Lipoglycopeptides,     // teicoplanin, dalbavancin (evades vanB)
    Tetracyclines,         // tetracycline, doxycycline, minocycline
    Glycylcyclines,        // tigecycline (evades classical tet efflux/protection)
    Polymyxins,            // colistin
    Oxazolidinones,        // linezolid, tedizolid
    Chloramphenicol,       // chloramphenicol
    Sulfonamides,          // sulfanilamide, trim_sulf
    Lipopeptides,          // daptomycin
    Streptogramins,        // quinu_dalfo
    Nitrofurans,           // nitrofurantoin, furazolidone
    PhosphonicAcids,       // fosfomycin
    Nitroimidazoles,       // metronidazole
    Rifamycins,            // rifampicin
    Macrocycles,           // fidaxomicin
    SteroidAntibacterials, // fusidic_a
    Pleuromutilins,        // retapamulin
    Other,                 // Fallback catch-all
}

impl DrugClass {
    pub const NUM_CLASSES: usize = 39;

    pub fn all() -> &'static [DrugClass] {
        &[
            DrugClass::Penicillins,
            DrugClass::BliCombinations,
            DrugClass::BliAntiPseudomonal,
            DrugClass::BliSulbactam,
            DrugClass::Cephalosporins1_2,
            DrugClass::Cephalosporins3,
            DrugClass::Cephalosporins3Bli,
            DrugClass::Cephalosporins4,
            DrugClass::AntiMrsaCephalosporins,
            DrugClass::SiderophoreCephalosporins,
            DrugClass::CeftazidimeAvibactam,
            DrugClass::MeropenemVaborbactam,
            DrugClass::AztreonamAvibactam,
            DrugClass::CarbapenemsGroup1,
            DrugClass::CarbapenemsGroup2,
            DrugClass::Monobactams,
            DrugClass::Fluoroquinolones,
            DrugClass::AminoglycosidesGroup1,
            DrugClass::AminoglycosidesGroup2,
            DrugClass::Macrolides,
            DrugClass::Lincosamides,
            DrugClass::Glycopeptides,
            DrugClass::Lipoglycopeptides,
            DrugClass::Tetracyclines,
            DrugClass::Glycylcyclines,
            DrugClass::Polymyxins,
            DrugClass::Oxazolidinones,
            DrugClass::Chloramphenicol,
            DrugClass::Sulfonamides,
            DrugClass::Lipopeptides,
            DrugClass::Streptogramins,
            DrugClass::Nitrofurans,
            DrugClass::PhosphonicAcids,
            DrugClass::Nitroimidazoles,
            DrugClass::Rifamycins,
            DrugClass::Macrocycles,
            DrugClass::SteroidAntibacterials,
            DrugClass::Pleuromutilins,
            DrugClass::Other,
        ]
    }

    pub fn index(&self) -> usize {
        *self as usize
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            DrugClass::Penicillins => "pen",
            DrugClass::BliCombinations => "bli",
            DrugClass::BliAntiPseudomonal => "bli_anti_pseudomonal",
            DrugClass::BliSulbactam => "bli_sulbactam",
            DrugClass::Cephalosporins1_2 => "c1_2g",
            DrugClass::Cephalosporins3 => "c3g",
            DrugClass::Cephalosporins3Bli => "c3g_bli",
            DrugClass::Cephalosporins4 => "c4g",
            DrugClass::AntiMrsaCephalosporins => "anti_mrsa_ceph",
            DrugClass::SiderophoreCephalosporins => "siderophore_ceph",
            DrugClass::CeftazidimeAvibactam => "cft_avi",
            DrugClass::MeropenemVaborbactam => "mer_vab",
            DrugClass::AztreonamAvibactam => "azt_avi",
            DrugClass::CarbapenemsGroup1 => "carb_group1",
            DrugClass::CarbapenemsGroup2 => "carb_group2",
            DrugClass::Monobactams => "mono",
            DrugClass::Fluoroquinolones => "fq",
            DrugClass::AminoglycosidesGroup1 => "ag_group1",
            DrugClass::AminoglycosidesGroup2 => "ag_group2",
            DrugClass::Macrolides => "mls",
            DrugClass::Lincosamides => "lincosamides",
            DrugClass::Glycopeptides => "glyc",
            DrugClass::Lipoglycopeptides => "lipoglycopeptides",
            DrugClass::Tetracyclines => "tet",
            DrugClass::Glycylcyclines => "glycylcyclines",
            DrugClass::Polymyxins => "poly",
            DrugClass::Oxazolidinones => "oxa",
            DrugClass::Chloramphenicol => "chl",
            DrugClass::Sulfonamides => "sulf",
            DrugClass::Lipopeptides => "lipopeptides",
            DrugClass::Streptogramins => "streptogramins",
            DrugClass::Nitrofurans => "nitrofurans",
            DrugClass::PhosphonicAcids => "phosphonic_acids",
            DrugClass::Nitroimidazoles => "nitroimidazoles",
            DrugClass::Rifamycins => "rifamycins",
            DrugClass::Macrocycles => "macrocycles",
            DrugClass::SteroidAntibacterials => "steroid_antibacterials",
            DrugClass::Pleuromutilins => "pleuromutilins",
            DrugClass::Other => "other",
        }
    }
}

/// Map a drug index (into DRUG_SHORT_NAMES) to its DrugClass
pub fn drug_class_for_drug(drug_idx: usize) -> DrugClass {
    match DRUG_SHORT_NAMES[drug_idx] {
        // Penicillins
        "penicillin_g" | "ampicillin" | "amoxicillin" | "piperacillin" | "ticarcillin"
        | "flucloxacillin" => DrugClass::Penicillins,
        // BLI combinations
        "amoxicillin_clavulanate" | "ticarcillin_clavulanate" => DrugClass::BliCombinations,
        "piperacillin_tazobactam" => DrugClass::BliAntiPseudomonal,
        "ampicillin_sulbactam" => DrugClass::BliSulbactam,
        // 1st/2nd gen cephalosporins
        "cephalexin" | "cefazolin" | "cefuroxime" => DrugClass::Cephalosporins1_2,
        // 3rd gen cephalosporins
        "ceftriaxone" | "ceftazidime" | "cefixime" => DrugClass::Cephalosporins3,
        "ceftolozane_tazobactam" => DrugClass::Cephalosporins3Bli,
        // 4th/5th gen cephalosporins
        "cefepime" => DrugClass::Cephalosporins4,
        "ceftaroline" => DrugClass::AntiMrsaCephalosporins,
        "cefiderocol" => DrugClass::SiderophoreCephalosporins,
        // Novel BLI combinations
        "ceftazidime_avibactam" => DrugClass::CeftazidimeAvibactam,
        "meropenem_vaborbactam" => DrugClass::MeropenemVaborbactam,
        "aztreonam_avibactam" => DrugClass::AztreonamAvibactam,
        // Carbapenems
        "ertapenem" => DrugClass::CarbapenemsGroup1,
        "meropenem" | "imipenem_c" => DrugClass::CarbapenemsGroup2,
        // Monobactams
        "aztreonam" => DrugClass::Monobactams,
        // Quinolones (the existing enum and key are retained for model inputs).
        "ciprofloxacin" | "levofloxacin" | "moxifloxacin" | "ofloxacin" | "nalidixic_acid" => {
            DrugClass::Fluoroquinolones
        }
        // Aminoglycosides
        "gentamicin" | "tobramycin" => DrugClass::AminoglycosidesGroup1,
        "amikacin" => DrugClass::AminoglycosidesGroup2,
        // Macrolides/Lincosamides
        "erythromycin" | "azithromycin" | "clarithromycin" => DrugClass::Macrolides,
        "clindamycin" => DrugClass::Lincosamides,
        // Glycopeptides / Lipoglycopeptides
        "vancomycin" => DrugClass::Glycopeptides,
        "teicoplanin" | "dalbavancin" => DrugClass::Lipoglycopeptides,
        // Tetracyclines / Glycylcyclines
        "tetracycline" | "doxycycline" | "minocycline" => DrugClass::Tetracyclines,
        "tigecycline" => DrugClass::Glycylcyclines,
        // Polymyxins
        "colistin" => DrugClass::Polymyxins,
        // Oxazolidinones
        "linezolid" | "tedizolid" => DrugClass::Oxazolidinones,
        // Chloramphenicol
        "chloramphenicol" => DrugClass::Chloramphenicol,
        // Sulfonamides
        "sulfanilamide" | "trim_sulf" => DrugClass::Sulfonamides,
        // Lipopeptides
        "daptomycin" => DrugClass::Lipopeptides,
        // Streptogramins
        "quinu_dalfo" => DrugClass::Streptogramins,
        // Nitrofurans
        "nitrofurantoin" | "furazolidone" => DrugClass::Nitrofurans,
        // Phosphonic Acids
        "fosfomycin" => DrugClass::PhosphonicAcids,
        // Nitroimidazoles
        "metronidazole" => DrugClass::Nitroimidazoles,
        // Rifamycins
        "rifampicin" => DrugClass::Rifamycins,
        // Macrocycles
        "fidaxomicin" => DrugClass::Macrocycles,
        // Steroid Antibacterials
        "fusidic_a" => DrugClass::SteroidAntibacterials,
        // Pleuromutilins
        "retapamulin" => DrugClass::Pleuromutilins,
        // Other
        _ => DrugClass::Other,
    }
}

/// Pre-computed lookup table: drug index → drug class index, for hot-path use
pub static DRUG_CLASS_LOOKUP: std::sync::LazyLock<Vec<usize>> = std::sync::LazyLock::new(|| {
    (0..DRUG_SHORT_NAMES.len())
        .map(|d| drug_class_for_drug(d).index())
        .collect()
});

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Region {
    NorthAmerica,
    SouthAmerica,
    Africa,
    Asia,
    Europe,
    Oceania,
    Home, // This represents the individual's home region, which could be any of the above.
}

// Implement the Display trait for Region
impl fmt::Display for Region {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.as_str())
    }
}

impl Region {
    pub const fn as_str(&self) -> &'static str {
        match self {
            Region::NorthAmerica => "north_america",
            Region::SouthAmerica => "south_america",
            Region::Africa => "africa",
            Region::Asia => "asia",
            Region::Europe => "europe",
            Region::Oceania => "oceania",
            Region::Home => "home",
        }
    }
}
