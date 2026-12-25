use amr_project::simulation::population::{
    drug_class_for_drug, DrugClass, Region, ResistanceMechanism, BACTERIA_CARRIAGE_COMPARTMENTS,
    BACTERIA_COUNT, BACTERIA_GROUPS, BACTERIA_LIST, DRUG_CLASS_LOOKUP, DRUG_SHORT_NAMES,
};
use std::collections::HashSet;

const MODEL_REGION_COUNT: usize = 6;

fn assert_len(name: &str, actual: usize, expected: usize) {
    assert_eq!(actual, expected, "{name} length should remain stable");
}

fn assert_unique(name: &str, values: &[&str]) {
    let mut seen = HashSet::new();
    for value in values {
        assert!(
            seen.insert(*value),
            "{name} contains duplicate value {value}"
        );
    }
}

#[test]
fn static_model_dimensions_are_unique_and_consistent() {
    assert_len("BACTERIA_GROUPS", BACTERIA_GROUPS.len(), BACTERIA_COUNT);
    assert_len(
        "BACTERIA_CARRIAGE_COMPARTMENTS",
        BACTERIA_CARRIAGE_COMPARTMENTS.len(),
        BACTERIA_COUNT,
    );
    assert_unique("BACTERIA_LIST", &BACTERIA_LIST);
    assert_unique("DRUG_SHORT_NAMES", DRUG_SHORT_NAMES);

    assert_len(
        "DrugClass::all",
        DrugClass::all().len(),
        DrugClass::NUM_CLASSES,
    );
    let drug_class_names: Vec<&str> = DrugClass::all().iter().map(DrugClass::as_str).collect();
    assert_unique("DrugClass::all", &drug_class_names);
    for (expected_idx, drug_class) in DrugClass::all().iter().enumerate() {
        assert_eq!(
            drug_class.index(),
            expected_idx,
            "DrugClass::all order should match enum indices"
        );
    }

    assert_len(
        "DRUG_CLASS_LOOKUP",
        DRUG_CLASS_LOOKUP.len(),
        DRUG_SHORT_NAMES.len(),
    );
    for (drug_idx, class_idx) in DRUG_CLASS_LOOKUP.iter().enumerate() {
        assert!(
            *class_idx < DrugClass::NUM_CLASSES,
            "DRUG_CLASS_LOOKUP[{drug_idx}] contains out-of-range drug class index {class_idx}"
        );
        assert_eq!(
            *class_idx,
            drug_class_for_drug(drug_idx).index(),
            "DRUG_CLASS_LOOKUP[{drug_idx}] should match drug_class_for_drug"
        );
        let name = DRUG_SHORT_NAMES[drug_idx];
        assert_ne!(drug_class_for_drug(drug_idx), DrugClass::Other, "{name}");
        assert_eq!(
            amr_project::config::get_drug_class(name),
            Some(DrugClass::all()[*class_idx].as_str()),
            "Appendix B.2 must use the model class for {name}"
        );
    }
    assert_eq!(amr_project::config::get_drug_class("not_a_drug"), None);

    let mechanism_names: Vec<&str> = ResistanceMechanism::all()
        .iter()
        .map(ResistanceMechanism::as_str)
        .collect();
    assert_unique("ResistanceMechanism::all", &mechanism_names);
    assert!(
        ResistanceMechanism::all().len() <= u64::BITS as usize,
        "mechanism bitmasks use u64 storage, so mechanism count must not exceed 64"
    );

    let model_regions = [
        Region::NorthAmerica,
        Region::SouthAmerica,
        Region::Africa,
        Region::Asia,
        Region::Europe,
        Region::Oceania,
    ];
    assert_len(
        "model regions excluding Home",
        model_regions.len(),
        MODEL_REGION_COUNT,
    );
}
