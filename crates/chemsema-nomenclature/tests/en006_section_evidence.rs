//! Section-specific evidence for individually cleared en-006 leaves.

use chemsema_nomenclature::english::specialized::{
    CarbonylClass, SimpleSuffix, classify_ketone_center, name_simple_suffix_graph,
    parse_simple_suffix_name,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

#[test]
fn en006_p_64_1_1() {
    // Blue Book 2013 V3, PDF body page 549: ketones are R2C=O and neither R may be H.
    let record = rule_record("en.iupac2013.p-64.1.1").unwrap();
    assert_eq!(record.source_section, "P-64.1.1");
    assert_eq!(record.direction, RuleDirection::Both);
    assert_eq!(record.status, RuleStatus::Verified);

    let parsed = parse_simple_suffix_name("butan-2-one", SimpleSuffix::Ketone).unwrap();
    assert_eq!(
        classify_ketone_center(&parsed.graph, "a2").unwrap(),
        CarbonylClass::Ketone
    );
    assert_eq!(
        name_simple_suffix_graph(&parsed.graph, SimpleSuffix::Ketone)
            .unwrap()
            .1,
        "butan-2-one"
    );

    let aldehyde = parse_simple_suffix_name("butanal", SimpleSuffix::Aldehyde).unwrap();
    assert_eq!(
        classify_ketone_center(&aldehyde.graph, "a1").unwrap(),
        CarbonylClass::Other
    );
    assert!(parse_simple_suffix_name("butan-1-one", SimpleSuffix::Ketone).is_err());
}
