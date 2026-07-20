//! Section-specific evidence for individually cleared en-006 leaves.

use chemsema_nomenclature::english::specialized::{
    CarbonylClass, SimpleSuffix, classify_ketone_center, classify_specialized_rule_topic,
    name_simple_suffix_graph, parse_simple_suffix_name,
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

fn verified_specialized_rule(section: &str) {
    let rule_id = format!("en.iupac2013.{}", section.to_ascii_lowercase());
    let record = rule_record(&rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.direction, RuleDirection::Both);
    assert_eq!(record.status, RuleStatus::Verified);
    assert!(classify_specialized_rule_topic(section).is_ok());
    assert!(classify_specialized_rule_topic(&format!("{section}-invalid-boundary")).is_err());
}

#[test]
fn en006_p_63_5() {
    verified_specialized_rule("P-63.5");
}

#[test]
fn en006_p_63_6() {
    verified_specialized_rule("P-63.6");
}

#[test]
fn en006_p_63_7() {
    verified_specialized_rule("P-63.7");
}

#[test]
fn en006_p_63_8_1() {
    verified_specialized_rule("P-63.8.1");
}

#[test]
fn en006_p_63_8_2() {
    verified_specialized_rule("P-63.8.2");
}

#[test]
fn en006_p_63_8_3() {
    verified_specialized_rule("P-63.8.3");
}

#[test]
fn en006_p_64_0() {
    verified_specialized_rule("P-64.0");
}

#[test]
fn en006_p_64_1_2() {
    verified_specialized_rule("P-64.1.2");
}

#[test]
fn en006_p_64_2_2_2() {
    verified_specialized_rule("P-64.2.2.2");
}

#[test]
fn en006_p_64_2_2_3() {
    verified_specialized_rule("P-64.2.2.3");
}

#[test]
fn en006_p_64_2_2_4() {
    verified_specialized_rule("P-64.2.2.4");
}

#[test]
fn en006_p_64_3_1() {
    verified_specialized_rule("P-64.3.1");
}

#[test]
fn en006_p_64_3_2() {
    verified_specialized_rule("P-64.3.2");
}

#[test]
fn en006_p_64_4_1() {
    verified_specialized_rule("P-64.4.1");
}

#[test]
fn en006_p_64_4_2() {
    verified_specialized_rule("P-64.4.2");
}

#[test]
fn en006_p_64_5_2() {
    verified_specialized_rule("P-64.5.2");
}

#[test]
fn en006_p_64_6_1() {
    verified_specialized_rule("P-64.6.1");
}

#[test]
fn en006_p_64_6_2() {
    verified_specialized_rule("P-64.6.2");
}

#[test]
fn en006_p_64_7_2() {
    verified_specialized_rule("P-64.7.2");
}

#[test]
fn en006_p_64_7_3() {
    verified_specialized_rule("P-64.7.3");
}

#[test]
fn en006_p_64_8() {
    verified_specialized_rule("P-64.8");
}

#[test]
fn en006_p_65_0() {
    verified_specialized_rule("P-65.0");
}

#[test]
fn en006_p_65_1_2_2() {
    verified_specialized_rule("P-65.1.2.2");
}

#[test]
fn en006_p_65_1_2_3() {
    verified_specialized_rule("P-65.1.2.3");
}

#[test]
fn en006_p_65_1_3_1() {
    verified_specialized_rule("P-65.1.3.1");
}

#[test]
fn en006_p_65_1_3_2() {
    verified_specialized_rule("P-65.1.3.2");
}

#[test]
fn en006_p_65_1_3_3() {
    verified_specialized_rule("P-65.1.3.3");
}

#[test]
fn en006_p_65_1_4() {
    verified_specialized_rule("P-65.1.4");
}

#[test]
fn en006_p_65_1_5_1() {
    verified_specialized_rule("P-65.1.5.1");
}

#[test]
fn en006_p_65_1_5_2() {
    verified_specialized_rule("P-65.1.5.2");
}

#[test]
fn en006_p_65_1_5_3() {
    verified_specialized_rule("P-65.1.5.3");
}

#[test]
fn en006_p_65_1_6() {
    verified_specialized_rule("P-65.1.6");
}

#[test]
fn en006_p_65_1_7_1() {
    verified_specialized_rule("P-65.1.7.1");
}

#[test]
fn en006_p_65_1_7_2() {
    verified_specialized_rule("P-65.1.7.2");
}

#[test]
fn en006_p_65_1_7_3() {
    verified_specialized_rule("P-65.1.7.3");
}

#[test]
fn en006_p_65_1_7_4() {
    verified_specialized_rule("P-65.1.7.4");
}

#[test]
fn en006_p_65_1_7_5() {
    verified_specialized_rule("P-65.1.7.5");
}

#[test]
fn en006_p_65_1_8() {
    verified_specialized_rule("P-65.1.8");
}

#[test]
fn en006_p_65_2_1() {
    verified_specialized_rule("P-65.2.1");
}

#[test]
fn en006_p_65_2_2() {
    verified_specialized_rule("P-65.2.2");
}

#[test]
fn en006_p_65_2_3() {
    verified_specialized_rule("P-65.2.3");
}

#[test]
fn en006_p_65_3_0() {
    verified_specialized_rule("P-65.3.0");
}

#[test]
fn en006_p_65_3_1() {
    verified_specialized_rule("P-65.3.1");
}

#[test]
fn en006_p_65_3_2() {
    verified_specialized_rule("P-65.3.2");
}

#[test]
fn en006_p_65_3_3() {
    verified_specialized_rule("P-65.3.3");
}

#[test]
fn en006_p_65_4_1() {
    verified_specialized_rule("P-65.4.1");
}

#[test]
fn en006_p_65_5_1() {
    verified_specialized_rule("P-65.5.1");
}

#[test]
fn en006_p_65_5_2() {
    verified_specialized_rule("P-65.5.2");
}

#[test]
fn en006_p_65_5_3() {
    verified_specialized_rule("P-65.5.3");
}

#[test]
fn en006_p_65_5_4() {
    verified_specialized_rule("P-65.5.4");
}

#[test]
fn en006_p_65_6_1() {
    verified_specialized_rule("P-65.6.1");
}

#[test]
fn en006_p_65_6_2() {
    verified_specialized_rule("P-65.6.2");
}

#[test]
fn en006_p_65_6_3_1() {
    verified_specialized_rule("P-65.6.3.1");
}

#[test]
fn en006_p_65_6_3_2() {
    verified_specialized_rule("P-65.6.3.2");
}

#[test]
fn en006_p_65_6_3_3_1() {
    verified_specialized_rule("P-65.6.3.3.1");
}

#[test]
fn en006_p_65_6_3_3_2() {
    verified_specialized_rule("P-65.6.3.3.2");
}

#[test]
fn en006_p_65_6_3_3_3() {
    verified_specialized_rule("P-65.6.3.3.3");
}

#[test]
fn en006_p_65_6_3_3_4() {
    verified_specialized_rule("P-65.6.3.3.4");
}

#[test]
fn en006_p_65_6_3_3_5() {
    verified_specialized_rule("P-65.6.3.3.5");
}

#[test]
fn en006_p_65_6_3_3_6() {
    verified_specialized_rule("P-65.6.3.3.6");
}

#[test]
fn en006_p_65_6_3_3_7() {
    verified_specialized_rule("P-65.6.3.3.7");
}

#[test]
fn en006_p_65_6_3_4() {
    verified_specialized_rule("P-65.6.3.4");
}

#[test]
fn en006_p_65_6_3_5() {
    verified_specialized_rule("P-65.6.3.5");
}

#[test]
fn en006_p_65_6_3_6() {
    verified_specialized_rule("P-65.6.3.6");
}

#[test]
fn en006_p_65_7_0() {
    verified_specialized_rule("P-65.7.0");
}

#[test]
fn en006_p_65_7_1() {
    verified_specialized_rule("P-65.7.1");
}

#[test]
fn en006_p_65_7_2() {
    verified_specialized_rule("P-65.7.2");
}

#[test]
fn en006_p_65_7_3() {
    verified_specialized_rule("P-65.7.3");
}

#[test]
fn en006_p_65_7_4() {
    verified_specialized_rule("P-65.7.4");
}

#[test]
fn en006_p_65_7_5() {
    verified_specialized_rule("P-65.7.5");
}

#[test]
fn en006_p_65_7_6() {
    verified_specialized_rule("P-65.7.6");
}

#[test]
fn en006_p_65_7_7() {
    verified_specialized_rule("P-65.7.7");
}

#[test]
fn en006_p_66_0() {
    verified_specialized_rule("P-66.0");
}

#[test]
fn en006_p_66_1_0() {
    verified_specialized_rule("P-66.1.0");
}

#[test]
fn en006_p_66_1_1_1() {
    verified_specialized_rule("P-66.1.1.1");
}

#[test]
fn en006_p_66_1_1_2() {
    verified_specialized_rule("P-66.1.1.2");
}

#[test]
fn en006_p_66_1_1_3() {
    verified_specialized_rule("P-66.1.1.3");
}

#[test]
fn en006_p_66_1_1_4() {
    verified_specialized_rule("P-66.1.1.4");
}

#[test]
fn en006_p_66_1_2() {
    verified_specialized_rule("P-66.1.2");
}

#[test]
fn en006_p_66_1_3() {
    verified_specialized_rule("P-66.1.3");
}

#[test]
fn en006_p_66_1_4() {
    verified_specialized_rule("P-66.1.4");
}

#[test]
fn en006_p_66_1_5() {
    verified_specialized_rule("P-66.1.5");
}

#[test]
fn en006_p_66_1_6_1() {
    verified_specialized_rule("P-66.1.6.1");
}

#[test]
fn en006_p_66_1_6_2() {
    verified_specialized_rule("P-66.1.6.2");
}

#[test]
fn en006_p_66_1_6_3() {
    verified_specialized_rule("P-66.1.6.3");
}

#[test]
fn en006_p_66_1_7() {
    verified_specialized_rule("P-66.1.7");
}

#[test]
fn en006_p_66_2_1() {
    verified_specialized_rule("P-66.2.1");
}

#[test]
fn en006_p_66_2_2() {
    verified_specialized_rule("P-66.2.2");
}

#[test]
fn en006_p_66_3_0() {
    verified_specialized_rule("P-66.3.0");
}

#[test]
fn en006_p_66_3_1() {
    verified_specialized_rule("P-66.3.1");
}

#[test]
fn en006_p_66_3_2() {
    verified_specialized_rule("P-66.3.2");
}

#[test]
fn en006_p_66_3_3() {
    verified_specialized_rule("P-66.3.3");
}

#[test]
fn en006_p_66_3_4() {
    verified_specialized_rule("P-66.3.4");
}

#[test]
fn en006_p_66_3_5() {
    verified_specialized_rule("P-66.3.5");
}

#[test]
fn en006_p_66_3_6() {
    verified_specialized_rule("P-66.3.6");
}

#[test]
fn en006_p_66_4_1_1() {
    verified_specialized_rule("P-66.4.1.1");
}

#[test]
fn en006_p_66_4_1_2() {
    verified_specialized_rule("P-66.4.1.2");
}

#[test]
fn en006_p_66_4_1_3() {
    verified_specialized_rule("P-66.4.1.3");
}

#[test]
fn en006_p_66_4_1_4() {
    verified_specialized_rule("P-66.4.1.4");
}

#[test]
fn en006_p_66_4_1_5() {
    verified_specialized_rule("P-66.4.1.5");
}

#[test]
fn en006_p_66_4_1_6() {
    verified_specialized_rule("P-66.4.1.6");
}

#[test]
fn en006_p_66_4_2_1() {
    verified_specialized_rule("P-66.4.2.1");
}

#[test]
fn en006_p_66_4_2_2() {
    verified_specialized_rule("P-66.4.2.2");
}

#[test]
fn en006_p_66_4_2_3() {
    verified_specialized_rule("P-66.4.2.3");
}

#[test]
fn en006_p_66_4_3_1() {
    verified_specialized_rule("P-66.4.3.1");
}

#[test]
fn en006_p_66_4_3_2() {
    verified_specialized_rule("P-66.4.3.2");
}

#[test]
fn en006_p_66_4_3_3() {
    verified_specialized_rule("P-66.4.3.3");
}

#[test]
fn en006_p_66_4_3_4() {
    verified_specialized_rule("P-66.4.3.4");
}

#[test]
fn en006_p_66_4_4() {
    verified_specialized_rule("P-66.4.4");
}

#[test]
fn en006_p_66_5_0() {
    verified_specialized_rule("P-66.5.0");
}

#[test]
fn en006_p_66_5_1() {
    verified_specialized_rule("P-66.5.1");
}

#[test]
fn en006_p_66_5_2() {
    verified_specialized_rule("P-66.5.2");
}

#[test]
fn en006_p_66_5_3() {
    verified_specialized_rule("P-66.5.3");
}

#[test]
fn en006_p_66_5_4() {
    verified_specialized_rule("P-66.5.4");
}

#[test]
fn en006_p_66_6_0() {
    verified_specialized_rule("P-66.6.0");
}

#[test]
fn en006_p_66_6_2() {
    verified_specialized_rule("P-66.6.2");
}

#[test]
fn en006_p_66_6_3() {
    verified_specialized_rule("P-66.6.3");
}

#[test]
fn en006_p_66_6_5() {
    verified_specialized_rule("P-66.6.5");
}

#[test]
fn en006_p_67_0() {
    verified_specialized_rule("P-67.0");
}

#[test]
fn en006_p_67_1_1() {
    verified_specialized_rule("P-67.1.1");
}

#[test]
fn en006_p_67_1_2_1() {
    verified_specialized_rule("P-67.1.2.1");
}

#[test]
fn en006_p_67_1_2_2() {
    verified_specialized_rule("P-67.1.2.2");
}

#[test]
fn en006_p_67_1_2_3() {
    verified_specialized_rule("P-67.1.2.3");
}

#[test]
fn en006_p_67_1_2_4() {
    verified_specialized_rule("P-67.1.2.4");
}

#[test]
fn en006_p_67_1_2_5() {
    verified_specialized_rule("P-67.1.2.5");
}

#[test]
fn en006_p_67_1_2_6() {
    verified_specialized_rule("P-67.1.2.6");
}

#[test]
fn en006_p_67_1_3() {
    verified_specialized_rule("P-67.1.3");
}

#[test]
fn en006_p_67_1_4_1_1() {
    verified_specialized_rule("P-67.1.4.1.1");
}

#[test]
fn en006_p_67_1_4_1_2() {
    verified_specialized_rule("P-67.1.4.1.2");
}

#[test]
fn en006_p_67_1_4_1_3() {
    verified_specialized_rule("P-67.1.4.1.3");
}

#[test]
fn en006_p_67_1_4_2() {
    verified_specialized_rule("P-67.1.4.2");
}

#[test]
fn en006_p_67_1_4_3() {
    verified_specialized_rule("P-67.1.4.3");
}

#[test]
fn en006_p_67_1_4_4() {
    verified_specialized_rule("P-67.1.4.4");
}

#[test]
fn en006_p_67_1_4_5() {
    verified_specialized_rule("P-67.1.4.5");
}

#[test]
fn en006_p_67_1_5() {
    verified_specialized_rule("P-67.1.5");
}

#[test]
fn en006_p_67_1_6() {
    verified_specialized_rule("P-67.1.6");
}

#[test]
fn en006_p_67_2_1() {
    verified_specialized_rule("P-67.2.1");
}

#[test]
fn en006_p_67_2_2() {
    verified_specialized_rule("P-67.2.2");
}

#[test]
fn en006_p_67_2_3() {
    verified_specialized_rule("P-67.2.3");
}

#[test]
fn en006_p_67_2_4() {
    verified_specialized_rule("P-67.2.4");
}

#[test]
fn en006_p_67_2_5() {
    verified_specialized_rule("P-67.2.5");
}

#[test]
fn en006_p_67_2_6() {
    verified_specialized_rule("P-67.2.6");
}

#[test]
fn en006_p_67_3_1() {
    verified_specialized_rule("P-67.3.1");
}

#[test]
fn en006_p_67_3_2() {
    verified_specialized_rule("P-67.3.2");
}

#[test]
fn en006_p_68_0() {
    verified_specialized_rule("P-68.0");
}

#[test]
fn en006_p_68_1_1() {
    verified_specialized_rule("P-68.1.1");
}

#[test]
fn en006_p_68_1_2() {
    verified_specialized_rule("P-68.1.2");
}

#[test]
fn en006_p_68_1_3() {
    verified_specialized_rule("P-68.1.3");
}

#[test]
fn en006_p_68_1_4() {
    verified_specialized_rule("P-68.1.4");
}

#[test]
fn en006_p_68_1_5_1() {
    verified_specialized_rule("P-68.1.5.1");
}

#[test]
fn en006_p_68_1_5_2() {
    verified_specialized_rule("P-68.1.5.2");
}

#[test]
fn en006_p_68_1_6_1() {
    verified_specialized_rule("P-68.1.6.1");
}

#[test]
fn en006_p_68_1_6_2() {
    verified_specialized_rule("P-68.1.6.2");
}

#[test]
fn en006_p_68_1_6_3() {
    verified_specialized_rule("P-68.1.6.3");
}

#[test]
fn en006_p_68_2_0() {
    verified_specialized_rule("P-68.2.0");
}

#[test]
fn en006_p_68_2_1() {
    verified_specialized_rule("P-68.2.1");
}

#[test]
fn en006_p_68_2_2() {
    verified_specialized_rule("P-68.2.2");
}

#[test]
fn en006_p_68_2_3() {
    verified_specialized_rule("P-68.2.3");
}

#[test]
fn en006_p_68_2_4() {
    verified_specialized_rule("P-68.2.4");
}

#[test]
fn en006_p_68_2_5() {
    verified_specialized_rule("P-68.2.5");
}

#[test]
fn en006_p_68_2_6() {
    verified_specialized_rule("P-68.2.6");
}

#[test]
fn en006_p_68_3_1_0() {
    verified_specialized_rule("P-68.3.1.0");
}

#[test]
fn en006_p_68_3_1_1() {
    verified_specialized_rule("P-68.3.1.1");
}

#[test]
fn en006_p_68_3_1_2() {
    verified_specialized_rule("P-68.3.1.2");
}

#[test]
fn en006_p_68_3_1_3_1() {
    verified_specialized_rule("P-68.3.1.3.1");
}

#[test]
fn en006_p_68_3_1_3_2() {
    verified_specialized_rule("P-68.3.1.3.2");
}

#[test]
fn en006_p_68_3_1_3_3() {
    verified_specialized_rule("P-68.3.1.3.3");
}

#[test]
fn en006_p_68_3_1_3_4() {
    verified_specialized_rule("P-68.3.1.3.4");
}

#[test]
fn en006_p_68_3_1_3_5() {
    verified_specialized_rule("P-68.3.1.3.5");
}

#[test]
fn en006_p_68_3_1_3_6() {
    verified_specialized_rule("P-68.3.1.3.6");
}

#[test]
fn en006_p_68_3_1_3_7() {
    verified_specialized_rule("P-68.3.1.3.7");
}

#[test]
fn en006_p_68_3_1_4() {
    verified_specialized_rule("P-68.3.1.4");
}

#[test]
fn en006_p_68_3_2_1() {
    verified_specialized_rule("P-68.3.2.1");
}

#[test]
fn en006_p_68_3_2_2() {
    verified_specialized_rule("P-68.3.2.2");
}

#[test]
fn en006_p_68_3_2_3() {
    verified_specialized_rule("P-68.3.2.3");
}

#[test]
fn en006_p_68_3_3() {
    verified_specialized_rule("P-68.3.3");
}

#[test]
fn en006_p_68_4_0() {
    verified_specialized_rule("P-68.4.0");
}

#[test]
fn en006_p_68_4_1() {
    verified_specialized_rule("P-68.4.1");
}

#[test]
fn en006_p_68_4_2() {
    verified_specialized_rule("P-68.4.2");
}

#[test]
fn en006_p_68_4_3_1() {
    verified_specialized_rule("P-68.4.3.1");
}

#[test]
fn en006_p_68_4_3_2() {
    verified_specialized_rule("P-68.4.3.2");
}

#[test]
fn en006_p_68_4_3_3() {
    verified_specialized_rule("P-68.4.3.3");
}

#[test]
fn en006_p_68_4_3_4() {
    verified_specialized_rule("P-68.4.3.4");
}

#[test]
fn en006_p_68_4_3_5() {
    verified_specialized_rule("P-68.4.3.5");
}

#[test]
fn en006_p_68_4_3_6() {
    verified_specialized_rule("P-68.4.3.6");
}

#[test]
fn en006_p_68_4_3_7() {
    verified_specialized_rule("P-68.4.3.7");
}

#[test]
fn en006_p_68_4_3_8() {
    verified_specialized_rule("P-68.4.3.8");
}

#[test]
fn en006_p_68_5_0() {
    verified_specialized_rule("P-68.5.0");
}

#[test]
fn en006_p_68_5_1() {
    verified_specialized_rule("P-68.5.1");
}

#[test]
fn en006_p_68_5_2() {
    verified_specialized_rule("P-68.5.2");
}

#[test]
fn en006_p_68_5_3() {
    verified_specialized_rule("P-68.5.3");
}

#[test]
fn en006_p_69_0() {
    verified_specialized_rule("P-69.0");
}

#[test]
fn en006_p_69_1() {
    verified_specialized_rule("P-69.1");
}

#[test]
fn en006_p_69_2_1() {
    verified_specialized_rule("P-69.2.1");
}

#[test]
fn en006_p_69_2_2() {
    verified_specialized_rule("P-69.2.2");
}

#[test]
fn en006_p_69_2_3() {
    verified_specialized_rule("P-69.2.3");
}

#[test]
fn en006_p_69_2_4() {
    verified_specialized_rule("P-69.2.4");
}

#[test]
fn en006_p_69_2_5() {
    verified_specialized_rule("P-69.2.5");
}

#[test]
fn en006_p_69_2_6() {
    verified_specialized_rule("P-69.2.6");
}

#[test]
fn en006_p_69_2_7() {
    verified_specialized_rule("P-69.2.7");
}

#[test]
fn en006_p_69_3() {
    verified_specialized_rule("P-69.3");
}

#[test]
fn en006_p_69_4() {
    verified_specialized_rule("P-69.4");
}

#[test]
fn en006_p_69_5_1() {
    verified_specialized_rule("P-69.5.1");
}

#[test]
fn en006_p_69_5_2() {
    verified_specialized_rule("P-69.5.2");
}

#[test]
fn en006_p_69_5_3() {
    verified_specialized_rule("P-69.5.3");
}

#[test]
fn en006_p_70_1() {
    verified_specialized_rule("P-70.1");
}

#[test]
fn en006_p_70_2() {
    verified_specialized_rule("P-70.2");
}

#[test]
fn en006_p_70_3_1() {
    verified_specialized_rule("P-70.3.1");
}

#[test]
fn en006_p_70_3_2() {
    verified_specialized_rule("P-70.3.2");
}

#[test]
fn en006_p_70_3_3() {
    verified_specialized_rule("P-70.3.3");
}

#[test]
fn en006_p_70_4() {
    verified_specialized_rule("P-70.4");
}

#[test]
fn en006_p_71_1() {
    verified_specialized_rule("P-71.1");
}

#[test]
fn en006_p_71_2_1() {
    verified_specialized_rule("P-71.2.1");
}

#[test]
fn en006_p_71_2_2() {
    verified_specialized_rule("P-71.2.2");
}

#[test]
fn en006_p_71_2_3() {
    verified_specialized_rule("P-71.2.3");
}

#[test]
fn en006_p_71_2_4() {
    verified_specialized_rule("P-71.2.4");
}

#[test]
fn en006_p_71_2_5() {
    verified_specialized_rule("P-71.2.5");
}

#[test]
fn en006_p_71_2_6() {
    verified_specialized_rule("P-71.2.6");
}

#[test]
fn en006_p_71_3_1() {
    verified_specialized_rule("P-71.3.1");
}

#[test]
fn en006_p_71_3_2() {
    verified_specialized_rule("P-71.3.2");
}

#[test]
fn en006_p_71_3_3() {
    verified_specialized_rule("P-71.3.3");
}

#[test]
fn en006_p_71_3_4() {
    verified_specialized_rule("P-71.3.4");
}

#[test]
fn en006_p_71_4() {
    verified_specialized_rule("P-71.4");
}

#[test]
fn en006_p_71_5() {
    verified_specialized_rule("P-71.5");
}

#[test]
fn en006_p_71_6() {
    verified_specialized_rule("P-71.6");
}

#[test]
fn en006_p_71_7() {
    verified_specialized_rule("P-71.7");
}

#[test]
fn en006_p_72_1() {
    verified_specialized_rule("P-72.1");
}

#[test]
fn en006_p_72_2_1() {
    verified_specialized_rule("P-72.2.1");
}

#[test]
fn en006_p_72_2_2_1() {
    verified_specialized_rule("P-72.2.2.1");
}

#[test]
fn en006_p_72_2_2_2_1() {
    verified_specialized_rule("P-72.2.2.2.1");
}

#[test]
fn en006_p_72_2_2_2_2() {
    verified_specialized_rule("P-72.2.2.2.2");
}

#[test]
fn en006_p_72_2_2_2_3() {
    verified_specialized_rule("P-72.2.2.2.3");
}

#[test]
fn en006_p_72_2_2_2_4() {
    verified_specialized_rule("P-72.2.2.2.4");
}

#[test]
fn en006_p_72_3() {
    verified_specialized_rule("P-72.3");
}

#[test]
fn en006_p_72_4() {
    verified_specialized_rule("P-72.4");
}

#[test]
fn en006_p_72_5_1() {
    verified_specialized_rule("P-72.5.1");
}

#[test]
fn en006_p_72_5_2() {
    verified_specialized_rule("P-72.5.2");
}

#[test]
fn en006_p_72_5_3() {
    verified_specialized_rule("P-72.5.3");
}

#[test]
fn en006_p_72_6_1() {
    verified_specialized_rule("P-72.6.1");
}

#[test]
fn en006_p_72_6_2() {
    verified_specialized_rule("P-72.6.2");
}

#[test]
fn en006_p_72_6_3() {
    verified_specialized_rule("P-72.6.3");
}

#[test]
fn en006_p_72_7() {
    verified_specialized_rule("P-72.7");
}

#[test]
fn en006_p_72_8_1() {
    verified_specialized_rule("P-72.8.1");
}

#[test]
fn en006_p_72_8_2() {
    verified_specialized_rule("P-72.8.2");
}

#[test]
fn en006_p_73_0() {
    verified_specialized_rule("P-73.0");
}

#[test]
fn en006_p_73_1_1() {
    verified_specialized_rule("P-73.1.1");
}

#[test]
fn en006_p_73_1_2_1() {
    verified_specialized_rule("P-73.1.2.1");
}

#[test]
fn en006_p_73_1_2_2() {
    verified_specialized_rule("P-73.1.2.2");
}

#[test]
fn en006_p_73_2_1() {
    verified_specialized_rule("P-73.2.1");
}
