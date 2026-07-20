use chemsema_nomenclature::english::specialized::{
    SpecializedRuleTopic, classify_specialized_rule_topic,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

#[test]
fn evidence_v2_p_65_2_3() {
    verified("en.iupac2013.p-65.2.3", "P-65.2.3");
    let topic = classify_specialized_rule_topic("P-65.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_3_0() {
    verified("en.iupac2013.p-65.3.0", "P-65.3.0");
    let topic = classify_specialized_rule_topic("P-65.3.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-65.3.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_3_1() {
    verified("en.iupac2013.p-65.3.1", "P-65.3.1");
    let topic = classify_specialized_rule_topic("P-65.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_3_2() {
    verified("en.iupac2013.p-65.3.2", "P-65.3.2");
    let topic = classify_specialized_rule_topic("P-65.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_3_3() {
    verified("en.iupac2013.p-65.3.3", "P-65.3.3");
    let topic = classify_specialized_rule_topic("P-65.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_4_1() {
    verified("en.iupac2013.p-65.4.1", "P-65.4.1");
    let topic = classify_specialized_rule_topic("P-65.4.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-65.4.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_5_1() {
    verified("en.iupac2013.p-65.5.1", "P-65.5.1");
    let topic = classify_specialized_rule_topic("P-65.5.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.5.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_5_2() {
    verified("en.iupac2013.p-65.5.2", "P-65.5.2");
    let topic = classify_specialized_rule_topic("P-65.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_5_3() {
    verified("en.iupac2013.p-65.5.3", "P-65.5.3");
    let topic = classify_specialized_rule_topic("P-65.5.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.5.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_5_4() {
    verified("en.iupac2013.p-65.5.4", "P-65.5.4");
    let topic = classify_specialized_rule_topic("P-65.5.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.5.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_1() {
    verified("en.iupac2013.p-65.6.1", "P-65.6.1");
    let topic = classify_specialized_rule_topic("P-65.6.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-65.6.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_2() {
    verified("en.iupac2013.p-65.6.2", "P-65.6.2");
    let topic = classify_specialized_rule_topic("P-65.6.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_1() {
    verified("en.iupac2013.p-65.6.3.1", "P-65.6.3.1");
    let topic = classify_specialized_rule_topic("P-65.6.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-65.6.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_2() {
    verified("en.iupac2013.p-65.6.3.2", "P-65.6.3.2");
    let topic = classify_specialized_rule_topic("P-65.6.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-65.6.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_3_1() {
    verified("en.iupac2013.p-65.6.3.3.1", "P-65.6.3.3.1");
    let topic = classify_specialized_rule_topic("P-65.6.3.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_3_2() {
    verified("en.iupac2013.p-65.6.3.3.2", "P-65.6.3.3.2");
    let topic = classify_specialized_rule_topic("P-65.6.3.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_3_3() {
    verified("en.iupac2013.p-65.6.3.3.3", "P-65.6.3.3.3");
    let topic = classify_specialized_rule_topic("P-65.6.3.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_3_4() {
    verified("en.iupac2013.p-65.6.3.3.4", "P-65.6.3.3.4");
    let topic = classify_specialized_rule_topic("P-65.6.3.3.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.3.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_3_5() {
    verified("en.iupac2013.p-65.6.3.3.5", "P-65.6.3.3.5");
    let topic = classify_specialized_rule_topic("P-65.6.3.3.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.3.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_3_6() {
    verified("en.iupac2013.p-65.6.3.3.6", "P-65.6.3.3.6");
    let topic = classify_specialized_rule_topic("P-65.6.3.3.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.3.6-invalid-boundary").is_err());
}
