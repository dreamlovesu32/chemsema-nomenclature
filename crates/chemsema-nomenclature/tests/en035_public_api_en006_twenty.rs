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
fn evidence_v2_p_64_8() {
    verified("en.iupac2013.p-64.8", "P-64.8");
    let topic = classify_specialized_rule_topic("P-64.8").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.8-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_0() {
    verified("en.iupac2013.p-65.0", "P-65.0");
    let topic = classify_specialized_rule_topic("P-65.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-65.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_2_2() {
    verified("en.iupac2013.p-65.1.2.2", "P-65.1.2.2");
    let topic = classify_specialized_rule_topic("P-65.1.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_2_3() {
    verified("en.iupac2013.p-65.1.2.3", "P-65.1.2.3");
    let topic = classify_specialized_rule_topic("P-65.1.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::SeniorityOrNumbering);
    assert!(classify_specialized_rule_topic("P-65.1.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_3_1() {
    verified("en.iupac2013.p-65.1.3.1", "P-65.1.3.1");
    let topic = classify_specialized_rule_topic("P-65.1.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_3_2() {
    verified("en.iupac2013.p-65.1.3.2", "P-65.1.3.2");
    let topic = classify_specialized_rule_topic("P-65.1.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_3_3() {
    verified("en.iupac2013.p-65.1.3.3", "P-65.1.3.3");
    let topic = classify_specialized_rule_topic("P-65.1.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_4() {
    verified("en.iupac2013.p-65.1.4", "P-65.1.4");
    let topic = classify_specialized_rule_topic("P-65.1.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_5_1() {
    verified("en.iupac2013.p-65.1.5.1", "P-65.1.5.1");
    let topic = classify_specialized_rule_topic("P-65.1.5.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.5.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_5_2() {
    verified("en.iupac2013.p-65.1.5.2", "P-65.1.5.2");
    let topic = classify_specialized_rule_topic("P-65.1.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_5_3() {
    verified("en.iupac2013.p-65.1.5.3", "P-65.1.5.3");
    let topic = classify_specialized_rule_topic("P-65.1.5.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.5.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_6() {
    verified("en.iupac2013.p-65.1.6", "P-65.1.6");
    let topic = classify_specialized_rule_topic("P-65.1.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_7_1() {
    verified("en.iupac2013.p-65.1.7.1", "P-65.1.7.1");
    let topic = classify_specialized_rule_topic("P-65.1.7.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-65.1.7.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_7_2() {
    verified("en.iupac2013.p-65.1.7.2", "P-65.1.7.2");
    let topic = classify_specialized_rule_topic("P-65.1.7.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.7.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_7_3() {
    verified("en.iupac2013.p-65.1.7.3", "P-65.1.7.3");
    let topic = classify_specialized_rule_topic("P-65.1.7.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.7.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_7_4() {
    verified("en.iupac2013.p-65.1.7.4", "P-65.1.7.4");
    let topic = classify_specialized_rule_topic("P-65.1.7.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.7.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_7_5() {
    verified("en.iupac2013.p-65.1.7.5", "P-65.1.7.5");
    let topic = classify_specialized_rule_topic("P-65.1.7.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.7.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_1_8() {
    verified("en.iupac2013.p-65.1.8", "P-65.1.8");
    let topic = classify_specialized_rule_topic("P-65.1.8").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.1.8-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_2_1() {
    verified("en.iupac2013.p-65.2.1", "P-65.2.1");
    let topic = classify_specialized_rule_topic("P-65.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_2_2() {
    verified("en.iupac2013.p-65.2.2", "P-65.2.2");
    let topic = classify_specialized_rule_topic("P-65.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.2.2-invalid-boundary").is_err());
}
