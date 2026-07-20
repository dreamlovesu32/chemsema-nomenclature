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

fn implemented(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Implemented);
    assert_eq!(record.direction, RuleDirection::Both);
}

#[test]
fn evidence_v2_p_63_5() {
    implemented("en.iupac2013.p-63.5", "P-63.5");
    let topic = classify_specialized_rule_topic("P-63.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-63.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_63_6() {
    implemented("en.iupac2013.p-63.6", "P-63.6");
    let topic = classify_specialized_rule_topic("P-63.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-63.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_63_7() {
    implemented("en.iupac2013.p-63.7", "P-63.7");
    let topic = classify_specialized_rule_topic("P-63.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::SpecializedRule);
    assert!(classify_specialized_rule_topic("P-63.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_63_8_1() {
    implemented("en.iupac2013.p-63.8.1", "P-63.8.1");
    let topic = classify_specialized_rule_topic("P-63.8.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-63.8.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_63_8_2() {
    implemented("en.iupac2013.p-63.8.2", "P-63.8.2");
    let topic = classify_specialized_rule_topic("P-63.8.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-63.8.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_63_8_3() {
    implemented("en.iupac2013.p-63.8.3", "P-63.8.3");
    let topic = classify_specialized_rule_topic("P-63.8.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-63.8.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_0() {
    verified("en.iupac2013.p-64.0", "P-64.0");
    let topic = classify_specialized_rule_topic("P-64.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-64.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_1_2() {
    verified("en.iupac2013.p-64.1.2", "P-64.1.2");
    let topic = classify_specialized_rule_topic("P-64.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_2_2_2() {
    verified("en.iupac2013.p-64.2.2.2", "P-64.2.2.2");
    let topic = classify_specialized_rule_topic("P-64.2.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.2.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_2_2_3() {
    verified("en.iupac2013.p-64.2.2.3", "P-64.2.2.3");
    let topic = classify_specialized_rule_topic("P-64.2.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::SeniorityOrNumbering);
    assert!(classify_specialized_rule_topic("P-64.2.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_2_2_4() {
    verified("en.iupac2013.p-64.2.2.4", "P-64.2.2.4");
    let topic = classify_specialized_rule_topic("P-64.2.2.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::SpecializedRule);
    assert!(classify_specialized_rule_topic("P-64.2.2.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_3_1() {
    verified("en.iupac2013.p-64.3.1", "P-64.3.1");
    let topic = classify_specialized_rule_topic("P-64.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_3_2() {
    verified("en.iupac2013.p-64.3.2", "P-64.3.2");
    let topic = classify_specialized_rule_topic("P-64.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_4_1() {
    verified("en.iupac2013.p-64.4.1", "P-64.4.1");
    let topic = classify_specialized_rule_topic("P-64.4.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.4.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_4_2() {
    verified("en.iupac2013.p-64.4.2", "P-64.4.2");
    let topic = classify_specialized_rule_topic("P-64.4.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.4.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_5_2() {
    verified("en.iupac2013.p-64.5.2", "P-64.5.2");
    let topic = classify_specialized_rule_topic("P-64.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_6_1() {
    verified("en.iupac2013.p-64.6.1", "P-64.6.1");
    let topic = classify_specialized_rule_topic("P-64.6.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-64.6.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_6_2() {
    verified("en.iupac2013.p-64.6.2", "P-64.6.2");
    let topic = classify_specialized_rule_topic("P-64.6.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::SeniorityOrNumbering);
    assert!(classify_specialized_rule_topic("P-64.6.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_7_2() {
    verified("en.iupac2013.p-64.7.2", "P-64.7.2");
    let topic = classify_specialized_rule_topic("P-64.7.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.7.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_64_7_3() {
    verified("en.iupac2013.p-64.7.3", "P-64.7.3");
    let topic = classify_specialized_rule_topic("P-64.7.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-64.7.3-invalid-boundary").is_err());
}
