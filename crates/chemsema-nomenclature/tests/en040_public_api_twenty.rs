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
fn evidence_v2_p_67_1_2_1() {
    verified("en.iupac2013.p-67.1.2.1", "P-67.1.2.1");
    let topic = classify_specialized_rule_topic("P-67.1.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_2_2() {
    verified("en.iupac2013.p-67.1.2.2", "P-67.1.2.2");
    let topic = classify_specialized_rule_topic("P-67.1.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_2_3() {
    verified("en.iupac2013.p-67.1.2.3", "P-67.1.2.3");
    let topic = classify_specialized_rule_topic("P-67.1.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_2_4() {
    verified("en.iupac2013.p-67.1.2.4", "P-67.1.2.4");
    let topic = classify_specialized_rule_topic("P-67.1.2.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.2.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_2_5() {
    verified("en.iupac2013.p-67.1.2.5", "P-67.1.2.5");
    let topic = classify_specialized_rule_topic("P-67.1.2.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-67.1.2.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_2_6() {
    verified("en.iupac2013.p-67.1.2.6", "P-67.1.2.6");
    let topic = classify_specialized_rule_topic("P-67.1.2.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-67.1.2.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_3() {
    verified("en.iupac2013.p-67.1.3", "P-67.1.3");
    let topic = classify_specialized_rule_topic("P-67.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Salt);
    assert!(classify_specialized_rule_topic("P-67.1.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_4_1_1() {
    verified("en.iupac2013.p-67.1.4.1.1", "P-67.1.4.1.1");
    let topic = classify_specialized_rule_topic("P-67.1.4.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.4.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_4_1_2() {
    verified("en.iupac2013.p-67.1.4.1.2", "P-67.1.4.1.2");
    let topic = classify_specialized_rule_topic("P-67.1.4.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.4.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_4_1_3() {
    verified("en.iupac2013.p-67.1.4.1.3", "P-67.1.4.1.3");
    let topic = classify_specialized_rule_topic("P-67.1.4.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.4.1.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_4_2() {
    verified("en.iupac2013.p-67.1.4.2", "P-67.1.4.2");
    let topic = classify_specialized_rule_topic("P-67.1.4.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.4.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_4_3() {
    verified("en.iupac2013.p-67.1.4.3", "P-67.1.4.3");
    let topic = classify_specialized_rule_topic("P-67.1.4.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.4.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_4_4() {
    verified("en.iupac2013.p-67.1.4.4", "P-67.1.4.4");
    let topic = classify_specialized_rule_topic("P-67.1.4.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.4.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_4_5() {
    verified("en.iupac2013.p-67.1.4.5", "P-67.1.4.5");
    let topic = classify_specialized_rule_topic("P-67.1.4.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.4.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_5() {
    verified("en.iupac2013.p-67.1.5", "P-67.1.5");
    let topic = classify_specialized_rule_topic("P-67.1.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_6() {
    verified("en.iupac2013.p-67.1.6", "P-67.1.6");
    let topic = classify_specialized_rule_topic("P-67.1.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_2_1() {
    verified("en.iupac2013.p-67.2.1", "P-67.2.1");
    let topic = classify_specialized_rule_topic("P-67.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_2_2() {
    verified("en.iupac2013.p-67.2.2", "P-67.2.2");
    let topic = classify_specialized_rule_topic("P-67.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_2_3() {
    verified("en.iupac2013.p-67.2.3", "P-67.2.3");
    let topic = classify_specialized_rule_topic("P-67.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-67.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_2_4() {
    verified("en.iupac2013.p-67.2.4", "P-67.2.4");
    let topic = classify_specialized_rule_topic("P-67.2.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-67.2.4-invalid-boundary").is_err());
}
