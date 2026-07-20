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
fn evidence_v2_p_72_6_3() {
    verified("en.iupac2013.p-72.6.3", "P-72.6.3");
    let topic = classify_specialized_rule_topic("P-72.6.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.6.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_7() {
    verified("en.iupac2013.p-72.7", "P-72.7");
    let topic = classify_specialized_rule_topic("P-72.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_8_1() {
    verified("en.iupac2013.p-72.8.1", "P-72.8.1");
    let topic = classify_specialized_rule_topic("P-72.8.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.8.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_8_2() {
    verified("en.iupac2013.p-72.8.2", "P-72.8.2");
    let topic = classify_specialized_rule_topic("P-72.8.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.8.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_0() {
    verified("en.iupac2013.p-73.0", "P-73.0");
    let topic = classify_specialized_rule_topic("P-73.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_1_1() {
    verified("en.iupac2013.p-73.1.1", "P-73.1.1");
    let topic = classify_specialized_rule_topic("P-73.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_1_2_1() {
    verified("en.iupac2013.p-73.1.2.1", "P-73.1.2.1");
    let topic = classify_specialized_rule_topic("P-73.1.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.1.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_1_2_2() {
    verified("en.iupac2013.p-73.1.2.2", "P-73.1.2.2");
    let topic = classify_specialized_rule_topic("P-73.1.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.1.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_2_1() {
    verified("en.iupac2013.p-73.2.1", "P-73.2.1");
    let topic = classify_specialized_rule_topic("P-73.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_2_2_1() {
    verified("en.iupac2013.p-73.2.2.1", "P-73.2.2.1");
    let topic = classify_specialized_rule_topic("P-73.2.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.2.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_2_2_2() {
    verified("en.iupac2013.p-73.2.2.2", "P-73.2.2.2");
    let topic = classify_specialized_rule_topic("P-73.2.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.2.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_2_2_3() {
    verified("en.iupac2013.p-73.2.2.3", "P-73.2.2.3");
    let topic = classify_specialized_rule_topic("P-73.2.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.2.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_2_3() {
    verified("en.iupac2013.p-73.2.3", "P-73.2.3");
    let topic = classify_specialized_rule_topic("P-73.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_3_1() {
    verified("en.iupac2013.p-73.3.1", "P-73.3.1");
    let topic = classify_specialized_rule_topic("P-73.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_3_2() {
    verified("en.iupac2013.p-73.3.2", "P-73.3.2");
    let topic = classify_specialized_rule_topic("P-73.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_4() {
    verified("en.iupac2013.p-73.4", "P-73.4");
    let topic = classify_specialized_rule_topic("P-73.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_5_1() {
    verified("en.iupac2013.p-73.5.1", "P-73.5.1");
    let topic = classify_specialized_rule_topic("P-73.5.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.5.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_5_2() {
    verified("en.iupac2013.p-73.5.2", "P-73.5.2");
    let topic = classify_specialized_rule_topic("P-73.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_5_3() {
    verified("en.iupac2013.p-73.5.3", "P-73.5.3");
    let topic = classify_specialized_rule_topic("P-73.5.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.5.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_6() {
    verified("en.iupac2013.p-73.6", "P-73.6");
    let topic = classify_specialized_rule_topic("P-73.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.6-invalid-boundary").is_err());
}
