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
fn evidence_v2_p_73_7() {
    verified("en.iupac2013.p-73.7", "P-73.7");
    let topic = classify_specialized_rule_topic("P-73.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_8_1() {
    verified("en.iupac2013.p-73.8.1", "P-73.8.1");
    let topic = classify_specialized_rule_topic("P-73.8.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.8.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_73_8_2() {
    verified("en.iupac2013.p-73.8.2", "P-73.8.2");
    let topic = classify_specialized_rule_topic("P-73.8.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-73.8.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_0() {
    verified("en.iupac2013.p-74.0", "P-74.0");
    let topic = classify_specialized_rule_topic("P-74.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_1_1() {
    verified("en.iupac2013.p-74.1.1", "P-74.1.1");
    let topic = classify_specialized_rule_topic("P-74.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_1_2() {
    verified("en.iupac2013.p-74.1.2", "P-74.1.2");
    let topic = classify_specialized_rule_topic("P-74.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_1_3() {
    verified("en.iupac2013.p-74.1.3", "P-74.1.3");
    let topic = classify_specialized_rule_topic("P-74.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.1.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_1_1() {
    verified("en.iupac2013.p-74.2.1.1", "P-74.2.1.1");
    let topic = classify_specialized_rule_topic("P-74.2.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_1_2() {
    verified("en.iupac2013.p-74.2.1.2", "P-74.2.1.2");
    let topic = classify_specialized_rule_topic("P-74.2.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_1_3() {
    verified("en.iupac2013.p-74.2.1.3", "P-74.2.1.3");
    let topic = classify_specialized_rule_topic("P-74.2.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.1.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_1_4() {
    verified("en.iupac2013.p-74.2.1.4", "P-74.2.1.4");
    let topic = classify_specialized_rule_topic("P-74.2.1.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.1.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_1_5() {
    verified("en.iupac2013.p-74.2.1.5", "P-74.2.1.5");
    let topic = classify_specialized_rule_topic("P-74.2.1.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.1.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_2_1() {
    verified("en.iupac2013.p-74.2.2.1", "P-74.2.2.1");
    let topic = classify_specialized_rule_topic("P-74.2.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_2_2() {
    verified("en.iupac2013.p-74.2.2.2", "P-74.2.2.2");
    let topic = classify_specialized_rule_topic("P-74.2.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_2_3() {
    verified("en.iupac2013.p-74.2.2.3", "P-74.2.2.3");
    let topic = classify_specialized_rule_topic("P-74.2.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_74_2_3() {
    verified("en.iupac2013.p-74.2.3", "P-74.2.3");
    let topic = classify_specialized_rule_topic("P-74.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Zwitterion);
    assert!(classify_specialized_rule_topic("P-74.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_75_1() {
    verified("en.iupac2013.p-75.1", "P-75.1");
    let topic = classify_specialized_rule_topic("P-75.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::RadicalIon);
    assert!(classify_specialized_rule_topic("P-75.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_75_2_1() {
    verified("en.iupac2013.p-75.2.1", "P-75.2.1");
    let topic = classify_specialized_rule_topic("P-75.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::RadicalIon);
    assert!(classify_specialized_rule_topic("P-75.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_75_2_2() {
    verified("en.iupac2013.p-75.2.2", "P-75.2.2");
    let topic = classify_specialized_rule_topic("P-75.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::RadicalIon);
    assert!(classify_specialized_rule_topic("P-75.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_75_2_3() {
    verified("en.iupac2013.p-75.2.3", "P-75.2.3");
    let topic = classify_specialized_rule_topic("P-75.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::RadicalIon);
    assert!(classify_specialized_rule_topic("P-75.2.3-invalid-boundary").is_err());
}
