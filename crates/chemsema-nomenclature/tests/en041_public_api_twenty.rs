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
fn evidence_v2_p_67_2_5() {
    verified("en.iupac2013.p-67.2.5", "P-67.2.5");
    let topic = classify_specialized_rule_topic("P-67.2.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-67.2.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_2_6() {
    verified("en.iupac2013.p-67.2.6", "P-67.2.6");
    let topic = classify_specialized_rule_topic("P-67.2.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.2.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_3_1() {
    verified("en.iupac2013.p-67.3.1", "P-67.3.1");
    let topic = classify_specialized_rule_topic("P-67.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_3_2() {
    verified("en.iupac2013.p-67.3.2", "P-67.3.2");
    let topic = classify_specialized_rule_topic("P-67.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_0() {
    verified("en.iupac2013.p-68.0", "P-68.0");
    let topic = classify_specialized_rule_topic("P-68.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_1() {
    verified("en.iupac2013.p-68.1.1", "P-68.1.1");
    let topic = classify_specialized_rule_topic("P-68.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_2() {
    verified("en.iupac2013.p-68.1.2", "P-68.1.2");
    let topic = classify_specialized_rule_topic("P-68.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_3() {
    verified("en.iupac2013.p-68.1.3", "P-68.1.3");
    let topic = classify_specialized_rule_topic("P-68.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-68.1.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_4() {
    verified("en.iupac2013.p-68.1.4", "P-68.1.4");
    let topic = classify_specialized_rule_topic("P-68.1.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.1.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_5_1() {
    verified("en.iupac2013.p-68.1.5.1", "P-68.1.5.1");
    let topic = classify_specialized_rule_topic("P-68.1.5.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.1.5.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_5_2() {
    verified("en.iupac2013.p-68.1.5.2", "P-68.1.5.2");
    let topic = classify_specialized_rule_topic("P-68.1.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.1.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_6_1() {
    verified("en.iupac2013.p-68.1.6.1", "P-68.1.6.1");
    let topic = classify_specialized_rule_topic("P-68.1.6.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.1.6.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_6_2() {
    verified("en.iupac2013.p-68.1.6.2", "P-68.1.6.2");
    let topic = classify_specialized_rule_topic("P-68.1.6.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.1.6.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_1_6_3() {
    verified("en.iupac2013.p-68.1.6.3", "P-68.1.6.3");
    let topic = classify_specialized_rule_topic("P-68.1.6.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.1.6.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_2_0() {
    verified("en.iupac2013.p-68.2.0", "P-68.2.0");
    let topic = classify_specialized_rule_topic("P-68.2.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.2.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_2_1() {
    verified("en.iupac2013.p-68.2.1", "P-68.2.1");
    let topic = classify_specialized_rule_topic("P-68.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-68.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_2_2() {
    verified("en.iupac2013.p-68.2.2", "P-68.2.2");
    let topic = classify_specialized_rule_topic("P-68.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_2_3() {
    verified("en.iupac2013.p-68.2.3", "P-68.2.3");
    let topic = classify_specialized_rule_topic("P-68.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-68.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_2_4() {
    verified("en.iupac2013.p-68.2.4", "P-68.2.4");
    let topic = classify_specialized_rule_topic("P-68.2.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.2.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_2_5() {
    verified("en.iupac2013.p-68.2.5", "P-68.2.5");
    let topic = classify_specialized_rule_topic("P-68.2.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.2.5-invalid-boundary").is_err());
}
