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
fn evidence_v2_p_68_2_6() {
    verified("en.iupac2013.p-68.2.6", "P-68.2.6");
    let topic = classify_specialized_rule_topic("P-68.2.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.2.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_0() {
    verified("en.iupac2013.p-68.3.1.0", "P-68.3.1.0");
    let topic = classify_specialized_rule_topic("P-68.3.1.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_1() {
    verified("en.iupac2013.p-68.3.1.1", "P-68.3.1.1");
    let topic = classify_specialized_rule_topic("P-68.3.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_2() {
    verified("en.iupac2013.p-68.3.1.2", "P-68.3.1.2");
    let topic = classify_specialized_rule_topic("P-68.3.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.3.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_3_1() {
    verified("en.iupac2013.p-68.3.1.3.1", "P-68.3.1.3.1");
    let topic = classify_specialized_rule_topic("P-68.3.1.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_3_2() {
    verified("en.iupac2013.p-68.3.1.3.2", "P-68.3.1.3.2");
    let topic = classify_specialized_rule_topic("P-68.3.1.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_3_3() {
    verified("en.iupac2013.p-68.3.1.3.3", "P-68.3.1.3.3");
    let topic = classify_specialized_rule_topic("P-68.3.1.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_3_4() {
    verified("en.iupac2013.p-68.3.1.3.4", "P-68.3.1.3.4");
    let topic = classify_specialized_rule_topic("P-68.3.1.3.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.3.1.3.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_3_5() {
    verified("en.iupac2013.p-68.3.1.3.5", "P-68.3.1.3.5");
    let topic = classify_specialized_rule_topic("P-68.3.1.3.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.3.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_3_6() {
    verified("en.iupac2013.p-68.3.1.3.6", "P-68.3.1.3.6");
    let topic = classify_specialized_rule_topic("P-68.3.1.3.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.3.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_3_7() {
    verified("en.iupac2013.p-68.3.1.3.7", "P-68.3.1.3.7");
    let topic = classify_specialized_rule_topic("P-68.3.1.3.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.3.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_1_4() {
    verified("en.iupac2013.p-68.3.1.4", "P-68.3.1.4");
    let topic = classify_specialized_rule_topic("P-68.3.1.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.1.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_2_1() {
    verified("en.iupac2013.p-68.3.2.1", "P-68.3.2.1");
    let topic = classify_specialized_rule_topic("P-68.3.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_2_2() {
    verified("en.iupac2013.p-68.3.2.2", "P-68.3.2.2");
    let topic = classify_specialized_rule_topic("P-68.3.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.3.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_2_3() {
    verified("en.iupac2013.p-68.3.2.3", "P-68.3.2.3");
    let topic = classify_specialized_rule_topic("P-68.3.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_3_3() {
    verified("en.iupac2013.p-68.3.3", "P-68.3.3");
    let topic = classify_specialized_rule_topic("P-68.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_0() {
    verified("en.iupac2013.p-68.4.0", "P-68.4.0");
    let topic = classify_specialized_rule_topic("P-68.4.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.4.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_1() {
    verified("en.iupac2013.p-68.4.1", "P-68.4.1");
    let topic = classify_specialized_rule_topic("P-68.4.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.4.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_2() {
    verified("en.iupac2013.p-68.4.2", "P-68.4.2");
    let topic = classify_specialized_rule_topic("P-68.4.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.4.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_3_1() {
    verified("en.iupac2013.p-68.4.3.1", "P-68.4.3.1");
    let topic = classify_specialized_rule_topic("P-68.4.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.4.3.1-invalid-boundary").is_err());
}
