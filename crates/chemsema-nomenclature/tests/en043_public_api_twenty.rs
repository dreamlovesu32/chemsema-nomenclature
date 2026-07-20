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
fn evidence_v2_p_68_4_3_2() {
    verified("en.iupac2013.p-68.4.3.2", "P-68.4.3.2");
    let topic = classify_specialized_rule_topic("P-68.4.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-68.4.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_3_3() {
    verified("en.iupac2013.p-68.4.3.3", "P-68.4.3.3");
    let topic = classify_specialized_rule_topic("P-68.4.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.4.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_3_4() {
    verified("en.iupac2013.p-68.4.3.4", "P-68.4.3.4");
    let topic = classify_specialized_rule_topic("P-68.4.3.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.4.3.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_3_5() {
    verified("en.iupac2013.p-68.4.3.5", "P-68.4.3.5");
    let topic = classify_specialized_rule_topic("P-68.4.3.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.4.3.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_3_6() {
    verified("en.iupac2013.p-68.4.3.6", "P-68.4.3.6");
    let topic = classify_specialized_rule_topic("P-68.4.3.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.4.3.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_3_7() {
    verified("en.iupac2013.p-68.4.3.7", "P-68.4.3.7");
    let topic = classify_specialized_rule_topic("P-68.4.3.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.4.3.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_4_3_8() {
    verified("en.iupac2013.p-68.4.3.8", "P-68.4.3.8");
    let topic = classify_specialized_rule_topic("P-68.4.3.8").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.4.3.8-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_5_0() {
    verified("en.iupac2013.p-68.5.0", "P-68.5.0");
    let topic = classify_specialized_rule_topic("P-68.5.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.5.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_5_1() {
    verified("en.iupac2013.p-68.5.1", "P-68.5.1");
    let topic = classify_specialized_rule_topic("P-68.5.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.5.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_5_2() {
    verified("en.iupac2013.p-68.5.2", "P-68.5.2");
    let topic = classify_specialized_rule_topic("P-68.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::MainGroupCompound);
    assert!(classify_specialized_rule_topic("P-68.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_68_5_3() {
    verified("en.iupac2013.p-68.5.3", "P-68.5.3");
    let topic = classify_specialized_rule_topic("P-68.5.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-68.5.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_0() {
    verified("en.iupac2013.p-69.0", "P-69.0");
    let topic = classify_specialized_rule_topic("P-69.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_1() {
    verified("en.iupac2013.p-69.1", "P-69.1");
    let topic = classify_specialized_rule_topic("P-69.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_2_1() {
    verified("en.iupac2013.p-69.2.1", "P-69.2.1");
    let topic = classify_specialized_rule_topic("P-69.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_2_2() {
    verified("en.iupac2013.p-69.2.2", "P-69.2.2");
    let topic = classify_specialized_rule_topic("P-69.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_2_3() {
    verified("en.iupac2013.p-69.2.3", "P-69.2.3");
    let topic = classify_specialized_rule_topic("P-69.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_2_4() {
    verified("en.iupac2013.p-69.2.4", "P-69.2.4");
    let topic = classify_specialized_rule_topic("P-69.2.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.2.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_2_5() {
    verified("en.iupac2013.p-69.2.5", "P-69.2.5");
    let topic = classify_specialized_rule_topic("P-69.2.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.2.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_2_6() {
    verified("en.iupac2013.p-69.2.6", "P-69.2.6");
    let topic = classify_specialized_rule_topic("P-69.2.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.2.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_2_7() {
    verified("en.iupac2013.p-69.2.7", "P-69.2.7");
    let topic = classify_specialized_rule_topic("P-69.2.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.2.7-invalid-boundary").is_err());
}
