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
fn evidence_v2_p_69_3() {
    verified("en.iupac2013.p-69.3", "P-69.3");
    let topic = classify_specialized_rule_topic("P-69.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_4() {
    verified("en.iupac2013.p-69.4", "P-69.4");
    let topic = classify_specialized_rule_topic("P-69.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_5_1() {
    verified("en.iupac2013.p-69.5.1", "P-69.5.1");
    let topic = classify_specialized_rule_topic("P-69.5.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-69.5.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_5_2() {
    verified("en.iupac2013.p-69.5.2", "P-69.5.2");
    let topic = classify_specialized_rule_topic("P-69.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_69_5_3() {
    verified("en.iupac2013.p-69.5.3", "P-69.5.3");
    let topic = classify_specialized_rule_topic("P-69.5.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Organometallic);
    assert!(classify_specialized_rule_topic("P-69.5.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_70_1() {
    verified("en.iupac2013.p-70.1", "P-70.1");
    let topic = classify_specialized_rule_topic("P-70.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-70.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_70_2() {
    verified("en.iupac2013.p-70.2", "P-70.2");
    let topic = classify_specialized_rule_topic("P-70.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-70.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_70_3_1() {
    verified("en.iupac2013.p-70.3.1", "P-70.3.1");
    let topic = classify_specialized_rule_topic("P-70.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-70.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_70_3_2() {
    verified("en.iupac2013.p-70.3.2", "P-70.3.2");
    let topic = classify_specialized_rule_topic("P-70.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-70.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_70_3_3() {
    verified("en.iupac2013.p-70.3.3", "P-70.3.3");
    let topic = classify_specialized_rule_topic("P-70.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-70.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_70_4() {
    verified("en.iupac2013.p-70.4", "P-70.4");
    let topic = classify_specialized_rule_topic("P-70.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-70.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_1() {
    verified("en.iupac2013.p-71.1", "P-71.1");
    let topic = classify_specialized_rule_topic("P-71.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_2_1() {
    verified("en.iupac2013.p-71.2.1", "P-71.2.1");
    let topic = classify_specialized_rule_topic("P-71.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_2_2() {
    verified("en.iupac2013.p-71.2.2", "P-71.2.2");
    let topic = classify_specialized_rule_topic("P-71.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_2_3() {
    verified("en.iupac2013.p-71.2.3", "P-71.2.3");
    let topic = classify_specialized_rule_topic("P-71.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_2_4() {
    verified("en.iupac2013.p-71.2.4", "P-71.2.4");
    let topic = classify_specialized_rule_topic("P-71.2.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.2.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_2_5() {
    verified("en.iupac2013.p-71.2.5", "P-71.2.5");
    let topic = classify_specialized_rule_topic("P-71.2.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.2.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_2_6() {
    verified("en.iupac2013.p-71.2.6", "P-71.2.6");
    let topic = classify_specialized_rule_topic("P-71.2.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.2.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_3_1() {
    verified("en.iupac2013.p-71.3.1", "P-71.3.1");
    let topic = classify_specialized_rule_topic("P-71.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_3_2() {
    verified("en.iupac2013.p-71.3.2", "P-71.3.2");
    let topic = classify_specialized_rule_topic("P-71.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-71.3.2-invalid-boundary").is_err());
}
