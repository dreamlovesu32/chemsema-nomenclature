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
fn evidence_v2_p_71_3_3() {
    verified("en.iupac2013.p-71.3.3", "P-71.3.3");
    let topic = classify_specialized_rule_topic("P-71.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-71.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_3_4() {
    verified("en.iupac2013.p-71.3.4", "P-71.3.4");
    let topic = classify_specialized_rule_topic("P-71.3.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.3.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_4() {
    verified("en.iupac2013.p-71.4", "P-71.4");
    let topic = classify_specialized_rule_topic("P-71.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_5() {
    verified("en.iupac2013.p-71.5", "P-71.5");
    let topic = classify_specialized_rule_topic("P-71.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_6() {
    verified("en.iupac2013.p-71.6", "P-71.6");
    let topic = classify_specialized_rule_topic("P-71.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-71.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_71_7() {
    verified("en.iupac2013.p-71.7", "P-71.7");
    let topic = classify_specialized_rule_topic("P-71.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-71.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_1() {
    verified("en.iupac2013.p-72.1", "P-72.1");
    let topic = classify_specialized_rule_topic("P-72.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_2_1() {
    verified("en.iupac2013.p-72.2.1", "P-72.2.1");
    let topic = classify_specialized_rule_topic("P-72.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_2_2_1() {
    verified("en.iupac2013.p-72.2.2.1", "P-72.2.2.1");
    let topic = classify_specialized_rule_topic("P-72.2.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.2.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_2_2_2_1() {
    verified("en.iupac2013.p-72.2.2.2.1", "P-72.2.2.2.1");
    let topic = classify_specialized_rule_topic("P-72.2.2.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.2.2.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_2_2_2_2() {
    verified("en.iupac2013.p-72.2.2.2.2", "P-72.2.2.2.2");
    let topic = classify_specialized_rule_topic("P-72.2.2.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.2.2.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_2_2_2_3() {
    verified("en.iupac2013.p-72.2.2.2.3", "P-72.2.2.2.3");
    let topic = classify_specialized_rule_topic("P-72.2.2.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.2.2.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_2_2_2_4() {
    verified("en.iupac2013.p-72.2.2.2.4", "P-72.2.2.2.4");
    let topic = classify_specialized_rule_topic("P-72.2.2.2.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.2.2.2.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_3() {
    verified("en.iupac2013.p-72.3", "P-72.3");
    let topic = classify_specialized_rule_topic("P-72.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_4() {
    verified("en.iupac2013.p-72.4", "P-72.4");
    let topic = classify_specialized_rule_topic("P-72.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_5_1() {
    verified("en.iupac2013.p-72.5.1", "P-72.5.1");
    let topic = classify_specialized_rule_topic("P-72.5.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.5.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_5_2() {
    verified("en.iupac2013.p-72.5.2", "P-72.5.2");
    let topic = classify_specialized_rule_topic("P-72.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_5_3() {
    verified("en.iupac2013.p-72.5.3", "P-72.5.3");
    let topic = classify_specialized_rule_topic("P-72.5.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.5.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_6_1() {
    verified("en.iupac2013.p-72.6.1", "P-72.6.1");
    let topic = classify_specialized_rule_topic("P-72.6.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.6.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_72_6_2() {
    verified("en.iupac2013.p-72.6.2", "P-72.6.2");
    let topic = classify_specialized_rule_topic("P-72.6.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-72.6.2-invalid-boundary").is_err());
}
