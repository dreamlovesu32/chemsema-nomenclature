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
fn evidence_v2_p_66_1_4() {
    verified("en.iupac2013.p-66.1.4", "P-66.1.4");
    let topic = classify_specialized_rule_topic("P-66.1.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_5() {
    verified("en.iupac2013.p-66.1.5", "P-66.1.5");
    let topic = classify_specialized_rule_topic("P-66.1.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_6_1() {
    verified("en.iupac2013.p-66.1.6.1", "P-66.1.6.1");
    let topic = classify_specialized_rule_topic("P-66.1.6.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.6.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_6_2() {
    verified("en.iupac2013.p-66.1.6.2", "P-66.1.6.2");
    let topic = classify_specialized_rule_topic("P-66.1.6.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.6.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_6_3() {
    verified("en.iupac2013.p-66.1.6.3", "P-66.1.6.3");
    let topic = classify_specialized_rule_topic("P-66.1.6.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.6.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_7() {
    verified("en.iupac2013.p-66.1.7", "P-66.1.7");
    let topic = classify_specialized_rule_topic("P-66.1.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_2_1() {
    verified("en.iupac2013.p-66.2.1", "P-66.2.1");
    let topic = classify_specialized_rule_topic("P-66.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_2_2() {
    verified("en.iupac2013.p-66.2.2", "P-66.2.2");
    let topic = classify_specialized_rule_topic("P-66.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_3_0() {
    verified("en.iupac2013.p-66.3.0", "P-66.3.0");
    let topic = classify_specialized_rule_topic("P-66.3.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-66.3.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_3_1() {
    verified("en.iupac2013.p-66.3.1", "P-66.3.1");
    let topic = classify_specialized_rule_topic("P-66.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_3_2() {
    verified("en.iupac2013.p-66.3.2", "P-66.3.2");
    let topic = classify_specialized_rule_topic("P-66.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_3_3() {
    verified("en.iupac2013.p-66.3.3", "P-66.3.3");
    let topic = classify_specialized_rule_topic("P-66.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_3_4() {
    verified("en.iupac2013.p-66.3.4", "P-66.3.4");
    let topic = classify_specialized_rule_topic("P-66.3.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.3.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_3_5() {
    verified("en.iupac2013.p-66.3.5", "P-66.3.5");
    let topic = classify_specialized_rule_topic("P-66.3.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.3.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_3_6() {
    verified("en.iupac2013.p-66.3.6", "P-66.3.6");
    let topic = classify_specialized_rule_topic("P-66.3.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.3.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_1_1() {
    verified("en.iupac2013.p-66.4.1.1", "P-66.4.1.1");
    let topic = classify_specialized_rule_topic("P-66.4.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_1_2() {
    verified("en.iupac2013.p-66.4.1.2", "P-66.4.1.2");
    let topic = classify_specialized_rule_topic("P-66.4.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_1_3() {
    verified("en.iupac2013.p-66.4.1.3", "P-66.4.1.3");
    let topic = classify_specialized_rule_topic("P-66.4.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.1.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_1_4() {
    verified("en.iupac2013.p-66.4.1.4", "P-66.4.1.4");
    let topic = classify_specialized_rule_topic("P-66.4.1.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.1.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_1_5() {
    verified("en.iupac2013.p-66.4.1.5", "P-66.4.1.5");
    let topic = classify_specialized_rule_topic("P-66.4.1.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.1.5-invalid-boundary").is_err());
}
