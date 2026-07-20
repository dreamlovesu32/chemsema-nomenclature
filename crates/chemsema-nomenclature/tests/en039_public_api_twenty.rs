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
fn evidence_v2_p_66_4_1_6() {
    verified("en.iupac2013.p-66.4.1.6", "P-66.4.1.6");
    let topic = classify_specialized_rule_topic("P-66.4.1.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-66.4.1.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_2_1() {
    verified("en.iupac2013.p-66.4.2.1", "P-66.4.2.1");
    let topic = classify_specialized_rule_topic("P-66.4.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::SpecializedRule);
    assert!(classify_specialized_rule_topic("P-66.4.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_2_2() {
    verified("en.iupac2013.p-66.4.2.2", "P-66.4.2.2");
    let topic = classify_specialized_rule_topic("P-66.4.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_2_3() {
    verified("en.iupac2013.p-66.4.2.3", "P-66.4.2.3");
    let topic = classify_specialized_rule_topic("P-66.4.2.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::SpecializedRule);
    assert!(classify_specialized_rule_topic("P-66.4.2.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_3_1() {
    verified("en.iupac2013.p-66.4.3.1", "P-66.4.3.1");
    let topic = classify_specialized_rule_topic("P-66.4.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_3_2() {
    verified("en.iupac2013.p-66.4.3.2", "P-66.4.3.2");
    let topic = classify_specialized_rule_topic("P-66.4.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Cation);
    assert!(classify_specialized_rule_topic("P-66.4.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_3_3() {
    verified("en.iupac2013.p-66.4.3.3", "P-66.4.3.3");
    let topic = classify_specialized_rule_topic("P-66.4.3.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.3.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_3_4() {
    verified("en.iupac2013.p-66.4.3.4", "P-66.4.3.4");
    let topic = classify_specialized_rule_topic("P-66.4.3.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.4.3.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_4_4() {
    verified("en.iupac2013.p-66.4.4", "P-66.4.4");
    let topic = classify_specialized_rule_topic("P-66.4.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-66.4.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_5_0() {
    verified("en.iupac2013.p-66.5.0", "P-66.5.0");
    let topic = classify_specialized_rule_topic("P-66.5.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-66.5.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_5_1() {
    verified("en.iupac2013.p-66.5.1", "P-66.5.1");
    let topic = classify_specialized_rule_topic("P-66.5.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.5.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_5_2() {
    verified("en.iupac2013.p-66.5.2", "P-66.5.2");
    let topic = classify_specialized_rule_topic("P-66.5.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.5.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_5_3() {
    verified("en.iupac2013.p-66.5.3", "P-66.5.3");
    let topic = classify_specialized_rule_topic("P-66.5.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-66.5.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_5_4() {
    verified("en.iupac2013.p-66.5.4", "P-66.5.4");
    let topic = classify_specialized_rule_topic("P-66.5.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Anion);
    assert!(classify_specialized_rule_topic("P-66.5.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_6_0() {
    verified("en.iupac2013.p-66.6.0", "P-66.6.0");
    let topic = classify_specialized_rule_topic("P-66.6.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-66.6.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_6_2() {
    verified("en.iupac2013.p-66.6.2", "P-66.6.2");
    let topic = classify_specialized_rule_topic("P-66.6.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-66.6.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_6_3() {
    verified("en.iupac2013.p-66.6.3", "P-66.6.3");
    let topic = classify_specialized_rule_topic("P-66.6.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.6.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_6_5() {
    verified("en.iupac2013.p-66.6.5", "P-66.6.5");
    let topic = classify_specialized_rule_topic("P-66.6.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.6.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_0() {
    verified("en.iupac2013.p-67.0", "P-67.0");
    let topic = classify_specialized_rule_topic("P-67.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_67_1_1() {
    verified("en.iupac2013.p-67.1.1", "P-67.1.1");
    let topic = classify_specialized_rule_topic("P-67.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NoncarbonOxoacid);
    assert!(classify_specialized_rule_topic("P-67.1.1-invalid-boundary").is_err());
}
