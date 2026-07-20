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
fn evidence_v2_p_65_6_3_3_7() {
    verified("en.iupac2013.p-65.6.3.3.7", "P-65.6.3.3.7");
    let topic = classify_specialized_rule_topic("P-65.6.3.3.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.3.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_4() {
    verified("en.iupac2013.p-65.6.3.4", "P-65.6.3.4");
    let topic = classify_specialized_rule_topic("P-65.6.3.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_5() {
    verified("en.iupac2013.p-65.6.3.5", "P-65.6.3.5");
    let topic = classify_specialized_rule_topic("P-65.6.3.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::AcidDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_6_3_6() {
    verified("en.iupac2013.p-65.6.3.6", "P-65.6.3.6");
    let topic = classify_specialized_rule_topic("P-65.6.3.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.6.3.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_7_0() {
    verified("en.iupac2013.p-65.7.0", "P-65.7.0");
    let topic = classify_specialized_rule_topic("P-65.7.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-65.7.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_7_1() {
    verified("en.iupac2013.p-65.7.1", "P-65.7.1");
    let topic = classify_specialized_rule_topic("P-65.7.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.7.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_7_2() {
    verified("en.iupac2013.p-65.7.2", "P-65.7.2");
    let topic = classify_specialized_rule_topic("P-65.7.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.7.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_7_3() {
    verified("en.iupac2013.p-65.7.3", "P-65.7.3");
    let topic = classify_specialized_rule_topic("P-65.7.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-65.7.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_7_4() {
    verified("en.iupac2013.p-65.7.4", "P-65.7.4");
    let topic = classify_specialized_rule_topic("P-65.7.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-65.7.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_7_5() {
    verified("en.iupac2013.p-65.7.5", "P-65.7.5");
    let topic = classify_specialized_rule_topic("P-65.7.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::ChalcogenDerivative);
    assert!(classify_specialized_rule_topic("P-65.7.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_7_6() {
    verified("en.iupac2013.p-65.7.6", "P-65.7.6");
    let topic = classify_specialized_rule_topic("P-65.7.6").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.7.6-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_65_7_7() {
    verified("en.iupac2013.p-65.7.7", "P-65.7.7");
    let topic = classify_specialized_rule_topic("P-65.7.7").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::CarbonylDerivative);
    assert!(classify_specialized_rule_topic("P-65.7.7-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_0() {
    verified("en.iupac2013.p-66.0", "P-66.0");
    let topic = classify_specialized_rule_topic("P-66.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-66.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_0() {
    verified("en.iupac2013.p-66.1.0", "P-66.1.0");
    let topic = classify_specialized_rule_topic("P-66.1.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::FamilyIntroduction);
    assert!(classify_specialized_rule_topic("P-66.1.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_1_1() {
    verified("en.iupac2013.p-66.1.1.1", "P-66.1.1.1");
    let topic = classify_specialized_rule_topic("P-66.1.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_1_2() {
    verified("en.iupac2013.p-66.1.1.2", "P-66.1.1.2");
    let topic = classify_specialized_rule_topic("P-66.1.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_1_3() {
    verified("en.iupac2013.p-66.1.1.3", "P-66.1.1.3");
    let topic = classify_specialized_rule_topic("P-66.1.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.1.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_1_4() {
    verified("en.iupac2013.p-66.1.1.4", "P-66.1.1.4");
    let topic = classify_specialized_rule_topic("P-66.1.1.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.1.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_2() {
    verified("en.iupac2013.p-66.1.2", "P-66.1.2");
    let topic = classify_specialized_rule_topic("P-66.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_66_1_3() {
    verified("en.iupac2013.p-66.1.3", "P-66.1.3");
    let topic = classify_specialized_rule_topic("P-66.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::NitrogenDerivative);
    assert!(classify_specialized_rule_topic("P-66.1.3-invalid-boundary").is_err());
}
