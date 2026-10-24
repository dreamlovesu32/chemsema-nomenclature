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
fn evidence_v2_p_75_2_4() {
    let record = rule_record("en.iupac2013.p-75.2.4").unwrap();
    assert_eq!(record.source_section, "P-75.2.4");
    assert_eq!(record.status, RuleStatus::PartiallyImplemented);
    let topic = classify_specialized_rule_topic("P-75.2.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::RadicalIon);
    assert!(classify_specialized_rule_topic("P-75.2.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_75_3_1() {
    verified("en.iupac2013.p-75.3.1", "P-75.3.1");
    let topic = classify_specialized_rule_topic("P-75.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::RadicalIon);
    assert!(classify_specialized_rule_topic("P-75.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_75_3_2() {
    verified("en.iupac2013.p-75.3.2", "P-75.3.2");
    let topic = classify_specialized_rule_topic("P-75.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::RadicalIon);
    assert!(classify_specialized_rule_topic("P-75.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_75_4() {
    verified("en.iupac2013.p-75.4", "P-75.4");
    let topic = classify_specialized_rule_topic("P-75.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::RadicalIon);
    assert!(classify_specialized_rule_topic("P-75.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_76_1() {
    let record = rule_record("en.iupac2013.p-76.1").unwrap();
    assert_eq!(record.source_section, "P-76");
    assert_eq!(record.status, RuleStatus::PartiallyImplemented);
    assert_eq!(
        classify_specialized_rule_topic("P-76").unwrap(),
        SpecializedRuleTopic::Radical
    );
    let topic = classify_specialized_rule_topic("P-76.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Radical);
    assert!(classify_specialized_rule_topic("P-76.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_77_1_1() {
    verified("en.iupac2013.p-77.1.1", "P-77.1.1");
    let topic = classify_specialized_rule_topic("P-77.1.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Salt);
    assert!(classify_specialized_rule_topic("P-77.1.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_77_1_2() {
    verified("en.iupac2013.p-77.1.2", "P-77.1.2");
    let topic = classify_specialized_rule_topic("P-77.1.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Salt);
    assert!(classify_specialized_rule_topic("P-77.1.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_77_1_3() {
    // Original PDF841–843: traditional hydrohalide is General; the full
    // P77.1.3 methods/organic-acid exceptions remain incomplete.
    let record = rule_record("en.iupac2013.p-77.1.3").unwrap();
    assert_eq!(record.source_section, "P-77.1.3");
    assert_eq!(record.status, RuleStatus::PartiallyImplemented);
    let topic = classify_specialized_rule_topic("P-77.1.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Salt);
    assert!(classify_specialized_rule_topic("P-77.1.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_77_2_1() {
    verified("en.iupac2013.p-77.2.1", "P-77.2.1");
    let topic = classify_specialized_rule_topic("P-77.2.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Salt);
    assert!(classify_specialized_rule_topic("P-77.2.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_77_2_2() {
    verified("en.iupac2013.p-77.2.2", "P-77.2.2");
    let topic = classify_specialized_rule_topic("P-77.2.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Salt);
    assert!(classify_specialized_rule_topic("P-77.2.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_77_3_1() {
    verified("en.iupac2013.p-77.3.1", "P-77.3.1");
    let topic = classify_specialized_rule_topic("P-77.3.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Salt);
    assert!(classify_specialized_rule_topic("P-77.3.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_77_3_2() {
    verified("en.iupac2013.p-77.3.2", "P-77.3.2");
    let topic = classify_specialized_rule_topic("P-77.3.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Salt);
    assert!(classify_specialized_rule_topic("P-77.3.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_80() {
    verified("en.iupac2013.p-80", "P-80");
    let topic = classify_specialized_rule_topic("P-80").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Isotope);
    assert!(classify_specialized_rule_topic("P-80-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_81_1() {
    verified("en.iupac2013.p-81.1", "P-81.1");
    let topic = classify_specialized_rule_topic("P-81.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Isotope);
    assert!(classify_specialized_rule_topic("P-81.1-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_81_2() {
    verified("en.iupac2013.p-81.2", "P-81.2");
    let topic = classify_specialized_rule_topic("P-81.2").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Isotope);
    assert!(classify_specialized_rule_topic("P-81.2-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_81_3() {
    verified("en.iupac2013.p-81.3", "P-81.3");
    let topic = classify_specialized_rule_topic("P-81.3").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Isotope);
    assert!(classify_specialized_rule_topic("P-81.3-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_81_4() {
    verified("en.iupac2013.p-81.4", "P-81.4");
    let topic = classify_specialized_rule_topic("P-81.4").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Isotope);
    assert!(classify_specialized_rule_topic("P-81.4-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_81_5() {
    verified("en.iupac2013.p-81.5", "P-81.5");
    let topic = classify_specialized_rule_topic("P-81.5").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Isotope);
    assert!(classify_specialized_rule_topic("P-81.5-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_82_0() {
    verified("en.iupac2013.p-82.0", "P-82.0");
    let topic = classify_specialized_rule_topic("P-82.0").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Isotope);
    assert!(classify_specialized_rule_topic("P-82.0-invalid-boundary").is_err());
}

#[test]
fn evidence_v2_p_82_1() {
    verified("en.iupac2013.p-82.1", "P-82.1");
    let topic = classify_specialized_rule_topic("P-82.1").unwrap();
    assert_eq!(topic, SpecializedRuleTopic::Isotope);
    assert!(classify_specialized_rule_topic("P-82.1-invalid-boundary").is_err());
}
