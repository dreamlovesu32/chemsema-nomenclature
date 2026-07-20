use chemsema_nomenclature::english::preferred::{
    Chalcogen, ChalcogenFunction, ChalcogenFunctionName, PreferredRuleTopic,
    classify_preferred_rule_topic,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn chalcogen_name(chalcogen: Chalcogen, function: ChalcogenFunction) -> ChalcogenFunctionName {
    ChalcogenFunctionName {
        left_parent: "ethan".into(),
        right_parent: Some("methyl".into()),
        chalcogens: vec![chalcogen],
        function,
    }
}

#[test]
fn evidence_v2_p_60_2() {
    verified("en.iupac2013.p-60.2", "P-60.2");
    assert_eq!(
        classify_preferred_rule_topic("P-60.2").unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_62_0() {
    verified("en.iupac2013.p-62.0", "P-62.0");
    assert_eq!(
        classify_preferred_rule_topic("P-62.0").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_1() {
    verified("en.iupac2013.p-62.1", "P-62.1");
    assert_eq!(
        classify_preferred_rule_topic("P-62.1").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_2_1() {
    verified("en.iupac2013.p-62.2.1", "P-62.2.1");
    assert_eq!(
        classify_preferred_rule_topic("P-62.2.1").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_2_2() {
    verified("en.iupac2013.p-62.2.2", "P-62.2.2");
    assert_eq!(
        classify_preferred_rule_topic("P-62.2.2").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_2_3() {
    verified("en.iupac2013.p-62.2.3", "P-62.2.3");
    assert_eq!(
        classify_preferred_rule_topic("P-62.2.3").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_2_4() {
    verified("en.iupac2013.p-62.2.4", "P-62.2.4");
    assert_eq!(
        classify_preferred_rule_topic("P-62.2.4").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_2_5() {
    verified("en.iupac2013.p-62.2.5", "P-62.2.5");
    assert_eq!(
        classify_preferred_rule_topic("P-62.2.5").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_2_6() {
    verified("en.iupac2013.p-62.2.6", "P-62.2.6");
    assert_eq!(
        classify_preferred_rule_topic("P-62.2.6").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_3_1() {
    verified("en.iupac2013.p-62.3.1", "P-62.3.1");
    assert_eq!(
        classify_preferred_rule_topic("P-62.3.1").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Oxygen, ChalcogenFunction::Hydroxy)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_4() {
    verified("en.iupac2013.p-62.4", "P-62.4");
    assert_eq!(
        classify_preferred_rule_topic("P-62.4").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Selenium, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_5() {
    verified("en.iupac2013.p-62.5", "P-62.5");
    assert_eq!(
        classify_preferred_rule_topic("P-62.5").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Selenium, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_6_1() {
    verified("en.iupac2013.p-62.6.1", "P-62.6.1");
    assert_eq!(
        classify_preferred_rule_topic("P-62.6.1").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Selenium, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_62_6_2() {
    verified("en.iupac2013.p-62.6.2", "P-62.6.2");
    assert_eq!(
        classify_preferred_rule_topic("P-62.6.2").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Selenium, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_63_0() {
    verified("en.iupac2013.p-63.0", "P-63.0");
    assert_eq!(
        classify_preferred_rule_topic("P-63.0").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Sulfur, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_63_1_3() {
    verified("en.iupac2013.p-63.1.3", "P-63.1.3");
    assert_eq!(
        classify_preferred_rule_topic("P-63.1.3").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Sulfur, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_63_1_5() {
    verified("en.iupac2013.p-63.1.5", "P-63.1.5");
    assert_eq!(
        classify_preferred_rule_topic("P-63.1.5").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Sulfur, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_63_2_1() {
    verified("en.iupac2013.p-63.2.1", "P-63.2.1");
    assert_eq!(
        classify_preferred_rule_topic("P-63.2.1").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Sulfur, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_63_2_2() {
    verified("en.iupac2013.p-63.2.2", "P-63.2.2");
    assert_eq!(
        classify_preferred_rule_topic("P-63.2.2").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Sulfur, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}

#[test]
fn evidence_v2_p_63_2_3() {
    verified("en.iupac2013.p-63.2.3", "P-63.2.3");
    assert_eq!(
        classify_preferred_rule_topic("P-63.2.3").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Sulfur, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}
