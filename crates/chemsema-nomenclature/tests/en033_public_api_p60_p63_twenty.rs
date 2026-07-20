use chemsema_nomenclature::english::preferred::{
    AmineImineName, Chalcogen, ChalcogenFunction, ChalcogenFunctionName, NitrogenFunction,
    PreferredRuleTopic, classify_preferred_rule_topic,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn implemented(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Implemented);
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
fn revalidation_required_p_62_records_are_nitrogen_functional_not_evidence_v2() {
    for section in [
        "P-62.0", "P-62.1", "P-62.2.1", "P-62.2.2", "P-62.2.3", "P-62.2.4", "P-62.2.5", "P-62.2.6",
        "P-62.3.1", "P-62.4", "P-62.5", "P-62.6.1", "P-62.6.2",
    ] {
        implemented(&format!("en.iupac2013.p-{}", &section[2..]), section);
        assert_eq!(
            classify_preferred_rule_topic(section).unwrap(),
            PreferredRuleTopic::NitrogenFunctionalName
        );
    }
    let amine = AmineImineName {
        parent: "ethane".into(),
        nitrogen_substituents: Vec::new(),
        locant: 1,
        function: NitrogenFunction::PrimaryAmine,
    };
    assert_eq!(
        AmineImineName::parse(&amine.render().unwrap()).unwrap(),
        amine
    );
    let imine = AmineImineName {
        parent: "ethane".into(),
        nitrogen_substituents: Vec::new(),
        locant: 1,
        function: NitrogenFunction::Imine,
    };
    assert_eq!(
        AmineImineName::parse(&imine.render().unwrap()).unwrap(),
        imine
    );
}

#[test]
fn evidence_v2_p_63_0() {
    implemented("en.iupac2013.p-63.0", "P-63.0");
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
    implemented("en.iupac2013.p-63.1.3", "P-63.1.3");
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
    implemented("en.iupac2013.p-63.1.5", "P-63.1.5");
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
    implemented("en.iupac2013.p-63.2.1", "P-63.2.1");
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
    implemented("en.iupac2013.p-63.2.2", "P-63.2.2");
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
    implemented("en.iupac2013.p-63.2.3", "P-63.2.3");
    assert_eq!(
        classify_preferred_rule_topic("P-63.2.3").unwrap(),
        PreferredRuleTopic::ChalcogenFunctionalName
    );
    let rendered = chalcogen_name(Chalcogen::Sulfur, ChalcogenFunction::Ether)
        .render()
        .unwrap();
    assert!(!rendered.is_empty());
}
