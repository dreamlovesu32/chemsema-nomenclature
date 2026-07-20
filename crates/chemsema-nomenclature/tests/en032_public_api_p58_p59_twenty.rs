use chemsema_nomenclature::english::preferred::{
    AmineImineName, NitrogenFunction, PreferredRuleTopic, classify_preferred_rule_topic,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn amine(function: NitrogenFunction) -> AmineImineName {
    AmineImineName {
        parent: "ethane".into(),
        nitrogen_substituents: Vec::new(),
        locant: 1,
        function,
    }
}

#[test]
fn evidence_v2_p_58_2_5() {
    verified("en.iupac2013.p-58.2.5", "P-58.2.5");
    assert_eq!(
        classify_preferred_rule_topic("P-58.2.5").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_58_3_1() {
    verified("en.iupac2013.p-58.3.1", "P-58.3.1");
    assert_eq!(
        classify_preferred_rule_topic("P-58.3.1").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_58_3_2() {
    verified("en.iupac2013.p-58.3.2", "P-58.3.2");
    assert_eq!(
        classify_preferred_rule_topic("P-58.3.2").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_59_0() {
    verified("en.iupac2013.p-59.0", "P-59.0");
    assert_eq!(
        classify_preferred_rule_topic("P-59.0").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_1() {
    verified("en.iupac2013.p-59.1.1", "P-59.1.1");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.1").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_2() {
    verified("en.iupac2013.p-59.1.2", "P-59.1.2");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.2").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_3() {
    verified("en.iupac2013.p-59.1.3", "P-59.1.3");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.3").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_4() {
    verified("en.iupac2013.p-59.1.4", "P-59.1.4");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.4").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::Imine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_5() {
    verified("en.iupac2013.p-59.1.5", "P-59.1.5");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.5").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::Imine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_6() {
    verified("en.iupac2013.p-59.1.6", "P-59.1.6");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.6").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::AmineOxide).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_7() {
    verified("en.iupac2013.p-59.1.7", "P-59.1.7");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.7").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_8() {
    verified("en.iupac2013.p-59.1.8", "P-59.1.8");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.8").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_9() {
    verified("en.iupac2013.p-59.1.9", "P-59.1.9");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.9").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_1_10() {
    verified("en.iupac2013.p-59.1.10", "P-59.1.10");
    assert_eq!(
        classify_preferred_rule_topic("P-59.1.10").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_2_1() {
    verified("en.iupac2013.p-59.2.1", "P-59.2.1");
    assert_eq!(
        classify_preferred_rule_topic("P-59.2.1").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_2_2() {
    verified("en.iupac2013.p-59.2.2", "P-59.2.2");
    assert_eq!(
        classify_preferred_rule_topic("P-59.2.2").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_2_3() {
    verified("en.iupac2013.p-59.2.3", "P-59.2.3");
    assert_eq!(
        classify_preferred_rule_topic("P-59.2.3").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::PrimaryAmine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_2_4() {
    verified("en.iupac2013.p-59.2.4", "P-59.2.4");
    assert_eq!(
        classify_preferred_rule_topic("P-59.2.4").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::Imine).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_59_2_5() {
    verified("en.iupac2013.p-59.2.5", "P-59.2.5");
    assert_eq!(
        classify_preferred_rule_topic("P-59.2.5").unwrap(),
        PreferredRuleTopic::NitrogenFunctionalName
    );
    let rendered = amine(NitrogenFunction::AmineOxide).render().unwrap();
    assert!(AmineImineName::parse(&rendered).is_ok());
}

#[test]
fn evidence_v2_p_60_1() {
    verified("en.iupac2013.p-60.1", "P-60.1");
    assert_eq!(
        classify_preferred_rule_topic("P-60.1").unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
}
