use chemsema_nomenclature::english::preferred::{
    CharacteristicGroup, CharacteristicRuleProfile, PreferredRuleTopic,
    classify_characteristic_rule, classify_preferred_rule_topic, retained_functional_parent_class,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn profile() -> CharacteristicRuleProfile {
    CharacteristicRuleProfile {
        groups: vec![CharacteristicGroup::Alcohol],
        principal: Some(CharacteristicGroup::Alcohol),
        suffix_count: 0,
        prefix_count: 1,
        retained_parent: false,
        functional_class: false,
        replacement: false,
    }
}

#[test]
fn evidence_v2_p_54_4_2() {
    verified("en.iupac2013.p-54.4.2", "P-54.4.2");
    assert_eq!(
        classify_preferred_rule_topic("P-54.4.2").unwrap(),
        PreferredRuleTopic::RetainedFunctionalParent
    );
    assert_eq!(
        retained_functional_parent_class("benzoic acid").unwrap(),
        chemsema_nomenclature::english::preferred::FunctionalParentClass::RetainedCyclic
    );
}

#[test]
fn evidence_v2_p_54_4_3() {
    verified("en.iupac2013.p-54.4.3", "P-54.4.3");
    assert_eq!(
        classify_preferred_rule_topic("P-54.4.3").unwrap(),
        PreferredRuleTopic::RetainedFunctionalParent
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_54_4_4() {
    verified("en.iupac2013.p-54.4.4", "P-54.4.4");
    assert_eq!(
        classify_preferred_rule_topic("P-54.4.4").unwrap(),
        PreferredRuleTopic::RetainedFunctionalParent
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_55() {
    verified("en.iupac2013.p-55", "P-55");
    assert_eq!(
        classify_preferred_rule_topic("P-55").unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
    let mut value = profile();
    value.replacement = true;
    assert_eq!(
        classify_characteristic_rule(&value).unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
}

#[test]
fn evidence_v2_p_56_1() {
    verified("en.iupac2013.p-56.1", "P-56.1");
    assert_eq!(
        classify_preferred_rule_topic("P-56.1").unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_56_2() {
    verified("en.iupac2013.p-56.2", "P-56.2");
    assert_eq!(
        classify_preferred_rule_topic("P-56.2").unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_56_3() {
    verified("en.iupac2013.p-56.3", "P-56.3");
    assert_eq!(
        classify_preferred_rule_topic("P-56.3").unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_56_4() {
    verified("en.iupac2013.p-56.4", "P-56.4");
    assert_eq!(
        classify_preferred_rule_topic("P-56.4").unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_57_1_3() {
    verified("en.iupac2013.p-57.1.3", "P-57.1.3");
    assert_eq!(
        classify_preferred_rule_topic("P-57.1.3").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_57_1_4() {
    verified("en.iupac2013.p-57.1.4", "P-57.1.4");
    assert_eq!(
        classify_preferred_rule_topic("P-57.1.4").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_57_1_5() {
    verified("en.iupac2013.p-57.1.5", "P-57.1.5");
    assert_eq!(
        classify_preferred_rule_topic("P-57.1.5").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_57_1_6() {
    verified("en.iupac2013.p-57.1.6", "P-57.1.6");
    assert_eq!(
        classify_preferred_rule_topic("P-57.1.6").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_57_2() {
    verified("en.iupac2013.p-57.2", "P-57.2");
    assert_eq!(
        classify_preferred_rule_topic("P-57.2").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_57_3() {
    verified("en.iupac2013.p-57.3", "P-57.3");
    assert_eq!(
        classify_preferred_rule_topic("P-57.3").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_57_4() {
    verified("en.iupac2013.p-57.4", "P-57.4");
    assert_eq!(
        classify_preferred_rule_topic("P-57.4").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_58_1() {
    verified("en.iupac2013.p-58.1", "P-58.1");
    assert_eq!(
        classify_preferred_rule_topic("P-58.1").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_58_2_1() {
    verified("en.iupac2013.p-58.2.1", "P-58.2.1");
    assert_eq!(
        classify_preferred_rule_topic("P-58.2.1").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_58_2_2() {
    verified("en.iupac2013.p-58.2.2", "P-58.2.2");
    assert_eq!(
        classify_preferred_rule_topic("P-58.2.2").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_58_2_3() {
    verified("en.iupac2013.p-58.2.3", "P-58.2.3");
    assert_eq!(
        classify_preferred_rule_topic("P-58.2.3").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_58_2_4() {
    verified("en.iupac2013.p-58.2.4", "P-58.2.4");
    assert_eq!(
        classify_preferred_rule_topic("P-58.2.4").unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
    assert_eq!(
        classify_characteristic_rule(&profile()).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}
