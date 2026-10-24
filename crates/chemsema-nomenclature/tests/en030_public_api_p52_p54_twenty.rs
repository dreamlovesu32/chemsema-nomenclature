use chemsema_nomenclature::english::preferred::{
    CharacteristicGroup, CharacteristicRuleProfile, P42AcidSeniorityClass, PreferredRuleTopic,
    classify_characteristic_rule, classify_preferred_rule_topic, p42_acid_class_rank,
    p42_characteristic_group_acid_class, retained_functional_parent_class, select_principal_group,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn profile(group: CharacteristicGroup) -> CharacteristicRuleProfile {
    CharacteristicRuleProfile {
        groups: vec![group],
        principal: Some(group),
        suffix_count: 1,
        prefix_count: 0,
        retained_parent: false,
        functional_class: false,
        replacement: false,
    }
}

#[test]
fn p42_acid_class_seniority_keeps_7a_ahead_of_7c() {
    // P-41/P-42: suffix acids in class 7a outrank phosphonic-family 7c acids when selecting the
    // principal characteristic group.
    assert_eq!(
        p42_characteristic_group_acid_class(CharacteristicGroup::SulfinicAcid),
        Some(P42AcidSeniorityClass::SuffixAcid7a)
    );
    assert_eq!(
        p42_characteristic_group_acid_class(CharacteristicGroup::PhosphonicAcid),
        Some(P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c)
    );
    assert!(
        p42_acid_class_rank(P42AcidSeniorityClass::SuffixAcid7a)
            < p42_acid_class_rank(P42AcidSeniorityClass::NoncarbonSubstitutableHydrogen7c)
    );
    assert_eq!(
        select_principal_group(&[
            CharacteristicGroup::PhosphonicAcid,
            CharacteristicGroup::SulfinicAcid,
        ])
        .unwrap(),
        CharacteristicGroup::SulfinicAcid
    );
}

#[test]
fn evidence_v2_p_52_1_4() {
    verified("en.iupac2013.p-52.1.4", "P-52.1.4");
    assert_eq!(
        classify_preferred_rule_topic("P-52.1.4").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::PhosphonicAcid)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_1_5() {
    verified("en.iupac2013.p-52.1.5", "P-52.1.5");
    assert_eq!(
        classify_preferred_rule_topic("P-52.1.5").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::SulfinicAcid)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_1_6() {
    verified("en.iupac2013.p-52.1.6", "P-52.1.6");
    assert_eq!(
        classify_preferred_rule_topic("P-52.1.6").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Carbonitrile)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_1_7() {
    verified("en.iupac2013.p-52.1.7", "P-52.1.7");
    assert_eq!(
        classify_preferred_rule_topic("P-52.1.7").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Aldehyde)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_1() {
    verified("en.iupac2013.p-52.2.1", "P-52.2.1");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.1").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Ketone)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_2() {
    verified("en.iupac2013.p-52.2.2", "P-52.2.2");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.2").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Alcohol)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_3() {
    verified("en.iupac2013.p-52.2.3", "P-52.2.3");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.3").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Hydroperoxide)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_4_1() {
    verified("en.iupac2013.p-52.2.4.1", "P-52.2.4.1");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.4.1").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Amide)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_4_2() {
    verified("en.iupac2013.p-52.2.4.2", "P-52.2.4.2");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.4.2").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Imidamide)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_4_3() {
    verified("en.iupac2013.p-52.2.4.3", "P-52.2.4.3");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.4.3").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Amine)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_4_4() {
    verified("en.iupac2013.p-52.2.4.4", "P-52.2.4.4");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.4.4").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Imine)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_5() {
    verified("en.iupac2013.p-52.2.5", "P-52.2.5");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.5").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::CarboxylicAcid)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_6() {
    verified("en.iupac2013.p-52.2.6", "P-52.2.6");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.6").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::SulfonicAcid)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_7() {
    verified("en.iupac2013.p-52.2.7", "P-52.2.7");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.7").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Aldehyde)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_2_8() {
    verified("en.iupac2013.p-52.2.8", "P-52.2.8");
    assert_eq!(
        classify_preferred_rule_topic("P-52.2.8").unwrap(),
        PreferredRuleTopic::ParentHydrideNameSelection
    );
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Alcohol)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_53() {
    verified("en.iupac2013.p-53", "P-53");
    assert_eq!(
        classify_preferred_rule_topic("P-53").unwrap(),
        PreferredRuleTopic::RetainedParentHydride
    );
}

#[test]
fn evidence_v2_p_54_1() {
    verified("en.iupac2013.p-54.1", "P-54.1");
    assert_eq!(
        classify_preferred_rule_topic("P-54.1").unwrap(),
        PreferredRuleTopic::HydrogenationMethodSelection
    );
}

#[test]
fn evidence_v2_p_54_2() {
    verified("en.iupac2013.p-54.2", "P-54.2");
    assert!(retained_functional_parent_class("").is_err());
}

#[test]
fn evidence_v2_p_54_3() {
    verified("en.iupac2013.p-54.3", "P-54.3");
    let mut value = profile(CharacteristicGroup::Alcohol);
    value.retained_parent = true;
    assert_eq!(
        classify_characteristic_rule(&value).unwrap(),
        PreferredRuleTopic::RetainedFunctionalParent
    );
}

#[test]
fn evidence_v2_p_54_4_1() {
    verified("en.iupac2013.p-54.4.1", "P-54.4.1");
    assert_eq!(
        classify_preferred_rule_topic("P-54.4.1").unwrap(),
        PreferredRuleTopic::HydrogenationMethodSelection
    );
}
