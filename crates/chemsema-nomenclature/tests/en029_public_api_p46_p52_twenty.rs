use chemsema_nomenclature::english::preferred::{
    CharacteristicGroup, CharacteristicRuleProfile, ParentCandidate, ParentCriterion,
    PreferredRuleTopic, classify_characteristic_rule, classify_preferred_rule_topic,
    select_principal_group, select_senior_parent,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn parent(name: &str, atoms: usize, rings: usize, principal_groups: usize) -> ParentCandidate {
    ParentCandidate {
        name: name.into(),
        principal_groups,
        rings,
        skeletal_atoms: atoms,
        heteroatoms: Vec::new(),
        nonstandard_bonding_atoms: 0,
        indicated_hydrogen_locants: Vec::new(),
        replacement_locants: Vec::new(),
        suffix_locants: vec![1],
        attachment_locants: Vec::new(),
        unsaturation_locants: Vec::new(),
        isotope_locants: Vec::new(),
        stereogenic_units: 0,
    }
}

fn profile(
    group: CharacteristicGroup,
    suffix_count: usize,
    prefix_count: usize,
) -> CharacteristicRuleProfile {
    CharacteristicRuleProfile {
        groups: vec![group],
        principal: Some(group),
        suffix_count,
        prefix_count,
        retained_parent: false,
        functional_class: false,
        replacement: false,
    }
}

#[test]
fn evidence_v2_p_46_3_1() {
    verified("en.iupac2013.p-46.3.1", "P-46.3.1");
    assert_eq!(
        classify_preferred_rule_topic("P-46.3.1").unwrap(),
        PreferredRuleTopic::AcyclicParentChain
    );
}

#[test]
fn evidence_v2_p_46_3_2() {
    verified("en.iupac2013.p-46.3.2", "P-46.3.2");
    let chain = parent("heptane", 7, 0, 0);
    let ring = parent("cyclohexane", 6, 1, 0);
    assert_eq!(
        select_senior_parent(&[ring, chain], &[ParentCriterion::SkeletalAtoms])
            .unwrap()
            .name,
        "heptane"
    );
}

#[test]
fn evidence_v2_p_50() {
    verified("en.iupac2013.p-50", "P-50");
    assert_eq!(
        select_principal_group(&[
            CharacteristicGroup::Alcohol,
            CharacteristicGroup::CarboxylicAcid
        ])
        .unwrap(),
        CharacteristicGroup::CarboxylicAcid
    );
}

#[test]
fn evidence_v2_p_51_0() {
    verified("en.iupac2013.p-51.0", "P-51.0");
    assert_eq!(
        classify_preferred_rule_topic("P-51.0").unwrap(),
        PreferredRuleTopic::CharacteristicGroupSeniority
    );
}

#[test]
fn evidence_v2_p_51_1_1() {
    verified("en.iupac2013.p-51.1.1", "P-51.1.1");
    assert_eq!(
        select_principal_group(&[
            CharacteristicGroup::Amide,
            CharacteristicGroup::CarboxylicAcid
        ])
        .unwrap(),
        CharacteristicGroup::CarboxylicAcid
    );
}

#[test]
fn evidence_v2_p_51_1_2() {
    verified("en.iupac2013.p-51.1.2", "P-51.1.2");
    assert_eq!(
        select_principal_group(&[
            CharacteristicGroup::SulfinicAcid,
            CharacteristicGroup::SulfonicAcid
        ])
        .unwrap(),
        CharacteristicGroup::SulfonicAcid
    );
}

#[test]
fn evidence_v2_p_51_1_3() {
    verified("en.iupac2013.p-51.1.3", "P-51.1.3");
    assert_eq!(
        select_principal_group(&[
            CharacteristicGroup::Carbonitrile,
            CharacteristicGroup::Aldehyde
        ])
        .unwrap(),
        CharacteristicGroup::Carbonitrile
    );
}

#[test]
fn evidence_v2_p_51_1_4() {
    verified("en.iupac2013.p-51.1.4", "P-51.1.4");
    assert_eq!(
        select_principal_group(&[CharacteristicGroup::Ketone, CharacteristicGroup::Alcohol])
            .unwrap(),
        CharacteristicGroup::Ketone
    );
}

#[test]
fn evidence_v2_p_51_1_5() {
    verified("en.iupac2013.p-51.1.5", "P-51.1.5");
    assert_eq!(
        select_principal_group(&[CharacteristicGroup::Amine, CharacteristicGroup::Imine]).unwrap(),
        CharacteristicGroup::Amine
    );
}

#[test]
fn evidence_v2_p_51_2_1() {
    verified("en.iupac2013.p-51.2.1", "P-51.2.1");
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::CarboxylicAcid, 1, 0)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_51_2_2() {
    verified("en.iupac2013.p-51.2.2", "P-51.2.2");
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Amide, 1, 0)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_51_3_1() {
    verified("en.iupac2013.p-51.3.1", "P-51.3.1");
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Alcohol, 0, 1)).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_51_3_2() {
    verified("en.iupac2013.p-51.3.2", "P-51.3.2");
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Aldehyde, 0, 1)).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_51_3_3() {
    verified("en.iupac2013.p-51.3.3", "P-51.3.3");
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Amine, 0, 1)).unwrap(),
        PreferredRuleTopic::PrefixSubordinateName
    );
}

#[test]
fn evidence_v2_p_51_4_1() {
    verified("en.iupac2013.p-51.4.1", "P-51.4.1");
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::CarboxylicAcid, 2, 0)).unwrap(),
        PreferredRuleTopic::MultiplicativeCharacteristicGroup
    );
}

#[test]
fn evidence_v2_p_51_4_2() {
    verified("en.iupac2013.p-51.4.2", "P-51.4.2");
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::Amide, 3, 0)).unwrap(),
        PreferredRuleTopic::MultiplicativeCharacteristicGroup
    );
}

#[test]
fn evidence_v2_p_51_5() {
    verified("en.iupac2013.p-51.5", "P-51.5");
    let mut value = profile(CharacteristicGroup::Alcohol, 1, 0);
    value.replacement = true;
    assert_eq!(
        classify_characteristic_rule(&value).unwrap(),
        PreferredRuleTopic::ReplacementOrModification
    );
}

#[test]
fn evidence_v2_p_52_1_1() {
    verified("en.iupac2013.p-52.1.1", "P-52.1.1");
    assert_eq!(
        classify_preferred_rule_topic("P-52.1.1").unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}

#[test]
fn evidence_v2_p_52_1_2() {
    verified("en.iupac2013.p-52.1.2", "P-52.1.2");
    assert!(classify_preferred_rule_topic("").is_err());
}

#[test]
fn evidence_v2_p_52_1_3() {
    verified("en.iupac2013.p-52.1.3", "P-52.1.3");
    assert_eq!(
        classify_characteristic_rule(&profile(CharacteristicGroup::SulfonicAcid, 1, 0)).unwrap(),
        PreferredRuleTopic::SuffixPrincipalName
    );
}
