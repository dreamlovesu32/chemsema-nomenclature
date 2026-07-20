use chemsema_nomenclature::english::preferred::{
    SubstitutiveComponent, SubstitutiveConstructionProfile, classify_substitutive_profile,
    substitutive_component_order,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn profile(component: SubstitutiveComponent) -> SubstitutiveConstructionProfile {
    SubstitutiveConstructionProfile {
        prefixes: vec!["methyl".into(), "chloro".into()],
        parent: "cyclohexane".into(),
        unsaturation: Some("1-ene".into()),
        suffix: Some("1-carboxylic acid".into()),
        locants: vec![1, 2],
        component,
    }
}

#[test]
fn evidence_v2_p_44_2_2_2_2() {
    verified("en.iupac2013.p-44.2.2.2.2", "P-44.2.2.2.2");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixLocant)).unwrap(),
        SubstitutiveComponent::SuffixLocant
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_3() {
    verified("en.iupac2013.p-44.2.2.2.3", "P-44.2.2.2.3");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixMultiplicativeAffix))
            .unwrap(),
        SubstitutiveComponent::SuffixMultiplicativeAffix
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_4() {
    verified("en.iupac2013.p-44.2.2.2.4", "P-44.2.2.2.4");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixReplacementPrefix))
            .unwrap(),
        SubstitutiveComponent::SuffixReplacementPrefix
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_5() {
    verified("en.iupac2013.p-44.2.2.2.5", "P-44.2.2.2.5");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixCumulativeOperation))
            .unwrap(),
        SubstitutiveComponent::SuffixCumulativeOperation
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_6() {
    verified("en.iupac2013.p-44.2.2.2.6", "P-44.2.2.2.6");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SuffixFunctionalClassTerm))
            .unwrap(),
        SubstitutiveComponent::SuffixFunctionalClassTerm
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_7() {
    verified("en.iupac2013.p-44.2.2.2.7", "P-44.2.2.2.7");
    let mut value = profile(SubstitutiveComponent::SuffixLocant);
    value.suffix = None;
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn evidence_v2_p_44_3_1() {
    verified("en.iupac2013.p-44.3.1", "P-44.3.1");
    assert!(
        substitutive_component_order(SubstitutiveComponent::ParentHydride)
            < substitutive_component_order(SubstitutiveComponent::Unsaturation)
    );
}

#[test]
fn evidence_v2_p_44_3_3() {
    verified("en.iupac2013.p-44.3.3", "P-44.3.3");
    assert!(
        substitutive_component_order(SubstitutiveComponent::Unsaturation)
            < substitutive_component_order(SubstitutiveComponent::PrincipalSuffix)
    );
}

#[test]
fn evidence_v2_p_44_4_1_3() {
    verified("en.iupac2013.p-44.4.1.3", "P-44.4.1.3");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::DetachablePrefix)).unwrap(),
        SubstitutiveComponent::DetachablePrefix
    );
}

#[test]
fn evidence_v2_p_44_4_1_4() {
    verified("en.iupac2013.p-44.4.1.4", "P-44.4.1.4");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::NondetachablePrefix))
            .unwrap(),
        SubstitutiveComponent::NondetachablePrefix
    );
}

#[test]
fn evidence_v2_p_44_4_1_5() {
    verified("en.iupac2013.p-44.4.1.5", "P-44.4.1.5");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixLocantSet)).unwrap(),
        SubstitutiveComponent::PrefixLocantSet
    );
}

#[test]
fn evidence_v2_p_44_4_1_6() {
    verified("en.iupac2013.p-44.4.1.6", "P-44.4.1.6");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixMultiplicativeAffix))
            .unwrap(),
        SubstitutiveComponent::PrefixMultiplicativeAffix
    );
}

#[test]
fn evidence_v2_p_44_4_1_7() {
    verified("en.iupac2013.p-44.4.1.7", "P-44.4.1.7");
    assert!(
        substitutive_component_order(SubstitutiveComponent::AlphabetizedPrefix)
            < substitutive_component_order(SubstitutiveComponent::CharacteristicPrefix)
    );
}

#[test]
fn evidence_v2_p_44_4_1_8() {
    verified("en.iupac2013.p-44.4.1.8", "P-44.4.1.8");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixSeniority)).unwrap(),
        SubstitutiveComponent::PrefixSeniority
    );
}

#[test]
fn evidence_v2_p_44_4_1_9() {
    verified("en.iupac2013.p-44.4.1.9", "P-44.4.1.9");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixReplacement)).unwrap(),
        SubstitutiveComponent::PrefixReplacement
    );
}

#[test]
fn evidence_v2_p_44_4_1_10() {
    verified("en.iupac2013.p-44.4.1.10", "P-44.4.1.10");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixAddedHydrogen))
            .unwrap(),
        SubstitutiveComponent::PrefixAddedHydrogen
    );
}

#[test]
fn evidence_v2_p_44_4_1_11() {
    verified("en.iupac2013.p-44.4.1.11", "P-44.4.1.11");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrefixStereochemicalUnit))
            .unwrap(),
        SubstitutiveComponent::PrefixStereochemicalUnit
    );
}

#[test]
fn evidence_v2_p_44_4_1_12() {
    verified("en.iupac2013.p-44.4.1.12", "P-44.4.1.12");
    let mut value = profile(SubstitutiveComponent::DetachablePrefix);
    value.prefixes.clear();
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn evidence_v2_p_45_0() {
    verified("en.iupac2013.p-45.0", "P-45.0");
    assert!(
        substitutive_component_order(SubstitutiveComponent::PrefixLocantSet)
            < substitutive_component_order(SubstitutiveComponent::DetachablePrefix)
    );
}

#[test]
fn evidence_v2_p_45_1_1() {
    verified("en.iupac2013.p-45.1.1", "P-45.1.1");
    let mut value = profile(SubstitutiveComponent::PrefixLocantSet);
    value.locants = vec![0];
    assert!(classify_substitutive_profile(&value).is_err());
}
