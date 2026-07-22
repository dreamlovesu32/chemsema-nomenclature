use chemsema_nomenclature::english::preferred::{
    NomenclatureMethod, ParentCandidate, ParentCriterion, PreferredMethodSelectionClass,
    PreferredNameCandidate, PreferredParentSelectionClass, SubstitutiveComponent,
    SubstitutiveConstructionProfile, classify_parent_selection_rule, classify_preferred_method,
    classify_substitutive_profile, select_preferred_name, select_senior_parent,
    substitutive_component_order,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn parent(name: &str, skeletal_atoms: usize, heteroatoms: Vec<u8>) -> ParentCandidate {
    ParentCandidate {
        name: name.into(),
        principal_groups: 1,
        rings: 0,
        skeletal_atoms,
        heteroatoms,
        nonstandard_bonding_atoms: 0,
        indicated_hydrogen_locants: vec![1],
        replacement_locants: vec![1],
        suffix_locants: vec![1],
        attachment_locants: vec![1],
        unsaturation_locants: vec![1],
        isotope_locants: vec![1],
        stereogenic_units: 0,
    }
}

fn method_candidate(name: &str, method: NomenclatureMethod) -> PreferredNameCandidate {
    PreferredNameCandidate {
        name: name.into(),
        method,
        parent: parent(name, 3, vec![8]),
        isotopic_locants: Vec::new(),
        stereodescriptors: Vec::new(),
    }
}

fn profile(component: SubstitutiveComponent) -> SubstitutiveConstructionProfile {
    SubstitutiveConstructionProfile {
        prefixes: vec!["chloro".into()],
        parent: "propane".into(),
        unsaturation: Some("1-ene".into()),
        suffix: Some("1-ol".into()),
        locants: vec![1],
        component,
    }
}

#[test]
fn evidence_v2_p_42_3() {
    verified("en.iupac2013.p-42.3", "P-42.3");
    assert_eq!(
        classify_parent_selection_rule(ParentCriterion::Heteroatoms),
        PreferredParentSelectionClass::HeteroatomSeniority
    );
}

#[test]
fn evidence_v2_p_42_4() {
    verified("en.iupac2013.p-42.4", "P-42.4");
    assert_eq!(
        classify_parent_selection_rule(ParentCriterion::SuffixLocants),
        PreferredParentSelectionClass::LowestLocantSet
    );
}

#[test]
fn evidence_v2_p_42_5() {
    verified("en.iupac2013.p-42.5", "P-42.5");
    let a = parent("oxa-parent", 4, vec![8]);
    let b = parent("aza-parent", 4, vec![7]);
    assert_eq!(
        select_senior_parent(&[b, a], &[ParentCriterion::SeniorHeteroatoms])
            .unwrap()
            .name,
        "aza-parent"
    );
}

#[test]
fn evidence_v2_p_43_0() {
    verified("en.iupac2013.p-43.0", "P-43.0");
    assert_eq!(
        classify_preferred_method(NomenclatureMethod::Substitutive),
        PreferredMethodSelectionClass::Substitutive
    );
}

#[test]
fn evidence_v2_p_43_1() {
    verified("en.iupac2013.p-43.1", "P-43.1");
    let candidates = [
        method_candidate("functional-class", NomenclatureMethod::FunctionalClass),
        method_candidate("substitutive", NomenclatureMethod::Substitutive),
    ];
    assert_eq!(
        select_preferred_name(&candidates).unwrap().name,
        "substitutive"
    );
}

#[test]
fn evidence_v2_p_44_0() {
    verified("en.iupac2013.p-44.0", "P-44.0");
    assert_eq!(
        classify_preferred_method(NomenclatureMethod::SkeletalReplacement),
        PreferredMethodSelectionClass::SkeletalReplacement
    );
}

#[test]
fn evidence_v2_p_44_1_1() {
    verified("en.iupac2013.p-44.1.1", "P-44.1.1");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::SeniorParent)).unwrap(),
        SubstitutiveComponent::SeniorParent
    );
}

#[test]
fn evidence_v2_p_44_1_3() {
    verified("en.iupac2013.p-44.1.3", "P-44.1.3");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::LocantSet)).unwrap(),
        SubstitutiveComponent::LocantSet
    );
}

#[test]
fn evidence_v2_p_44_1_4() {
    verified("en.iupac2013.p-44.1.4", "P-44.1.4");
    let mut value = profile(SubstitutiveComponent::LocantSet);
    value.locants = vec![0];
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn evidence_v2_p_44_1_5() {
    verified("en.iupac2013.p-44.1.5", "P-44.1.5");
    assert!(
        substitutive_component_order(SubstitutiveComponent::Prefix)
            < substitutive_component_order(SubstitutiveComponent::ParentHydride)
    );
}

#[test]
fn evidence_v2_p_44_2_1_1() {
    verified("en.iupac2013.p-44.2.1.1", "P-44.2.1.1");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::Prefix)).unwrap(),
        SubstitutiveComponent::Prefix
    );
}

#[test]
fn evidence_v2_p_44_2_1_2() {
    verified("en.iupac2013.p-44.2.1.2", "P-44.2.1.2");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::AlphabetizedPrefix)).unwrap(),
        SubstitutiveComponent::AlphabetizedPrefix
    );
}

#[test]
fn evidence_v2_p_44_2_1_3() {
    verified("en.iupac2013.p-44.2.1.3", "P-44.2.1.3");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::CharacteristicPrefix))
            .unwrap(),
        SubstitutiveComponent::CharacteristicPrefix
    );
}

#[test]
fn evidence_v2_p_44_2_1_4() {
    verified("en.iupac2013.p-44.2.1.4", "P-44.2.1.4");
    let mut value = profile(SubstitutiveComponent::Prefix);
    value.prefixes.clear();
    assert!(classify_substitutive_profile(&value).is_err());
}

#[test]
fn evidence_v2_p_44_2_1_5() {
    verified("en.iupac2013.p-44.2.1.5", "P-44.2.1.5");
    assert!(
        substitutive_component_order(SubstitutiveComponent::SkeletalReplacementPrefix)
            < substitutive_component_order(SubstitutiveComponent::Prefix)
    );
}

#[test]
fn evidence_v2_p_44_2_1_6() {
    verified("en.iupac2013.p-44.2.1.6", "P-44.2.1.6");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::MultiplicativeAffix))
            .unwrap(),
        SubstitutiveComponent::MultiplicativeAffix
    );
}

#[test]
fn evidence_v2_p_44_2_1_7() {
    verified("en.iupac2013.p-44.2.1.7", "P-44.2.1.7");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::ParentHydride)).unwrap(),
        SubstitutiveComponent::ParentHydride
    );
}

#[test]
fn evidence_v2_p_44_2_1_8() {
    verified("en.iupac2013.p-44.2.1.8", "P-44.2.1.8");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::Unsaturation)).unwrap(),
        SubstitutiveComponent::Unsaturation
    );
}

#[test]
fn evidence_v2_p_44_2_2_1() {
    verified("en.iupac2013.p-44.2.2.1", "P-44.2.2.1");
    assert_eq!(
        classify_substitutive_profile(&profile(SubstitutiveComponent::PrincipalSuffix)).unwrap(),
        SubstitutiveComponent::PrincipalSuffix
    );
}

#[test]
fn evidence_v2_p_44_2_2_2_1() {
    verified("en.iupac2013.p-44.2.2.2.1", "P-44.2.2.2.1");
    assert!(
        substitutive_component_order(SubstitutiveComponent::PrincipalSuffix)
            < substitutive_component_order(SubstitutiveComponent::LowestLocantSeries)
    );
}
