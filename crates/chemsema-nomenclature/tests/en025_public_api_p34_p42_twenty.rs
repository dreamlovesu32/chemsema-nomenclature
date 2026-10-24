use chemsema_nomenclature::english::preferred::{
    ChalcogenReplacement, CharacteristicGroup, FreeValence, FreeValenceOrder,
    FunctionalParentClass, FunctionalParentName, FunctionalReplacementClass, NomenclatureMethod,
    P35AttachmentMode, P35PrefixFormationOperation, P35PrefixStatus, P40NameUseContext,
    P41SeniorityClassKind, P42_CARBON_ACIDS_7B, P42_SUFFIX_ACID_FAMILIES_7A, P42AcidSeniorityClass,
    P350CharacteristicPrefixAttachmentAtomClass, P351MultiplierKind, P351SubstitutivePrefixClass,
    ParentCandidate, ParentCriterion, PreferredNameCandidate, SubstituentGroupName,
    SubstituentPrefixOperationClass, classify_functional_replacement,
    classify_substituent_prefix_operation, mark_free_valences,
    p35_0_characteristic_prefix_attachment_classes, p35_1_multiplier_kind,
    p35_2_1_retained_traditional_prefix, p35_2_2_hydride_derived_prefix,
    p35_2_3_functional_parent_derived_simple_prefix, p35_prefix_formation_operation,
    p40_name_use_context_rank, p41_seniority_class_by_rank, p41_seniority_class_rank,
    p42_acid_class_rank, p42_characteristic_group_acid_class, preferred_prefix_method,
    retained_functional_parent_class, select_preferred_name, select_senior_parent,
};
use chemsema_nomenclature::graph::RadicalState;
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn group(parent: &str, order: FreeValenceOrder) -> SubstituentGroupName {
    SubstituentGroupName {
        parent: parent.into(),
        free_valences: vec![FreeValence { locant: 1, order }],
        nondetachable_hydro: Vec::new(),
    }
}

fn functional(
    group: CharacteristicGroup,
    replacements: Vec<ChalcogenReplacement>,
) -> FunctionalParentName {
    FunctionalParentName {
        parent: "ethane".into(),
        group,
        locants: vec![1],
        replacements,
    }
}

fn candidate(name: &str, method: NomenclatureMethod) -> PreferredNameCandidate {
    PreferredNameCandidate {
        name: name.into(),
        method,
        parent: ParentCandidate {
            name: name.into(),
            principal_groups: 1,
            rings: 0,
            skeletal_atoms: 2,
            heteroatoms: vec![8],
            nonstandard_bonding_atoms: 0,
            indicated_hydrogen_locants: vec![1],
            replacement_locants: vec![1],
            suffix_locants: vec![1],
            attachment_locants: vec![1],
            unsaturation_locants: vec![1],
            isotope_locants: vec![1],
            stereogenic_units: 0,
        },
        isotopic_locants: Vec::new(),
        stereodescriptors: Vec::new(),
    }
}

#[test]
fn evidence_v2_p_34_1_2() {
    verified("en.iupac2013.p-34.1.2", "P-34.1.2");
    assert_eq!(
        retained_functional_parent_class("acetone").unwrap(),
        FunctionalParentClass::RetainedOrganicAlphabetical
    );
}

#[test]
fn evidence_v2_p_34_1_3() {
    verified("en.iupac2013.p-34.1.3", "P-34.1.3");
    assert_eq!(
        retained_functional_parent_class("methanol").unwrap(),
        FunctionalParentClass::RetainedAcyclic
    );
}

#[test]
fn evidence_v2_p_34_1_4() {
    verified("en.iupac2013.p-34.1.4", "P-34.1.4");
    assert_eq!(
        retained_functional_parent_class("cyclohexanol").unwrap(),
        FunctionalParentClass::RetainedCyclic
    );
}

#[test]
fn evidence_v2_p_34_2_1() {
    verified("en.iupac2013.p-34.2.1", "P-34.2.1");
    assert_eq!(
        classify_functional_replacement(
            &functional(
                CharacteristicGroup::Alcohol,
                vec![ChalcogenReplacement::Thio]
            ),
            1
        ),
        FunctionalReplacementClass::SuffixReplacement
    );
}

#[test]
fn evidence_v2_p_34_2_2() {
    verified("en.iupac2013.p-34.2.2", "P-34.2.2");
    assert_eq!(
        classify_functional_replacement(&functional(CharacteristicGroup::Alcohol, Vec::new()), 1),
        FunctionalReplacementClass::PrefixReplacement
    );
}

#[test]
fn evidence_v2_p_34_2_3() {
    verified("en.iupac2013.p-34.2.3", "P-34.2.3");
    assert_eq!(
        classify_functional_replacement(
            &functional(
                CharacteristicGroup::Alcohol,
                vec![ChalcogenReplacement::Seleno]
            ),
            2
        ),
        FunctionalReplacementClass::CumulativeReplacement
    );
}

#[test]
fn evidence_v2_p_34_2_4() {
    verified("en.iupac2013.p-34.2.4", "P-34.2.4");
    assert_eq!(
        classify_functional_replacement(
            &functional(CharacteristicGroup::CarboxylicAcid, Vec::new()),
            1
        ),
        FunctionalReplacementClass::ParentReplacement
    );
}

#[test]
fn evidence_v2_p_35_0() {
    verified("en.iupac2013.p-35.0", "P-35.0");
    assert_eq!(
        p35_0_characteristic_prefix_attachment_classes(),
        [
            P350CharacteristicPrefixAttachmentAtomClass::Group17Halogen,
            P350CharacteristicPrefixAttachmentAtomClass::Group16Chalcogen,
            P350CharacteristicPrefixAttachmentAtomClass::Nitrogen,
            P350CharacteristicPrefixAttachmentAtomClass::CarbonLinkedCharacteristicGroup,
            P350CharacteristicPrefixAttachmentAtomClass::ChalcogenLinkedCharacteristicGroup,
            P350CharacteristicPrefixAttachmentAtomClass::FunctionalParentDerived,
        ]
    );
    let value = group("ethan", FreeValenceOrder::Single);
    assert_eq!(
        SubstituentGroupName::parse(&value.render().unwrap()).unwrap(),
        value
    );
}

#[test]
fn evidence_v2_p_35_1() {
    verified("en.iupac2013.p-35.1", "P-35.1");
    assert_eq!(
        p35_1_multiplier_kind(P351SubstitutivePrefixClass::Simple),
        P351MultiplierKind::BasicNumericalTerm
    );
    assert_eq!(
        p35_1_multiplier_kind(P351SubstitutivePrefixClass::Compound),
        P351MultiplierKind::DerivedMultiplyingTerm
    );
    assert_eq!(
        p35_1_multiplier_kind(P351SubstitutivePrefixClass::Mixed),
        P351MultiplierKind::DerivedMultiplyingTerm
    );
    let graph = parse_smiles("C").unwrap();
    let marked = mark_free_valences(&graph, &["a1".into()], FreeValenceOrder::Single).unwrap();
    assert_eq!(marked.atoms[0].radical, RadicalState::Doublet);
}

#[test]
fn evidence_v2_p_35_2_1() {
    verified("en.iupac2013.p-35.2.1", "P-35.2.1");
    let cyano = p35_2_1_retained_traditional_prefix("cyano").unwrap();
    assert_eq!(cyano.status, P35PrefixStatus::Preferred);
    let imino = p35_2_1_retained_traditional_prefix("imino").unwrap();
    assert_eq!(imino.attachment_mode, P35AttachmentMode::SameAtom);
    let nitrilo = p35_2_1_retained_traditional_prefix("nitrilo").unwrap();
    assert_eq!(nitrilo.attachment_mode, P35AttachmentMode::DifferentAtoms);
    assert_eq!(
        classify_substituent_prefix_operation(&group("ethan", FreeValenceOrder::Single)),
        SubstituentPrefixOperationClass::MonovalentPrefix
    );
}

#[test]
fn evidence_v2_p_35_2_2() {
    verified("en.iupac2013.p-35.2.2", "P-35.2.2");
    let sulfanyl = p35_2_2_hydride_derived_prefix("sulfanyl").unwrap();
    assert_eq!(sulfanyl.rejected_traditional_name, "mercapto");
    let azanediyl = p35_2_2_hydride_derived_prefix("azanediyl").unwrap();
    assert_eq!(azanediyl.rejected_traditional_name, "imino");
    assert_eq!(
        classify_substituent_prefix_operation(&group("methan", FreeValenceOrder::Double)),
        SubstituentPrefixOperationClass::DivalentPrefix
    );
}

#[test]
fn evidence_v2_p_35_2_3() {
    verified("en.iupac2013.p-35.2.3", "P-35.2.3");
    let carbonyl = p35_2_3_functional_parent_derived_simple_prefix("carbonyl").unwrap();
    assert_eq!(carbonyl.status, P35PrefixStatus::Preferred);
    let phosphoryl = p35_2_3_functional_parent_derived_simple_prefix("phosphoryl").unwrap();
    assert_eq!(phosphoryl.status, P35PrefixStatus::Preselected);
    assert_eq!(
        classify_substituent_prefix_operation(&group("methan", FreeValenceOrder::Triple)),
        SubstituentPrefixOperationClass::TrivalentPrefix
    );
}

#[test]
fn evidence_v2_p_35_3_1() {
    verified("en.iupac2013.p-35.3.1", "P-35.3.1");
    assert_eq!(
        p35_prefix_formation_operation("P-35.3.1").unwrap(),
        P35PrefixFormationOperation::Substitution
    );
    let value = SubstituentGroupName {
        parent: "ethane".into(),
        free_valences: vec![
            FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            },
            FreeValence {
                locant: 2,
                order: FreeValenceOrder::Single,
            },
        ],
        nondetachable_hydro: Vec::new(),
    };
    assert_eq!(
        classify_substituent_prefix_operation(&value),
        SubstituentPrefixOperationClass::MultipleFreeValence
    );
}

#[test]
fn evidence_v2_p_35_3_2() {
    verified("en.iupac2013.p-35.3.2", "P-35.3.2");
    assert_eq!(
        p35_prefix_formation_operation("P-35.3.2").unwrap(),
        P35PrefixFormationOperation::Concatenation
    );
    let mut value = group("pyridin", FreeValenceOrder::Single);
    value.nondetachable_hydro = vec![4];
    assert_eq!(
        classify_substituent_prefix_operation(&value),
        SubstituentPrefixOperationClass::NondetachableHydro
    );
}

#[test]
fn evidence_v2_p_35_4_1() {
    verified("en.iupac2013.p-35.4.1", "P-35.4.1");
    assert_eq!(
        p35_prefix_formation_operation("P-35.4.1").unwrap(),
        P35PrefixFormationOperation::Substitution
    );
    assert_eq!(
        preferred_prefix_method(NomenclatureMethod::Substitutive),
        SubstituentPrefixOperationClass::PreferredPrefixMethod
    );
}

#[test]
fn evidence_v2_p_35_4_2() {
    verified("en.iupac2013.p-35.4.2", "P-35.4.2");
    assert_eq!(
        p35_prefix_formation_operation("P-35.4.2").unwrap(),
        P35PrefixFormationOperation::Concatenation
    );
    assert_eq!(
        preferred_prefix_method(NomenclatureMethod::FunctionalClass),
        SubstituentPrefixOperationClass::AttachmentLocant
    );
}

#[test]
fn evidence_v2_p_35_5_1() {
    verified("en.iupac2013.p-35.5.1", "P-35.5.1");
    assert_eq!(
        p35_prefix_formation_operation("P-35.5.1").unwrap(),
        P35PrefixFormationOperation::MixedSubstitutiveAndAdditive
    );
    let value = group("ethan", FreeValenceOrder::Single);
    assert_eq!(value.free_valences[0].locant, 1);
}

#[test]
fn evidence_v2_p_40() {
    verified("en.iupac2013.p-40", "P-40");
    assert!(
        p40_name_use_context_rank(P40NameUseContext::PreferredIupacName)
            < p40_name_use_context_rank(P40NameUseContext::JustifiedCommunicationName)
    );
    let candidates = [
        candidate("functional", NomenclatureMethod::FunctionalClass),
        candidate("substitutive", NomenclatureMethod::Substitutive),
    ];
    let selected = select_preferred_name(&candidates).unwrap();
    assert_eq!(selected.method, NomenclatureMethod::Substitutive);
}

#[test]
fn evidence_v2_p_42_1() {
    verified("en.iupac2013.p-42.1", "P-42.1");
    assert_eq!(P42_SUFFIX_ACID_FAMILIES_7A.len(), 7);
    assert!(
        P42_SUFFIX_ACID_FAMILIES_7A
            .iter()
            .any(|family| family.suffixes.contains(&"sulfinic acid"))
    );
    assert_eq!(
        p42_characteristic_group_acid_class(CharacteristicGroup::CarboxylicAcid),
        Some(P42AcidSeniorityClass::SuffixAcid7a)
    );
    let a = ParentCandidate {
        name: "short".into(),
        principal_groups: 1,
        rings: 0,
        skeletal_atoms: 2,
        heteroatoms: vec![8],
        nonstandard_bonding_atoms: 0,
        indicated_hydrogen_locants: vec![2],
        replacement_locants: vec![2],
        suffix_locants: vec![2],
        attachment_locants: vec![2],
        unsaturation_locants: vec![2],
        isotope_locants: vec![2],
        stereogenic_units: 0,
    };
    let b = ParentCandidate {
        name: "long".into(),
        skeletal_atoms: 3,
        ..a.clone()
    };
    assert_eq!(
        select_senior_parent(&[a, b], &[ParentCriterion::SkeletalAtoms])
            .unwrap()
            .name,
        "long"
    );
}

#[test]
fn evidence_v2_p_42_2() {
    verified("en.iupac2013.p-42.2", "P-42.2");
    assert_eq!(P42_CARBON_ACIDS_7B.len(), 4);
    assert!(
        P42_CARBON_ACIDS_7B
            .iter()
            .any(|family| family.suffixes.contains(&"carbonic acid"))
    );
    assert!(
        p42_acid_class_rank(P42AcidSeniorityClass::SuffixAcid7a)
            < p42_acid_class_rank(P42AcidSeniorityClass::CarbonAcid7b)
    );
    assert_eq!(
        p42_characteristic_group_acid_class(CharacteristicGroup::CarbonicAcid),
        Some(P42AcidSeniorityClass::CarbonAcid7b)
    );
    assert_eq!(
        p42_characteristic_group_acid_class(CharacteristicGroup::CyanicAcid),
        Some(P42AcidSeniorityClass::CarbonAcid7b)
    );
    assert_eq!(
        p41_seniority_class_by_rank(7).unwrap().kind,
        P41SeniorityClassKind::PrincipalCharacteristicGroup
    );
    assert_eq!(p41_seniority_class_rank("acids"), Some(7));
    let a = ParentCandidate {
        name: "alcohol".into(),
        principal_groups: 1,
        rings: 0,
        skeletal_atoms: 2,
        heteroatoms: vec![8],
        nonstandard_bonding_atoms: 0,
        indicated_hydrogen_locants: vec![2],
        replacement_locants: vec![2],
        suffix_locants: vec![2],
        attachment_locants: vec![2],
        unsaturation_locants: vec![2],
        isotope_locants: vec![2],
        stereogenic_units: 0,
    };
    let b = ParentCandidate {
        name: "diol".into(),
        principal_groups: 2,
        ..a.clone()
    };
    assert_eq!(
        select_senior_parent(&[a, b], &[ParentCriterion::PrincipalGroups])
            .unwrap()
            .name,
        "diol"
    );
}
