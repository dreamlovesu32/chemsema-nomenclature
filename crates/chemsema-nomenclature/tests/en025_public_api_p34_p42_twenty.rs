use chemsema_nomenclature::english::preferred::{
    ChalcogenReplacement, CharacteristicGroup, FreeValence, FreeValenceOrder,
    FunctionalParentClass, FunctionalParentName, FunctionalReplacementClass, NomenclatureMethod,
    ParentCandidate, ParentCriterion, PreferredNameCandidate, SubstituentGroupName,
    SubstituentPrefixOperationClass, classify_functional_replacement,
    classify_substituent_prefix_operation, mark_free_valences, preferred_prefix_method,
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
    let value = group("ethan", FreeValenceOrder::Single);
    assert_eq!(
        SubstituentGroupName::parse(&value.render().unwrap()).unwrap(),
        value
    );
}

#[test]
fn evidence_v2_p_35_1() {
    verified("en.iupac2013.p-35.1", "P-35.1");
    let graph = parse_smiles("C").unwrap();
    let marked = mark_free_valences(&graph, &["a1".into()], FreeValenceOrder::Single).unwrap();
    assert_eq!(marked.atoms[0].radical, RadicalState::Doublet);
}

#[test]
fn evidence_v2_p_35_2_1() {
    verified("en.iupac2013.p-35.2.1", "P-35.2.1");
    assert_eq!(
        classify_substituent_prefix_operation(&group("ethan", FreeValenceOrder::Single)),
        SubstituentPrefixOperationClass::MonovalentPrefix
    );
}

#[test]
fn evidence_v2_p_35_2_2() {
    verified("en.iupac2013.p-35.2.2", "P-35.2.2");
    assert_eq!(
        classify_substituent_prefix_operation(&group("methan", FreeValenceOrder::Double)),
        SubstituentPrefixOperationClass::DivalentPrefix
    );
}

#[test]
fn evidence_v2_p_35_2_3() {
    verified("en.iupac2013.p-35.2.3", "P-35.2.3");
    assert_eq!(
        classify_substituent_prefix_operation(&group("methan", FreeValenceOrder::Triple)),
        SubstituentPrefixOperationClass::TrivalentPrefix
    );
}

#[test]
fn evidence_v2_p_35_3_1() {
    verified("en.iupac2013.p-35.3.1", "P-35.3.1");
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
        preferred_prefix_method(NomenclatureMethod::Substitutive),
        SubstituentPrefixOperationClass::PreferredPrefixMethod
    );
}

#[test]
fn evidence_v2_p_35_4_2() {
    verified("en.iupac2013.p-35.4.2", "P-35.4.2");
    assert_eq!(
        preferred_prefix_method(NomenclatureMethod::FunctionalClass),
        SubstituentPrefixOperationClass::AttachmentLocant
    );
}

#[test]
fn evidence_v2_p_35_5_1() {
    verified("en.iupac2013.p-35.5.1", "P-35.5.1");
    let value = group("ethan", FreeValenceOrder::Single);
    assert_eq!(value.free_valences[0].locant, 1);
}

#[test]
fn evidence_v2_p_40() {
    verified("en.iupac2013.p-40", "P-40");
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
