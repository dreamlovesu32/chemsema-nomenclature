use chemsema_nomenclature::english::advanced::{
    HydrogenationOperation, PrimeLocant, classify_unsaturated_parent_hydride, hydrogenation_prefix,
    modify_hydrogenation_graph, parse_hydrogenation_prefix,
};
use chemsema_nomenclature::english::preferred::{
    ChalcogenReplacement, CharacteristicGroup, FreeValence, FreeValenceOrder,
    FunctionalParentClass, FunctionalParentName, FunctionalSuffixKind,
    ModifiedSubstituentGroupClass, SubstituentGroupName, characteristic_group_spec,
    classify_functional_suffix, classify_modified_substituent_group, mark_free_valences,
    retained_functional_parent_class, select_principal_group,
};
use chemsema_nomenclature::graph::{BondKind, RadicalState};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn locant(value: usize) -> PrimeLocant {
    PrimeLocant::new(value, 0).unwrap()
}

fn substituent(parent: &str, locant: usize, order: FreeValenceOrder) -> SubstituentGroupName {
    SubstituentGroupName {
        parent: parent.into(),
        free_valences: vec![FreeValence { locant, order }],
        nondetachable_hydro: Vec::new(),
    }
}

#[test]
fn evidence_v2_p_31_2_3_3_2() {
    verified("en.iupac2013.p31.2.3.3.2", "P-31.2.3.3.2");
    let name = hydrogenation_prefix(
        "phenanthrene",
        HydrogenationOperation::Hydro,
        &[locant(9), locant(10)],
        false,
    )
    .unwrap();
    assert_eq!(parse_hydrogenation_prefix(&name).unwrap().2, "phenanthrene");
}

#[test]
fn evidence_v2_p_31_2_3_3_3() {
    verified("en.iupac2013.p31.2.3.3.3", "P-31.2.3.3.3");
    assert_eq!(
        classify_unsaturated_parent_hydride("spiro[4.5]dec"),
        chemsema_nomenclature::english::advanced::UnsaturatedParentHydrideClass::Spiro
    );
    assert_eq!(
        hydrogenation_prefix(
            "spiro[4.5]dec",
            HydrogenationOperation::Hydro,
            &[locant(6), locant(7)],
            false
        )
        .unwrap(),
        "6,7-dihydrospiro[4.5]dec"
    );
}

#[test]
fn evidence_v2_p_31_2_3_3_4() {
    verified("en.iupac2013.p31.2.3.3.4", "P-31.2.3.3.4");
    assert_eq!(
        hydrogenation_prefix(
            "cyclophane",
            HydrogenationOperation::Hydro,
            &[locant(1), locant(2)],
            false
        )
        .unwrap(),
        "1,2-dihydrocyclophane"
    );
}

#[test]
fn evidence_v2_p_31_2_3_3_5() {
    verified("en.iupac2013.p31.2.3.3.5", "P-31.2.3.3.5");
    let name = hydrogenation_prefix(
        "biphenyl",
        HydrogenationOperation::Hydro,
        &[locant(2), locant(3)],
        false,
    )
    .unwrap();
    assert_eq!(parse_hydrogenation_prefix(&name).unwrap().2, "biphenyl");
}

#[test]
fn evidence_v2_p_31_2_4() {
    verified("en.iupac2013.p31.2.4", "P-31.2.4");
    let graph = parse_smiles("CC").unwrap();
    let changed = modify_hydrogenation_graph(
        &graph,
        &[["a1".into(), "a2".into()]],
        HydrogenationOperation::Dehydro,
    )
    .unwrap();
    assert_eq!(changed.bonds[0].kind, BondKind::Double);
}

#[test]
fn evidence_v2_p_32_0() {
    verified("en.iupac2013.p32.0", "P-32.0");
    let value = substituent("cyclohex-2-en", 1, FreeValenceOrder::Single);
    assert_eq!(
        SubstituentGroupName::parse(&value.render().unwrap()).unwrap(),
        value
    );
}

#[test]
fn evidence_v2_p_32_1_2() {
    verified("en.iupac2013.p-32.1.2", "P-32.1.2");
    let value = substituent("cyclohex-2-en", 1, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::UnsaturatedMonocyclic
    );
}

#[test]
fn evidence_v2_p_32_1_3() {
    verified("en.iupac2013.p-32.1.3", "P-32.1.3");
    let value = substituent("naphthalen", 2, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::FixedNumberingParent
    );
}

#[test]
fn evidence_v2_p_32_2_1() {
    verified("en.iupac2013.p-32.2.1", "P-32.2.1");
    let value = substituent("hexahydropyridin", 1, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::HydroHeteromonocycle
    );
}

#[test]
fn evidence_v2_p_32_2_2() {
    verified("en.iupac2013.p-32.2.2", "P-32.2.2");
    let value = substituent("9,10-dihydroanthracen", 9, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::HydroPolycyclicMancude
    );
}

#[test]
fn evidence_v2_p_32_2_3() {
    verified("en.iupac2013.p-32.2.3", "P-32.2.3");
    let mut value = substituent("pyridin", 1, FreeValenceOrder::Single);
    value.nondetachable_hydro = vec![4];
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::AddedIndicatedHydrogen
    );
}

#[test]
fn evidence_v2_p_32_3() {
    verified("en.iupac2013.p-32.3", "P-32.3");
    let value = substituent("vinyl", 1, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::RetainedUnsaturatedAcyclic
    );
}

#[test]
fn evidence_v2_p_32_4() {
    verified("en.iupac2013.p-32.4", "P-32.4");
    let value = substituent("inden", 1, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::RetainedPartiallySaturatedPolycyclic
    );
}

#[test]
fn evidence_v2_p_33_0() {
    verified("en.iupac2013.p-33.0", "P-33.0");
    assert_eq!(
        characteristic_group_spec(CharacteristicGroup::Alcohol).suffix,
        "ol"
    );
}

#[test]
fn evidence_v2_p_33_1() {
    verified("en.iupac2013.p-33.1", "P-33.1");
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
fn evidence_v2_p_33_2_1() {
    verified("en.iupac2013.p-33.2.1", "P-33.2.1");
    assert_eq!(
        classify_functional_suffix(CharacteristicGroup::Ketone, 1),
        FunctionalSuffixKind::Basic
    );
}

#[test]
fn evidence_v2_p_33_2_2() {
    verified("en.iupac2013.p-33.2.2", "P-33.2.2");
    assert_eq!(
        classify_functional_suffix(CharacteristicGroup::Imidamide, 1),
        FunctionalSuffixKind::DerivedPreferred
    );
}

#[test]
fn evidence_v2_p_33_3() {
    verified("en.iupac2013.p-33.3", "P-33.3");
    assert_eq!(
        classify_functional_suffix(CharacteristicGroup::Alcohol, 2),
        FunctionalSuffixKind::Cumulative
    );
}

#[test]
fn evidence_v2_p_34_0() {
    verified("en.iupac2013.p-34.0", "P-34.0");
    let value = FunctionalParentName {
        parent: "ethane".into(),
        group: CharacteristicGroup::Alcohol,
        locants: vec![1],
        replacements: vec![ChalcogenReplacement::Thio],
    };
    assert_eq!(
        FunctionalParentName::parse(&value.render().unwrap()).unwrap(),
        value
    );
}

#[test]
fn evidence_v2_p_34_1_1() {
    verified("en.iupac2013.p-34.1.1", "P-34.1.1");
    assert_eq!(
        retained_functional_parent_class("phenol").unwrap(),
        FunctionalParentClass::RetainedOrganicByClass
    );
    let graph = parse_smiles("C").unwrap();
    let radical = mark_free_valences(&graph, &["a1".into()], FreeValenceOrder::Single).unwrap();
    assert_eq!(radical.atoms[0].radical, RadicalState::Doublet);
}
