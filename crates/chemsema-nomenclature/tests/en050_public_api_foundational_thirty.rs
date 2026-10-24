use std::collections::BTreeMap;

use chemsema_nomenclature::english::fundamentals::Element;
use chemsema_nomenclature::english::general::{multiplicative_parent_name, subtractive_suffix};
use chemsema_nomenclature::english::orthography::functional_replacement_junction;
use chemsema_nomenclature::english::parent_graph::ParentHydrideSkeleton;
use chemsema_nomenclature::english::polycycles::{
    Bridge, VonBaeyerDescriptor, name_von_baeyer_parent,
};
use chemsema_nomenclature::graph::ChemicalGraphV1;
use chemsema_nomenclature::rules::{
    ENGLISH_HYDROCARBON_RULES, RuleDirection, validate_decision_trace,
};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}

fn assert_registered_public_rule(section: &str) {
    assert!(
        ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
            rule.source_section == section && rule.direction == RuleDirection::Both
        })
    );
}

fn mononuclear(element: Element, bonding_number: u8) -> ChemicalGraphV1 {
    ParentHydrideSkeleton::mononuclear(element, bonding_number)
        .unwrap()
        .to_chemical_graph()
        .unwrap()
}

fn tricyclo_descriptor() -> VonBaeyerDescriptor {
    VonBaeyerDescriptor {
        ring_count: 3,
        main_bridges: [5, 1, 1],
        secondary_bridges: vec![Bridge {
            atom_count: 1,
            attachments: (3, 5),
            independent: true,
        }],
        total_atoms: 10,
    }
}

fn relabel_and_reverse(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut changed = graph.clone();
    let mapping: BTreeMap<String, String> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                format!("x{}", graph.atoms.len().saturating_sub(index)),
            )
        })
        .collect();
    changed.atoms.reverse();
    for atom in &mut changed.atoms {
        atom.id = mapping[&atom.id].clone();
    }
    changed.bonds.reverse();
    for (index, bond) in changed.bonds.iter_mut().enumerate() {
        bond.id = format!("y{}", index + 1);
        bond.atoms = [
            mapping[&bond.atoms[1]].clone(),
            mapping[&bond.atoms[0]].clone(),
        ];
    }
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
    }
    changed
}

fn assert_public_roundtrip_cites(
    section: &str,
    graph: ChemicalGraphV1,
    expected: &str,
    kind: NameKind,
) {
    assert_registered_public_rule(section);

    let named = structure_to_name(&graph, &options(kind)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, kind);
    validate_decision_trace(&named.decisions).unwrap();
    assert_no_internal_parse_rule_ids(&named.decisions);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from structure_to_name trace for {expected}: {:?}",
        named.decisions
    );

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, kind);
    validate_decision_trace(&parsed.decisions).unwrap();
    assert_no_internal_parse_rule_ids(&parsed.decisions);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from name_to_structure trace for {expected}: {:?}",
        parsed.decisions
    );

    let relabeled = relabel_and_reverse(&graph);
    assert_eq!(
        structure_to_name(&relabeled, &options(kind)).unwrap().name,
        expected
    );
}

fn assert_no_internal_parse_rule_ids(decisions: &[chemsema_nomenclature::RuleDecision]) {
    assert!(
        decisions
            .iter()
            .all(|decision| !decision.rule_id.contains(".parse.")),
        "public trace must cite auditable section rules, not internal parse tags: {decisions:?}"
    );
}

fn hexane() -> ChemicalGraphV1 {
    parse_smiles("CCCCCC").unwrap()
}

fn formic_acid() -> ChemicalGraphV1 {
    parse_smiles("C(=O)O").unwrap()
}

fn dimethylpentane() -> ChemicalGraphV1 {
    parse_smiles("CC(C)C(C)CC").unwrap()
}

fn butane_diol() -> ChemicalGraphV1 {
    parse_smiles("OCCC(O)C").unwrap()
}

fn chlorinated_hexane() -> ChemicalGraphV1 {
    parse_smiles("CCCCC(Cl)C").unwrap()
}

fn tricyclodecane() -> (ChemicalGraphV1, String) {
    let graph = tricyclo_descriptor().hydrocarbon_graph().unwrap();
    let expected = name_von_baeyer_parent(&graph).unwrap().preferred_name;
    (graph, expected)
}

#[test]
fn en050_p_10_organic_scope_boundary_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-10", hexane(), "hexane", NameKind::Preferred);
}

#[test]
fn en050_p_11_supported_organic_scope_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-11", hexane(), "hexane", NameKind::Preferred);
}

#[test]
fn en050_p_12_1_preferred_name_classification_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-12.1", hexane(), "hexane", NameKind::Preferred);
}

#[test]
fn en050_p_12_3_retained_name_classification_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-12.3", formic_acid(), "formic acid", NameKind::Retained);
}

#[test]
fn en050_p_12_4_single_canonical_methodology_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-12.4", hexane(), "hexane", NameKind::Preferred);
}

#[test]
fn en050_p_13_1_substitutive_pathway_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-13.1",
        butane_diol(),
        "butane-1,3-diol",
        NameKind::Preferred,
    );
}

#[test]
fn en050_p_13_4_1_subtractive_suffix_operation_is_not_a_characteristic_suffix() {
    assert_eq!(subtractive_suffix("meth", "H-radical").unwrap(), "methyl");

    let named = structure_to_name(&butane_diol(), &options(NameKind::Preferred)).unwrap();
    assert_eq!(named.name, "butane-1,3-diol");
    assert!(
        !named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.4.1"),
        "P-13.4.1 is subtractive suffix nomenclature, not a generic characteristic-suffix citation"
    );
}

#[test]
fn en050_p_13_4_2_is_not_inferred_from_an_ordinary_suffix() {
    let named = structure_to_name(&butane_diol(), &options(NameKind::Preferred)).unwrap();
    assert_eq!(named.name, "butane-1,3-diol");
    assert!(
        !named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.4.2"),
        "P-13.4.2 requires an actual subtractive ending change"
    );
}

#[test]
fn en050_p_13_6_multiplicative_operation_is_not_an_ordinary_di_prefix() {
    assert_eq!(
        multiplicative_parent_name("benzene", "methanediyl", &["1", "1'"]).unwrap(),
        "1,1'-methanediyldibenzene"
    );

    let named = structure_to_name(&dimethylpentane(), &options(NameKind::Preferred)).unwrap();
    assert_eq!(named.name, "2,3-dimethylpentane");
    assert!(
        !named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.6"),
        "P-13.6 is the multiplicative operation for repeated parent structures, not every di- prefix"
    );
}

#[test]
fn en050_p_14_1_1_parent_hydride_bonding_equivalent_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-14.1.1", hexane(), "hexane", NameKind::Preferred);
}

#[test]
fn en050_p_14_1_2_standard_bonding_number_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-14.1.2", hexane(), "hexane", NameKind::Preferred);
}

#[test]
fn en050_p_14_1_3_lambda_descriptor_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-14.1.3",
        mononuclear(Element::P, 5),
        "λ5-phosphane",
        NameKind::Systematic,
    );
}

#[test]
fn en050_p_15_1_1_parent_hydride_component_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-15.1.1", hexane(), "hexane", NameKind::Preferred);
}

#[test]
fn en050_p_15_1_2_functional_parent_component_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-15.1.2",
        butane_diol(),
        "butane-1,3-diol",
        NameKind::Preferred,
    );
}

#[test]
fn en050_p_15_1_3_suffix_component_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-15.1.3",
        butane_diol(),
        "butane-1,3-diol",
        NameKind::Preferred,
    );
}

#[test]
fn en050_p_15_1_4_ane_ene_yne_component_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-15.1.4",
        butane_diol(),
        "butane-1,3-diol",
        NameKind::Preferred,
    );
}

#[test]
fn en050_p_15_1_5_prefix_component_order_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-15.1.5",
        chlorinated_hexane(),
        "2-chlorohexane",
        NameKind::Preferred,
    );
}

#[test]
fn en050_p_15_1_7_public_component_assembly_is_public_roundtrip() {
    assert_public_roundtrip_cites("P-15.1.7.1", hexane(), "hexane", NameKind::Preferred);
}

#[test]
fn en050_p_16_2_2_full_stops_in_bridge_descriptor_are_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-16.2.2", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_16_5_2_square_brackets_in_bridge_descriptor_are_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-16.5.2", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_16_6_4_lambda_symbol_position_is_public_roundtrip() {
    assert_public_roundtrip_cites(
        "P-16.6.4",
        mononuclear(Element::P, 5),
        "λ5-phosphane",
        NameKind::Systematic,
    );
}

#[test]
fn en050_p_16_8_1_euphonic_o_is_functional_replacement_not_oxo_prefix() {
    assert_eq!(
        functional_replacement_junction("phosphon", "nitridic").unwrap(),
        "phosphononitridic"
    );

    let named = structure_to_name(
        &parse_smiles("CC(=O)CC(=O)O").unwrap(),
        &options(NameKind::Preferred),
    )
    .unwrap();
    assert_eq!(named.name, "3-oxobutanoic acid");
    assert!(
        !named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-16.8.1"),
        "P-16.8.1 is an euphonic-o rule for functional replacement, not the ordinary oxo prefix"
    );
}

#[test]
fn en050_p_23_1_von_baeyer_parent_is_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-23.1", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_23_2_1_bracketed_bridge_descriptor_is_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-23.2.1", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_23_2_4_bridge_order_is_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-23.2.4", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_23_2_5_bridgehead_numbering_is_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-23.2.5", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_23_2_6_1_secondary_bridge_scope_is_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-23.2.6.1", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_23_2_6_2_secondary_bridge_attachment_locants_are_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-23.2.6.2", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_23_2_6_3_secondary_bridge_ordering_is_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-23.2.6.3", graph, &expected, NameKind::Preferred);
}

#[test]
fn en050_p_23_2_6_4_secondary_bridge_positions_are_public_roundtrip() {
    let (graph, expected) = tricyclodecane();
    assert_public_roundtrip_cites("P-23.2.6.4", graph, &expected, NameKind::Preferred);
}
