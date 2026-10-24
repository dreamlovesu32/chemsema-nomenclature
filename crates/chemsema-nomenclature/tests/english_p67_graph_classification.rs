use chemsema_nomenclature::english::specialized::{
    P67NoncarbonOxoacidRoute, classify_p67_noncarbon_oxoacid_graph,
};
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};

fn atom(id: &str, atomic_number: u8, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn bond(id: &str, left: &str, right: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    }
}

fn graph(atoms: Vec<AtomV1>, bonds: Vec<BondV1>) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: vec![],
        assumptions: vec![],
    }
}

#[test]
fn p67_1_detects_preselected_mononuclear_noncarbon_oxoacid_skeleton() {
    let nitric_acid_pattern = graph(
        vec![atom("n", 7, 0), atom("o1", 8, 0), atom("o2", 8, 1)],
        vec![
            bond("b1", "n", "o1", BondKind::Double),
            bond("b2", "n", "o2", BondKind::Single),
        ],
    );

    let class = classify_p67_noncarbon_oxoacid_graph(&nitric_acid_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P67NoncarbonOxoacidRoute::PreselectedMononuclearAcid
    );
    assert!(class.source_sections.contains(&"P-67.1.1"));
}

#[test]
fn p67_1_2_detects_functional_replacement_and_acid_halide_derivatives() {
    let thioacid_pattern = graph(
        vec![atom("p", 15, 0), atom("o", 8, 1), atom("s", 16, 1)],
        vec![
            bond("b1", "p", "o", BondKind::Single),
            bond("b2", "p", "s", BondKind::Double),
        ],
    );
    let class = classify_p67_noncarbon_oxoacid_graph(&thioacid_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P67NoncarbonOxoacidRoute::FunctionalReplacementInfix
    );
    assert!(class.source_sections.contains(&"P-67.1.2.3"));

    let acid_chloride_pattern = graph(
        vec![atom("s", 16, 0), atom("o", 8, 0), atom("cl", 17, 0)],
        vec![
            bond("b1", "s", "o", BondKind::Double),
            bond("b2", "s", "cl", BondKind::Single),
        ],
    );
    let class = classify_p67_noncarbon_oxoacid_graph(&acid_chloride_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P67NoncarbonOxoacidRoute::AcidHalideOrPseudohalide
    );
    assert_eq!(class.source_sections, vec!["P-67.1.2.5", "P-67.2.3"]);
}

#[test]
fn p67_1_2_6_detects_amide_or_hydrazide_derivative_route() {
    let sulfamide_pattern = graph(
        vec![atom("s", 16, 0), atom("o", 8, 0), atom("n", 7, 2)],
        vec![
            bond("b1", "s", "o", BondKind::Double),
            bond("b2", "s", "n", BondKind::Single),
        ],
    );

    let class = classify_p67_noncarbon_oxoacid_graph(&sulfamide_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P67NoncarbonOxoacidRoute::AmideHydrazideOrAmidineDerivative
    );
    assert_eq!(class.source_sections, vec!["P-67.1.2.6", "P-67.2.4"]);
}

#[test]
fn p67_1_3_detects_ester_or_anhydride_like_oxygen_linkage() {
    let sulfate_ester_pattern = graph(
        vec![
            atom("s", 16, 0),
            atom("o1", 8, 0),
            atom("o2", 8, 0),
            atom("c", 6, 3),
        ],
        vec![
            bond("b1", "s", "o1", BondKind::Double),
            bond("b2", "s", "o2", BondKind::Single),
            bond("b3", "o2", "c", BondKind::Single),
        ],
    );

    let class = classify_p67_noncarbon_oxoacid_graph(&sulfate_ester_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(class.route, P67NoncarbonOxoacidRoute::SaltEsterOrAnhydride);
    assert_eq!(class.source_sections, vec!["P-67.1.3", "P-67.2.5"]);
}

#[test]
fn p67_2_detects_oxygen_bridged_polynuclear_noncarbon_oxoacid_centers() {
    let disulfate_like_pattern = graph(
        vec![
            atom("s1", 16, 0),
            atom("s2", 16, 0),
            atom("bridge", 8, 0),
            atom("o1", 8, 1),
            atom("o2", 8, 1),
        ],
        vec![
            bond("b1", "s1", "bridge", BondKind::Single),
            bond("b2", "bridge", "s2", BondKind::Single),
            bond("b3", "s1", "o1", BondKind::Double),
            bond("b4", "s2", "o2", BondKind::Double),
        ],
    );

    let class = classify_p67_noncarbon_oxoacid_graph(&disulfate_like_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(class.route, P67NoncarbonOxoacidRoute::PolynuclearAcid);
    assert_eq!(class.source_sections, vec!["P-67.2.1", "P-67.3.1"]);
}
