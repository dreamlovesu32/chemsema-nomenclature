use chemsema_nomenclature::english::specialized::{
    P68OrganoelementRoute, classify_p68_organoelement_graph,
};
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use chemsema_nomenclature::smiles::parse_smiles;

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
fn p68_1_detects_boron_parent_hydride_and_functional_or_adduct_routes() {
    let methylborane = parse_smiles("CB").unwrap();
    let class = classify_p68_organoelement_graph(&methylborane)
        .unwrap()
        .unwrap();
    assert_eq!(class.route, P68OrganoelementRoute::BoronParentHydride);
    assert_eq!(
        class.source_sections,
        vec!["P-68.1.1", "P-68.1.2", "P-68.1.3"]
    );

    let borinic_oxygen_pattern = graph(
        vec![atom("b", 5, 1), atom("c", 6, 3), atom("o", 8, 1)],
        vec![
            bond("b1", "c", "b", BondKind::Single),
            bond("b2", "b", "o", BondKind::Single),
        ],
    );
    let class = classify_p68_organoelement_graph(&borinic_oxygen_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P68OrganoelementRoute::BoronFunctionalParentOrLewisAdduct
    );
    assert!(class.source_sections.contains(&"P-68.1.6.1"));
}

#[test]
fn p68_2_detects_group14_parent_hydride_and_functional_routes() {
    let silane_substituent = parse_smiles("C[SiH3]").unwrap();
    let class = classify_p68_organoelement_graph(&silane_substituent)
        .unwrap()
        .unwrap();
    assert_eq!(class.route, P68OrganoelementRoute::Group14ParentHydride);
    assert_eq!(
        class.source_sections,
        vec!["P-68.2.1", "P-68.2.2", "P-68.2.3"]
    );

    let silanol = graph(
        vec![atom("si", 14, 2), atom("c", 6, 3), atom("o", 8, 1)],
        vec![
            bond("b1", "c", "si", BondKind::Single),
            bond("b2", "si", "o", BondKind::Single),
        ],
    );
    let class = classify_p68_organoelement_graph(&silanol).unwrap().unwrap();
    assert_eq!(
        class.route,
        P68OrganoelementRoute::Group14FunctionalOrSubstitutive
    );
    assert_eq!(
        class.source_sections,
        vec!["P-68.2.4", "P-68.2.5", "P-68.2.6"]
    );
}

#[test]
fn p68_3_detects_nitrogen_family_and_heavier_group15_routes() {
    let hydroxylamine_pattern = graph(
        vec![atom("n", 7, 2), atom("o", 8, 1)],
        vec![bond("b1", "n", "o", BondKind::Single)],
    );
    let class = classify_p68_organoelement_graph(&hydroxylamine_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(class.route, P68OrganoelementRoute::NitrogenHydrideFamily);
    assert_eq!(class.source_sections, vec!["P-68.3.1.1"]);

    let phosphane_pattern = parse_smiles("CP").unwrap();
    let class = classify_p68_organoelement_graph(&phosphane_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P68OrganoelementRoute::PhosphorusArsenicAntimonyBismuthFamily
    );
    assert_eq!(
        class.source_sections,
        vec!["P-68.3.2.1", "P-68.3.2.2", "P-68.3.2.3"]
    );
}

#[test]
fn p68_4_detects_chalcogen_chains_and_functional_families() {
    let disulfane_pattern = parse_smiles("CSSC").unwrap();
    let class = classify_p68_organoelement_graph(&disulfane_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P68OrganoelementRoute::ChalcogenChainOrFunctionalFamily
    );
    assert_eq!(class.source_sections, vec!["P-68.4.1", "P-68.4.2"]);

    let sulfoxide_pattern = graph(
        vec![atom("s", 16, 0), atom("c", 6, 3), atom("o", 8, 0)],
        vec![
            bond("b1", "c", "s", BondKind::Single),
            bond("b2", "s", "o", BondKind::Double),
        ],
    );
    let class = classify_p68_organoelement_graph(&sulfoxide_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P68OrganoelementRoute::ChalcogenChainOrFunctionalFamily
    );
    assert!(class.source_sections.contains(&"P-68.4.3.2"));
}

#[test]
fn p68_5_detects_halogen_acid_or_amide_patterns_without_promoting_simple_haloalkanes() {
    let hypoiodous_pattern = graph(
        vec![atom("i", 53, 0), atom("o", 8, 1)],
        vec![bond("b1", "i", "o", BondKind::Single)],
    );
    let class = classify_p68_organoelement_graph(&hypoiodous_pattern)
        .unwrap()
        .unwrap();
    assert_eq!(class.route, P68OrganoelementRoute::HalogenOrganicCompound);
    assert_eq!(
        class.source_sections,
        vec!["P-68.5.1", "P-68.5.2", "P-68.5.3"]
    );

    let chloroethane = parse_smiles("CCCl").unwrap();
    assert!(
        classify_p68_organoelement_graph(&chloroethane)
            .unwrap()
            .is_none()
    );
}
