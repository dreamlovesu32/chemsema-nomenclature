use chemsema_nomenclature::english::{name_p61_3_2_hetero_halogen, parse_p61_3_2_hetero_halogen};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p61_3_2_mononuclear_heteroatom_halogen_slice_is_bidirectional() {
    let section = "P-61.3.2";
    assert_eq!(section, "P-61.3.2");
    // Frozen P-12.1/.2 and P-16.5.1.3.1: C-free names are
    // preselected, and later parent substituents require parentheses.
    // Independent structures protecting these corrections are in
    // mononuclear_mapped_plan.rs; no test is removed to hide the old mismatch.
    for (name, kind) in [
        ("chlorosilane", NameKind::Systematic),
        ("dichlorosilane", NameKind::Systematic),
        ("bromo(chloro)silane", NameKind::Systematic),
        ("chlorodi(methyl)borane", NameKind::Preferred),
        ("trichloroborane", NameKind::Systematic),
        ("fluorogermane", NameKind::Systematic),
        ("iodostannane", NameKind::Systematic),
        ("trichloro(iodomethyl)silane", NameKind::Preferred),
        ("difluoro(methylidene)germane", NameKind::Preferred),
        ("perchlorylbenzene", NameKind::Preferred),
        ("iodosylbenzene", NameKind::Preferred),
    ] {
        assert_p61_3_2_roundtrip(name, kind);
    }
}

#[test]
fn p61_3_2_rejects_seniority_exceptions_and_noncanonical_order() {
    let section = "P-61.3.2";
    assert_eq!(section, "P-61.3.2");
    assert!(parse_p61_3_2_hetero_halogen("chlorophosphane").is_err());
    assert!(parse_p61_3_2_hetero_halogen("chloromethane").is_err());
    assert!(parse_p61_3_2_hetero_halogen("chlorobromosilane").is_err());
    assert!(parse_p61_3_2_hetero_halogen("di(methyl)chloroborane").is_err());
    assert!(parse_p61_3_2_hetero_halogen("tetrachloroborane").is_err());
    assert!(parse_p61_3_2_hetero_halogen("dimethylboranyl chloride").is_err());
    assert!(parse_p61_3_2_hetero_halogen("methylhypochlorous amide").is_err());
    assert!(parse_p61_3_2_hetero_halogen("N-chloromethanamine").is_err());
    assert!(parse_p61_3_2_hetero_halogen("methylphosphinous chloride").is_err());
    assert!(parse_p61_3_2_hetero_halogen("chloro(methyl)phosphane").is_err());
    assert!(parse_p61_3_2_hetero_halogen("methyl thiohypochlorite").is_err());
    assert!(parse_p61_3_2_hetero_halogen("chlorosobenzene").is_err());
    assert!(parse_p61_3_2_hetero_halogen("chloroxybenzene").is_err());
}

#[test]
fn p61_3_2_structure_to_name_is_storage_order_invariant() {
    let section = "P-61.3.2";
    assert_eq!(section, "P-61.3.2");
    for (name, kind) in [
        ("bromo(chloro)silane", NameKind::Systematic),
        ("trichloro(iodomethyl)silane", NameKind::Preferred),
        ("difluoro(methylidene)germane", NameKind::Preferred),
        ("perchlorylbenzene", NameKind::Preferred),
        ("iodosylbenzene", NameKind::Preferred),
    ] {
        let graph = parse_p61_3_2_hetero_halogen(name).unwrap().graph;
        let reordered = reversed_storage_order(graph.clone());
        assert!(graph.is_isomorphic_to(&reordered).unwrap());
        assert_eq!(name_p61_3_2_hetero_halogen(&reordered).unwrap().name, name);
        assert_eq!(
            structure_to_name(
                &reordered,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap()
            .name,
            name
        );
    }
}

fn assert_p61_3_2_roundtrip(name: &str, kind: NameKind) {
    let parsed_direct = parse_p61_3_2_hetero_halogen(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p61_3_2_hetero_halogen(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-61.3.2")
    );
    validate_decision_trace(&named_direct.decisions).unwrap();

    let parsed_public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
    .unwrap();
    assert_eq!(parsed_public.canonical_name, name);
    assert!(
        parsed_public
            .graph
            .is_isomorphic_to(&parsed_direct.graph)
            .unwrap()
    );

    let named_public = structure_to_name(
        &parsed_public.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind,
        },
    )
    .unwrap();
    assert_eq!(named_public.name, name);
    assert!(named_public.warnings.is_empty());
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}

#[test]
fn p61_3_2_polynuclear_parent_algorithm_remains_a_required_independent_target() {
    // The former source-name row is retired, but its real chemical capability
    // remains required. Do not ignore this test or replace its target with a
    // parser-produced graph. P-61.3.2.1 prints H2P-PH-Cl; P-12.2 makes this
    // carbon-free name preselected rather than an organic PIN.
    use chemsema_nomenclature::graph::*;
    let target = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "p1".into(),
                atomic_number: 15,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "p2".into(),
                atomic_number: 15,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 1,
            },
            AtomV1 {
                id: "cl".into(),
                atomic_number: 17,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "p-p".into(),
                atoms: ["p1".into(), "p2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "p-cl".into(),
                atoms: ["p2".into(), "cl".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: vec!["p1".into(), "p2".into(), "cl".into()],
            count: 1,
        }],
        stereo: vec![],
        assumptions: vec![],
    };
    let parsed = parse_p61_3_2_hetero_halogen("chlorodiphosphane")
        .expect("real polynuclear-parent algorithm still required");
    assert!(target.is_isomorphic_to(&parsed.graph).unwrap());
    assert_eq!(
        name_p61_3_2_hetero_halogen(&target).unwrap().name,
        "chlorodiphosphane"
    );
    let named = structure_to_name(
        &target,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        },
    )
    .unwrap();
    assert_eq!(named.name, "chlorodiphosphane");
    assert_eq!(
        named.iupac_designation(),
        Some(chemsema_nomenclature::english::general::NameDesignation::Preselected)
    );
}
