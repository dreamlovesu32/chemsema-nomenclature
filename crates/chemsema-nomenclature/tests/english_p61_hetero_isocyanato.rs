use chemsema_nomenclature::english::{name_p61_8_hetero_isocyanato, parse_p61_8_hetero_isocyanato};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p61_8_heteroatom_parent_isocyanato_slice_is_bidirectional() {
    let section = "P-61.8";
    assert_eq!(section, "P-61.8");
    for name in [
        "isocyanatoborane",
        "isothiocyanatosilane",
        "diisocyanatosilane",
        "isocyanatoisothiocyanatosilane",
        "isoselenocyanatogermane",
        "isotellurocyanatostannane",
    ] {
        assert_p61_8_hetero_roundtrip(name);
    }
}

#[test]
fn p61_8_heteroatom_parent_slice_rejects_functional_class_and_noncanonical_names() {
    let section = "P-61.8";
    assert_eq!(section, "P-61.8");
    assert!(parse_p61_8_hetero_isocyanato("boranyl isocyanate").is_err());
    assert!(parse_p61_8_hetero_isocyanato("silane isothiocyanate").is_err());
    assert!(parse_p61_8_hetero_isocyanato("isothiocyanatoisocyanatosilane").is_err());
    assert!(parse_p61_8_hetero_isocyanato("tetraisocyanatoborane").is_err());
    assert!(parse_p61_8_hetero_isocyanato("isocyanatophosphane").is_err());
    assert!(parse_p61_8_hetero_isocyanato("isocyanatoarsane").is_err());
    assert!(parse_p61_8_hetero_isocyanato("isocyanatostibane").is_err());
}

#[test]
fn p61_8_heteroatom_parent_structure_to_name_is_storage_order_invariant() {
    let section = "P-61.8";
    assert_eq!(section, "P-61.8");
    let graph = parse_p61_8_hetero_isocyanato("isocyanatoisothiocyanatosilane")
        .unwrap()
        .graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p61_8_hetero_isocyanato(&reordered).unwrap().name,
        "isocyanatoisothiocyanatosilane"
    );
}

fn assert_p61_8_hetero_roundtrip(name: &str) {
    let parsed_direct = parse_p61_8_hetero_isocyanato(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p61_8_hetero_isocyanato(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-61.8")
    );
    validate_decision_trace(&named_direct.decisions).unwrap();

    let parsed_public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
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
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named_public.name, name);
    assert!(
        named_public
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-61.8")
    );
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
