use chemsema_nomenclature::english::{name_p61_10_fulminate, parse_p61_10_fulminate};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p61_10_formonitrile_oxide_source_example_is_bidirectional() {
    let name = "formonitrile oxide";
    let parsed_direct = parse_p61_10_fulminate(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p61_10_fulminate(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-61.10")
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
            .warnings
            .iter()
            .any(|warning| warning.contains("not whole-leaf completion"))
    );
}

#[test]
fn p61_10_rejects_ambiguous_fulminate_names() {
    assert!(parse_p61_10_fulminate("fulminic acid").is_err());
    assert!(parse_p61_10_fulminate("isofulminic acid").is_err());
    assert!(parse_p61_10_fulminate("fulminato").is_err());
    assert!(parse_p61_10_fulminate("isofulminato").is_err());
}

#[test]
fn p61_10_structure_to_name_is_storage_order_invariant() {
    let graph = parse_p61_10_fulminate("formonitrile oxide").unwrap().graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p61_10_fulminate(&reordered).unwrap().name,
        "formonitrile oxide"
    );
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
