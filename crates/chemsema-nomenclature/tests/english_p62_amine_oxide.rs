use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p62_5_tertiary_amine_n_oxide_slice_is_bidirectional() {
    assert_p62_amine_oxide_roundtrip("N,N-dimethylmethanamine N-oxide");
}

#[test]
fn p62_5_rejects_functional_class_and_zwitterion_alternatives_in_preferred_slice() {
    assert!(parse_p62_amine("trimethylamine oxide").is_err());
    assert!(parse_p62_amine("(trimethyl)amine oxide").is_err());
    assert!(parse_p62_amine("trimethylazaniumyl oxide").is_err());
}

#[test]
fn p62_5_amine_oxide_structure_to_name_is_storage_order_invariant() {
    let graph = parse_p62_amine("N,N-dimethylmethanamine N-oxide")
        .unwrap()
        .graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p62_amine(&reordered).unwrap().name,
        "N,N-dimethylmethanamine N-oxide"
    );
}

fn assert_p62_amine_oxide_roundtrip(name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-62.5")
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

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
