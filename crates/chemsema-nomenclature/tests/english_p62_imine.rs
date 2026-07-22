use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions,
    name_to_structure, structure_to_name,
};

#[test]
fn p62_3_1_simple_imine_suffix_slice_is_bidirectional() {
    for name in [
        "methanimine",
        "ethanimine",
        "hexan-1-imine",
        "N-methylethanimine",
    ] {
        assert_p62_imine_roundtrip(name);
    }
}

#[test]
fn p62_3_1_imine_slice_rejects_alternative_or_unimplemented_forms() {
    assert!(parse_p62_amine("N-ethylidenemethanamine").is_err());
    assert!(parse_p62_amine("N-ethylidene(methyl)amine").is_err());
    assert!(parse_p62_amine("naphthalene-1,4-diimine").is_err());
    assert!(parse_p62_amine("dicyclohexylmethanediimine").is_err());
}

#[test]
fn p62_3_1_imine_structure_to_name_is_storage_order_invariant() {
    let graph = parse_p62_amine("N-methylethanimine").unwrap().graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p62_amine(&reordered).unwrap().name,
        "N-methylethanimine"
    );
}

fn assert_p62_imine_roundtrip(name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-62.3.1")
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

#[test]
fn p62_3_1_unsupported_public_forms_stay_unsupported() {
    let error = name_to_structure(&NameInput {
        name: "naphthalene-1,4-diimine".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect_err("unsupported diimine boundary");
    assert!(matches!(error, NamingFailure::Unsupported { .. }));
}
