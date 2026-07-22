use chemsema_nomenclature::english::{name_p61_10_fulminate, parse_p61_10_fulminate};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p61_10_formonitrile_oxide_source_example_is_bidirectional() {
    let section = "P-61.10";
    assert_eq!(section, "P-61.10");
    let name = "formonitrile oxide";
    assert_p61_10_roundtrip(name);
}

#[test]
fn p61_10_hydroxylamine_isomer_source_example_is_bidirectional() {
    let section = "P-61.10";
    assert_eq!(section, "P-61.10");
    let name = "N-hydroxy-λ2-methanamine";
    assert_p61_10_roundtrip(name);
}

fn assert_p61_10_roundtrip(name: &str) {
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
    assert!(named_public.warnings.is_empty());
}

#[test]
fn p61_10_rejects_ambiguous_fulminate_names() {
    let section = "P-61.10";
    assert_eq!(section, "P-61.10");
    assert!(parse_p61_10_fulminate("fulminic acid").is_err());
    assert!(parse_p61_10_fulminate("isofulminic acid").is_err());
    assert!(parse_p61_10_fulminate("fulminato").is_err());
    assert!(parse_p61_10_fulminate("isofulminato").is_err());
    assert!(parse_p61_10_fulminate("(oxo-λ5-azanylidyne)methyl").is_err());
    assert!(parse_p61_10_fulminate("(λ2-methylideneamino)oxy").is_err());
    assert!(parse_p61_10_fulminate("λ2-methylidenehydroxylamine").is_err());
}

#[test]
fn p61_10_structure_to_name_is_storage_order_invariant() {
    let section = "P-61.10";
    assert_eq!(section, "P-61.10");
    for name in ["formonitrile oxide", "N-hydroxy-λ2-methanamine"] {
        let graph = parse_p61_10_fulminate(name).unwrap().graph;
        let reordered = reversed_storage_order(graph.clone());
        assert!(graph.is_isomorphic_to(&reordered).unwrap());
        assert_eq!(name_p61_10_fulminate(&reordered).unwrap().name, name);
        assert_eq!(
            structure_to_name(
                &reordered,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            name
        );
    }
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
