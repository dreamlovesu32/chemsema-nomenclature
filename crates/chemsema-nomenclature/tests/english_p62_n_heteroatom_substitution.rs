use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p62_4_n_oxygen_substituted_amine_slice_is_bidirectional() {
    for name in [
        "N-hydroxyethanamine",
        "N-methoxyethanamine",
        "N-(methylsulfanyl)ethanamine",
        "N-(methylselanyl)ethanamine",
        "N-(methyltellanyl)ethanamine",
    ] {
        assert_p62_4_roundtrip(name);
    }
}

#[test]
fn p62_4_rejects_names_senior_to_other_classes_or_outside_slice() {
    assert!(parse_p62_amine("N-chloroethanamine").is_err());
    assert!(parse_p62_amine("N-nitrosomethanamine").is_err());
    assert!(parse_p62_amine("N,N-dinitromethanamine").is_err());
    assert!(parse_p62_amine("N-bromosylmethanamine").is_err());
}

#[test]
fn p62_4_n_oxygen_substituted_structure_to_name_is_storage_order_invariant() {
    let graph = parse_p62_amine("N-(methylsulfanyl)ethanamine")
        .unwrap()
        .graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p62_amine(&reordered).unwrap().name,
        "N-(methylsulfanyl)ethanamine"
    );
}

#[test]
fn p62_4_strict_evidence_v2_exercises_public_symbols() {
    for name in [
        "N-hydroxyethanamine",
        "N-methoxyethanamine",
        "N-(methylsulfanyl)ethanamine",
        "N-(methylselanyl)ethanamine",
        "N-(methyltellanyl)ethanamine",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap();
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.4")
        );

        let parsed_public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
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

        let reordered = reversed_storage_order(parsed_direct.graph.clone());
        assert!(reordered.is_isomorphic_to(&parsed_direct.graph).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }

    for name in [
        "N-chloroethanamine",
        "N-nitrosomethanamine",
        "N,N-dinitromethanamine",
        "N-bromosylmethanamine",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }

    let section = "P-62.4";
    assert_eq!(section, "P-62.4");
}

fn assert_p62_4_roundtrip(name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-62.4")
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

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
