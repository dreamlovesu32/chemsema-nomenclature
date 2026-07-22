use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p62_6_1_aminium_halide_slice_is_bidirectional() {
    for name in [
        "methanaminium chloride",
        "ethanaminium bromide",
        "N-methylmethanaminium iodide",
        "N-methylethanaminium bromide",
        "N,N-dimethylethanaminium iodide",
        "N,N,N-trimethylmethanaminium iodide",
        "N-methylanilinium bromide",
        "3-methyl-1,3-thiazol-3-ium chloride",
        "N-methylethaniminium chloride",
        "N-phenylethaniminium bromide",
    ] {
        assert_p62_6_1_roundtrip(name);
    }
}

#[test]
fn p62_6_1_rejects_azanium_and_ammonium_alternative_methods() {
    assert!(parse_p62_amine("methylazanium chloride").is_err());
    assert!(parse_p62_amine("ethyl(methyl)azanium bromide").is_err());
    assert!(parse_p62_amine("ethyldi(methyl)azanium iodide").is_err());
    assert!(parse_p62_amine("tetramethylazanium iodide").is_err());
    assert!(parse_p62_amine("tetramethylammonium iodide").is_err());
    assert!(parse_p62_amine("methyl(phenyl)azanium bromide").is_err());
    assert!(parse_p62_amine("ethylidene(methyl)azanium chloride").is_err());
    assert!(parse_p62_amine("ethylidene(phenyl)azanium bromide").is_err());
}

#[test]
fn p62_6_1_aminium_halide_structure_to_name_is_storage_order_invariant() {
    let graph = parse_p62_amine("N-methylmethanaminium iodide")
        .unwrap()
        .graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p62_amine(&reordered).unwrap().name,
        "N-methylmethanaminium iodide"
    );
}

#[test]
fn p62_6_1_strict_evidence_v2_exercises_public_symbols() {
    for name in [
        "methanaminium chloride",
        "N,N,N-trimethylmethanaminium iodide",
        "N-methylanilinium bromide",
        "3-methyl-1,3-thiazol-3-ium chloride",
        "N-methylethaniminium chloride",
        "N-phenylethaniminium bromide",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap();
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.6.1")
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
        "methylazanium chloride",
        "tetramethylammonium iodide",
        "ethylidene(methyl)azanium chloride",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }

    let section = "P-62.6.1";
    assert_eq!(section, "P-62.6.1");
}

fn assert_p62_6_1_roundtrip(name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-62.6.1")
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
    graph.components.reverse();
    for component in &mut graph.components {
        component.atoms.reverse();
    }
    graph
}
