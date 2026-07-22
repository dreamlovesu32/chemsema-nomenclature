use chemsema_nomenclature::english::{name_p61_6_heterone, parse_p61_6_heterone};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p61_6_phenyl_lambda5_phosphanedione_source_example_is_bidirectional() {
    let section = "P-61.6";
    assert_eq!(section, "P-61.6");
    let name = "phenyl-λ5-phosphanedione";
    assert_p61_6_roundtrip(name);
}

#[test]
fn p61_6_isobutylamino_arsanone_source_example_is_bidirectional() {
    let section = "P-61.6";
    assert_eq!(section, "P-61.6");
    let name = "[(2-methylpropyl)amino]arsanone";
    assert_p61_6_roundtrip(name);
}

#[test]
fn p61_6_constructed_senior_suffix_prefix_route_is_bidirectional() {
    let section = "P-61.6";
    assert_eq!(section, "P-61.6");
    let name = "3-(oxophosphanyl)propanoic acid";
    assert_p61_6_roundtrip(name);
}

fn assert_p61_6_roundtrip(name: &str) {
    let parsed_direct = parse_p61_6_heterone(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p61_6_heterone(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-61.6")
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
fn p61_6_rejects_obsolete_or_unsupported_heterone_names() {
    let section = "P-61.6";
    assert_eq!(section, "P-61.6");
    assert!(parse_p61_6_heterone("phosphobenzene").is_err());
    assert!(parse_p61_6_heterone("dioxo(phenyl)-λ5-phosphane").is_err());
    assert!(parse_p61_6_heterone("N-arsenoso-2-methylpropanamine").is_err());
    assert!(parse_p61_6_heterone("phosphocholine").is_err());
    assert!(parse_p61_6_heterone(" phenyl-λ5-phosphanedione").is_err());
}

#[test]
fn p61_6_structure_to_name_is_storage_order_invariant() {
    let section = "P-61.6";
    assert_eq!(section, "P-61.6");
    for name in [
        "phenyl-λ5-phosphanedione",
        "[(2-methylpropyl)amino]arsanone",
        "3-(oxophosphanyl)propanoic acid",
    ] {
        let graph = parse_p61_6_heterone(name).unwrap().graph;
        let reordered = reversed_storage_order(graph.clone());
        assert!(graph.is_isomorphic_to(&reordered).unwrap());
        assert_eq!(name_p61_6_heterone(&reordered).unwrap().name, name);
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
