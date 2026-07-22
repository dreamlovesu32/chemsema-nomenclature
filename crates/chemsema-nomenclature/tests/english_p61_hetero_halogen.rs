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
    for name in [
        "chlorosilane",
        "dichlorosilane",
        "bromochlorosilane",
        "chlorodi(methyl)borane",
        "trichloroborane",
        "fluorogermane",
        "iodostannane",
        "trichloro(iodomethyl)silane",
        "difluoro(methylidene)germane",
        "chlorodiphosphane",
        "perchlorylbenzene",
        "iodosylbenzene",
    ] {
        assert_p61_3_2_roundtrip(name);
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
    for name in [
        "bromochlorosilane",
        "trichloro(iodomethyl)silane",
        "difluoro(methylidene)germane",
        "chlorodiphosphane",
        "perchlorylbenzene",
        "iodosylbenzene",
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
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            name
        );
    }
}

fn assert_p61_3_2_roundtrip(name: &str) {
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
