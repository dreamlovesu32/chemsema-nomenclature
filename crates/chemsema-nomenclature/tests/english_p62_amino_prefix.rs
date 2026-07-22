use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p62_2_3_amino_prefix_carboxylic_acid_slice_is_bidirectional() {
    assert_p62_2_3_roundtrip("3-aminopropanoic acid");
}

#[test]
fn p62_2_3_source_examples_are_bidirectional() {
    for name in [
        "2-(aminomethyl)propane-1,3-diamine",
        "3-anilinobenzoic acid",
        "3-(N-methylanilino)phenol",
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one",
        "4,4-bis(methylamino)butanoic acid",
        "N,N-disilylglycine",
    ] {
        assert_p62_2_3_roundtrip(name);
    }
}

#[test]
fn p62_2_3_rejects_azanyl_general_alternative_in_preferred_slice() {
    assert!(parse_p62_amine("3-azanylpropanoic acid").is_err());
    assert!(parse_p62_amine("2-aminopropanoic acid").is_err());
    assert!(parse_p62_amine("2-(azanylmethyl)propane-1,3-diamine").is_err());
    assert!(parse_p62_amine("3-(phenylamino)benzoic acid").is_err());
    assert!(parse_p62_amine("3-[methyl(phenyl)amino]phenol").is_err());
    assert!(parse_p62_amine("3-amino-2-thioxo-1,3-thiazolidin-4-one").is_err());
    assert!(parse_p62_amine("4,4-bis(methylazanyl)butanoic acid").is_err());
    assert!(parse_p62_amine("(disilylamino)acetic acid").is_err());
    assert!(parse_p62_amine("(disilylazanyl)acetic acid").is_err());
    assert!(parse_p62_amine("(disilazan-2-yl)acetic acid").is_err());
    assert!(parse_p62_amine("(silylamino)silyl").is_err());
    assert!(parse_p62_amine("(silylazanyl)silyl").is_err());
    assert!(parse_p62_amine("disilazan-1-yl").is_err());
}

#[test]
fn p62_2_3_amino_prefix_structure_to_name_is_storage_order_invariant() {
    let graph = parse_p62_amine("3-aminopropanoic acid").unwrap().graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p62_amine(&reordered).unwrap().name,
        "3-aminopropanoic acid"
    );
}

#[test]
fn p62_2_3_strict_evidence_v2_exercises_public_and_domain_symbols() {
    for name in [
        "3-aminopropanoic acid",
        "2-(aminomethyl)propane-1,3-diamine",
        "3-anilinobenzoic acid",
        "3-(N-methylanilino)phenol",
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one",
        "4,4-bis(methylamino)butanoic acid",
        "N,N-disilylglycine",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap();
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.2.3")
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

    for rejected in [
        "3-azanylpropanoic acid",
        "3-(phenylamino)benzoic acid",
        "3-[methyl(phenyl)amino]phenol",
        "(disilylazanyl)acetic acid",
    ] {
        assert!(parse_p62_amine(rejected).is_err());
    }
}

fn assert_p62_2_3_roundtrip(name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-62.2.3")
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
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
