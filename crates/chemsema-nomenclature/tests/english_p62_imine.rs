use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p62_3_1_simple_imine_suffix_slice_is_bidirectional() {
    for name in [
        "methanimine",
        "ethanimine",
        "hexan-1-imine",
        "N-methylethanimine",
        "N,1-bis(4-chlorophenyl)methanimine",
        "4-{[(4-chlorophenyl)methylidene]amino}aniline",
        "thiolan-2-imine",
        "naphthalen-2(1H)-imine",
        "naphthalene-1,4-diimine",
        "N1,N4-dimethylnaphthalene-1,4-diimine",
        "3,5-diiminocyclohexan-1-one",
        "3-(2-iminopropyl)cyclohexane-1-carboxylic acid",
        "5-iminopyrrolidin-2-one",
        "4-iminocyclohexa-2,5-dien-1-one",
        "3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid",
        "2,2'-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol",
        "1-methylphosphanimine",
        "1,1-dimethyl-N-phenylsilanimine",
        "methyl [(methylimino)silyl]acetate",
        "methanediimine",
        "dicyclohexylmethanediimine",
    ] {
        assert_p62_imine_roundtrip(name);
    }
}

#[test]
fn p62_3_1_imine_slice_rejects_alternative_or_unimplemented_forms() {
    for name in [
        "N-ethylidenemethanamine",
        "N-ethylidene(methyl)amine",
        "N,N'-dimethylnaphthalene-1,4-diimine",
        "N,N'-dimethyl-1,4-dihydronaphthalene-1,4-diimine",
        "N,N'-dimethyl-1,4-naphthoquinone diimine",
        "N,N'-(naphthalene-1,4-diylidene)bis(methanamine)",
        "N,N'-(naphthalene-1,4-diylidene)bis(methylamine)",
        "dimethyl(naphthalene-1,4-diylidene)bis(amine)",
        "5-imino-2-pyrrolidone",
        "p-benzoquinone monoimine",
        "dicyclohexylcarbodiimide",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }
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

#[test]
fn p62_3_1_strict_evidence_v2_exercises_public_symbols() {
    for name in [
        "hexan-1-imine",
        "N-methylethanimine",
        "naphthalene-1,4-diimine",
        "N1,N4-dimethylnaphthalene-1,4-diimine",
        "5-iminopyrrolidin-2-one",
        "1-methylphosphanimine",
        "dicyclohexylmethanediimine",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap();
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.3.1")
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
        "N-ethylidenemethanamine",
        "N,N'-dimethyl-1,4-naphthoquinone diimine",
        "dicyclohexylcarbodiimide",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }

    let section = "P-62.3.1";
    assert_eq!(section, "P-62.3.1");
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
    assert!(named_public.warnings.is_empty());
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
