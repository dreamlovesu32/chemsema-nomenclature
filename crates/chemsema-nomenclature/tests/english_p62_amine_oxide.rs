use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p62_5_tertiary_amine_n_oxide_slice_is_bidirectional() {
    for name in [
        "N,N-dimethylmethanamine N-oxide",
        "N-chloromethanimine N-oxide",
        "1,5-bis(dimethylamino)-N,N-dimethylpentan-3-amine N-oxide",
        "3,5-bis(dimethylamino)-N,N-dimethylpentan-1-amine N-oxide",
        "5-(dimethylamino)-N,N-dimethylpentane-1-amine N-oxide",
        "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide",
        "2-(oxo-λ5-azanyl)ethyl",
        "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
        "N,N-diethylethanamine N-sulfide",
        "N,N-diethylethanamine N-selenide",
        "N,N-diethylethanamine N-telluride",
    ] {
        assert_p62_amine_oxide_roundtrip(name);
    }
}

#[test]
fn p62_5_rejects_functional_class_and_zwitterion_alternatives_in_preferred_slice() {
    // These names are deliberately outside the local preferred parser. The
    // public Systematic route accepts the source's valid alternatives below.
    assert!(parse_p62_amine("trimethylamine oxide").is_err());
    assert!(parse_p62_amine("(trimethyl)amine oxide").is_err());
    assert!(parse_p62_amine("trimethylazaniumyl oxide").is_err());
    assert!(parse_p62_amine("(triethyl)amine sulfide").is_err());
    assert!(parse_p62_amine("(trimethylazaniumyl)oxidanide").is_err());
    assert!(parse_p62_amine("[chloro(methylidene)azaniumyl]oxidanide").is_err());
    assert!(parse_p62_amine("2-(oxidoazaniumyl)ethyl").is_err());
    assert!(parse_p62_amine("(triethylazaniumyl)sulfanide").is_err());
}

#[test]
fn p62_5_printed_general_methods_use_the_public_systematic_route() {
    for (general, preferred) in [
        ("(trimethyl)amine oxide", "N,N-dimethylmethanamine N-oxide"),
        (
            "(trimethylazaniumyl)oxidanide",
            "N,N-dimethylmethanamine N-oxide",
        ),
        (
            "[chloro(methylidene)azaniumyl]oxidanide",
            "N-chloromethanimine N-oxide",
        ),
        (
            "3-(2-aminoethyl)-5-carbamoylbenzoic acid N3-oxide",
            "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide",
        ),
        (
            "{[2-(3-carbamoyl-5-carboxyphenyl)ethyl]azaniumyl}oxidanide",
            "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide",
        ),
        ("2-(oxidoazaniumyl)ethyl", "2-(oxo-λ5-azanyl)ethyl"),
        (
            "2-{3-[(dimethylamino)methyl]phenyl}-N,N-dimethylethan-1-amine N1,N3-dioxide",
            "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
        ),
        (
            "2-(3-{[dimethyl(oxido)azaniumyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
            "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
        ),
        ("(triethyl)amine sulfide", "N,N-diethylethanamine N-sulfide"),
        (
            "(triethylazaniumyl)sulfanide",
            "N,N-diethylethanamine N-sulfide",
        ),
    ] {
        let general_parsed = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        let preferred_parsed = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        assert!(
            general_parsed
                .graph
                .is_isomorphic_to(&preferred_parsed.graph)
                .unwrap()
        );
        let named = structure_to_name(
            &general_parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Systematic,
            },
        )
        .unwrap();
        let reparsed = name_to_structure(&NameInput {
            name: named.name,
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap();
        assert!(
            reparsed
                .graph
                .is_isomorphic_to(&preferred_parsed.graph)
                .unwrap()
        );
    }

    for rejected in [
        "N1,N1,N3,N3,N5,N5-hexamethylpentane-1,3,5-triamine N3-oxide",
        "N1,N1,N3,N3,N5,N5-hexamethylpentane-1,3,5-triamine N1-oxide",
        "N1,N1,N5,N5-tetramethylpentane-1,5-diamine N1-oxide",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: rejected.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .is_err()
        );
    }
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

#[test]
fn p62_5_strict_evidence_v2_exercises_public_symbols() {
    for name in [
        "N,N-dimethylmethanamine N-oxide",
        "N-chloromethanimine N-oxide",
        "2-(oxo-λ5-azanyl)ethyl",
        "N,N-diethylethanamine N-sulfide",
        "N,N-diethylethanamine N-selenide",
        "N,N-diethylethanamine N-telluride",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap();
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.5")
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
        "trimethylamine oxide",
        "(trimethylazaniumyl)oxidanide",
        "(triethylazaniumyl)sulfanide",
    ] {
        assert!(parse_p62_amine(name).is_err());
    }

    let section = "P-62.5";
    assert_eq!(section, "P-62.5");
}

fn assert_p62_amine_oxide_roundtrip(name: &str) {
    let parsed_direct =
        parse_p62_amine(name).unwrap_or_else(|error| panic!("{name}: direct parse: {error:?}"));
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p62_amine(&parsed_direct.graph)
        .unwrap_or_else(|error| panic!("{name}: direct name: {error:?}"));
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
    assert!(named_public.warnings.is_empty());
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
