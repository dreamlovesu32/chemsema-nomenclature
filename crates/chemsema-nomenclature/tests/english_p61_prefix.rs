use chemsema_nomenclature::english::{name_p61_prefix_compound, parse_p61_prefix_name};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p61_4_diazo_prefix_public_slice_is_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.4", "diazomethane");
    assert_p61_prefix_roundtrip("P-61.4", "2-diazopropane");
}

#[test]
fn p61_4_source_examples_are_public_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.4", "ethyl diazoacetate");
    assert_p61_prefix_roundtrip("P-61.4", "1-diazo-1-(trimethylsilyl)propan-2-one");
    assert!(parse_p61_prefix_name("1-diazo-1-(trimethylsilyl)acetone").is_err());
    assert!(parse_p61_prefix_name("methylidenediazen-2-ium-1-ide").is_err());
}

#[test]
fn p61_5_1_nitro_and_nitroso_prefix_public_slice_is_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.5.1", "nitromethane");
    assert_p61_prefix_roundtrip("P-61.5.1", "2-nitropropane");
    assert_p61_prefix_roundtrip("P-61.5.1", "1,3-dinitrobenzene");
    assert_p61_prefix_roundtrip("P-61.5.1", "1,4-dinitrosobenzene");
    assert_p61_prefix_roundtrip("P-61.5.1", "nitrosobenzene");
}

#[test]
fn p61_5_1_source_examples_are_public_bidirectional() {
    for name in [
        "2-nitronaphthalene",
        "2-methyl-1,3,5-trinitrobenzene",
        "1-(chloromethyl)-4-nitrobenzene",
        "methyl(nitro)borane",
        "trimethyl(nitro)silane",
        "1-methyl-2-nitrosodiphosphane",
    ] {
        assert_p61_prefix_roundtrip("P-61.5.1", name);
    }
    assert!(parse_p61_prefix_name("2,4,6-trinitrotoluene").is_err());
    assert!(parse_p61_prefix_name("α-chloro-4-nitrotoluene").is_err());
    assert!(parse_p61_prefix_name("4-nitrobenzyl chloride").is_err());
    assert!(parse_p61_prefix_name("methyl nitrate").is_err());
}

#[test]
fn p61_7_azido_prefix_public_slice_is_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.7", "azidomethane");
    assert_p61_prefix_roundtrip("P-61.7", "azidoethane");
    assert_p61_prefix_roundtrip("P-61.7", "1-azidopropane");
    assert_p61_prefix_roundtrip("P-61.7", "2-azidopropane");
    assert_p61_prefix_roundtrip("P-61.7", "1,2-diazidoethane");
    assert_p61_prefix_roundtrip("P-61.7", "azidobenzene");
}

#[test]
fn p61_8_isocyanato_prefix_public_slice_is_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.8", "isocyanatomethane");
    assert_p61_prefix_roundtrip("P-61.8", "isocyanatoethane");
    assert_p61_prefix_roundtrip("P-61.8", "2-isocyanatopropane");
    assert_p61_prefix_roundtrip("P-61.8", "1,3-diisocyanatopropane");
    assert_p61_prefix_roundtrip("P-61.8", "isocyanatobenzene");
    assert_p61_prefix_roundtrip("P-61.8", "isothiocyanatobenzene");
    assert_p61_prefix_roundtrip("P-61.8", "isoselenocyanatomethane");
    assert_p61_prefix_roundtrip("P-61.8", "isotellurocyanatoethane");
}

#[test]
fn p61_8_source_examples_are_public_bidirectional() {
    for name in [
        "isocyanatocyclohexane",
        "4-isocyanatobenzene-1-sulfonyl chloride",
        "5-isocyanato-1-(isocyanatomethyl)-1,3,3-trimethylcyclohexane",
    ] {
        assert_p61_prefix_roundtrip("P-61.8", name);
    }
    assert!(parse_p61_prefix_name("cyclohexyl isocyanate").is_err());
    assert!(parse_p61_prefix_name("phenyl isothiocyanate").is_err());
    assert!(
        parse_p61_prefix_name("3-(isocyanatomethyl)-3,5,5-trimethylcyclohexyl isocyanate").is_err()
    );
}

#[test]
fn p61_9_isocyano_prefix_public_slice_is_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.9", "isocyanomethane");
    assert_p61_prefix_roundtrip("P-61.9", "isocyanoethane");
    assert_p61_prefix_roundtrip("P-61.9", "2-isocyanopropane");
    assert_p61_prefix_roundtrip("P-61.9", "isocyanobenzene");
}

#[test]
fn p61_11_prefix_set_and_citation_order_are_used_for_mixed_prefixes() {
    assert_p61_prefix_roundtrip("P-61.11.1", "4-azido-1-fluoro-2-nitrobenzene");
    assert_p61_prefix_roundtrip("P-61.7", "1-azido-4-isocyanatobenzene");
    assert_p61_prefix_roundtrip("P-61.8", "1-azido-4-isocyanatobenzene");
    assert_p61_prefix_roundtrip("P-61.7", "1-azido-2-isocyanopropane");
    assert_p61_prefix_roundtrip("P-61.9", "1-azido-2-isocyanopropane");
    assert_p61_prefix_roundtrip("P-61.7", "1-azido-2-nitrobenzene");
    assert_p61_prefix_roundtrip("P-61.5.1", "1-azido-2-nitrobenzene");
}

#[test]
fn p61_prefix_slice_rejects_adjacent_or_older_functional_class_names() {
    assert!(parse_p61_prefix_name("methyl diazo").is_err());
    assert!(parse_p61_prefix_name("methyl azide").is_err());
    assert!(parse_p61_prefix_name("phenyl isocyanide").is_err());
    assert!(parse_p61_prefix_name("phenyl isocyanate").is_err());
    assert!(parse_p61_prefix_name("phenyl isothiocyanate").is_err());
    assert!(parse_p61_prefix_name("methyl nitrate").is_err());
    assert!(parse_p61_prefix_name("2-azidoethane").is_err());
    assert!(parse_p61_prefix_name("2,1-diazidoethane").is_err());
}

#[test]
fn p61_prefix_slice_boundary_is_not_whole_leaf_completion() {
    let named = structure_to_name(
        &parse_p61_prefix_name("azidobenzene").unwrap().graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert!(
        named
            .warnings
            .iter()
            .any(|warning| warning.contains("not whole-leaf completion"))
    );
    let polyfunctional = structure_to_name(
        &parse_p61_prefix_name("4-azido-1-fluoro-2-nitrobenzene")
            .unwrap()
            .graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(polyfunctional.name, "4-azido-1-fluoro-2-nitrobenzene");
}

#[test]
fn p61_9_functional_class_boundary_is_intentionally_not_a_pin() {
    assert!(parse_p61_prefix_name("benzyl isocyanide").is_err());
}

#[test]
fn p61_7_source_examples_are_public_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.7", "(2-azidoethyl)benzene");
    assert_p61_prefix_roundtrip("P-61.7", "3-azidonaphthalene-2-sulfonic acid");
    assert!(parse_p61_prefix_name("2-phenylethyl azide").is_err());
    assert!(parse_p61_prefix_name("phenethyl azide").is_err());
}

#[test]
fn p61_9_source_examples_are_public_bidirectional() {
    assert_p61_prefix_roundtrip("P-61.9", "isocyanobenzene");
    assert_p61_prefix_roundtrip("P-61.9", "4-isocyanobenzoic acid");
    assert!(parse_p61_prefix_name("phenyl isocyanide").is_err());
}

#[test]
fn p61_prefix_structure_to_name_is_atom_and_bond_order_invariant() {
    for name in [
        "1-azido-4-isocyanatobenzene",
        "1,3-dinitrobenzene",
        "1,4-dinitrosobenzene",
        "2-diazopropane",
        "1-azido-2-nitrobenzene",
        "4-azido-1-fluoro-2-nitrobenzene",
        "ethyl diazoacetate",
        "1-diazo-1-(trimethylsilyl)propan-2-one",
        "isocyanatocyclohexane",
        "4-isocyanatobenzene-1-sulfonyl chloride",
        "5-isocyanato-1-(isocyanatomethyl)-1,3,3-trimethylcyclohexane",
        "(2-azidoethyl)benzene",
        "3-azidonaphthalene-2-sulfonic acid",
        "4-isocyanobenzoic acid",
    ] {
        assert_p61_prefix_storage_order_invariant(name);
    }
}

#[test]
fn p61_8_source_examples_are_storage_order_invariant() {
    for name in [
        "isocyanatocyclohexane",
        "4-isocyanatobenzene-1-sulfonyl chloride",
        "5-isocyanato-1-(isocyanatomethyl)-1,3,3-trimethylcyclohexane",
    ] {
        let parsed = parse_p61_prefix_name(name).unwrap();
        let direct = name_p61_prefix_compound(&parsed.graph).unwrap();
        assert_eq!(direct.name, name);
        assert!(
            direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.8")
        );
        assert_p61_prefix_storage_order_invariant(name);
    }
}

#[test]
fn p61_5_1_source_examples_are_storage_order_invariant() {
    for name in [
        "2-nitronaphthalene",
        "2-methyl-1,3,5-trinitrobenzene",
        "1-(chloromethyl)-4-nitrobenzene",
        "methyl(nitro)borane",
        "trimethyl(nitro)silane",
        "1-methyl-2-nitrosodiphosphane",
    ] {
        let parsed = parse_p61_prefix_name(name).unwrap();
        let direct = name_p61_prefix_compound(&parsed.graph).unwrap();
        assert_eq!(direct.name, name);
        assert!(
            direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.5.1")
        );
        assert_p61_prefix_storage_order_invariant(name);
    }
}

#[test]
fn p61_4_source_examples_are_storage_order_invariant() {
    for name in [
        "ethyl diazoacetate",
        "1-diazo-1-(trimethylsilyl)propan-2-one",
    ] {
        let parsed = parse_p61_prefix_name(name).unwrap();
        let direct = name_p61_prefix_compound(&parsed.graph).unwrap();
        assert_eq!(direct.name, name);
        assert!(
            direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.4")
        );
        assert_p61_prefix_storage_order_invariant(name);
    }
}

#[test]
fn p61_7_source_examples_are_storage_order_invariant() {
    for name in [
        "(2-azidoethyl)benzene",
        "3-azidonaphthalene-2-sulfonic acid",
    ] {
        let parsed = parse_p61_prefix_name(name).unwrap();
        let direct = name_p61_prefix_compound(&parsed.graph).unwrap();
        assert_eq!(direct.name, name);
        assert!(
            direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.7")
        );
        assert_p61_prefix_storage_order_invariant(name);
    }
}

#[test]
fn p61_9_source_examples_are_storage_order_invariant() {
    for name in ["isocyanobenzene", "4-isocyanobenzoic acid"] {
        let parsed = parse_p61_prefix_name(name).unwrap();
        let direct = name_p61_prefix_compound(&parsed.graph).unwrap();
        assert_eq!(direct.name, name);
        assert!(
            direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.9")
        );
        assert_p61_prefix_storage_order_invariant(name);
    }
}

fn assert_p61_prefix_roundtrip(section: &str, name: &str) {
    let parsed_direct = parse_p61_prefix_name(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p61_prefix_compound(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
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

fn assert_p61_prefix_storage_order_invariant(name: &str) {
    let graph = parse_p61_prefix_name(name).unwrap().graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p61_prefix_compound(&reordered).unwrap().name,
        name,
        "reordered graph changed name for {name}"
    );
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

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
