use chemsema_nomenclature::english::{name_oxygen_compound, parse_oxygen_name};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
    SmilesNamingRequest, name_to_structure, structure_to_name,
};

#[test]
fn blue_book_oxygen_function_examples_are_named() {
    let examples = [
        ("CO", "methanol"),
        ("OCCC(O)C", "butane-1,3-diol"),
        ("CCC(=O)CCCC", "heptan-3-one"),
        ("O=CCCC=O", "butanedial"),
        ("CCCC(=O)O", "butanoic acid"),
        ("OC(=O)CC(=O)O", "propanedioic acid"),
    ];
    for (smiles, expected) in examples {
        let graph = parse_smiles(smiles).unwrap();
        let named = name_oxygen_compound(&graph).unwrap();
        assert_eq!(named.name, expected);
        validate_decision_trace(&named.decisions).unwrap();
    }
}

#[test]
fn retained_preferred_names_are_classified_separately() {
    let examples = [
        ("C=O", "formaldehyde"),
        ("CC=O", "acetaldehyde"),
        ("C(=O)O", "formic acid"),
        ("CC(=O)O", "acetic acid"),
        ("OC(=O)C(=O)O", "oxalic acid"),
    ];
    for (smiles, expected) in examples {
        let named = name_oxygen_compound(&parse_smiles(smiles).unwrap()).unwrap();
        assert_eq!(named.name, expected);
        assert_eq!(named.kind, NameKind::Retained);
    }
}

#[test]
fn public_engine_accepts_oxygen_smiles() {
    let result = EnglishIupac2013Engine
        .name_smiles(&SmilesNamingRequest {
            smiles: "CCC(=O)CCCC".into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        })
        .unwrap();
    assert_eq!(result.name, "heptan-3-one");
}

#[test]
fn public_roundtrip_cites_p_64_1_1_ketone_definition() {
    let graph = parse_smiles("CC(=O)CC").unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "butan-2-one");
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-64.1.1")
    );

    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
}

#[test]
fn oxygen_names_roundtrip_to_isomorphic_graphs() {
    for name in [
        "methanol",
        "propan-2-ol",
        "butane-1,3-diol",
        "heptan-3-one",
        "butane-2,3-dione",
        "formaldehyde",
        "butanedial",
        "acetic acid",
        "hexanedioic acid",
    ] {
        let parsed = parse_oxygen_name(name).unwrap();
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(name_oxygen_compound(&parsed.graph).unwrap().name, name);
    }
}

#[test]
fn mixed_characteristic_groups_follow_seniority_and_roundtrip() {
    let examples = [
        ("CC(O)C=O", "2-hydroxypropanal"),
        ("CC(=O)C(O)C", "3-hydroxybutan-2-one"),
        ("O=CCCC(=O)O", "4-oxobutanoic acid"),
    ];
    for (smiles, name) in examples {
        let graph = parse_smiles(smiles).unwrap();
        assert_eq!(name_oxygen_compound(&graph).unwrap().name, name);
        let parsed = parse_oxygen_name(name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
        validate_decision_trace(&parsed.decisions).unwrap();
    }
}

#[test]
fn branched_and_unsaturated_blue_book_examples_are_named() {
    let examples = [
        ("CC(C)(O)C", "2-methylpropan-2-ol"),
        ("CC(=O)CCC(C)C", "5-methylhexan-2-one"),
        ("OCC=CCCO", "pent-2-ene-1,5-diol"),
        ("C=C(C)C(=O)O", "2-methylprop-2-enoic acid"),
        ("C=CC(=O)O", "prop-2-enoic acid"),
        ("CC=CC=O", "but-2-enal"),
    ];
    for (smiles, expected) in examples {
        let named = name_oxygen_compound(&parse_smiles(smiles).unwrap()).unwrap();
        assert_eq!(named.name, expected);
        validate_decision_trace(&named.decisions).unwrap();
        let parsed = parse_oxygen_name(expected).unwrap();
        assert!(
            parse_smiles(smiles)
                .unwrap()
                .is_isomorphic_to(&parsed.graph)
                .unwrap()
        );
    }
}

#[test]
fn functional_parent_selection_ignores_graph_storage_order() {
    for smiles in ["CC(C)(O)C", "CC(=O)CCC(C)C", "C=C(C)C(=O)O"] {
        let graph = parse_smiles(smiles).unwrap();
        let expected = name_oxygen_compound(&graph).unwrap().name;
        let mut reordered = graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(name_oxygen_compound(&reordered).unwrap().name, expected);
    }
}
