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
fn p_13_1_trace_requires_an_actual_substitutive_name_operation() {
    let ethane = structure_to_name(
        &parse_smiles("CC").unwrap(),
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(ethane.name, "ethane");
    assert!(
        !ethane
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.1"),
        "a parent hydride alone must not be traced as a P-13.1 substitutive operation"
    );

    let ethene = structure_to_name(
        &parse_smiles("C=C").unwrap(),
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(ethene.name, "ethene");
    assert!(
        !ethene
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.1"),
        "an unsaturation ending alone must not be traced as P-13.1"
    );

    let ethanol = structure_to_name(
        &parse_smiles("CCO").unwrap(),
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(ethanol.name, "ethanol");
    assert!(
        ethanol
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-13.1"),
        "a characteristic suffix that replaces parent hydrogen must be traced to P-13.1"
    );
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

fn assert_public_oxygen_roundtrip_cites(section: &str, smiles: &str, expected: &str) {
    assert_public_oxygen_roundtrip_cites_kind(section, smiles, expected, NameKind::Preferred);
}

fn assert_public_oxygen_roundtrip_cites_kind(
    section: &str,
    smiles: &str,
    expected: &str,
    kind: NameKind,
) {
    let graph = parse_smiles(smiles).unwrap();
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind,
        },
    )
    .unwrap();
    assert_eq!(named.name, expected);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{expected} did not cite {section}: {:?}",
        named.decisions
    );

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
}

#[test]
fn public_roundtrip_cites_p_63_1_2_alcohol_systematic_names() {
    assert_public_oxygen_roundtrip_cites("P-63.1.2", "CCCO", "propan-1-ol");
}

#[test]
fn evidence_v2_p_63_1_1_retained_phenol_is_preferred_hydroxy_parent() {
    let parsed = parse_oxygen_name("phenol").unwrap();
    let named = name_oxygen_compound(&parsed.graph).unwrap();
    assert_eq!(named.name, "phenol");
    assert_eq!(named.kind, NameKind::Retained);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-63.1.1")
    );
    let public_named = structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Retained,
        },
    )
    .unwrap();
    assert_eq!(public_named.name, "phenol");
    assert!(
        public_named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-63.1.1")
    );
    let public_parsed = name_to_structure(&NameInput {
        name: "phenol".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Retained),
    })
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&public_parsed.graph).unwrap());
}

#[test]
fn evidence_v2_p_63_1_2_alcohols_phenols_enols_and_ynols_are_public() {
    assert_public_oxygen_roundtrip_cites("P-63.1.2", "CCCO", "propan-1-ol");
    for name in ["phenol", "ethenol", "ethynol"] {
        let parsed = parse_oxygen_name(name).unwrap();
        let named = name_oxygen_compound(&parsed.graph).unwrap();
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-63.1.2")
        );
        let kind = if name == "phenol" {
            NameKind::Retained
        } else {
            NameKind::Preferred
        };
        let public_named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap();
        assert_eq!(public_named.name, name);
        let public_parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&public_parsed.graph).unwrap());
    }
    assert!(parse_oxygen_name("vinyl alcohol").is_err());
}

#[test]
fn public_roundtrip_cites_p_64_2_2_1_acyclic_ketones() {
    assert_public_oxygen_roundtrip_cites("P-64.2.2.1", "CCC(=O)CCCC", "heptan-3-one");
}

#[test]
fn public_roundtrip_cites_p_65_1_2_1_carboxylic_acid_groups() {
    assert_public_oxygen_roundtrip_cites("P-65.1.2.1", "CCCC(=O)O", "butanoic acid");
}

#[test]
fn public_roundtrip_cites_p_65_1_2_3_carboxylic_acid_numbering_seniority() {
    assert_public_oxygen_roundtrip_cites("P-65.1.2.3", "OC(=O)CC(=O)O", "propanedioic acid");
}

#[test]
fn public_roundtrip_cites_p_66_6_1_aldehyde_systematic_names() {
    assert_public_oxygen_roundtrip_cites("P-66.6.1", "CCCC=O", "butanal");
}

#[test]
fn public_roundtrip_cites_p_63_1_4_hydroxy_prefix_mode() {
    assert_public_oxygen_roundtrip_cites("P-63.1.4", "CC(O)C=O", "2-hydroxypropanal");
}

#[test]
fn public_roundtrip_cites_p_63_2_4_simple_systematic_ethers() {
    for (smiles, expected) in [
        ("COC", "methoxymethane"),
        ("COCC", "methoxyethane"),
        ("CCOCC", "ethoxyethane"),
    ] {
        assert_public_oxygen_roundtrip_cites("P-63.2.4", smiles, expected);
    }
}

#[test]
fn public_roundtrip_cites_p_63_7_polyfunctional_alcohols() {
    assert_public_oxygen_roundtrip_cites("P-63.7", "OCCC(O)C", "butane-1,3-diol");
}

#[test]
fn public_roundtrip_cites_p_64_2_2_3_ketone_numbering_seniority() {
    assert_public_oxygen_roundtrip_cites("P-64.2.2.3", "CCC(=O)CCCC", "heptan-3-one");
}

#[test]
fn public_roundtrip_cites_p_64_5_1_ketone_prefix_mode() {
    assert_public_oxygen_roundtrip_cites("P-64.5.1", "CC(=O)CC(=O)O", "3-oxobutanoic acid");
}

#[test]
fn public_roundtrip_cites_p_64_7_1_carbonyl_seniority() {
    assert_public_oxygen_roundtrip_cites("P-64.7.1", "CC(=O)CC(=O)O", "3-oxobutanoic acid");
}

#[test]
fn public_roundtrip_cites_p_65_1_1_retained_carboxylic_acid_names() {
    assert_public_oxygen_roundtrip_cites_kind(
        "P-65.1.1",
        "CC(=O)O",
        "acetic acid",
        NameKind::Retained,
    );
}

#[test]
fn public_roundtrip_cites_p_65_1_2_4_polyfunctional_carboxylic_acids() {
    assert_public_oxygen_roundtrip_cites("P-65.1.2.4", "OC(=O)CC(=O)O", "propanedioic acid");
}

#[test]
fn public_names_cite_p_65_6_3_3_1_simple_monoesters() {
    for (smiles, expected) in [
        ("COC(C)=O", "methyl acetate"),
        ("CCOC(=O)CC", "ethyl propanoate"),
        ("COC(=O)C=C", "methyl prop-2-enoate"),
        ("CCOC(=O)C(C)C", "ethyl 2-methylpropanoate"),
    ] {
        let graph = parse_smiles(smiles).unwrap();
        let named = structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, expected);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-65.6.3.3.1"),
            "{expected} did not cite P-65.6.3.3.1: {:?}",
            named.decisions
        );
        validate_decision_trace(&named.decisions).unwrap();
    }
}

#[test]
fn simple_monoester_slice_does_not_flatten_cyclic_esters() {
    let graph = parse_smiles("O=C1CCCO1").unwrap();
    let error = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap_err();
    assert!(format!("{error:?}").contains("P-65.6.3.5"));
}

#[test]
fn public_roundtrip_cites_p_65_1_7_2_retained_acid_pins() {
    assert_public_oxygen_roundtrip_cites_kind(
        "P-65.1.7.2",
        "CC(=O)O",
        "acetic acid",
        NameKind::Retained,
    );
}

#[test]
fn public_roundtrip_cites_p_65_1_8_formic_acid() {
    assert_public_oxygen_roundtrip_cites_kind(
        "P-65.1.8",
        "C(=O)O",
        "formic acid",
        NameKind::Retained,
    );
}

#[test]
fn public_roundtrip_cites_p_66_6_4_polyfunctional_aldehydes() {
    assert_public_oxygen_roundtrip_cites("P-66.6.4", "O=CCCC=O", "butanedial");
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
        "methoxymethane",
        "methoxyethane",
        "ethoxyethane",
    ] {
        let parsed = parse_oxygen_name(name).unwrap();
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(name_oxygen_compound(&parsed.graph).unwrap().name, name);
    }
}

#[test]
fn simple_ether_slice_rejects_noncanonical_or_out_of_scope_names() {
    assert!(parse_oxygen_name("ethoxymethane").is_err());
    assert!(parse_oxygen_name("dimethyl ether").is_err());
    assert!(parse_oxygen_name("diethyl ether").is_err());
    assert!(parse_oxygen_name("1-methoxypropane").is_err());
    assert!(name_oxygen_compound(&parse_smiles("CCCOC").unwrap()).is_err());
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
