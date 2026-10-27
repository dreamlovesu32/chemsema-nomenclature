use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn graph(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
        .graph
}

#[test]
fn p6612_source_pins_and_prefix_are_publicly_bidirectional() {
    for name in [
        "N-acetylacetamido",
        "N-formylformamide",
        "N-acetylbenzamide",
        "N-(furan-2-carbonyl)furan-2-carboxamide",
        "N,N-di(cyclohexanecarbonyl)cyclohexanecarboxamide",
        "N-acetyl-N-(3-chloropropanoyl)benzamide",
        "N-acetyl-N-cyclopentylacetamide",
        "N-acetyl-N-(naphthalen-2-yl)benzamide",
    ] {
        let parsed = graph(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-66.1.2"),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p6613_hidden_amides_select_pseudoketone_pins() {
    for (preferred, general) in [
        ("1-(piperidin-1-yl)ethan-1-one", "1-acetylpiperidine"),
        (
            "1-(3,4-dihydroquinolin-1(2H)-yl)propan-1-one",
            "1-propanoyl-1,2,3,4-tetrahydroquinoline",
        ),
        (
            "1-(3,4-dihydroquinolin-1(2H)-yl)propan-1-one",
            "1-propionyl-1,2,3,4-tetrahydroquinoline",
        ),
    ] {
        let preferred_graph = graph(preferred, NameKind::Preferred);
        assert!(
            preferred_graph
                .is_isomorphic_to(&graph(general, NameKind::Systematic))
                .unwrap()
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &preferred_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(named.name, preferred);
    }
}

#[test]
fn p6613_hidden_amide_rule_is_generative_beyond_source_pins() {
    for (smiles, name) in [
        ("CC(=O)N1CC1", "1-(aziridin-1-yl)ethan-1-one"),
        ("CCC(=O)N1CCC1", "1-(azetidin-1-yl)propan-1-one"),
        ("CC(=O)N1CCCC1", "1-(pyrrolidin-1-yl)ethan-1-one"),
        (
            "CC(C)C(=O)N1CCCCC1",
            "1-(piperidin-1-yl)-2-methylpropan-1-one",
        ),
        ("CCCC(=O)N1CCCCCC1", "1-(azepan-1-yl)butan-1-one"),
        ("CCCCC(=O)N1CCCCCCC1", "1-(azocan-1-yl)pentan-1-one"),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        assert_eq!(named.name, name, "{smiles}");
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-66.1.3/P-64.3")
        );
        let parsed = graph(&named.name, NameKind::Preferred);
        assert!(chemsema_nomenclature::chemistry::same_benzene_core_representation(&parsed,&input).unwrap(), "{name}");
    }
}

#[test]
fn p6613_generated_hidden_amides_retain_general_n_acyl_names() {
    for (smiles, general_name, preferred_name) in [
        (
            "CC(=O)N1CC1",
            "1-acetylaziridine",
            "1-(aziridin-1-yl)ethan-1-one",
        ),
        (
            "CCC(=O)N1CCC1",
            "1-propanoylazetidine",
            "1-(azetidin-1-yl)propan-1-one",
        ),
        (
            "CC(C)C(=O)N1CCCCC1",
            "1-(2-methylpropanoyl)piperidine",
            "1-(piperidin-1-yl)-2-methylpropan-1-one",
        ),
        (
            "CCCC(=O)N1CCCCCC1",
            "1-butanoylazepane",
            "1-(azepan-1-yl)butan-1-one",
        ),
        (
            "CCCCC(=O)N1CCCCCCC1",
            "1-pentanoylazocane",
            "1-(azocan-1-yl)pentan-1-one",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        let general = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        // P-12: a general-use request also admits the selected PIN.
        // Independently verify the written General source below.
        assert_eq!(general.name, preferred_name, "{smiles}");
        let parsed = graph(general_name, NameKind::Systematic);
        assert!(chemsema_nomenclature::chemistry::same_benzene_core_representation(&parsed,&input).unwrap(), "{general_name}");
        let preferred = EnglishIupac2013Engine
            .name_graph(
                &parsed,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(preferred.name, preferred_name);
    }
}

#[test]
fn p6612_source_displaced_names_are_hard_failures() {
    for name in [
        "diformylazane",
        "diformylamine",
        "diformamide",
        "diacetylazanyl",
        "diacetamido",
        "acetyl(benzoyl)azane",
        "acetyl(benzoyl)amine",
        "di(furan-2-carbonyl)azane",
        "di(furan-2-carbonyl)amine",
        "tri(cyclohexanecarbonyl)azane",
        "tri(cyclohexanecarbonyl)amine",
        "acetyl(benzoyl)(3-chloropropanoyl)azane",
        "acetyl(benzoyl)(3-chloropropanoyl)amine",
        "diacetyl(cyclopentyl)azane",
        "diacetyl(cyclopentyl)amine",
        "acetyl(benzoyl)(naphthalen-2-yl)azane",
        "acetyl(benzoyl)(naphthalen-2-yl)amine",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err(),
            "{name}"
        );
    }
}

#[test]
fn p6612_generated_identical_multiacyl_amides_are_publicly_bidirectional() {
    for name in [
        "N-acetylacetamide",
        "N-propanoylpropanamide",
        "N-hexanoylhexanamide",
        "N,N-diacetylacetamide",
        "N,N-dipropanoylpropanamide",
        "N,N-di(hexanoyl)hexanamide",
    ] {
        let parsed = graph(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| { decision.source_section.contains("P-66.1.2") })
        );
    }
}

#[test]
fn p6612_mixed_carbon_acyl_amides_select_the_senior_primary_parent() {
    for (smiles, name) in [
        ("CCCC(=O)NC(=O)CC", "N-propanoylbutanamide"),
        ("CCCC(=O)N(C(=O)CC)C(=O)C", "N-acetyl-N-propanoylbutanamide"),
        ("CC(C)CC(=O)NC(=O)C", "N-acetyl-3-methylbutanamide"),
        (
            "C1CCCC1C(=O)NC(=O)CCCCC",
            "N-hexanoylcyclopentanecarboxamide",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        assert_eq!(named.name, name);
        let parsed = graph(name, NameKind::Preferred);
        assert!(
            chemsema_nomenclature::chemistry::same_benzene_core_representation(&parsed,&input).unwrap(),
            "{name} did not roundtrip"
        );
        let mut reordered = input.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        let reordered_name = EnglishIupac2013Engine
            .name_graph(
                &reordered,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("reordered {smiles}: {error:?}"));
        assert_eq!(reordered_name.name, name);
    }
}

#[test]
fn p6612_rejects_a_junior_primary_amide_written_as_the_parent() {
    let error = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "N-butanoylpropanamide".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_err();
    assert!(
        matches!(
            error,
            chemsema_nomenclature::NamingFailure::Unsupported { .. }
        ),
        "{error:?}"
    );
    // P-12/P-66.1.2: a junior written parent still constructs the
    // full independent molecule; only Preferred qualification is rejected.
    let analysis=chemsema_nomenclature::analyze_name(&NameInput {name:"N-butanoylpropanamide".into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)},&Default::default()).unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&chemsema_nomenclature::smiles::parse_smiles("CCCC(=O)NC(=O)CC").unwrap()).unwrap());
    assert!(analysis.input_requirement.is_err());
}

#[test]
fn p6612_generated_chalcogen_multiacyl_amides_are_publicly_bidirectional() {
    for (smiles, name) in [
        (
            "CS(=O)(=O)NS(=O)(=O)C",
            "N-methanesulfonylmethanesulfonamide",
        ),
        (
            "CS(=O)(=O)N(S(=O)(=O)C)S(=O)(=O)C",
            "N,N-dimethanesulfonylmethanesulfonamide",
        ),
        (
            "CCCS(=O)(=O)NS(=O)(=O)CC",
            "N-ethanesulfonylpropane-1-sulfonamide",
        ),
        ("CCC(=O)NS(=O)(=O)C", "N-methanesulfonylpropanamide"),
        (
            "CC[Se](=O)(=O)N[Se](=O)(=O)CCC",
            "N-ethaneselenonylpropane-1-selenonamide",
        ),
        (
            "C1CCCC1S(=O)(=O)NS(=O)(=O)CC",
            "N-ethanesulfonylcyclopentanesulfonamide",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        assert_eq!(named.name, name, "{smiles}");
        let parsed = graph(name, NameKind::Preferred);
        assert!(
            chemsema_nomenclature::chemistry::same_benzene_core_representation(&parsed,&input).unwrap(),
            "{name} did not roundtrip"
        );
    }
}

#[test]
fn p6612_generated_multiacyl_amides_name_nonacyl_n_substituents() {
    for (smiles, name) in [
        ("CCCC(=O)N(CC)C(=O)CC", "N-ethyl-N-propanoylbutanamide"),
        (
            "CCC(=O)N(CC)S(=O)(=O)C",
            "N-ethyl-N-methanesulfonylpropanamide",
        ),
        (
            "CCC(=O)N(C1=CC=CC=C1)C(=O)C",
            "N-acetyl-N-phenylpropanamide",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        assert_eq!(named.name, name, "{smiles}");
        let parsed = graph(name, NameKind::Preferred);
        assert!(
            chemsema_nomenclature::chemistry::same_benzene_core_representation(&parsed,&input).unwrap(),
            "{name} did not roundtrip"
        );
    }
}
