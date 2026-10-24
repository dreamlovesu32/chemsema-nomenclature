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
fn p6614_all_displayed_pins_are_publicly_bidirectional() {
    for name in [
        "methanethioamide",
        "ethanethioamide",
        "benzenecarbothioamide",
        "butanedithioamide",
        "hexanethioamide",
        "propanethioamide",
        "pyridine-2-carbothioamide",
        "naphthalene-2-sulfonodithioamide",
        "pyridine-4-carbothioamide",
        "N-(ethanethioyl)ethanethioamide",
        "N-cyclohexyl-N-(ethanethioyl)ethanethioamide",
        "N-(propanethioyl)acetamide",
        "1-(pyrrolidin-1-yl)ethane-1-thione",
        "3-amino-3-sulfanylidenepropanoic acid",
        "4-(ethanethioamido)benzamide",
        "[(methanesulfinothioyl)amino]acetic acid",
        "2-[amino(sulfanylidene)ethanethioyl]benzoic acid",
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
                .any(|decision| decision.source_section.starts_with("P-66.1.4"))
        );
    }
}

#[test]
fn p6614_general_names_share_the_preferred_graph() {
    for (preferred, general) in [
        ("methanethioamide", "thioformamide"),
        ("ethanethioamide", "thioacetamide"),
        ("benzenecarbothioamide", "thiobenzamide"),
        (
            "N-(ethanethioyl)ethanethioamide",
            "N-(thioacetyl)thioacetamide",
        ),
        (
            "N-cyclohexyl-N-(ethanethioyl)ethanethioamide",
            "N-cyclohexyl-N-(thioacetyl)thioacetamide",
        ),
        (
            "3-amino-3-sulfanylidenepropanoic acid",
            "3-amino-3-thioxopropanoic acid",
        ),
        (
            "3-amino-3-sulfanylidenepropanoic acid",
            "carbamothioylacetic acid",
        ),
        (
            "3-amino-3-sulfanylidenepropanoic acid",
            "(aminocarbonothioyl)acetic acid",
        ),
        (
            "4-(ethanethioamido)benzamide",
            "4-[(ethanethioyl)amino]benzamide",
        ),
        ("4-(ethanethioamido)benzamide", "4-(thioacetamido)benzamide"),
    ] {
        assert!(
            graph(preferred, NameKind::Preferred)
                .is_isomorphic_to(&graph(general, NameKind::Systematic))
                .unwrap(),
            "{preferred} / {general}"
        );
    }
}

#[test]
fn p6614_explicit_source_rejections_are_not_accepted() {
    for name in [
        "thiopropionamide",
        "4-thioisonicotinamide",
        "1-(ethanethioyl)pyrrolidine",
        "thiocarbonyl",
        "thiocarbamoyl",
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
fn p661411_primary_chalcogen_amides_are_generated_from_the_oxo_parent() {
    for (smiles, name) in [
        ("CCCCCCC(=S)N", "heptanethioamide"),
        ("CC(C)CC(=S)N", "3-methylbutanethioamide"),
        ("CCCCCCC(=[Se])N", "heptaneselenoamide"),
        ("C1CCCCC1C(=[Te])N", "cyclohexanecarbotelluroamide"),
        ("NC(=S)CCCCCCC(=S)N", "octanedithioamide"),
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
        assert!(parsed.is_isomorphic_to(&input).unwrap(), "{name}");
    }
}

#[test]
fn p661411_mixed_primary_diamides_follow_p43_infix_order() {
    for (smiles, name) in [
        ("NC(=S)CCC(=[Se])N", "butanethioselenodiamide"),
        ("NC(=S)CCC(=[Te])N", "butanethiotellurodiamide"),
        ("NC(=[Se])CCC(=[Te])N", "butaneselenotellurodiamide"),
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
        assert!(
            graph(name, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}

#[test]
fn p661411_sulfur_oxoamide_replacement_suffixes_are_generated() {
    for (smiles, name) in [
        ("CS(=O)(=S)N", "methanesulfonothioamide"),
        ("CS(=S)(=S)N", "methanesulfonodithioamide"),
        ("CS(=S)N", "methanesulfinothioamide"),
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
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-66.1.4.1.1")),
            "{name}: {:?}",
            named.decisions
        );
        assert!(
            graph(name, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}

#[test]
fn p66142_secondary_chalcogen_amides_reuse_the_multiacyl_parent_rule() {
    for (smiles, name) in [
        ("CCCC(=S)NC(=S)CC", "N-(propanethioyl)butanethioamide"),
        ("CCCC(=S)NC(=O)C", "N-(butanethioyl)acetamide"),
        ("CC(=S)NC(=[Se])CC", "N-(propaneselenoyl)ethanethioamide"),
        (
            "CCCC(=S)N(CC)C(=S)CC",
            "N-ethyl-N-(propanethioyl)butanethioamide",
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
        assert!(parsed.is_isomorphic_to(&input).unwrap(), "{name}");
    }
}

#[test]
fn p66143_hidden_chalcogen_amides_generate_pseudoketone_analogues() {
    for (smiles, preferred, general) in [
        (
            "CCC(=S)N1CCC1",
            "1-(azetidin-1-yl)propane-1-thione",
            "1-(propanethioyl)azetidine",
        ),
        (
            "CC(=[Se])N1CCCC1",
            "1-(pyrrolidin-1-yl)ethane-1-selone",
            "1-(ethaneselenoyl)pyrrolidine",
        ),
        (
            "CC(C)C(=[Te])N1CCCCC1",
            "1-(piperidin-1-yl)-2-methylpropane-1-tellone",
            "1-(2-methylpropanetelluroyl)piperidine",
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
        assert_eq!(named.name, preferred, "{smiles}");
        assert!(
            graph(preferred, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
        let general_named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap();
        assert_eq!(general_named.name, general, "{smiles}");
        assert!(
            graph(general, NameKind::Systematic)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}

#[test]
fn p66144_terminal_thioamides_are_generated_as_subordinate_prefixes() {
    for (smiles, preferred, general) in [
        (
            "NC(=S)CCC(=O)O",
            "4-amino-4-sulfanylidenebutanoic acid",
            "4-amino-4-thioxobutanoic acid",
        ),
        (
            "NC(=S)CCCC(=O)O",
            "5-amino-5-sulfanylidenepentanoic acid",
            "5-amino-5-thioxopentanoic acid",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            (NameKind::Systematic, general),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    &input,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{smiles}/{kind:?}: {error:?}"));
            assert_eq!(named.name, expected, "{smiles}/{kind:?}");
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| { decision.source_section.starts_with("P-66.1.4.4") })
            );
            assert!(
                graph(expected, kind).is_isomorphic_to(&input).unwrap(),
                "{expected}"
            );
        }
    }
}

#[test]
fn p66144_open_n_attached_chalcogen_amide_prefixes_are_generated() {
    for (smiles, preferred, general) in [
        ("CCC(=S)N", "propanethioamido", "propanethioylamino"),
        ("CCCC(=[Se])N", "butaneselenoamido", "butaneselenoylamino"),
        (
            "CCCCC(=[Te])N",
            "pentanetelluroamido",
            "pentanetelluroylamino",
        ),
        (
            "C1CCCCC1C(=S)N",
            "cyclohexanecarbothioamido",
            "cyclohexanecarbothioylamino",
        ),
    ] {
        let mut input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let nitrogen_id = {
            let nitrogen = input
                .atoms
                .iter_mut()
                .find(|atom| atom.atomic_number == 7)
                .unwrap();
            nitrogen.implicit_hydrogens = 1;
            nitrogen.id.clone()
        };
        input
            .set_free_valence_topology(chemsema_nomenclature::graph::FreeValenceTopologyV1 {
                sites: vec![chemsema_nomenclature::graph::FreeValenceSiteV1 {
                    atom: nitrogen_id,
                    order: chemsema_nomenclature::graph::FreeValenceOrderV1::Single,
                }],
            })
            .unwrap();
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            (NameKind::Systematic, general),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    &input,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{smiles}/{kind:?}: {error:?}"));
            assert_eq!(named.name, expected);
            assert!(
                graph(expected, kind).is_isomorphic_to(&input).unwrap(),
                "{expected}"
            );
        }
    }
}
