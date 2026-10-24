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
fn p66162_p66163_displayed_pins_are_publicly_bidirectional() {
    for name in [
        "cyanamide",
        "(propan-2-yl)cyanamide",
        "diethylcyanamide",
        "dicarbonic diamide",
        "tricarbonic diamide",
        "N1-(propan-2-yl)dicarbonic diamide",
        "N1-methyl-2-thiotricarbonic diamide",
        "1,2,3-trithiodicarbonic diamide",
        "2-dithioperoxy-1,3-dithiodicarbonic diamide",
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
                .any(|decision| decision.source_section.starts_with("P-66.1.6")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p66162_p66163_general_names_share_pin_graphs() {
    for (preferred, general) in [
        ("cyanamide", "carbononitridic amide"),
        (
            "(propan-2-yl)cyanamide",
            "(propan-2-yl)carbononitridic amide",
        ),
        ("diethylcyanamide", "diethylcarbononitridic amide"),
        (
            "N1-(propan-2-yl)dicarbonic diamide",
            "N-isopropyldicarbonic diamide",
        ),
    ] {
        assert!(
            graph(preferred, NameKind::Preferred)
                .is_isomorphic_to(&graph(general, NameKind::Systematic))
                .unwrap()
        );
    }
}

#[test]
fn p66163_thiuram_names_are_explicitly_displaced() {
    for name in ["thiuram monosulfide", "thiuram disulfide"] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err()
        );
    }
}

#[test]
fn p66162_amino_n_substitution_is_graph_generated_for_cyanamide() {
    for (smiles, preferred, general) in [
        ("CNC#N", "methylcyanamide", "methylcarbononitridic amide"),
        (
            "CCN(C)C#N",
            "ethylmethylcyanamide",
            "ethylmethylcarbononitridic amide",
        ),
        (
            "CCC(C)NC#N",
            "(butan-2-yl)cyanamide",
            "(butan-2-yl)carbononitridic amide",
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
                .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
            assert_eq!(named.name, expected, "{smiles}");
            assert!(graph(expected, kind).is_isomorphic_to(&input).unwrap());
        }
    }
}

#[test]
fn p66162_saturated_cyclic_amino_n_substitution_reuses_p29_prefixes() {
    let smiles = "N(C1CCCCC1)C#N";
    let input = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
    for (kind, expected) in [
        (NameKind::Preferred, "cyclohexylcyanamide"),
        (NameKind::Systematic, "cyclohexylcarbononitridic amide"),
    ] {
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        assert_eq!(named.name, expected);
        assert!(graph(expected, kind).is_isomorphic_to(&input).unwrap());
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.contains("P-29"))
        );
    }
}

#[test]
fn p66162_mancude_amino_n_substitution_reuses_p29_prefixes() {
    let smiles = "C1=CC=CC=C1NC#N";
    let input = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
    for (kind, expected) in [
        (NameKind::Preferred, "phenylcyanamide"),
        (NameKind::Systematic, "phenylcarbononitridic amide"),
    ] {
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        assert_eq!(named.name, expected);
        assert!(graph(expected, kind).is_isomorphic_to(&input).unwrap());
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.contains("P-29"))
        );
    }
}

#[test]
fn p66163_polycarbonic_diamide_chain_length_is_graph_generated() {
    for (smiles, expected) in [
        ("NC(=O)OC(=O)OC(=O)OC(=O)N", "tetracarbonic diamide"),
        (
            "NC(=O)OC(=O)OC(=O)OC(=O)OC(=O)OC(=O)N",
            "hexacarbonic diamide",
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
        assert_eq!(named.name, expected, "{smiles}");
        assert!(
            graph(expected, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}

#[test]
fn p66163_terminal_n_substitution_uses_chain_position_letter_locants() {
    for (smiles, expected) in [
        (
            "CCNC(=O)OC(=O)OC(=O)NC",
            "N1-ethyl-N5-methyltricarbonic diamide",
        ),
        (
            "CC(C)NC(=O)OC(=O)OC(=O)OC(=O)N",
            "N1-(propan-2-yl)tetracarbonic diamide",
        ),
        ("CN(C)C(=O)OC(=O)N", "N1,N1-dimethyldicarbonic diamide"),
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
        assert_eq!(named.name, expected, "{smiles}");
        assert!(
            graph(expected, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}

#[test]
fn p66163_ordinary_chalcogen_replacement_uses_odd_and_even_chain_locants() {
    for (smiles, expected) in [
        (
            "NC(=[Se])SC(=[Se])N",
            "1,3-diseleno-2-thiodicarbonic diamide",
        ),
        (
            "NC(=[Se])SC(=O)[Te]C(=S)N",
            "1-seleno-4-telluro-2,5-dithiotricarbonic diamide",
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
        assert_eq!(named.name, expected, "{smiles}");
        assert!(
            graph(expected, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}

#[test]
fn p66163_two_atom_peroxy_bridges_remain_distinct_from_single_atom_bridges() {
    for (smiles, expected) in [
        (
            "NC(=[Se])SSC(=O)N",
            "2-dithioperoxy-1-selenodicarbonic diamide",
        ),
        (
            "NC(=S)[Te][Te]C(=S)N",
            "2-ditelluroperoxy-1,3-dithiodicarbonic diamide",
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
        assert_eq!(named.name, expected, "{smiles}");
        assert!(
            graph(expected, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}
