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
fn p661613_p661614_displayed_pins_are_publicly_bidirectional() {
    for name in [
        "thiourea",
        "N-(butan-2-yl)seloneurea",
        "carbamimidothioic acid",
        "ethyl N,N-dimethylcarbamimidothioate",
        "ethyl N'-methylcarbamimidothioate",
        "ethyl N-methylcarbamimidothioate",
        "3-(carbamothioylamino)propanoic acid",
        "2-imidodicarbonic diamide",
        "2,4-diimidotricarbonic diamide",
        "N1-methyl-2-imidodicarbonic diamide",
        "N1-methyl-2-imido-1-thiodicarbonic diamide",
        "N1-methyl-2,4-diimido-3-thiotricarbonic diamide",
        "3,5,7-trioxo-2,4,6,8-tetraazanonane-1,9-diamide",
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
                .any(|decision| decision.source_section.starts_with("P-66.1.6.1"))
        );
    }
}

#[test]
fn p661613_source_prefixes_preserve_open_nitrogen() {
    for (name, kind) in [
        ("carbamothioylamino", NameKind::Preferred),
        ("[amino(sulfanylidene)methyl]amino", NameKind::Systematic),
        ("(C-sulfanylcarbonimidoyl)amino", NameKind::Preferred),
        ("[imino(sulfanyl)methyl]amino", NameKind::Systematic),
        ("[amino(sulfanyl)methylidene]amino", NameKind::Preferred),
    ] {
        let parsed = graph(name, kind);
        assert_eq!(parsed.free_valence_topology().unwrap().sites.len(), 1);
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap()
                .name,
            name
        );
    }
}

#[test]
fn p661613_p661614_general_names_share_pin_graphs() {
    for (preferred, general) in [
        ("thiourea", "carbonothioic diamide"),
        ("N-(butan-2-yl)seloneurea", "N-(1-methylpropyl)selenourea"),
        (
            "N-(butan-2-yl)seloneurea",
            "N-(butan-2-yl)carbonoselenoic diamide",
        ),
        (
            "3-(carbamothioylamino)propanoic acid",
            "3-{[amino(sulfanylidene)methyl]amino}propanoic acid",
        ),
        ("2-imidodicarbonic diamide", "biuret"),
        ("2,4-diimidotricarbonic diamide", "triuret"),
        ("N1-methyl-2-imidodicarbonic diamide", "1-methylbiuret"),
        (
            "N1-methyl-2-imido-1-thiodicarbonic diamide",
            "1-methyl-2-thiobiuret",
        ),
        (
            "N1-methyl-2,4-diimido-3-thiotricarbonic diamide",
            "1-methyl-4-thiotriuret",
        ),
        (
            "3,5,7-trioxo-2,4,6,8-tetraazanonane-1,9-diamide",
            "pentauret",
        ),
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
fn p661613_obsolete_isothiourea_names_are_hard_failures() {
    for name in [
        "1,3-thiourea",
        "isothiourea",
        "S-ethyl-N,N-dimethylisothiourea",
        "S-ethyl-N'-methylisothiourea",
        "S-ethyl-N-methylisothiourea",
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
fn p6616131_n_alkyl_chalcogen_ureas_are_generated_for_s_se_and_te() {
    for (smiles, preferred, general) in [
        (
            "CNC(=S)N",
            "N-methylthiourea",
            "N-methylcarbonothioic diamide",
        ),
        (
            "CC(C)NC(=[Se])N",
            "N-(propan-2-yl)seloneurea",
            "N-(propan-2-yl)carbonoselenoic diamide",
        ),
        (
            "CCNC(=[Te])NC",
            "N-ethyl-N'-methyltelloneurea",
            "N-ethyl-N'-methylcarbonotelluroic diamide",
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
fn p6616132_carbamimidochalcogenoates_are_generated_without_iso_names() {
    for (smiles, expected) in [
        ("CCSC(=N)NC", "ethyl N-methylcarbamimidothioate"),
        ("CC[Se]C(=NC)N", "ethyl N'-methylcarbamimidoselenoate"),
        ("CC(C)[Te]C(=N)N", "propan-2-yl carbamimidotelluroate"),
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
        assert!(!named.name.contains("isothiourea"));
        assert!(
            graph(expected, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}

#[test]
fn p661614_condensed_ureas_generate_imido_and_skeletal_replacement_names() {
    for (smiles, preferred, general) in [
        (
            "NC(=O)NC(=O)NC(=O)NC(=O)N",
            "2,4,6-triimidotetracarbonic diamide",
            "tetrauret",
        ),
        (
            "NC(=O)NC(=O)NC(=O)NC(=O)NC(=O)NC(=O)N",
            "3,5,7,9-tetraoxo-2,4,6,8,10-pentaazaundecane-1,11-diamide",
            "hexauret",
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
fn p661614_chalcogen_replacements_are_locanted_and_alphabetized_with_imido() {
    for (smiles, expected) in [
        ("NC(=S)NC(=S)N", "2-imido-1,3-dithiodicarbonic diamide"),
        (
            "NC(=S)NC(=O)NC(=[Se])NC(=[Te])N",
            "2,4,6-triimido-3-seleno-1-telluro-7-thiotetracarbonic diamide",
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
