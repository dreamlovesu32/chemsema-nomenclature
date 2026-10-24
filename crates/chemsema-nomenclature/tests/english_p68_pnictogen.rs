use chemsema_nomenclature::english::{p68_3_2_prefix_seniority, p68_3_2_source_names};
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6832322_covers_all_standard_p_as_sb_free_valence_partitions() {
    // P-68.3.2.3.2.2, PDF pp. 764-765 applies the P-29 suffix method
    // generally.  These unprinted combinations cover every partition of
    // standard bonding number three for P, As, and Sb.
    for name in [
        "phosphanylidene",
        "phosphanediyl",
        "phosphanylidyne",
        "phosphanylylidene",
        "phosphanetriyl",
        "arsanylidene",
        "arsanediyl",
        "arsanylidyne",
        "stibanylidene",
        "stibanediyl",
        "stibanylidyne",
        "stibanylylidene",
        "stibanetriyl",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-68.3.2.3.2.2")
        );
    }
}

#[test]
fn p68322_generates_homogeneous_p_as_sb_parent_hydrides() {
    // P-68.3.2.2, PDF pp. 761-762 routes these preselected parent hydrides
    // through P-2/P-21 instead of limiting the implementation to diphosphane
    // and pentaarsane printed on the page.
    for name in ["triphosphane", "hexaarsane", "tetrastibane"] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        for section in ["P-68.3.2.2", "P-21.2.2"] {
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == section),
                "{name} lacks {section}"
            );
        }
    }
}

#[test]
fn p68322_delegates_p_as_sb_heteromonocycles_to_hantzsch_widman() {
    for name in [
        "pentarsolane",
        "pentastibolane",
        "1,3,2-dithiaphospholane",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        for section in ["P-68.3.2.2", "P-22.2.2"] {
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == section),
                "{name} lacks {section}"
            );
        }
    }
}

#[test]
fn p683231_generates_p_as_sb_suffix_families() {
    // P-68.3.2.3.1, PDF p. 762 makes suffix nomenclature preferred for
    // =O, =S, =Se, =Te, and =NH. These unprinted element combinations guard
    // the family rule rather than the displayed phosphorus/arsenic examples.
    for name in [
        "trimethyl-λ5-phosphaneselone",
        "trimethyl-λ5-stibanone",
        "P,P,P-trimethyl-λ5-phosphanimine",
        "Sb,Sb,Sb-trimethyl-λ5-stibanimine",
        "triethyl-λ5-phosphanethione",
        "tripropyl-λ5-arsaneselone",
        "tributyl-λ5-stibanetellone",
        "As,As,As-triethyl-λ5-arsanimine",
        "triicosyl-λ5-phosphanetellone",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-68.3.2.3.1")
        );
    }
}

#[test]
fn p6833_generates_bismuth_suffix_families() {
    // P-68.3.3, PDF p. 766 explicitly adopts the same suffix preference for
    // Bi; triphenyl examples do not limit the underlying organyl domain.
    for name in [
        "triethyl-λ5-bismuthanone",
        "tripropyl-λ5-bismuthaneselone",
        "tributyl-λ5-bismuthanetellone",
        "Bi,Bi,Bi-triethyl-λ5-bismuthanimine",
        "trihexadecyl-λ5-bismuthaneselone",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-68.3.3")
        );
    }
}

#[test]
fn p683231_generates_single_phenyl_suffix_matrix() {
    // P-68.3.2.3.1, PDF p. 762 states one suffix rule for P/As/Sb and all
    // four chalcogen double-bond groups. These unprinted combinations prove
    // that the two displayed phenyl examples are not hard-coded exceptions.
    for name in [
        "phenylphosphaneselone",
        "phenylphosphanetellone",
        "phenylarsanone",
        "phenylarsaneselone",
        "phenylstibanethione",
        "phenylstibanetellone",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-68.3.2.3.1")
        );
    }
}

#[test]
fn p683231_generates_n_alkyl_parent_imines() {
    // P-68.3.2.3.1, PDF p. 762 places the alkyl group on the imino nitrogen
    // in `N-methylphosphanimine`; exercise the same suffix construction for
    // the stated As/Sb parents and additional normal alkyl homologues.
    for name in [
        "N-ethylphosphanimine",
        "N-propylarsanimine",
        "N-butylstibanimine",
        "N-methylstibanimine",
        "N-octadecylarsanimine",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-68.3.2.3.1")
        );
    }
}

#[test]
fn p6832321_generates_phenyl_substitution_on_all_three_parents() {
    // P-68.3.2.3.2.1, PDF p. 763 makes aryl groups ordinary prefixes on
    // phosphane, arsane, and stibane. Exercise unprinted substitution counts
    // and elements rather than only the displayed triphenylphosphane.
    for name in [
        "phenylphosphane",
        "diphenylphosphane",
        "phenylarsane",
        "triphenylarsane",
        "diphenylstibane",
        "triphenylstibane",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-68.3.2.3.2.1")
        );
    }
}

#[test]
fn every_entered_pnictogen_source_name_uses_the_public_graph_path() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        for name in p68_3_2_source_names(kind) {
            let parsed = EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(kind),
                })
                .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
            let named = EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
            assert_eq!(named.name, parsed.canonical_name, "{name}");
            assert!(
                parsed.decisions[0].source_section.starts_with("P-68.3"),
                "{name}: {:?}",
                parsed.decisions
            );
        }
    }
}

#[test]
fn prefix_parent_seniority_matches_the_printed_order() {
    let order = [
        7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81, 8, 16, 34, 52,
    ];
    for pair in order.windows(2) {
        assert!(
            p68_3_2_prefix_seniority(pair[0]) < p68_3_2_prefix_seniority(pair[1]),
            "{pair:?}"
        );
    }
}

#[test]
fn printed_nonrecommended_pnictogen_forms_are_invalid() {
    for name in [
        "cyclotriphosphazene",
        "oxo(phenyl)phosphane",
        "oxotriphenyl-λ5-phosphane",
        "(methylimino)phosphane",
        "phenyl(sulfanylidene)arsane",
        "4,4′-arsinicodibenzoic acid",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: None,
            })
            .expect_err(name);
        assert!(
            matches!(
                error,
                chemsema_nomenclature::NamingFailure::InvalidInput { .. }
            ),
            "{name}: {error:?}"
        );
    }
}

#[test]
fn traditional_arsino_without_bonding_context_is_ambiguous() {
    let error = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "arsino".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .expect_err("arsino");
    assert!(matches!(
        error,
        chemsema_nomenclature::NamingFailure::Ambiguous { .. }
    ));
}
