use chemsema_nomenclature::english::{
    P684Scope, P684Suffix, p68_4_scope, p68_4_source_names, p68_4_suffix_seniority, parse_p68_4,
};
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions,
    NomenclatureEngine,
};

#[test]
fn p68411_names_unprinted_homogeneous_chain_lengths_and_elements() {
    // P-68.4.1.1, PDF pp. 767-768 says three or more, so these combinations
    // must be generated from the graph rather than admitted as source names.
    for name in ["tetraoxidane", "methylpentatellane", "dimethylhexaselane"] {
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
                .any(|decision| decision.source_section == "P-68.4.1.1")
        );
    }
}

#[test]
fn p68411_parses_homogeneous_parents_beyond_the_old_twenty_atom_bound() {
    for (name, atomic_number, terminal_carbons) in [
        ("henicosaoxidane", 8, 0),
        ("methylhenicosatellane", 52, 1),
        ("dimethylhenicosasulfane", 16, 2),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == atomic_number)
                .count(),
            21
        );
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count(),
            terminal_carbons
        );
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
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
    assert!(parse_p68_4("dimethylhenicosisulfane").is_err());
}

#[test]
fn every_entered_p68_4_source_name_uses_the_public_graph_path() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        for name in p68_4_source_names(kind) {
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
                parsed
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-68.4")),
                "{name}"
            );
        }
    }
}

#[test]
fn p68_4_introduction_routes_contiguous_chalcogen_runs() {
    let methanol = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "methanol".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    let propane = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "propane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    let homogeneous = parse_p68_4("dimethyltrioxidane").unwrap();
    let heterogeneous = parse_p68_4("dimethyldithioxane").unwrap();
    assert_eq!(
        p68_4_scope(&methanol.graph).unwrap(),
        P684Scope::P63OneOrTwoContiguous
    );
    assert_eq!(
        p68_4_scope(&homogeneous.graph).unwrap(),
        P684Scope::HomogeneousChain
    );
    assert_eq!(
        p68_4_scope(&heterogeneous.graph).unwrap(),
        P684Scope::HeterogeneousChain
    );
    assert_eq!(
        p68_4_scope(&propane.graph).unwrap(),
        P684Scope::OutsideGroup16
    );
}

#[test]
fn p68_4_2_2_places_hydroxy_before_hydroperoxy() {
    assert!(
        p68_4_suffix_seniority(P684Suffix::Hydroxy)
            < p68_4_suffix_seniority(P684Suffix::Hydroperoxy)
    );
}

#[test]
fn printed_nonrecommended_p68_4_forms_are_invalid() {
    for name in [
        "triselanediyldibenzene",
        "Se-methyldiselanyl propaneselenoate",
        "methylsulfane-OS-thioperoxol",
        "hydroxysulfane-OS-thioperoxol",
        "oxybis(sulfanol)",
        "oxidanethiol",
        "(methylsulfanyl)oxidane-SO-thioperoxol",
        "dioxidane-SO-peroxol",
        "oxidane(dithioperoxol)",
        "methyl(methylsulfanyl)dioxidane",
        "ethoxy(methyl)disulfane",
        "N-sulfinylaniline",
        "N-sulfonylmethanamine",
        "diphenyl sulfonediimine",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: None,
            })
            .expect_err(name);
        assert!(
            matches!(error, NamingFailure::InvalidInput { .. }),
            "{name}: {error:?}"
        );
    }
}

#[test]
fn p68411_generates_normal_alkyl_and_phenyl_terminal_combinations() {
    for name in [
        "icosylhenicosasulfane",
        "butyl(ethyl)pentatellane",
        "ethyl(phenyl)tetraselane",
        "diphenylhexaoxidane",
        "diicosyltrisulfane",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"))
                .name,
            name
        );
    }
    for noncanonical in [
        "ethyl(butyl)pentatellane",
        "phenyl(ethyl)tetraselane",
    ] {
        assert!(parse_p68_4(noncanonical).is_err());
    }
}

#[test]
fn p68_4_1_2_prefixes_preserve_distinct_free_valence_topologies() {
    let trioxidanediyl = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "trioxidanediyl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    let tetraselanediyl = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "tetraselanediyl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    assert_eq!(trioxidanediyl.graph.atoms.len(), 3);
    assert_eq!(tetraselanediyl.graph.atoms.len(), 4);
    assert!(
        !trioxidanediyl
            .graph
            .is_isomorphic_to(&tetraselanediyl.graph)
            .unwrap()
    );
}

#[test]
fn p68_4_1_2_generates_long_homogeneous_divalent_prefixes() {
    for (preferred, general, atomic_number) in [
        ("henicosaoxidanediyl", "henicosaoxy", 8),
        ("henicosasulfanediyl", "henicosathio", 16),
        ("henicosaselanediyl", "henicosaseleno", 34),
        ("henicosatellanediyl", "henicosatelluro", 52),
    ] {
        let preferred_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: preferred.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {preferred}: {error:?}"));
        let general_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: general.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {general}: {error:?}"));
        assert!(preferred_graph
            .graph
            .is_isomorphic_to(&general_graph.graph)
            .unwrap());
        assert_eq!(
            preferred_graph
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == atomic_number)
                .count(),
            21
        );
        assert_eq!(
            preferred_graph
                .graph
                .free_valence_topology()
                .unwrap()
                .sites
                .len(),
            2
        );
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            (NameKind::Systematic, general),
        ] {
            assert_eq!(
                EnglishIupac2013Engine
                    .name_graph(
                        &preferred_graph.graph,
                        &NamingOptions {
                            language: NamingLanguage::English,
                            kind,
                        },
                    )
                    .unwrap()
                    .name,
                expected
            );
        }
    }
    assert!(parse_p68_4("henicosisulfanediyl").is_err());
}

#[test]
fn p68_4_1_3_uses_the_printed_trioxidanyl_prefix() {
    let preferred = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "1-trioxidanylpropan-1-one".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    let general = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "1-hydrotrioxypropan-1-one".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap();
    assert!(preferred.graph.is_isomorphic_to(&general.graph).unwrap());
    for (kind, expected) in [
        (NameKind::Preferred, "1-trioxidanylpropan-1-one"),
        (NameKind::Systematic, "1-hydrotrioxypropan-1-one"),
    ] {
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &preferred.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap()
                .name,
            expected
        );
    }
    for malformed in [
        "1-trioxidan-1-ylpropan-1-one",
        "1-hydroxytrioxypropan-1-one",
    ] {
        assert!(parse_p68_4(malformed).is_err());
    }
}

#[test]
fn p68_4_1_3_generates_acyl_terminated_homogeneous_chains() {
    for (preferred, general) in [
        (
            "1-pentasulfanylbutan-1-one",
            Some("1-hydropentathiobutan-1-one"),
        ),
        (
            "1-(butyltetraselanyl)pentan-1-one",
            Some("1-(butyltetraseleno)pentan-1-one"),
        ),
        (
            "1,1′-pentatellanediyldi(butan-1-one)",
            Some("1,1′-pentatellurodi(butan-1-one)"),
        ),
        ("1-(acetylhexaoxidanyl)butan-1-one", None),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: preferred.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {preferred}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {preferred}: {error:?}"));
        assert_eq!(named.name, preferred);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-64.3.2")
        );
        if let Some(general) = general {
            let general_parsed = EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: general.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Systematic),
                })
                .unwrap_or_else(|error| panic!("failed to parse {general}: {error:?}"));
            assert!(parsed.graph.is_isomorphic_to(&general_parsed.graph).unwrap());
            assert_eq!(
                EnglishIupac2013Engine
                    .name_graph(
                        &parsed.graph,
                        &NamingOptions {
                            language: NamingLanguage::English,
                            kind: NameKind::Systematic,
                        },
                    )
                    .unwrap()
                    .name,
                general
            );
        } else {
            assert!(EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Systematic,
                    },
                )
                .is_err());
        }
    }

    // The longer carbonyl component is the preferred parent; the shorter one
    // is expressed as its acyl prefix. Reversing those roles is not canonical.
    assert!(parse_p68_4("1-(butanoylhexaoxidanyl)ethan-1-one").is_err());
}

#[test]
fn p68_4_3_generates_selenium_and_tellurium_imine_analogues() {
    // P-68.4.3.4-.8, PDF pp. 772-773 explicitly define the same preferred
    // substitutive constructions for E = S, Se, and Te.
    for name in [
        "(methylimino)-λ4-selanone",
        "(methylimino)-λ6-tellanedione",
        "dimethyl-λ6-selanediimine",
        "dimethyl(methylimino)-λ6-tellanone",
        "dimethyl-λ4-sulfanediimine",
        "trimethyl-λ6-selanetriimine",
        "(butylimino)-λ4-sulfanone",
        "(propylimino)-λ6-selanedione",
        "dibutyl-λ6-tellanediimine",
        "(butylimino)diethyl-λ6-sulfanone",
        "dipropyl-λ4-selanediimine",
        "triethyl-λ6-tellanetriimine",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            p68_4_scope(&parsed.graph).unwrap(),
            P684Scope::NonstandardBondingNumber
        );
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
        assert!(named.decisions.iter().any(|decision| {
            matches!(
                decision.source_section.as_str(),
                "P-68.4.3.4" | "P-68.4.3.5" | "P-68.4.3.6" | "P-68.4.3.7" | "P-68.4.3.8"
            )
        }));
    }

    // Identical words around the parent do not collapse these constitutional
    // classes: λ6 has two carbon substituents on E, λ4 has methylated imino N.
    let center_substituted = parse_p68_4("dimethyl-λ6-sulfanediimine").unwrap();
    let nitrogen_substituted = parse_p68_4("dimethyl-λ4-sulfanediimine").unwrap();
    assert!(
        !center_substituted
            .graph
            .is_isomorphic_to(&nitrogen_substituted.graph)
            .unwrap()
    );
}

#[test]
fn p68_4_3_7_generates_independently_substituted_diimines() {
    // P-68.4.3.7, PDF p. 773 explicitly has different substituents on the
    // two imino nitrogens. Exercise that variable pair for every named
    // chalcogen analogue instead of accepting only uniform dialkyl cases.
    for name in [
        "ethyl(methyl)-λ4-sulfanediimine",
        "butyl(methyl)-λ4-selanediimine",
        "ethyl(propyl)-λ4-tellanediimine",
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
                .any(|decision| decision.source_section == "P-68.4.3.7")
        );
    }
}

#[test]
fn p68_4_3_7_parses_independent_n_alkyl_groups_through_c20() {
    for name in [
        "butyl(icosyl)-λ4-sulfanediimine",
        "diicosyl-λ4-selanediimine",
        "ethyl(icosyl)-λ4-tellanediimine",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"))
                .name,
            name
        );
    }
    for noncanonical in [
        "icosyl(butyl)-λ4-sulfanediimine",
        "ethyl(henicosyl)-λ4-tellanediimine",
    ] {
        assert!(parse_p68_4(noncanonical).is_err());
    }
}

#[test]
fn p68_4_3_8_generates_alkyl_phenyl_triimine_analogues() {
    // P-68.4.3.8, PDF p. 773 prints the mixed N-substitution pattern on
    // sulfur and explicitly includes Se and Te analogues in the rule scope.
    for name in [
        "dimethyl(phenyl)-λ6-sulfanetriimine",
        "diethyl(phenyl)-λ6-selanetriimine",
        "dipropyl(phenyl)-λ6-tellanetriimine",
        "dibutyl(phenyl)-λ6-sulfanetriimine",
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
                .any(|decision| decision.source_section == "P-68.4.3.8")
        );
    }
}

#[test]
fn p68_4_3_8_parses_supported_n_substituent_profiles_through_c20() {
    // P-68.4.3.8, PDF p. 773 supports the all-identical N-alkyl profile and
    // the two-identical-N-alkyl/one-N-phenyl profile. Exercise the shared
    // normal-alkyl vocabulary boundary without inventing syntax for three
    // mutually different N substituents.
    for name in [
        "triicosyl-λ6-sulfanetriimine",
        "diicosyl(phenyl)-λ6-selanetriimine",
        "dibutyl(phenyl)-λ6-tellanetriimine",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"))
                .name,
            name
        );
    }
    assert!(parse_p68_4("trihenicosyl-λ6-sulfanetriimine").is_err());
}

#[test]
fn p68_4_3_5_and_6_generate_printed_aryl_patterns_across_chalcogens() {
    // P-68.4.3.5-.6, PDF pp. 772-773 explicitly extend their sulfur
    // formulae to Se and Te. These cases verify that phenyl is represented
    // as an attached ring, not treated as a string-only variant.
    for (name, section) in [
        ("diphenyl-λ6-selanediimine", "P-68.4.3.5"),
        ("diphenyl-λ6-tellanediimine", "P-68.4.3.5"),
        ("diethyl(phenylimino)-λ6-selanone", "P-68.4.3.6"),
        ("dibutyl(phenylimino)-λ6-tellanone", "P-68.4.3.6"),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert!(
            parsed
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count()
                >= 6
        );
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
                .any(|decision| decision.source_section == section)
        );
    }
}

#[test]
fn p68_4_3_6_parses_center_and_n_substituents_through_c20() {
    // P-68.4.3.6, PDF p. 773 defines R2E(=O)=NR'. P-14.5.1 requires
    // detachable-prefix order to ignore `di`, so an N-ethyl imino prefix
    // precedes an E-icosyl prefix even though the printed methyl/phenyl
    // example has the opposite layout.
    for name in [
        "diicosyl(icosylimino)-λ6-sulfanone",
        "diicosyl(phenylimino)-λ6-selanone",
        "dibutyl(icosylimino)-λ6-tellanone",
        "(ethylimino)diicosyl-λ6-sulfanone",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"))
                .name,
            name
        );
    }
    assert!(parse_p68_4("diicosyl(ethylimino)-λ6-sulfanone").is_err());
    assert!(parse_p68_4("dihenicosyl(phenylimino)-λ6-sulfanone").is_err());
    assert!(parse_p68_4("dimethyl(henicosylimino)-λ6-sulfanone").is_err());
}

#[test]
fn p68_4_3_5_parses_independent_center_substituents_through_c20() {
    // P-68.4.3.5, PDF p. 773 defines RE(=NH)2R' with two independently
    // variable E-bound groups. Same groups use `di`; unlike groups are put
    // in alphabetical order with the second enclosed.
    for name in [
        "diicosyl-λ6-sulfanediimine",
        "ethyl(icosyl)-λ6-selanediimine",
        "icosyl(phenyl)-λ6-tellanediimine",
        "diphenyl-λ6-sulfanediimine",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"))
                .name,
            name
        );
    }
    assert!(parse_p68_4("phenyl(icosyl)-λ6-tellanediimine").is_err());
    assert!(parse_p68_4("ethyl(henicosyl)-λ6-sulfanediimine").is_err());
}

#[test]
fn p68_4_3_4_generates_phenylimino_chalcogen_analogues() {
    // P-68.4.3.4, PDF p. 772 defines both oxo counts for S, Se, and Te;
    // the printed phenyl example must therefore be a graph-bearing R group,
    // not a sulfur-only literal.
    for name in [
        "(phenylimino)-λ4-selanone",
        "(phenylimino)-λ6-selanedione",
        "(phenylimino)-λ4-tellanone",
        "(phenylimino)-λ6-tellanedione",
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
                .any(|decision| decision.source_section == "P-68.4.3.4")
        );
    }
}

#[test]
fn p68_4_3_4_parses_normal_n_alkyl_groups_through_c20() {
    // P-68.4.3.4, PDF p. 772 defines R on nitrogen for both RN=E=O and
    // RN=E(=O)2. The supported hydrocarbyl boundary uses the shared normal
    // C1-C20 vocabulary and keeps the mono-/dioxo parent profiles distinct.
    for name in [
        "(icosylimino)-λ4-sulfanone",
        "(icosylimino)-λ6-selanedione",
        "(butylimino)-λ4-tellanone",
        "(phenylimino)-λ6-tellanedione",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"))
                .name,
            name
        );
    }
    assert!(parse_p68_4("(henicosylimino)-λ4-sulfanone").is_err());
    assert!(parse_p68_4("(henicosylimino)-λ6-sulfanedione").is_err());
}

#[test]
fn p68_4_3_1_generates_nonstandard_selane_and_tellane_parents() {
    // P-68.4.3.1, PDF p. 771 applies the lambda-parent construction to
    // sulfanes, selanes, and tellanes, although the displayed examples use S.
    for name in [
        "dimethyl(methylidene)-λ4-selane",
        "dimethyl(methylidene)-λ4-tellane",
        "tetramethoxy-λ4-selane",
        "tetramethoxy-λ4-tellane",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            p68_4_scope(&parsed.graph).unwrap(),
            P684Scope::NonstandardBondingNumber
        );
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
                .any(|decision| decision.source_section == "P-68.4.3.1")
        );
    }
}

#[test]
fn p68431_delegates_lambda_chalcogen_monocycles_to_hantzsch_widman() {
    // P-68.4.3.1, PDF p. 771 prints λ4-thiane and thereby applies the
    // lambda convention to a cyclic parent. These selenium and tellurium
    // homologues exercise the governing P-22 construction through both
    // public directions rather than adding more exact source graphs.
    for name in ["λ4-selenolane", "λ4-tellurepane"] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            p68_4_scope(&parsed.graph).unwrap(),
            P684Scope::NonstandardBondingNumber
        );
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
        for section in ["P-68.4.3.1", "P-22.2.2"] {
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
fn p68_4_3_2_generates_uniform_di_and_polychalcogen_oxides() {
    // P-68.4.3.2, PDF pp. 771-772 defines preferred substitutive names for
    // E = S, Se, Te and both [EO]n and [EO2]n chains. These combinations are
    // not the displayed examples and therefore exercise the family rule.
    for name in [
        "1,2-diethyl-1λ4,2λ4-diselane-1,2-dione",
        "1,2-dimethyl-1λ6,2λ6-ditellane-1,1,2,2-tetrone",
        "1-ethyl-2-methyl-1λ4,2λ4-disulfane-1,2-dione",
        "1,3-dibutyl-1λ4,2λ4,3λ4-trisulfane-1,2,3-trione",
        "1-ethyl-4-propyl-1λ6,2λ6,3λ6,4λ6-tetraselane-1,1,2,2,3,3,4,4-octone",
        "1,5-dibutyl-1λ6,2λ6,3λ6,4λ6,5λ6-pentatellane-1,1,2,2,3,3,4,4,5,5-decone",
        "1-ethyl-12-methyl-1λ4,2λ4,3λ4,4λ4,5λ4,6λ4,7λ4,8λ4,9λ4,10λ4,11λ4,12λ4-dodecaselane-1,2,3,4,5,6,7,8,9,10,11,12-dodecone",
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
                .any(|decision| decision.source_section == "P-68.4.3.2")
        );
    }
}

#[test]
fn p68_4_3_2_generates_normal_alkyl_terminals_through_c20() {
    for name in [
        "1-ethyl-2-icosyl-1λ4,2λ4-disulfane-1,2-dione",
        "1,3-diicosyl-1λ6,2λ6,3λ6-triselane-1,1,2,2,3,3-hexone",
        "diicosyl-1λ6,2λ4-ditellane-1,1,2-trione",
        "1-butyl-3-icosyl-1λ6,2λ4,3λ6-trisulfane-1,1,2,3,3-pentone",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"))
                .name,
            name
        );
    }
    assert!(parse_p68_4(
        "1-ethyl-2-henicosyl-1λ4,2λ4-disulfane-1,2-dione"
    )
    .is_err());
}

#[test]
fn p68_4_3_2_parses_uniform_chains_beyond_the_old_twenty_center_bound() {
    let lambda = (1..=21)
        .map(|locant| format!("{locant}λ4"))
        .collect::<Vec<_>>()
        .join(",");
    let oxo_locants = (1..=21)
        .map(|locant| locant.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let name = format!(
        "1,21-dimethyl-{lambda}-henicosasulfane-{oxo_locants}-henicosone"
    );
    let parsed = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.clone(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
    assert_eq!(
        parsed
            .graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 16)
            .count(),
        21
    );
    assert_eq!(
        EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
        name
    );

    let malformed = name.replacen("21λ4", "21λ6", 1);
    assert!(EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: malformed,
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err());
}

#[test]
fn p68_4_3_2_generates_mixed_dichalcogen_oxidation_states() {
    // P-68.4.3.2, PDF p. 772 uses the unsymmetrical [EO2]-[EO] example to
    // establish lambda and suffix locants for a mixed-oxidation chain.  Check
    // unprinted elements and alkyl homologues so this cannot regress to one
    // hard-coded selenium example.
    for name in [
        "dimethyl-1λ6,2λ4-disulfane-1,1,2-trione",
        "diethyl-1λ6,2λ4-diselane-1,1,2-trione",
        "dipropyl-1λ6,2λ4-ditellane-1,1,2-trione",
        "dibutyl-1λ6,2λ4-diselane-1,1,2-trione",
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
                .any(|decision| decision.source_section == "P-68.4.3.2")
        );
    }
}

#[test]
fn p68_4_3_2_generates_arbitrary_mixed_oxidation_profiles() {
    // P-68.4.3.2, PDF pp. 771-772 explicitly says the substitutive method
    // also names mixed sulfoxide-sulfones. Exercise longer, non-enumerated
    // profiles and the P-14.4 suffix-before-prefix orientation rule.
    for name in [
        "1-ethyl-5-methyl-1λ6,2λ4,3λ6,4λ4,5λ4-pentasulfane-1,1,2,3,3,4,5-heptone",
        "1-butyl-3-methyl-1λ6,2λ6,3λ4-tritellane-1,1,2,2,3-pentone",
        "1-ethyl-3-methyl-1λ6,2λ4,3λ6-triselane-1,1,2,3,3-pentone",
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
                .any(|decision| decision.source_section == "P-68.4.3.2")
        );
    }

    // Reversing the first profile gives higher suffix locants; on the
    // palindromic third profile, methyl rather than ethyl at locant 1 loses
    // the detachable-prefix tie-break.
    for noncanonical in [
        "1-methyl-5-ethyl-1λ4,2λ4,3λ6,4λ4,5λ6-pentasulfane-1,2,3,3,4,5,5-heptone",
        "1-methyl-3-ethyl-1λ6,2λ4,3λ6-triselane-1,1,2,3,3-pentone",
    ] {
        assert!(EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: noncanonical.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err());
    }
}

#[test]
fn p68_4_3_3_generates_selenium_and_tellurium_imide_analogues() {
    // P-68.4.3.3, PDF p. 772 explicitly gives E = S, Se, Te and makes the
    // lambda-parent `imine` method preferred. The printed example uses S.
    for name in [
        "Se,Se-diethyl-N-phenyl-λ4-selanimine",
        "Te,Te-diethyl-N-phenyl-λ4-tellanimine",
        "S,S-dibutyl-N-phenyl-λ4-sulfanimine",
        "Se,Se-dipropyl-N-methyl-λ4-selanimine",
        "Te,Te-dimethyl-N-butyl-λ4-tellanimine",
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
                .any(|decision| decision.source_section == "P-68.4.3.3")
        );
    }
}

#[test]
fn p68_4_3_3_parses_center_and_n_substituents_through_c20() {
    for name in [
        "Se,Se-diicosyl-N-phenyl-λ4-selanimine",
        "S,S-dibutyl-N-icosyl-λ4-sulfanimine",
        "Te,Te-diicosyl-N-icosyl-λ4-tellanimine",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"))
                .name,
            name
        );
    }
    assert!(parse_p68_4(
        "S,S-diicosyl-N-henicosyl-λ4-sulfanimine"
    )
    .is_err());
}
