use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6531_branched_parent_uses_principal_suffix_numbering_in_both_directions() {
    // P-65.3.1 + P-61.1/P-14.4: the sulfinic-acid suffix receives locant 2
    // before the methyl prefix.  The isolated hydrocarbon would instead be
    // numbered as 2-methylbutane, so this exercises the cross-chapter join.
    for name in [
        "3-methylbutane-2-sulfinic acid",
        // P-44.1.1: the suffix-bearing five-carbon chain is selected even
        // though the detached carbon skeleton has a seven-carbon diameter.
        "2-propylpentane-1-sulfinic acid",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .expect("branched P-65.3 suffix parent should parse");
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .expect("branched P-65.3 suffix parent should name");
        assert_eq!(named.name, name);
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-61.1")
                || decision.rule_id.contains("principal-suffix-numbering")
        }));
    }
}

#[test]
fn p6530_p65312_suffix_acids_and_simple_prefixes_use_public_graph_routes() {
    for name in [
        "benzenesulfonic acid",
        "butane-2-sulfinic acid",
        "methanesulfonoperoxoic acid",
        "benzenetellurinoperoxoic acid",
        "sulfo",
        "sulfino",
        "selenono",
        "selenino",
        "tellurono",
        "tellurino",
        "ethanesulfonothioic O-acid",
        "ethaneseleninothioic O-acid",
        "methanesulfono(thioperoxoic) OS-acid",
        "methanetellurino(selenothioperoxoic) SeS-acid",
        "propane-1-sulfinoselenoic O-acid",
        "propane-1-sulfinoselenoic Se-acid",
        "ethanesulfonodiimidic acid",
        "methanesulfinimidic acid",
        "benzeneselenonodiimidic acid",
        "benzenesulfonohydrazonic acid",
        "naphthalene-2-selenonohydrazonimidothioic acid",
        "N-hydroxymethanesulfonimidic acid",
        "N-hydroxypropane-1-sulfinamide",
        "4-aminonaphthalene-1-sulfonic acid",
        "8-ethoxyquinoline-5-sulfonic acid",
        "8-hydroxy-5,7-dinitronaphthalene-2-sulfonic acid",
        "7-aminonaphthalene-1,3-disulfonic acid",
        "2-(trithiosulfo)benzene-1-sulfonothioic S-acid",
        "4-methylbenzene-1,3-disulfonic acid",
        "[1,2′-binaphthalene]-2-sulfonic acid",
        "4-aminobenzene-1-sulfonic acid",
        "4-sulfobenzoic acid",
        "4-sulfobenzene-1,2-dicarboxylic acid",
        "4-({[(3-sulfopropoxy)methyl]sulfanyl}oxy)butane-1-sulfonic acid",
        "sulfinoacetic acid",
        "3-selenonopropanoic acid",
        "2-(trithiosulfo)benzoic acid",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.3")),
            "{name}: {:?}",
            parsed.decisions
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p6531_p65321_generated_multiple_suffix_and_prefix_mode_families_are_public() {
    for name in [
        "benzene-1,2-disulfonic acid",
        "benzene-1,3-disulfonic acid",
        "benzene-1,4-disulfonic acid",
        "sulfoacetic acid",
        "4-sulfinobutanoic acid",
        "5-selenonopentanoic acid",
        "6-seleninohexanoic acid",
        "7-telluronoheptanoic acid",
        "8-tellurinooctanoic acid",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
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
                .any(|decision| { decision.source_section.contains("P-65.3") })
        );
    }
}

#[test]
fn p65321_unknown_thiosulfino_position_is_preserved() {
    let error = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "2-(thiosulfino)ethane-1-sulfonic acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .expect_err("the source braces denote two exact constitutional graphs");
    assert!(matches!(
        error,
        chemsema_nomenclature::NamingFailure::Ambiguous { .. }
    ));
}

#[test]
fn p6531_withdrawn_sulfanilic_acid_is_explicitly_rejected() {
    let error = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "sulfanilic acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .expect_err("the Blue Book expressly withdraws this retained name");
    assert!(matches!(
        error,
        chemsema_nomenclature::NamingFailure::InvalidInput { .. }
    ));
}

#[test]
fn p65321_displayed_general_alternatives_use_the_same_public_graph() {
    for name in [
        "4-sulfophthalic acid",
        "2-(sulfanylsulfonodithioyl)benzoic acid",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap();
        assert_eq!(named.name, name);
    }
}

#[test]
fn p65313_unknown_oxygen_selenium_position_is_preserved() {
    let name = "propane-1-sulfinoselenoic acid";
    let error = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .expect_err("the single-graph API must not choose an O/Se tautomer");
    assert!(
        matches!(
            error,
            chemsema_nomenclature::NamingFailure::Ambiguous { .. }
        ),
        "{error:?}"
    );
}

#[test]
fn p65322_p65323_acyl_groups_preserve_kind_and_typed_free_valence_publicly() {
    for (name, kind, free_valences) in [
        ("benzenesulfonyl", NameKind::Preferred, 1),
        ("phenylsulfonyl", NameKind::Systematic, 1),
        ("sulfonyl", NameKind::Preferred, 2),
        ("sulfuryl", NameKind::Systematic, 2),
        ("selenonohydrazonoyl", NameKind::Preferred, 2),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            parsed.graph.free_valence_topology().unwrap().sites.len(),
            free_valences
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p65323_concatenated_prefixes_preserve_name_kind_and_terminal_valence() {
    for (name, kind, free_valences) in [
        ("methoxysulfonyl", NameKind::Preferred, 1),
        ("sulfamoyl", NameKind::Preferred, 1),
        ("aminosulfonyl", NameKind::Systematic, 1),
        ("(acetyloxy)sulfonyl", NameKind::Preferred, 1),
        ("acetoxysulfonyl", NameKind::Systematic, 1),
        ("S-methoxysulfinimidoyl", NameKind::Preferred, 1),
        ("sulfooxy", NameKind::Preferred, 1),
        ("sulfonylbis(sulfanediyl)", NameKind::Preferred, 2),
        ("sulfinobis(oxy)", NameKind::Preferred, 2),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            parsed.graph.free_valence_topology().unwrap().sites.len(),
            free_valences,
            "{name}"
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p6541_acyl_prefix_compositions_are_publicly_bidirectional() {
    for (name, kind) in [
        ("2-acetylbenzoic acid", NameKind::Preferred),
        ("2-(methanesulfonyl)benzoic acid", NameKind::Preferred),
        ("2-(methylsulfonyl)benzoic acid", NameKind::Systematic),
        (
            "2-(cyclohexanecarbonyl)naphthalene-1-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "2-(cyclohexylcarbonyl)naphthalene-1-carboxylic acid",
            NameKind::Systematic,
        ),
        (
            "[1-(4-chlorobenzoyl)-5-methoxy-2-methyl-1H-inden-3-yl]acetic acid",
            NameKind::Preferred,
        ),
        (
            "4-(cyclohexanesulfinyl)morpholine-2-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "4-(cyclohexylsulfinyl)morpholine-2-carboxylic acid",
            NameKind::Systematic,
        ),
        ("(propane-1-sulfonyl)benzene", NameKind::Preferred),
        ("(propylsulfonyl)benzene", NameKind::Systematic),
        (
            "[2,3-dichloro-4-(2-methylidenebutanoyl)phenoxy]acetic acid",
            NameKind::Preferred,
        ),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.4.1")),
            "{name}: {:?}",
            parsed.decisions
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p6551_all_displayed_acyl_halides_are_publicly_bidirectional() {
    for (name, kind) in [
        ("acetyl chloride", NameKind::Preferred),
        ("formyl bromide", NameKind::Preferred),
        ("hexanoyl fluoride", NameKind::Preferred),
        ("cyclohexanecarboximidoyl chloride", NameKind::Preferred),
        ("benzenesulfinyl chloride", NameKind::Preferred),
        ("cyclohexanecarbothioyl chloride", NameKind::Preferred),
        ("benzeneseleninyl chloride", NameKind::Preferred),
        ("propanedioyl dichloride", NameKind::Preferred),
        ("malonyl dichloride", NameKind::Systematic),
        ("oxalyl dichloride", NameKind::Preferred),
        ("ethanedioyl dichloride", NameKind::Systematic),
        ("benzene-1,4-dicarbonyl dichloride", NameKind::Preferred),
        ("terephthaloyl dichloride", NameKind::Systematic),
        ("ethane-1,2-disulfonyl dibromide", NameKind::Preferred),
        ("butanedioyl bromide chloride", NameKind::Preferred),
        ("succinyl bromide chloride", NameKind::Systematic),
        ("oxamoyl bromide", NameKind::Preferred),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.5.1")),
            "{name}: {:?}",
            parsed.decisions
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p6552_all_displayed_acyl_pseudohalides_are_publicly_bidirectional() {
    for (name, kind) in [
        ("butanoyl cyanide", NameKind::Preferred),
        ("butyryl cyanide", NameKind::Systematic),
        ("oxalyl diisothiocyanate", NameKind::Preferred),
        ("butanedioyl isocyanide isothiocyanate", NameKind::Preferred),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.5.2")),
            "{name}: {:?}",
            parsed.decisions
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p6553_all_carbonic_cyanic_polycarbonic_derivatives_are_bidirectional() {
    for (name, kind) in [
        ("carbonyl dichloride", NameKind::Preferred),
        // P-65.5.3.1 composition checks not present among the printed
        // examples: the public route must combine a reviewed acyl group with
        // Table 6.3 classes rather than consult an example-name registry.
        ("carbonyl difluoride", NameKind::Preferred),
        ("carbamoyl azide", NameKind::Preferred),
        ("carbonyl bromide chloride", NameKind::Preferred),
        ("N-methylcarbonazidimidoyl fluoride", NameKind::Preferred),
        ("carbonocyanidoyl chloride", NameKind::Preferred),
        ("carbamoyl isocyanate", NameKind::Preferred),
        ("dicarbonic dichloride", NameKind::Preferred),
        ("dicarbonic bromide chloride", NameKind::Preferred),
        ("2-imidodicarbonic dichloride", NameKind::Preferred),
        ("dicarbonic diisocyanate", NameKind::Preferred),
        (
            "1,2-diimido-4,5-dithiotricarbonic 5-bromide 1-chloride",
            NameKind::Preferred,
        ),
        ("carbononitridic chloride", NameKind::Preferred),
        ("cyanic chloride", NameKind::Systematic),
        ("carbononitridic azide", NameKind::Preferred),
        ("cyanic azide", NameKind::Systematic),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p6554_all_three_prefix_methods_and_displayed_graphs_are_bidirectional() {
    for (name, kind) in [
        ("carbonochloridoyl", NameKind::Preferred),
        ("fluorosulfonyl", NameKind::Preferred),
        ("cyanosulfonyl", NameKind::Preferred),
        ("3-chloro-3-oxopropanoic acid", NameKind::Preferred),
        ("carbonochloridoylacetic acid", NameKind::Systematic),
        ("2-carbonochloridoylbenzoic acid", NameKind::Preferred),
        ("2-(chlorocarbonyl)benzoic acid", NameKind::Systematic),
        (
            "2-(cyanosulfonyl)cyclohexane-1-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "2-sulfurocyanidoylcyclohexane-1-carboxylic acid",
            NameKind::Systematic,
        ),
        (
            "2-carbonocyanidothioylbenzoyl chloride",
            NameKind::Preferred,
        ),
        (
            "2-(cyanocarbonothioyl)benzoyl chloride",
            NameKind::Systematic,
        ),
        (
            "(4-carbonocyanidothioylphenyl)acetyl isocyanate",
            NameKind::Preferred,
        ),
        (
            "2-carbonocyanidoyl-5-methylbenzoyl chloride",
            NameKind::Preferred,
        ),
        (
            "2-(cyanocarbonyl)-5-methylbenzoyl chloride",
            NameKind::Systematic,
        ),
        ("4-bromo-3,4-dioxobutanoic acid", NameKind::Preferred),
        (
            "3-(carbonobromidoyloxy)-3-oxopropanoic acid",
            NameKind::Preferred,
        ),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}
