use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn parse(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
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
fn p656335_all_preferred_source_names_are_publicly_bidirectional() {
    for name in [
        "6-ethoxy-6-oxohexanoic acid",
        "7-oxo-7-propoxyheptanoic acid",
        "sodium 4-ethoxy-4-oxobutanoate",
        "lithium 4-(ethylsulfanyl)-4-oxobutanethioate",
        "potassium hydrogen 2-(2-ethoxy-2-oxoethyl)-2-hydroxybutanedioate",
        "2-chloro-6-(ethoxycarbonyl)benzoic acid",
        "3-chloro-2-(ethoxycarbonyl)benzoic acid",
        "5-butoxy-2-methyl-5-oxopentanoic acid",
        "2-(acetyloxy)-5-butoxy-2-methyl-5-oxopentanoic acid",
    ] {
        let graph = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.starts_with("P-65.6.3.3.5")));
    }
}

#[test]
fn p656335_general_and_retained_names_parse_to_the_same_source_graphs() {
    let groups: &[(&str, &[(&str, NameKind)])] = &[
        (
            "6-ethoxy-6-oxohexanoic acid",
            &[("ethyl hydrogen hexanedioate", NameKind::Systematic)],
        ),
        (
            "7-oxo-7-propoxyheptanoic acid",
            &[("propyl hydrogen heptanedioate", NameKind::Systematic)],
        ),
        (
            "sodium 4-ethoxy-4-oxobutanoate",
            &[("sodium ethyl succinate", NameKind::Systematic)],
        ),
        (
            "lithium 4-(ethylsulfanyl)-4-oxobutanethioate",
            &[("lithium S-ethyl butanebis(thioate)", NameKind::Systematic)],
        ),
        (
            "potassium hydrogen 2-(2-ethoxy-2-oxoethyl)-2-hydroxybutanedioate",
            &[
                (
                    "potassium 3-ethyl hydrogen 2-hydroxypropane-1,2,3-tricarboxylate",
                    NameKind::Systematic,
                ),
                ("potassium 3-ethyl hydrogen citrate", NameKind::Retained),
            ],
        ),
        (
            "2-chloro-6-(ethoxycarbonyl)benzoic acid",
            &[
                (
                    "1-ethyl hydrogen 3-chlorobenzene-1,2-dicarboxylate",
                    NameKind::Systematic,
                ),
                ("1-ethyl hydrogen 3-chlorophthalate", NameKind::Retained),
            ],
        ),
        (
            "3-chloro-2-(ethoxycarbonyl)benzoic acid",
            &[
                (
                    "2-ethyl hydrogen 3-chlorobenzene-1,2-dicarboxylate",
                    NameKind::Systematic,
                ),
                ("2-ethyl hydrogen 3-chlorophthalate", NameKind::Retained),
            ],
        ),
        (
            "5-butoxy-2-methyl-5-oxopentanoic acid",
            &[(
                "5-butyl hydrogen 2-methylpentanedioate",
                NameKind::Systematic,
            )],
        ),
        (
            "2-(acetyloxy)-5-butoxy-2-methyl-5-oxopentanoic acid",
            &[(
                "5-butyl hydrogen 2-(acetyloxy)-2-methylpentanedioate",
                NameKind::Systematic,
            )],
        ),
    ];
    for (preferred, alternatives) in groups {
        let preferred_graph = parse(preferred, NameKind::Preferred);
        for (alternative, kind) in *alternatives {
            let alternative_graph = parse(alternative, *kind);
            assert!(
                preferred_graph
                    .is_isomorphic_to(&alternative_graph)
                    .unwrap(),
                "{preferred} != {alternative}"
            );
        }
    }
}

#[test]
fn hydrogen_method_uses_physical_acid_sites_and_complete_alcohol_residues() {
    use chemsema_nomenclature::{analyze_name, chemistry, smiles, structure_to_name};
    for (sm, word) in [
        (
            "CC(C)OC(=O)C(C)CCC(=O)O",
            "1-(propan-2-yl) hydrogen 2-methylpentanedioate",
        ),
        (
            "CC(C)COC(=O)CCC(=O)O",
            "2-methylpropyl hydrogen butanedioate",
        ),
        (
            "ClCCOC(=O)C(C)CCC(=O)O",
            "1-(2-chloroethyl) hydrogen 2-methylpentanedioate",
        ),
        ("COC(=O)CCCC(=O)O", "methyl hydrogen pentanedioate"),
        (
            "CCOC(=O)C(C)CCC(=O)O",
            "1-ethyl hydrogen 2-methylpentanedioate",
        ),
        (
            "CCOC(=O)CCC(C)C(=O)O",
            "5-ethyl hydrogen 2-methylpentanedioate",
        ),
        (
            "COC(=O)C(Br)CC(=O)O",
            "1-methyl hydrogen 2-bromobutanedioate",
        ),
        (
            "COC(=O)CC(Br)C(=O)O",
            "4-methyl hydrogen 2-bromobutanedioate",
        ),
        (
            "COC(=O)c1cccc(Cl)c1C(=O)O",
            "1-methyl hydrogen 3-chlorobenzene-1,2-dicarboxylate",
        ),
        (
            "COC(=O)c1c(Cl)cccc1C(=O)O",
            "2-methyl hydrogen 3-chlorobenzene-1,2-dicarboxylate",
        ),
        (
            "CCCOC(=O)CCC(C)(OC(=O)C)C(=O)O",
            "5-propyl hydrogen 2-(acetyloxy)-2-methylpentanedioate",
        ),
        (
            "CCOC(=O)CC(O)CC(=O)O",
            "ethyl hydrogen 3-hydroxypentanedioate",
        ),
        ("COC(=O)C=CC(=O)O", "methyl hydrogen but-2-enedioate"),
        ("OC(=O)CCCC(=O)Oc1ccccc1", "phenyl hydrogen pentanedioate"),
        (
            "CCOC(=O)C1CCC(C(=O)O)CC1",
            "ethyl hydrogen cyclohexane-1,4-dicarboxylate",
        ),
        (
            "CCCCOC(=O)CCC(C)C(=O)O",
            "5-butyl hydrogen 2-methylpentanedioate",
        ),
        (
            "COC(=O)CCCCCCCCCCCCCCCCCCCC(=O)O",
            "methyl hydrogen henicosanedioate",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let options = NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        };
        for _ in 0..2 {
            let named = structure_to_name(&g, &options).unwrap_or_else(|e| panic!("{sm}: {e:?}"));
            assert_eq!(named.name, word);
            g.atoms.sort_by_key(|a| a.id.clone());
            g.atoms.rotate_left(5);
            g.bonds.reverse();
            for b in &mut g.bonds {
                b.atoms.reverse();
            }
        }
        let mut input = NameInput {
            name: word.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let a = analyze_name(&input, &Default::default()).unwrap();
        assert!(chemistry::same_benzene_core_representation(&g, &a.parsed.graph).unwrap());
        a.input_requirement.unwrap();
        input.kind = Some(NameKind::Preferred);
        let b = analyze_name(&input, &Default::default()).unwrap();
        assert!(b.input_requirement.is_err());
        assert_eq!(a.parsed.graph, b.parsed.graph);
        assert_ne!(b.parsed.canonical_name, word);
    }
}

#[test]
fn partial_hydrogen_ester_needs_a_locant_only_for_distinguishable_sites() {
    use chemsema_nomenclature::{analyze_name, NamingFailure};
    let source = |name: &str| {
        analyze_name(
            &NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            },
            &Default::default(),
        )
    };
    for word in [
        "ethyl hydrogen 2-methylpentanedioate",
        "methyl hydrogen 3-chlorophthalate",
    ] {
        assert!(
            matches!(source(word), Err(NamingFailure::Ambiguous { .. })),
            "{word}"
        );
    }
    for word in [
        "2-ethyl hydrogen 2-methylpentanedioate",
        "0-ethyl hydrogen pentanedioate",
        "diethyl hydrogen pentanedioate",
    ] {
        assert!(source(word).is_err(), "{word}");
    }
    for word in [
        "1-ethyl hydrogen pentanedioate",
        "05-ethyl hydrogen 2-methylpentanedioate",
    ] {
        assert!(source(word).unwrap().input_requirement.is_err(), "{word}");
    }
}

#[test]
fn retained_partial_acids_preserve_the_full_ester_site() {
    use chemsema_nomenclature::{analyze_name, chemistry, smiles, structure_to_name};
    for (sm, word) in [
        ("CCOC(=O)CCCCC(=O)O", "ethyl hydrogen adipate"),
        ("CCOC(=O)CCC(=O)O", "ethyl hydrogen succinate"),
        ("COC(=O)c1ccc(C(=O)O)cc1", "methyl hydrogen terephthalate"),
        (
            "COC(=O)c1cccc(Cl)c1C(=O)O",
            "1-methyl hydrogen 3-chlorophthalate",
        ),
        ("COC(=O)C(=O)O", "methyl hydrogen oxalate"),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let options = NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Retained,
        };
        let named = structure_to_name(&g, &options).unwrap_or_else(|e| panic!("{sm}: {e:?}"));
        assert_eq!(named.name, word);
        for kind in [NameKind::Retained, NameKind::Preferred] {
            let input = NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            };
            let a = analyze_name(&input, &Default::default()).unwrap();
            assert_eq!(a.input_requirement.is_ok(), kind == NameKind::Retained);
            assert!(chemistry::same_benzene_core_representation(&g, &a.parsed.graph).unwrap());
        }
    }
}
