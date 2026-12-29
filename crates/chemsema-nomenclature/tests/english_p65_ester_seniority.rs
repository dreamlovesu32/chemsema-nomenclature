use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p656336_source_pairs_are_publicly_graph_equivalent_and_preferred() {
    for (preferred, general) in [
        ("4-(acetyloxy)benzoic acid", "4-hydroxybenzoic acid acetate"),
        (
            "5α-cholestane-3β,6α-diyl diacetate",
            "5α-cholestane-3β,6α-diol diacetate",
        ),
    ] {
        let preferred_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: preferred.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"))
            .graph;
        let general_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: general.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("{general}: {error:?}"))
            .graph;
        assert!(
            preferred_graph.is_isomorphic_to(&general_graph).unwrap(),
            "{preferred} != {general}"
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.starts_with("P-65.6.3.3.6")));
    }
}

#[test]
fn p656336_generated_acyloxybenzoic_acids_are_publicly_bidirectional() {
    for (preferred, general) in [
        (
            "2-(propanoyloxy)benzoic acid",
            "2-hydroxybenzoic acid propanoate",
        ),
        (
            "3-(butanoyloxy)benzoic acid",
            "3-hydroxybenzoic acid butanoate",
        ),
        (
            "4-(hexanoyloxy)benzoic acid",
            "4-hydroxybenzoic acid hexanoate",
        ),
    ] {
        let preferred_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: preferred.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"))
            .graph;
        let general_graph = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: general.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("{general}: {error:?}"))
            .graph;
        assert!(preferred_graph.is_isomorphic_to(&general_graph).unwrap());

        let named = EnglishIupac2013Engine
            .name_graph(
                &preferred_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        assert_eq!(named.name, preferred);
        assert!(named
            .decisions
            .iter()
            .any(|decision| { decision.source_section.contains("P-65.6.3.3.6") }));
    }
}

#[test]
fn hydroxy_acid_and_acyl_roles_are_independent_of_storage() {
    use chemsema_nomenclature::{analyze_name, chemistry, smiles, structure_to_name};
    for (sm, word) in [
        (
            "CC(=O)Oc1cc(O)cc(C(=O)O)c1",
            "3,5-dihydroxybenzoic acid acetate",
        ),
        ("CC(=O)Oc1ccc(C(=O)O)cc1", "4-hydroxybenzoic acid acetate"),
        ("CCC(=O)Oc1ccccc1C(=O)O", "2-hydroxybenzoic acid propanoate"),
        (
            "CCCC(=O)Oc1cccc(C(=O)O)c1",
            "3-hydroxybenzoic acid butanoate",
        ),
        (
            "CC(=O)Oc1ccc(C(=O)O)c(Cl)c1",
            "2-chloro-4-hydroxybenzoic acid acetate",
        ),
        (
            "ClCC(=O)Oc1ccc(C(=O)O)cc1",
            "4-hydroxybenzoic acid chloroacetate",
        ),
        (
            "CC(C)C(=O)Oc1cccc(C(=O)O)c1",
            "3-hydroxybenzoic acid 2-methylpropanoate",
        ),
        (
            "O=C(Oc1cccc(C(=O)O)c1)c1ccccc1",
            "3-hydroxybenzoic acid benzoate",
        ),
        ("CC(=O)OCC(=O)O", "hydroxyacetic acid acetate"),
        ("CC(=O)OC(C)C(=O)O", "2-hydroxypropanoic acid acetate"),
        ("CCC(=O)OCCC(=O)O", "3-hydroxypropanoic acid propanoate"),
        (
            "C=CC(=O)Oc1ccc(C(=O)O)cc1",
            "4-hydroxybenzoic acid prop-2-enoate",
        ),
        (
            "CC(=O)OC1CCC(C(=O)O)CC1",
            "4-hydroxycyclohexane-1-carboxylic acid acetate",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let options = NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        };
        for _ in 0..2 {
            let n = structure_to_name(&g, &options).unwrap_or_else(|e| panic!("{word}: {e:?}"));
            assert_eq!(n.name, word);
            g.atoms.rotate_left(3);
            g.bonds.reverse();
            for b in &mut g.bonds {
                b.atoms.reverse();
            }
        }
        let pin = structure_to_name(
            &g,
            &NamingOptions {
                kind: NameKind::Preferred,
                ..options
            },
        )
        .unwrap();
        let mut input = NameInput {
            name: word.into(),
            kind: Some(NameKind::Systematic),
            language: NamingLanguage::English,
        };
        let a =
            analyze_name(&input, &Default::default()).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(a.input_requirement.is_ok(), "{word}");
        assert_eq!(a.parsed.canonical_name, pin.name);
        assert!(chemistry::same_benzene_core_representation(&a.parsed.graph, &g).unwrap());
        input.kind = Some(NameKind::Preferred);
        assert!(analyze_name(&input, &Default::default())
            .unwrap()
            .input_requirement
            .is_err());
    }
}
#[test]
fn steroid_acyl_components_keep_every_tetrahedron() {
    use chemsema_nomenclature::{analyze_name, smiles, structure_to_name};
    // Independent connectivity and chiral order of the p.622 structure.
    let diacetate="C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C[C@@H]([C@@H]4[C@@]3(CC[C@@H](C4)OC(=O)C)C)OC(=O)C)C";
    for (sm, sites, anion) in [
        (
            diacetate.replacen("OC(=O)C", "OC(=O)CC", 1),
            "3β,6α",
            "6-acetate 3-propanoate",
        ),
        (
            diacetate.replace("C)OC(=O)C)C", "C)OC(=O)CC)C"),
            "3β,6α",
            "3-acetate 6-propanoate",
        ),
        (diacetate.to_string(), "3β,6α", "diacetate"),
        (
            diacetate.replace("OC(=O)C", "OC(=O)CC"),
            "3β,6α",
            "dipropanoate",
        ),
        (
            diacetate.replace("OC(=O)C", "OC(=O)c5ccccc5"),
            "3β,6α",
            "dibenzoate",
        ),
        (
            diacetate.replace("[C@@H](C4)", "[C@H](C4)"),
            "3α,6α",
            "diacetate",
        ),
        (
            diacetate.replace("[C@@H]([C@@H]4", "[C@H]([C@@H]4"),
            "3β,6β",
            "diacetate",
        ),
        (
            diacetate.replace("OC(=O)C", "OC(=O)C(C)C"),
            "3β,6α",
            "bis(2-methylpropanoate)",
        ),
    ] {
        let mut g = smiles::parse_smiles(&sm).unwrap();
        assert_eq!(g.stereo.len(), 10);
        g.atoms.rotate_left(9);
        g.stereo.reverse();
        g.bonds.reverse();
        for (suffix, kind) in [
            ("diyl", NameKind::Preferred),
            ("diol", NameKind::Systematic),
        ] {
            let word = format!("5α-cholestane-{sites}-{suffix} {anion}");
            let n = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|e| panic!("{word}: {e:?}"));
            assert_eq!(n.name, word);
            let mut input = NameInput {
                name: word.clone(),
                kind: Some(kind),
                language: NamingLanguage::English,
            };
            let a = analyze_name(&input, &Default::default())
                .unwrap_or_else(|e| panic!("{word}: {e:?}"));
            assert!(a.input_requirement.is_ok(), "{word}");
            assert!(g.is_isomorphic_to(&a.parsed.graph).unwrap());
            input.kind = Some(NameKind::Preferred);
            assert_eq!(
                analyze_name(&input, &Default::default())
                    .unwrap()
                    .input_requirement
                    .is_ok(),
                suffix == "diyl"
            );
        }
    }
}

#[test]
fn mixed_steroid_acid_sites_must_be_resolved_before_name_selection() {
    use chemsema_nomenclature::{analyze_name, NamingFailure};
    let read = |tail: &str| {
        analyze_name(
            &NameInput {
                name: format!("5α-cholestane-3β,6α-diyl {tail}"),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            },
            &Default::default(),
        )
    };
    assert!(matches!(
        read("acetate propanoate"),
        Err(NamingFailure::Ambiguous { .. })
    ));
    for tail in [
        "6-propanoate 3-acetate",
        "6-acetate propanoate",
        "03-acetate 6-propanoate",
    ] {
        assert!(read(tail).unwrap().input_requirement.is_err(), "{tail}");
    }
    for tail in [
        "3-acetate 3-propanoate",
        "4-acetate 6-propanoate",
        "triacetate",
    ] {
        assert!(read(tail).is_err(), "{tail}");
    }
}

#[test]
fn distinct_free_hydroxyls_require_a_site_for_single_acylation() {
    use chemsema_nomenclature::{analyze_name, NamingFailure};
    let input = NameInput {
        name: "2,4-dihydroxybenzoic acid acetate".into(),
        kind: None,
        language: NamingLanguage::English,
    };
    assert!(matches!(
        analyze_name(&input, &Default::default()),
        Err(NamingFailure::Ambiguous { .. })
    ));
}
