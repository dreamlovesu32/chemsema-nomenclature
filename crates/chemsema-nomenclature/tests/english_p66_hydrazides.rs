use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn parse(name: &str, kind: NameKind) -> chemsema_nomenclature::NameParseResult {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
}

#[test]
fn p663_each_rule_family_has_a_public_bidirectional_pin() {
    for name in [
        "pentanehydrazide",
        "benzene-1,2-dicarbohydrazide",
        "3-hydrazinyl-3-oxopropanoic acid",
        "N-methylacetohydrazide",
        "propanethiohydrazide",
        "dicarbonic dihydrazide",
        "2-(benzylidenehydrazinyl)-2-oxoacetamide",
    ] {
        let parsed = parse(name, NameKind::Preferred);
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
                .any(|decision| decision.source_section.starts_with("P-66.3"))
        );
    }
}

#[test]
fn p663_source_general_alternatives_reconstruct_the_pin_graph() {
    for (general, preferred) in [
        ("succinohydrazide", "butanedihydrazide"),
        ("phthalohydrazide", "benzene-1,2-dicarbohydrazide"),
        (
            "(hydrazinylsulfonyl)acetic acid",
            "(hydrazinesulfonyl)acetic acid",
        ),
        (
            "4-(2-acetylhydrazin-1-yl)benzoic acid",
            "4-acetohydrazidobenzoic acid",
        ),
        ("carbonic dihydrazide", "hydrazinecarbohydrazide"),
        (
            "N′-benzylideneoxamic hydrazide",
            "2-(benzylidenehydrazinyl)-2-oxoacetamide",
        ),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(general_graph.is_isomorphic_to(&preferred_graph).unwrap());
    }
}

#[test]
fn p663_prefixes_are_open_valence_graphs() {
    for (name, kind) in [
        ("hydrazinecarbonyl", NameKind::Preferred),
        ("carbonohydrazidoyl", NameKind::Systematic),
        ("hydrazinylcarbonyl", NameKind::Systematic),
        ("hydrazinesulfonyl", NameKind::Preferred),
        ("hydrazinylsulfonyl", NameKind::Systematic),
        ("hydrazinesulfinyl", NameKind::Preferred),
        ("hydrazinylsulfinyl", NameKind::Systematic),
    ] {
        let parsed = parse(name, kind);
        assert_eq!(
            parsed
                .graph
                .free_valence_topology()
                .expect("prefix topology")
                .sites
                .len(),
            1
        );
    }
}

#[test]
fn p663_source_displaced_names_are_hard_rejected() {
    for name in [
        "pentanohydrazide",
        "1-acetyl-1-methylhydrazine",
        "(propanethioyl)hydrazine",
        "thioglycolic dihydrazide",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_err();
        assert!(format!("{error:?}").contains("P-66.3.1"));
    }

    // P-66.6.1.1.3 prints this as a valid general name, not as a PIN.
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "hydrazinecarbaldehyde".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}

#[test]
fn p663_generated_parent_families_round_trip_through_public_apis() {
    for name in [
        "heptanehydrazide",
        "decanedihydrazide",
        "cyclopropanecarbohydrazide",
        "ethanesulfonohydrazide",
        "propanesulfinohydrazide",
        "butaneselenonohydrazide",
        "pentaneseleninohydrazide",
        "hexanetelluronohydrazide",
        "heptanetellurinohydrazide",
        "pentaneselenohydrazide",
        "hexanetellurohydrazide",
        "methanesulfonothiohydrazide",
        "ethanesulfonoselenohydrazide",
        "propanesulfonotellurohydrazide",
    ] {
        let parsed = parse(name, NameKind::Preferred);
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
                .any(|decision| decision.source_section.starts_with("P-66.3"))
        );
    }
}

#[test]
fn p663_generated_ring_carbochalcogenohydrazides_round_trip() {
    for name in [
        "cyclopropanecarbothiohydrazide",
        "cyclohexanecarboselenohydrazide",
        "cycloheptanecarbotellurohydrazide",
        "cyclodecanecarbothiohydrazide",
    ] {
        let parsed = parse(name, NameKind::Preferred);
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.3.4")
                && decision.rule_id.contains("ring-carbochalcogenohydrazide")
        }));
    }
}

#[test]
fn p663_generated_distributed_polycarbohydrazides_use_lowest_locants() {
    for name in [
        "methane-1,1,1,1-tetracarbohydrazide",
        "pentane-1,2,5-tricarbohydrazide",
        "hexane-2,2,5-tricarbohydrazide",
        "heptane-1,3,5,7-tetracarbohydrazide",
    ] {
        let parsed = parse(name, NameKind::Preferred);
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.3.1.1")
                && decision
                    .rule_id
                    .contains("generated-unbranched-polycarbohydrazide")
        }));
    }
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "pentane-1,4,5-tricarbohydrazide".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}

#[test]
fn p663_generated_n_and_n_prime_alkyl_locants_round_trip() {
    for name in [
        "N-propylhexanehydrazide",
        "N′-ethylpentanehydrazide",
        "N,N′-dibutylheptanehydrazide",
        "N′,N′-dimethylnonanehydrazide",
        "N,N′,N′-triethyldecanehydrazide",
    ] {
        let parsed = parse(name, NameKind::Preferred);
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
                .any(|decision| decision.source_section.contains("P-66.3.3.1"))
        );
    }
}

#[test]
fn p663_mixed_p29_n_substituents_round_trip_and_group_equal_prefixes() {
    // P-66.3.3.1, PDF pp. 663-664: alkyl, aryl, cycloalkyl, etc. are
    // ordinary prefix names at N/N′. These reviewer-created cases prove the
    // implementation is not the former same-straight-alkyl enumeration.
    for name in [
        "N-ethyl-N′-phenylpropanehydrazide",
        "N′-cyclohexyl-N′-methylbutanehydrazide",
        "N,N′-dimethyl-N′-phenylpentanehydrazide",
        "N′-phenyl-N-(propan-2-yl)hexanehydrazide",
    ] {
        let parsed = parse(name, NameKind::Preferred);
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section == "P-66.3.3.1/P-29/P-16.9"
                && decision.rule_id.contains("generated-n-organyl-hydrazide")
        }));
    }
}

#[test]
fn p663_generated_hydrazido_prefixes_are_terminal_n_open_valences() {
    for name in ["formohydrazido", "acetohydrazido", "hexanehydrazido"] {
        let parsed = parse(name, NameKind::Preferred);
        assert_eq!(
            parsed
                .graph
                .free_valence_topology()
                .expect("P-66.3.2.3 prefix topology")
                .sites
                .len(),
            1
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(named.name, name);
    }
}

#[test]
fn p663_generated_polycarbonic_dihydrazides_round_trip() {
    for name in [
        "tricarbonic dihydrazide",
        "2,4-diimidotricarbonic dihydrazide",
        "2-imido-4-thiotricarbonic dihydrazide",
        "2,4-diselenotricarbonic dihydrazide",
        "2,4,6-tritellurotetracarbonic dihydrazide",
    ] {
        let parsed = parse(name, NameKind::Preferred);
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
                .any(|decision| decision.source_section.contains("P-66.3.5.2"))
        );
    }
}

#[test]
fn p663_semioxamazones_name_the_imine_residue_through_p29() {
    // P-66.3.6 defines R=N-NH-CO-CO-NH2 generally.  The displayed
    // benzylidene member therefore cannot be a one-name fixture: aldehyde-
    // and ketone-derived ylidene residues must pass through the same P-29
    // divalent-prefix grammar in both directions.
    for (preferred, general, smiles) in [
        (
            "2-(ethylidenehydrazinyl)-2-oxoacetamide",
            "N′-ethylideneoxamic hydrazide",
            "CC=NNC(=O)C(=O)N",
        ),
        (
            "2-(propan-2-ylidenehydrazinyl)-2-oxoacetamide",
            "N′-propan-2-ylideneoxamic hydrazide",
            "CC(C)=NNC(=O)C(=O)N",
        ),
        (
            "2-(cyclopentylidenehydrazinyl)-2-oxoacetamide",
            "N′-cyclopentylideneoxamic hydrazide",
            "C1CCCC1=NNC(=O)C(=O)N",
        ),
    ] {
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        let general_graph = parse(general, NameKind::Systematic).graph;
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(preferred_graph.is_isomorphic_to(&expected).unwrap());
        assert!(preferred_graph.is_isomorphic_to(&general_graph).unwrap());
        for (graph, kind, expected) in [
            (&preferred_graph, NameKind::Preferred, preferred),
            (&general_graph, NameKind::Systematic, general),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
            assert_eq!(named.name, expected);
            assert!(named.decisions.iter().any(|decision| {
                decision.source_section == "P-66.3.6/P-29"
                    && decision.rule_id.contains("semioxamazone-ylidene-prefix")
            }));
        }
    }
}
