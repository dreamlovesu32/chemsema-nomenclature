use chemsema_nomenclature::graph::BondKind;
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
fn p666_each_rule_family_has_a_public_bidirectional_pin() {
    for name in [
        "pentanal",
        "butane-1,2,4-tricarbaldehyde",
        "phosphanecarbaldehyde",
        "formaldehyde",
        "benzene-1,2-dicarbaldehyde",
        "4-oxobutanoic acid",
        "formic anhydride",
        "ethanethial",
        "4-(methanethioyl)benzoic acid",
        "3-oxobutanal",
        "1,1-diethoxypropane",
        "2-ethyl-1,3-dioxolane",
        "1-ethoxybutan-1-ol",
        "1,1-bis(methylsulfanyl)pentane",
        "1-(ethylsulfanyl)propane-1-thiol",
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
                .any(|decision| decision.source_section.contains("P-66.6")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p666_hydrazinecarbaldehyde_defers_to_the_senior_hydrazide_pin() {
    // P-66.6.1.1.3 explicitly prints hydrazinecarbaldehyde as an aldehyde
    // construction and formohydrazide as the PIN because hydrazide is senior.
    let general = parse("hydrazinecarbaldehyde", NameKind::Systematic);
    let general_name = EnglishIupac2013Engine
        .name_graph(
            &general.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Systematic,
            },
        )
        .unwrap();
    assert_eq!(general_name.name, "hydrazinecarbaldehyde");
    assert!(general_name.decisions.iter().any(|decision| {
        decision.source_section.contains("P-66.6.1.1.3")
            && decision.source_section.contains("P-66.3.1.2.1")
    }));

    let preferred = EnglishIupac2013Engine
        .name_graph(
            &general.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
    assert_eq!(preferred.name, "formohydrazide");
}

#[test]
fn p666_ring_preferred_side_chain_example_encodes_the_printed_heptanal_graph() {
    // P-66.6.1.3, PDF p. 686: seven side-chain carbons plus five ring
    // carbons plus the ring formyl carbon give 13 carbons, and both C=O
    // carbons are aldehydic (one implicit hydrogen each), not ketonic.
    let parsed = parse(
        "2-(7-oxoheptyl)cyclopentane-1-carbaldehyde",
        NameKind::Preferred,
    );
    assert_eq!(
        parsed
            .graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 6)
            .count(),
        13
    );
    let aldehyde_carbons = parsed
        .graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double)
        .filter_map(|bond| {
            let left = parsed
                .graph
                .atoms
                .iter()
                .find(|atom| atom.id == bond.atoms[0])?;
            let right = parsed
                .graph
                .atoms
                .iter()
                .find(|atom| atom.id == bond.atoms[1])?;
            match (left.atomic_number, right.atomic_number) {
                (6, 8) => Some(left),
                (8, 6) => Some(right),
                _ => None,
            }
        })
        .collect::<Vec<_>>();
    assert_eq!(aldehyde_carbons.len(), 2);
    assert!(aldehyde_carbons
        .iter()
        .all(|carbon| carbon.implicit_hydrogens == 1));

    let general = parse("7-(2-formylcyclopentyl)heptanal", NameKind::Systematic);
    assert!(parsed.graph.is_isomorphic_to(&general.graph).unwrap());
}

#[test]
fn p666_generated_unbranched_aldehydes_are_publicly_bidirectional() {
    for name in [
        "butanal",
        "heptanal",
        "decanal",
        "propane-1,2,3-tricarbaldehyde",
        "octane-1,2,8-tricarbaldehyde",
        "icosane-1,2,20-tricarbaldehyde",
        "ethanedial",
        "propanedial",
        "butanedial",
        "hexanedial",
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
                .any(|decision| decision.source_section.contains("P-66.6.1.1")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p666_acetals_compose_branched_p29_alkyl_fragments() {
    // P-66.6.5.1.1/P-29, PDF pp. 688-689: the preferred substitutive
    // construction names the actual O-bound groups; they are not merely two
    // straight-chain carbon counts.
    for name in [
        "1,1-bis(propan-2-yloxy)pentane",
        "1-ethoxy-1-(2-methylpropoxy)hexane",
        "1-ethoxy-1-(propan-2-ylsulfanyl)pentane",
        "1,1-bis(2-methylpropylsulfanyl)hexane",
        "1-(2-methylpropylselanyl)-1-(propan-2-yltellanyl)heptane",
        "1,1-diphenoxypropane",
        "1-(cyclohexylsulfanyl)-1-phenoxybutane",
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
            decision.source_section.contains("P-29") && decision.rule_id.contains("p29-acyclic")
        }));
    }
}

#[test]
fn p666_cycloalkane_acetals_compose_branched_p29_alkyl_fragments() {
    // P-66.6.5.1.1/P-66.6.5.3/P-29, PDF pp. 688-690: the ring remains
    // the parent, but each heteroatom-bound organyl group is independently
    // named rather than reduced to a straight-chain carbon count.
    for name in [
        "1,1-bis(propan-2-yloxy)cyclopentane",
        "1-ethoxy-1-(2-methylpropylsulfanyl)cyclohexane",
        "1-(2-methylpropylselanyl)-1-(propan-2-yltellanyl)cycloheptane",
        "1-cyclohexyloxy-1-phenoxycyclopentane",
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
            decision.source_section.contains("P-29")
                && decision.rule_id.contains("p29-cycloalkane-acetal")
        }));
    }
}

#[test]
fn p666_internal_ketals_compose_branched_p29_alkyl_fragments() {
    // P-66.6.5.1.1/P-66.6.5.3/P-29, PDF pp. 688-690: both carbon paths
    // determine the internal parent and locant; the two organyl branches
    // still use the shared P-29 naming rules.
    for name in [
        "3,3-bis(propan-2-yloxy)hexane",
        "2-ethoxy-2-(2-methylpropylsulfanyl)pentane",
        "4-(2-methylpropylselanyl)-4-(propan-2-yltellanyl)nonane",
        "3-cyclohexyloxy-3-phenoxyhexane",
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
            decision.source_section.contains("P-29")
                && decision.rule_id.contains("p29-linear-internal-acetal")
        }));
    }
}

#[test]
fn p666_terminal_hemiacetals_compose_branched_p29_alkyl_fragments() {
    // P-66.6.5.2/P-66.6.5.4/P-29, PDF pp. 689-690: the hydrogen-bearing
    // chalcogen determines the suffix; the substituted branch remains a
    // fully named P-29 organyl fragment.
    for name in [
        "1-(propan-2-yloxy)pentan-1-ol",
        "1-(2-methylpropylsulfanyl)hexane-1-selenol",
        "1-(propan-2-yltellanyl)heptane-1-thiol",
        "1-phenoxybutan-1-ol",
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
            decision.source_section.contains("P-29")
                && decision.rule_id.contains("p29-terminal-hemiacetal")
        }));
    }
}

#[test]
fn p666_internal_hemiketals_compose_branched_p29_alkyl_fragments() {
    // P-66.6.5.2/P-66.6.5.4/P-29, PDF pp. 689-690: parent and suffix
    // locants come from the two carbon paths; the other branch is a P-29
    // organyl fragment rather than a stored chain length.
    for name in [
        "3-(propan-2-yloxy)hexan-3-ol",
        "2-(2-methylpropylsulfanyl)pentane-2-selenol",
        "4-(propan-2-yltellanyl)nonane-4-thiol",
        "3-phenoxyhexan-3-ol",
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
            decision.source_section.contains("P-29")
                && decision.rule_id.contains("p29-linear-internal-hemiketal")
        }));
    }
}

#[test]
fn p666_cycloalkane_hemiketals_compose_branched_p29_alkyl_fragments() {
    // P-66.6.5.2/P-66.6.5.4/P-29, PDF pp. 689-690: the simple carbon ring
    // remains the suffix parent while the substituted chalcogen branch is
    // named by the same P-29 fragment machinery.
    for name in [
        "1-(propan-2-yloxy)cyclopentan-1-ol",
        "1-(2-methylpropylsulfanyl)cyclohexane-1-selenol",
        "1-(propan-2-yltellanyl)cycloheptane-1-thiol",
        "1-phenoxycyclohexan-1-ol",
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
            decision.source_section.contains("P-29")
                && decision.rule_id.contains("p29-cycloalkane-hemiketal")
        }));
    }
}

#[test]
fn p666_p29_acetal_composition_does_not_erase_parent_unsaturation() {
    // P-66.6.5/P-31: allowing a phenyl or other unsaturated P-29 branch
    // must not let the acetal compositor silently treat a double bond in the
    // selected parent chain as an alkane bond.
    let graph = chemsema_nomenclature::smiles::parse_smiles("C=CC(Oc1ccccc1)(O)CC").unwrap();
    if let Ok(named) = EnglishIupac2013Engine.name_graph(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    ) {
        assert!(!named
            .decisions
            .iter()
            .any(|decision| decision.rule_id.contains("p29-linear-internal-acetal")));
    }
}

#[test]
fn p666_generated_terminal_oxo_alkanoic_acids_are_publicly_bidirectional() {
    for name in [
        "3-oxopropanoic acid",
        "4-oxobutanoic acid",
        "10-oxodecanoic acid",
        "20-oxoicosanoic acid",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.1.3")));
        if name != "4-oxobutanoic acid" {
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.rule_id.contains("terminal-oxo-alkanoic-acid")));
        }
    }
}

#[test]
fn p666_generated_formyl_cycloalkane_carboxylic_acids_are_publicly_bidirectional() {
    for name in [
        "2-formylcyclopropane-1-carboxylic acid",
        "3-formylcyclopentane-1-carboxylic acid",
        "4-formylcyclohexane-1-carboxylic acid",
        "6-formylcyclodecane-1-carboxylic acid",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.1.3")));
        if name != "4-formylcyclohexane-1-carboxylic acid" {
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.rule_id.contains("formyl-cycloalkane")));
        }
    }
}

#[test]
fn p666_generated_linear_polyoxo_aldehydes_are_publicly_bidirectional() {
    for name in [
        "2-oxopropanal",
        "3-oxobutanal",
        "2,4-dioxopentanal",
        "2,3,5-trioxohexanal",
        "2,3,4,5,6-pentaoxoheptanal",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.4")));
        if name != "3-oxobutanal" {
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.rule_id.contains("polyoxo-aldehyde")));
        }
    }
}

#[test]
fn p666_generated_linear_polyhydroxy_aldehydes_are_publicly_bidirectional() {
    for name in [
        "2-hydroxyethanal",
        "2-hydroxypropanal",
        "2,3-dihydroxybutanal",
        "2,3,4-trihydroxypentanal",
        "2,4,6-trihydroxyheptanal",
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
            decision.source_section.contains("P-66.6.4")
                && decision.rule_id.contains("polyhydroxy-aldehyde")
        }));
    }
}

#[test]
fn p666_generated_linear_polyamino_aldehydes_are_publicly_bidirectional() {
    for name in [
        "2-aminoethanal",
        "2-aminopropanal",
        "2,3-diaminobutanal",
        "2,3,4-triaminopentanal",
        "2,4,6-triaminoheptanal",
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
            decision.source_section.contains("P-66.6.4")
                && decision.rule_id.contains("polyamino-aldehyde")
        }));
    }
}

#[test]
fn p666_generated_linear_polyimino_aldehydes_are_publicly_bidirectional() {
    for name in [
        "2-iminopropanal",
        "3-iminobutanal",
        "2,4-diiminopentanal",
        "2,3,5-triiminohexanal",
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
            decision.source_section.contains("P-66.6.4")
                && decision.rule_id.contains("polyimino-aldehyde")
        }));
    }
}

#[test]
fn p666_generated_linear_oxo_hydroxy_aldehydes_are_publicly_bidirectional() {
    for name in [
        "4-hydroxy-3-oxopentanal",
        "2-hydroxy-3-oxoheptanal",
        "2,5-dihydroxy-3,4-dioxohexanal",
        "2,4,6-trihydroxy-3,5-dioxoheptanal",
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
            decision.source_section.contains("P-66.6.4")
                && decision.rule_id.contains("oxo-hydroxy-aldehyde")
        }));
    }
}

#[test]
fn p666_generated_linear_multifunctional_aldehydes_are_publicly_bidirectional() {
    for name in [
        "2-amino-3-hydroxybutanal",
        "2-amino-4-hydroxy-3-oxopentanal",
        "2-amino-4-imino-3-oxohexanal",
        "2,5-diamino-6-hydroxy-3-imino-4-oxoheptanal",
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
            decision.source_section.contains("P-66.6.4")
                && decision.rule_id.contains("multifunctional-aldehyde")
        }));
    }
}

#[test]
fn p666_generated_distributed_polycarbaldehydes_use_lowest_locants() {
    for (n,sites,name) in [
        (1,vec![1,1,1,1],"methanetetracarbaldehyde"),
        (5,vec![1,2,5],"pentane-1,2,5-tricarbaldehyde"),
        (6,vec![2,2,5],"hexane-2,2,5-tricarbaldehyde"),
        (7,vec![1,3,5,7],"heptane-1,3,5,7-tetracarbaldehyde"),
        (10,vec![1,2,4,7,9,10],"decane-1,2,4,7,9,10-hexacarbaldehyde"),
    ] {
        // Independent literal carbon chain and separately supplied CHO sites,
        // never constructed by the name parser under test.
        let literal=(1..=n).map(|i|format!("C{}","(C=O)".repeat(sites.iter().filter(|&&l|l==i).count()))).collect::<Vec<_>>().join("");
        let expected=chemsema_nomenclature::smiles::parse_smiles(&literal).unwrap();
        let parsed=parse(name,NameKind::Preferred);
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(),"{name}");
        let named=EnglishIupac2013Engine.name_graph(&expected,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(named.name,name);
        assert!(named.decisions.iter().any(|d|d.source_section.contains("P-66.6.1.1.2")));
        let plan=chemsema_nomenclature::english::plan::plan_organic_graph(&expected).unwrap().unwrap().structure.unwrap();
        assert_eq!(plan.aldehyde_suffix_operation(),Some(chemsema_nomenclature::english::plan::AldehydeSuffixOperation::External));
    }
    assert!(EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "pentane-1,4,5-tricarbaldehyde".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err());
}

#[test]
fn p666_generated_cycloalkane_carbaldehydes_are_publicly_bidirectional() {
    for (name, smiles) in [
        ("cyclopropanecarbaldehyde", "O=CC1CC1"),
        ("cycloheptanecarbaldehyde", "O=CC1CCCCCC1"),
        ("cyclodecanecarbaldehyde", "O=CC1CCCCCCCCC1"),
        (
            "2-fluorocyclopentane-1-carbaldehyde",
            "O=CC1C(F)CCC1",
        ),
        (
            "3-bromo-2-methylcyclohexane-1-carbaldehyde",
            "O=CC1C(C)C(Br)CCC1",
        ),
        (
            "1-hydroxy-3-(hydroxymethyl)cycloheptane-1-carbaldehyde",
            "O=CC1(O)CC(CO)CCCC1",
        ),
        (
            "2,4-difluorocyclooctane-1-carbaldehyde",
            "O=CC1C(F)CC(F)CCCC1",
        ),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.1.1.3")));
        // P-14.3.3: these formerly asserted PINs omit a required suffix
        // locant. Preserve their General construction and complete target.
        if name.contains("-1-carbaldehyde") {
            let general = name.replace("-1-carbaldehyde", "carbaldehyde");
            assert!(parse(&general, NameKind::Systematic).graph.is_isomorphic_to(&expected).unwrap());
            assert!(EnglishIupac2013Engine.parse_name(&NameInput {
                name: general, language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            }).is_err());
        }
    }
    assert!(EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "5-bromo-6-methylcyclohexanecarbaldehyde".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err());
}

#[test]
fn p666_generated_pnictogen_carbaldehydes_follow_parent_hydride_names() {
    // P-66.6.1.1.3 prints phosphanecarbaldehyde. P-21/P-68 supply the
    // element-specific vertical parent-hydride names used by its congeners.
    for (name, smiles) in [
        ("arsanecarbaldehyde", "[AsH2]C=O"),
        ("stibanecarbaldehyde", "[SbH2]C=O"),
        ("bismuthanecarbaldehyde", "[BiH2]C=O"),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
            decision.source_section.contains("P-66.6.1.1.3")
                && decision.source_section.contains("P-21")
        }));
    }
}

#[test]
fn p666_generated_2_alkyl_1_3_dioxolanes_are_publicly_bidirectional() {
    for name in [
        "2-methyl-1,3-dioxolane",
        "2-propyl-1,3-dioxolane",
        "2-hexyl-1,3-dioxolane",
        "2-decyl-1,3-dioxolane",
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
            decision.source_section.contains("P-66.6.5.1.2")
                && decision.rule_id.contains("2-alkyl-1,3-dioxolane")
        }));
    }
}

#[test]
fn p666_cyclic_acetals_name_complete_p29_organyl_substituents() {
    // P-66.6.5.1.2/P-66.6.5.3/P-29: the C-2 substituent is a complete
    // monovalent fragment, not a C1-C20 linear-alkyl counter.
    for (name, smiles) in [
        ("2-(propan-2-yl)-1,3-dioxolane", "O1C(C(C)C)OCC1"),
        ("2-cyclohexyl-1,3-dioxolane", "O1C(C2CCCCC2)OCC1"),
        ("2-phenyl-1,3-dioxolane", "O1C(c2ccccc2)OCC1"),
        ("2-(propan-2-yl)-1,3-oxathiolane", "O1C(C(C)C)SCC1"),
        ("2-cyclopentyl-1,3-oxathiolane", "O1C(C2CCCC2)SCC1"),
        ("2-phenyl-1,3-oxathiolane", "O1C(c2ccccc2)SCC1"),
        ("2-methyl-1,3-oxaselenolane", "O1C(C)[Se]CC1"),
        ("2-methyl-1,3-oxatellurolane", "O1C(C)[Te]CC1"),
        ("2-methyl-1,3-dithiolane", "S1C(C)SCC1"),
        ("2-methyl-1,3-thiaselenolane", "S1C(C)[Se]CC1"),
        ("2-methyl-1,3-thiatellurolane", "S1C(C)[Te]CC1"),
        ("2-methyl-1,3-diselenolane", "[Se]1C(C)[Se]CC1"),
        ("2-methyl-1,3-selenatellurolane", "[Se]1C(C)[Te]CC1"),
        ("2-methyl-1,3-ditellurolane", "[Te]1C(C)[Te]CC1"),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
            decision.source_section.contains("P-66.6.5")
                && decision.source_section.contains("P-29")
        }));
    }
}

#[test]
fn p666_generated_2_alkyl_1_3_oxathiolanes_are_publicly_bidirectional() {
    for name in [
        "2-methyl-1,3-oxathiolane",
        "2-ethyl-1,3-oxathiolane",
        "2-pentyl-1,3-oxathiolane",
        "2-decyl-1,3-oxathiolane",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.5.3")));
        if name != "2-methyl-1,3-oxathiolane" {
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.rule_id.contains("2-alkyl-1,3-oxathiolane")));
        }
    }
}

#[test]
fn p666_generated_cyclic_spiroketals_are_publicly_bidirectional() {
    for name in [
        "1,4-dioxaspiro[4.4]nonane",
        "1,4-dioxaspiro[4.5]decane",
        "1-oxa-4-thiaspiro[4.7]dodecane",
        "1-oxa-4-selenaspiro[4.4]nonane",
        "1-oxa-4-telluraspiro[4.15]icosane",
        // P-66.6.5.1.2 + P-24: a propylene-derived six-membered ketal ring.
        "1,5-dioxaspiro[5.5]undecane",
        // P-24: the cyclopropane ring is smaller and is therefore numbered first.
        "3,6-dithiaspiro[2.4]heptane",
        // P-66.6.5.3: Te analogues use the same cyclic-ketal construction.
        "1-oxa-6-telluraspiro[6.6]tridecane",
        // P-24 + P-66.6.5.3: mixed chalcogens after a smaller carbon ring.
        "4-thia-8-selenaspiro[3.5]nonane",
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
            decision.source_section.contains("P-66.6.5") && decision.source_section.contains("P-24")
        }));
    }
}

#[test]
fn p666_generated_cycloalkane_carbachalcogenaldehydes_are_publicly_bidirectional() {
    for name in [
        "cyclopropanecarbothialdehyde",
        "cyclohexanecarboselenaldehyde",
        "cycloheptanecarbotelluraldehyde",
        "cyclodecanecarbothialdehyde",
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
            decision.source_section.contains("P-66.6.3")
                && decision.rule_id.contains("cycloalkane-carba")
        }));
    }
}

#[test]
fn p666_generated_benzene_carbachalcogenaldehydes_are_publicly_bidirectional() {
    for name in ["benzenecarboselenaldehyde", "benzenecarbotelluraldehyde"] {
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
            decision.source_section.contains("P-66.6.3")
                && decision.rule_id.contains("benzene-carba")
        }));
    }
}

#[test]
fn p666_generated_unbranched_chalcogen_aldehydes_are_publicly_bidirectional() {
    for name in [
        "methanethial",
        "butanethial",
        "hexaneselenal",
        "decanetellanal",
        "ethanedithial",
        "pentanedithial",
        "butanediselenal",
        "hexaneditellanal",
        "sulfanylidene",
        "selanylidene",
        "tellanylidene",
        "methanethioyl",
        "methaneselenoyl",
        "methanetelluroyl",
    ] {
        let parsed = parse(name, NameKind::Preferred);
        if !name.ends_with("al") {
            assert_eq!(parsed.graph.free_valence_topology().unwrap().sites.len(), 1);
        }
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
                .any(|decision| decision.source_section.contains("P-66.6.3")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p6663_chalcogen_suffix_keeps_the_complete_substituted_aldehyde_name() {
    // P-66.6.3/Table 6.4 together with P-66.6.4: replacing aldehydic oxygen
    // changes the suffix, while lower-ranked hydroxy/amino/oxo groups remain
    // the locanted prefixes selected for the complete aldehyde parent.
    for (name, smiles) in [
        ("4-hydroxybutanethial", "OCCCC=S"),
        ("3-aminopropaneselenal", "NCCC=[Se]"),
        ("4-oxopentanetellanal", "CC(=O)CCC=[Te]"),
        (
            "3-bromo-2-methylcyclohexane-1-carboselenaldehyde",
            "[Se]=CC1C(C)C(Br)CCC1",
        ),
        (
            "5-(hydroxymethyl)furan-2-carbothialdehyde",
            "S=Cc1ccc(CO)o1",
        ),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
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
            decision.source_section == "P-66.6.3/Table 6.4/P-66.6.4"
                && decision.rule_id.contains("complete")
        }));
        // P-14.3.3/P-66.6.3: replacement does not erase the oxide
        // parent's required locant. The old General word retains its graph.
        if name.contains("-1-carboselenaldehyde") {
            let general = name.replace("-1-carboselenaldehyde", "carboselenaldehyde");
            assert!(parse(&general, NameKind::Systematic).graph.is_isomorphic_to(&expected).unwrap());
            assert!(EnglishIupac2013Engine.parse_name(&NameInput {
                name: general, language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            }).is_err());
        }
    }
}

#[test]
fn p6663_homogeneous_polycarbaldehyde_replacement_is_bidirectional() {
    // P-66.6.3 applies the Table 6.4 suffix to every equivalent external
    // aldehyde site represented by one multiplicative carbaldehyde suffix.
    for (name, atomic_number, count) in [
        ("pyridine-2,6-dicarbothialdehyde", 16, 2),
        ("pentane-1,2,5-tricarboselenaldehyde", 34, 3),
        (
            "methane-1,1,1,1-tetracarbotelluraldehyde",
            52,
            4,
        ),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == atomic_number)
                .count(),
            count,
            "{name}"
        );
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 8)
                .count(),
            0,
            "{name}"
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.6.3")
                && decision.rule_id.contains("complete")
        }));
    }
}

#[test]
fn p6663_external_chalcogen_aldehydes_compose_with_senior_ring_acids() {
    // P-66.6.3/Table 6.4: an external H-C(=X)- group becomes a preferred
    // methanechalcogenoyl prefix when the carboxylic acid is senior.  These
    // ring sizes and locants are outside the two printed source examples.
    for (name, smiles) in [
        (
            "2-(methanethioyl)cyclopropane-1-carboxylic acid",
            "O=C(O)C1C(C=S)C1",
        ),
        (
            "3-(methaneselenoyl)cyclopentane-1-carboxylic acid",
            "O=C(O)C1CC(C=[Se])CC1",
        ),
        (
            "4-(methanetelluroyl)cyclohexane-1-carboxylic acid",
            "O=C(O)C1CCC(C=[Te])CC1",
        ),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
            decision.source_section.contains("P-66.6.3")
                && decision
                    .rule_id
                    .contains("subordinate-methanechalcogenoyl")
        }));
    }
}

#[test]
fn p6663_internal_chalcogenylidene_prefixes_compose_with_aldehyde_suffixes() {
    // P-66.6.3/Table 6.4 and P-66.6.4: the aldehyde keeps suffix seniority;
    // a lower-ranked internal C=X group is expressed by the corresponding
    // chalcogenylidene prefix.  Mixed elements ensure the two sites are not
    // conflated by the graph transformation.
    for (name, smiles) in [
        ("3-sulfanylidenepentaneselenal", "CCC(=S)CC=[Se]"),
        ("4-selanylidenepentanetellanal", "CC(=[Se])CCC=[Te]"),
        ("3-tellanylidenepentanethial", "CCC(=[Te])CC=S"),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
            decision.source_section.contains("P-66.6.3")
                && decision.rule_id.contains("subordinate-chalcogenylidene")
        }));
    }
}

#[test]
fn p6664_substituted_benzaldehydes_are_structurally_numbered_and_composed() {
    // P-66.6.4 keeps benzaldehyde as the retained PIN parent.  These cases
    // exercise several lower-ranked prefix classes, repeated prefixes, and
    // the two possible ring directions beyond the one printed example.
    for (name, smiles) in [
        (
            "2-chloro-4-hydroxybenzaldehyde",
            "O=Cc1c(Cl)cc(O)cc1",
        ),
        (
            "4-bromo-3-fluoro-2-methylbenzaldehyde",
            "O=Cc1c(C)c(F)c(Br)cc1",
        ),
        ("2,4-difluorobenzaldehyde", "O=Cc1c(F)cc(F)cc1"),
        ("3-amino-5-nitrobenzaldehyde", "O=Cc1cc(N)cc([N+](=O)[O-])c1"),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
            decision.source_section.contains("P-66.6.4")
                // Mapped ordinary rings use the registered rule identity;
                // the charged nitro case remains a legacy consumer.
                && (decision.rule_id == "en.iupac2013.p-66.6.4"
                    || decision.rule_id.contains("substituted-benzaldehyde"))
        }));
    }
}

#[test]
fn p6664_substituted_furan_carbaldehydes_are_structurally_numbered_and_composed() {
    // P-66.6.4 prints the 5-(hydroxymethyl)furan-2-carbaldehyde priority
    // case.  These independent graphs prove that the implementation numbers
    // the heteroaromatic parent and composes real subordinate fragments.
    for (name, smiles) in [
        (
            "3-bromo-5-(hydroxymethyl)furan-2-carbaldehyde",
            "O=Cc1c(Br)cc(CO)o1",
        ),
        (
            "2-amino-5-methylfuran-3-carbaldehyde",
            "o1c(N)c(C=O)cc(C)1",
        ),
        (
            "3,5-bis(hydroxymethyl)furan-2-carbaldehyde",
            "O=Cc1c(CO)cc(CO)o1",
        ),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
            decision.source_section.contains("P-66.6.4")
                && decision
                    .rule_id
                    .contains("substituted-furan-carbaldehyde")
        }));
    }
}

#[test]
fn p6663_substituted_benzene_chalcogen_aldehydes_drop_retained_aldehyde_stem() {
    // P-66.6.3 forbids retained aldehyde stems for S/Se/Te analogues.  The
    // P-66.6.4 ring prefixes and numbering survive, but `benzaldehyde`
    // changes to the systematic benzenecarbochalcogenaldehyde suffix.
    for (name, smiles) in [
        ("2-fluorobenzenecarbothialdehyde", "S=Cc1c(F)cccc1"),
        (
            "4-bromo-3-methylbenzenecarboselenaldehyde",
            "[Se]=Cc1cc(C)c(Br)cc1",
        ),
        (
            "2,4-dihydroxybenzenecarbotelluraldehyde",
            "[Te]=Cc1c(O)cc(O)cc1",
        ),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
        assert!(!named.name.contains("thiobenzaldehyde"));
    }
}

#[test]
fn p6664_organyloxy_alkanals_delegate_complete_fragments_to_p29() {
    // P-66.6.4/P-29: the printed phenoxyacetaldehyde is one member of the
    // general ether-prefix construction.  Independent structures exercise
    // retained acetaldehyde, a phenyl fragment, a branched alkyl fragment,
    // and a cyclic fragment.
    for (name, smiles) in [
        ("methoxyacetaldehyde", "COCC=O"),
        ("3-phenoxypropanal", "O=CCCOc1ccccc1"),
        // P-63.2.2.2/P-16: (propan-2-yl)oxy retains its own marks;
        // the outer compound prefix advances to square brackets.
        ("2-[(propan-2-yl)oxy]butanal", "CCC(OC(C)C)C=O"),
        ("4-cyclohexyloxyhexanal", "O=CCCC(O C1CCCCC1)CC"),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(&smiles.replace(' ', ""))
            .unwrap();
        assert!(
            parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "{name}: parsed={:?} expected={:?}",
            parsed.graph,
            expected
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.6.4")
                // The mapped composer uses the registered source rule;
                // legacy fragment families retain their own existing identity.
                && (decision.rule_id == "en.iupac2013.p-66.6.4"
                    || decision.rule_id.contains("p29-organyloxy-alkanal"))
        }));
        if name=="2-[(propan-2-yl)oxy]butanal" {
            let supplied=chemsema_nomenclature::analyze_name(&NameInput {
                name:"2-(propan-2-yloxy)butanal".into(),language:NamingLanguage::English,
                kind:Some(NameKind::Preferred),
            },&chemsema_nomenclature::NameAnalysisOptions::default()).unwrap();
            assert!(supplied.parsed.graph.is_isomorphic_to(&expected).unwrap());
            assert!(supplied.input_requirement.is_err());
            assert_eq!(supplied.supplied.designation,None);
        }
    }
}

#[test]
fn p6664_methylidene_alkanals_keep_the_longer_aldehyde_parent_chain() {
    // P-66.6.4/P-44.3: the chain containing CHO stays principal when its
    // continuation beyond the branching center is longer than terminal
    // =CH2.  These are non-source homologues of 2-methylidenehexanal.
    for (name, smiles) in [
        ("3-methylideneheptanal", "CCCCC(=C)CC=O"),
        ("4-methylideneheptanal", "CCCC(=C)CCC=O"),
        ("2-methylidenedecanal", "CCCCCCCCC(=C)C=O"),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
            decision.source_section.contains("P-44.3")
                // P-44.3.2 now runs in the shared candidate program.
                && (decision.rule_id == "en.iupac2013.p44.3.2"
                    || decision.rule_id.contains("longest-chain-methylidene"))
        }));
    }
}

#[test]
fn p666_generated_linear_acyclic_acetals_are_publicly_bidirectional() {
    for name in [
        "1,1-dimethoxyethane",
        "1-ethoxy-1-methoxypropane",
        "1,1-diethoxypropane",
        "1-butoxy-1-propoxyhexane",
        // P-63.2.2.1.1, V3 p. 533: decyl + oxy is a compound prefix.
        "1,1-bis(decyloxy)decane",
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
                .any(|decision| decision.source_section.contains("P-66.6.5.1.1")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p666_generated_linear_chalcogen_acetals_are_publicly_bidirectional() {
    for name in [
        "1,1-bis(methylsulfanyl)pentane",
        "1-(ethylsulfanyl)-1-methoxypropane",
        "1-(ethylselanyl)-1-(methylsulfanyl)hexane",
        "1,1-bis(propyltellanyl)heptane",
        "1-(butylselanyl)-1-(pentyltellanyl)octane",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.5.3")));
    }
}

#[test]
fn p666_generated_linear_internal_ketals_are_publicly_bidirectional() {
    for name in [
        "2,2-dimethoxybutane",
        "3-ethoxy-3-methoxyhexane",
        "4,4-diethoxynonane",
        "2,2-bis(methylsulfanyl)pentane",
        "3-(ethylsulfanyl)-3-methoxyhexane",
        "4-(ethylselanyl)-4-(methylsulfanyl)nonane",
        "5-(butylselanyl)-5-(pentyltellanyl)decane",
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
            decision.source_section.contains("P-66.6.5.1.1")
                || decision.source_section.contains("P-66.6.5.3")
        }));
    }
}

#[test]
fn p666_generated_cycloalkane_ketals_are_publicly_bidirectional() {
    for name in [
        "1,1-dimethoxycyclopropane",
        "1-ethoxy-1-(ethylsulfanyl)cyclopentane",
        "1-(ethylselanyl)-1-(methylsulfanyl)cyclohexane",
        "1,1-bis(propyltellanyl)cyclooctane",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.5")));
        if !matches!(
            name,
            "1-ethoxy-1-(ethylsulfanyl)cyclopentane"
                | "1-(ethylselanyl)-1-(methylsulfanyl)cyclohexane"
        ) {
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.rule_id.contains("cycloalkane")));
        }
    }
}

#[test]
fn p666_generated_cyclohexane_1_4_diketals_are_publicly_bidirectional() {
    for name in [
        "1,1-diethoxy-4,4-dimethoxycyclohexane",
        "1-ethoxy-1,4,4-trimethoxycyclohexane",
        "1,1,4,4-tetramethoxycyclohexane",
        "1,1-dibutoxy-4,4-dipropoxycyclohexane",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.5.1.1")));
        if !matches!(
            name,
            "1,1-diethoxy-4,4-dimethoxycyclohexane" | "1-ethoxy-1,4,4-trimethoxycyclohexane"
        ) {
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.rule_id.contains("1,4-diketal")));
        }
    }
}

#[test]
fn p666_generated_linear_internal_hemiketals_are_publicly_bidirectional() {
    for name in [
        "2-ethoxybutan-2-ol",
        "3-methoxyhexan-3-ol",
        "4-(ethylsulfanyl)nonan-4-ol",
        "2-ethoxybutane-2-thiol",
        "3-(ethylsulfanyl)hexane-3-selenol",
        "4-(methylselanyl)nonane-4-tellurol",
        "3-(propyltellanyl)heptane-3-thiol",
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
            decision.source_section.contains("P-66.6.5.2")
                || decision.source_section.contains("P-66.6.5.4")
        }));
    }
}

#[test]
fn p666_generated_cycloalkane_hemiketals_are_publicly_bidirectional() {
    for name in [
        "1-propoxycyclopropan-1-ol",
        "1-methoxycyclohexan-1-ol",
        "1-(ethylsulfanyl)cyclopentane-1-selenol",
        "1-(methyltellanyl)cyclooctane-1-thiol",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.5")));
        if !matches!(
            name,
            "1-methoxycyclohexan-1-ol" | "1-(ethylsulfanyl)cyclopentane-1-selenol"
        ) {
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.rule_id.contains("cycloalkane")));
        }
    }
}

#[test]
fn p666_generated_linear_chalcogen_hemiacetals_are_publicly_bidirectional() {
    for name in [
        "1-(ethylsulfanyl)propane-1-thiol",
        "1-ethoxypropane-1-thiol",
        "1-(ethylsulfanyl)hexane-1-selenol",
        "1-(methylselanyl)pentan-1-ol",
        "1-(propyltellanyl)heptane-1-selenol",
        "1-(butylselanyl)octane-1-tellurol",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-66.6.5.4")));
    }
}

#[test]
fn p666_generated_linear_acyclic_hemiacetals_are_publicly_bidirectional() {
    for name in [
        "1-methoxyethan-1-ol",
        "1-ethoxybutan-1-ol",
        "1-(pentyloxy)hexan-1-ol",
        "1-(decyloxy)decan-1-ol",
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
                .any(|decision| decision.source_section.contains("P-66.6.5.2")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p6662_polycarbonic_aldehyde_products_select_the_higher_anhydride_class() {
    // P-66.6.2 delegates the central chain to P-65.2.3 and selects the
    // anhydride class under P-41. P-15.3.2.1 permits the corresponding
    // multiplicative formaldehyde name for the identical graph.
    for (preferred, general, smiles) in [
        (
            "carbonic diformic dianhydride",
            "bis(oxomethyl) carbonate",
            "O=COC(=O)OC=O",
        ),
        (
            "dicarbonic diformic dianhydride",
            "bis(oxomethyl) dicarbonate",
            "O=COC(=O)OC(=O)OC=O",
        ),
        (
            "tricarbonic diformic dianhydride",
            "bis(oxomethyl) tricarbonate",
            "O=COC(=O)OC(=O)OC(=O)OC=O",
        ),
        (
            "tetracarbonic diformic dianhydride",
            "bis(oxomethyl) tetracarbonate",
            "O=COC(=O)OC(=O)OC(=O)OC(=O)OC=O",
        ),
    ] {
        let preferred_parsed = parse(preferred, NameKind::Preferred);
        let general_parsed = parse(general, NameKind::Systematic);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(preferred_parsed.graph.is_isomorphic_to(&expected).unwrap());
        assert!(general_parsed
            .graph
            .is_isomorphic_to(&preferred_parsed.graph)
            .unwrap());
        for (graph, kind, expected_name) in [
            (&preferred_parsed.graph, NameKind::Preferred, preferred),
            (&general_parsed.graph, NameKind::Systematic, general),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{expected_name}: {error:?}"));
            assert_eq!(named.name, expected_name);
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.source_section.contains("P-66.6.2")));
        }
    }
}

#[test]
fn p666_general_names_reconstruct_the_source_pin_graph() {
    for (general, preferred) in [
        ("methanal", "formaldehyde"),
        ("phthalaldehyde", "benzene-1,2-dicarbaldehyde"),
        ("3-formylpropanoic acid", "4-oxobutanoic acid"),
        ("bis(oxomethyl) carbonate", "carbonic diformic dianhydride"),
        ("thioacetaldehyde", "ethanethial"),
        (
            "5-(hydroxymethyl)-2-furaldehyde",
            "5-(hydroxymethyl)furan-2-carbaldehyde",
        ),
        ("propanal diethyl acetal", "1,1-diethoxypropane"),
        (
            "cyclohexane-1,4-dione 1,1-diethyl 4,4-dimethyl diketal",
            "1,1-diethoxy-4,4-dimethoxycyclohexane",
        ),
        (
            "cyclohexane-1,4-dione 1-ethyl 1,4,4-trimethyl diketal",
            "1-ethoxy-1,4,4-trimethoxycyclohexane",
        ),
        (
            "3-(trimethylsilyl)propanal ethylene ketal",
            "[2-(1,3-dioxolan-2-yl)ethyl]tri(methyl)silane",
        ),
        ("butanal ethyl hemiacetal", "1-ethoxybutan-1-ol"),
        (
            "pentanal dimethyl dithioacetal",
            "1,1-bis(methylsulfanyl)pentane",
        ),
        (
            "propanal S-ethyl O-methyl monothioacetal",
            "1-(ethylsulfanyl)-1-methoxypropane",
        ),
        (
            "cyclopentanone diethyl monothioketal",
            "1-ethoxy-1-(ethylsulfanyl)cyclopentane",
        ),
        (
            "acetaldehyde ethylene monothioacetal",
            "2-methyl-1,3-oxathiolane",
        ),
        (
            "cyclohexanone Se-ethyl S-methyl selenothioketal",
            "1-(ethylselanyl)-1-(methylsulfanyl)cyclohexane",
        ),
        (
            "cyclopentanone ethylene monoselenoketal",
            "1-oxa-4-selenaspiro[4.4]nonane",
        ),
        (
            "propanal ethyl dithiohemiacetal",
            "1-(ethylsulfanyl)propane-1-thiol",
        ),
        (
            "propanal O-ethyl monothiohemiacetal",
            "1-ethoxypropane-1-thiol",
        ),
        (
            "cyclopentanone S-ethyl selenothiohemiketal",
            "1-(ethylsulfanyl)cyclopentane-1-selenol",
        ),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(general_graph.is_isomorphic_to(&preferred_graph).unwrap());
    }
}

#[test]
fn p666_source_displaced_names_are_hard_rejected() {
    for name in [
        "3-oxobutyraldehyde",
        "2-butylprop-2-enal",
        "salicylaldehyde",
        "5-(hydroxymethyl)furfural",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_err();
        assert!(format!("{error:?}").contains("P-66.6"));
    }
}
