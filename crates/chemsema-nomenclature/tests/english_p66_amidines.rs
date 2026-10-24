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
fn p6641_each_implemented_rule_family_is_publicly_bidirectional() {
    for name in [
        "hexanimidamide",
        "methanesulfonodiimidamide",
        "pentanediimidamide",
        "benzenecarboximidamide",
        "guanidine",
        "imidodicarbonimidic diamide",
        "4-carbamimidoylbenzoic acid",
        "methyl 4-(dimethylamino)-4-(ethylimino)butanoate",
        "N′-methyl-N,N-diphenylbenzenecarboximidamide",
        "N′′′¹-ethyl-N¹,N′¹-dimethylcyclohexane-1,1-dicarboximidamide",
        "N-ethylcarbamimidic N-methylcarbamimidic dithioperoxyanhydride",
        "N-ethanimidoylethanimidamide",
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
            .any(|decision| decision.source_section.starts_with("P-66.4.1")));
    }
}

#[test]
fn p66415_dithioperoxyanhydrides_compose_unequal_p29_n_substituents() {
    // P-66.4.1.5/P-41/P-29, PDF p. 672: derivatives retain the senior
    // dithioperoxyanhydride class; each terminal amino-N substituent is an
    // independently named carbamimidic-acid component.
    for name in [
        "N-ethylcarbamimidic N-(propan-2-yl)carbamimidic dithioperoxyanhydride",
        "N-cyclohexylcarbamimidic N-phenylcarbamimidic dithioperoxyanhydride",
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
            decision.source_section == "P-66.4.1.5/P-41/P-29"
                && decision
                    .rule_id
                    .contains("generated-n-organyl-dithioperoxyanhydride")
        }));
    }
}

#[test]
fn p6641_general_source_names_reconstruct_the_preferred_graph() {
    for (general, preferred) in [
        ("acetimidamide", "ethanimidamide"),
        ("phthalimidamide", "benzene-1,2-dicarboximidamide"),
        ("carbonimidic diamide", "guanidine"),
        (
            "N,N,N′-trimethylcarbonimidic diamide",
            "N,N,N′-trimethylguanidine",
        ),
        (
            "4-[amino(imino)methyl]benzoic acid",
            "4-carbamimidoylbenzoic acid",
        ),
        (
            "4-(acetimidoylamino)benzoic acid",
            "4-ethanimidamidobenzoic acid",
        ),
        ("N-acetimidoylacetimidamide", "N-ethanimidoylethanimidamide"),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(general_graph.is_isomorphic_to(&preferred_graph).unwrap());
    }
}

#[test]
fn p6641_source_displaced_names_are_hard_rejected() {
    for name in [
        "hexanamidine",
        "formamidine",
        "N,N′′-dimethylguanidine",
        "biguanide",
        "amidinobenzoic acid",
        "benzamidine",
        "N-formylguanidine",
        "N¹-ethyl-N²-methyldisulfanedicarboximidamide",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_err();
        assert!(format!("{error:?}").contains("P-66.4"));
    }
    let benzamidine_graph = chemsema_nomenclature::smiles::parse_smiles("c1ccccc1C(=N)N").unwrap();
    let replacement = EnglishIupac2013Engine
        .name_graph(
            &benzamidine_graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
    assert_eq!(replacement.name, "benzenecarboximidamide");
}

#[test]
fn p6642_each_amidrazone_rule_family_is_publicly_bidirectional() {
    for name in [
        "ethanehydrazonamide",
        "methanimidohydrazide",
        "ethanediimidohydrazide",
        "N³,N³-diethyl-N¹,N¹-dimethylnaphthalene-1,3-dicarbohydrazonamide",
        "N′¹,N′¹-diethyl-N′′′¹,N′′′¹-dimethylcyclohexane-1,1-dicarboximidohydrazide",
        "benzenesulfinohydrazonamide",
        "hydrazinecarboximidohydrazide",
        "dicarbonohydrazonic diamide",
        "3-hydrazinyl-3-iminopropanoic acid",
        "3-carbamohydrazonoylbenzoic acid",
        "4-[(hydrazinylmethylidene)amino]benzoic acid",
        "3-(ethanehydrazonamido)propanoic acid",
        "3-(methanimidohydrazido)propanoic acid",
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
            .any(|decision| decision.source_section.starts_with("P-66.4.2")));
    }
}

#[test]
fn p6642_general_amidrazone_names_reconstruct_the_pin_graph() {
    for (general, preferred) in [
        (
            "N,N-dimethyl-N′-isopropylideneformohydrazonamide",
            "N,N-dimethyl-N′-(propan-2-ylidene)methanehydrazonamide",
        ),
        ("carbonimidic dihydrazide", "hydrazinecarboximidohydrazide"),
        (
            "(hydrazinecarboximidoyl)acetic acid",
            "3-hydrazinyl-3-iminopropanoic acid",
        ),
        (
            "3-[amino(hydrazinylidene)methyl]benzoic acid",
            "3-carbamohydrazonoylbenzoic acid",
        ),
        (
            "3-[(ethanehydrazonoyl)amino]propanoic acid",
            "3-(ethanehydrazonamido)propanoic acid",
        ),
        (
            "methyl [2-(ethanimidoyl)hydrazin-1-yl]acetate",
            "methyl (ethanimidohydrazido)acetate",
        ),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(general_graph.is_isomorphic_to(&preferred_graph).unwrap());
    }
}

#[test]
fn p66421_chalcogen_amidrazones_are_generated_for_both_oxoacid_states() {
    for name in [
        "methanesulfinohydrazonamide",
        "ethanesulfonohydrazonamide",
        "propaneseleninohydrazonamide",
        "butaneselenonohydrazonamide",
        "pentanetellurinohydrazonamide",
        "hexanetelluronohydrazonamide",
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
            decision.source_section == "P-66.4.2.1"
                && decision.rule_id.contains("generated-chalcogen-amidrazone")
        }));
    }
}

#[test]
fn p6643_hydrazidine_suffix_carbonic_and_prefix_routes_are_bidirectional() {
    for name in [
        "methanehydrazonohydrazide",
        "N′,N′′-dimethylthiophene-2-carbohydrazonohydrazide",
        "N′²,N′²,N⁶,1-tetramethylnaphthalene-2,6-dicarbohydrazonohydrazide",
        "N′¹,N′¹-diethyl-N′′′¹,N′′′¹-dimethylcyclohexane-1,1-dicarbohydrazonohydrazide",
        "N′¹,N′¹-diethyl-N′′′¹,N′′′¹,N³-trimethylcyclohexane-1,1,3-tricarbohydrazonohydrazide",
        "benzenesulfinohydrazonohydrazide",
        "hydrazinecarbohydrazonohydrazide",
        "dicarbonohydrazonic dihydrazide",
        "3-hydrazinyl-3-hydrazinylidenepropanoic acid",
        "3-(hydrazinecarbohydrazonoyl)benzoic acid",
        "[(hydrazinylmethylidene)hydrazinyl]acetic acid",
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
            .any(|decision| decision.source_section.starts_with("P-66.4.3")));
    }
}

#[test]
fn p6643_general_hydrazidine_names_reconstruct_the_pin_graph() {
    for (general, preferred) in [
        (
            "carbonohydrazonic dihydrazide",
            "hydrazinecarbohydrazonohydrazide",
        ),
        (
            "(hydrazinecarbohydrazonoyl)acetic acid",
            "3-hydrazinyl-3-hydrazinylidenepropanoic acid",
        ),
        (
            "3-[hydrazinyl(hydrazinylidene)methyl]benzoic acid",
            "3-(hydrazinecarbohydrazonoyl)benzoic acid",
        ),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(general_graph.is_isomorphic_to(&preferred_graph).unwrap());
    }
}

#[test]
fn p66432_chalcogen_hydrazidines_are_generated_for_both_oxoacid_states() {
    for name in [
        "methanesulfinohydrazonohydrazide",
        "ethanesulfonohydrazonohydrazide",
        "propaneseleninohydrazonohydrazide",
        "butaneselenonohydrazonohydrazide",
        "pentanetellurinohydrazonohydrazide",
        "hexanetelluronohydrazonohydrazide",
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
            decision.source_section == "P-66.4.3.2"
                && decision.rule_id.contains("generated-chalcogen-hydrazidine")
        }));
    }
}

#[test]
fn p6644_amidoximes_are_n_prime_hydroxy_or_alkoxy_amidines() {
    for name in [
        "N′-hydroxy-N-methylethanimidamide",
        "N′-ethoxy-1H-imidazole-2-carboximidamide",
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
            .any(|decision| decision.source_section == "P-66.4.4"));
    }
    let general = parse("N′-hydroxy-N-methylacetimidamide", NameKind::Systematic);
    let preferred = parse("N′-hydroxy-N-methylethanimidamide", NameKind::Preferred);
    assert!(general.graph.is_isomorphic_to(&preferred.graph).unwrap());
    for rejected in [
        "N-methylacetamide oxime",
        "imidazole-2-carboxamide O-ethyloxime",
    ] {
        assert!(EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: rejected.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err());
    }
}

#[test]
fn p6644_branched_alkoxy_amidoximes_are_structurally_composed() {
    // P-66.4.4, PDF p. 678: N′-(alkyloxy) is a substituent construction,
    // not a straight-chain lookup table. The alkyl fragment is parsed and
    // attached through oxygen in GraphV1.
    for name in [
        "N′-(propan-2-yloxy)pentanimidamide",
        "N′-(2-methylpropoxy)hexanimidamide",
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
            decision.source_section == "P-66.4.4/P-29"
                && decision.rule_id.contains("generated-amidoxime")
        }));
    }
}

#[test]
fn p6644_amidoxime_substituents_compose_with_complete_imidamide_names() {
    // P-66.4.4 says to prefix N′-hydroxy or N′-(alkyloxy) to the
    // carboximidamide name.  These cases force the implementation to retain
    // a cyclic parent and an independently generated N substituent instead
    // of falling back to the former linear-parent table.
    for (name, smiles) in [
        ("N′-hydroxycyclohexanecarboximidamide", "C1CCCCC1C(=NO)N"),
        ("N′-hydroxy-N-methylpentanimidamide", "CCCCC(=NO)NC"),
        ("N′-ethoxycyclopropanecarboximidamide", "C1CC1C(=NOCC)N"),
        (
            "N′-(propan-2-yloxy)-N-methylpentanimidamide",
            "CCCCC(=NOC(C)C)NC",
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
            decision.source_section == "P-66.4.4/P-29"
                && decision.rule_id.contains("generated-amidoxime")
        }));
    }
}

#[test]
fn p664_generated_core_families_round_trip_through_public_apis() {
    for name in [
        "heptanimidamide",
        "octanediimidamide",
        "cyclopropanecarboximidamide",
        "ethanesulfonimidamide",
        "propanesulfonodiimidamide",
        "butanesulfinimidamide",
        "pentaneselenonimidamide",
        "hexaneselenonodiimidamide",
        "heptaneseleninimidamide",
        "octanetelluronimidamide",
        "nonanetelluronodiimidamide",
        "decanetellurinimidamide",
        "pentanehydrazonamide",
        "hexanimidohydrazide",
        "heptanehydrazonohydrazide",
        "N′-hydroxypentanimidamide",
        "N′-ethoxyhexanimidamide",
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
            .any(|decision| decision.source_section.starts_with("P-66.4")));
    }
}

#[test]
fn p66414_generated_linear_imidamides_use_n_and_n_prime_locants() {
    for name in [
        "N-methylpentanimidamide",
        "N,N-diethylhexanimidamide",
        "N′-propylheptanimidamide",
        "N,N′-dibutyloctanimidamide",
        "N,N,N′-tripropylnonanimidamide",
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
            decision.source_section.contains("P-66.4.1.4.1")
                && decision.rule_id.contains("generated-n-organyl-imidamide")
        }));
    }
}

#[test]
fn p66414_mixed_p29_n_substituents_round_trip_and_group_equal_prefixes() {
    // P-66.4.1.4.1, PDF pp. 671-672: the printed examples mix methyl,
    // ethyl, and phenyl groups. These additional structures prove that the
    // same N/N′ rule composes actual P-29 fragments in both directions.
    for name in [
        "N′-ethyl-N-methylpentanimidamide",
        "N′-methyl-N,N-diphenylhexanimidamide",
        "N-cyclohexyl-N′-phenylheptanimidamide",
        "N′-phenyl-N-(propan-2-yl)octanimidamide",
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
            decision.source_section == "P-66.4.1.4.1/P-29/P-16.9"
                && decision.rule_id.contains("generated-n-organyl-imidamide")
        }));
    }
}

#[test]
fn p66422_and_p66433_polycarbonic_families_are_generated_beyond_examples() {
    for name in [
        "tricarbonimidic dihydrazide",
        "pentacarbonohydrazonic diamide",
        "tetracarbonohydrazonic dihydrazide",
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
            decision.source_section.contains("P-66.4.2.2")
                || decision.source_section.contains("P-66.4.3.3")
        }));
    }
}

#[test]
fn p66413_and_p66423_open_valence_prefixes_are_bidirectional() {
    for name in [
        "pentanimidamido",
        "S-aminosulfonimidoyl",
        "S-aminosulfonodiimidoyl",
        "S-aminosulfinimidoyl",
        "Se-aminoselenonimidoyl",
        "Se-aminoselenonodiimidoyl",
        "Se-aminoseleninimidoyl",
        "Te-aminotelluronimidoyl",
        "Te-aminotelluronodiimidoyl",
        "Te-aminotellurinimidoyl",
        "hexanehydrazonamido",
        "heptanimidohydrazido",
    ] {
        let parsed = parse(name, NameKind::Preferred);
        assert!(parsed.graph.free_valence_topology().is_ok());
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
            decision.source_section.contains("P-66.4.1.3")
                || decision.source_section.contains("P-66.4.2.3")
        }));
    }
}

#[test]
fn p66416_linear_diamidides_use_the_senior_imidamide_parent() {
    for name in [
        "N-methanimidoylmethanimidamide",
        "N-methanimidoylethanimidamide",
        "N-propanimidoylheptanimidamide",
        "N-pentanimidoylpentanimidamide",
        "N-decanimidoyldecanimidamide",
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
            decision.source_section == "P-66.4.1.6"
                && decision.rule_id.contains("generated-n-imidoylimidamide")
        }));
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section.contains("P-44")));
    }
}

#[test]
fn p664_condensed_guanidines_switch_to_skeletal_replacement_at_five_units() {
    for name in [
        "triimidotetracarbonimidic diamide",
        "3,5,7,9-tetraimino-2,4,6,8,10-pentaazaundecane-1,11-diimidamide",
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
            .any(|decision| decision.source_section.contains("P-66.4.1.2.2")));
    }
}
