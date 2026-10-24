use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

const NAMES: &[&str] = &[
    "tridecastannane",
    "trigermaselenane",
    "docosasiloxane",
    "diplumbatellurane",
    "2,5,8,11-tetrasiladodecane",
    "tetrastannetane",
    "1,3,2-dithiagermolane",
    "1,3,5,7,2,4,6,8-tetroxatetragermocane",
    "2,4,6,8,9,10-hexathia-1,3,5,7-tetrasilaadamantane",
    "5-silaspiro[4.5]decane",
    "silyl",
    "germyl",
    "stannyl",
    "plumbyl",
    "silanediyl",
    "germanediyl",
    "stannanediyl",
    "plumbanediyl",
    "silanylylidene",
    "germanylylidene",
    "stannanylylidene",
    "plumbanylylidene",
    "silanetriyl",
    "germanetriyl",
    "stannanetriyl",
    "plumbanetriyl",
    "silanediylidene",
    "germanediylidene",
    "stannanediylidene",
    "plumbanediylidene",
    "silanetetrayl",
    "germanetetrayl",
    "stannanetetrayl",
    "plumbanetetrayl",
    "silylidene",
    "germylidene",
    "stannylidene",
    "plumbylidene",
    "germylidyne",
    "stannylidyne",
    "silylidyne",
    "plumbylidyne",
    "disilanyl",
    "trigerman-1-ylidene",
    "disilane-1,2-diyl",
    "disilane-1,1-diyl",
    "hexasilinanyl",
    "2-benzosilin-2-yl",
    "digermene",
    "1,2,3,4-tetrahydrogermine",
    "trihydroxysilyl",
    "dihydroxy(sulfanyl)silyl",
    "silanetetramine",
    "1,1′,1′′,1′′′-silanetetrayltetrahydrazine",
    "methylsilanetriamine",
    "1-methyl-N,N′-disilylsilanediamine",
    "dimethylsilanediol",
    "(methylamino)silanetriol",
    "trimethylsilanecarboxylic acid",
    "methylgermanethiol",
    "4-(disilylmethyl)hexan-2-one",
    "1-germacyclotetradecane-3-carbonitrile",
    "4-(disilylamino)cyclohexane-1-carbonitrile",
    "dimethyl dibutylstannanediyl dibutanedioate",
    "bis[bis(trimethylsilyl)methyl]stannanol",
    "di(dodecyl)silane",
    "1,1-dibutyl-1H-germole",
    "1,1-dimethyl-3,4-di(prop-1-en-2-yl)germolane",
    "bis(4,5-dihydrothiophen-2-yl)di(methyl)germane",
    "methyl 3-(triethoxygermyl)propanoate",
    "[plumbanediylbis(methylene)]bis(plumbane)",
    "methoxydi(methyl)[2-(trimethylgermyl)phenyl]silane",
    "(1,4-phenylene)bis(dimethylsilane)",
    "(thiophene-2,5-diyl)bis(trimethylstannane)",
    "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-diphenylhexasilinane",
    "5,5′-(1,1,2,2-tetramethyldigermane-1,2-diyl)di(pentanal)",
    "1,1,3,3-tetramethyldistannoxane-1,3-diyl dipropanoate",
];

const SYSTEMATIC: &[&str] = &[
    "ethylenebis[2-(methylsilyl)ethylsilane]",
    "cyclotetrastannane",
    "cyclotetragermoxane",
    "methyl(sulfanyl)germane",
    "4-[bis(silanyl)methyl]hexan-2-one",
    "3-cyano-1-germacyclotetradecane",
    "4-[bis(silanyl)amino]cyclohexane-1-carbonitrile",
    "dibutylbis[(4-methoxy-4-oxobutanoyl)oxy]stannane",
    "[(hydroxystannanediyl)dimethanetriyl]tetrakis(trimethylsilane)",
    "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-diphenylcyclohexasilane",
    "3,4-diisopropenyl-1,1-dimethylgermolane",
    "bis(plumbylmethyl)plumbane",
];

#[test]
fn every_graph_backed_p6821_to_p6823_name_round_trips() {
    for name in NAMES {
        let parsed = parse(name);
        assert_eq!(parsed.canonical_name, *name, "{name}");
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, *name, "{name}");
    }
}

#[test]
fn p6822_keeps_method_one_and_method_two_topologies_distinct() {
    assert_ne!(parse("silylidene").graph, parse("silanediyl").graph);
    assert_ne!(
        parse("disilane-1,2-diyl").graph,
        parse("disilane-1,1-diyl").graph
    );
}

#[test]
fn p68211_generates_homonuclear_acyclic_parent_hydrides() {
    // P-68.2.1.1, PDF p. 739 refers acyclic parent-hydride formation to
    // P-21 and makes the resulting names preselected. These unprinted cases
    // ensure all four Group 14 homonuclear stems use the same graph rule.
    for name in [
        "pentasilane",
        "hexagermane",
        "decastannane",
        "heptaplumbane",
    ] {
        let parsed = parse(name);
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
            decision.source_section == "P-68.2.1.1" && decision.rule_id == "en.iupac2013.p-68.2.1.1"
        }));
    }
}

#[test]
fn p68212_delegates_group14_heteromonocycles_to_hantzsch_widman() {
    // P-68.2.1.2, PDF pp. 739-740: cyclic Group 14 parents use P-22-P-28;
    // these unprinted 3-10 membered monocycles exercise the P-22 graph route.
    for name in [
        "pentagermolane",
        "hexasilinane",
        "1,3,2-dithiasilolane",
    ] {
        let parsed = parse(name);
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
            decision.source_section == "P-68.2.1.2"
        }));
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section == "P-22.2.2"
        }));
    }
}

#[test]
fn p68211_uses_the_p21_algorithm_for_every_acyclic_family() {
    // P-68.2.1.1, PDF p. 739 does not define a second chain grammar. The
    // printed homogeneous, alternating, and carbon-containing examples must
    // retain both the P-68 scope decision and the governing P-21 decision.
    for (name, p21_section) in [
        ("tridecastannane", "P-21.2.2"),
        ("trigermaselenane", "P-21.2.3"),
        ("2,5,8,11-tetrasiladodecane", "P-21.2.3"),
    ] {
        let parsed = parse(name);
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-68.2.1.1"),
            "{name} lacks the P-68.2.1.1 scope decision"
        );
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == p21_section),
            "{name} lacks its {p21_section} construction decision"
        );
    }
}

#[test]
fn p6825_generates_group14_hydroxy_suffix_families() {
    // P-68.2.5, PDF pp. 742-743: an available suffix is preferred for all
    // four Group 14 parent hydrides, not only the printed dimethylsilanediol.
    for name in [
        "trimethylsilanol",
        "diethylgermanediol",
        "propylstannanetriol",
        "dibutylplumbanediol",
    ] {
        let parsed = parse(name);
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
                .any(|decision| { decision.rule_id == "en.iupac2013.p-68.2.5.suffix-over-prefix" })
        );
    }
}

#[test]
fn p6825_generates_group14_amino_and_thiol_suffix_families() {
    // P-68.2.5, PDF p. 742: suffix mode is preferred for the represented
    // amino and sulfanyl characteristic groups across Group 14 parents.
    for name in [
        "triethylsilanamine",
        "dipropylgermanediamine",
        "butylstannanetriamine",
        "trimethylsilanethiol",
        "diethylgermanethiol",
        "butylplumbanethiol",
    ] {
        let parsed = parse(name);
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
                .any(|decision| { decision.rule_id == "en.iupac2013.p-68.2.5.suffix-over-prefix" })
        );
    }
}

#[test]
fn p6825_suffix_families_use_normal_alkyl_groups_through_c20() {
    for name in [
        "diicosylstannanediol",
        "icosylplumbanetriamine",
        "icosylgermanethiol",
    ] {
        let parsed = parse(name);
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
            decision.rule_id == "en.iupac2013.p-68.2.5.suffix-over-prefix"
        }));
    }
}

#[test]
fn p6822_method_one_covers_every_group14_element_and_attachment_order() {
    // P-68.2.2, PDF pp. 740-741 states a finite 4 x 3 rule, rather than a
    // closed list of printed examples.  These three names are the combinations
    // not printed on those pages and prevent example-only implementations.
    for name in ["germylidene", "stannylidene", "plumbylidyne"] {
        let parsed = parse(name);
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
            decision.source_section == "P-68.2.2" && decision.rule_id == "en.iupac2013.p-68.2.2"
        }));
    }
}

#[test]
fn p6822_method_two_covers_every_group14_free_valence_partition() {
    // P-68.2.2, PDF pp. 740-741 sends every other substituent group to
    // P-29.2 method (2).  Each of these is an unprinted element/topology
    // combination from the complete 4 x 5 standard-valence matrix.
    for name in [
        "germanylylidene",
        "plumbanylylidene",
        "silanetriyl",
        "germanetriyl",
        "silanediylidene",
        "stannanediylidene",
        "germanetetrayl",
        "stannanetetrayl",
    ] {
        let parsed = parse(name);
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
                .any(|decision| decision.source_section == "P-68.2.2")
        );
    }
}

#[test]
fn printed_general_alternatives_round_trip_as_systematic_names() {
    for name in SYSTEMATIC {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: (*name).into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(parsed.canonical_name, *name);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, *name);
    }
}

#[test]
fn printed_shortened_or_ambiguous_prefixes_are_rejected() {
    for name in [
        "silylene",
        "germylene",
        "stannylene",
        "plumbylene",
        "disilyl",
        "cyclohexasilanyl",
        "silicic tetraamide",
        "silicic tetrahydrazide",
        "3-methyltrisilazane",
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

fn parse(name: &str) -> chemsema_nomenclature::NameParseResult {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"))
}
