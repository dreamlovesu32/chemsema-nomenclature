use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6812_applies_all_four_prefix_topologies_to_every_group13_element() {
    // P-68.1.2, PDF pp. 728-729 applies P-29.2 method (2) to the class;
    // these unprinted members prevent the Al/Ga/In/Tl branches from being
    // reduced to the four displayed `-anyl` examples.
    for name in [
        "alumanylidene",
        "alumanediyl",
        "alumanetriyl",
        "gallanylidene",
        "gallanediyl",
        "gallanetriyl",
        "indiganylidene",
        "indiganediyl",
        "indiganetriyl",
        "thallanylidene",
        "thallanediyl",
        "thallanetriyl",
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
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-68.1.2"));
    }
}

const NAMES: &[&str] = &[
    "diborane(4)",
    "triborane(5)",
    "diborane(6)",
    "digallane(6)",
    "1-methyldiborane(6)",
    "1-carba-nido-pentaborane(5)",
    "tetramethyldiboroxane",
    "trialuminoxane",
    "1-methyl-N-(methylboranyl)boranamine",
    "2,9-dimethyl-4,7-dioxa-2,9-diboradecane",
    "3,5,7-trisila-1,9-diboranonane",
    "arachno-tetraborane(10)",
    "nido-pentaborane(9)",
    "1,2-dicarba-closo-decaborane(10)",
    "1,3,6,2-trioxaluminocane",
    "1H-gallole",
    "1,3,2-dioxaboretane",
    "1H-borepine",
    "tetraboretane",
    "1,3,2,4-dithiadiboretane",
    "1,3,5,2,4,6-triazatriborinane",
    "1,3,5,2,4,6-trioxatriborinane",
    "1,3,5,2,4,6-trithiatriborinane",
    "2,5,7,10,11,14-hexaoxa-1,6-diborabicyclo[4.4.4]tetradecane",
    "2,4,8,10-tetraoxa-3,9-diboraspiro[5.5]undecane",
    "boranthrene",
    "2-phenyl-2H,4H-[1,3,2]dioxaborolo[4,5-d]imidazole",
    "5H-dibenzo[b,d]borole",
    "boranyl",
    "boranylidene",
    "boranediyl",
    "boranetriyl",
    "2-boranyltriborane(5)",
    "triboran(5)-1-yl",
    "diboroxanyl",
    "(boranylamino)boranyl",
    "alumanyl",
    "gallanyl",
    "indiganyl",
    "thallanyl",
    "2,4,6-trisila-8-boranonan-9-yl",
    "1,3,2-dioxaboretan-2-yl",
    "[1,3,2]diazaborinino[1,2-a][1,3,2]diazaborinin-2-yl",
    "triborene(5)",
    "1-methyldecahydro-1-benzaluminine",
];

#[test]
fn mononuclear_group13_parents_remain_preselected_through_the_p21_route() {
    for name in [
        "borane",
        "λ1-borane",
        "alumane",
        "gallane",
        "indigane",
        "thallane",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert_eq!(named.kind, NameKind::Systematic);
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

#[test]
fn every_graph_backed_p681_name_round_trips_through_the_public_engine() {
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
        assert!(
            named.decisions[0].source_section.starts_with("P-68.1"),
            "{name}"
        );
    }
}

#[test]
fn p681_rejects_the_printed_deprecated_forms() {
    for name in [
        "boryl",
        "borylidene",
        "borylene",
        "borylidyne",
        "diborazan-1-yl",
        "1,3-dioxa-2-boracyclobutane",
        "1H-1-boracyclohepta-2,4,6-triene",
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
fn p681_keeps_distinct_free_valence_multiplicities_distinct() {
    let boranyl = parse("boranyl").graph;
    let boranylidene = parse("boranylidene").graph;
    let boranetriyl = parse("boranetriyl").graph;
    assert_ne!(boranyl, boranylidene);
    assert_ne!(boranylidene, boranetriyl);
}
