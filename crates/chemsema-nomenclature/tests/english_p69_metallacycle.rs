use chemsema_nomenclature::english::{
    name_p69_4_graph_v2, p69_4_source_names, parse_p69_4_name_v2,
};
use chemsema_nomenclature::{
    EnglishIupac2013GraphV2Engine, NameInput, NameKind, NamingLanguage, NamingOptions,
    NomenclatureEngineV2,
};

// Red Book 2005 Table X `a` terms for the P-69.4 Groups 2-12 domain.
// Element 112 is excluded because the cited table predates its permanent name
// and therefore provides no reviewed term for it.
const METAL_PREFIXES: &[(&str, &str)] = &[
    ("beryll", "berylla"),
    ("magnes", "magnesa"),
    ("calc", "calca"),
    ("stront", "stronta"),
    ("bar", "bara"),
    ("rad", "rada"),
    ("scand", "scanda"),
    ("yttr", "yttra"),
    ("lanthan", "lanthana"),
    ("lute", "lutea"),
    ("actin", "actina"),
    ("lawrenc", "lawrenca"),
    ("titan", "titana"),
    ("zircon", "zircona"),
    ("hafn", "hafna"),
    ("rutherford", "rutherforda"),
    ("vanad", "vanada"),
    ("niob", "nioba"),
    ("tantal", "tantala"),
    ("dubn", "dubna"),
    ("chrom", "chroma"),
    ("molybd", "molybda"),
    ("tungst", "tungsta"),
    ("seaborg", "seaborga"),
    ("mangan", "mangana"),
    ("technet", "techneta"),
    ("rhen", "rhena"),
    ("bohr", "bohra"),
    ("ferr", "ferra"),
    ("ruthen", "ruthena"),
    ("osm", "osma"),
    ("hass", "hassa"),
    ("cobalt", "cobalta"),
    ("rhod", "rhoda"),
    ("irid", "irida"),
    ("meitner", "meitnera"),
    ("nickel", "nickela"),
    ("pallad", "pallada"),
    ("platin", "platina"),
    ("darmstadt", "darmstadta"),
    ("cupr", "cupra"),
    ("argent", "argenta"),
    ("aur", "aura"),
    ("roentgen", "roentgena"),
    ("zinc", "zinca"),
    ("cadm", "cadma"),
    ("mercur", "mercura"),
];

#[test]
fn p69_4_every_printed_name_has_a_valid_metallacycle_inverse() {
    for name in p69_4_source_names() {
        let parsed = parse_p69_4_name_v2(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        parsed
            .graph
            .validate()
            .unwrap_or_else(|error| panic!("invalid graph for {name}: {error}"));
        name_p69_4_graph_v2(&parsed.graph)
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
    }
}

#[test]
fn p69_4_records_both_parent_construction_methods() {
    let hw = parse_p69_4_name_v2("1,1-dichloro-2,3,4,5-tetramethylplatinole").unwrap();
    let replacement =
        parse_p69_4_name_v2("1,1-dichloro-2,3,4,5-tetramethyl-1-platinacyclopenta-2,4-diene")
            .unwrap();
    assert!(hw.decisions[0].rule_id.ends_with("hantzsch-widman"));
    assert!(
        replacement.decisions[0]
            .rule_id
            .ends_with("skeletal-replacement")
    );
    assert!(hw.graph.is_isomorphic_to(&replacement.graph).unwrap());
}

#[test]
fn p69_4_generates_saturated_table_2_5_and_skeletal_replacement_pairs() {
    let rings = [
        ("irane", "cyclopropane"),
        ("etane", "cyclobutane"),
        ("olane", "cyclopentane"),
        ("inane", "cyclohexane"),
        ("epane", "cycloheptane"),
        ("ocane", "cyclooctane"),
        ("onane", "cyclononane"),
        ("ecane", "cyclodecane"),
    ];
    for &(hw_prefix, a_prefix) in METAL_PREFIXES {
        for (hw_stem, cycloalkane) in rings {
            let hw = format!("{hw_prefix}{hw_stem}");
            let skeletal = format!("1-{a_prefix}{cycloalkane}");
            let hw_parsed = parse_p69_4_name_v2(&hw)
                .unwrap_or_else(|error| panic!("failed to parse {hw}: {error:?}"));
            let skeletal_parsed = parse_p69_4_name_v2(&skeletal)
                .unwrap_or_else(|error| panic!("failed to parse {skeletal}: {error:?}"));
            assert_eq!(hw_parsed.canonical_name, hw);
            assert_eq!(skeletal_parsed.canonical_name, hw);
            assert!(
                hw_parsed
                    .graph
                    .is_isomorphic_to(&skeletal_parsed.graph)
                    .unwrap()
            );
            assert_eq!(name_p69_4_graph_v2(&hw_parsed.graph).unwrap().name, hw);
        }
    }
}

#[test]
fn p69_4_generates_unsaturated_table_2_5_and_skeletal_replacement_pairs() {
    let rings = [
        ("irene", "cycloprop-2-ene"),
        ("ete", "cyclobut-2-ene"),
        ("ole", "cyclopenta-2,4-diene"),
        ("ine", "cyclohexa-2,4-diene"),
        ("epine", "cyclohepta-2,4,6-triene"),
        ("ocine", "cycloocta-2,4,6-triene"),
        ("onine", "cyclonona-2,4,6,8-tetraene"),
        ("ecine", "cyclodeca-2,4,6,8-tetraene"),
    ];
    for &(hw_prefix, a_prefix) in METAL_PREFIXES {
        for (hw_stem, cycloalkene) in rings {
            let hw = format!("{hw_prefix}{hw_stem}");
            let skeletal = format!("1-{a_prefix}{cycloalkene}");
            let hw_parsed = parse_p69_4_name_v2(&hw)
                .unwrap_or_else(|error| panic!("failed to parse {hw}: {error:?}"));
            let skeletal_parsed = parse_p69_4_name_v2(&skeletal)
                .unwrap_or_else(|error| panic!("failed to parse {skeletal}: {error:?}"));
            assert_eq!(hw_parsed.canonical_name, hw);
            assert_eq!(skeletal_parsed.canonical_name, hw);
            assert!(
                hw_parsed
                    .graph
                    .is_isomorphic_to(&skeletal_parsed.graph)
                    .unwrap()
            );
            assert_eq!(name_p69_4_graph_v2(&hw_parsed.graph).unwrap().name, hw);
        }
    }
}

#[test]
fn p69_4_names_explicit_metal_bound_halogen_ligands() {
    for (hw, skeletal) in [
        ("1-bromoferrolane", "1-bromo-1-ferracyclopentane"),
        (
            "1,1-dichloroplatinole",
            "1,1-dichloro-1-platinacyclopenta-2,4-diene",
        ),
        (
            "1,1,1-trifluoromagnesinane",
            "1,1,1-trifluoro-1-magnesacyclohexane",
        ),
        (
            "1,1,1,1-tetraiodoroentgenecine",
            "1,1,1,1-tetraiodo-1-roentgenacyclodeca-2,4,6,8-tetraene",
        ),
    ] {
        let hw_parsed = parse_p69_4_name_v2(hw)
            .unwrap_or_else(|error| panic!("failed to parse {hw}: {error:?}"));
        let skeletal_parsed = parse_p69_4_name_v2(skeletal)
            .unwrap_or_else(|error| panic!("failed to parse {skeletal}: {error:?}"));
        assert_eq!(hw_parsed.canonical_name, hw);
        assert_eq!(skeletal_parsed.canonical_name, hw);
        assert!(
            hw_parsed
                .graph
                .is_isomorphic_to(&skeletal_parsed.graph)
                .unwrap()
        );
        let named = name_p69_4_graph_v2(&hw_parsed.graph).unwrap();
        assert_eq!(named.name, hw);
        assert!(
            named.decisions.iter().any(|decision| {
                decision.rule_id == "en.iupac2013.p-69.4.detachable-modification"
            })
        );
    }
}

#[test]
fn p69_4_generated_metallacycles_use_the_public_graph_v2_api() {
    let engine = EnglishIupac2013GraphV2Engine;
    for &(hw_prefix, a_prefix) in METAL_PREFIXES {
        for input in [
            format!("{hw_prefix}olane"),
            format!("1-{a_prefix}cyclopentane"),
            format!("{hw_prefix}ole"),
            format!("1-{a_prefix}cyclopenta-2,4-diene"),
        ] {
            let parsed = engine
                .parse_name_v2(&NameInput {
                    name: input.clone(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Systematic),
                })
                .unwrap_or_else(|error| panic!("failed to parse {input}: {error:?}"));
            let named = engine
                .name_graph_v2(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Systematic,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {input}: {error:?}"));
            assert_eq!(named.name, parsed.canonical_name);
            assert!(named.decisions.iter().any(|decision| {
                decision.rule_id == "en.iupac2013.p-69.4.zero-standard-valence"
            }));
        }
    }
    for input in [
        "1-bromoferrolane",
        "1-bromo-1-ferracyclopentane",
        "1,1-dichloroplatinole",
        "1,1-dichloro-1-platinacyclopenta-2,4-diene",
    ] {
        let parsed = engine
            .parse_name_v2(&NameInput {
                name: input.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {input}: {error:?}"));
        let named = engine
            .name_graph_v2(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {input}: {error:?}"));
        assert_eq!(named.name, parsed.canonical_name);
        assert!(
            named.decisions.iter().any(|decision| {
                decision.rule_id == "en.iupac2013.p-69.4.detachable-modification"
            })
        );
    }
}
