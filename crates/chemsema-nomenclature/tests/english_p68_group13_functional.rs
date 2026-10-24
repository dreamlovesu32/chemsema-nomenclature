use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

const PREFERRED: &[&str] = &[
    "disodium methylboronate",
    "sodium hydrogen methylboronate",
    "methylboronic acid",
    "dimethylborinothioic acid",
    "trimethyl borotrithioate",
    "S-ethyl O-methyl hydrogen borothioate",
    "ethylboronochloridic acid",
    "O-ethyl OS-methyl phenylborono(thioperoxoate)",
    "sodium dimethylalumanolate",
    "N1,N2-bis(diphenylboranyl)ethane-1,2-diamine",
    "borono",
    "sulfanylboranyl",
    "thioborono",
    "diselenoborono",
    "chloroboranyl",
    "diaminoboranyl",
    "(dimethylboranyl)oxy",
    "(methylboranyl)amino",
    "hydroxy(methyl)boranyl",
    "boranecarbonitrile",
    "hypodiboric acid",
    "dimethylthallanol",
    "sodium dimethylthallanolate",
    "2,4,8,10-tetraoxa-3,9-diboraspiro[5.5]undecane-3,9-diol",
    "trimethylborane",
    "N,N'-bis(butylboranyl)boranediamine",
    "2,9-dimethyl-4,7-dioxa-2,9-diboradecane",
    "N,N'-[ethane-1,2-diylbis(boranediyloxy)]bis(N-ethylethanamine)",
    "2-(methylsulfanyl)-2H-1,3,2-oxathiaborepine",
    "4,5-diethyl-2,2,3-trimethyl-2,5,7,8-tetrahydro-1,6,2,5-dioxasilaborocine",
    "1-methyldiborane(6)",
    "trimethyl[(4,4,5,5-tetramethyl-1,3,2-dioxaborolan-2-yl)methyl]stannane",
    "3-(9-borabicyclo[3.3.1]nonan-9-yl)-1,1-dimethylstannolane",
    "N,N,N',N'-tetrakis(trimethylsilyl)boranediamine",
    "4,4',4''-boranetriyltrianiline",
    "4-(dimethylboranyl)phenol",
    "4-borono-2-nitrobenzoic acid",
    "(difluoroboranyl)tri(methyl)silane",
];

const SYSTEMATIC: &[&str] = &[
    "dimethyl(thioborinic) acid",
    "trimethyl trithioborate",
    "S-ethyl O-methyl hydrogen thioborate",
    "chloro(ethyl)borinic acid",
    "O-ethyl OS-methyl phenyl(thioperoxy)boronate",
    "dihydroxyboranyl",
    "hydroxy(sulfanyl)boranyl",
    "bis(selanyl)boranyl",
    "diborane(4)tetrol",
    "hydroxydi(methyl)thallane",
    "[ethane-1,2-diylbis(oxymethylene)]bis(dimethylborane)",
    "O,O'-[ethane-1,2-diylbis(boranediyl)]bis(N,N-diethylhydroxylamine)",
    "triethylalumane",
    "bis(3-methylbutyl)alumane",
    "tributoxyalumane",
    "1-ethyl-2,3-diphenyl-1H-aluminirene",
    "di-μ-methyl-tetramethyldiindigane(6)",
    "di-μ-iodo-1-iodo-1,2,2-tris(prop-2-en-1-yl)diindigane(6)",
    "N-[chloro(2,4,6-tri-tert-butylphenyl)gallanyl]-1,1,1-trimethyl-N-(trimethylsilyl)silanamine",
    "[(2,4,6-tri-tert-butylphenyl)-N,N,N',N'-tetrakis(trimethylsilyl)]indiganediamine",
    "P,P'-(phenylgallanediyl)bis(phenylphosphane)",
    "4,4',4''-boranetriyltris(benzen-1-amine)",
    "tris(ethyldisulfanyl)gallane",
    "alumanetriyl tri(octadecanoate)",
];

#[test]
fn every_preferred_p6814_and_p68151_structure_round_trips() {
    round_trip(PREFERRED, NameKind::Preferred);
}

#[test]
fn p68141_generates_alkylboron_functional_parent_families() {
    // P-68.1.4.1, PDF p. 730: retained boronic/borinic parent names and their
    // salt or thio replacement operations are not restricted to methyl.
    round_trip(
        &[
            "ethylboronic acid",
            "sodium hydrogen propylboronate",
            "disodium butylboronate",
            "diethylborinic acid",
            "dipropylborinothioic acid",
        ],
        NameKind::Preferred,
    );
}

#[test]
fn hydroxylamine_cross_chapter_example_records_both_source_rules() {
    let parsed = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "N,N'-[ethane-1,2-diylbis(boranediyloxy)]bis(N-ethylethanamine)".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .expect("printed P-68.1/P-68.3 cross-reference example must parse");
    let sections = parsed
        .decisions
        .iter()
        .map(|decision| decision.source_section.as_str())
        .collect::<Vec<_>>();
    assert!(sections.contains(&"P-68.1.5.2.1"));
    assert!(sections.contains(&"P-68.3.1.1.1.3"));
}

#[test]
fn every_printed_systematic_alternative_round_trips() {
    round_trip(SYSTEMATIC, NameKind::Systematic);
}

#[test]
fn printed_dithioperoxy_alias_canonicalizes_to_the_substitutive_name() {
    let parsed = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "tris[ethyl(dithioperoxy)]gallane".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .expect("printed P-68.1.5.2.3 alternative");
    assert_eq!(parsed.canonical_name, "tris(ethyldisulfanyl)gallane");
}

#[test]
fn printed_rejected_constructions_fail_before_generic_parsers() {
    for name in [
        "methylboranediol",
        "dimethylboranethiol",
        "chloroboryl",
        "tetrahydroxydiborane(4)",
        "1,1,6,6-tetraphenyl-2,5-diaza-1,6-diborahexane",
        "1,5-dibutyltriborazane",
        "N,N'-boranediylbis[1,1,1-trimethyl-N-(trimethylsilyl)silanamine]",
        "N,N'-[(2,4,6-tri-tert-butylphenyl)indiganediyl]bis[1,1,1-trimethyl-N-(trimethylsilyl)silanamine]",
        "(trimethylsilyl)boronic difluoride",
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

fn round_trip(names: &[&str], kind: NameKind) {
    for name in names {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: (*name).into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(parsed.canonical_name, *name, "{name}");
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, *name, "{name}");
    }
}
