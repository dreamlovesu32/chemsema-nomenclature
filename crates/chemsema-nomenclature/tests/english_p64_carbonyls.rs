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
fn p641_and_p6421_source_pins_are_publicly_bidirectional() {
    for name in [
        "butan-2-one",
        "piperidin-2-one",
        "1,3-dioxan-2-one",
        "1-(piperidin-1-yl)ethan-1-one",
        "1-silylethan-1-one",
        "1-phosphanylpropan-1-one",
        "1-(methoxydisulfaneyl)ethan-1-one",
        "1-[(methoxysulfanyl)oxy]propan-1-one",
        "methyl-λ5-phosphanedione",
        "methylsilanone",
        "phenylphosphanone",
        "chalcone",
        "2′,4′-dihydroxy-3,3′-dimethoxychalcone",
        "4-[(1E)-3-(2,4-dihydroxyphenyl)-3-oxoprop-1-en-1-yl]benzamide",
        "propan-2-one",
        "ethenone",
        "1-phenylethan-1-one",
        "cyclohexa-2,5-diene-1,4-dione",
        "naphthalene-1,4-dione",
        "anthracene-9,10-dione",
        "diphenylmethanone",
        "acenaphthylene-1,2-dione",
        "isoquinolin-1(2H)-one",
        "quinolin-2(1H)-one",
        "pyrrolidin-2-one",
        "diphenylethanedione",
        "butane-2,3-dione",
        "1-phenylpropan-1-one",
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
                .any(|decision| decision.source_section.starts_with("P-64")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p641_and_p6421_general_names_reconstruct_the_source_pin_graph() {
    for (general, preferred) in [
        ("1-acetylpiperidine", "1-(piperidin-1-yl)ethan-1-one"),
        ("acetylsilane", "1-silylethan-1-one"),
        ("propanoylphosphane", "1-phosphanylpropan-1-one"),
        ("methylid(oxo)-λ5-phosphane", "methyl-λ5-phosphanedione"),
        ("methyl(oxo)silane", "methylsilanone"),
        ("(2E)-1,3-diphenylprop-2-en-1-one", "chalcone"),
        (
            "(2E)-1-(2,4-dihydroxy-3-methoxyphenyl)-3-(3-methoxyphenyl)prop-2-en-1-one",
            "2′,4′-dihydroxy-3,3′-dimethoxychalcone",
        ),
        ("acetone", "propan-2-one"),
        ("ketene", "ethenone"),
        ("acetophenone", "1-phenylethan-1-one"),
        ("1,4-benzoquinone", "cyclohexa-2,5-diene-1,4-dione"),
        ("1,4-naphthoquinone", "naphthalene-1,4-dione"),
        ("9,10-anthraquinone", "anthracene-9,10-dione"),
        ("benzophenone", "diphenylmethanone"),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(general_graph.is_isomorphic_to(&preferred_graph).unwrap());
    }
}

#[test]
fn p64_source_displaced_names_are_hard_rejected() {
    for name in [
        "phosphomethane",
        "phosphorosobenzene",
        "2′,4′-dihydroxychalcone-4-carboxamide",
        "benzoquinone",
        "naphthoquinone",
        "anthraquinone",
        "1,1′-carbonyldibenzene",
        "acenaphthoquinone",
        "isoquinolone",
        "quinolone",
        "pyrrolidone",
        "benzil",
        "biacetyl",
        "propiophenone",
        // P-68.3.2.3.1 is the later, element-specific override of the
        // unqualified P-64.1.2.2 parent-structure alternative.
        "oxo(phenyl)phosphane",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_err();
        assert!(format!("{error:?}").contains("P-64"));
    }
}
