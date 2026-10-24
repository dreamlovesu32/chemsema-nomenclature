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
fn p65635_all_preferred_source_names_are_publicly_bidirectional() {
    for name in [
        "oxetan-2-one",
        "oxolan-2-one",
        "oxan-2-one",
        "oxepan-2-one",
        "1-oxacycloundecan-2-one",
        "1-oxacyclododecan-2-one",
        "oxolane-2-thione",
        "phenanthro[1,10-bc:9,8-b′c′]difuran-2,10-dione",
        "8-oxo-7-oxabicyclo[4.2.0]octane-4,5-dicarboxylic acid",
        "ethyl 3-(2-oxooxan-3-yl)propanoate",
        "2-sulfanylideneoxolane-3-carbonitrile",
        "5-hydroxyoxolan-2-one",
        "2H-2λ6-naphtho[1,8-cd][1,2]oxathiole-2,2-dione",
        "3-methyl-1,2λ6-oxathiane-2,2-dione",
        "1,2λ4-oxathiolane-2-thione",
        "1,4-dioxane-2,5-dione",
        "6H,12H,18H-tribenzo[b,f,j][1,5,9]trioxacyclododecine-6,12,18-trione",
        "1,3-dioxan-2-one",
        "1,3,2λ5-dioxaphosphepan-2-one",
        "3,4-dihydro-2,5-benzodioxocine-1,6-dione",
        "octahydro[1,4]dioxocino[2,3-c][1,6]dioxecine-2,5,9,12-tetrone",
        "octahydro[1,5]dioxonino[3,2-b][1,5]dioxonine-2,5,9,12-tetrone",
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
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.6.3.5")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p65635_general_names_share_their_preferred_source_graphs() {
    let groups: &[(&str, &[&str])] = &[
        ("oxetan-2-one", &["propano-3-lactone"]),
        ("oxan-2-one", &["pentano-5-lactone"]),
        ("oxepan-2-one", &["hexano-6-lactone"]),
        ("1-oxacycloundecan-2-one", &["decano-10-lactone"]),
        (
            "oxolan-2-one",
            &["tetrahydrofuran-2-one", "butano-4-lactone"],
        ),
        ("1-oxacyclododecan-2-one", &["undecano-11-lactone"]),
        (
            "phenanthro[1,10-bc:9,8-b′c′]difuran-2,10-dione",
            &["phenanthrene-1,10:9,8-dicarbolactone"],
        ),
        (
            "8-oxo-7-oxabicyclo[4.2.0]octane-4,5-dicarboxylic acid",
            &["2-oxohexahydro-2H-benzooxete-5,6-dicarboxylic acid"],
        ),
        (
            "ethyl 3-(2-oxooxan-3-yl)propanoate",
            &["ethyl 3-(2-oxo-3,4,5,6-tetrahydro-2H-pyran-3-yl)propanoate"],
        ),
        (
            "2H-2λ6-naphtho[1,8-cd][1,2]oxathiole-2,2-dione",
            &[
                "naphtho[1,8-cd][1,2]oxathiole 2,2-dioxide",
                "naphthalene-1,8-sultone",
            ],
        ),
        (
            "3-methyl-1,2λ6-oxathiane-2,2-dione",
            &["3-methyl-1,2-oxathiane 2,2-dioxide", "pentane-2,5-sultone"],
        ),
        (
            "1,2λ4-oxathiolane-2-thione",
            &["1,2-oxathiolane 2-thiooxide"],
        ),
    ];
    for (preferred, alternatives) in groups {
        let preferred_graph = parse(preferred, NameKind::Preferred);
        for alternative in *alternatives {
            let general_graph = parse(alternative, NameKind::Systematic);
            assert!(
                preferred_graph.is_isomorphic_to(&general_graph).unwrap(),
                "{preferred} != {alternative}"
            );
        }
    }
}

#[test]
fn p65635_rejected_or_not_recommended_names_fail_publicly() {
    for name in [
        "γ-butyrolactone",
        "trisalicylide",
        "3,4-dihydrobenzo[f][1,4]dioxocine-1,6-dione",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err(),
            "{name}"
        );
    }
}
