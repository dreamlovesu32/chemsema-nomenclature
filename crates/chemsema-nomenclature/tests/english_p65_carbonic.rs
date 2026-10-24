use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6521_functional_replacement_uses_the_public_bidirectional_graph_path() {
    // P-65.2.1.1-.4: the selection exercises retained carbamic wording,
    // chalcogen infixes and acid locants, peroxy replacement, =NH
    // replacement, and halide/pseudohalide replacement.
    for name in [
        "carbamic acid",
        "carbamothioic O-acid",
        "carbonodiselenoic Se,Se-acid",
        "carbonodiperoxoic acid",
        "carbonohydrazonic acid",
        "carbonochloridic acid",
        "carbonocyanidic acid",
        "carbonoazidic acid",
        "carbonisothiocyanatidic acid",
        "hydrazinecarboxylic acid",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.2.1")),
            "{name}: {:?}",
            parsed.decisions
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
    }
}

#[test]
fn p6521_acyl_and_ylidene_prefixes_keep_distinct_free_valence_topology() {
    for name in [
        "carbonyl",
        "carbonothioyl",
        "carbonohydrazonoyl",
        "carbamothioyl",
        "carbonochloridoyl",
        "carbonocyanidoyl",
        "carbonobromidothioyl",
        "carbonoperoxoyl",
        "oxomethylidene",
        "sulfanylidenemethylidene",
        "iminomethylidene",
        "hydrazinylidenemethylidene",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-65.2.1.5"
                    || decision.source_section == "P-65.2.1.8"),
            "{name}: {:?}",
            parsed.decisions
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
    }

    let carbonyl = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "carbonyl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    let oxomethylidene = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "oxomethylidene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    assert!(
        !carbonyl
            .graph
            .is_isomorphic_to(&oxomethylidene.graph)
            .unwrap()
    );
}
