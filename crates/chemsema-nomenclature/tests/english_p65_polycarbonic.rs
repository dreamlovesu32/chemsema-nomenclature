use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6523_polycarbonic_parents_and_replacements_use_the_public_graph_path() {
    for name in [
        "dicarbonic acid",
        "tricarbonic acid",
        "tetracarbonic acid",
        "2-thiodicarbonic acid",
        "2-imidodicarbonic acid",
        "2-peroxydicarbonic acid",
        "1,3-diimidodicarbonic acid",
        "1,2,3,4,5-pentaimidotricarbonic acid",
        "1,2,3,4,5,6,7-heptaimidotetracarbonic acid",
        "1,3-diperoxydicarbonic acid",
        "1,1,3,3-tetrathiodicarbonic acid",
        "pentathiodicarbonic acid",
        "1,3-dithiodicarbonic S1,S3-acid",
        "1,3-dithiodicarbonic O1,O3-acid",
        "chlorodicarbonic acid",
        "2-imido-1-isocyanatodicarbonic acid",
        "1-amido-2-thiodicarbonic acid",
        "1-hydrazido-2,4-diimidotricarbonic acid",
        "(carboxyoxy)carbonyl",
        "[(dithiocarboxy)sulfanyl]carbonothioyl",
        "2-[(carboxyoxy)carbonyl]benzoic acid",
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
                .any(|decision| decision.source_section.starts_with("P-65.2.3")),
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
fn p6523122_and_123_preserve_source_declared_structural_ambiguity() {
    for name in [
        "1,3-dithiodicarbonic acid",
        "[(thiocarboxy)oxy]methanethioic S-acid",
        "[(thiocarboxy)oxy]methanethioic O-acid",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .expect_err("an exact ChemicalGraphV1 must not invent an unknown O/S position");
        assert!(
            matches!(
                error,
                chemsema_nomenclature::NamingFailure::Ambiguous { .. }
            ),
            "{name}: {error:?}"
        );
    }
}

#[test]
fn p652315_general_derived_names_canonicalize_on_the_public_systematic_path() {
    for name in [
        "[(sulfanylcarbonothioyl)sulfanyl]carbonothioyl",
        "[sulfanyl(thiocarbonyl)sulfanyl](thiocarbonyl)",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            parsed.canonical_name,
            "[(sulfanylcarbonothioyl)sulfanyl]carbonothioyl"
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap();
        assert_eq!(named.name, parsed.canonical_name);
    }
}
