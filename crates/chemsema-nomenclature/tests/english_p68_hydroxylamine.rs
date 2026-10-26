use chemsema_nomenclature::english::p68_3_1_1_source_names;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn every_entered_p68311_source_name_has_a_real_public_graph_route() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        for name in p68_3_1_1_source_names(kind) {
            let parsed = EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(kind),
                })
                .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
            assert!(
                parsed
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-68.3.1.1")),
                "{name}"
            );
            let named = EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
            assert_eq!(named.name, parsed.canonical_name, "{name}");
        }
    }
}

#[test]
fn p6831116_applies_each_chalcogen_replacement_before_substitution() {
    // P-68.3.1.1.1.6, PDF p. 747 explicitly gives thio, seleno, and telluro
    // as the complete replacement set.  Selenium and tellurium are unprinted
    // combinations, so these assertions rule out a sulfur-example lookup.
    for name in [
        "selenohydroxylamine",
        "tellurohydroxylamine",
        "N-selanylmethanamine",
        "N-tellanylmethanamine",
        "N-selanylacetamide",
        "N-tellanylacetamide",
        "Se-methyl(selenohydroxylamine)",
        "Te-methyl(tellurohydroxylamine)",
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
            .any(|decision| decision.source_section == "P-68.3.1.1.1.6"));
    }
}

#[test]
fn p6831111_and_1112_distinguish_n_from_o_normal_alkyl_substitution() {
    for (name, section) in [
        ("N-hydroxyethanamine", "P-68.3.1.1.1.1"),
        ("N-hydroxypropan-1-amine", "P-68.3.1.1.1.1"),
        ("O-ethylhydroxylamine", "P-68.3.1.1.1.2"),
        ("O-butylhydroxylamine", "P-68.3.1.1.1.2"),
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
            .any(|decision| decision.source_section == section));
    }
}

#[test]
fn discouraged_hydroxylamine_reinterpretations_are_invalid() {
    for name in [
        "methoxyamine",
        "phenoxyamine",
        "azanyl benzoate",
        "azanyl methanesulfinate",
        "1-methyldiazoxane",
        "azanyl hydrogen sulfate",
        "azanyl hydrogen carbonate",
        "azanyl carbamate",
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
fn acetohydroxamic_acid_is_general_but_not_preferred() {
    let parsed = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "acetohydroxamic acid".into(),
            language: NamingLanguage::English,
            kind: None,
        })
        .expect("P-65.1.3.4 explicitly permits the hydroxamic form generally");
    // P-12: canonical output properties and supplied-source properties
    // are separate; a General input can normalize to a Preferred result.
    assert_eq!(parsed.kind, NameKind::Preferred);
    assert_eq!(parsed.canonical_name,"N-hydroxyacetamide");
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-68.3.1.1.1.1")
    );

    let error = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "acetohydroxamic acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .expect_err("the general hydroxamic form is not a PIN");
    assert!(matches!(
        error,
        chemsema_nomenclature::NamingFailure::Unsupported { .. }
    ));
}
