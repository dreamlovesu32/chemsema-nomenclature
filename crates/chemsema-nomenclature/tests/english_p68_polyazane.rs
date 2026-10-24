use chemsema_nomenclature::english::p68_3_1_4_source_names;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p683141_generates_unprinted_saturated_polyazane_parents() {
    // P-68.3.1.4.1, PDF p. 760 defines the whole acyclic nitrogen-chain
    // family and its numerical-prefix spelling, not only triazane/tetraazane.
    for name in [
        "pentaazane",
        "2-methylpentaazane",
        "1,1,4-trimethylhexaazane",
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
            .any(|decision| decision.source_section == "P-68.3.1.4.1"));
    }
}

#[test]
fn every_polyazane_source_name_uses_the_public_graph_path() {
    for name in p68_3_1_4_source_names(NameKind::Preferred) {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert!(
            parsed.decisions[0].source_section.starts_with("P-68.3.1.4"),
            "{name}"
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, parsed.canonical_name, "{name}");
    }
}

#[test]
fn former_bridge_and_diazoamino_prefixes_are_rejected() {
    for name in [
        "triazano",
        "triazeno",
        "4-(triaza-2-eno)benzoic acid",
        "ethyl tetraazanoacetate",
        "diazoamino",
        "N-methyldiazoaminobenzene",
        "diazoaminobenzene",
        "2,2′-diazoaminonaphthalene",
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
