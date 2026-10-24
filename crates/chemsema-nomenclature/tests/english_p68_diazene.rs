use chemsema_nomenclature::english::p68_3_1_3_source_names;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6831321_generates_unprinted_symmetric_alkyldiazenes() {
    // P-68.3.1.3.2.1, PDF pp. 754-755 defines the symmetric diazene
    // method generally; only the methyl member is printed.
    for name in ["diethyldiazene", "dipropyldiazene", "dibutyldiazene"] {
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
            .any(|decision| decision.source_section == "P-68.3.1.3.2.1"));
    }
}

#[test]
fn every_entered_diazene_and_azo_name_uses_the_public_graph_path() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        for name in p68_3_1_3_source_names(kind) {
            let parsed = EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(kind),
                })
                .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
            assert!(
                parsed.decisions[0].source_section.starts_with("P-68.3.1.3"),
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
fn substitutive_diazene_names_are_not_collapsed_into_azo_names() {
    for (name, kind) in [
        ("dimethyldiazene", NameKind::Preferred),
        ("azomethane", NameKind::Systematic),
        ("diphenyldiazene", NameKind::Preferred),
        ("azobenzene", NameKind::Systematic),
        ("4,4′-diazenediyldibenzoic acid", NameKind::Preferred),
        ("4,4′-azodibenzoic acid", NameKind::Systematic),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.kind, kind, "{name}");
    }
}

#[test]
fn source_rejected_azo_constructions_remain_invalid() {
    for name in [
        "2-aminonaphthalene-1-azo(4′-chloro-2′-methylbenzene)",
        "(anthracen-2-yl)[7-(phenyldiazenyl)naphthalen-2-yl]diazene",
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
fn unspecified_azoxy_oxygen_attachment_is_reported_as_ambiguous() {
    for name in [
        "(2-chlorophenyl)(2,4-dichlorophenyl)diazene oxide",
        "2,2′,4-trichloroazoxybenzene",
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
                chemsema_nomenclature::NamingFailure::Ambiguous { .. }
            ),
            "{name}: {error:?}"
        );
    }
}
