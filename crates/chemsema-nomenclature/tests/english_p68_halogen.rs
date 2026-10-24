use chemsema_nomenclature::english::p68_5_source_names;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions,
    NomenclatureEngine,
};

#[test]
fn every_entered_p68_5_source_name_uses_the_public_graph_path() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        for name in p68_5_source_names(kind) {
            let parsed = EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(kind),
                })
                .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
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
            assert!(
                parsed
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-68.5")),
                "{name}: {:?}",
                parsed.decisions
            );
        }
    }
}

#[test]
fn p68_5_1_prefixes_keep_the_free_valence_on_iodine() {
    for name in ["bis(acetyloxy)-λ3-iodanyl", "dihydroxy-λ3-iodanyl"] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap();
        let iodine = parsed
            .graph
            .atoms
            .iter()
            .find(|atom| atom.atomic_number == 53)
            .unwrap();
        assert_eq!(
            parsed.graph.free_valence_topology().unwrap().sites[0].atom,
            iodine.id,
            "{name}"
        );
    }
}

#[test]
fn p68_5_3_class_seniority_selects_the_acid_amide_pin() {
    for (general, pin) in [
        ("N-bromylmethanamine", "methylbromic amide"),
        ("N-chloroethanamine", "ethylhypochlorous amide"),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: general.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap();
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(named.name, pin);
    }
}

#[test]
fn p68_5_3_generates_halogen_oxoacid_amide_families() {
    // P-68.5.3, PDF pp. 774-775: the halogen-acid amide class remains senior
    // across the ordinary Cl/Br/I oxidation series and N-alkyl homologues.
    for name in [
        "propylchlorous amide",
        "butylperchloric amide",
        "ethylperbromic amide",
        "methylperiodic amide",
        "propylhypofluorous amide",
        "butylperfluoric amide",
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
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-68.5.3")
        );
    }
}

#[test]
fn p68_5_2_executes_the_complete_p67_halogen_prefix_rule() {
    // P-68.5.2, PDF p. 774: chlorosyl, bromyl, and periodyl are examples;
    // the normative operation is the P-67.1.4.5 rule they refer to.  Exercise
    // unprinted halogens, oxidation levels, and Table 5.1 chalcogen analogues.
    for name in [
        "fluorosyl",
        "chloryl",
        "perbromyl",
        "iodosyl",
        "thiochlorosyl",
        "selenochloryl",
        "dithioperiodyl",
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
        for section in ["P-68.5.2", "P-67.1.4.5"] {
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == section),
                "{name} did not report {section}: {:?}",
                named.decisions
            );
        }
    }
}

#[test]
fn printed_nonrecommended_p68_5_forms_are_invalid() {
    for name in [
        "diacetoxyiodo",
        "ethyl methanephosphonochloridothioite",
        "fluoric acid",
        "fluorous acid",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: None,
            })
            .expect_err(name);
        assert!(matches!(error, NamingFailure::InvalidInput { .. }));
    }
}
