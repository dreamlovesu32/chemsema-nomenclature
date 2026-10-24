use chemsema_nomenclature::english::p69_1_source_names;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p691_generates_unprinted_uniform_alkyl_parent_hydrides() {
    // P-69.1, PDF pp. 775-776 delegates to P-68 substitution and therefore
    // is not a closed list of the four printed structures.
    for (name, kind) in [
        ("trimethylgallane", NameKind::Systematic),
        ("dipropylstannane", NameKind::Preferred),
        ("triethylarsane", NameKind::Preferred),
    ] {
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
        assert_eq!(named.name, name);
        assert!(named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-69.1"));
    }
}

#[test]
fn p69_0_and_p69_1_source_structures_use_the_public_substitutive_path() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        for name in p69_1_source_names(kind) {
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
            assert_eq!(named.name, name);
            assert_eq!(parsed.canonical_name, name);
            assert_eq!(parsed.decisions[0].source_section, "P-69.0");
            assert_eq!(parsed.decisions[1].source_section, "P-69.1");
        }
    }
}
