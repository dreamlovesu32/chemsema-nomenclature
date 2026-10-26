use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p661131_p661132_source_pins_are_publicly_bidirectional() {
    for name in [
        "dimethylformamide",
        "N-(propan-2-yl)acetamide",
        "N,N-dimethylpropanamide",
        "N-methylbenzamide",
        "N,N-diethylfuran-2-carboxamide",
        "N¹-methylbutanediamide",
        "N¹,N⁵-dimethylpentanediamide",
        "N³-ethyl-N¹-methylnaphthalene-1,3-disulfonamide",
        "N′¹-ethyl-N¹,N¹,N³-trimethylpropane-1,1,3-tricarboxamide",
        "N¹-ethyl-N′¹,N³-dimethylpropane-1,1,3-tricarboxamide",
        "N-hydroxypropanamide",
        "N-hydroxycyclohexanecarboxamide",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
                .any(|decision| decision.source_section.starts_with("P-66.1.1.3")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p66113_source_rejected_general_forms_do_not_parse_as_pins() {
    for name in [
        "N,N-dimethylpropionamide",
        "N,N-diethyl-2-furamide",
        "propanhydroxamic acid",
        "cyclohexanecarbohydroxamic acid",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err()
        );
    }
}

#[test]
fn p661131_generated_linear_n_alkyl_amides_are_publicly_bidirectional() {
    for name in [
        "N-methylpentanamide",
        "N,N-diethylhexanamide",
        "N-ethyl-N-methylheptanamide",
        "N-butyl-N-propyloctanamide",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section == "P-66.1.1.3.1.1"
                && decision.rule_id.contains("linear-n-alkyl-amide")
        }));
    }
}

#[test]
fn p661132_generated_n_hydroxy_amides_are_publicly_bidirectional() {
    for name in [
        "N-hydroxyformamide",
        "N-hydroxypentanamide",
        "N-hydroxycyclopropanecarboxamide",
        "N-hydroxycyclodecanecarboxamide",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.1.1.3.2")
                && decision.rule_id.contains("n-hydroxy-amide")
        }));
    }
}
