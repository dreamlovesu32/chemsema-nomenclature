use chemsema_nomenclature::english::{
    name_p69_2_7_graph_v2, p69_2_7_ocene_seniority, p69_2_7_source_names, parse_p69_2_7_name_v2,
};
use chemsema_nomenclature::{
    EnglishIupac2013GraphV2Engine, NameInput, NameKind, NamingLanguage, NamingOptions,
    NomenclatureEngineV2,
};

#[test]
fn p69_2_7_every_printed_ocene_name_has_a_graph_v2_inverse() {
    for name in p69_2_7_source_names() {
        let parsed = parse_p69_2_7_name_v2(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        parsed
            .graph
            .validate()
            .unwrap_or_else(|error| panic!("invalid graph for {name}: {error}"));
        let named = name_p69_2_7_graph_v2(&parsed.graph, parsed.kind)
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.kind, parsed.kind);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| { decision.rule_id == "en.iupac2013.p-69.2.7.ocene-parent" })
        );
    }
}

#[test]
fn p69_2_7_uses_the_printed_group_seniority_direction() {
    assert!(p69_2_7_ocene_seniority(28) > p69_2_7_ocene_seniority(27));
    assert!(p69_2_7_ocene_seniority(27) > p69_2_7_ocene_seniority(26));
    assert!(p69_2_7_ocene_seniority(26) > p69_2_7_ocene_seniority(24));
    assert!(p69_2_7_ocene_seniority(24) > p69_2_7_ocene_seniority(23));
}

#[test]
fn p69_2_7_seniority_selects_the_parent_in_public_mixed_ocene_names() {
    let engine = EnglishIupac2013GraphV2Engine;
    for name in [
        "1-(ferrocen-1-yl)nickelocene",
        "1-(ferrocen-1-yl)cobaltocene",
        "1-(vanadocen-1-yl)chromocene",
    ] {
        let parsed = engine
            .parse_name_v2(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(parsed.graph.interactions.len(), 4);
        let named = engine
            .name_graph_v2(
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
                .any(|decision| decision.rule_id == "en.iupac2013.p-69.2.7.seniority")
        );
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-29.2")
        );
    }
}

#[test]
fn p69_2_7_parser_rejects_a_junior_ocene_as_parent() {
    for name in [
        "1-(nickelocen-1-yl)ferrocene",
        "1-(cobaltocen-1-yl)ferrocene",
        "1-(chromocen-1-yl)vanadocene",
    ] {
        assert!(parse_p69_2_7_name_v2(name).is_err(), "accepted {name}");
    }
}
