use chemsema_nomenclature::english::{
    name_p69_5_graph_v2, p69_5_source_names, parse_p69_5_name_v2,
};
use chemsema_nomenclature::{
    EnglishIupac2013GraphV2Engine, NameInput, NameKind, NamingLanguage, NamingOptions,
    NomenclatureEngineV2,
};

#[test]
fn p69_5_every_printed_example_has_a_valid_inverse_graph() {
    for name in p69_5_source_names() {
        let parsed = parse_p69_5_name_v2(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        parsed
            .graph
            .validate()
            .unwrap_or_else(|error| panic!("invalid graph for {name}: {error}"));
        let named = name_p69_5_graph_v2(&parsed.graph, parsed.kind)
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert_eq!(
            named.decisions[0].source_section,
            parsed.decisions[0].source_section
        );
    }
}

#[test]
fn p69_5_examples_activate_each_of_the_three_subsections() {
    let sections = p69_5_source_names()
        .into_iter()
        .map(|name| {
            parse_p69_5_name_v2(name).unwrap().decisions[0]
                .source_section
                .clone()
        })
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(
        sections,
        ["P-69.5.1", "P-69.5.2", "P-69.5.3"]
            .into_iter()
            .map(String::from)
            .collect()
    );
}

#[test]
fn p6953_priority_chain_drives_unprinted_binary_hydride_names() {
    // P-69.5.3, PDF p. 783 prints the full priority chain. These pairs
    // are absent from the examples and prove that the ranking is consumed
    // by the graph namer rather than existing only as a comparison helper.
    for name in ["stannylstibane", "plumbylgermane", "alumanylplumbane"] {
        let parsed = parse_p69_5_name_v2(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = name_p69_5_graph_v2(&parsed.graph, parsed.kind)
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-69.5.3")
        );
    }
}

#[test]
fn p6952_class1_atom_drives_generated_phenyl_ligand_names_through_public_api() {
    let engine = EnglishIupac2013GraphV2Engine;
    for name in [
        "(triphenylgermyl)lithium",
        "(diphenylstibanyl)magnesium",
        "(triphenylplumbyl)zinc",
        "(diphenylindiganyl)mercury",
    ] {
        let parsed = engine
            .parse_name_v2(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = engine
            .name_graph_v2(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| { decision.rule_id == "en.iupac2013.p-69.5.2" })
        );
    }
}

#[test]
fn p6951_element_sequence_drives_generated_dinuclear_carbonyl_names() {
    let engine = EnglishIupac2013GraphV2Engine;
    for name in [
        "nonacarbonyl-1κ⁵C,2κ⁴C-rheniumcobalt(Re—Co)",
        "hexacarbonyl-1κ²C,2κ⁴C-osmiumiron(Os—Fe)",
        "pentacarbonyl-1κ³C,2κ²C-silverzinc(Ag—Zn)",
    ] {
        let parsed = engine
            .parse_name_v2(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = engine
            .name_graph_v2(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| { decision.rule_id == "en.iupac2013.p-69.5.1" })
        );
    }
}
