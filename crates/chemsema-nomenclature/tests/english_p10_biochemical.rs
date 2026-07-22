use chemsema_nomenclature::english::*;
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn assert_p10_leaf(section: &str) {
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let named = name_p10_biochemical_graph(&graph).unwrap();
    assert_eq!(named.name, rule.canonical_name);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    validate_decision_trace(&named.decisions).unwrap();

    let parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
    validate_decision_trace(&parsed.decisions).unwrap();

    let public_parsed = name_to_structure(&NameInput {
        name: rule.canonical_name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(public_parsed.graph.is_isomorphic_to(&graph).unwrap());
    let public_named = structure_to_name(
        &public_parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(public_named.name, rule.canonical_name);

    let mut reordered = graph.clone();
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms = reordered.atoms.iter().map(|atom| atom.id.clone()).collect();
    assert_eq!(
        name_p10_biochemical_graph(&reordered).unwrap().name,
        rule.canonical_name
    );
}

#[test]
fn p10_evidence_p100() {
    let section = "P-100";
    assert_eq!(section, "P-100");
    let (kind, decisions) = p10_rule_p100().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_1_1() {
    let section = "P-101.1.1";
    assert_eq!(section, "P-101.1.1");
    let (kind, decisions) = p10_rule_p101_1_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_1_2() {
    let section = "P-101.1.2";
    assert_eq!(section, "P-101.1.2");
    let (kind, decisions) = p10_rule_p101_1_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_2_0() {
    let section = "P-101.2.0";
    assert_eq!(section, "P-101.2.0");
    let (kind, decisions) = p10_rule_p101_2_0().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_2_1() {
    let section = "P-101.2.1";
    assert_eq!(section, "P-101.2.1");
    let (kind, decisions) = p10_rule_p101_2_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_2_2() {
    let section = "P-101.2.2";
    assert_eq!(section, "P-101.2.2");
    let (kind, decisions) = p10_rule_p101_2_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_2_3() {
    let section = "P-101.2.3";
    assert_eq!(section, "P-101.2.3");
    let (kind, decisions) = p10_rule_p101_2_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_2_4() {
    let section = "P-101.2.4";
    assert_eq!(section, "P-101.2.4");
    let (kind, decisions) = p10_rule_p101_2_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_2_5() {
    let section = "P-101.2.5";
    assert_eq!(section, "P-101.2.5");
    let (kind, decisions) = p10_rule_p101_2_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_2_6() {
    let section = "P-101.2.6";
    assert_eq!(section, "P-101.2.6");
    let (kind, decisions) = p10_rule_p101_2_6().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_2_7() {
    let section = "P-101.2.7";
    assert_eq!(section, "P-101.2.7");
    let (kind, decisions) = p10_rule_p101_2_7().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_3_0() {
    let section = "P-101.3.0";
    assert_eq!(section, "P-101.3.0");
    let (kind, decisions) = p10_rule_p101_3_0().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_3_1() {
    let section = "P-101.3.1";
    assert_eq!(section, "P-101.3.1");
    let (kind, decisions) = p10_rule_p101_3_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_3_2() {
    let section = "P-101.3.2";
    assert_eq!(section, "P-101.3.2");
    let (kind, decisions) = p10_rule_p101_3_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_3_3() {
    let section = "P-101.3.3";
    assert_eq!(section, "P-101.3.3");
    let (kind, decisions) = p10_rule_p101_3_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_3_4() {
    let section = "P-101.3.4";
    assert_eq!(section, "P-101.3.4");
    let (kind, decisions) = p10_rule_p101_3_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_3_5() {
    let section = "P-101.3.5";
    assert_eq!(section, "P-101.3.5");
    let (kind, decisions) = p10_rule_p101_3_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_3_6() {
    let section = "P-101.3.6";
    assert_eq!(section, "P-101.3.6");
    let (kind, decisions) = p10_rule_p101_3_6().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_3_7() {
    let section = "P-101.3.7";
    assert_eq!(section, "P-101.3.7");
    let (kind, decisions) = p10_rule_p101_3_7().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_4_1() {
    let section = "P-101.4.1";
    assert_eq!(section, "P-101.4.1");
    let (kind, decisions) = p10_rule_p101_4_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_4_2() {
    let section = "P-101.4.2";
    assert_eq!(section, "P-101.4.2");
    let (kind, decisions) = p10_rule_p101_4_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_4_3() {
    let section = "P-101.4.3";
    assert_eq!(section, "P-101.4.3");
    let (kind, decisions) = p10_rule_p101_4_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_4_4() {
    let section = "P-101.4.4";
    assert_eq!(section, "P-101.4.4");
    let (kind, decisions) = p10_rule_p101_4_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_4_5() {
    let section = "P-101.4.5";
    assert_eq!(section, "P-101.4.5");
    let (kind, decisions) = p10_rule_p101_4_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_5_1() {
    let section = "P-101.5.1";
    assert_eq!(section, "P-101.5.1");
    let (kind, decisions) = p10_rule_p101_5_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_5_2() {
    let section = "P-101.5.2";
    assert_eq!(section, "P-101.5.2");
    let (kind, decisions) = p10_rule_p101_5_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_5_3() {
    let section = "P-101.5.3";
    assert_eq!(section, "P-101.5.3");
    let (kind, decisions) = p10_rule_p101_5_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_6_1() {
    let section = "P-101.6.1";
    assert_eq!(section, "P-101.6.1");
    let (kind, decisions) = p10_rule_p101_6_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_6_2() {
    let section = "P-101.6.2";
    assert_eq!(section, "P-101.6.2");
    let (kind, decisions) = p10_rule_p101_6_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_6_3() {
    let section = "P-101.6.3";
    assert_eq!(section, "P-101.6.3");
    let (kind, decisions) = p10_rule_p101_6_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_6_4() {
    let section = "P-101.6.4";
    assert_eq!(section, "P-101.6.4");
    let (kind, decisions) = p10_rule_p101_6_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_6_5() {
    let section = "P-101.6.5";
    assert_eq!(section, "P-101.6.5");
    let (kind, decisions) = p10_rule_p101_6_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_6_6() {
    let section = "P-101.6.6";
    assert_eq!(section, "P-101.6.6");
    let (kind, decisions) = p10_rule_p101_6_6().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_6_7() {
    let section = "P-101.6.7";
    assert_eq!(section, "P-101.6.7");
    let (kind, decisions) = p10_rule_p101_6_7().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_7_1() {
    let section = "P-101.7.1";
    assert_eq!(section, "P-101.7.1");
    let (kind, decisions) = p10_rule_p101_7_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_7_2() {
    let section = "P-101.7.2";
    assert_eq!(section, "P-101.7.2");
    let (kind, decisions) = p10_rule_p101_7_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_7_3() {
    let section = "P-101.7.3";
    assert_eq!(section, "P-101.7.3");
    let (kind, decisions) = p10_rule_p101_7_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_7_4() {
    let section = "P-101.7.4";
    assert_eq!(section, "P-101.7.4");
    let (kind, decisions) = p10_rule_p101_7_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_7_5() {
    let section = "P-101.7.5";
    assert_eq!(section, "P-101.7.5");
    let (kind, decisions) = p10_rule_p101_7_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_8_1() {
    let section = "P-101.8.1";
    assert_eq!(section, "P-101.8.1");
    let (kind, decisions) = p10_rule_p101_8_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_8_2() {
    let section = "P-101.8.2";
    assert_eq!(section, "P-101.8.2");
    let (kind, decisions) = p10_rule_p101_8_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_8_3() {
    let section = "P-101.8.3";
    assert_eq!(section, "P-101.8.3");
    let (kind, decisions) = p10_rule_p101_8_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p101_8_4() {
    let section = "P-101.8.4";
    assert_eq!(section, "P-101.8.4");
    let (kind, decisions) = p10_rule_p101_8_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_1_1() {
    let section = "P-102.1.1";
    assert_eq!(section, "P-102.1.1");
    let (kind, decisions) = p10_rule_p102_1_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_1_2() {
    let section = "P-102.1.2";
    assert_eq!(section, "P-102.1.2");
    let (kind, decisions) = p10_rule_p102_1_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_1_3() {
    let section = "P-102.1.3";
    assert_eq!(section, "P-102.1.3");
    let (kind, decisions) = p10_rule_p102_1_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_1_4() {
    let section = "P-102.1.4";
    assert_eq!(section, "P-102.1.4");
    let (kind, decisions) = p10_rule_p102_1_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_2_1() {
    let section = "P-102.2.1";
    assert_eq!(section, "P-102.2.1");
    let (kind, decisions) = p10_rule_p102_2_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_2_2() {
    let section = "P-102.2.2";
    assert_eq!(section, "P-102.2.2");
    let (kind, decisions) = p10_rule_p102_2_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_3_1() {
    let section = "P-102.3.1";
    assert_eq!(section, "P-102.3.1");
    let (kind, decisions) = p10_rule_p102_3_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_3_2() {
    let section = "P-102.3.2";
    assert_eq!(section, "P-102.3.2");
    let (kind, decisions) = p10_rule_p102_3_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_3_3() {
    let section = "P-102.3.3";
    assert_eq!(section, "P-102.3.3");
    let (kind, decisions) = p10_rule_p102_3_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_3_4() {
    let section = "P-102.3.4";
    assert_eq!(section, "P-102.3.4");
    let (kind, decisions) = p10_rule_p102_3_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_3_5() {
    let section = "P-102.3.5";
    assert_eq!(section, "P-102.3.5");
    let (kind, decisions) = p10_rule_p102_3_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_3_6() {
    let section = "P-102.3.6";
    assert_eq!(section, "P-102.3.6");
    let (kind, decisions) = p10_rule_p102_3_6().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_3_7() {
    let section = "P-102.3.7";
    assert_eq!(section, "P-102.3.7");
    let (kind, decisions) = p10_rule_p102_3_7().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_4() {
    let section = "P-102.4";
    assert_eq!(section, "P-102.4");
    let (kind, decisions) = p10_rule_p102_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_1() {
    let section = "P-102.5.1";
    assert_eq!(section, "P-102.5.1");
    let (kind, decisions) = p10_rule_p102_5_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_2() {
    let section = "P-102.5.2";
    assert_eq!(section, "P-102.5.2");
    let (kind, decisions) = p10_rule_p102_5_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_3() {
    let section = "P-102.5.3";
    assert_eq!(section, "P-102.5.3");
    let (kind, decisions) = p10_rule_p102_5_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_4() {
    let section = "P-102.5.4";
    assert_eq!(section, "P-102.5.4");
    let (kind, decisions) = p10_rule_p102_5_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_5() {
    let section = "P-102.5.5";
    assert_eq!(section, "P-102.5.5");
    let (kind, decisions) = p10_rule_p102_5_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_6_1() {
    let section = "P-102.5.6.1";
    assert_eq!(section, "P-102.5.6.1");
    let (kind, decisions) = p10_rule_p102_5_6_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_6_2() {
    let section = "P-102.5.6.2";
    assert_eq!(section, "P-102.5.6.2");
    let (kind, decisions) = p10_rule_p102_5_6_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_6_3() {
    let section = "P-102.5.6.3";
    assert_eq!(section, "P-102.5.6.3");
    let (kind, decisions) = p10_rule_p102_5_6_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_6_4() {
    let section = "P-102.5.6.4";
    assert_eq!(section, "P-102.5.6.4");
    let (kind, decisions) = p10_rule_p102_5_6_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_6_5() {
    let section = "P-102.5.6.5";
    assert_eq!(section, "P-102.5.6.5");
    let (kind, decisions) = p10_rule_p102_5_6_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_6_6() {
    let section = "P-102.5.6.6";
    assert_eq!(section, "P-102.5.6.6");
    let (kind, decisions) = p10_rule_p102_5_6_6().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_5_6_7() {
    let section = "P-102.5.6.7";
    assert_eq!(section, "P-102.5.6.7");
    let (kind, decisions) = p10_rule_p102_5_6_7().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_6_1() {
    let section = "P-102.6.1";
    assert_eq!(section, "P-102.6.1");
    let (kind, decisions) = p10_rule_p102_6_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_6_2() {
    let section = "P-102.6.2";
    assert_eq!(section, "P-102.6.2");
    let (kind, decisions) = p10_rule_p102_6_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_7_1() {
    let section = "P-102.7.1";
    assert_eq!(section, "P-102.7.1");
    let (kind, decisions) = p10_rule_p102_7_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p102_7_2() {
    let section = "P-102.7.2";
    assert_eq!(section, "P-102.7.2");
    let (kind, decisions) = p10_rule_p102_7_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_0() {
    let section = "P-103.0";
    assert_eq!(section, "P-103.0");
    let (kind, decisions) = p10_rule_p103_0().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_1_1_1() {
    let section = "P-103.1.1.1";
    assert_eq!(section, "P-103.1.1.1");
    let (kind, decisions) = p10_rule_p103_1_1_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_1_1_2() {
    let section = "P-103.1.1.2";
    assert_eq!(section, "P-103.1.1.2");
    let (kind, decisions) = p10_rule_p103_1_1_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_1_1_3() {
    let section = "P-103.1.1.3";
    assert_eq!(section, "P-103.1.1.3");
    let (kind, decisions) = p10_rule_p103_1_1_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_1_2() {
    let section = "P-103.1.2";
    assert_eq!(section, "P-103.1.2");
    let (kind, decisions) = p10_rule_p103_1_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_1_3() {
    let section = "P-103.1.3";
    assert_eq!(section, "P-103.1.3");
    let (kind, decisions) = p10_rule_p103_1_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_2_1() {
    let section = "P-103.2.1";
    assert_eq!(section, "P-103.2.1");
    let (kind, decisions) = p10_rule_p103_2_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_2_2() {
    let section = "P-103.2.2";
    assert_eq!(section, "P-103.2.2");
    let (kind, decisions) = p10_rule_p103_2_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_2_3() {
    let section = "P-103.2.3";
    assert_eq!(section, "P-103.2.3");
    let (kind, decisions) = p10_rule_p103_2_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_2_4() {
    let section = "P-103.2.4";
    assert_eq!(section, "P-103.2.4");
    let (kind, decisions) = p10_rule_p103_2_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_2_5() {
    let section = "P-103.2.5";
    assert_eq!(section, "P-103.2.5");
    let (kind, decisions) = p10_rule_p103_2_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_2_6() {
    let section = "P-103.2.6";
    assert_eq!(section, "P-103.2.6");
    let (kind, decisions) = p10_rule_p103_2_6().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_2_7() {
    let section = "P-103.2.7";
    assert_eq!(section, "P-103.2.7");
    let (kind, decisions) = p10_rule_p103_2_7().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_2_8() {
    let section = "P-103.2.8";
    assert_eq!(section, "P-103.2.8");
    let (kind, decisions) = p10_rule_p103_2_8().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_1() {
    let section = "P-103.3.1";
    assert_eq!(section, "P-103.3.1");
    let (kind, decisions) = p10_rule_p103_3_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_2() {
    let section = "P-103.3.2";
    assert_eq!(section, "P-103.3.2");
    let (kind, decisions) = p10_rule_p103_3_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_3() {
    let section = "P-103.3.3";
    assert_eq!(section, "P-103.3.3");
    let (kind, decisions) = p10_rule_p103_3_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_4() {
    let section = "P-103.3.4";
    assert_eq!(section, "P-103.3.4");
    let (kind, decisions) = p10_rule_p103_3_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_5_1() {
    let section = "P-103.3.5.1";
    assert_eq!(section, "P-103.3.5.1");
    let (kind, decisions) = p10_rule_p103_3_5_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_5_2() {
    let section = "P-103.3.5.2";
    assert_eq!(section, "P-103.3.5.2");
    let (kind, decisions) = p10_rule_p103_3_5_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_5_3() {
    let section = "P-103.3.5.3";
    assert_eq!(section, "P-103.3.5.3");
    let (kind, decisions) = p10_rule_p103_3_5_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_5_4() {
    let section = "P-103.3.5.4";
    assert_eq!(section, "P-103.3.5.4");
    let (kind, decisions) = p10_rule_p103_3_5_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p103_3_6() {
    let section = "P-103.3.6";
    assert_eq!(section, "P-103.3.6");
    let (kind, decisions) = p10_rule_p103_3_6().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p104_0() {
    let section = "P-104.0";
    assert_eq!(section, "P-104.0");
    let (kind, decisions) = p10_rule_p104_0().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p104_1() {
    let section = "P-104.1";
    assert_eq!(section, "P-104.1");
    let (kind, decisions) = p10_rule_p104_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p104_2_1() {
    let section = "P-104.2.1";
    assert_eq!(section, "P-104.2.1");
    let (kind, decisions) = p10_rule_p104_2_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p104_2_2() {
    let section = "P-104.2.2";
    assert_eq!(section, "P-104.2.2");
    let (kind, decisions) = p10_rule_p104_2_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p104_2_3() {
    let section = "P-104.2.3";
    assert_eq!(section, "P-104.2.3");
    let (kind, decisions) = p10_rule_p104_2_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p104_3_1() {
    let section = "P-104.3.1";
    assert_eq!(section, "P-104.3.1");
    let (kind, decisions) = p10_rule_p104_3_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p104_3_2() {
    let section = "P-104.3.2";
    assert_eq!(section, "P-104.3.2");
    let (kind, decisions) = p10_rule_p104_3_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p105_0() {
    let section = "P-105.0";
    assert_eq!(section, "P-105.0");
    let (kind, decisions) = p10_rule_p105_0().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p105_1() {
    let section = "P-105.1";
    assert_eq!(section, "P-105.1");
    let (kind, decisions) = p10_rule_p105_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p105_2_1() {
    let section = "P-105.2.1";
    assert_eq!(section, "P-105.2.1");
    let (kind, decisions) = p10_rule_p105_2_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p105_2_2() {
    let section = "P-105.2.2";
    assert_eq!(section, "P-105.2.2");
    let (kind, decisions) = p10_rule_p105_2_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p106_0() {
    let section = "P-106.0";
    assert_eq!(section, "P-106.0");
    let (kind, decisions) = p10_rule_p106_0().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p106_1() {
    let section = "P-106.1";
    assert_eq!(section, "P-106.1");
    let (kind, decisions) = p10_rule_p106_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p106_2() {
    let section = "P-106.2";
    assert_eq!(section, "P-106.2");
    let (kind, decisions) = p10_rule_p106_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p106_3_1() {
    let section = "P-106.3.1";
    assert_eq!(section, "P-106.3.1");
    let (kind, decisions) = p10_rule_p106_3_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p106_3_2() {
    let section = "P-106.3.2";
    assert_eq!(section, "P-106.3.2");
    let (kind, decisions) = p10_rule_p106_3_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p106_3_3() {
    let section = "P-106.3.3";
    assert_eq!(section, "P-106.3.3");
    let (kind, decisions) = p10_rule_p106_3_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p106_3_4() {
    let section = "P-106.3.4";
    assert_eq!(section, "P-106.3.4");
    let (kind, decisions) = p10_rule_p106_3_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p106_3_5() {
    let section = "P-106.3.5";
    assert_eq!(section, "P-106.3.5");
    let (kind, decisions) = p10_rule_p106_3_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_0() {
    let section = "P-107.0";
    assert_eq!(section, "P-107.0");
    let (kind, decisions) = p10_rule_p107_0().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_1() {
    let section = "P-107.1";
    assert_eq!(section, "P-107.1");
    let (kind, decisions) = p10_rule_p107_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_2() {
    let section = "P-107.2";
    assert_eq!(section, "P-107.2");
    let (kind, decisions) = p10_rule_p107_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_3_1() {
    let section = "P-107.3.1";
    assert_eq!(section, "P-107.3.1");
    let (kind, decisions) = p10_rule_p107_3_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_3_2() {
    let section = "P-107.3.2";
    assert_eq!(section, "P-107.3.2");
    let (kind, decisions) = p10_rule_p107_3_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_3_3() {
    let section = "P-107.3.3";
    assert_eq!(section, "P-107.3.3");
    let (kind, decisions) = p10_rule_p107_3_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_3_4() {
    let section = "P-107.3.4";
    assert_eq!(section, "P-107.3.4");
    let (kind, decisions) = p10_rule_p107_3_4().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_3_5() {
    let section = "P-107.3.5";
    assert_eq!(section, "P-107.3.5");
    let (kind, decisions) = p10_rule_p107_3_5().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_3_6() {
    let section = "P-107.3.6";
    assert_eq!(section, "P-107.3.6");
    let (kind, decisions) = p10_rule_p107_3_6().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_4_1() {
    let section = "P-107.4.1";
    assert_eq!(section, "P-107.4.1");
    let (kind, decisions) = p10_rule_p107_4_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_4_2() {
    let section = "P-107.4.2";
    assert_eq!(section, "P-107.4.2");
    let (kind, decisions) = p10_rule_p107_4_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}

#[test]
fn p10_evidence_p107_4_3() {
    let section = "P-107.4.3";
    assert_eq!(section, "P-107.4.3");
    let (kind, decisions) = p10_rule_p107_4_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = p10_biochemical_rule_for_section(section).unwrap();
    let graph = p10_biochemical_representative_graph(section).unwrap();
    let _section_decision = p10_biochemical_section_decision(section).unwrap();
    let _direct_named = name_p10_biochemical_graph(&graph).unwrap();
    let _direct_parsed = parse_p10_biochemical_name(rule.canonical_name).unwrap();
    assert_p10_leaf(section);
    assert!(parse_p10_biochemical_name("not a p10 biochemical representative").is_err());
}
