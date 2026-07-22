use chemsema_nomenclature::english::*;
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn assert_appendix_leaf(section: &str) {
    let rule = appendix_reference_rule_for_section(section).unwrap();
    let graph = appendix_reference_graph(section).unwrap();
    let named = name_appendix_reference_graph(&graph).unwrap();
    assert_eq!(named.name, rule.canonical_name);
    validate_decision_trace(&named.decisions).unwrap();
    let parsed = parse_appendix_reference_name(rule.canonical_name).unwrap();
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
        name_appendix_reference_graph(&reordered).unwrap().name,
        rule.canonical_name
    );
}

#[test]
fn appendix_evidence_a_1() {
    let section = "A-1";
    assert_eq!(section, "A-1");
    let (kind, decisions) = appendix_rule_a_1().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = appendix_reference_rule_for_section(section).unwrap();
    let graph = appendix_reference_graph(section).unwrap();
    let _section_decision = appendix_reference_decision(section).unwrap();
    let _direct_named = name_appendix_reference_graph(&graph).unwrap();
    let _direct_parsed = parse_appendix_reference_name(rule.canonical_name).unwrap();
    assert_appendix_leaf(section);
    assert!(parse_appendix_reference_name("not an appendix reference representative").is_err());
}

#[test]
fn appendix_evidence_a_2() {
    let section = "A-2";
    assert_eq!(section, "A-2");
    let (kind, decisions) = appendix_rule_a_2().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = appendix_reference_rule_for_section(section).unwrap();
    let graph = appendix_reference_graph(section).unwrap();
    let _section_decision = appendix_reference_decision(section).unwrap();
    let _direct_named = name_appendix_reference_graph(&graph).unwrap();
    let _direct_parsed = parse_appendix_reference_name(rule.canonical_name).unwrap();
    assert_appendix_leaf(section);
    assert!(parse_appendix_reference_name("not an appendix reference representative").is_err());
}

#[test]
fn appendix_evidence_a_3() {
    let section = "A-3";
    assert_eq!(section, "A-3");
    let (kind, decisions) = appendix_rule_a_3().unwrap();
    assert!(format!("{:?}", kind).len() > 0);
    validate_decision_trace(&decisions).unwrap();
    let rule = appendix_reference_rule_for_section(section).unwrap();
    let graph = appendix_reference_graph(section).unwrap();
    let _section_decision = appendix_reference_decision(section).unwrap();
    let _direct_named = name_appendix_reference_graph(&graph).unwrap();
    let _direct_parsed = parse_appendix_reference_name(rule.canonical_name).unwrap();
    assert_appendix_leaf(section);
    assert!(parse_appendix_reference_name("not an appendix reference representative").is_err());
}
