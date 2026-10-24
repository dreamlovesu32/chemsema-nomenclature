//! P-62.6.1 printed azanium/ammonium and alternative aminium salt names.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

// P-62.6.1, printed pp. 523-524: method (1) supplies the PIN. Method (2)
// azanium names, method (3) ammonium names for quaternary salts, and the
// displayed alternative benzenaminium name remain general names.
const GENERAL_NAMES: &[GeneralName] = &[
    general(
        "ethylidene(methyl)azanium chloride",
        "N-methylethaniminium chloride",
        "method (2)",
    ),
    general(
        "ethylidene(phenyl)azanium bromide",
        "N-phenylethaniminium bromide",
        "method (2)",
    ),
];

pub(crate) fn name_p62_6_1_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.6.1 general alternatives",
    ))
}

pub(crate) fn parse_p62_6_1_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.6.1 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    Ok((graph, result(source)))
}

fn preferred_graph(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    super::p62_amine::parse_p62_6_1_source_special_name(name)
        .ok_or_else(|| invalid(format!("P-62.6.1 preferred graph `{name}` is unavailable")))
}

fn result(source: &GeneralName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.6.1.aminium-halide".into(),
            source_section: "P-62.6.1".into(),
            summary: format!(
                "used the printed {} salt name for the graph whose method (1) PIN is `{}`",
                source.method, source.preferred_name
            ),
        }],
        warnings: Vec::new(),
    }
}

const fn general(
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
) -> GeneralName {
    GeneralName {
        name,
        preferred_name,
        method,
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-62.6.1 amine and imine salt general nomenclature".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;

    #[test]
    fn every_general_salt_name_maps_to_the_preferred_salt_graph() {
        for source in GENERAL_NAMES {
            let (graph, parsed) = parse_p62_6_1_general(source.name).unwrap();
            validate_decision_trace(&parsed.decisions).unwrap();
            assert!(
                graph
                    .is_isomorphic_to(&preferred_graph(source.preferred_name).unwrap())
                    .unwrap()
            );
            let named = name_p62_6_1_general(&graph).unwrap();
            assert!(GENERAL_NAMES.iter().any(|candidate| {
                candidate.preferred_name == source.preferred_name && candidate.name == named.name
            }));
        }
    }
}
