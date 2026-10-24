//! P-62.2.6 printed general names for unsaturated and hydro-modified amines.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

// Authority: IUPAC Blue Book 2013, P-62.2.6.2, printed pp. 518-519.
const GENERAL_NAMES: &[GeneralName] = &[
    general(
        "(prop-2-en-1-yl)azane",
        "prop-2-en-1-amine",
        "substituted-azane",
    ),
    general("allylamine", "prop-2-en-1-amine", "traditional-name"),
    general(
        "(1,2,3,4-tetrahydronaphthalen-1-yl)azane",
        "1,2,3,4-tetrahydronaphthalen-1-amine",
        "substituted-azane",
    ),
    general(
        "(1,2,3,4-tetrahydronaphthalen-1-yl)amine",
        "1,2,3,4-tetrahydronaphthalen-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(5,6,7,8-tetrahydronaphthalen-2-yl)azane",
        "5,6,7,8-tetrahydronaphthalen-2-amine",
        "substituted-azane",
    ),
    general(
        "(5,6,7,8-tetrahydronaphthalen-2-yl)amine",
        "5,6,7,8-tetrahydronaphthalen-2-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(naphthalen-4a(2H)-yl)azane",
        "naphthalen-4a(2H)-amine",
        "substituted-azane",
    ),
    general(
        "(naphthalen-4a(2H)-yl)amine",
        "naphthalen-4a(2H)-amine",
        "pseudo-parent-amine",
    ),
    general(
        "2,4a-dihydronaphthalene-2,4a-bis(azane)",
        "naphthalene-2,4a(2H)-diamine",
        "multiplicative-azane",
    ),
    general(
        "2,4a-dihydronaphthalene-2,4a-diamine",
        "naphthalene-2,4a(2H)-diamine",
        "hydro-prefix-diamine",
    ),
    general(
        "naphthalene-2,4a(2H)-bis(azane)",
        "naphthalene-2,4a(2H)-diamine",
        "indicated-hydrogen-bis-azane",
    ),
];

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

pub(crate) fn name_p62_2_6_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.2.6 general alternatives",
    ))
}

pub(crate) fn parse_p62_2_6_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.2.6 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    let canonical = name_p62_2_6_general(&graph)?;
    Ok((graph, canonical))
}

fn preferred_graph(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    super::parse_p62_amine(name).map(|parsed| parsed.graph)
}

fn result(source: &GeneralName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.6".into(),
            source_section: "P-62.2.6".into(),
            summary: format!(
                "used the printed general unsaturated-amine construction `{}` instead of the preferred name `{}`",
                source.method, source.preferred_name
            ),
        }],
        warnings: Vec::new(),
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
        rule_area: "P-62.2.6 unsaturated amine general nomenclature".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_printed_general_name_uses_the_public_systematic_route() {
        let engine = EnglishIupac2013Engine;
        for source in GENERAL_NAMES {
            let preferred = preferred_graph(source.preferred_name)
                .unwrap_or_else(|error| panic!("{} preferred graph: {error:?}", source.name));
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Systematic),
                })
                .unwrap_or_else(|error| panic!("{} public parse: {error:?}", source.name));
            assert!(
                preferred.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
            validate_decision_trace(&parsed.decisions)
                .unwrap_or_else(|error| panic!("{} decisions: {error}", source.name));
            let named = engine
                .name_graph(
                    &preferred,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Systematic,
                    },
                )
                .unwrap_or_else(|error| panic!("{} systematic name: {error:?}", source.name));
            assert!(
                GENERAL_NAMES.iter().any(|candidate| {
                    candidate.preferred_name == source.preferred_name
                        && candidate.name == named.name
                }),
                "{} canonicalized to an unprinted alternative {}",
                source.name,
                named.name
            );
        }
    }
}
