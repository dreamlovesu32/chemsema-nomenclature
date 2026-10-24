//! P-62.2.5 printed non-PIN alternatives to multiplicative amine names.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

// Authority: IUPAC Blue Book 2013, P-62.2.5.1-.2, printed pp. 517-518.
const GENERAL_NAMES: &[GeneralName] = &[
    general(
        "4-[(4-cyanophenyl)amino]benzonitrile",
        "4,4'-azanediyldibenzonitrile",
        "substitutive-amino",
    ),
    general(
        "4-(4-cyanoanilino)benzonitrile",
        "4,4'-azanediyldibenzonitrile",
        "retained-anilino-prefix",
    ),
    general(
        "N,N-bis(carboxymethyl)glycine",
        "2,2',2''-nitrilotriacetic acid",
        "substitutive-retained-parent",
    ),
    general(
        "N,N'-diethylmethanediamine",
        "N,N'-methylenediethanamine",
        "substitutive-methanediamine",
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

pub(crate) fn name_p62_2_5_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.2.5 general alternatives",
    ))
}

pub(crate) fn parse_p62_2_5_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.2.5 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    let canonical = name_p62_2_5_general(&graph)?;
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
            rule_id: "en.iupac2013.p-62.2.5".into(),
            source_section: "P-62.2.5".into(),
            summary: format!(
                "used the printed general construction `{}` instead of the multiplicative PIN `{}`",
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
        rule_area: "P-62.2.5 multiplicative amine general nomenclature".into(),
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
