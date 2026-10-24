//! P-62.3.1 printed general imine names and explicit preferred-name boundaries.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

// P-62.3.1.1, printed pp. 519-520: these complete names are not marked as
// excluded and remain usable in general nomenclature.
const GENERAL_NAMES: &[GeneralName] = &[
    general(
        "1,2-dihydronaphthalen-2-imine",
        "naphthalen-2(1H)-imine",
        "hydro-prefix-imine",
    ),
    general(
        "N,N'-dimethylnaphthalene-1,4-diimine",
        "N1,N4-dimethylnaphthalene-1,4-diimine",
        "unlocanted-nitrogen-general-form",
    ),
    general(
        "N,N'-dimethyl-1,4-dihydronaphthalene-1,4-diimine",
        "N1,N4-dimethylnaphthalene-1,4-diimine",
        "hydro-prefix-general-form",
    ),
];

// P-62.3.1.1 and P-62.3.1.4: bracketed excluded forms and the former retained
// carbodiimide compound name (now a class name only).
const REJECTED_NAMES: &[&str] = &[
    "N-ethylidenemethanamine",
    "N-ethylidene(methyl)amine",
    "N,N'-dimethyl-1,4-naphthoquinone diimine",
    "N,N'-(naphthalene-1,4-diylidene)bis(methanamine)",
    "N,N'-(naphthalene-1,4-diylidene)bis(methylamine)",
    "dimethyl(naphthalene-1,4-diylidene)bis(amine)",
    "5-imino-2-pyrrolidone",
    "p-benzoquinone monoimine",
    "dicyclohexylcarbodiimide",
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

pub(crate) fn p62_3_1_rejected_general_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p62_3_1_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.3.1 general alternatives",
    ))
}

pub(crate) fn parse_p62_3_1_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p62_3_1_rejected_general_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-62.3.1 explicitly excludes `{name}` as a compound name"),
        });
    }
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.3.1 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    let canonical = name_p62_3_1_general(&graph)?;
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
            rule_id: "en.iupac2013.p-62.3.1".into(),
            source_section: "P-62.3.1".into(),
            summary: format!(
                "used the printed general imine construction `{}` instead of the PIN `{}`",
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
        rule_area: "P-62.3.1 imine general nomenclature".into(),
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

    #[test]
    fn every_explicit_not_or_class_only_name_is_a_hard_boundary() {
        for name in REJECTED_NAMES {
            assert!(matches!(
                parse_p62_3_1_general(name),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
