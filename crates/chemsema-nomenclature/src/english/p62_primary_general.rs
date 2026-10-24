//! P-62.2.1 printed general alternatives for primary amines.
//!
//! Method (1), the parent-hydride `amine` suffix, supplies the PIN.  Methods
//! (2) and (3), based on substituted `azane` and the pseudo parent hydride
//! `amine`, remain valid general nomenclature and must not be treated as the
//! explicitly excluded retained toluidine forms.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

const GENERAL_NAMES: &[GeneralName] = &[
    // P-62.2.1.1, printed PDF pp. 509-510: aniline is the retained PIN;
    // benzenamine spellings remain available in general nomenclature.
    general("benzenamine", "aniline", "systematic-benzenamine"),
    general(
        "N-methylbenzenamine",
        "N-methylaniline",
        "systematic-benzenamine",
    ),
    general(
        "4-chlorobenzenamine",
        "4-chloroaniline",
        "systematic-benzenamine",
    ),
    general(
        "4-methylbenzenamine",
        "4-methylaniline",
        "systematic-benzenamine",
    ),
    // P-62.2.1.2, printed PDF pp. 510-511: methods (2) and (3).
    general("methylazane", "methanamine", "substituted-azane"),
    general("methylamine", "methanamine", "pseudo-parent-amine"),
    general(
        "(2-methylpropyl)azane",
        "2-methylpropan-1-amine",
        "substituted-azane",
    ),
    general(
        "(2-methylpropyl)amine",
        "2-methylpropan-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(1-benzofuran-2-yl)azane",
        "1-benzofuran-2-amine",
        "substituted-azane",
    ),
    general(
        "(1-benzofuran-2-yl)amine",
        "1-benzofuran-2-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(quinolin-4-yl)azane",
        "quinolin-4-amine",
        "substituted-azane",
    ),
    general(
        "(quinolin-4-yl)amine",
        "quinolin-4-amine",
        "pseudo-parent-amine",
    ),
    general(
        "4-quinolylamine",
        "quinolin-4-amine",
        "legacy-substituent-amine",
    ),
    general(
        "(1H-inden-3-yl)azane",
        "1H-inden-3-amine",
        "substituted-azane",
    ),
    general(
        "(1H-inden-3-yl)amine",
        "1H-inden-3-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(1-thiacyclotridecan-3-yl)azane",
        "1-thiacyclotridecan-3-amine",
        "substituted-azane",
    ),
    general(
        "(1-thiacyclotridecan-3-yl)amine",
        "1-thiacyclotridecan-3-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(2,6-dithia-4,8-disiladecan-10-yl)azane",
        "2,6-dithia-4,8-disiladecan-10-amine",
        "substituted-azane",
    ),
    general(
        "(2,6-dithia-4,8-disiladecan-10-yl)amine",
        "2,6-dithia-4,8-disiladecan-10-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(2-methylcyclohexyl)azane",
        "2-methylcyclohexan-1-amine",
        "substituted-azane",
    ),
    general(
        "(2-methylcyclohexyl)amine",
        "2-methylcyclohexan-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(2-chloroethyl)azane",
        "2-chloroethan-1-amine",
        "substituted-azane",
    ),
    general(
        "(2-chloroethyl)amine",
        "2-chloroethan-1-amine",
        "pseudo-parent-amine",
    ),
    // P-62.2.1.3, printed PDF p. 511: amino groups attached to heteroatoms.
    general(
        "(piperidin-1-yl)azane",
        "piperidin-1-amine",
        "substituted-azane",
    ),
    general(
        "(piperidin-1-yl)amine",
        "piperidin-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(trimethylsilyl)azane",
        "1,1,1-trimethylsilanamine",
        "substituted-azane",
    ),
    general(
        "(trimethylsilyl)amine",
        "1,1,1-trimethylsilanamine",
        "pseudo-parent-amine",
    ),
];

const REJECTED_NAMES: &[&str] = &["p-toluidine"];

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

pub(crate) fn p62_2_1_rejected_general_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p62_2_1_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.2.1 general alternatives",
    ))
}

pub(crate) fn parse_p62_2_1_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p62_2_1_rejected_general_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-62.2.1.1.2 explicitly rejects `{name}`"),
        });
    }
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.2.1 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    let canonical = name_p62_2_1_general(&graph)?;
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
            rule_id: "en.iupac2013.p-62.2.1".into(),
            source_section: "P-62.2.1".into(),
            summary: format!(
                "used the printed general primary-amine construction `{}` instead of the method-(1) PIN `{}`",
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
        rule_area: "P-62.2.1 primary-amine general nomenclature".into(),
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
            let preferred = super::preferred_graph(source.preferred_name)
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
            assert_eq!(parsed.kind, NameKind::Systematic);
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
            validate_decision_trace(&named.decisions)
                .unwrap_or_else(|error| panic!("{} name decisions: {error}", source.name));
        }
    }

    #[test]
    fn only_the_printed_toluidine_form_is_rejected_here() {
        assert!(p62_2_1_rejected_general_name("p-toluidine"));
        assert!(!p62_2_1_rejected_general_name("4-methylbenzenamine"));
        assert!(parse_p62_2_1_general("p-toluidine").is_err());
    }
}
