//! P-62.2.4 retained and alternative complete names for polyamines.
//!
//! Preferred suffix, substitutive, skeletal-replacement, multiplicative, and
//! phane choices are handled by `p62_amine`.  This module preserves the
//! complete lower-priority names printed beside those choices and separates
//! them from the source's bracketed “not” forms.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

// Authority: IUPAC Blue Book 2013, P-62.2.4, printed pp. 514-517.
const GENERAL_NAMES: &[GeneralName] = &[
    general(
        "benzidine",
        "[1,1'-biphenyl]-4,4'-diamine",
        "retained-general-name",
    ),
    general(
        "3,3'-dimethylbenzidine",
        "3,3'-dimethyl[1,1'-biphenyl]-4,4'-diamine",
        "substituted-retained-general-name",
    ),
    general(
        "ethylenediamine",
        "ethane-1,2-diamine",
        "retained-general-name",
    ),
    general(
        "N1-(2-aminoethyl)-N2-{2-[(2-aminoethyl)amino]ethyl}ethane-1,2-diamine",
        "N1,N1'-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)",
        "substitutive-alternative",
    ),
    general(
        "N1,N2-bis{2-[(2-aminoethyl)amino]ethyl}ethane-1,2-diamine",
        "3,6,9,12-tetraazatetradecane-1,14-diamine",
        "substitutive-alternative",
    ),
    general(
        "N1,N1-bis(4-aminophenyl)-N4-{4-[(4-aminophenyl)amino]phenyl}benzene-1,4-diamine",
        "2-(4-aminophenyl)-2,4,6-triaza-1,7(1),3,5(1,4)-tetrabenzenaheptaphane-1^4,7^4-diamine",
        "preferred-substitutive-alternative-to-phane-pin",
    ),
    general(
        "N1-(4-aminophenyl)-N1,N1'-[azanediyldi(4,1-phenylene)]di(benzene-1,4-diamine)",
        "2-(4-aminophenyl)-2,4,6-triaza-1,7(1),3,5(1,4)-tetrabenzenaheptaphane-1^4,7^4-diamine",
        "multiplicative-general-name",
    ),
    general(
        "N4-[4-(4-aminoanilino)phenyl]-N1,N1-bis(4-aminophenyl)benzene-1,4-diamine",
        "2-(4-aminophenyl)-2,4,6-triaza-1,7(1),3,5(1,4)-tetrabenzenaheptaphane-1^4,7^4-diamine",
        "substitutive-alternative",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "N1,N1-dimethyl-2,2'-(methylazanediyl)di(ethan-1-amine)",
    "2,2'-azanediylbis[N-(2-aminoethyl)ethan-1-amine]",
    "N2-(aminomethyl)-N1-{2-[(2-aminoethyl)amino]ethyl}ethane-1,2-diamine",
    "N1-(2-aminoethyl)-N2-(aminomethyl)-2,2'-azanediyldi(ethan-1-amine)",
    "N1-(4-anilinophenyl)benzene-1,4-diamine",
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

pub(crate) fn p62_2_4_rejected_general_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p62_2_4_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.2.4 general alternatives",
    ))
}

pub(crate) fn parse_p62_2_4_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p62_2_4_rejected_general_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-62.2.4 explicitly rejects `{name}`"),
        });
    }
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.2.4 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    let canonical = name_p62_2_4_general(&graph)?;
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
            rule_id: "en.iupac2013.p-62.2.4".into(),
            source_section: "P-62.2.4".into(),
            summary: format!(
                "used the printed polyamine construction `{}` instead of the selected preferred name `{}`",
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
        rule_area: "P-62.2.4 polyamine general nomenclature".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_printed_general_complete_name_uses_the_public_systematic_route() {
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
                // P-12.1 and the public general-use request contract permit
                // the explicitly selected PIN as well as a printed alternative.
                named.name == source.preferred_name || GENERAL_NAMES.iter().any(|candidate| {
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
    fn every_explicit_not_complete_name_is_a_hard_boundary() {
        for name in REJECTED_NAMES {
            assert!(p62_2_4_rejected_general_name(name));
            assert!(matches!(
                parse_p62_2_4_general(name),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
