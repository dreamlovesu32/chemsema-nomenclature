//! P-62.2.3 printed general alternatives to preferred `amino` prefixes.
//!
//! The Blue Book selects `amino`, retained `anilino`, and group-name +
//! `amino` constructions for PINs.  It also explicitly prints `azanyl`,
//! nonretained `phenylamino`, and replacement-prefix alternatives for general
//! nomenclature.  Those complete names are valid inputs; they are not the
//! bracketed “not” forms.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

// Authority: IUPAC Blue Book 2013, P-62.2.3, printed pp. 513-514.
const GENERAL_NAMES: &[GeneralName] = &[
    general(
        "2-(azanylmethyl)propane-1,3-diamine",
        "2-(aminomethyl)propane-1,3-diamine",
        "azanyl-prefix",
    ),
    general(
        "3-amino-2-thioxo-1,3-thiazolidin-4-one",
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one",
        "replacement-prefix-alternative",
    ),
    general(
        "(disilylamino)acetic acid",
        "N,N-disilylglycine",
        "substituted-amino-prefix",
    ),
    general(
        "(disilylazanyl)acetic acid",
        "N,N-disilylglycine",
        "substituted-azanyl-prefix",
    ),
];

// P-62.2.3: retained only as source test data. Production interpretation
// of these former whole-name rows is now the typed organic prefix grammar.
#[cfg(test)]
const MAPPED_GENERAL_NAMES: &[GeneralName] = &[
    general(
        "3-[methyl(phenyl)amino]phenol",
        "3-(N-methylanilino)phenol",
        "substituted-amino-prefix",
    ),
    general(
        "3-azanylpropanoic acid",
        "3-aminopropanoic acid",
        "azanyl-prefix",
    ),
    general(
        "3-(phenylamino)benzoic acid",
        "3-anilinobenzoic acid",
        "nonretained-substituted-amino-prefix",
    ),
    general(
        "4,4-bis(methylazanyl)butanoic acid",
        "4,4-bis(methylamino)butanoic acid",
        "substituted-azanyl-prefix",
    ),
];

// P-62.2.3 prints this complete compound name in brackets after “not”.
const REJECTED_NAMES: &[&str] = &["(disilazan-2-yl)acetic acid"];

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

pub(crate) fn p62_2_3_rejected_general_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p62_2_3_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.2.3 general alternatives",
    ))
}

pub(crate) fn parse_p62_2_3_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p62_2_3_rejected_general_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-62.2.3 explicitly rejects `{name}`"),
        });
    }
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.2.3 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    let canonical = name_p62_2_3_general(&graph)?;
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
            rule_id: "en.iupac2013.p-62.2.3".into(),
            source_section: "P-62.2.3".into(),
            summary: format!(
                "used the printed general prefix construction `{}` instead of the preferred name `{}`",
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
        rule_area: "P-62.2.3 amino-prefix general nomenclature".into(),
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
        for source in GENERAL_NAMES.iter().chain(MAPPED_GENERAL_NAMES) {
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
            let migrated = MAPPED_GENERAL_NAMES.iter().any(|s| s.name == source.name);
            if migrated {
                // P-12.2/P-62.2.3: General supplied status does not relabel
                // the canonical PIN; test these two independent properties.
                let a = crate::analyze_name(
                    &NameInput {
                        name: source.name.into(),
                        language: NamingLanguage::English,
                        kind: Some(NameKind::Systematic),
                    },
                    &crate::NameAnalysisOptions::default(),
                )
                .unwrap();
                assert_eq!(
                    a.supplied.designation,
                    Some(super::super::general::NameDesignation::GeneralSystematic)
                );
                assert!(a.input_requirement.is_ok());
            } else {
                assert_eq!(parsed.kind, NameKind::Systematic);
            }
            validate_decision_trace(&parsed.decisions)
                .unwrap_or_else(|error| panic!("{} decisions: {error}", source.name));

            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Systematic,
                    },
                )
                .unwrap_or_else(|error| panic!("{} public name: {error:?}", source.name));
            assert!(
                (migrated && named.name == source.preferred_name)
                    || GENERAL_NAMES
                        .iter()
                        .chain(MAPPED_GENERAL_NAMES)
                        .any(|candidate| {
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
    fn explicit_not_name_is_a_hard_boundary() {
        let error = parse_p62_2_3_general("(disilazan-2-yl)acetic acid").unwrap_err();
        assert!(matches!(error, NamingFailure::InvalidInput { .. }));
    }
}
