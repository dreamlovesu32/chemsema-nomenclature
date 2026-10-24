//! P-62.5 printed non-PIN oxide/chalcogen names and explicit exclusions.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

// P-62.5, printed pp. 522-523: unlabelled functional-class alternatives and
// method (3) zwitterion names remain descriptions of the displayed graphs.
const GENERAL_NAMES: &[GeneralName] = &[
    general(
        "(trimethyl)amine oxide",
        "N,N-dimethylmethanamine N-oxide",
        "functional-class alternative",
    ),
    general(
        "(trimethylazaniumyl)oxidanide",
        "N,N-dimethylmethanamine N-oxide",
        "method (3), P-74.2.1.2",
    ),
    general(
        "[chloro(methylidene)azaniumyl]oxidanide",
        "N-chloromethanimine N-oxide",
        "method (3), P-74.2.1.2",
    ),
    general(
        "3-(2-aminoethyl)-5-carbamoylbenzoic acid N3-oxide",
        "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide",
        "senior-acid alternative with a superscripted N locant",
    ),
    general(
        "{[2-(3-carbamoyl-5-carboxyphenyl)ethyl]azaniumyl}oxidanide",
        "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide",
        "method (3), P-74.2.1.2",
    ),
    general(
        "2-(oxidoazaniumyl)ethyl",
        "2-(oxo-λ5-azanyl)ethyl",
        "method (3), P-74.2.1.2",
    ),
    general(
        "2-{3-[(dimethylamino)methyl]phenyl}-N,N-dimethylethan-1-amine N1,N3-dioxide",
        "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
        "two-functional-class alternative",
    ),
    general(
        "2-(3-{[dimethyl(oxido)azaniumyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
        "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
        "method (3), P-74.2.1.2",
    ),
    general(
        "(triethyl)amine sulfide",
        "N,N-diethylethanamine N-sulfide",
        "functional-class alternative",
    ),
    general(
        "(triethylazaniumyl)sulfanide",
        "N,N-diethylethanamine N-sulfide",
        "method (3), P-74.2.1.2",
    ),
];

// P-62.5, printed p. 522: these three names are explicitly marked "not"
// because the N-oxide is the senior zwitterionic characteristic group.
const REJECTED_NAMES: &[&str] = &[
    "N1,N1,N3,N3,N5,N5-hexamethylpentane-1,3,5-triamine N3-oxide",
    "N1,N1,N3,N3,N5,N5-hexamethylpentane-1,3,5-triamine N1-oxide",
    "N1,N1,N5,N5-tetramethylpentane-1,5-diamine N1-oxide",
];

pub(crate) fn name_p62_5_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.5 general alternatives",
    ))
}

pub(crate) fn parse_p62_5_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p62_5_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-62.5 explicitly marks `{name}` as an excluded construction"),
        });
    }
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.5 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    Ok((graph, result(source)))
}

pub(crate) fn p62_5_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

fn preferred_graph(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    super::p62_amine::parse_p62_5_source_special_name(name).ok_or_else(|| {
        invalid(format!(
            "P-62.5 preferred source graph `{name}` is unavailable"
        ))
    })
}

fn result(source: &GeneralName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.5.amine-n-oxide".into(),
            source_section: "P-62.5".into(),
            summary: format!(
                "used the printed P-62.5 {} for the graph whose PIN is `{}`",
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
        rule_area: "P-62.5 oxide/chalcogen general nomenclature".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;

    #[test]
    fn every_printed_general_name_maps_to_an_actual_preferred_graph() {
        for source in GENERAL_NAMES {
            let (graph, parsed) = parse_p62_5_general(source.name).unwrap();
            assert_eq!(parsed.name, source.name);
            validate_decision_trace(&parsed.decisions).unwrap();
            assert!(
                graph
                    .is_isomorphic_to(&preferred_graph(source.preferred_name).unwrap())
                    .unwrap()
            );
            assert!(GENERAL_NAMES.iter().any(|candidate| {
                candidate.preferred_name == source.preferred_name
                    && name_p62_5_general(&graph).unwrap().name == candidate.name
            }));
        }
    }

    #[test]
    fn every_explicit_not_name_is_a_hard_boundary() {
        for name in REJECTED_NAMES {
            assert!(matches!(
                parse_p62_5_general(name),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
