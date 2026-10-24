//! P-63.3.2 directly displayed mixed-chalcogen peroxide analogues.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    graph: SourceGraph,
    kind: NameKind,
    method: &'static str,
}

#[derive(Clone, Copy)]
enum SourceGraph {
    Smiles(&'static str),
    MixedChalcogenPhane,
}

// P-63.3.2, PDF pp. 540-541: methods (1) and (3) give PINs. Method (2)
// functional-class names are retained as general alternatives.
const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "(methylsulfanyl)oxyethane",
        "CSOCC",
        "method (1), compound substituent prefix",
    ),
    general(
        "O-ethyl S-methyl thioperoxide",
        "CSOCC",
        "method (2), functional class with element locants",
    ),
    pin(
        "(methoxysulfanyl)cyclohexane",
        "COSC1CCCCC1",
        "method (1), compulsory sulfanyl compound prefix",
    ),
    general(
        "S-cyclohexyl O-methyl thioperoxide",
        "COSC1CCCCC1",
        "method (2), functional class with element locants",
    ),
    pin(
        "[(phenylselanyl)tellanyl]benzene",
        "C1=CC=C(C=C1)[Se][Te]C2=CC=CC=C2",
        "method (1), alphabetically selected compound prefix",
    ),
    general(
        "diphenyl selenotelluroperoxide",
        "C1=CC=C(C=C1)[Se][Te]C2=CC=CC=C2",
        "method (2), alphabetically ordered mixed class name",
    ),
    pin(
        "2,4,5,8-tetrathia-11-selenadodecane",
        "CSCSSCCSCC[Se]C",
        "method (3), skeletal replacement",
    ),
    special_pin(
        "2,4,5-trithia-7-tellura-1,8(1),3,6(1,3)-tetrabenzenaoctaphane",
        SourceGraph::MixedChalcogenPhane,
        "method (3), phane nomenclature",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "ethyl methanesulfenate",
    "methyl cyclohexanesulfenate",
    "[(phenyltellanyl)selanyl]benzene",
    "diphenyl telluroselenoperoxide",
    "phenyl benzenetelluroselenate",
    "(methylsulfanyl)methyl 2-{[2-(methylselanyl)ethyl]sulfanyl}ethanesulfenothioate",
    "3-(phenylsulfanyl)phenyl 3-(phenyltellanyl)benzenesulfenothioate",
];

pub(crate) fn name_p63_3_2_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_3_2_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_3_2_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p63_3_2_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.3.2 explicitly excludes `{name}`"),
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .filter(|source| source.name == name)
        .find(|source| {
            requested_kind
                .map(|kind| kind == source.kind)
                .unwrap_or(true)
        })
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.3.2 form"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_3_2_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "graph is outside the directly displayed P-63.3.2 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    match source.graph {
        SourceGraph::Smiles(smiles) => crate::smiles::parse_smiles(smiles).map_err(|message| {
            invalid(format!(
                "P-63.3.2 source graph for `{}` is invalid: {message}",
                source.name
            ))
        }),
        SourceGraph::MixedChalcogenPhane => super::p26_phanes::parse_p26_phane_parent(
            "2,4,5-trithia-7-tellura-1,8(1),3,6(1,3)-tetrabenzenaoctaphane",
        )
        .map(|parsed| parsed.graph),
    }
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-63.3.2".into(),
            source_section: "P-63.3.2".into(),
            summary: format!("applied the directly reviewed P-63.3.2 {}", source.method),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph: SourceGraph::Smiles(smiles),
        kind: NameKind::Preferred,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph: SourceGraph::Smiles(smiles),
        kind: NameKind::Systematic,
        method,
    }
}

const fn special_pin(name: &'static str, graph: SourceGraph, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph,
        kind: NameKind::Preferred,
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
        rule_area: "P-63.3.2 mixed chalcogen analogues of peroxides".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_p63_3_2_name_uses_a_public_graph_route() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let graph = source_graph(source)
                .unwrap_or_else(|error| panic!("{} graph: {error:?}", source.name));
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(
                graph.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
            let named = engine
                .name_graph(
                    &graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert!(SOURCE_NAMES.iter().any(|candidate| {
                candidate.kind == source.kind
                    && candidate.name == named.name
                    && source_graph(candidate)
                        .unwrap()
                        .is_isomorphic_to(&graph)
                        .unwrap()
            }));
        }
    }

    #[test]
    fn every_source_marked_not_name_is_a_hard_boundary() {
        let engine = EnglishIupac2013Engine;
        for name in REJECTED_NAMES {
            assert!(p63_3_2_rejected_name(name));
            assert!(matches!(
                engine.parse_name(&NameInput {
                    name: (*name).into(),
                    language: NamingLanguage::English,
                    kind: None,
                }),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
