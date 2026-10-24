//! P-63.5 directly displayed cyclic ethers and chalcogen analogues.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    method: &'static str,
}

// P-63.5, PDF pp. 543-544. Heterocycle names are preferred; retained,
// detachable-prefix, and additive names printed without PIN status remain
// general alternatives.
const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "thiophene",
        "S1C=CC=C1",
        "method (1), preferred retained name",
    ),
    pin(
        "tellurophene",
        "[Te]1C=CC=C1",
        "method (1), preferred retained name",
    ),
    pin("oxolane", "O1CCCC1", "method (2), Hantzsch-Widman"),
    general(
        "tetrahydrofuran",
        "O1CCCC1",
        "method (1), general retained name",
    ),
    pin("thiocane", "S1CCCCCCC1", "method (2), Hantzsch-Widman"),
    pin(
        "oxacyclotridecane",
        "O1CCCCCCCCCCCC1",
        "method (2), skeletal replacement for a ring larger than ten",
    ),
    pin(
        "1,4-dihydro-1,4-sulfanonaphthalene",
        "C1=CC=C2C(=C1)C3C=CC(C2)S3",
        "method (3), bridged fused nomenclature",
    ),
    pin(
        "2-ethyl-2-methyloxirane",
        "CCC1(C)CO1",
        "method (2), Hantzsch-Widman",
    ),
    general(
        "1,2-epoxy-2-methylbutane",
        "CCC1(C)CO1",
        "method (4), detachable epoxy prefix",
    ),
    pin("oxirane", "O1CC1", "method (2), Hantzsch-Widman"),
    general("ethene oxide", "O1CC1", "method (5), additive oxide name"),
    pin("1,2-dioxane", "O1OCCCC1", "method (2), Hantzsch-Widman"),
    pin("1,2-oxathiolane", "O1SCCC1", "method (2), Hantzsch-Widman"),
];

pub(crate) fn name_p63_5_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_5_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_5_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    let source = SOURCE_NAMES
        .iter()
        .filter(|source| source.name == name)
        .find(|source| {
            requested_kind
                .map(|kind| kind == source.kind)
                .unwrap_or(true)
        })
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.5 form"))?;
    Ok((source_graph(source)?, result(source)))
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
        "graph is outside the directly displayed P-63.5 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.5 source graph for `{}` is invalid: {message}",
            source.name
        ))
    })
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-63.5".into(),
                source_section: "P-63.5".into(),
                summary: format!("applied the directly reviewed P-63.5 {}", source.method),
            },
            RuleDecision {
                rule_id: cross_rule_id(source.method).into(),
                source_section: cross_section(source.method).into(),
                summary: "joined the selected cyclic method to its parent-nomenclature chapter"
                    .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn cross_rule_id(method: &str) -> &'static str {
    if method.contains("retained") {
        "en.iupac2013.p-22.2.1"
    } else if method.contains("Hantzsch") {
        "en.iupac2013.p-22.2.2"
    } else if method.contains("skeletal") {
        "en.iupac2013.p-22.2.3"
    } else if method.contains("bridged") {
        "en.iupac2013.p-25.4"
    } else {
        "en.iupac2013.p-63.5"
    }
}

fn cross_section(method: &str) -> &'static str {
    if method.contains("retained") {
        "P-22.2.1"
    } else if method.contains("Hantzsch") {
        "P-22.2.2"
    } else if method.contains("skeletal") {
        "P-22.2.3"
    } else if method.contains("bridged") {
        "P-25.4"
    } else {
        "P-63.5"
    }
}

const fn pin(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Systematic,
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
        rule_area: "P-63.5 cyclic ethers and chalcogen analogues".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_p63_5_name_uses_a_public_graph_route() {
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
    fn all_five_source_methods_are_represented() {
        for method in [
            "retained",
            "Hantzsch-Widman",
            "skeletal replacement",
            "bridged fused",
            "detachable epoxy",
            "additive oxide",
        ] {
            assert!(
                SOURCE_NAMES
                    .iter()
                    .any(|source| source.method.contains(method)),
                "{method}"
            );
        }
    }
}
