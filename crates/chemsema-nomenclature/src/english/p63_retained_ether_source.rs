//! P-63.2.3 anisole retention and directly displayed substituted examples.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    rationale: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "anisole",
        "C1(=CC=CC=C1)OC",
        "retained anisole only for the unsubstituted ether",
    ),
    pin(
        "1-chloro-4-methoxybenzene",
        "ClC1=CC=C(C=C1)OC",
        "no substitution on anisole in a PIN",
    ),
    general(
        "4-chloroanisole",
        "ClC1=CC=C(C=C1)OC",
        "ring substitution on anisole admitted in general nomenclature",
    ),
    pin(
        "1-(chloromethyl)-4-methoxybenzene",
        "ClCC1=CC=C(C=C1)OC",
        "no substitution on anisole in a PIN",
    ),
    general(
        "4-(chloromethyl)anisole",
        "ClCC1=CC=C(C=C1)OC",
        "ring substitution on anisole admitted in general nomenclature",
    ),
    general(
        "4-methoxybenzyl chloride",
        "COC1=CC=C(CCl)C=C1",
        "benzyl functional-class alternative in general nomenclature",
    ),
    pin(
        "1,2-dimethoxybenzene",
        "COC1=C(C=CC=C1)OC",
        "no substitution on anisole in a PIN",
    ),
    general(
        "2-methoxyanisole",
        "COC1=C(C=CC=C1)OC",
        "ring substitution on anisole admitted in general nomenclature",
    ),
    pin(
        "1-(chloromethoxy)-4-nitrobenzene",
        "ClCOC1=CC=C(C=C1)[N+](=O)[O-]",
        "side-chain substitution expressed on methoxy for the PIN",
    ),
    general(
        "α-chloro-4-nitroanisole",
        "ClCOC1=CC=C(C=C1)[N+](=O)[O-]",
        "Greek-letter anisole side-chain substitution in general nomenclature",
    ),
    pin(
        "1,1′-[methylenebis(oxy)]dibenzene",
        "C(OC1=CC=CC=C1)OC1=CC=CC=C1",
        "multiplicative PIN instead of substitution on anisole",
    ),
    general(
        "α-phenoxyanisole",
        "O(C1=CC=CC=C1)COC1=CC=CC=C1",
        "Greek-letter anisole side-chain substitution in general nomenclature",
    ),
    pin(
        "1-(chloromethoxy)-2-methoxybenzene",
        "ClCOC1=C(C=CC=C1)OC",
        "both substituents cited on benzene for the PIN",
    ),
    general(
        "α-chloro-2-methoxyanisole",
        "ClCOC1=C(C=CC=C1)OC",
        "Greek-letter anisole side-chain substitution in general nomenclature",
    ),
    pin(
        "4-methoxy-1,1′-biphenyl",
        "COC1=CC=C(C=C1)C1=CC=CC=C1",
        "the biphenyl ring assembly is senior to a single benzene ring",
    ),
];

pub(crate) fn name_p63_2_3_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_2_3_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_2_3_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p63_2_3_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.2.3 explicitly excludes `{name}`"),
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
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.2.3 form"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_2_3_rejected_name(name: &str) -> bool {
    matches!(
        name,
        "2-(chloromethoxy)anisole" | "4-phenylanisole" | "1-methoxy-4-phenylbenzene"
    )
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
        "graph is outside the directly displayed P-63.2.3 {kind:?} set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.2.3 source graph for `{}` is invalid: {message}",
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
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-63.2.3".into(),
            source_section: "P-63.2.3".into(),
            summary: source.rationale.into(),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, rationale: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
        rationale,
    }
}

const fn general(name: &'static str, smiles: &'static str, rationale: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Systematic,
        rationale,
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
        rule_area: "P-63.2.3 retained ether names".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_anisole_source_name_uses_the_attributed_public_graph() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let graph = source_graph(source).unwrap();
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
    fn printed_not_names_are_hard_boundaries() {
        let engine = EnglishIupac2013Engine;
        for name in [
            "2-(chloromethoxy)anisole",
            "4-phenylanisole",
            "1-methoxy-4-phenylbenzene",
        ] {
            assert!(p63_2_3_rejected_name(name));
            assert!(matches!(
                engine.parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: None,
                }),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
