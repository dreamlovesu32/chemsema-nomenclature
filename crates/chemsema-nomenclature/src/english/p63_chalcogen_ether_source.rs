//! P-63.2.5 directly displayed sulfide, selenide, and telluride names.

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

const SOURCE_NAMES: &[SourceName] = &[
    pin("(methylsulfanyl)methane", "CSC", "method (1), substitutive"),
    general(
        "(methylthio)methane",
        "CSC",
        "method (1), general additive-prefix alternative",
    ),
    general("dimethyl sulfide", "CSC", "method (2), functional class"),
    pin(
        "1,1′-sulfanediyldibenzene",
        "S(C1=CC=CC=C1)C1=CC=CC=C1",
        "method (3), multiplicative",
    ),
    general(
        "(phenylsulfanyl)benzene",
        "C1(=CC=CC=C1)SC1=CC=CC=C1",
        "method (1), substitutive alternative",
    ),
    general(
        "(phenylthio)benzene",
        "C1(=CC=CC=C1)SC1=CC=CC=C1",
        "method (1), general additive-prefix alternative",
    ),
    general(
        "diphenyl sulfide",
        "C1(=CC=CC=C1)SC1=CC=CC=C1",
        "method (2), functional class",
    ),
    pin(
        "4-(phenylsulfanyl)piperidine",
        "C1(=CC=CC=C1)SC1CCNCC1",
        "method (1), substitutive",
    ),
    general(
        "4-(phenylthio)piperidine",
        "C1(=CC=CC=C1)SC1CCNCC1",
        "method (1), general additive-prefix alternative",
    ),
    general(
        "phenyl piperidin-4-yl sulfide",
        "N1CCC(CC1)SC1=CC=CC=C1",
        "method (2), functional class",
    ),
    pin(
        "(cyclopentylselanyl)benzene",
        "C1(CCCC1)[Se]C1=CC=CC=C1",
        "method (1), substitutive",
    ),
    general(
        "(cyclopentylseleno)benzene",
        "C1(CCCC1)[Se]C1=CC=CC=C1",
        "method (1), general additive-prefix alternative",
    ),
    general(
        "cyclopentyl phenyl selenide",
        "C1(=CC=CC=C1)[Se]C1CCCC1",
        "method (2), functional class",
    ),
    pin(
        "[(penta-1,4-dien-3-yl)sulfanyl]cyclobutane",
        "C=CC(C=C)SC1CCC1",
        "method (1), ring parent selected over chain",
    ),
    general(
        "[(penta-1,4-dien-3-yl)thio]cyclobutane",
        "C=CC(C=C)SC1CCC1",
        "method (1), general additive-prefix alternative",
    ),
    general(
        "cyclobutyl penta-1,4-dien-3-yl sulfide",
        "C=CC(C=C)SC1CCC1",
        "method (2), functional class",
    ),
    general(
        "cyclobutyl 1-ethenylprop-2-en-1-yl sulfide",
        "C(=C)C(C=C)SC1CCC1",
        "method (2), alternative substituent-group name",
    ),
    pin(
        "8-methyl-2,4,6,9,11-pentathiadodecane",
        "CC(CSCSCSC)SCSC",
        "method (4), skeletal replacement",
    ),
    general(
        "2-{[(methylsulfanyl)methyl]sulfanyl}-1-[({[(methylsulfanyl)methyl]sulfanyl}methyl)sulfanyl]propane",
        "CSCSC(CSCSCSC)C",
        "method (1), substitutive alternative",
    ),
    general(
        "2-{[(methylthio)methyl]thio}-1-[({[(methylthio)methyl]thio}methyl)thio]propane",
        "CSCSC(CSCSCSC)C",
        "method (1), general additive-prefix alternative",
    ),
    pin(
        "1-[(propan-2-yl)selanyl]-2-(propylselanyl)propane",
        "CC(C)[Se]CC(C)[Se]CCC",
        "method (1), substitutive",
    ),
    general(
        "1-[(propan-2-yl)seleno]-2-(propylseleno)propane",
        "CC(C)[Se]CC(C)[Se]CCC",
        "method (1), general additive-prefix alternative",
    ),
    special_pin(
        "2-oxa-4-thia-6-selena-1,7(1),3,5(1,3)-tetrabenzenaheptaphane",
        SourceGraph::MixedChalcogenPhane,
        "method (5), phane nomenclature",
    ),
    special_general(
        "1-phenoxy-3-{[3-(phenylselanyl)phenyl]sulfanyl}benzene",
        SourceGraph::MixedChalcogenPhane,
        "method (1), alphabetically ordered substitutive alternative",
    ),
    pin(
        "(methylsulfanyl)benzene",
        "CSC1=CC=CC=C1",
        "method (1), substitutive",
    ),
    pin(
        "1-chloro-4-[(chloromethyl)selanyl]benzene",
        "ClC1=CC=C(C=C1)[Se]CCl",
        "method (1), substitutive",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "1,1′-thiodibenzene",
    "2,5-dimethyl-3,6-diselenanonane",
    "1-[(3-phenoxyphenyl)sulfanyl]-3-(phenylselanyl)benzene",
    "thioanisole",
    "α,4-dichloroselenoanisole",
    "thiooxide",
];

pub(crate) fn name_p63_2_5_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_2_5_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_2_5_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p63_2_5_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.2.5 explicitly excludes `{name}`"),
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
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.2.5 form"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_2_5_rejected_name(name: &str) -> bool {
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
        "graph is outside the directly displayed P-63.2.5 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    match source.graph {
        SourceGraph::Smiles(smiles) => crate::smiles::parse_smiles(smiles).map_err(|message| {
            invalid(format!(
                "P-63.2.5 source graph for `{}` is invalid: {message}",
                source.name
            ))
        }),
        SourceGraph::MixedChalcogenPhane => super::p26_phanes::parse_p26_phane_parent(
            "2-oxa-4-thia-6-selena-1,7(1),3,5(1,3)-tetrabenzenaheptaphane",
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
            rule_id: "en.iupac2013.p-63.2.5".into(),
            source_section: "P-63.2.5".into(),
            summary: format!("applied the directly reviewed P-63.2.5 {}", source.method),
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

const fn special_general(
    name: &'static str,
    graph: SourceGraph,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        graph,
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
        rule_area: "P-63.2.5 chalcogen analogues of ethers".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_chalcogen_ether_name_uses_a_public_graph_route() {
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
    fn source_marked_not_names_are_hard_boundaries() {
        let engine = EnglishIupac2013Engine;
        for name in REJECTED_NAMES {
            assert!(p63_2_5_rejected_name(name));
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
