//! P-63.2.4 directly displayed systematic ether names across methods (1)-(5).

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
    TetrabenzenaHeptaphane,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin("methoxymethane", "COC", "method (1), substitutive"),
    general("dimethyl ether", "COC", "method (2), functional class"),
    pin("methoxyethane", "COCC", "method (1), substitutive"),
    general("ethyl methyl ether", "COCC", "method (2), functional class"),
    pin(
        "anisole",
        "C1(=CC=CC=C1)OC",
        "retained name selected under P-63.2.3",
    ),
    general(
        "methoxybenzene",
        "C1(=CC=CC=C1)OC",
        "method (1) systematic alternative",
    ),
    general(
        "methyl phenyl ether",
        "C1(=CC=CC=C1)OC",
        "method (2), functional class",
    ),
    pin(
        "2-methoxynaphthalene",
        "COC1=CC2=CC=CC=C2C=C1",
        "method (1), substitutive",
    ),
    general(
        "methyl naphthalen-2-yl ether",
        "C1=C(C=CC2=CC=CC=C12)OC",
        "method (2), systematic functional class",
    ),
    general(
        "methyl 2-naphthyl ether",
        "C1=C(C=CC2=CC=CC=C12)OC",
        "method (2), retained substituent-group alternative",
    ),
    pin(
        "1-chloro-2-ethoxyethane",
        "ClCCOCC",
        "method (1), substitutive",
    ),
    general(
        "2-chloroethyl ethyl ether",
        "C(C)OCCCl",
        "method (2), functional class",
    ),
    pin("1,2-dimethoxyethane", "COCCOC", "method (1), substitutive"),
    general(
        "ethane-1,2-diyl dimethyl ether",
        "COCCOC",
        "method (2), functional class",
    ),
    pin(
        "1-methoxy-2-(2-methoxyethoxy)ethane",
        "COCCOCCOC",
        "method (1), substitutive",
    ),
    pin(
        "2,5,8,11-tetraoxadodecane",
        "COCCOCCOCCOC",
        "method (4), skeletal replacement",
    ),
    general(
        "1-methoxy-2-[2-(2-methoxyethoxy)ethoxy]ethane",
        "COCCOCCOCCOC",
        "method (1) alternative to skeletal replacement",
    ),
    pin(
        "(cyclohexyloxy)benzene",
        "C1(CCCCC1)OC1=CC=CC=C1",
        "method (1), senior ring selected as parent",
    ),
    general(
        "cyclohexyl phenyl ether",
        "C1(=CC=CC=C1)OC1CCCCC1",
        "method (2), functional class",
    ),
    pin(
        "2-phenoxy-1,1′-biphenyl",
        "O(C1=CC=CC=C1)C1=C(C=CC=C1)C1=CC=CC=C1",
        "method (1), senior ring assembly selected as parent",
    ),
    general(
        "biphenyl-2-yl phenyl ether",
        "C1(=CC=CC=C1)OC=1C(=CC=CC1)C1=CC=CC=C1",
        "method (2), functional class",
    ),
    pin(
        "2-[(pyridin-3-yl)oxy]pyrazine",
        "N1=CC(=CC=C1)OC1=NC=CN=C1",
        "method (1), senior heterocycle selected as parent",
    ),
    general(
        "pyrazin-2-yl 3-pyridyl ether",
        "N1=CC(=CC=C1)OC1=NC=CN=C1",
        "method (2), functional class",
    ),
    pin(
        "1,1′-oxydibenzene",
        "O(C1=CC=CC=C1)C1=CC=CC=C1",
        "method (3), multiplicative",
    ),
    general(
        "phenoxybenzene",
        "O(C1=CC=CC=C1)C1=CC=CC=C1",
        "method (1), substitutive alternative",
    ),
    general(
        "diphenyl ether",
        "C1(=CC=CC=C1)OC1=CC=CC=C1",
        "method (2), functional class",
    ),
    pin(
        "1-chloro-2-(4-chlorophenoxy)benzene",
        "ClC1=C(C=CC=C1)OC1=CC=C(C=C1)Cl",
        "method (1), substitutive",
    ),
    general(
        "2,4′-dichloro-1,1′-oxydibenzene",
        "ClC1=C(C=CC=C1)OC1=CC=C(C=C1)Cl",
        "method (3), multiplicative alternative",
    ),
    general(
        "2-chlorophenyl 4-chlorophenyl ether",
        "ClC1=CC=C(C=C1)OC1=C(C=CC=C1)Cl",
        "method (2), functional class",
    ),
    special_pin(
        "2,4,6-trioxa-1,7(1),3,5(1,3)-tetrabenzenaheptaphane",
        SourceGraph::TetrabenzenaHeptaphane,
        "method (5), phane nomenclature",
    ),
    special_general(
        "1,1′-oxybis(3-phenoxybenzene)",
        SourceGraph::TetrabenzenaHeptaphane,
        "method (3), multiplicative alternative",
    ),
];

pub(crate) fn name_p63_2_4_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_2_4_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_2_4_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p63_2_4_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.2.4 does not recommend the oxide class name `{name}`"),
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
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.2.4 ether name"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_2_4_rejected_name(name: &str) -> bool {
    name == "2-chloroethyl ethyl oxide"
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
        "graph is outside the directly displayed P-63.2.4 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    match source.graph {
        SourceGraph::Smiles(smiles) => crate::smiles::parse_smiles(smiles).map_err(|message| {
            invalid(format!(
                "P-63.2.4 source graph for `{}` is invalid: {message}",
                source.name
            ))
        }),
        SourceGraph::TetrabenzenaHeptaphane => super::p26_phanes::parse_p26_phane_parent(
            "2,4,6-trioxa-1,7(1),3,5(1,3)-tetrabenzenaheptaphane",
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
            rule_id: "en.iupac2013.p-63.2.4".into(),
            source_section: "P-63.2.4".into(),
            summary: format!("applied the directly reviewed P-63.2.4 {}", source.method),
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
        rule_area: "P-63.2.4 systematic names of ethers".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn all_five_methods_and_every_displayed_name_use_public_graph_routes() {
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
    fn oxide_functional_class_name_is_a_hard_boundary() {
        let engine = EnglishIupac2013Engine;
        assert!(p63_2_4_rejected_name("2-chloroethyl ethyl oxide"));
        assert!(matches!(
            engine.parse_name(&NameInput {
                name: "2-chloroethyl ethyl oxide".into(),
                language: NamingLanguage::English,
                kind: None,
            }),
            Err(NamingFailure::InvalidInput { .. })
        ));
    }
}
