//! P-63.4.1 directly displayed hydroperoxides (peroxols).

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

// P-63.4.1, PDF pp. 541-542: suffix `peroxol` is the preferred
// substitutive method. Functional-class `hydroperoxide` names are general
// alternatives. `hydroperoxy` remains the prefix when a senior group is
// cited as suffix.
const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "1,2,3,4-tetrahydronaphthalene-1-peroxol",
        "C1(CCCC2=CC=CC=C12)OO",
        "method (1), peroxol suffix",
    ),
    general(
        "1,2,3,4-tetrahydronaphthalen-1-yl hydroperoxide",
        "C1(CCCC2=CC=CC=C12)OO",
        "method (2), functional class",
    ),
    pin(
        "2-hydroperoxy-1-phenylethan-1-one",
        "OOCC(=O)C1=CC=CC=C1",
        "hydroperoxy prefix because ketone is the principal group",
    ),
    pin(
        "4-(dimethylamino)-2-methylbutan-2-peroxol",
        "CN(C)CCC(C)(C)OO",
        "method (1), peroxol suffix",
    ),
    general(
        "4-(dimethylamino)-2-methylbutan-2-yl hydroperoxide",
        "CN(C)CCC(C)(C)OO",
        "method (2), preferred substituent-group form",
    ),
    general(
        "3-(dimethylamino)-1,1-dimethylpropyl hydroperoxide",
        "CN(C)CCC(C)(C)OO",
        "method (2), alternative substituent-group form",
    ),
    pin(
        "pyrrolidine-1-peroxol",
        "N1(CCCC1)OO",
        "method (1), peroxol suffix on nitrogen",
    ),
    general(
        "pyrrolidin-1-yl hydroperoxide",
        "N1(CCCC1)OO",
        "method (2), functional class",
    ),
];

pub(crate) fn name_p63_4_1_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_4_1_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_4_1_source(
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
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.4.1 form"))?;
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
        "graph is outside the directly displayed P-63.4.1 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.4.1 source graph for `{}` is invalid: {message}",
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
            rule_id: "en.iupac2013.p-63.4.1".into(),
            source_section: "P-63.4.1".into(),
            summary: format!("applied the directly reviewed P-63.4.1 {}", source.method),
        }],
        warnings: Vec::new(),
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
        rule_area: "P-63.4.1 hydroperoxides (peroxols)".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_p63_4_1_name_uses_a_public_graph_route() {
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
    fn peroxy_and_hydroperoxy_are_not_rewritten_as_dioxy() {
        let generic = super::super::p63_chalcogen::parse_p63_3_chalcogen_peroxide_analogue_name(
            "(methylperoxy)ethane",
        )
        .unwrap();
        assert_eq!(generic.canonical_name, "(methylperoxy)ethane");
        assert!(!generic.canonical_name.contains("dioxy"));
        assert!(
            SOURCE_NAMES
                .iter()
                .any(|source| source.name.starts_with("2-hydroperoxy"))
        );
    }
}
