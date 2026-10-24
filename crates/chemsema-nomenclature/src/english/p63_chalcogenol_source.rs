//! P-63.1.5 directly displayed sulfur, selenium, and tellurium hydroxy analogues.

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

const SOURCE_NAMES: &[SourceName] = &[
    pin("propane-2-thiol", "CC(C)S", "thiol suffix"),
    pin("ethaneselenol", "C(C)[SeH]", "selenol suffix"),
    pin("butane-1,4-dithiol", "C(CCCS)S", "multiplied thiol suffix"),
    pin("benzenethiol", "C1(=CC=CC=C1)S", "thiol suffix"),
    pin(
        "4,5-dihydro-1,3-thiazole-2-thiol",
        "S1C(=NCC1)S",
        "thiol suffix on a retained heterocyclic parent",
    ),
    pin(
        "3-sulfanylpropanoic acid",
        "SCCC(=O)O",
        "sulfanyl prefix below a senior acid suffix",
    ),
    pin(
        "2,2′-sulfanediyldi(cyclopentane-1-thiol)",
        "S(C1C(CCC1)S)C1C(CCC1)S",
        "multiplicative divalent-prefix construction",
    ),
    pin(
        "3-[(4-sulfanylphenyl)disulfanyl]benzene-1-thiol",
        "SC1=CC=C(C=C1)SSC=1C=C(C=CC1)S",
        "substitutive disulfanyl construction",
    ),
    general(
        "3,4′-disulfanediyldi(benzene-1-thiol)",
        "S(SC1=CC=C(C=C1)S)C=1C=C(C=CC1)S",
        "multiplicative general alternative",
    ),
    pin(
        "2,2′-sulfanediyldiphenol",
        "S(C1=C(C=CC=C1)O)C1=C(C=CC=C1)O",
        "multiplicative name selected over simple substitution",
    ),
    general(
        "2-[(2-hydroxyphenyl)sulfanyl]phenol",
        "OC1=C(C=CC=C1)SC1=C(C=CC=C1)O",
        "simple-substitution general alternative",
    ),
    pin(
        "2-sulfanylphenol",
        "SC1=C(C=CC=C1)O",
        "O-before-S seniority with phenol as parent",
    ),
    pin(
        "5-(1-hydroxy-2-sulfanylethyl)-2-sulfanylcyclohexan-1-ol",
        "OC(CS)C1CCC(C(C1)O)S",
        "ring-parent choice and O-before-S seniority",
    ),
    general(
        "1-(3-hydroxy-4-sulfanylcyclohexyl)-2-sulfanylethan-1-ol",
        "OC1CC(CCC1S)C(CS)O",
        "chain-parent general alternative",
    ),
    pin(
        "3,4-bis(sulfanyl)butanoic acid",
        "SC(CC(=O)O)CS",
        "sulfanyl prefixes below a senior acid suffix",
    ),
];

pub(crate) fn name_p63_1_5_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_1_5_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_1_5_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p63_1_5_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.1.5 excludes the obsolete or functional-class form `{name}`"),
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
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.1.5 source name"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_1_5_rejected_name(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    name == "thiophenol"
        || lower.contains("mercapto")
        || lower.contains("hydroseleno")
        || lower.contains("mercaptan")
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
        "graph is outside the directly displayed P-63.1.5 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.1.5 source graph for `{}` is invalid: {message}",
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
            rule_id: "en.iupac2013.p-63.1.5".into(),
            source_section: "P-63.1.5".into(),
            summary: format!("applied the directly reviewed P-63.1.5 {}", source.method),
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
        rule_area: "P-63.1.5 chalcogen analogues of hydroxy compounds".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn all_displayed_names_use_actual_graphs_and_public_routes() {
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
            assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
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
    fn obsolete_and_functional_class_terms_are_rejected() {
        let engine = EnglishIupac2013Engine;
        for name in ["thiophenol", "2-mercaptophenol", "ethyl mercaptan"] {
            assert!(p63_1_5_rejected_name(name));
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
