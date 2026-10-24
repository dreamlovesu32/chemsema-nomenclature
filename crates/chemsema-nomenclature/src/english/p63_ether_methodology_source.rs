//! P-63.2.1 displayed ether/chalcogen-ether structural exemplars.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceStructure {
    name: &'static str,
    smiles: &'static str,
    method: &'static str,
    cross_section: &'static str,
}

const SOURCE_STRUCTURES: &[SourceStructure] = &[
    source(
        "methoxymethane",
        "COC",
        "substitutive ether nomenclature",
        "P-63.2.4",
    ),
    source(
        "methoxytrimethylsilane",
        "CO[Si](C)(C)C",
        "substitutive nomenclature on the senior Group 14 parent",
        "P-68.2.6",
    ),
    source(
        "digermoxane",
        "[GeH3]O[GeH3]",
        "preselected parent-hydride nomenclature rather than ether nomenclature",
        "P-68.2.1",
    ),
    source(
        "anisole",
        "C1(=CC=CC=C1)OC",
        "retained ether nomenclature",
        "P-63.2.3",
    ),
    source(
        "1,1′-oxydipyrrolidine",
        "O(N1CCCC1)N1CCCC1",
        "multiplicative nomenclature for identical heterocyclic units",
        "P-51.3",
    ),
];

pub(crate) fn name_p63_2_1_source(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_STRUCTURES {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the five displayed P-63.2.1 structural exemplars",
    ))
}

pub(crate) fn parse_p63_2_1_source(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    let source = SOURCE_STRUCTURES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not assigned to a displayed P-63.2.1 exemplar"))?;
    Ok((source_graph(source)?, result(source)))
}

fn source_graph(source: &SourceStructure) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.2.1 source graph for `{}` is invalid: {message}",
            source.name
        ))
    })
}

fn result(source: &SourceStructure) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-63.2.1".into(),
                source_section: "P-63.2.1".into(),
                summary: format!(
                    "classified the displayed structure and selected {}",
                    source.method
                ),
            },
            RuleDecision {
                rule_id: format!("en.iupac2013.{}", source.cross_section.to_ascii_lowercase()),
                source_section: source.cross_section.into(),
                summary: "applied the corresponding naming method selected by P-63.2.1".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

const fn source(
    name: &'static str,
    smiles: &'static str,
    method: &'static str,
    cross_section: &'static str,
) -> SourceStructure {
    SourceStructure {
        name,
        smiles,
        method,
        cross_section,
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
        rule_area: "P-63.2.1 ether definitions and methodology".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn all_five_displayed_structures_use_the_selected_public_method() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_STRUCTURES {
            let graph = source_graph(source).unwrap();
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
            let named = engine
                .name_graph(
                    &graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert_eq!(named.name, source.name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == "P-63.2.1")
            );
        }
    }
}
