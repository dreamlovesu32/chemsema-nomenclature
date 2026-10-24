//! P-65.1.2.2.3 carboxy- and oxalo-derived substituent prefixes.

use crate::graph::{FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P651223PrefixParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourcePrefix {
    name: &'static str,
    hydrogenated_smiles: &'static str,
    method: &'static str,
}

const SOURCE_PREFIXES: &[SourcePrefix] = &[
    // P-65.1.2.2.3, PDF p. 574: —CH2-CH2-COOH.
    SourcePrefix {
        name: "2-carboxyethyl",
        hydrogenated_smiles: "CCC(=O)O",
        method: "preferred-carboxy-prefix",
    },
    // P-65.1.2.2.3, PDF p. 574: —CH2-CH2-CO-COOH.
    SourcePrefix {
        name: "3-carboxy-3-oxopropyl",
        hydrogenated_smiles: "CCC(=O)C(=O)O",
        method: "preferred-carboxy-and-oxo-prefixes",
    },
];

pub(crate) fn name_p65_1_2_2_3_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_PREFIXES {
        let candidate = source_graph(source)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported("graph is not a P-65.1.2.2.3 preferred prefix"))
}

pub(crate) fn parse_p65_1_2_2_3_prefix(name: &str) -> Result<P651223PrefixParse, NamingFailure> {
    let source = SOURCE_PREFIXES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a P-65.1.2.2.3 preferred prefix"))?;
    let graph = source_graph(source)?;
    let named = result(source);
    Ok(P651223PrefixParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn source_graph(source: &SourcePrefix) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles(source.hydrogenated_smiles).map_err(invalid)?;
    let mut degree = std::collections::HashMap::<String, usize>::new();
    for bond in &graph.bonds {
        *degree.entry(bond.atoms[0].clone()).or_default() += 1;
        *degree.entry(bond.atoms[1].clone()).or_default() += 1;
    }
    // P-65.1.2.2.3: both displayed groups are monovalent prefixes obtained
    // by removing H from the terminal alkyl carbon farthest from COOH.
    let attachment = graph
        .atoms
        .iter_mut()
        .find(|atom| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 3
                && degree.get(&atom.id).copied() == Some(1)
        })
        .ok_or_else(|| invalid("P-65.1.2.2.3 prefix lost its terminal attachment carbon"))?;
    attachment.implicit_hydrogens -= 1;
    attachment.radical = RadicalState::Doublet;
    let attachment_id = attachment.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: attachment_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn result(source: &SourcePrefix) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.1.2.2.3.{}", source.method),
            source_section: "P-65.1.2.2.3".into(),
            summary: "expressed a subordinate acid group by the preferred carboxy/oxo prefix route"
                .into(),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(message: impl ToString) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.to_string(),
        rule_area: "P-65.1.2.2.3 carboxy and oxalo prefixes".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn both_source_prefixes_reach_the_public_engine() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_PREFIXES {
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert_eq!(
                parsed
                    .graph
                    .free_valence_topology()
                    .expect("prefix topology")
                    .sites
                    .len(),
                1
            );
            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert_eq!(named.name, source.name);
        }
    }
}
