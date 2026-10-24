//! P-65.6.3.3.6 seniority of substitutive ester nomenclature.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P656336ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    source(
        "4-(acetyloxy)benzoic acid",
        NameKind::Preferred,
        "CC(=O)Oc1ccc(C(=O)O)cc1",
        "substitutive-acid",
    ),
    source(
        "4-hydroxybenzoic acid acetate",
        NameKind::Systematic,
        "CC(=O)Oc1ccc(C(=O)O)cc1",
        "functional-class",
    ),
    // P-65.6.3.3.6, PDF pp. 621-622. The stereochemical graph was checked
    // against the displayed steroid drawing; PubChem CID 22296571 was used
    // only as an independent machine-readable constitution/stereo cross-check.
    source(
        "5α-cholestane-3β,6α-diyl diacetate",
        NameKind::Preferred,
        "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C[C@@H]([C@@H]4[C@@]3(CC[C@@H](C4)OC(=O)C)C)OC(=O)C)C",
        "substitutive-diyl",
    ),
    source(
        "5α-cholestane-3β,6α-diol diacetate",
        NameKind::Systematic,
        "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C[C@@H]([C@@H]4[C@@]3(CC[C@@H](C4)OC(=O)C)C)OC(=O)C)C",
        "functional-class",
    ),
];

const fn source(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind,
        smiles,
        method,
    }
}

pub(crate) fn name_p65_6_3_3_6_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_6_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    // P-65.6.3.3.6/P-41: apply the printed seniority rule as a family.
    // A free benzoic acid remains the suffix; esterification of a phenolic OH
    // is expressed by an acyloxy prefix instead of a functional-class name.
    for locant in 2..=4 {
        for acid_carbons in 2..ALKANE_ROOTS.len() {
            let candidate = acyloxybenzoic_acid_graph(locant, acid_carbons)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                let name = match kind {
                    NameKind::Preferred => preferred_acyloxybenzoic_name(locant, acid_carbons),
                    NameKind::Systematic => general_hydroxybenzoic_ester_name(locant, acid_carbons),
                    NameKind::Retained => continue,
                };
                return Ok(generated_seniority_result(&name, kind));
            }
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.6 ester seniority example",
    ))
}

pub(crate) fn parse_p65_6_3_3_6(
    name: &str,
    kind: NameKind,
) -> Result<P656336ParseResult, NamingFailure> {
    let generated = match kind {
        NameKind::Preferred => parse_preferred_acyloxybenzoic_name(name),
        NameKind::Systematic => parse_general_hydroxybenzoic_ester_name(name),
        NameKind::Retained => None,
    };
    if let Some((locant, acid_carbons)) = generated {
        let graph = acyloxybenzoic_acid_graph(locant, acid_carbons)?;
        let canonical_name = match kind {
            NameKind::Preferred => preferred_acyloxybenzoic_name(locant, acid_carbons),
            NameKind::Systematic => general_hydroxybenzoic_ester_name(locant, acid_carbons),
            NameKind::Retained => unreachable!(),
        };
        let named = generated_seniority_result(&canonical_name, kind);
        return Ok(P656336ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.3.6 ester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P656336ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn linear_acyl_name(carbons: usize) -> String {
    match carbons {
        2 => "acetyl".into(),
        count => format!("{}anoyl", ALKANE_ROOTS[count]),
    }
}

fn parse_linear_acyl_name(name: &str) -> Option<usize> {
    if name == "acetyl" {
        return Some(2);
    }
    let root = name.strip_suffix("anoyl")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 3)
}

fn linear_carboxylate_name(carbons: usize) -> String {
    match carbons {
        2 => "acetate".into(),
        count => format!("{}anoate", ALKANE_ROOTS[count]),
    }
}

fn parse_linear_carboxylate_name(name: &str) -> Option<usize> {
    if name == "acetate" {
        return Some(2);
    }
    let root = name.strip_suffix("anoate")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 3)
}

fn preferred_acyloxybenzoic_name(locant: usize, acid_carbons: usize) -> String {
    format!(
        "{locant}-({}oxy)benzoic acid",
        linear_acyl_name(acid_carbons)
    )
}

fn parse_preferred_acyloxybenzoic_name(name: &str) -> Option<(usize, usize)> {
    let (locant, rest) = name.split_once("-(")?;
    let locant = locant
        .parse::<usize>()
        .ok()
        .filter(|locant| (2..=4).contains(locant))?;
    let acyl = rest.strip_suffix("oxy)benzoic acid")?;
    Some((locant, parse_linear_acyl_name(acyl)?))
}

fn general_hydroxybenzoic_ester_name(locant: usize, acid_carbons: usize) -> String {
    format!(
        "{locant}-hydroxybenzoic acid {}",
        linear_carboxylate_name(acid_carbons)
    )
}

fn parse_general_hydroxybenzoic_ester_name(name: &str) -> Option<(usize, usize)> {
    let (parent, carboxylate) = name.rsplit_once(' ')?;
    let locant = parent
        .strip_suffix("-hydroxybenzoic acid")?
        .parse::<usize>()
        .ok()
        .filter(|locant| (2..=4).contains(locant))?;
    Some((locant, parse_linear_carboxylate_name(carboxylate)?))
}

fn acyloxybenzoic_acid_graph(
    locant: usize,
    acid_carbons: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let ring = match locant {
        2 => "c1ccccc1C(=O)O",
        3 => "c1cccc(C(=O)O)c1",
        4 => "c1ccc(C(=O)O)cc1",
        _ => return Err(invalid("acyloxybenzoic-acid locant must be 2, 3, or 4")),
    };
    // P-65.6.3.3.6: the acyl group is connected through oxygen to the
    // benzenoid parent, while the separate carboxyl group remains unesterified
    // and therefore controls suffix seniority.
    crate::smiles::parse_smiles(&format!("{}(=O)O{ring}", "C".repeat(acid_carbons)))
        .map_err(invalid)
}

fn generated_seniority_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.p65.6.3.3.6.{}",
                if kind == NameKind::Preferred {
                    "substitutive-acid.generated"
                } else {
                    "functional-class.generated"
                }
            ),
            source_section: "P-65.6.3.3.6/P-41/P-65.4".into(),
            summary: if kind == NameKind::Preferred {
                "kept the free carboxylic acid as the senior suffix and expressed the esterified phenolic hydroxy group by its acyloxy prefix"
            } else {
                "recognized the corresponding hydroxybenzoic-acid functional-class ester as a general name subordinate to the substitutive preferred name"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let summary = match source.method {
        "substitutive-acid" => {
            "selected the carboxylic acid as suffix and expressed the esterified hydroxy group by the acetyloxy prefix"
        }
        "substitutive-diyl" => {
            "formed the preferred ester name from the divalent cholestane parent rather than appending a functional-class name to the diol"
        }
        "functional-class" => {
            "retained the displayed functional-class construction as a general name, subordinate to the substitutive preferred name"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.3.6.{}", source.method),
            source_section: "P-65.6.3.3.6/P-51".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.6 ester nomenclature seniority".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_pairs_share_graphs() {
        for pair in SOURCE_NAMES.chunks_exact(2) {
            let preferred = source_graph(&pair[0]).unwrap();
            let general = source_graph(&pair[1]).unwrap();
            assert!(preferred.is_isomorphic_to(&general).unwrap());
        }
    }

    #[test]
    fn free_benzoic_acid_controls_generated_ester_seniority() {
        for (preferred, general) in [
            (
                "2-(propanoyloxy)benzoic acid",
                "2-hydroxybenzoic acid propanoate",
            ),
            (
                "3-(butanoyloxy)benzoic acid",
                "3-hydroxybenzoic acid butanoate",
            ),
            (
                "4-(hexanoyloxy)benzoic acid",
                "4-hydroxybenzoic acid hexanoate",
            ),
        ] {
            let pin = parse_p65_6_3_3_6(preferred, NameKind::Preferred).unwrap();
            let alternative = parse_p65_6_3_3_6(general, NameKind::Systematic).unwrap();
            assert!(pin.graph.is_isomorphic_to(&alternative.graph).unwrap());
            assert_eq!(
                name_p65_6_3_3_6_preferred(&pin.graph).unwrap().name,
                preferred
            );
        }
    }
}
