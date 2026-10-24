//! P-65.6.3.6 acylals.

use super::alkane::ALKANE_ROOTS;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

const PIN: &str = "ethane-1,1-diyl dibutanoate";
const TRADITIONAL: &str = "ethylidene dibutanoate";
const SMILES: &str = "CC(OC(=O)CCC)OC(=O)CCC";

#[derive(Debug)]
pub(crate) struct P65636ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

pub(crate) fn is_p65_6_3_6_acylal(graph: &ChemicalGraphV1) -> bool {
    graph.atoms.iter().any(|center| {
        if center.atomic_number != 6 {
            return false;
        }
        let ester_oxygens = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single {
                    return None;
                }
                let other = other_atom(bond, &center.id)?;
                let oxygen = graph.atoms.iter().find(|atom| atom.id == other)?;
                (oxygen.atomic_number == 8 && oxygen_leads_to_acyl(graph, &oxygen.id, &center.id))
                    .then_some(oxygen.id.as_str())
            })
            .count();
        ester_oxygens >= 2
    })
}

fn oxygen_leads_to_acyl(graph: &ChemicalGraphV1, oxygen: &str, center: &str) -> bool {
    graph.bonds.iter().any(|bond| {
        if bond.kind != BondKind::Single {
            return false;
        }
        let Some(other) = other_atom(bond, oxygen) else {
            return false;
        };
        if other == center {
            return false;
        }
        let Some(carbonyl) = graph.atoms.iter().find(|atom| atom.id == other) else {
            return false;
        };
        carbonyl.atomic_number == 6
            && graph.bonds.iter().any(|candidate| {
                if candidate.kind != BondKind::Double {
                    return false;
                }
                let Some(oxo) = other_atom(candidate, &carbonyl.id) else {
                    return false;
                };
                graph
                    .atoms
                    .iter()
                    .any(|atom| atom.id == oxo && atom.atomic_number == 8)
            })
    })
}

fn other_atom<'a>(bond: &'a crate::graph::BondV1, atom: &str) -> Option<&'a str> {
    if bond.atoms[0] == atom {
        Some(&bond.atoms[1])
    } else if bond.atoms[1] == atom {
        Some(&bond.atoms[0])
    } else {
        None
    }
}

pub(crate) fn name_p65_6_3_6_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_6_retained(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Retained)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if !is_p65_6_3_6_acylal(graph) {
        return Err(unsupported("graph does not contain an acylal center"));
    }
    if graph.is_isomorphic_to(&source_graph()?).map_err(invalid)? {
        return Ok(result(kind));
    }
    if kind == NameKind::Preferred {
        for center_chain in 2..ALKANE_ROOTS.len() {
            for acid in 1..ALKANE_ROOTS.len() {
                let candidate = linear_acylal_graph(center_chain, acid)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    return Ok(generated_result(&linear_acylal_name(center_chain, acid)));
                }
            }
        }
    }
    Err(unsupported(
        "acylal graph is outside the implemented linear identical-acyl family",
    ))
}

pub(crate) fn parse_p65_6_3_6(
    name: &str,
    kind: NameKind,
) -> Result<P65636ParseResult, NamingFailure> {
    if kind == NameKind::Preferred {
        if let Some((center_chain, acid)) = parse_linear_acylal_name(name) {
            let graph = linear_acylal_graph(center_chain, acid)?;
            let named = generated_result(&linear_acylal_name(center_chain, acid));
            return Ok(P65636ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
    }
    let expected = match kind {
        NameKind::Preferred => PIN,
        NameKind::Retained => TRADITIONAL,
        NameKind::Systematic => return Err(unsupported("no systematic source name requested")),
    };
    if name != expected {
        return Err(unsupported("name is not the reviewed P-65.6.3.6 acylal"));
    }
    let graph = source_graph()?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P65636ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn anion_name(acid: usize) -> String {
    match acid {
        1 => "formate".into(),
        2 => "acetate".into(),
        count => format!("{}anoate", ALKANE_ROOTS[count]),
    }
}

fn parse_anion(name: &str) -> Option<usize> {
    match name {
        "formate" => Some(1),
        "acetate" => Some(2),
        _ => {
            let root = name.strip_suffix("anoate")?;
            ALKANE_ROOTS
                .iter()
                .position(|candidate| *candidate == root)
                .filter(|count| *count > 0)
        }
    }
}

fn linear_acylal_name(center_chain: usize, acid: usize) -> String {
    format!(
        "{}ane-1,1-diyl di{}",
        ALKANE_ROOTS[center_chain],
        anion_name(acid)
    )
}

fn parse_linear_acylal_name(name: &str) -> Option<(usize, usize)> {
    let (center, anion) = name.split_once("-1,1-diyl di")?;
    let root = center.strip_suffix("ane")?;
    let center_chain = ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 2)?;
    Some((center_chain, parse_anion(anion)?))
}

fn linear_acylal_graph(center_chain: usize, acid: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.6.3.6: one terminal saturated carbon carries two identical
    // acyloxy groups and is named as an alkane-1,1-diyl ester component.
    let tail = "C".repeat(acid - 1);
    let smiles = format!(
        "{}C(OC(=O){tail})OC(=O){tail}",
        "C".repeat(center_chain - 1)
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.6.3.6.alkanediyl-ester".into(),
            source_section: "P-65.6.3.6/P-65.6.3.2.2".into(),
            summary: "recognized a terminal saturated carbon bearing two identical acyloxy groups and named the constitution as an alkane-1,1-diyl diester".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(SMILES).map_err(invalid)
}

fn result(kind: NameKind) -> NamingResult {
    let (name, method, summary) = match kind {
        NameKind::Preferred => (
            PIN,
            "alkanediyl-ester",
            "recognized the carbon center bearing two acyloxy groups and named the acylal as an ester using the ethane-1,1-diyl component",
        ),
        NameKind::Retained => (
            TRADITIONAL,
            "traditional-alkylidene",
            "recognized the traditional ethylidene wording without assigning it preferred-name status",
        ),
        NameKind::Systematic => unreachable!(),
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.6.{method}"),
            source_section: "P-65.6.3.6/P-65.6.3.2.2".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.6 acylals".into(),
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
    fn source_graph_is_detected_as_an_acylal() {
        let graph = source_graph().unwrap();
        assert!(is_p65_6_3_6_acylal(&graph));
        assert_eq!(name_p65_6_3_6_preferred(&graph).unwrap().name, PIN);
        assert_eq!(name_p65_6_3_6_retained(&graph).unwrap().name, TRADITIONAL);
    }

    #[test]
    fn linear_identical_acylals_are_generated() {
        for name in [
            "propane-1,1-diyl dipropanoate",
            "butane-1,1-diyl diacetate",
            "pentane-1,1-diyl dibutanoate",
        ] {
            let parsed = parse_p65_6_3_6(name, NameKind::Preferred).unwrap();
            assert!(is_p65_6_3_6_acylal(&parsed.graph));
            assert_eq!(name_p65_6_3_6_preferred(&parsed.graph).unwrap().name, name);
        }
    }
}
