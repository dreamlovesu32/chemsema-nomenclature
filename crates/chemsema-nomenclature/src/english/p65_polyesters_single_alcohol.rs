//! P-65.6.3.3.3 polyesters derived from one polyhydroxylic component.

use super::alkane::ALKANE_ROOTS;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P656333ParseResult {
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
        "ethane-1,2-diyl diacetate",
        NameKind::Preferred,
        "CC(=O)OCCOC(=O)C",
        "identical-anions",
    ),
    source(
        "propane-1,3-diyl bis(chloroacetate)",
        NameKind::Preferred,
        "ClCC(=O)OCCCOC(=O)CCl",
        "identical-substituted-anions",
    ),
    source(
        "1,2-phenylene di(propan-3,1-yl) diacetate",
        NameKind::Preferred,
        "CC(=O)OCCCc1ccccc1CCCOC(=O)C",
        "identical-anions",
    ),
    source(
        "methylene acetate formate",
        NameKind::Preferred,
        "O=COCOC(=O)C",
        "different-anions-1",
    ),
    source(
        "(formyloxy)methyl acetate",
        NameKind::Systematic,
        "O=COCOC(=O)C",
        "different-anions-2",
    ),
    source(
        "1,4-phenylene acetate dichloroacetate",
        NameKind::Preferred,
        "CC(=O)Oc1ccc(OC(=O)C(Cl)Cl)cc1",
        "different-anions-1",
    ),
    source(
        "4-(acetyloxy)phenyl dichloroacetate",
        NameKind::Systematic,
        "CC(=O)Oc1ccc(OC(=O)C(Cl)Cl)cc1",
        "different-anions-2",
    ),
    source(
        "propane-1,2,3-triyl 1,2-diacetate 3-propanoate",
        NameKind::Preferred,
        "CC(=O)OCC(COC(=O)CC)OC(=O)C",
        "different-anions-1",
    ),
    source(
        "2,3-bis(acetyloxy)propyl propanoate",
        NameKind::Systematic,
        "CC(=O)OCC(COC(=O)CC)OC(=O)C",
        "different-anions-2",
    ),
    source(
        "propane-1,2,3-triyl 2-acetate 1-hexadecanoate 3-[(9Z)-octadec-9-enoate]",
        NameKind::Preferred,
        "CCCCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)OC(=O)C",
        "different-anions-1",
    ),
    source(
        "2-(acetyloxy)-3-(hexadecanoyloxy)propyl (9Z)-octadec-9-enoate",
        NameKind::Systematic,
        "CCCCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)OC(=O)C",
        "different-anions-2",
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

pub(crate) fn name_p65_6_3_3_3_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_3_systematic(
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
    if kind == NameKind::Preferred && ester_center_count(graph) == 2 {
        for diol_carbons in 2..ALKANE_ROOTS.len() {
            for acid_carbons in 1..ALKANE_ROOTS.len() {
                let candidate = linear_diol_diester_graph(diol_carbons, acid_carbons)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    return Ok(generated_diol_diester_result(&linear_diol_diester_name(
                        diol_carbons,
                        acid_carbons,
                    )));
                }
            }
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.3 polyester",
    ))
}

pub(crate) fn parse_p65_6_3_3_3(
    name: &str,
    kind: NameKind,
) -> Result<P656333ParseResult, NamingFailure> {
    if kind == NameKind::Preferred {
        if let Some((diol_carbons, acid_carbons)) = parse_linear_diol_diester_name(name) {
            let graph = linear_diol_diester_graph(diol_carbons, acid_carbons)?;
            let canonical_name = linear_diol_diester_name(diol_carbons, acid_carbons);
            let named = generated_diol_diester_result(&canonical_name);
            return Ok(P656333ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.3.3 polyester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P656333ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn ester_center_count(graph: &ChemicalGraphV1) -> usize {
    graph
        .atoms
        .iter()
        .filter(|center| {
            center.atomic_number == 6
                && graph.bonds.iter().any(|bond| {
                    bond.kind == BondKind::Double
                        && bond.atoms.contains(&center.id)
                        && bond.atoms.iter().any(|id| {
                            graph
                                .atoms
                                .iter()
                                .any(|atom| atom.id == *id && atom.atomic_number == 8)
                        })
                })
                && graph.bonds.iter().any(|bond| {
                    bond.kind == BondKind::Single
                        && bond.atoms.contains(&center.id)
                        && bond.atoms.iter().any(|id| {
                            graph.atoms.iter().any(|atom| {
                                atom.id == *id
                                    && atom.atomic_number == 8
                                    && atom.implicit_hydrogens == 0
                            })
                        })
                })
        })
        .count()
}

fn acid_anion_name(carbons: usize) -> String {
    match carbons {
        1 => "formate".into(),
        2 => "acetate".into(),
        count => format!("{}anoate", ALKANE_ROOTS[count]),
    }
}

fn parse_acid_anion(name: &str) -> Option<usize> {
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

fn linear_diol_diester_name(diol_carbons: usize, acid_carbons: usize) -> String {
    format!(
        "{}ane-1,{}-diyl di{}",
        ALKANE_ROOTS[diol_carbons],
        diol_carbons,
        acid_anion_name(acid_carbons)
    )
}

fn parse_linear_diol_diester_name(name: &str) -> Option<(usize, usize)> {
    let (diyl, anion) = name.split_once(" di")?;
    let (root, locants) = diyl.split_once("ane-1,")?;
    let terminal = locants.strip_suffix("-diyl")?.parse::<usize>().ok()?;
    let diol_carbons = ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 2 && *count == terminal)?;
    Some((diol_carbons, parse_acid_anion(anion)?))
}

fn linear_diol_diester_graph(
    diol_carbons: usize,
    acid_carbons: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.6.3.3.3: cite the single divalent hydroxylic component first and
    // apply `di` to the two identical unsubstituted acid-derived anions.
    let smiles = format!(
        "{}(=O)O{}OC(=O){}",
        "C".repeat(acid_carbons),
        "C".repeat(diol_carbons),
        "C".repeat(acid_carbons - 1)
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_diol_diester_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.6.3.3.3.identical-anions".into(),
            source_section: "P-65.6.3.3.3/P-14.5/P-41".into(),
            summary: "identified one terminal linear diol component and cited it before two identical unsubstituted acid-derived anions bearing the multiplicative prefix di".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let summary = match source.method {
        "identical-anions" => {
            "cited the multivalent organyl group followed by di/tri and the identical unsubstituted anion name"
        }
        "identical-substituted-anions" => {
            "used bis/tris rather than di/tri because the identical anionic component is substituted"
        }
        "different-anions-1" => {
            "used preferred method (1), citing the different anion names in alphanumerical order with locants and multiplicative prefixes where required"
        }
        "different-anions-2" => {
            "retained general method (2), choosing one principal anion and expressing the other ester groups as prefixes on the organyl component"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.3.3.{}", source.method),
            source_section: "P-65.6.3.3.3/P-14.5/P-41".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.3 polyesters from one alcoholic component".into(),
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
    fn identical_and_different_anion_methods_are_bidirectional() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_3_3(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().name,
                source.name
            );
        }
    }

    #[test]
    fn linear_diol_diesters_are_generated() {
        for name in [
            "propane-1,3-diyl dipropanoate",
            "butane-1,4-diyl diacetate",
            "pentane-1,5-diyl dibutanoate",
        ] {
            let parsed = parse_p65_6_3_3_3(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_3_3_3_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
