//! P-65.7.0-.2 anhydride definition, symmetric anhydrides, and mixed
//! anhydrides.

use super::alkane::ALKANE_ROOTS;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P65702ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    Symmetric,
    RetainedSymmetric,
    MixedAlphabetical,
    RetainedMixed,
    MixedExceptionalAcid,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin("acetic anhydride", "CC(=O)OC(=O)C", Method::Symmetric),
    pin(
        "benzenecarbothioic anhydride",
        "S=C(c1ccccc1)OC(=S)c1ccccc1",
        Method::Symmetric,
    ),
    general(
        "thiobenzoic anhydride",
        "S=C(c1ccccc1)OC(=S)c1ccccc1",
        Method::RetainedSymmetric,
    ),
    pin(
        "hexanoic anhydride",
        "CCCCCC(=O)OC(=O)CCCCC",
        Method::Symmetric,
    ),
    pin(
        "propanethioic anhydride",
        "CCC(=S)OC(=S)CC",
        Method::Symmetric,
    ),
    pin(
        "cyclohexanecarboxylic anhydride",
        "O=C(C1CCCCC1)OC(=O)C1CCCCC1",
        Method::Symmetric,
    ),
    pin(
        "benzenesulfonic anhydride",
        "O=S(=O)(c1ccccc1)OS(=O)(=O)c1ccccc1",
        Method::Symmetric,
    ),
    pin(
        "chloroacetic anhydride",
        "ClCC(=O)OC(=O)CCl",
        Method::Symmetric,
    ),
    pin(
        "2-chloroethane-1-sulfinic anhydride",
        "ClCCS(=O)OS(=O)CCCl",
        Method::Symmetric,
    ),
    pin(
        "acetic propanoic anhydride",
        "CC(=O)OC(=O)CC",
        Method::MixedAlphabetical,
    ),
    pin(
        "benzenesulfinic ethanesulfonic anhydride",
        "O=S(c1ccccc1)OS(=O)(=O)CC",
        Method::MixedAlphabetical,
    ),
    pin(
        "benzoic ethanethioic anhydride",
        "O=C(c1ccccc1)OC(=S)C",
        Method::MixedAlphabetical,
    ),
    general(
        "benzoic thioacetic anhydride",
        "O=C(c1ccccc1)OC(=S)C",
        Method::RetainedMixed,
    ),
    pin(
        "acetic chloroacetic anhydride",
        "CC(=O)OC(=O)CCl",
        Method::MixedAlphabetical,
    ),
    pin(
        "chloroacetic 4-nitrobenzene-1-sulfonic anhydride",
        "ClCC(=O)OS(=O)(=O)c1ccc([N+](=O)[O-])cc1",
        Method::MixedAlphabetical,
    ),
    pin(
        "acetic cyanic anhydride",
        "CC(=O)OC#N",
        Method::MixedExceptionalAcid,
    ),
    pin(
        "benzoic phosphinous anhydride",
        "O=C(c1ccccc1)O[PH2]",
        Method::MixedExceptionalAcid,
    ),
    pin(
        "acetic boric monoanhydride",
        "CC(=O)OB(O)O",
        Method::MixedExceptionalAcid,
    ),
];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn has_p65_7_0_anhydride_linkage(graph: &ChemicalGraphV1) -> bool {
    graph.atoms.iter().any(|junction| {
        matches!(junction.atomic_number, 8 | 16 | 34 | 52)
            && graph
                .bonds
                .iter()
                .filter(|bond| {
                    bond.kind == BondKind::Single
                        && other_atom(bond, &junction.id)
                            .is_some_and(|atom| is_acyl_center(graph, atom))
                })
                .count()
                >= 2
    })
}

fn is_acyl_center(graph: &ChemicalGraphV1, id: &str) -> bool {
    let Some(center) = graph.atoms.iter().find(|atom| atom.id == id) else {
        return false;
    };
    matches!(center.atomic_number, 6 | 16)
        && graph.bonds.iter().any(|bond| {
            bond.kind == BondKind::Double
                && other_atom(bond, id).is_some_and(|other| {
                    graph.atoms.iter().any(|atom| {
                        atom.id == other && matches!(atom.atomic_number, 8 | 16 | 34 | 52)
                    })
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

pub(crate) fn name_p65_7_0_2_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_7_0_2_systematic(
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
            if !matches!(source.method, Method::MixedExceptionalAcid)
                && !has_p65_7_0_anhydride_linkage(graph)
            {
                return Err(invalid(
                    "source graph lacks the expected acyl/chalcogenyl-junction linkage",
                ));
            }
            return Ok(result(source));
        }
    }
    if kind == NameKind::Preferred && has_p65_7_0_anhydride_linkage(graph) {
        for left in 1..ALKANE_ROOTS.len() {
            for right in left..ALKANE_ROOTS.len() {
                let candidate = linear_anhydride_graph(left, right)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    return Ok(generated_anhydride_result(&linear_anhydride_name(
                        left, right,
                    )));
                }
            }
        }
    }
    Err(unsupported("graph is not a reviewed P-65.7.1-.2 anhydride"))
}

pub(crate) fn parse_p65_7_0_2(
    name: &str,
    kind: NameKind,
) -> Result<P65702ParseResult, NamingFailure> {
    if kind == NameKind::Preferred {
        if let Some((left, right)) = parse_linear_anhydride_name(name) {
            let graph = linear_anhydride_graph(left, right)?;
            let canonical_name = linear_anhydride_name(left, right);
            if canonical_name != name {
                return Err(invalid(format!(
                    "{name} is not in the P-65.7.2 alphabetical order; use {canonical_name}"
                )));
            }
            let named = generated_anhydride_result(&canonical_name);
            return Ok(P65702ParseResult {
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
        .ok_or_else(|| unsupported("name is not a reviewed P-65.7.1-.2 anhydride"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P65702ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn acid_component_name(carbons: usize) -> String {
    match carbons {
        1 => "formic".into(),
        2 => "acetic".into(),
        count => format!("{}anoic", ALKANE_ROOTS[count]),
    }
}

fn parse_acid_component(name: &str) -> Option<usize> {
    match name {
        "formic" => Some(1),
        "acetic" => Some(2),
        _ => {
            let root = name.strip_suffix("anoic")?;
            ALKANE_ROOTS
                .iter()
                .position(|candidate| *candidate == root)
                .filter(|count| *count > 0)
        }
    }
}

fn linear_anhydride_name(left: usize, right: usize) -> String {
    let mut components = [acid_component_name(left), acid_component_name(right)];
    components.sort();
    if left == right {
        format!("{} anhydride", components[0])
    } else {
        format!("{} {} anhydride", components[0], components[1])
    }
}

fn parse_linear_anhydride_name(name: &str) -> Option<(usize, usize)> {
    let body = name.strip_suffix(" anhydride")?;
    let parts = body.split_whitespace().collect::<Vec<_>>();
    match parts.as_slice() {
        [one] => {
            let count = parse_acid_component(one)?;
            Some((count, count))
        }
        [left, right] => Some((parse_acid_component(left)?, parse_acid_component(right)?)),
        _ => None,
    }
}

fn linear_anhydride_graph(left: usize, right: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.7.0-.2: join the two independently selected acyl components
    // through one oxygen atom; the two acid names are then ordered
    // alphabetically, independently of graph traversal direction.
    let smiles = format!("{}(=O)OC(=O){}", "C".repeat(left), "C".repeat(right - 1));
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_anhydride_result(name: &str) -> NamingResult {
    let mixed = name
        .strip_suffix(" anhydride")
        .is_some_and(|body| body.contains(' '));
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if mixed {
                "en.iupac2013.p65.7.mixed-alphabetical"
            } else {
                "en.iupac2013.p65.7.symmetric"
            }
            .into(),
            source_section: if mixed {
                "P-65.7.0/P-65.7.2"
            } else {
                "P-65.7.0/P-65.7.1"
            }
            .into(),
            summary: if mixed {
                "reconstructed two different monobasic acid residues, ordered their acid names alphabetically, and appended anhydride"
            } else {
                "recognized two identical monobasic acid residues on one oxygen junction and replaced acid by anhydride"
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
    let (section, method, summary) = match source.method {
        Method::Symmetric => (
            "P-65.7.0/P-65.7.1",
            "symmetric",
            "recognized two identical acid-derived acyl groups on one junction atom and replaced acid by the class term anhydride",
        ),
        Method::RetainedSymmetric => (
            "P-65.7.1",
            "retained-symmetric",
            "recognized the displayed retained-acid-derived general alternative without preferred status",
        ),
        Method::MixedAlphabetical => (
            "P-65.7.0/P-65.7.2",
            "mixed-alphabetical",
            "recognized different monobasic acid residues, cited their acid names without the word acid in alphabetical order, and appended anhydride",
        ),
        Method::RetainedMixed => (
            "P-65.7.2",
            "retained-mixed",
            "recognized the displayed retained thioacid component as a general alternative",
        ),
        Method::MixedExceptionalAcid => (
            "P-65.7.2/P-65.2",
            "mixed-exceptional-acid",
            "formed the mixed anhydride with carbonic, cyanic, or inorganic acid and used monoanhydride when the number of linkages required specification",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.7.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.7.0-.2 anhydrides".into(),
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
    fn source_graphs_are_valid_and_ordinary_anhydrides_are_detected() {
        for source in SOURCE_NAMES {
            let graph = source_graph(source).unwrap();
            let named = name_with_kind(&graph, source.kind).unwrap();
            assert_eq!(named.kind, source.kind);
        }
        assert!(has_p65_7_0_anhydride_linkage(
            &crate::smiles::parse_smiles("CC(=O)OC(=O)C").unwrap()
        ));
    }

    #[test]
    fn linear_symmetric_and_mixed_anhydrides_are_generated() {
        for name in [
            "pentanoic anhydride",
            "butanoic heptanoic anhydride",
            "acetic pentanoic anhydride",
        ] {
            let parsed = parse_p65_7_0_2(name, NameKind::Preferred).unwrap();
            assert_eq!(name_p65_7_0_2_preferred(&parsed.graph).unwrap().name, name);
        }
        assert!(matches!(
            parse_p65_7_0_2("heptanoic butanoic anhydride", NameKind::Preferred),
            Err(NamingFailure::InvalidInput { .. })
        ));
    }
}
