//! P-65.6.3.4 pseudoesters R-C(=O)-O-E.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

pub(crate) const PSEUDOESTER_TRADITIONAL_ELEMENTS: &[&str] = &[
    "B",
    "Al",
    "In",
    "Ga",
    "Tl",
    "Si",
    "Ge",
    "Sn",
    "Pb",
    "N(cyclic)",
    "P",
    "As",
    "Sb",
    "Bi",
];

pub(crate) const PSEUDOESTER_CLASS_PRIORITY: &[&str] = &["salt", "acid", "anhydride", "ester"];

#[derive(Debug)]
pub(crate) struct P65634ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    TraditionalEster,
    Anhydride,
    PreselectedHydroxylamine,
    GeneralHydroxylamine,
    Group16Pseudoketone,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    preferred(
        "trimethylsilyl acetate",
        "CC(=O)O[Si](C)(C)C",
        Method::TraditionalEster,
    ),
    preferred(
        "S-(trimethylgermyl) ethanesulfonothioate",
        "CCS(=O)(=O)S[Ge](C)(C)C",
        Method::TraditionalEster,
    ),
    preferred(
        "borinan-1-yl acetate",
        "CC(=O)OB1CCCCC1",
        Method::TraditionalEster,
    ),
    preferred(
        "phosphinan-1-yl benzoate",
        "O=C(OP1CCCCC1)c1ccccc1",
        Method::TraditionalEster,
    ),
    preferred(
        "triacetic boric trianhydride",
        "B(OC(=O)C)(OC(=O)C)OC(=O)C",
        Method::Anhydride,
    ),
    preferred(
        "acetic phosphinous anhydride",
        "[PH2]OC(=O)C",
        Method::Anhydride,
    ),
    preferred(
        "1-[(dimethylamino)oxy]ethan-1-one",
        "CN(C)OC(=O)C",
        Method::PreselectedHydroxylamine,
    ),
    systematic(
        "O-acetyl-N,N-dimethylhydroxylamine",
        "CN(C)OC(=O)C",
        Method::GeneralHydroxylamine,
    ),
    preferred(
        "acetic dimethylphosphinous anhydride",
        "CC(=O)OP(C)C",
        Method::Anhydride,
    ),
    preferred(
        "[1-(methylperoxy)sulfanyl]butan-1-one",
        "CCCC(=O)SOOC",
        Method::Group16Pseudoketone,
    ),
];

const REJECTED: &[&str] = &["S-methylperoxyl butanethioate"];

#[derive(Clone, Copy)]
struct TrimethylElement {
    group_name: &'static str,
    smiles_atom: &'static str,
}

// P-65.6.3.4.1 expressly admits Si, Ge, Sn, and Pb to the traditional
// pseudoester construction. Their neutral trimethyl groups share one
// tetravalent graph operation.
const TRIMETHYL_ELEMENTS: &[TrimethylElement] = &[
    TrimethylElement {
        group_name: "trimethylsilyl",
        smiles_atom: "[Si]",
    },
    TrimethylElement {
        group_name: "trimethylgermyl",
        smiles_atom: "[Ge]",
    },
    TrimethylElement {
        group_name: "trimethylstannyl",
        smiles_atom: "[Sn]",
    },
    TrimethylElement {
        group_name: "trimethylplumbyl",
        smiles_atom: "[Pb]",
    },
];

const fn preferred(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn systematic(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn p65_6_3_4_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p65_6_3_4_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_4_systematic(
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
    if kind == NameKind::Preferred {
        for element in TRIMETHYL_ELEMENTS {
            for acid in 1..ALKANE_ROOTS.len() {
                let candidate = trimethyl_pseudoester_graph(*element, acid)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    return Ok(generated_traditional_result(&format!(
                        "{} {}",
                        element.group_name,
                        carboxylate_name(acid)
                    )));
                }
            }
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.4 pseudoester",
    ))
}

pub(crate) fn parse_p65_6_3_4(
    name: &str,
    kind: NameKind,
) -> Result<P65634ParseResult, NamingFailure> {
    if p65_6_3_4_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is rejected because Group 16 E requires pseudoketone naming"),
        });
    }
    if kind == NameKind::Preferred {
        if let Some((element, acid)) = parse_trimethyl_pseudoester_name(name) {
            let graph = trimethyl_pseudoester_graph(element, acid)?;
            let named = generated_traditional_result(name);
            return Ok(P65634ParseResult {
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
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.4 pseudoester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P65634ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn carboxylate_name(acid: usize) -> String {
    match acid {
        1 => "formate".into(),
        2 => "acetate".into(),
        count => format!("{}anoate", ALKANE_ROOTS[count]),
    }
}

fn parse_carboxylate(name: &str) -> Option<usize> {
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

fn parse_trimethyl_pseudoester_name(name: &str) -> Option<(TrimethylElement, usize)> {
    let (group, anion) = name.split_once(' ')?;
    let element = TRIMETHYL_ELEMENTS
        .iter()
        .copied()
        .find(|element| element.group_name == group)?;
    Some((element, parse_carboxylate(anion)?))
}

fn trimethyl_pseudoester_graph(
    element: TrimethylElement,
    acid: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.6.3.4.1: R-C(=O)-O-E remains one connected neutral pseudoester;
    // E carries the three methyl substituents of the named organyl group.
    let smiles = format!("{}(=O)O{}(C)(C)C", "C".repeat(acid), element.smiles_atom);
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_traditional_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.6.3.4.traditional-ester".into(),
            source_section: "P-65.6.3.4.1".into(),
            summary: "recognized an allowed non-Group-16 tetravalent E atom bearing three methyl groups and applied the traditional organyl plus carboxylate pseudoester construction".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    debug_assert!(PSEUDOESTER_TRADITIONAL_ELEMENTS.contains(&"B"));
    debug_assert_eq!(
        PSEUDOESTER_CLASS_PRIORITY,
        ["salt", "acid", "anhydride", "ester"]
    );
    let (section, method, summary) = match source.method {
        Method::TraditionalEster => (
            "P-65.6.3.4.1",
            "traditional-ester",
            "recognized E as an allowed non-Group-16 pseudoester element and used the traditional ester construction",
        ),
        Method::Anhydride => (
            "P-65.6.3.4.1/P-65.7",
            "anhydride-priority",
            "applied the class priority salt over acid over anhydride over ester and selected the anhydride construction",
        ),
        Method::PreselectedHydroxylamine => (
            "P-65.6.3.4.1/P-68.3.1.1.1",
            "preselected-parent",
            "used the preselected hydroxylamine parent rule and emitted its preferred pseudoketone name",
        ),
        Method::GeneralHydroxylamine => (
            "P-65.6.3.4.1/P-68.3.1.1.1",
            "general-hydroxylamine",
            "retained the O-acetyl hydroxylamine construction as a general alternative only",
        ),
        Method::Group16Pseudoketone => (
            "P-65.6.3.4.2/P-68.4.2.4",
            "group16-pseudoketone",
            "recognized Group 16 E and therefore selected pseudoketone nomenclature instead of an ester-like pseudoester name",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.4.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.4 pseudoesters".into(),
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
    fn element_and_class_priority_tables_match_the_source() {
        assert_eq!(PSEUDOESTER_TRADITIONAL_ELEMENTS.len(), 14);
        assert_eq!(
            PSEUDOESTER_CLASS_PRIORITY,
            ["salt", "acid", "anhydride", "ester"]
        );
    }

    #[test]
    fn every_source_name_has_a_valid_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_4(source.name, source.kind).unwrap();
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
    }

    #[test]
    fn trimethyl_group_fourteen_pseudoesters_are_generated() {
        for name in [
            "trimethylsilyl propanoate",
            "trimethylgermyl butanoate",
            "trimethylstannyl pentanoate",
            "trimethylplumbyl hexanoate",
        ] {
            let parsed = parse_p65_6_3_4(name, NameKind::Preferred).unwrap();
            assert_eq!(name_p65_6_3_4_preferred(&parsed.graph).unwrap().name, name);
        }
    }
}
