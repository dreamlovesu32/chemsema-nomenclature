use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P691ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
}

const SPECS: &[Spec] = &[
    // P-69.1, PDF pp. 775-776: Groups 13-16 compounds use the
    // substitutive parent-hydride rules already established in P-68.
    systematic("triethylalumane", "CC[Al](CC)CC"),
    preferred("tetraethylplumbane", "CC[Pb](CC)(CC)CC"),
    preferred("bromodi(ethenyl)stibane", "Br[Sb](C=C)C=C"),
    systematic("dimethylindigane", "[InH](C)C"),
];

pub fn p69_1_source_names(kind: NameKind) -> Vec<&'static str> {
    SPECS
        .iter()
        .filter(|spec| spec.kind == kind)
        .map(|spec| spec.name)
        .collect()
}

pub fn name_p69_1_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub fn name_p69_1_systematic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for spec in SPECS.iter().filter(|spec| spec.kind == kind) {
        let target = spec_graph(spec)?;
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(spec));
        }
    }
    if let Some((name, generated_kind, source_section)) = uniform_alkyl_parent_name(graph)? {
        if kind == generated_kind {
            return Ok(generated_result(&name, generated_kind, source_section));
        }
    }
    Err(unsupported(
        "not a graph-backed P-69.1 main-group organometallic structure",
    ))
}

pub fn parse_p69_1(name: &str) -> Result<P691ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-69.1 name is empty or has outer whitespace"));
    }
    if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        let graph = spec_graph(spec)?;
        let named = name_by_kind(&graph, spec.kind)?;
        return Ok(P691ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: spec.kind,
        });
    }
    if let Some((graph, kind, _source_section)) = parse_uniform_alkyl_parent_name(name) {
        let named = name_by_kind(&graph, kind)?;
        return Ok(P691ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    Err(unsupported("not a P-69.1 source name"))
}

/// P-69.1, PDF pp. 775-776, delegates Groups 13-16 organometallics to
/// the P-68 substitutive parent-hydride machinery.  This implements the
/// complete uniform normal-alkyl branch (rather than the three printed
/// triethylalumane/tetraethylplumbane/dimethylindigane examples).
fn uniform_alkyl_parent_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, NameKind, &'static str)>, NamingFailure> {
    for &(atomic_number, parent, valence, kind, source_section) in main_group_parents() {
        for alkyl_length in 1..=4 {
            for substituent_count in 1..=valence {
                let candidate = uniform_alkyl_parent_graph(
                    atomic_number,
                    valence,
                    alkyl_length,
                    substituent_count,
                );
                if graph == &candidate || graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    return Ok(Some((
                        uniform_alkyl_name(parent, alkyl_length, substituent_count),
                        kind,
                        source_section,
                    )));
                }
            }
        }
    }
    Ok(None)
}

fn parse_uniform_alkyl_parent_name(
    name: &str,
) -> Option<(ChemicalGraphV1, NameKind, &'static str)> {
    for &(atomic_number, parent, valence, kind, source_section) in main_group_parents() {
        for alkyl_length in 1..=4 {
            for substituent_count in 1..=valence {
                if name == uniform_alkyl_name(parent, alkyl_length, substituent_count) {
                    return Some((
                        uniform_alkyl_parent_graph(
                            atomic_number,
                            valence,
                            alkyl_length,
                            substituent_count,
                        ),
                        kind,
                        source_section,
                    ));
                }
            }
        }
    }
    None
}

fn main_group_parents() -> &'static [(u8, &'static str, usize, NameKind, &'static str)] {
    &[
        // P-68.1.5.2.1, PDF p. 732, prints trimethylborane as a PIN. Boron
        // therefore differs from Al/Ga/In/Tl here: its carbon-containing
        // substitutive names are preferred, not merely general names.
        (5, "borane", 3, NameKind::Preferred, "P-68.1.5"),
        (13, "alumane", 3, NameKind::Systematic, "P-68.1.5"),
        (31, "gallane", 3, NameKind::Systematic, "P-68.1.5"),
        (49, "indigane", 3, NameKind::Systematic, "P-68.1.5"),
        (81, "thallane", 3, NameKind::Systematic, "P-68.1.5"),
        (14, "silane", 4, NameKind::Preferred, "P-68.2.6.1"),
        (32, "germane", 4, NameKind::Preferred, "P-68.2.6.1"),
        (50, "stannane", 4, NameKind::Preferred, "P-68.2.6.1"),
        (82, "plumbane", 4, NameKind::Preferred, "P-68.2.6.1"),
        (15, "phosphane", 3, NameKind::Preferred, "P-68.3.2.3.2.1"),
        (33, "arsane", 3, NameKind::Preferred, "P-68.3.2.3.2.1"),
        (51, "stibane", 3, NameKind::Preferred, "P-68.3.2.3.2.1"),
        (83, "bismuthane", 3, NameKind::Preferred, "P-68.3.3"),
        (8, "oxidane", 2, NameKind::Preferred, "P-68.4.2.4"),
        (16, "sulfane", 2, NameKind::Preferred, "P-68.4.2.4"),
        (34, "selane", 2, NameKind::Preferred, "P-68.4.2.4"),
        (52, "tellane", 2, NameKind::Preferred, "P-68.4.2.4"),
    ]
}

fn uniform_alkyl_name(parent: &str, alkyl_length: usize, substituent_count: usize) -> String {
    let multiplier = match substituent_count {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        _ => unreachable!(),
    };
    let alkyl = match alkyl_length {
        1 => "methyl",
        2 => "ethyl",
        3 => "propyl",
        4 => "butyl",
        _ => unreachable!(),
    };
    format!("{multiplier}{alkyl}{parent}")
}

fn uniform_alkyl_parent_graph(
    atomic_number: u8,
    valence: usize,
    alkyl_length: usize,
    substituent_count: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(
        atomic_number,
        (valence - substituent_count) as u8,
        0,
        "parent",
    );
    for branch in 0..substituent_count {
        let mut previous = center.clone();
        for position in 0..alkyl_length {
            let terminal = position + 1 == alkyl_length;
            let carbon = builder.add_atom(
                6,
                if alkyl_length == 1 || terminal { 3 } else { 2 },
                0,
                &format!("alkyl-{branch}-{position}"),
            );
            builder.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    builder.finish()
}

fn generated_result(name: &str, kind: NameKind, source_section: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: format!("en.iupac2013.{}", source_section.to_ascii_lowercase()),
                source_section: source_section.into(),
                summary: "selected and substituted the underlying P-68 parent hydride".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.0".into(),
                source_section: "P-69.0".into(),
                summary: "classified the carbon-element graph in the Groups 13-16 substitutive organometallic category".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.1".into(),
                source_section: "P-69.1".into(),
                summary: "generated uniform normal-alkyl substitution on the P-68 parent hydride".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn spec_graph(spec: &Spec) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(spec.smiles).map_err(|message| {
        invalid(format!(
            "P-69.1 source structure `{}` could not be represented: {message}",
            spec.name
        ))
    })
}

fn result(spec: &Spec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: spec.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            // P-69.0, PDF p. 775: Groups 13-16 form the substitutive
            // organometallic category before transition- and s-block cases.
            RuleDecision {
                rule_id: "en.iupac2013.p-69.0".into(),
                source_section: "P-69.0".into(),
                summary: "classified the carbon-element graph in the Groups 13-16 substitutive organometallic category".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.1".into(),
                source_section: "P-69.1".into(),
                summary: "prefixed the appropriate substituent names to the P-68 parent hydride"
                    .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

const fn preferred(name: &'static str, smiles: &'static str) -> Spec {
    Spec {
        name,
        smiles,
        kind: NameKind::Preferred,
    }
}

const fn systematic(name: &'static str, smiles: &'static str) -> Spec {
    Spec {
        name,
        smiles,
        kind: NameKind::Systematic,
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-69.0/P-69.1 main-group organometallic compounds".into(),
    }
}
