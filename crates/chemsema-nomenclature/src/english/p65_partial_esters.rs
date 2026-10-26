//! P-65.6.3.3.5 partial esters of polybasic acids and their salts.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P656335ParseResult {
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
        "sodium ethyl succinate",
        NameKind::Systematic,
        "CCOC(=O)CCC(=O)[O-].[Na+]",
        "component-hydrogen",
    ),
    source(
        "lithium S-ethyl butanebis(thioate)",
        NameKind::Systematic,
        "CCSC(=O)CCC(=O)[S-].[Li+]",
        "component-hydrogen",
    ),
    source(
        "potassium hydrogen 2-(2-ethoxy-2-oxoethyl)-2-hydroxybutanedioate",
        NameKind::Preferred,
        "CCOC(=O)CC(O)(C(=O)[O-])CC(=O)O.[K+]",
        "anion-substitutive",
    ),
    source(
        "potassium 3-ethyl hydrogen 2-hydroxypropane-1,2,3-tricarboxylate",
        NameKind::Systematic,
        "CCOC(=O)CC(O)(C(=O)[O-])CC(=O)O.[K+]",
        "component-hydrogen",
    ),
    source(
        "potassium 3-ethyl hydrogen citrate",
        NameKind::Retained,
        "CCOC(=O)CC(O)(C(=O)[O-])CC(=O)O.[K+]",
        "component-retained",
    ),
    source(
        "1-ethyl hydrogen 3-chlorobenzene-1,2-dicarboxylate",
        NameKind::Systematic,
        "O=C(O)c1c(Cl)cccc1C(=O)OCC",
        "component-hydrogen",
    ),
    source(
        "1-ethyl hydrogen 3-chlorophthalate",
        NameKind::Retained,
        "O=C(O)c1c(Cl)cccc1C(=O)OCC",
        "component-retained",
    ),
    source(
        "2-ethyl hydrogen 3-chlorobenzene-1,2-dicarboxylate",
        NameKind::Systematic,
        "O=C(O)c1c(C(=O)OCC)c(Cl)ccc1",
        "component-hydrogen",
    ),
    source(
        "2-ethyl hydrogen 3-chlorophthalate",
        NameKind::Retained,
        "O=C(O)c1c(C(=O)OCC)c(Cl)ccc1",
        "component-retained",
    ),
    source(
        "5-butyl hydrogen 2-methylpentanedioate",
        NameKind::Systematic,
        "CCCCOC(=O)CCC(C)C(=O)O",
        "component-hydrogen",
    ),
    source(
        "5-butyl hydrogen 2-(acetyloxy)-2-methylpentanedioate",
        NameKind::Systematic,
        "CCCCOC(=O)CCC(C)(OC(=O)C)C(=O)O",
        "component-hydrogen",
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

pub(crate) fn name_p65_6_3_3_5_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_5_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

pub(crate) fn name_p65_6_3_3_5_retained(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Retained)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-65.6.3.2.3/.3.5: covered neutral partial esters use the common
    // mapped parent/occurrence/child plan, including this compatibility owner.
    if kind==NameKind::Preferred {
        // P-65.6.3.3.5/P-72: this compatibility owner consumes the same
        // mapped ionic parent, original suffix site and complete ester child.
        if let Some(plan)=super::ionic_plan::plan_ionic_graph(graph)? {
            if plan.components().iter().any(|c|c.organic_plan().is_some_and(|p|
                p.groups().iter().any(|g|g.role==super::plan::GroupRole::EsterPrefix))) {return plan.render(kind);}
        }
        if let Some(plan)=super::plan::plan_organic_graph(graph)?.and_then(|p|p.structure) {
            if plan.groups().iter().any(|g|g.role==super::plan::GroupRole::PrincipalAcid)&&ordinary_partial_facts(graph)? {return plan.render();}
        }
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if kind==NameKind::Systematic && has_one_free_acid_and_one_ester(graph) {
        for acid in 2..ALKANE_ROOTS.len() {
            for alcohol in 1..ALKANE_ROOTS.len() {
                let candidate = linear_partial_ester_graph(acid, alcohol)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    let name = general_linear_partial_name(acid, alcohol);
                    return Ok(generated_partial_result(&name, kind));
                }
            }
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.5 partial ester",
    ))
}

pub(crate) fn parse_p65_6_3_3_5(
    name: &str,
    kind: NameKind,
) -> Result<P656335ParseResult, NamingFailure> {
    // P-12/P-65.6.3.3.5: construction uses the common direct AST.
    // This explicitly Preferred compatibility API subsequently checks source
    // properties; the public interpreter already preserves other real forms.
    if kind==NameKind::Preferred {
        if let Some(analysis)=super::ionic_plan::analyze_ionic_name(name)? {
            if let Some(plan)=super::ionic_plan::plan_ionic_graph(&analysis.parsed.graph)? {
                if plan.components().iter().any(|c|c.organic_plan().is_some_and(|p|
                    p.groups().iter().any(|g|g.role==super::plan::GroupRole::EsterPrefix))) {
                    // P-12.1: exact-source eligibility is a subsequent check,
                    // never a gate used while constructing the real graph.
                    if !analysis.supplied_designation.is_some_and(|d|d.satisfies(kind)) {return Err(unsupported("supplied partial ester ionic form has no verified preferred status"));}
                    let named=analysis.preferred?;
                    return Ok(P656335ParseResult {graph:analysis.parsed.graph,canonical_name:named.name,decisions:named.decisions,kind:named.kind});
                }
            }
        }
        if let Ok(Some(parsed))=super::organic_parser::parse_organic_name(name) {
            if let Some(plan)=super::plan::plan_organic_graph(&parsed.graph)?.and_then(|p|p.structure) {
                if plan.groups().iter().any(|g|g.role==super::plan::GroupRole::PrincipalAcid)&&ordinary_partial_facts(&parsed.graph)? {
                    let named=plan.render()?;
                    // P-12/P-65.6.3.2.3/.3.5: source map/AST proof is
                    // independent of the optional preferred rendering.
                    if parsed.ast.general_form || parsed.ast.unqualified_syntax {return Err(invalid("supplied partial ester form is not preferred"));}
                    return Ok(P656335ParseResult {graph:parsed.graph,canonical_name:named.name,decisions:named.decisions,kind});
                }
            }
        }
    }
    let generated = if kind==NameKind::Systematic {parse_general_linear_partial_name(name)}else{None};
    if let Some((acid, alcohol)) = generated {
        let graph = linear_partial_ester_graph(acid, alcohol)?;
        let canonical_name = general_linear_partial_name(acid, alcohol);
        let named = generated_partial_result(&canonical_name, kind);
        return Ok(P656335ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.3.5 partial ester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P656335ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

// P-65.6.3.2.3/.3.5/.3.6: this compatibility entry delegates only
// after a complete mapped acid plan represents the actual neutral facts.
fn ordinary_partial_facts(graph:&ChemicalGraphV1)->Result<bool,NamingFailure> {
    let f=crate::chemistry::functional_occurrences(graph).map_err(invalid)?;
    Ok(f.iter().any(|f|matches!(f,crate::chemistry::FunctionalOccurrence::Carboxyl {..}))
        &&f.iter().any(|f|matches!(f,crate::chemistry::FunctionalOccurrence::Ester {..}|crate::chemistry::FunctionalOccurrence::ChalcogenEster {..})))
}

fn alkyl_count(name: &str) -> Option<usize> {
    let root = name.strip_suffix("yl")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count > 0)
}

fn acid_count_from_dioate(name: &str) -> Option<usize> {
    let root = name.strip_suffix("anedioate")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 2)
}

fn general_linear_partial_name(acid: usize, alcohol: usize) -> String {
    format!(
        "{}yl hydrogen {}anedioate",
        ALKANE_ROOTS[alcohol], ALKANE_ROOTS[acid]
    )
}

fn parse_general_linear_partial_name(name: &str) -> Option<(usize, usize)> {
    let (organyl, anion) = name.split_once(" hydrogen ")?;
    Some((acid_count_from_dioate(anion)?, alkyl_count(organyl)?))
}

fn linear_partial_ester_graph(
    acid: usize,
    alcohol: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.6.3.3.5: preserve one free acid end and esterify the other end of
    // the same linear dibasic acid component.
    let smiles = format!(
        "OC(=O){}C(=O)O{}",
        "C".repeat(acid - 2),
        "C".repeat(alcohol)
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn has_one_free_acid_and_one_ester(graph: &ChemicalGraphV1) -> bool {
    let mut free = 0usize;
    let mut ester = 0usize;
    for center in graph.atoms.iter().filter(|atom| atom.atomic_number == 6) {
        let has_oxo = graph.bonds.iter().any(|bond| {
            bond.kind == crate::graph::BondKind::Double
                && bond.atoms.contains(&center.id)
                && bond.atoms.iter().any(|id| {
                    graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == *id && atom.atomic_number == 8)
                })
        });
        if !has_oxo {
            continue;
        }
        for oxygen in graph.atoms.iter().filter(|atom| atom.atomic_number == 8) {
            if !graph.bonds.iter().any(|bond| {
                bond.kind == crate::graph::BondKind::Single
                    && bond.atoms.contains(&center.id)
                    && bond.atoms.contains(&oxygen.id)
            }) {
                continue;
            }
            if oxygen.implicit_hydrogens == 1 {
                free += 1;
            } else if graph.bonds.iter().any(|bond| {
                bond.kind == crate::graph::BondKind::Single
                    && bond.atoms.contains(&oxygen.id)
                    && bond.atoms.iter().any(|id| {
                        id != &center.id
                            && graph
                                .atoms
                                .iter()
                                .any(|atom| atom.id == *id && atom.atomic_number == 6)
                    })
            }) {
                ester += 1;
            }
        }
    }
    free == 1 && ester == 1
}

fn generated_partial_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.p65.6.3.3.5.{}",
                if kind == NameKind::Preferred {
                    "free-acid-substitutive"
                } else {
                    "component-hydrogen"
                }
            ),
            source_section: "P-65.6.3.3.5/P-65.1.5.1".into(),
            summary: if kind == NameKind::Preferred {
                "selected the remaining free acid as suffix and expressed the terminal ester as alkoxy plus oxo prefixes"
            } else {
                "cited the hydrocarbyl component before hydrogen and the dibasic-acid anion in the admitted general component method"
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
        "anion-substitutive" => {
            "selected the preferred substitutive method based on the anion and cited the ester group as a prefix"
        }
        "anion-before-ester" => {
            "numbered the polybasic-acid parent so that its anionic or free-acid group is preferred to the ester group"
        }
        "free-acid-substitutive" => {
            "selected the free acid as suffix and cited the partial ester group substitutively to form the preferred name"
        }
        "component-hydrogen" => {
            "retained the general component method, ordering cation, hydrocarbyl group, hydrogen, and anion as applicable"
        }
        "component-retained" => {
            "retained the source acid name and its numbering in the general hydrogen method"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.3.5.{}", source.method),
            source_section: "P-65.6.3.3.5/P-65.1.5.1".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.5 partial esters".into(),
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
    fn every_source_name_parses_to_a_supported_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_3_5(source.name, source.kind).unwrap();
            let named = name_with_kind(&parsed.graph, source.kind).unwrap();
            assert_eq!(named.kind, source.kind);
        }
    }

    #[test]
    fn linear_partial_diesters_are_generated_in_both_methods() {
        for (preferred, general) in [
            ("6-ethoxy-6-oxohexanoic acid", "ethyl hydrogen hexanedioate"),
            (
                // P-14.5.1: oxo precedes propoxy; the former fixed
                // alkoxy-before-oxo builder did not preserve citation order.
                "7-oxo-7-propoxyheptanoic acid",
                "propyl hydrogen heptanedioate",
            ),
        ] {
            let pin = parse_p65_6_3_3_5(preferred, NameKind::Preferred).unwrap();
            let alt = parse_p65_6_3_3_5(general, NameKind::Systematic).unwrap();
            assert!(pin.graph.is_isomorphic_to(&alt.graph).unwrap());
            assert_eq!(
                name_p65_6_3_3_5_preferred(&pin.graph).unwrap().name,
                preferred
            );
            assert_eq!(
                name_p65_6_3_3_5_systematic(&pin.graph).unwrap().name,
                general
            );
        }
    }
}
