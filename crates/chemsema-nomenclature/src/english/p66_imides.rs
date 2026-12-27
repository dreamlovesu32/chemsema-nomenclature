//! P-66.2 imides and imide-derived prefixes.

use super::alkane::ALKANE_ROOTS;
use crate::RuleSetId;
use crate::graph::{FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1};
use crate::{ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision};

#[derive(Debug)]
pub(crate) struct P662ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    CyclicPseudoketonePin,
    ImideGeneral,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.2.1: cyclic imides are preferably heterocyclic pseudoketones.
    // Imide/dicarboximide acid-class constructions remain general.
    pin(
        "1H-pyrrole-2,5-dione",
        "N1C(C=CC1=O)=O",
        Method::CyclicPseudoketonePin,
    ),
    general("pyrrole-2,5-dione", "N1C(C=CC1=O)=O", Method::ImideGeneral),
    pin(
        "hexahydro-1H-isoindole-1,3(2H)-dione",
        "C1(NC(C2CCCCC12)=O)=O",
        Method::CyclicPseudoketonePin,
    ),
    general(
        "hexahydro-2H-isoindole-1,3-dione",
        "C1(NC(C2CCCCC12)=O)=O",
        Method::ImideGeneral,
    ),
    general(
        "cyclohexane-1,2-dicarboximide",
        "C1(NC(C2CCCCC12)=O)=O",
        Method::ImideGeneral,
    ),
    pin(
        "2-phenyl-1H-isoindole-1,3(2H)-dione",
        "C1(=CC=CC=C1)N1C(C2=CC=CC=C2C1=O)=O",
        Method::CyclicPseudoketonePin,
    ),
    general(
        "2-phenyl-2H-isoindole-1,3-dione",
        "C1(=CC=CC=C1)N1C(C2=CC=CC=C2C1=O)=O",
        Method::ImideGeneral,
    ),
    general(
        "N-phenylphthalimide",
        "C1(=CC=CC=C1)N1C(C2=CC=CC=C2C1=O)=O",
        Method::ImideGeneral,
    ),
    pin(
        "1,3-oxazetidine-2,4-dione",
        "O1C(NC1=O)=O",
        Method::CyclicPseudoketonePin,
    ),
];

const REJECTED: &[&str] = &["N-bromosuccinimide"];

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

pub(crate) fn p66_2_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_2_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_2_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(plan) = super::ester_owner::plan_pseudoketone(graph)?.filter(|p| p.is_imide()) {
        return plan.render(kind);
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if let Some(named) = mapped_imide_prefix(graph, kind)? {
        return Ok(named);
    }
    if kind == NameKind::Preferred {
        // P-66.2.1/P-66.1.1/P-65.4: an acyclic -CO-NH-CO- unit is
        // named as an N-acyl derivative of a primary amide.  For the
        // executable unbranched family, the longer carbon chain supplies
        // the amide parent and the other carbonyl fragment supplies the
        // acyl prefix; this also gives one canonical direction for equal
        // chains.
        if let Some(name) = generated_linear_acyclic_imide_name(graph)? {
            return Ok(generated_acyclic_imide_result(&name));
        }
        // P-66.2.2: systematic prefixes are obtained by removing the
        // imide N-H and naming the resulting open N valence from the
        // preferred heterocyclic pseudoketone parent.
        if let Some(name) = generated_saturated_monocyclic_imide_prefix_name(graph)? {
            return Ok(prefix_result(
                &name,
                NameKind::Preferred,
                "formed the systematic imide prefix from the N-dehydrogenated heterocyclic pseudoketone",
            ));
        }
    }
    Err(unsupported(
        "graph is outside the currently implemented P-66.2 structures",
    ))
}

pub(crate) fn parse_p66_2(name: &str, kind: NameKind) -> Result<P662ParseResult, NamingFailure> {
    if let Some((graph, designation)) = imide_acid::source(name)?
        && designation.is_some_and(|d| d.satisfies(kind))
    {
        let named = name_with_kind(&graph, kind)?;
        return Ok(P662ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: named.kind,
        });
    }
    if p66_2_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.2.1"),
        });
    }
    if let Some((graph, designation)) = super::ester_owner::imide_source(name)?
        && designation.is_some_and(|d| d.satisfies(kind))
    {
        let named = name_with_kind(&graph, kind)?;
        return Ok(P662ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: named.kind,
        });
    }
    if (name == "2,5-dioxopyrrolidin-1-yl" && kind == NameKind::Preferred)
        || (name == "succinimido" && kind == NameKind::Systematic)
    {
        let graph = succinimide_prefix_graph()?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P662ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred {
        if let Some(graph) = parse_generated_linear_acyclic_imide_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P662ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_saturated_monocyclic_imide_prefix_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P662ParseResult {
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
        .ok_or_else(|| unsupported("name is not in the implemented P-66.2 grammar"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P662ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

// P-66.2.1: executable N-acyl-primary-amide grammar for unbranched
// saturated acyclic imides. `carbon_count` includes the carbonyl carbon.
fn linear_acyl_name(carbon_count: usize) -> String {
    match carbon_count {
        1 => "formyl".into(),
        2 => "acetyl".into(),
        _ => format!("{}anoyl", ALKANE_ROOTS[carbon_count]),
    }
}

fn linear_primary_amide_name(carbon_count: usize) -> String {
    match carbon_count {
        1 => "formamide".into(),
        2 => "acetamide".into(),
        _ => format!("{}anamide", ALKANE_ROOTS[carbon_count]),
    }
}

fn linear_acyclic_imide_name(left: usize, right: usize) -> String {
    let (acyl, parent) = if left <= right {
        (left, right)
    } else {
        (right, left)
    };
    format!(
        "N-{}{}",
        linear_acyl_name(acyl),
        linear_primary_amide_name(parent)
    )
}

fn linear_acyclic_imide_graph(left: usize, right: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = format!(
        "{}(=O)NC(=O){}",
        "C".repeat(left),
        "C".repeat(right.saturating_sub(1))
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_linear_acyclic_imide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for left in 1..ALKANE_ROOTS.len() {
        for right in left..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&linear_acyclic_imide_graph(left, right)?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_acyclic_imide_name(left, right)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_linear_acyclic_imide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for left in 1..ALKANE_ROOTS.len() {
        for right in left..ALKANE_ROOTS.len() {
            if name == linear_acyclic_imide_name(left, right) {
                return linear_acyclic_imide_graph(left, right).map(Some);
            }
        }
    }
    Ok(None)
}

fn saturated_aza_parent(ring_size: usize) -> Option<&'static str> {
    // P-22.2.1/P-22.2.2 supplies the parent vocabulary used by the
    // P-66.2.1 pseudoketone construction.
    match ring_size {
        3 => Some("aziridine"),
        4 => Some("azetidine"),
        5 => Some("pyrrolidine"),
        6 => Some("piperidine"),
        7 => Some("azepane"),
        8 => Some("azocane"),
        9 => Some("azonane"),
        10 => Some("azecane"),
        _ => None,
    }
}

fn saturated_monocyclic_imide_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = format!("N1C(=O){}C1=O", "C".repeat(ring_size.saturating_sub(3)));
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn saturated_monocyclic_imide_prefix_name(ring_size: usize) -> String {
    let parent = saturated_aza_parent(ring_size).expect("reviewed saturated aza parent");
    let stem = parent
        .strip_suffix('e')
        .expect("saturated aza parent ends in e");
    format!("2,{}-dioxo{stem}-1-yl", ring_size)
}

fn saturated_monocyclic_imide_prefix_graph(
    ring_size: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = saturated_monocyclic_imide_graph(ring_size)?;
    let nitrogen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("saturated cyclic imide has no nitrogen"))?;
    nitrogen.implicit_hydrogens = nitrogen.implicit_hydrogens.saturating_sub(1);
    let atom = nitrogen.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_saturated_monocyclic_imide_prefix_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for ring_size in 3..=10 {
        if graph
            .is_isomorphic_to(&saturated_monocyclic_imide_prefix_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(Some(saturated_monocyclic_imide_prefix_name(ring_size)));
        }
    }
    Ok(None)
}

fn parse_generated_saturated_monocyclic_imide_prefix_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..=10 {
        if name == saturated_monocyclic_imide_prefix_name(ring_size) {
            return saturated_monocyclic_imide_prefix_graph(ring_size).map(Some);
        }
    }
    Ok(None)
}

fn generated_acyclic_imide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.2.1.n-acyl-primary-amide".into(),
            source_section: "P-66.2.1/P-66.1.1/P-65.4".into(),
            summary:
                "named the acyclic imide as an N-acyl derivative of the senior primary-amide parent"
                    .into(),
        }],
        warnings: Vec::new(),
    }
}

#[path = "imide_acid.rs"]
pub(super) mod imide_acid;
pub(crate) fn mapped_imide_prefix(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    if kind == NameKind::Retained || !g.atoms.iter().any(|a| a.atomic_number == 7) {
        return Ok(None);
    }
    if !g.free_valence_topology().map_err(invalid)?.sites.is_empty() {
        if g.is_isomorphic_to(&succinimide_prefix_graph()?)
            .map_err(invalid)?
        {
            return Ok(Some(if kind == NameKind::Systematic {
                prefix_result(
                    "succinimido",
                    kind,
                    "used the General imido prefix at the single open N site",
                )
            } else {
                prefix_result(
                    "2,5-dioxopyrrolidin-1-yl",
                    kind,
                    "used the actual open imide nitrogen as the root",
                )
            }));
        }
        return Ok(None);
    }
    imide_acid::name(g)
}
fn succinimide_prefix_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles("N1C(CCC1=O)=O").map_err(invalid)?;
    let nitrogen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("succinimide prefix graph has no nitrogen"))?;
    nitrogen.implicit_hydrogens = nitrogen.implicit_hydrogens.saturating_sub(1);
    let nitrogen_id = nitrogen.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: nitrogen_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::CyclicPseudoketonePin => (
            "P-66.2.1/P-64.3",
            "cyclic-imide-pseudoketone",
            "selected the heterocyclic pseudoketone construction for the cyclic-imide PIN",
        ),
        Method::ImideGeneral => (
            "P-66.2.1",
            "imide-acid-class-general",
            "recognized the retained or acid-class imide construction as a general alternative",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.2.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn prefix_result(name: &str, kind: NameKind, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.2.2.imide-prefix".into(),
            source_section: "P-66.2.2".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.2 imides".into(),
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
    fn source_names_and_prefix_reconstruct_graphs() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_2(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
        }
        assert_eq!(
            parse_p66_2("2,5-dioxopyrrolidin-1-yl", NameKind::Preferred)
                .unwrap()
                .graph
                .free_valence_topology()
                .unwrap()
                .sites
                .len(),
            1
        );
    }
}
