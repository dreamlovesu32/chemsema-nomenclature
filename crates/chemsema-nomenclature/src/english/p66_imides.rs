//! P-66.2 imides and imide-derived prefixes.

use super::alkane::ALKANE_ROOTS;
use crate::RuleSetId;
use crate::graph::{
    ComponentV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, IndexedGraph,
};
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
    ImideSubstitutionPin,
    ImidePrefixPin,
    ImidePrefixGeneral,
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
        "pyrrolidine-2,5-dione",
        "N1C(CCC1=O)=O",
        Method::CyclicPseudoketonePin,
    ),
    general("succinimide", "N1C(CCC1=O)=O", Method::ImideGeneral),
    pin(
        "1H-pyrrole-2,5-dione",
        "N1C(C=CC1=O)=O",
        Method::CyclicPseudoketonePin,
    ),
    general("pyrrole-2,5-dione", "N1C(C=CC1=O)=O", Method::ImideGeneral),
    pin(
        "1-bromopyrrolidine-2,5-dione",
        "BrN1C(CCC1=O)=O",
        Method::ImideSubstitutionPin,
    ),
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
    // P-66.2.2 complete preferred/general prefix example.
    pin(
        "7-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-1-carboxylic acid",
        "O=C1N(C(C2=CC=CC=C12)=O)C1=CC=C2C=CC=C(C2=C1)C(=O)O",
        Method::ImidePrefixPin,
    ),
    general(
        "7-phthalimido-1-naphthoic acid",
        "O=C1N(C(C2=CC=CC=C12)=O)C1=CC=C2C=CC=C(C2=C1)C(=O)O",
        Method::ImidePrefixGeneral,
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
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if graph
        .is_isomorphic_to(&succinimide_prefix_graph()?)
        .map_err(invalid)?
    {
        return match kind {
            NameKind::Preferred => Ok(prefix_result(
                "2,5-dioxopyrrolidin-1-yl",
                NameKind::Preferred,
                "formed the imide-derived prefix systematically by removing the N-H hydrogen",
            )),
            NameKind::Systematic => Ok(prefix_result(
                "succinimido",
                NameKind::Systematic,
                "recognized the imide-to-imido general prefix alternative",
            )),
            _ => Err(unsupported(
                "P-66.2.2 prefix has no reviewed retained-kind name",
            )),
        };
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
        // P-66.2.1/P-64.3: cyclic imides are preferably named as
        // heterocyclic pseudoketones.  Generate the complete simple
        // saturated one-nitrogen monocycle family for the Hantzsch-Widman
        // parents whose spelling is implemented by P-22.
        if let Some(name) = generated_saturated_monocyclic_imide_name(graph)? {
            return Ok(generated_cyclic_imide_result(&name));
        }
        // P-66.2.1, PDF p. 658: substitution on the ring nitrogen uses the
        // heterocycle locant (the printed bromo example is locant 1), not an
        // `N-...succinimide` construction. Apply the same rule to the simple
        // saturated aza-imide family and the four halogen prefixes.
        if let Some(name) = generated_n_halo_saturated_monocyclic_imide_name(graph)? {
            return Ok(generated_cyclic_imide_result(&name));
        }
        // P-66.2.1, PDF pp. 658-659/P-29: the source's bromo pyrrolidinedione
        // and N-phenyl fused imide both put substitution on the numbered
        // heterocycle atom.  Once the N-attached component is a nameable P-29
        // prefix, apply that same structural rule instead of falling back to
        // the prohibited `N-...succinimide` class-name construction.
        if let Some(name) = generated_n_organyl_saturated_monocyclic_imide_name(graph)? {
            return Ok(generated_substituted_cyclic_imide_result(&name));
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
    if p66_2_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.2.1"),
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
        if let Some(graph) = parse_generated_saturated_monocyclic_imide_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P662ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_n_halo_saturated_monocyclic_imide_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P662ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_n_organyl_saturated_monocyclic_imide_name(name)? {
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

fn saturated_monocyclic_imide_name(ring_size: usize) -> String {
    format!(
        "{}-2,{}-dione",
        saturated_aza_parent(ring_size).expect("reviewed saturated aza parent"),
        ring_size
    )
}

fn saturated_monocyclic_imide_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = format!("N1C(=O){}C1=O", "C".repeat(ring_size.saturating_sub(3)));
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

const IMIDE_N_HALOGENS: &[(&str, &str)] = &[
    ("fluoro", "F"),
    ("chloro", "Cl"),
    ("bromo", "Br"),
    ("iodo", "I"),
];

fn n_halo_saturated_monocyclic_imide_name(ring_size: usize, prefix: &str) -> String {
    format!(
        "1-{prefix}{}-2,{}-dione",
        saturated_aza_parent(ring_size).expect("supported saturated aza parent"),
        ring_size
    )
}

fn n_halo_saturated_monocyclic_imide_graph(
    ring_size: usize,
    halogen_smiles: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!(
        "{halogen_smiles}N1C(=O){}C1=O",
        "C".repeat(ring_size.saturating_sub(3))
    ))
    .map_err(invalid)
}

fn generated_n_halo_saturated_monocyclic_imide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for ring_size in 3..=10 {
        for (prefix, smiles) in IMIDE_N_HALOGENS {
            if graph
                .is_isomorphic_to(&n_halo_saturated_monocyclic_imide_graph(ring_size, smiles)?)
                .map_err(invalid)?
            {
                return Ok(Some(n_halo_saturated_monocyclic_imide_name(
                    ring_size, prefix,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_n_halo_saturated_monocyclic_imide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..=10 {
        for (prefix, smiles) in IMIDE_N_HALOGENS {
            if name == n_halo_saturated_monocyclic_imide_name(ring_size, prefix) {
                return n_halo_saturated_monocyclic_imide_graph(ring_size, smiles).map(Some);
            }
        }
    }
    Ok(None)
}

fn n_organyl_saturated_monocyclic_imide_name(ring_size: usize, prefix: &str) -> String {
    let rendered = if prefix.contains('-') || prefix.contains('(') {
        format!("({prefix})")
    } else {
        prefix.to_string()
    };
    format!(
        "1-{rendered}{}-2,{}-dione",
        saturated_aza_parent(ring_size).expect("supported saturated aza parent"),
        ring_size
    )
}

fn generated_n_organyl_saturated_monocyclic_imide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for nitrogen in 0..indexed.atoms.len() {
        if indexed.atoms[nitrogen].atomic_number != 7 {
            continue;
        }
        let carbonyl_neighbors = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|carbon| {
                indexed.atoms[*carbon].atomic_number == 6
                    && indexed.adjacency[*carbon].iter().any(|oxygen| {
                        indexed.atoms[*oxygen].atomic_number == 8
                            && indexed.bond_kind(*carbon, *oxygen)
                                == Some(crate::graph::BondKind::Double)
                    })
            })
            .collect::<Vec<_>>();
        if carbonyl_neighbors.len() != 2 {
            continue;
        }
        let external = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|neighbor| !carbonyl_neighbors.contains(neighbor))
            .collect::<Vec<_>>();
        if external.len() != 1 {
            continue;
        }
        let (fragment, selected) = super::p66_polyfunctional_amides::detached_n_substituent(
            graph,
            &indexed,
            nitrogen,
            external[0],
        )?;
        let prefix = match super::p66_polyfunctional_amides::name_detached_prefix(&fragment) {
            Ok(prefix) => prefix,
            Err(_) => continue,
        };
        let nitrogen_id = graph.atoms[nitrogen].id.clone();
        let removed = selected
            .into_iter()
            .map(|index| graph.atoms[index].id.clone())
            .collect::<std::collections::HashSet<_>>();
        let mut core = graph.clone();
        core.atoms.retain(|atom| !removed.contains(&atom.id));
        core.bonds
            .retain(|bond| !removed.contains(&bond.atoms[0]) && !removed.contains(&bond.atoms[1]));
        core.stereo.clear();
        core.components = vec![ComponentV1 {
            id: "p662-n-substituted-core".into(),
            atoms: core.atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }];
        let core_nitrogen = core
            .atoms
            .iter_mut()
            .find(|atom| atom.id == nitrogen_id)
            .ok_or_else(|| {
                invalid("P-66.2.1 cyclic-imide nitrogen was removed with substituent")
            })?;
        core_nitrogen.implicit_hydrogens = core_nitrogen.implicit_hydrogens.saturating_add(1);
        core.validate().map_err(invalid)?;
        for ring_size in 3..=10 {
            if core
                .is_isomorphic_to(&saturated_monocyclic_imide_graph(ring_size)?)
                .map_err(invalid)?
            {
                return Ok(Some(n_organyl_saturated_monocyclic_imide_name(
                    ring_size, &prefix,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_n_organyl_saturated_monocyclic_imide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..=10 {
        let parent = format!(
            "{}-2,{}-dione",
            saturated_aza_parent(ring_size).expect("supported saturated aza parent"),
            ring_size
        );
        let Some(prefix) = name
            .strip_prefix("1-")
            .and_then(|value| value.strip_suffix(&parent))
        else {
            continue;
        };
        let prefix = prefix
            .strip_prefix('(')
            .and_then(|value| value.strip_suffix(')'))
            .unwrap_or(prefix);
        let substituent = match super::p66_polyfunctional_amides::parse_detached_prefix(prefix) {
            Ok(substituent) => substituent,
            Err(_) => continue,
        };
        let mut graph = saturated_monocyclic_imide_graph(ring_size)?;
        super::p66_polyfunctional_amides::attach_n_substituent(&mut graph, substituent, 1)?;
        return Ok(Some(graph));
    }
    Ok(None)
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

fn generated_saturated_monocyclic_imide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for ring_size in 3..=10 {
        if graph
            .is_isomorphic_to(&saturated_monocyclic_imide_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(Some(saturated_monocyclic_imide_name(ring_size)));
        }
    }
    Ok(None)
}

fn parse_generated_saturated_monocyclic_imide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..=10 {
        if name == saturated_monocyclic_imide_name(ring_size) {
            return saturated_monocyclic_imide_graph(ring_size).map(Some);
        }
    }
    Ok(None)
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

fn generated_cyclic_imide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.2.1.generated-cyclic-pseudoketone".into(),
            source_section: "P-66.2.1/P-64.3/P-22.2".into(),
            summary: "named the saturated cyclic imide as the corresponding aza heterocycle bearing two ketone suffixes".into(),
        }],
        warnings: Vec::new(),
    }
}

fn generated_substituted_cyclic_imide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.2.1.numbered-ring-n-substitution".into(),
            source_section: "P-66.2.1/P-29/P-22.2".into(),
            summary: "named the P-29 organyl group at the heterocycle nitrogen locant and retained the cyclic-imide pseudoketone parent".into(),
        }],
        warnings: Vec::new(),
    }
}

// P-66.2.2: removal of the imide N-H creates an open single valence at
// nitrogen, not a nitrogen radical and not an unlabeled whole molecule.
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
        Method::ImideSubstitutionPin => (
            "P-66.2.1",
            "cyclic-imide-substitution",
            "applied heterocycle locants to substitution on the cyclic-imide nitrogen",
        ),
        Method::ImidePrefixPin => (
            "P-66.2.2",
            "systematic-imide-prefix",
            "used the systematic N-dehydrogenated imide prefix in the complete PIN",
        ),
        Method::ImidePrefixGeneral => (
            "P-66.2.2",
            "imido-general-prefix",
            "recognized the imide-to-imido prefix as a general alternative",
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
