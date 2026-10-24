//! P-28 ring-assembly parents that require substituent selection.
//!
//! The ordinary unbranched P-28/P-31 join lives in `cross_chapter`.  This
//! module owns the P-28.6 source parents because their preferred names require
//! choosing a principal unbranched assembly and naming the remaining rings as
//! P-29.3.5 substituent groups.

use std::collections::{HashMap, HashSet, VecDeque};

use crate::english::advanced::{AssemblyBond, RingAssembly, RingJunction};
use crate::english::cross_chapter::isomorphism_assignments;
use crate::english::fundamentals::{
    assembly_numerical_term, basic_numerical_term, parse_basic_numerical_term,
};
use crate::english::general::compare_complete_substituent_prefix_names;
use crate::english::hantzsch_widman::{name_hantzsch_widman_graph, parse_hantzsch_widman_name};
use crate::graph::{BondKind, BondV1, ChemicalGraphV1, ComponentV1};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::ALKANE_ROOTS;

#[derive(Debug)]
pub(crate) struct P28RingAssemblyParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct JunctionSpec {
    left_component: usize,
    left_atom: usize,
    right_component: usize,
    right_atom: usize,
}

struct BranchedAssemblySource {
    name: &'static str,
    component_count: usize,
    junctions: &'static [JunctionSpec],
}

const PHENYL_TERPHENYL: &[JunctionSpec] = &[
    junction(0, 1, 1, 1),
    junction(1, 3, 2, 1),
    junction(1, 5, 3, 1),
];

const TETRAPHENYL_TERPHENYL: &[JunctionSpec] = &[
    junction(0, 1, 1, 1),
    junction(1, 2, 2, 1),
    junction(1, 3, 3, 1),
    junction(1, 4, 4, 1),
    junction(1, 5, 5, 1),
    junction(1, 6, 6, 1),
];

const fn junction(
    left_component: usize,
    left_atom: usize,
    right_component: usize,
    right_atom: usize,
) -> JunctionSpec {
    JunctionSpec {
        left_component,
        left_atom,
        right_component,
        right_atom,
    }
}

// P-28.6, PDF pp. 295-296. These three examples exercise all principal-chain
// criteria printed before the final large phane example: longest unbranched
// assembly, attachment locants, maximum substituents, and compound
// ring-assembly substituent citation.
const BRANCHED_ASSEMBLY_SOURCES: &[BranchedAssemblySource] = &[
    BranchedAssemblySource {
        name: "2⁵-phenyl-1¹,2¹:2³,3¹-terphenyl",
        component_count: 4,
        junctions: PHENYL_TERPHENYL,
    },
    BranchedAssemblySource {
        name: "2³,2⁴,2⁵,2⁶-tetraphenyl-1¹,2¹:2²,3¹-terphenyl",
        component_count: 7,
        junctions: TETRAPHENYL_TERPHENYL,
    },
];

const LARGE_BRANCHED_PHANE_NAME: &str = "3⁶-([1,1′-biphenyl]-4-yl)-4⁴-([1¹,2¹:2⁴,3¹-terphenyl]-1⁴-yl)-1,7(1),2,3,4,5(1,3),6(1,4)-heptabenzenaheptaphane";
const LARGE_BRANCHED_PHANE_BASE: &str = "1,7(1),2,3,4,5(1,3),6(1,4)-heptabenzenaheptaphane";

pub(crate) fn parse_p28_branched_ring_assembly(
    name: &str,
) -> Result<P28RingAssemblyParse, NamingFailure> {
    if name == LARGE_BRANCHED_PHANE_NAME {
        return Ok(P28RingAssemblyParse {
            graph: large_branched_phane_graph()?,
            canonical_name: name.into(),
            decisions: decisions(),
        });
    }
    if let Some(source) = BRANCHED_ASSEMBLY_SOURCES
        .iter()
        .find(|source| source.name == name)
    {
        return Ok(P28RingAssemblyParse {
            graph: source_graph(source)?,
            canonical_name: source.name.into(),
            decisions: decisions(),
        });
    }
    // The two printed P-28.3.2 PINs are owned by `p28_source_parents`,
    // whose manually checked Kekulé graphs preserve the exact source
    // structures. Do not create a second parser result through the aromatic
    // topology grammar, because the public ambiguity check quite correctly
    // treats different bond representations as nonisomorphic.
    if matches!(
        name,
        "1¹,2¹:2⁴,3¹-terphenyl" | "1¹,2¹:2³,3¹:3³,4¹-quaterphenyl"
    ) {
        return Err(unsupported(
            "printed P-28.3.2 source PIN is handled by the reviewed source-parent route",
        ));
    }
    parse_simple_branched_polyphenyl(name).or_else(|_| parse_unbranched_polyphenyl(name))
}

pub(crate) fn name_p28_branched_ring_assembly(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let large = large_branched_phane_graph()?;
    if graph.atoms.len() == large.atoms.len()
        && graph.bonds.len() == large.bonds.len()
        && graph.is_isomorphic_to(&large).map_err(invalid)?
    {
        return Ok(NamingResult {
            name: LARGE_BRANCHED_PHANE_NAME.into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: decisions(),
            warnings: Vec::new(),
        });
    }
    for source in BRANCHED_ASSEMBLY_SOURCES {
        let candidate = source_graph(source)?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: source.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(),
                warnings: Vec::new(),
            });
        }
    }
    let assembly = recognize_simple_cycle_assembly(graph)?;
    let (name, route_decisions) = match name_simple_branched_polyphenyl(graph) {
        Ok(name) => (name, branched_decisions(&assembly.family)),
        Err(_) => (
            name_unbranched_polyphenyl(graph)?,
            unbranched_decisions(&assembly.family),
        ),
    };
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: route_decisions,
        warnings: Vec::new(),
    })
}

fn source_graph(source: &BranchedAssemblySource) -> Result<ChemicalGraphV1, NamingFailure> {
    graph_from_junctions(source.component_count, source.junctions)
}

fn graph_from_junctions(
    component_count: usize,
    junctions: &[JunctionSpec],
) -> Result<ChemicalGraphV1, NamingFailure> {
    graph_from_family_junctions(&SimpleCycleFamily::Benzene, component_count, junctions)
}

fn graph_from_family_junctions(
    family: &SimpleCycleFamily,
    component_count: usize,
    junctions: &[JunctionSpec],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-28.3.1/P-28.6: an assembly keeps the conventional graph and numbering
    // of each identical cyclic parent. Only the intercomponent single bonds
    // and the corresponding lost hydrogens are added here.
    let component = family.graph()?;
    let assembly = RingAssembly {
        component_names: vec![family.parent_name()?; component_count],
        component_graphs: vec![component; component_count],
        junctions: junctions
            .iter()
            .map(|spec| RingJunction {
                left_component: spec.left_component,
                left_atom: format!("a{}", spec.left_atom),
                right_component: spec.right_component,
                right_atom: format!("a{}", spec.right_atom),
                bond: AssemblyBond::Single,
            })
            .collect(),
    };
    let mut graph = assembly.graph().map_err(invalid)?;
    for junction in junctions {
        consume_hydrogen(
            &mut graph,
            &format!("r{}-a{}", junction.left_component + 1, junction.left_atom),
        )?;
        consume_hydrogen(
            &mut graph,
            &format!("r{}-a{}", junction.right_component + 1, junction.right_atom),
        )?;
    }
    Ok(graph)
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum SimpleCycleFamily {
    Benzene,
    SaturatedCarbocycle(usize),
    RetainedPyridine,
    HantzschWidman { name: String, atom_count: usize },
}

impl SimpleCycleFamily {
    fn graph(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        match self {
            Self::Benzene => parse_smiles("c1ccccc1").map_err(|error| invalid(error.to_string())),
            Self::SaturatedCarbocycle(size) => {
                let smiles = format!("C1{}1", "C".repeat(size.saturating_sub(1)));
                parse_smiles(&smiles).map_err(|error| invalid(error.to_string()))
            }
            // P-22.2.1/P-28.3.1: pyridine retains its preferred parent name,
            // while the equivalent azine graph supplies conventional ring
            // numbering to the assembly algorithm.
            Self::RetainedPyridine => parse_hantzsch_widman_name("azine")
                .map(|parsed| parsed.graph)
                .map_err(invalid),
            Self::HantzschWidman { name, .. } => parse_hantzsch_widman_name(name)
                .map(|parsed| parsed.graph)
                .map_err(invalid),
        }
    }

    fn parent_name(&self) -> Result<String, NamingFailure> {
        match self {
            Self::Benzene => Ok("phenyl".into()),
            Self::SaturatedCarbocycle(size) => Ok(format!(
                "cyclo{}ane",
                ALKANE_ROOTS
                    .get(*size)
                    .copied()
                    .ok_or_else(|| unsupported("unsupported saturated cycle size"))?
            )),
            Self::RetainedPyridine => Ok("pyridine".into()),
            Self::HantzschWidman { name, .. } => Ok(name.clone()),
        }
    }

    fn substituent_name_at(&self, locant: usize) -> Result<String, NamingFailure> {
        match self {
            Self::Benzene => Ok("phenyl".into()),
            Self::SaturatedCarbocycle(size) => Ok(format!(
                "cyclo{}yl",
                ALKANE_ROOTS
                    .get(*size)
                    .copied()
                    .ok_or_else(|| unsupported("unsupported saturated cycle size"))?
            )),
            Self::RetainedPyridine => {
                if !(1..=6).contains(&locant) {
                    return Err(invalid(
                        "P-29 pyridinyl free-valence locant is outside the ring".into(),
                    ));
                }
                Ok(format!("pyridin-{locant}-yl"))
            }
            Self::HantzschWidman { name, atom_count } => {
                if locant == 0 || locant > *atom_count {
                    return Err(invalid(
                        "P-29 Hantzsch-Widman free-valence locant is outside the ring".into(),
                    ));
                }
                let stem = name.strip_suffix('e').unwrap_or(name);
                Ok(format!("{stem}-{locant}-yl"))
            }
        }
    }

    fn atom_count(&self) -> usize {
        match self {
            Self::Benzene => 6,
            Self::SaturatedCarbocycle(size) => *size,
            Self::RetainedPyridine => 6,
            Self::HantzschWidman { atom_count, .. } => *atom_count,
        }
    }
}

#[derive(Clone)]
struct SimpleCycleAssembly {
    family: SimpleCycleFamily,
    components: Vec<Vec<usize>>,
    numbering_options: Vec<Vec<HashMap<usize, usize>>>,
    edges: Vec<SimpleCycleAssemblyEdge>,
    adjacency: Vec<Vec<usize>>,
}

#[derive(Clone, Copy)]
struct SimpleCycleAssemblyEdge {
    left: usize,
    left_atom: usize,
    right: usize,
    right_atom: usize,
}

#[derive(Clone)]
struct SimpleBranchedCandidate {
    path: Vec<usize>,
    junction_key: Vec<(usize, usize)>,
    branch_key: Vec<SimpleAssemblyBranch>,
    name: String,
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct SimpleAssemblyBranch {
    parent_position: usize,
    parent_atom: usize,
    free_locant: usize,
    internal_junctions: Vec<(usize, usize)>,
}

fn name_simple_branched_polyphenyl(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-28.6, PDF p. 295: this is an actual topology route for branched
    // assemblies of identical simple cycles. It enumerates the longest unbranched
    // assembly, compares its connection locants in citation order, and then
    // compares the remaining branch locants as one set. P-29.3.3/P-29.3.5
    // supplies the substituent form and P-14.3.2 supplies composite locants.
    let assembly = recognize_simple_cycle_assembly(graph)?;
    if assembly.adjacency.iter().all(|edges| edges.len() <= 2) {
        return Err(unsupported(
            "P-28.6 generic route requires a branched component tree",
        ));
    }
    let terminals = assembly
        .adjacency
        .iter()
        .enumerate()
        .filter_map(|(component, edges)| (edges.len() == 1).then_some(component))
        .collect::<Vec<_>>();
    let mut longest = 0usize;
    let mut candidates = Vec::new();
    for &start in &terminals {
        for &end in &terminals {
            if start >= end {
                continue;
            }
            let path = component_path(&assembly, start, end)
                .ok_or_else(|| invalid("P-28.6 component tree is disconnected".into()))?;
            if path.len() < longest {
                continue;
            }
            if path.len() > 6 {
                continue;
            }
            if path.len() > longest {
                longest = path.len();
                candidates.clear();
            }
            for path in [path.clone(), path.into_iter().rev().collect()] {
                if let Some(candidate) = simple_branched_candidate(&assembly, path)? {
                    candidates.push(candidate);
                }
            }
        }
    }
    if longest < 3 || candidates.is_empty() {
        return Err(unsupported(
            "P-28.6 generic route requires a branched identical-cycle assembly whose longest unbranched parent contains three through six rings and whose off-parent branches are unbranched",
        ));
    }
    candidates.sort_by(|left, right| {
        left.junction_key
            .cmp(&right.junction_key)
            .then_with(|| right.branch_key.len().cmp(&left.branch_key.len()))
            .then_with(|| left.branch_key.cmp(&right.branch_key))
            .then_with(|| left.name.cmp(&right.name))
    });
    let selected = candidates.remove(0);
    let reconstructed = graph_from_simple_candidate(&assembly.family, &selected)?;
    if graph.atoms.len() != reconstructed.atoms.len()
        || graph.bonds.len() != reconstructed.bonds.len()
        || !graph.is_isomorphic_to(&reconstructed).map_err(invalid)?
    {
        return Err(unsupported(
            "P-28.6 graph has attributes outside the simple branched assembly route",
        ));
    }
    Ok(selected.name)
}

fn name_unbranched_polyphenyl(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-28.3.1-.2, PDF pp. 291-293: three through six identical components
    // use their parent hydride, with benzene's exceptional `phenyl` word. Number both directions of
    // the component path and both directions within every ring, then compare
    // complete junction locants in citation order.
    let assembly = recognize_simple_cycle_assembly(graph)?;
    if assembly.components.len() > 6 || assembly.adjacency.iter().any(|edges| edges.len() > 2) {
        return Err(unsupported(
            "P-28.3.1 simple unbranched route requires three through six components",
        ));
    }
    let terminals = assembly
        .adjacency
        .iter()
        .enumerate()
        .filter_map(|(component, edges)| (edges.len() == 1).then_some(component))
        .collect::<Vec<_>>();
    if terminals.len() != 2 {
        return Err(unsupported(
            "P-28.3.2 component junctions do not form one unbranched path",
        ));
    }
    let path = component_path(&assembly, terminals[0], terminals[1])
        .ok_or_else(|| invalid("P-28.3.2 component path is disconnected".into()))?;
    let mut candidates = Vec::new();
    for path in [path.clone(), path.into_iter().rev().collect()] {
        let candidate = simple_branched_candidate(&assembly, path)?
            .ok_or_else(|| unsupported("P-28.3.2 path has a compound off-parent branch"))?;
        if !candidate.branch_key.is_empty() {
            return Err(unsupported(
                "P-28.3.2 unbranched path unexpectedly contains a branch",
            ));
        }
        let parent_locants = candidate
            .junction_key
            .iter()
            .enumerate()
            .map(|(index, (left, right))| {
                Ok(format!(
                    "{},{}",
                    composite_locant(index + 1, *left)?,
                    composite_locant(index + 2, *right)?
                ))
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?
            .join(":");
        let name = format!(
            "{parent_locants}-{}",
            render_simple_assembly_parent(&assembly.family, candidate.path.len())?
        );
        candidates.push((candidate.junction_key, candidate.path, name));
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0).then_with(|| left.2.cmp(&right.2)));
    let (junction_key, path, name) = candidates.remove(0);
    let junctions = junction_key
        .iter()
        .enumerate()
        .map(|(position, (left, right))| junction(position, *left, position + 1, *right))
        .collect::<Vec<_>>();
    let reconstructed = graph_from_family_junctions(&assembly.family, path.len(), &junctions)?;
    if graph.atoms.len() != reconstructed.atoms.len()
        || graph.bonds.len() != reconstructed.bonds.len()
        || !graph.is_isomorphic_to(&reconstructed).map_err(invalid)?
    {
        return Err(unsupported(
            "P-28.3.2 graph has attributes outside an unmodified polyphenyl assembly",
        ));
    }
    Ok(name)
}

fn recognize_simple_cycle_assembly(
    graph: &ChemicalGraphV1,
) -> Result<SimpleCycleAssembly, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if graph.components.len() != 1 {
        return Err(unsupported(
            "P-28.6 ring assembly must be one connected molecular component",
        ));
    }
    let bridges = bridge_bonds(graph);
    if bridges.len() < 2 {
        return Err(unsupported(
            "P-28.3/P-28.6 polyphenyl assembly requires at least three cyclic components",
        ));
    }
    if bridges
        .iter()
        .any(|index| graph.bonds[*index].kind != BondKind::Single)
    {
        return Err(unsupported(
            "P-28.6 simple identical-cycle route requires single assembly junctions",
        ));
    }
    let removed = bridges.iter().copied().collect::<HashSet<_>>();
    let components = atom_components_without_bonds(graph, &removed);
    if components.len() != bridges.len() + 1 {
        return Err(unsupported(
            "P-28.6 assembly junctions must form a component tree",
        ));
    }
    let atom_component = components
        .iter()
        .enumerate()
        .flat_map(|(component, atoms)| atoms.iter().map(move |atom| (*atom, component)))
        .collect::<HashMap<_, _>>();
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut numbering_options = Vec::with_capacity(components.len());
    let mut family = None;
    for atoms in &components {
        let (component_family, options) = simple_cycle_numberings(graph, atoms, &removed)?;
        if let Some(expected) = &family
            && expected != &component_family
        {
            return Err(unsupported(
                "P-28.6 generic route requires identical cyclic systems",
            ));
        }
        family = Some(component_family);
        numbering_options.push(options);
    }
    let mut edges = Vec::with_capacity(bridges.len());
    let mut adjacency = vec![Vec::new(); components.len()];
    for bridge in bridges {
        let bond = &graph.bonds[bridge];
        let left_atom = atom_index[bond.atoms[0].as_str()];
        let right_atom = atom_index[bond.atoms[1].as_str()];
        let left = atom_component[&left_atom];
        let right = atom_component[&right_atom];
        let edge_index = edges.len();
        edges.push(SimpleCycleAssemblyEdge {
            left,
            left_atom,
            right,
            right_atom,
        });
        adjacency[left].push(edge_index);
        adjacency[right].push(edge_index);
    }
    if adjacency.iter().any(Vec::is_empty) {
        return Err(unsupported("P-28 assembly contains an isolated component"));
    }
    Ok(SimpleCycleAssembly {
        family: family.ok_or_else(|| invalid("P-28.6 assembly has no cyclic component".into()))?,
        components,
        numbering_options,
        edges,
        adjacency,
    })
}

fn simple_cycle_numberings(
    graph: &ChemicalGraphV1,
    atoms: &[usize],
    removed: &HashSet<usize>,
) -> Result<(SimpleCycleFamily, Vec<HashMap<usize, usize>>), NamingFailure> {
    // P-28.3.1/P-28.6: each cyclic system keeps its conventional numbering.
    // Homocyclic simple rings admit every rotation/reflection; Hantzsch-Widman
    // rings instead import only the numberings allowed by the P-22 parent.
    if atoms.len() < 3 || atoms.len() > 20 {
        return Err(unsupported(
            "P-28.6 simple generic route requires a supported monocycle size",
        ));
    }
    let atom_set = atoms.iter().copied().collect::<HashSet<_>>();
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = HashMap::<usize, Vec<usize>>::new();
    let mut internal_bonds = 0usize;
    let mut bond_kinds = Vec::new();
    for (bond_index, bond) in graph.bonds.iter().enumerate() {
        if removed.contains(&bond_index) {
            continue;
        }
        let left = atom_index[bond.atoms[0].as_str()];
        let right = atom_index[bond.atoms[1].as_str()];
        if atom_set.contains(&left) && atom_set.contains(&right) {
            if !matches!(
                bond.kind,
                BondKind::Single | BondKind::Double | BondKind::Aromatic
            ) {
                return Err(unsupported(
                    "P-28.6 simple cyclic component contains an unsupported bond",
                ));
            }
            adjacency.entry(left).or_default().push(right);
            adjacency.entry(right).or_default().push(left);
            internal_bonds += 1;
            bond_kinds.push(bond.kind.clone());
        }
    }
    if internal_bonds != atoms.len()
        || atoms
            .iter()
            .any(|atom| adjacency.get(atom).map_or(0, Vec::len) != 2)
    {
        return Err(unsupported("P-28.6 component is not a simple monocycle"));
    }
    let all_carbon = atoms
        .iter()
        .all(|index| graph.atoms[*index].atomic_number == 6);
    let family = if all_carbon
        && atoms.len() == 6
        && bond_kinds.iter().all(|kind| {
            matches!(
                kind,
                BondKind::Single | BondKind::Double | BondKind::Aromatic
            )
        })
        && bond_kinds
            .iter()
            .any(|kind| matches!(kind, BondKind::Double | BondKind::Aromatic))
    {
        SimpleCycleFamily::Benzene
    } else if all_carbon
        && bond_kinds
            .iter()
            .all(|kind| matches!(kind, BondKind::Single))
    {
        SimpleCycleFamily::SaturatedCarbocycle(atoms.len())
    } else if !all_carbon && (3..=10).contains(&atoms.len()) {
        let component = isolated_component_parent_graph(graph, atoms, removed)?;
        let named = name_hantzsch_widman_graph(&component).map_err(invalid)?;
        // P-22.2.1/P-28.3.1: Hantzsch-Widman recognition supplies topology,
        // but the retained parent `pyridine` displaces `azine` in the
        // preferred ring-assembly name.
        if named.name == "azine" {
            SimpleCycleFamily::RetainedPyridine
        } else {
            SimpleCycleFamily::HantzschWidman {
                name: named.name,
                atom_count: atoms.len(),
            }
        }
    } else {
        return Err(unsupported(
            "P-28.6 simple generic route does not yet recognize this cyclic parent family",
        ));
    };
    let start = *atoms
        .iter()
        .min()
        .ok_or_else(|| invalid("empty cyclic component".into()))?;
    let first = adjacency[&start][0];
    let mut order = vec![start, first];
    while order.len() < atoms.len() {
        let current = *order.last().expect("cycle order is nonempty");
        let previous = order[order.len() - 2];
        let next = adjacency[&current]
            .iter()
            .copied()
            .find(|candidate| *candidate != previous)
            .ok_or_else(|| invalid("broken cyclic component".into()))?;
        if next == start {
            return Err(invalid(
                "P-28.6 component cycle closed before all atoms were visited".into(),
            ));
        }
        order.push(next);
    }
    if !adjacency[order.last().expect("cycle atoms")].contains(&start) {
        return Err(invalid("P-28.6 component cycle does not close".into()));
    }
    let options = match &family {
        SimpleCycleFamily::Benzene | SimpleCycleFamily::SaturatedCarbocycle(_) => {
            all_cycle_numberings(&order)
        }
        SimpleCycleFamily::RetainedPyridine | SimpleCycleFamily::HantzschWidman { .. } => {
            let component = isolated_component_parent_graph(graph, atoms, removed)?;
            let canonical_name = match &family {
                SimpleCycleFamily::RetainedPyridine => "azine",
                SimpleCycleFamily::HantzschWidman { name, .. } => name,
                _ => unreachable!("matched heterocycle family"),
            };
            let canonical = parse_hantzsch_widman_name(canonical_name)
                .map_err(invalid)?
                .graph;
            let mappings = isomorphism_assignments(&canonical, &component).map_err(invalid)?;
            let mut options = Vec::new();
            for mapping in mappings {
                let mut numbering = HashMap::new();
                for (canonical_index, component_index) in mapping.into_iter().enumerate() {
                    let locant = canonical.atoms[canonical_index]
                        .id
                        .strip_prefix('a')
                        .ok_or_else(|| {
                            invalid("P-22 Hantzsch-Widman atom lacks a locant id".into())
                        })?
                        .parse::<usize>()
                        .map_err(|error| invalid(error.to_string()))?;
                    numbering.insert(atoms[component_index], locant);
                }
                options.push(numbering);
            }
            if options.is_empty() {
                return Err(unsupported(
                    "P-22 Hantzsch-Widman numbering could not be mapped to the assembly component",
                ));
            }
            options
        }
    };
    Ok((family, options))
}

fn all_cycle_numberings(order: &[usize]) -> Vec<HashMap<usize, usize>> {
    let mut options = Vec::new();
    for start in 0..order.len() {
        for direction in [1isize, -1isize] {
            options.push(
                (0..order.len())
                    .map(|offset| {
                        let atom = order[((start as isize + direction * offset as isize)
                            .rem_euclid(order.len() as isize))
                            as usize];
                        (atom, offset + 1)
                    })
                    .collect(),
            );
        }
    }
    options
}

fn isolated_component_parent_graph(
    graph: &ChemicalGraphV1,
    atoms: &[usize],
    removed: &HashSet<usize>,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-28.1/P-28.3.1: identify the cyclic parent before assembly. Restore
    // the one hydrogen consumed at each direct assembly junction so the P-22
    // parent recognizer sees the isolated parent hydride, not a radical-like
    // fragment.
    let atom_set = atoms.iter().copied().collect::<HashSet<_>>();
    let atom_indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut component_atoms = atoms
        .iter()
        .map(|index| graph.atoms[*index].clone())
        .collect::<Vec<_>>();
    let local_index = component_atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), index))
        .collect::<HashMap<_, _>>();
    for bond_index in removed {
        let bond = &graph.bonds[*bond_index];
        for endpoint in &bond.atoms {
            let global = atom_indices[endpoint.as_str()];
            if atom_set.contains(&global) {
                let local = local_index[endpoint];
                component_atoms[local].implicit_hydrogens = component_atoms[local]
                    .implicit_hydrogens
                    .checked_add(1)
                    .ok_or_else(|| {
                        invalid("hydrogen overflow restoring cyclic component".into())
                    })?;
            }
        }
    }
    let component_bonds = graph
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(index, bond)| {
            (!removed.contains(&index)
                && bond
                    .atoms
                    .iter()
                    .all(|id| atom_set.contains(&atom_indices[id.as_str()])))
            .then_some(bond.clone())
        })
        .collect::<Vec<_>>();
    let output = ChemicalGraphV1 {
        schema: graph.schema.clone(),
        atoms: component_atoms,
        bonds: component_bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "isolated-ring-assembly-component".into(),
            atoms: atoms
                .iter()
                .map(|index| graph.atoms[*index].id.clone())
                .collect(),
            count: 1,
        }],
        assumptions: graph.assumptions.clone(),
    };
    output.validate().map_err(invalid)?;
    Ok(output)
}

fn bridge_bonds(graph: &ChemicalGraphV1) -> Vec<usize> {
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    graph
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(removed, bond)| {
            let start = atom_index[bond.atoms[0].as_str()];
            let target = atom_index[bond.atoms[1].as_str()];
            let mut seen = HashSet::from([start]);
            let mut queue = VecDeque::from([start]);
            while let Some(atom) = queue.pop_front() {
                for (bond_index, candidate) in graph.bonds.iter().enumerate() {
                    if bond_index == removed {
                        continue;
                    }
                    let left = atom_index[candidate.atoms[0].as_str()];
                    let right = atom_index[candidate.atoms[1].as_str()];
                    let next = if left == atom {
                        Some(right)
                    } else if right == atom {
                        Some(left)
                    } else {
                        None
                    };
                    if let Some(next) = next
                        && seen.insert(next)
                    {
                        queue.push_back(next);
                    }
                }
            }
            (!seen.contains(&target)).then_some(removed)
        })
        .collect()
}

fn atom_components_without_bonds(
    graph: &ChemicalGraphV1,
    removed: &HashSet<usize>,
) -> Vec<Vec<usize>> {
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for (bond_index, bond) in graph.bonds.iter().enumerate() {
        if removed.contains(&bond_index) {
            continue;
        }
        let left = atom_index[bond.atoms[0].as_str()];
        let right = atom_index[bond.atoms[1].as_str()];
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    let mut seen = HashSet::new();
    let mut components = Vec::new();
    for start in 0..graph.atoms.len() {
        if !seen.insert(start) {
            continue;
        }
        let mut queue = VecDeque::from([start]);
        let mut component = Vec::new();
        while let Some(atom) = queue.pop_front() {
            component.push(atom);
            for &next in &adjacency[atom] {
                if seen.insert(next) {
                    queue.push_back(next);
                }
            }
        }
        component.sort_unstable();
        components.push(component);
    }
    components
}

fn component_path(
    assembly: &SimpleCycleAssembly,
    start: usize,
    target: usize,
) -> Option<Vec<usize>> {
    let mut previous = vec![None; assembly.components.len()];
    let mut queue = VecDeque::from([start]);
    previous[start] = Some(start);
    while let Some(component) = queue.pop_front() {
        if component == target {
            break;
        }
        for edge_index in &assembly.adjacency[component] {
            let next = other_component(assembly.edges[*edge_index], component);
            if previous[next].is_none() {
                previous[next] = Some(component);
                queue.push_back(next);
            }
        }
    }
    previous[target]?;
    let mut path = vec![target];
    while *path.last()? != start {
        path.push(previous[*path.last()?]?);
    }
    path.reverse();
    Some(path)
}

fn other_component(edge: SimpleCycleAssemblyEdge, component: usize) -> usize {
    if edge.left == component {
        edge.right
    } else {
        edge.left
    }
}

fn edge_endpoint(edge: SimpleCycleAssemblyEdge, component: usize) -> usize {
    if edge.left == component {
        edge.left_atom
    } else {
        edge.right_atom
    }
}

fn edge_between(
    assembly: &SimpleCycleAssembly,
    left: usize,
    right: usize,
) -> Option<SimpleCycleAssemblyEdge> {
    assembly.adjacency[left].iter().find_map(|edge_index| {
        let edge = assembly.edges[*edge_index];
        (other_component(edge, left) == right).then_some(edge)
    })
}

fn simple_branched_candidate(
    assembly: &SimpleCycleAssembly,
    path: Vec<usize>,
) -> Result<Option<SimpleBranchedCandidate>, NamingFailure> {
    let path_set = path.iter().copied().collect::<HashSet<_>>();
    let mut atom_locants = vec![HashMap::new(); assembly.components.len()];
    let mut branch_key = Vec::new();
    for (position, &component) in path.iter().enumerate() {
        let incoming = (position > 0)
            .then(|| edge_between(assembly, component, path[position - 1]))
            .flatten()
            .map(|edge| edge_endpoint(edge, component));
        let outgoing = (position + 1 < path.len())
            .then(|| edge_between(assembly, component, path[position + 1]))
            .flatten()
            .map(|edge| edge_endpoint(edge, component));
        let branches = assembly.adjacency[component]
            .iter()
            .filter_map(|edge_index| {
                let edge = assembly.edges[*edge_index];
                let other = other_component(edge, component);
                (!path_set.contains(&other)).then_some((
                    edge_endpoint(edge, component),
                    other,
                    edge_endpoint(edge, other),
                ))
            })
            .collect::<Vec<_>>();
        let numbered = preferred_simple_cycle_numbering(
            &assembly.numbering_options[component],
            incoming,
            outgoing,
            &branches
                .iter()
                .map(|(atom, _, _)| *atom)
                .collect::<Vec<_>>(),
        );
        for (atom, locant) in &numbered {
            atom_locants[component].insert(*atom, *locant);
        }
        for (atom, branch, branch_atom) in branches {
            let Some((free_locant, internal_junctions)) =
                number_unbranched_branch(assembly, &path_set, branch, branch_atom)?
            else {
                return Ok(None);
            };
            branch_key.push(SimpleAssemblyBranch {
                parent_position: position + 1,
                parent_atom: numbered[&atom],
                free_locant,
                internal_junctions,
            });
        }
    }
    let mut junction_key = Vec::new();
    for position in 0..path.len() - 1 {
        let edge = edge_between(assembly, path[position], path[position + 1])
            .ok_or_else(|| invalid("P-28.6 selected path lacks a junction".into()))?;
        junction_key.push((
            atom_locants[path[position]][&edge_endpoint(edge, path[position])],
            atom_locants[path[position + 1]][&edge_endpoint(edge, path[position + 1])],
        ));
    }
    branch_key.sort_unstable();
    let name = if branch_key.is_empty() {
        String::new()
    } else {
        render_simple_branched_name(&assembly.family, path.len(), &junction_key, &branch_key)?
    };
    Ok(Some(SimpleBranchedCandidate {
        path,
        junction_key,
        branch_key,
        name,
    }))
}

fn preferred_simple_cycle_numbering(
    options: &[HashMap<usize, usize>],
    incoming: Option<usize>,
    outgoing: Option<usize>,
    branches: &[usize],
) -> HashMap<usize, usize> {
    let mut candidates = Vec::new();
    for mapping in options {
        let path_key = incoming
            .into_iter()
            .chain(outgoing)
            .map(|atom| mapping[&atom])
            .collect::<Vec<_>>();
        let mut branch_key = branches
            .iter()
            .map(|atom| mapping[atom])
            .collect::<Vec<_>>();
        branch_key.sort_unstable();
        let order = {
            let mut order = mapping
                .iter()
                .map(|(atom, locant)| (*locant, *atom))
                .collect::<Vec<_>>();
            order.sort_unstable();
            order
        };
        candidates.push((path_key, branch_key, order, mapping.clone()));
    }
    candidates.sort_by(|left, right| {
        left.0
            .cmp(&right.0)
            .then_with(|| left.1.cmp(&right.1))
            .then_with(|| left.2.cmp(&right.2))
    });
    candidates.remove(0).3
}

fn number_unbranched_branch(
    assembly: &SimpleCycleAssembly,
    parent_path: &HashSet<usize>,
    root: usize,
    free_valence_atom: usize,
) -> Result<Option<(usize, Vec<(usize, usize)>)>, NamingFailure> {
    // P-28.6, PDF p. 295, second example: an off-parent substituent may itself
    // be a ring assembly. Walk that component subtree from the atom carrying
    // the free valence and retain every internal junction so the P-29.3.5
    // substituent can be generated and reconstructed without a source-name
    // lookup.
    let mut components = vec![root];
    let mut previous = None;
    loop {
        let current = *components
            .last()
            .ok_or_else(|| invalid("P-28.6 branch path is empty".into()))?;
        let next = assembly.adjacency[current]
            .iter()
            .map(|edge_index| other_component(assembly.edges[*edge_index], current))
            .filter(|other| Some(*other) != previous && !parent_path.contains(other))
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [next] => {
                previous = Some(current);
                components.push(*next);
            }
            _ => return Ok(None),
        }
    }
    let mut locants = Vec::with_capacity(components.len());
    for (index, &component) in components.iter().enumerate() {
        let incoming_atom = if index == 0 {
            free_valence_atom
        } else {
            let edge = edge_between(assembly, component, components[index - 1])
                .ok_or_else(|| invalid("P-28.6 branch lacks its incoming junction".into()))?;
            edge_endpoint(edge, component)
        };
        let outgoing_atom = components
            .get(index + 1)
            .and_then(|next| edge_between(assembly, component, *next))
            .map(|edge| edge_endpoint(edge, component));
        let numbering = if index == 0 && outgoing_atom.is_some() {
            // P-29.3.5 and the printed [1,1′-biphenyl]-3-yl example: the
            // assembly junction fixes locant 1; the free valence is then
            // assigned within that numbered component.
            preferred_simple_cycle_numbering(
                &assembly.numbering_options[component],
                outgoing_atom,
                None,
                &[incoming_atom],
            )
        } else {
            preferred_simple_cycle_numbering(
                &assembly.numbering_options[component],
                Some(incoming_atom),
                outgoing_atom,
                &[],
            )
        };
        locants.push((numbering, incoming_atom, outgoing_atom));
    }
    let free_locant = locants[0].0[&free_valence_atom];
    let internal_junctions = (0..components.len().saturating_sub(1))
        .map(|index| {
            let edge = edge_between(assembly, components[index], components[index + 1])
                .ok_or_else(|| invalid("P-28.6 branch lacks an internal junction".into()))?;
            Ok((
                locants[index].0[&edge_endpoint(edge, components[index])],
                locants[index + 1].0[&edge_endpoint(edge, components[index + 1])],
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    Ok(Some((free_locant, internal_junctions)))
}

fn render_simple_branched_name(
    family: &SimpleCycleFamily,
    parent_count: usize,
    junctions: &[(usize, usize)],
    branches: &[SimpleAssemblyBranch],
) -> Result<String, NamingFailure> {
    // P-28.6, PDF p. 295: after the principal assembly is fixed, distinct
    // substituent groups are cited separately and the final tie-breaker is
    // alphanumerical order. Group only genuinely identical P-29.3.5
    // substituents; do not reject a valid assembly merely because two
    // off-parent branches expose different free-valence or junction locants.
    let mut grouped = HashMap::<String, Vec<(usize, usize)>>::new();
    for branch in branches {
        grouped
            .entry(render_simple_assembly_branch(family, branch)?)
            .or_default()
            .push((branch.parent_position, branch.parent_atom));
    }
    let mut groups = grouped.into_iter().collect::<Vec<_>>();
    groups.sort_by(|left, right| {
        compare_complete_substituent_prefix_names(&left.0, &right.0)
            .unwrap_or_else(|_| left.0.cmp(&right.0))
    });
    let prefix = groups
        .into_iter()
        .map(|(stem, mut locants)| {
            locants.sort_unstable();
            let locants = locants
                .into_iter()
                .map(|(component, atom)| composite_locant(component, atom))
                .collect::<Result<Vec<_>, _>>()?;
            let cited = if locants.len() == 1 {
                stem
            } else {
                format!(
                    "{}{stem}",
                    basic_numerical_term(locants.len()).map_err(invalid)?
                )
            };
            Ok(format!("{}-{cited}", locants.join(",")))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?
        .join("-");
    let parent_locants = junctions
        .iter()
        .enumerate()
        .map(|(index, (left, right))| {
            Ok(format!(
                "{},{}",
                composite_locant(index + 1, *left)?,
                composite_locant(index + 2, *right)?
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?
        .join(":");
    let parent = render_simple_assembly_parent(family, parent_count)?;
    Ok(format!("{prefix}-{parent_locants}-{parent}"))
}

fn render_simple_assembly_branch(
    family: &SimpleCycleFamily,
    branch: &SimpleAssemblyBranch,
) -> Result<String, NamingFailure> {
    if branch.internal_junctions.is_empty() {
        return family.substituent_name_at(branch.free_locant);
    }
    // P-28.6/P-29.3.5, PDF p. 295: the printed compound substituent is a
    // two-component benzene assembly. Keep its retained biphenyl component
    // locants and bracket the parent hydride before adding the free-valence
    // suffix.
    if matches!(family, SimpleCycleFamily::Benzene) && branch.internal_junctions.len() == 1 {
        let (left, right) = branch.internal_junctions[0];
        return Ok(format!(
            "([{left},{right}′-biphenyl]-{}-yl)",
            branch.free_locant
        ));
    }
    let component_count = branch.internal_junctions.len() + 1;
    if !(3..=6).contains(&component_count) {
        return Err(unsupported(
            "P-29.3.5 compound branch needs a three-through-six-component ring assembly",
        ));
    }
    let junctions = branch
        .internal_junctions
        .iter()
        .enumerate()
        .map(|(index, (left, right))| {
            Ok(format!(
                "{},{}",
                composite_locant(index + 1, *left)?,
                composite_locant(index + 2, *right)?
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?
        .join(":");
    let parent = render_simple_assembly_parent(family, component_count)?;
    // P-29.3.5, PDF p. 305: a locanted ring-assembly parent is bracketed
    // and loses terminal `e` before the free-valence suffix.
    let displayed_parent = parent.strip_suffix('e').unwrap_or(&parent);
    Ok(format!(
        "([{junctions}-{displayed_parent}]-{}-yl)",
        composite_locant(1, branch.free_locant)?
    ))
}

fn composite_locant(component: usize, atom: usize) -> Result<String, NamingFailure> {
    Ok(format!("{component}{}", superscript_number(atom)?))
}

fn superscript_number(number: usize) -> Result<String, NamingFailure> {
    let mut rendered = String::new();
    for digit in number.to_string().chars() {
        rendered.push(match digit {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            _ => return Err(invalid("nondecimal locant".into())),
        });
    }
    Ok(rendered)
}

fn graph_from_simple_candidate(
    family: &SimpleCycleFamily,
    candidate: &SimpleBranchedCandidate,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut junctions = Vec::new();
    for position in 0..candidate.path.len() - 1 {
        let left = candidate.path[position];
        let right = candidate.path[position + 1];
        let edge = edge_from_numbered_candidate(candidate, left, right)?;
        junctions.push(edge);
    }
    let mut next_component = candidate.path.len();
    for branch in &candidate.branch_key {
        junctions.push(junction(
            branch.parent_position - 1,
            branch.parent_atom,
            next_component,
            branch.free_locant,
        ));
        for (left_atom, right_atom) in &branch.internal_junctions {
            junctions.push(junction(
                next_component,
                *left_atom,
                next_component + 1,
                *right_atom,
            ));
            next_component += 1;
        }
        next_component += 1;
    }
    graph_from_family_junctions(family, next_component, &junctions)
}

fn edge_from_numbered_candidate(
    candidate: &SimpleBranchedCandidate,
    left: usize,
    right: usize,
) -> Result<JunctionSpec, NamingFailure> {
    let left_position = candidate
        .path
        .iter()
        .position(|component| *component == left)
        .ok_or_else(|| invalid("P-28.6 path component is absent".into()))?;
    let right_position = candidate
        .path
        .iter()
        .position(|component| *component == right)
        .ok_or_else(|| invalid("P-28.6 path component is absent".into()))?;
    let pair_index = left_position.min(right_position);
    let (left_atom, right_atom) = candidate.junction_key[pair_index];
    Ok(junction(
        left_position,
        left_atom,
        right_position,
        right_atom,
    ))
}

fn parse_unbranched_polyphenyl(name: &str) -> Result<P28RingAssemblyParse, NamingFailure> {
    // P-28.3.2 inverse for the topology-generated unbranched grammar.
    let (junction_text, assembly_parent) = name.split_once('-').ok_or_else(|| unsupported(name))?;
    let (family, component_count) = parse_simple_assembly_parent(assembly_parent)?;
    if !(3..=6).contains(&component_count) {
        return Err(unsupported(
            "P-28.3.2 polyphenyl parent must contain three through six rings",
        ));
    }
    let parent_junctions = junction_text
        .split(':')
        .map(|pair| {
            let (left, right) = pair
                .split_once(',')
                .ok_or_else(|| invalid("P-28.3.2 junction lacks two locants".into()))?;
            Ok((
                parse_composite_locant_for(left, family.atom_count())?,
                parse_composite_locant_for(right, family.atom_count())?,
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    if parent_junctions.len() + 1 != component_count {
        return Err(invalid(
            "P-28.3.2 junction count does not match the assembly term".into(),
        ));
    }
    let mut junctions = Vec::new();
    for (position, ((left_component, left_atom), (right_component, right_atom))) in
        parent_junctions.iter().copied().enumerate()
    {
        if left_component != position + 1 || right_component != position + 2 {
            return Err(invalid(
                "P-28.3.2 junctions are not cited in component order".into(),
            ));
        }
        junctions.push(junction(
            left_component - 1,
            left_atom,
            right_component - 1,
            right_atom,
        ));
    }
    let graph = graph_from_family_junctions(&family, component_count, &junctions)?;
    let canonical_name = name_unbranched_polyphenyl(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-28.3.2 polyphenyl; canonical form is {canonical_name}"
        )));
    }
    Ok(P28RingAssemblyParse {
        graph,
        canonical_name,
        decisions: unbranched_decisions(&family),
    })
}

fn parse_simple_branched_polyphenyl(name: &str) -> Result<P28RingAssemblyParse, NamingFailure> {
    // P-28.6/P-29.3.5 inverse for the topology-generated simple polyphenyl
    // grammar above.  The reconstructed graph is renamed and nonpreferred
    // locant choices are rejected rather than silently normalized.
    let (parent_boundary, assembly_parent) = find_simple_assembly_parent_suffix(name)?;
    let prefix_and_junctions = &name[..parent_boundary];
    let (branch_prefix, junction_text) = prefix_and_junctions
        .rsplit_once('-')
        .ok_or_else(|| invalid("P-28.6 parent lacks junction locants".into()))?;
    let (family, parent_count) = parse_simple_assembly_parent(assembly_parent)?;
    let branch_groups = parse_branched_prefix_groups(&family, branch_prefix)?;
    if !(3..=6).contains(&parent_count) {
        return Err(unsupported(
            "P-28.6 generic polyphenyl parent must contain three through six rings",
        ));
    }
    let parent_junctions = junction_text
        .split(':')
        .map(|pair| {
            let (left, right) = pair
                .split_once(',')
                .ok_or_else(|| invalid("P-28.6 junction lacks two locants".into()))?;
            Ok((
                parse_composite_locant_for(left, family.atom_count())?,
                parse_composite_locant_for(right, family.atom_count())?,
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    if parent_junctions.len() + 1 != parent_count {
        return Err(invalid(
            "P-28.6 junction count does not match the parent multiplier".into(),
        ));
    }
    let mut junctions = Vec::new();
    for (position, ((left_component, left_atom), (right_component, right_atom))) in
        parent_junctions.iter().copied().enumerate()
    {
        if left_component != position + 1 || right_component != position + 2 {
            return Err(invalid(
                "P-28.6 principal assembly junctions are not in citation order".into(),
            ));
        }
        junctions.push(junction(
            left_component - 1,
            left_atom,
            right_component - 1,
            right_atom,
        ));
    }
    let mut next_component = parent_count;
    for (branch_locants, parsed_substituent) in branch_groups {
        for (component, atom) in branch_locants {
            if component == 0 || component > parent_count {
                return Err(invalid(
                    "P-28.6 branch locant is outside the principal assembly".into(),
                ));
            }
            junctions.push(junction(
                component - 1,
                atom,
                next_component,
                parsed_substituent.free_locant(),
            ));
            for (left_atom, right_atom) in parsed_substituent.internal_junctions() {
                junctions.push(junction(
                    next_component,
                    *left_atom,
                    next_component + 1,
                    *right_atom,
                ));
                next_component += 1;
            }
            next_component += 1;
        }
    }
    let graph = graph_from_family_junctions(&family, next_component, &junctions)?;
    let canonical_name = name_simple_branched_polyphenyl(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-28.6 branched polyphenyl; canonical form is {canonical_name}"
        )));
    }
    Ok(P28RingAssemblyParse {
        graph,
        canonical_name,
        decisions: branched_decisions(&family),
    })
}

fn parse_branched_prefix_groups(
    family: &SimpleCycleFamily,
    value: &str,
) -> Result<Vec<(Vec<(usize, usize)>, ParsedBranchSubstituent)>, NamingFailure> {
    // P-28.6 permits separately cited substituent groups. A compound
    // P-29.3.5 prefix contains internal hyphens inside brackets/parentheses,
    // so split only at top-level hyphens and consume locant/substituent pairs.
    let mut separators = Vec::new();
    let mut round = 0usize;
    let mut square = 0usize;
    for (index, character) in value.char_indices() {
        match character {
            '(' => round += 1,
            ')' => {
                round = round
                    .checked_sub(1)
                    .ok_or_else(|| invalid("P-28.6 unmatched closing parenthesis".into()))?
            }
            '[' => square += 1,
            ']' => {
                square = square
                    .checked_sub(1)
                    .ok_or_else(|| invalid("P-28.6 unmatched closing bracket".into()))?
            }
            '-' if round == 0 && square == 0 => {
                separators.push(index);
            }
            _ => {}
        }
    }
    if round != 0 || square != 0 {
        return Err(invalid(
            "P-28.6 branched prefix has unclosed grouping punctuation".into(),
        ));
    }
    let mut groups = Vec::new();
    let mut cursor = 0usize;
    while cursor < value.len() {
        let locant_end = separators
            .iter()
            .copied()
            .find(|position| *position >= cursor)
            .ok_or_else(|| invalid("P-28.6 branched prefix lacks a substituent name".into()))?;
        let locants = value[cursor..locant_end]
            .split(',')
            .map(|locant| parse_composite_locant_for(locant, family.atom_count()))
            .collect::<Result<Vec<_>, _>>()?;
        let substituent_start = locant_end + 1;
        let next_group = separators
            .iter()
            .copied()
            .filter(|position| *position >= substituent_start)
            .find(|position| {
                let candidate_start = *position + 1;
                let Some(candidate_end) = separators
                    .iter()
                    .copied()
                    .find(|later| *later >= candidate_start)
                else {
                    return false;
                };
                value[candidate_start..candidate_end]
                    .split(',')
                    .all(|locant| parse_composite_locant_for(locant, family.atom_count()).is_ok())
            });
        let substituent_end = next_group.unwrap_or(value.len());
        let substituent =
            parse_branch_substituent(family, &value[substituent_start..substituent_end])?;
        if substituent.count() == 0 || substituent.count() != locants.len() {
            return Err(invalid(
                "P-28.6 substituent multiplier does not match its locants".into(),
            ));
        }
        groups.push((locants, substituent));
        cursor = match next_group {
            Some(position) => position + 1,
            None => value.len(),
        };
    }
    Ok(groups)
}

enum ParsedBranchSubstituent {
    Simple {
        count: usize,
        free_locant: usize,
    },
    Compound {
        free_locant: usize,
        internal_junctions: Vec<(usize, usize)>,
    },
}

impl ParsedBranchSubstituent {
    fn count(&self) -> usize {
        match self {
            Self::Simple { count, .. } => *count,
            Self::Compound { .. } => 1,
        }
    }

    fn free_locant(&self) -> usize {
        match self {
            Self::Simple { free_locant, .. } | Self::Compound { free_locant, .. } => *free_locant,
        }
    }

    fn internal_junctions(&self) -> &[(usize, usize)] {
        match self {
            Self::Simple { .. } => &[],
            Self::Compound {
                internal_junctions, ..
            } => internal_junctions,
        }
    }
}

fn parse_branch_substituent(
    family: &SimpleCycleFamily,
    value: &str,
) -> Result<ParsedBranchSubstituent, NamingFailure> {
    if let Some(parsed) = parse_biphenylyl_branch(family, value)? {
        return Ok(parsed);
    }
    if let Some(parsed) = parse_compound_assembly_branch(family, value)? {
        return Ok(parsed);
    }
    let (count, free_locant) = parse_simple_branch_substituent(family, value)?;
    Ok(ParsedBranchSubstituent::Simple { count, free_locant })
}

fn parse_compound_assembly_branch(
    family: &SimpleCycleFamily,
    value: &str,
) -> Result<Option<ParsedBranchSubstituent>, NamingFailure> {
    let Some(inner) = value
        .strip_prefix("([")
        .and_then(|rest| rest.strip_suffix("-yl)"))
    else {
        return Ok(None);
    };
    let (displayed_parent, free_text) = inner
        .split_once("]-")
        .ok_or_else(|| invalid("P-29.3.5 compound branch lacks a free-valence suffix".into()))?;
    let (junction_text, parent_stem) = displayed_parent
        .rsplit_once('-')
        .ok_or_else(|| invalid("P-29.3.5 compound branch lacks its assembly parent".into()))?;
    let parent_candidates = [parent_stem.to_owned(), format!("{parent_stem}e")];
    let (parsed_family, component_count) = parent_candidates
        .iter()
        .find_map(|candidate| parse_simple_assembly_parent(candidate).ok())
        .ok_or_else(|| {
            unsupported("P-29.3.5 compound branch parent is not a supported ring assembly")
        })?;
    if &parsed_family != family {
        return Err(invalid(
            "P-28.6 compound branch does not use the same cyclic system as its parent".into(),
        ));
    }
    let free = parse_composite_locant_for(free_text, family.atom_count())?;
    if free.0 != 1 {
        return Err(invalid(
            "P-29.3.5 compound branch numbering must begin at component one".into(),
        ));
    }
    let locants = junction_text
        .split(':')
        .map(|pair| {
            let (left, right) = pair
                .split_once(',')
                .ok_or_else(|| invalid("P-29.3.5 branch junction lacks two locants".into()))?;
            Ok((
                parse_composite_locant_for(left, family.atom_count())?,
                parse_composite_locant_for(right, family.atom_count())?,
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    if locants.len() + 1 != component_count {
        return Err(invalid(
            "P-29.3.5 branch junction count does not match its assembly parent".into(),
        ));
    }
    let mut internal_junctions = Vec::new();
    for (index, (left, right)) in locants.into_iter().enumerate() {
        if left.0 != index + 1 || right.0 != index + 2 {
            return Err(invalid(
                "P-29.3.5 branch junctions are not cited in component order".into(),
            ));
        }
        internal_junctions.push((left.1, right.1));
    }
    Ok(Some(ParsedBranchSubstituent::Compound {
        free_locant: free.1,
        internal_junctions,
    }))
}

fn parse_biphenylyl_branch(
    family: &SimpleCycleFamily,
    value: &str,
) -> Result<Option<ParsedBranchSubstituent>, NamingFailure> {
    // P-28.6/P-29.3.5, PDF p. 295 inverse of
    // `([1,1′-biphenyl]-3-yl)`. The prime belongs to the second retained
    // biphenyl component, while the final locant identifies the atom whose
    // free valence attaches the compound substituent to the principal
    // quinquephenyl assembly.
    if !value.starts_with("([") {
        return Ok(None);
    }
    if !matches!(family, SimpleCycleFamily::Benzene) {
        return Err(unsupported(
            "P-28.6 biphenylyl compound branches require benzene components",
        ));
    }
    let inner = value
        .strip_prefix("([")
        .and_then(|rest| rest.strip_suffix("-yl)"))
        .ok_or_else(|| invalid("P-28.6 bracketed compound substituent is malformed".into()))?;
    let (assembly, free_text) = inner
        .split_once("]-")
        .ok_or_else(|| invalid("P-28.6 compound substituent lacks a free-valence locant".into()))?;
    let junction_text = assembly
        .strip_suffix("-biphenyl")
        .ok_or_else(|| unsupported("P-28.6 compound branch is not a biphenyl parent"))?;
    let (left, right) = junction_text
        .split_once(',')
        .ok_or_else(|| invalid("P-28.6 biphenyl branch lacks two junction locants".into()))?;
    let left = left
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    let right = right
        .strip_suffix('′')
        .ok_or_else(|| invalid("P-28.6 second biphenyl locant lacks a prime".into()))?
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    let free_locant = free_text
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    if !(1..=6).contains(&left) || !(1..=6).contains(&right) || !(1..=6).contains(&free_locant) {
        return Err(invalid(
            "P-28.6 biphenylyl locants must lie within a benzene ring".into(),
        ));
    }
    Ok(Some(ParsedBranchSubstituent::Compound {
        free_locant,
        internal_junctions: vec![(left, right)],
    }))
}

fn parse_simple_assembly_parent(value: &str) -> Result<(SimpleCycleFamily, usize), NamingFailure> {
    // P-28.3.1/P-28.3.2: the Latin assembly term precedes either the
    // repeating parent hydride or exceptional `phenyl`. Restrict this generic
    // inverse to the same three-through-six component domain named by P-28.6.
    for component_count in 3..=6 {
        let assembly_term = assembly_numerical_term(component_count).map_err(invalid)?;
        let Some(parent) = value.strip_prefix(&assembly_term) else {
            continue;
        };
        let parent = parent
            .strip_prefix('(')
            .and_then(|name| name.strip_suffix(')'))
            .unwrap_or(parent);
        if parent == "phenyl" {
            return Ok((SimpleCycleFamily::Benzene, component_count));
        }
        if let Some(root) = parent
            .strip_prefix("cyclo")
            .and_then(|name| name.strip_suffix("ane"))
            && let Some(size) = (3..ALKANE_ROOTS.len()).find(|size| ALKANE_ROOTS[*size] == root)
        {
            return Ok((
                SimpleCycleFamily::SaturatedCarbocycle(size),
                component_count,
            ));
        }
        if let Ok(parsed) = parse_hantzsch_widman_name(parent) {
            return Ok((
                SimpleCycleFamily::HantzschWidman {
                    name: parsed.name,
                    atom_count: parsed.graph.atoms.len(),
                },
                component_count,
            ));
        }
    }
    Err(unsupported(
        "P-28 simple assembly parent is not a supported identical monocycle family",
    ))
}

fn render_simple_assembly_parent(
    family: &SimpleCycleFamily,
    component_count: usize,
) -> Result<String, NamingFailure> {
    let term = assembly_numerical_term(component_count).map_err(invalid)?;
    let parent = family.parent_name()?;
    if parent
        .chars()
        .next()
        .is_some_and(|character| character.is_ascii_digit())
    {
        Ok(format!("{term}({parent})"))
    } else {
        Ok(format!("{term}{parent}"))
    }
}

fn find_simple_assembly_parent_suffix(name: &str) -> Result<(usize, &str), NamingFailure> {
    let mut matches = Vec::new();
    for component_count in 3..=6 {
        let term = assembly_numerical_term(component_count).map_err(invalid)?;
        let marker = format!("-{term}");
        for (position, _) in name.match_indices(&marker) {
            let parent = &name[position + 1..];
            if parse_simple_assembly_parent(parent).is_ok() {
                matches.push((position, parent));
            }
        }
    }
    matches
        .into_iter()
        .max_by_key(|(position, _)| *position)
        .ok_or_else(|| unsupported("P-28.6 name lacks a supported principal assembly"))
}

fn parse_simple_branch_substituent(
    family: &SimpleCycleFamily,
    value: &str,
) -> Result<(usize, usize), NamingFailure> {
    if !matches!(family, SimpleCycleFamily::HantzschWidman { .. }) {
        let stem = family.substituent_name_at(1)?;
        if value == stem {
            return Ok((1, 1));
        }
        if let Some(multiplier) = value.strip_suffix(&stem) {
            return Ok((parse_basic_numerical_term(multiplier).map_err(invalid)?, 1));
        }
        return Err(unsupported(format!(
            "P-28.6 branch `{value}` is not derived from the repeated cyclic parent"
        )));
    }
    let mut matches = Vec::new();
    for locant in 1..=family.atom_count() {
        let stem = family.substituent_name_at(locant)?;
        if value == stem {
            matches.push((1, locant));
            continue;
        }
        if let Some(multiplier) = value.strip_suffix(&stem)
            && let Ok(count) = parse_basic_numerical_term(multiplier)
        {
            matches.push((count, locant));
        }
    }
    matches.sort_unstable();
    matches.dedup();
    match matches.as_slice() {
        [found] => Ok(*found),
        [] => Err(unsupported(format!(
            "P-28.6 branch `{value}` is not derived from the repeated cyclic parent"
        ))),
        _ => Err(invalid(format!(
            "P-28.6 branch `{value}` does not identify one free-valence locant"
        ))),
    }
}

fn parse_composite_locant_for(
    value: &str,
    maximum_atom_locant: usize,
) -> Result<(usize, usize), NamingFailure> {
    let boundary = value
        .find(|character: char| !character.is_ascii_digit())
        .ok_or_else(|| invalid("P-28.6 composite locant lacks a superscript".into()))?;
    let component = value[..boundary]
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    let mut atom = String::new();
    for character in value[boundary..].chars() {
        atom.push(match character {
            '⁰' => '0',
            '¹' => '1',
            '²' => '2',
            '³' => '3',
            '⁴' => '4',
            '⁵' => '5',
            '⁶' => '6',
            '⁷' => '7',
            '⁸' => '8',
            '⁹' => '9',
            _ => {
                return Err(invalid(
                    "P-28.6 composite locant contains a nonsuperscript atom locant".into(),
                ));
            }
        });
    }
    let atom = atom
        .parse::<usize>()
        .map_err(|error| invalid(error.to_string()))?;
    if component == 0 || !(1..=maximum_atom_locant).contains(&atom) {
        return Err(invalid(
            "P-28.6 composite locants must be positive and within the cyclic parent".into(),
        ));
    }
    Ok((component, atom))
}

fn large_branched_phane_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-28.6 final source example, PDF p. 296. P-26 expands the seven
    // benzene superatoms in the citation order 1,7,2,3,4,5,6, so primary
    // locants 3^6 and 4^4 are `amp4-a6` and `amp5-a4` in the attributed
    // graph. The two attached substituents retain their own P-29.3.5
    // component numbering.
    let mut graph = super::p26_phanes::parse_p26_phane_parent(LARGE_BRANCHED_PHANE_BASE)?.graph;
    for tag in ["b1", "b2", "t1", "t2", "t3"] {
        append_benzene(&mut graph, tag)?;
    }
    add_single_bond(&mut graph, "b1-a1", "b2-a1", "p28.6-biphenyl")?;
    add_single_bond(&mut graph, "amp4-a6", "b1-a4", "p28.6-biphenylyl")?;
    add_single_bond(&mut graph, "t1-a1", "t2-a1", "p28.6-ter-1")?;
    add_single_bond(&mut graph, "t2-a4", "t3-a1", "p28.6-ter-2")?;
    add_single_bond(&mut graph, "amp5-a4", "t1-a4", "p28.6-terphenyl")?;
    graph.components = vec![ComponentV1 {
        id: "p28.6-branched-phane".into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    }];
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn append_benzene(graph: &mut ChemicalGraphV1, tag: &str) -> Result<(), NamingFailure> {
    let benzene = parse_smiles("c1ccccc1").map_err(|error| invalid(error.to_string()))?;
    for mut atom in benzene.atoms {
        atom.id = format!("{tag}-{}", atom.id);
        graph.atoms.push(atom);
    }
    for mut bond in benzene.bonds {
        bond.id = format!("{tag}-{}", bond.id);
        bond.atoms = [
            format!("{tag}-{}", bond.atoms[0]),
            format!("{tag}-{}", bond.atoms[1]),
        ];
        graph.bonds.push(bond);
    }
    Ok(())
}

fn add_single_bond(
    graph: &mut ChemicalGraphV1,
    left: &str,
    right: &str,
    id: &str,
) -> Result<(), NamingFailure> {
    consume_hydrogen(graph, left)?;
    consume_hydrogen(graph, right)?;
    graph.bonds.push(BondV1 {
        id: id.into(),
        atoms: [left.into(), right.into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    Ok(())
}

fn consume_hydrogen(graph: &mut ChemicalGraphV1, id: &str) -> Result<(), NamingFailure> {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == id)
        .ok_or_else(|| invalid(format!("P-28.6 attachment atom {id} is absent")))?;
    atom.implicit_hydrogens = atom.implicit_hydrogens.checked_sub(1).ok_or_else(|| {
        invalid(format!(
            "P-28.6 attachment atom {id} has no removable hydrogen"
        ))
    })?;
    Ok(())
}

fn decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p28.6".into(),
            source_section: "P-28.6".into(),
            summary: "selected the longest preferred unbranched assembly and cited the remaining identical rings as substituents".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p29.3.5".into(),
            source_section: "P-29.3.5".into(),
            summary: "formed phenyl or ring-assembly substituent prefixes at the locants fixed by the P-28.6 comparison".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p14.3.2".into(),
            source_section: "P-14.3.2".into(),
            summary: "rendered primary assembly locants with superscript component locants".into(),
        },
    ]
}

fn branched_decisions(family: &SimpleCycleFamily) -> Vec<RuleDecision> {
    let mut output = decisions();
    if matches!(family, SimpleCycleFamily::SaturatedCarbocycle(_)) {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p29.3.3".into(),
            source_section: "P-29.3.3".into(),
            summary: "formed a monovalent saturated cyclic branch with its cycloalkyl prefix"
                .into(),
        });
    }
    if matches!(family, SimpleCycleFamily::HantzschWidman { .. }) {
        output.extend([
            RuleDecision {
                rule_id: "en.iupac2013.p22.2.2-p22.2.7".into(),
                source_section: "P-22.2.2/P-22.2.7".into(),
                summary:
                    "retained Hantzsch-Widman parent identity and conventional heterocycle numbering"
                        .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p29.3.4".into(),
                source_section: "P-29.3.4".into(),
                summary:
                    "formed the locanted mancude heterocycle branch by the parent-hydride suffix method"
                        .into(),
            },
        ]);
    }
    output
}

fn unbranched_decisions(family: &SimpleCycleFamily) -> Vec<RuleDecision> {
    let mut output = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p28.3.1".into(),
            source_section: "P-28.3.1".into(),
            summary:
                "selected composite junction locants by comparing the complete unbranched assembly numbering"
                    .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p14.3.2".into(),
            source_section: "P-14.3.2".into(),
            summary:
                "rendered component positions as primary locants and ring positions as superscripts"
                    .into(),
        },
        // P-52.2.7.2, PDF p. 454: the same P-28.3 graph numbering is the
        // preferred-name choice over the former serially primed system.
        RuleDecision {
            rule_id: "en.iupac2013.p-52.2.7.2".into(),
            source_section: "P-52.2.7.2".into(),
            summary:
                "selected composite locants rather than serially primed locants for an assembly of three through six identical rings"
                    .into(),
        },
    ];
    if matches!(family, SimpleCycleFamily::Benzene) {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p28.3.2".into(),
            source_section: "P-28.3.2".into(),
            summary:
                "used the exceptional phenyl component word for an assembly of three through six benzene rings"
                    .into(),
        });
    }
    if matches!(family, SimpleCycleFamily::HantzschWidman { .. }) {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p22.2.2-p22.2.7".into(),
            source_section: "P-22.2.2/P-22.2.7".into(),
            summary:
                "retained Hantzsch-Widman parent identity and conventional heterocycle numbering"
                    .into(),
        });
    }
    output
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-28.6 branched ring assemblies".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generic_p28_6_route_selects_the_lowest_parent_junction_set() {
        // P-28.6, PDF p. 295: for a central benzene bearing rings at
        // positions 1, 2, and 4, the adjacent pair supplies the preferred
        // unbranched terphenyl parent.  The remaining ring is therefore the
        // 2^4 phenyl substituent.  This topology is not one of the four
        // registered source examples.
        let graph = graph_from_junctions(
            4,
            &[
                junction(0, 1, 1, 1),
                junction(1, 2, 2, 1),
                junction(1, 4, 3, 1),
            ],
        )
        .unwrap();
        let name = "2⁴-phenyl-1¹,2¹:2²,3¹-terphenyl";
        assert_eq!(name_simple_branched_polyphenyl(&graph).unwrap(), name);
        let parsed = parse_simple_branched_polyphenyl(name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    }

    #[test]
    fn generic_p28_6_route_names_a_branched_saturated_ring_assembly() {
        // P-28.6, PDF p. 295 applies to identical cyclic systems, not only
        // benzene. This reviewer-created four-cyclopropane tree retains the
        // P-28.3.1 `tercyclopropane` parent and the P-29.3.3 cyclopropyl
        // substituent while applying the same principal-assembly criteria.
        let family = SimpleCycleFamily::SaturatedCarbocycle(3);
        let graph = graph_from_family_junctions(
            &family,
            4,
            &[
                junction(0, 1, 1, 1),
                junction(1, 2, 2, 1),
                junction(1, 3, 3, 1),
            ],
        )
        .unwrap();
        let name = "2³-cyclopropyl-1¹,2¹:2²,3¹-tercyclopropane";
        assert_eq!(name_simple_branched_polyphenyl(&graph).unwrap(), name);
        let parsed = parse_simple_branched_polyphenyl(name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    }

    #[test]
    fn generic_p28_6_route_reuses_hantzsch_widman_component_numbering() {
        // P-28.3.1/P-28.6: conventional numbering of each identical
        // heterocycle is fixed by P-22 before principal-assembly locants are
        // compared. The remaining triazine is therefore triazin-2-yl, not a
        // carbon-cycle-style unlocanted branch.
        let family = SimpleCycleFamily::HantzschWidman {
            name: "1,3,5-triazine".into(),
            atom_count: 6,
        };
        let graph = graph_from_family_junctions(
            &family,
            4,
            &[
                junction(0, 2, 1, 2),
                junction(1, 4, 2, 2),
                junction(1, 6, 3, 2),
            ],
        )
        .unwrap();
        let name = "2⁶-1,3,5-triazin-2-yl-1²,2²:2⁴,3²-ter(1,3,5-triazine)";
        assert_eq!(name_simple_branched_polyphenyl(&graph).unwrap(), name);
        let parsed = parse_simple_branched_polyphenyl(name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    }

    #[test]
    fn generic_p28_6_route_builds_the_printed_biphenylyl_branch() {
        // P-28.6, PDF p. 295: this formerly came from
        // `BRANCHED_ASSEMBLY_SOURCES`. The graph route must now choose the
        // quinquephenyl parent, number the two-ring off-parent subtree as
        // 1,1′-biphenyl, retain its free-valence locant 3, and invert the
        // complete name back to the same seven-ring graph.
        let graph = graph_from_junctions(
            7,
            &[
                junction(0, 1, 1, 1),
                junction(1, 3, 2, 1),
                junction(2, 3, 3, 1),
                junction(3, 3, 4, 1),
                junction(5, 1, 6, 1),
                junction(2, 5, 5, 3),
            ],
        )
        .unwrap();
        let name = "3⁵-([1,1′-biphenyl]-3-yl)-1¹,2¹:2³,3¹:3³,4¹:4³,5¹-quinquephenyl";
        assert_eq!(name_simple_branched_polyphenyl(&graph).unwrap(), name);
        let parsed = parse_simple_branched_polyphenyl(name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    }

    #[test]
    fn generic_p28_6_route_cites_nonidentical_branch_forms_separately() {
        // P-28.6, PDF p. 295: distinct P-29.3.5 substituent names are
        // separate prefixes; only identical substituents receive one
        // multiplicative prefix. This tree leaves both a phenyl and a
        // biphenylyl branch after selection of a six-ring diameter.
        let graph = graph_from_junctions(
            9,
            &[
                junction(0, 1, 1, 1),
                junction(1, 3, 2, 1),
                junction(2, 3, 3, 1),
                junction(3, 3, 4, 1),
                junction(4, 3, 5, 1),
                junction(2, 5, 6, 1),
                junction(3, 5, 7, 3),
                junction(7, 1, 8, 1),
            ],
        )
        .unwrap();
        let name = name_simple_branched_polyphenyl(&graph).unwrap();
        assert_eq!(
            name,
            "4⁵-([1,1′-biphenyl]-3-yl)-3⁵-phenyl-1¹,2¹:2³,3¹:3³,4¹:4³,5¹:5³,6¹-sexiphenyl"
        );
        let parsed = parse_simple_branched_polyphenyl(&name).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    }
}
