use crate::english::{name_hydrocarbon, parse_hydrocarbon_name};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P62AmineParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone)]
struct AttachedAmine {
    parent_atom_id: String,
    nitrogen_atom_index: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct AminePlacement {
    locant: usize,
}

pub fn name_p62_amine(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 7)
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "atom outside the neutral C/N primary amine slice",
        ));
    }

    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let amines = find_primary_amines(graph, &indexed)?;
    if amines.is_empty() {
        return Err(unsupported("no supported primary amine group"));
    }
    let parent = parent_after_removing_amines(graph, &amines)?;
    let parent_name = name_hydrocarbon(&parent)?;
    let placements = canonical_amine_placements(&parent, &amines)?;
    let name = render_amine_name(&parent_name.name, &placements)?;
    Ok(result(&placements, &name, parent_name.decisions))
}

pub fn parse_p62_amine(name: &str) -> Result<P62AmineParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-62 amine name has surrounding whitespace or is empty",
        ));
    }
    let (parent_name, placements) = parse_amine_name(name)?;
    let parent = parse_hydrocarbon_name(&parent_name)?;
    let graph = attach_amines_to_parent(parent.graph, &placements)?;
    let named = name_p62_amine(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-62 amine name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P62AmineParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn find_primary_amines(
    _graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<Vec<AttachedAmine>, NamingFailure> {
    let mut output = Vec::new();
    for (nitrogen, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        if atom.implicit_hydrogens != 2
            || atom.formal_charge != 0
            || indexed.adjacency[nitrogen].len() != 1
        {
            return Err(unsupported(
                "P-62 amine slice only supports terminal primary amine groups",
            ));
        }
        let carbon = indexed.adjacency[nitrogen][0];
        if indexed.atoms[carbon].atomic_number != 6
            || indexed.bond_kind(nitrogen, carbon) != Some(BondKind::Single)
        {
            return Err(unsupported(
                "P-62 amine slice requires primary amine attachment to carbon",
            ));
        }
        output.push(AttachedAmine {
            parent_atom_id: indexed.atoms[carbon].id.clone(),
            nitrogen_atom_index: nitrogen,
        });
    }
    Ok(output)
}

fn parent_after_removing_amines(
    graph: &ChemicalGraphV1,
    amines: &[AttachedAmine],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let nitrogen_ids = amines
        .iter()
        .map(|amine| graph.atoms[amine.nitrogen_atom_index].id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let parent_ids = amines
        .iter()
        .map(|amine| amine.parent_atom_id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let mut atoms = Vec::new();
    for atom in &graph.atoms {
        if nitrogen_ids.contains(atom.id.as_str()) {
            continue;
        }
        let mut atom = atom.clone();
        if parent_ids.contains(atom.id.as_str()) {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(1)
                .ok_or_else(|| invalid("parent carbon hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            !nitrogen_ids.contains(bond.atoms[0].as_str())
                && !nitrogen_ids.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn canonical_amine_placements(
    parent: &ChemicalGraphV1,
    amines: &[AttachedAmine],
) -> Result<Vec<AminePlacement>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(parent).map_err(invalid)?;
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    let mut candidates = acyclic_chain_numberings(&indexed, &carbons)?;
    if candidates.is_empty() {
        return Err(unsupported(
            "P-62 amine slice currently requires an unbranched alkane parent",
        ));
    }
    candidates.sort_by_key(|order| placement_key(order, &indexed, amines));
    let order = &candidates[0];
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, node)| (*node, position + 1))
        .collect::<std::collections::HashMap<_, _>>();
    let node_by_id = indexed
        .atoms
        .iter()
        .enumerate()
        .map(|(node, atom)| (atom.id.as_str(), node))
        .collect::<std::collections::HashMap<_, _>>();
    let mut placements = amines
        .iter()
        .map(|amine| {
            let parent_node = *node_by_id
                .get(amine.parent_atom_id.as_str())
                .ok_or_else(|| unsupported("P-62 amine parent atom disappeared"))?;
            Ok(AminePlacement {
                locant: *positions
                    .get(&parent_node)
                    .ok_or_else(|| unsupported("P-62 amine is not attached to selected parent"))?,
            })
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    placements.sort_by_key(|placement| placement.locant);
    Ok(placements)
}

fn placement_key(order: &[usize], indexed: &IndexedGraph, amines: &[AttachedAmine]) -> Vec<usize> {
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, node)| (*node, position + 1))
        .collect::<std::collections::HashMap<_, _>>();
    let mut locants = amines
        .iter()
        .filter_map(|amine| {
            order
                .iter()
                .find(|node| indexed.atoms[**node].id == amine.parent_atom_id.as_str())
                .and_then(|node| positions.get(node).copied())
        })
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn acyclic_chain_numberings(
    indexed: &IndexedGraph,
    carbons: &[usize],
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    let carbon_set = carbons
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let mut adjacency = std::collections::HashMap::<usize, Vec<usize>>::new();
    for &carbon in carbons {
        let neighbors = indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|node| carbon_set.contains(node))
            .collect::<Vec<_>>();
        if neighbors.len() > 2 {
            return Err(unsupported(
                "branched P-62 amine parent needs full parent selection",
            ));
        }
        adjacency.insert(carbon, neighbors);
    }
    if carbons.len() == 1 {
        return Ok(vec![vec![carbons[0]]]);
    }
    let ends = carbons
        .iter()
        .copied()
        .filter(|carbon| adjacency[carbon].len() <= 1)
        .collect::<Vec<_>>();
    if ends.len() != 2 {
        return Ok(Vec::new());
    }
    let forward = path_between(ends[0], ends[1], &adjacency);
    let mut reverse = forward.clone();
    reverse.reverse();
    Ok(vec![forward, reverse])
}

fn path_between(
    start: usize,
    target: usize,
    adjacency: &std::collections::HashMap<usize, Vec<usize>>,
) -> Vec<usize> {
    let mut path = vec![start];
    let mut previous = None;
    let mut current = start;
    while current != target {
        let Some(next) = adjacency[&current]
            .iter()
            .copied()
            .find(|node| Some(*node) != previous)
        else {
            break;
        };
        previous = Some(current);
        current = next;
        path.push(current);
    }
    path
}

fn render_amine_name(
    parent_name: &str,
    placements: &[AminePlacement],
) -> Result<String, NamingFailure> {
    let carbon_count = parent_size(parent_name)?;
    let locants = placements
        .iter()
        .map(|placement| placement.locant)
        .collect::<Vec<_>>();
    if locants.len() == 1 {
        let locant = locants[0];
        if carbon_count == 1 {
            return Ok("methanamine".into());
        }
        if carbon_count == 2 && locant == 1 {
            return Ok("ethanamine".into());
        }
        return Ok(format!(
            "{}an-{locant}-amine",
            ALKANE_ROOTS
                .get(carbon_count)
                .ok_or_else(|| unsupported("unsupported amine parent size"))?
        ));
    }
    let multiplier = MULTIPLIERS
        .get(locants.len())
        .ok_or_else(|| unsupported("too many amine suffix groups"))?;
    Ok(format!(
        "{parent_name}-{}-{}amine",
        comma_join(&locants),
        multiplier
    ))
}

fn parse_amine_name(name: &str) -> Result<(String, Vec<AminePlacement>), NamingFailure> {
    if name == "methanamine" {
        return Ok(("methane".into(), vec![AminePlacement { locant: 1 }]));
    }
    if name == "ethanamine" {
        return Ok(("ethane".into(), vec![AminePlacement { locant: 1 }]));
    }
    if let Some((stem, locant_text)) = name.strip_suffix("-amine").and_then(|stem| {
        stem.rsplit_once("-")
            .filter(|(left, right)| !left.is_empty() && !right.is_empty())
    }) {
        let locant = locant_text
            .parse::<usize>()
            .map_err(|_| invalid("invalid P-62 amine suffix locant"))?;
        let parent = parent_from_alkan_stem(stem)?;
        return Ok((parent, vec![AminePlacement { locant }]));
    }
    for count in (2..MULTIPLIERS.len()).rev() {
        let suffix = format!("-{}amine", MULTIPLIERS[count]);
        if let Some(stem) = name.strip_suffix(&suffix)
            && let Some((parent, locants)) = stem.rsplit_once('-')
        {
            let locants = locants
                .split(',')
                .map(|value| {
                    value
                        .parse::<usize>()
                        .map(|locant| AminePlacement { locant })
                        .map_err(|_| invalid("invalid P-62 polyamine suffix locant"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            if locants.len() != count {
                return Err(invalid("P-62 amine suffix multiplicity mismatch"));
            }
            return Ok((parent.into(), locants));
        }
    }
    Err(unsupported("unsupported P-62 primary amine suffix name"))
}

fn attach_amines_to_parent(
    mut graph: ChemicalGraphV1,
    placements: &[AminePlacement],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut seen = std::collections::HashSet::new();
    for placement in placements {
        if !seen.insert(placement.locant) {
            return Err(invalid("duplicate P-62 amine locant"));
        }
        if placement.locant == 0 || placement.locant > graph.atoms.len() {
            return Err(invalid("P-62 amine locant is outside the parent"));
        }
        let attach_index = placement.locant - 1;
        if graph.atoms[attach_index].atomic_number != 6
            || graph.atoms[attach_index].implicit_hydrogens == 0
        {
            return Err(invalid(
                "parent locant has no hydrogen available for amine substitution",
            ));
        }
        graph.atoms[attach_index].implicit_hydrogens -= 1;
        let next = graph.atoms.len() + 1;
        graph.atoms.push(AtomV1 {
            id: format!("a{next}"),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [graph.atoms[attach_index].id.clone(), format!("a{next}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(graph)
}

fn parent_size(parent_name: &str) -> Result<usize, NamingFailure> {
    for (carbons, root) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        if parent_name == format!("{root}ane") {
            return Ok(carbons);
        }
    }
    Err(unsupported("unsupported P-62 amine parent"))
}

fn parent_from_alkan_stem(stem: &str) -> Result<String, NamingFailure> {
    let root = stem
        .strip_suffix("an")
        .ok_or_else(|| unsupported("P-62 amine name must use an alkane parent stem"))?;
    for (carbons, candidate) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        if *candidate == root {
            return Ok(format!("{}ane", ALKANE_ROOTS[carbons]));
        }
    }
    Err(unsupported("unsupported P-62 amine parent stem"))
}

fn result(
    placements: &[AminePlacement],
    name: &str,
    mut decisions: Vec<RuleDecision>,
) -> NamingResult {
    let section = if placements.len() == 1 {
        "P-62.2.1"
    } else {
        "P-62.2.4"
    };
    let rule_id = if placements.len() == 1 {
        "en.iupac2013.p-62.2.1.primary-amine-suffix"
    } else {
        "en.iupac2013.p-62.2.4.primary-polyamine-suffix"
    };
    decisions.push(RuleDecision {
        rule_id: rule_id.into(),
        source_section: section.into(),
        summary:
            "used the amine suffix for a supported neutral primary alkane amine public API slice"
                .into(),
    });
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: vec![
            "This is a narrow public API subdomain for P-62.2.1/P-62.2.4 and is not whole-leaf completion.".into(),
        ],
    }
}

fn comma_join(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-62.2 primary alkane amine public API slice".into(),
    }
}
