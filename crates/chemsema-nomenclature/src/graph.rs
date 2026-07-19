use std::collections::{HashMap, HashSet};

use serde::{Deserialize, Serialize};

pub const CHEMICAL_GRAPH_V1_SCHEMA: &str = "chemsema-nomenclature/chemical-graph/1";

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ChemicalGraphV1 {
    pub schema: String,
    pub atoms: Vec<AtomV1>,
    pub bonds: Vec<BondV1>,
    pub stereo: Vec<StereoElementV1>,
    pub components: Vec<ComponentV1>,
    pub assumptions: Vec<GraphAssumptionV1>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AtomV1 {
    pub id: String,
    pub atomic_number: u8,
    pub isotope: Option<u16>,
    pub formal_charge: i16,
    pub radical: RadicalState,
    pub implicit_hydrogens: u8,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum RadicalState {
    None,
    Singlet,
    Doublet,
    Triplet,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BondV1 {
    pub id: String,
    pub atoms: [String; 2],
    pub kind: BondKind,
    pub dative_direction: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum BondKind {
    Single,
    Double,
    Triple,
    Quadruple,
    Aromatic,
    Dative,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StereoElementV1 {
    pub kind: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ComponentV1 {
    pub id: String,
    pub atoms: Vec<String>,
    pub count: u32,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GraphAssumptionV1 {
    pub code: String,
    #[serde(default)]
    pub detail: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct IndexedGraph {
    pub atoms: Vec<AtomV1>,
    pub adjacency: Vec<Vec<usize>>,
    bond_kinds: HashMap<(usize, usize), BondKind>,
    dative_directions: HashMap<(usize, usize), (usize, usize)>,
}

impl IndexedGraph {
    pub fn from_chemical_graph(graph: &ChemicalGraphV1) -> Result<Self, String> {
        if graph.schema != CHEMICAL_GRAPH_V1_SCHEMA {
            return Err(format!("unsupported graph schema: {}", graph.schema));
        }
        if graph.atoms.is_empty() {
            return Err("graph has no atoms".into());
        }
        let mut by_id = HashMap::new();
        for (index, atom) in graph.atoms.iter().enumerate() {
            if by_id.insert(atom.id.as_str(), index).is_some() {
                return Err(format!("duplicate atom id: {}", atom.id));
            }
        }
        let mut adjacency = vec![Vec::new(); graph.atoms.len()];
        let mut bond_kinds = HashMap::new();
        let mut dative_directions = HashMap::new();
        let mut bond_ids = HashSet::new();
        let mut endpoints = HashSet::new();
        for bond in &graph.bonds {
            if !bond_ids.insert(bond.id.as_str()) {
                return Err(format!("duplicate bond id: {}", bond.id));
            }
            let left = *by_id
                .get(bond.atoms[0].as_str())
                .ok_or_else(|| format!("bond {} references a missing atom", bond.id))?;
            let right = *by_id
                .get(bond.atoms[1].as_str())
                .ok_or_else(|| format!("bond {} references a missing atom", bond.id))?;
            if left == right {
                return Err(format!("bond {} is a self-loop", bond.id));
            }
            let pair = if left < right {
                (left, right)
            } else {
                (right, left)
            };
            if !endpoints.insert(pair) {
                return Err(format!("duplicate bond between {} and {}", pair.0, pair.1));
            }
            bond_kinds.insert(pair, bond.kind);
            match bond.kind {
                BondKind::Dative => {
                    let direction = bond
                        .dative_direction
                        .as_deref()
                        .ok_or_else(|| format!("dative bond {} has no direction", bond.id))?;
                    let forward = format!("{}->{}", bond.atoms[0], bond.atoms[1]);
                    let reverse = format!("{}->{}", bond.atoms[1], bond.atoms[0]);
                    let directed = if direction == forward {
                        (left, right)
                    } else if direction == reverse {
                        (right, left)
                    } else {
                        return Err(format!(
                            "dative bond {} direction must cite its two endpoints",
                            bond.id
                        ));
                    };
                    dative_directions.insert(pair, directed);
                }
                _ if bond.dative_direction.is_some() => {
                    return Err(format!("nondative bond {} has a dative direction", bond.id));
                }
                _ => {}
            }
            adjacency[left].push(right);
            adjacency[right].push(left);
        }

        if graph.components.is_empty() {
            return Err("graph has no components".into());
        }
        let mut component_atoms = HashSet::new();
        for component in &graph.components {
            if component.count == 0 {
                return Err(format!("component {} has zero count", component.id));
            }
            for id in &component.atoms {
                if !by_id.contains_key(id.as_str()) || !component_atoms.insert(id.as_str()) {
                    return Err(format!("invalid or repeated component atom: {id}"));
                }
            }
        }
        if component_atoms.len() != graph.atoms.len() {
            return Err("components do not cover every atom exactly once".into());
        }

        for neighbors in &mut adjacency {
            neighbors.sort_unstable();
        }
        Ok(Self {
            atoms: graph.atoms.clone(),
            adjacency,
            bond_kinds,
            dative_directions,
        })
    }

    pub fn is_connected(&self) -> bool {
        let mut seen = vec![false; self.atoms.len()];
        let mut stack = vec![0];
        seen[0] = true;
        while let Some(node) = stack.pop() {
            for &neighbor in &self.adjacency[node] {
                if !seen[neighbor] {
                    seen[neighbor] = true;
                    stack.push(neighbor);
                }
            }
        }
        seen.into_iter().all(|value| value)
    }

    pub fn bond_kind(&self, left: usize, right: usize) -> Option<BondKind> {
        let pair = if left < right {
            (left, right)
        } else {
            (right, left)
        };
        self.bond_kinds.get(&pair).copied()
    }

    fn dative_direction(&self, left: usize, right: usize) -> Option<(usize, usize)> {
        let pair = if left < right {
            (left, right)
        } else {
            (right, left)
        };
        self.dative_directions.get(&pair).copied()
    }
}

impl ChemicalGraphV1 {
    pub(crate) fn validate_without_connectivity(&self) -> Result<(), String> {
        let _ = IndexedGraph::from_chemical_graph(self)?;
        Ok(())
    }

    /// Validate the graph container and all reference-level invariants represented by V1.
    pub fn validate(&self) -> Result<(), String> {
        let indexed = IndexedGraph::from_chemical_graph(self)?;
        if self.components.len() == 1 && self.components[0].count == 1 && !indexed.is_connected() {
            return Err("single declared component is disconnected".into());
        }
        self.validate_without_connectivity()
    }

    /// Exact attributed-graph isomorphism. Atom ids, array order, bond ids, and component ids are
    /// intentionally ignored; chemical attributes and bond kinds are preserved.
    pub fn is_isomorphic_to(&self, other: &Self) -> Result<bool, String> {
        let left = IndexedGraph::from_chemical_graph(self)?;
        let right = IndexedGraph::from_chemical_graph(other)?;
        if left.atoms.len() != right.atoms.len() || self.bonds.len() != other.bonds.len() {
            return Ok(false);
        }
        if self.stereo != other.stereo || self.assumptions != other.assumptions {
            return Ok(false);
        }

        fn component_signatures(graph: &ChemicalGraphV1) -> HashMap<&str, (u32, usize)> {
            let mut output = HashMap::new();
            for component in &graph.components {
                for atom in &component.atoms {
                    output.insert(atom.as_str(), (component.count, component.atoms.len()));
                }
            }
            output
        }
        let left_components = component_signatures(self);
        let right_components = component_signatures(other);

        fn same_atom(left: &AtomV1, right: &AtomV1) -> bool {
            left.atomic_number == right.atomic_number
                && left.isotope == right.isotope
                && left.formal_charge == right.formal_charge
                && left.radical == right.radical
                && left.implicit_hydrogens == right.implicit_hydrogens
        }

        fn incident_signature(node: usize, graph: &IndexedGraph) -> Vec<u8> {
            let mut signature: Vec<u8> = graph.adjacency[node]
                .iter()
                .map(|neighbor| match graph.bond_kind(node, *neighbor) {
                    Some(BondKind::Single) => 1,
                    Some(BondKind::Double) => 2,
                    Some(BondKind::Triple) => 3,
                    Some(BondKind::Quadruple) => 4,
                    Some(BondKind::Aromatic) => 5,
                    Some(BondKind::Dative) => match graph.dative_direction(node, *neighbor) {
                        Some((donor, _)) if donor == node => 6,
                        Some(_) => 7,
                        None => 0,
                    },
                    None => 0,
                })
                .collect();
            signature.sort_unstable();
            signature
        }

        let mut candidates = Vec::with_capacity(left.atoms.len());
        for left_node in 0..left.atoms.len() {
            let signature = incident_signature(left_node, &left);
            let matches: Vec<usize> = (0..right.atoms.len())
                .filter(|right_node| {
                    same_atom(&left.atoms[left_node], &right.atoms[*right_node])
                        && left_components[left.atoms[left_node].id.as_str()]
                            == right_components[right.atoms[*right_node].id.as_str()]
                        && signature == incident_signature(*right_node, &right)
                })
                .collect();
            if matches.is_empty() {
                return Ok(false);
            }
            candidates.push(matches);
        }
        let mut order: Vec<usize> = (0..left.atoms.len()).collect();
        order.sort_by_key(|node| candidates[*node].len());
        let mut mapping = vec![None; left.atoms.len()];
        let mut used = vec![false; right.atoms.len()];

        fn search(
            depth: usize,
            order: &[usize],
            candidates: &[Vec<usize>],
            mapping: &mut [Option<usize>],
            used: &mut [bool],
            left: &IndexedGraph,
            right: &IndexedGraph,
        ) -> bool {
            if depth == order.len() {
                return true;
            }
            let left_node = order[depth];
            for &right_node in &candidates[left_node] {
                if used[right_node] {
                    continue;
                }
                let compatible = mapping.iter().enumerate().all(|(other_left, mapped)| {
                    let Some(other_right) = mapped else {
                        return true;
                    };
                    let left_kind = left.bond_kind(left_node, other_left);
                    let right_kind = right.bond_kind(right_node, *other_right);
                    left_kind == right_kind
                        && (left_kind != Some(BondKind::Dative)
                            || match (
                                left.dative_direction(left_node, other_left),
                                right.dative_direction(right_node, *other_right),
                            ) {
                                (Some((left_donor, _)), Some((right_donor, _))) => {
                                    (left_donor == left_node) == (right_donor == right_node)
                                }
                                _ => false,
                            })
                });
                if !compatible {
                    continue;
                }
                mapping[left_node] = Some(right_node);
                used[right_node] = true;
                if search(depth + 1, order, candidates, mapping, used, left, right) {
                    return true;
                }
                used[right_node] = false;
                mapping[left_node] = None;
            }
            false
        }

        Ok(search(
            0,
            &order,
            &candidates,
            &mut mapping,
            &mut used,
            &left,
            &right,
        ))
    }
}
