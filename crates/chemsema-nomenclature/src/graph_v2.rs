use std::collections::{HashMap, HashSet};

use serde::{Deserialize, Serialize};

use crate::graph::{
    AtomV1, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, GraphAssumptionV1,
    StereoElementV1,
};

pub const CHEMICAL_GRAPH_V2_SCHEMA: &str = "chemsema-nomenclature/chemical-graph/2";

/// V2 preserves every V1 field and adds interactions whose identity cannot be represented by
/// pairwise bonds.  Interaction centers are unordered atom sets; their roles carry the chemical
/// direction.  Drawing conventions and nomenclature symbols (eta, kappa, mu) are deliberately not
/// stored in the graph.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ChemicalGraphV2 {
    pub schema: String,
    pub atoms: Vec<AtomV1>,
    pub bonds: Vec<BondV1>,
    pub stereo: Vec<StereoElementV1>,
    pub components: Vec<ComponentV1>,
    pub assumptions: Vec<GraphAssumptionV1>,
    pub interactions: Vec<MultiCenterInteractionV2>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct MultiCenterInteractionV2 {
    pub id: String,
    pub kind: InteractionKindV2,
    pub centers: Vec<InteractionCenterV2>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum InteractionKindV2 {
    /// Electron-pair donation from one center to one or more acceptor centers.
    Coordination,
    /// A bond delocalized over three or more atoms without a donor/acceptor direction.
    DelocalizedBond,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct InteractionCenterV2 {
    pub role: InteractionRoleV2,
    pub atoms: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum InteractionRoleV2 {
    Donor,
    Acceptor,
    Shared,
}

impl ChemicalGraphV2 {
    pub fn from_v1(graph: &ChemicalGraphV1) -> Self {
        Self {
            schema: CHEMICAL_GRAPH_V2_SCHEMA.into(),
            atoms: graph.atoms.clone(),
            bonds: graph.bonds.clone(),
            stereo: graph.stereo.clone(),
            components: graph.components.clone(),
            assumptions: graph.assumptions.clone(),
            interactions: Vec::new(),
        }
    }

    pub fn try_into_v1(self) -> Result<ChemicalGraphV1, String> {
        if !self.interactions.is_empty() {
            return Err(
                "ChemicalGraphV2 with multicenter interactions cannot be downgraded to V1".into(),
            );
        }
        let graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: self.atoms,
            bonds: self.bonds,
            stereo: self.stereo,
            components: self.components,
            assumptions: self.assumptions,
        };
        graph.validate()?;
        Ok(graph)
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.schema != CHEMICAL_GRAPH_V2_SCHEMA {
            return Err(format!("unsupported graph schema: {}", self.schema));
        }
        let v1 = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: self.atoms.clone(),
            bonds: self.bonds.clone(),
            stereo: self.stereo.clone(),
            components: self.components.clone(),
            assumptions: self.assumptions.clone(),
        };
        v1.validate_without_connectivity()?;

        let atom_ids: HashSet<&str> = self.atoms.iter().map(|atom| atom.id.as_str()).collect();
        let mut interaction_ids = HashSet::new();
        for interaction in &self.interactions {
            if interaction.id.is_empty() || !interaction_ids.insert(interaction.id.as_str()) {
                return Err(format!(
                    "empty or duplicate interaction id: {}",
                    interaction.id
                ));
            }
            if interaction.centers.len() < 2 {
                return Err(format!(
                    "interaction {} has fewer than two centers",
                    interaction.id
                ));
            }
            let mut used = HashSet::new();
            for center in &interaction.centers {
                if center.atoms.is_empty() {
                    return Err(format!(
                        "interaction {} has an empty center",
                        interaction.id
                    ));
                }
                for atom in &center.atoms {
                    if !atom_ids.contains(atom.as_str()) {
                        return Err(format!(
                            "interaction {} references missing atom {atom}",
                            interaction.id
                        ));
                    }
                    if !used.insert(atom.as_str()) {
                        return Err(format!(
                            "interaction {} repeats atom {atom} between centers",
                            interaction.id
                        ));
                    }
                }
            }
            match interaction.kind {
                InteractionKindV2::Coordination => {
                    let donors = interaction
                        .centers
                        .iter()
                        .filter(|c| c.role == InteractionRoleV2::Donor)
                        .count();
                    let acceptors = interaction
                        .centers
                        .iter()
                        .filter(|c| c.role == InteractionRoleV2::Acceptor)
                        .count();
                    if donors != 1
                        || acceptors == 0
                        || interaction
                            .centers
                            .iter()
                            .any(|c| c.role == InteractionRoleV2::Shared)
                    {
                        return Err(format!(
                            "coordination interaction {} requires one donor and one or more acceptors",
                            interaction.id
                        ));
                    }
                }
                InteractionKindV2::DelocalizedBond => {
                    if interaction
                        .centers
                        .iter()
                        .any(|c| c.role != InteractionRoleV2::Shared)
                        || used.len() < 3
                    {
                        return Err(format!(
                            "delocalized interaction {} requires at least three shared atoms",
                            interaction.id
                        ));
                    }
                }
            }
        }
        self.validate_component_connectivity()?;
        Ok(())
    }

    fn validate_component_connectivity(&self) -> Result<(), String> {
        let by_id: HashMap<&str, usize> = self
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect();
        let mut adjacency = vec![Vec::new(); self.atoms.len()];
        for bond in &self.bonds {
            let left = by_id[bond.atoms[0].as_str()];
            let right = by_id[bond.atoms[1].as_str()];
            adjacency[left].push(right);
            adjacency[right].push(left);
        }
        for interaction in &self.interactions {
            let participants = interaction
                .centers
                .iter()
                .flat_map(|center| center.atoms.iter())
                .map(|id| by_id[id.as_str()])
                .collect::<Vec<_>>();
            for &left in &participants {
                for &right in &participants {
                    if left != right {
                        adjacency[left].push(right);
                    }
                }
            }
        }
        for component in &self.components {
            let allowed: HashSet<usize> = component
                .atoms
                .iter()
                .map(|id| by_id[id.as_str()])
                .collect();
            let start = *allowed
                .iter()
                .next()
                .ok_or_else(|| format!("component {} has no atoms", component.id))?;
            let mut seen = HashSet::from([start]);
            let mut stack = vec![start];
            while let Some(node) = stack.pop() {
                for &neighbor in &adjacency[node] {
                    if allowed.contains(&neighbor) && seen.insert(neighbor) {
                        stack.push(neighbor);
                    }
                }
            }
            if seen != allowed {
                return Err(format!("component {} is disconnected", component.id));
            }
        }
        Ok(())
    }

    /// Attributed graph isomorphism including V2 interaction identities.
    pub fn is_isomorphic_to(&self, other: &Self) -> Result<bool, String> {
        self.validate()?;
        other.validate()?;
        let left_v1 = self.as_v1();
        let right_v1 = other.as_v1();
        if !left_v1.is_isomorphic_to(&right_v1)?
            || self.interactions.len() != other.interactions.len()
        {
            return Ok(false);
        }

        // P-12: with no multicenter interactions, V2 has exactly the
        // chemical identity already proved by V1, including all stereo,
        // component counts, dative directions and atomic attributes. Do not
        // enumerate a second unconstrained mapping for ordinary molecules.
        if self.interactions.is_empty() {
            return Ok(true);
        }

        // V1 deliberately does not expose its mapping.  V2 graphs used for interaction-bearing
        // structures are normally small, so enumerate attribute-compatible mappings and require
        // both pairwise bonds and normalized interactions to match.
        let mut candidates = Vec::new();
        for atom in &self.atoms {
            let matching = other
                .atoms
                .iter()
                .enumerate()
                .filter_map(|(index, candidate)| {
                    (atom.atomic_number == candidate.atomic_number
                        && atom.isotope == candidate.isotope
                        && atom.formal_charge == candidate.formal_charge
                        && atom.radical == candidate.radical
                        && atom.implicit_hydrogens == candidate.implicit_hydrogens)
                        .then_some(index)
                })
                .collect::<Vec<_>>();
            if matching.is_empty() {
                return Ok(false);
            }
            candidates.push(matching);
        }
        let mut order: Vec<usize> = (0..self.atoms.len()).collect();
        order.sort_by_key(|index| candidates[*index].len());
        let mut mapping = vec![None; self.atoms.len()];
        let mut used = vec![false; other.atoms.len()];
        Ok(search_mapping(
            0,
            &order,
            &candidates,
            &mut mapping,
            &mut used,
            self,
            other,
        ))
    }

    fn as_v1(&self) -> ChemicalGraphV1 {
        ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: self.atoms.clone(),
            bonds: self.bonds.clone(),
            stereo: self.stereo.clone(),
            components: self.components.clone(),
            assumptions: self.assumptions.clone(),
        }
    }
}

fn search_mapping(
    depth: usize,
    order: &[usize],
    candidates: &[Vec<usize>],
    mapping: &mut [Option<usize>],
    used: &mut [bool],
    left: &ChemicalGraphV2,
    right: &ChemicalGraphV2,
) -> bool {
    if depth == order.len() {
        return mapped_bonds_match(mapping, left, right)
            && mapped_interactions_match(mapping, left, right);
    }
    let node = order[depth];
    for &candidate in &candidates[node] {
        if used[candidate] {
            continue;
        }
        mapping[node] = Some(candidate);
        used[candidate] = true;
        if search_mapping(depth + 1, order, candidates, mapping, used, left, right) {
            return true;
        }
        used[candidate] = false;
        mapping[node] = None;
    }
    false
}

fn mapped_bonds_match(
    mapping: &[Option<usize>],
    left: &ChemicalGraphV2,
    right: &ChemicalGraphV2,
) -> bool {
    let left_index: HashMap<&str, usize> = left
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.as_str(), i))
        .collect();
    let right_index: HashMap<&str, usize> = right
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.as_str(), i))
        .collect();
    left.bonds.iter().all(|bond| {
        let a = mapping[left_index[bond.atoms[0].as_str()]].unwrap();
        let b = mapping[left_index[bond.atoms[1].as_str()]].unwrap();
        right.bonds.iter().any(|other| {
            let x = right_index[other.atoms[0].as_str()];
            let y = right_index[other.atoms[1].as_str()];
            let direction_matches = if bond.kind == crate::graph::BondKind::Dative
                && other.kind == crate::graph::BondKind::Dative
            {
                let left_direction = bond.dative_direction.as_deref().unwrap_or_default();
                let right_direction = other.dative_direction.as_deref().unwrap_or_default();
                let left_donor = if left_direction.starts_with(&format!("{}->", bond.atoms[0])) {
                    left_index[bond.atoms[0].as_str()]
                } else {
                    left_index[bond.atoms[1].as_str()]
                };
                let right_donor = if right_direction.starts_with(&format!("{}->", other.atoms[0])) {
                    x
                } else {
                    y
                };
                mapping[left_donor] == Some(right_donor)
            } else {
                bond.dative_direction.is_none() && other.dative_direction.is_none()
            };
            ((a == x && b == y) || (a == y && b == x))
                && bond.kind == other.kind
                && direction_matches
        })
    }) && left.bonds.len() == right.bonds.len()
}

fn mapped_interactions_match(
    mapping: &[Option<usize>],
    left: &ChemicalGraphV2,
    right: &ChemicalGraphV2,
) -> bool {
    let left_index: HashMap<&str, usize> = left
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.as_str(), i))
        .collect();
    let right_index: HashMap<&str, usize> = right
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.as_str(), i))
        .collect();
    let normalize_right = |interaction: &MultiCenterInteractionV2| {
        let mut centers = interaction
            .centers
            .iter()
            .map(|center| {
                let mut atoms = center
                    .atoms
                    .iter()
                    .map(|id| right_index[id.as_str()])
                    .collect::<Vec<_>>();
                atoms.sort_unstable();
                (center.role, atoms)
            })
            .collect::<Vec<_>>();
        centers.sort_by(|a, b| format!("{:?}{:?}", a.0, a.1).cmp(&format!("{:?}{:?}", b.0, b.1)));
        (interaction.kind, centers)
    };
    let right_normalized = right
        .interactions
        .iter()
        .map(normalize_right)
        .collect::<Vec<_>>();
    left.interactions.iter().all(|interaction| {
        let mut centers = interaction
            .centers
            .iter()
            .map(|center| {
                let mut atoms = center
                    .atoms
                    .iter()
                    .map(|id| mapping[left_index[id.as_str()]].unwrap())
                    .collect::<Vec<_>>();
                atoms.sort_unstable();
                (center.role, atoms)
            })
            .collect::<Vec<_>>();
        centers.sort_by(|a, b| format!("{:?}{:?}", a.0, a.1).cmp(&format!("{:?}{:?}", b.0, b.1)));
        right_normalized.contains(&(interaction.kind, centers))
    })
}
