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
    Quartet,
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
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum StereoElementV1 {
    Tetrahedral {
        id: String,
        center: String,
        references: [StereoReferenceV1; 4],
        parity: TetrahedralParityV1,
    },
    DoubleBond {
        id: String,
        bond: String,
        left_reference: String,
        right_reference: String,
        relation: DoubleBondRelationV1,
    },
    EnhancedGroup {
        id: String,
        group_kind: EnhancedStereoKindV1,
        members: Vec<String>,
    },
    Extended {
        id: String,
        class: ExtendedStereoClassV1,
        descriptor: String,
        carriers: Vec<StereoCarrierV1>,
    },
    Conformation {
        id: String,
        descriptor: ConformationDescriptorV1,
        carriers: Vec<StereoCarrierV1>,
    },
    Unspecified {
        id: String,
        descriptor: UnspecifiedStereoDescriptorV1,
        carriers: Vec<StereoCarrierV1>,
    },
}

impl StereoElementV1 {
    fn id(&self) -> &str {
        match self {
            Self::Tetrahedral { id, .. }
            | Self::DoubleBond { id, .. }
            | Self::EnhancedGroup { id, .. }
            | Self::Extended { id, .. }
            | Self::Conformation { id, .. }
            | Self::Unspecified { id, .. } => id,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "value", rename_all = "camelCase")]
pub enum StereoReferenceV1 {
    Atom(String),
    ImplicitHydrogen,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum TetrahedralParityV1 {
    Clockwise,
    Anticlockwise,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum DoubleBondRelationV1 {
    Together,
    Opposite,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum EnhancedStereoKindV1 {
    Absolute,
    And,
    Or,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum ExtendedStereoClassV1 {
    RelativeConfiguration,
    PseudoasymmetricCenter,
    NontetrahedralCenter,
    PolyhedralCenter,
    Axial,
    Planar,
    Helical,
    Spiro,
    Phane,
    Fullerene,
    RingAssembly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum ConformationDescriptorV1 {
    Synperiplanar,
    Antiperiplanar,
    Synclinal,
    Anticlinal,
    Eclipsed,
    Staggered,
    Gauche,
    Bisecting,
    Eclipsing,
    SCis,
    STrans,
    Chair,
    Boat,
    TwistBoat,
    Envelope,
    HalfChair,
    Crown,
    Tub,
    In,
    Out,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum UnspecifiedStereoDescriptorV1 {
    LowerXi,
    CapitalXi,
    Wavy,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "value", rename_all = "camelCase")]
pub enum StereoCarrierV1 {
    Atom(String),
    Bond(String),
    AtomSet(Vec<String>),
    Axis([String; 2]),
    Plane(Vec<String>),
    Torsion([String; 4]),
    LonePair(String),
    DuplicateAtom(String),
    ConjugatedDoubleBondPair([String; 2]),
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

/// P-29.2/P-56.4: reserved GraphV1 extension code for open attachment
/// valences. GraphV1 predates a first-class `free_valences` field, so this
/// typed payload is stored in the existing extension/assumption list without
/// changing the serialized schema or breaking struct literals. The explicit
/// bond order is structural: two `Single` sites on one atom are `diyl`,
/// whereas one `Double` site is `ylidene`.
pub const FREE_VALENCE_TOPOLOGY_V1_CODE: &str = "chemsema.free-valence-topology.v1";

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum FreeValenceOrderV1 {
    Single,
    Double,
    Triple,
}

impl FreeValenceOrderV1 {
    pub fn bond_order(self) -> u8 {
        match self {
            Self::Single => 1,
            Self::Double => 2,
            Self::Triple => 3,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct FreeValenceSiteV1 {
    pub atom: String,
    pub order: FreeValenceOrderV1,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct FreeValenceTopologyV1 {
    pub sites: Vec<FreeValenceSiteV1>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct IndexedGraph {
    pub source: ChemicalGraphV1,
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
        let mut bonds_by_id = HashMap::new();
        let mut endpoints = HashSet::new();
        for bond in &graph.bonds {
            if !bond_ids.insert(bond.id.as_str()) {
                return Err(format!("duplicate bond id: {}", bond.id));
            }
            bonds_by_id.insert(bond.id.as_str(), bond);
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

        let mut stereo_ids = HashSet::new();
        let mut stereo_kinds = HashMap::new();
        for stereo in &graph.stereo {
            if stereo.id().is_empty() || !stereo_ids.insert(stereo.id()) {
                return Err(format!("empty or duplicate stereo id: {}", stereo.id()));
            }
            stereo_kinds.insert(
                stereo.id(),
                matches!(stereo, StereoElementV1::EnhancedGroup { .. }),
            );
        }
        for stereo in &graph.stereo {
            match stereo {
                StereoElementV1::Tetrahedral {
                    id,
                    center,
                    references,
                    ..
                } => {
                    if !by_id.contains_key(center.as_str()) {
                        return Err(format!(
                            "tetrahedral stereo {id} references a missing center"
                        ));
                    }
                    let mut atom_references = HashSet::new();
                    let mut implicit_hydrogens = 0usize;
                    for reference in references {
                        match reference {
                            StereoReferenceV1::Atom(atom) => {
                                if atom == center
                                    || !by_id.contains_key(atom.as_str())
                                    || !atom_references.insert(atom.as_str())
                                {
                                    return Err(format!(
                                        "tetrahedral stereo {id} has an invalid or repeated reference"
                                    ));
                                }
                            }
                            StereoReferenceV1::ImplicitHydrogen => implicit_hydrogens += 1,
                        }
                    }
                    if implicit_hydrogens > 1 {
                        return Err(format!(
                            "tetrahedral stereo {id} repeats the implicit-hydrogen reference"
                        ));
                    }
                }
                StereoElementV1::DoubleBond {
                    id,
                    bond,
                    left_reference,
                    right_reference,
                    ..
                } => {
                    let double_bond = bonds_by_id.get(bond.as_str()).ok_or_else(|| {
                        format!("double-bond stereo {id} references a missing bond")
                    })?;
                    if double_bond.kind != BondKind::Double {
                        return Err(format!(
                            "double-bond stereo {id} references a nondouble bond"
                        ));
                    }
                    let left = *by_id.get(double_bond.atoms[0].as_str()).unwrap();
                    let right = *by_id.get(double_bond.atoms[1].as_str()).unwrap();
                    let left_ref = *by_id.get(left_reference.as_str()).ok_or_else(|| {
                        format!("double-bond stereo {id} has a missing left reference")
                    })?;
                    let right_ref = *by_id.get(right_reference.as_str()).ok_or_else(|| {
                        format!("double-bond stereo {id} has a missing right reference")
                    })?;
                    let direct = adjacency[left].contains(&left_ref)
                        && adjacency[right].contains(&right_ref);
                    let reversed = adjacency[left].contains(&right_ref)
                        && adjacency[right].contains(&left_ref);
                    if left_ref == right_ref || (!direct && !reversed) {
                        return Err(format!(
                            "double-bond stereo {id} references must lie on opposite bond ends"
                        ));
                    }
                }
                StereoElementV1::EnhancedGroup { id, members, .. } => {
                    let mut unique = HashSet::new();
                    if members.is_empty()
                        || members.iter().any(|member| {
                            !unique.insert(member.as_str())
                                || !matches!(stereo_kinds.get(member.as_str()), Some(false))
                        })
                    {
                        return Err(format!(
                            "enhanced stereo group {id} has missing, repeated, or group members"
                        ));
                    }
                }
                StereoElementV1::Extended {
                    id,
                    descriptor,
                    carriers,
                    ..
                } => {
                    if descriptor.trim().is_empty() {
                        return Err(format!("extended stereo {id} has an empty descriptor"));
                    }
                    validate_stereo_carriers(id, carriers, &by_id, &bonds_by_id)?;
                }
                StereoElementV1::Conformation { id, carriers, .. } => {
                    validate_stereo_carriers(id, carriers, &by_id, &bonds_by_id)?;
                }
                StereoElementV1::Unspecified { id, carriers, .. } => {
                    validate_stereo_carriers(id, carriers, &by_id, &bonds_by_id)?;
                }
            }
        }
        graph.free_valence_topology_with_atoms(&by_id)?;

        for neighbors in &mut adjacency {
            neighbors.sort_unstable();
        }
        Ok(Self {
            source: graph.clone(),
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

fn validate_stereo_carriers(
    stereo_id: &str,
    carriers: &[StereoCarrierV1],
    atoms_by_id: &HashMap<&str, usize>,
    bonds_by_id: &HashMap<&str, &BondV1>,
) -> Result<(), String> {
    if carriers.is_empty() {
        return Err(format!("stereo {stereo_id} has no carriers"));
    }
    for carrier in carriers {
        match carrier {
            StereoCarrierV1::Atom(atom) => {
                if !atoms_by_id.contains_key(atom.as_str()) {
                    return Err(format!("stereo {stereo_id} references a missing atom"));
                }
            }
            StereoCarrierV1::LonePair(atom) | StereoCarrierV1::DuplicateAtom(atom) => {
                if !atoms_by_id.contains_key(atom.as_str()) {
                    return Err(format!(
                        "stereo {stereo_id} references a missing phantom atom carrier"
                    ));
                }
            }
            StereoCarrierV1::Bond(bond) => {
                if !bonds_by_id.contains_key(bond.as_str()) {
                    return Err(format!("stereo {stereo_id} references a missing bond"));
                }
            }
            StereoCarrierV1::ConjugatedDoubleBondPair(bonds) => {
                if bonds[0] == bonds[1]
                    || !bonds_by_id.contains_key(bonds[0].as_str())
                    || !bonds_by_id.contains_key(bonds[1].as_str())
                {
                    return Err(format!(
                        "stereo {stereo_id} has an invalid conjugated double-bond pair carrier"
                    ));
                }
            }
            StereoCarrierV1::AtomSet(atoms) | StereoCarrierV1::Plane(atoms) => {
                validate_atom_list(stereo_id, atoms, atoms_by_id)?;
            }
            StereoCarrierV1::Axis(atoms) => {
                validate_atom_list(stereo_id, atoms, atoms_by_id)?;
            }
            StereoCarrierV1::Torsion(atoms) => {
                validate_atom_list(stereo_id, atoms, atoms_by_id)?;
            }
        }
    }
    Ok(())
}

fn validate_atom_list(
    stereo_id: &str,
    atoms: &[String],
    atoms_by_id: &HashMap<&str, usize>,
) -> Result<(), String> {
    let mut unique = HashSet::new();
    if atoms.is_empty() {
        return Err(format!("stereo {stereo_id} contains an empty atom carrier"));
    }
    for atom in atoms {
        if !atoms_by_id.contains_key(atom.as_str()) || !unique.insert(atom.as_str()) {
            return Err(format!(
                "stereo {stereo_id} contains a missing or repeated atom carrier"
            ));
        }
    }
    Ok(())
}

impl ChemicalGraphV1 {
    fn free_valence_topology_with_atoms(
        &self,
        atoms_by_id: &HashMap<&str, usize>,
    ) -> Result<FreeValenceTopologyV1, String> {
        let mut entries = self
            .assumptions
            .iter()
            .filter(|entry| entry.code == FREE_VALENCE_TOPOLOGY_V1_CODE);
        let Some(entry) = entries.next() else {
            return Ok(FreeValenceTopologyV1::default());
        };
        if entries.next().is_some() {
            return Err("GraphV1 contains more than one free-valence topology payload".into());
        }
        let detail = entry
            .detail
            .as_deref()
            .ok_or_else(|| "GraphV1 free-valence topology has no payload".to_string())?;
        let topology: FreeValenceTopologyV1 = serde_json::from_str(detail)
            .map_err(|error| format!("invalid GraphV1 free-valence topology: {error}"))?;
        if topology.sites.is_empty() {
            return Err("GraphV1 free-valence topology must contain at least one site".into());
        }
        if topology
            .sites
            .iter()
            .any(|site| !atoms_by_id.contains_key(site.atom.as_str()))
        {
            return Err("GraphV1 free-valence topology references a missing atom".into());
        }
        Ok(topology)
    }

    /// Decode the typed open-valence topology carried by GraphV1.
    pub fn free_valence_topology(&self) -> Result<FreeValenceTopologyV1, String> {
        let atoms_by_id = self
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect();
        self.free_valence_topology_with_atoms(&atoms_by_id)
    }

    /// Replace the typed open-valence topology while preserving unrelated
    /// GraphV1 assumptions/extensions.
    pub fn set_free_valence_topology(
        &mut self,
        topology: FreeValenceTopologyV1,
    ) -> Result<(), String> {
        self.assumptions
            .retain(|entry| entry.code != FREE_VALENCE_TOPOLOGY_V1_CODE);
        if topology.sites.is_empty() {
            return Ok(());
        }
        let atoms_by_id = self
            .atoms
            .iter()
            .map(|atom| atom.id.as_str())
            .collect::<HashSet<_>>();
        if topology
            .sites
            .iter()
            .any(|site| !atoms_by_id.contains(site.atom.as_str()))
        {
            return Err("GraphV1 free-valence topology references a missing atom".into());
        }
        let detail = serde_json::to_string(&topology)
            .map_err(|error| format!("cannot serialize GraphV1 free-valence topology: {error}"))?;
        self.assumptions.push(GraphAssumptionV1 {
            code: FREE_VALENCE_TOPOLOGY_V1_CODE.into(),
            detail: Some(detail),
        });
        Ok(())
    }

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
        self.is_isomorphic_to_with_atom_colors(other,&HashMap::new(),&HashMap::new())
    }

    /// Exact chemical attributes plus independent mapped-position colors.
    /// Internal naming certificates use this without changing elements,
    /// isotope/charge/H, bonds, components or stereo to encode a locant.
    pub(crate) fn is_isomorphic_to_with_atom_colors(&self,other:&Self,left_colors:&HashMap<String,usize>,right_colors:&HashMap<String,usize>)->Result<bool,String> {
        if left_colors.keys().any(|id|!self.atoms.iter().any(|a|&a.id==id))
            ||right_colors.keys().any(|id|!other.atoms.iter().any(|a|&a.id==id)) {return Err("mapped-position color references an unknown atom".into());}
        // Source-backed naming routes frequently compare a graph with the
        // exact graph object reconstructed by the inverse parser. Avoid the
        // combinatorial search in that common case; the general ID-agnostic
        // isomorphism path below remains authoritative for reordered graphs.
        if self == other && left_colors==right_colors {
            return Ok(true);
        }
        let left = IndexedGraph::from_chemical_graph(self)?;
        let right = IndexedGraph::from_chemical_graph(other)?;
        if left.atoms.len() != right.atoms.len() || self.bonds.len() != other.bonds.len() {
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
        let left_free_valences = self.free_valence_topology()?;
        let right_free_valences = other.free_valence_topology()?;

        fn free_valence_signatures<'a>(
            graph: &'a ChemicalGraphV1,
            topology: &FreeValenceTopologyV1,
        ) -> HashMap<&'a str, Vec<FreeValenceOrderV1>> {
            let mut output = graph
                .atoms
                .iter()
                .map(|atom| (atom.id.as_str(), Vec::new()))
                .collect::<HashMap<_, _>>();
            for site in &topology.sites {
                output
                    .get_mut(site.atom.as_str())
                    .expect("validated free-valence atom")
                    .push(site.order);
            }
            for orders in output.values_mut() {
                orders.sort_unstable();
            }
            output
        }
        let left_free_valences = free_valence_signatures(self, &left_free_valences);
        let right_free_valences = free_valence_signatures(other, &right_free_valences);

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
                        && left_colors.get(&left.atoms[left_node].id).copied().unwrap_or(0)
                            ==right_colors.get(&right.atoms[*right_node].id).copied().unwrap_or(0)
                        && left_components[left.atoms[left_node].id.as_str()]
                            == right_components[right.atoms[*right_node].id.as_str()]
                        && left_free_valences[left.atoms[left_node].id.as_str()]
                            == right_free_valences[right.atoms[*right_node].id.as_str()]
                        && signature == incident_signature(*right_node, &right)
                })
                .collect();
            if matches.is_empty() {
                return Ok(false);
            }
            candidates.push(matches);
        }
        // A plain "fewest candidates first" order is catastrophically slow for
        // highly symmetric molecular cages: after choosing one atom it can keep
        // selecting unrelated atoms, so adjacency cannot prune the permutation
        // search.  Grow the order from the already selected frontier instead.
        // This is still exact (it only changes search order), but every new atom
        // in a connected component is constrained by as many mapped bonds as
        // possible.  P-27 fullerene cages are the motivating real-world case.
        let mut order = Vec::with_capacity(left.atoms.len());
        let mut selected = vec![false; left.atoms.len()];
        while order.len() < left.atoms.len() {
            let next = (0..left.atoms.len())
                .filter(|node| !selected[*node])
                .min_by_key(|node| {
                    let selected_neighbors = left.adjacency[*node]
                        .iter()
                        .filter(|neighbor| selected[**neighbor])
                        .count();
                    (
                        std::cmp::Reverse(selected_neighbors),
                        candidates[*node].len(),
                        std::cmp::Reverse(left.adjacency[*node].len()),
                        *node,
                    )
                })
                .expect("unselected graph node must exist");
            selected[next] = true;
            order.push(next);
        }
        let mut mapping = vec![None; left.atoms.len()];
        let mut used = vec![false; right.atoms.len()];

        struct IsomorphismSearch<'a> {
            order: &'a [usize],
            candidates: &'a [Vec<usize>],
            left: &'a IndexedGraph,
            right: &'a IndexedGraph,
            left_graph: &'a ChemicalGraphV1,
            right_graph: &'a ChemicalGraphV1,
        }

        fn search(
            depth: usize,
            mapping: &mut [Option<usize>],
            used: &mut [bool],
            context: &IsomorphismSearch<'_>,
        ) -> bool {
            if depth == context.order.len() {
                return stereo_isomorphic(context.left_graph, context.right_graph, mapping);
            }
            let left_node = context.order[depth];
            for &right_node in &context.candidates[left_node] {
                if used[right_node] {
                    continue;
                }
                let compatible = mapping.iter().enumerate().all(|(other_left, mapped)| {
                    let Some(other_right) = mapped else {
                        return true;
                    };
                    let left_kind = context.left.bond_kind(left_node, other_left);
                    let right_kind = context.right.bond_kind(right_node, *other_right);
                    left_kind == right_kind
                        && (left_kind != Some(BondKind::Dative)
                            || match (
                                context.left.dative_direction(left_node, other_left),
                                context.right.dative_direction(right_node, *other_right),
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
                if search(depth + 1, mapping, used, context) {
                    return true;
                }
                used[right_node] = false;
                mapping[left_node] = None;
            }
            false
        }

        let context = IsomorphismSearch {
            order: &order,
            candidates: &candidates,
            left: &left,
            right: &right,
            left_graph: self,
            right_graph: other,
        };
        Ok(search(0, &mut mapping, &mut used, &context))
    }
}

fn stereo_isomorphic(
    left: &ChemicalGraphV1,
    right: &ChemicalGraphV1,
    mapping: &[Option<usize>],
) -> bool {
    if left.stereo.len() != right.stereo.len() {
        return false;
    }
    let left_atoms: HashMap<&str, usize> = left
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let right_atoms: HashMap<&str, usize> = right
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mapped = |id: &str| {
        left_atoms
            .get(id)
            .and_then(|index| mapping[*index])
            .unwrap_or(usize::MAX)
    };
    let identity = |id: &str| *right_atoms.get(id).unwrap_or(&usize::MAX);
    let left_signatures = stereo_signatures(left, &mapped);
    let right_signatures = stereo_signatures(right, &identity);
    left_signatures == right_signatures
}

fn stereo_signatures<F>(graph: &ChemicalGraphV1, atom: &F) -> (Vec<String>, Vec<String>)
where
    F: Fn(&str) -> usize,
{
    let bonds: HashMap<&str, &BondV1> = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect();
    let adjacency = IndexedGraph::from_chemical_graph(graph).ok();
    let atom_indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, value)| (value.id.as_str(), index))
        .collect();
    let mut base_by_id = HashMap::new();
    for stereo in &graph.stereo {
        let signature = match stereo {
            StereoElementV1::Tetrahedral {
                center,
                references,
                parity,
                ..
            } => {
                // Parity is relative to this ordered reference tuple. Use
                // the shared candidate mapping on both sides. Each exchange
                // changes the orientation once, including a virtual H.
                let mut refs = references.each_ref().map(|reference| match reference {
                    StereoReferenceV1::Atom(id) => Some(atom(id)),
                    StereoReferenceV1::ImplicitHydrogen => None,
                });
                let mut clockwise = *parity == TetrahedralParityV1::Clockwise;
                for i in 1..refs.len() {
                    let mut j = i;
                    while j > 0 && refs[j - 1] > refs[j] {
                        refs.swap(j - 1, j);
                        clockwise = !clockwise;
                        j -= 1;
                    }
                }
                Some(format!("T:{}:{refs:?}:{clockwise}", atom(center)))
            }
            StereoElementV1::DoubleBond {
                bond,
                left_reference,
                right_reference,
                relation,
                ..
            } => {
                let bond = bonds[bond.as_str()];
                let indexed = adjacency
                    .as_ref()
                    .expect("validated stereo graph has an indexed representation");
                let left = atom_indices[bond.atoms[0].as_str()];
                let left_ref = atom_indices[left_reference.as_str()];
                let mut pairs = if indexed.adjacency[left].contains(&left_ref) {
                    vec![
                        (atom(&bond.atoms[0]), atom(left_reference)),
                        (atom(&bond.atoms[1]), atom(right_reference)),
                    ]
                } else {
                    vec![
                        (atom(&bond.atoms[0]), atom(right_reference)),
                        (atom(&bond.atoms[1]), atom(left_reference)),
                    ]
                };
                pairs.sort_unstable();
                Some(format!("D:{pairs:?}:{relation:?}"))
            }
            StereoElementV1::EnhancedGroup { .. } => None,
            StereoElementV1::Extended {
                class,
                descriptor,
                carriers,
                ..
            } => {
                let mut carriers = carriers
                    .iter()
                    .map(|carrier| carrier_signature(carrier, graph, atom))
                    .collect::<Vec<_>>();
                carriers.sort();
                Some(format!("X:{class:?}:{descriptor}:{carriers:?}"))
            }
            StereoElementV1::Conformation {
                descriptor,
                carriers,
                ..
            } => {
                let mut carriers = carriers
                    .iter()
                    .map(|carrier| carrier_signature(carrier, graph, atom))
                    .collect::<Vec<_>>();
                carriers.sort();
                Some(format!("C:{descriptor:?}:{carriers:?}"))
            }
            StereoElementV1::Unspecified {
                descriptor,
                carriers,
                ..
            } => {
                let mut carriers = carriers
                    .iter()
                    .map(|carrier| carrier_signature(carrier, graph, atom))
                    .collect::<Vec<_>>();
                carriers.sort();
                Some(format!("U:{descriptor:?}:{carriers:?}"))
            }
        };
        if let Some(signature) = signature {
            base_by_id.insert(stereo.id(), signature);
        }
    }
    let mut base: Vec<String> = base_by_id.values().cloned().collect();
    base.sort();
    let mut groups = Vec::new();
    for stereo in &graph.stereo {
        if let StereoElementV1::EnhancedGroup {
            group_kind,
            members,
            ..
        } = stereo
        {
            let mut member_signatures: Vec<String> = members
                .iter()
                .map(|member| base_by_id.get(member.as_str()).cloned().unwrap_or_default())
                .collect();
            member_signatures.sort();
            groups.push(format!("G:{group_kind:?}:{member_signatures:?}"));
        }
    }
    groups.sort();
    (base, groups)
}

fn carrier_signature<F>(carrier: &StereoCarrierV1, graph: &ChemicalGraphV1, atom: &F) -> String
where
    F: Fn(&str) -> usize,
{
    match carrier {
        StereoCarrierV1::Atom(id) => format!("A:{}", atom(id)),
        StereoCarrierV1::Bond(id) => graph
            .bonds
            .iter()
            .find(|bond| bond.id == *id)
            .map(|bond| {
                let mut ends = [atom(&bond.atoms[0]), atom(&bond.atoms[1])];
                ends.sort();
                format!("B:{ends:?}:{:?}", bond.kind)
            })
            .unwrap_or_else(|| "B:missing".into()),
        StereoCarrierV1::AtomSet(ids) => {
            let mut mapped = ids.iter().map(|id| atom(id)).collect::<Vec<_>>();
            mapped.sort_unstable();
            format!("S:{mapped:?}")
        }
        StereoCarrierV1::Axis(ids) => {
            let mut mapped = [atom(&ids[0]), atom(&ids[1])];
            mapped.sort();
            format!("AX:{mapped:?}")
        }
        StereoCarrierV1::Plane(ids) => {
            let mut mapped = ids.iter().map(|id| atom(id)).collect::<Vec<_>>();
            mapped.sort_unstable();
            format!("PL:{mapped:?}")
        }
        StereoCarrierV1::Torsion(ids) => {
            format!(
                "TO:[{},{},{},{}]",
                atom(&ids[0]),
                atom(&ids[1]),
                atom(&ids[2]),
                atom(&ids[3])
            )
        }
        StereoCarrierV1::LonePair(id) => format!("LP:{}", atom(id)),
        StereoCarrierV1::DuplicateAtom(id) => format!("DU:{}", atom(id)),
        StereoCarrierV1::ConjugatedDoubleBondPair(ids) => {
            let mut mapped = ids
                .iter()
                .map(|id| {
                    graph
                        .bonds
                        .iter()
                        .find(|bond| bond.id == *id)
                        .map(|bond| {
                            let mut ends = [atom(&bond.atoms[0]), atom(&bond.atoms[1])];
                            ends.sort();
                            format!("{ends:?}:{:?}", bond.kind)
                        })
                        .unwrap_or_else(|| "missing".into())
                })
                .collect::<Vec<_>>();
            mapped.sort();
            format!("DBP:{mapped:?}")
        }
    }
}
