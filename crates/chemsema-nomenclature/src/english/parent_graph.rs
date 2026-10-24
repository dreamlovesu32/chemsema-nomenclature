//! Language-neutral skeletal graph bridge used by the English parent-hydride rules.
//!
//! The indices in `ParentHydrideSkeleton` are normative locants only when a naming
//! rule has assigned them. Conversion from `ChemicalGraphV1` never treats input
//! atom ids or array positions as nomenclatural priority.

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};

use super::fundamentals::Element;
use super::parent_hydrides::standard_mononuclear_hydride;
use super::polycycles::{PolyspiroDescriptor, VonBaeyerDescriptor, order_secondary_bridges};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ParentHydrideAtom {
    pub element: Element,
    pub bonding_number: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ParentHydrideBond {
    pub atoms: [usize; 2],
    pub kind: BondKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParentHydrideSkeleton {
    pub atoms: Vec<ParentHydrideAtom>,
    pub bonds: Vec<ParentHydrideBond>,
}

impl ParentHydrideSkeleton {
    pub fn mononuclear(element: Element, bonding_number: u8) -> Result<Self, String> {
        if bonding_number == 0 {
            return Err("parent-hydride bonding number must be positive".into());
        }
        Ok(Self {
            atoms: vec![ParentHydrideAtom {
                element,
                bonding_number,
            }],
            bonds: Vec::new(),
        })
    }

    pub fn chain(atoms: &[ParentHydrideAtom]) -> Result<Self, String> {
        if atoms.is_empty() {
            return Err("parent-hydride chain cannot be empty".into());
        }
        let bonds = (0..atoms.len().saturating_sub(1))
            .map(|left| ParentHydrideBond {
                atoms: [left, left + 1],
                kind: BondKind::Single,
            })
            .collect();
        let skeleton = Self {
            atoms: atoms.to_vec(),
            bonds,
        };
        skeleton.validate()?;
        Ok(skeleton)
    }

    pub fn cycle(atoms: &[ParentHydrideAtom], kinds: &[BondKind]) -> Result<Self, String> {
        if atoms.len() < 3 || kinds.len() != atoms.len() {
            return Err("parent-hydride cycle requires one bond kind per ring atom".into());
        }
        let bonds = (0..atoms.len())
            .map(|left| ParentHydrideBond {
                atoms: [left, (left + 1) % atoms.len()],
                kind: kinds[left],
            })
            .collect();
        let skeleton = Self {
            atoms: atoms.to_vec(),
            bonds,
        };
        skeleton.validate()?;
        Ok(skeleton)
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.atoms.is_empty() {
            return Err("parent-hydride skeleton has no atoms".into());
        }
        let mut valence = vec![0u16; self.atoms.len()];
        let mut endpoints = std::collections::BTreeSet::new();
        for bond in &self.bonds {
            let [left, right] = bond.atoms;
            if left == right || left >= self.atoms.len() || right >= self.atoms.len() {
                return Err("parent-hydride bond has invalid endpoints".into());
            }
            let pair = [left.min(right), left.max(right)];
            if !endpoints.insert(pair) {
                return Err("parent-hydride skeleton has a duplicate bond".into());
            }
            let order = bond_order(bond.kind)?;
            valence[left] += u16::from(order);
            valence[right] += u16::from(order);
        }
        for (index, atom) in self.atoms.iter().enumerate() {
            if valence[index] > u16::from(atom.bonding_number) {
                return Err(format!(
                    "skeletal valence exceeds bonding number at locant {}",
                    index + 1
                ));
            }
        }
        if self.atoms.len() > 1 {
            let mut adjacency = vec![Vec::new(); self.atoms.len()];
            for bond in &self.bonds {
                adjacency[bond.atoms[0]].push(bond.atoms[1]);
                adjacency[bond.atoms[1]].push(bond.atoms[0]);
            }
            let mut seen = vec![false; self.atoms.len()];
            let mut pending = vec![0];
            while let Some(atom) = pending.pop() {
                if seen[atom] {
                    continue;
                }
                seen[atom] = true;
                pending.extend(adjacency[atom].iter().copied());
            }
            if seen.iter().any(|seen| !seen) {
                return Err("parent-hydride skeleton is disconnected".into());
            }
        }
        Ok(())
    }

    pub fn to_chemical_graph(&self) -> Result<ChemicalGraphV1, String> {
        self.validate()?;
        let mut valence = vec![0u8; self.atoms.len()];
        for bond in &self.bonds {
            let order = bond_order(bond.kind)?;
            valence[bond.atoms[0]] = valence[bond.atoms[0]]
                .checked_add(order)
                .ok_or("bond valence overflow")?;
            valence[bond.atoms[1]] = valence[bond.atoms[1]]
                .checked_add(order)
                .ok_or("bond valence overflow")?;
        }
        let atoms = self
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| AtomV1 {
                id: format!("a{}", index + 1),
                atomic_number: atomic_number(atom.element),
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: atom.bonding_number - valence[index],
            })
            .collect::<Vec<_>>();
        let bonds = self
            .bonds
            .iter()
            .enumerate()
            .map(|(index, bond)| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [
                    format!("a{}", bond.atoms[0] + 1),
                    format!("a{}", bond.atoms[1] + 1),
                ],
                kind: bond.kind,
                dative_direction: None,
            })
            .collect();
        let graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms,
            bonds,
            stereo: Vec::new(),
            components: vec![ComponentV1 {
                id: "c1".into(),
                atoms: (1..=self.atoms.len())
                    .map(|index| format!("a{index}"))
                    .collect(),
                count: 1,
            }],
            assumptions: Vec::new(),
        };
        graph.validate()?;
        Ok(graph)
    }

    pub fn from_chemical_graph(graph: &ChemicalGraphV1) -> Result<Self, String> {
        graph.validate()?;
        if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty()
        {
            return Err("parent hydride requires one ordinary, nonstereochemical component".into());
        }
        // ChemicalGraphV1 contract: assumptions are audit/provenance metadata,
        // not molecular topology (graph isomorphism deliberately ignores
        // them). In particular, the public SMILES adapter records its parser
        // provenance here. P-21/P-23 parent recognition preserves but does
        // not use assumptions when constructing a parent hydride.
        let by_id = graph
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| (atom.id.as_str(), index))
            .collect::<std::collections::BTreeMap<_, _>>();
        let mut valence = vec![0u8; graph.atoms.len()];
        let mut bonds = Vec::with_capacity(graph.bonds.len());
        for bond in &graph.bonds {
            if bond.dative_direction.is_some() {
                return Err("parent-hydride graph cannot contain a dative direction".into());
            }
            let left = *by_id
                .get(bond.atoms[0].as_str())
                .ok_or("bond references a missing atom")?;
            let right = *by_id
                .get(bond.atoms[1].as_str())
                .ok_or("bond references a missing atom")?;
            let order = bond_order(bond.kind)?;
            valence[left] = valence[left]
                .checked_add(order)
                .ok_or("bond valence overflow")?;
            valence[right] = valence[right]
                .checked_add(order)
                .ok_or("bond valence overflow")?;
            bonds.push(ParentHydrideBond {
                atoms: [left, right],
                kind: bond.kind,
            });
        }
        let atoms = graph
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| {
                if atom.isotope.is_some()
                    || atom.formal_charge != 0
                    || atom.radical != RadicalState::None
                {
                    return Err("modified atoms are outside the parent-hydride base rules".into());
                }
                let element = element_from_atomic_number(atom.atomic_number)?;
                let bonding_number = valence[index]
                    .checked_add(atom.implicit_hydrogens)
                    .ok_or("bonding number overflow")?;
                if bonding_number == 0 {
                    return Err("parent-hydride atom has zero bonding number".into());
                }
                Ok(ParentHydrideAtom {
                    element,
                    bonding_number,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let skeleton = Self { atoms, bonds };
        skeleton.validate()?;
        Ok(skeleton)
    }

    pub fn from_von_baeyer(
        descriptor: &VonBaeyerDescriptor,
        elements: &[Element],
        bonding_numbers: &[Option<u8>],
    ) -> Result<Self, String> {
        descriptor.validate()?;
        let atom_count = descriptor.total_atoms;
        let atoms = parent_atoms(atom_count, elements, bonding_numbers)?;
        let second_bridgehead = descriptor.main_bridges[0] + 1;
        let mut bonds = Vec::new();
        add_path(&mut bonds, 0, second_bridgehead, descriptor.main_bridges[0]);
        let mut next = second_bridgehead + 1;
        next = add_new_path(
            &mut bonds,
            second_bridgehead,
            0,
            descriptor.main_bridges[1],
            next,
        );
        next = add_new_path(
            &mut bonds,
            0,
            second_bridgehead,
            descriptor.main_bridges[2],
            next,
        );
        // P-23.2.6.3: descriptor citation order and atom-numbering order are
        // not interchangeable.  Number independent secondary bridges first,
        // beginning with the bridge linked to the highest numbered
        // bridgehead, and traverse each bridge from its higher-numbered
        // attachment.  This is why atom 18 in the P-31.1.4 tetracyclic source
        // example belongs to the 11,15 bridge although the 3,7 field is cited
        // first in the descriptor.
        let mut numbering_bridges = descriptor.secondary_bridges.clone();
        order_secondary_bridges(&mut numbering_bridges);
        for bridge in &numbering_bridges {
            next = add_new_path(
                &mut bonds,
                bridge.attachments.0.max(bridge.attachments.1) - 1,
                bridge.attachments.0.min(bridge.attachments.1) - 1,
                bridge.atom_count,
                next,
            );
        }
        if next != atom_count {
            return Err("von Baeyer numbering did not consume the declared atom count".into());
        }
        let skeleton = Self { atoms, bonds };
        skeleton.validate()?;
        Ok(skeleton)
    }

    pub fn from_polyspiro(
        descriptor: &PolyspiroDescriptor,
        elements: &[Element],
        bonding_numbers: &[Option<u8>],
    ) -> Result<Self, String> {
        descriptor.validate()?;
        let atoms = parent_atoms(descriptor.total_atoms, elements, bonding_numbers)?;
        let mut bonds = Vec::new();
        let first = descriptor.segments[0];
        if first.revisit_spiro_locant.is_some() {
            return Err("first polyspiro path must encounter a new spiro atom".into());
        }
        let first_spiro = first.linking_atoms;
        if first_spiro >= descriptor.total_atoms {
            return Err("first polyspiro path exceeds the parent".into());
        }
        for atom in 0..first.linking_atoms.saturating_sub(1) {
            push_single(&mut bonds, atom, atom + 1);
        }
        push_single(&mut bonds, first_spiro.saturating_sub(1), first_spiro);
        push_single(&mut bonds, first_spiro, 0);
        let mut current_spiro = first_spiro;
        let mut next = first_spiro + 1;
        for segment in &descriptor.segments[1..] {
            let creates_spiro = segment.revisit_spiro_locant.is_none();
            let endpoint = if let Some(locant) = segment.revisit_spiro_locant {
                locant - 1
            } else {
                let endpoint = next + segment.linking_atoms;
                if endpoint >= descriptor.total_atoms {
                    return Err("polyspiro path exceeds the parent atom count".into());
                }
                endpoint
            };
            next = add_new_path(
                &mut bonds,
                current_spiro,
                endpoint,
                segment.linking_atoms,
                next,
            );
            if creates_spiro {
                next += 1;
            }
            current_spiro = endpoint;
        }
        if next != descriptor.total_atoms {
            return Err("polyspiro traversal did not consume the declared atom count".into());
        }
        let skeleton = Self { atoms, bonds };
        skeleton.validate()?;
        Ok(skeleton)
    }
}

fn parent_atoms(
    atom_count: usize,
    elements: &[Element],
    bonding_numbers: &[Option<u8>],
) -> Result<Vec<ParentHydrideAtom>, String> {
    if elements.len() != atom_count
        || (!bonding_numbers.is_empty() && bonding_numbers.len() != atom_count)
    {
        return Err("element or bonding-number vector does not match the parent atom count".into());
    }
    Ok(elements
        .iter()
        .enumerate()
        .map(|(index, element)| ParentHydrideAtom {
            element: *element,
            bonding_number: bonding_numbers
                .get(index)
                .and_then(|value| *value)
                .unwrap_or_else(|| standard_mononuclear_hydride(*element).hydrogen_count),
        })
        .collect())
}

fn add_path(bonds: &mut Vec<ParentHydrideBond>, start: usize, end: usize, internal: usize) {
    debug_assert_eq!(end, start + internal + 1);
    for atom in start..end {
        push_single(bonds, atom, atom + 1);
    }
}

fn add_new_path(
    bonds: &mut Vec<ParentHydrideBond>,
    start: usize,
    end: usize,
    internal: usize,
    mut next: usize,
) -> usize {
    let mut previous = start;
    for _ in 0..internal {
        push_single(bonds, previous, next);
        previous = next;
        next += 1;
    }
    push_single(bonds, previous, end);
    next
}

fn push_single(bonds: &mut Vec<ParentHydrideBond>, left: usize, right: usize) {
    bonds.push(ParentHydrideBond {
        atoms: [left, right],
        kind: BondKind::Single,
    });
}

fn bond_order(kind: BondKind) -> Result<u8, String> {
    match kind {
        BondKind::Single => Ok(1),
        BondKind::Double => Ok(2),
        BondKind::Triple => Ok(3),
        BondKind::Quadruple => Ok(4),
        BondKind::Aromatic | BondKind::Dative => {
            Err("aromatic and dative bonds are outside generalized ane parent hydrides".into())
        }
    }
}

pub const fn atomic_number(element: Element) -> u8 {
    match element {
        Element::B => 5,
        Element::Al => 13,
        Element::Ga => 31,
        Element::In => 49,
        Element::Tl => 81,
        Element::C => 6,
        Element::Si => 14,
        Element::Ge => 32,
        Element::Sn => 50,
        Element::Pb => 82,
        Element::N => 7,
        Element::P => 15,
        Element::As => 33,
        Element::Sb => 51,
        Element::Bi => 83,
        Element::O => 8,
        Element::S => 16,
        Element::Se => 34,
        Element::Te => 52,
        Element::Po => 84,
        Element::F => 9,
        Element::Cl => 17,
        Element::Br => 35,
        Element::I => 53,
        Element::At => 85,
    }
}

pub fn element_from_atomic_number(value: u8) -> Result<Element, String> {
    match value {
        5 => Ok(Element::B),
        13 => Ok(Element::Al),
        31 => Ok(Element::Ga),
        49 => Ok(Element::In),
        81 => Ok(Element::Tl),
        6 => Ok(Element::C),
        14 => Ok(Element::Si),
        32 => Ok(Element::Ge),
        50 => Ok(Element::Sn),
        82 => Ok(Element::Pb),
        7 => Ok(Element::N),
        15 => Ok(Element::P),
        33 => Ok(Element::As),
        51 => Ok(Element::Sb),
        83 => Ok(Element::Bi),
        8 => Ok(Element::O),
        16 => Ok(Element::S),
        34 => Ok(Element::Se),
        52 => Ok(Element::Te),
        84 => Ok(Element::Po),
        9 => Ok(Element::F),
        17 => Ok(Element::Cl),
        35 => Ok(Element::Br),
        53 => Ok(Element::I),
        85 => Ok(Element::At),
        _ => Err(format!(
            "atomic number {value} is outside the P-21 element table"
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::super::polycycles::{Bridge, SpiroAssembly, SpiroSegment};
    use super::*;
    use crate::graph::BondKind;

    #[test]
    fn mononuclear_chain_and_cycle_roundtrip_through_chemical_graph_v1() {
        let phosphorus = ParentHydrideSkeleton::mononuclear(Element::P, 5).unwrap();
        let graph = phosphorus.to_chemical_graph().unwrap();
        assert_eq!(
            ParentHydrideSkeleton::from_chemical_graph(&graph).unwrap(),
            phosphorus
        );

        let chain_atoms = vec![
            ParentHydrideAtom {
                element: Element::Si,
                bonding_number: 4,
            };
            5
        ];
        let chain = ParentHydrideSkeleton::chain(&chain_atoms).unwrap();
        let graph = chain.to_chemical_graph().unwrap();
        assert!(
            graph
                .is_isomorphic_to(&chain.to_chemical_graph().unwrap())
                .unwrap()
        );

        let ring_atoms = vec![
            ParentHydrideAtom {
                element: Element::O,
                bonding_number: 2,
            },
            ParentHydrideAtom {
                element: Element::C,
                bonding_number: 4,
            },
            ParentHydrideAtom {
                element: Element::N,
                bonding_number: 3,
            },
            ParentHydrideAtom {
                element: Element::C,
                bonding_number: 4,
            },
            ParentHydrideAtom {
                element: Element::C,
                bonding_number: 4,
            },
        ];
        let ring = ParentHydrideSkeleton::cycle(&ring_atoms, &[BondKind::Single; 5]).unwrap();
        assert_eq!(
            ParentHydrideSkeleton::from_chemical_graph(&ring.to_chemical_graph().unwrap()).unwrap(),
            ring
        );
    }

    #[test]
    fn von_baeyer_and_polyspiro_descriptors_build_isomorphic_graphs() {
        let von = VonBaeyerDescriptor {
            ring_count: 3,
            main_bridges: [3, 3, 1],
            secondary_bridges: vec![Bridge {
                atom_count: 1,
                attachments: (2, 4),
                independent: true,
            }],
            total_atoms: 10,
        };
        let von_graph = ParentHydrideSkeleton::from_von_baeyer(&von, &[Element::C; 10], &[])
            .unwrap()
            .to_chemical_graph()
            .unwrap();
        assert_eq!(von_graph.bonds.len() + 1 - von_graph.atoms.len(), 3);

        let spiro = PolyspiroDescriptor {
            assembly: SpiroAssembly::Linear,
            spiro_atoms: 2,
            segments: vec![
                SpiroSegment {
                    linking_atoms: 3,
                    revisit_spiro_locant: None,
                },
                SpiroSegment {
                    linking_atoms: 2,
                    revisit_spiro_locant: None,
                },
                SpiroSegment {
                    linking_atoms: 3,
                    revisit_spiro_locant: Some(7),
                },
                SpiroSegment {
                    linking_atoms: 2,
                    revisit_spiro_locant: Some(4),
                },
            ],
            total_atoms: 12,
        };
        let spiro_graph = ParentHydrideSkeleton::from_polyspiro(&spiro, &[Element::C; 12], &[])
            .unwrap()
            .to_chemical_graph()
            .unwrap();
        assert_eq!(spiro_graph.bonds.len() + 1 - spiro_graph.atoms.len(), 3);
    }
}
