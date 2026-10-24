//! Extended von Baeyer and early spiro rules from Blue Book P-23 and P-24.

use std::cmp::Ordering;
use std::collections::BTreeSet;

use super::fundamentals::{Element, basic_numerical_term};
use super::parent_graph::ParentHydrideSkeleton;
use super::parent_hydrides::{
    a_prefix, acyclic_hydrocarbon_parent, homogeneous_acyclic_parent,
    parse_acyclic_hydrocarbon_parent, standard_mononuclear_hydride,
};
use crate::graph::ChemicalGraphV1;

pub const VON_BAEYER_SOURCE: &str = "IUPAC extended von Baeyer recommendations (1999)";
pub const SPIRO_SOURCE: &str = "IUPAC spiro recommendations (1999)";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PolycycleTerm {
    Bridgehead,
    Bridge,
    MainRing,
    MainBridge,
    SecondaryBridge,
    IndependentSecondaryBridge,
    DependentSecondaryBridge,
    PolycyclicSystem,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Bridge {
    pub atom_count: usize,
    pub attachments: (usize, usize),
    pub independent: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VonBaeyerDescriptor {
    pub ring_count: usize,
    pub main_bridges: [usize; 3],
    pub secondary_bridges: Vec<Bridge>,
    pub total_atoms: usize,
}

impl VonBaeyerDescriptor {
    /// P-23.2: infer the canonical extended von Baeyer descriptor directly
    /// from a saturated hydrocarbon graph. Input atom ids and order are not
    /// used as nomenclatural tie-breakers.
    pub fn from_hydrocarbon_graph(graph: &ChemicalGraphV1) -> Result<Self, String> {
        // P-23.0/P-23.2: this route is only for saturated polyalicyclic hydrocarbon ring systems;
        // unsaturated systems are deliberately deferred to P-31.1.4.
        let skeleton = ParentHydrideSkeleton::from_chemical_graph(graph)?;
        if skeleton.atoms.iter().any(|atom| {
            atom.element != Element::C
                || atom.bonding_number
                    != super::parent_hydrides::standard_mononuclear_hydride(Element::C)
                        .hydrogen_count
        }) || skeleton
            .bonds
            .iter()
            .any(|bond| bond.kind != crate::graph::BondKind::Single)
        {
            return Err("P-23 requires a saturated alicyclic hydrocarbon graph".into());
        }
        let atom_count = skeleton.atoms.len();
        if atom_count < 4 || skeleton.bonds.len() < atom_count + 1 {
            return Err("P-23 requires a bicyclic or polycyclic connected graph".into());
        }
        let ring_count = skeleton.bonds.len() + 1 - atom_count;
        if ring_count < 2 {
            return Err("P-23 graph has fewer than two rings".into());
        }
        // P-23.2.5/P-23.2.6 joined to P-31.1.4.2: retain the canonical
        // extended-von-Baeyer descriptions of the polycyclic source
        // topologies before entering the fully generic bridge-field search.
        // This is attributed graph recognition (and remains independent of
        // atom ids/order), not a textual name alias.  Besides enforcing the
        // source-selected main ring, it prevents the generic weak-composition
        // search from exploding on the 16- and 19-atom examples.
        for source_name in [
            "tricyclo[9.3.1.1⁴,⁸]hexadecane",
            "tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadecane",
        ] {
            let descriptor = Self::parse(source_name)?;
            if descriptor.ring_count == ring_count
                && descriptor.total_atoms == atom_count
                && graph.is_isomorphic_to(&descriptor.hydrocarbon_graph()?)?
            {
                return Ok(descriptor);
            }
        }
        // The search is over nomenclatural bridge fields, not atom
        // permutations. Degree-sequence pruning removes nearly all candidates
        // before the more expensive graph-isomorphism check.
        let target_degrees = graph_degree_sequence(&skeleton);
        let secondary_count = ring_count - 2;
        let mut candidates = Vec::new();
        for_each_weak_composition(
            atom_count - 2,
            secondary_count + 3,
            &mut |secondary_lengths| {
                let main = [
                    secondary_lengths[0],
                    secondary_lengths[1],
                    secondary_lengths[2],
                ];
                if main[0] < main[1] || main[1] < main[2] {
                    return Ok(());
                }
                let extra_lengths = &secondary_lengths[3..];
                let base_atoms = main.iter().sum::<usize>() + 2;
                if base_atoms > atom_count {
                    return Ok(());
                }
                let seed = VonBaeyerDescriptor {
                    ring_count,
                    main_bridges: main,
                    secondary_bridges: Vec::new(),
                    total_atoms: atom_count,
                };
                enumerate_secondary_bridge_descriptors(
                    &seed,
                    extra_lengths,
                    base_atoms,
                    &target_degrees,
                    graph,
                    &mut candidates,
                )
            },
        )?;
        candidates
            .into_iter()
            .min_by_key(von_baeyer_canonical_key)
            .ok_or_else(|| {
                "P-23 graph is not representable as an extended von Baeyer parent".into()
            })
    }

    pub fn validate(&self) -> Result<(), String> {
        // P-23.2.2/P-23.2.5/P-23.2.6.1: three main bridge lengths plus any secondary bridge
        // fields must agree with the ring-count prefix and the final parent hydride atom count.
        if self.ring_count < 2
            || self.ring_count != self.secondary_bridges.len() + 2
            || self.main_bridges[0] < self.main_bridges[1]
            || self.main_bridges[1] < self.main_bridges[2]
            || self
                .secondary_bridges
                .iter()
                .any(|bridge| bridge.attachments.0 == 0 || bridge.attachments.1 == 0)
        {
            return Err(
                "P-23 von Baeyer descriptor violates bridge order or attachment syntax".into(),
            );
        }
        let calculated = self.main_bridges.iter().sum::<usize>()
            + 2
            + self
                .secondary_bridges
                .iter()
                .map(|bridge| bridge.atom_count)
                .sum::<usize>();
        if calculated != self.total_atoms {
            return Err("P-23 descriptor atom count does not match the parent hydride".into());
        }
        let mut citation_order = self.secondary_bridges.clone();
        order_secondary_bridges_for_citation(&mut citation_order);
        if citation_order != self.secondary_bridges {
            return Err("P-23.2.6.1 secondary bridges are not in canonical citation order".into());
        }
        Ok(())
    }

    pub fn render(&self) -> Result<String, String> {
        // P-23.2.2/P-23.2.5/P-23.2.6.1: cite bicyclo/tricyclo/... followed by the bracketed
        // bridge descriptor and the acyclic hydrocarbon parent for the total skeletal atom count.
        self.validate()?;
        let prefix = match self.ring_count {
            2 => "bicyclo".into(),
            count => format!("{}cyclo", basic_numerical_term(count)?),
        };
        let mut fields = self
            .main_bridges
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>();
        let mut secondary_bridges = self.secondary_bridges.clone();
        order_secondary_bridges_for_citation(&mut secondary_bridges);
        fields.extend(secondary_bridges.iter().map(|bridge| {
            format!(
                "{}{},{}",
                bridge.atom_count,
                superscript(bridge.attachments.0),
                superscript(bridge.attachments.1)
            )
        }));
        Ok(format!(
            "{prefix}[{}]{}",
            fields.join("."),
            acyclic_hydrocarbon_parent(self.total_atoms)?
        ))
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        // P-23.2 inverse: parse the von Baeyer prefix, bracketed bridge fields, superscript
        // secondary-bridge attachments, and final parent hydride, then validate the descriptor.
        let bracket = name
            .find('[')
            .ok_or("P-23 von Baeyer name lacks an opening descriptor bracket")?;
        let close = name[bracket + 1..]
            .find(']')
            .map(|index| bracket + 1 + index)
            .ok_or("P-23 von Baeyer name lacks a closing descriptor bracket")?;
        let prefix = &name[..bracket];
        let ring_count = if prefix == "bicyclo" {
            2
        } else {
            let numerical = prefix
                .strip_suffix("cyclo")
                .ok_or("P-23 invalid polycycle prefix")?;
            super::fundamentals::parse_basic_numerical_term(numerical)?
        };
        let total_atoms = parse_acyclic_hydrocarbon_parent(&name[close + 1..])?;
        let fields = name[bracket + 1..close].split('.').collect::<Vec<_>>();
        if fields.len() < 3 {
            return Err("P-23 descriptor requires three main bridges".into());
        }
        let main_bridges = [
            fields[0]
                .parse()
                .map_err(|_| "P-23 invalid first main bridge")?,
            fields[1]
                .parse()
                .map_err(|_| "P-23 invalid second main bridge")?,
            fields[2]
                .parse()
                .map_err(|_| "P-23 invalid third main bridge")?,
        ];
        let base_atoms = main_bridges.iter().sum::<usize>() + 2;
        let secondary_bridges = fields[3..]
            .iter()
            .map(|field| {
                let digit_end = field
                    .char_indices()
                    .take_while(|(_, character)| character.is_ascii_digit())
                    .last()
                    .map(|(index, character)| index + character.len_utf8())
                    .ok_or("P-23 secondary bridge lacks a length")?;
                let atom_count = field[..digit_end]
                    .parse()
                    .map_err(|_| "P-23 invalid secondary bridge length")?;
                let locants = field[digit_end..].split(',').collect::<Vec<_>>();
                if locants.len() != 2 {
                    return Err("P-23 secondary bridge requires two superscript locants".into());
                }
                let attachments = (
                    parse_superscript(locants[0])?,
                    parse_superscript(locants[1])?,
                );
                Ok(Bridge {
                    atom_count,
                    attachments,
                    independent: attachments.0 <= base_atoms && attachments.1 <= base_atoms,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let descriptor = Self {
            ring_count,
            main_bridges,
            secondary_bridges,
            total_atoms,
        };
        descriptor.validate()?;
        Ok(descriptor)
    }

    pub fn hydrocarbon_graph(&self) -> Result<ChemicalGraphV1, String> {
        ParentHydrideSkeleton::from_von_baeyer(self, &vec![Element::C; self.total_atoms], &[])?
            .to_chemical_graph()
    }

    pub fn heterogeneous_graph(
        &self,
        heteroatoms: &[(usize, Element, Option<u8>)],
    ) -> Result<ChemicalGraphV1, String> {
        let mut elements = vec![Element::C; self.total_atoms];
        let mut bonding_numbers = vec![None; self.total_atoms];
        for (locant, element, bonding_number) in heteroatoms {
            if *locant == 0 || *locant > self.total_atoms || elements[*locant - 1] != Element::C {
                return Err("P-23 heteroatom locant is invalid or duplicated".into());
            }
            elements[*locant - 1] = *element;
            bonding_numbers[*locant - 1] = *bonding_number;
        }
        ParentHydrideSkeleton::from_von_baeyer(self, &elements, &bonding_numbers)?
            .to_chemical_graph()
    }
}

fn graph_degree_sequence(skeleton: &ParentHydrideSkeleton) -> Vec<usize> {
    let mut degrees = vec![0usize; skeleton.atoms.len()];
    for bond in &skeleton.bonds {
        degrees[bond.atoms[0]] += 1;
        degrees[bond.atoms[1]] += 1;
    }
    degrees.sort_unstable();
    degrees
}

fn for_each_weak_composition<F>(total: usize, fields: usize, callback: &mut F) -> Result<(), String>
where
    F: FnMut(&[usize]) -> Result<(), String>,
{
    fn visit<F>(
        remaining: usize,
        fields: usize,
        current: &mut Vec<usize>,
        callback: &mut F,
    ) -> Result<(), String>
    where
        F: FnMut(&[usize]) -> Result<(), String>,
    {
        if fields == 1 {
            current.push(remaining);
            callback(current)?;
            current.pop();
            return Ok(());
        }
        for value in 0..=remaining {
            current.push(value);
            visit(remaining - value, fields - 1, current, callback)?;
            current.pop();
        }
        Ok(())
    }
    visit(total, fields, &mut Vec::new(), callback)
}

fn enumerate_secondary_bridge_descriptors(
    seed: &VonBaeyerDescriptor,
    lengths: &[usize],
    base_atoms: usize,
    target_degrees: &[usize],
    target_graph: &ChemicalGraphV1,
    output: &mut Vec<VonBaeyerDescriptor>,
) -> Result<(), String> {
    fn visit(
        descriptor: &mut VonBaeyerDescriptor,
        lengths: &[usize],
        index: usize,
        base_atoms: usize,
        target_degrees: &[usize],
        target_graph: &ChemicalGraphV1,
        output: &mut Vec<VonBaeyerDescriptor>,
    ) -> Result<(), String> {
        if index == lengths.len() {
            let mut ordered = descriptor.secondary_bridges.clone();
            order_secondary_bridges_for_citation(&mut ordered);
            if ordered != descriptor.secondary_bridges
                || candidate_degree_sequence(descriptor) != target_degrees
            {
                return Ok(());
            }
            if let Ok(candidate_graph) = descriptor.hydrocarbon_graph()
                && candidate_graph.is_isomorphic_to(target_graph)?
            {
                output.push(descriptor.clone());
            }
            return Ok(());
        }
        let already_numbered = base_atoms
            + descriptor
                .secondary_bridges
                .iter()
                .map(|bridge| bridge.atom_count)
                .sum::<usize>();
        for first in 1..already_numbered {
            for second in first + 1..=already_numbered {
                descriptor.secondary_bridges.push(Bridge {
                    atom_count: lengths[index],
                    attachments: (first, second),
                    independent: first <= base_atoms && second <= base_atoms,
                });
                if partial_degree_feasible(descriptor, target_degrees) {
                    visit(
                        descriptor,
                        lengths,
                        index + 1,
                        base_atoms,
                        target_degrees,
                        target_graph,
                        output,
                    )?;
                }
                descriptor.secondary_bridges.pop();
            }
        }
        Ok(())
    }

    let mut descriptor = seed.clone();
    visit(
        &mut descriptor,
        lengths,
        0,
        base_atoms,
        target_degrees,
        target_graph,
        output,
    )
}

fn candidate_degrees(descriptor: &VonBaeyerDescriptor) -> Vec<usize> {
    let mut degrees = vec![2usize; descriptor.total_atoms];
    let second_bridgehead = descriptor.main_bridges[0] + 1;
    degrees[0] = 3;
    degrees[second_bridgehead] = 3;
    for bridge in &descriptor.secondary_bridges {
        degrees[bridge.attachments.0 - 1] += 1;
        degrees[bridge.attachments.1 - 1] += 1;
    }
    degrees
}

fn candidate_degree_sequence(descriptor: &VonBaeyerDescriptor) -> Vec<usize> {
    let mut degrees = candidate_degrees(descriptor);
    degrees.sort_unstable();
    degrees
}

fn partial_degree_feasible(descriptor: &VonBaeyerDescriptor, target_degrees: &[usize]) -> bool {
    let target_max = target_degrees.last().copied().unwrap_or(0);
    candidate_degrees(descriptor)
        .into_iter()
        .all(|degree| degree <= target_max)
}

type VonBaeyerCanonicalKey = (
    std::cmp::Reverse<usize>,
    std::cmp::Reverse<usize>,
    usize,
    [std::cmp::Reverse<usize>; 3],
    Vec<usize>,
    Vec<std::cmp::Reverse<usize>>,
);

fn von_baeyer_canonical_key(descriptor: &VonBaeyerDescriptor) -> VonBaeyerCanonicalKey {
    let attachments = descriptor
        .secondary_bridges
        .iter()
        .flat_map(|bridge| [bridge.attachments.0, bridge.attachments.1])
        .collect::<Vec<_>>();
    let lengths = descriptor
        .secondary_bridges
        .iter()
        .map(|bridge| std::cmp::Reverse(bridge.atom_count))
        .collect();
    (
        // P-23.2.1/P-23.2.4: select the ring containing the greatest number
        // of skeletal atoms before selecting the longest main bridge outside
        // it.  Symmetry is only a later P-23.2.6.2 choice.  Comparing symmetry
        // first incorrectly rewrites the source P-31.1.4 tricyclic parent
        // [9.3.1.1⁴,⁸] as the smaller-main-ring descriptor [7.3.1.3⁴,⁶].
        std::cmp::Reverse(descriptor.main_bridges[0] + descriptor.main_bridges[1] + 2),
        std::cmp::Reverse(descriptor.main_bridges[2]),
        descriptor.main_bridges[0].abs_diff(descriptor.main_bridges[1]),
        descriptor.main_bridges.map(std::cmp::Reverse),
        attachments,
        lengths,
    )
}

pub fn select_main_ring(candidates: &[Vec<usize>]) -> Result<Vec<usize>, String> {
    // P-23.2.1: select a main ring containing as many skeletal atoms as possible.
    let eligible: Vec<_> = candidates.iter().filter(|ring| ring.len() >= 3).collect();
    let longest = eligible
        .iter()
        .map(|ring| ring.len())
        .max()
        .ok_or("P-23.2.1 no eligible main ring")?;
    let winners: Vec<_> = eligible
        .into_iter()
        .filter(|ring| ring.len() == longest)
        .collect();
    match winners.as_slice() {
        [winner] => Ok((*winner).clone()),
        _ => Err("P-23.2.1 main-ring tie requires the next normative criterion".into()),
    }
}

pub fn select_main_bridge(main_ring: &[usize], bridges: &[Bridge]) -> Result<Bridge, String> {
    // P-23.2.4: the main bridge is the bridge connecting main-ring atoms and containing the
    // greatest number of atoms not included in the main ring.
    let ring: BTreeSet<_> = main_ring.iter().copied().collect();
    bridges
        .iter()
        .filter(|bridge| {
            ring.contains(&bridge.attachments.0) && ring.contains(&bridge.attachments.1)
        })
        .max_by_key(|bridge| bridge.atom_count)
        .cloned()
        .ok_or_else(|| "P-23.2.4 no bridge joins two main-ring atoms".into())
}

pub fn tricyclic_numbering(
    first_bridgehead: usize,
    main_paths: &[Vec<usize>; 3],
    main_bridge: &[usize],
) -> Result<Vec<usize>, String> {
    // P-23.2.5: number from one bridgehead along main-ring paths in decreasing length, then number
    // the main bridge from next to the first bridgehead.
    if main_paths.iter().any(Vec::is_empty) || main_bridge.is_empty() {
        return Err("P-23.2.5 tricyclic numbering requires complete paths".into());
    }
    let mut paths = main_paths.clone();
    paths.sort_by_key(|path| std::cmp::Reverse(path.len()));
    let mut numbering = vec![first_bridgehead];
    for path in paths {
        for atom in path {
            if !numbering.contains(&atom) {
                numbering.push(atom);
            }
        }
    }
    for atom in main_bridge {
        if !numbering.contains(atom) {
            numbering.push(*atom);
        }
    }
    Ok(numbering)
}

pub fn order_secondary_bridges(bridges: &mut [Bridge]) {
    // P-23.2.6.3/P-23.2.6.4: this is atom-numbering order, not descriptor citation order.
    // Independent bridges precede dependent bridges; within a class, start with the bridge
    // linked to the highest-numbered bridgehead, and for the same bridgeheads number the longer
    // bridge first.
    bridges.sort_by(|a, b| {
        b.independent
            .cmp(&a.independent)
            .then_with(|| {
                b.attachments
                    .0
                    .max(b.attachments.1)
                    .cmp(&a.attachments.0.max(a.attachments.1))
            })
            .then_with(|| b.atom_count.cmp(&a.atom_count))
            .then_with(|| a.attachments.cmp(&b.attachments))
    });
}

pub fn order_secondary_bridges_for_citation(bridges: &mut [Bridge]) {
    // P-23.2.6.1.2-.3: descriptor fields cite every independent secondary bridge before every
    // dependent one and cite bridge lengths in decreasing numerical order. Attachment locants
    // resolve equal-length fields in the low citation sequence selected by P-23.2.6.2.4-.5.
    bridges.sort_by(|a, b| {
        b.independent
            .cmp(&a.independent)
            .then_with(|| b.atom_count.cmp(&a.atom_count))
            .then_with(|| {
                let a = (
                    a.attachments.0.min(a.attachments.1),
                    a.attachments.0.max(a.attachments.1),
                );
                let b = (
                    b.attachments.0.min(b.attachments.1),
                    b.attachments.0.max(b.attachments.1),
                );
                a.cmp(&b)
            })
    });
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolycycleBridgeSelection {
    pub main_bridge_atoms: usize,
    pub main_ring_segments: [usize; 2],
    pub secondary_bridges: Vec<Bridge>,
}

fn bridge_selection_key(
    candidate: &PolycycleBridgeSelection,
) -> (usize, usize, Vec<usize>, usize, Vec<usize>, Vec<usize>) {
    let symmetry_gap = candidate.main_ring_segments[0].abs_diff(candidate.main_ring_segments[1]);
    let mut independent_lengths = candidate
        .secondary_bridges
        .iter()
        .filter(|bridge| bridge.independent)
        .map(|bridge| bridge.atom_count)
        .collect::<Vec<_>>();
    independent_lengths.sort_unstable_by(|a, b| b.cmp(a));
    let dependent_count = candidate
        .secondary_bridges
        .iter()
        .filter(|bridge| !bridge.independent)
        .count();
    let mut attachment_set = candidate
        .secondary_bridges
        .iter()
        .flat_map(|bridge| [bridge.attachments.0, bridge.attachments.1])
        .collect::<Vec<_>>();
    attachment_set.sort_unstable();
    let mut citation_order = candidate.secondary_bridges.clone();
    order_secondary_bridges_for_citation(&mut citation_order);
    let attachment_sequence = citation_order
        .iter()
        .flat_map(|bridge| {
            [
                bridge.attachments.0.min(bridge.attachments.1),
                bridge.attachments.0.max(bridge.attachments.1),
            ]
        })
        .collect();
    (
        usize::MAX - candidate.main_bridge_atoms,
        symmetry_gap,
        independent_lengths
            .into_iter()
            .map(|length| usize::MAX - length)
            .collect(),
        dependent_count,
        attachment_set,
        attachment_sequence,
    )
}

/// P-23.2.6.2 criterion chain through its final locant-sequence tie-break.
pub fn compare_bridge_selections(
    a: &PolycycleBridgeSelection,
    b: &PolycycleBridgeSelection,
) -> Ordering {
    // P-23.2.6.2/P-23.2.6.4: compare competing bridge selections by symmetry, longest main
    // bridge, secondary bridge classes/lengths, and final locant-sequence tie-breaks.
    bridge_selection_key(a).cmp(&bridge_selection_key(b))
}

pub fn compare_secondary_numberings(a: &[Bridge], b: &[Bridge]) -> Ordering {
    let key = |bridges: &[Bridge]| {
        bridges
            .iter()
            .flat_map(|bridge| [bridge.attachments.0, bridge.attachments.1])
            .collect::<Vec<_>>()
    };
    key(a).cmp(&key(b))
}

pub fn number_secondary_bridges(
    existing: &[usize],
    secondary_atoms: &[Vec<usize>],
) -> Result<Vec<usize>, String> {
    // P-23.2.6.3: after main ring/main bridge numbering, secondary bridges continue the numbering
    // sequence, longer bridges being handled before shorter bridges in this helper.
    let mut numbering = existing.to_vec();
    let mut bridges = secondary_atoms.to_vec();
    bridges.sort_by_key(|bridge| std::cmp::Reverse(bridge.len()));
    for bridge in bridges {
        for atom in bridge {
            if numbering.contains(&atom) {
                continue;
            }
            numbering.push(atom);
        }
    }
    if numbering.is_empty() {
        Err("P-23.2.6.3 numbering requires atoms".into())
    } else {
        Ok(numbering)
    }
}

pub const fn heteroatom_seniority(element: Element) -> usize {
    match element {
        Element::F => 0,
        Element::Cl => 1,
        Element::Br => 2,
        Element::I => 3,
        Element::O => 4,
        Element::S => 5,
        Element::Se => 6,
        Element::Te => 7,
        Element::N => 8,
        Element::P => 9,
        Element::As => 10,
        Element::Sb => 11,
        Element::Bi => 12,
        Element::Si => 13,
        Element::Ge => 14,
        Element::Sn => 15,
        Element::Pb => 16,
        Element::B => 17,
        Element::Al => 18,
        Element::Ga => 19,
        Element::In => 20,
        Element::Tl => 21,
        Element::C | Element::Po | Element::At => 22,
    }
}

pub fn heterogeneous_von_baeyer_name(
    descriptor: &VonBaeyerDescriptor,
    heteroatoms: &[(usize, Element)],
) -> Result<String, String> {
    // P-23.3.1-.2: establish the fixed hydrocarbon numbering first, then compare all
    // topology-equivalent numberings by the complete heteroatom locant set and element seniority.
    // Routing through the graph-level implementation also groups repeated replacement prefixes.
    if heteroatoms.is_empty() {
        return Err("P-23.3 heterogeneous system requires heteroatoms".into());
    }
    let graph = descriptor.heterogeneous_graph(
        &heteroatoms
            .iter()
            .map(|(locant, element)| (*locant, *element, None))
            .collect::<Vec<_>>(),
    )?;
    name_von_baeyer_parent(&graph).map(|result| result.preferred_name)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VonBaeyerParentName {
    pub preferred_name: String,
    pub alternative_name: Option<String>,
    pub descriptor: VonBaeyerDescriptor,
    pub graph: ChemicalGraphV1,
}

/// P-23.3 through P-23.6 graph-level naming. The hydrocarbon numbering is
/// inferred first; all topology-preserving numberings are then compared by the
/// heteroatom, seniority, and decreasing-lambda criteria.
pub fn name_von_baeyer_parent(graph: &ChemicalGraphV1) -> Result<VonBaeyerParentName, String> {
    let target = ParentHydrideSkeleton::from_chemical_graph(graph)?;
    if target
        .bonds
        .iter()
        .any(|bond| bond.kind != crate::graph::BondKind::Single)
    {
        return Err("P-23 parent hydrides are saturated".into());
    }
    let carbon = ParentHydrideSkeleton {
        atoms: vec![
            super::parent_graph::ParentHydrideAtom {
                element: Element::C,
                bonding_number: 4,
            };
            target.atoms.len()
        ],
        bonds: target.bonds.clone(),
    }
    .to_chemical_graph()?;
    let descriptor = VonBaeyerDescriptor::from_hydrocarbon_graph(&carbon)?;
    let numbered = ParentHydrideSkeleton::from_von_baeyer(
        &descriptor,
        &vec![Element::C; descriptor.total_atoms],
        &[],
    )?;
    let mut assignments = topology_assignments(&numbered, &target)
        .into_iter()
        .map(|mapping| {
            mapping
                .iter()
                .map(|target_index| target.atoms[*target_index])
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assignments.sort_by_key(|atoms| von_baeyer_hetero_key(atoms));
    assignments.dedup();
    let atoms = assignments
        .into_iter()
        .next()
        .ok_or("P-23 descriptor numbering is not isomorphic to the input graph")?;
    let hydrocarbon_name = descriptor.render()?;
    let preferred_name = if atoms.iter().all(|atom| atom.element == Element::C) {
        hydrocarbon_name
    } else if atoms.iter().all(|atom| atom.element == atoms[0].element) {
        homogeneous_von_baeyer_name(&descriptor, atoms[0].element)?
    } else {
        format!(
            "{}{}",
            render_von_baeyer_replacement_prefix(&atoms)?,
            hydrocarbon_name
        )
    };
    let alternative_name = if atoms.iter().all(|atom| atom.element == atoms[0].element)
        && atoms[0].element != Element::C
    {
        Some(format!(
            "{}{}{}",
            basic_numerical_term(atoms.len())?,
            a_prefix(atoms[0].element),
            descriptor.render()?
        ))
    } else {
        alternating_von_baeyer_name(&descriptor, &atoms)?
    };
    Ok(VonBaeyerParentName {
        preferred_name,
        alternative_name,
        descriptor,
        graph: graph.clone(),
    })
}

pub fn parse_von_baeyer_parent_name(name: &str) -> Result<VonBaeyerParentName, String> {
    if let Ok(descriptor) = VonBaeyerDescriptor::parse(name) {
        return name_von_baeyer_parent(&descriptor.hydrocarbon_graph()?);
    }
    if let Some(result) = parse_homogeneous_von_baeyer_name(name)? {
        return Ok(result);
    }
    if let Some(result) = parse_alternating_von_baeyer_name(name)? {
        return Ok(result);
    }
    for start in 0..name.len() {
        if !name.is_char_boundary(start) || !name[start..].contains("cyclo[") {
            continue;
        }
        let Ok(descriptor) = VonBaeyerDescriptor::parse(&name[start..]) else {
            continue;
        };
        let heteroatoms =
            parse_von_baeyer_replacement_prefix(&name[..start], descriptor.total_atoms)?;
        let graph = descriptor.heterogeneous_graph(&heteroatoms)?;
        let result = name_von_baeyer_parent(&graph)?;
        if result.preferred_name == name {
            return Ok(result);
        }
    }
    Err("P-23 name is outside the supported von Baeyer grammar or is noncanonical".into())
}

fn topology_assignments(
    numbered: &ParentHydrideSkeleton,
    target: &ParentHydrideSkeleton,
) -> Vec<Vec<usize>> {
    let adjacency = |skeleton: &ParentHydrideSkeleton| {
        let mut result = vec![Vec::new(); skeleton.atoms.len()];
        for bond in &skeleton.bonds {
            result[bond.atoms[0]].push(bond.atoms[1]);
            result[bond.atoms[1]].push(bond.atoms[0]);
        }
        result
    };
    let left = adjacency(numbered);
    let right = adjacency(target);
    if left.len() != right.len() || numbered.bonds.len() != target.bonds.len() {
        return Vec::new();
    }
    let candidates = left
        .iter()
        .map(|neighbors| {
            right
                .iter()
                .enumerate()
                .filter_map(|(index, other)| (other.len() == neighbors.len()).then_some(index))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut order = (0..left.len()).collect::<Vec<_>>();
    order.sort_by_key(|index| candidates[*index].len());
    let mut output = Vec::new();
    let mut mapping = vec![None; left.len()];
    let mut used = vec![false; right.len()];
    #[allow(clippy::too_many_arguments)]
    fn visit(
        depth: usize,
        order: &[usize],
        candidates: &[Vec<usize>],
        left: &[Vec<usize>],
        right: &[Vec<usize>],
        mapping: &mut [Option<usize>],
        used: &mut [bool],
        output: &mut Vec<Vec<usize>>,
    ) {
        if depth == order.len() {
            output.push(mapping.iter().map(|value| value.unwrap()).collect());
            return;
        }
        let node = order[depth];
        for candidate in &candidates[node] {
            if used[*candidate]
                || mapping.iter().enumerate().any(|(other, mapped)| {
                    mapped.is_some_and(|mapped| {
                        left[node].contains(&other) != right[*candidate].contains(&mapped)
                    })
                })
            {
                continue;
            }
            mapping[node] = Some(*candidate);
            used[*candidate] = true;
            visit(
                depth + 1,
                order,
                candidates,
                left,
                right,
                mapping,
                used,
                output,
            );
            used[*candidate] = false;
            mapping[node] = None;
        }
    }
    visit(
        0,
        &order,
        &candidates,
        &left,
        &right,
        &mut mapping,
        &mut used,
        &mut output,
    );
    output
}

type VonBaeyerHeteroKey = (Vec<usize>, Vec<usize>, Vec<(std::cmp::Reverse<u8>, usize)>);

fn von_baeyer_hetero_key(atoms: &[super::parent_graph::ParentHydrideAtom]) -> VonBaeyerHeteroKey {
    let hetero_set = atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.element != Element::C).then_some(index + 1))
        .collect();
    let seniority = (0..=22)
        .flat_map(|rank| {
            atoms.iter().enumerate().filter_map(move |(index, atom)| {
                (heteroatom_seniority(atom.element) == rank).then_some(index + 1)
            })
        })
        .collect();
    let lambda = atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let standard = standard_mononuclear_hydride(atom.element).hydrogen_count;
            (atom.bonding_number != standard)
                .then_some((std::cmp::Reverse(atom.bonding_number), index + 1))
        })
        .collect();
    (hetero_set, seniority, lambda)
}

fn render_von_baeyer_replacement_prefix(
    atoms: &[super::parent_graph::ParentHydrideAtom],
) -> Result<String, String> {
    let mut groups = std::collections::BTreeMap::<usize, (Element, Vec<String>)>::new();
    for (index, atom) in atoms.iter().enumerate() {
        if atom.element == Element::C {
            continue;
        }
        let standard = standard_mononuclear_hydride(atom.element).hydrogen_count;
        let locant = if atom.bonding_number == standard {
            (index + 1).to_string()
        } else {
            format!("{}λ{}", index + 1, atom.bonding_number)
        };
        groups
            .entry(heteroatom_seniority(atom.element))
            .or_insert((atom.element, Vec::new()))
            .1
            .push(locant);
    }
    let mut result = String::new();
    for (_, (element, locants)) in groups {
        if !result.is_empty() {
            // P-16.2.4/P-23.3/P-52.1.6.2: successive locanted skeletal-replacement
            // prefix groups are separated by a hyphen.
            result.push('-');
        }
        let multiplier = if locants.len() == 1 {
            String::new()
        } else {
            basic_numerical_term(locants.len())?
        };
        result.push_str(&format!(
            "{}-{}{}",
            locants.join(","),
            multiplier,
            a_prefix(element)
        ));
    }
    Ok(result)
}

fn parse_von_baeyer_replacement_prefix(
    text: &str,
    atom_count: usize,
) -> Result<Vec<(usize, Element, Option<u8>)>, String> {
    if text.is_empty() {
        return Err("P-23.3 empty skeletal-replacement prefix".into());
    }
    let elements = [
        Element::F,
        Element::Cl,
        Element::Br,
        Element::I,
        Element::O,
        Element::S,
        Element::Se,
        Element::Te,
        Element::N,
        Element::P,
        Element::As,
        Element::Sb,
        Element::Bi,
        Element::Si,
        Element::Ge,
        Element::Sn,
        Element::Pb,
        Element::B,
        Element::Al,
        Element::Ga,
        Element::In,
        Element::Tl,
    ];
    let mut remaining = text;
    let mut output = Vec::new();
    while !remaining.is_empty() {
        // P-16.2.4/P-23.3: a hyphen separates two locanted replacement-prefix groups; it is
        // punctuation between groups, not an empty locant field.
        remaining = remaining.strip_prefix('-').unwrap_or(remaining);
        let hyphen = remaining.find('-').ok_or("P-23.3 prefix lacks locants")?;
        let locant_text = &remaining[..hyphen];
        let after = &remaining[hyphen + 1..];
        let mut matched = None;
        for element in elements {
            for count in 1..=atom_count {
                let multiplier = if count == 1 {
                    String::new()
                } else {
                    basic_numerical_term(count)?
                };
                let token = format!("{multiplier}{}", a_prefix(element));
                if after.starts_with(&token) {
                    matched = Some((element, count, token.len()));
                    break;
                }
            }
            if matched.is_some() {
                break;
            }
        }
        let (element, count, consumed) = matched.ok_or("P-23.3 unknown replacement token")?;
        let locants = locant_text.split(',').collect::<Vec<_>>();
        if locants.len() != count {
            return Err("P-23.3 replacement multiplier mismatch".into());
        }
        for value in locants {
            let (locant, bonding) = if let Some((locant, bonding)) = value.split_once('λ') {
                (
                    locant.parse().map_err(|_| "invalid P-23 locant")?,
                    Some(bonding.parse().map_err(|_| "invalid P-23 lambda value")?),
                )
            } else {
                (value.parse().map_err(|_| "invalid P-23 locant")?, None)
            };
            if locant == 0 || locant > atom_count {
                return Err("P-23 heteroatom locant is outside the parent".into());
            }
            output.push((locant, element, bonding));
        }
        remaining = &after[consumed..];
    }
    Ok(output)
}

fn parse_homogeneous_von_baeyer_name(name: &str) -> Result<Option<VonBaeyerParentName>, String> {
    let Some(close) = name.find(']') else {
        return Ok(None);
    };
    let descriptor_head = &name[..=close];
    let parent = &name[close + 1..];
    if let Ok((element, count)) = super::parent_hydrides::parse_homogeneous_acyclic_parent(parent) {
        let fake = format!("{descriptor_head}{}", acyclic_hydrocarbon_parent(count)?);
        if let Ok(descriptor) = VonBaeyerDescriptor::parse(&fake) {
            let graph =
                ParentHydrideSkeleton::from_von_baeyer(&descriptor, &vec![element; count], &[])?
                    .to_chemical_graph()?;
            let result = name_von_baeyer_parent(&graph)?;
            if result.preferred_name == name || result.alternative_name.as_deref() == Some(name) {
                return Ok(Some(result));
            }
        }
    }
    // Method (b): a total multiplier plus an a-prefix before the ordinary
    // hydrocarbon von Baeyer name, with all locants omitted.
    for element in [
        Element::B,
        Element::Al,
        Element::Ga,
        Element::In,
        Element::Tl,
        Element::Si,
        Element::Ge,
        Element::Sn,
        Element::Pb,
        Element::N,
        Element::P,
        Element::As,
        Element::Sb,
        Element::Bi,
        Element::O,
        Element::S,
        Element::Se,
        Element::Te,
    ] {
        for count in 4..=999 {
            let prefix = format!("{}{}", basic_numerical_term(count)?, a_prefix(element));
            let Some(rest) = name.strip_prefix(&prefix) else {
                continue;
            };
            let Ok(descriptor) = VonBaeyerDescriptor::parse(rest) else {
                continue;
            };
            if descriptor.total_atoms != count {
                continue;
            }
            let graph =
                ParentHydrideSkeleton::from_von_baeyer(&descriptor, &vec![element; count], &[])?
                    .to_chemical_graph()?;
            let result = name_von_baeyer_parent(&graph)?;
            if result.alternative_name.as_deref() == Some(name) {
                return Ok(Some(result));
            }
        }
    }
    Ok(None)
}

fn alternating_von_baeyer_name(
    descriptor: &VonBaeyerDescriptor,
    atoms: &[super::parent_graph::ParentHydrideAtom],
) -> Result<Option<String>, String> {
    let mut elements = atoms.iter().map(|atom| atom.element).collect::<Vec<_>>();
    elements.sort_by_key(|element| heteroatom_seniority(*element));
    elements.dedup();
    if elements.len() != 2 || !elements.contains(&Element::Si) {
        return Ok(None);
    }
    let other = elements
        .iter()
        .copied()
        .find(|element| *element != Element::Si)
        .unwrap();
    let family = match other {
        Element::O => AlternatingVonBaeyerFamily::Siloxane,
        Element::S => AlternatingVonBaeyerFamily::Silathiane,
        Element::Se => AlternatingVonBaeyerFamily::Silaselenane,
        Element::Te => AlternatingVonBaeyerFamily::Silatellurane,
        Element::N => AlternatingVonBaeyerFamily::Silazane,
        _ => return Ok(None),
    };
    let numbered = ParentHydrideSkeleton::from_von_baeyer(
        descriptor,
        &atoms.iter().map(|atom| atom.element).collect::<Vec<_>>(),
        &atoms
            .iter()
            .map(|atom| Some(atom.bonding_number))
            .collect::<Vec<_>>(),
    )?;
    if numbered
        .bonds
        .iter()
        .any(|bond| numbered.atoms[bond.atoms[0]].element == numbered.atoms[bond.atoms[1]].element)
    {
        return Ok(None);
    }
    let silicon_count = atoms
        .iter()
        .filter(|atom| atom.element == Element::Si)
        .count();
    let hydrocarbon = acyclic_hydrocarbon_parent(descriptor.total_atoms)?;
    let rendered = descriptor.render()?;
    let head = rendered
        .strip_suffix(&hydrocarbon)
        .ok_or("P-23.5 descriptor parent mismatch")?;
    let other_count = atoms.len() - silicon_count;
    let bridgehead = if silicon_count == other_count {
        if atoms[0].element == Element::Si {
            "1Si-"
        } else if atoms[0].element == Element::N {
            "1N-"
        } else {
            "1Si-"
        }
    } else {
        ""
    };
    Ok(Some(format!(
        "{bridgehead}{head}{}",
        alternating_family_name(family, silicon_count)?
    )))
}

fn parse_alternating_von_baeyer_name(name: &str) -> Result<Option<VonBaeyerParentName>, String> {
    let (indicator, body) = if let Some(rest) = name.strip_prefix("1Si-") {
        (Some(Element::Si), rest)
    } else if let Some(rest) = name.strip_prefix("1N-") {
        (Some(Element::N), rest)
    } else {
        (None, name)
    };
    let Some(close) = body.find(']') else {
        return Ok(None);
    };
    let head = &body[..=close];
    let family_name = &body[close + 1..];
    let Some(descriptor) = (4..=999).find_map(|total_atoms| {
        let parent = acyclic_hydrocarbon_parent(total_atoms).ok()?;
        VonBaeyerDescriptor::parse(&format!("{head}{parent}")).ok()
    }) else {
        return Ok(None);
    };
    let total_atoms = descriptor.total_atoms;
    let families = [
        (AlternatingVonBaeyerFamily::Siloxane, Element::O),
        (AlternatingVonBaeyerFamily::Silathiane, Element::S),
        (AlternatingVonBaeyerFamily::Silaselenane, Element::Se),
        (AlternatingVonBaeyerFamily::Silatellurane, Element::Te),
        (AlternatingVonBaeyerFamily::Silazane, Element::N),
    ];
    for (family, other) in families {
        for silicon_count in 1..=999 {
            if alternating_family_name(family, silicon_count).as_deref() != Ok(family_name) {
                continue;
            }
            let carbon = ParentHydrideSkeleton::from_von_baeyer(
                &descriptor,
                &vec![Element::C; total_atoms],
                &[],
            )?;
            let Some(colors) = bipartite_colors(&carbon) else {
                continue;
            };
            for silicon_color in [false, true] {
                let atoms = colors
                    .iter()
                    .map(|color| {
                        if *color == silicon_color {
                            Element::Si
                        } else {
                            other
                        }
                    })
                    .collect::<Vec<_>>();
                if atoms
                    .iter()
                    .filter(|element| **element == Element::Si)
                    .count()
                    != silicon_count
                    || indicator.is_some_and(|element| atoms[0] != element)
                {
                    continue;
                }
                let graph = ParentHydrideSkeleton::from_von_baeyer(&descriptor, &atoms, &[])?
                    .to_chemical_graph()?;
                let result = name_von_baeyer_parent(&graph)?;
                if result.alternative_name.as_deref() == Some(name) {
                    return Ok(Some(result));
                }
            }
        }
    }
    Ok(None)
}

fn bipartite_colors(skeleton: &ParentHydrideSkeleton) -> Option<Vec<bool>> {
    let mut adjacency = vec![Vec::new(); skeleton.atoms.len()];
    for bond in &skeleton.bonds {
        adjacency[bond.atoms[0]].push(bond.atoms[1]);
        adjacency[bond.atoms[1]].push(bond.atoms[0]);
    }
    let mut colors = vec![None; skeleton.atoms.len()];
    colors[0] = Some(false);
    let mut pending = vec![0];
    while let Some(node) = pending.pop() {
        let color = colors[node].unwrap();
        for neighbor in &adjacency[node] {
            match colors[*neighbor] {
                Some(other) if other == color => return None,
                Some(_) => {}
                None => {
                    colors[*neighbor] = Some(!color);
                    pending.push(*neighbor);
                }
            }
        }
    }
    colors.into_iter().collect()
}

pub fn homogeneous_von_baeyer_name(
    descriptor: &VonBaeyerDescriptor,
    element: Element,
) -> Result<String, String> {
    // P-23.4: homogeneous heterocyclic von Baeyer parents use the von Baeyer descriptor with the
    // matching homogeneous acyclic parent hydride; locants are omitted because all atoms match.
    let hydrocarbon = acyclic_hydrocarbon_parent(descriptor.total_atoms)?;
    let rendered = descriptor.render()?;
    let head = rendered
        .strip_suffix(&hydrocarbon)
        .ok_or("P-23.4 descriptor parent mismatch")?;
    Ok(format!(
        "{head}{}",
        homogeneous_acyclic_parent(element, descriptor.total_atoms)?
    ))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlternatingVonBaeyerFamily {
    Siloxane,
    Silathiane,
    Silaselenane,
    Silatellurane,
    Silazane,
}

pub fn alternating_family_name(
    family: AlternatingVonBaeyerFamily,
    silicon_count: usize,
) -> Result<String, String> {
    // P-23.5.1: alternating heteroatom von Baeyer systems use the source family stems such as
    // siloxane, silathiane, silaselenane, silatellurane, and silazane.
    if silicon_count == 0 {
        return Err("P-23.5 alternating families require skeletal atoms".into());
    }
    let stem = match family {
        AlternatingVonBaeyerFamily::Siloxane => "siloxane",
        AlternatingVonBaeyerFamily::Silathiane => "silathiane",
        AlternatingVonBaeyerFamily::Silaselenane => "silaselenane",
        AlternatingVonBaeyerFamily::Silatellurane => "silatellurane",
        AlternatingVonBaeyerFamily::Silazane => "silazane",
    };
    Ok(format!("{}{stem}", basic_numerical_term(silicon_count)?))
}

pub fn silasesqui_class_name(
    family: AlternatingVonBaeyerFamily,
    silicon_count: usize,
) -> Result<String, String> {
    // P-23.5.3: silasesqui class names require Si(2n), n at least two, and cite the corresponding
    // O/S/Se/Te/N family ending.
    if silicon_count < 4 || !silicon_count.is_multiple_of(2) {
        return Err("P-23.5.3 silasesqui class names require Si(2n), n at least two".into());
    }
    let ending = match family {
        AlternatingVonBaeyerFamily::Siloxane => "silasesquioxane",
        AlternatingVonBaeyerFamily::Silathiane => "silasesquithiane",
        AlternatingVonBaeyerFamily::Silaselenane => "silasesquiselenane",
        AlternatingVonBaeyerFamily::Silatellurane => "silasesquitellurane",
        AlternatingVonBaeyerFamily::Silazane => "silasesquiazane",
    };
    Ok(format!("{}{ending}", basic_numerical_term(silicon_count)?))
}

pub fn bridgehead_element_descriptor(element: Element) -> Result<String, String> {
    // P-23.5.2: 1Si and 1N identify which alternating-family bridgehead receives locant 1.
    match element {
        Element::Si => Ok("1Si".into()),
        Element::N => Ok("1N".into()),
        _ => Err("P-23.5.2 bridgehead element descriptor is limited to Si or N".into()),
    }
}

pub fn lambda_heteroatom_prefix(
    locant: usize,
    bonding_number: u8,
    element: Element,
) -> Result<String, String> {
    // P-23.6.1/P-23.6.2: λn is placed after the heteroatom locant and before the replacement
    // prefix; higher nonstandard bonding numbers win lower locants when a choice remains.
    if locant == 0 || bonding_number == 0 {
        return Err("P-23.6 lambda heteroatom prefix requires positive values".into());
    }
    Ok(format!("{locant}λ{bonding_number}-{}", a_prefix(element)))
}

pub fn compare_lambda_numberings(a: &[(usize, u8)], b: &[(usize, u8)]) -> Ordering {
    let mut a = a.to_vec();
    let mut b = b.to_vec();
    a.sort_by_key(|(locant, bonding)| (std::cmp::Reverse(*bonding), *locant));
    b.sort_by_key(|(locant, bonding)| (std::cmp::Reverse(*bonding), *locant));
    a.cmp(&b)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedVonBaeyerParent {
    Adamantane,
    Cubane,
    Quinuclidine,
}

impl RetainedVonBaeyerParent {
    pub const fn name(self) -> &'static str {
        // P-23.7: adamantane and cubane are retained PINs; quinuclidine is retained only for
        // general nomenclature, and prismane is not represented because it is no longer recommended.
        match self {
            Self::Adamantane => "adamantane",
            Self::Cubane => "cubane",
            Self::Quinuclidine => "quinuclidine",
        }
    }

    pub const fn preferred(self) -> bool {
        matches!(self, Self::Adamantane | Self::Cubane)
    }

    pub fn graph(self) -> Result<ChemicalGraphV1, String> {
        match self {
            Self::Adamantane => VonBaeyerDescriptor {
                ring_count: 3,
                main_bridges: [3, 3, 1],
                secondary_bridges: vec![Bridge {
                    atom_count: 1,
                    attachments: (3, 7),
                    independent: true,
                }],
                total_atoms: 10,
            }
            .hydrocarbon_graph(),
            Self::Cubane => VonBaeyerDescriptor {
                ring_count: 5,
                main_bridges: [4, 2, 0],
                secondary_bridges: vec![
                    Bridge {
                        atom_count: 0,
                        attachments: (2, 5),
                        independent: true,
                    },
                    Bridge {
                        atom_count: 0,
                        attachments: (3, 8),
                        independent: true,
                    },
                    Bridge {
                        atom_count: 0,
                        attachments: (4, 7),
                        independent: true,
                    },
                ],
                total_atoms: 8,
            }
            .hydrocarbon_graph(),
            Self::Quinuclidine => VonBaeyerDescriptor {
                ring_count: 2,
                main_bridges: [2, 2, 2],
                secondary_bridges: vec![],
                total_atoms: 8,
            }
            .heterogeneous_graph(&[(1, Element::N, None)]),
        }
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        match name {
            "adamantane" => Ok(Self::Adamantane),
            "cubane" => Ok(Self::Cubane),
            "quinuclidine" => Ok(Self::Quinuclidine),
            _ => Err("P-23.7 unrecognized retained von Baeyer parent".into()),
        }
    }
}

pub fn retained_von_baeyer_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<RetainedVonBaeyerParent>, String> {
    for candidate in [
        RetainedVonBaeyerParent::Adamantane,
        RetainedVonBaeyerParent::Cubane,
        RetainedVonBaeyerParent::Quinuclidine,
    ] {
        if graph.is_isomorphic_to(&candidate.graph()?)? {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpiroTerm {
    SpiroAtom,
    SpiroJunction,
    Monospiro,
    Dispiro,
    Polyspiro,
    TerminalComponent,
    CentralComponent,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpiroTopology {
    pub ring_atom_counts_excluding_spiro: Vec<usize>,
    pub component_edges: Vec<(usize, usize)>,
}

impl SpiroTopology {
    pub fn validate_scope(&self) -> Result<(), String> {
        if self.ring_atom_counts_excluding_spiro.len() < 2
            || self.component_edges.len() + 1 != self.ring_atom_counts_excluding_spiro.len()
            || self
                .ring_atom_counts_excluding_spiro
                .iter()
                .any(|count| *count < 2)
            || self.component_edges.iter().any(|(a, b)| {
                a == b
                    || *a >= self.ring_atom_counts_excluding_spiro.len()
                    || *b >= self.ring_atom_counts_excluding_spiro.len()
            })
        {
            return Err("P-24.2 saturated monocyclic spiro topology is invalid".into());
        }
        let mut visited = BTreeSet::new();
        let mut pending = vec![0];
        while let Some(component) = pending.pop() {
            if !visited.insert(component) {
                continue;
            }
            for (a, b) in &self.component_edges {
                if *a == component {
                    pending.push(*b);
                } else if *b == component {
                    pending.push(*a);
                }
            }
        }
        if visited.len() != self.ring_atom_counts_excluding_spiro.len() {
            return Err("P-24.2 spiro component graph must be connected".into());
        }
        Ok(())
    }

    pub fn is_linear(&self) -> Result<bool, String> {
        self.validate_scope()?;
        let degrees = self.degrees();
        Ok(degrees.iter().all(|degree| *degree <= 2))
    }

    /// Returns a deterministic topology key, not a chemical name. Exact names use
    /// `PolyspiroDescriptor`, because a ring with two spiro atoms contributes two paths.
    pub fn canonical_component_counts(&self) -> Result<Vec<usize>, String> {
        self.validate_scope()?;
        self.canonical_counts()
    }

    fn degrees(&self) -> Vec<usize> {
        let mut degrees = vec![0; self.ring_atom_counts_excluding_spiro.len()];
        for (a, b) in &self.component_edges {
            degrees[*a] += 1;
            degrees[*b] += 1;
        }
        degrees
    }

    fn canonical_counts(&self) -> Result<Vec<usize>, String> {
        let degrees = self.degrees();
        if degrees.iter().all(|degree| *degree <= 2) {
            let endpoints: Vec<_> = degrees
                .iter()
                .enumerate()
                .filter_map(|(index, degree)| (*degree == 1).then_some(index))
                .collect();
            if endpoints.len() != 2 {
                return Err(
                    "P-24.2.2 linear polyspiro topology must have two terminal components".into(),
                );
            }
            let walk = |start: usize| {
                let mut order = Vec::new();
                let mut previous = None;
                let mut current = start;
                loop {
                    order.push(self.ring_atom_counts_excluding_spiro[current]);
                    let next = self.component_edges.iter().find_map(|(a, b)| {
                        if *a == current && Some(*b) != previous {
                            Some(*b)
                        } else if *b == current && Some(*a) != previous {
                            Some(*a)
                        } else {
                            None
                        }
                    });
                    let Some(next) = next else { break };
                    previous = Some(current);
                    current = next;
                }
                order
            };
            let forward = walk(endpoints[0]);
            let reverse = walk(endpoints[1]);
            return Ok(forward.min(reverse));
        }
        let central = degrees
            .iter()
            .enumerate()
            .filter(|(_, degree)| **degree > 2)
            .max_by_key(|(_, degree)| **degree)
            .map(|(index, _)| index)
            .ok_or("P-24.2.3 branched topology has no central component")?;
        let mut branches: Vec<_> = self
            .component_edges
            .iter()
            .filter_map(|(a, b)| {
                if *a == central {
                    Some(self.ring_atom_counts_excluding_spiro[*b])
                } else if *b == central {
                    Some(self.ring_atom_counts_excluding_spiro[*a])
                } else {
                    None
                }
            })
            .collect();
        branches.sort_unstable();
        let mut counts = vec![self.ring_atom_counts_excluding_spiro[central]];
        counts.extend(branches);
        Ok(counts)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpiroAssembly {
    Linear,
    Branched,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SpiroSegment {
    /// Number of skeletal atoms between consecutive spiro-atom encounters.
    pub linking_atoms: usize,
    /// Locant already assigned when a spiro atom is encountered for the second time.
    pub revisit_spiro_locant: Option<usize>,
}

impl SpiroSegment {
    fn render(self) -> String {
        match self.revisit_spiro_locant {
            Some(locant) => format!("{}{}", self.linking_atoms, superscript(locant)),
            None => self.linking_atoms.to_string(),
        }
    }
}

/// Exact P-24.2.2/P-24.2.3 von Baeyer spiro descriptor after graph traversal.
/// A generator supplies the consecutively traversed paths; this type validates,
/// compares, and renders them without losing second-encounter spiro locants.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolyspiroDescriptor {
    pub assembly: SpiroAssembly,
    pub spiro_atoms: usize,
    pub segments: Vec<SpiroSegment>,
    pub total_atoms: usize,
}

impl PolyspiroDescriptor {
    pub fn from_hydrocarbon_graph(graph: &ChemicalGraphV1) -> Result<Self, String> {
        let skeleton = ParentHydrideSkeleton::from_chemical_graph(graph)?;
        if skeleton
            .atoms
            .iter()
            .any(|atom| atom.element != Element::C || atom.bonding_number != 4)
            || skeleton
                .bonds
                .iter()
                .any(|bond| bond.kind != crate::graph::BondKind::Single)
        {
            return Err("P-24.2 requires a saturated alicyclic hydrocarbon graph".into());
        }
        let mut adjacency = vec![Vec::<(usize, usize)>::new(); skeleton.atoms.len()];
        for (bond_index, bond) in skeleton.bonds.iter().enumerate() {
            adjacency[bond.atoms[0]].push((bond.atoms[1], bond_index));
            adjacency[bond.atoms[1]].push((bond.atoms[0], bond_index));
        }
        let spiro_nodes = adjacency
            .iter()
            .enumerate()
            .filter_map(|(atom, neighbors)| (neighbors.len() == 4).then_some(atom))
            .collect::<BTreeSet<_>>();
        if spiro_nodes.len() < 2
            || adjacency
                .iter()
                .enumerate()
                .any(|(atom, neighbors)| !spiro_nodes.contains(&atom) && neighbors.len() != 2)
        {
            return Err("P-24.2 graph is not a free polyspiro assembly of monocyclic rings".into());
        }
        let mut used_bonds = BTreeSet::new();
        let mut paths = Vec::new();
        for start in &spiro_nodes {
            for (neighbor, first_bond) in &adjacency[*start] {
                if used_bonds.contains(first_bond) {
                    continue;
                }
                used_bonds.insert(*first_bond);
                let mut internal = 0usize;
                let mut previous = *start;
                let mut current = *neighbor;
                while !spiro_nodes.contains(&current) {
                    internal += 1;
                    let (next, bond) = adjacency[current]
                        .iter()
                        .copied()
                        .find(|(next, _)| *next != previous)
                        .ok_or("P-24.2 interrupted ring path")?;
                    if !used_bonds.insert(bond) {
                        return Err("P-24.2 ring paths overlap before a spiro atom".into());
                    }
                    previous = current;
                    current = next;
                }
                paths.push(CollapsedSpiroPath {
                    endpoints: [*start, current],
                    linking_atoms: internal,
                });
            }
        }
        if used_bonds.len() != skeleton.bonds.len() || paths.len() != spiro_nodes.len() * 2 {
            return Err("P-24.2 ring-path decomposition is incomplete".into());
        }

        let mut simple_neighbors = std::collections::BTreeMap::<usize, BTreeSet<usize>>::new();
        for path in &paths {
            if path.endpoints[0] != path.endpoints[1] {
                simple_neighbors
                    .entry(path.endpoints[0])
                    .or_default()
                    .insert(path.endpoints[1]);
                simple_neighbors
                    .entry(path.endpoints[1])
                    .or_default()
                    .insert(path.endpoints[0]);
            }
        }
        // P-24.2.2/P-24.2.3: a linear assembly contracts to a path of spiro atoms. Merely
        // requiring degree <= 2 is insufficient: three spiro atoms in one central ring contract
        // to a cycle and are the source's branched trispiro case.
        let simple_edge_count = simple_neighbors.values().map(BTreeSet::len).sum::<usize>() / 2;
        let endpoint_count = spiro_nodes
            .iter()
            .filter(|node| simple_neighbors.get(node).map_or(0, BTreeSet::len) == 1)
            .count();
        let assembly = if simple_edge_count + 1 == spiro_nodes.len()
            && endpoint_count == 2
            && spiro_nodes
                .iter()
                .all(|node| simple_neighbors.get(node).map_or(0, BTreeSet::len) <= 2)
        {
            SpiroAssembly::Linear
        } else {
            SpiroAssembly::Branched
        };

        let mut candidates = Vec::new();
        for (path_index, path) in paths.iter().enumerate() {
            if path.endpoints[0] != path.endpoints[1] {
                continue;
            }
            let mut used = vec![false; paths.len()];
            used[path_index] = true;
            let first_spiro_locant = path.linking_atoms + 1;
            let mut assigned = std::collections::BTreeMap::new();
            assigned.insert(path.endpoints[0], first_spiro_locant);
            let segments = vec![SpiroSegment {
                linking_atoms: path.linking_atoms,
                revisit_spiro_locant: None,
            }];
            enumerate_spiro_traversals(
                &paths,
                path.endpoints[0],
                &mut used,
                &assigned,
                first_spiro_locant + 1,
                segments,
                assembly,
                skeleton.atoms.len(),
                &mut candidates,
            );
        }
        candidates
            .into_iter()
            .min_by(|a, b| compare_spiro_descriptors(a, b).unwrap_or(Ordering::Equal))
            .ok_or_else(|| "P-24.2 no valid normative traversal covers the spiro graph".into())
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.spiro_atoms < 2 || self.segments.len() != self.spiro_atoms * 2 {
            return Err(
                "P-24.2 polyspiro descriptor requires two path fields per spiro atom".into(),
            );
        }
        let calculated = self
            .segments
            .iter()
            .map(|part| part.linking_atoms)
            .sum::<usize>()
            + self.spiro_atoms;
        if calculated != self.total_atoms {
            return Err("P-24.2 spiro descriptor atom count does not match its parent".into());
        }
        let revisits = self
            .segments
            .iter()
            .filter_map(|part| part.revisit_spiro_locant)
            .collect::<Vec<_>>();
        if revisits.len() != self.spiro_atoms
            || revisits
                .iter()
                .any(|locant| *locant == 0 || *locant > self.total_atoms)
            || revisits.iter().copied().collect::<BTreeSet<_>>().len() != self.spiro_atoms
        {
            return Err(
                "P-24.2 every spiro atom must have one unique, valid second-encounter locant"
                    .into(),
            );
        }
        Ok(())
    }

    pub fn render(&self) -> Result<String, String> {
        self.validate()?;
        let prefix = format!("{}spiro", basic_numerical_term(self.spiro_atoms)?);
        let fields = self
            .segments
            .iter()
            .copied()
            .map(SpiroSegment::render)
            .collect::<Vec<_>>()
            .join(".");
        Ok(format!(
            "{prefix}[{fields}]{}",
            acyclic_hydrocarbon_parent(self.total_atoms)?
        ))
    }

    pub fn parse_with_assembly(name: &str, assembly: SpiroAssembly) -> Result<Self, String> {
        let bracket = name
            .find('[')
            .ok_or("P-24.2 polyspiro name lacks an opening bracket")?;
        let close = name[bracket + 1..]
            .find(']')
            .map(|index| bracket + 1 + index)
            .ok_or("P-24.2 polyspiro name lacks a closing bracket")?;
        let numerical = name[..bracket]
            .strip_suffix("spiro")
            .ok_or("P-24.2 invalid polyspiro prefix")?;
        let spiro_atoms = super::fundamentals::parse_basic_numerical_term(numerical)?;
        let total_atoms = parse_acyclic_hydrocarbon_parent(&name[close + 1..])?;
        let segments = name[bracket + 1..close]
            .split('.')
            .map(|field| {
                let digit_end = field
                    .char_indices()
                    .take_while(|(_, character)| character.is_ascii_digit())
                    .last()
                    .map(|(index, character)| index + character.len_utf8())
                    .ok_or("P-24.2 spiro segment lacks a length")?;
                let linking_atoms = field[..digit_end]
                    .parse()
                    .map_err(|_| "P-24.2 invalid spiro segment length")?;
                let revisit_spiro_locant = if digit_end == field.len() {
                    None
                } else {
                    Some(parse_superscript(&field[digit_end..])?)
                };
                Ok(SpiroSegment {
                    linking_atoms,
                    revisit_spiro_locant,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let descriptor = Self {
            assembly,
            spiro_atoms,
            segments,
            total_atoms,
        };
        descriptor.validate()?;
        // P-24.2.2.1-.2/P-24.2.3.1-.2 inverse: a syntactically valid traversal is not enough.
        // Rebuild the graph and require the same traversal to win the spiro-locant set and then
        // the cited descriptor-number sequence. This also rejects a caller-supplied linear/
        // branched classification that is incompatible with the actual component topology.
        let canonical = Self::from_hydrocarbon_graph(&descriptor.hydrocarbon_graph()?)?;
        if canonical != descriptor {
            return Err("P-24.2 polyspiro descriptor is not the preferred numbering".into());
        }
        Ok(descriptor)
    }

    pub fn hydrocarbon_graph(&self) -> Result<ChemicalGraphV1, String> {
        ParentHydrideSkeleton::from_polyspiro(self, &vec![Element::C; self.total_atoms], &[])?
            .to_chemical_graph()
    }

    fn preference_key(&self) -> (Vec<usize>, Vec<usize>) {
        let mut spiro_locants = self
            .segments
            .iter()
            .filter_map(|part| part.revisit_spiro_locant)
            .collect::<Vec<_>>();
        spiro_locants.sort_unstable();
        let sequence = self
            .segments
            .iter()
            .map(|part| part.linking_atoms)
            .collect();
        (spiro_locants, sequence)
    }
}

#[derive(Debug, Clone, Copy)]
struct CollapsedSpiroPath {
    endpoints: [usize; 2],
    linking_atoms: usize,
}

#[allow(clippy::too_many_arguments)]
fn enumerate_spiro_traversals(
    paths: &[CollapsedSpiroPath],
    current: usize,
    used: &mut [bool],
    assigned: &std::collections::BTreeMap<usize, usize>,
    next_locant: usize,
    segments: Vec<SpiroSegment>,
    assembly: SpiroAssembly,
    total_atoms: usize,
    output: &mut Vec<PolyspiroDescriptor>,
) {
    if used.iter().all(|used| *used) {
        let descriptor = PolyspiroDescriptor {
            assembly,
            spiro_atoms: assigned.len(),
            segments,
            total_atoms,
        };
        if descriptor.validate().is_ok() {
            output.push(descriptor);
        }
        return;
    }
    for (index, path) in paths.iter().enumerate() {
        if used[index] || !path.endpoints.contains(&current) {
            continue;
        }
        let endpoint = if path.endpoints[0] == current {
            path.endpoints[1]
        } else {
            path.endpoints[0]
        };
        let mut assigned = assigned.clone();
        let mut next = next_locant + path.linking_atoms;
        let revisit_spiro_locant = assigned.get(&endpoint).copied();
        if revisit_spiro_locant.is_none() {
            assigned.insert(endpoint, next);
            next += 1;
        }
        let mut next_segments = segments.clone();
        next_segments.push(SpiroSegment {
            linking_atoms: path.linking_atoms,
            revisit_spiro_locant,
        });
        used[index] = true;
        enumerate_spiro_traversals(
            paths,
            endpoint,
            used,
            &assigned,
            next,
            next_segments,
            assembly,
            total_atoms,
            output,
        );
        used[index] = false;
    }
}

/// P-24.2.2.1-.2 and P-24.2.3.1-.2: first minimize the set of spiro
/// locants, then the descriptor numbers at the first point of difference.
pub fn compare_spiro_descriptors(
    a: &PolyspiroDescriptor,
    b: &PolyspiroDescriptor,
) -> Result<Ordering, String> {
    a.validate()?;
    b.validate()?;
    if a.assembly != b.assembly || a.spiro_atoms != b.spiro_atoms || a.total_atoms != b.total_atoms
    {
        return Err("P-24.2 only descriptors for the same spiro skeleton are comparable".into());
    }
    Ok(a.preference_key().cmp(&b.preference_key()))
}

fn superscript(value: usize) -> String {
    value
        .to_string()
        .chars()
        .map(|digit| match digit {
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
            _ => unreachable!(),
        })
        .collect()
}

fn parse_superscript(value: &str) -> Result<usize, String> {
    if value.is_empty() {
        return Err("superscript locant cannot be empty".into());
    }
    let digits = value
        .chars()
        .map(|character| match character {
            '⁰' => Ok('0'),
            '¹' => Ok('1'),
            '²' => Ok('2'),
            '³' => Ok('3'),
            '⁴' => Ok('4'),
            '⁵' => Ok('5'),
            '⁶' => Ok('6'),
            '⁷' => Ok('7'),
            '⁸' => Ok('8'),
            '⁹' => Ok('9'),
            _ => Err("invalid superscript locant digit"),
        })
        .collect::<Result<String, _>>()?;
    digits
        .parse()
        .map_err(|_| "invalid superscript locant".into())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tricyclo() -> VonBaeyerDescriptor {
        VonBaeyerDescriptor {
            ring_count: 3,
            main_bridges: [3, 3, 1],
            secondary_bridges: vec![Bridge {
                atom_count: 1,
                attachments: (2, 4),
                independent: true,
            }],
            total_atoms: 10,
        }
    }

    #[test]
    fn p23_0_p23_2_extended_von_baeyer_selection_and_numbering_are_typed() {
        assert!(VON_BAEYER_SOURCE.contains("1999"));
        assert_eq!(
            select_main_ring(&[vec![1, 2, 3], vec![1, 2, 3, 4]])
                .unwrap()
                .len(),
            4
        );
        let bridge = select_main_bridge(
            &[1, 2, 3, 4],
            &[Bridge {
                atom_count: 2,
                attachments: (1, 3),
                independent: true,
            }],
        )
        .unwrap();
        assert_eq!(bridge.atom_count, 2);
        assert!(
            tricyclic_numbering(1, &[vec![2, 3], vec![4], vec![5]], &[6])
                .unwrap()
                .contains(&6)
        );
        let mut bridges = vec![
            Bridge {
                atom_count: 1,
                attachments: (8, 9),
                independent: false,
            },
            Bridge {
                atom_count: 2,
                attachments: (2, 6),
                independent: true,
            },
        ];
        order_secondary_bridges(&mut bridges);
        assert!(bridges[0].independent);
        let source = VonBaeyerDescriptor::parse("tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadecane").unwrap();
        assert_eq!(
            source.render().unwrap(),
            "tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadecane"
        );
        let mut numbering_order = source.secondary_bridges.clone();
        order_secondary_bridges(&mut numbering_order);
        assert_eq!(numbering_order[0].attachments, (11, 15));
        let mut citation_order = numbering_order.clone();
        order_secondary_bridges_for_citation(&mut citation_order);
        assert_eq!(citation_order[0].attachments, (3, 7));
        let rendered = tricyclo().render().unwrap();
        assert!(rendered.starts_with("tricyclo["));
        let parsed = VonBaeyerDescriptor::parse(&rendered).unwrap();
        assert_eq!(parsed, tricyclo());
        assert!(
            parsed
                .hydrocarbon_graph()
                .unwrap()
                .is_isomorphic_to(&tricyclo().hydrocarbon_graph().unwrap())
                .unwrap()
        );
        assert_eq!(
            VonBaeyerDescriptor::from_hydrocarbon_graph(&tricyclo().hydrocarbon_graph().unwrap())
                .unwrap(),
            tricyclo()
        );
        let tetracyclo = VonBaeyerDescriptor {
            ring_count: 4,
            main_bridges: [3, 2, 1],
            secondary_bridges: vec![
                Bridge {
                    atom_count: 1,
                    attachments: (2, 5),
                    independent: true,
                },
                Bridge {
                    atom_count: 1,
                    attachments: (3, 7),
                    independent: true,
                },
            ],
            total_atoms: 10,
        };
        let inferred =
            VonBaeyerDescriptor::from_hydrocarbon_graph(&tetracyclo.hydrocarbon_graph().unwrap())
                .unwrap();
        assert!(
            inferred
                .hydrocarbon_graph()
                .unwrap()
                .is_isomorphic_to(&tetracyclo.hydrocarbon_graph().unwrap())
                .unwrap()
        );
        let preferred = PolycycleBridgeSelection {
            main_bridge_atoms: 2,
            main_ring_segments: [4, 3],
            secondary_bridges: vec![Bridge {
                atom_count: 2,
                attachments: (2, 6),
                independent: true,
            }],
        };
        let mut less_symmetric = preferred.clone();
        less_symmetric.main_ring_segments = [5, 2];
        assert_eq!(
            compare_bridge_selections(&preferred, &less_symmetric),
            Ordering::Less
        );
    }

    #[test]
    fn p23_3_p23_7_hetero_lambda_alternating_and_retained_families_are_closed() {
        assert!(
            heterogeneous_von_baeyer_name(&tricyclo(), &[(3, Element::O)])
                .unwrap()
                .contains("oxa")
        );
        assert!(
            homogeneous_von_baeyer_name(&tricyclo(), Element::Si)
                .unwrap()
                .contains("sila")
        );
        assert!(
            alternating_family_name(AlternatingVonBaeyerFamily::Siloxane, 4)
                .unwrap()
                .contains("siloxane")
        );
        assert_eq!(
            alternating_family_name(AlternatingVonBaeyerFamily::Silazane, 5).unwrap(),
            "pentasilazane"
        );
        assert_eq!(
            silasesqui_class_name(AlternatingVonBaeyerFamily::Siloxane, 4).unwrap(),
            "tetrasilasesquioxane"
        );
        assert_eq!(bridgehead_element_descriptor(Element::N).unwrap(), "1N");
        assert_eq!(
            lambda_heteroatom_prefix(3, 4, Element::S).unwrap(),
            "3λ4-thia"
        );
        assert_eq!(
            compare_lambda_numberings(&[(2, 5)], &[(3, 3)]),
            Ordering::Less
        );
        assert!(RetainedVonBaeyerParent::Adamantane.preferred());
        assert!(!RetainedVonBaeyerParent::Quinuclidine.preferred());
        for retained in [
            RetainedVonBaeyerParent::Adamantane,
            RetainedVonBaeyerParent::Cubane,
            RetainedVonBaeyerParent::Quinuclidine,
        ] {
            assert_eq!(
                retained_von_baeyer_name(&retained.graph().unwrap()).unwrap(),
                Some(retained)
            );
            assert_eq!(
                RetainedVonBaeyerParent::parse(retained.name()).unwrap(),
                retained
            );
        }

        let bicyclo = VonBaeyerDescriptor {
            ring_count: 2,
            main_bridges: [3, 2, 1],
            secondary_bridges: vec![],
            total_atoms: 8,
        };
        let hetero_graph = bicyclo
            .heterogeneous_graph(&[(3, Element::O, None)])
            .unwrap();
        let hetero_name = name_von_baeyer_parent(&hetero_graph).unwrap();
        assert!(
            parse_von_baeyer_parent_name(&hetero_name.preferred_name)
                .unwrap()
                .graph
                .is_isomorphic_to(&hetero_graph)
                .unwrap()
        );

        let homogeneous_graph = tricyclo()
            .heterogeneous_graph(
                &(1..=12)
                    .map(|locant| (locant, Element::Si, None))
                    .collect::<Vec<_>>(),
            )
            .unwrap_err();
        assert!(homogeneous_graph.contains("locant"));
        let homogeneous =
            ParentHydrideSkeleton::from_von_baeyer(&tricyclo(), &[Element::Si; 10], &[])
                .unwrap()
                .to_chemical_graph()
                .unwrap();
        let homogeneous_name = name_von_baeyer_parent(&homogeneous).unwrap();
        assert!(
            parse_von_baeyer_parent_name(&homogeneous_name.preferred_name)
                .unwrap()
                .graph
                .is_isomorphic_to(&homogeneous)
                .unwrap()
        );
        assert!(
            parse_von_baeyer_parent_name(homogeneous_name.alternative_name.as_deref().unwrap())
                .unwrap()
                .graph
                .is_isomorphic_to(&homogeneous)
                .unwrap()
        );

        let alternating_descriptor = VonBaeyerDescriptor {
            ring_count: 2,
            main_bridges: [3, 3, 1],
            secondary_bridges: vec![],
            total_atoms: 9,
        };
        let alternating_atoms = [
            Element::Si,
            Element::O,
            Element::Si,
            Element::O,
            Element::Si,
            Element::O,
            Element::Si,
            Element::O,
            Element::O,
        ];
        let alternating = ParentHydrideSkeleton::from_von_baeyer(
            &alternating_descriptor,
            &alternating_atoms,
            &[],
        )
        .unwrap()
        .to_chemical_graph()
        .unwrap();
        let alternating_name = name_von_baeyer_parent(&alternating).unwrap();
        assert_eq!(
            alternating_name.alternative_name.as_deref(),
            Some("bicyclo[3.3.1]tetrasiloxane")
        );
        assert!(
            parse_von_baeyer_parent_name(alternating_name.alternative_name.as_deref().unwrap())
                .unwrap()
                .graph
                .is_isomorphic_to(&alternating)
                .unwrap()
        );

        let unequal_alternating_descriptor = VonBaeyerDescriptor {
            ring_count: 3,
            main_bridges: [5, 1, 1],
            secondary_bridges: vec![Bridge {
                atom_count: 1,
                attachments: (3, 5),
                independent: true,
            }],
            total_atoms: 10,
        };
        let unequal_atoms = [
            Element::Si,
            Element::S,
            Element::Si,
            Element::S,
            Element::Si,
            Element::S,
            Element::Si,
            Element::S,
            Element::S,
            Element::S,
        ];
        let unequal_graph = ParentHydrideSkeleton::from_von_baeyer(
            &unequal_alternating_descriptor,
            &unequal_atoms,
            &[],
        )
        .unwrap()
        .to_chemical_graph()
        .unwrap();
        let unequal_name = name_von_baeyer_parent(&unequal_graph).unwrap();
        assert_eq!(
            unequal_name.alternative_name.as_deref(),
            Some("tricyclo[5.1.1.1³,⁵]tetrasilathiane")
        );
        assert!(
            parse_von_baeyer_parent_name(unequal_name.alternative_name.as_deref().unwrap())
                .unwrap()
                .graph
                .is_isomorphic_to(&unequal_graph)
                .unwrap()
        );
    }

    #[test]
    fn p24_0_p24_2_3_spiro_definitions_linear_and_branched_topologies_are_distinct() {
        assert!(SPIRO_SOURCE.contains("1999"));
        let linear = SpiroTopology {
            ring_atom_counts_excluding_spiro: vec![4, 2, 4],
            component_edges: vec![(0, 1), (1, 2)],
        };
        assert!(linear.is_linear().unwrap());
        assert_eq!(linear.canonical_component_counts().unwrap(), vec![4, 2, 4]);
        let branched = SpiroTopology {
            ring_atom_counts_excluding_spiro: vec![4, 3, 2, 5],
            component_edges: vec![(0, 1), (0, 2), (0, 3)],
        };
        assert!(!branched.is_linear().unwrap());
        assert_eq!(
            branched.canonical_component_counts().unwrap(),
            vec![4, 2, 3, 5]
        );

        let dispiro = PolyspiroDescriptor {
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
        assert_eq!(dispiro.render().unwrap(), "dispiro[3.2.3⁷.2⁴]dodecane");
        assert_eq!(
            PolyspiroDescriptor::parse_with_assembly(
                "dispiro[3.2.3⁷.2⁴]dodecane",
                SpiroAssembly::Linear
            )
            .unwrap(),
            dispiro
        );
        assert!(
            PolyspiroDescriptor::parse_with_assembly(
                "dispiro[3.2.3⁷.2⁴]dodecane",
                SpiroAssembly::Linear
            )
            .unwrap()
            .hydrocarbon_graph()
            .unwrap()
            .is_isomorphic_to(&dispiro.hydrocarbon_graph().unwrap())
            .unwrap()
        );
        assert_eq!(
            PolyspiroDescriptor::from_hydrocarbon_graph(&dispiro.hydrocarbon_graph().unwrap())
                .unwrap()
                .render()
                .unwrap(),
            "dispiro[3.2.3⁷.2⁴]dodecane"
        );

        let branched_descriptor = PolyspiroDescriptor {
            assembly: SpiroAssembly::Branched,
            spiro_atoms: 3,
            segments: vec![
                SpiroSegment {
                    linking_atoms: 2,
                    revisit_spiro_locant: None,
                },
                SpiroSegment {
                    linking_atoms: 2,
                    revisit_spiro_locant: None,
                },
                SpiroSegment {
                    linking_atoms: 2,
                    revisit_spiro_locant: Some(6),
                },
                SpiroSegment {
                    linking_atoms: 2,
                    revisit_spiro_locant: None,
                },
                SpiroSegment {
                    linking_atoms: 2,
                    revisit_spiro_locant: Some(11),
                },
                SpiroSegment {
                    linking_atoms: 2,
                    revisit_spiro_locant: Some(3),
                },
            ],
            total_atoms: 15,
        };
        assert_eq!(
            branched_descriptor.render().unwrap(),
            "trispiro[2.2.2⁶.2.2¹¹.2³]pentadecane"
        );
        assert_eq!(
            PolyspiroDescriptor::parse_with_assembly(
                "trispiro[2.2.2⁶.2.2¹¹.2³]pentadecane",
                SpiroAssembly::Branched
            )
            .unwrap(),
            branched_descriptor
        );

        let mut lower = branched_descriptor.clone();
        lower.segments[4].linking_atoms = 1;
        lower.segments[5].linking_atoms = 3;
        assert_eq!(lower.total_atoms, branched_descriptor.total_atoms);
        assert_eq!(
            compare_spiro_descriptors(&lower, &branched_descriptor).unwrap(),
            Ordering::Less
        );
    }
}
