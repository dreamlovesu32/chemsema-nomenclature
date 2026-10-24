//! Structure-driven bridge-prefix naming for Blue Book P-25.4.2.

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use super::preferred::{
    P44_2_1_RING_CRITERIA, P4421RingSeniorityProfile, compare_p44_2_1_ring_profiles,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P25BridgeFragmentAtom {
    pub atomic_number: u8,
    pub hydrogens: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P25BridgeFragmentBond {
    pub atoms: [usize; 2],
    pub order: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P25BridgeAttachment {
    pub atom: usize,
    pub order: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P25BridgeParentAttachment {
    pub bridge_atom: usize,
    pub parent_locant: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct P25BridgeAtomNumber {
    pub atom: usize,
    pub number: usize,
    pub fusion_letter: Option<char>,
}

/// A bridge without its parent fused system. Atom indices are local to the
/// fragment; attachments record the bonds that will join it to the parent.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P25BridgeFragment {
    pub atoms: Vec<P25BridgeFragmentAtom>,
    pub bonds: Vec<P25BridgeFragmentBond>,
    pub attachments: Vec<P25BridgeAttachment>,
}

/// One bond between two simple-bridge components of a composite bridge.
///
/// `*_attachment` addresses an entry in the corresponding fragment's
/// `attachments` array, rather than merely an atom.  That distinction is
/// required for polyvalent components with two free valences on one atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P25CompositeBridgeConnection {
    pub left_part: usize,
    pub left_attachment: usize,
    pub right_part: usize,
    pub right_attachment: usize,
}

/// P-25.4.2.3 composite-bridge connectivity.  Attachments consumed by
/// `connections` join simple bridge components; every unconsumed attachment
/// joins the fused parent.  The component graph is nomenclaturally traversed
/// as a path, so its two terminal components and every cyclic component's
/// entry/exit direction are properties of the structure, not caller ordering.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P25CompositeBridgeTopology {
    pub parts: Vec<P25BridgeFragment>,
    pub connections: Vec<P25CompositeBridgeConnection>,
}

/// Parses the complete preselected homogeneous acyclic heteroatom bridge
/// table in P-25.4.2.1.4 (PDF pp. 239-240) into the same structure object
/// consumed by [`preferred_p25_bridge_prefix`].
///
/// This is intentionally an exact preferred-prefix vocabulary. Historical
/// `epi` alternatives from the source table are not accepted on the PIN path.
pub fn p25_homogeneous_bridge_fragment(prefix: &str) -> Option<P25BridgeFragment> {
    let (atoms, orders): (&[(u8, u8)], &[u8]) = match prefix {
        "epoxy" => (&[(8, 0)], &[]),
        "epidioxy" => (&[(8, 0), (8, 0)], &[1]),
        "epitrioxy" => (&[(8, 0), (8, 0), (8, 0)], &[1, 1]),
        "sulfano" => (&[(16, 0)], &[]),
        "λ4-sulfano" => (&[(16, 2)], &[]),
        "disulfano" => (&[(16, 0), (16, 0)], &[1]),
        "selano" => (&[(34, 0)], &[]),
        "tellano" => (&[(52, 0)], &[]),
        "silano" => (&[(14, 2)], &[]),
        "stannano" => (&[(50, 2)], &[]),
        "azano" => (&[(7, 1)], &[]),
        "diazano" => (&[(7, 1), (7, 1)], &[1]),
        "diazeno" => (&[(7, 0), (7, 0)], &[2]),
        "epitriazano" => (&[(7, 1), (7, 1), (7, 1)], &[1, 1]),
        "epitriaz[1]eno" => (&[(7, 1), (7, 0), (7, 0)], &[1, 2]),
        "phosphano" => (&[(15, 1)], &[]),
        "borano" => (&[(5, 1)], &[]),
        _ => return None,
    };
    let atoms = atoms
        .iter()
        .map(|(atomic_number, hydrogens)| P25BridgeFragmentAtom {
            atomic_number: *atomic_number,
            hydrogens: *hydrogens,
        })
        .collect::<Vec<_>>();
    let bonds = orders
        .iter()
        .enumerate()
        .map(|(index, order)| P25BridgeFragmentBond {
            atoms: [index, index + 1],
            order: *order,
        })
        .collect();
    let last = atoms.len() - 1;
    Some(P25BridgeFragment {
        atoms,
        bonds,
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment {
                atom: last,
                order: 1,
            },
        ],
    })
}

/// Names a simple bridge from connectivity and attachment bond orders.
///
/// The implementation covers the generative acyclic hydrocarbon rule in
/// P-25.4.2.1.1 and the complete explicitly enumerated homogeneous acyclic
/// heteroatom and monoatomic polyvalent set on PDF pp. 239-241. Unsupported
/// topologies remain explicit instead of being guessed from a formula.
pub fn preferred_p25_bridge_prefix(fragment: &P25BridgeFragment) -> Result<String, String> {
    validate_fragment(fragment)?;
    if fragment.atoms.len() == 1 {
        if let Some(name) = monoatomic_polyvalent_prefix(fragment) {
            return Ok(name.into());
        }
    }
    if fragment.attachments.len() > 2
        || fragment
            .attachments
            .iter()
            .any(|attachment| attachment.order != 1)
    {
        if let Some(name) = polyatomic_polyvalent_prefix(fragment)? {
            return Ok(name);
        }
    }
    if fragment.attachments.len() != 2
        || fragment
            .attachments
            .iter()
            .any(|attachment| attachment.order != 1)
    {
        return Err(
            "P-25.4.2 bridge topology is not an implemented simple divalent or monoatomic polyvalent bridge"
                .into(),
        );
    }
    if let Some(name) = cyclic_source_prefix(fragment) {
        return Ok(name.into());
    }
    let order = ordered_path(fragment)?;
    if fragment.atoms.iter().all(|atom| atom.atomic_number == 6) {
        return acyclic_hydrocarbon_prefix(fragment, &order);
    }
    homogeneous_heteroatom_prefix(fragment, &order)
        .map(str::to_owned)
        .ok_or_else(|| {
            "P-25.4.2 heteroatom bridge is not one of the source-enumerated preferred prefixes"
                .into()
        })
}

/// P-25.4.2.3: orders already separated contiguous simple-bridge fragments
/// and renders the composite prefix, including the required parentheses.
pub fn preferred_p25_composite_bridge_prefix(
    parts: &[P25BridgeFragment],
) -> Result<String, String> {
    if parts.len() < 2 {
        return Err("P-25.4.2.3 composite bridge requires at least two simple bridges".into());
    }
    let mut named = parts
        .iter()
        .map(|fragment| Ok((preferred_p25_bridge_prefix(fragment)?, fragment)))
        .collect::<Result<Vec<_>, String>>()?;
    // P-25.4.2.3.1(a-d), PDF p. 242: heteroatom priority, then senior
    // ring, longer acyclic chain, and finally alphanumerical order.
    named.sort_by(|left, right| {
        compare_composite_bridge_parts(left.1, right.1).then_with(|| left.0.cmp(&right.0))
    });
    let mut rendered = String::new();
    for (index, (name, _)) in named.iter().enumerate() {
        if index == 0 {
            rendered.push_str(name);
        } else if let Some(remainder) = name.strip_prefix("epi") {
            rendered.push_str(remainder);
        } else if let Some(remainder) = name.strip_prefix("ep") {
            rendered.push_str(remainder);
        } else {
            rendered.push_str(name);
        }
    }
    Ok(format!("({rendered})"))
}

/// Names a connected composite bridge from component topology.
///
/// P-25.4.2.3.1-.2 (PDF pp. 241-242): the terminal component preferred by
/// criteria (a)-(d) starts the traversal; contiguous simple bridge names are
/// concatenated, `epi`/`ep` is elided except on the first component, a cyclic
/// component that lies inside the path is parenthesized, and square brackets
/// replace the outer parentheses when nesting is required.  The directed
/// traversal also supplies the internal locant direction of a cyclic part,
/// distinguishing the printed `[2,3]furano` and `[3,2]furano` composites.
pub fn preferred_p25_composite_bridge_topology_prefix(
    topology: &P25CompositeBridgeTopology,
) -> Result<String, String> {
    let path = validate_and_order_composite_path(topology)?;
    let mut oriented_path = path.clone();
    let first = &topology.parts[path[0]];
    let last = &topology.parts[*path.last().expect("validated nonempty path")];
    if compare_composite_bridge_parts(first, last).is_gt() {
        oriented_path.reverse();
    }

    let mut rendered = String::new();
    let mut nested = false;
    for (position, part_index) in oriented_path.iter().copied().enumerate() {
        let previous = position.checked_sub(1).map(|index| oriented_path[index]);
        let next = oriented_path.get(position + 1).copied();
        let entry = composite_attachment_towards(topology, part_index, previous).or_else(|| {
            unconsumed_composite_attachments(topology, part_index)
                .into_iter()
                .next()
        });
        let exit = composite_attachment_towards(topology, part_index, next).or_else(|| {
            unconsumed_composite_attachments(topology, part_index)
                .into_iter()
                .next()
        });
        let mut name = oriented_p25_bridge_prefix(&topology.parts[part_index], entry, exit)?;
        if position != 0 {
            name = elide_noninitial_epi(&name).to_owned();
        }
        let is_internal_cyclic = position != 0
            && position + 1 != oriented_path.len()
            && cyclic_source_match(&topology.parts[part_index]).is_some();
        if is_internal_cyclic {
            nested = true;
            rendered.push('(');
            rendered.push_str(&name);
            rendered.push(')');
        } else {
            rendered.push_str(&name);
        }
    }
    if nested {
        Ok(format!("[{rendered}]"))
    } else {
        Ok(format!("({rendered})"))
    }
}

/// P-25.4.4-.4.1: returns bridge atom indices in bridge-numbering order.
pub fn number_p25_bridge_fragment(
    fragment: &P25BridgeFragment,
    parent_attachments: &[P25BridgeParentAttachment],
) -> Result<Vec<usize>, String> {
    validate_fragment(fragment)?;
    if parent_attachments.len() != fragment.attachments.len()
        || parent_attachments
            .iter()
            .any(|attachment| attachment.bridge_atom >= fragment.atoms.len())
    {
        return Err("P-25.4.4 parent and bridge attachment records do not correspond".into());
    }
    if fragment.atoms.len() == 1 {
        return Ok(vec![0]);
    }
    let mut neighbors = vec![Vec::<usize>::new(); fragment.atoms.len()];
    for bond in &fragment.bonds {
        neighbors[bond.atoms[0]].push(bond.atoms[1]);
        neighbors[bond.atoms[1]].push(bond.atoms[0]);
    }
    let highest_parent_locant = parent_attachments
        .iter()
        .map(|attachment| attachment.parent_locant)
        .max()
        .ok_or("P-25.4.4 bridge has no parent attachment locants")?;
    let starts = parent_attachments
        .iter()
        .filter_map(|attachment| {
            (attachment.parent_locant == highest_parent_locant).then_some(attachment.bridge_atom)
        })
        .collect::<Vec<_>>();
    if starts.len() != 1 {
        return Err(
            "P-25.4.4 highest parent attachment locant must identify one bridge end".into(),
        );
    }
    let start = starts[0];
    if fragment.bonds.len() + 1 == fragment.atoms.len() {
        // P-25.4.4, PDF p. 249: an acyclic bridge is numbered from the
        // end joined to the higher-numbered parent bridgehead.
        let mut order = Vec::with_capacity(fragment.atoms.len());
        let mut previous = None;
        let mut current = start;
        loop {
            order.push(current);
            let next = neighbors[current]
                .iter()
                .copied()
                .find(|candidate| Some(*candidate) != previous);
            let Some(next) = next else {
                break;
            };
            previous = Some(current);
            current = next;
        }
        if order.len() != fragment.atoms.len() {
            return Err("P-25.4.4 acyclic bridge is not a single connected path".into());
        }
        return Ok(order);
    }
    if fragment.bonds.len() == fragment.atoms.len()
        && neighbors.iter().all(|adjacent| adjacent.len() == 2)
    {
        let candidates = neighbors[start]
            .iter()
            .map(|next| cycle_numbering_candidate(&neighbors, start, *next))
            .collect::<Result<Vec<_>, String>>()?;
        return candidates
            .into_iter()
            .min_by_key(|order| bridge_numbering_key(fragment, parent_attachments, order))
            .ok_or_else(|| "P-25.4.4 cyclic bridge has no numbering path".into());
    }
    if let Some(candidates) = fused_bridge_perimeter_candidates(fragment, &neighbors, start)? {
        return candidates
            .into_iter()
            .min_by_key(|order| fused_bridge_numbering_key(fragment, order))
            .ok_or_else(|| "P-25.4.4 fused bridge has no peripheral numbering path".into());
    }
    Err(
        "P-25.4.4 numbering for a branched/polycyclic bridge with interior atoms requires component decomposition"
            .into(),
    )
}

/// P-25.4.4 and P-25.3.3.1.1: assigns the final global bridge locants,
/// including lettered fusion locants on a fused cyclic bridge.
pub fn locants_for_p25_bridge_fragment(
    fragment: &P25BridgeFragment,
    parent_attachments: &[P25BridgeParentAttachment],
) -> Result<Vec<P25BridgeAtomNumber>, String> {
    let order = number_p25_bridge_fragment(fragment, parent_attachments)?;
    let first_number = parent_attachments
        .iter()
        .map(|attachment| attachment.parent_locant)
        .max()
        .ok_or("P-25.4.4 bridge has no parent attachment locants")?
        + 1;
    let internal_degrees = (0..fragment.atoms.len())
        .map(|atom| fragment_internal_degree(fragment, atom))
        .collect::<Vec<_>>();
    let fused = fragment.bonds.len() + 1 > fragment.atoms.len()
        && internal_degrees.iter().any(|degree| *degree > 2);
    if !fused {
        return Ok(order
            .into_iter()
            .enumerate()
            .map(|(offset, atom)| P25BridgeAtomNumber {
                atom,
                number: first_number + offset,
                fusion_letter: None,
            })
            .collect());
    }

    let mut next_number = first_number;
    let mut last_numeric = None;
    let mut next_letter = 'a';
    let mut numbered = Vec::with_capacity(order.len());
    for atom in order {
        if internal_degrees[atom] > 2 {
            let number = last_numeric
                .ok_or("P-25.3.3.1.1 fused bridge numbering cannot start at a fusion atom")?;
            numbered.push(P25BridgeAtomNumber {
                atom,
                number,
                fusion_letter: Some(next_letter),
            });
            next_letter = char::from_u32(next_letter as u32 + 1)
                .ok_or("P-25.3.3.1.1 too many consecutive fusion locants")?;
        } else {
            numbered.push(P25BridgeAtomNumber {
                atom,
                number: next_number,
                fusion_letter: None,
            });
            last_numeric = Some(next_number);
            next_number += 1;
            next_letter = 'a';
        }
    }
    Ok(numbered)
}

fn cycle_numbering_candidate(
    neighbors: &[Vec<usize>],
    start: usize,
    next: usize,
) -> Result<Vec<usize>, String> {
    let mut order = vec![start];
    let mut previous = start;
    let mut current = next;
    while current != start {
        if order.contains(&current) {
            return Err("P-25.4.4 cyclic bridge traversal repeats an atom".into());
        }
        order.push(current);
        let following = neighbors[current]
            .iter()
            .copied()
            .find(|candidate| *candidate != previous)
            .ok_or("P-25.4.4 cyclic bridge traversal is interrupted")?;
        previous = current;
        current = following;
    }
    if order.len() != neighbors.len() {
        return Err("P-25.4.4 cyclic bridge is disconnected".into());
    }
    Ok(order)
}

fn fused_bridge_perimeter_candidates(
    fragment: &P25BridgeFragment,
    neighbors: &[Vec<usize>],
    start: usize,
) -> Result<Option<Vec<Vec<usize>>>, String> {
    let fusion_atoms = neighbors
        .iter()
        .enumerate()
        .filter_map(|(atom, adjacent)| (adjacent.len() > 2).then_some(atom))
        .collect::<Vec<_>>();
    if fusion_atoms.is_empty() {
        return Ok(None);
    }
    // P-25.3.3.1.1, read together with P-25.4.4 on PDF pp. 249-250:
    // remove bonds shared by two rings; the remaining peripheral circuit is
    // numbered in either possible direction from the required starting end.
    // A bridge with atoms outside that circuit needs the separate interior-
    // atom procedure and is deliberately not flattened into this case.
    let is_shared_fusion_bond =
        |left: usize, right: usize| neighbors[left].len() > 2 && neighbors[right].len() > 2;
    let mut perimeter = vec![Vec::<usize>::new(); fragment.atoms.len()];
    for bond in &fragment.bonds {
        let [left, right] = bond.atoms;
        if !is_shared_fusion_bond(left, right) {
            perimeter[left].push(right);
            perimeter[right].push(left);
        }
    }
    if perimeter.iter().any(|adjacent| adjacent.len() != 2) {
        return Ok(None);
    }
    if neighbors[start].len() > 2 {
        return Err("P-25.3.3.1.1 fused bridge attachment starts at a fusion atom".into());
    }
    let candidates = perimeter[start]
        .iter()
        .map(|next| cycle_numbering_candidate(&perimeter, start, *next))
        .collect::<Result<Vec<_>, String>>()?;
    Ok(Some(candidates))
}

fn fused_bridge_numbering_key(
    fragment: &P25BridgeFragment,
    order: &[usize],
) -> (Vec<(usize, u8)>, Vec<(usize, u8)>) {
    let provisional = provisional_fused_locants(fragment, order);
    let heteroatoms = provisional
        .iter()
        .filter_map(|(atom, locant)| (fragment.atoms[*atom].atomic_number != 6).then_some(*locant))
        .collect();
    let bridgeheads = provisional
        .iter()
        .filter_map(|(atom, locant)| {
            (fragment_internal_degree(fragment, *atom) > 2).then_some(*locant)
        })
        .collect();
    // P-25.4.4.1(a-b): heteroatoms first, then bridgehead/fusion atoms.
    (heteroatoms, bridgeheads)
}

fn provisional_fused_locants(
    fragment: &P25BridgeFragment,
    order: &[usize],
) -> Vec<(usize, (usize, u8))> {
    let mut next_number = 1usize;
    let mut last_numeric = 0usize;
    let mut next_letter = 1u8;
    order
        .iter()
        .map(|atom| {
            if fragment_internal_degree(fragment, *atom) > 2 {
                let locant = (last_numeric, next_letter);
                next_letter += 1;
                (*atom, locant)
            } else {
                let locant = (next_number, 0);
                last_numeric = next_number;
                next_number += 1;
                next_letter = 1;
                (*atom, locant)
            }
        })
        .collect()
}

fn bridge_numbering_key(
    fragment: &P25BridgeFragment,
    parent_attachments: &[P25BridgeParentAttachment],
    order: &[usize],
) -> (Vec<usize>, Vec<usize>) {
    // P-25.4.4.1(a-b), PDF pp. 249-250: after the required starting end,
    // minimize heteroatom locants and then locants of bridgehead atoms within
    // the bridge.
    let heteroatom_locants = order
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (fragment.atoms[*atom].atomic_number != 6).then_some(index + 1))
        .collect();
    let bridgehead_locants = order
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            parent_attachments
                .iter()
                .any(|attachment| attachment.bridge_atom == *atom)
                .then_some(index + 1)
        })
        .collect();
    (heteroatom_locants, bridgehead_locants)
}

fn compare_composite_bridge_parts(
    left: &P25BridgeFragment,
    right: &P25BridgeFragment,
) -> std::cmp::Ordering {
    // P-25.4.2.3.1(a): compare only the first heteroatom in the printed
    // sequence that distinguishes the simple bridges.
    const HETEROATOM_ORDER: &[u8] = &[
        8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81,
    ];
    let heteroatom_rank = |fragment: &P25BridgeFragment| {
        fragment
            .atoms
            .iter()
            .filter_map(|atom| {
                HETEROATOM_ORDER
                    .iter()
                    .position(|atomic_number| *atomic_number == atom.atomic_number)
            })
            .min()
            .unwrap_or(usize::MAX)
    };
    let by_heteroatom = heteroatom_rank(left).cmp(&heteroatom_rank(right));
    if !by_heteroatom.is_eq() {
        return by_heteroatom;
    }

    let cycle_rank = |fragment: &P25BridgeFragment| {
        fragment
            .bonds
            .len()
            .saturating_add(1)
            .saturating_sub(fragment.atoms.len())
    };
    let left_cycles = cycle_rank(left);
    let right_cycles = cycle_rank(right);
    // P-25.4.2.3.1(b): if only one component contains a ring system, it is
    // the senior ring-containing bridge. If both do, apply the general
    // P-44.2.1 ring-system criteria successively instead of using a coarse
    // cyclic/noncyclic flag.
    match (left_cycles > 0, right_cycles > 0) {
        (true, false) => return std::cmp::Ordering::Less,
        (false, true) => return std::cmp::Ordering::Greater,
        (true, true) => {
            let profile = |fragment: &P25BridgeFragment, ring_count| P4421RingSeniorityProfile {
                name: String::new(),
                heteroatoms: fragment
                    .atoms
                    .iter()
                    .filter_map(|atom| (atom.atomic_number != 6).then_some(atom.atomic_number))
                    .collect(),
                ring_count,
                skeletal_atoms: fragment.atoms.len(),
            };
            let left_profile = profile(left, left_cycles);
            let right_profile = profile(right, right_cycles);
            for criterion in P44_2_1_RING_CRITERIA {
                let ordering =
                    compare_p44_2_1_ring_profiles(&left_profile, &right_profile, *criterion);
                if !ordering.is_eq() {
                    return ordering;
                }
            }
        }
        (false, false) => {
            // P-25.4.2.3.1(c): among acyclic components, the longer chain is
            // cited first.
            let by_length = right.atoms.len().cmp(&left.atoms.len());
            if !by_length.is_eq() {
                return by_length;
            }
        }
    }
    std::cmp::Ordering::Equal
}

struct CyclicBridgeSpec {
    name: &'static str,
    atoms: &'static [(u8, u8)],
    bonds: &'static [(usize, usize, u8)],
    attachments: &'static [(usize, u8)],
}

// P-25.4.2.1.2-.3 and P-25.4.2.1.5, PDF pp. 238-240. These bridge
// components are matched as attributed graphs, so caller atom order cannot
// change `epi` use, retained fusion-prefix use, or attachment locants.
const CYCLIC_BRIDGE_SPECS: &[CyclicBridgeSpec] = &[
    CyclicBridgeSpec {
        name: "[1,3]epicyclopropa",
        atoms: &[(6, 1), (6, 2), (6, 1)],
        bonds: &[(0, 1, 1), (1, 2, 1), (2, 0, 1)],
        attachments: &[(0, 1), (2, 1)],
    },
    CyclicBridgeSpec {
        name: "[1,2]epicyclopenta",
        atoms: &[(6, 1), (6, 0), (6, 1), (6, 1), (6, 1)],
        bonds: &[(0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 0, 1)],
        attachments: &[(0, 1), (1, 1)],
    },
    CyclicBridgeSpec {
        name: "[1,2]benzeno",
        atoms: &[(6, 0), (6, 0), (6, 1), (6, 1), (6, 1), (6, 1)],
        bonds: &[
            (0, 1, 1),
            (1, 2, 2),
            (2, 3, 1),
            (3, 4, 2),
            (4, 5, 1),
            (5, 0, 2),
        ],
        attachments: &[(0, 1), (1, 1)],
    },
    CyclicBridgeSpec {
        name: "[1,3]benzeno",
        atoms: &[(6, 0), (6, 1), (6, 0), (6, 1), (6, 1), (6, 1)],
        bonds: &[
            (0, 1, 1),
            (1, 2, 2),
            (2, 3, 1),
            (3, 4, 2),
            (4, 5, 1),
            (5, 0, 2),
        ],
        attachments: &[(0, 1), (2, 1)],
    },
    CyclicBridgeSpec {
        name: "[1,4]benzeno",
        atoms: &[(6, 0), (6, 1), (6, 1), (6, 0), (6, 1), (6, 1)],
        bonds: &[
            (0, 1, 1),
            (1, 2, 2),
            (2, 3, 1),
            (3, 4, 2),
            (4, 5, 1),
            (5, 0, 2),
        ],
        attachments: &[(0, 1), (3, 1)],
    },
    CyclicBridgeSpec {
        name: "[1,2]naphthaleno",
        atoms: &[
            (6, 0),
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 1),
            (6, 1),
            (6, 0),
        ],
        // Conventional naphthalene locants 1,2,3,4,4a,5,6,7,8,8a.
        bonds: &[
            (0, 1, 2),
            (1, 2, 1),
            (2, 3, 2),
            (3, 4, 1),
            (4, 5, 2),
            (5, 6, 1),
            (6, 7, 2),
            (7, 8, 1),
            (8, 9, 2),
            (9, 0, 1),
            (4, 9, 1),
        ],
        attachments: &[(0, 1), (1, 1)],
    },
    CyclicBridgeSpec {
        name: "[1,3]epindeno",
        // Conventional indene locants 1,2,3,3a,4,5,6,7,7a.  P-25.4.2.1.3,
        // PDF p. 239: the bridge free valences occupy 1 and 3 and `epi`
        // distinguishes the bridge prefix from the fusion prefix `indeno`.
        atoms: &[
            (6, 1),
            (6, 1),
            (6, 0),
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 1),
            (6, 1),
            (6, 0),
        ],
        bonds: &[
            (0, 1, 1),
            (1, 2, 2),
            (2, 3, 1),
            (3, 8, 1),
            (8, 0, 1),
            (3, 4, 2),
            (4, 5, 1),
            (5, 6, 2),
            (6, 7, 1),
            (7, 8, 2),
        ],
        attachments: &[(0, 1), (2, 1)],
    },
    CyclicBridgeSpec {
        name: "[1,8]naphthaleno",
        atoms: &[
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 1),
            (6, 0),
            (6, 1),
            (6, 1),
            (6, 1),
            (6, 0),
            (6, 0),
        ],
        bonds: &[
            (0, 1, 2),
            (1, 2, 1),
            (2, 3, 2),
            (3, 4, 1),
            (4, 5, 2),
            (5, 6, 1),
            (6, 7, 2),
            (7, 8, 1),
            (8, 9, 2),
            (9, 0, 1),
            (4, 9, 1),
        ],
        attachments: &[(0, 1), (8, 1)],
    },
    CyclicBridgeSpec {
        name: "epoxireno",
        atoms: &[(8, 0), (6, 0), (6, 0)],
        bonds: &[(0, 1, 1), (1, 2, 2), (2, 0, 1)],
        attachments: &[(1, 1), (2, 1)],
    },
    CyclicBridgeSpec {
        name: "[2,3]furano",
        atoms: &[(8, 0), (6, 0), (6, 0), (6, 1), (6, 1)],
        bonds: &[(0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 0, 1)],
        attachments: &[(1, 1), (2, 1)],
    },
    CyclicBridgeSpec {
        name: "[2,3]epipyrano",
        atoms: &[(8, 0), (6, 1), (6, 0), (6, 1), (6, 1), (6, 1)],
        bonds: &[
            (0, 1, 1),
            (1, 2, 1),
            (2, 3, 2),
            (3, 4, 1),
            (4, 5, 2),
            (5, 0, 1),
        ],
        attachments: &[(1, 1), (2, 1)],
    },
    CyclicBridgeSpec {
        name: "[2,5]epipyrano",
        atoms: &[(8, 0), (6, 1), (6, 1), (6, 1), (6, 0), (6, 1)],
        bonds: &[
            (0, 1, 1),
            (1, 2, 1),
            (2, 3, 2),
            (3, 4, 1),
            (4, 5, 2),
            (5, 0, 1),
        ],
        attachments: &[(1, 1), (4, 1)],
    },
    CyclicBridgeSpec {
        name: "[3,4]epi[1,2,4]triazolo",
        atoms: &[(7, 0), (7, 0), (6, 0), (7, 0), (6, 1)],
        bonds: &[(0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 0, 1)],
        attachments: &[(2, 1), (3, 1)],
    },
    CyclicBridgeSpec {
        name: "[2,5]epipyrrolo",
        atoms: &[(7, 1), (6, 0), (6, 1), (6, 1), (6, 0)],
        bonds: &[(0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 0, 1)],
        attachments: &[(1, 1), (4, 1)],
    },
];

fn cyclic_source_prefix(fragment: &P25BridgeFragment) -> Option<&'static str> {
    cyclic_source_match(fragment).map(|(specification, _)| specification.name)
}

fn cyclic_source_match(
    fragment: &P25BridgeFragment,
) -> Option<(&'static CyclicBridgeSpec, Vec<usize>)> {
    CYCLIC_BRIDGE_SPECS.iter().find_map(|specification| {
        fragment_cyclic_mapping(fragment, specification).map(|mapping| (specification, mapping))
    })
}

fn fragment_cyclic_mapping(
    fragment: &P25BridgeFragment,
    specification: &CyclicBridgeSpec,
) -> Option<Vec<usize>> {
    if fragment.atoms.len() != specification.atoms.len()
        || fragment.bonds.len() != specification.bonds.len()
        || fragment.attachments.len() != specification.attachments.len()
    {
        return None;
    }
    let mut mapping = vec![usize::MAX; fragment.atoms.len()];
    let mut used = vec![false; fragment.atoms.len()];
    match_cyclic_atom(fragment, specification, 0, &mut mapping, &mut used).then_some(mapping)
}

fn match_cyclic_atom(
    fragment: &P25BridgeFragment,
    specification: &CyclicBridgeSpec,
    source_index: usize,
    mapping: &mut [usize],
    used: &mut [bool],
) -> bool {
    if source_index == specification.atoms.len() {
        return cyclic_mapping_matches(fragment, specification, mapping);
    }
    let (atomic_number, hydrogens) = specification.atoms[source_index];
    for candidate in 0..fragment.atoms.len() {
        if used[candidate]
            || fragment.atoms[candidate].atomic_number != atomic_number
            || fragment.atoms[candidate].hydrogens != hydrogens
            || fragment_internal_degree(fragment, candidate)
                != spec_internal_degree(specification, source_index)
            || fragment_attachment_orders(fragment, candidate)
                != spec_attachment_orders(specification, source_index)
        {
            continue;
        }
        mapping[source_index] = candidate;
        used[candidate] = true;
        if match_cyclic_atom(fragment, specification, source_index + 1, mapping, used) {
            return true;
        }
        used[candidate] = false;
        mapping[source_index] = usize::MAX;
    }
    false
}

fn cyclic_mapping_matches(
    fragment: &P25BridgeFragment,
    specification: &CyclicBridgeSpec,
    mapping: &[usize],
) -> bool {
    specification.bonds.iter().all(|(left, right, order)| {
        fragment.bonds.iter().any(|bond| {
            bond.order == *order
                && (bond.atoms == [mapping[*left], mapping[*right]]
                    || bond.atoms == [mapping[*right], mapping[*left]])
        })
    })
}

fn fragment_internal_degree(fragment: &P25BridgeFragment, atom: usize) -> usize {
    fragment
        .bonds
        .iter()
        .filter(|bond| bond.atoms.contains(&atom))
        .count()
}

fn spec_internal_degree(specification: &CyclicBridgeSpec, atom: usize) -> usize {
    specification
        .bonds
        .iter()
        .filter(|(left, right, _)| *left == atom || *right == atom)
        .count()
}

fn fragment_attachment_orders(fragment: &P25BridgeFragment, atom: usize) -> Vec<u8> {
    let mut orders = fragment
        .attachments
        .iter()
        .filter_map(|attachment| (attachment.atom == atom).then_some(attachment.order))
        .collect::<Vec<_>>();
    orders.sort_unstable();
    orders
}

fn spec_attachment_orders(specification: &CyclicBridgeSpec, atom: usize) -> Vec<u8> {
    let mut orders = specification
        .attachments
        .iter()
        .filter_map(|(attachment_atom, order)| (*attachment_atom == atom).then_some(*order))
        .collect::<Vec<_>>();
    orders.sort_unstable();
    orders
}

fn validate_and_order_composite_path(
    topology: &P25CompositeBridgeTopology,
) -> Result<Vec<usize>, String> {
    if topology.parts.len() < 2 {
        return Err("P-25.4.2.3 composite bridge requires at least two simple bridges".into());
    }
    for part in &topology.parts {
        validate_fragment(part)?;
    }
    if topology.connections.len() + 1 != topology.parts.len() {
        return Err("P-25.4.2.3 simple-bridge component graph must be a connected path".into());
    }
    let mut adjacent = vec![Vec::<usize>::new(); topology.parts.len()];
    let mut used_attachments = topology
        .parts
        .iter()
        .map(|part| vec![false; part.attachments.len()])
        .collect::<Vec<_>>();
    for connection in &topology.connections {
        if connection.left_part >= topology.parts.len()
            || connection.right_part >= topology.parts.len()
            || connection.left_part == connection.right_part
            || connection.left_attachment >= topology.parts[connection.left_part].attachments.len()
            || connection.right_attachment
                >= topology.parts[connection.right_part].attachments.len()
        {
            return Err("P-25.4.2.3 composite bridge has an invalid component connection".into());
        }
        if used_attachments[connection.left_part][connection.left_attachment]
            || used_attachments[connection.right_part][connection.right_attachment]
        {
            return Err(
                "P-25.4.2.3 one simple-bridge free valence cannot join two components".into(),
            );
        }
        used_attachments[connection.left_part][connection.left_attachment] = true;
        used_attachments[connection.right_part][connection.right_attachment] = true;
        adjacent[connection.left_part].push(connection.right_part);
        adjacent[connection.right_part].push(connection.left_part);
    }
    if adjacent.iter().any(|neighbors| neighbors.len() > 2) {
        return Err(
            "P-25.4.2.3 branched component graphs require recursive dependent-bridge citation"
                .into(),
        );
    }
    let endpoints = adjacent
        .iter()
        .enumerate()
        .filter_map(|(part, neighbors)| (neighbors.len() == 1).then_some(part))
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return Err("P-25.4.2.3 composite bridge component graph is cyclic or disconnected".into());
    }
    let parent_valence_count = used_attachments
        .iter()
        .flatten()
        .filter(|is_used| !**is_used)
        .count();
    if parent_valence_count < 2 {
        return Err(
            "P-25.4.2.3 composite bridge must retain at least two valences for the fused parent"
                .into(),
        );
    }
    let mut order = Vec::with_capacity(topology.parts.len());
    let mut previous = None;
    let mut current = endpoints[0];
    loop {
        order.push(current);
        let next = adjacent[current]
            .iter()
            .copied()
            .find(|candidate| Some(*candidate) != previous);
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    if order.len() != topology.parts.len() {
        return Err("P-25.4.2.3 composite bridge component graph is disconnected".into());
    }
    Ok(order)
}

fn composite_attachment_towards(
    topology: &P25CompositeBridgeTopology,
    part: usize,
    neighbor: Option<usize>,
) -> Option<usize> {
    let neighbor = neighbor?;
    topology.connections.iter().find_map(|connection| {
        if connection.left_part == part && connection.right_part == neighbor {
            Some(connection.left_attachment)
        } else if connection.right_part == part && connection.left_part == neighbor {
            Some(connection.right_attachment)
        } else {
            None
        }
    })
}

fn unconsumed_composite_attachments(
    topology: &P25CompositeBridgeTopology,
    part: usize,
) -> Vec<usize> {
    let consumed = topology
        .connections
        .iter()
        .filter_map(|connection| {
            if connection.left_part == part {
                Some(connection.left_attachment)
            } else if connection.right_part == part {
                Some(connection.right_attachment)
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    (0..topology.parts[part].attachments.len())
        .filter(|attachment| !consumed.contains(attachment))
        .collect()
}

fn oriented_p25_bridge_prefix(
    fragment: &P25BridgeFragment,
    entry_attachment: Option<usize>,
    exit_attachment: Option<usize>,
) -> Result<String, String> {
    let (Some(entry), Some(exit)) = (entry_attachment, exit_attachment) else {
        return preferred_p25_bridge_prefix(fragment);
    };
    if fragment.atoms.len() > 1
        && entry < fragment.attachments.len()
        && (fragment.attachments.len() > 2
            || fragment
                .attachments
                .iter()
                .any(|attachment| attachment.order != 1))
    {
        // P-25.4.2.3.2, PDF p. 242: internal numbering of an acyclic
        // component follows the direction implied by the complete bridge
        // name. This distinguishes the printed `ethane[1,1,2]triyl` and
        // `ethane[1,2,2]triyl` composites.
        if let Some(name) =
            polyatomic_polyvalent_prefix_oriented(fragment, Some(fragment.attachments[entry].atom))?
        {
            return Ok(name);
        }
    }
    let name = preferred_p25_bridge_prefix(fragment)?;
    let Some((specification, mapping)) = cyclic_source_match(fragment) else {
        return Ok(name);
    };
    if specification.attachments.len() != 2
        || entry >= fragment.attachments.len()
        || exit >= fragment.attachments.len()
    {
        return Ok(name);
    }
    let conventional_entry = mapping[specification.attachments[0].0];
    let conventional_exit = mapping[specification.attachments[1].0];
    let actual_entry = fragment.attachments[entry].atom;
    let actual_exit = fragment.attachments[exit].atom;
    if actual_entry == conventional_exit && actual_exit == conventional_entry {
        return Ok(reverse_initial_locant_pair(&name));
    }
    Ok(name)
}

fn reverse_initial_locant_pair(name: &str) -> String {
    let Some(rest) = name.strip_prefix('[') else {
        return name.to_owned();
    };
    let Some((locants, suffix)) = rest.split_once(']') else {
        return name.to_owned();
    };
    let Some((left, right)) = locants.split_once(',') else {
        return name.to_owned();
    };
    format!("[{right},{left}]{suffix}")
}

fn elide_noninitial_epi(name: &str) -> &str {
    name.strip_prefix("epi")
        .or_else(|| name.strip_prefix("ep"))
        .unwrap_or(name)
}

fn validate_fragment(fragment: &P25BridgeFragment) -> Result<(), String> {
    if fragment.atoms.is_empty() {
        return Err("P-25.4.2 bridge fragment has no atoms".into());
    }
    for bond in &fragment.bonds {
        if bond.atoms[0] >= fragment.atoms.len()
            || bond.atoms[1] >= fragment.atoms.len()
            || bond.atoms[0] == bond.atoms[1]
            || !matches!(bond.order, 1 | 2 | 3)
        {
            return Err("P-25.4.2 bridge has an invalid internal bond".into());
        }
    }
    for attachment in &fragment.attachments {
        if attachment.atom >= fragment.atoms.len() || !matches!(attachment.order, 1 | 2 | 3) {
            return Err("P-25.4.2 bridge has an invalid parent attachment".into());
        }
    }
    Ok(())
}

fn monoatomic_polyvalent_prefix(fragment: &P25BridgeFragment) -> Option<&'static str> {
    let atom = fragment.atoms[0];
    let mut orders = fragment
        .attachments
        .iter()
        .map(|attachment| attachment.order)
        .collect::<Vec<_>>();
    orders.sort_unstable();
    // P-25.4.2.2.1, PDF pp. 240-241: `yl` precedes `ylidene` when
    // attachment locants are assigned, and the retained/preselected forms
    // below replace older nitrilo/phosphinidyne spellings.
    match (atom.atomic_number, atom.hydrogens, orders.as_slice()) {
        // P-25.4.2.3.2, PDF p. 242: the terminal `metheno`
        // component in `(methanooxymetheno)` has one single and one double
        // external bond. It is an acyclic hydrocarbon bridge, so no `epi`
        // is added.
        (6, 1, [1, 2]) => Some("metheno"),
        (6, 1, [1, 1, 1]) => Some("epimethanetriyl"),
        (6, 0, [1, 1, 2]) => Some("epimethanediylylidene"),
        (7, 0, [1, 2]) => Some("azeno"),
        (7, 0, [1, 1, 1]) => Some("epinitrilo"),
        (14, 0, [1, 1, 1, 1]) => Some("episilanetetrayl"),
        (15, 0, [1, 2]) => Some("phospheno"),
        (15, 0, [1, 1, 1]) => Some("epiphosphanetriyl"),
        _ => None,
    }
}

fn polyatomic_polyvalent_prefix(fragment: &P25BridgeFragment) -> Result<Option<String>, String> {
    polyatomic_polyvalent_prefix_oriented(fragment, None)
}

fn polyatomic_polyvalent_prefix_oriented(
    fragment: &P25BridgeFragment,
    forced_start_atom: Option<usize>,
) -> Result<Option<String>, String> {
    let path = ordered_path(fragment)?;
    let mut candidates = Vec::with_capacity(2);
    for order in [path.clone(), path.into_iter().rev().collect()] {
        if forced_start_atom.is_some_and(|start| order.first() != Some(&start)) {
            continue;
        }
        let single_locants = attachment_locants_by_order(fragment, &order, 1);
        let double_attachment_locants = attachment_locants_by_order(fragment, &order, 2);
        let triple_attachment_locants = attachment_locants_by_order(fragment, &order, 3);
        let internal_double_locants = double_bond_locants(fragment, &order)?;
        candidates.push((
            (
                single_locants.clone(),
                double_attachment_locants.clone(),
                internal_double_locants.clone(),
                triple_attachment_locants.clone(),
            ),
            order,
            single_locants,
            double_attachment_locants,
            triple_attachment_locants,
            internal_double_locants,
        ));
    }
    // P-25.4.2.2.2, PDF p. 241: number successively for low locants of
    // `yl`, then `ylidene`, then multiple bonds; `ylidyne` is retained as
    // the next free-valence class so the comparison remains deterministic.
    let (_, order, single_locants, double_locants, triple_locants, internal_double_locants) =
        candidates
            .into_iter()
            .min_by(|left, right| left.0.cmp(&right.0))
            .ok_or("P-25.4.2.3.2 implied component direction does not begin at a path end")?;

    let all_carbon = order
        .iter()
        .all(|atom| fragment.atoms[*atom].atomic_number == 6);
    if !all_carbon {
        // P-25.4.2.2.2 source example `epidiazanediylidene`.
        let all_nitrogen = order
            .iter()
            .all(|atom| fragment.atoms[*atom].atomic_number == 7);
        if all_nitrogen
            && order.len() == 2
            && single_locants.is_empty()
            && double_locants.len() == 2
            && triple_locants.is_empty()
            && internal_double_locants.is_empty()
        {
            return Ok(Some("epidiazanediylidene".into()));
        }
        return Ok(None);
    }

    let parent = hydrocarbon_bridge_parent_name(order.len(), &internal_double_locants)?;
    let suffix = polyvalent_free_valence_suffix(
        &single_locants,
        &double_locants,
        &triple_locants,
        fragment.attachments.len(),
    )?;
    let parent = if suffix.starts_with('[') {
        parent
    } else {
        parent.strip_suffix('e').unwrap_or(&parent).to_owned()
    };
    Ok(Some(format!("epi{parent}{suffix}")))
}

fn attachment_locants_by_order(
    fragment: &P25BridgeFragment,
    path: &[usize],
    bond_order: u8,
) -> Vec<usize> {
    let positions = path
        .iter()
        .enumerate()
        .map(|(index, atom)| (*atom, index + 1))
        .collect::<std::collections::BTreeMap<_, _>>();
    let mut locants = fragment
        .attachments
        .iter()
        .filter_map(|attachment| {
            (attachment.order == bond_order).then_some(positions[&attachment.atom])
        })
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn hydrocarbon_bridge_parent_name(
    carbon_count: usize,
    double_bonds: &[usize],
) -> Result<String, String> {
    let root = ALKANE_ROOTS
        .get(carbon_count)
        .copied()
        .filter(|root| !root.is_empty())
        .ok_or("P-25.4.2.2.2 hydrocarbon bridge length is outside C1-C20")?;
    match double_bonds {
        [] => Ok(format!("{root}ane")),
        [1] if carbon_count == 2 => Ok("ethene".into()),
        [locant] => Ok(format!("{root}[{locant}]ene")),
        locants => {
            let multiplier = MULTIPLIERS
                .get(locants.len())
                .copied()
                .filter(|multiplier| !multiplier.is_empty())
                .ok_or("P-25.4.2.2.2 too many bridge double bonds")?;
            let locants = locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",");
            Ok(format!("{root}a[{locants}]{multiplier}ene"))
        }
    }
}

fn polyvalent_free_valence_suffix(
    single_locants: &[usize],
    double_locants: &[usize],
    triple_locants: &[usize],
    valence_count: usize,
) -> Result<String, String> {
    if double_locants.is_empty() && triple_locants.is_empty() {
        let multiplier = MULTIPLIERS
            .get(valence_count)
            .copied()
            .filter(|multiplier| !multiplier.is_empty())
            .ok_or("P-25.4.2.2.2 too many single free valences")?;
        return Ok(format!(
            "[{}]{multiplier}yl",
            single_locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    if single_locants.len() == 1 && double_locants.len() == 1 && triple_locants.is_empty() {
        // The two-terminal source example has no locant ambiguity.
        return Ok("ylylidene".into());
    }
    if single_locants.is_empty() && double_locants.len() == 2 && triple_locants.is_empty() {
        return Ok("diylidene".into());
    }
    Err("P-25.4.2.2.2 mixed polyatomic free-valence suffix pattern is not source-resolved".into())
}

fn ordered_path(fragment: &P25BridgeFragment) -> Result<Vec<usize>, String> {
    if fragment.atoms.len() == 1 {
        if fragment
            .attachments
            .iter()
            .all(|attachment| attachment.atom == 0)
        {
            return Ok(vec![0]);
        }
        return Err("P-25.4.2 single-atom bridge attachment is invalid".into());
    }
    let mut neighbors = vec![Vec::<usize>::new(); fragment.atoms.len()];
    for bond in &fragment.bonds {
        neighbors[bond.atoms[0]].push(bond.atoms[1]);
        neighbors[bond.atoms[1]].push(bond.atoms[0]);
    }
    if fragment.bonds.len() + 1 != fragment.atoms.len()
        || neighbors.iter().any(|adjacent| adjacent.len() > 2)
    {
        return Err("P-25.4.2 acyclic simple bridge must be an unbranched path".into());
    }
    let endpoints = neighbors
        .iter()
        .enumerate()
        .filter_map(|(index, adjacent)| (adjacent.len() == 1).then_some(index))
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return Err("P-25.4.2 acyclic simple bridge must have two path ends".into());
    }
    let attachment_atoms = fragment
        .attachments
        .iter()
        .map(|attachment| attachment.atom)
        .collect::<Vec<_>>();
    if !endpoints
        .iter()
        .all(|endpoint| attachment_atoms.contains(endpoint))
    {
        return Err("P-25.4.2 divalent path attachments must be at its two ends".into());
    }
    let mut path = Vec::with_capacity(fragment.atoms.len());
    let mut previous = None;
    let mut current = endpoints[0];
    loop {
        path.push(current);
        let next = neighbors[current]
            .iter()
            .copied()
            .find(|candidate| Some(*candidate) != previous);
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    if path.len() != fragment.atoms.len() {
        return Err("P-25.4.2 bridge path is disconnected".into());
    }
    Ok(path)
}

fn acyclic_hydrocarbon_prefix(
    fragment: &P25BridgeFragment,
    path: &[usize],
) -> Result<String, String> {
    let carbon_count = path.len();
    let root = ALKANE_ROOTS
        .get(carbon_count)
        .copied()
        .filter(|root| !root.is_empty())
        .ok_or("P-25.4.2.1.1 hydrocarbon bridge length is outside C1-C20")?;
    let forward = double_bond_locants(fragment, path)?;
    let reverse_path = path.iter().rev().copied().collect::<Vec<_>>();
    let reverse = double_bond_locants(fragment, &reverse_path)?;
    let double_bonds = forward.min(reverse);
    if double_bonds.is_empty() {
        return Ok(format!("{root}ano"));
    }
    if double_bonds.iter().any(|locant| {
        double_bonds
            .iter()
            .any(|other| *locant + 1 == *other || *other + 1 == *locant)
    }) {
        return Err("P-25.4.2.1.1 bridge contains cumulative double bonds".into());
    }
    if carbon_count == 2 && double_bonds == [1] {
        return Ok("etheno".into());
    }
    let locants = double_bonds
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    if double_bonds.len() == 1 {
        return Ok(format!("{root}[{locants}]eno"));
    }
    let multiplier = MULTIPLIERS
        .get(double_bonds.len())
        .copied()
        .filter(|multiplier| !multiplier.is_empty())
        .ok_or("P-25.4.2.1.1 too many bridge double bonds")?;
    Ok(format!("{root}a[{locants}]{multiplier}eno"))
}

fn double_bond_locants(fragment: &P25BridgeFragment, path: &[usize]) -> Result<Vec<usize>, String> {
    let mut locants = Vec::new();
    for (position, pair) in path.windows(2).enumerate() {
        let order = fragment
            .bonds
            .iter()
            .find(|bond| bond.atoms == [pair[0], pair[1]] || bond.atoms == [pair[1], pair[0]])
            .map(|bond| bond.order)
            .ok_or("P-25.4.2 bridge path bond is missing")?;
        match order {
            1 => {}
            2 => locants.push(position + 1),
            _ => {
                return Err(
                    "P-25.4.2.1.1 source rule does not define a triple-bond bridge prefix".into(),
                );
            }
        }
    }
    Ok(locants)
}

fn homogeneous_heteroatom_prefix(
    fragment: &P25BridgeFragment,
    path: &[usize],
) -> Option<&'static str> {
    let atoms = path
        .iter()
        .map(|index| fragment.atoms[*index])
        .collect::<Vec<_>>();
    let bonds = path
        .windows(2)
        .map(|pair| {
            fragment
                .bonds
                .iter()
                .find(|bond| bond.atoms == [pair[0], pair[1]] || bond.atoms == [pair[1], pair[0]])
                .map(|bond| bond.order)
        })
        .collect::<Option<Vec<_>>>()?;
    // P-25.4.2.1.4, PDF pp. 239-240: these are the preselected bridge
    // prefixes. Older epi-thio/seleno/telluro/imino spellings are accepted
    // nowhere on this preferred-name route.
    match (atoms.as_slice(), bonds.as_slice()) {
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 8,
                    hydrogens: 0,
                },
            ],
            [],
        ) => Some("epoxy"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 8,
                    hydrogens: 0,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 8,
                    hydrogens: 0,
                },
            ],
            [1],
        ) => Some("epidioxy"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 8,
                    hydrogens: 0,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 8,
                    hydrogens: 0,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 8,
                    hydrogens: 0,
                },
            ],
            [1, 1],
        ) => Some("epitrioxy"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 16,
                    hydrogens: 0,
                },
            ],
            [],
        ) => Some("sulfano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 16,
                    hydrogens: 2,
                },
            ],
            [],
        ) => Some("λ4-sulfano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 16,
                    hydrogens: 0,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 16,
                    hydrogens: 0,
                },
            ],
            [1],
        ) => Some("disulfano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 34,
                    hydrogens: 0,
                },
            ],
            [],
        ) => Some("selano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 52,
                    hydrogens: 0,
                },
            ],
            [],
        ) => Some("tellano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 14,
                    hydrogens: 2,
                },
            ],
            [],
        ) => Some("silano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 50,
                    hydrogens: 2,
                },
            ],
            [],
        ) => Some("stannano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 1,
                },
            ],
            [],
        ) => Some("azano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 1,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 1,
                },
            ],
            [1],
        ) => Some("diazano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 0,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 0,
                },
            ],
            [2],
        ) => Some("diazeno"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 1,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 1,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 1,
                },
            ],
            [1, 1],
        ) => Some("epitriazano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 1,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 0,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 0,
                },
            ],
            [1, 2],
        )
        | (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 0,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 0,
                },
                P25BridgeFragmentAtom {
                    atomic_number: 7,
                    hydrogens: 1,
                },
            ],
            [2, 1],
        ) => Some("epitriaz[1]eno"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 15,
                    hydrogens: 1,
                },
            ],
            [],
        ) => Some("phosphano"),
        (
            [
                P25BridgeFragmentAtom {
                    atomic_number: 5,
                    hydrogens: 1,
                },
            ],
            [],
        ) => Some("borano"),
        _ => None,
    }
}
