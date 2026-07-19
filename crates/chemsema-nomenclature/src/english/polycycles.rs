//! Extended von Baeyer and early spiro rules from Blue Book P-23 and P-24.

use std::cmp::Ordering;
use std::collections::BTreeSet;

use super::fundamentals::{Element, basic_numerical_term};
use super::parent_hydrides::{
    a_prefix, acyclic_hydrocarbon_parent, homogeneous_acyclic_parent,
    parse_acyclic_hydrocarbon_parent,
};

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
    pub fn validate(&self) -> Result<(), String> {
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
        Ok(())
    }

    pub fn render(&self) -> Result<String, String> {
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
        fields.extend(self.secondary_bridges.iter().map(|bridge| {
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
}

pub fn select_main_ring(candidates: &[Vec<usize>]) -> Result<Vec<usize>, String> {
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
    order_secondary_bridges(&mut citation_order);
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
    if heteroatoms.is_empty() {
        return Err("P-23.3 heterogeneous system requires heteroatoms".into());
    }
    let mut heteroatoms = heteroatoms.to_vec();
    heteroatoms.sort_by_key(|(locant, element)| (heteroatom_seniority(*element), *locant));
    let prefix = heteroatoms
        .iter()
        .map(|(locant, element)| format!("{locant}-{}", a_prefix(*element)))
        .collect::<String>();
    Ok(format!("{prefix}{}", descriptor.render()?))
}

pub fn homogeneous_von_baeyer_name(
    descriptor: &VonBaeyerDescriptor,
    element: Element,
) -> Result<String, String> {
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
        match self {
            Self::Adamantane => "adamantane",
            Self::Cubane => "cubane",
            Self::Quinuclidine => "quinuclidine",
        }
    }

    pub const fn preferred(self) -> bool {
        matches!(self, Self::Adamantane | Self::Cubane)
    }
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
        Ok(descriptor)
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
        let rendered = tricyclo().render().unwrap();
        assert!(rendered.starts_with("tricyclo["));
        assert_eq!(VonBaeyerDescriptor::parse(&rendered).unwrap(), tricyclo());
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
            heterogeneous_von_baeyer_name(&tricyclo(), &[(1, Element::O)])
                .unwrap()
                .starts_with("1-oxa")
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
