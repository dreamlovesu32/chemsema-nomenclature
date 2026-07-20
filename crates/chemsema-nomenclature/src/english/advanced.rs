//! Advanced parent-hydride operations from Blue Book P-24.2.4 through P-32.0.
//!
//! The types in this module deliberately preserve nomenclatural roles (component locants,
//! superatoms, fullerene operations, ring junctions and free valences).  They are not string
//! templates over SMILES and never use input atom order as a priority rule.

use std::cmp::Ordering;
use std::fmt::{self, Display};

use crate::graph::{AtomV1, BondKind, BondV1, ChemicalGraphV1, ComponentV1, RadicalState};

use super::fundamentals::{basic_numerical_term, parse_basic_numerical_term};

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PrimeLocant {
    pub number: usize,
    pub letter: Option<char>,
    pub primes: u8,
}

impl PrimeLocant {
    pub fn new(number: usize, primes: u8) -> Result<Self, String> {
        if number == 0 {
            return Err("locants are one-based".into());
        }
        Ok(Self {
            number,
            letter: None,
            primes,
        })
    }

    pub fn parse(text: &str) -> Result<Self, String> {
        let mut core = text.trim();
        let mut primes = 0u8;
        while core.ends_with(['\'', '′']) {
            let character = core.chars().next_back().expect("nonempty locant");
            core = &core[..core.len() - character.len_utf8()];
            primes = primes.checked_add(1).ok_or("too many prime marks")?;
        }
        let letter = core
            .chars()
            .next_back()
            .filter(|character| character.is_ascii_lowercase());
        if letter.is_some() {
            core = &core[..core.len() - 1];
        }
        let number = core.parse().map_err(|_| "invalid numerical locant")?;
        if number == 0 {
            return Err("locants are one-based".into());
        }
        Ok(Self {
            number,
            letter,
            primes,
        })
    }
}

impl Display for PrimeLocant {
    fn fmt(&self, output: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(output, "{}", self.number)?;
        if let Some(letter) = self.letter {
            write!(output, "{letter}")?;
        }
        for _ in 0..self.primes {
            write!(output, "′")?;
        }
        Ok(())
    }
}

pub fn compare_locant_sets(left: &[PrimeLocant], right: &[PrimeLocant]) -> Ordering {
    let mut left = left.to_vec();
    let mut right = right.to_vec();
    left.sort_by_key(|locant| (locant.number, locant.letter, locant.primes));
    right.sort_by_key(|locant| (locant.number, locant.letter, locant.primes));
    left.cmp(&right)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReplacementPrefix {
    pub locant: PrimeLocant,
    pub prefix: String,
}

pub type SpiroJunction = (PrimeLocant, PrimeLocant);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpiroComponentRelationship {
    Identical,
    Different,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AdvancedSpiroSystem {
    pub relationship: SpiroComponentRelationship,
    pub components: Vec<String>,
    pub junctions: Vec<SpiroJunction>,
    pub indicated_hydrogen: Vec<PrimeLocant>,
    pub replacements: Vec<ReplacementPrefix>,
}

impl AdvancedSpiroSystem {
    pub fn validate(&self) -> Result<(), String> {
        if !(2..=4).contains(&self.components.len())
            || self.junctions.len() + 1 != self.components.len()
            || self
                .components
                .iter()
                .any(|component| component.trim().is_empty())
        {
            return Err("P-24 advanced spiro systems require two to four linked components".into());
        }
        if self.relationship == SpiroComponentRelationship::Identical
            && (self.components.len() > 3
                || self.components.windows(2).any(|pair| pair[0] != pair[1]))
        {
            return Err(
                "P-24.3/P-24.4 identical components must have one common parent name".into(),
            );
        }
        for (index, (left, right)) in self.junctions.iter().enumerate() {
            if left.primes as usize != index || right.primes as usize != index + 1 {
                return Err("P-24 component prime marks do not match citation order".into());
            }
        }
        Ok(())
    }

    pub fn render(&self) -> Result<String, String> {
        self.validate()?;
        let mut prefix = String::new();
        if !self.indicated_hydrogen.is_empty() {
            prefix.push_str(
                &self
                    .indicated_hydrogen
                    .iter()
                    .map(|locant| format!("{locant}H"))
                    .collect::<Vec<_>>()
                    .join(","),
            );
            prefix.push('-');
        }
        if !self.replacements.is_empty() {
            let mut replacements = self.replacements.clone();
            replacements.sort_by(|left, right| left.locant.cmp(&right.locant));
            prefix.push_str(
                &replacements
                    .iter()
                    .map(|replacement| format!("{}-{}", replacement.locant, replacement.prefix))
                    .collect::<Vec<_>>()
                    .join("-"),
            );
            prefix.push('-');
        }
        match self.relationship {
            SpiroComponentRelationship::Identical if self.components.len() == 2 => Ok(format!(
                "{prefix}{},{}-spirobi[{}]",
                self.junctions[0].0, self.junctions[0].1, self.components[0]
            )),
            SpiroComponentRelationship::Identical => Ok(format!(
                "{prefix}{},{}:{},{}-dispiroter[{}]",
                self.junctions[0].0,
                self.junctions[0].1,
                self.junctions[1].0,
                self.junctions[1].1,
                self.components[0]
            )),
            SpiroComponentRelationship::Different => {
                let spiro_count = self.junctions.len();
                let operation = match spiro_count {
                    1 => "spiro".to_owned(),
                    2 => "dispiro".to_owned(),
                    count => format!("{}spiro", basic_numerical_term(count)?),
                };
                let mut body = self.components[0].clone();
                for (index, junction) in self.junctions.iter().enumerate() {
                    body.push_str(&format!(
                        "-{},{}-{}",
                        junction.0,
                        junction.1,
                        self.components[index + 1]
                    ));
                }
                Ok(format!("{prefix}{operation}[{body}]"))
            }
        }
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        if let Some(marker) = name.find("-spirobi[") {
            let descriptor_start = name[..marker].rfind('-').map_or(0, |index| index + 1);
            let descriptor = &name[descriptor_start..marker];
            let (left, right) = descriptor
                .split_once(',')
                .ok_or("P-24.3 spirobi descriptor requires two locants")?;
            let component = bracket_body(&name[marker + 9..])?;
            let system = Self {
                relationship: SpiroComponentRelationship::Identical,
                components: vec![component.to_owned(), component.to_owned()],
                junctions: vec![(PrimeLocant::parse(left)?, PrimeLocant::parse(right)?)],
                indicated_hydrogen: parse_leading_hydrogen(&name[..descriptor_start]),
                replacements: Vec::new(),
            };
            system.validate()?;
            return Ok(system);
        }
        if let Some(marker) = name.find("-dispiroter[") {
            let descriptor_start = name[..marker].rfind('-').map_or(0, |index| index + 1);
            let pairs = name[descriptor_start..marker]
                .split(':')
                .collect::<Vec<_>>();
            if pairs.len() != 2 {
                return Err("P-24.4 dispiroter descriptor requires two locant pairs".into());
            }
            let parse_pair = |pair: &str| -> Result<(PrimeLocant, PrimeLocant), String> {
                let (left, right) = pair.split_once(',').ok_or("P-24.4 invalid junction pair")?;
                Ok((PrimeLocant::parse(left)?, PrimeLocant::parse(right)?))
            };
            let component = bracket_body(&name[marker + 12..])?;
            let system = Self {
                relationship: SpiroComponentRelationship::Identical,
                components: vec![component.to_owned(); 3],
                junctions: vec![parse_pair(pairs[0])?, parse_pair(pairs[1])?],
                indicated_hydrogen: parse_leading_hydrogen(&name[..descriptor_start]),
                replacements: Vec::new(),
            };
            system.validate()?;
            return Ok(system);
        }
        for (operation, spiro_count) in [("trispiro[", 3), ("dispiro[", 2), ("spiro[", 1)] {
            if let Some(marker) = name.find(operation) {
                let body = bracket_body(&name[marker + operation.len()..])?;
                let (components, junctions) = parse_different_spiro_body(body, spiro_count)?;
                let system = Self {
                    relationship: SpiroComponentRelationship::Different,
                    components,
                    junctions,
                    indicated_hydrogen: parse_leading_hydrogen(&name[..marker]),
                    replacements: Vec::new(),
                };
                system.validate()?;
                return Ok(system);
            }
        }
        Err("P-24 unrecognized advanced spiro syntax".into())
    }
}

fn bracket_body(value_after_open: &str) -> Result<&str, String> {
    value_after_open
        .strip_suffix(']')
        .ok_or_else(|| "advanced parent name lacks a final bracket".into())
}

fn parse_leading_hydrogen(prefix: &str) -> Vec<PrimeLocant> {
    prefix
        .trim_end_matches('-')
        .split(',')
        .filter_map(|part| part.strip_suffix('H'))
        .filter_map(|locant| PrimeLocant::parse(locant).ok())
        .collect()
}

fn parse_different_spiro_body(
    body: &str,
    spiro_count: usize,
) -> Result<(Vec<String>, Vec<SpiroJunction>), String> {
    let mut components = Vec::new();
    let mut junctions = Vec::new();
    let mut start = 0usize;
    let mut depth = 0isize;
    let bytes = body.as_bytes();
    let mut index = 0usize;
    while index < bytes.len() && junctions.len() < spiro_count {
        match bytes[index] {
            b'[' => depth += 1,
            b']' => depth -= 1,
            b'-' if depth == 0 => {
                if let Some(end_offset) = body[index + 1..].find('-') {
                    let end = index + 1 + end_offset;
                    let candidate = &body[index + 1..end];
                    if let Some((left, right)) = candidate.split_once(',')
                        && let (Ok(left), Ok(right)) =
                            (PrimeLocant::parse(left), PrimeLocant::parse(right))
                    {
                        components.push(body[start..index].to_owned());
                        junctions.push((left, right));
                        start = end + 1;
                        index = end;
                    }
                }
            }
            _ => {}
        }
        index += 1;
    }
    components.push(body[start..].to_owned());
    if junctions.len() != spiro_count || components.iter().any(String::is_empty) {
        return Err("P-24 spiro component/junction sequence is invalid".into());
    }
    Ok((components, junctions))
}

pub fn spiro_fuse_graphs(
    left: &ChemicalGraphV1,
    right: &ChemicalGraphV1,
    left_atom: &str,
    right_atom: &str,
) -> Result<ChemicalGraphV1, String> {
    combine_graphs_with_mapping(left, right, &[(right_atom, left_atom)])
}

pub fn ortho_fuse_graphs(
    parent: &ChemicalGraphV1,
    attached: &ChemicalGraphV1,
    parent_atoms: [&str; 2],
    attached_atoms: [&str; 2],
) -> Result<ChemicalGraphV1, String> {
    if parent_atoms[0] == parent_atoms[1] || attached_atoms[0] == attached_atoms[1] {
        return Err("P-25 ortho fusion requires two distinct atoms in each component".into());
    }
    combine_graphs_with_mapping(
        parent,
        attached,
        &[
            (attached_atoms[0], parent_atoms[0]),
            (attached_atoms[1], parent_atoms[1]),
        ],
    )
}

fn combine_graphs_with_mapping(
    parent: &ChemicalGraphV1,
    attached: &ChemicalGraphV1,
    mapping: &[(&str, &str)],
) -> Result<ChemicalGraphV1, String> {
    parent.validate()?;
    attached.validate()?;
    for (attached_id, parent_id) in mapping {
        let attached_atom = attached
            .atoms
            .iter()
            .find(|atom| atom.id == *attached_id)
            .ok_or("mapped attached atom does not exist")?;
        let parent_atom = parent
            .atoms
            .iter()
            .find(|atom| atom.id == *parent_id)
            .ok_or("mapped parent atom does not exist")?;
        if attached_atom.atomic_number != parent_atom.atomic_number {
            return Err("fused atoms must have the same element identity".into());
        }
    }
    let mapped = |id: &str| {
        mapping
            .iter()
            .find_map(|(attached_id, parent_id)| {
                (*attached_id == id).then(|| format!("p-{parent_id}"))
            })
            .unwrap_or_else(|| format!("a-{id}"))
    };
    let mut graph = ChemicalGraphV1 {
        schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: parent
            .atoms
            .iter()
            .cloned()
            .map(|mut atom| {
                atom.id = format!("p-{}", atom.id);
                atom
            })
            .collect(),
        bonds: parent
            .bonds
            .iter()
            .cloned()
            .map(|mut bond| {
                bond.id = format!("p-{}", bond.id);
                bond.atoms = [
                    format!("p-{}", bond.atoms[0]),
                    format!("p-{}", bond.atoms[1]),
                ];
                bond
            })
            .collect(),
        stereo: Vec::new(),
        components: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.atoms.extend(
        attached
            .atoms
            .iter()
            .filter(|atom| !mapping.iter().any(|(id, _)| *id == atom.id))
            .cloned()
            .map(|mut atom| {
                atom.id = format!("a-{}", atom.id);
                atom
            }),
    );
    for bond in &attached.bonds {
        let endpoints = [mapped(&bond.atoms[0]), mapped(&bond.atoms[1])];
        let duplicate = graph.bonds.iter().any(|existing| {
            (existing.atoms == endpoints
                || existing.atoms == [endpoints[1].clone(), endpoints[0].clone()])
                && existing.kind == bond.kind
        });
        if !duplicate {
            graph.bonds.push(BondV1 {
                id: format!("a-{}", bond.id),
                atoms: endpoints,
                kind: bond.kind,
                dative_direction: bond.dative_direction.clone(),
            });
        }
    }
    graph.components.push(ComponentV1 {
        id: "fused".into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    });
    graph.validate()?;
    Ok(graph)
}

pub fn order_spiro_components(components: &mut [String]) {
    components.sort_by(|left, right| {
        nomenclatural_alphanumeric_key(left).cmp(&nomenclatural_alphanumeric_key(right))
    });
}

fn nomenclatural_alphanumeric_key(value: &str) -> (String, Vec<usize>, String) {
    let roman = value
        .chars()
        .filter(|character| character.is_ascii_alphabetic())
        .flat_map(char::to_lowercase)
        .collect();
    let numbers = value
        .split(|character: char| !character.is_ascii_digit())
        .filter(|part| !part.is_empty())
        .filter_map(|part| part.parse().ok())
        .collect();
    (roman, numbers, value.to_owned())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NonstandardSpiroAtom {
    pub element_symbol: String,
    pub bonding_number: u8,
    pub attached_components: usize,
}

impl NonstandardSpiroAtom {
    pub fn validate(&self) -> Result<(), String> {
        if self.element_symbol.is_empty() || self.bonding_number < 4 || self.attached_components < 2
        {
            return Err(
                "P-24.8 nonstandard spiro atoms require an explicit element and bonding number"
                    .into(),
            );
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusionPrefix {
    pub component: String,
    pub descriptor: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusedRingName {
    pub prefixes: Vec<FusionPrefix>,
    pub parent: String,
    pub indicated_hydrogen: Vec<PrimeLocant>,
    pub replacements: Vec<ReplacementPrefix>,
}

impl FusedRingName {
    pub fn render(&self) -> Result<String, String> {
        if self.parent.trim().is_empty()
            || self
                .prefixes
                .iter()
                .any(|prefix| prefix.component.is_empty())
        {
            return Err("P-25 fused names require a parent and nonempty fusion components".into());
        }
        let mut value = String::new();
        if !self.indicated_hydrogen.is_empty() {
            value.push_str(
                &self
                    .indicated_hydrogen
                    .iter()
                    .map(|locant| format!("{locant}H"))
                    .collect::<Vec<_>>()
                    .join(","),
            );
            value.push('-');
        }
        if !self.replacements.is_empty() {
            value.push_str(
                &self
                    .replacements
                    .iter()
                    .map(|replacement| format!("{}-{}", replacement.locant, replacement.prefix))
                    .collect::<Vec<_>>()
                    .join("-"),
            );
        }
        for prefix in &self.prefixes {
            value.push_str(&prefix.component);
            value.push('[');
            value.push_str(&prefix.descriptor);
            value.push(']');
        }
        value.push_str(&self.parent);
        Ok(value)
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        if name.trim().is_empty()
            || name.chars().filter(|character| *character == '[').count()
                != name.chars().filter(|character| *character == ']').count()
        {
            return Err("P-25 invalid fused-ring bracket syntax".into());
        }
        let mut rest = name;
        let mut prefixes = Vec::new();
        let mut indicated_hydrogen = Vec::new();
        let mut replacements = Vec::new();
        while let Some(open) = rest.find('[') {
            let close = rest[open + 1..]
                .find(']')
                .map(|index| open + 1 + index)
                .ok_or("P-25 unclosed fusion descriptor")?;
            let component_start = rest[..open]
                .char_indices()
                .rev()
                .take_while(|(_, character)| character.is_ascii_alphabetic())
                .last()
                .map_or(open, |(index, _)| index);
            if prefixes.is_empty() && component_start > 0 {
                parse_fused_leader(
                    &rest[..component_start],
                    &mut indicated_hydrogen,
                    &mut replacements,
                )?;
            }
            let mut component = rest[component_start..open].to_owned();
            if replacements
                .last()
                .is_some_and(|replacement| replacement.prefix.is_empty())
            {
                let replacement = replacements.last_mut().expect("checked replacement");
                let prefix = [
                    "oxa", "thia", "selena", "tellura", "aza", "phospha", "arsa", "sila", "germa",
                    "stanna", "bora",
                ]
                .into_iter()
                .find(|prefix| component.starts_with(prefix))
                .ok_or("P-25 replacement locant lacks a recognized replacement prefix")?;
                replacement.prefix = prefix.to_owned();
                component = component[prefix.len()..].to_owned();
            }
            prefixes.push(FusionPrefix {
                component,
                descriptor: rest[open + 1..close].to_owned(),
            });
            rest = &rest[close + 1..];
        }
        if prefixes.is_empty() || rest.is_empty() {
            return Err("P-25 name lacks an attached fusion component or parent component".into());
        }
        Ok(Self {
            prefixes,
            parent: rest.to_owned(),
            indicated_hydrogen,
            replacements,
        })
    }
}

fn parse_fused_leader(
    leader: &str,
    indicated_hydrogen: &mut Vec<PrimeLocant>,
    replacements: &mut Vec<ReplacementPrefix>,
) -> Result<(), String> {
    let fields = leader.trim_end_matches('-').split('-').collect::<Vec<_>>();
    let mut index = 0usize;
    while index < fields.len() {
        if fields[index].split(',').all(|part| part.ends_with('H')) {
            indicated_hydrogen.extend(
                fields[index]
                    .split(',')
                    .map(|part| {
                        PrimeLocant::parse(part.strip_suffix('H').expect("checked H suffix"))
                    })
                    .collect::<Result<Vec<_>, _>>()?,
            );
            index += 1;
        } else if index + 1 < fields.len() {
            replacements.push(ReplacementPrefix {
                locant: PrimeLocant::parse(fields[index])?,
                prefix: fields[index + 1].to_owned(),
            });
            index += 2;
        } else {
            replacements.push(ReplacementPrefix {
                locant: PrimeLocant::parse(fields[index])?,
                prefix: String::new(),
            });
            index += 1;
        }
    }
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum FusedParentClass {
    Hydrocarbon,
    NitrogenHeterocycle,
    OtherHeterocycle,
    RetainedSenior,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusedParentCandidate {
    pub name: String,
    pub class: FusedParentClass,
    pub ring_count: usize,
    pub skeletal_atoms: usize,
    pub heteroatom_seniority: Vec<usize>,
}

pub fn compare_fused_parent_candidates(
    left: &FusedParentCandidate,
    right: &FusedParentCandidate,
) -> Ordering {
    right
        .class
        .cmp(&left.class)
        .then_with(|| right.ring_count.cmp(&left.ring_count))
        .then_with(|| right.skeletal_atoms.cmp(&left.skeletal_atoms))
        .then_with(|| left.heteroatom_seniority.cmp(&right.heteroatom_seniority))
        .then_with(|| {
            nomenclatural_alphanumeric_key(&left.name)
                .cmp(&nomenclatural_alphanumeric_key(&right.name))
        })
}

pub fn hydrocarbon_fusion_series_name(
    family: &str,
    component_count: usize,
) -> Result<String, String> {
    let ending = match family {
        "acene" => "acene",
        "aphene" => "aphene",
        "alene" => "alene",
        "phenylene" => "phenylene",
        "naphthylene" => "naphthylene",
        "helicene" => "helicene",
        "aceylene" => "aceylene",
        _ => return Err("P-25.1.2 unknown systematic hydrocarbon fusion series".into()),
    };
    if component_count < 2 {
        return Err("P-25.1.2 fusion series require at least two components".into());
    }
    Ok(format!(
        "{}{ending}",
        basic_numerical_term(component_count)?
    ))
}

pub fn retained_fused_parent(name: &str) -> Result<&'static str, String> {
    const PARENTS: &[&str] = &[
        "naphthalene",
        "anthracene",
        "phenanthrene",
        "azulene",
        "indene",
        "fluorene",
        "quinoline",
        "isoquinoline",
        "acridine",
        "xanthene",
        "carbazole",
        "phenazine",
        "phenoxazine",
        "phenothiazine",
        "benzofuran",
        "benzothiophene",
        "indole",
    ];
    PARENTS
        .iter()
        .copied()
        .find(|candidate| *candidate == name)
        .ok_or_else(|| "P-25.1/P-25.2 unrecognized retained fused parent".into())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BridgePrefix {
    pub attachment_locants: Vec<PrimeLocant>,
    pub name: String,
    pub valence: usize,
}

impl BridgePrefix {
    pub fn render(&self) -> Result<String, String> {
        if self.attachment_locants.len() != self.valence || self.valence < 2 || self.name.is_empty()
        {
            return Err("P-25.4 bridge valence must equal its number of attachment locants".into());
        }
        Ok(format!(
            "{}-{}",
            self.attachment_locants
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
            self.name
        ))
    }
}

pub fn number_bridge_atoms(
    parent_highest_locant: usize,
    atom_count: usize,
) -> Result<Vec<usize>, String> {
    if parent_highest_locant == 0 || atom_count == 0 {
        return Err("P-25.4.4 bridge numbering needs a parent maximum and bridge atoms".into());
    }
    Ok((parent_highest_locant + 1..=parent_highest_locant + atom_count).collect())
}

pub fn delta_descriptor(locant: PrimeLocant, bonding_number: u8) -> Result<String, String> {
    if bonding_number < 3 {
        return Err("P-25.7.2 delta convention is unnecessary below bonding number three".into());
    }
    Ok(format!("{}δ{}", locant, bonding_number))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimplifiedPhaneSkeleton {
    Acyclic(usize),
    Monocyclic(usize),
    VonBaeyer { nodes: usize, bridges: [usize; 3] },
    Spiro { nodes: usize, paths: [usize; 2] },
}

impl SimplifiedPhaneSkeleton {
    pub fn name(self) -> Result<String, String> {
        match self {
            Self::Acyclic(nodes) => Ok(format!("{}phane", basic_numerical_term(nodes)?)),
            Self::Monocyclic(nodes) => Ok(format!("cyclo{}phane", basic_numerical_term(nodes)?)),
            Self::VonBaeyer { nodes, bridges } => Ok(format!(
                "bicyclo[{}.{}.{}]{}phane",
                bridges[0],
                bridges[1],
                bridges[2],
                basic_numerical_term(nodes)?
            )),
            Self::Spiro { nodes, paths } => Ok(format!(
                "spiro[{}.{}]{}phane",
                paths[0],
                paths[1],
                basic_numerical_term(nodes)?
            )),
        }
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        let stem = name
            .strip_suffix("phane")
            .ok_or("P-26.2.1 simplified skeletal name must end in phane")?;
        if let Some(rest) = stem.strip_prefix("cyclo") {
            return Ok(Self::Monocyclic(parse_basic_numerical_term(rest)?));
        }
        if let Some(rest) = stem.strip_prefix("bicyclo[") {
            let close = rest
                .find(']')
                .ok_or("P-26 bicyclo phane lacks a descriptor close")?;
            let values = rest[..close]
                .split('.')
                .map(|value| {
                    value
                        .parse()
                        .map_err(|_| "P-26 invalid bridge field".to_owned())
                })
                .collect::<Result<Vec<usize>, _>>()?;
            if values.len() != 3 {
                return Err("P-26 bicyclo phane needs three bridge fields".into());
            }
            return Ok(Self::VonBaeyer {
                nodes: parse_basic_numerical_term(&rest[close + 1..])?,
                bridges: [values[0], values[1], values[2]],
            });
        }
        if let Some(rest) = stem.strip_prefix("spiro[") {
            let close = rest
                .find(']')
                .ok_or("P-26 spiro phane lacks a descriptor close")?;
            let values = rest[..close]
                .split('.')
                .map(|value| {
                    value
                        .parse()
                        .map_err(|_| "P-26 invalid spiro path".to_owned())
                })
                .collect::<Result<Vec<usize>, _>>()?;
            if values.len() != 2 {
                return Err("P-26 spiro phane needs two path fields".into());
            }
            return Ok(Self::Spiro {
                nodes: parse_basic_numerical_term(&rest[close + 1..])?,
                paths: [values[0], values[1]],
            });
        }
        Ok(Self::Acyclic(parse_basic_numerical_term(stem)?))
    }
}

pub fn amplification_prefix(parent: &str) -> Result<String, String> {
    if parent.trim().is_empty() || parent.contains(' ') {
        return Err(
            "P-26.2.2 amplification prefixes require an allowed parent-hydride name".into(),
        );
    }
    Ok(if let Some(stem) = parent.strip_suffix('e') {
        format!("{stem}a")
    } else {
        format!("{parent}a")
    })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Amplificant {
    pub prefix: String,
    pub superatoms: Vec<usize>,
    pub attachments: Vec<Vec<usize>>,
    pub seniority: usize,
}

impl Amplificant {
    fn render(&self) -> Result<String, String> {
        if self.superatoms.is_empty() || self.attachments.is_empty() || self.prefix.is_empty() {
            return Err("P-26 amplificants require superatom and attachment locants".into());
        }
        let locants = self
            .superatoms
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let attachment = if self.attachments.windows(2).all(|pair| pair[0] == pair[1]) {
            format!(
                "({})",
                self.attachments[0]
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            )
        } else {
            self.attachments
                .iter()
                .map(|set| {
                    format!(
                        "({})",
                        set.iter()
                            .map(usize::to_string)
                            .collect::<Vec<_>>()
                            .join(",")
                    )
                })
                .collect::<Vec<_>>()
                .join(",")
        };
        let multiplying = if self.superatoms.len() == 1 {
            String::new()
        } else {
            basic_numerical_term(self.superatoms.len())?
        };
        Ok(format!(
            "{locants}{attachment}-{multiplying}{}",
            self.prefix
        ))
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PhaneParentName {
    pub skeleton: SimplifiedPhaneSkeleton,
    pub amplificants: Vec<Amplificant>,
    pub replacements: Vec<ReplacementPrefix>,
}

impl PhaneParentName {
    pub fn render(&self) -> Result<String, String> {
        let mut amplificants = self.amplificants.clone();
        amplificants.sort_by_key(|amplificant| std::cmp::Reverse(amplificant.seniority));
        let mut value = String::new();
        for replacement in &self.replacements {
            value.push_str(&format!("{}-{}-", replacement.locant, replacement.prefix));
        }
        for amplificant in amplificants {
            value.push_str(&amplificant.render()?);
        }
        value.push_str(&self.skeleton.name()?);
        Ok(value)
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        let (skeleton_start, skeleton) = name
            .char_indices()
            .find_map(|(index, _)| {
                SimplifiedPhaneSkeleton::parse(&name[index..])
                    .ok()
                    .map(|skeleton| (index, skeleton))
            })
            .ok_or("P-26 phane name lacks a simplified skeletal name")?;
        let prefix = &name[..skeleton_start];
        let (replacements, amplificant_prefix) = parse_phane_replacement_prefixes(prefix)?;
        if amplificant_prefix.is_empty() {
            return Ok(Self {
                skeleton,
                amplificants: Vec::new(),
                replacements,
            });
        }
        let (locant_part, amplified_prefix) = amplificant_prefix
            .trim_end_matches('-')
            .split_once('-')
            .ok_or("P-26 amplificant lacks a locant/prefix boundary")?;
        let open = locant_part
            .find('(')
            .ok_or("P-26 amplificant lacks attachment locants")?;
        let superatoms = locant_part[..open]
            .split(',')
            .map(|value| {
                value
                    .parse()
                    .map_err(|_| "P-26 invalid superatom locant".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let attachments = parse_phane_attachment_groups(&locant_part[open..], superatoms.len())?;
        let mut prefix_name = amplified_prefix.to_owned();
        if superatoms.len() > 1 {
            let multiplier = basic_numerical_term(superatoms.len())?;
            prefix_name = prefix_name
                .strip_prefix(&multiplier)
                .ok_or("P-26 amplificant multiplier does not match superatoms")?
                .to_owned();
        }
        Ok(Self {
            skeleton,
            amplificants: vec![Amplificant {
                prefix: prefix_name,
                attachments,
                superatoms,
                seniority: 0,
            }],
            replacements,
        })
    }
}

fn parse_phane_replacement_prefixes(
    mut prefix: &str,
) -> Result<(Vec<ReplacementPrefix>, &str), String> {
    let mut replacements = Vec::new();
    while let Some((locant_text, after_locant)) = prefix.split_once('-') {
        if locant_text.contains('(') {
            break;
        }
        let Some((replacement_prefix, rest)) = after_locant.split_once('-') else {
            break;
        };
        if replacement_prefix.is_empty()
            || replacement_prefix.contains('(')
            || replacement_prefix
                .chars()
                .any(|character| character.is_ascii_digit())
        {
            break;
        }
        let locant = PrimeLocant::parse(locant_text)?;
        replacements.push(ReplacementPrefix {
            locant,
            prefix: replacement_prefix.to_owned(),
        });
        prefix = rest;
    }
    Ok((replacements, prefix))
}

fn parse_phane_attachment_groups(
    text: &str,
    superatom_count: usize,
) -> Result<Vec<Vec<usize>>, String> {
    if superatom_count == 0 {
        return Err("P-26 amplificant requires superatom locants".into());
    }
    let mut rest = text;
    let mut groups = Vec::new();
    while !rest.is_empty() {
        let Some(after_open) = rest.strip_prefix('(') else {
            return Err("P-26 amplificant attachment groups must be parenthesized".into());
        };
        let close = after_open
            .find(')')
            .ok_or("P-26 amplificant lacks an attachment close")?;
        let group = after_open[..close]
            .split(',')
            .map(|value| {
                value
                    .parse()
                    .map_err(|_| "P-26 invalid attachment locant".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        if group.is_empty() {
            return Err("P-26 amplificant attachment group cannot be empty".into());
        }
        groups.push(group);
        rest = &after_open[close + 1..];
        if let Some(after_comma) = rest.strip_prefix(',') {
            rest = after_comma;
        } else if !rest.is_empty() {
            return Err("P-26 amplificant attachment groups need comma separation".into());
        }
    }
    match groups.len() {
        1 => Ok(vec![groups.remove(0); superatom_count]),
        count if count == superatom_count => Ok(groups),
        _ => Err("P-26 attachment-group count must be one or match superatom count".into()),
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct CompositePhaneLocant {
    pub superatom: usize,
    pub amplificant_locant: usize,
}

pub fn compare_composite_phane_locants(
    left: &[CompositePhaneLocant],
    right: &[CompositePhaneLocant],
) -> Ordering {
    let mut left = left.to_vec();
    let mut right = right.to_vec();
    left.sort();
    right.sort();
    left.cmp(&right)
}

pub fn amplify_phane_superatom(
    simplified: &ChemicalGraphV1,
    superatom: &str,
    amplificant: &ChemicalGraphV1,
    attachment_atoms: &[String],
) -> Result<ChemicalGraphV1, String> {
    simplified.validate()?;
    amplificant.validate()?;
    let neighbors = simplified
        .bonds
        .iter()
        .filter_map(|bond| {
            if bond.atoms[0] == superatom {
                Some(bond.atoms[1].clone())
            } else if bond.atoms[1] == superatom {
                Some(bond.atoms[0].clone())
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    if neighbors.is_empty() || neighbors.len() != attachment_atoms.len() {
        return Err(
            "P-26 amplification requires one amplificant attachment per superatom bond".into(),
        );
    }
    if attachment_atoms
        .iter()
        .any(|id| !amplificant.atoms.iter().any(|atom| atom.id == *id))
    {
        return Err("P-26 amplificant attachment atom is absent".into());
    }
    let mut output = simplified.clone();
    output.atoms.retain(|atom| atom.id != superatom);
    output
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|id| id == superatom));
    for component in &mut output.components {
        component.atoms.retain(|id| id != superatom);
    }
    for mut atom in amplificant.atoms.clone() {
        atom.id = format!("amp-{}", atom.id);
        output.atoms.push(atom);
    }
    for mut bond in amplificant.bonds.clone() {
        bond.id = fresh_bond_id(&output, "amp");
        bond.atoms = [
            format!("amp-{}", bond.atoms[0]),
            format!("amp-{}", bond.atoms[1]),
        ];
        output.bonds.push(bond);
    }
    for (neighbor, attachment) in neighbors.iter().zip(attachment_atoms) {
        output.bonds.push(BondV1 {
            id: fresh_bond_id(&output, "amplification"),
            atoms: [neighbor.clone(), format!("amp-{attachment}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    output.components = vec![ComponentV1 {
        id: "phane".into(),
        atoms: output.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    }];
    output.validate()?;
    Ok(output)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullereneParent {
    pub carbon_atoms: usize,
    pub point_group: String,
    pub point_group_environment: Option<usize>,
    pub ring_sizes: Vec<usize>,
    pub saturated: bool,
}

impl FullereneParent {
    pub fn validate(&self) -> Result<(), String> {
        if self.carbon_atoms < 20
            || !self.carbon_atoms.is_multiple_of(2)
            || self.point_group.is_empty()
            || self.ring_sizes.is_empty()
        {
            return Err(
                "P-27 fullerene parents require an even cage size, point group and ring sizes"
                    .into(),
            );
        }
        Ok(())
    }

    pub fn render(&self) -> Result<String, String> {
        self.validate()?;
        let environment = self
            .point_group_environment
            .map(|value| format!("({value})"))
            .unwrap_or_default();
        Ok(format!(
            "(C{}-{}{})[{}]{}",
            self.carbon_atoms,
            self.point_group,
            environment,
            self.ring_sizes
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
            if self.saturated {
                "fullerane"
            } else {
                "fullerene"
            }
        ))
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        let parent_end = name
            .find(')')
            .ok_or("P-27 fullerene name lacks a point-group close")?;
        let header = name
            .strip_prefix("(C")
            .ok_or("P-27 fullerene name must begin with (C")?;
        let header = &header[..parent_end - 2];
        let (carbons, point) = header
            .split_once('-')
            .ok_or("P-27 fullerene header lacks a point group")?;
        let carbon_atoms = carbons
            .parse()
            .map_err(|_| "P-27 invalid fullerene carbon count")?;
        let (point_group, point_group_environment) = if let Some(open) = point.find('(') {
            let environment = point[open + 1..]
                .strip_suffix(')')
                .ok_or("P-27 invalid point-group environment")?
                .parse()
                .map_err(|_| "P-27 invalid point-group environment")?;
            (point[..open].to_owned(), Some(environment))
        } else {
            (point.to_owned(), None)
        };
        let rest = &name[parent_end + 1..];
        let close = rest
            .find(']')
            .ok_or("P-27 fullerene name lacks ring-size close")?;
        let ring_body = rest
            .strip_prefix('[')
            .ok_or("P-27 fullerene name lacks ring sizes")?;
        let ring_sizes = ring_body[..close - 1]
            .split(',')
            .map(|value| {
                value
                    .parse()
                    .map_err(|_| "P-27 invalid fullerene ring size".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let suffix = &rest[close + 1..];
        let saturated = match suffix {
            "fullerene" => false,
            "fullerane" => true,
            _ => return Err("P-27 invalid fullerene suffix".into()),
        };
        let parent = Self {
            carbon_atoms,
            point_group,
            point_group_environment,
            ring_sizes,
            saturated,
        };
        parent.validate()?;
        Ok(parent)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FullereneNameClass {
    Systematic,
    Trivial,
    Preferred,
}

pub fn fullerene_trivial_name(parent: &FullereneParent) -> Option<&'static str> {
    if parent.carbon_atoms == 60
        && parent.point_group == "Ih"
        && parent.point_group_environment.is_none()
        && parent.ring_sizes == [5, 6]
        && !parent.saturated
    {
        Some("buckminsterfullerene")
    } else {
        None
    }
}

pub fn preferred_fullerene_parent_name(parent: &FullereneParent) -> Result<String, String> {
    parent.render()
}

pub fn classify_fullerene_name(
    parent: &FullereneParent,
    name: &str,
) -> Result<FullereneNameClass, String> {
    if name == parent.render()? {
        return Ok(FullereneNameClass::Preferred);
    }
    if fullerene_trivial_name(parent).is_some_and(|trivial| trivial == name) {
        return Ok(FullereneNameClass::Trivial);
    }
    Err("P-27.2 fullerene name is not registered for this parent".into())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullereneNumbering {
    pub carbon_atoms: usize,
    pub locants: Vec<usize>,
}

impl FullereneNumbering {
    pub fn validate(&self) -> Result<(), String> {
        if self.carbon_atoms < 20
            || self.locants.len() != self.carbon_atoms
            || self
                .locants
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>()
                .len()
                != self.carbon_atoms
            || self.locants.contains(&0)
        {
            return Err(
                "P-27.3 fullerene numbering requires one unique locant per cage atom".into(),
            );
        }
        Ok(())
    }

    pub fn highest_locant(&self) -> Result<usize, String> {
        self.validate()?;
        self.locants
            .iter()
            .copied()
            .max()
            .ok_or("P-27.3 fullerene numbering has no locants".into())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum FullereneOperationKind {
    Nor,
    Homo,
    Seco,
    Cyclo,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullereneOperation {
    pub kind: FullereneOperationKind,
    pub locants: Vec<PrimeLocant>,
    pub multiplicity: usize,
}

impl FullereneOperation {
    pub fn render(&self) -> Result<String, String> {
        if self.locants.is_empty() || self.multiplicity == 0 {
            return Err("P-27.4 fullerene operations require locants and multiplicity".into());
        }
        let multiplier = if self.multiplicity == 1 {
            String::new()
        } else {
            basic_numerical_term(self.multiplicity)?
        };
        let operation = match self.kind {
            FullereneOperationKind::Nor => "nor",
            FullereneOperationKind::Homo => "homo",
            FullereneOperationKind::Seco => "seco",
            FullereneOperationKind::Cyclo => "cyclo",
        };
        Ok(format!(
            "{}-{multiplier}{operation}",
            self.locants
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",")
        ))
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        let (locants, operation) = name
            .split_once('-')
            .ok_or("P-27.4 operation lacks a locant boundary")?;
        let locants = locants
            .split(',')
            .map(PrimeLocant::parse)
            .collect::<Result<Vec<_>, _>>()?;
        for (token, kind) in [
            ("cyclo", FullereneOperationKind::Cyclo),
            ("seco", FullereneOperationKind::Seco),
            ("homo", FullereneOperationKind::Homo),
            ("nor", FullereneOperationKind::Nor),
        ] {
            if let Some(multiplier) = operation.strip_suffix(token) {
                let multiplicity = if multiplier.is_empty() {
                    1
                } else {
                    parse_basic_numerical_term(multiplier)?
                };
                return Ok(Self {
                    kind,
                    locants,
                    multiplicity,
                });
            }
        }
        Err("P-27.4 unrecognized fullerene structure-modifying operation".into())
    }
}

pub fn render_modified_fullerene(
    parent: &FullereneParent,
    operations: &[FullereneOperation],
    replacements: &[ReplacementPrefix],
) -> Result<String, String> {
    let mut operations = operations.to_vec();
    operations.sort_by_key(|operation| std::cmp::Reverse(operation.kind));
    let mut value = replacements
        .iter()
        .map(|replacement| format!("{}-{}-", replacement.locant, replacement.prefix))
        .collect::<String>();
    for operation in operations {
        value.push_str(&operation.render()?);
    }
    value.push_str(&parent.render()?);
    Ok(value)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FullereneRingAdditionKind {
    OrthoFused,
    Bridged,
    Spiro,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullereneRingAddition {
    pub kind: FullereneRingAdditionKind,
    pub fullerene_locants: Vec<PrimeLocant>,
    pub attached_name: String,
}

impl FullereneRingAddition {
    pub fn render(&self) -> Result<String, String> {
        if self.fullerene_locants.is_empty() || self.attached_name.trim().is_empty() {
            return Err(
                "P-27.6 fullerene ring additions require locants and an attached name".into(),
            );
        }
        let locants = self
            .fullerene_locants
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let operation = match self.kind {
            FullereneRingAdditionKind::OrthoFused => "fused",
            FullereneRingAdditionKind::Bridged => "bridged",
            FullereneRingAdditionKind::Spiro => "spiro",
        };
        Ok(format!("{locants}-{operation}-{}", self.attached_name))
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        let (locants, rest) = name
            .split_once('-')
            .ok_or("P-27.6 fullerene ring addition lacks locants")?;
        let fullerene_locants = locants
            .split(',')
            .map(PrimeLocant::parse)
            .collect::<Result<Vec<_>, _>>()?;
        for (token, kind) in [
            ("fused-", FullereneRingAdditionKind::OrthoFused),
            ("bridged-", FullereneRingAdditionKind::Bridged),
            ("spiro-", FullereneRingAdditionKind::Spiro),
        ] {
            if let Some(attached_name) = rest.strip_prefix(token) {
                if attached_name.trim().is_empty() {
                    return Err("P-27.6 fullerene ring addition lacks attached name".into());
                }
                return Ok(Self {
                    kind,
                    fullerene_locants,
                    attached_name: attached_name.to_owned(),
                });
            }
        }
        Err("P-27.6 unrecognized fullerene ring-addition operation".into())
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FullereneGraphOperation {
    Homo { bond: [String; 2] },
    Nor { atom: String },
    Seco { bond: [String; 2] },
    Cyclo { atoms: [String; 2] },
    Replace { atom: String, atomic_number: u8 },
}

pub fn apply_fullerene_graph_operation(
    graph: &ChemicalGraphV1,
    operation: &FullereneGraphOperation,
) -> Result<ChemicalGraphV1, String> {
    graph.validate()?;
    let mut output = graph.clone();
    match operation {
        FullereneGraphOperation::Homo { bond } => {
            let index = find_bond(&output, bond).ok_or("P-27.4.1 homo bond is absent")?;
            output.bonds.remove(index);
            let new_id = fresh_atom_id(&output, "homo");
            output.atoms.push(AtomV1 {
                id: new_id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            });
            for (offset, endpoint) in bond.iter().enumerate() {
                output.bonds.push(BondV1 {
                    id: fresh_bond_id(&output, &format!("homo-{}", offset + 1)),
                    atoms: [endpoint.clone(), new_id.clone()],
                    kind: BondKind::Single,
                    dative_direction: None,
                });
            }
        }
        FullereneGraphOperation::Nor { atom } => {
            if !output.atoms.iter().any(|candidate| candidate.id == *atom) {
                return Err("P-27.4.2 nor atom is absent".into());
            }
            let neighbors = output
                .bonds
                .iter()
                .filter_map(|bond| {
                    if bond.atoms[0] == *atom {
                        Some(bond.atoms[1].clone())
                    } else if bond.atoms[1] == *atom {
                        Some(bond.atoms[0].clone())
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>();
            output.atoms.retain(|candidate| candidate.id != *atom);
            output.bonds.retain(|bond| !bond.atoms.contains(atom));
            for neighbor in neighbors {
                if let Some(atom) = output.atoms.iter_mut().find(|atom| atom.id == neighbor) {
                    atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_add(1);
                }
            }
        }
        FullereneGraphOperation::Seco { bond } => {
            let index = find_bond(&output, bond).ok_or("P-27.4.3 seco bond is absent")?;
            output.bonds.remove(index);
            for endpoint in bond {
                let atom = output
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == *endpoint)
                    .ok_or("P-27 seco endpoint is absent")?;
                atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_add(1);
            }
        }
        FullereneGraphOperation::Cyclo { atoms } => {
            if find_bond(&output, atoms).is_some() || atoms[0] == atoms[1] {
                return Err("P-27.4.4 cyclo requires two nonadjacent atoms".into());
            }
            for endpoint in atoms {
                let atom = output
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == *endpoint)
                    .ok_or("P-27 cyclo endpoint is absent")?;
                atom.implicit_hydrogens = atom
                    .implicit_hydrogens
                    .checked_sub(1)
                    .ok_or("P-27 cyclo endpoint has no removable hydrogen")?;
            }
            output.bonds.push(BondV1 {
                id: fresh_bond_id(&output, "cyclo"),
                atoms: atoms.clone(),
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
        FullereneGraphOperation::Replace {
            atom,
            atomic_number,
        } => {
            if *atomic_number == 0 || *atomic_number > 118 {
                return Err("P-27.5 replacement atomic number is invalid".into());
            }
            output
                .atoms
                .iter_mut()
                .find(|candidate| candidate.id == *atom)
                .ok_or("P-27.5 replacement atom is absent")?
                .atomic_number = *atomic_number;
        }
    }
    for component in &mut output.components {
        component
            .atoms
            .retain(|id| output.atoms.iter().any(|atom| atom.id == *id));
    }
    if let FullereneGraphOperation::Homo { .. } = operation {
        let new_id = output.atoms.last().expect("inserted homo atom").id.clone();
        output.components[0].atoms.push(new_id);
    }
    output.validate()?;
    Ok(output)
}

fn find_bond(graph: &ChemicalGraphV1, endpoints: &[String; 2]) -> Option<usize> {
    graph.bonds.iter().position(|bond| {
        bond.atoms == *endpoints || bond.atoms == [endpoints[1].clone(), endpoints[0].clone()]
    })
}

fn fresh_atom_id(graph: &ChemicalGraphV1, stem: &str) -> String {
    (1..)
        .map(|index| format!("{stem}-{index}"))
        .find(|id| graph.atoms.iter().all(|atom| atom.id != *id))
        .expect("finite graph has a fresh atom id")
}

fn fresh_bond_id(graph: &ChemicalGraphV1, stem: &str) -> String {
    (1..)
        .map(|index| format!("{stem}-{index}"))
        .find(|id| graph.bonds.iter().all(|bond| bond.id != *id))
        .expect("finite graph has a fresh bond id")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AssemblyBond {
    Single,
    Double,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingJunction {
    pub left_component: usize,
    pub left_atom: String,
    pub right_component: usize,
    pub right_atom: String,
    pub bond: AssemblyBond,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingAssembly {
    pub component_names: Vec<String>,
    pub component_graphs: Vec<ChemicalGraphV1>,
    pub junctions: Vec<RingJunction>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingAssemblyName {
    pub component_count: usize,
    pub component_name: String,
}

impl RingAssemblyName {
    pub fn render(&self) -> Result<String, String> {
        if self.component_count < 2 || self.component_name.is_empty() {
            return Err("P-28 ring-assembly names require at least two components".into());
        }
        let prefix = match self.component_count {
            2 => "bi".to_owned(),
            3 => "ter".to_owned(),
            4 => "quater".to_owned(),
            5 => "quinque".to_owned(),
            6 => "sexi".to_owned(),
            count => basic_numerical_term(count)?,
        };
        Ok(format!("{prefix}{}", self.component_name))
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        for (prefix, component_count) in [
            ("quater", 4),
            ("quinque", 5),
            ("sexi", 6),
            ("ter", 3),
            ("bi", 2),
        ] {
            if let Some(component_name) = name.strip_prefix(prefix) {
                if component_name.is_empty() {
                    break;
                }
                return Ok(Self {
                    component_count,
                    component_name: component_name.to_owned(),
                });
            }
        }
        for boundary in name.char_indices().skip(1).map(|(idx, _)| idx) {
            let (prefix, component_name) = name.split_at(boundary);
            if component_name.is_empty() {
                continue;
            }
            if let Ok(component_count) = parse_basic_numerical_term(prefix)
                && component_count >= 7
            {
                return Ok(Self {
                    component_count,
                    component_name: component_name.to_owned(),
                });
            }
        }
        Err("P-28 unrecognized Latin ring-assembly multiplier".into())
    }
}

impl RingAssembly {
    pub fn validate(&self) -> Result<(), String> {
        if self.component_names.len() < 2
            || self.component_names.len() != self.component_graphs.len()
            || self.junctions.len() + 1 != self.component_graphs.len()
        {
            return Err(
                "P-28 ring assemblies require n cyclic components and n-1 direct junctions".into(),
            );
        }
        for graph in &self.component_graphs {
            graph.validate()?;
        }
        for junction in &self.junctions {
            if junction.left_component >= self.component_graphs.len()
                || junction.right_component >= self.component_graphs.len()
                || junction.left_component == junction.right_component
            {
                return Err("P-28 junction references an invalid component".into());
            }
            if !self.component_graphs[junction.left_component]
                .atoms
                .iter()
                .any(|atom| atom.id == junction.left_atom)
                || !self.component_graphs[junction.right_component]
                    .atoms
                    .iter()
                    .any(|atom| atom.id == junction.right_atom)
            {
                return Err("P-28 junction references a missing atom".into());
            }
        }
        Ok(())
    }

    pub fn graph(&self) -> Result<ChemicalGraphV1, String> {
        self.validate()?;
        let mut graph = ChemicalGraphV1 {
            schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: Vec::new(),
            bonds: Vec::new(),
            stereo: Vec::new(),
            components: Vec::new(),
            assumptions: Vec::new(),
        };
        for (component_index, component) in self.component_graphs.iter().enumerate() {
            let tag = format!("r{}-", component_index + 1);
            for mut atom in component.atoms.clone() {
                atom.id = format!("{tag}{}", atom.id);
                graph.atoms.push(atom);
            }
            for mut bond in component.bonds.clone() {
                bond.id = format!("{tag}{}", bond.id);
                bond.atoms = [
                    format!("{tag}{}", bond.atoms[0]),
                    format!("{tag}{}", bond.atoms[1]),
                ];
                graph.bonds.push(bond);
            }
        }
        for (index, junction) in self.junctions.iter().enumerate() {
            graph.bonds.push(BondV1 {
                id: format!("assembly-{}", index + 1),
                atoms: [
                    format!("r{}-{}", junction.left_component + 1, junction.left_atom),
                    format!("r{}-{}", junction.right_component + 1, junction.right_atom),
                ],
                kind: match junction.bond {
                    AssemblyBond::Single => BondKind::Single,
                    AssemblyBond::Double => BondKind::Double,
                },
                dative_direction: None,
            });
        }
        graph.components.push(ComponentV1 {
            id: "assembly".into(),
            atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        });
        graph.validate()?;
        Ok(graph)
    }

    pub fn name(&self) -> Result<String, String> {
        self.validate()?;
        let identical = self
            .component_names
            .windows(2)
            .all(|pair| pair[0] == pair[1]);
        if identical {
            let multiplier = match self.component_names.len() {
                2 => "bi".to_owned(),
                3 => "ter".to_owned(),
                4 => "quater".to_owned(),
                5 => "quinque".to_owned(),
                6 => "sexi".to_owned(),
                count => basic_numerical_term(count)?,
            };
            Ok(format!("{multiplier}{}", self.component_names[0]))
        } else {
            let mut names = self.component_names.clone();
            order_spiro_components(&mut names);
            Ok(names.join("-"))
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RingAssemblyTopology {
    TwoComponent,
    Unbranched,
    Branched,
    Nonidentical,
}

pub fn classify_ring_assembly(assembly: &RingAssembly) -> Result<RingAssemblyTopology, String> {
    assembly.validate()?;
    let identical = assembly
        .component_names
        .windows(2)
        .all(|pair| pair[0] == pair[1]);
    if !identical {
        return Ok(RingAssemblyTopology::Nonidentical);
    }
    if assembly.component_names.len() == 2 {
        return Ok(RingAssemblyTopology::TwoComponent);
    }
    let mut degree = vec![0usize; assembly.component_names.len()];
    for junction in &assembly.junctions {
        degree[junction.left_component] += 1;
        degree[junction.right_component] += 1;
    }
    if degree.iter().any(|value| *value > 2) {
        Ok(RingAssemblyTopology::Branched)
    } else {
        Ok(RingAssemblyTopology::Unbranched)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FreeValence {
    Yl,
    Ylidene,
    Ylidyne,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SubstituentPrefix {
    pub parent: String,
    pub free_valence_locants: Vec<PrimeLocant>,
    pub free_valence: FreeValence,
    pub substituents: Vec<(PrimeLocant, String)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstituentPrefixClass {
    Simple,
    Compound,
    Complex,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstituentPrefixParentClass {
    MancudeParentHydride,
    RingAssembly,
    PhaneSystem,
    Other,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedSubstituentPrefixStatus {
    Preferred,
    GeneralOnly,
    NotRecommended,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5711ParentHydridePrefixStyle {
    AlkylType,
    AlkanylType,
    RetainedMethylene,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5711ParentHydrideKind {
    Carbon,
    Silicon,
    Germanium,
    Tin,
    Lead,
    AcyclicHydrocarbon,
    OtherMononuclear,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5712RetainedPreferredPrefix {
    TertButyl,
    Benzyl,
    Benzylidene,
    Benzylidyne,
}

impl P5712RetainedPreferredPrefix {
    pub fn name(self) -> &'static str {
        match self {
            Self::TertButyl => "tert-butyl",
            Self::Benzyl => "benzyl",
            Self::Benzylidene => "benzylidene",
            Self::Benzylidyne => "benzylidyne",
        }
    }

    pub fn systematic_alternative(self) -> &'static str {
        match self {
            Self::TertButyl => "1,1-dimethylethyl",
            Self::Benzyl => "phenylmethyl",
            Self::Benzylidene => "phenylmethylidene",
            Self::Benzylidyne => "phenylmethylidyne",
        }
    }
}

pub fn classify_substituent_prefix(prefix: &SubstituentPrefix) -> SubstituentPrefixClass {
    if prefix.substituents.is_empty() {
        SubstituentPrefixClass::Simple
    } else if prefix.substituents.len() == 1 {
        SubstituentPrefixClass::Compound
    } else {
        SubstituentPrefixClass::Complex
    }
}

pub fn classify_substituent_prefix_parent(parent: &str) -> SubstituentPrefixParentClass {
    if parent.ends_with("phane") {
        SubstituentPrefixParentClass::PhaneSystem
    } else if RingAssemblyName::parse(parent).is_ok() || parent.contains('-') {
        SubstituentPrefixParentClass::RingAssembly
    } else if matches!(
        parent,
        "benzene" | "pyridine" | "naphthalene" | "anthracene" | "phenanthrene"
    ) {
        SubstituentPrefixParentClass::MancudeParentHydride
    } else {
        SubstituentPrefixParentClass::Other
    }
}

pub fn p57_1_1_parent_hydride_prefix_style(
    kind: P5711ParentHydrideKind,
    free_valence_locants: &[PrimeLocant],
    free_valence: FreeValence,
    saturated: bool,
    creates_carbon_chain_with_methylene: bool,
) -> Result<P5711ParentHydridePrefixStyle, String> {
    if free_valence_locants.is_empty() {
        return Err("P-57.1.1 prefix selection requires at least one free valence".into());
    }
    let all_position_one = free_valence_locants
        .iter()
        .all(|locant| locant.number == 1 && locant.primes == 0);
    if kind == P5711ParentHydrideKind::Carbon
        && free_valence == FreeValence::Ylidene
        && all_position_one
        && saturated
        && !creates_carbon_chain_with_methylene
    {
        return Ok(P5711ParentHydridePrefixStyle::RetainedMethylene);
    }
    let alkyl_type_kind = matches!(
        kind,
        P5711ParentHydrideKind::Carbon
            | P5711ParentHydrideKind::Silicon
            | P5711ParentHydrideKind::Germanium
            | P5711ParentHydrideKind::Tin
            | P5711ParentHydrideKind::Lead
            | P5711ParentHydrideKind::AcyclicHydrocarbon
    );
    if all_position_one && alkyl_type_kind {
        Ok(P5711ParentHydridePrefixStyle::AlkylType)
    } else {
        Ok(P5711ParentHydridePrefixStyle::AlkanylType)
    }
}

pub fn p57_1_1_preferred_prefix(
    systematic_prefix: &SubstituentPrefix,
    kind: P5711ParentHydrideKind,
    saturated: bool,
    creates_carbon_chain_with_methylene: bool,
) -> Result<String, String> {
    let style = p57_1_1_parent_hydride_prefix_style(
        kind,
        &systematic_prefix.free_valence_locants,
        systematic_prefix.free_valence,
        saturated,
        creates_carbon_chain_with_methylene,
    )?;
    let rendered = systematic_prefix.render()?;
    match style {
        P5711ParentHydridePrefixStyle::RetainedMethylene => Ok("methylene".into()),
        P5711ParentHydridePrefixStyle::AlkanylType => Ok(rendered),
        P5711ParentHydridePrefixStyle::AlkylType => match rendered.as_str() {
            "methanyl" => Ok("methyl".into()),
            "methanylidene" => Ok("methylidene".into()),
            "ethanylidyne" => Ok("ethylidyne".into()),
            "silanyl" => Ok("silyl".into()),
            "germanyl" => Ok("germyl".into()),
            "stannanyl" => Ok("stannyl".into()),
            "plumbanyl" => Ok("plumbyl".into()),
            value if value.ends_with("an-1-ylidene") => {
                Ok(value.replace("an-1-ylidene", "ylidene"))
            }
            value if value.ends_with("an-1-ylidyne") => {
                Ok(value.replace("an-1-ylidyne", "ylidyne"))
            }
            value if value.ends_with("an-1-yl") => Ok(value.replace("an-1-yl", "yl")),
            _ => Ok(rendered),
        },
    }
}

pub fn p57_1_2_retained_preferred_prefix(
    prefix: &str,
) -> Result<P5712RetainedPreferredPrefix, String> {
    match prefix {
        "tert-butyl" => Ok(P5712RetainedPreferredPrefix::TertButyl),
        "benzyl" => Ok(P5712RetainedPreferredPrefix::Benzyl),
        "benzylidene" => Ok(P5712RetainedPreferredPrefix::Benzylidene),
        "benzylidyne" => Ok(P5712RetainedPreferredPrefix::Benzylidyne),
        _ => Err("P-57.1.2 retained preferred prefix is not registered".into()),
    }
}

pub fn validate_p57_1_2_retained_preferred_prefix_use(
    prefix: &str,
    substituted_retained_name: bool,
) -> Result<P5712RetainedPreferredPrefix, String> {
    let retained = p57_1_2_retained_preferred_prefix(prefix)?;
    if substituted_retained_name {
        Err("P-57.1.2 retained preferred prefixes are not recommended for substituted retained-name use".into())
    } else {
        Ok(retained)
    }
}

pub fn retained_substituent_prefix_status(
    prefix: &str,
) -> Result<RetainedSubstituentPrefixStatus, String> {
    match prefix {
        "phenyl" | "benzyl" | "benzylidene" | "benzylidyne" | "vinyl" | "allyl" | "tert-butyl" => {
            Ok(RetainedSubstituentPrefixStatus::Preferred)
        }
        "isopropyl" | "sec-butyl" | "isobutyl" => Ok(RetainedSubstituentPrefixStatus::GeneralOnly),
        "amyl" | "isoamyl" => Ok(RetainedSubstituentPrefixStatus::NotRecommended),
        _ => Err("P-29.6 unrecognized retained substituent prefix".into()),
    }
}

impl SubstituentPrefix {
    pub fn render(&self) -> Result<String, String> {
        if self.parent.is_empty() || self.free_valence_locants.is_empty() {
            return Err(
                "P-29 substituent prefixes require a parent and free-valence locants".into(),
            );
        }
        let mut value = self
            .substituents
            .iter()
            .map(|(locant, prefix)| format!("{locant}-{prefix}-"))
            .collect::<String>();
        value.push_str(&self.parent);
        if self.free_valence_locants.len() > 1 {
            value.push_str(&basic_numerical_term(self.free_valence_locants.len())?);
        }
        value.push_str(match self.free_valence {
            FreeValence::Yl => "yl",
            FreeValence::Ylidene => "ylidene",
            FreeValence::Ylidyne => "ylidyne",
        });
        Ok(value)
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        let (stem, free_valence) = if let Some(stem) = name.strip_suffix("ylidene") {
            (stem, FreeValence::Ylidene)
        } else if let Some(stem) = name.strip_suffix("ylidyne") {
            (stem, FreeValence::Ylidyne)
        } else if let Some(stem) = name.strip_suffix("yl") {
            (stem, FreeValence::Yl)
        } else {
            return Err("P-29 name lacks yl, ylidene or ylidyne".into());
        };
        if stem.is_empty() {
            return Err("P-29 substituent prefix lacks a parent".into());
        }
        Ok(Self {
            parent: stem.to_owned(),
            free_valence_locants: vec![PrimeLocant::new(1, 0)?],
            free_valence,
            substituents: Vec::new(),
        })
    }

    pub fn graph(
        &self,
        parent: &ChemicalGraphV1,
        atom_ids: &[String],
    ) -> Result<ChemicalGraphV1, String> {
        if atom_ids.len() != self.free_valence_locants.len() {
            return Err("P-29 free-valence locants and graph atoms differ in count".into());
        }
        let decrement = match self.free_valence {
            FreeValence::Yl => 1,
            FreeValence::Ylidene => 2,
            FreeValence::Ylidyne => 3,
        };
        let mut graph = parent.clone();
        for id in atom_ids {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *id)
                .ok_or("P-29 free-valence atom is absent")?;
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_sub(decrement)
                .ok_or("P-29 parent atom has too few hydrogens for the free valence")?;
        }
        graph.validate()?;
        Ok(graph)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HydrogenationOperation {
    Hydro,
    Dehydro,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParentHydrideModification {
    UnsaturationEnding,
    HydroPrefix,
    DehydroPrefix,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnsaturatedParentHydrideClass {
    Spiro,
    Phane,
    RingAssembly,
    Other,
}

pub fn classify_unsaturated_parent_hydride(parent: &str) -> UnsaturatedParentHydrideClass {
    if parent.starts_with("spiro[") {
        UnsaturatedParentHydrideClass::Spiro
    } else if parent.contains("phane") {
        UnsaturatedParentHydrideClass::Phane
    } else if RingAssemblyName::parse(parent).is_ok() || parent.contains('-') {
        UnsaturatedParentHydrideClass::RingAssembly
    } else {
        UnsaturatedParentHydrideClass::Other
    }
}

pub fn classify_parent_hydride_modification(
    operation: HydrogenationOperation,
) -> ParentHydrideModification {
    match operation {
        HydrogenationOperation::Hydro => ParentHydrideModification::HydroPrefix,
        HydrogenationOperation::Dehydro => ParentHydrideModification::DehydroPrefix,
    }
}

pub fn hydrogenation_prefix(
    parent: &str,
    operation: HydrogenationOperation,
    locants: &[PrimeLocant],
    omit_locants_for_total_hydrogenation: bool,
) -> Result<String, String> {
    if parent.is_empty() || locants.is_empty() || !locants.len().is_multiple_of(2) {
        return Err(
            "P-31.2 hydro/dehydro changes require a nonzero even number of hydrogen locants".into(),
        );
    }
    let multiplier = basic_numerical_term(locants.len())?;
    let operation = match operation {
        HydrogenationOperation::Hydro => "hydro",
        HydrogenationOperation::Dehydro => "dehydro",
    };
    let prefix = format!("{multiplier}{operation}");
    if omit_locants_for_total_hydrogenation {
        Ok(format!("{prefix}{parent}"))
    } else {
        Ok(format!(
            "{}-{prefix}{parent}",
            locants
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",")
        ))
    }
}

pub fn parse_hydrogenation_prefix(
    name: &str,
) -> Result<(Vec<PrimeLocant>, HydrogenationOperation, String), String> {
    let (locant_text, rest) = name
        .split_once('-')
        .ok_or("P-31.2 hydrogenation name lacks locants")?;
    let locants = locant_text
        .split(',')
        .map(PrimeLocant::parse)
        .collect::<Result<Vec<_>, _>>()?;
    for operation in [
        HydrogenationOperation::Dehydro,
        HydrogenationOperation::Hydro,
    ] {
        let token = match operation {
            HydrogenationOperation::Hydro => "hydro",
            HydrogenationOperation::Dehydro => "dehydro",
        };
        if let Some(index) = rest.find(token) {
            let multiplier = &rest[..index];
            if parse_basic_numerical_term(multiplier)? != locants.len() {
                return Err("P-31.2 multiplier does not match hydrogen locants".into());
            }
            let parent = rest[index + token.len()..].to_owned();
            if parent.is_empty() {
                return Err("P-31.2 hydrogenation name lacks a parent".into());
            }
            return Ok((locants, operation, parent));
        }
    }
    Err("P-31.2 name lacks hydro/dehydro".into())
}

pub fn modify_hydrogenation_graph(
    graph: &ChemicalGraphV1,
    bonds: &[[String; 2]],
    operation: HydrogenationOperation,
) -> Result<ChemicalGraphV1, String> {
    graph.validate()?;
    if bonds.is_empty() {
        return Err("P-31.2 graph hydrogenation requires at least one bond".into());
    }
    let mut output = graph.clone();
    for endpoints in bonds {
        let index = find_bond(&output, endpoints).ok_or("P-31.2 target bond is absent")?;
        let bond = &mut output.bonds[index];
        match (operation, bond.kind) {
            (HydrogenationOperation::Hydro, BondKind::Double) => bond.kind = BondKind::Single,
            (HydrogenationOperation::Dehydro, BondKind::Single) => bond.kind = BondKind::Double,
            _ => return Err("P-31.2 operation and bond order are incompatible".into()),
        }
        for endpoint in endpoints {
            let atom = output
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *endpoint)
                .ok_or("P-31.2 target atom is absent")?;
            match operation {
                HydrogenationOperation::Hydro => {
                    atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_add(1)
                }
                HydrogenationOperation::Dehydro => {
                    atom.implicit_hydrogens = atom
                        .implicit_hydrogens
                        .checked_sub(1)
                        .ok_or("P-31.2 atom has no hydrogen to remove")?
                }
            }
        }
    }
    output.validate()?;
    Ok(output)
}

pub fn unsaturation_ending(
    parent_stem: &str,
    double_bonds: &[usize],
    triple_bonds: &[usize],
) -> Result<String, String> {
    if parent_stem.is_empty()
        || (double_bonds.is_empty() && triple_bonds.is_empty())
        || double_bonds
            .iter()
            .chain(triple_bonds)
            .any(|locant| *locant == 0)
    {
        return Err(
            "P-31.1 unsaturation requires a parent and positive multiple-bond locants".into(),
        );
    }
    let mut value = parent_stem.to_owned();
    if !double_bonds.is_empty() {
        value.push('-');
        value.push_str(
            &double_bonds
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        if double_bonds.len() > 1 {
            value.push_str(&basic_numerical_term(double_bonds.len())?);
        }
        value.push_str("ene");
    }
    if !triple_bonds.is_empty() {
        value.push('-');
        value.push_str(
            &triple_bonds
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        if triple_bonds.len() > 1 {
            value.push_str(&basic_numerical_term(triple_bonds.len())?);
        }
        value.push_str("yne");
    }
    Ok(value)
}
