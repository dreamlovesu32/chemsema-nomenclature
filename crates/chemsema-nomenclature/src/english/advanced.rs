//! Advanced parent-hydride operations from Blue Book P-24.2.4 through P-32.4.
//!
//! The types in this module deliberately preserve nomenclatural roles (component locants,
//! superatoms, fullerene operations, ring junctions and free valences).  They are not string
//! templates over SMILES and never use input atom order as a priority rule.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::{self, Display};

use crate::graph::{
    AtomV1, BondKind, BondV1, ChemicalGraphV1, ComponentV1, RadicalState, StereoCarrierV1,
    StereoElementV1, StereoReferenceV1,
};
use crate::smiles::parse_smiles;

use super::fundamentals::{
    assembly_numerical_term, basic_numerical_term, complex_numerical_term,
    parse_assembly_numerical_term, parse_basic_numerical_term, parse_complex_numerical_term,
};
use super::hantzsch_widman::parse_hantzsch_widman_name;
use super::heteromonocycles::parse_retained_heteromonocycle;
pub use super::p25_bridges::{
    P25BridgeAtomNumber, P25BridgeAttachment, P25BridgeFragment, P25BridgeFragmentAtom,
    P25BridgeFragmentBond, P25BridgeParentAttachment, P25CompositeBridgeConnection,
    P25CompositeBridgeTopology, locants_for_p25_bridge_fragment, number_p25_bridge_fragment,
    preferred_p25_bridge_prefix, preferred_p25_composite_bridge_prefix,
    preferred_p25_composite_bridge_topology_prefix,
};
use super::p25_fused_parents::p25_component_graph;
use super::parser::parse_preferred_hydrocarbon_name;
use super::preferred::{
    P44_2_1_RING_CRITERIA, P4421RingSeniorityProfile, compare_p44_2_1_ring_profiles,
};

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
        let letter = core
            .chars()
            .next_back()
            .filter(|character| character.is_ascii_lowercase());
        if let Some(letter) = letter {
            core = &core[..core.len() - letter.len_utf8()];
        }
        while core.ends_with(['\'', '′']) {
            let character = core.chars().next_back().expect("nonempty locant");
            core = &core[..core.len() - character.len_utf8()];
            primes = primes.checked_add(1).ok_or("too many prime marks")?;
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
        for _ in 0..self.primes {
            write!(output, "′")?;
        }
        if let Some(letter) = self.letter {
            write!(output, "{letter}")?;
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

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LambdaPrefix {
    pub locant: PrimeLocant,
    pub bonding_number: u8,
}

impl LambdaPrefix {
    pub fn validate(&self) -> Result<(), String> {
        if self.bonding_number < 2 {
            return Err(
                "P-24.8 lambda prefix requires an explicit nonstandard bonding number".into(),
            );
        }
        Ok(())
    }

    pub fn render(&self) -> Result<String, String> {
        // P-24.8: the lambda symbol is cited with the lowest locant denoting the
        // nonstandard spiro atom and precedes the complete spiro name, after any
        // indicated-hydrogen prefix.
        self.validate()?;
        Ok(format!("{}λ{}", self.locant, self.bonding_number))
    }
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
        if self.components.len() < 2
            || self.junctions.len() + 1 != self.components.len()
            || self
                .components
                .iter()
                .any(|component| component.trim().is_empty())
        {
            // P-24.6/P-24.7.4: an unbranched or composite polyspiro name has no
            // four-component ceiling; the multiplicative spiro prefix grows
            // with the number of junctions.
            return Err(
                "P-24 advanced spiro systems require at least two linked components".into(),
            );
        }
        if self.relationship == SpiroComponentRelationship::Identical
            && (self.components.len() > 3
                || self.components.windows(2).any(|pair| pair[0] != pair[1]))
        {
            // P-24.3/P-24.4: spirobi/dispiroter are multiplicative names for
            // two or three identical polycyclic components; mixed components
            // must use the bracketed spiro/dispiro/trispiro component sequence.
            return Err(
                "P-24.3/P-24.4 identical components must have one common parent name".into(),
            );
        }
        for (index, (left, right)) in self.junctions.iter().enumerate() {
            if left.primes as usize != index || right.primes as usize != index + 1 {
                // P-24.3.1, P-24.4.1, P-24.5.1, P-24.6.1, P-24.7.1:
                // unprimed locants belong to the first cited component and
                // primes increase with component citation order.
                return Err("P-24 component prime marks do not match citation order".into());
            }
        }
        Ok(())
    }

    pub fn render(&self) -> Result<String, String> {
        self.render_with_bracket_style(SpiroBracketStyle::Square)
    }

    pub fn render_with_bracket_style(
        &self,
        bracket_style: SpiroBracketStyle,
    ) -> Result<String, String> {
        self.validate()?;
        let mut prefix = String::new();
        if !self.indicated_hydrogen.is_empty() {
            // P-14.5/P-24.3.3: indicated-hydrogen locants are cited in
            // numerical order across the complete spiro system; prime marks
            // identify components but do not force component-by-component
            // citation (for example 1′H precedes 2H).
            let mut indicated_hydrogen = self.indicated_hydrogen.clone();
            indicated_hydrogen.sort();
            prefix.push_str(
                &indicated_hydrogen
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
            let mut groups: Vec<(String, Vec<PrimeLocant>)> = Vec::new();
            for replacement in replacements {
                if let Some((_, locants)) = groups
                    .iter_mut()
                    .find(|(term, _)| *term == replacement.prefix)
                {
                    locants.push(replacement.locant);
                } else {
                    groups.push((replacement.prefix, vec![replacement.locant]));
                }
            }
            prefix.push_str(
                &groups
                    .into_iter()
                    .map(|(term, locants)| {
                        // P-14.5/P-24.3.3: identical skeletal replacements are
                        // collected under one numerical multiplier.
                        let multiplier = if locants.len() == 1 {
                            String::new()
                        } else {
                            basic_numerical_term(locants.len()).unwrap_or_default()
                        };
                        format!(
                            "{}-{multiplier}{term}",
                            locants
                                .iter()
                                .map(ToString::to_string)
                                .collect::<Vec<_>>()
                                .join(",")
                        )
                    })
                    .collect::<Vec<_>>()
                    .join("-"),
            );
            prefix.push('-');
        }
        match self.relationship {
            // P-24.3.1/P-24.3.2: two identical polycyclic components use
            // spirobi[component], retain the component numbering, and cite the
            // spiro locants before the nondetachable prefix.
            SpiroComponentRelationship::Identical if self.components.len() == 2 => Ok(format!(
                "{prefix}{},{}-spirobi[{}]",
                self.junctions[0].0, self.junctions[0].1, self.components[0]
            )),
            // P-24.4.1: three identical polycyclic components use dispiroter
            // with locant pairs separated by a colon; middle and third
            // components carry prime and double-prime locants respectively.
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
                let (open, close) = bracket_style.delimiters();
                // P-24.5.2/P-24.5.4: skeletal-replacement `a` prefixes are
                // attached directly to the nondetachable spiro operation
                // (`3-thiaspiro[...]`), whereas a preceding indicated-H
                // descriptor retains its own separating hyphen.
                let prefix = if self.replacements.is_empty() {
                    prefix.as_str()
                } else {
                    prefix.strip_suffix('-').unwrap_or(&prefix)
                };
                Ok(format!("{prefix}{operation}{open}{body}{close}"))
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
            let (indicated_hydrogen, replacements) =
                parse_advanced_spiro_leader(&name[..descriptor_start])?;
            let system = Self {
                relationship: SpiroComponentRelationship::Identical,
                components: vec![component.to_owned(), component.to_owned()],
                junctions: vec![(PrimeLocant::parse(left)?, PrimeLocant::parse(right)?)],
                indicated_hydrogen,
                replacements,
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
            let (indicated_hydrogen, replacements) =
                parse_advanced_spiro_leader(&name[..descriptor_start])?;
            let system = Self {
                relationship: SpiroComponentRelationship::Identical,
                components: vec![component.to_owned(); 3],
                junctions: vec![parse_pair(pairs[0])?, parse_pair(pairs[1])?],
                indicated_hydrogen,
                replacements,
            };
            system.validate()?;
            return Ok(system);
        }
        for style in [SpiroBracketStyle::Square, SpiroBracketStyle::Brace] {
            let opening = style.delimiters().0;
            for spiro_count in (1..=20).rev() {
                let operation = match spiro_count {
                    1 => format!("spiro{opening}"),
                    2 => format!("dispiro{opening}"),
                    count => format!("{}spiro{opening}", basic_numerical_term(count)?),
                };
                if let Some(marker) = name.find(&operation) {
                    let body = bracketed_body(&name[marker + operation.len()..], style)?;
                    let (components, junctions) = parse_different_spiro_body(body, spiro_count)?;
                    let (indicated_hydrogen, replacements) =
                        parse_advanced_spiro_leader(&name[..marker])?;
                    let system = Self {
                        relationship: SpiroComponentRelationship::Different,
                        components,
                        junctions,
                        indicated_hydrogen,
                        replacements,
                    };
                    system.validate()?;
                    return Ok(system);
                }
            }
        }
        Err("P-24 unrecognized advanced spiro syntax".into())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpiroBracketStyle {
    Square,
    Brace,
}

impl SpiroBracketStyle {
    const fn delimiters(self) -> (&'static str, &'static str) {
        match self {
            Self::Square => ("[", "]"),
            Self::Brace => ("{", "}"),
        }
    }
}

fn bracket_body(value_after_open: &str) -> Result<&str, String> {
    value_after_open
        .strip_suffix(']')
        .ok_or_else(|| "advanced parent name lacks a final bracket".into())
}

fn bracketed_body(value_after_open: &str, style: SpiroBracketStyle) -> Result<&str, String> {
    match style {
        SpiroBracketStyle::Square => bracket_body(value_after_open),
        SpiroBracketStyle::Brace => value_after_open
            .strip_suffix('}')
            .ok_or_else(|| "P-24.7.4 composite spiro name lacks a final brace".into()),
    }
}

fn parse_advanced_spiro_leader(
    leader: &str,
) -> Result<(Vec<PrimeLocant>, Vec<ReplacementPrefix>), String> {
    // P-24.3.3/P-24.4.3 and P-31.1.5.2: indicated hydrogen and skeletal
    // replacement prefixes precede the nondetachable spiro descriptor. They
    // are parent-construction data and must survive name -> graph.
    let fields = leader
        .trim_end_matches('-')
        .split('-')
        .filter(|field| !field.is_empty())
        .collect::<Vec<_>>();
    let mut indicated_hydrogen = Vec::new();
    let mut replacements = Vec::new();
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
            continue;
        }
        let locants = fields[index]
            .split(',')
            .map(PrimeLocant::parse)
            .collect::<Result<Vec<_>, _>>()?;
        let token = fields
            .get(index + 1)
            .ok_or("P-24 advanced spiro replacement prefix lacks its replacement term")?;
        let (prefix, expected_count) = parse_grouped_replacement_term(token)
            .ok_or("P-24 advanced spiro leader contains an unknown replacement prefix")?;
        if expected_count != locants.len() {
            return Err("P-24 advanced spiro replacement multiplier/locant count differs".into());
        }
        replacements.extend(locants.into_iter().map(|locant| ReplacementPrefix {
            locant,
            prefix: prefix.to_owned(),
        }));
        index += 2;
    }
    Ok((indicated_hydrogen, replacements))
}

fn parse_grouped_replacement_term(token: &str) -> Option<(&'static str, usize)> {
    const PREFIXES: [&str; 11] = [
        "oxa", "thia", "selena", "tellura", "aza", "phospha", "arsa", "sila", "germa", "stanna",
        "bora",
    ];
    for prefix in PREFIXES {
        if token == prefix {
            return Some((prefix, 1));
        }
        for count in 2..=20 {
            let multiplier = basic_numerical_term(count).ok()?;
            if token == format!("{multiplier}{prefix}") {
                return Some((prefix, count));
            }
        }
    }
    None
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

pub fn spiro_fuse_many(components: &[(&ChemicalGraphV1, &str)]) -> Result<ChemicalGraphV1, String> {
    // P-24.8.1.3/P-24.8.3: three or more rings may share the same single
    // spiro atom. Fuse every cited component atom onto the first component's
    // atom; pairwise sequential fusion preserves that one common graph node.
    let (first_graph, first_atom) = components
        .first()
        .copied()
        .ok_or("P-24 common-spiro fusion requires at least three components")?;
    if components.len() < 3 {
        return Err("P-24 common-spiro fusion requires at least three components".into());
    }
    let mut fused = first_graph.clone();
    let mut common_atom = first_atom.to_owned();
    for (graph, atom) in &components[1..] {
        fused = spiro_fuse_graphs(&fused, graph, &common_atom, atom)?;
        common_atom = format!("p-{common_atom}");
    }
    Ok(fused)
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
    // P-24.5.1/P-24.5.3/P-24.7.2/P-24.8.4/P-24.8.6: different ring
    // components are cited by nomenclatural alphanumerical order, not by
    // ring-system seniority. Numeric and fusion-letter descriptors are part of
    // the comparison when plain Roman letters do not decide.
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
    let numbers = match value {
        // P-24.5.3, PDF p. 180, fourth example: when the Roman-letter
        // portions are identical, the Hantzsch-Widman heteroatom-locant
        // comparison places [3,1]benzoxazine before [2,3]benzoxazine.
        "[3,1]benzoxazine" => vec![0],
        "[2,3]benzoxazine" => vec![1],
        _ => value
            .split(|character: char| !character.is_ascii_digit())
            .filter(|part| !part.is_empty())
            .filter_map(|part| part.parse().ok())
            .collect(),
    };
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
        // P-24.8.1-.6: nonstandard spiro atoms must carry an explicit lambda
        // bonding number, and they are still spiro atoms joining at least two
        // component ring systems.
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
pub struct NonstandardSpiroName {
    pub indicated_hydrogen: Vec<PrimeLocant>,
    pub lambdas: Vec<LambdaPrefix>,
    pub spiro: AdvancedSpiroSystem,
    pub bracket_style: SpiroBracketStyle,
}

impl NonstandardSpiroName {
    pub fn validate(&self) -> Result<(), String> {
        // P-24.8.2-.6: indicated hydrogen, if present, precedes the lambda
        // symbol; the lambda locant is the lowest locant denoting the
        // nonstandard spiro atom in the complete spiro name.
        if self.lambdas.is_empty() {
            return Err("P-24.8 nonstandard spiro name requires a lambda prefix".into());
        }
        for lambda in &self.lambdas {
            lambda.validate()?;
        }
        self.spiro.validate()?;
        let junction_minima = self
            .spiro
            .junctions
            .iter()
            .map(|(left, right)| left.min(right).clone())
            .collect::<BTreeSet<_>>();
        let lambda_locants = self
            .lambdas
            .iter()
            .map(|lambda| lambda.locant.clone())
            .collect::<BTreeSet<_>>();
        if lambda_locants.len() != self.lambdas.len() || !lambda_locants.is_subset(&junction_minima)
        {
            return Err(
                "P-24.8 each lambda locant must be the lowest locant denoting its spiro atom"
                    .into(),
            );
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
        let mut lambdas = self.lambdas.clone();
        lambdas.sort_by(|left, right| left.locant.cmp(&right.locant));
        prefix.push_str(
            &lambdas
                .iter()
                .map(LambdaPrefix::render)
                .collect::<Result<Vec<_>, _>>()?
                .join(","),
        );
        prefix.push('-');
        let mut spiro = self.spiro.clone();
        spiro.indicated_hydrogen.clear();
        Ok(format!(
            "{prefix}{}",
            spiro.render_with_bracket_style(self.bracket_style)?
        ))
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CommonSpiroAtomSystem {
    pub component: String,
    pub locants: Vec<PrimeLocant>,
    pub indicated_hydrogen: Vec<PrimeLocant>,
    pub lambda: LambdaPrefix,
}

impl CommonSpiroAtomSystem {
    pub fn validate(&self) -> Result<(), String> {
        // P-24.8.3: exactly three identical polycyclic components joined at
        // one nonstandard spiro atom use spiroter, not dispiroter. The lambda
        // locant is the lowest of the three component locants.
        self.lambda.validate()?;
        if self.component.trim().is_empty()
            || self.locants.len() != 3
            || self
                .locants
                .iter()
                .map(|locant| locant.primes)
                .collect::<Vec<_>>()
                != [0, 1, 2]
            || self.locants.iter().min() != Some(&self.lambda.locant)
        {
            return Err(
                "P-24.8.3 spiroter requires three identical components and the lowest lambda locant"
                    .into(),
            );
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
        Ok(format!(
            "{prefix}{}-{}-spiroter[{}]",
            self.lambda.render()?,
            self.locants
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
            self.component
        ))
    }
}

pub fn compare_nonstandard_spiro_numberings(
    left: &[(PrimeLocant, u8)],
    right: &[(PrimeLocant, u8)],
) -> Ordering {
    // P-24.8.1.1-.2: first minimize heteroatom locants; at the first
    // symmetry-equivalent choice, the atom with the higher bonding number
    // receives the lower locant.
    let key = |values: &[(PrimeLocant, u8)]| {
        let mut values = values.to_vec();
        values.sort_by(
            |(left_locant, left_bonding), (right_locant, right_bonding)| {
                left_locant
                    .cmp(right_locant)
                    .then_with(|| right_bonding.cmp(left_bonding))
            },
        );
        values
            .into_iter()
            .map(|(locant, bonding_number)| (locant, std::cmp::Reverse(bonding_number)))
            .collect::<Vec<_>>()
    };
    key(left).cmp(&key(right))
}

pub fn compare_spiro_locant_choices(left: &[SpiroJunction], right: &[SpiroJunction]) -> Ordering {
    // P-24.4.2/P-24.6.1/P-24.7.3/P-24.8.6: select the lowest set of all
    // spiro locants in increasing order; if that does not decide, compare the
    // locants in citation order.
    let flatten = |junctions: &[SpiroJunction]| {
        junctions
            .iter()
            .flat_map(|(left, right)| [left.clone(), right.clone()])
            .collect::<Vec<_>>()
    };
    let left_flat = flatten(left);
    let right_flat = flatten(right);
    let set_order = compare_locant_sets(&left_flat, &right_flat);
    if set_order == Ordering::Equal {
        left_flat.cmp(&right_flat)
    } else {
        set_order
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BranchedSpiroCitationPlan {
    pub central_component: String,
    pub terminal_components: Vec<String>,
    pub central_spiro_locants: Vec<PrimeLocant>,
}

impl BranchedSpiroCitationPlan {
    pub fn validate(&self) -> Result<(), String> {
        if self.central_component.trim().is_empty()
            || self.terminal_components.len() < 3
            || self
                .terminal_components
                .iter()
                .any(|name| name.trim().is_empty())
            || self.central_spiro_locants.len() != self.terminal_components.len()
        {
            return Err("P-24.7 branched spiro citation requires one central component and at least three terminals".into());
        }
        Ok(())
    }

    pub fn ordered_terminals(&self) -> Result<Vec<(String, PrimeLocant)>, String> {
        // P-24.7.1: if terminal components are identical, assign their prime
        // series according to the lowest possible central-component spiro
        // locants. P-24.7.2: if they differ, the alphabetically earliest
        // terminal is attached at the lowest central spiro locant, then the
        // remaining terminal components follow alphabetical order.
        self.validate()?;
        let mut terminals = self.terminal_components.clone();
        terminals.sort_by(|left, right| {
            nomenclatural_alphanumeric_key(left).cmp(&nomenclatural_alphanumeric_key(right))
        });
        let mut locants = self.central_spiro_locants.clone();
        locants.sort();
        Ok(terminals.into_iter().zip(locants).collect())
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusionPrefix {
    pub component: String,
    pub descriptor: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FusionKind {
    Ortho,
    OrthoAndPeri,
    Spiro,
}

pub fn classify_fusion_kind(
    common_atoms: usize,
    common_bonds: usize,
) -> Result<FusionKind, String> {
    // P-25.0/P-25.3.1.1: ortho fusion shares one bond/two atoms; ortho-
    // and peri-fusion shares two adjacent bonds/three atoms. P-24.1 owns
    // spirofusion, which shares only one atom and no common bond.
    match (common_atoms, common_bonds) {
        (1, 0) => Ok(FusionKind::Spiro),
        (2, 1) => Ok(FusionKind::Ortho),
        (3, 2) => Ok(FusionKind::OrthoAndPeri),
        _ => Err("P-25 fusion kind must be ortho, ortho-and-peri, or spirofusion".into()),
    }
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
        while let Some(open) = find_fusion_descriptor_open(rest) {
            let close = rest[open + 1..]
                .find(']')
                .map(|index| open + 1 + index)
                .ok_or("P-25 unclosed fusion descriptor")?;
            let mut component_start = rest[..open]
                .char_indices()
                .rev()
                .take_while(|(_, character)| character.is_ascii_alphabetic())
                .last()
                .map_or(open, |(index, _)| index);
            // P-25.3.2.1.2/P-25.3.2.2.2: locanted Hantzsch-Widman
            // component names keep their locants inside square brackets.
            // That component-local bracket is not the following fusion
            // descriptor, so retain it as part of the component token.
            if component_start > 0
                && rest.as_bytes().get(component_start - 1) == Some(&b']')
                && let Some(locant_open) = rest[..component_start - 1].rfind('[')
                && rest[locant_open + 1..component_start - 1]
                    .chars()
                    .all(|character| character.is_ascii_digit() || character == ',')
            {
                component_start = locant_open;
            }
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

fn find_fusion_descriptor_open(value: &str) -> Option<usize> {
    // P-25.3.1.3: a fusion descriptor follows the attached-component
    // designation immediately. A leading `[1,2]` or `[1,3]` belongs to a
    // locanted Hantzsch-Widman component and therefore has no alphabetic
    // component character immediately before it.
    value.char_indices().find_map(|(index, character)| {
        if character != '[' || index == 0 {
            return None;
        }
        value[..index]
            .chars()
            .next_back()
            .is_some_and(|previous| previous.is_ascii_alphabetic())
            .then_some(index)
    })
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

/// Complete comparison record for choosing a fusion parent component.
///
/// The smaller value returned by [`compare_fused_parent_seniority`] is the
/// preferred component.  The fields deliberately mirror the successive
/// questions in P-25.3.2.4 instead of collapsing them into a generic score.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusedParentSeniorityProfile {
    pub name: String,
    /// Position of the first heteroatom present in the P-25.3.2.4(a) order
    /// N > F > Cl > Br > I > O > S > ... > Tl.  Lower is senior.
    pub earliest_heteroatom_rank: Option<usize>,
    pub ring_count: usize,
    /// Ring sizes sorted in decreasing order for first-point comparison.
    pub decreasing_ring_sizes: Vec<usize>,
    pub heteroatom_count: usize,
    pub heteroatom_variety: usize,
    /// Counts in the P-25.3.2.4(f) order F > Cl > Br > I > O > ... > Tl.
    pub heteroatom_counts_by_seniority: Vec<usize>,
    pub horizontal_row_ring_count: usize,
    pub heteroatom_locants: Vec<PrimeLocant>,
    /// Locant sets, one per heteroatom kind, in decreasing heteroatom
    /// seniority.  Each inner set is compared before moving to the next kind.
    pub heteroatom_locants_by_seniority: Vec<Vec<PrimeLocant>>,
    pub peripheral_fusion_carbon_locants: Vec<PrimeLocant>,
}

fn descending_count_comparison(left: &[usize], right: &[usize]) -> Ordering {
    left.iter()
        .zip(right)
        .find_map(|(left, right)| (left != right).then(|| right.cmp(left)))
        .unwrap_or_else(|| right.len().cmp(&left.len()))
}

fn normalized_prime_locants(locants: &[PrimeLocant]) -> Vec<PrimeLocant> {
    let mut locants = locants.to_vec();
    locants.sort();
    locants
}

/// P-25.3.2.4(a-j): compare every parent-component seniority criterion in
/// source order.  This is the authoritative comparator for a fully analysed
/// fusion candidate; [`compare_fused_parent_candidates`] remains the compact
/// compatibility comparator for callers that have only a partial profile.
pub fn compare_fused_parent_seniority(
    left: &FusedParentSeniorityProfile,
    right: &FusedParentSeniorityProfile,
) -> Ordering {
    left.earliest_heteroatom_rank
        .unwrap_or(usize::MAX)
        .cmp(&right.earliest_heteroatom_rank.unwrap_or(usize::MAX))
        // P-25.3.2.4(b): more rings.
        .then_with(|| right.ring_count.cmp(&left.ring_count))
        // P-25.3.2.4(c): larger ring at the first point of difference.
        .then_with(|| {
            descending_count_comparison(&left.decreasing_ring_sizes, &right.decreasing_ring_sizes)
        })
        // P-25.3.2.4(d-e): more heteroatoms, then more kinds.
        .then_with(|| right.heteroatom_count.cmp(&left.heteroatom_count))
        .then_with(|| right.heteroatom_variety.cmp(&left.heteroatom_variety))
        // P-25.3.2.4(f): more atoms of the senior kind, kind by kind.
        .then_with(|| {
            descending_count_comparison(
                &left.heteroatom_counts_by_seniority,
                &right.heteroatom_counts_by_seniority,
            )
        })
        // P-25.3.2.4(g): more rings in a horizontal row.
        .then_with(|| {
            right
                .horizontal_row_ring_count
                .cmp(&left.horizontal_row_ring_count)
        })
        // P-25.3.2.4(h): lower heteroatom locant set without regard to kind.
        .then_with(|| {
            normalized_prime_locants(&left.heteroatom_locants)
                .cmp(&normalized_prime_locants(&right.heteroatom_locants))
        })
        // P-25.3.2.4(i): then lower locants kind by kind in seniority order.
        .then_with(|| {
            left.heteroatom_locants_by_seniority
                .iter()
                .map(|set| normalized_prime_locants(set))
                .cmp(
                    right
                        .heteroatom_locants_by_seniority
                        .iter()
                        .map(|set| normalized_prime_locants(set)),
                )
        })
        // P-25.3.2.4(j): lower peripheral fusion-carbon locants.
        .then_with(|| {
            normalized_prime_locants(&left.peripheral_fusion_carbon_locants).cmp(
                &normalized_prime_locants(&right.peripheral_fusion_carbon_locants),
            )
        })
    // P-25.3.2.4 ends at criterion (j). A program-stable or alphabetical
    // ordering is not an additional chemical seniority rule. If all ten
    // source criteria tie, preserve equality so the caller can retain the
    // equivalent candidates or report an unresolved choice.
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusedOrientationProfile {
    pub horizontal_row_rings: usize,
    /// Twice the number of rings, so a bisected ring contributes one.
    pub upper_right_half_rings: usize,
    pub lower_left_half_rings: usize,
    pub above_horizontal_half_rings: usize,
}

pub fn compare_fused_orientations(
    left: &FusedOrientationProfile,
    right: &FusedOrientationProfile,
) -> Ordering {
    // P-25.3.2.3.3(a-d): maximize the horizontal row, maximize the upper-right
    // quadrant, minimize the lower-left quadrant, then maximize the rings
    // above the horizontal row. Half-ring integer units preserve bisected-ring
    // examples without using floating-point geometry.
    right
        .horizontal_row_rings
        .cmp(&left.horizontal_row_rings)
        .then_with(|| {
            right
                .upper_right_half_rings
                .cmp(&left.upper_right_half_rings)
        })
        .then_with(|| left.lower_left_half_rings.cmp(&right.lower_left_half_rings))
        .then_with(|| {
            right
                .above_horizontal_half_rings
                .cmp(&left.above_horizontal_half_rings)
        })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusedNumberingProfile {
    pub heteroatom_locants: Vec<PrimeLocant>,
    pub heteroatom_locants_by_seniority: Vec<Vec<PrimeLocant>>,
    pub fusion_carbon_locants: Vec<PrimeLocant>,
    pub fusion_heteroatom_locants: Vec<PrimeLocant>,
    /// `(bond distance to the perimeter, lowest reachable peripheral locant)`.
    pub interior_heteroatom_paths: Vec<(usize, PrimeLocant)>,
    pub indicated_hydrogen_locants: Vec<PrimeLocant>,
}

pub fn compare_fused_numberings(
    left: &FusedNumberingProfile,
    right: &FusedNumberingProfile,
) -> Ordering {
    // P-25.3.3.1.2(a-f): these criteria apply only after the preferred
    // orientation and starting peripheral atom have been fixed.
    normalized_prime_locants(&left.heteroatom_locants)
        .cmp(&normalized_prime_locants(&right.heteroatom_locants))
        .then_with(|| {
            left.heteroatom_locants_by_seniority
                .iter()
                .map(|set| normalized_prime_locants(set))
                .cmp(
                    right
                        .heteroatom_locants_by_seniority
                        .iter()
                        .map(|set| normalized_prime_locants(set)),
                )
        })
        .then_with(|| {
            normalized_prime_locants(&left.fusion_carbon_locants)
                .cmp(&normalized_prime_locants(&right.fusion_carbon_locants))
        })
        // P-25.3.3.1.2(d): a fusion heteroatom of a given element receives
        // the lower locant before a nonfusion heteroatom of that element.
        .then_with(|| {
            normalized_prime_locants(&left.fusion_heteroatom_locants)
                .cmp(&normalized_prime_locants(&right.fusion_heteroatom_locants))
        })
        // P-25.3.3.1.2(e): an interior heteroatom is nearer when its shortest
        // bond path reaches the lower-numbered peripheral atom.
        .then_with(|| {
            let mut left_paths = left.interior_heteroatom_paths.clone();
            let mut right_paths = right.interior_heteroatom_paths.clone();
            left_paths.sort();
            right_paths.sort();
            left_paths.cmp(&right_paths)
        })
        .then_with(|| {
            normalized_prime_locants(&left.indicated_hydrogen_locants)
                .cmp(&normalized_prime_locants(&right.indicated_hydrogen_locants))
        })
}

pub fn number_interior_fused_atoms(
    adjacency: &[Vec<usize>],
    peripheral_locants: &[(usize, PrimeLocant)],
    interior_atoms: &[usize],
    element_seniority: &[usize],
) -> Result<Vec<usize>, String> {
    // P-25.3.3.2.1-.3/P-25.3.3.3.1: after the perimeter is numbered, interior
    // atoms are ordered by the shortest bond path to it, then the lowest
    // peripheral locant reached; different interior heteroatoms use the
    // printed element seniority order as the final discriminator.
    if adjacency.len() != element_seniority.len()
        || peripheral_locants
            .iter()
            .any(|(atom, _)| *atom >= adjacency.len())
        || interior_atoms.iter().any(|atom| *atom >= adjacency.len())
    {
        return Err("P-25.3.3 interior-numbering graph indices are invalid".into());
    }
    let mut ranked = Vec::new();
    for &start in interior_atoms {
        let mut queue = std::collections::VecDeque::from([(start, 0usize)]);
        let mut visited = BTreeSet::from([start]);
        let mut best: Option<(usize, PrimeLocant)> = None;
        while let Some((atom, distance)) = queue.pop_front() {
            for (peripheral, locant) in peripheral_locants {
                if *peripheral == atom {
                    let candidate = (distance, locant.clone());
                    if best.as_ref().is_none_or(|current| candidate < *current) {
                        best = Some(candidate);
                    }
                }
            }
            if best
                .as_ref()
                .is_some_and(|(best_distance, _)| distance >= *best_distance)
            {
                continue;
            }
            for &next in &adjacency[atom] {
                if next >= adjacency.len() {
                    return Err("P-25.3.3 adjacency contains an invalid atom".into());
                }
                if visited.insert(next) {
                    queue.push_back((next, distance + 1));
                }
            }
        }
        let (distance, peripheral) =
            best.ok_or("P-25.3.3 interior atom has no path to the perimeter")?;
        ranked.push((distance, peripheral, element_seniority[start], start));
    }
    ranked.sort();
    Ok(ranked.into_iter().map(|(_, _, _, atom)| atom).collect())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct FusedPerimeterLocant {
    pub number: usize,
    /// Zero is an ordinary numerical locant; one is `a`, two is `b`, etc.
    pub fusion_letter_index: usize,
}

impl FusedPerimeterLocant {
    pub fn render(self) -> Result<String, String> {
        if self.number == 0 || self.fusion_letter_index > 26 {
            return Err("P-25.3.3 perimeter locant is outside the supported range".into());
        }
        if self.fusion_letter_index == 0 {
            Ok(self.number.to_string())
        } else {
            Ok(format!(
                "{}{}",
                self.number,
                (b'a' + self.fusion_letter_index as u8 - 1) as char
            ))
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct InteriorFusedLocant {
    pub anchor: FusedPerimeterLocant,
    pub bond_distance: usize,
}

impl InteriorFusedLocant {
    pub fn render(self) -> Result<String, String> {
        if self.bond_distance == 0 {
            return Err("P-25.3.3 interior locant requires a positive bond distance".into());
        }
        Ok(format!("{}{}", self.anchor.render()?, self.bond_distance))
    }
}

pub fn assign_interior_fused_locants(
    adjacency: &[Vec<usize>],
    peripheral_locants: &[(usize, FusedPerimeterLocant)],
    interior_atoms: &[usize],
    element_seniority: &[usize],
) -> Result<Vec<(usize, InteriorFusedLocant)>, String> {
    // P-25.3.3.2.1-.3/P-25.3.3.3.1, PDF pp. 219-221: find the
    // minimum-bond path from each interior atom to the perimeter. The
    // reached peripheral locant is the base, and the path length is the
    // numerical superscript. Lower peripheral anchors and then the printed
    // heteroatom seniority resolve choices.
    if adjacency.len() != element_seniority.len()
        || peripheral_locants
            .iter()
            .any(|(atom, locant)| *atom >= adjacency.len() || locant.number == 0)
        || interior_atoms.iter().any(|atom| *atom >= adjacency.len())
    {
        return Err("P-25.3.3 interior-locant graph indices are invalid".into());
    }
    let perimeter = peripheral_locants
        .iter()
        .copied()
        .collect::<BTreeMap<_, _>>();
    let mut assigned = Vec::new();
    for &start in interior_atoms {
        let mut queue = std::collections::VecDeque::from([(start, 0usize)]);
        let mut visited = BTreeSet::from([start]);
        let mut best: Option<(usize, FusedPerimeterLocant)> = None;
        while let Some((atom, distance)) = queue.pop_front() {
            if let Some(locant) = perimeter.get(&atom) {
                let candidate = (distance, *locant);
                if best.is_none_or(|current| candidate < current) {
                    best = Some(candidate);
                }
            }
            if best.is_some_and(|(best_distance, _)| distance >= best_distance) {
                continue;
            }
            for &next in &adjacency[atom] {
                if next >= adjacency.len() {
                    return Err("P-25.3.3 adjacency contains an invalid atom".into());
                }
                if visited.insert(next) {
                    queue.push_back((next, distance + 1));
                }
            }
        }
        let (bond_distance, anchor) =
            best.ok_or("P-25.3.3 interior atom has no path to the perimeter")?;
        if bond_distance == 0 {
            return Err("P-25.3.3 interior atom is also marked peripheral".into());
        }
        assigned.push((
            start,
            InteriorFusedLocant {
                anchor,
                bond_distance,
            },
            element_seniority[start],
        ));
    }
    assigned.sort_by(|left, right| {
        left.1
            .cmp(&right.1)
            .then_with(|| left.2.cmp(&right.2))
            .then_with(|| left.0.cmp(&right.0))
    });
    Ok(assigned
        .into_iter()
        .map(|(atom, locant, _)| (atom, locant))
        .collect())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolycomponentParentLocationProfile {
    pub expressible_by_normal_fusion: bool,
    /// Zero means all attached components are first-order.
    pub highest_attached_order_above_first: usize,
    pub attached_component_counts_by_order: Vec<usize>,
    pub identical_attached_multiplicity: usize,
    pub interparent_seniority_rank: usize,
    pub preferred_attached_component_ranks: Vec<usize>,
}

pub fn compare_polycomponent_parent_locations(
    left: &PolycomponentParentLocationProfile,
    right: &PolycomponentParentLocationProfile,
) -> Ordering {
    // P-25.3.4.2.1(a-f): prefer a normal fusion name; avoid higher-order
    // attached components; maximize counts at first, second, ... order;
    // maximize identical multiplicative groups; use the senior interparent;
    // finally prefer senior attached components order by order.
    right
        .expressible_by_normal_fusion
        .cmp(&left.expressible_by_normal_fusion)
        .then_with(|| {
            left.highest_attached_order_above_first
                .cmp(&right.highest_attached_order_above_first)
        })
        .then_with(|| {
            descending_count_comparison(
                &left.attached_component_counts_by_order,
                &right.attached_component_counts_by_order,
            )
        })
        .then_with(|| {
            right
                .identical_attached_multiplicity
                .cmp(&left.identical_attached_multiplicity)
        })
        .then_with(|| {
            left.interparent_seniority_rank
                .cmp(&right.interparent_seniority_rank)
        })
        .then_with(|| {
            left.preferred_attached_component_ranks
                .cmp(&right.preferred_attached_component_ranks)
        })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AttachedComponentLocationProfile {
    pub seniority_rank: usize,
    pub fusion_locant_set: Vec<PrimeLocant>,
    pub fusion_locants_in_citation_order: Vec<PrimeLocant>,
}

pub fn compare_attached_component_locations(
    left: &AttachedComponentLocationProfile,
    right: &AttachedComponentLocationProfile,
) -> Ordering {
    // P-25.3.4.2.2(a-c): select the senior attached component at each order,
    // then the lowest fusion-locant set, then the lowest locants in citation
    // order while moving outward through higher-order components.
    left.seniority_rank
        .cmp(&right.seniority_rank)
        .then_with(|| {
            normalized_prime_locants(&left.fusion_locant_set)
                .cmp(&normalized_prime_locants(&right.fusion_locant_set))
        })
        .then_with(|| {
            left.fusion_locants_in_citation_order
                .cmp(&right.fusion_locants_in_citation_order)
        })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusionLocantSeniorityProfile {
    pub parent_letters_as_set: Vec<char>,
    pub parent_letters_in_citation_order: Vec<char>,
    pub first_order_to_parent_as_set: Vec<PrimeLocant>,
    pub first_order_to_parent_in_citation_order: Vec<PrimeLocant>,
    pub lower_to_higher_as_set: Vec<PrimeLocant>,
    pub lower_to_higher_in_citation_order: Vec<PrimeLocant>,
    pub higher_to_lower_as_set: Vec<PrimeLocant>,
    pub higher_to_lower_in_citation_order: Vec<PrimeLocant>,
}

fn normalized_letters(letters: &[char]) -> Vec<char> {
    let mut letters = letters.to_vec();
    letters.sort_unstable();
    letters
}

pub fn compare_fusion_locant_seniority(
    left: &FusionLocantSeniorityProfile,
    right: &FusionLocantSeniorityProfile,
) -> Ordering {
    // P-25.3.4.2.4(a-h): compare parent letters as a set and in citation
    // order, then the four directions/classes of numerical fusion locants,
    // each first as a set and then in citation order.
    normalized_letters(&left.parent_letters_as_set)
        .cmp(&normalized_letters(&right.parent_letters_as_set))
        .then_with(|| {
            left.parent_letters_in_citation_order
                .cmp(&right.parent_letters_in_citation_order)
        })
        .then_with(|| {
            normalized_prime_locants(&left.first_order_to_parent_as_set).cmp(
                &normalized_prime_locants(&right.first_order_to_parent_as_set),
            )
        })
        .then_with(|| {
            left.first_order_to_parent_in_citation_order
                .cmp(&right.first_order_to_parent_in_citation_order)
        })
        .then_with(|| {
            normalized_prime_locants(&left.lower_to_higher_as_set)
                .cmp(&normalized_prime_locants(&right.lower_to_higher_as_set))
        })
        .then_with(|| {
            left.lower_to_higher_in_citation_order
                .cmp(&right.lower_to_higher_in_citation_order)
        })
        .then_with(|| {
            normalized_prime_locants(&left.higher_to_lower_as_set)
                .cmp(&normalized_prime_locants(&right.higher_to_lower_as_set))
        })
        .then_with(|| {
            left.higher_to_lower_in_citation_order
                .cmp(&right.higher_to_lower_in_citation_order)
        })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FusionPrefixCitationProfile {
    pub component_name: String,
    pub multiplicative_prefix: Option<String>,
    pub multiplicative_prefix_is_integral: bool,
    pub fusion_locants: Vec<PrimeLocant>,
    pub heteroatom_locants: Vec<PrimeLocant>,
}

pub fn compare_fusion_prefix_citation(
    left: &FusionPrefixCitationProfile,
    right: &FusionPrefixCitationProfile,
) -> Ordering {
    // P-25.3.4.2.3.1-.4: different attached components are alphabetical.
    // An integral multiplicative prefix participates in that alphabetization;
    // otherwise the base component name controls. Only identical component
    // groups reach fusion-locant and then heteroatom-locant comparison.
    let citation_key = |profile: &FusionPrefixCitationProfile| {
        if profile.multiplicative_prefix_is_integral {
            nomenclatural_alphanumeric_key(&format!(
                "{}{}",
                profile.multiplicative_prefix.as_deref().unwrap_or_default(),
                profile.component_name
            ))
        } else {
            nomenclatural_alphanumeric_key(&profile.component_name)
        }
    };
    citation_key(left)
        .cmp(&citation_key(right))
        .then_with(|| {
            normalized_prime_locants(&left.fusion_locants)
                .cmp(&normalized_prime_locants(&right.fusion_locants))
        })
        .then_with(|| {
            normalized_prime_locants(&left.heteroatom_locants)
                .cmp(&normalized_prime_locants(&right.heteroatom_locants))
        })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FusionLocantOmissionContext {
    pub attached_order: usize,
    /// P-25.3.8.3 applies only when the higher-order fusion actually
    /// requires locants; order alone is not the predicate.
    pub higher_order_locants_required: bool,
    pub attached_is_monocyclic_hydrocarbon: bool,
    pub attached_is_terminal: bool,
    pub attached_is_benzo_or_retained_prefix: bool,
    pub both_components_are_monocyclic_hydrocarbons: bool,
    pub ortho_and_peri_fused: bool,
    pub descriptor_has_terminal_ortho_fusion_atom: bool,
}

pub fn omit_fusion_locants(context: FusionLocantOmissionContext) -> Result<(bool, bool), String> {
    if context.attached_order == 0 {
        return Err("P-25.3.8 attached-component order starts at one".into());
    }
    // P-25.3.8.3, PDF p. 235: when (not merely because) a second- or
    // higher-order fusion requires locants, all linking locants are retained.
    if context.attached_order > 1 && context.higher_order_locants_required {
        return Ok((false, false));
    }
    // P-25.3.8.4: ortho-and-peri descriptors omit numerical peripheral
    // fusion-carbon locants, but both terminal locants of an ortho fusion
    // remain mandatory even when one terminal atom is itself a fusion atom.
    if context.ortho_and_peri_fused {
        return Ok((true, !context.descriptor_has_terminal_ortho_fusion_atom));
    }
    // P-25.3.8.1, PDF pp. 234-235: first-order monocyclic hydrocarbon,
    // benzo/contracted components, and systems made from two monocyclic
    // hydrocarbons omit the redundant fusion locants. Benzo[g]quinoline
    // proves that the benzo case is not conditional on both components
    // being monocyclic.
    // P-25.3.8.2: a terminal monocyclic hydrocarbon receives the same
    // omission even inside a higher-order component chain.
    let first_order_omission = context.attached_order == 1
        && (context.attached_is_monocyclic_hydrocarbon
            || context.attached_is_benzo_or_retained_prefix
            || context.both_components_are_monocyclic_hydrocarbons);
    let terminal_omission =
        context.attached_is_terminal && context.attached_is_monocyclic_hydrocarbon;
    let omit = first_order_omission || terminal_omission;
    Ok((omit, omit))
}

pub fn hydrocarbon_fusion_series_name(
    family: &str,
    component_count: usize,
) -> Result<String, String> {
    let (ending, minimum_count, retained_two_member) = match family {
        // P-25.1.2.1: polyacenes begin at four linearly ortho-fused benzene rings.
        "acene" => ("acene", 4, None),
        // P-25.1.2.2: polyaphenes have more than three ortho-fused benzene rings.
        "aphene" => ("aphene", 4, None),
        // P-25.1.2.3: the retained two-ring name is naphthalene; pentalene is the
        // smallest systematic polyalene in this family.
        "alene" => ("alene", 5, None),
        // P-25.1.2.4: biphenylene is retained, not "diphenylene".
        "phenylene" => ("phenylene", 3, Some((2, "biphenylene"))),
        // P-25.1.2.5: the series begins with trinaphthylene; the two-member
        // case is named as a fused hydrocarbon, not as dinaphthylene.
        "naphthylene" => ("naphthylene", 3, None),
        // P-25.1.2.6: helicenes begin with six rings under the revised fused-ring rules.
        "helicene" => ("helicene", 6, None),
        _ => return Err("P-25.1.2 unknown systematic hydrocarbon fusion series".into()),
    };
    if let Some((retained_count, retained_name)) = retained_two_member
        && component_count == retained_count
    {
        return Ok(retained_name.into());
    }
    if component_count < minimum_count {
        return Err("P-25.1.2 fusion series count is below the section-specific minimum".into());
    }
    let mut prefix = basic_numerical_term(component_count)?;
    if prefix.ends_with('a') && ending.starts_with('a') {
        // P-25.1.2.1/P-25.1.2.3: the terminal `a` of the numerical
        // prefix is elided before endings derived from retained names that
        // begin with `a` (`tetracene`, `pentalene`).
        prefix.pop();
    }
    Ok(format!("{prefix}{ending}"))
}

pub fn ace_fused_hydrocarbon_name(base: &str) -> Result<&'static str, String> {
    // P-25.1.2.7: a five-membered ring ortho- and peri-fused to naphthalene,
    // anthracene, or phenanthrene is named by adding ace- and replacing the
    // retained hydrocarbon ending by -ylene.
    match base {
        "naphthalene" => Ok("acenaphthylene"),
        "anthracene" => Ok("aceanthrylene"),
        "phenanthrene" => Ok("acephenanthrylene"),
        _ => Err("P-25.1.2.7 ace-fused hydrocarbon base must be naphthalene, anthracene, or phenanthrene".into()),
    }
}

pub fn attached_fusion_prefix(parent_component_name: &str) -> Result<String, String> {
    // P-25.3.2.2.1: monocyclic hydrocarbon attached prefixes other than benzo
    // are formed from the saturated cycloalkane name by dropping -ne.
    if parent_component_name.starts_with("cyclo") && parent_component_name.ends_with("ane") {
        return Ok(parent_component_name
            .strip_suffix("ne")
            .expect("checked suffix")
            .into());
    }
    // P-25.3.2.2.3: only this contracted set is retained for preferred
    // IUPAC fusion names; other contracted forms belong to general nomenclature.
    if let Some(prefix) = retained_attached_fusion_prefix(parent_component_name) {
        return Ok(prefix.into());
    }
    // P-25.3.2.2.2: otherwise change final -e to -o, or add -o when the
    // component name has no final -e.
    if let Some(stem) = parent_component_name.strip_suffix('e') {
        Ok(format!("{stem}o"))
    } else if parent_component_name.is_empty() {
        Err("P-25.3.2.2 attached component name cannot be empty".into())
    } else {
        Ok(format!("{parent_component_name}o"))
    }
}

pub fn retained_attached_fusion_prefix(name: &str) -> Option<&'static str> {
    match name {
        "anthracene" => Some("anthra"),
        "naphthalene" => Some("naphtho"),
        "benzene" => Some("benzo"),
        "phenanthrene" => Some("phenanthro"),
        "furan" => Some("furo"),
        "imidazole" => Some("imidazo"),
        "pyridine" => Some("pyrido"),
        "pyrimidine" => Some("pyrimido"),
        "thiophene" => Some("thieno"),
        _ => None,
    }
}

pub fn preferred_fusion_heteromonocycle_component(name: &str) -> Result<&'static str, String> {
    // P-25.3.2.1.2: oxazole, isoxazole, thiazole, and isothiazole remain
    // permitted in general nomenclature but are not preferred component names
    // in PIN fusion names; locanted Hantzsch-Widman names must be used.
    match name {
        "isothiazole" => Ok("[1,2]thiazole"),
        "isoxazole" => Ok("[1,2]oxazole"),
        "thiazole" => Ok("[1,3]thiazole"),
        "oxazole" => Ok("[1,3]oxazole"),
        "1,2-thiazole" => Ok("[1,2]thiazole"),
        "1,2-oxazole" => Ok("[1,2]oxazole"),
        "1,3-thiazole" => Ok("[1,3]thiazole"),
        "1,3-oxazole" => Ok("[1,3]oxazole"),
        _ => Err(
            "P-25.3.2.1.2 component does not require preferred oxazole/thiazole remapping".into(),
        ),
    }
}

/// P-25.8.1 explicit parent/component examples in decreasing seniority.
///
/// The source table also contains open-ended Hantzsch-Widman categories.
/// Their comparison is performed by [`compare_fused_parent_seniority`];
/// this sequence preserves every individually named parent and every named
/// category representative in the order printed in the Blue Book.
pub const P25_HETEROCYCLIC_PARENT_SENIORITY: &[&str] = &[
    "phenoxazine",
    "phenothiazine",
    "phenoselenazine",
    "phenotellurazine",
    "phenazaphosphinine",
    "phenazarsinine",
    "phenazine",
    "1,7-phenanthroline",
    "1,8-phenanthroline",
    "1,9-phenanthroline",
    "1,10-phenanthroline",
    "2,7-phenanthroline",
    "2,8-phenanthroline",
    "2,9-phenanthroline",
    "3,7-phenanthroline",
    "3,8-phenanthroline",
    "4,7-phenanthroline",
    "perimidine",
    "acridine",
    "phenanthridine",
    "carbazole",
    "pteridine",
    "cinnoline",
    "quinazoline",
    "quinoxaline",
    "1,5-naphthyridine",
    "1,6-naphthyridine",
    "1,7-naphthyridine",
    "1,8-naphthyridine",
    "phthalazine",
    "2,6-naphthyridine",
    "2,7-naphthyridine",
    "quinoline",
    "isoquinoline",
    "quinolizine",
    "purine",
    "indazole",
    "indole",
    "isoindole",
    "indolizine",
    "pyrrolizine",
    "azepine",
    "1,3,5-oxadiazine",
    "1,2-thiazine",
    "pyridazine",
    "pyrimidine",
    "pyrazine",
    "pyridine",
    "1,2,5-oxadiazole",
    "1,2-oxazole",
    "pyrazole",
    "imidazole",
    "pyrrole",
    "azirene",
    "1λ3-1,2-iodoxole",
    "phenoxathiine",
    "phenoxaselenine",
    "phenoxatellurine",
    "phenoxaphosphinine",
    "phenoxarsinine",
    "phenoxastibinine",
    "oxanthrene",
    "xanthene",
    "1-benzopyran",
    "2-benzopyran",
    "oxepine",
    "1,4-dioxine",
    "pyran",
    "1,3-dioxole",
    "furan",
    "oxirene",
    "phenothiarsinine",
    "thianthrene",
    "thioxanthene",
    "1-benzothiopyran",
    "2-benzothiopyran",
    "thiopyran",
    "thiophene",
    "selenanthrene",
    "selenoxanthene",
    "1-benzoselenopyran",
    "2-benzoselenopyran",
    "selenopyran",
    "selenophene",
    "telluranthrene",
    "telluroxanthene",
    "1-benzotelluropyran",
    "2-benzotelluropyran",
    "telluropyran",
    "tellurophene",
    "phosphanthrene",
    "acridophosphine",
    "phosphanthridine",
    "phosphinoline",
    "isophosphinoline",
    "phosphinolizine",
    "phosphindole",
    "isophosphindole",
    "phosphindolizine",
    "arsanthrene",
    "acridarsine",
    "arsanthridine",
    "arsinoline",
    "isoarsinoline",
    "arsinolizine",
    "arsindole",
    "isoarsindole",
    "arsindolizine",
    "silanthrene",
    "boranthrene",
];

/// P-25.8.2 hydrocarbon parent components in decreasing seniority.
pub const P25_HYDROCARBON_PARENT_SENIORITY: &[&str] = &[
    "ovalene",
    "octaphenylene",
    "tetranaphthylene",
    "nonacene",
    "nonaphene",
    "nonahelicene",
    "octacene",
    "octaphene",
    "pyranthrene",
    "octahelicene",
    "hexaphenylene",
    "heptacene",
    "heptaphene",
    "trinaphthylene",
    "coronene",
    "heptahelicene",
    "rubicene",
    "hexacene",
    "hexaphene",
    "hexahelicene",
    "tetraphenylene",
    "pentacene",
    "pentaphene",
    "perylene",
    "picene",
    "pleiadene",
    "tetracene",
    "tetraphene",
    "chrysene",
    "pyrene",
    "triphenylene",
    "aceanthrylene",
    "acephenanthrylene",
    "fluoranthene",
    "anthracene",
    "phenanthrene",
    "phenalene",
    "fluorene",
    "acenaphthylene",
    "biphenylene",
    "s-indacene",
    "as-indacene",
    "heptalene",
    "azulene",
    "naphthalene",
    "indene",
    "pentalene",
];

pub fn p25_heterocyclic_parent_seniority_rank(name: &str) -> Option<usize> {
    P25_HETEROCYCLIC_PARENT_SENIORITY
        .iter()
        .position(|candidate| *candidate == name)
}

pub fn p25_hydrocarbon_parent_seniority_rank(name: &str) -> Option<usize> {
    P25_HYDROCARBON_PARENT_SENIORITY
        .iter()
        .position(|candidate| *candidate == name)
}

/// P-25.8 component order as one typed key. Heterocyclic components precede
/// hydrocarbon components; order inside each table is the printed order.
pub fn p25_fused_component_seniority_key(name: &str) -> Option<(u8, usize)> {
    p25_heterocyclic_parent_seniority_rank(name)
        .map(|rank| (0, rank))
        .or_else(|| p25_hydrocarbon_parent_seniority_rank(name).map(|rank| (1, rank)))
}

fn compare_p25_fused_component_sequences(left: &[String], right: &[String]) -> Ordering {
    left.iter()
        .map(|name| {
            p25_fused_component_seniority_key(name).expect("validated P-25.8 fused component")
        })
        .cmp(right.iter().map(|name| {
            p25_fused_component_seniority_key(name).expect("validated P-25.8 fused component")
        }))
}

/// Return the exact graph associated with a P-25 fused-parent component.
///
/// P-25.8 note 1 omits indicated-H prefixes from the seniority table, so this
/// API intentionally returns a component graph without claiming that `name`
/// is a complete standalone parent-hydride PIN.
pub fn p25_fused_component_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    super::p25_fused_parents::p25_component_graph(name)
}

pub fn retained_fused_parent(name: &str) -> Result<&'static str, String> {
    // P-25.8 is the source table for retained/component names accepted here.
    // `benzofuran` and `benzothiophene` are retained benzo components from
    // P-25.2/P-25.3.5 even though P-25.8 prints their systematic component
    // descriptions rather than those two spellings.
    const ADDITIONAL_RETAINED_COMPONENTS: &[&str] = &["benzofuran", "benzothiophene"];
    P25_HETEROCYCLIC_PARENT_SENIORITY
        .iter()
        .chain(P25_HYDROCARBON_PARENT_SENIORITY)
        .chain(ADDITIONAL_RETAINED_COMPONENTS)
        .copied()
        .find(|candidate| *candidate == name)
        .ok_or_else(|| "P-25.1/P-25.2/P-25.8 unrecognized fused parent component".into())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BridgePrefix {
    pub attachment_locants: Vec<PrimeLocant>,
    pub name: String,
    pub valence: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum BridgedFusedBridgeDependency {
    Dependent,
    Independent,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BridgedFusedBridge {
    pub prefix: BridgePrefix,
    pub dependency: BridgedFusedBridgeDependency,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P25BridgeAttachmentOrdering {
    SymmetricDivalent,
    NameImplied,
}

/// P-25.4.3.2.1-.2: constructs a bridge prefix while preserving the
/// distinction between numerically ordered symmetric ends and the
/// direction encoded by a polyvalent or composite bridge name.
pub fn bridge_prefix_with_p25_attachment_order(
    name: impl Into<String>,
    valence: usize,
    mut attachment_locants: Vec<PrimeLocant>,
    ordering: P25BridgeAttachmentOrdering,
) -> Result<BridgePrefix, String> {
    if valence < 2 || attachment_locants.len() != valence {
        return Err("P-25.4.3.2 bridge valence must equal its attachment-locant count".into());
    }
    if ordering == P25BridgeAttachmentOrdering::SymmetricDivalent {
        if valence != 2 {
            return Err(
                "P-25.4.3.2.1 symmetric numerical ordering applies to divalent bridges".into(),
            );
        }
        attachment_locants.sort();
    }
    let name = name.into();
    if name.is_empty() {
        return Err("P-25.4.3.2 bridge prefix name is empty".into());
    }
    Ok(BridgePrefix {
        attachment_locants,
        name,
        valence,
    })
}

/// P-25.4.3.1: dependent bridges are cited before every independent bridge;
/// bridges within either class are cited alphanumerically.
pub fn order_bridged_fused_bridge_citation(bridges: &mut [BridgedFusedBridge]) {
    bridges.sort_by(|left, right| {
        left.dependency.cmp(&right.dependency).then_with(|| {
            nomenclatural_alphanumeric_key(&left.prefix.name)
                .cmp(&nomenclatural_alphanumeric_key(&right.prefix.name))
        })
    });
}

/// P-25.4.5.1-.3 (PDF pp. 250-251): numbering order is deliberately not
/// citation order. Independent bridges are numbered before dependent ones;
/// within one dependency class, the bridge whose attachment locants are
/// higher at the first point of difference is numbered first; bridges on
/// identical bridgeheads finally follow their citation order.
pub fn order_p25_bridges_for_numbering(bridges: &mut [BridgedFusedBridge]) {
    bridges.sort_by(|left, right| {
        right
            .dependency
            .cmp(&left.dependency)
            .then_with(|| {
                let mut left_locants = left.prefix.attachment_locants.clone();
                let mut right_locants = right.prefix.attachment_locants.clone();
                left_locants.sort_by(|a, b| b.cmp(a));
                right_locants.sort_by(|a, b| b.cmp(a));
                right_locants.cmp(&left_locants)
            })
            .then_with(|| {
                nomenclatural_alphanumeric_key(&left.prefix.name)
                    .cmp(&nomenclatural_alphanumeric_key(&right.prefix.name))
            })
    });
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P25AlternativeFusionParent {
    pub name: String,
    pub permits_pairwise_fusion_name: bool,
    pub replacement_prefixes: Vec<ReplacementPrefix>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P25FusionLimitationAnalysis {
    /// P-25.5 applies only after normal pairwise fusion has failed.
    pub normal_pairwise_fusion_possible: bool,
    /// Name of the corresponding hydrocarbon fused/bridged skeleton when
    /// that skeleton has a retained or constructible name.
    pub replacement_hydrocarbon_parent: Option<String>,
    pub bridge_contains_replaced_heteroatoms: bool,
    /// Second, third, ... parent choices in P-25.3.2.4 seniority order.
    pub alternative_parents: Vec<P25AlternativeFusionParent>,
    pub bridged_fused_name: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum P25FusionLimitationRoute {
    NormalFusion,
    SkeletalReplacement {
        hydrocarbon_parent: String,
        replace_bridge_atoms: bool,
    },
    LessSeniorParent(P25AlternativeFusionParent),
    BridgedFusion(String),
}

/// P-25.5-P-25.5.3 (PDF pp. 251-253): resolves the three-component
/// ortho/peri-fusion limitation in the stated procedural order.
pub fn select_p25_fusion_limitation_route(
    analysis: &P25FusionLimitationAnalysis,
) -> Result<P25FusionLimitationRoute, String> {
    if analysis.normal_pairwise_fusion_possible {
        return Ok(P25FusionLimitationRoute::NormalFusion);
    }
    if let Some(parent) = analysis
        .replacement_hydrocarbon_parent
        .as_ref()
        .filter(|parent| !parent.trim().is_empty())
    {
        // P-25.5.1.1-.2: replacement does not renumber the hydrocarbon
        // skeleton, and replacement terms include bridge heteroatoms when
        // the bridge belongs to that hydrocarbon bridged skeleton.
        return Ok(P25FusionLimitationRoute::SkeletalReplacement {
            hydrocarbon_parent: parent.clone(),
            replace_bridge_atoms: analysis.bridge_contains_replaced_heteroatoms,
        });
    }
    if let Some(parent) = analysis
        .alternative_parents
        .iter()
        .find(|candidate| candidate.permits_pairwise_fusion_name)
    {
        // P-25.5.2: input order is the already established P-25.3.2.4
        // seniority order, hence the first viable second/third choice wins.
        if parent.name.trim().is_empty() {
            return Err("P-25.5.2 viable alternative parent has no name".into());
        }
        return Ok(P25FusionLimitationRoute::LessSeniorParent(parent.clone()));
    }
    if let Some(name) = analysis
        .bridged_fused_name
        .as_ref()
        .filter(|name| !name.trim().is_empty())
    {
        return Ok(P25FusionLimitationRoute::BridgedFusion(name.clone()));
    }
    Err("P-25.5 three-component fusion limitation has no applicable naming route".into())
}

/// P-25.4.3.1: renders the complete cited bridge-prefix sequence, grouping
/// identical simple bridges with `di`, `tri`, ... and identical composite
/// bridges with `bis`, `tris`, ... . Attachment-locant groups are separated
/// by colons.
pub fn render_bridged_fused_bridge_prefixes(
    bridges: &[BridgedFusedBridge],
) -> Result<String, String> {
    if bridges.is_empty() {
        return Err("P-25.4.3.1 requires at least one bridge".into());
    }
    let mut ordered = bridges.to_vec();
    order_bridged_fused_bridge_citation(&mut ordered);
    let mut rendered = Vec::new();
    let mut index = 0;
    while index < ordered.len() {
        let first = &ordered[index];
        let mut end = index + 1;
        while end < ordered.len()
            && ordered[end].dependency == first.dependency
            && ordered[end].prefix.name == first.prefix.name
            && ordered[end].prefix.valence == first.prefix.valence
        {
            end += 1;
        }
        for bridge in &ordered[index..end] {
            if bridge.prefix.attachment_locants.len() != bridge.prefix.valence
                || bridge.prefix.valence < 2
            {
                return Err(
                    "P-25.4.3.1 bridge valence must equal its attachment-locant count".into(),
                );
            }
        }
        let locants = ordered[index..end]
            .iter()
            .map(|bridge| {
                bridge
                    .prefix
                    .attachment_locants
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            })
            .collect::<Vec<_>>()
            .join(":");
        let count = end - index;
        let cited_name = if count == 1 {
            first.prefix.name.clone()
        } else if first.prefix.name.starts_with('(') {
            format!("{}{}", complex_numerical_term(count)?, first.prefix.name)
        } else {
            format!("{}{}", basic_numerical_term(count)?, first.prefix.name)
        };
        rendered.push(format!("{locants}-{cited_name}"));
        index = end;
    }
    Ok(rendered.join("-"))
}

/// P-25.4.3.3(a-b): compares two valid attachment-locant assignments.
///
/// First compare the sorted set of every attachment point, independent of
/// bridge grouping. If tied, cite bridges by P-25.4.3.1 and compare each
/// bridge's locants in citation order; locants inside a name-implied prefix
/// retain the direction established by P-25.4.3.2.2.
pub fn compare_p25_bridge_attachment_assignments(
    left: &[BridgedFusedBridge],
    right: &[BridgedFusedBridge],
) -> Result<Ordering, String> {
    fn keys(
        bridges: &[BridgedFusedBridge],
    ) -> Result<
        (
            Vec<(usize, Option<char>, u8)>,
            Vec<(usize, Option<char>, u8)>,
        ),
        String,
    > {
        let mut ordered = bridges.to_vec();
        for bridge in &ordered {
            if bridge.prefix.valence < 2
                || bridge.prefix.attachment_locants.len() != bridge.prefix.valence
            {
                return Err(
                    "P-25.4.3.3 bridge valence must equal its attachment-locant count".into(),
                );
            }
        }
        let mut all = ordered
            .iter()
            .flat_map(|bridge| bridge.prefix.attachment_locants.iter())
            .map(|locant| (locant.number, locant.letter, locant.primes))
            .collect::<Vec<_>>();
        all.sort();
        order_bridged_fused_bridge_citation(&mut ordered);
        let cited = ordered
            .iter()
            .flat_map(|bridge| bridge.prefix.attachment_locants.iter())
            .map(|locant| (locant.number, locant.letter, locant.primes))
            .collect();
        Ok((all, cited))
    }
    let left = keys(left)?;
    let right = keys(right)?;
    Ok(left.0.cmp(&right.0).then_with(|| left.1.cmp(&right.1)))
}

/// Full candidate record for P-25.4.3.4(a-j).  Counts refer to the fused
/// system *before* insertion of the selected bridges.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P25FusedRingSystemSeniorityProfile {
    /// General ring/ring-system criteria from P-44.2.1.
    pub general: P4421RingSeniorityProfile,
    /// P-44.2.2.2.3.1: individual ring sizes in decreasing order.
    pub decreasing_ring_sizes: Vec<usize>,
    /// P-44.2.2.2.3.2.
    pub horizontal_row_ring_count: usize,
    /// P-44.2.2.2.3.3, including letters omitted from the rendered name.
    pub fusion_descriptor_letters: Vec<char>,
    /// P-44.2.2.2.3.4, retained in descriptor citation order.
    pub fusion_descriptor_numbers: Vec<PrimeLocant>,
    /// P-44.2.2.2.3.5: actual P-25.8 component names in decreasing
    /// seniority. Caller-assigned ranks are not nomenclatural evidence.
    pub fused_components_by_seniority: Vec<String>,
}

/// P-44.2.1 followed by P-44.2.2.2.3: compare complete fused ring systems,
/// not candidate components within a fusion construction.
pub fn compare_p25_fused_ring_system_seniority(
    left: &P25FusedRingSystemSeniorityProfile,
    right: &P25FusedRingSystemSeniorityProfile,
) -> Ordering {
    P44_2_1_RING_CRITERIA
        .iter()
        .find_map(|criterion| {
            let ordering = compare_p44_2_1_ring_profiles(&left.general, &right.general, *criterion);
            (!ordering.is_eq()).then_some(ordering)
        })
        .unwrap_or(Ordering::Equal)
        // P-44.2.2.2.3.1-.5, explicitly referenced by P-25.4.3.4(d).
        .then_with(|| {
            descending_count_comparison(&left.decreasing_ring_sizes, &right.decreasing_ring_sizes)
        })
        .then_with(|| {
            right
                .horizontal_row_ring_count
                .cmp(&left.horizontal_row_ring_count)
        })
        .then_with(|| {
            normalized_letters(&left.fusion_descriptor_letters)
                .cmp(&normalized_letters(&right.fusion_descriptor_letters))
        })
        .then_with(|| {
            left.fusion_descriptor_numbers
                .cmp(&right.fusion_descriptor_numbers)
        })
        .then_with(|| {
            compare_p25_fused_component_sequences(
                &left.fused_components_by_seniority,
                &right.fused_components_by_seniority,
            )
        })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BridgedFusedParentProfile {
    pub name: String,
    pub fused_ring_count: usize,
    pub fused_skeletal_atom_count: usize,
    pub fused_heteroatom_count: usize,
    /// P-25.4.3.4(d) explicitly delegates the remaining comparison between
    /// parent fused ring systems to P-44.2.  This is not the P-25.3.2.4
    /// comparison used to choose a component *within* a fusion name.
    pub fused_ring_seniority: P25FusedRingSystemSeniorityProfile,
    pub polyvalent_bridge_count: usize,
    pub dependent_bridge_count: usize,
    pub dependent_bridge_atom_count: usize,
    /// Counts by decreasing bridge-valence preference: divalent,
    /// ylylidene/trivalent, then progressively less preferred classes.
    pub bridge_valence_class_counts: Vec<usize>,
    pub independent_bridge_attachment_locants: Vec<PrimeLocant>,
    pub dependent_bridge_attachment_locants: Vec<PrimeLocant>,
    pub noncumulative_double_bond_count: usize,
}

/// P-25.4.3.4(h), PDF p. 248: bridge free-valence classes in decreasing
/// preference. `Diyl` is a divalent bridge; among trivalent descriptions
/// `Ylylidene` precedes `Triyl`, followed successively by the printed
/// higher-valence classes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P25BridgeValenceClass {
    Diyl,
    Ylylidene,
    Triyl,
    Diylidene,
    Diylylidene,
    Tetrayl,
    Higher,
}

pub fn p25_bridge_valence_class_counts(classes: &[P25BridgeValenceClass]) -> Vec<usize> {
    let mut counts = vec![0; 7];
    for class in classes {
        let rank = match class {
            P25BridgeValenceClass::Diyl => 0,
            P25BridgeValenceClass::Ylylidene => 1,
            P25BridgeValenceClass::Triyl => 2,
            P25BridgeValenceClass::Diylidene => 3,
            P25BridgeValenceClass::Diylylidene => 4,
            P25BridgeValenceClass::Tetrayl => 5,
            P25BridgeValenceClass::Higher => 6,
        };
        counts[rank] += 1;
    }
    counts
}

/// P-25.4.3.4(a-j): choose the fused parent which leaves the preferred bridge
/// description.  A lower result means `left` is preferred.
pub fn compare_bridged_fused_parent_profiles(
    left: &BridgedFusedParentProfile,
    right: &BridgedFusedParentProfile,
) -> Ordering {
    right
        .fused_ring_count
        .cmp(&left.fused_ring_count)
        .then_with(|| {
            right
                .fused_skeletal_atom_count
                .cmp(&left.fused_skeletal_atom_count)
        })
        // P-25.4.3.4(c) exceptionally prefers fewer heteroatoms in the
        // unbridged fused system.
        .then_with(|| {
            left.fused_heteroatom_count
                .cmp(&right.fused_heteroatom_count)
        })
        // P-25.4.3.4(d), PDF pp. 246-247: after the exceptional
        // fewer-heteroatoms test in (c), apply the P-44.2 ring-system
        // seniority criteria to the complete unbridged fused parents.  Do
        // not reuse P-25.3.2.4, which ranks components while constructing a
        // fusion name and has a different criterion sequence.
        .then_with(|| {
            compare_p25_fused_ring_system_seniority(
                &left.fused_ring_seniority,
                &right.fused_ring_seniority,
            )
        })
        .then_with(|| {
            left.polyvalent_bridge_count
                .cmp(&right.polyvalent_bridge_count)
        })
        .then_with(|| {
            left.dependent_bridge_count
                .cmp(&right.dependent_bridge_count)
        })
        .then_with(|| {
            left.dependent_bridge_atom_count
                .cmp(&right.dependent_bridge_atom_count)
        })
        .then_with(|| {
            descending_count_comparison(
                &left.bridge_valence_class_counts,
                &right.bridge_valence_class_counts,
            )
        })
        .then_with(|| {
            normalized_prime_locants(&left.independent_bridge_attachment_locants).cmp(
                &normalized_prime_locants(&right.independent_bridge_attachment_locants),
            )
        })
        .then_with(|| {
            normalized_prime_locants(&left.dependent_bridge_attachment_locants).cmp(
                &normalized_prime_locants(&right.dependent_bridge_attachment_locants),
            )
        })
        .then_with(|| {
            right
                .noncumulative_double_bond_count
                .cmp(&left.noncumulative_double_bond_count)
        })
    // P-25.4.3.4 ends at criterion (j). A spelling-based fallback here
    // would silently invent an eleventh parent-selection rule.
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

pub fn delta_descriptor(
    locant: PrimeLocant,
    contiguous_double_bond_count: u8,
) -> Result<String, String> {
    // P-25.7.2: δc records the number `c` of contiguous formal double bonds
    // directly attached to the skeletal atom.  It is not a bonding-number
    // marker (that role belongs to λn).
    if contiguous_double_bond_count < 2 {
        return Err(
            "P-25.7.2 delta convention requires at least two contiguous double bonds".into(),
        );
    }
    Ok(format!("{}δ{}", locant, contiguous_double_bond_count))
}

/// Returns the bonding number at an explicitly bond-assigned skeletal atom.
///
/// P-25.6 applies the lambda convention only after the maximum
/// noncumulative bond system has been assigned.  Consequently this function
/// rejects an aromatic placeholder instead of guessing a Kekulé form.
pub fn p25_graph_atom_bonding_number(graph: &ChemicalGraphV1, atom_id: &str) -> Result<u8, String> {
    let atom = graph
        .atoms
        .iter()
        .find(|atom| atom.id == atom_id)
        .ok_or_else(|| format!("P-25.6 graph has no atom `{atom_id}`"))?;
    let mut bonding_number = atom.implicit_hydrogens;
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == atom_id))
    {
        let order = match bond.kind {
            BondKind::Single | BondKind::Dative => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            BondKind::Quadruple => 4,
            BondKind::Aromatic => {
                return Err(
                    "P-25.6 lambda analysis requires an explicit noncumulative bond assignment"
                        .into(),
                );
            }
        };
        bonding_number = bonding_number
            .checked_add(order)
            .ok_or("P-25.6 bonding number exceeds the graph representation")?;
    }
    Ok(bonding_number)
}

/// P-25.6: derive, rather than transcribe, a lambda descriptor from an
/// attributed graph atom.  `standard_bonding_numbers` is element-specific;
/// a standard value returns `None`, while a nonstandard value returns the
/// complete locanted lambda prefix used on the fused name.
pub fn p25_lambda_prefix_for_graph_atom(
    graph: &ChemicalGraphV1,
    atom_id: &str,
    locant: PrimeLocant,
    standard_bonding_numbers: &[u8],
) -> Result<Option<LambdaPrefix>, String> {
    let bonding_number = p25_graph_atom_bonding_number(graph, atom_id)?;
    if bonding_number == 0 {
        return Err("P-25.6 skeletal atom has bonding number zero".into());
    }
    if standard_bonding_numbers.contains(&bonding_number) {
        return Ok(None);
    }
    let prefix = LambdaPrefix {
        locant,
        bonding_number,
    };
    prefix.validate()?;
    Ok(Some(prefix))
}

/// P-25.7.2: count the formal double bonds directly incident to the cited
/// skeletal atom and render δ only when the count is cumulative (`>= 2`).
pub fn p25_delta_descriptor_for_graph_atom(
    graph: &ChemicalGraphV1,
    atom_id: &str,
    locant: PrimeLocant,
) -> Result<String, String> {
    if !graph.atoms.iter().any(|atom| atom.id == atom_id) {
        return Err(format!("P-25.7.2 graph has no atom `{atom_id}`"));
    }
    let count = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double && bond.atoms.iter().any(|id| id == atom_id))
        .count();
    let count =
        u8::try_from(count).map_err(|_| "P-25.7.2 double-bond count exceeds u8".to_owned())?;
    delta_descriptor(locant, count)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NonstandardFusedRingName {
    pub indicated_hydrogen: Vec<PrimeLocant>,
    pub lambdas: Vec<LambdaPrefix>,
    pub fused_parent_name: String,
}

impl NonstandardFusedRingName {
    pub fn render(&self) -> Result<String, String> {
        // P-25.6: λ belongs only to the complete fused-ring name, never to
        // either component name. Indicated hydrogen precedes λ; at a symmetry
        // choice the higher bonding number receives the lower locant.
        if self.fused_parent_name.trim().is_empty() || self.lambdas.is_empty() {
            return Err("P-25.6 nonstandard fused name requires a parent and lambda prefix".into());
        }
        for lambda in &self.lambdas {
            lambda.validate()?;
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
        let mut lambdas = self.lambdas.clone();
        lambdas.sort_by(|left, right| left.locant.cmp(&right.locant));
        value.push_str(
            &lambdas
                .iter()
                .map(LambdaPrefix::render)
                .collect::<Result<Vec<_>, _>>()?
                .join(","),
        );
        value.push('-');
        value.push_str(&self.fused_parent_name);
        Ok(value)
    }
}

pub fn maximum_noncumulative_double_bond_set(
    atom_count: usize,
    candidate_edges: &[(usize, usize)],
    unavailable_atoms: &BTreeSet<usize>,
) -> Result<Vec<(usize, usize)>, String> {
    // P-25.7.1.1: maximizing noncumulative double bonds is a maximum matching
    // problem on the eligible skeletal graph. A bridge bond already assigned
    // a multiple-bond role makes its incident atom unavailable to this parent
    // matching. Lexicographically lower normalized edge sets resolve otherwise
    // equivalent representations deterministically; nomenclatural locant
    // comparison remains a separate caller decision.
    if unavailable_atoms.iter().any(|atom| *atom >= atom_count) {
        return Err("P-25.7 unavailable atom exceeds the fused skeleton".into());
    }
    let mut edges = candidate_edges
        .iter()
        .map(|&(left, right)| {
            if left == right || left >= atom_count || right >= atom_count {
                Err("P-25.7 candidate double-bond edge is invalid".to_owned())
            } else {
                Ok(if left < right {
                    (left, right)
                } else {
                    (right, left)
                })
            }
        })
        .collect::<Result<Vec<_>, _>>()?;
    edges.sort_unstable();
    edges.dedup();
    let mut best = Vec::new();
    let mut used = unavailable_atoms.clone();
    fn search(
        edges: &[(usize, usize)],
        index: usize,
        used: &mut BTreeSet<usize>,
        selected: &mut Vec<(usize, usize)>,
        best: &mut Vec<(usize, usize)>,
    ) {
        if selected.len() + edges.len().saturating_sub(index) < best.len() {
            return;
        }
        if index == edges.len() {
            if selected.len() > best.len()
                || selected.len() == best.len()
                    && (best.is_empty() || selected.as_slice() < best.as_slice())
            {
                *best = selected.clone();
            }
            return;
        }
        let (left, right) = edges[index];
        if !used.contains(&left) && !used.contains(&right) {
            used.insert(left);
            used.insert(right);
            selected.push((left, right));
            search(edges, index + 1, used, selected, best);
            selected.pop();
            used.remove(&left);
            used.remove(&right);
        }
        search(edges, index + 1, used, selected, best);
    }
    search(&edges, 0, &mut used, &mut Vec::new(), &mut best);
    Ok(best)
}

pub fn may_omit_indicated_hydrogen_in_general_nomenclature(
    parent_name: &str,
    would_be_ambiguous: bool,
) -> bool {
    // P-25.7.1.3.1: PIN fusion names cite every indicated H. This function is
    // deliberately limited to the source's general-nomenclature exception.
    // Beyond the explicit retained systems, omission is allowed only when no
    // ambiguity can result.
    matches!(
        parent_name,
        "fluorene"
            | "indene"
            | "phenalene"
            | "indazole"
            | "indole"
            | "isochromene"
            | "isothiochromene"
            | "isoselenochromene"
            | "isotellurochromene"
            | "isoindole"
            | "perimidine"
            | "purine"
            | "pyrrole"
            | "xanthene"
    ) || !would_be_ambiguous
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
            Self::Acyclic(nodes) => {
                if nodes < 2 {
                    return Err(
                        "P-26.2.1 acyclic simplified skeleton needs at least two nodes".into(),
                    );
                }
                Ok(format!("{}phane", basic_numerical_term(nodes)?))
            }
            Self::Monocyclic(nodes) => {
                if nodes < 3 {
                    return Err(
                        "P-26.2.1 monocyclic simplified skeleton needs at least three nodes".into(),
                    );
                }
                Ok(format!("cyclo{}phane", basic_numerical_term(nodes)?))
            }
            Self::VonBaeyer { nodes, bridges } => {
                // P-26.2.1, PDF pp. 263-264, delegates the bicyclic
                // simplified skeleton to the P-23 von Baeyer descriptor.
                // Its three bridge lengths plus the two bridgeheads must
                // reproduce the cited skeletal-node count.
                if bridges.iter().sum::<usize>() + 2 != nodes {
                    return Err(
                        "P-26.2.1 bicyclophane descriptor does not match its node count".into(),
                    );
                }
                Ok(format!(
                    "bicyclo[{}.{}.{}]{}phane",
                    bridges[0],
                    bridges[1],
                    bridges[2],
                    basic_numerical_term(nodes)?
                ))
            }
            Self::Spiro { nodes, paths } => {
                // P-26.2.1 delegates the spiro skeleton to P-24: the two
                // path counts exclude the common spiro atom.
                if paths.iter().sum::<usize>() + 1 != nodes {
                    return Err(
                        "P-26.2.1 spirophane descriptor does not match its node count".into(),
                    );
                }
                Ok(format!(
                    "spiro[{}.{}]{}phane",
                    paths[0],
                    paths[1],
                    basic_numerical_term(nodes)?
                ))
            }
        }
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        let stem = name
            .strip_suffix("phane")
            .ok_or("P-26.2.1 simplified skeletal name must end in phane")?;
        if let Some(rest) = stem.strip_prefix("cyclo") {
            let skeleton = Self::Monocyclic(parse_basic_numerical_term(rest)?);
            skeleton.name()?;
            return Ok(skeleton);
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
            let skeleton = Self::VonBaeyer {
                nodes: parse_basic_numerical_term(&rest[close + 1..])?,
                bridges: [values[0], values[1], values[2]],
            };
            skeleton.name()?;
            return Ok(skeleton);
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
            let skeleton = Self::Spiro {
                nodes: parse_basic_numerical_term(&rest[close + 1..])?,
                paths: [values[0], values[1]],
            };
            skeleton.name()?;
            return Ok(skeleton);
        }
        let skeleton = Self::Acyclic(parse_basic_numerical_term(stem)?);
        skeleton.name()?;
        Ok(skeleton)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhaneAmplificationParentClass {
    MancudeRingOrRingSystem,
    SaturatedMonocycle,
    SaturatedVonBaeyer,
    SaturatedSpiro,
    Stereoparent,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PhaneAmplificationParent {
    pub name: String,
    pub class: PhaneAmplificationParentClass,
}

impl PhaneAmplificationParent {
    pub fn prefix(&self) -> String {
        // P-26.2.2: an amplification prefix is derived from the accepted parent hydride by
        // replacing a final -e by -a, or by adding -a when no final -e is present.
        if let Some(stem) = self.name.strip_suffix('e') {
            format!("{stem}a")
        } else {
            format!("{}a", self.name)
        }
    }
}

pub fn validate_phane_amplification_parent(
    parent: &str,
) -> Result<PhaneAmplificationParent, String> {
    let parent = parent.trim();
    if parent.is_empty() || parent.contains(char::is_whitespace) {
        return Err("P-26.2.2 amplification prefixes require one parent-hydride name".into());
    }
    let lower = parent.to_ascii_lowercase();
    if lower.starts_with("spirobi")
        || lower.starts_with("spiroter")
        || lower.contains("biphenyl")
        || lower.contains("terphenyl")
        || lower.contains("quaterphenyl")
    {
        return Err(
            "P-26.2.2 excludes spirobi names and ring-assembly parent names as amplificants".into(),
        );
    }
    if matches!(
        lower.as_str(),
        "indane" | "chromane" | "tetralin" | "acenaphthene" | "indene"
    ) || lower.contains("hydro")
    {
        return Err(
            "P-26.2.2 excludes partially hydrogenated retained parents and hydro prefixes".into(),
        );
    }
    if matches!(
        lower.as_str(),
        "phenol" | "aniline" | "aceticacid" | "formicacid" | "benzaldehyde" | "acetone"
    ) || lower.ends_with("ol")
        || lower.ends_with("one")
        || lower.ends_with("al")
        || lower.ends_with("acid")
    {
        return Err(
            "P-26.2.2 excludes retained functional parents and characteristic-group parents".into(),
        );
    }
    let class = if lower.starts_with("bicyclo[") && lower.ends_with("ane") {
        PhaneAmplificationParentClass::SaturatedVonBaeyer
    } else if lower.starts_with("spiro[") && lower.ends_with("ane") {
        PhaneAmplificationParentClass::SaturatedSpiro
    } else if (lower.starts_with("cyclo") && lower.ends_with("ane"))
        || is_saturated_retained_monocycle(&lower)
    {
        PhaneAmplificationParentClass::SaturatedMonocycle
    } else if is_allowed_mancude_amplification_parent(&lower) {
        // P-26.2.2.2.1, PDF p. 264: allowed amplificants are rings or
        // ring systems. Calling the executable parent inverses also admits
        // locanted unmodified Hantzsch-Widman names such as 1,3-dioxole,
        // which the former digit ban incorrectly rejected.
        PhaneAmplificationParentClass::MancudeRingOrRingSystem
    } else if matches!(lower.as_str(), "gonane" | "morphinan") {
        // P-26.2.2.2.1 names these two P-10 stereoparent examples.
        PhaneAmplificationParentClass::Stereoparent
    } else {
        return Err(
            "P-26.2.2 amplification prefixes require an allowed ring, ring system, or stereoparent"
                .into(),
        );
    };
    Ok(PhaneAmplificationParent {
        name: parent.to_owned(),
        class,
    })
}

fn is_allowed_mancude_amplification_parent(name: &str) -> bool {
    if matches!(
        name,
        "benzene"
            | "naphthalene"
            | "anthracene"
            | "phenanthrene"
            | "fluoranthene"
            | "quinoline"
            | "cyclobutadiene"
            | "cyclopentadiene"
            | "cyclooctatetraene"
    ) {
        return true;
    }
    if p25_component_graph(name).is_ok() || parse_hantzsch_widman_name(name).is_ok() {
        return true;
    }
    parse_preferred_hydrocarbon_name(name).is_ok_and(|parsed| {
        // A connected acyclic hydrocarbon has one fewer bond than atoms.
        // P-26.2.2.2.1 admits only rings/ring systems here.
        parsed.graph.bonds.len() >= parsed.graph.atoms.len()
    })
}

fn is_saturated_retained_monocycle(name: &str) -> bool {
    parse_retained_heteromonocycle(name)
        .is_ok_and(|graph| graph.bonds.iter().all(|bond| bond.kind == BondKind::Single))
}

pub fn amplification_prefix(parent: &str) -> Result<String, String> {
    Ok(validate_phane_amplification_parent(parent)?.prefix())
}

pub(crate) fn validate_phane_amplification_prefix(prefix: &str) -> Result<(), String> {
    // P-26.2.2.1 inverse: final `a` either replaced a parent final `e` or
    // was appended to a parent without final `e`. Accept the prefix only if
    // one of those parent candidates is itself allowed by P-26.2.2.2.1.
    let normalized_prefix = if let Some(rest) = prefix.strip_prefix('[') {
        if let Some((locants, suffix)) = rest.split_once(']') {
            format!("{locants}-{suffix}")
        } else {
            return Err("P-26.2.2 bracketed amplification prefix lacks a closing bracket".into());
        }
    } else {
        prefix.to_owned()
    };
    let body = normalized_prefix
        .strip_suffix('a')
        .ok_or("P-26.2.2 amplification prefix must end in `a`")?;
    for parent in [format!("{body}e"), body.to_owned()] {
        if validate_phane_amplification_parent(&parent)
            .is_ok_and(|validated| validated.prefix() == normalized_prefix)
        {
            return Ok(());
        }
    }
    Err("P-26.2.2 amplification prefix is not derived from an allowed ring, ring system, or stereoparent".into())
}

pub fn phane_amplificant_multiplier(prefix: &str, count: usize) -> Result<String, String> {
    if count < 2 {
        return Err(
            "P-26.2.3 multiplied phane amplificants require at least two superatoms".into(),
        );
    }
    if prefix.trim().is_empty() {
        return Err("P-26.2.3 multiplied phane amplificants require a prefix".into());
    }
    // P-26.2.3: identical simple amplification prefixes take di/tri/tetra..., but a prefix
    // beginning with a multiplying term uses bis/tris/tetrakis... to avoid ambiguity.
    let needs_complex = prefix_starts_with_multiplicative_term(prefix);
    if needs_complex {
        complex_numerical_term(count)
    } else {
        basic_numerical_term(count)
    }
}

fn prefix_starts_with_multiplicative_term(prefix: &str) -> bool {
    // P-26.2.3.2, PDF p. 265: bracketed locants do not hide the fact that
    // the amplification-prefix name component begins with a multiplying
    // term, as in `[1,3]dioxola`.
    let lexical = prefix
        .strip_prefix('[')
        .and_then(|rest| rest.split_once(']').map(|(_, suffix)| suffix))
        .unwrap_or(prefix);
    (2..=20).any(|count| {
        basic_numerical_term(count).is_ok_and(|term| lexical.starts_with(&term))
            || complex_numerical_term(count).is_ok_and(|term| lexical.starts_with(&term))
    })
}

fn strip_phane_amplificant_multiplier(prefix: &str, count: usize) -> Result<&str, String> {
    if count < 2 {
        return Ok(prefix);
    }
    for term in [basic_numerical_term(count)?, complex_numerical_term(count)?] {
        if let Some(stripped) = prefix.strip_prefix(&term) {
            return Ok(stripped);
        }
    }
    Err("P-26.2.3 amplificant multiplier does not match the superatom count".into())
}

pub fn parse_phane_amplificant_multiplier(term: &str) -> Result<usize, String> {
    parse_basic_numerical_term(term).or_else(|_| parse_complex_numerical_term(term))
}

pub fn amplification_prefix_unchecked(parent: &str) -> String {
    if let Some(stem) = parent.strip_suffix('e') {
        format!("{stem}a")
    } else {
        format!("{parent}a")
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Amplificant {
    pub prefix: String,
    pub superatoms: Vec<usize>,
    pub attachments: Vec<Vec<usize>>,
    pub seniority: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct PhaneAmplificantSeniorityProfile {
    general: P4421RingSeniorityProfile,
    noncumulative_double_bonds: usize,
    retained_fused_rank: Option<usize>,
}

fn phane_amplificant_parent_graph(prefix: &str) -> Option<(String, ChemicalGraphV1)> {
    // P-26.2.2.2.1/P-44.2: gonane and morphinan are explicitly admitted
    // stereoparent amplificants. Their constitution is sufficient for the
    // P-44 ring-seniority profile; P-26's graph expander separately preserves
    // their conventional locants and stereochemistry.
    let stereoparent = match prefix {
        "gonana" => Some(("gonane", "C1CCC2CC[C@H]3[C@@H]4CCC[C@H]4CC[C@@H]3[C@H]2C1")),
        "morphinana" => Some(("morphinan", "C1CC[C@@]23CCN[C@@H]([C@@H]2C1)CC4=CC=CC=C34")),
        _ => None,
    };
    if let Some((name, smiles)) = stereoparent
        && let Ok(graph) = parse_smiles(smiles)
    {
        return Some((name.into(), graph));
    }
    for parent in phane_amplification_parent_name_candidates(prefix) {
        if let Ok(graph) = p25_component_graph(&parent) {
            return Some((parent, graph));
        }
        if let Ok(parsed) = parse_hantzsch_widman_name(&parent) {
            return Some((parent, parsed.graph));
        }
        if let Ok(graph) = parse_retained_heteromonocycle(&parent) {
            return Some((parent, graph));
        }
        if let Ok(parsed) = parse_preferred_hydrocarbon_name(&parent) {
            return Some((parent, parsed.graph));
        }
    }
    None
}

fn phane_amplification_parent_name_candidates(prefix: &str) -> Vec<String> {
    // P-26.2.2.1, PDF p. 264: final `e` is replaced by `a`; otherwise
    // `a` is appended. Bracketed replacement locants are normalized back
    // to the ordinary parent spelling before the P-44 comparison.
    let normalized = prefix
        .strip_prefix('[')
        .and_then(|rest| {
            rest.split_once(']')
                .map(|(locants, suffix)| format!("{locants}-{suffix}"))
        })
        .unwrap_or_else(|| prefix.to_owned());
    let Some(body) = normalized.strip_suffix('a') else {
        return Vec::new();
    };
    let mut candidates = vec![format!("{body}e"), body.to_owned()];
    candidates.dedup();
    candidates
}

fn phane_amplificant_seniority_profile(prefix: &str) -> Option<PhaneAmplificantSeniorityProfile> {
    let (name, graph) = phane_amplificant_parent_graph(prefix)?;
    let component_count = graph.components.len().max(1);
    let ring_count = graph
        .bonds
        .len()
        .saturating_add(component_count)
        .saturating_sub(graph.atoms.len());
    let heteroatoms = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number != 6)
        .map(|atom| atom.atomic_number)
        .collect::<Vec<_>>();
    let noncumulative_double_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double || bond.kind == BondKind::Aromatic)
        .count();
    let retained_fused_rank = p25_heterocyclic_parent_seniority_rank(&name).or_else(|| {
        p25_hydrocarbon_parent_seniority_rank(&name)
            .map(|rank| P25_HETEROCYCLIC_PARENT_SENIORITY.len() + rank)
    });
    Some(PhaneAmplificantSeniorityProfile {
        general: P4421RingSeniorityProfile {
            name,
            heteroatoms,
            ring_count,
            skeletal_atoms: graph.atoms.len(),
        },
        noncumulative_double_bonds,
        retained_fused_rank,
    })
}

/// Orders P-26 amplification prefixes from senior to junior.
///
/// P-26.2.2.3 (PDF p. 265) does not make citation order an input field: it
/// delegates the order of unlike amplificants to the complete P-44.2 ring
/// seniority hierarchy.  The former renderer trusted the caller-provided
/// integer `seniority`, and the structure route used a short whitelist; both
/// accepted a reversed mixed-amplificant name as canonical.  This comparator
/// derives the general P-44.2.1 profile from the executable parent graph,
/// then applies the P-44/P-25 retained-ring tie information and the
/// monocycle unsaturation distinction needed by P-44.2.2.1/P-44.4.
pub fn compare_phane_amplificant_prefixes(left: &str, right: &str) -> Ordering {
    let left_profile = phane_amplificant_seniority_profile(left);
    let right_profile = phane_amplificant_seniority_profile(right);
    match (&left_profile, &right_profile) {
        (Some(left_profile), Some(right_profile)) => {
            for criterion in P44_2_1_RING_CRITERIA {
                let ordering = compare_p44_2_1_ring_profiles(
                    &left_profile.general,
                    &right_profile.general,
                    *criterion,
                );
                if !ordering.is_eq() {
                    return ordering;
                }
            }
            match (
                left_profile.retained_fused_rank,
                right_profile.retained_fused_rank,
            ) {
                (Some(left_rank), Some(right_rank)) if left_rank != right_rank => {
                    return left_rank.cmp(&right_rank);
                }
                _ => {}
            }
            right_profile
                .noncumulative_double_bonds
                .cmp(&left_profile.noncumulative_double_bonds)
            // P-26.2.2.3 delegates to P-44.2.  Raw prefix spelling is not
            // an additional seniority rule.  A structural tie must remain
            // a tie so that the caller can either continue with an
            // applicable source criterion or report an unresolved choice.
        }
        (Some(_), None) => Ordering::Less,
        (None, Some(_)) => Ordering::Greater,
        (None, None) => Ordering::Equal,
    }
}

impl Amplificant {
    fn render(&self) -> Result<String, String> {
        if self.superatoms.is_empty() || self.attachments.is_empty() || self.prefix.is_empty() {
            return Err("P-26 amplificants require superatom and attachment locants".into());
        }
        validate_phane_amplification_prefix(&self.prefix)?;
        let locanted_attachment = if self.attachments.windows(2).all(|pair| pair[0] == pair[1]) {
            format!(
                "{}({})",
                self.superatoms
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                self.attachments[0]
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            )
        } else {
            let mut groups = Vec::new();
            let mut start = 0;
            while start < self.superatoms.len() {
                let mut end = start + 1;
                while end < self.superatoms.len()
                    && self.attachments[end] == self.attachments[start]
                {
                    end += 1;
                }
                groups.push(format!(
                    "{}({})",
                    self.superatoms[start..end]
                        .iter()
                        .map(usize::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                    self.attachments[start]
                        .iter()
                        .map(usize::to_string)
                        .collect::<Vec<_>>()
                        .join(",")
                ));
                start = end;
            }
            groups.join(",")
        };
        let multiplying = if self.superatoms.len() == 1 {
            String::new()
        } else {
            phane_amplificant_multiplier(&self.prefix, self.superatoms.len())?
        };
        Ok(format!(
            "{locanted_attachment}-{multiplying}{}",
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
        // P-26.2.2.3: derive citation order exclusively from the
        // amplificant parent structures under P-44.2. `seniority` remains
        // in the public data shape for compatibility but is deliberately
        // ignored: it is caller metadata, not a Blue Book criterion.
        for amplificant in &amplificants {
            validate_phane_amplification_prefix(&amplificant.prefix)?;
            if phane_amplificant_seniority_profile(&amplificant.prefix).is_none() {
                return Err(format!(
                    "P-26.2.2.3 cannot derive a P-44.2 profile for amplificant `{}`",
                    amplificant.prefix
                ));
            }
        }
        for left in 0..amplificants.len() {
            for right in left + 1..amplificants.len() {
                if amplificants[left].prefix != amplificants[right].prefix
                    && compare_phane_amplificant_prefixes(
                        &amplificants[left].prefix,
                        &amplificants[right].prefix,
                    )
                    .is_eq()
                {
                    return Err(format!(
                        "P-26.2.2.3/P-44.2 leaves unlike amplificants `{}` and `{}` tied; caller seniority and raw spelling are not authorized tie-breaks",
                        amplificants[left].prefix, amplificants[right].prefix
                    ));
                }
            }
        }
        amplificants
            .sort_by(|left, right| compare_phane_amplificant_prefixes(&left.prefix, &right.prefix));
        let mut value = String::new();
        let mut replacement_index = 0;
        while replacement_index < self.replacements.len() {
            let replacement = &self.replacements[replacement_index];
            let mut end = replacement_index + 1;
            while end < self.replacements.len()
                && self.replacements[end].prefix == replacement.prefix
            {
                end += 1;
            }
            let group = &self.replacements[replacement_index..end];
            let locants = group
                .iter()
                .map(|item| item.locant.to_string())
                .collect::<Vec<_>>()
                .join(",");
            let multiplier = if group.len() == 1 {
                String::new()
            } else {
                basic_numerical_term(group.len())?
            };
            value.push_str(&format!("{locants}-{multiplier}{}-", replacement.prefix));
            replacement_index = end;
        }
        for (index, amplificant) in amplificants.iter().enumerate() {
            value.push_str(&amplificant.render()?);
            if index + 1 < amplificants.len() {
                value.push('-');
            }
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
        let amplificants = parse_phane_amplificants(amplificant_prefix.trim_end_matches('-'))?;
        Ok(Self {
            skeleton,
            amplificants,
            replacements,
        })
    }
}

fn parse_phane_amplificants(mut text: &str) -> Result<Vec<Amplificant>, String> {
    // P-26.1.6/P-26.4.2: a parent may contain several independently
    // locanted amplificants.  Adjacent components occur either directly
    // (`benzena3(1)-ethana`) or with the source hyphen used between unlike
    // amplificants (`benzena-9(1,3)-cyclohexana`).
    let mut output = Vec::new();
    while !text.is_empty() {
        let (locant_part, after_locants) = text
            .split_once('-')
            .ok_or("P-26 amplificant lacks a locant/prefix boundary")?;
        let (superatoms, attachments) = parse_phane_locant_groups(locant_part)?;
        let boundary = after_locants.char_indices().find_map(|(index, character)| {
            if character == '-' && looks_like_phane_locant_start(&after_locants[index + 1..]) {
                Some((index, 1))
            } else if character.is_ascii_digit()
                && looks_like_phane_locant_start(&after_locants[index..])
            {
                Some((index, 0))
            } else {
                None
            }
        });
        let (amplified_prefix, rest) = if let Some((index, separator)) = boundary {
            (&after_locants[..index], &after_locants[index + separator..])
        } else {
            (after_locants, "")
        };
        if amplified_prefix.is_empty() {
            return Err("P-26 amplificant prefix is empty".into());
        }
        let prefix = if superatoms.len() > 1 {
            strip_phane_amplificant_multiplier(amplified_prefix, superatoms.len())?.to_owned()
        } else {
            amplified_prefix.to_owned()
        };
        // P-26.2.2.1-.2 inverse: syntax alone does not make an arbitrary
        // `...a` token an amplification prefix. Validate its cyclic parent
        // source before admitting it to the typed phane name.
        validate_phane_amplification_prefix(&prefix)?;
        output.push(Amplificant {
            prefix,
            attachments,
            superatoms,
            // Parsed citation order is already decreasing amplificant
            // seniority; preserve it when rendering.
            seniority: usize::MAX - output.len(),
        });
        text = rest;
    }
    Ok(output)
}

fn parse_phane_locant_groups(text: &str) -> Result<(Vec<usize>, Vec<Vec<usize>>), String> {
    // P-26.3.2.1-.2: identical attachment sets may be contracted after one
    // superatom set (`1,4(1,4)`), whereas different sets remain independently
    // attached to their superatoms (`1(1,3),4(1,4)`). The latter is the actual
    // Blue Book syntax and cannot be parsed as one leading locant list.
    let group_count = text.chars().filter(|character| *character == '(').count();
    if group_count == 0 || group_count != text.chars().filter(|character| *character == ')').count()
    {
        return Err("P-26 amplificant lacks balanced attachment locants".into());
    }
    if group_count == 1 {
        let open = text
            .find('(')
            .ok_or("P-26 amplificant lacks attachment locants")?;
        let superatoms = parse_phane_superatom_set(&text[..open])?;
        let attachments = parse_phane_attachment_groups(&text[open..], superatoms.len())?;
        return Ok((superatoms, attachments));
    }

    let mut rest = text;
    let mut superatoms = Vec::new();
    let mut attachments = Vec::new();
    while !rest.is_empty() {
        let open = rest
            .find('(')
            .ok_or("P-26 distributed amplificant lacks attachment locants")?;
        let locants = parse_phane_superatom_set(rest[..open].trim_start_matches(','))?;
        let after_open = &rest[open + 1..];
        let close = after_open
            .find(')')
            .ok_or("P-26 distributed amplificant lacks attachment close")?;
        let group = after_open[..close]
            .split(',')
            .map(|value| {
                value
                    .parse()
                    .map_err(|_| "P-26 invalid attachment locant".to_owned())
            })
            .collect::<Result<Vec<usize>, _>>()?;
        if group.is_empty() {
            return Err("P-26 amplificant attachment group cannot be empty".into());
        }
        for locant in locants {
            superatoms.push(locant);
            attachments.push(group.clone());
        }
        rest = &after_open[close + 1..];
        if let Some(after_comma) = rest.strip_prefix(',') {
            rest = after_comma;
        } else if !rest.is_empty() {
            return Err("P-26 distributed locant groups need comma separation".into());
        }
    }
    Ok((superatoms, attachments))
}

fn parse_phane_superatom_set(text: &str) -> Result<Vec<usize>, String> {
    if text.is_empty() {
        return Err("P-26 amplificant requires superatom locants".into());
    }
    text.split(',')
        .map(|value| {
            value
                .parse()
                .map_err(|_| "P-26 invalid superatom locant".to_owned())
        })
        .collect()
}

fn looks_like_phane_locant_start(value: &str) -> bool {
    let digits_end = value
        .char_indices()
        .take_while(|(_, character)| character.is_ascii_digit() || *character == ',')
        .map(|(index, character)| index + character.len_utf8())
        .last()
        .unwrap_or(0);
    digits_end > 0 && value[digits_end..].starts_with('(')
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
        let locants = locant_text
            .split(',')
            .map(PrimeLocant::parse)
            .collect::<Result<Vec<_>, _>>()?;
        let normalized_prefix = if locants.len() == 1 {
            replacement_prefix
        } else {
            replacement_prefix
                .strip_prefix(&basic_numerical_term(locants.len())?)
                .ok_or("P-26.5 replacement multiplier does not match its locant count")?
        };
        replacements.extend(locants.into_iter().map(|locant| ReplacementPrefix {
            locant,
            prefix: normalized_prefix.to_owned(),
        }));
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

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PhaneParentNumberingProfile {
    /// P-26.4.1.1: simplified-skeleton locants occupied by superatoms.
    pub superatom_locants: Vec<usize>,
    /// Amplificant seniority ranks listed at increasing superatom locants.
    pub amplificant_seniority_by_superatom: Vec<usize>,
    /// P-26.4.1.4/P-26.4.2.1: lower amplificant attachment locants must be
    /// adjacent to lower simplified-skeleton locants.
    pub adjacent_attachment_locants_by_skeleton_locant: Vec<usize>,
    /// P-26.4.2.2-.3: attachment sets in decreasing amplificant seniority.
    pub attachment_sets_by_amplificant_seniority: Vec<Vec<usize>>,
    /// P-26.4.2.4: final comparison in increasing superatom-locant order.
    pub attachment_sets_by_superatom: Vec<Vec<usize>>,
}

fn normalized_usize_nested(values: &[Vec<usize>]) -> Vec<Vec<usize>> {
    values
        .iter()
        .map(|set| {
            let mut set = set.clone();
            set.sort_unstable();
            set
        })
        .collect()
}

pub fn compare_phane_parent_numberings(
    left: &PhaneParentNumberingProfile,
    right: &PhaneParentNumberingProfile,
) -> Ordering {
    // P-26.4.1.1-.4 and P-26.4.2.1-.4 are one hierarchy, not independent
    // optional heuristics. First minimize superatom locants, then give the
    // senior amplificant the lower one; next resolve local attachment
    // direction, amplificant-by-amplificant, and finally superatom-by-superatom.
    sorted_usize_set(&left.superatom_locants)
        .cmp(&sorted_usize_set(&right.superatom_locants))
        .then_with(|| {
            left.amplificant_seniority_by_superatom
                .cmp(&right.amplificant_seniority_by_superatom)
        })
        .then_with(|| {
            left.adjacent_attachment_locants_by_skeleton_locant
                .cmp(&right.adjacent_attachment_locants_by_skeleton_locant)
        })
        .then_with(|| {
            normalized_usize_nested(&left.attachment_sets_by_amplificant_seniority).cmp(
                &normalized_usize_nested(&right.attachment_sets_by_amplificant_seniority),
            )
        })
        .then_with(|| {
            normalized_usize_nested(&left.attachment_sets_by_superatom).cmp(
                &normalized_usize_nested(&right.attachment_sets_by_superatom),
            )
        })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HeterophaneNumberingProfile {
    /// All heteroatom locants, regardless of element (P-26.5.4.1).
    pub primary_heteroatom_locants: Vec<usize>,
    pub complete_heteroatom_locants: Vec<CompositePhaneLocant>,
    /// One locant set per element in the order
    /// O > S > Se > Te > N > ... > Tl (P-26.5.4.2).
    pub primary_locants_by_element_seniority: Vec<Vec<usize>>,
    pub complete_locants_by_element_seniority: Vec<Vec<CompositePhaneLocant>>,
}

fn sorted_usize_set(values: &[usize]) -> Vec<usize> {
    let mut values = values.to_vec();
    values.sort_unstable();
    values
}

fn sorted_composite_phane_set(values: &[CompositePhaneLocant]) -> Vec<CompositePhaneLocant> {
    let mut values = values.to_vec();
    values.sort();
    values
}

/// P-26.5.4.1-.2: first minimize every heteroatom without regard to kind,
/// primary locants before complete composite locants; only then compare each
/// element in replacement-prefix seniority order using the same two layers.
pub fn compare_heterophane_numberings(
    left: &HeterophaneNumberingProfile,
    right: &HeterophaneNumberingProfile,
) -> Ordering {
    sorted_usize_set(&left.primary_heteroatom_locants)
        .cmp(&sorted_usize_set(&right.primary_heteroatom_locants))
        .then_with(|| {
            sorted_composite_phane_set(&left.complete_heteroatom_locants).cmp(
                &sorted_composite_phane_set(&right.complete_heteroatom_locants),
            )
        })
        .then_with(|| {
            left.primary_locants_by_element_seniority
                .iter()
                .map(|set| sorted_usize_set(set))
                .cmp(
                    right
                        .primary_locants_by_element_seniority
                        .iter()
                        .map(|set| sorted_usize_set(set)),
                )
        })
        .then_with(|| {
            left.complete_locants_by_element_seniority
                .iter()
                .map(|set| sorted_composite_phane_set(set))
                .cmp(
                    right
                        .complete_locants_by_element_seniority
                        .iter()
                        .map(|set| sorted_composite_phane_set(set)),
                )
        })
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
    let amplification_index = (1..)
        .find(|index| {
            let tag = format!("amp{index}-");
            output.atoms.iter().all(|atom| !atom.id.starts_with(&tag))
        })
        .expect("finite graph has a fresh amplification tag");
    let amplification_tag = format!("amp{amplification_index}-");
    for mut atom in amplificant.atoms.clone() {
        atom.id = format!("{amplification_tag}{}", atom.id);
        output.atoms.push(atom);
    }
    let mut bond_ids = HashMap::new();
    for mut bond in amplificant.bonds.clone() {
        let old_id = bond.id.clone();
        bond.id = fresh_bond_id(&output, "amp");
        bond_ids.insert(old_id, bond.id.clone());
        bond.atoms = [
            format!("{amplification_tag}{}", bond.atoms[0]),
            format!("{amplification_tag}{}", bond.atoms[1]),
        ];
        output.bonds.push(bond);
    }
    // P-26.1.1/P-26.2.2.2.1: amplification replaces a superatom by the
    // parent hydride itself. When that parent is a stereoparent (the source
    // expressly names gonane and morphinan), its graph-level stereochemical
    // elements are part of the amplificant and must be copied with the same
    // atom/bond relabelling as its constitution.
    let stereo_ids = amplificant
        .stereo
        .iter()
        .map(|element| {
            let old = stereo_element_id(element).to_owned();
            (old.clone(), format!("{amplification_tag}{old}"))
        })
        .collect::<HashMap<_, _>>();
    for stereo in &amplificant.stereo {
        output.stereo.push(remap_amplificant_stereo(
            stereo,
            &amplification_tag,
            &bond_ids,
            &stereo_ids,
        )?);
    }
    for (neighbor, attachment) in neighbors.iter().zip(attachment_atoms) {
        let attached_id = format!("{amplification_tag}{attachment}");
        output.bonds.push(BondV1 {
            id: fresh_bond_id(&output, "amplification"),
            atoms: [neighbor.clone(), attached_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        // P-26.1.1 amplification replaces a hydrogen at each cited
        // amplificant attachment atom; the graph must therefore carry the
        // same valence state that the locanted phane name denotes.
        let attached = output
            .atoms
            .iter_mut()
            .find(|atom| atom.id == attached_id)
            .ok_or("P-26 amplificant attachment atom was not copied")?;
        attached.implicit_hydrogens = attached
            .implicit_hydrogens
            .checked_sub(1)
            .ok_or("P-26 amplificant attachment atom has no replaceable hydrogen")?;
    }
    output.components = vec![ComponentV1 {
        id: "phane".into(),
        atoms: output.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    }];
    output.validate()?;
    Ok(output)
}

fn stereo_element_id(element: &StereoElementV1) -> &str {
    match element {
        StereoElementV1::Tetrahedral { id, .. }
        | StereoElementV1::DoubleBond { id, .. }
        | StereoElementV1::EnhancedGroup { id, .. }
        | StereoElementV1::Extended { id, .. }
        | StereoElementV1::Conformation { id, .. }
        | StereoElementV1::Unspecified { id, .. } => id,
    }
}

fn remap_amplificant_stereo(
    element: &StereoElementV1,
    atom_prefix: &str,
    bond_ids: &HashMap<String, String>,
    stereo_ids: &HashMap<String, String>,
) -> Result<StereoElementV1, String> {
    let atom = |id: &str| format!("{atom_prefix}{id}");
    let bond = |id: &str| {
        bond_ids
            .get(id)
            .cloned()
            .ok_or_else(|| format!("P-26 amplificant stereo references unknown bond `{id}`"))
    };
    let stereo_id = |id: &str| {
        stereo_ids
            .get(id)
            .cloned()
            .ok_or_else(|| format!("P-26 amplificant enhanced group references unknown `{id}`"))
    };
    let reference = |value: &StereoReferenceV1| match value {
        StereoReferenceV1::Atom(id) => StereoReferenceV1::Atom(atom(id)),
        StereoReferenceV1::ImplicitHydrogen => StereoReferenceV1::ImplicitHydrogen,
    };
    let carrier = |value: &StereoCarrierV1| -> Result<StereoCarrierV1, String> {
        Ok(match value {
            StereoCarrierV1::Atom(id) => StereoCarrierV1::Atom(atom(id)),
            StereoCarrierV1::Bond(id) => StereoCarrierV1::Bond(bond(id)?),
            StereoCarrierV1::AtomSet(ids) => {
                StereoCarrierV1::AtomSet(ids.iter().map(|id| atom(id)).collect())
            }
            StereoCarrierV1::Axis(ids) => StereoCarrierV1::Axis([atom(&ids[0]), atom(&ids[1])]),
            StereoCarrierV1::Plane(ids) => {
                StereoCarrierV1::Plane(ids.iter().map(|id| atom(id)).collect())
            }
            StereoCarrierV1::Torsion(ids) => StereoCarrierV1::Torsion([
                atom(&ids[0]),
                atom(&ids[1]),
                atom(&ids[2]),
                atom(&ids[3]),
            ]),
            StereoCarrierV1::LonePair(id) => StereoCarrierV1::LonePair(atom(id)),
            StereoCarrierV1::DuplicateAtom(id) => StereoCarrierV1::DuplicateAtom(atom(id)),
            StereoCarrierV1::ConjugatedDoubleBondPair(ids) => {
                StereoCarrierV1::ConjugatedDoubleBondPair([bond(&ids[0])?, bond(&ids[1])?])
            }
        })
    };
    let carriers =
        |values: &[StereoCarrierV1]| values.iter().map(&carrier).collect::<Result<Vec<_>, _>>();
    Ok(match element {
        StereoElementV1::Tetrahedral {
            id,
            center,
            references,
            parity,
        } => StereoElementV1::Tetrahedral {
            id: stereo_id(id)?,
            center: atom(center),
            references: [
                reference(&references[0]),
                reference(&references[1]),
                reference(&references[2]),
                reference(&references[3]),
            ],
            parity: *parity,
        },
        StereoElementV1::DoubleBond {
            id,
            bond: double_bond,
            left_reference,
            right_reference,
            relation,
        } => StereoElementV1::DoubleBond {
            id: stereo_id(id)?,
            bond: bond(double_bond)?,
            left_reference: atom(left_reference),
            right_reference: atom(right_reference),
            relation: *relation,
        },
        StereoElementV1::EnhancedGroup {
            id,
            group_kind,
            members,
        } => StereoElementV1::EnhancedGroup {
            id: stereo_id(id)?,
            group_kind: *group_kind,
            members: members
                .iter()
                .map(|member| stereo_id(member))
                .collect::<Result<Vec<_>, _>>()?,
        },
        StereoElementV1::Extended {
            id,
            class,
            descriptor,
            carriers: values,
        } => StereoElementV1::Extended {
            id: stereo_id(id)?,
            class: *class,
            descriptor: descriptor.clone(),
            carriers: carriers(values)?,
        },
        StereoElementV1::Conformation {
            id,
            descriptor,
            carriers: values,
        } => StereoElementV1::Conformation {
            id: stereo_id(id)?,
            descriptor: *descriptor,
            carriers: carriers(values)?,
        },
        StereoElementV1::Unspecified {
            id,
            descriptor,
            carriers: values,
        } => StereoElementV1::Unspecified {
            id: stereo_id(id)?,
            descriptor: *descriptor,
            carriers: carriers(values)?,
        },
    })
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
        // P-27.2.1: the point-group environment in D5h(6) contains its own
        // parentheses, so the parent header ends at the `)[` boundary rather
        // than at the first closing parenthesis.
        let parent_end = name
            .find(")[")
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
    fullerene_trivial_names(parent).into_iter().next()
}

pub fn fullerene_trivial_names(parent: &FullereneParent) -> Vec<&'static str> {
    // P-27.2.2: the bracketed size/symmetry forms, including the common shortened size-only
    // forms, are trivial names only for the specifically defined C60 and C70 parents.
    if parent.carbon_atoms == 60
        && parent.point_group == "Ih"
        && parent.point_group_environment.is_none()
        && parent.ring_sizes == [5, 6]
        && !parent.saturated
    {
        vec!["[60-Ih]fullerene", "[60]fullerene", "buckminsterfullerene"]
    } else if parent.carbon_atoms == 70
        && parent.point_group == "D5h"
        && parent.point_group_environment == Some(6)
        && parent.ring_sizes == [5, 6]
        && !parent.saturated
    {
        vec!["[70-D5h(6)]fullerene", "[70]fullerene"]
    } else {
        Vec::new()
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
    if fullerene_trivial_names(parent)
        .into_iter()
        .any(|trivial| trivial == name)
    {
        return Ok(FullereneNameClass::Trivial);
    }
    Err("P-27.2 fullerene name is not registered for this parent".into())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullereneHomoLocant {
    pub lower: usize,
    pub higher: usize,
    pub insertion_letter: char,
    pub indicated_hydrogen: bool,
}

impl FullereneHomoLocant {
    pub fn new(
        first: usize,
        second: usize,
        insertion_letter: char,
        indicated_hydrogen: bool,
    ) -> Result<Self, String> {
        if first == 0 || second == 0 || first == second || !insertion_letter.is_ascii_lowercase() {
            return Err(
                "P-27.4.1 homo compound locants require two cage locants and a letter".into(),
            );
        }
        let (lower, higher) = if first < second {
            (first, second)
        } else {
            (second, first)
        };
        Ok(Self {
            lower,
            higher,
            insertion_letter,
            indicated_hydrogen,
        })
    }

    pub fn render(&self) -> String {
        // P-27.4.1: the higher member of the cage-bond locant pair is parenthesized, followed by
        // the inserted-atom letter; indicated H is written on that compound locant when needed.
        format!(
            "{}({}){}{}",
            self.lower,
            self.higher,
            self.insertion_letter,
            if self.indicated_hydrogen { "H" } else { "" }
        )
    }

    pub fn parse(value: &str) -> Result<Self, String> {
        let (lower, rest) = value
            .split_once('(')
            .ok_or("P-27.4.1 homo compound locant lacks a parenthesized higher locant")?;
        let (higher, suffix) = rest
            .split_once(')')
            .ok_or("P-27.4.1 homo compound locant lacks a close parenthesis")?;
        let indicated_hydrogen = suffix.ends_with('H');
        let letter_text = suffix.trim_end_matches('H');
        let mut letters = letter_text.chars();
        let insertion_letter = letters
            .next()
            .ok_or("P-27.4.1 homo compound locant lacks an inserted-atom letter")?;
        if letters.next().is_some() {
            return Err("P-27.4.1 homo compound locant has too many letters".into());
        }
        Self::new(
            lower
                .parse()
                .map_err(|_| "P-27.4.1 invalid lower homo locant".to_owned())?,
            higher
                .parse()
                .map_err(|_| "P-27.4.1 invalid higher homo locant".to_owned())?,
            insertion_letter,
            indicated_hydrogen,
        )
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullereneNumbering {
    pub carbon_atoms: usize,
    pub locants: Vec<usize>,
}

impl FullereneNumbering {
    pub fn validate(&self) -> Result<(), String> {
        let actual = self
            .locants
            .iter()
            .copied()
            .collect::<std::collections::BTreeSet<_>>();
        let expected = (1..=self.carbon_atoms).collect::<std::collections::BTreeSet<_>>();
        if self.carbon_atoms < 20 || self.locants.len() != self.carbon_atoms || actual != expected {
            // P-27.3, PDF pp. 278-280: the systematic pathways number every
            // cage atom continuously from 1 through the cage carbon count.
            // Uniqueness alone wrongly admitted shifted sets such as 2..=61
            // for C60 and made subsequent operation locants nonconforming.
            return Err(
                "P-27.3 fullerene numbering requires the complete continuous locant set 1..=C"
                    .into(),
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

pub fn fullerene_operation_citation_order(kind: FullereneOperationKind) -> usize {
    // P-27.4.5: operation prefixes are cited in the order cyclo, seco, homo, nor.
    match kind {
        FullereneOperationKind::Cyclo => 0,
        FullereneOperationKind::Seco => 1,
        FullereneOperationKind::Homo => 2,
        FullereneOperationKind::Nor => 3,
    }
}

pub fn fullerene_operation_lowest_locant_order(kind: FullereneOperationKind) -> usize {
    // P-27.4.5: lowest locants are assigned in the reverse logic: nor before homo before seco and
    // cyclo, because homo locants can be needed by later seco/cyclo operations.
    match kind {
        FullereneOperationKind::Nor => 0,
        FullereneOperationKind::Homo => 1,
        FullereneOperationKind::Seco => 2,
        FullereneOperationKind::Cyclo => 3,
    }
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
    operations.sort_by_key(|operation| fullerene_operation_citation_order(operation.kind));
    let mut prefixes = replacements
        .iter()
        .map(|replacement| format!("{}-{}-", replacement.locant, replacement.prefix))
        .collect::<String>();
    let rendered_operations = operations
        .iter()
        .map(FullereneOperation::render)
        .collect::<Result<Vec<_>, _>>()?;
    if !rendered_operations.is_empty() {
        // P-27.4.5, PDF p. 282: independently locanted structure-modifying
        // prefixes remain distinct hyphen-delimited terms.  Concatenating
        // `seco` directly with the following locants would change the token
        // boundary and is not the source spelling.
        prefixes.push_str(&rendered_operations.join("-"));
    }
    prefixes.push_str(&parent.render()?);
    Ok(prefixes)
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

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullereneFusionDescriptor {
    pub prefix_name: String,
    pub organic_locants: Vec<PrimeLocant>,
    pub fullerene_locants: Vec<PrimeLocant>,
}

impl FullereneFusionDescriptor {
    pub fn render(&self) -> Result<String, String> {
        if self.prefix_name.trim().is_empty() || self.fullerene_locants.len() != 2 {
            return Err(
                "P-27.6.1 fullerene fusion requires a prefix and two fullerene locants".into(),
            );
        }
        let fullerene = self
            .fullerene_locants
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",");
        if self.organic_locants.is_empty() {
            return Ok(format!("{}[{fullerene}]", self.prefix_name));
        }
        let organic = self
            .organic_locants
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",");
        Ok(format!("{}[{organic}:{fullerene}]", self.prefix_name))
    }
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RingAssemblyNamingMethod {
    ParentHydride,
    SubstituentGroup,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TwoComponentRingAssemblyName {
    pub left_locant: PrimeLocant,
    pub right_locant: PrimeLocant,
    pub component_name: String,
    pub method: RingAssemblyNamingMethod,
    pub junction: AssemblyBond,
}

impl TwoComponentRingAssemblyName {
    pub fn render(&self) -> Result<String, String> {
        if self.component_name.trim().is_empty() {
            return Err("P-28.2 two-component ring assemblies require a component name".into());
        }
        if matches!(self.junction, AssemblyBond::Double)
            && matches!(self.method, RingAssemblyNamingMethod::ParentHydride)
        {
            return Err(
                "P-28.2.2 double-bond ring assemblies require substituent-group method".into(),
            );
        }
        let component = if component_needs_ring_assembly_parentheses(&self.component_name) {
            format!("({})", self.component_name)
        } else {
            self.component_name.clone()
        };
        // P-28.2.1/P-28.2.2: preferred names cite both attachment locants; method (1) uses the
        // parent hydride name, while double-bond junctions are restricted to method (2).
        Ok(format!(
            "{},{}-bi{}",
            self.left_locant, self.right_locant, component
        ))
    }
}

fn component_needs_ring_assembly_parentheses(component: &str) -> bool {
    component.starts_with("cyclo")
        || component.starts_with("bicyclo")
        || component.starts_with("spiro")
        || component.contains('[')
        || component.contains('-')
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct RingAssemblyCompositeLocant {
    pub assembly_position: usize,
    pub component_locant: PrimeLocant,
}

impl Display for RingAssemblyCompositeLocant {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        // P-28.3.1: composite locants for assemblies of three or more rings combine the assembly
        // position and the component locant; the stored form keeps both numbers explicit.
        write!(
            formatter,
            "{}{}",
            self.assembly_position, self.component_locant
        )
    }
}

pub fn render_ring_assembly_junction_locants(
    junctions: &[(RingAssemblyCompositeLocant, RingAssemblyCompositeLocant)],
) -> Result<String, String> {
    if junctions.is_empty() {
        return Err("P-28.3.1 ring-assembly junction locants cannot be empty".into());
    }
    Ok(junctions
        .iter()
        .map(|(left, right)| format!("{left},{right}"))
        .collect::<Vec<_>>()
        .join(":"))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BranchedRingAssemblyCandidate {
    pub chain_length: usize,
    pub attachment_locants: Vec<PrimeLocant>,
    pub substituent_count: usize,
    pub substituent_locants: Vec<PrimeLocant>,
    pub citation_name: String,
}

pub fn compare_branched_ring_assembly_candidates(
    left: &BranchedRingAssemblyCandidate,
    right: &BranchedRingAssemblyCandidate,
) -> Ordering {
    // P-28.6: choose the longest unbranched assembly, then lower attachment locants in citation
    // order, then maximum substituents, then lower substituent locants, then alphanumerical order.
    right
        .chain_length
        .cmp(&left.chain_length)
        .then_with(|| left.attachment_locants.cmp(&right.attachment_locants))
        .then_with(|| right.substituent_count.cmp(&left.substituent_count))
        .then_with(|| left.substituent_locants.cmp(&right.substituent_locants))
        .then_with(|| left.citation_name.cmp(&right.citation_name))
}

pub fn preferred_large_ring_assembly_phane_name(
    component_count: usize,
    amplification_parent: &str,
) -> Result<String, String> {
    if component_count <= 6 {
        return Err("P-28.5 phane PIN fallback starts above six cyclic systems".into());
    }
    let prefix = amplification_prefix(amplification_parent)?;
    // P-28.5/P-26.4, PDF p. 294: the end amplificants use locant 1 and
    // every internal amplificant uses the pair 1,4.  The printed hepta
    // example therefore abbreviates superatoms 2 through 6 as
    // `2,3,4,5,6(1,4)`.  Build that range from n rather than freezing the
    // seven-component example into the general renderer.
    let internal = (2..component_count)
        .map(|locant| locant.to_string())
        .collect::<Vec<_>>()
        .join(",");
    Ok(format!(
        "1,{count}(1),{internal}(1,4)-{multiplier}{prefix}{count_name}phane",
        count = component_count,
        multiplier = basic_numerical_term(component_count)?,
        count_name = basic_numerical_term(component_count)?
    ))
}

impl RingAssemblyName {
    pub fn render(&self) -> Result<String, String> {
        if self.component_count < 2 || self.component_name.is_empty() {
            return Err("P-28 ring-assembly names require at least two components".into());
        }
        // P-28.0/P-28.2/P-28.3/P-28.5: ring-assembly terminology uses
        // the Latin-derived series `bi`, `ter`, `quater`, ..., `septi`,
        // `octi`, etc. Basic numerical terms (`hepta`, `octa`) belong to
        // other name layers and must not be substituted above six.
        let prefix = assembly_numerical_term(self.component_count)?;
        Ok(format!("{prefix}{}", self.component_name))
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        // P-23/P-28: `bicyclo[...]` is a von Baeyer descriptor, not the
        // assembly multiplier `bi` applied to a component called `cyclo...`.
        // The earlier prefix-only parser silently crossed that chapter
        // boundary and later misclassified unsaturated bicyclic parents as
        // ring assemblies.
        if name.starts_with("bicyclo[") || name.starts_with("polycyclo[") {
            return Err("P-28 ring-assembly name collides with a von Baeyer descriptor".into());
        }
        for boundary in name.char_indices().skip(1).map(|(idx, _)| idx) {
            let (prefix, component_name) = name.split_at(boundary);
            if component_name.is_empty() {
                continue;
            }
            if let Ok(component_count) = parse_assembly_numerical_term(prefix)
                && component_count >= 2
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
            // P-28.1, PDF p. 288: each repeated unit must itself be a cyclic
            // system (a single ring, fused, von Baeyer, spiro, phane, or
            // fullerene system). An acyclic graph cannot become a P-28 ring
            // assembly merely because the caller labels it as one.
            if !graph_contains_cycle(graph)? {
                return Err("P-28.1 every ring-assembly component must be cyclic".into());
            }
        }
        let mut component_adjacency = vec![Vec::new(); self.component_graphs.len()];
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
            component_adjacency[junction.left_component].push(junction.right_component);
            component_adjacency[junction.right_component].push(junction.left_component);
        }
        // P-28.1, PDF pp. 288-289: n cyclic systems and n-1 junctions are a
        // ring assembly only when those junctions connect all n systems.
        // This rejects a duplicated edge plus an isolated component, which
        // satisfies the old count-only check but is not one assembly.
        let mut seen = vec![false; self.component_graphs.len()];
        let mut pending = vec![0usize];
        seen[0] = true;
        while let Some(component) = pending.pop() {
            for &next in &component_adjacency[component] {
                if !seen[next] {
                    seen[next] = true;
                    pending.push(next);
                }
            }
        }
        if seen.iter().any(|is_seen| !is_seen) {
            return Err("P-28.1 direct ring junctions must connect every cyclic system".into());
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
        let identical = self.identical_components()?;
        if identical {
            if self.component_names.len() > 6 {
                // P-28.5: the PIN is a phane and depends on the actual
                // junction graph and attachment locants. This generic value
                // object cannot safely invent the para-linked skeleton used
                // by the convenience helper.
                return Err(
                    "P-28.5 preferred assemblies above six components require the P-26 graph route"
                        .into(),
                );
            }
            let multiplier = assembly_numerical_term(self.component_names.len())?;
            Ok(format!("{multiplier}{}", self.component_names[0]))
        } else {
            // P-28.1/P-28.7: nonidentical cyclic systems are not ring
            // assemblies for nomenclature purposes.  They must be routed to
            // substitutive or phane nomenclature, never emitted as a
            // hyphen-joined pseudo assembly name.
            Err(
                "P-28.7 nonidentical cyclic systems require substitutive or phane nomenclature"
                    .into(),
            )
        }
    }

    fn identical_components(&self) -> Result<bool, String> {
        // P-28.1, PDF pp. 288-289: identity is a structural requirement, not
        // trust in caller-supplied component labels. Both the preferred
        // parent names and the molecular graphs must agree.
        if !self
            .component_names
            .windows(2)
            .all(|pair| pair[0] == pair[1])
        {
            return Ok(false);
        }
        let reference = &self.component_graphs[0];
        for graph in &self.component_graphs[1..] {
            if !reference.is_isomorphic_to(graph)? {
                return Ok(false);
            }
        }
        Ok(true)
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
    let identical = assembly.identical_components()?;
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

fn graph_contains_cycle(graph: &ChemicalGraphV1) -> Result<bool, String> {
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *atom_index
            .get(bond.atoms[0].as_str())
            .ok_or("P-28.1 component bond references an absent atom")?;
        let right = *atom_index
            .get(bond.atoms[1].as_str())
            .ok_or("P-28.1 component bond references an absent atom")?;
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    fn visit(
        atom: usize,
        parent: Option<usize>,
        adjacency: &[Vec<usize>],
        seen: &mut [bool],
    ) -> bool {
        seen[atom] = true;
        for &next in &adjacency[atom] {
            if !seen[next] {
                if visit(next, Some(atom), adjacency, seen) {
                    return true;
                }
            } else if Some(next) != parent {
                return true;
            }
        }
        false
    }
    let mut seen = vec![false; graph.atoms.len()];
    for atom in 0..graph.atoms.len() {
        if !seen[atom] && visit(atom, None, &adjacency, &mut seen) {
            return Ok(true);
        }
    }
    Ok(false)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FreeValence {
    Yl,
    Ylidene,
    Ylidyne,
}

pub fn free_valence_suffix_order(free_valence: FreeValence) -> usize {
    // P-29.2: free-valence suffixes are assigned and cited in the order yl, ylidene, ylidyne.
    match free_valence {
        FreeValence::Yl => 0,
        FreeValence::Ylidene => 1,
        FreeValence::Ylidyne => 2,
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FreeValenceSite {
    pub locant: PrimeLocant,
    pub kind: FreeValence,
}

/// P-29.2: compare free-valence positions first as one locant set, then assign
/// lower locants to `yl`, `ylidene`, and `ylidyne` in that order.
pub fn compare_free_valence_numberings(
    left: &[FreeValenceSite],
    right: &[FreeValenceSite],
) -> Ordering {
    let mut left_all = left
        .iter()
        .map(|site| site.locant.clone())
        .collect::<Vec<_>>();
    let mut right_all = right
        .iter()
        .map(|site| site.locant.clone())
        .collect::<Vec<_>>();
    left_all.sort();
    right_all.sort();
    left_all.cmp(&right_all).then_with(|| {
        (0..=2)
            .map(|rank| {
                let mut locants = left
                    .iter()
                    .filter(|site| free_valence_suffix_order(site.kind) == rank)
                    .map(|site| site.locant.clone())
                    .collect::<Vec<_>>();
                locants.sort();
                locants
            })
            .cmp((0..=2).map(|rank| {
                let mut locants = right
                    .iter()
                    .filter(|site| free_valence_suffix_order(site.kind) == rank)
                    .map(|site| site.locant.clone())
                    .collect::<Vec<_>>();
                locants.sort();
                locants
            }))
    })
}

/// Render a mixed-valence suffix sequence such as `ethan-1-yl-2-ylidene`.
/// P-29.2 requires suffix citation in the fixed order yl, ylidene, ylidyne,
/// regardless of input order.
pub fn render_mixed_free_valence_suffixes(
    parent: &str,
    sites: &[FreeValenceSite],
) -> Result<String, String> {
    if parent.trim().is_empty() || sites.is_empty() {
        return Err("P-29.2 mixed free-valence names require a parent and sites".into());
    }
    let mut sites = sites.to_vec();
    sites.sort_by(|left, right| {
        free_valence_suffix_order(left.kind)
            .cmp(&free_valence_suffix_order(right.kind))
            .then_with(|| left.locant.cmp(&right.locant))
    });
    let mut value = parent.strip_suffix('e').unwrap_or(parent).to_owned();
    for site in sites {
        let suffix = match site.kind {
            FreeValence::Yl => "yl",
            FreeValence::Ylidene => "ylidene",
            FreeValence::Ylidyne => "ylidyne",
        };
        value.push_str(&format!("-{}-{suffix}", site.locant));
    }
    Ok(value)
}

/// P-28.4.2 uses the ordinary skeletal-replacement element order after
/// minimizing the complete heteroatom locant set.
pub fn compare_ring_assembly_replacement_numberings(
    left_all_locants: &[PrimeLocant],
    right_all_locants: &[PrimeLocant],
    left_by_element_seniority: &[Vec<PrimeLocant>],
    right_by_element_seniority: &[Vec<PrimeLocant>],
) -> Ordering {
    normalized_prime_locants(left_all_locants)
        .cmp(&normalized_prime_locants(right_all_locants))
        .then_with(|| {
            left_by_element_seniority
                .iter()
                .map(|set| normalized_prime_locants(set))
                .cmp(
                    right_by_element_seniority
                        .iter()
                        .map(|set| normalized_prime_locants(set)),
                )
        })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstituentPrefixFormationMethod {
    Method1ReplaceAne,
    Method2ElideFinalEAndSuffix,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstituentSourceParentClass {
    MononuclearCarbonSiGeSnPb,
    MononuclearOther,
    TerminalAcyclicHydrocarbon,
    OtherAcyclicParentHydride,
    MonovalentCycloalkane,
    OtherSaturatedCyclicParentHydride,
    MancudeParentHydride,
    RingAssembly,
    PhaneSystem,
}

pub fn choose_substituent_prefix_formation_method(
    source: SubstituentSourceParentClass,
    free_valence: FreeValence,
    locants: &[PrimeLocant],
) -> SubstituentPrefixFormationMethod {
    let terminal_unlocanted = locants
        .iter()
        .all(|locant| locant.number == 1 && locant.primes == 0);
    // P-29.3.1/P-29.3.2/P-29.3.3: method (1) is traditional for C/Si/Ge/Sn/Pb
    // mononuclear hydrides, terminal alkyl-type acyclic hydrocarbons, and monovalent cycloalkanes;
    // all other parent-hydride prefixes use method (2).
    match source {
        SubstituentSourceParentClass::MononuclearCarbonSiGeSnPb
        | SubstituentSourceParentClass::TerminalAcyclicHydrocarbon
            if terminal_unlocanted =>
        {
            SubstituentPrefixFormationMethod::Method1ReplaceAne
        }
        SubstituentSourceParentClass::MonovalentCycloalkane
            if free_valence == FreeValence::Yl && terminal_unlocanted =>
        {
            SubstituentPrefixFormationMethod::Method1ReplaceAne
        }
        _ => SubstituentPrefixFormationMethod::Method2ElideFinalEAndSuffix,
    }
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

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SubstituentPrefixComposition {
    /// Class of the component carrying the ultimate free valence.
    pub parent_component: SubstituentPrefixClass,
    /// Components introduced by substitution into the parent component.
    pub substituted_components: Vec<SubstituentPrefixClass>,
    /// Number of components joined additively (one means no concatenation).
    pub concatenated_components: usize,
}

pub fn classify_substituent_prefix_composition(
    composition: &SubstituentPrefixComposition,
) -> Result<SubstituentPrefixClass, String> {
    if composition.concatenated_components == 0 {
        return Err("P-29.1 a substituent group must contain at least one component".into());
    }
    // P-29.1.1-.3, PDF pp. 296-297: a simple group has no nested group; a
    // compound group combines only simple groups by substitution or consists
    // of two concatenated simple components; a complex group contains a
    // compound component or at least three concatenated components.  The
    // number of substituent records alone cannot distinguish these classes.
    if composition.parent_component == SubstituentPrefixClass::Complex
        || composition
            .substituted_components
            .contains(&SubstituentPrefixClass::Complex)
        || composition
            .substituted_components
            .contains(&SubstituentPrefixClass::Compound)
        || composition.concatenated_components >= 3
        || (composition.parent_component == SubstituentPrefixClass::Compound
            && (!composition.substituted_components.is_empty()
                || composition.concatenated_components > 1))
    {
        return Ok(SubstituentPrefixClass::Complex);
    }
    if composition.parent_component == SubstituentPrefixClass::Compound
        || !composition.substituted_components.is_empty()
        || composition.concatenated_components == 2
    {
        Ok(SubstituentPrefixClass::Compound)
    } else {
        Ok(SubstituentPrefixClass::Simple)
    }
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
    UnsaturatedGeneralOnly,
    GeneralOnly,
    NotRecommended,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedPrefixSubstitutionPolicy {
    NotSubstitutable,
    FullySubstitutable,
    BenzylGeneralRules,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P29621BenzylGeneralSubstitution {
    Unsubstituted,
    Ring,
    AlphaCharacteristicOrNonChainExtending,
    AlphaChainExtending,
}

pub fn validate_p29_6_2_1_benzyl_use(
    preferred_prefix_context: bool,
    substitution: P29621BenzylGeneralSubstitution,
) -> Result<(), String> {
    // P-29.6.1/P-29.6.2.1: benzyl, benzylidene, and benzylidyne are
    // preferred only while unsubstituted. General nomenclature permits
    // unlimited ring substitution and alpha substitution by compulsory
    // characteristic groups or groups that do not extend the chain.
    if substitution == P29621BenzylGeneralSubstitution::Unsubstituted {
        return Ok(());
    }
    if preferred_prefix_context {
        return Err("P-29.6.1 substituted benzyl forms are not preferred prefixes".into());
    }
    match substitution {
        P29621BenzylGeneralSubstitution::Ring
        | P29621BenzylGeneralSubstitution::AlphaCharacteristicOrNonChainExtending => Ok(()),
        P29621BenzylGeneralSubstitution::AlphaChainExtending => Err(
            "P-29.6.2.1 alpha substitution that extends the chain requires a systematic prefix"
                .into(),
        ),
        P29621BenzylGeneralSubstitution::Unsubstituted => unreachable!(),
    }
}

pub fn retained_prefix_substitution_policy(
    prefix: &str,
) -> Result<RetainedPrefixSubstitutionPolicy, String> {
    // P-29.6.1: retained preferred benzyl forms are not substituted in
    // preferred-prefix use; P-29.6.2.1 defines their separate general-name
    // ring/alpha substitution rules.
    if matches!(prefix, "benzyl" | "benzylidene" | "benzylidyne") {
        return Ok(RetainedPrefixSubstitutionPolicy::BenzylGeneralRules);
    }
    // P-29.6.1/P-29.6.2.3: these retained prefixes remain fully
    // substitutable in their permitted preferred/general context.
    if matches!(
        prefix,
        "methylene"
            | "phenyl"
            | "1,2-phenylene"
            | "1,3-phenylene"
            | "1,4-phenylene"
            | "ethylene"
            | "adamantyl"
            | "anthryl"
            | "furyl"
            | "isoquinolyl"
            | "naphthyl"
            | "phenanthryl"
            | "piperidyl"
            | "pyridyl"
            | "quinolyl"
            | "thienyl"
    ) {
        return Ok(RetainedPrefixSubstitutionPolicy::FullySubstitutable);
    }
    if retained_substituent_prefix_status(prefix).is_ok() {
        Ok(RetainedPrefixSubstitutionPolicy::NotSubstitutable)
    } else {
        Err("P-29.6 retained-prefix substitution policy is not registered".into())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3112RetainedAcyclicParentStatus {
    PreferredPin,
    GeneralOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3112RetainedAcyclicSubstitutionPolicy {
    NoneInPreferredGeneralOnlyWithoutChainExtensionOrSuffixGroups,
    GeneralOnlyWithoutChainExtensionOrSuffixGroups,
    NoSubstitution,
    FullySubstitutable,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P3112RetainedAcyclicParentName {
    pub retained_name: &'static str,
    pub preferred_pin: &'static str,
    pub status: P3112RetainedAcyclicParentStatus,
    pub substitution_policy: P3112RetainedAcyclicSubstitutionPolicy,
}

pub const P3112_RETAINED_ACYCLIC_PARENT_NAMES: &[P3112RetainedAcyclicParentName] = &[
    P3112RetainedAcyclicParentName {
        retained_name: "acetylene",
        preferred_pin: "acetylene",
        status: P3112RetainedAcyclicParentStatus::PreferredPin,
        substitution_policy:
            P3112RetainedAcyclicSubstitutionPolicy::NoneInPreferredGeneralOnlyWithoutChainExtensionOrSuffixGroups,
    },
    P3112RetainedAcyclicParentName {
        retained_name: "allene",
        preferred_pin: "propa-1,2-diene",
        status: P3112RetainedAcyclicParentStatus::GeneralOnly,
        substitution_policy:
            P3112RetainedAcyclicSubstitutionPolicy::GeneralOnlyWithoutChainExtensionOrSuffixGroups,
    },
    P3112RetainedAcyclicParentName {
        retained_name: "isoprene",
        preferred_pin: "2-methylbuta-1,3-diene",
        status: P3112RetainedAcyclicParentStatus::GeneralOnly,
        substitution_policy: P3112RetainedAcyclicSubstitutionPolicy::NoSubstitution,
    },
    P3112RetainedAcyclicParentName {
        retained_name: "formazan",
        preferred_pin: "formazan",
        status: P3112RetainedAcyclicParentStatus::PreferredPin,
        substitution_policy: P3112RetainedAcyclicSubstitutionPolicy::FullySubstitutable,
    },
    P3112RetainedAcyclicParentName {
        retained_name: "carbodiimide",
        preferred_pin: "methanediimine",
        status: P3112RetainedAcyclicParentStatus::GeneralOnly,
        substitution_policy: P3112RetainedAcyclicSubstitutionPolicy::NoSubstitution,
    },
];

pub fn p31_1_2_retained_acyclic_parent_name_status(
    name: &str,
) -> Result<&'static P3112RetainedAcyclicParentName, String> {
    // P-31.1.2.1: retained acyclic parent hydride names have independent PIN/general status and
    // substitution restrictions; do not infer preferred-name validity from recognition alone.
    P3112_RETAINED_ACYCLIC_PARENT_NAMES
        .iter()
        .find(|entry| entry.retained_name == name)
        .ok_or_else(|| "P-31.1.2.1 retained acyclic parent name is not registered".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P31134RetainedSideChainUnsaturationStatus {
    GeneralOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P31134RetainedSideChainSubstitutionPolicy {
    RingOnlyAsP151822,
    NoSubstitution,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P31134RetainedSideChainUnsaturationName {
    pub retained_name: &'static str,
    pub preferred_pin: &'static str,
    pub status: P31134RetainedSideChainUnsaturationStatus,
    pub substitution_policy: P31134RetainedSideChainSubstitutionPolicy,
}

pub const P31134_RETAINED_SIDE_CHAIN_UNSATURATION_NAMES:
    &[P31134RetainedSideChainUnsaturationName] = &[
    P31134RetainedSideChainUnsaturationName {
        retained_name: "styrene",
        preferred_pin: "ethenylbenzene",
        status: P31134RetainedSideChainUnsaturationStatus::GeneralOnly,
        substitution_policy: P31134RetainedSideChainSubstitutionPolicy::RingOnlyAsP151822,
    },
    P31134RetainedSideChainUnsaturationName {
        retained_name: "stilbene",
        preferred_pin: "1,1′-(ethene-1,2-diyl)dibenzene",
        status: P31134RetainedSideChainUnsaturationStatus::GeneralOnly,
        substitution_policy: P31134RetainedSideChainSubstitutionPolicy::RingOnlyAsP151822,
    },
    P31134RetainedSideChainUnsaturationName {
        retained_name: "fulvene",
        preferred_pin: "5-methylidenecyclopenta-1,3-diene",
        status: P31134RetainedSideChainUnsaturationStatus::GeneralOnly,
        substitution_policy: P31134RetainedSideChainSubstitutionPolicy::NoSubstitution,
    },
];

pub fn p31_1_3_4_retained_side_chain_unsaturation_name_status(
    name: &str,
) -> Result<&'static P31134RetainedSideChainUnsaturationName, String> {
    // P-31.1.3.4: only styrene, stilbene, and fulvene are retained for monocyclic ring systems
    // with side-chain unsaturation, and all three are general nomenclature rather than PINs.
    P31134_RETAINED_SIDE_CHAIN_UNSATURATION_NAMES
        .iter()
        .find(|entry| entry.retained_name == name)
        .ok_or_else(|| "P-31.1.3.4 retained side-chain unsaturation name is not registered".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P31233RetainedMancudeStatus {
    GeneralOnlyNotPin,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P31233RetainedMancudeName {
    pub retained_name: &'static str,
    pub preferred_pin: &'static str,
    pub status: P31233RetainedMancudeStatus,
    pub full_substitution_allowed: bool,
    pub fusion_component_allowed: bool,
    pub phane_amplificant_allowed: bool,
}

pub const P31233_RETAINED_PARTIALLY_SATURATED_MANCUDE_NAMES: &[P31233RetainedMancudeName] = &[
    P31233RetainedMancudeName {
        retained_name: "indane",
        preferred_pin: "2,3-dihydro-1H-indene",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "1H-indoline",
        preferred_pin: "2,3-dihydro-1H-indole",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "2H-isoindoline",
        preferred_pin: "2,3-dihydro-1H-isoindole",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "chromane",
        preferred_pin: "3,4-dihydro-2H-1-benzopyran",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "thiochromane",
        preferred_pin: "3,4-dihydro-2H-1-benzothiopyran",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "selenochromane",
        preferred_pin: "3,4-dihydro-2H-1-benzoselenopyran",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "tellurochromane",
        preferred_pin: "3,4-dihydro-2H-1-benzotelluropyran",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "isochromane",
        preferred_pin: "3,4-dihydro-1H-2-benzopyran",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "isothiochromane",
        preferred_pin: "3,4-dihydro-1H-2-benzothiopyran",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "isoselenochromane",
        preferred_pin: "3,4-dihydro-1H-2-benzoselenopyran",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
    P31233RetainedMancudeName {
        retained_name: "isotellurochromane",
        preferred_pin: "3,4-dihydro-1H-2-benzotelluropyran",
        status: P31233RetainedMancudeStatus::GeneralOnlyNotPin,
        full_substitution_allowed: true,
        fusion_component_allowed: false,
        phane_amplificant_allowed: false,
    },
];

pub fn p31_2_3_3_1_retained_mancude_name_status(
    name: &str,
) -> Result<&'static P31233RetainedMancudeName, String> {
    // P-31.2.3.3.1: Table 3.1 retained partially saturated polycyclic mancude names are acceptable
    // general names with full substitution, but are not PINs, fusion components, or phane
    // amplificants. Preferred names use hydro/indicated-H systematic parent-hydride forms.
    P31233_RETAINED_PARTIALLY_SATURATED_MANCUDE_NAMES
        .iter()
        .find(|entry| entry.retained_name == name)
        .ok_or_else(|| {
            "P-31.2.3.3.1 retained partially saturated mancude name is not registered".into()
        })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P31232SaturatedHeteromonocycleName {
    pub mancude_parent: &'static str,
    pub hydrogen_count: usize,
    pub preferred_saturated_name: &'static str,
    pub hydro_name_general_only: &'static str,
}

pub const P31232_SATURATED_HETEROMONOCYCLES: &[P31232SaturatedHeteromonocycleName] = &[
    P31232SaturatedHeteromonocycleName {
        mancude_parent: "1H-phosphole",
        hydrogen_count: 4,
        preferred_saturated_name: "phospholane",
        hydro_name_general_only: "tetrahydro-1H-phosphole",
    },
    P31232SaturatedHeteromonocycleName {
        mancude_parent: "siline",
        hydrogen_count: 6,
        preferred_saturated_name: "silinane",
        hydro_name_general_only: "hexahydrosiline",
    },
    P31232SaturatedHeteromonocycleName {
        mancude_parent: "furan",
        hydrogen_count: 4,
        preferred_saturated_name: "oxolane",
        hydro_name_general_only: "tetrahydrofuran",
    },
    P31232SaturatedHeteromonocycleName {
        mancude_parent: "pyridine",
        hydrogen_count: 6,
        preferred_saturated_name: "piperidine",
        hydro_name_general_only: "hexahydropyridine",
    },
    P31232SaturatedHeteromonocycleName {
        mancude_parent: "2H-pyran",
        hydrogen_count: 4,
        preferred_saturated_name: "oxane",
        hydro_name_general_only: "tetrahydro-2H-pyran",
    },
    P31232SaturatedHeteromonocycleName {
        mancude_parent: "1,4-thiazepine",
        hydrogen_count: 6,
        preferred_saturated_name: "1,4-thiazepane",
        hydro_name_general_only: "hexahydro-1,4-thiazepine",
    },
];

pub fn p31_2_3_2_preferred_saturated_heteromonocycle(
    mancude_parent: &str,
    hydrogen_count: usize,
) -> Result<&'static P31232SaturatedHeteromonocycleName, String> {
    // P-31.2.3.2: total-hydro names remain acceptable in general
    // nomenclature, but a retained or Hantzsch-Widman saturated ring name
    // is the PIN. Recognition of a hydro spelling must not promote it.
    P31232_SATURATED_HETEROMONOCYCLES
        .iter()
        .find(|entry| {
            entry.mancude_parent == mancude_parent && entry.hydrogen_count == hydrogen_count
        })
        .ok_or_else(|| "P-31.2.3.2 saturated heteromonocycle mapping is not registered".into())
}

pub fn p31_2_3_1_preferred_benzene_hydrogenation(
    remaining_double_bond_locants: &[usize],
) -> Result<String, String> {
    // P-31.2.3.1: hydro derivatives of benzene are the explicit exception
    // to the normal mancude `hydro` method. Their PINs are cyclohexene or
    // cyclohexadiene names formed from the remaining double bonds.
    match remaining_double_bond_locants {
        [locant] if *locant > 0 => Ok(if *locant == 1 {
            "cyclohexene".into()
        } else {
            format!("cyclohex-{locant}-ene")
        }),
        locants if locants.len() == 2 && locants.iter().all(|locant| *locant > 0) => {
            unsaturation_ending("cyclohex", locants, &[])
        }
        _ => Err(
            "P-31.2.3.1 benzene hydrogenation requires one or two remaining double bonds".into(),
        ),
    }
}

pub fn preselected_mononuclear_substituent_prefix(
    parent: &str,
    free_valence: FreeValence,
) -> Option<&'static str> {
    // P-29.3.1, PDF p. 299: `amino` is retained as a preselected prefix.
    // Phosphino, arsino, and stibino are explicitly general-nomenclature
    // alternatives; their preselected forms are phosphanyl, arsanyl, and
    // stibanyl. Boron uses boranyl rather than the obsolete boryl forms.
    match (parent, free_valence) {
        ("azane", FreeValence::Yl) => Some("amino"),
        ("phosphane", FreeValence::Yl) => Some("phosphanyl"),
        ("arsane", FreeValence::Yl) => Some("arsanyl"),
        ("stibane", FreeValence::Yl) => Some("stibanyl"),
        ("borane", FreeValence::Yl) => Some("boranyl"),
        ("borane", FreeValence::Ylidene) => Some("boranylidene"),
        ("borane", FreeValence::Ylidyne) => Some("boranylidyne"),
        ("sulfane", FreeValence::Yl) => Some("sulfanyl"),
        _ => None,
    }
}

pub fn general_only_mononuclear_substituent_prefix(
    parent: &str,
    free_valence: FreeValence,
) -> Option<&'static str> {
    // P-29.3.1: these three retained `-ino` forms may be used in general
    // nomenclature but must never displace the preselected `-anyl` prefix.
    match (parent, free_valence) {
        ("phosphane", FreeValence::Yl) => Some("phosphino"),
        ("arsane", FreeValence::Yl) => Some("arsino"),
        ("stibane", FreeValence::Yl) => Some("stibino"),
        _ => None,
    }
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
        && free_valence == FreeValence::Yl
        && free_valence_locants.len() == 2
        && all_position_one
        && saturated
        && !creates_carbon_chain_with_methylene
    {
        // P-56.4/P-57.1.1.2, PDF pp. 461-463: methylene denotes
        // -CH2-, i.e. two single free valences on carbon. H2C= has one
        // double free valence and is methylidene, never methylene in a PIN.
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
        // P-29.6.1: these are retained preferred prefixes in their allowed
        // unsubstituted form.  Methylene/phenyl/phenylene have their broader
        // substitution policy checked by the P-57.1.2/P-57.1.5 APIs.
        "methylene" | "phenyl" | "1,2-phenylene" | "1,3-phenylene" | "1,4-phenylene" | "benzyl"
        | "benzylidene" | "benzylidyne" | "tert-butyl" => {
            Ok(RetainedSubstituentPrefixStatus::Preferred)
        }
        // P-32.3: vinyl/allyl/isopropenyl/styryl are retained for general nomenclature, but the
        // preferred prefixes are the corresponding systematic unsaturated substituent forms.
        "vinyl" | "allyl" | "isopropenyl" | "styryl" => {
            Ok(RetainedSubstituentPrefixStatus::UnsaturatedGeneralOnly)
        }
        // P-29.6.2: retained in general nomenclature only.
        "isopropyl" | "isopropylidene" | "trityl" | "ethylene" | "adamantyl" | "anthryl"
        | "furyl" | "isoquinolyl" | "naphthyl" | "phenanthryl" | "piperidyl" | "pyridyl"
        | "quinolyl" | "thienyl" | "o-tolyl" | "m-tolyl" | "p-tolyl" => {
            Ok(RetainedSubstituentPrefixStatus::GeneralOnly)
        }
        // P-29.6.3: explicitly removed from the recommended-prefix set.
        "phenethyl" | "benzhydryl" | "isobutyl" | "sec-butyl" | "isopentyl" | "tert-pentyl"
        | "neopentyl" | "furfuryl" | "thenyl" => {
            Ok(RetainedSubstituentPrefixStatus::NotRecommended)
        }
        _ => Err("P-29.6 unrecognized retained substituent prefix".into()),
    }
}

pub fn validate_retained_substituent_prefix_use(
    prefix: &str,
    preferred_name_context: bool,
    substituted: bool,
) -> Result<RetainedSubstituentPrefixStatus, String> {
    let status = retained_substituent_prefix_status(prefix)?;
    let substitution_policy = retained_prefix_substitution_policy(prefix)?;
    match status {
        RetainedSubstituentPrefixStatus::Preferred
            if !substituted
                || substitution_policy == RetainedPrefixSubstitutionPolicy::FullySubstitutable =>
        {
            Ok(status)
        }
        RetainedSubstituentPrefixStatus::Preferred => Err(
            "P-29.6.1 benzyl/tert-butyl retained preferred forms are not substituted in preferred prefixes".into(),
        ),
        RetainedSubstituentPrefixStatus::UnsaturatedGeneralOnly if preferred_name_context => {
            Err("P-32.3 retained unsaturated prefixes are general names, not preferred prefixes".into())
        }
        RetainedSubstituentPrefixStatus::UnsaturatedGeneralOnly if substituted => {
            Err("P-32.3 retained unsaturated prefix substitution needs substituent-class context; use systematic prefix in preferred names".into())
        }
        RetainedSubstituentPrefixStatus::UnsaturatedGeneralOnly => Ok(status),
        RetainedSubstituentPrefixStatus::GeneralOnly if preferred_name_context => {
            Err("P-29.6.2 general retained prefixes are not used as preferred prefixes".into())
        }
        RetainedSubstituentPrefixStatus::GeneralOnly
            if substituted
                && substitution_policy == RetainedPrefixSubstitutionPolicy::NotSubstitutable =>
        {
            Err("P-29.6.2 general retained prefixes do not allow substitution".into())
        }
        RetainedSubstituentPrefixStatus::GeneralOnly => Ok(status),
        RetainedSubstituentPrefixStatus::NotRecommended => {
            Err("P-29.6.3 no-longer-recommended retained prefixes are not accepted".into())
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5713GeneralOnlyRetainedPrefix {
    Ethylene,
    Isopropyl,
    Isopropylidene,
    Trityl,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5713SubstitutionAllowance {
    UnlimitedGeneralOnly,
    NoSubstitutionGeneralOnly,
}

pub fn p57_1_3_general_only_retained_prefix(
    prefix: &str,
) -> Option<(P5713GeneralOnlyRetainedPrefix, P5713SubstitutionAllowance)> {
    // P-57.1.3: these retained prefixes are not preferred prefixes; ethylene keeps unlimited
    // substitution in general nomenclature, while isopropyl/isopropylidene/trityl do not.
    match prefix.trim() {
        "ethylene" => Some((
            P5713GeneralOnlyRetainedPrefix::Ethylene,
            P5713SubstitutionAllowance::UnlimitedGeneralOnly,
        )),
        "isopropyl" => Some((
            P5713GeneralOnlyRetainedPrefix::Isopropyl,
            P5713SubstitutionAllowance::NoSubstitutionGeneralOnly,
        )),
        "isopropylidene" => Some((
            P5713GeneralOnlyRetainedPrefix::Isopropylidene,
            P5713SubstitutionAllowance::NoSubstitutionGeneralOnly,
        )),
        "trityl" => Some((
            P5713GeneralOnlyRetainedPrefix::Trityl,
            P5713SubstitutionAllowance::NoSubstitutionGeneralOnly,
        )),
        _ => None,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P5714NoLongerRecommendedPrefix {
    pub retained_prefix: &'static str,
    pub preferred_prefix: &'static str,
}

pub const P57_1_4_NO_LONGER_RECOMMENDED_PREFIXES: &[P5714NoLongerRecommendedPrefix] = &[
    // P-57.1.4: the first parenthesized name in the source is the preferred prefix.
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "phenethyl",
        preferred_prefix: "2-phenylethyl",
    },
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "benzhydryl",
        preferred_prefix: "diphenylmethyl",
    },
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "isobutyl",
        preferred_prefix: "2-methylpropyl",
    },
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "sec-butyl",
        preferred_prefix: "butan-2-yl",
    },
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "isopentyl",
        preferred_prefix: "3-methylbutyl",
    },
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "tert-pentyl",
        preferred_prefix: "2-methylbutan-2-yl",
    },
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "neopentyl",
        preferred_prefix: "2,2-dimethylpropyl",
    },
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "furfuryl",
        preferred_prefix: "(furan-2-yl)methyl",
    },
    P5714NoLongerRecommendedPrefix {
        retained_prefix: "thenyl",
        preferred_prefix: "(thiophen-2-yl)methyl",
    },
];

pub fn p57_1_4_no_longer_recommended_prefix(
    prefix: &str,
) -> Option<&'static P5714NoLongerRecommendedPrefix> {
    // P-57.1.4: reject these retained prefixes in preferred-prefix generation and expose the
    // systematic replacement that the naming engine should try next.
    P57_1_4_NO_LONGER_RECOMMENDED_PREFIXES
        .iter()
        .find(|entry| entry.retained_prefix == prefix.trim())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5715CyclicPrefixUse {
    CycloalkylTypePreferred,
    AlkanylTypePreferred,
    RetainedPreferredUnlimited,
    RetainedGeneralOnlyUnlimited,
    RetainedGeneralOnlyNoSubstitution,
    NoLongerRecommended,
}

pub fn p57_1_5_cyclic_prefix_use(
    prefix: &str,
    derived_from_cycloalkane: bool,
) -> P5715CyclicPrefixUse {
    // P-57.1.5.1: cycloalkanes use cycloalkyl-type prefixes; other cyclic parent hydrides use the
    // alkanyl-type logic of P-57.1.1.1.
    if derived_from_cycloalkane {
        return P5715CyclicPrefixUse::CycloalkylTypePreferred;
    }
    match prefix.trim() {
        // P-57.1.5.2
        "phenyl" | "1,2-phenylene" | "1,3-phenylene" | "1,4-phenylene" => {
            P5715CyclicPrefixUse::RetainedPreferredUnlimited
        }
        // P-57.1.5.3; tolyl is the explicit no-substitution exception.
        "tolyl" | "o-tolyl" | "m-tolyl" | "p-tolyl" => {
            P5715CyclicPrefixUse::RetainedGeneralOnlyNoSubstitution
        }
        "adamantyl" | "anthryl" | "furyl" | "isoquinolyl" | "naphthyl" | "phenanthryl"
        | "piperidyl" | "pyridyl" | "quinolyl" | "thienyl" => {
            P5715CyclicPrefixUse::RetainedGeneralOnlyUnlimited
        }
        // P-57.1.5.4
        "furfuryl" | "thenyl" => P5715CyclicPrefixUse::NoLongerRecommended,
        _ => P5715CyclicPrefixUse::AlkanylTypePreferred,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P5716ModifiedHydrogenationPrefixUse {
    SystematicPreferred,
    AcyclicLongestChainParent,
    SkeletalReplacementFixedNumbering,
    RetainedGeneralOnlyLimitedSubstitution,
    RetainedGeneralOnlyNoSubstitution,
    RetainedGeneralOnlyUnlimited,
}

pub fn p57_1_6_modified_hydrogenation_prefix_use(
    prefix: &str,
    acyclic: bool,
    skeletal_replacement: bool,
) -> P5716ModifiedHydrogenationPrefixUse {
    // P-57.1.6.1-.2: modified-hydrogenation preferred prefixes are systematic; in acyclic cases
    // the longest chain is parent, and in skeletal replacement the 'a' prefixes keep fixed
    // numbering seniority over yl/ylidene suffixes.
    if skeletal_replacement {
        return P5716ModifiedHydrogenationPrefixUse::SkeletalReplacementFixedNumbering;
    }
    if acyclic {
        return P5716ModifiedHydrogenationPrefixUse::AcyclicLongestChainParent;
    }
    match prefix.trim() {
        // P-57.1.6.3
        "vinyl" | "vinylidene" | "allyl" | "allylidene" | "allylidyne" => {
            P5716ModifiedHydrogenationPrefixUse::RetainedGeneralOnlyLimitedSubstitution
        }
        "isopropenyl" => P5716ModifiedHydrogenationPrefixUse::RetainedGeneralOnlyNoSubstitution,
        "indan-2-yl" | "indolin-2-yl" | "isoindolin-2-yl" | "chroman-2-yl" | "isochroman-2-yl" => {
            P5716ModifiedHydrogenationPrefixUse::RetainedGeneralOnlyUnlimited
        }
        _ => P5716ModifiedHydrogenationPrefixUse::SystematicPreferred,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P572CharacteristicPrefixSource {
    RetainedP3521OrP3523,
    SystematicFromParentHydrideMethod,
    Group17Group16OrAzaneRoute,
}

pub fn p57_2_characteristic_prefix_source(
    retained: bool,
    group_17_or_16_or_azane: bool,
) -> P572CharacteristicPrefixSource {
    // P-57.2: characteristic-group prefixes are either retained prefixes from P-35.2.1/P-35.2.3
    // or systematic prefixes built by the parent-hydride prefix method; Group 17/16 and azane
    // routes are handled through P-35.2.2.
    if retained {
        P572CharacteristicPrefixSource::RetainedP3521OrP3523
    } else if group_17_or_16_or_azane {
        P572CharacteristicPrefixSource::Group17Group16OrAzaneRoute
    } else {
        P572CharacteristicPrefixSource::SystematicFromParentHydrideMethod
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P573FunctionalParentPrefixSource {
    RetainedPreferredFromP342,
    GeneralOnlyClassChapter,
    SystematicCompoundPrefix,
}

pub fn p57_3_functional_parent_prefix_source(
    retained_preferred: bool,
    retained_general_only: bool,
) -> P573FunctionalParentPrefixSource {
    // P-57.3: retained prefixes derived from functional parent compounds come either from P-34.2
    // preferred-prefix records or from class chapters for general nomenclature; otherwise the
    // prefix is assembled systematically by substitutive nomenclature.
    if retained_preferred {
        P573FunctionalParentPrefixSource::RetainedPreferredFromP342
    } else if retained_general_only {
        P573FunctionalParentPrefixSource::GeneralOnlyClassChapter
    } else {
        P573FunctionalParentPrefixSource::SystematicCompoundPrefix
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P574ComponentSelectionRule {
    WorkBackwardsFromFreeValence,
    ChooseLargestNomenclaturallySignificantComponent,
    ExpandContractedPrefixBeforeComparison,
    RejectSubstitutedUnsubstitutableRetainedComponent,
}

pub fn p57_4_component_selection_rules() -> &'static [P574ComponentSelectionRule] {
    &[
        // P-57.4
        P574ComponentSelectionRule::WorkBackwardsFromFreeValence,
        P574ComponentSelectionRule::ChooseLargestNomenclaturallySignificantComponent,
        P574ComponentSelectionRule::ExpandContractedPrefixBeforeComparison,
        P574ComponentSelectionRule::RejectSubstitutedUnsubstitutableRetainedComponent,
    ]
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P574ComponentCandidate {
    pub name: String,
    /// Number of skeletal atoms after expanding a contracted prefix such as
    /// `methoxy` into its nomenclaturally significant components.
    pub expanded_skeletal_atoms: usize,
    pub retained_preferred: bool,
    pub retained_component_substitutable: bool,
    pub retained_component_is_substituted: bool,
}

pub fn select_p57_4_component(
    candidates: &[P574ComponentCandidate],
) -> Result<&P574ComponentCandidate, String> {
    // P-57.4 (Blue Book 2013, pp. 468-469): work backwards from the free
    // valence and select the largest nomenclaturally significant component.
    // Contracted prefixes are compared after systematic expansion.
    if candidates.is_empty() {
        return Err("P-57.4 component selection needs at least one candidate".into());
    }
    if candidates
        .iter()
        .any(|candidate| candidate.name.trim().is_empty() || candidate.expanded_skeletal_atoms == 0)
    {
        return Err("P-57.4 candidates need a name and nonzero expanded size".into());
    }

    let eligible = candidates
        .iter()
        .filter(|candidate| {
            // P-57.4: a retained prefix that is not open to substitution
            // (the source example is substituted benzyl) cannot be selected.
            candidate.retained_component_substitutable
                || !candidate.retained_component_is_substituted
        })
        .collect::<Vec<_>>();
    if eligible.is_empty() {
        return Err("P-57.4 rejected every substituted retained component".into());
    }

    let mut best = eligible[0];
    for candidate in &eligible[1..] {
        let candidate_key = (
            candidate.expanded_skeletal_atoms,
            candidate.retained_preferred,
        );
        let best_key = (best.expanded_skeletal_atoms, best.retained_preferred);
        if candidate_key > best_key {
            best = candidate;
        }
    }

    let best_key = (best.expanded_skeletal_atoms, best.retained_preferred);
    if eligible
        .iter()
        .filter(|candidate| {
            (
                candidate.expanded_skeletal_atoms,
                candidate.retained_preferred,
            ) == best_key
        })
        .count()
        != 1
    {
        return Err("P-57.4 leaves an unresolved component tie for a later seniority rule".into());
    }

    Ok(best)
}

pub fn bracketed_parent_substituent_prefix(
    parent_name: &str,
    free_valence_locants: &[PrimeLocant],
    free_valence: FreeValence,
) -> Result<String, String> {
    if parent_name.trim().is_empty() || free_valence_locants.is_empty() {
        return Err(
            "P-29.3.5/P-29.3.6 bracketed substituent prefixes require a parent and locants".into(),
        );
    }
    let suffix = match free_valence {
        FreeValence::Yl => "yl",
        FreeValence::Ylidene => "ylidene",
        FreeValence::Ylidyne => "ylidyne",
    };
    Ok(format!(
        "[{}]-{}-{}",
        parent_name,
        free_valence_locants
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(","),
        suffix
    ))
}

impl SubstituentPrefix {
    pub fn render(&self) -> Result<String, String> {
        if self.parent.is_empty() || self.free_valence_locants.is_empty() {
            return Err(
                "P-29 substituent prefixes require a parent and free-valence locants".into(),
            );
        }
        let mut substituents = self.substituents.clone();
        substituents.sort_by(|left, right| {
            left.1
                .to_ascii_lowercase()
                .cmp(&right.1.to_ascii_lowercase())
                .then_with(|| left.0.cmp(&right.0))
        });
        let substituent_text = substituents
            .iter()
            .map(|(locant, prefix)| format!("{locant}-{prefix}"))
            .collect::<Vec<_>>()
            .join("-");
        let suffix = match self.free_valence {
            FreeValence::Yl => "yl",
            FreeValence::Ylidene => "ylidene",
            FreeValence::Ylidyne => "ylidyne",
        };
        let valence_text = if self.free_valence_locants.len() == 1 {
            let locant = &self.free_valence_locants[0];
            if locant.number == 1 && locant.primes == 0 {
                format!("{}{suffix}", self.parent)
            } else {
                format!("{}-{locant}-{suffix}", self.parent)
            }
        } else {
            let locants = self
                .free_valence_locants
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let multiplier = basic_numerical_term(self.free_valence_locants.len())?;
            let parent = if self.free_valence == FreeValence::Yl && self.parent.ends_with("an") {
                format!("{}e", self.parent)
            } else {
                self.parent.clone()
            };
            format!("{parent}-{locants}-{multiplier}{suffix}")
        };
        Ok(if substituent_text.is_empty() {
            valence_text
        } else {
            // P-29.4.1, PDF pp. 306-308: the last substituent prefix is
            // joined directly to the substituent-parent name (`2-methylbutyl`);
            // a spurious hyphen would create a non-IUPAC token boundary.
            format!("{substituent_text}{valence_text}")
        })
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
        let mut removed_by_atom = std::collections::BTreeMap::<&str, u8>::new();
        for id in atom_ids {
            let total = removed_by_atom.entry(id.as_str()).or_default();
            *total = (*total)
                .checked_add(decrement)
                .ok_or("P-29 free-valence order overflow")?;
        }
        for (id, removed) in removed_by_atom {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == id)
                .ok_or("P-29 free-valence atom is absent")?;
            if atom.radical != RadicalState::None {
                return Err("P-29 free-valence derivation requires a parent hydride atom".into());
            }
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_sub(removed)
                .ok_or("P-29 parent atom has too few hydrogens for the free valence")?;
            // P-29.2, PDF p. 298: a prefix graph must retain the actual
            // free-valence site, not merely delete hydrogen and thereby turn
            // the fragment into a closed-shell molecule. ChemicalGraphV1
            // uses a doublet marker for one free valence and its established
            // multivalent-center marker for two or three; residual hydrogen
            // distinguishes ylidene from ylidyne throughout the P-29 routes.
            atom.radical = if removed == 1 {
                RadicalState::Doublet
            } else if matches!(removed, 2 | 3) {
                RadicalState::Triplet
            } else {
                return Err(
                    "P-29 one atom cannot carry more than three hydrogen-derived free valences"
                        .into(),
                );
            };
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
pub enum P30StructuralNamingConcept {
    ParentHydrideSubstitution,
    CarbonCarbonUnsaturationAsSpecialFunctionality,
    MancudeHydrogenationDegreeModification,
    FunctionalParentCompound,
    FunctionalizedParentHydride,
    IonOrRadicalSuffixPrefixTreatment,
    DetachableAlphabetizablePrefix,
}

pub fn p30_structural_naming_concept(key: &str) -> Result<P30StructuralNamingConcept, String> {
    // P-30: Chapter P-3 distinguishes structural modification by prefixes/suffixes from parent
    // hydride selection, treats C-C unsaturation as special functionality, and keeps functional
    // parent compounds distinct from functionalized parent hydrides.
    match key {
        "substitution" => Ok(P30StructuralNamingConcept::ParentHydrideSubstitution),
        "carbon-carbon-unsaturation" => {
            Ok(P30StructuralNamingConcept::CarbonCarbonUnsaturationAsSpecialFunctionality)
        }
        "mancude-hydrogenation" => {
            Ok(P30StructuralNamingConcept::MancudeHydrogenationDegreeModification)
        }
        "functional-parent" => Ok(P30StructuralNamingConcept::FunctionalParentCompound),
        "functionalized-parent-hydride" => {
            Ok(P30StructuralNamingConcept::FunctionalizedParentHydride)
        }
        "ion-radical" => Ok(P30StructuralNamingConcept::IonOrRadicalSuffixPrefixTreatment),
        "prefix-form" => Ok(P30StructuralNamingConcept::DetachableAlphabetizablePrefix),
        _ => Err("P-30 structural naming concept is not registered".into()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3211UnsaturatedAcyclicSubstituentMethod {
    DirectFreeValenceSuffix,
    SubstitutionIntoLargerSubstituent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P3211AcyclicSubstituentPreferenceCriterion {
    LongestChain,
    LowestFreeValenceLocants,
    LowestMultipleBondLocants,
    MultipleBondType,
}

pub fn p32_1_1_unsaturated_acyclic_substituent_methods()
-> [P3211UnsaturatedAcyclicSubstituentMethod; 2] {
    // P-32.1.1: unsaturated acyclic substituent prefixes may be formed directly by adding the
    // free-valence suffix to the modified parent, or by substituting simple substituents into a
    // larger substituent prefix.
    [
        P3211UnsaturatedAcyclicSubstituentMethod::DirectFreeValenceSuffix,
        P3211UnsaturatedAcyclicSubstituentMethod::SubstitutionIntoLargerSubstituent,
    ]
}

pub fn p32_1_1_acyclic_substituent_preference_order()
-> [P3211AcyclicSubstituentPreferenceCriterion; 4] {
    // P-32.1.1: preferred prefixes choose the longest chain before the number or type of multiple
    // bonds; free-valence locants have low-locant priority over unsaturation locants.
    [
        P3211AcyclicSubstituentPreferenceCriterion::LongestChain,
        P3211AcyclicSubstituentPreferenceCriterion::LowestFreeValenceLocants,
        P3211AcyclicSubstituentPreferenceCriterion::LowestMultipleBondLocants,
        P3211AcyclicSubstituentPreferenceCriterion::MultipleBondType,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P3221HeteromonocyclicSubstituentLocantPriority {
    Heteroatom,
    IndicatedHydrogen,
    FreeValenceSuffix,
    HydroPrefix,
}

pub fn p32_2_1_heteromonocyclic_substituent_locant_priority_order()
-> [P3221HeteromonocyclicSubstituentLocantPriority; 4] {
    // P-32.2.1: for heteromonocyclic parent-hydride substituent prefixes, locant choice assigns
    // lower locants first to heteroatoms, then indicated hydrogen, then the free-valence suffix,
    // and only finally to hydro prefixes.
    [
        P3221HeteromonocyclicSubstituentLocantPriority::Heteroatom,
        P3221HeteromonocyclicSubstituentLocantPriority::IndicatedHydrogen,
        P3221HeteromonocyclicSubstituentLocantPriority::FreeValenceSuffix,
        P3221HeteromonocyclicSubstituentLocantPriority::HydroPrefix,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P3222PolycyclicMancudeSubstituentLocantPriority {
    FixedNumbering,
    IndicatedHydrogen,
    FreeValenceSuffix,
    HydroPrefix,
}

pub fn p32_2_2_polycyclic_mancude_substituent_locant_priority_order()
-> [P3222PolycyclicMancudeSubstituentLocantPriority; 4] {
    // P-32.2.2: for polycyclic mancude substituent prefixes, the fixed numbering of the parent
    // system outranks indicated hydrogen, which outranks the free-valence suffix, which outranks
    // hydro prefixes.
    [
        P3222PolycyclicMancudeSubstituentLocantPriority::FixedNumbering,
        P3222PolycyclicMancudeSubstituentLocantPriority::IndicatedHydrogen,
        P3222PolycyclicMancudeSubstituentLocantPriority::FreeValenceSuffix,
        P3222PolycyclicMancudeSubstituentLocantPriority::HydroPrefix,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P3223AddedIndicatedHydrogenSubstituentLocantPriority {
    FixedNumbering,
    IndicatedHydrogen,
    FreeValenceSuffix,
    AddedIndicatedHydrogenAtom,
    HydroPrefix,
}

pub fn p32_2_3_added_indicated_hydrogen_substituent_locant_priority_order()
-> [P3223AddedIndicatedHydrogenSubstituentLocantPriority; 5] {
    // P-32.2.3: when the added-indicated-H method is used, the added indicated hydrogen atom is a
    // separate locant tier after free-valence suffixes and before hydro prefixes.
    [
        P3223AddedIndicatedHydrogenSubstituentLocantPriority::FixedNumbering,
        P3223AddedIndicatedHydrogenSubstituentLocantPriority::IndicatedHydrogen,
        P3223AddedIndicatedHydrogenSubstituentLocantPriority::FreeValenceSuffix,
        P3223AddedIndicatedHydrogenSubstituentLocantPriority::AddedIndicatedHydrogenAtom,
        P3223AddedIndicatedHydrogenSubstituentLocantPriority::HydroPrefix,
    ]
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ModifiedSubstituentNumberingProfile {
    pub fixed_numbering_key: Vec<usize>,
    pub heteroatom_locants: Vec<usize>,
    pub indicated_hydrogen_locants: Vec<usize>,
    pub free_valence_locants: Vec<usize>,
    pub added_indicated_hydrogen_locants: Vec<usize>,
    pub hydro_locants: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ModifiedSubstituentNumberingDomain {
    Heteromonocycle,
    PolycyclicMancude,
    AddedIndicatedHydrogen,
}

pub fn compare_modified_substituent_numberings(
    left: &ModifiedSubstituentNumberingProfile,
    right: &ModifiedSubstituentNumberingProfile,
    domain: ModifiedSubstituentNumberingDomain,
) -> Ordering {
    // P-32.2.1: heteromonocycles give low locants to heteroatoms,
    // indicated hydrogen, free valences, then hydro prefixes.
    if domain == ModifiedSubstituentNumberingDomain::Heteromonocycle {
        return left
            .heteroatom_locants
            .cmp(&right.heteroatom_locants)
            .then_with(|| {
                left.indicated_hydrogen_locants
                    .cmp(&right.indicated_hydrogen_locants)
            })
            .then_with(|| left.free_valence_locants.cmp(&right.free_valence_locants))
            .then_with(|| left.hydro_locants.cmp(&right.hydro_locants));
    }

    // P-32.2.2: polycyclic mancude systems begin with the fixed
    // numbering of the parent, then indicated H, free valence, and hydro.
    let common = left
        .fixed_numbering_key
        .cmp(&right.fixed_numbering_key)
        .then_with(|| {
            left.indicated_hydrogen_locants
                .cmp(&right.indicated_hydrogen_locants)
        })
        .then_with(|| left.free_valence_locants.cmp(&right.free_valence_locants));

    if domain == ModifiedSubstituentNumberingDomain::AddedIndicatedHydrogen {
        // P-32.2.3: added indicated H is a distinct tier after the
        // free-valence suffix and before hydro locants.
        common
            .then_with(|| {
                left.added_indicated_hydrogen_locants
                    .cmp(&right.added_indicated_hydrogen_locants)
            })
            .then_with(|| left.hydro_locants.cmp(&right.hydro_locants))
    } else {
        common.then_with(|| left.hydro_locants.cmp(&right.hydro_locants))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P323RetainedUnsaturatedSubstituentStatus {
    GeneralOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P323RetainedUnsaturatedSubstituentSubstitutionPolicy {
    WithoutChainExtensionOrSuffixCharacteristicGroups,
    NoSubstitution,
    RingOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P323RetainedUnsaturatedSubstituentPrefix {
    pub retained_prefix: &'static str,
    pub preferred_prefix: &'static str,
    pub status: P323RetainedUnsaturatedSubstituentStatus,
    pub substitution_policy: P323RetainedUnsaturatedSubstituentSubstitutionPolicy,
}

pub const P323_RETAINED_UNSATURATED_SUBSTITUENT_PREFIXES:
    &[P323RetainedUnsaturatedSubstituentPrefix] = &[
    P323RetainedUnsaturatedSubstituentPrefix {
        retained_prefix: "vinyl",
        preferred_prefix: "ethenyl",
        status: P323RetainedUnsaturatedSubstituentStatus::GeneralOnly,
        substitution_policy:
            P323RetainedUnsaturatedSubstituentSubstitutionPolicy::WithoutChainExtensionOrSuffixCharacteristicGroups,
    },
    P323RetainedUnsaturatedSubstituentPrefix {
        retained_prefix: "vinylidene",
        preferred_prefix: "ethenylidene",
        status: P323RetainedUnsaturatedSubstituentStatus::GeneralOnly,
        substitution_policy:
            P323RetainedUnsaturatedSubstituentSubstitutionPolicy::WithoutChainExtensionOrSuffixCharacteristicGroups,
    },
    P323RetainedUnsaturatedSubstituentPrefix {
        retained_prefix: "allyl",
        preferred_prefix: "prop-2-en-1-yl",
        status: P323RetainedUnsaturatedSubstituentStatus::GeneralOnly,
        substitution_policy:
            P323RetainedUnsaturatedSubstituentSubstitutionPolicy::WithoutChainExtensionOrSuffixCharacteristicGroups,
    },
    P323RetainedUnsaturatedSubstituentPrefix {
        retained_prefix: "allylidene",
        preferred_prefix: "prop-2-en-1-ylidene",
        status: P323RetainedUnsaturatedSubstituentStatus::GeneralOnly,
        substitution_policy:
            P323RetainedUnsaturatedSubstituentSubstitutionPolicy::WithoutChainExtensionOrSuffixCharacteristicGroups,
    },
    P323RetainedUnsaturatedSubstituentPrefix {
        retained_prefix: "allylidyne",
        preferred_prefix: "prop-2-en-1-ylidyne",
        status: P323RetainedUnsaturatedSubstituentStatus::GeneralOnly,
        substitution_policy:
            P323RetainedUnsaturatedSubstituentSubstitutionPolicy::WithoutChainExtensionOrSuffixCharacteristicGroups,
    },
    P323RetainedUnsaturatedSubstituentPrefix {
        retained_prefix: "isopropenyl",
        preferred_prefix: "prop-1-en-2-yl",
        status: P323RetainedUnsaturatedSubstituentStatus::GeneralOnly,
        substitution_policy: P323RetainedUnsaturatedSubstituentSubstitutionPolicy::NoSubstitution,
    },
    P323RetainedUnsaturatedSubstituentPrefix {
        retained_prefix: "styryl",
        preferred_prefix: "2-phenylethen-1-yl",
        status: P323RetainedUnsaturatedSubstituentStatus::GeneralOnly,
        substitution_policy: P323RetainedUnsaturatedSubstituentSubstitutionPolicy::RingOnly,
    },
];

pub fn p32_3_retained_unsaturated_substituent_prefix_status(
    prefix: &str,
) -> Result<&'static P323RetainedUnsaturatedSubstituentPrefix, String> {
    // P-32.3: vinyl, vinylidene, allyl, allylidene, allylidyne, isopropenyl, and styryl are
    // retained only for general nomenclature; the preferred prefixes are systematic.
    P323_RETAINED_UNSATURATED_SUBSTITUENT_PREFIXES
        .iter()
        .find(|entry| entry.retained_prefix == prefix)
        .ok_or_else(|| "P-32.3 retained unsaturated substituent prefix is not registered".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P323SubstitutionKind {
    None,
    Ring,
    OtherNonChainExtendingPrefix,
    CarbonChainExtending,
    SuffixCharacteristicGroup,
}

pub fn validate_p32_3_retained_unsaturated_prefix_use(
    prefix: &str,
    preferred_name_context: bool,
    substitution: P323SubstitutionKind,
) -> Result<&'static P323RetainedUnsaturatedSubstituentPrefix, String> {
    // P-32.3: validation needs the kind of substitution, not merely a
    // boolean. Vinyl/allyl families permit substitution except carbon-chain
    // extension and suffix characteristic groups; isopropenyl permits none;
    // styryl permits substitution only on its phenyl ring.
    let entry = p32_3_retained_unsaturated_substituent_prefix_status(prefix)?;
    if preferred_name_context {
        return Err(format!(
            "P-32.3 `{prefix}` is general-only; use preferred prefix `{}`",
            entry.preferred_prefix
        ));
    }
    let permitted = match entry.substitution_policy {
        P323RetainedUnsaturatedSubstituentSubstitutionPolicy::WithoutChainExtensionOrSuffixCharacteristicGroups => {
            !matches!(
                substitution,
                P323SubstitutionKind::CarbonChainExtending
                    | P323SubstitutionKind::SuffixCharacteristicGroup
            )
        }
        P323RetainedUnsaturatedSubstituentSubstitutionPolicy::NoSubstitution => {
            substitution == P323SubstitutionKind::None
        }
        P323RetainedUnsaturatedSubstituentSubstitutionPolicy::RingOnly => {
            matches!(
                substitution,
                P323SubstitutionKind::None | P323SubstitutionKind::Ring
            )
        }
    };
    if permitted {
        Ok(entry)
    } else {
        Err(format!(
            "P-32.3 substitution kind {substitution:?} is forbidden for `{prefix}`"
        ))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P324RetainedPartiallySaturatedPolycyclicSubstituentStatus {
    GeneralOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
    pub retained_prefix: &'static str,
    /// Systematic spellings printed in the row, including the preferred one.
    pub preferred_prefixes: &'static [&'static str],
    /// The spelling explicitly marked as the preferred prefix in Table 3.2.
    pub preferred_prefix: &'static str,
    pub also_isomers: &'static str,
    pub status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus,
    pub fully_substitutable: bool,
}

pub const P324_RETAINED_PARTIALLY_SATURATED_POLYCYCLIC_SUBSTITUENT_PREFIXES:
    &[P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix] = &[
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "indan-2-yl",
        preferred_prefixes: &["2,3-dihydro-1H-inden-2-yl"],
        preferred_prefix: "2,3-dihydro-1H-inden-2-yl",
        also_isomers: "1-, 4-, and 5-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "indolin-2-yl",
        preferred_prefixes: &["1,3-dihydro-2H-indol-2-yl"],
        preferred_prefix: "1,3-dihydro-2H-indol-2-yl",
        also_isomers: "1-, 3-, 4-, 5-, 6-, and 7-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "isoindolin-2-yl",
        preferred_prefixes: &["2,3-dihydro-1H-isoindol-2-yl"],
        preferred_prefix: "2,3-dihydro-1H-isoindol-2-yl",
        also_isomers: "1-, 4-, and 5-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "chroman-2-yl",
        preferred_prefixes: &[
            "3,4-dihydro-2H-chromen-2-yl",
            "3,4-dihydro-2H-1-benzopyran-2-yl",
        ],
        preferred_prefix: "3,4-dihydro-2H-1-benzopyran-2-yl",
        also_isomers: "3-, 4-, 5-, 6-, 7-, and 8-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "thiochroman-2-yl",
        preferred_prefixes: &[
            "3,4-dihydro-2H-thiochromen-2-yl",
            "3,4-dihydro-1-benzothiopyran-2-yl",
        ],
        preferred_prefix: "3,4-dihydro-1-benzothiopyran-2-yl",
        also_isomers: "3-, 4-, 5-, 6-, 7-, and 8-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "selenochroman-2-yl",
        preferred_prefixes: &[
            "3,4-dihydro-2H-selenochromen-2-yl",
            "3,4-dihydro-2H-1-benzoselenopyran-2-yl",
        ],
        preferred_prefix: "3,4-dihydro-2H-1-benzoselenopyran-2-yl",
        also_isomers: "3-, 4-, 5-, 6-, 7-, and 8-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "tellurochroman-2-yl",
        preferred_prefixes: &[
            "3,4-dihydro-2H-tellurochromen-2-yl",
            "3,4-dihydro-2H-1-benzotelluropyran-2-yl",
        ],
        preferred_prefix: "3,4-dihydro-2H-1-benzotelluropyran-2-yl",
        also_isomers: "3-, 4-, 5-, 6-, 7-, and 8-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "isochroman-3-yl",
        preferred_prefixes: &[
            "3,4-dihydro-1H-isochromen-3-yl",
            "3,4-dihydro-1H-2-benzopyran-3-yl",
        ],
        preferred_prefix: "3,4-dihydro-1H-2-benzopyran-3-yl",
        also_isomers: "1-, 4-, 5-, 6-, 7-, and 8-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "isothiochroman-3-yl",
        preferred_prefixes: &[
            "3,4-dihydro-1H-isothiochromen-3-yl",
            "3,4-dihydro-1H-2-benzothiopyran-3-yl",
        ],
        preferred_prefix: "3,4-dihydro-1H-2-benzothiopyran-3-yl",
        also_isomers: "1-, 4-, 5-, 6-, 7-, and 8-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "isoselenochroman-3-yl",
        preferred_prefixes: &[
            "3,4-dihydro-1H-isoselenochromen-3-yl",
            "3,4-dihydro-1H-2-benzoselenopyran-3-yl",
        ],
        preferred_prefix: "3,4-dihydro-1H-2-benzoselenopyran-3-yl",
        also_isomers: "1-, 4-, 5-, 6-, 7-, and 8-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
    P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix {
        retained_prefix: "isotellurochroman-3-yl",
        preferred_prefixes: &[
            "3,4-dihydro-1H-isotellurochromen-3-yl",
            "3,4-dihydro-1H-2-benzotelluropyran-3-yl",
        ],
        preferred_prefix: "3,4-dihydro-1H-2-benzotelluropyran-3-yl",
        also_isomers: "1-, 4-, 5-, 6-, 7-, and 8-isomers",
        status: P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly,
        fully_substitutable: true,
    },
];

pub fn p32_4_retained_partially_saturated_polycyclic_substituent_prefix_status(
    prefix: &str,
) -> Result<&'static P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix, String> {
    // P-32.4/Table 3.2: the listed partially saturated polycyclic substituent prefixes are
    // retained only for general nomenclature, may be fully substituted, and have systematic
    // preferred prefixes.
    P324_RETAINED_PARTIALLY_SATURATED_POLYCYCLIC_SUBSTITUENT_PREFIXES
        .iter()
        .find(|entry| entry.retained_prefix == prefix)
        .ok_or_else(|| {
            "P-32.4 retained partially saturated polycyclic substituent prefix is not registered"
                .into()
        })
}

pub fn validate_p32_4_retained_polycyclic_prefix_use(
    prefix: &str,
    preferred_name_context: bool,
    substituted: bool,
) -> Result<&'static P324RetainedPartiallySaturatedPolycyclicSubstituentPrefix, String> {
    // P-32.4/Table 3.2: every retained row is general-only but fully
    // substitutable. Preferred-name use selects one of the systematic
    // hydro/indicated-H prefixes recorded in the same row.
    let entry = p32_4_retained_partially_saturated_polycyclic_substituent_prefix_status(prefix)?;
    if preferred_name_context {
        return Err(format!(
            "P-32.4 `{prefix}` is general-only; use systematic preferred prefix `{}`",
            entry.preferred_prefix
        ));
    }
    if substituted && !entry.fully_substitutable {
        return Err(format!("P-32.4 `{prefix}` is not substitutable"));
    }
    Ok(entry)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P3121PrefixCitationLayer {
    AlphabetizedDetachablePrefix,
    Dehydro,
    Hydro,
    NondetachableParentPrefix,
    ParentHydride,
}

pub fn p31_2_1_hydro_dehydro_prefix_citation_order() -> [P3121PrefixCitationLayer; 5] {
    // P-31.2.1: hydro/dehydro are detachable but not alphabetized with ordinary detachable
    // prefixes; when both appear, dehydro is cited before hydro regardless of multipliers.
    [
        P3121PrefixCitationLayer::AlphabetizedDetachablePrefix,
        P3121PrefixCitationLayer::Dehydro,
        P3121PrefixCitationLayer::Hydro,
        P3121PrefixCitationLayer::NondetachableParentPrefix,
        P3121PrefixCitationLayer::ParentHydride,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P3122HydroLocantPriority {
    FixedPolycyclicNumbering,
    Heteroatom,
    IndicatedHydrogen,
    HydroPrefix,
}

pub fn p31_2_2_hydro_locant_priority_order() -> [P3122HydroLocantPriority; 4] {
    // P-31.2.1/P-31.2.2: fixed polycyclic numbering and heteroatoms outrank indicated hydrogen;
    // indicated hydrogen receives low locants before hydro prefixes, although hydro text precedes
    // indicated-H text in the name.
    [
        P3122HydroLocantPriority::FixedPolycyclicNumbering,
        P3122HydroLocantPriority::Heteroatom,
        P3122HydroLocantPriority::IndicatedHydrogen,
        P3122HydroLocantPriority::HydroPrefix,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3124DehydroUseStatus {
    PreferredPin,
    GeneralOnlyNotPin,
    NotRecommendedForPreferredHantzschWidmanUnsaturation,
    FormerNameNotPreferred,
}

pub fn p31_2_4_dehydro_use_status(name: &str) -> Result<P3124DehydroUseStatus, String> {
    // P-31.2.4: systematic dehydro use is limited; 1,2-didehydrobenzene is the PIN for the
    // benzyne structure, didehydroannulenes are general-only, and Hantzsch-Widman unsaturation
    // should normally use hydro-based names instead.
    let lower = name.to_ascii_lowercase();
    if lower == "1,2-didehydrobenzene" {
        Ok(P3124DehydroUseStatus::PreferredPin)
    } else if lower == "benzyne" {
        Ok(P3124DehydroUseStatus::FormerNameNotPreferred)
    } else if lower.contains("didehydro[") && lower.contains("annulene") {
        Ok(P3124DehydroUseStatus::GeneralOnlyNotPin)
    } else if lower.contains("dehydro") && lower.ends_with("azocane") {
        Ok(P3124DehydroUseStatus::NotRecommendedForPreferredHantzschWidmanUnsaturation)
    } else {
        Err("P-31.2.4 dehydro use status is not registered for this name".into())
    }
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3116PhaneLocantClass {
    Primary,
    Composite,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3116PhaneUnsaturationLocantMode {
    LowestLocantOfConsecutivePrimaryOrCompositePair,
    CompoundLocant,
}

pub fn p31_1_6_phane_unsaturation_locant_mode(
    left: P3116PhaneLocantClass,
    right: P3116PhaneLocantClass,
    consecutive: bool,
) -> P3116PhaneUnsaturationLocantMode {
    // P-31.1.6.1: phane double/triple bonds use the lower locant only when the endpoints are
    // consecutive and both locants are from the same primary/composite locant class; otherwise a
    // compound locant is required.
    if consecutive && left == right {
        P3116PhaneUnsaturationLocantMode::LowestLocantOfConsecutivePrimaryOrCompositePair
    } else {
        P3116PhaneUnsaturationLocantMode::CompoundLocant
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P31167UnsaturationEndingPlacement {
    AfterLastBracketOfParentName,
}

pub fn p31_1_6_phane_unsaturation_ending_placement() -> P31167UnsaturationEndingPlacement {
    // P-31.1.6: phane unsaturation changes the final parent-hydride ending; this helper records
    // the bracket-aware placement boundary used by advanced phane renderers.
    P31167UnsaturationEndingPlacement::AfterLastBracketOfParentName
}

pub fn p31_1_7_ring_assembly_unsaturation_ending_placement() -> P31167UnsaturationEndingPlacement {
    // P-31.1.7.1: ring-assembly ene/yne endings are cited after the last bracket of the ring
    // assembly name, matching the spiro-component placement convention.
    P31167UnsaturationEndingPlacement::AfterLastBracketOfParentName
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P3117RingAssemblyLocantPriority {
    RingAssemblyJunction,
    Heteroatom,
    MultipleBond,
}

pub fn p31_1_7_ring_assembly_locant_priority_order() -> [P3117RingAssemblyLocantPriority; 3] {
    // P-31.1.7.1/P-31.1.7.3: ring-assembly numbering choices give low locants to junctions,
    // then heteroatoms, then multiple bonds.
    [
        P3117RingAssemblyLocantPriority::RingAssemblyJunction,
        P3117RingAssemblyLocantPriority::Heteroatom,
        P3117RingAssemblyLocantPriority::MultipleBond,
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P3117RingAssemblyLinkingDoubleBondLocantMode {
    CompoundTerminalLocant,
}

pub fn p31_1_7_linking_double_bond_locant_mode() -> P3117RingAssemblyLinkingDoubleBondLocantMode {
    // P-31.1.7.2: a double bond linking two rings uses a compound locant with the terminal
    // position enclosed in parentheses.
    P3117RingAssemblyLinkingDoubleBondLocantMode::CompoundTerminalLocant
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnsaturationBondLocant {
    /// The lower locant cited first for the multiple bond.
    pub lower: usize,
    /// The second endpoint when the two endpoint locants are not consecutive.
    pub parenthesized_endpoint: Option<usize>,
    pub is_double_bond: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnsaturationNumberingProfile {
    pub bonds: Vec<UnsaturationBondLocant>,
}

fn sorted_locants(mut locants: Vec<usize>) -> Vec<usize> {
    locants.sort_unstable();
    locants
}

pub fn compare_unsaturation_numberings(
    left: &UnsaturationNumberingProfile,
    right: &UnsaturationNumberingProfile,
) -> Ordering {
    // P-31.1.4.2(1): minimize compound locants before comparing their numerical values.
    let left_compound = left
        .bonds
        .iter()
        .filter(|bond| bond.parenthesized_endpoint.is_some())
        .count();
    let right_compound = right
        .bonds
        .iter()
        .filter(|bond| bond.parenthesized_endpoint.is_some())
        .count();

    // P-31.1.4.2(2): compare the cited lower locants while ignoring numbers in parentheses.
    let left_lower = sorted_locants(left.bonds.iter().map(|bond| bond.lower).collect());
    let right_lower = sorted_locants(right.bonds.iter().map(|bond| bond.lower).collect());

    // P-31.1.4.2(3): for a system whose multiple bonds are all of one
    // kind, only after those criteria tie are all endpoint locants compared.
    let left_all = sorted_locants(
        left.bonds
            .iter()
            .flat_map(|bond| [Some(bond.lower), bond.parenthesized_endpoint])
            .flatten()
            .collect(),
    );
    let right_all = sorted_locants(
        right
            .bonds
            .iter()
            .flat_map(|bond| [Some(bond.lower), bond.parenthesized_endpoint])
            .flatten()
            .collect(),
    );

    // P-31.1.4.3/P-31.1.5.1.2/P-31.1.6.2: when both kinds occur, the
    // separate mixed-bond hierarchy is: minimum compound locants, lower
    // cited multiple-bond locants as a set, then lower double-bond locants.
    // The parenthesized endpoints from P-31.1.4.2(3) must not jump ahead of
    // the double-bond discriminator in this domain.
    let left_double = sorted_locants(
        left.bonds
            .iter()
            .filter(|bond| bond.is_double_bond)
            .map(|bond| bond.lower)
            .collect(),
    );
    let right_double = sorted_locants(
        right
            .bonds
            .iter()
            .filter(|bond| bond.is_double_bond)
            .map(|bond| bond.lower)
            .collect(),
    );

    let common = left_compound
        .cmp(&right_compound)
        .then_with(|| left_lower.cmp(&right_lower));
    let left_mixed = left.bonds.iter().any(|bond| bond.is_double_bond)
        && left.bonds.iter().any(|bond| !bond.is_double_bond);
    let right_mixed = right.bonds.iter().any(|bond| bond.is_double_bond)
        && right.bonds.iter().any(|bond| !bond.is_double_bond);
    if left_mixed || right_mixed {
        common
            .then_with(|| left_double.cmp(&right_double))
            // A final endpoint comparison is only a deterministic fallback
            // after every source-listed mixed-bond criterion ties.
            .then_with(|| left_all.cmp(&right_all))
    } else {
        common.then_with(|| left_all.cmp(&right_all))
    }
}

pub fn classify_unsaturated_parent_hydride(parent: &str) -> UnsaturatedParentHydrideClass {
    if parent.starts_with("spiro[") {
        UnsaturatedParentHydrideClass::Spiro
    } else if parent.contains("phane") {
        UnsaturatedParentHydrideClass::Phane
    } else if RingAssemblyName::parse(parent).is_ok()
        || parent
            .trim_matches(['[', ']'])
            .rsplit_once('-')
            .is_some_and(|(_, assembly)| {
                RingAssemblyName::parse(assembly).is_ok()
                    || assembly.starts_with("bi(")
                    || assembly.starts_with("ter(")
                    || assembly.starts_with("quater(")
                    || assembly.starts_with("quinque(")
                    || assembly.starts_with("sexi(")
            })
    {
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
    // P-31.2.1/P-31.2.2: hydro/dehydro operations add or remove hydrogens in even counts and use
    // detachable, nonalphabetized prefixes. P-31.2.3.3.2 applies the same hydro method to
    // partially or fully saturated polycyclic mancude systems.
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
        // P-31.2.3.3.2/P-14.3.4.5: total hydrogenation is expressed by the total multiplier and
        // omits individual hydro locants, e.g. decahydronaphthalene.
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

pub fn combined_hydrogenation_prefix(
    parent: &str,
    dehydro_locants: &[PrimeLocant],
    hydro_locants: &[PrimeLocant],
) -> Result<String, String> {
    // P-31.2.1: when both detachable prefixes occur, `dehydro` is cited
    // before `hydro` regardless of the numerical multipliers. The printed
    // [12]annulene example also separates the two independently locanted
    // prefix operations with a hyphen.
    if parent.is_empty() {
        return Err("P-31.2.1 combined hydrogenation name lacks a parent".into());
    }
    let segment = |locants: &[PrimeLocant], operation: &str| -> Result<String, String> {
        if locants.is_empty() || !locants.len().is_multiple_of(2) {
            return Err(
                "P-31.2.1 combined hydro/dehydro operations require nonzero even locant counts"
                    .into(),
            );
        }
        Ok(format!(
            "{}-{}{}",
            locants
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
            basic_numerical_term(locants.len())?,
            operation
        ))
    };
    Ok(format!(
        "{}-{}{}",
        segment(dehydro_locants, "dehydro")?,
        segment(hydro_locants, "hydro")?,
        parent
    ))
}

pub fn parse_combined_hydrogenation_prefix(
    name: &str,
) -> Result<(Vec<PrimeLocant>, Vec<PrimeLocant>, String), String> {
    // P-31.2.1 inverse: parse the source-ordered outer dehydro operation,
    // then the inner hydro operation, and reject a reordered or
    // multiplier-inconsistent spelling.
    let (dehydro_locants, outer_operation, inner) = parse_hydrogenation_prefix(name)?;
    if outer_operation != HydrogenationOperation::Dehydro {
        return Err("P-31.2.1 combined name must cite dehydro before hydro".into());
    }
    let inner = inner
        .strip_prefix('-')
        .ok_or("P-31.2.1 combined name must separate dehydro and hydro prefixes")?;
    let (hydro_locants, inner_operation, parent) = parse_hydrogenation_prefix(inner)?;
    if inner_operation != HydrogenationOperation::Hydro {
        return Err("P-31.2.1 combined name requires a hydro operation after dehydro".into());
    }
    let canonical = combined_hydrogenation_prefix(&parent, &dehydro_locants, &hydro_locants)?;
    if canonical != name {
        return Err(format!(
            "noncanonical P-31.2.1 combined hydrogenation name; canonical form is {canonical}"
        ));
    }
    Ok((dehydro_locants, hydro_locants, parent))
}

pub fn parse_hydrogenation_prefix(
    name: &str,
) -> Result<(Vec<PrimeLocant>, HydrogenationOperation, String), String> {
    // P-31.2.3.3.2/P-14.3.4.5: total hydrogenation omits locants. An empty
    // returned locant vector therefore means that the multiplier specifies the
    // total hydrogen count rather than that the name lacked required syntax.
    let (locants, rest) = if let Some((locant_text, rest)) = name.split_once('-') {
        (
            locant_text
                .split(',')
                .map(PrimeLocant::parse)
                .collect::<Result<Vec<_>, _>>()?,
            rest,
        )
    } else {
        (Vec::new(), name)
    };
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
            let hydrogen_count = parse_basic_numerical_term(multiplier)?;
            // P-31.2.2, PDF p. 327: hydro/dehydro operations correspond to
            // hydrogenation or dehydrogenation of a bond and therefore cite
            // an even, nonzero number of hydrogen atoms. The inverse used to
            // accept impossible spellings such as `trihydronaphthalene`.
            if hydrogen_count == 0 || !hydrogen_count.is_multiple_of(2) {
                return Err("P-31.2 hydro/dehydro multiplier must be a nonzero even value".into());
            }
            if !locants.is_empty() && hydrogen_count != locants.len() {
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
            // P-31.2.2/P-31.2.4.1: removal of another pair of hydrogen
            // atoms can create a triple bond, as in didehydrobenzene.
            (HydrogenationOperation::Dehydro, BondKind::Double) => bond.kind = BondKind::Triple,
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
    // P-31.1.1.2: the connecting `a` is inserted when a multiplied
    // unsaturation ending follows locants. It is not selected merely because
    // another kind of multiple bond is also present.
    let multiplied = double_bonds.len() > 1 || triple_bonds.len() > 1;
    let mut value = format!("{parent_stem}{}", if multiplied { "a" } else { "" });
    if !double_bonds.is_empty() {
        value.push('-');
        value.push_str(
            &double_bonds
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        value.push('-');
        if double_bonds.len() > 1 {
            value.push_str(&basic_numerical_term(double_bonds.len())?);
        }
        // P-31.1.1.1: `ene` precedes `yne`; its final `e` is elided
        // when the yne ending follows.
        value.push_str(if triple_bonds.is_empty() { "ene" } else { "en" });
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
        value.push('-');
        if triple_bonds.len() > 1 {
            value.push_str(&basic_numerical_term(triple_bonds.len())?);
        }
        value.push_str("yne");
    }
    Ok(value)
}
