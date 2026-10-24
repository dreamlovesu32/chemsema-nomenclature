//! Graph-level P-22.2.3 through P-22.2.7 monocycle rules.

use std::collections::BTreeMap;

use crate::graph::{BondKind, ChemicalGraphV1};

use super::fundamentals::{Element, basic_numerical_term, parse_basic_numerical_term};
use super::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use super::parent_hydrides::{
    a_prefix, acyclic_hydrocarbon_parent, homogeneous_monocycle, parse_acyclic_hydrocarbon_parent,
    repeating_heterounit_monocycle, standard_mononuclear_hydride,
};
use super::polycycles::heteroatom_seniority;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LargeMonocycleSaturation {
    Saturated,
    Mancude,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LargeMonocycleName {
    /// Preferred skeletal-replacement name.
    pub preferred_name: String,
    /// P-22.2.4 component name ending in `ine`, when the graph is mancude.
    pub mancude_component_name: Option<String>,
    /// P-22.2.5 homogeneous or P-22.2.6 repeating-unit alternative.
    pub alternative_name: Option<String>,
    pub graph: ChemicalGraphV1,
    pub saturation: LargeMonocycleSaturation,
}

pub fn name_large_heteromonocycle(graph: &ChemicalGraphV1) -> Result<LargeMonocycleName, String> {
    // P-22.2.3/P-22.2.4: rings with eleven or more members use skeletal replacement for
    // saturated and mancude heteromonocycles; mancude component names ending in `ine` are retained
    // as fusion components, while polyene names remain preferred for standalone structures.
    let skeleton = ParentHydrideSkeleton::from_chemical_graph(graph)?;
    let (atoms, bonds) = canonical_cycle(&skeleton)?;
    if atoms.len() < 11 {
        return Err("P-22.2.3 skeletal replacement requires at least eleven ring atoms".into());
    }
    if atoms.iter().all(|atom| atom.element == Element::C) {
        return Err("P-22.2.3 requires at least one heteroatom".into());
    }
    let double_locants = bonds
        .iter()
        .enumerate()
        .filter_map(|(index, kind)| (*kind == BondKind::Double).then_some(index + 1))
        .collect::<Vec<_>>();
    let saturation = if double_locants.is_empty() {
        if bonds.iter().any(|kind| *kind != BondKind::Single) {
            return Err("P-22.2.3 saturated parent accepts single bonds only".into());
        }
        LargeMonocycleSaturation::Saturated
    } else {
        validate_mancude_bonds(&atoms, &bonds)?;
        LargeMonocycleSaturation::Mancude
    };
    let indicated = if saturation == LargeMonocycleSaturation::Mancude {
        indicated_hydrogen_locants(&atoms, &bonds)
    } else {
        Vec::new()
    };
    let prefix = render_replacement_prefix(&atoms, !indicated.is_empty())?;
    let indicated_head = render_indicated_hydrogen(&indicated);
    let preferred_parent = match saturation {
        LargeMonocycleSaturation::Saturated => {
            format!("cyclo{}", acyclic_hydrocarbon_parent(atoms.len())?)
        }
        LargeMonocycleSaturation::Mancude => {
            let alkane = acyclic_hydrocarbon_parent(atoms.len())?;
            let stem = alkane
                .strip_suffix("ane")
                .ok_or("P-22.2.3 hydrocarbon parent lacks ane")?;
            format!(
                "cyclo{stem}a-{}-{}ene",
                double_locants
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                multiplier_stem(double_locants.len())?
            )
        }
    };
    let preferred_name = format!("{indicated_head}{prefix}{preferred_parent}");
    let mancude_component_name = (saturation == LargeMonocycleSaturation::Mancude).then(|| {
        let numerical = basic_numerical_term(atoms.len()).expect("validated ring size");
        let component_prefix = render_component_replacement_prefix(&atoms)
            .expect("validated replacement-prefix population");
        format!(
            "{indicated_head}{component_prefix}cyclo{}ine",
            numerical.trim_end_matches('a')
        )
    });
    let alternative_name = alternative_ring_name(&atoms, saturation)?;
    Ok(LargeMonocycleName {
        preferred_name,
        mancude_component_name,
        alternative_name,
        graph: graph.clone(),
        saturation,
    })
}

pub fn parse_large_heteromonocycle(name: &str) -> Result<LargeMonocycleName, String> {
    // P-22.2.3-P-22.2.7 inverse: parse skeletal-replacement, mancude-component, homogeneous
    // `cyclo` + chain, and repeating-unit alternatives, then validate by graph canonicalization.
    if let Some(result) = parse_homogeneous_preferred_large_ring(name)? {
        return Ok(result);
    }
    if let Some(result) = parse_alternative_large_ring(name)? {
        return Ok(result);
    }
    let (indicated, body) = parse_indicated_hydrogen(name)?;
    let cycle_at = body
        .rfind("cyclo")
        .ok_or("P-22.2.3 name lacks a cyclo parent")?;
    let prefix_text = &body[..cycle_at];
    let parent_text = &body[cycle_at + "cyclo".len()..];
    let (ring_size, saturation, double_locants, component_form) =
        parse_large_cycle_parent(parent_text)?;
    let mut atoms = vec![standard_atom(Element::C); ring_size];
    let parsed_prefix = if component_form {
        parse_component_replacement_prefix(prefix_text, ring_size)?
    } else {
        parse_replacement_prefix(prefix_text, ring_size)?
    };
    for (locant, element, bonding_number) in parsed_prefix {
        if atoms[locant - 1].element != Element::C {
            return Err("P-22.2.3 duplicate heteroatom locant".into());
        }
        atoms[locant - 1] = ParentHydrideAtom {
            element,
            bonding_number: bonding_number
                .unwrap_or_else(|| standard_mononuclear_hydride(element).hydrogen_count),
        };
    }
    if atoms.iter().all(|atom| atom.element == Element::C) {
        return Err("P-22.2.3 name has no skeletal-replacement prefix".into());
    }
    let bond_sets = match saturation {
        LargeMonocycleSaturation::Saturated => vec![vec![BondKind::Single; ring_size]],
        LargeMonocycleSaturation::Mancude if component_form => {
            maximum_noncumulative_bond_sets(&atoms)
        }
        LargeMonocycleSaturation::Mancude => {
            let mut bonds = vec![BondKind::Single; ring_size];
            for locant in double_locants {
                if locant == 0 || locant > ring_size || bonds[locant - 1] == BondKind::Double {
                    return Err("P-22.2.3 invalid multiple-bond locant".into());
                }
                bonds[locant - 1] = BondKind::Double;
            }
            vec![bonds]
        }
    };
    for bonds in bond_sets {
        let actual_indicated = if saturation == LargeMonocycleSaturation::Mancude {
            indicated_hydrogen_locants(&atoms, &bonds)
        } else {
            Vec::new()
        };
        if ParentHydrideSkeleton::cycle(&atoms, &bonds).is_err() || actual_indicated != indicated {
            continue;
        }
        let graph = ParentHydrideSkeleton::cycle(&atoms, &bonds)?.to_chemical_graph()?;
        let result = name_large_heteromonocycle(&graph)?;
        let accepted = result.preferred_name == name
            || result.mancude_component_name.as_deref() == Some(name)
            || result.alternative_name.as_deref() == Some(name);
        if accepted {
            return Ok(result);
        }
    }
    Err("P-22.2.3/P-22.2.4 name is not canonical or has incompatible valence".into())
}

fn parse_homogeneous_preferred_large_ring(
    name: &str,
) -> Result<Option<LargeMonocycleName>, String> {
    // P-22.2.3/P-52.1.5.1, PDF pp. 439-440: when every skeletal atom is the same
    // heteroatom, the preferred replacement name may omit the otherwise redundant locant set,
    // as in dodecasilacyclododecane. Parse that construction generically rather than as a fixture.
    let Some(cycle_at) = name.rfind("cyclo") else {
        return Ok(None);
    };
    let prefix = &name[..cycle_at];
    let parent = &name[cycle_at + "cyclo".len()..];
    let Ok(ring_size) = parse_acyclic_hydrocarbon_parent(parent) else {
        return Ok(None);
    };
    if ring_size < 11 {
        return Ok(None);
    }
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
        Element::Po,
        Element::F,
        Element::Cl,
        Element::Br,
        Element::I,
        Element::At,
    ] {
        let replacement = a_prefix(element);
        let Some(multiplier) = prefix.strip_suffix(replacement) else {
            continue;
        };
        let Ok(count) = parse_basic_numerical_term(multiplier) else {
            continue;
        };
        if count != ring_size {
            continue;
        }
        let atoms = vec![standard_atom(element); ring_size];
        let graph = ParentHydrideSkeleton::cycle(&atoms, &vec![BondKind::Single; ring_size])?
            .to_chemical_graph()?;
        let result = name_large_heteromonocycle(&graph)?;
        if result.preferred_name == name {
            return Ok(Some(result));
        }
    }
    Ok(None)
}

fn parse_alternative_large_ring(name: &str) -> Result<Option<LargeMonocycleName>, String> {
    let Some(chain_name) = name.strip_prefix("cyclo") else {
        return Ok(None);
    };
    if let Ok((element, count)) =
        super::parent_hydrides::parse_homogeneous_acyclic_parent(chain_name)
        && count >= 11
    {
        let atoms = vec![standard_atom(element); count];
        let graph = ParentHydrideSkeleton::cycle(&atoms, &vec![BondKind::Single; count])?
            .to_chemical_graph()?;
        let result = name_large_heteromonocycle(&graph)?;
        if result.alternative_name.as_deref() == Some(name) {
            return Ok(Some(result));
        }
    }
    let repeating_elements = [
        Element::Tl,
        Element::In,
        Element::Ga,
        Element::Al,
        Element::Pb,
        Element::Sn,
        Element::Ge,
        Element::Si,
        Element::Bi,
        Element::Sb,
        Element::As,
        Element::P,
        Element::N,
        Element::Te,
        Element::Se,
        Element::S,
        Element::O,
    ];
    for repeats in 6..=100 {
        for (left_index, left) in repeating_elements.iter().enumerate() {
            for right in &repeating_elements[left_index + 1..] {
                if repeating_heterounit_monocycle(repeats, *left, *right).as_deref() != Ok(name) {
                    continue;
                }
                // The last-cited atom receives locant 1. Either orientation is
                // isomorphic, and graph naming will assign the normative one.
                let atoms = (0..repeats * 2)
                    .map(|index| standard_atom(if index % 2 == 0 { *right } else { *left }))
                    .collect::<Vec<_>>();
                let graph =
                    ParentHydrideSkeleton::cycle(&atoms, &vec![BondKind::Single; atoms.len()])?
                        .to_chemical_graph()?;
                let result = name_large_heteromonocycle(&graph)?;
                if result.alternative_name.as_deref() == Some(name) {
                    return Ok(Some(result));
                }
            }
        }
    }
    Ok(None)
}

fn canonical_cycle(
    skeleton: &ParentHydrideSkeleton,
) -> Result<(Vec<ParentHydrideAtom>, Vec<BondKind>), String> {
    let size = skeleton.atoms.len();
    if size < 3 || skeleton.bonds.len() != size {
        return Err("P-22 monocycle must have one ring bond per atom".into());
    }
    let mut adjacency = vec![Vec::<(usize, BondKind)>::new(); size];
    for bond in &skeleton.bonds {
        adjacency[bond.atoms[0]].push((bond.atoms[1], bond.kind));
        adjacency[bond.atoms[1]].push((bond.atoms[0], bond.kind));
    }
    if adjacency.iter().any(|neighbors| neighbors.len() != 2) {
        return Err("P-22 monocycle cannot be branched or fused".into());
    }
    let mut candidates = Vec::new();
    for start in 0..size {
        if skeleton.atoms[start].element == Element::C {
            continue;
        }
        for next in adjacency[start].iter().map(|(index, _)| *index) {
            let mut order = vec![start];
            let mut previous = start;
            let mut current = next;
            while current != start {
                if order.contains(&current) {
                    return Err("P-22 ring walk encountered a premature cycle".into());
                }
                order.push(current);
                let following = adjacency[current]
                    .iter()
                    .map(|(index, _)| *index)
                    .find(|index| *index != previous)
                    .ok_or("P-22 interrupted ring")?;
                previous = current;
                current = following;
            }
            if order.len() != size {
                return Err("P-22 graph contains more than one cycle".into());
            }
            let atoms = order
                .iter()
                .map(|index| skeleton.atoms[*index])
                .collect::<Vec<_>>();
            let bonds = (0..size)
                .map(|index| {
                    let left = order[index];
                    let right = order[(index + 1) % size];
                    adjacency[left]
                        .iter()
                        .find_map(|(neighbor, kind)| (*neighbor == right).then_some(*kind))
                        .expect("ring adjacency")
                })
                .collect::<Vec<_>>();
            candidates.push((cycle_key(&atoms, &bonds), atoms, bonds));
        }
    }
    candidates
        .into_iter()
        .min_by(|a, b| a.0.cmp(&b.0))
        .map(|(_, atoms, bonds)| (atoms, bonds))
        .ok_or_else(|| "P-22 heteromonocycle has no heteroatom".into())
}

type CycleKey = (
    usize,
    Vec<usize>,
    Vec<usize>,
    Vec<(std::cmp::Reverse<u8>, usize)>,
    Vec<usize>,
);

fn cycle_key(atoms: &[ParentHydrideAtom], bonds: &[BondKind]) -> CycleKey {
    // P-22.2.3.2/P-22.2.7.2: numbering starts at the senior heteroatom, gives low locants to
    // heteroatoms as a set, then applies seniority, λ bonding-number, and unsaturation tie-breaks.
    let hetero_set = atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.element != Element::C).then_some(index + 1))
        .collect();
    let seniority_sequence = (0..=22)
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
    let double_locants = bonds
        .iter()
        .enumerate()
        .filter_map(|(index, kind)| (*kind == BondKind::Double).then_some(index + 1))
        .collect();
    (
        heteroatom_seniority(atoms[0].element),
        hetero_set,
        seniority_sequence,
        lambda,
        double_locants,
    )
}

fn render_replacement_prefix(
    atoms: &[ParentHydrideAtom],
    force_single_locant: bool,
) -> Result<String, String> {
    // P-22.2.3.1/P-22.2.7.1: cite skeletal-replacement prefixes in decreasing seniority order;
    // add λ immediately after the heteroatom locant when the bonding number is nonstandard.
    let hetero_count = atoms
        .iter()
        .filter(|atom| atom.element != Element::C)
        .count();
    let mut groups = BTreeMap::<usize, (Element, Vec<String>)>::new();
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
    let standard_bonding = atoms.iter().all(|atom| {
        atom.bonding_number == standard_mononuclear_hydride(atom.element).hydrogen_count
    });
    let homogeneous_all_hetero =
        hetero_count == atoms.len() && atoms.iter().all(|atom| atom.element == atoms[0].element);
    let mut output = String::new();
    for (_, (element, locants)) in groups {
        let token = format!("{}{}", multiplier(locants.len())?, a_prefix(element));
        // P-22.2.3.2.1/P-22.2.7.1: locant 1 may disappear for a single ordinary heteroatom,
        // but it is retained when it carries λ or when an indicated-hydrogen locant is required.
        if ((hetero_count == 1 && !force_single_locant) || homogeneous_all_hetero)
            && standard_bonding
        {
            // P-22.2.3/P-52.1.5.1: locants are also redundant for a homogeneous
            // all-heteroatom ring, e.g. dodecasilacyclododecane.
            output.push_str(&token);
        } else {
            output.push_str(&format!("{}-{token}", locants.join(",")));
            output.push('-');
        }
    }
    if output.ends_with('-') {
        output.pop();
    }
    Ok(output)
}

fn render_component_replacement_prefix(atoms: &[ParentHydrideAtom]) -> Result<String, String> {
    let mut groups = BTreeMap::<usize, (Element, Vec<String>)>::new();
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
    let locants = groups
        .values()
        .flat_map(|(_, locants)| locants.iter().cloned())
        .collect::<Vec<_>>();
    let tokens = groups
        .values()
        .map(|(element, locants)| {
            Ok(format!(
                "{}{}",
                multiplier(locants.len())?,
                a_prefix(*element)
            ))
        })
        .collect::<Result<String, String>>()?;
    Ok(format!("{}-{tokens}", locants.join(",")))
}

fn multiplier(count: usize) -> Result<String, String> {
    if count == 1 {
        Ok(String::new())
    } else {
        basic_numerical_term(count)
    }
}

fn multiplier_stem(count: usize) -> Result<String, String> {
    if count == 1 {
        Ok(String::new())
    } else {
        basic_numerical_term(count)
    }
}

fn alternative_ring_name(
    atoms: &[ParentHydrideAtom],
    saturation: LargeMonocycleSaturation,
) -> Result<Option<String>, String> {
    // P-22.2.5/P-22.2.6: homogeneous and repeating-unit `cyclo` names are recorded as
    // alternatives for saturated rings, while the skeletal-replacement name remains preferred.
    if saturation != LargeMonocycleSaturation::Saturated {
        return Ok(None);
    }
    // P-22.2.5/P-22.2.6 alternatives are constructed from the standard parent-hydride names.
    // P-22.2.7 λ descriptors must not be silently lost by emitting an undecorated alternative.
    if atoms.iter().any(|atom| {
        atom.bonding_number != standard_mononuclear_hydride(atom.element).hydrogen_count
    }) {
        return Ok(None);
    }
    if atoms.iter().all(|atom| atom.element == atoms[0].element) {
        return Ok(Some(homogeneous_monocycle(atoms[0].element, atoms.len())?));
    }
    if atoms.len().is_multiple_of(2) {
        let first = atoms[0].element;
        let second = atoms[1].element;
        if first != second
            && atoms
                .iter()
                .enumerate()
                .all(|(index, atom)| atom.element == if index % 2 == 0 { first } else { second })
        {
            return Ok(Some(repeating_heterounit_monocycle(
                atoms.len() / 2,
                first,
                second,
            )?));
        }
    }
    Ok(None)
}

fn validate_mancude_bonds(atoms: &[ParentHydrideAtom], bonds: &[BondKind]) -> Result<(), String> {
    if bonds
        .iter()
        .any(|kind| !matches!(kind, BondKind::Single | BondKind::Double))
    {
        return Err("P-22.2.3 annulene parent accepts single and double bonds only".into());
    }
    for index in 0..bonds.len() {
        if bonds[index] == BondKind::Double && bonds[(index + 1) % bonds.len()] == BondKind::Double
        {
            return Err("P-22.2.3 double bonds must be noncumulative".into());
        }
    }
    let actual = bonds
        .iter()
        .filter(|kind| **kind == BondKind::Double)
        .count();
    let maximum = maximum_double_bond_count(atoms);
    if actual != maximum {
        return Err("P-22.2.3 ring does not have the maximum noncumulative double bonds".into());
    }
    Ok(())
}

fn indicated_hydrogen_locants(atoms: &[ParentHydrideAtom], bonds: &[BondKind]) -> Vec<usize> {
    atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let left = bonds[(index + bonds.len() - 1) % bonds.len()];
            let right = bonds[index];
            (atom.bonding_number >= 3 && left == BondKind::Single && right == BondKind::Single)
                .then_some(index + 1)
        })
        .collect()
}

fn render_indicated_hydrogen(locants: &[usize]) -> String {
    if locants.is_empty() {
        String::new()
    } else {
        format!(
            "{}-",
            locants
                .iter()
                .map(|locant| format!("{locant}H"))
                .collect::<Vec<_>>()
                .join(",")
        )
    }
}

fn parse_indicated_hydrogen(name: &str) -> Result<(Vec<usize>, &str), String> {
    let Some(hyphen) = name.find('-') else {
        return Ok((Vec::new(), name));
    };
    let head = &name[..hyphen];
    if !head.contains('H') {
        return Ok((Vec::new(), name));
    }
    let locants = head
        .split(',')
        .map(|item| {
            item.strip_suffix('H')
                .ok_or("P-22 indicated-hydrogen item lacks H")?
                .parse()
                .map_err(|_| "P-22 invalid indicated-hydrogen locant".into())
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok((locants, &name[hyphen + 1..]))
}

fn parse_large_cycle_parent(
    text: &str,
) -> Result<(usize, LargeMonocycleSaturation, Vec<usize>, bool), String> {
    if let Some(stem) = text.strip_suffix("ane") {
        let count =
            super::parent_hydrides::parse_acyclic_hydrocarbon_parent(&format!("{stem}ane"))?;
        return Ok((
            count,
            LargeMonocycleSaturation::Saturated,
            Vec::new(),
            false,
        ));
    }
    if let Some(stem) = text.strip_suffix("ine") {
        let count = super::fundamentals::parse_basic_numerical_term(&format!("{stem}a"))?;
        return Ok((count, LargeMonocycleSaturation::Mancude, Vec::new(), true));
    }
    let (stem, suffix) = text
        .split_once("a-")
        .ok_or("P-22.2.3 invalid unsaturated cycloalkane parent")?;
    let count = super::parent_hydrides::parse_acyclic_hydrocarbon_parent(&format!("{stem}ane"))?;
    let suffix = suffix
        .strip_suffix("ene")
        .ok_or("P-22.2.3 unsaturated parent lacks ene")?;
    let hyphen = suffix
        .rfind('-')
        .ok_or("P-22.2.3 unsaturated parent lacks multiplier")?;
    let locants = suffix[..hyphen]
        .split(',')
        .map(|locant| {
            locant
                .parse()
                .map_err(|_| "invalid double-bond locant".into())
        })
        .collect::<Result<Vec<_>, String>>()?;
    let expected = multiplier_stem(locants.len())?;
    if suffix[hyphen + 1..] != expected {
        return Err("P-22.2.3 multiple-bond multiplier mismatch".into());
    }
    Ok((count, LargeMonocycleSaturation::Mancude, locants, false))
}

fn parse_replacement_prefix(
    text: &str,
    ring_size: usize,
) -> Result<Vec<(usize, Element, Option<u8>)>, String> {
    if text.is_empty() {
        return Err("P-22.2.3 empty skeletal-replacement prefix".into());
    }
    if !text.as_bytes()[0].is_ascii_digit() {
        let element = parse_replacement_token(text, 1)?;
        return Ok(vec![(1, element, parse_token_lambda(text))]);
    }
    let mut remaining = text;
    let mut result = Vec::new();
    while !remaining.is_empty() {
        let hyphen = remaining
            .find('-')
            .ok_or("P-22.2.3 locants lack a replacement token")?;
        let locant_text = &remaining[..hyphen];
        let after = &remaining[hyphen + 1..];
        let boundary = after.char_indices().find_map(|(index, character)| {
            (character == '-'
                && after.as_bytes()[index + 1..]
                    .first()
                    .is_some_and(u8::is_ascii_digit))
            .then_some(index)
        });
        let (token, next) = boundary
            .map(|index| (&after[..index], &after[index + 1..]))
            .unwrap_or((after, ""));
        let locants = locant_text.split(',').collect::<Vec<_>>();
        let element = parse_replacement_token(token, locants.len())?;
        for locant in locants {
            let (position, bonding_number) = parse_lambda_locant(locant)?;
            if position == 0 || position > ring_size {
                return Err("P-22.2.3 heteroatom locant is outside the ring".into());
            }
            result.push((position, element, bonding_number));
        }
        remaining = next;
    }
    Ok(result)
}

fn parse_component_replacement_prefix(
    text: &str,
    ring_size: usize,
) -> Result<Vec<(usize, Element, Option<u8>)>, String> {
    let (locant_text, tokens) = text
        .split_once('-')
        .ok_or("P-22.2.4 component name lacks front locants")?;
    let locants = locant_text
        .split(',')
        .map(parse_lambda_locant)
        .collect::<Result<Vec<_>, _>>()?;
    if locants
        .iter()
        .any(|(locant, _)| *locant == 0 || *locant > ring_size)
    {
        return Err("P-22.2.4 component locant is outside the ring".into());
    }
    fn tokenize(
        remaining: &str,
        slots: usize,
        last_rank: Option<usize>,
    ) -> Option<Vec<(Element, usize)>> {
        if remaining.is_empty() {
            return (slots == 0).then(Vec::new);
        }
        for element in ALL_ELEMENTS {
            let rank = heteroatom_seniority(element);
            if last_rank.is_some_and(|last| rank <= last) {
                continue;
            }
            for count in 1..=slots {
                let Ok(multiplier) = multiplier(count) else {
                    continue;
                };
                let token = format!("{multiplier}{}", a_prefix(element));
                let Some(rest) = remaining.strip_prefix(&token) else {
                    continue;
                };
                if let Some(mut tail) = tokenize(rest, slots - count, Some(rank)) {
                    let mut result = vec![(element, count)];
                    result.append(&mut tail);
                    return Some(result);
                }
            }
        }
        None
    }
    let groups = tokenize(tokens, locants.len(), None)
        .ok_or("P-22.2.4 cannot segment component replacement prefixes")?;
    let mut output = Vec::new();
    let mut offset = 0;
    for (element, count) in groups {
        for (locant, bonding) in &locants[offset..offset + count] {
            output.push((*locant, element, *bonding));
        }
        offset += count;
    }
    Ok(output)
}

fn parse_replacement_token(token: &str, count: usize) -> Result<Element, String> {
    let expected_multiplier = multiplier(count)?;
    for element in ALL_ELEMENTS {
        if token == format!("{expected_multiplier}{}", a_prefix(element)) {
            return Ok(element);
        }
    }
    Err("P-22.2.3 unrecognized skeletal-replacement token".into())
}

fn parse_token_lambda(_token: &str) -> Option<u8> {
    None
}

fn parse_lambda_locant(value: &str) -> Result<(usize, Option<u8>), String> {
    if let Some((locant, bonding)) = value.split_once('λ') {
        Ok((
            locant.parse().map_err(|_| "invalid lambda locant")?,
            Some(
                bonding
                    .parse()
                    .map_err(|_| "invalid lambda bonding number")?,
            ),
        ))
    } else {
        Ok((
            value.parse().map_err(|_| "invalid heteroatom locant")?,
            None,
        ))
    }
}

fn maximum_noncumulative_bond_sets(atoms: &[ParentHydrideAtom]) -> Vec<Vec<BondKind>> {
    let size = atoms.len();
    let target = maximum_double_bond_count(atoms);
    let mut result = Vec::new();
    for first in 0..size {
        let mut bonds = vec![BondKind::Single; size];
        for offset in 0..size {
            let index = (first + offset) % size;
            let previous = (index + size - 1) % size;
            let next = (index + 1) % size;
            if atoms[index].bonding_number >= 3
                && atoms[next].bonding_number >= 3
                && bonds[previous] == BondKind::Single
                && bonds[next] == BondKind::Single
            {
                bonds[index] = BondKind::Double;
            }
        }
        if bonds
            .iter()
            .filter(|kind| **kind == BondKind::Double)
            .count()
            == target
            && validate_mancude_bonds(atoms, &bonds).is_ok()
            && !result.contains(&bonds)
        {
            result.push(bonds);
        }
    }
    result
}

fn maximum_double_bond_count(atoms: &[ParentHydrideAtom]) -> usize {
    fn path_max(eligible: &[bool]) -> usize {
        let mut skip = 0usize;
        let mut take = 0usize;
        for edge in eligible {
            let next_skip = skip.max(take);
            let next_take = if *edge { skip + 1 } else { 0 };
            skip = next_skip;
            take = next_take;
        }
        skip.max(take)
    }
    let size = atoms.len();
    let eligible = (0..size)
        .map(|index| {
            atoms[index].bonding_number >= 3 && atoms[(index + 1) % size].bonding_number >= 3
        })
        .collect::<Vec<_>>();
    if size < 2 {
        return 0;
    }
    // Exclude the closing edge, or include it and exclude its two neighbors.
    let without_closing = path_max(&eligible[..size - 1]);
    let with_closing = if eligible[size - 1] {
        1 + path_max(&eligible[1..size.saturating_sub(2)])
    } else {
        0
    };
    without_closing.max(with_closing)
}

fn standard_atom(element: Element) -> ParentHydrideAtom {
    ParentHydrideAtom {
        element,
        bonding_number: standard_mononuclear_hydride(element).hydrogen_count,
    }
}

const ALL_ELEMENTS: [Element; 25] = [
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
    Element::Po,
    Element::At,
    Element::C,
];

#[cfg(test)]
mod tests {
    use super::*;

    fn graph(atoms: Vec<ParentHydrideAtom>, double_locants: &[usize]) -> ChemicalGraphV1 {
        let mut bonds = vec![BondKind::Single; atoms.len()];
        for locant in double_locants {
            bonds[locant - 1] = BondKind::Double;
        }
        ParentHydrideSkeleton::cycle(&atoms, &bonds)
            .unwrap()
            .to_chemical_graph()
            .unwrap()
    }

    #[test]
    fn p22_2_3_to_p22_2_7_large_ring_examples_are_bidirectional_graph_rules() {
        let mut atoms = vec![standard_atom(Element::C); 12];
        atoms[0] = standard_atom(Element::S);
        let saturated = name_large_heteromonocycle(&graph(atoms, &[])).unwrap();
        assert_eq!(saturated.preferred_name, "thiacyclododecane");
        assert!(
            parse_large_heteromonocycle(&saturated.preferred_name)
                .unwrap()
                .graph
                .is_isomorphic_to(&saturated.graph)
                .unwrap()
        );

        let mut atoms = vec![standard_atom(Element::C); 14];
        atoms[0] = standard_atom(Element::O);
        atoms[1] = standard_atom(Element::N);
        let mancude = name_large_heteromonocycle(&graph(atoms, &[3, 5, 7, 9, 11, 13])).unwrap();
        assert_eq!(
            mancude.preferred_name,
            "2H-1-oxa-2-azacyclotetradeca-3,5,7,9,11,13-hexaene"
        );
        assert_eq!(
            mancude.mancude_component_name.as_deref(),
            Some("2H-1,2-oxaazacyclotetradecine")
        );
        assert!(
            parse_large_heteromonocycle(&mancude.preferred_name)
                .unwrap()
                .graph
                .is_isomorphic_to(&mancude.graph)
                .unwrap()
        );
        assert!(
            parse_large_heteromonocycle(mancude.mancude_component_name.as_deref().unwrap())
                .unwrap()
                .graph
                .is_isomorphic_to(&mancude.graph)
                .unwrap()
        );

        let mut source_component_atoms = vec![standard_atom(Element::C); 14];
        source_component_atoms[0] = standard_atom(Element::O);
        for locant in [4usize, 8, 11] {
            source_component_atoms[locant - 1] = standard_atom(Element::N);
        }
        let source_component =
            name_large_heteromonocycle(&graph(source_component_atoms, &[3, 5, 7, 9, 11, 13]))
                .unwrap();
        assert_eq!(
            source_component.mancude_component_name.as_deref(),
            Some("2H-1,4,8,11-oxatriazacyclotetradecine")
        );
        assert!(
            parse_large_heteromonocycle(
                source_component.mancude_component_name.as_deref().unwrap()
            )
            .is_ok()
        );

        let homogeneous = vec![standard_atom(Element::Si); 12];
        assert_eq!(
            name_large_heteromonocycle(&graph(homogeneous, &[]))
                .unwrap()
                .alternative_name
                .as_deref(),
            Some("cyclododecasilane")
        );
        assert!(parse_large_heteromonocycle("cyclododecasilane").is_ok());

        let alternating = (0..14)
            .map(|index| {
                standard_atom(if index % 2 == 0 {
                    Element::O
                } else {
                    Element::Si
                })
            })
            .collect();
        assert_eq!(
            name_large_heteromonocycle(&graph(alternating, &[]))
                .unwrap()
                .alternative_name
                .as_deref(),
            Some("cycloheptasiloxane")
        );
        assert!(parse_large_heteromonocycle("cycloheptasiloxane").is_ok());

        let mut lambda_atoms = vec![standard_atom(Element::C); 12];
        lambda_atoms[0] = standard_atom(Element::O);
        lambda_atoms[3] = ParentHydrideAtom {
            element: Element::S,
            bonding_number: 4,
        };
        let lambda = name_large_heteromonocycle(&graph(lambda_atoms, &[])).unwrap();
        assert_eq!(lambda.preferred_name, "1-oxa-4λ4-thiacyclododecane");
        assert!(parse_large_heteromonocycle(&lambda.preferred_name).is_ok());

        let mut single_lambda_atoms = vec![standard_atom(Element::C); 12];
        single_lambda_atoms[0] = ParentHydrideAtom {
            element: Element::S,
            bonding_number: 4,
        };
        let single_lambda = name_large_heteromonocycle(&graph(single_lambda_atoms, &[])).unwrap();
        // P-22.2.7.1: λ belongs immediately after the heteroatom locant, so locant 1 is not
        // omitted even though this is the only heteroatom.
        assert_eq!(single_lambda.preferred_name, "1λ4-thiacyclododecane");
        assert!(single_lambda.alternative_name.is_none());
        assert!(parse_large_heteromonocycle(&single_lambda.preferred_name).is_ok());
    }
}
