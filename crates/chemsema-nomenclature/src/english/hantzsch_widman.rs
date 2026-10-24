//! Extended Hantzsch-Widman construction and parsing for P-22.2.2/P-22.2.7.

use crate::graph::{BondKind, ChemicalGraphV1};

use super::fundamentals::{Element, basic_numerical_term};
use super::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use super::parent_hydrides::standard_mononuclear_hydride;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HwSaturation {
    Mancude,
    Saturated,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HantzschWidmanResult {
    pub name: String,
    pub graph: ChemicalGraphV1,
    pub saturation: HwSaturation,
}

pub fn name_hantzsch_widman_graph(graph: &ChemicalGraphV1) -> Result<HantzschWidmanResult, String> {
    // P-22.2.2/P-22.2.7: Hantzsch-Widman graph naming is limited to 3-10 membered
    // heteromonocycles, applying heteroatom seniority, indicated hydrogen, and λ descriptors.
    let skeleton = ParentHydrideSkeleton::from_chemical_graph(graph)?;
    let cycle = cycle_order(&skeleton)?;
    if !(3..=10).contains(&cycle.len()) {
        return Err("P-22.2.2 Hantzsch-Widman rings contain three through ten atoms".into());
    }
    if skeleton.atoms.iter().all(|atom| atom.element == Element::C) {
        return Err("P-22.2.2 requires at least one heteroatom".into());
    }
    let mut candidates = Vec::new();
    for start in 0..cycle.len() {
        for reverse in [false, true] {
            let order = (0..cycle.len())
                .map(|offset| {
                    if reverse {
                        cycle[(start + cycle.len() - offset) % cycle.len()]
                    } else {
                        cycle[(start + offset) % cycle.len()]
                    }
                })
                .collect::<Vec<_>>();
            let atoms = order
                .iter()
                .map(|index| skeleton.atoms[*index])
                .collect::<Vec<_>>();
            if atoms[0].element == Element::C {
                continue;
            }
            let kinds = (0..order.len())
                .map(|index| {
                    bond_kind_between(&skeleton, order[index], order[(index + 1) % order.len()])
                })
                .collect::<Result<Vec<_>, _>>()?;
            let saturation = validate_hw_bond_pattern(&atoms, &kinds)?;
            let indicated = indicated_hydrogen_locants(&atoms, &kinds);
            let key = hw_numbering_key(&atoms, &indicated);
            let name = render_hw_name(&atoms, &kinds, saturation, &indicated)?;
            candidates.push((key, name, saturation));
        }
    }
    let (_, name, saturation) = candidates
        .into_iter()
        .min_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)))
        .ok_or("P-22.2.2 no numbering begins at a senior heteroatom")?;
    Ok(HantzschWidmanResult {
        name,
        graph: graph.clone(),
        saturation,
    })
}

pub fn parse_hantzsch_widman_name(name: &str) -> Result<HantzschWidmanResult, String> {
    // P-22.2.2 inverse: parse locants, replacement prefixes, stem, indicated hydrogen, and
    // optional λ bonding descriptors, then require canonical graph renaming.
    let (indicated, body) = parse_indicated_head(name)?;
    let (unlocanted_bonding, body) = parse_unlocanted_lambda_head(body)?;
    let (ring_size, saturation, stem, prefix_part) = parse_hw_stem(body)?;
    let (locant_text, prefix) = if prefix_part
        .as_bytes()
        .first()
        .is_some_and(u8::is_ascii_digit)
    {
        prefix_part
            .split_once('-')
            .map(|(locants, prefix)| (Some(locants), prefix))
            .ok_or("P-22.2.2 locants must be followed by a hyphen")?
    } else {
        (None, prefix_part)
    };
    let groups = parse_hw_prefix_groups(prefix, ring_size)?;
    let hetero_count = groups.iter().map(|(_, count)| *count).sum::<usize>();
    if hetero_count == 0 || hetero_count > ring_size {
        return Err("P-22.2.2 invalid heteroatom population".into());
    }
    let mut atoms = vec![standard_atom(Element::C); ring_size];
    if let Some(locants) = locant_text {
        if unlocanted_bonding.is_some() {
            return Err("P-22.2.2 cannot combine locanted and unlocanted lambda descriptors".into());
        }
        let locants = locants
            .split(',')
            .map(parse_hw_locant)
            .collect::<Result<Vec<_>, _>>()?;
        if locants.len() != hetero_count {
            return Err("P-22.2.2 locant count does not match heteroatom prefixes".into());
        }
        let mut offset = 0;
        for (element, count) in &groups {
            for (locant, bonding_number) in &locants[offset..offset + count] {
                if *locant == 0 || *locant > ring_size || atoms[*locant - 1].element != Element::C {
                    return Err("P-22.2.2 invalid or duplicate heteroatom locant".into());
                }
                atoms[*locant - 1] = ParentHydrideAtom {
                    element: *element,
                    bonding_number: bonding_number
                        .unwrap_or_else(|| standard_mononuclear_hydride(*element).hydrogen_count),
                };
            }
            offset += count;
        }
    } else {
        if ring_size != 3
            && (groups.len() != 1
                || !(groups[0].1 == 1 || groups[0].1 == ring_size || groups[0].1 + 1 == ring_size))
        {
            return Err(
                "P-22.2.2 omitted locants do not identify a unique ring arrangement".into(),
            );
        }
        let mut position = 0;
        for (element, count) in &groups {
            for atom in atoms.iter_mut().skip(position).take(*count) {
                *atom = standard_atom(*element);
            }
            position += count;
        }
        if let Some(bonding_number) = unlocanted_bonding {
            if groups.len() != 1 || groups[0].1 != 1 {
                return Err(
                    "P-22.2.2 an unlocanted lambda descriptor requires exactly one heteroatom"
                        .into(),
                );
            }
            atoms[0].bonding_number = bonding_number;
        }
    }

    let bond_candidates = match saturation {
        HwSaturation::Saturated => vec![vec![BondKind::Single; ring_size]],
        HwSaturation::Mancude => mancude_bond_candidates(&atoms),
    };
    let mut matches = Vec::new();
    for kinds in bond_candidates {
        let found_indicated = indicated_hydrogen_locants(&atoms, &kinds);
        if found_indicated != indicated {
            continue;
        }
        let skeleton = ParentHydrideSkeleton::cycle(&atoms, &kinds)?;
        let graph = skeleton.to_chemical_graph()?;
        if let Ok(canonical) = name_hantzsch_widman_graph(&graph)
            && canonical.name == name
        {
            matches.push(canonical);
        }
    }
    let first = matches
        .first()
        .cloned()
        .ok_or_else(|| format!("P-22.2.2 name is not canonical for stem {stem}"))?;
    if matches[1..].iter().any(|candidate| {
        !candidate
            .graph
            .is_isomorphic_to(&first.graph)
            .unwrap_or(false)
    }) {
        return Err("P-22.2.2 name has multiple nonisomorphic interpretations".into());
    }
    Ok(first)
}

fn cycle_order(skeleton: &ParentHydrideSkeleton) -> Result<Vec<usize>, String> {
    if skeleton.bonds.len() != skeleton.atoms.len() || skeleton.atoms.len() < 3 {
        return Err("P-22.2 ring graph must have cycle rank one".into());
    }
    let mut adjacency = vec![Vec::new(); skeleton.atoms.len()];
    for bond in &skeleton.bonds {
        adjacency[bond.atoms[0]].push(bond.atoms[1]);
        adjacency[bond.atoms[1]].push(bond.atoms[0]);
    }
    if adjacency.iter().any(|neighbors| neighbors.len() != 2) {
        return Err("P-22.2 ring must be one unbranched monocycle".into());
    }
    let mut order = vec![0];
    let mut previous = None;
    let mut current = 0;
    while order.len() < skeleton.atoms.len() {
        let next = adjacency[current]
            .iter()
            .copied()
            .find(|neighbor| Some(*neighbor) != previous && !order.contains(neighbor))
            .ok_or("P-22.2 could not traverse monocycle")?;
        order.push(next);
        previous = Some(current);
        current = next;
    }
    Ok(order)
}

fn bond_kind_between(
    skeleton: &ParentHydrideSkeleton,
    left: usize,
    right: usize,
) -> Result<BondKind, String> {
    skeleton
        .bonds
        .iter()
        .find(|bond| bond.atoms.contains(&left) && bond.atoms.contains(&right))
        .map(|bond| bond.kind)
        .ok_or_else(|| "ring traversal references a missing bond".into())
}

fn validate_hw_bond_pattern(
    atoms: &[ParentHydrideAtom],
    kinds: &[BondKind],
) -> Result<HwSaturation, String> {
    if kinds.iter().all(|kind| *kind == BondKind::Single) {
        return Ok(HwSaturation::Saturated);
    }
    if kinds
        .iter()
        .any(|kind| !matches!(kind, BondKind::Single | BondKind::Double))
        || (0..kinds.len()).any(|index| {
            kinds[index] == BondKind::Double && kinds[(index + 1) % kinds.len()] == BondKind::Double
        })
    {
        return Err("P-22.2.2 ring is neither saturated nor mancude".into());
    }
    if !mancude_bond_candidates(atoms).contains(&kinds.to_vec()) {
        return Err(
            "P-22.2.2 ring does not have the maximum feasible noncumulative double bonds".into(),
        );
    }
    Ok(HwSaturation::Mancude)
}

fn indicated_hydrogen_locants(atoms: &[ParentHydrideAtom], kinds: &[BondKind]) -> Vec<usize> {
    if kinds.iter().all(|kind| *kind == BondKind::Single) {
        return Vec::new();
    }
    atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let left = kinds[(index + kinds.len() - 1) % kinds.len()];
            let right = kinds[index];
            (atom.bonding_number >= 3
                && left == BondKind::Single
                && right == BondKind::Single
                && atom.bonding_number > 2)
                .then_some(index + 1)
        })
        .collect()
}

type HwNumberingKey = (
    usize,
    Vec<usize>,
    Vec<usize>,
    Vec<usize>,
    Vec<(std::cmp::Reverse<u8>, usize)>,
);

fn hw_numbering_key(atoms: &[ParentHydrideAtom], indicated: &[usize]) -> HwNumberingKey {
    let first_rank = hw_seniority(atoms[0].element);
    let hetero_set = atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.element != Element::C).then_some(index + 1))
        .collect();
    let seniority_sequence = HW_ELEMENTS
        .iter()
        .flat_map(|element| {
            atoms
                .iter()
                .enumerate()
                .filter_map(move |(index, atom)| (atom.element == *element).then_some(index + 1))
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
    (
        first_rank,
        hetero_set,
        seniority_sequence,
        indicated.to_vec(),
        lambda,
    )
}

fn render_hw_name(
    atoms: &[ParentHydrideAtom],
    _kinds: &[BondKind],
    saturation: HwSaturation,
    indicated: &[usize],
) -> Result<String, String> {
    let stem = hw_stem(atoms, saturation)?;
    let mut locants = Vec::new();
    let mut tokens = Vec::new();
    for element in HW_ELEMENTS {
        let positions = atoms
            .iter()
            .enumerate()
            .filter_map(|(index, atom)| (atom.element == element).then_some((index, atom)))
            .collect::<Vec<_>>();
        if positions.is_empty() {
            continue;
        }
        locants.extend(positions.iter().map(|(index, atom)| {
            let standard = standard_mononuclear_hydride(atom.element).hydrogen_count;
            if atom.bonding_number == standard {
                (index + 1).to_string()
            } else {
                format!("{}λ{}", index + 1, atom.bonding_number)
            }
        }));
        tokens.push(hw_group_token(element, positions.len())?);
    }
    let standard_bonding = atoms.iter().all(|atom| {
        atom.bonding_number == standard_mononuclear_hydride(atom.element).hydrogen_count
    });
    let hetero_count = atoms
        .iter()
        .filter(|atom| atom.element != Element::C)
        .count();
    // P-68.4.3.1 prints `λ4-thiane`: with one heteroatom, locant 1 is
    // redundant even when its bonding number is nonstandard. Preserve the
    // lambda descriptor itself while omitting only that positional locant.
    // A three-membered ring also has only one arrangement for a given
    // heteroatom composition, up to reversal.
    let unambiguous_standard_arrangement = atoms.len() == 3
        || (tokens.len() == 1
            && (locants.len() == atoms.len() || locants.len() + 1 == atoms.len()));
    let omit = hetero_count == 1
        || (standard_bonding && unambiguous_standard_arrangement);
    let indicated_head = if indicated.is_empty() {
        String::new()
    } else {
        format!(
            "{}-",
            indicated
                .iter()
                .map(|locant| format!("{locant}H"))
                .collect::<Vec<_>>()
                .join(",")
        )
    };
    let unlocanted_lambda_head = if hetero_count == 1 {
        atoms
            .iter()
            .find(|atom| atom.element != Element::C)
            .and_then(|atom| {
                let standard = standard_mononuclear_hydride(atom.element).hydrogen_count;
                (atom.bonding_number != standard)
                    .then(|| format!("λ{}-", atom.bonding_number))
            })
            .unwrap_or_default()
    } else {
        String::new()
    };
    let locant_head = if omit {
        String::new()
    } else {
        format!("{}-", locants.join(","))
    };
    Ok(format!(
        "{indicated_head}{unlocanted_lambda_head}{locant_head}{}{stem}",
        join_hw_tokens(&tokens, true)
    ))
}

fn hw_group_token(element: Element, count: usize) -> Result<String, String> {
    let prefix = hw_prefix(element);
    let multiplier = if count == 1 {
        String::new()
    } else {
        let term = basic_numerical_term(count)?;
        if prefix.starts_with(['a', 'e', 'i', 'o', 'u']) {
            term.trim_end_matches('a').into()
        } else {
            term
        }
    };
    Ok(format!("{multiplier}{prefix}"))
}

fn join_hw_tokens(tokens: &[String], before_stem: bool) -> String {
    let mut output = String::new();
    for (index, token) in tokens.iter().enumerate() {
        if token.starts_with(['a', 'e', 'i', 'o', 'u']) && output.ends_with('a') {
            output.pop();
        }
        output.push_str(token);
        if before_stem && index + 1 == tokens.len() && output.ends_with('a') {
            output.pop();
        }
    }
    output
}

fn hw_stem(atoms: &[ParentHydrideAtom], saturation: HwSaturation) -> Result<&'static str, String> {
    let size = atoms.len();
    let contains_n = atoms.iter().any(|atom| atom.element == Element::N);
    let least_senior = atoms
        .iter()
        .filter(|atom| atom.element != Element::C)
        .max_by_key(|atom| hw_seniority(atom.element))
        .map(|atom| atom.element)
        .ok_or("Hantzsch-Widman ring has no heteroatom")?;
    Ok(match (size, saturation) {
        (3, HwSaturation::Mancude)
            if contains_n
                && atoms
                    .iter()
                    .all(|atom| matches!(atom.element, Element::C | Element::N)) =>
        {
            "irine"
        }
        (3, HwSaturation::Mancude) => "irene",
        (3, HwSaturation::Saturated) if contains_n => "iridine",
        (3, HwSaturation::Saturated) => "irane",
        (4, HwSaturation::Mancude) => "ete",
        (4, HwSaturation::Saturated) if contains_n => "etidine",
        (4, HwSaturation::Saturated) => "etane",
        (5, HwSaturation::Mancude) => "ole",
        (5, HwSaturation::Saturated) if contains_n => "olidine",
        (5, HwSaturation::Saturated) => "olane",
        (6, HwSaturation::Mancude)
            if matches!(
                least_senior,
                Element::F
                    | Element::Cl
                    | Element::Br
                    | Element::I
                    | Element::P
                    | Element::As
                    | Element::Sb
                    | Element::B
                    | Element::Al
                    | Element::Ga
                    | Element::In
                    | Element::Tl
            ) =>
        {
            "inine"
        }
        (6, HwSaturation::Mancude) => "ine",
        (6, HwSaturation::Saturated)
            if matches!(
                least_senior,
                Element::O | Element::S | Element::Se | Element::Te | Element::Bi
            ) =>
        {
            "ane"
        }
        (6, HwSaturation::Saturated) => "inane",
        (7, HwSaturation::Mancude) => "epine",
        (7, HwSaturation::Saturated) => "epane",
        (8, HwSaturation::Mancude) => "ocine",
        (8, HwSaturation::Saturated) => "ocane",
        (9, HwSaturation::Mancude) => "onine",
        (9, HwSaturation::Saturated) => "onane",
        (10, HwSaturation::Mancude) => "ecine",
        (10, HwSaturation::Saturated) => "ecane",
        _ => return Err("P-22.2.2 unsupported Hantzsch-Widman ring size".into()),
    })
}

fn parse_indicated_head(name: &str) -> Result<(Vec<usize>, &str), String> {
    let Some((head, body)) = name.split_once('-') else {
        return Ok((Vec::new(), name));
    };
    if !head.ends_with('H') {
        return Ok((Vec::new(), name));
    }
    let locants = head
        .split(',')
        .map(|value| {
            value
                .strip_suffix('H')
                .ok_or("invalid indicated-hydrogen symbol")?
                .parse()
                .map_err(|_| "invalid indicated-hydrogen locant")
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok((locants, body))
}

fn parse_unlocanted_lambda_head(name: &str) -> Result<(Option<u8>, &str), String> {
    let Some(rest) = name.strip_prefix('λ') else {
        return Ok((None, name));
    };
    let (bonding_number, body) = rest
        .split_once('-')
        .ok_or("P-22.2.2 lambda descriptor must be followed by a hyphen")?;
    let bonding_number = bonding_number
        .parse::<u8>()
        .map_err(|_| "P-22.2.2 invalid unlocanted bonding number")?;
    if bonding_number == 0 {
        return Err("P-22.2.2 bonding number must be positive".into());
    }
    Ok((Some(bonding_number), body))
}

fn parse_hw_stem(body: &str) -> Result<(usize, HwSaturation, &'static str, &str), String> {
    const STEMS: &[(usize, HwSaturation, &str)] = &[
        (3, HwSaturation::Saturated, "iridine"),
        (4, HwSaturation::Saturated, "etidine"),
        (5, HwSaturation::Saturated, "olidine"),
        (6, HwSaturation::Saturated, "inane"),
        (6, HwSaturation::Mancude, "inine"),
        (3, HwSaturation::Mancude, "irene"),
        (3, HwSaturation::Mancude, "irine"),
        (3, HwSaturation::Saturated, "irane"),
        (4, HwSaturation::Saturated, "etane"),
        (5, HwSaturation::Saturated, "olane"),
        (7, HwSaturation::Mancude, "epine"),
        (7, HwSaturation::Saturated, "epane"),
        (8, HwSaturation::Mancude, "ocine"),
        (8, HwSaturation::Saturated, "ocane"),
        (9, HwSaturation::Mancude, "onine"),
        (9, HwSaturation::Saturated, "onane"),
        (10, HwSaturation::Mancude, "ecine"),
        (10, HwSaturation::Saturated, "ecane"),
        (4, HwSaturation::Mancude, "ete"),
        (5, HwSaturation::Mancude, "ole"),
        (6, HwSaturation::Mancude, "ine"),
        (6, HwSaturation::Saturated, "ane"),
    ];
    STEMS
        .iter()
        .find_map(|(size, saturation, stem)| {
            body.strip_suffix(stem)
                .map(|prefix| (*size, *saturation, *stem, prefix))
        })
        .ok_or_else(|| "P-22.2.2 unrecognized Hantzsch-Widman stem".into())
}

fn parse_hw_prefix_groups(prefix: &str, ring_size: usize) -> Result<Vec<(Element, usize)>, String> {
    fn search(
        target: &str,
        element_index: usize,
        ring_size: usize,
        output: &mut Vec<(Element, usize)>,
    ) -> bool {
        if element_index == HW_ELEMENTS.len() {
            let tokens = output
                .iter()
                .map(|(element, count)| hw_group_token(*element, *count).unwrap())
                .collect::<Vec<_>>();
            return !output.is_empty() && join_hw_tokens(&tokens, true) == target;
        }
        if search(target, element_index + 1, ring_size, output) {
            return true;
        }
        let element = HW_ELEMENTS[element_index];
        for count in 1..=ring_size {
            output.push((element, count));
            let tokens = output
                .iter()
                .map(|(element, count)| hw_group_token(*element, *count).unwrap())
                .collect::<Vec<_>>();
            let partial = join_hw_tokens(&tokens, false);
            if (target.starts_with(&partial) || target.starts_with(partial.trim_end_matches('a')))
                && search(target, element_index + 1, ring_size, output)
            {
                return true;
            }
            output.pop();
        }
        false
    }
    let mut output = Vec::new();
    if search(prefix, 0, ring_size, &mut output) {
        Ok(output)
    } else {
        Err("P-22.2.2 cannot parse Hantzsch-Widman heteroatom prefixes".into())
    }
}

fn parse_hw_locant(value: &str) -> Result<(usize, Option<u8>), String> {
    if let Some((locant, bonding)) = value.split_once('λ') {
        Ok((
            locant.parse().map_err(|_| "invalid HW locant")?,
            Some(bonding.parse().map_err(|_| "invalid HW bonding number")?),
        ))
    } else {
        Ok((value.parse().map_err(|_| "invalid HW locant")?, None))
    }
}

fn mancude_bond_candidates(atoms: &[ParentHydrideAtom]) -> Vec<Vec<BondKind>> {
    let size = atoms.len();
    let mut output = Vec::new();
    for mask in 0usize..(1usize << size) {
        if mask == 0
            || (0..size)
                .any(|index| mask & (1 << index) != 0 && mask & (1 << ((index + 1) % size)) != 0)
        {
            continue;
        }
        let kinds = (0..size)
            .map(|index| {
                if mask & (1 << index) == 0 {
                    BondKind::Single
                } else {
                    BondKind::Double
                }
            })
            .collect::<Vec<_>>();
        let valid = atoms.iter().enumerate().all(|(index, atom)| {
            let order = |kind| if kind == BondKind::Double { 2 } else { 1 };
            order(kinds[(index + size - 1) % size]) + order(kinds[index]) <= atom.bonding_number
        });
        if valid {
            output.push(kinds);
        }
    }
    let maximum = output
        .iter()
        .map(|kinds| {
            kinds
                .iter()
                .filter(|kind| **kind == BondKind::Double)
                .count()
        })
        .max()
        .unwrap_or(0);
    output
        .into_iter()
        .filter(|kinds| {
            kinds
                .iter()
                .filter(|kind| **kind == BondKind::Double)
                .count()
                == maximum
        })
        .collect()
}

fn standard_atom(element: Element) -> ParentHydrideAtom {
    ParentHydrideAtom {
        element,
        bonding_number: standard_mononuclear_hydride(element).hydrogen_count,
    }
}

fn hw_prefix(element: Element) -> &'static str {
    match element {
        Element::F => "fluora",
        Element::Cl => "chlora",
        Element::Br => "broma",
        Element::I => "ioda",
        Element::O => "oxa",
        Element::S => "thia",
        Element::Se => "selena",
        Element::Te => "tellura",
        Element::N => "aza",
        Element::P => "phospha",
        Element::As => "arsa",
        Element::Sb => "stiba",
        Element::Bi => "bisma",
        Element::Si => "sila",
        Element::Ge => "germa",
        Element::Sn => "stanna",
        Element::Pb => "plumba",
        Element::B => "bora",
        Element::Al => "aluma",
        Element::Ga => "galla",
        Element::In => "indiga",
        Element::Tl => "thalla",
        _ => "",
    }
}

fn hw_seniority(element: Element) -> usize {
    HW_ELEMENTS
        .iter()
        .position(|candidate| *candidate == element)
        .unwrap_or(usize::MAX)
}

const HW_ELEMENTS: [Element; 22] = [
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blue_book_hantzsch_widman_examples_roundtrip_to_graphs() {
        for name in [
            "thiepine",
            "oxocane",
            "1,5-diazocine",
            "1,3-dioxolane",
            "1,3-thiazole",
            "1,2-oxathiolane",
            "1,2,6-oxadithiepane",
            "1,6,2-dioxazepane",
            "1,2,5-oxazaphosphole",
            "1H-azepine",
            "1H-phosphole",
            "2H-1,3-dioxole",
            "1H-azirine",
            "oxirene",
            "oxazirene",
            "oxetane",
            "azetidine",
            "1,2-oxaphospholane",
            "1,2,3-oxathiazolidine",
            "1,4-dioxine",
            "1,3-thiaselenane",
            "1,3,5-triazine",
            "1,3-oxazinane",
            "1,3,5-triphosphinine",
            "1,3-oxarsinane",
            "hexasilinane",
            "λ4-thiane",
            "λ4-selenolane",
            "λ4-tellurepane",
            "1H-1λ4,3λ4-dithiepine",
            "1H-tetrazole",
        ] {
            let parsed =
                parse_hantzsch_widman_name(name).unwrap_or_else(|error| panic!("{name}: {error}"));
            assert_eq!(
                name_hantzsch_widman_graph(&parsed.graph).unwrap().name,
                name
            );
            let reparsed = parse_hantzsch_widman_name(name).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&reparsed.graph).unwrap());
        }
    }
}
