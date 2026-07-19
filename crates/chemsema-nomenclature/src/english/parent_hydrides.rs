//! Parent-hydride construction rules from Blue Book P-20 through P-22.

use super::fundamentals::{
    Element, LambdaDescriptor, basic_numerical_term, parse_basic_numerical_term,
};
use super::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use crate::graph::ChemicalGraphV1;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParentHydrideDesignation {
    Preferred,
    Preselected,
    RetainedGeneral,
    CommonDeferred,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AcyclicParentFamily {
    Mononuclear,
    Hydrocarbon,
    HomogeneousHeteroatom,
    AlternatingHeteroatoms,
    SkeletalReplacement,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AcyclicParentHydrideResult {
    pub name: String,
    pub graph: ChemicalGraphV1,
    pub family: AcyclicParentFamily,
    pub designation: ParentHydrideDesignation,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParentHydrideShape {
    Mononuclear,
    AcyclicHomogeneous,
    AcyclicHeterogeneous,
    Monocyclic,
    Polycyclic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MononuclearHydride {
    pub element: Element,
    pub hydrogen_count: u8,
    pub name: &'static str,
}

pub fn standard_mononuclear_hydride(element: Element) -> MononuclearHydride {
    match element {
        Element::B => hydride(element, 3, "borane"),
        Element::Al => hydride(element, 3, "alumane"),
        Element::Ga => hydride(element, 3, "gallane"),
        Element::In => hydride(element, 3, "indigane"),
        Element::Tl => hydride(element, 3, "thallane"),
        Element::C => hydride(element, 4, "methane"),
        Element::Si => hydride(element, 4, "silane"),
        Element::Ge => hydride(element, 4, "germane"),
        Element::Sn => hydride(element, 4, "stannane"),
        Element::Pb => hydride(element, 4, "plumbane"),
        Element::N => hydride(element, 3, "azane"),
        Element::P => hydride(element, 3, "phosphane"),
        Element::As => hydride(element, 3, "arsane"),
        Element::Sb => hydride(element, 3, "stibane"),
        Element::Bi => hydride(element, 3, "bismuthane"),
        Element::O => hydride(element, 2, "oxidane"),
        Element::S => hydride(element, 2, "sulfane"),
        Element::Se => hydride(element, 2, "selane"),
        Element::Te => hydride(element, 2, "tellane"),
        Element::Po => hydride(element, 2, "polane"),
        Element::F => hydride(element, 1, "fluorane"),
        Element::Cl => hydride(element, 1, "chlorane"),
        Element::Br => hydride(element, 1, "bromane"),
        Element::I => hydride(element, 1, "iodane"),
        Element::At => hydride(element, 1, "astatane"),
    }
}

const fn hydride(element: Element, hydrogen_count: u8, name: &'static str) -> MononuclearHydride {
    MononuclearHydride {
        element,
        hydrogen_count,
        name,
    }
}

pub fn parse_mononuclear_hydride(name: &str) -> Result<MononuclearHydride, String> {
    ALL_ELEMENTS
        .into_iter()
        .map(standard_mononuclear_hydride)
        .find(|hydride| hydride.name == name)
        .ok_or_else(|| "P-21.1.1 unrecognized standard mononuclear parent hydride".into())
}

pub fn nonstandard_mononuclear_hydride(
    element: Element,
    bonding_number: u8,
) -> Result<String, String> {
    let standard = standard_mononuclear_hydride(element);
    if bonding_number == standard.hydrogen_count {
        return Err(
            "P-21.1.2 lambda descriptor is not used for the standard bonding number".into(),
        );
    }
    let lambda = LambdaDescriptor {
        locant: None,
        bonding_number,
    }
    .render()?;
    Ok(format!("{lambda}-{}", standard.name))
}

pub fn acyclic_hydrocarbon_parent(carbon_count: usize) -> Result<String, String> {
    match carbon_count {
        0 | 1 => Err("P-21.2.1 polynuclear hydrocarbon requires at least two carbon atoms".into()),
        2 => Ok("ethane".into()),
        3 => Ok("propane".into()),
        4 => Ok("butane".into()),
        _ => {
            let mut numerical = basic_numerical_term(carbon_count)?;
            if !numerical.ends_with('a') {
                return Err("P-21.2.1 numerical term must end in a".into());
            }
            numerical.pop();
            Ok(format!("{numerical}ane"))
        }
    }
}

pub fn parse_acyclic_hydrocarbon_parent(name: &str) -> Result<usize, String> {
    match name {
        "ethane" => Ok(2),
        "propane" => Ok(3),
        "butane" => Ok(4),
        _ => {
            let stem = name
                .strip_suffix("ane")
                .ok_or("P-21.2.1 hydrocarbon parent must end in ane")?;
            let count = parse_basic_numerical_term(&format!("{stem}a"))?;
            (count >= 5)
                .then_some(count)
                .ok_or_else(|| "P-21.2.1 invalid acyclic hydrocarbon parent".into())
        }
    }
}

pub fn homogeneous_acyclic_parent(element: Element, atom_count: usize) -> Result<String, String> {
    if atom_count < 2 {
        return Err("P-21.2.2 homogeneous chain requires at least two skeletal atoms".into());
    }
    Ok(format!(
        "{}{}",
        basic_numerical_term(atom_count)?,
        standard_mononuclear_hydride(element).name
    ))
}

pub fn parse_homogeneous_acyclic_parent(name: &str) -> Result<(Element, usize), String> {
    for element in ALL_ELEMENTS {
        let hydride = standard_mononuclear_hydride(element).name;
        if let Some(multiplier) = name.strip_suffix(hydride) {
            let atom_count = parse_basic_numerical_term(multiplier)?;
            if atom_count >= 2 {
                return Ok((element, atom_count));
            }
        }
    }
    Err("P-21.2.2 unrecognized homogeneous acyclic parent hydride".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HeteroChainAtom {
    pub element: Element,
    pub bonding_number: Option<u8>,
}

pub fn heterogeneous_acyclic_parent(atoms: &[HeteroChainAtom]) -> Result<String, String> {
    if atoms.len() < 2 {
        return Err("P-21.2.3 heterogeneous chain requires at least two skeletal atoms".into());
    }
    let mut output = String::new();
    for (index, atom) in atoms.iter().enumerate() {
        if let Some(bonding_number) = atom.bonding_number {
            output.push_str(&format!("{}λ{}-", index + 1, bonding_number));
        }
        output.push_str(a_prefix(atom.element));
    }
    output.push_str("ne");
    Ok(output)
}

pub const fn a_prefix(element: Element) -> &'static str {
    match element {
        Element::B => "bora",
        Element::Al => "aluma",
        Element::Ga => "galla",
        Element::In => "indiga",
        Element::Tl => "thalla",
        Element::C => "carba",
        Element::Si => "sila",
        Element::Ge => "germa",
        Element::Sn => "stanna",
        Element::Pb => "plumba",
        Element::N => "aza",
        Element::P => "phospha",
        Element::As => "arsa",
        Element::Sb => "stiba",
        Element::Bi => "bismutha",
        Element::O => "oxa",
        Element::S => "thia",
        Element::Se => "selena",
        Element::Te => "tellura",
        Element::Po => "polona",
        Element::F => "fluora",
        Element::Cl => "chlora",
        Element::Br => "broma",
        Element::I => "ioda",
        Element::At => "astata",
    }
}

pub fn name_acyclic_parent_hydride(
    graph: &ChemicalGraphV1,
) -> Result<AcyclicParentHydrideResult, String> {
    let skeleton = ParentHydrideSkeleton::from_chemical_graph(graph)?;
    let order = canonical_chain_order(&skeleton)?;
    let atoms = order
        .iter()
        .map(|index| skeleton.atoms[*index])
        .collect::<Vec<_>>();
    let (name, family, designation) = name_ordered_acyclic_atoms(&atoms)?;
    Ok(AcyclicParentHydrideResult {
        name,
        graph: graph.clone(),
        family,
        designation,
    })
}

pub fn parse_acyclic_parent_hydride(name: &str) -> Result<AcyclicParentHydrideResult, String> {
    if let Some((skeleton, designation)) = retained_acyclic_parent(name)? {
        return Ok(AcyclicParentHydrideResult {
            name: name.into(),
            graph: skeleton.to_chemical_graph()?,
            family: if skeleton.atoms.len() == 1 {
                AcyclicParentFamily::Mononuclear
            } else {
                AcyclicParentFamily::HomogeneousHeteroatom
            },
            designation,
        });
    }
    if let Ok(hydride) = parse_mononuclear_hydride(name) {
        let skeleton = ParentHydrideSkeleton::mononuclear(hydride.element, hydride.hydrogen_count)?;
        return parsed_acyclic_result(
            name,
            skeleton,
            AcyclicParentFamily::Mononuclear,
            if hydride.element == Element::C {
                ParentHydrideDesignation::Preferred
            } else {
                ParentHydrideDesignation::Preselected
            },
        );
    }
    if let Some((element, bonding_number)) = parse_nonstandard_mononuclear(name)? {
        return parsed_acyclic_result(
            name,
            ParentHydrideSkeleton::mononuclear(element, bonding_number)?,
            AcyclicParentFamily::Mononuclear,
            ParentHydrideDesignation::Preselected,
        );
    }
    if let Ok(count) = parse_acyclic_hydrocarbon_parent(name) {
        let atoms = vec![standard_atom(Element::C); count];
        return parsed_acyclic_result(
            name,
            ParentHydrideSkeleton::chain(&atoms)?,
            AcyclicParentFamily::Hydrocarbon,
            ParentHydrideDesignation::Preferred,
        );
    }
    if let Some(result) = parse_homogeneous_chain_name(name)? {
        return Ok(result);
    }
    if let Some(result) = parse_alternating_chain_name(name)? {
        return Ok(result);
    }
    if let Some(result) = parse_replacement_chain_name(name)? {
        return Ok(result);
    }
    Err("P-21 name is outside the acyclic parent-hydride grammar".into())
}

pub fn retained_acyclic_parent_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, String> {
    let skeleton = ParentHydrideSkeleton::from_chemical_graph(graph)?;
    if skeleton.bonds.is_empty() && skeleton.atoms.len() == 1 {
        let atom = skeleton.atoms[0];
        let name = match (atom.element, atom.bonding_number) {
            (Element::C, 4) => Some("methane"),
            (Element::O, 2) => Some("water"),
            (Element::N, 3) => Some("ammonia"),
            (Element::P, 3) => Some("phosphine"),
            (Element::As, 3) => Some("arsine"),
            (Element::Sb, 3) => Some("stibine"),
            (Element::Bi, 3) => Some("bismuthine"),
            (Element::F, 1) => Some("hydrogen fluoride"),
            (Element::Cl, 1) => Some("hydrogen chloride"),
            (Element::Br, 1) => Some("hydrogen bromide"),
            (Element::I, 1) => Some("hydrogen iodide"),
            (Element::At, 1) => Some("hydrogen astatide"),
            (Element::S, 2) => Some("hydrogen sulfide"),
            (Element::Se, 2) => Some("hydrogen selenide"),
            (Element::Te, 2) => Some("hydrogen telluride"),
            (Element::Po, 2) => Some("hydrogen polonide"),
            (Element::P, 5) => Some("phosphorane"),
            (Element::As, 5) => Some("arsorane"),
            (Element::Sb, 5) => Some("stiborane"),
            _ => None,
        };
        return Ok(name);
    }
    if skeleton.atoms == vec![standard_atom(Element::N); 2]
        && skeleton.bonds.len() == 1
        && skeleton.bonds[0].kind == crate::graph::BondKind::Single
    {
        return Ok(Some("hydrazine"));
    }
    Ok(None)
}

fn retained_acyclic_parent(
    name: &str,
) -> Result<Option<(ParentHydrideSkeleton, ParentHydrideDesignation)>, String> {
    let mononuclear = match name {
        "water" => Some((Element::O, 2, ParentHydrideDesignation::CommonDeferred)),
        "ammonia" => Some((Element::N, 3, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen fluoride" => Some((Element::F, 1, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen chloride" => Some((Element::Cl, 1, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen bromide" => Some((Element::Br, 1, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen iodide" => Some((Element::I, 1, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen astatide" => Some((Element::At, 1, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen sulfide" => Some((Element::S, 2, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen selenide" => Some((Element::Se, 2, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen telluride" => Some((Element::Te, 2, ParentHydrideDesignation::CommonDeferred)),
        "hydrogen polonide" => Some((Element::Po, 2, ParentHydrideDesignation::CommonDeferred)),
        "phosphine" => Some((Element::P, 3, ParentHydrideDesignation::RetainedGeneral)),
        "arsine" => Some((Element::As, 3, ParentHydrideDesignation::RetainedGeneral)),
        "stibine" => Some((Element::Sb, 3, ParentHydrideDesignation::RetainedGeneral)),
        "bismuthine" => Some((Element::Bi, 3, ParentHydrideDesignation::RetainedGeneral)),
        "phosphorane" => Some((Element::P, 5, ParentHydrideDesignation::RetainedGeneral)),
        "arsorane" => Some((Element::As, 5, ParentHydrideDesignation::RetainedGeneral)),
        "stiborane" => Some((Element::Sb, 5, ParentHydrideDesignation::RetainedGeneral)),
        _ => None,
    };
    if let Some((element, bonding_number, designation)) = mononuclear {
        return Ok(Some((
            ParentHydrideSkeleton::mononuclear(element, bonding_number)?,
            designation,
        )));
    }
    if name == "hydrazine" {
        return Ok(Some((
            ParentHydrideSkeleton::chain(&[standard_atom(Element::N); 2])?,
            ParentHydrideDesignation::Preselected,
        )));
    }
    Ok(None)
}

fn parsed_acyclic_result(
    supplied_name: &str,
    skeleton: ParentHydrideSkeleton,
    family: AcyclicParentFamily,
    designation: ParentHydrideDesignation,
) -> Result<AcyclicParentHydrideResult, String> {
    let graph = skeleton.to_chemical_graph()?;
    let canonical = name_acyclic_parent_hydride(&graph)?;
    if canonical.name != supplied_name || canonical.family != family {
        return Err(format!(
            "P-21 name is not canonical; expected {}",
            canonical.name
        ));
    }
    Ok(AcyclicParentHydrideResult {
        name: supplied_name.into(),
        graph,
        family,
        designation,
    })
}

fn name_ordered_acyclic_atoms(
    atoms: &[ParentHydrideAtom],
) -> Result<(String, AcyclicParentFamily, ParentHydrideDesignation), String> {
    if atoms.len() == 1 {
        let atom = atoms[0];
        let standard = standard_mononuclear_hydride(atom.element);
        let name = if atom.bonding_number == standard.hydrogen_count {
            standard.name.into()
        } else {
            nonstandard_mononuclear_hydride(atom.element, atom.bonding_number)?
        };
        return Ok((
            name,
            AcyclicParentFamily::Mononuclear,
            if atom.element == Element::C && atom.bonding_number == 4 {
                ParentHydrideDesignation::Preferred
            } else {
                ParentHydrideDesignation::Preselected
            },
        ));
    }
    if atoms.iter().all(|atom| atom.element == Element::C) {
        ensure_standard_chain_bonding(atoms)?;
        return Ok((
            acyclic_hydrocarbon_parent(atoms.len())?,
            AcyclicParentFamily::Hydrocarbon,
            ParentHydrideDesignation::Preferred,
        ));
    }
    if atoms.iter().all(|atom| atom.element == atoms[0].element) {
        let base = homogeneous_acyclic_parent(atoms[0].element, atoms.len())?;
        let descriptors = render_chain_lambda_descriptors(atoms);
        return Ok((
            format!("{descriptors}{base}"),
            AcyclicParentFamily::HomogeneousHeteroatom,
            ParentHydrideDesignation::Preselected,
        ));
    }
    if let Some(name) = alternating_chain_name(atoms)? {
        return Ok((
            name,
            AcyclicParentFamily::AlternatingHeteroatoms,
            ParentHydrideDesignation::Preselected,
        ));
    }
    if atoms.iter().any(|atom| atom.element == Element::C) {
        return Ok((
            replacement_chain_name(atoms)?,
            AcyclicParentFamily::SkeletalReplacement,
            ParentHydrideDesignation::Preferred,
        ));
    }
    Err("P-21.2.3 heterogeneous noncarbon chain is not an alternating a(ba)n hydride".into())
}

fn canonical_chain_order(skeleton: &ParentHydrideSkeleton) -> Result<Vec<usize>, String> {
    let mut adjacency = vec![Vec::new(); skeleton.atoms.len()];
    for bond in &skeleton.bonds {
        if bond.kind != crate::graph::BondKind::Single {
            return Err("P-21 acyclic parent hydrides must be saturated".into());
        }
        adjacency[bond.atoms[0]].push(bond.atoms[1]);
        adjacency[bond.atoms[1]].push(bond.atoms[0]);
    }
    if skeleton.atoms.len() == 1 {
        return Ok(vec![0]);
    }
    if skeleton.bonds.len() + 1 != skeleton.atoms.len()
        || adjacency.iter().any(|neighbors| neighbors.len() > 2)
    {
        return Err("P-21 acyclic parent must be one unbranched chain".into());
    }
    let endpoints = adjacency
        .iter()
        .enumerate()
        .filter_map(|(index, neighbors)| (neighbors.len() == 1).then_some(index))
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return Err("P-21 chain must have two terminal atoms".into());
    }
    let walk = |start: usize| {
        let mut order = Vec::with_capacity(skeleton.atoms.len());
        let mut previous = None;
        let mut current = start;
        loop {
            order.push(current);
            let next = adjacency[current]
                .iter()
                .copied()
                .find(|neighbor| Some(*neighbor) != previous);
            let Some(next) = next else { break };
            previous = Some(current);
            current = next;
        }
        order
    };
    let forward = walk(endpoints[0]);
    let reverse = walk(endpoints[1]);
    let key = |order: &[usize]| {
        let atoms = order
            .iter()
            .map(|index| skeleton.atoms[*index])
            .collect::<Vec<_>>();
        acyclic_numbering_key(&atoms)
    };
    Ok(if key(&forward) <= key(&reverse) {
        forward
    } else {
        reverse
    })
}

type AcyclicNumberingKey = (Vec<usize>, Vec<usize>, Vec<(std::cmp::Reverse<u8>, usize)>);

fn acyclic_numbering_key(atoms: &[ParentHydrideAtom]) -> AcyclicNumberingKey {
    let hetero_locants = atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.element != Element::C).then_some(index + 1))
        .collect::<Vec<_>>();
    let seniority_locants = ACYCLIC_HETERO_SENIORITY
        .iter()
        .flat_map(|element| {
            atoms
                .iter()
                .enumerate()
                .filter_map(move |(index, atom)| (atom.element == *element).then_some(index + 1))
        })
        .collect::<Vec<_>>();
    let lambda = atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let standard = standard_mononuclear_hydride(atom.element).hydrogen_count;
            (atom.bonding_number != standard)
                .then_some((std::cmp::Reverse(atom.bonding_number), index + 1))
        })
        .collect();
    (hetero_locants, seniority_locants, lambda)
}

fn ensure_standard_chain_bonding(atoms: &[ParentHydrideAtom]) -> Result<(), String> {
    if atoms.iter().any(|atom| {
        atom.bonding_number != standard_mononuclear_hydride(atom.element).hydrogen_count
    }) {
        Err("carbon parent with nonstandard bonding number requires a different rule family".into())
    } else {
        Ok(())
    }
}

fn render_chain_lambda_descriptors(atoms: &[ParentHydrideAtom]) -> String {
    let descriptors = atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let standard = standard_mononuclear_hydride(atom.element).hydrogen_count;
            (atom.bonding_number != standard).then_some(format!(
                "{}λ{}",
                index + 1,
                atom.bonding_number
            ))
        })
        .collect::<Vec<_>>();
    if descriptors.is_empty() {
        String::new()
    } else {
        format!("{}-", descriptors.join(","))
    }
}

fn alternating_chain_name(atoms: &[ParentHydrideAtom]) -> Result<Option<String>, String> {
    if atoms.len() < 3
        || atoms.iter().any(|atom| {
            atom.element == Element::C
                || matches!(
                    atom.element,
                    Element::F | Element::Cl | Element::Br | Element::I | Element::At
                )
        })
        || atoms
            .windows(2)
            .any(|pair| pair[0].element == pair[1].element)
        || atoms.first().map(|atom| atom.element) != atoms.last().map(|atom| atom.element)
    {
        return Ok(None);
    }
    let terminal = atoms[0].element;
    let other = atoms[1].element;
    if atoms
        .iter()
        .enumerate()
        .any(|(index, atom)| atom.element != if index % 2 == 0 { terminal } else { other })
        || acyclic_hetero_seniority(terminal) <= acyclic_hetero_seniority(other)
    {
        return Ok(None);
    }
    if atoms.iter().any(|atom| atom.element == Element::N) {
        return Err(
            "P-21.2.3.1 nitrogen-containing alternating chains are named as amines under P-62"
                .into(),
        );
    }
    let count = atoms.len() / 2 + 1;
    let first = a_prefix(terminal);
    let second = a_prefix(other);
    let first = if second.starts_with(['a', 'e', 'i', 'o', 'u']) {
        first.trim_end_matches('a')
    } else {
        first
    };
    Ok(Some(format!(
        "{}{}{}ane",
        basic_numerical_term(count)?,
        first,
        second.trim_end_matches('a')
    )))
}

fn replacement_chain_name(atoms: &[ParentHydrideAtom]) -> Result<String, String> {
    let parent = acyclic_hydrocarbon_parent(atoms.len())?;
    let mut groups = Vec::new();
    for element in ACYCLIC_HETERO_SENIORITY {
        let matching = atoms
            .iter()
            .enumerate()
            .filter_map(|(index, atom)| (atom.element == element).then_some((index, atom)))
            .collect::<Vec<_>>();
        if matching.is_empty() {
            continue;
        }
        let locants = matching
            .iter()
            .map(|(index, atom)| {
                let standard = standard_mononuclear_hydride(atom.element).hydrogen_count;
                if atom.bonding_number == standard {
                    (index + 1).to_string()
                } else {
                    format!("{}λ{}", index + 1, atom.bonding_number)
                }
            })
            .collect::<Vec<_>>()
            .join(",");
        let multiplier = if matching.len() == 1 {
            String::new()
        } else {
            basic_numerical_term(matching.len())?
        };
        groups.push(format!("{locants}-{multiplier}{}", a_prefix(element)));
    }
    if groups.is_empty() {
        return Err("P-21.2.3.2 replacement chain requires heteroatoms".into());
    }
    let last = groups.pop().unwrap();
    Ok(if groups.is_empty() {
        format!("{last}{parent}")
    } else {
        format!("{}-{last}{parent}", groups.join("-"))
    })
}

fn parse_nonstandard_mononuclear(name: &str) -> Result<Option<(Element, u8)>, String> {
    let Some((descriptor, base)) = name.split_once('-') else {
        return Ok(None);
    };
    let Some(number) = descriptor.strip_prefix('λ') else {
        return Ok(None);
    };
    let bonding_number = number
        .parse::<u8>()
        .map_err(|_| "P-21.1.2 invalid lambda bonding number")?;
    let hydride = parse_mononuclear_hydride(base)?;
    if bonding_number == hydride.hydrogen_count {
        return Err("P-21.1.2 standard bonding number must not carry lambda".into());
    }
    Ok(Some((hydride.element, bonding_number)))
}

fn parse_homogeneous_chain_name(name: &str) -> Result<Option<AcyclicParentHydrideResult>, String> {
    let (descriptor, base) = split_optional_lambda_head(name);
    let Ok((element, count)) = parse_homogeneous_acyclic_parent(base) else {
        return Ok(None);
    };
    let mut atoms = vec![standard_atom(element); count];
    apply_lambda_head(descriptor, &mut atoms)?;
    Ok(Some(parsed_acyclic_result(
        name,
        ParentHydrideSkeleton::chain(&atoms)?,
        AcyclicParentFamily::HomogeneousHeteroatom,
        ParentHydrideDesignation::Preselected,
    )?))
}

fn parse_alternating_chain_name(name: &str) -> Result<Option<AcyclicParentHydrideResult>, String> {
    for terminal in ACYCLIC_HETERO_SENIORITY {
        for other in ACYCLIC_HETERO_SENIORITY {
            if terminal == other
                || acyclic_hetero_seniority(terminal) <= acyclic_hetero_seniority(other)
                || terminal == Element::N
                || other == Element::N
            {
                continue;
            }
            let first = a_prefix(terminal);
            let second = a_prefix(other);
            let first = if second.starts_with(['a', 'e', 'i', 'o', 'u']) {
                first.trim_end_matches('a')
            } else {
                first
            };
            let ending = format!("{first}{}ane", second.trim_end_matches('a'));
            let Some(multiplier) = name.strip_suffix(&ending) else {
                continue;
            };
            let Ok(count) = parse_basic_numerical_term(multiplier) else {
                continue;
            };
            if count < 2 {
                continue;
            }
            let mut atoms = Vec::with_capacity(count * 2 - 1);
            for index in 0..count * 2 - 1 {
                atoms.push(standard_atom(if index % 2 == 0 { terminal } else { other }));
            }
            return Ok(Some(parsed_acyclic_result(
                name,
                ParentHydrideSkeleton::chain(&atoms)?,
                AcyclicParentFamily::AlternatingHeteroatoms,
                ParentHydrideDesignation::Preselected,
            )?));
        }
    }
    Ok(None)
}

fn parse_replacement_chain_name(name: &str) -> Result<Option<AcyclicParentHydrideResult>, String> {
    let mut split = None;
    for (index, _) in name.char_indices() {
        if split.is_none()
            && let Ok(count) = parse_acyclic_hydrocarbon_parent(&name[index..])
        {
            split = Some((index, count));
        }
    }
    let Some((parent_start, count)) = split else {
        return Ok(None);
    };
    let prefix = &name[..parent_start];
    if prefix.is_empty() {
        return Ok(None);
    }
    let mut atoms = vec![standard_atom(Element::C); count];
    let parts = prefix.split('-').collect::<Vec<_>>();
    if !parts.len().is_multiple_of(2) {
        return Err("P-21.2.3.2 replacement prefixes require locant/name pairs".into());
    }
    for pair in parts.chunks_exact(2) {
        let (element, expected_count) = parse_replacement_token(pair[1])?;
        let locants = pair[0]
            .split(',')
            .map(parse_lambda_locant)
            .collect::<Result<Vec<_>, _>>()?;
        if locants.len() != expected_count {
            return Err("replacement multiplier does not match its locants".into());
        }
        for (locant, bonding_number) in locants {
            if locant == 0 || locant > atoms.len() || atoms[locant - 1].element != Element::C {
                return Err("replacement locant is invalid or duplicated".into());
            }
            atoms[locant - 1] = ParentHydrideAtom {
                element,
                bonding_number: bonding_number
                    .unwrap_or_else(|| standard_mononuclear_hydride(element).hydrogen_count),
            };
        }
    }
    Ok(Some(parsed_acyclic_result(
        name,
        ParentHydrideSkeleton::chain(&atoms)?,
        AcyclicParentFamily::SkeletalReplacement,
        ParentHydrideDesignation::Preferred,
    )?))
}

fn parse_replacement_token(value: &str) -> Result<(Element, usize), String> {
    for element in ACYCLIC_HETERO_SENIORITY {
        let prefix = a_prefix(element);
        if let Some(multiplier) = value.strip_suffix(prefix) {
            let count = if multiplier.is_empty() {
                1
            } else {
                parse_basic_numerical_term(multiplier)?
            };
            return Ok((element, count));
        }
    }
    Err("unrecognized skeletal-replacement token".into())
}

fn split_optional_lambda_head(name: &str) -> (Option<&str>, &str) {
    if name.starts_with(|character: char| character.is_ascii_digit())
        && let Some((head, base)) = name.split_once('-')
        && head.contains('λ')
    {
        (Some(head), base)
    } else {
        (None, name)
    }
}

fn apply_lambda_head(
    descriptor: Option<&str>,
    atoms: &mut [ParentHydrideAtom],
) -> Result<(), String> {
    let Some(descriptor) = descriptor else {
        return Ok(());
    };
    for value in descriptor.split(',') {
        let (locant, bonding_number) = parse_lambda_locant(value)?;
        let bonding_number = bonding_number.ok_or("lambda descriptor lacks a bonding number")?;
        if locant == 0 || locant > atoms.len() {
            return Err("lambda locant is outside the chain".into());
        }
        atoms[locant - 1].bonding_number = bonding_number;
    }
    Ok(())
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
        Ok((value.parse().map_err(|_| "invalid locant")?, None))
    }
}

fn standard_atom(element: Element) -> ParentHydrideAtom {
    ParentHydrideAtom {
        element,
        bonding_number: standard_mononuclear_hydride(element).hydrogen_count,
    }
}

const ACYCLIC_HETERO_SENIORITY: [Element; 22] = [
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

fn acyclic_hetero_seniority(element: Element) -> usize {
    ACYCLIC_HETERO_SENIORITY
        .iter()
        .position(|candidate| *candidate == element)
        .unwrap_or(usize::MAX)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedHydrocarbonParent {
    Toluene,
    Xylene,
    Mesitylene,
}

impl RetainedHydrocarbonParent {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Toluene => "toluene",
            Self::Xylene => "xylene",
            Self::Mesitylene => "mesitylene",
        }
    }

    pub const fn preferred(self) -> bool {
        matches!(self, Self::Toluene | Self::Xylene)
    }

    pub fn parse(value: &str) -> Result<Self, String> {
        match value {
            "toluene" => Ok(Self::Toluene),
            "xylene" => Ok(Self::Xylene),
            "mesitylene" => Ok(Self::Mesitylene),
            _ => Err("P-22.1.3 unrecognized retained hydrocarbon parent".into()),
        }
    }
}

pub fn retained_heteromonocycle(name: &str) -> Result<&str, String> {
    const NAMES: &[&str] = &[
        "furan",
        "imidazole",
        "oxazole",
        "thiazole",
        "selenazole",
        "tellurazole",
        "isoxazole",
        "isothiazole",
        "isoselenazole",
        "isotellurazole",
        "2H-pyran",
        "2H-thiopyran",
        "2H-selenopyran",
        "2H-telluropyran",
        "pyrazine",
        "1H-pyrazole",
        "pyridazine",
        "pyridine",
        "pyrimidine",
        "1H-pyrrole",
        "selenophene",
        "tellurophene",
        "thiophene",
        "1,3-oxazolidine",
        "1,3-thiazolidine",
        "1,3-selenazolidine",
        "1,3-tellurazolidine",
        "1,2-oxazolidine",
        "1,2-thiazolidine",
        "1,2-selenazolidine",
        "1,2-tellurazolidine",
        "pyrrolidine",
        "morpholine",
        "thiomorpholine",
        "selenomorpholine",
        "telluromorpholine",
        "pyrazolidine",
        "imidazolidine",
        "piperidine",
        "piperazine",
    ];
    NAMES
        .contains(&name)
        .then_some(name)
        .ok_or_else(|| "P-22.2.1 name is not in the retained heteromonocycle catalog".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RingSaturation {
    Mancude,
    Saturated,
}

pub fn hantzsch_widman_name(
    ring_size: usize,
    heteroatoms: &[(usize, Element)],
    saturation: RingSaturation,
) -> Result<String, String> {
    if !(3..=10).contains(&ring_size)
        || heteroatoms.is_empty()
        || heteroatoms
            .iter()
            .any(|(locant, _)| *locant == 0 || *locant > ring_size)
    {
        return Err(
            "P-22.2.2 Hantzsch-Widman requires a 3-10 ring and valid heteroatom locants".into(),
        );
    }
    let stem = hw_stem(ring_size, saturation);
    let locants = if heteroatoms.len() == 1 && heteroatoms[0].0 == 1 {
        String::new()
    } else {
        format!(
            "{}-",
            heteroatoms
                .iter()
                .map(|(locant, _)| locant.to_string())
                .collect::<Vec<_>>()
                .join(",")
        )
    };
    let prefixes = heteroatoms
        .iter()
        .map(|(_, element)| a_prefix(*element).trim_end_matches('a'))
        .collect::<String>();
    Ok(format!("{locants}{prefixes}{stem}"))
}

fn hw_stem(ring_size: usize, saturation: RingSaturation) -> &'static str {
    match (ring_size, saturation) {
        (3, RingSaturation::Mancude) => "irene",
        (3, RingSaturation::Saturated) => "irane",
        (4, RingSaturation::Mancude) => "ete",
        (4, RingSaturation::Saturated) => "etane",
        (5, RingSaturation::Mancude) => "ole",
        (5, RingSaturation::Saturated) => "olane",
        (6, RingSaturation::Mancude) => "ine",
        (6, RingSaturation::Saturated) => "inane",
        (7, RingSaturation::Mancude) => "epine",
        (7, RingSaturation::Saturated) => "epane",
        (8, RingSaturation::Mancude) => "ocine",
        (8, RingSaturation::Saturated) => "ocane",
        (9, RingSaturation::Mancude) => "onine",
        (9, RingSaturation::Saturated) => "onane",
        (10, RingSaturation::Mancude) => "ecine",
        (10, RingSaturation::Saturated) => "ecane",
        _ => unreachable!(),
    }
}

pub fn replacement_monocycle(
    hydrocarbon_parent: &str,
    heteroatoms: &[(usize, Element)],
) -> Result<String, String> {
    if hydrocarbon_parent.is_empty() || heteroatoms.is_empty() {
        return Err("P-22.2.3 replacement monocycle requires a parent and heteroatoms".into());
    }
    Ok(format!(
        "{}{}",
        heteroatoms
            .iter()
            .map(|(locant, element)| format!("{locant}-{}", a_prefix(*element)))
            .collect::<String>(),
        hydrocarbon_parent
    ))
}

pub fn large_mancude_heteromonocycle(
    ring_size: usize,
    heteroatoms: &[(usize, Element)],
) -> Result<String, String> {
    if ring_size < 11 {
        return Err("P-22.2.4 large-ring method starts at eleven members".into());
    }
    let parent = format!(
        "cyclo{}ine",
        basic_numerical_term(ring_size)?.trim_end_matches('a')
    );
    replacement_monocycle(&parent, heteroatoms)
}

pub fn homogeneous_monocycle(element: Element, atom_count: usize) -> Result<String, String> {
    if atom_count < 3 {
        return Err("P-22.2.5 homogeneous monocycle requires at least three atoms".into());
    }
    Ok(format!(
        "cyclo{}{}",
        basic_numerical_term(atom_count)?,
        standard_mononuclear_hydride(element).name
    ))
}

pub fn repeating_heterounit_monocycle(
    repeats: usize,
    first: Element,
    second: Element,
) -> Result<String, String> {
    if repeats < 2 || first == second {
        return Err(
            "P-22.2.6 repeating-unit ring requires two different atoms and at least two repeats"
                .into(),
        );
    }
    let mut elements = [first, second];
    elements.sort_by_key(|element| repeating_heterounit_order(*element));
    if repeating_heterounit_order(elements[1]) == usize::MAX {
        return Err(
            "P-22.2.6 element is outside the repeating-unit ring seniority sequence".into(),
        );
    }
    let first_prefix = a_prefix(elements[0]);
    let second_prefix = a_prefix(elements[1]);
    let first_prefix = if second_prefix.starts_with(['a', 'e', 'i', 'o', 'u']) {
        first_prefix.trim_end_matches('a')
    } else {
        first_prefix
    };
    Ok(format!(
        "cyclo{}{}{}ane",
        basic_numerical_term(repeats)?,
        first_prefix,
        second_prefix.trim_end_matches('a')
    ))
}

/// P-22.2.6 citation order. The last-cited element receives locant 1.
const fn repeating_heterounit_order(element: Element) -> usize {
    match element {
        Element::Tl => 0,
        Element::In => 1,
        Element::Ga => 2,
        Element::Al => 3,
        Element::Pb => 4,
        Element::Sn => 5,
        Element::Ge => 6,
        Element::Si => 7,
        Element::B => 8,
        Element::As => 9,
        Element::P => 10,
        Element::N => 11,
        Element::Te => 12,
        Element::Se => 13,
        Element::S => 14,
        Element::O => 15,
        _ => usize::MAX,
    }
}

pub fn order_nonstandard_ring_atoms(atoms: &mut [(usize, u8)]) {
    atoms.sort_by(|(locant_a, bonding_a), (locant_b, bonding_b)| {
        bonding_b
            .cmp(bonding_a)
            .then_with(|| locant_a.cmp(locant_b))
    });
}

const ALL_ELEMENTS: [Element; 25] = [
    Element::B,
    Element::Al,
    Element::Ga,
    Element::In,
    Element::Tl,
    Element::C,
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
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p20_p21_parent_hydride_families_are_reversible() {
        for element in ALL_ELEMENTS {
            let hydride = standard_mononuclear_hydride(element);
            assert_eq!(parse_mononuclear_hydride(hydride.name).unwrap(), hydride);
        }
        assert_eq!(
            nonstandard_mononuclear_hydride(Element::P, 5).unwrap(),
            "λ5-phosphane"
        );
        assert_eq!(acyclic_hydrocarbon_parent(5).unwrap(), "pentane");
        for count in 2..=9999 {
            let name = acyclic_hydrocarbon_parent(count).unwrap();
            assert_eq!(parse_acyclic_hydrocarbon_parent(&name).unwrap(), count);
        }
        assert_eq!(
            homogeneous_acyclic_parent(Element::N, 9).unwrap(),
            "nonaazane"
        );
        assert_eq!(
            parse_homogeneous_acyclic_parent("nonaazane").unwrap(),
            (Element::N, 9)
        );
        assert!(
            heterogeneous_acyclic_parent(&[
                HeteroChainAtom {
                    element: Element::Si,
                    bonding_number: None
                },
                HeteroChainAtom {
                    element: Element::O,
                    bonding_number: None
                },
            ])
            .unwrap()
            .ends_with("ne")
        );

        for name in [
            "methane",
            "λ5-phosphane",
            "nonaazane",
            "2λ6,5λ4-hexasulfane",
            "disilathiane",
            "dithioxane",
            "2,4,7,10-tetraoxaundecane",
            "7,10-dioxa-2-thia-4-silaundecane",
            "2-oxa-7-thia-3,6-disilaoctane",
        ] {
            let parsed = parse_acyclic_parent_hydride(name)
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            let named = name_acyclic_parent_hydride(&parsed.graph).unwrap();
            assert_eq!(named.name, name);
            let reparsed = parse_acyclic_parent_hydride(&named.name).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&reparsed.graph).unwrap());
        }
        for retained in [
            "water",
            "ammonia",
            "hydrogen chloride",
            "hydrogen sulfide",
            "phosphine",
            "phosphorane",
            "hydrazine",
        ] {
            let parsed = parse_acyclic_parent_hydride(retained).unwrap();
            assert_eq!(
                retained_acyclic_parent_name(&parsed.graph).unwrap(),
                Some(retained)
            );
        }
    }

    #[test]
    fn p22_retained_hw_replacement_and_homogeneous_rings_are_typed() {
        for parent in [
            RetainedHydrocarbonParent::Toluene,
            RetainedHydrocarbonParent::Xylene,
            RetainedHydrocarbonParent::Mesitylene,
        ] {
            assert_eq!(
                RetainedHydrocarbonParent::parse(parent.name()).unwrap(),
                parent
            );
        }
        assert_eq!(retained_heteromonocycle("pyridine").unwrap(), "pyridine");
        assert_eq!(
            hantzsch_widman_name(5, &[(1, Element::O)], RingSaturation::Mancude).unwrap(),
            "oxole"
        );
        assert!(
            replacement_monocycle("cyclohexane", &[(1, Element::O)])
                .unwrap()
                .contains("oxa")
        );
        assert!(
            large_mancude_heteromonocycle(11, &[(1, Element::N)])
                .unwrap()
                .contains("aza")
        );
        assert!(
            homogeneous_monocycle(Element::Si, 6)
                .unwrap()
                .starts_with("cyclohexa")
        );
        assert_eq!(
            repeating_heterounit_monocycle(3, Element::O, Element::Si).unwrap(),
            "cyclotrisiloxane"
        );
        assert_eq!(
            repeating_heterounit_monocycle(4, Element::O, Element::Ge).unwrap(),
            "cyclotetragermoxane"
        );
        let mut lambda_atoms = [(4, 4), (1, 6)];
        order_nonstandard_ring_atoms(&mut lambda_atoms);
        assert_eq!(lambda_atoms[0], (1, 6));
    }
}
