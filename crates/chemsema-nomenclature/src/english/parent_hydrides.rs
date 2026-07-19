//! Parent-hydride construction rules from Blue Book P-20 through P-22.

use super::fundamentals::{
    Element, LambdaDescriptor, basic_numerical_term, parse_basic_numerical_term,
};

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
        "pyridine",
        "pyridazine",
        "pyrimidine",
        "pyrazine",
        "pyrrole",
        "furan",
        "thiophene",
        "selenophene",
        "tellurophene",
        "imidazole",
        "pyrazole",
        "oxazole",
        "isoxazole",
        "thiazole",
        "isothiazole",
        "1,2,3-triazole",
        "1,2,4-triazole",
        "tetrazole",
        "pyran",
        "thiopyran",
        "selenopyran",
        "tellurapyran",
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
