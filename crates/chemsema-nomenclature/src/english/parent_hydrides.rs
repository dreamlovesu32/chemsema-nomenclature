//! Parent-hydride construction rules from Blue Book P-20 through P-22.

use super::fundamentals::{
    Element, LambdaDescriptor, basic_numerical_term, parse_basic_numerical_term,
};
use super::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use crate::graph::{BondKind, ChemicalGraphV1};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParentHydrideDesignation {
    // P-12.1/P-21.2.1: carbon parent hydrides used in this chapter can be PINs.
    Preferred,
    // P-12.2/P-20: noncarbon parent hydrides are preselected names for organic derivatives.
    Preselected,
    // P-21.1.1.2/P-21.1.2.1: some common hydride names are retained only for general
    // nomenclature.
    RetainedGeneral,
    // P-21.1.1.2: common inorganic names such as water/ammonia/hydrogen chloride are deferred for
    // inorganic PIN selection and are not promoted as organic PINs here.
    CommonDeferred,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AcyclicParentFamily {
    // P-21.1: one skeletal atom with standard or nonstandard bonding number.
    Mononuclear,
    // P-21.2.1: saturated unbranched acyclic hydrocarbons.
    Hydrocarbon,
    // P-21.2.2: unbranched chains of two or more identical heteroatoms.
    HomogeneousHeteroatom,
    // P-21.2.3.1: a(ba)n alternating heteroatom hydrides, excluding carbon and halogens.
    AlternatingHeteroatoms,
    // P-21.2.3.2/P-15.4.3: heteroacyclic chains named by skeletal replacement.
    SkeletalReplacement,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AcyclicParentHydrideResult {
    pub name: String,
    pub graph: ChemicalGraphV1,
    pub family: AcyclicParentFamily,
    pub designation: ParentHydrideDesignation,
}

// P-51.4.1.1: four heterounits necessarily contain at least four
// heteroatoms. This is only a necessary bound, never a complete heterounit
// count: heterogroups and principal-group exclusions need separate analysis.
pub(crate) fn has_minimum_replacement_heteroatoms(graph: &ChemicalGraphV1) -> bool {
    graph.atoms.iter().filter(|a| !matches!(a.atomic_number, 1 | 6)).count() >= 4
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
    // P-21.1.1/Table 2.1: systematic mononuclear parent hydrides for Groups 13-17, including the
    // listed exceptions such as oxidane, sulfane, bismuthane, alumane, and indigane.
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
    // P-21.1.2: nonstandard bonding numbers are indicated by a lambda descriptor before the
    // mononuclear hydride name; standard bonding numbers must not be redundantly marked.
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
    // P-21.2.1: ethane, propane, and butane are retained; higher saturated unbranched hydrocarbon
    // parents use numerical term + ane with terminal-a elision.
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

pub fn annulene_name(ring_size: usize) -> Result<String, String> {
    // P-22.1.2: `[n]annulene` names are available only for mancude monocyclic hydrocarbons with
    // n greater than 6; odd-membered annulenes carry indicated hydrogen at locant 1.
    if ring_size <= 6 {
        return Err("P-22.1.2 annulene names require n greater than 6".into());
    }
    if ring_size.is_multiple_of(2) {
        Ok(format!("[{ring_size}]annulene"))
    } else {
        Ok(format!("1H-[{ring_size}]annulene"))
    }
}

pub fn parse_annulene_name(name: &str) -> Result<usize, String> {
    // P-22.1.2 inverse: odd-membered annulenes require `1H-`; even-membered annulenes must not
    // carry indicated hydrogen solely from this rule, and `[6]annulene` is rejected.
    let (indicated, body) = if let Some(body) = name.strip_prefix("1H-") {
        (true, body)
    } else {
        (false, name)
    };
    let number = body
        .strip_prefix('[')
        .and_then(|rest| rest.strip_suffix("]annulene"))
        .ok_or("P-22.1.2 annulene name must be [n]annulene")?
        .parse::<usize>()
        .map_err(|_| "P-22.1.2 invalid annulene ring size")?;
    if number <= 6 {
        return Err("P-22.1.2 [6]annulene and smaller annulenes are not recommended".into());
    }
    if number.is_multiple_of(2) && indicated {
        return Err(
            "P-22.1.2 even-membered annulene must not carry indicated hydrogen here".into(),
        );
    }
    if !number.is_multiple_of(2) && !indicated {
        return Err("P-22.1.2 odd-membered annulene requires 1H indicated hydrogen".into());
    }
    Ok(number)
}

pub fn annulene_parent_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    // P-22.1.2 inverse graph operation: an even ring alternates double and
    // single bonds throughout. In an odd ring, locant 1 is the indicated-H
    // carbon and therefore has two single ring bonds; alternation begins at
    // the 2-3 bond.
    let ring_size = parse_annulene_name(name)?;
    let atoms = vec![
        ParentHydrideAtom {
            element: Element::C,
            bonding_number: 4,
        };
        ring_size
    ];
    let bonds = (0..ring_size)
        .map(|index| {
            let double = if ring_size.is_multiple_of(2) {
                index.is_multiple_of(2)
            } else {
                index % 2 == 1
            };
            if double {
                BondKind::Double
            } else {
                BondKind::Single
            }
        })
        .collect::<Vec<_>>();
    ParentHydrideSkeleton::cycle(&atoms, &bonds)?.to_chemical_graph()
}

pub fn annulene_parent_name(graph: &ChemicalGraphV1) -> Result<Option<String>, String> {
    // P-22.1.2 forward graph operation: recognize one unsubstituted carbon
    // cycle with the maximum possible number of noncumulative double bonds.
    // This is independent of atom ids, input ordering, or a printed example.
    let skeleton = match ParentHydrideSkeleton::from_chemical_graph(graph) {
        Ok(skeleton) => skeleton,
        Err(_) => return Ok(None),
    };
    let ring_size = skeleton.atoms.len();
    if ring_size <= 6
        || skeleton.bonds.len() != ring_size
        || skeleton
            .atoms
            .iter()
            .any(|atom| atom.element != Element::C || atom.bonding_number != 4)
    {
        return Ok(None);
    }

    let mut degree = vec![0usize; ring_size];
    let mut double_incidence = vec![0usize; ring_size];
    let mut double_count = 0usize;
    for bond in &skeleton.bonds {
        degree[bond.atoms[0]] += 1;
        degree[bond.atoms[1]] += 1;
        match bond.kind {
            BondKind::Single => {}
            BondKind::Double => {
                double_count += 1;
                double_incidence[bond.atoms[0]] += 1;
                double_incidence[bond.atoms[1]] += 1;
            }
            _ => return Ok(None),
        }
    }
    if degree.iter().any(|degree| *degree != 2)
        || double_incidence.iter().any(|count| *count > 1)
        || double_count != ring_size / 2
    {
        return Ok(None);
    }

    Ok(Some(annulene_name(ring_size)?))
}

pub fn homogeneous_acyclic_parent(element: Element, atom_count: usize) -> Result<String, String> {
    // P-21.2.2: homogeneous noncarbon chains use a multiplying prefix without final-vowel elision
    // before the mononuclear hydride name; terminal SH/OH functionality is ignored.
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
    // P-21.2.3/P-21.2.4: public helper for heterogeneous acyclic parent hydrides must route
    // through the same alternating-chain, skeletal-replacement, and lambda-numbering machinery as
    // graph-based naming. It must not concatenate `a` prefixes independently.
    if atoms.len() < 2 {
        return Err("P-21.2.3 heterogeneous chain requires at least two skeletal atoms".into());
    }
    let parent_atoms = atoms
        .iter()
        .map(|atom| ParentHydrideAtom {
            element: atom.element,
            bonding_number: atom
                .bonding_number
                .unwrap_or_else(|| standard_mononuclear_hydride(atom.element).hydrogen_count),
        })
        .collect::<Vec<_>>();
    name_ordered_acyclic_atoms(&parent_atoms).map(|(name, _, _)| name)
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
    // P-20/P-21: acyclic parent hydrides are saturated, unbranched skeletons named before
    // substituent affixes are added.
    let skeleton = ParentHydrideSkeleton::from_chemical_graph(graph)?;
    // P-21.2.2/P-52.1.2: N2H4 is the explicit exception to the ordinary
    // homogeneous-chain construction. Its preselected name is hydrazine;
    // diazane remains available only in general nomenclature. Apply the
    // exception on the graph-to-name path as well as in the inverse parser,
    // so a parsed hydrazine graph cannot canonicalize back to diazane.
    if skeleton.atoms == vec![standard_atom(Element::N); 2]
        && skeleton.bonds.len() == 1
        && skeleton.bonds[0].kind == crate::graph::BondKind::Single
    {
        return Ok(AcyclicParentHydrideResult {
            name: "hydrazine".into(),
            graph: graph.clone(),
            family: AcyclicParentFamily::HomogeneousHeteroatom,
            designation: ParentHydrideDesignation::Preselected,
        });
    }
    let order = canonical_chain_order(&skeleton)?;
    let atoms = order
        .iter()
        .map(|index| skeleton.atoms[*index])
        .collect::<Vec<_>>();
    if let Some(name) = p52_1_3_amine_selected_chain_name(&atoms) {
        return Ok(AcyclicParentHydrideResult {
            name: name.into(),
            graph: graph.clone(),
            family: AcyclicParentFamily::AlternatingHeteroatoms,
            designation: ParentHydrideDesignation::Preselected,
        });
    }
    let (name, family, designation) = name_ordered_acyclic_atoms(&atoms)?;
    Ok(AcyclicParentHydrideResult {
        name,
        graph: graph.clone(),
        family,
        designation,
    })
}

pub fn parse_acyclic_parent_hydride(name: &str) -> Result<AcyclicParentHydrideResult, String> {
    // P-20/P-21 inverse obligation: accept only names that rebuild a parent-hydride skeleton and
    // canonicalize back to the supplied spelling under the same P-21 family.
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
    if let Some(result) = parse_p52_1_3_amine_selected_chain_name(name)? {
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
    // P-21.1.1.2/P-21.1.2.1/P-21.2.2: retained/common hydride names are recognized separately
    // from the systematic/preselected path.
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
        // P-21.1.1/P-21.1.2: mononuclear hydrides use the standard table unless the atom has a
        // nonstandard bonding number, in which case lambda notation is mandatory.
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
        // P-21.2.1: all-carbon acyclic parent hydrides are the saturated unbranched alkane family.
        ensure_standard_chain_bonding(atoms)?;
        return Ok((
            acyclic_hydrocarbon_parent(atoms.len())?,
            AcyclicParentFamily::Hydrocarbon,
            ParentHydrideDesignation::Preferred,
        ));
    }
    if atoms.iter().all(|atom| atom.element == atoms[0].element) {
        // P-21.2.2/P-21.2.4: identical-heteroatom chains use multiplier + hydride name, with
        // locanted lambda descriptors added for nonstandard chain atoms.
        let base = homogeneous_acyclic_parent(atoms[0].element, atoms.len())?;
        let descriptors = render_chain_lambda_descriptors(atoms);
        return Ok((
            format!("{descriptors}{base}"),
            AcyclicParentFamily::HomogeneousHeteroatom,
            ParentHydrideDesignation::Preselected,
        ));
    }
    if let Some(name) = alternating_chain_name(atoms)? {
        // P-21.2.3.1/P-21.2.4: noncarbon alternating a(ba)n chains have
        // priority before carbon-containing skeletal replacement, but they
        // still carry the same locanted lambda head as every other acyclic
        // parent-hydride chain when bonding numbers are nonstandard.
        let descriptors = render_chain_lambda_descriptors(atoms);
        return Ok((
            format!("{descriptors}{name}"),
            AcyclicParentFamily::AlternatingHeteroatoms,
            ParentHydrideDesignation::Preselected,
        ));
    }
    if atoms.iter().any(|atom| atom.element == Element::C) {
        // P-21.2.3.2: carbon-containing heterogeneous chains are named by skeletal replacement.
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
    // P-21.2.3/P-21.2.4: number from the end giving lower heteroatom locants; then use the stated
    // heteroatom seniority order; then give lower locants to the higher nonstandard bonding
    // numbers where lambda descriptors are present.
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
    // P-21.2.4: chain lambda descriptors are locanted and precede the homogeneous parent name.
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
    // P-21.2.3.1: alternating heteroatom hydrides exclude carbon and halogens, require identical
    // terminal atoms, and use the terminal element later in the section's seniority sequence.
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

fn p52_1_3_amine_selected_chain_name(atoms: &[ParentHydrideAtom]) -> Option<&'static str> {
    // P-52.1.3, PDF pp. 438-439: the amine characteristic group is recognized in current
    // recommendations. Thus SiH3-NH-SiH2-NH-SiH3 is based on silane and is named
    // N,N′-disilylsilanediamine, not by the obsolete alternating-chain name trisilazane.
    let expected = [
        standard_atom(Element::Si),
        standard_atom(Element::N),
        standard_atom(Element::Si),
        standard_atom(Element::N),
        standard_atom(Element::Si),
    ];
    (atoms == expected).then_some("N,N′-disilylsilanediamine")
}

fn replacement_chain_name(atoms: &[ParentHydrideAtom]) -> Result<String, String> {
    // P-21.2.3.2/P-21.2.4: carbon-containing heterogeneous acyclic parents use replacement
    // prefixes, ordered by heteroatom seniority, before the unbranched hydrocarbon parent.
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
    // P-21.1.2 inverse: the only systematic nonstandard mononuclear marker here is λn before the
    // hydride name.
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
    // P-21.2.2/P-21.2.4 inverse: optional leading locanted lambda descriptors modify a
    // homogeneous parent-hydride chain, then canonicalization verifies the spelling.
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
    // P-21.2.3.1/P-21.2.4 inverse: separate the common locanted lambda head,
    // enumerate valid noncarbon/nonhalogen terminal-other pairs for the base,
    // then apply the descriptors before canonicalizing the complete spelling.
    let (descriptor, base) = split_optional_lambda_head(name);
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
            let Some(multiplier) = base.strip_suffix(&ending) else {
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
            apply_lambda_head(descriptor, &mut atoms)?;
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

fn parse_p52_1_3_amine_selected_chain_name(
    name: &str,
) -> Result<Option<AcyclicParentHydrideResult>, String> {
    // P-52.1.3 inverse: preserve the source-selected silane/amine analysis on name-to-structure.
    if name != "N,N′-disilylsilanediamine" {
        return Ok(None);
    }
    let atoms = [
        standard_atom(Element::Si),
        standard_atom(Element::N),
        standard_atom(Element::Si),
        standard_atom(Element::N),
        standard_atom(Element::Si),
    ];
    Ok(Some(parsed_acyclic_result(
        name,
        ParentHydrideSkeleton::chain(&atoms)?,
        AcyclicParentFamily::AlternatingHeteroatoms,
        ParentHydrideDesignation::Preselected,
    )?))
}

fn parse_replacement_chain_name(name: &str) -> Result<Option<AcyclicParentHydrideResult>, String> {
    let Some(skeleton) = replacement_skeleton(name)? else {return Ok(None)};
    Ok(Some(parsed_acyclic_result(
        name, skeleton,
        AcyclicParentFamily::SkeletalReplacement,
        ParentHydrideDesignation::Preferred,
    )?))
}

// P-21.2.3.2: preserve supplied numbering when a suffix still has to be attached.
pub(super) fn read_replacement_chain(name: &str) -> Result<Option<ChemicalGraphV1>, String> {
    replacement_skeleton(name)?.map(|s|s.to_chemical_graph()).transpose()
}

pub(super) fn numbered_replacement_parent(graph:&ChemicalGraphV1, anchor:usize)->Result<(String,usize),String>{
    let skeleton=ParentHydrideSkeleton::from_chemical_graph(graph)?;
    let order=canonical_chain_order(&skeleton)?;
    let atoms=order.iter().map(|&i|skeleton.atoms[i]).collect::<Vec<_>>();
    let mut site=order.iter().position(|&i|i==anchor).ok_or("missing mapped suffix site")?+1;
    if atoms.iter().eq(atoms.iter().rev()) {site=site.min(atoms.len()+1-site);}
    Ok((replacement_chain_name(&atoms)?,site))
}

fn replacement_skeleton(name: &str) -> Result<Option<ParentHydrideSkeleton>, String> {
    // P-21.2.3.2/P-21.2.4 inverse: split replacement prefixes from the hydrocarbon parent, apply
    // locants and optional lambda bonding numbers, then re-canonicalize.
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
    Ok(Some(ParentHydrideSkeleton::chain(&atoms)?))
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
    if heteroatoms
        .iter()
        .any(|(_, element)| hw_seniority(*element).is_none())
    {
        return Err("P-22.2.2.1.1 element is outside Table 2.4".into());
    }
    if heteroatoms
        .iter()
        .map(|(locant, _)| *locant)
        .collect::<std::collections::BTreeSet<_>>()
        .len()
        != heteroatoms.len()
    {
        return Err("P-22.2.2.1.1 two heteroatoms cannot occupy one ring locant".into());
    }

    // P-22.2.2.1.1-.3: locant 1 belongs to the most senior heteroatom; of the two directions,
    // choose the lowest heteroatom locant set and then the lowest locants in Table 2.4 order.
    // Treat the input locants as an unnumbered cyclic arrangement and establish the canonical
    // Hantzsch-Widman numbering here instead of trusting a caller-supplied orientation.
    let heteroatoms = canonical_hw_numbering(ring_size, heteroatoms);
    let stem = hw_stem(ring_size, saturation, &heteroatoms)?;

    // P-22.2.2.1.7: omit every locant for one heteroatom, and also when the element counts admit
    // only one cyclic arrangement up to rotation and reflection (for example tetrazole).
    let locants = if hw_locants_are_unambiguous(ring_size, &heteroatoms) {
        String::new()
    } else {
        let cited = HW_ELEMENTS[..22]
            .iter()
            .flat_map(|element| {
                heteroatoms.iter().filter_map(move |(locant, candidate)| {
                    (*candidate == *element).then_some(*locant)
                })
            })
            .collect::<Vec<_>>();
        format!(
            "{}-",
            cited
                .iter()
                .map(|locant| locant.to_string())
                .collect::<Vec<_>>()
                .join(",")
        )
    };
    // P-22.2.2.1.2-.3: repeated identical atoms use a multiplying prefix. Different atom kinds
    // are cited in decreasing Table 2.4 seniority, irrespective of their locant order.
    let mut prefixes = String::new();
    for element in HW_ELEMENTS {
        let count = heteroatoms
            .iter()
            .filter(|(_, candidate)| *candidate == element)
            .count();
        if count == 0 {
            continue;
        }
        let multiplier = if count == 1 {
            String::new()
        } else {
            basic_numerical_term(count)?
        };
        let mut group = multiplier;
        append_eliding_a(&mut group, hw_prefix(element));
        append_eliding_a(&mut prefixes, &group);
    }
    // P-22.2.2.1.1: the final `a` of the last replacement prefix is elided before the stem.
    if prefixes.ends_with('a') {
        prefixes.pop();
    }
    Ok(format!("{locants}{prefixes}{stem}"))
}

fn hw_stem(
    ring_size: usize,
    saturation: RingSaturation,
    heteroatoms: &[(usize, Element)],
) -> Result<&'static str, String> {
    let contains_nitrogen = heteroatoms
        .iter()
        .any(|(_, element)| *element == Element::N);
    // P-22.2.2.1.5.1-.2: the alternative 3-, 4-, and 5-membered stems are selected by the
    // presence of nitrogen (and, for a mancude 3-ring, by nitrogen being the only heteroatom).
    let stem = match (ring_size, saturation) {
        (3, RingSaturation::Mancude)
            if heteroatoms
                .iter()
                .all(|(_, element)| *element == Element::N) =>
        {
            "irine"
        }
        (3, RingSaturation::Mancude) => "irene",
        (3, RingSaturation::Saturated) if contains_nitrogen => "iridine",
        (3, RingSaturation::Saturated) => "irane",
        (4, RingSaturation::Mancude) => "ete",
        (4, RingSaturation::Saturated) if contains_nitrogen => "etidine",
        (4, RingSaturation::Saturated) => "etane",
        (5, RingSaturation::Mancude) => "ole",
        (5, RingSaturation::Saturated) if contains_nitrogen => "olidine",
        (5, RingSaturation::Saturated) => "olane",
        // P-22.2.2.1.6/Table 2.5: six-membered stems depend on the least senior heteroatom.
        (6, saturation) => {
            let least_senior = heteroatoms
                .iter()
                .max_by_key(|(_, element)| hw_seniority(*element))
                .map(|(_, element)| *element)
                .ok_or("P-22.2.2.1.6 six-membered ring lacks a heteroatom")?;
            let group = hw_six_member_group(least_senior);
            match (group, saturation) {
                ('A', RingSaturation::Mancude) | ('B', RingSaturation::Mancude) => "ine",
                ('C', RingSaturation::Mancude) => "inine",
                ('A', RingSaturation::Saturated) => "ane",
                ('B', RingSaturation::Saturated) | ('C', RingSaturation::Saturated) => "inane",
                _ => unreachable!(),
            }
        }
        (7, RingSaturation::Mancude) => "epine",
        (7, RingSaturation::Saturated) => "epane",
        (8, RingSaturation::Mancude) => "ocine",
        (8, RingSaturation::Saturated) => "ocane",
        (9, RingSaturation::Mancude) => "onine",
        (9, RingSaturation::Saturated) => "onane",
        (10, RingSaturation::Mancude) => "ecine",
        (10, RingSaturation::Saturated) => "ecane",
        _ => unreachable!(),
    };
    Ok(stem)
}

const HW_ELEMENTS: [Element; 24] = [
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
    Element::C,
    Element::At,
];

fn hw_seniority(element: Element) -> Option<usize> {
    // P-22.2.2.1.3/Table 2.4 contains the first 22 entries. Carbon and astatine are sentinels in
    // this fixed-size array and are deliberately excluded from Hantzsch-Widman replacement.
    HW_ELEMENTS[..22]
        .iter()
        .position(|candidate| *candidate == element)
}

const fn hw_prefix(element: Element) -> &'static str {
    // P-22.2.2.1.1/Table 2.4 differs from the general replacement table for bismuth (`bisma`).
    match element {
        Element::Bi => "bisma",
        _ => a_prefix(element),
    }
}

fn hw_six_member_group(element: Element) -> char {
    match element {
        Element::O | Element::S | Element::Se | Element::Te | Element::Bi => 'A',
        Element::N | Element::Si | Element::Ge | Element::Sn | Element::Pb => 'B',
        _ => 'C',
    }
}

fn canonical_hw_numbering(
    ring_size: usize,
    heteroatoms: &[(usize, Element)],
) -> Vec<(usize, Element)> {
    let at = |position: usize| {
        heteroatoms
            .iter()
            .find_map(|(locant, element)| (*locant == position + 1).then_some(*element))
    };
    let mut candidates = Vec::new();
    for origin in 0..ring_size {
        for direction in [1isize, -1] {
            let mut candidate = (0..ring_size)
                .filter_map(|offset| {
                    let position = (origin as isize + direction * offset as isize)
                        .rem_euclid(ring_size as isize) as usize;
                    at(position).map(|element| (offset + 1, element))
                })
                .collect::<Vec<_>>();
            if candidate.first().is_some_and(|(locant, _)| *locant == 1) {
                candidate.sort_by_key(|(locant, _)| *locant);
                candidates.push(candidate);
            }
        }
    }
    candidates
        .into_iter()
        .min_by_key(hw_numbering_key)
        .unwrap_or_default()
}

fn hw_numbering_key(heteroatoms: &Vec<(usize, Element)>) -> (usize, Vec<usize>, Vec<Vec<usize>>) {
    let first_seniority = heteroatoms
        .first()
        .and_then(|(_, element)| hw_seniority(*element))
        .unwrap_or(usize::MAX);
    let set = heteroatoms
        .iter()
        .map(|(locant, _)| *locant)
        .collect::<Vec<_>>();
    let by_element = HW_ELEMENTS[..22]
        .iter()
        .map(|element| {
            heteroatoms
                .iter()
                .filter_map(|(locant, candidate)| (*candidate == *element).then_some(*locant))
                .collect::<Vec<_>>()
        })
        .collect();
    (first_seniority, set, by_element)
}

fn hw_locants_are_unambiguous(ring_size: usize, heteroatoms: &[(usize, Element)]) -> bool {
    if heteroatoms.len() == 1 || heteroatoms.len() == ring_size {
        return true;
    }
    let mut counts = std::collections::BTreeMap::new();
    for (_, element) in heteroatoms {
        *counts
            .entry(hw_seniority(*element).unwrap())
            .or_insert(0usize) += 1;
    }
    let carbon_count = ring_size - heteroatoms.len();
    let mut arrangements = vec![Element::C; ring_size];
    let mut canonical = std::collections::BTreeSet::new();
    collect_hw_arrangements(
        0,
        &mut arrangements,
        &counts.into_iter().collect::<Vec<_>>(),
        carbon_count,
        &mut canonical,
    );
    canonical.len() == 1
}

fn collect_hw_arrangements(
    position: usize,
    arrangement: &mut [Element],
    counts: &[(usize, usize)],
    carbon_count: usize,
    canonical: &mut std::collections::BTreeSet<Vec<(usize, usize)>>,
) {
    if position == arrangement.len() {
        let carbon_seen = arrangement
            .iter()
            .filter(|element| **element == Element::C)
            .count();
        if carbon_seen != carbon_count {
            return;
        }
        let heteroatoms = arrangement
            .iter()
            .enumerate()
            .filter_map(|(index, element)| {
                (*element != Element::C).then_some((index + 1, *element))
            })
            .collect::<Vec<_>>();
        let numbered = canonical_hw_numbering(arrangement.len(), &heteroatoms)
            .into_iter()
            .map(|(locant, element)| (locant, hw_seniority(element).unwrap()))
            .collect();
        canonical.insert(numbered);
        return;
    }
    let mut choices = counts
        .iter()
        .filter_map(|(seniority, count)| {
            let element = HW_ELEMENTS[*seniority];
            let used = arrangement[..position]
                .iter()
                .filter(|candidate| **candidate == element)
                .count();
            (used < *count).then_some(element)
        })
        .collect::<Vec<_>>();
    let carbons_used = arrangement[..position]
        .iter()
        .filter(|element| **element == Element::C)
        .count();
    if carbons_used < carbon_count {
        choices.push(Element::C);
    }
    for element in choices {
        arrangement[position] = element;
        collect_hw_arrangements(position + 1, arrangement, counts, carbon_count, canonical);
    }
}

fn append_eliding_a(target: &mut String, value: &str) {
    if target.ends_with('a') && value.starts_with(['a', 'e', 'i', 'o', 'u']) {
        target.pop();
    }
    target.push_str(value);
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
    // P-22.2.5: homogeneous saturated heteromonocycles may be named by adding `cyclo` to the
    // homogeneous acyclic parent-hydride chain name.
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
    // P-22.2.6: repeating-unit cyclic hydrides cite `cyclo`, a non-elided multiplier for the
    // number of each element, the two `a` terms in the section order, and `ane`.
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
        // P-22.2.6 prints Bi and Sb between Si and As. Boron is also admitted here because the
        // same subsection explicitly gives cyclotriboraphosphane as a preselected example.
        Element::B => 8,
        Element::Bi => 9,
        Element::Sb => 10,
        Element::As => 11,
        Element::P => 12,
        Element::N => 13,
        Element::Te => 14,
        Element::Se => 15,
        Element::S => 16,
        Element::O => 17,
        _ => usize::MAX,
    }
}

pub fn order_nonstandard_ring_atoms(atoms: &mut [(usize, u8)]) {
    // P-22.2.7.2: when identical skeletal atoms have different nonstandard bonding numbers,
    // assign the lower locant to the higher bonding number.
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
        assert_eq!(annulene_name(10).unwrap(), "[10]annulene");
        assert_eq!(annulene_name(13).unwrap(), "1H-[13]annulene");
        assert_eq!(parse_annulene_name("[12]annulene").unwrap(), 12);
        assert_eq!(parse_annulene_name("1H-[7]annulene").unwrap(), 7);
        assert!(parse_annulene_name("[6]annulene").is_err());
        assert!(parse_annulene_name("[7]annulene").is_err());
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
                    element: Element::P,
                    bonding_number: None
                },
                HeteroChainAtom {
                    element: Element::O,
                    bonding_number: None
                },
                HeteroChainAtom {
                    element: Element::P,
                    bonding_number: None
                },
            ])
            .unwrap()
            .ends_with("phosphoxane")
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
        // P-22.2.2.1.2-.7 source examples exercise repeated prefixes, element-seniority
        // numbering, nitrogen-dependent stems, six-membered stem groups, and locant omission.
        assert_eq!(
            hantzsch_widman_name(
                8,
                &[(1, Element::N), (5, Element::N)],
                RingSaturation::Mancude,
            )
            .unwrap(),
            "1,5-diazocine"
        );
        assert_eq!(
            hantzsch_widman_name(
                5,
                &[(1, Element::O), (3, Element::O)],
                RingSaturation::Saturated,
            )
            .unwrap(),
            "1,3-dioxolane"
        );
        assert_eq!(
            hantzsch_widman_name(
                5,
                &[(1, Element::S), (3, Element::N)],
                RingSaturation::Mancude,
            )
            .unwrap(),
            "1,3-thiazole"
        );
        assert_eq!(
            hantzsch_widman_name(
                7,
                &[(1, Element::O), (2, Element::S), (6, Element::S)],
                RingSaturation::Saturated,
            )
            .unwrap(),
            "1,2,6-oxadithiepane"
        );
        assert_eq!(
            hantzsch_widman_name(
                6,
                &[(1, Element::S), (3, Element::Se)],
                RingSaturation::Saturated,
            )
            .unwrap(),
            "1,3-thiaselenane"
        );
        assert_eq!(
            hantzsch_widman_name(
                5,
                &[
                    (1, Element::N),
                    (2, Element::N),
                    (3, Element::N),
                    (4, Element::N),
                ],
                RingSaturation::Mancude,
            )
            .unwrap(),
            "tetrazole"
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
