use std::collections::BTreeMap;

use crate::english::fundamentals::Element;
use crate::english::parent_graph::{atomic_number, element_from_atomic_number};
use crate::english::parent_hydrides::{MononuclearHydride, standard_mononuclear_hydride};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::MULTIPLIERS;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum HeteroIsocyanato {
    Isocyanato,
    Isoselenocyanato,
    Isothiocyanato,
    Isotellurocyanato,
}

impl HeteroIsocyanato {
    fn prefix(self) -> &'static str {
        match self {
            Self::Isocyanato => "isocyanato",
            Self::Isoselenocyanato => "isoselenocyanato",
            Self::Isothiocyanato => "isothiocyanato",
            Self::Isotellurocyanato => "isotellurocyanato",
        }
    }

    fn terminal_atomic_number(self) -> u8 {
        match self {
            Self::Isocyanato => 8,
            Self::Isothiocyanato => 16,
            Self::Isoselenocyanato => 34,
            Self::Isotellurocyanato => 52,
        }
    }

    fn rule_id(self) -> &'static str {
        match self {
            Self::Isocyanato => "en.iupac2013.p61.8.isocyanato-prefix",
            Self::Isoselenocyanato => "en.iupac2013.p61.8.isoselenocyanato-prefix",
            Self::Isothiocyanato => "en.iupac2013.p61.8.isothiocyanato-prefix",
            Self::Isotellurocyanato => "en.iupac2013.p61.8.isotellurocyanato-prefix",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P618HeteroIsocyanatoParseResult {
    pub parent_name: String,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

pub fn name_p61_8_hetero_isocyanato(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    if graph.atoms.iter().any(|atom| {
        atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || !matches!(
                atom.atomic_number,
                5 | 13 | 14 | 32 | 49 | 50 | 81 | 82 | 7 | 6 | 8 | 16 | 34 | 52
            )
    }) {
        return Err(unsupported(
            "atom outside the neutral mononuclear heteroatom isocyanato slice",
        ));
    }

    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let centers = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            supported_parent_hydride(atom.atomic_number).map(|hydride| (index, hydride))
        })
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Err(unsupported(
            "P-61.8 heteroatom isocyanato slice requires exactly one supported mononuclear parent hydride center",
        ));
    }
    let (center, hydride) = centers[0];
    let mut groups = BTreeMap::<HeteroIsocyanato, usize>::new();
    let mut bond_order = 0usize;
    let mut consumed = std::collections::HashSet::<usize>::new();
    for &neighbor in &indexed.adjacency[center] {
        if indexed.bond_kind(center, neighbor) != Some(BondKind::Single) {
            return Err(unsupported(
                "P-61.8 heteroatom isocyanato slice accepts only single attachment bonds",
            ));
        }
        let (group, atoms) =
            match_attached_isocyanato(&indexed, center, neighbor).ok_or_else(|| {
                unsupported("non-isocyanato substituent attached to heteroatom parent")
            })?;
        for atom in atoms {
            if !consumed.insert(atom) {
                return Err(invalid("duplicate P-61.8 isocyanato group atom"));
            }
        }
        *groups.entry(group).or_default() += 1;
        bond_order += 1;
    }
    if groups.is_empty() {
        return Err(unsupported("no heteroatom-attached isocyanato prefix"));
    }
    if usize::from(indexed.atoms[center].implicit_hydrogens) + bond_order
        != usize::from(hydride.hydrogen_count)
    {
        return Err(invalid(
            "parent hydride center does not have its standard bonding number",
        ));
    }
    let name = format!("{}{}", render_prefix_groups(&groups)?, hydride.name);
    Ok(result(&groups, &name))
}

pub fn parse_p61_8_hetero_isocyanato(
    name: &str,
) -> Result<P618HeteroIsocyanatoParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.8 heteroatom isocyanato name has surrounding whitespace or is empty",
        ));
    }
    let (prefix_text, hydride) = split_parent(name)?;
    let groups = parse_prefix_groups(prefix_text)?;
    let graph = graph_for(hydride, &groups)?;
    let named = name_p61_8_hetero_isocyanato(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-61.8 heteroatom isocyanato name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P618HeteroIsocyanatoParseResult {
        parent_name: hydride.name.into(),
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn match_attached_isocyanato(
    indexed: &IndexedGraph,
    center: usize,
    attached_n: usize,
) -> Option<(HeteroIsocyanato, Vec<usize>)> {
    if indexed.atoms[attached_n].atomic_number != 7
        || indexed.atoms[attached_n].implicit_hydrogens != 0
        || indexed.atoms[attached_n].formal_charge != 0
    {
        return None;
    }
    let carbons = indexed.adjacency[attached_n]
        .iter()
        .copied()
        .filter(|node| *node != center)
        .collect::<Vec<_>>();
    if carbons.len() != 1
        || indexed.bond_kind(attached_n, carbons[0]) != Some(BondKind::Double)
        || indexed.atoms[carbons[0]].atomic_number != 6
        || indexed.atoms[carbons[0]].formal_charge != 0
        || indexed.atoms[carbons[0]].implicit_hydrogens != 0
    {
        return None;
    }
    let terminal = indexed.adjacency[carbons[0]]
        .iter()
        .copied()
        .filter(|node| *node != attached_n)
        .collect::<Vec<_>>();
    if terminal.len() != 1
        || indexed.bond_kind(carbons[0], terminal[0]) != Some(BondKind::Double)
        || indexed.atoms[terminal[0]].formal_charge != 0
        || indexed.atoms[terminal[0]].implicit_hydrogens != 0
    {
        return None;
    }
    let group = match indexed.atoms[terminal[0]].atomic_number {
        8 => HeteroIsocyanato::Isocyanato,
        16 => HeteroIsocyanato::Isothiocyanato,
        34 => HeteroIsocyanato::Isoselenocyanato,
        52 => HeteroIsocyanato::Isotellurocyanato,
        _ => return None,
    };
    Some((group, vec![attached_n, carbons[0], terminal[0]]))
}

fn split_parent(name: &str) -> Result<(&str, MononuclearHydride), NamingFailure> {
    supported_parent_hydrides()
        .into_iter()
        .filter_map(|hydride| {
            name.strip_suffix(hydride.name)
                .filter(|prefix| !prefix.is_empty())
                .map(|prefix| (prefix, hydride))
        })
        .max_by_key(|(_, hydride)| hydride.name.len())
        .ok_or_else(|| unsupported("name does not end in a supported P-61.8 parent hydride"))
}

fn parse_prefix_groups(
    prefix_text: &str,
) -> Result<BTreeMap<HeteroIsocyanato, usize>, NamingFailure> {
    let mut output = BTreeMap::new();
    let mut text = prefix_text;
    while !text.is_empty() {
        let (group, count, consumed) = parse_prefix_token(text)?;
        *output.entry(group).or_default() += count;
        text = &text[consumed..];
    }
    Ok(output)
}

fn parse_prefix_token(text: &str) -> Result<(HeteroIsocyanato, usize, usize), NamingFailure> {
    for group in [
        HeteroIsocyanato::Isoselenocyanato,
        HeteroIsocyanato::Isotellurocyanato,
        HeteroIsocyanato::Isothiocyanato,
        HeteroIsocyanato::Isocyanato,
    ] {
        for count in (1..=4).rev() {
            let token = if count == 1 {
                group.prefix().to_owned()
            } else {
                format!("{}{}", MULTIPLIERS[count], group.prefix())
            };
            if text.starts_with(&token) {
                return Ok((group, count, token.len()));
            }
        }
    }
    Err(unsupported("unsupported P-61.8 isocyanato prefix token"))
}

fn graph_for(
    hydride: MononuclearHydride,
    groups: &BTreeMap<HeteroIsocyanato, usize>,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let group_count = groups.values().sum::<usize>();
    if group_count == 0 || group_count > usize::from(hydride.hydrogen_count) {
        return Err(invalid(
            "isocyanato substitution count exceeds the mononuclear parent hydride valence",
        ));
    }
    let mut atoms = vec![AtomV1 {
        id: "a1".into(),
        atomic_number: atomic_number(hydride.element),
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydride.hydrogen_count - group_count as u8,
    }];
    let mut bonds = Vec::new();
    let mut next = 2usize;
    for (&group, count) in groups {
        for _ in 0..*count {
            atoms.push(atom(next, 7));
            atoms.push(atom(next + 1, 6));
            atoms.push(atom(next + 2, group.terminal_atomic_number()));
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: ["a1".into(), format!("a{next}")],
                kind: BondKind::Single,
                dative_direction: None,
            });
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: [format!("a{next}"), format!("a{}", next + 1)],
                kind: BondKind::Double,
                dative_direction: None,
            });
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: [format!("a{}", next + 1), format!("a{}", next + 2)],
                kind: BondKind::Double,
                dative_direction: None,
            });
            next += 3;
        }
    }
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..next).map(|index| format!("a{index}")).collect(),
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn atom(index: usize, atomic_number: u8) -> AtomV1 {
    AtomV1 {
        id: format!("a{index}"),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    }
}

fn render_prefix_groups(
    groups: &BTreeMap<HeteroIsocyanato, usize>,
) -> Result<String, NamingFailure> {
    let mut rendered = Vec::new();
    for (&group, &count) in groups {
        if count >= MULTIPLIERS.len() {
            return Err(unsupported("too many repeated P-61.8 isocyanato prefixes"));
        }
        rendered.push(if count == 1 {
            group.prefix().to_owned()
        } else {
            format!("{}{}", MULTIPLIERS[count], group.prefix())
        });
    }
    Ok(rendered.join(""))
}

fn supported_parent_hydride(atomic_number_value: u8) -> Option<MononuclearHydride> {
    let element = element_from_atomic_number(atomic_number_value).ok()?;
    supported_parent_hydrides()
        .into_iter()
        .find(|hydride| hydride.element == element)
}

fn supported_parent_hydrides() -> Vec<MononuclearHydride> {
    [
        Element::B,
        Element::Al,
        Element::Ga,
        Element::In,
        Element::Tl,
        Element::Si,
        Element::Ge,
        Element::Sn,
        Element::Pb,
    ]
    .into_iter()
    .map(standard_mononuclear_hydride)
    .collect()
}

fn result(groups: &BTreeMap<HeteroIsocyanato, usize>, name: &str) -> NamingResult {
    let mut decisions = Vec::new();
    for &group in groups.keys() {
        decisions.push(RuleDecision {
            rule_id: group.rule_id().into(),
            source_section: "P-61.8".into(),
            summary: format!(
                "used the {} prefix for an isocyanato or chalcogen analogue attached to a supported mononuclear heteroatom parent hydride",
                group.prefix()
            ),
        });
    }
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: vec![
            "This is a narrow public API subdomain for P-61.8 and is not whole-leaf completion."
                .into(),
        ],
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-61.8 heteroatom isocyanato parent-hydride slice".into(),
    }
}
