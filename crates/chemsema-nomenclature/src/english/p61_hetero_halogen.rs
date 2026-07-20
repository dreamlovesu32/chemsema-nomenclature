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
enum HeteroHalogen {
    Bromo,
    Chloro,
    Fluoro,
    Iodo,
}

impl HeteroHalogen {
    fn prefix(self) -> &'static str {
        match self {
            Self::Bromo => "bromo",
            Self::Chloro => "chloro",
            Self::Fluoro => "fluoro",
            Self::Iodo => "iodo",
        }
    }

    fn atomic_number(self) -> u8 {
        match self {
            Self::Bromo => 35,
            Self::Chloro => 17,
            Self::Fluoro => 9,
            Self::Iodo => 53,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6132HeteroHalogenParseResult {
    pub parent_name: String,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

pub fn name_p61_3_2_hetero_halogen(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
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
                5 | 13 | 14 | 31 | 32 | 49 | 50 | 53 | 81 | 82 | 83 | 9 | 17 | 35
            )
    }) {
        return Err(unsupported(
            "atom outside the neutral mononuclear heteroatom-halogen slice",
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
            "P-61.3.2 slice requires exactly one supported mononuclear parent hydride center",
        ));
    }
    let (center, hydride) = centers[0];
    let mut groups = BTreeMap::<HeteroHalogen, usize>::new();
    let mut bond_order = 0usize;
    for &neighbor in &indexed.adjacency[center] {
        if indexed.bond_kind(center, neighbor) != Some(BondKind::Single) {
            return Err(unsupported(
                "heteroatom-halogen slice accepts only single bonds",
            ));
        }
        let halogen = halogen_from_atomic_number(indexed.atoms[neighbor].atomic_number)
            .ok_or_else(|| unsupported("nonhalogen substituent attached to heteroatom parent"))?;
        if indexed.atoms[neighbor].implicit_hydrogens != 0 || indexed.adjacency[neighbor].len() != 1
        {
            return Err(invalid("standard-valence halogen must be terminal"));
        }
        *groups.entry(halogen).or_default() += 1;
        bond_order += 1;
    }
    if groups.is_empty() {
        return Err(unsupported("no heteroatom-attached halogen prefix"));
    }
    if usize::from(indexed.atoms[center].implicit_hydrogens) + bond_order
        != usize::from(hydride.hydrogen_count)
    {
        return Err(invalid(
            "parent hydride center does not have its standard bonding number",
        ));
    }
    let name = format!("{}{}", render_prefix_groups(&groups)?, hydride.name);
    Ok(result(&name))
}

pub fn parse_p61_3_2_hetero_halogen(
    name: &str,
) -> Result<P6132HeteroHalogenParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.3.2 name has surrounding whitespace or is empty",
        ));
    }
    let (prefix_text, hydride) = split_parent(name)?;
    let groups = parse_prefix_groups(prefix_text)?;
    let graph = graph_for(hydride, &groups)?;
    let named = name_p61_3_2_hetero_halogen(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-61.3.2 name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P6132HeteroHalogenParseResult {
        parent_name: hydride.name.into(),
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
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
        .ok_or_else(|| unsupported("name does not end in a supported P-61.3.2 parent hydride"))
}

fn parse_prefix_groups(prefix_text: &str) -> Result<BTreeMap<HeteroHalogen, usize>, NamingFailure> {
    let mut output = BTreeMap::new();
    let mut text = prefix_text;
    while !text.is_empty() {
        let (halogen, count, consumed) = parse_prefix_token(text)?;
        *output.entry(halogen).or_default() += count;
        text = &text[consumed..];
    }
    Ok(output)
}

fn parse_prefix_token(text: &str) -> Result<(HeteroHalogen, usize, usize), NamingFailure> {
    for halogen in [
        HeteroHalogen::Bromo,
        HeteroHalogen::Chloro,
        HeteroHalogen::Fluoro,
        HeteroHalogen::Iodo,
    ] {
        for count in (1..=4).rev() {
            let token = if count == 1 {
                halogen.prefix().to_owned()
            } else {
                format!("{}{}", MULTIPLIERS[count], halogen.prefix())
            };
            if text.starts_with(&token) {
                return Ok((halogen, count, token.len()));
            }
        }
    }
    Err(unsupported("unsupported P-61.3.2 halogen prefix token"))
}

fn graph_for(
    hydride: MononuclearHydride,
    groups: &BTreeMap<HeteroHalogen, usize>,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let halogen_count = groups.values().sum::<usize>();
    if halogen_count == 0 || halogen_count > usize::from(hydride.hydrogen_count) {
        return Err(invalid(
            "halogen substitution count exceeds the mononuclear parent hydride valence",
        ));
    }
    let mut atoms = vec![AtomV1 {
        id: "a1".into(),
        atomic_number: atomic_number(hydride.element),
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydride.hydrogen_count - halogen_count as u8,
    }];
    let mut bonds = Vec::new();
    let mut next = 2usize;
    for (&halogen, count) in groups {
        for _ in 0..*count {
            atoms.push(AtomV1 {
                id: format!("a{next}"),
                atomic_number: halogen.atomic_number(),
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            });
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: ["a1".into(), format!("a{next}")],
                kind: BondKind::Single,
                dative_direction: None,
            });
            next += 1;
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

fn render_prefix_groups(groups: &BTreeMap<HeteroHalogen, usize>) -> Result<String, NamingFailure> {
    let mut rendered = Vec::new();
    for (&halogen, &count) in groups {
        if count >= MULTIPLIERS.len() {
            return Err(unsupported("too many repeated P-61.3.2 halogen prefixes"));
        }
        rendered.push(if count == 1 {
            halogen.prefix().to_owned()
        } else {
            format!("{}{}", MULTIPLIERS[count], halogen.prefix())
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
        Element::Bi,
    ]
    .into_iter()
    .map(standard_mononuclear_hydride)
    .collect()
}

fn halogen_from_atomic_number(value: u8) -> Option<HeteroHalogen> {
    match value {
        35 => Some(HeteroHalogen::Bromo),
        17 => Some(HeteroHalogen::Chloro),
        9 => Some(HeteroHalogen::Fluoro),
        53 => Some(HeteroHalogen::Iodo),
        _ => None,
    }
}

fn result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p61.3.2.heteroatom-halogen-prefix".into(),
            source_section: "P-61.3.2".into(),
            summary: "used bromo, chloro, fluoro, or iodo prefixes for supported standard-valence halogens attached to a mononuclear heteroatom parent hydride".into(),
        }],
        warnings: vec![
            "This is a narrow public API subdomain for P-61.3.2 and is not whole-leaf completion."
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
        rule_area: "P-61.3.2 first public heteroatom-halogen slice".into(),
    }
}
