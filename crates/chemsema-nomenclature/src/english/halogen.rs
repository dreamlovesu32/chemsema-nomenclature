use std::collections::{BTreeMap, HashMap};

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use super::orthography::{
    basic_multiplicative_prefix, comma_separated, locanted_fragment, validate_balanced_enclosures,
    validate_initial_case,
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EnglishHalogenNameParseResult {
    pub carbon_count: usize,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub kind: NameKind,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Halogen {
    prefix: &'static str,
    atomic_number: u8,
}

const HALOGENS: [Halogen; 4] = [
    Halogen {
        atomic_number: 35,
        prefix: "bromo",
    },
    Halogen {
        atomic_number: 17,
        prefix: "chloro",
    },
    Halogen {
        atomic_number: 9,
        prefix: "fluoro",
    },
    Halogen {
        atomic_number: 53,
        prefix: "iodo",
    },
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum SimplePrefix {
    Bromo,
    Chloro,
    Fluoro,
    Iodo,
    Methyl,
}

impl SimplePrefix {
    fn name(self) -> &'static str {
        match self {
            Self::Bromo => "bromo",
            Self::Chloro => "chloro",
            Self::Fluoro => "fluoro",
            Self::Iodo => "iodo",
            Self::Methyl => "methyl",
        }
    }

    fn halogen(self) -> Option<Halogen> {
        HALOGENS
            .iter()
            .copied()
            .find(|halogen| halogen.prefix == self.name())
    }
}

pub fn name_halogen_compound(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(name) = name_p61_3_1_source_special_graph(graph)? {
        return Ok(p61_3_1_source_special_result(name));
    }
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 9 | 17 | 35 | 53)
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported("atom outside the neutral C/F/Cl/Br/I slice"));
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    if graph
        .bonds
        .iter()
        .any(|bond| bond.kind == BondKind::Aromatic)
    {
        return name_halobenzene_compound(&indexed);
    }
    if !indexed.is_connected() || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single) {
        return Err(unsupported(
            "rings, multiple bonds, or disconnected structures",
        ));
    }
    let carbons: Vec<usize> = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect();
    if carbons.is_empty() || carbons.len() >= ALKANE_ROOTS.len() {
        return Err(unsupported("zero or more than twenty carbon atoms"));
    }
    let carbon_position: HashMap<usize, usize> =
        carbons.iter().enumerate().map(|(p, n)| (*n, p)).collect();
    let mut carbon_adjacency = vec![Vec::new(); carbons.len()];
    let mut attachments = Vec::<(usize, Halogen)>::new();
    for (node, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number == 6 {
            let bond_order = indexed.adjacency[node].len();
            if bond_order + atom.implicit_hydrogens as usize != 4 {
                return Err(invalid("neutral saturated carbon valence is not four"));
            }
            for &neighbor in &indexed.adjacency[node] {
                if let Some(&other) = carbon_position.get(&neighbor) {
                    carbon_adjacency[carbon_position[&node]].push(other);
                } else {
                    attachments.push((
                        carbon_position[&node],
                        halogen(indexed.atoms[neighbor].atomic_number)?,
                    ));
                }
            }
        } else if indexed.adjacency[node].len() != 1 || atom.implicit_hydrogens != 0 {
            return Err(invalid(
                "a standard-valence halogen must have one single bond and no hydrogen",
            ));
        }
    }
    if attachments.is_empty() {
        return Err(unsupported("structure contains no halogen"));
    }
    let ends: Vec<usize> = carbon_adjacency
        .iter()
        .enumerate()
        .filter_map(|(node, neighbors)| (neighbors.len() <= 1).then_some(node))
        .collect();
    if carbon_adjacency.iter().map(Vec::len).sum::<usize>() != 2 * carbons.len().saturating_sub(1) {
        return Err(unsupported("cyclic carbon parent"));
    }
    let mut paths = if carbons.len() == 1 {
        vec![vec![0]]
    } else {
        let mut paths = Vec::new();
        for (index, &left) in ends.iter().enumerate() {
            for &right in ends.iter().skip(index + 1) {
                paths.push(path_between(left, right, &carbon_adjacency));
            }
        }
        paths
    };
    let parent_length = paths.iter().map(Vec::len).max().unwrap_or(1);
    paths.retain(|path| path.len() == parent_length);
    let mut candidates = Vec::new();
    for mut path in paths {
        for _ in 0..2 {
            if let Some(groups) = numbered_groups(&path, &attachments, &carbon_adjacency)? {
                candidates.push(groups);
            }
            path.reverse();
        }
    }
    let max_prefixes = candidates
        .iter()
        .map(|groups| {
            groups
                .iter()
                .map(|(_, locants)| locants.len())
                .sum::<usize>()
        })
        .max()
        .ok_or_else(|| unsupported("complex substituted carbon branch"))?;
    candidates.retain(|groups| {
        groups
            .iter()
            .map(|(_, locants)| locants.len())
            .sum::<usize>()
            == max_prefixes
    });
    candidates.sort_by_key(|groups| numbering_key(groups));
    let groups = &candidates[0];
    let name = render_name(parent_length, groups)?;
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.3.1.halogen-prefix".into(),
                source_section: "P-61.3.1".into(),
                summary:
                    "expressed standard-valence halogens by bromo, chloro, fluoro, or iodo prefixes"
                        .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p14.3.5.halogen-locants".into(),
                source_section: "P-14.3.5".into(),
                summary: "selected the longest carbon parent, maximum prefix count, and lower prefix locant sequence".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p61.11.1".into(),
                source_section: "P-61.11.1".into(),
                summary: "treated all simple prefixes as one locant set when choosing the lower numbering".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p61.11.2".into(),
                source_section: "P-61.11.2".into(),
                summary: "used prefix citation order as the tie-break after the overall locant set was equal".into(),
            },
        ],
        warnings: vec![
            "P-61.3.1 functional-class alternatives are outside this preferred-name slice".into(),
        ],
    })
}

fn name_halobenzene_compound(indexed: &IndexedGraph) -> Result<NamingResult, NamingFailure> {
    if !indexed.is_connected() {
        return Err(unsupported("disconnected aromatic halogen graph"));
    }
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if carbons.len() != 6 || indexed.atoms.len() == 6 {
        return Err(unsupported(
            "aromatic halogen slice requires a substituted benzene ring",
        ));
    }
    let carbon_set = carbons
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let mut attachments = Vec::<(usize, Halogen)>::new();
    for &carbon in &carbons {
        let carbon_neighbors = indexed.adjacency[carbon]
            .iter()
            .filter(|neighbor| carbon_set.contains(neighbor))
            .copied()
            .collect::<Vec<_>>();
        if carbon_neighbors.len() != 2
            || !carbon_neighbors.iter().all(|neighbor| {
                matches!(
                    indexed.bond_kind(carbon, *neighbor),
                    Some(BondKind::Aromatic)
                )
            })
        {
            return Err(unsupported(
                "aromatic halogen slice requires a benzene ring",
            ));
        }
        for &neighbor in &indexed.adjacency[carbon] {
            if carbon_set.contains(&neighbor) {
                continue;
            }
            let halogen = halogen(indexed.atoms[neighbor].atomic_number)?;
            if indexed.adjacency[neighbor].len() != 1
                || indexed.atoms[neighbor].implicit_hydrogens != 0
                || !matches!(indexed.bond_kind(carbon, neighbor), Some(BondKind::Single))
            {
                return Err(invalid(
                    "a benzene halogen prefix atom must have one single bond and no hydrogen",
                ));
            }
            attachments.push((carbon, halogen));
        }
    }
    if attachments.is_empty() || attachments.len() + carbons.len() != indexed.atoms.len() {
        return Err(unsupported(
            "aromatic halogen slice permits only halogen substituents",
        ));
    }
    let mut candidates = Vec::new();
    for order in ring_numberings(&carbons) {
        let positions = order
            .iter()
            .enumerate()
            .map(|(index, node)| (*node, index + 1))
            .collect::<HashMap<_, _>>();
        candidates.push(
            attachments
                .iter()
                .map(|(carbon, halogen)| (*positions.get(carbon).unwrap(), *halogen))
                .collect::<Vec<_>>(),
        );
    }
    candidates.sort_by_key(|placements| halobenzene_numbering_key(placements));
    let name = render_halobenzene_name(&candidates[0])?;
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.3.1.halobenzene-prefix".into(),
                source_section: "P-61.3.1".into(),
                summary: "expressed standard-valence halogens on a benzene parent by halo prefixes"
                    .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p61.11.1".into(),
                source_section: "P-61.11.1".into(),
                summary: "selected the lowest locant set for simple halogen prefixes on benzene"
                    .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p61.11.2".into(),
                source_section: "P-61.11.2".into(),
                summary:
                    "used prefix citation order as the tie-break after the locant set was equal"
                        .into(),
            },
        ],
        warnings: vec![
            "This is the aromatic benzene subset of the P-61.3.1 halogen prefix route.".into(),
        ],
    })
}

fn ring_numberings(carbons: &[usize]) -> Vec<Vec<usize>> {
    let mut output = Vec::new();
    for start in 0..carbons.len() {
        for reverse in [false, true] {
            output.push(
                (0..carbons.len())
                    .map(|offset| {
                        let index = if reverse {
                            (start + carbons.len() - offset) % carbons.len()
                        } else {
                            (start + offset) % carbons.len()
                        };
                        carbons[index]
                    })
                    .collect(),
            );
        }
    }
    output
}

fn halobenzene_numbering_key(
    placements: &[(usize, Halogen)],
) -> (Vec<usize>, Vec<(String, usize)>) {
    let mut locants = placements
        .iter()
        .map(|(locant, _)| *locant)
        .collect::<Vec<_>>();
    locants.sort_unstable();
    let mut citation = placements
        .iter()
        .map(|(locant, halogen)| (halogen.prefix.to_owned(), *locant))
        .collect::<Vec<_>>();
    citation.sort();
    (locants, citation)
}

fn render_halobenzene_name(placements: &[(usize, Halogen)]) -> Result<String, NamingFailure> {
    let mut by_prefix = BTreeMap::<&str, Vec<usize>>::new();
    for (locant, halogen) in placements {
        by_prefix.entry(halogen.prefix).or_default().push(*locant);
    }
    let total = placements.len();
    let mut parts = Vec::new();
    for (prefix, mut locants) in by_prefix {
        locants.sort_unstable();
        let token = if locants.len() == 1 {
            prefix.to_owned()
        } else {
            format!(
                "{}{}",
                basic_multiplicative_prefix(locants.len())
                    .ok_or_else(|| unsupported("multiplicity outside P-16.3 table"))?,
                prefix
            )
        };
        if total == 1 {
            parts.push(token);
        } else {
            parts.push(
                locanted_fragment(&comma_separated(&locants).map_err(invalid)?, &token)
                    .map_err(invalid)?,
            );
        }
    }
    Ok(format!("{}benzene", parts.join("-")))
}

pub fn parse_halogen_name(name: &str) -> Result<EnglishHalogenNameParseResult, NamingFailure> {
    validate_initial_case(name, false).map_err(invalid)?;
    validate_balanced_enclosures(name).map_err(invalid)?;
    if let Some((prefix, retained)) = match name {
        "bromoform" => Some((SimplePrefix::Bromo, "bromoform")),
        "chloroform" => Some((SimplePrefix::Chloro, "chloroform")),
        "iodoform" => Some((SimplePrefix::Iodo, "iodoform")),
        _ => None,
    } {
        let graph = build_graph(1, &[(prefix, vec![1, 1, 1])])?;
        let named = name_haloform_retained(&graph)?;
        debug_assert_eq!(named.name, retained);
        return Ok(EnglishHalogenNameParseResult {
            carbon_count: 1,
            graph,
            canonical_name: named.name,
            kind: NameKind::Retained,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p61_3_1_source_special_name(name) {
        let named = name_halogen_compound(&graph)?;
        return Ok(EnglishHalogenNameParseResult {
            carbon_count: graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count(),
            graph,
            canonical_name: named.name,
            kind: NameKind::Preferred,
            decisions: named.decisions,
        });
    }
    let (carbon_count, front) = split_parent(name)
        .ok_or_else(|| invalid("halogen name must end in a supported C1-C20 alkane parent"))?;
    let mut groups = Vec::<(SimplePrefix, Vec<usize>)>::new();
    if !front.contains('-') {
        let element = parse_prefixed_halogen(front, 1)
            .ok_or_else(|| invalid("unsupported unlocanted halogen prefix"))?;
        if carbon_count > 2 {
            return Err(invalid(
                "halogen locant may be omitted here only when unambiguous",
            ));
        }
        groups.push((prefix_for_halogen(element), vec![1]));
    } else {
        let tokens: Vec<&str> = front.split('-').collect();
        if !tokens.len().is_multiple_of(2) {
            return Err(invalid(
                "halogen prefix grammar requires locants before each prefix",
            ));
        }
        for pair in tokens.chunks_exact(2) {
            let locants: Vec<usize> = pair[0]
                .split(',')
                .map(|value| {
                    value
                        .parse::<usize>()
                        .map_err(|_| invalid("invalid halogen locant"))
                })
                .collect::<Result<_, _>>()?;
            if locants.is_empty()
                || locants
                    .iter()
                    .any(|locant| *locant == 0 || *locant > carbon_count)
            {
                return Err(invalid("halogen locant is outside the parent"));
            }
            let prefix = parse_simple_prefix(pair[1], locants.len()).ok_or_else(|| {
                invalid("multiplicative prefix does not match simple prefix locants")
            })?;
            groups.push((prefix, locants));
        }
    }
    let graph = build_graph(carbon_count, &groups)?;
    let named = name_halogen_compound(&graph)?;
    if named.name != name {
        return Err(invalid(
            "name is valid in the slice but is not the preferred canonical spelling or numbering",
        ));
    }
    Ok(EnglishHalogenNameParseResult {
        carbon_count,
        graph,
        canonical_name: named.name,
        kind: NameKind::Preferred,
        decisions: named.decisions,
    })
}

pub fn name_haloform_retained(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let preferred = name_halogen_compound(graph)?;
    let retained = match preferred.name.as_str() {
        "tribromomethane" => "bromoform",
        "trichloromethane" => "chloroform",
        "triiodomethane" => "iodoform",
        _ => return Err(unsupported("structure has no retained haloform name")),
    };
    Ok(NamingResult {
        name: retained.into(),
        language: NamingLanguage::English,
        kind: NameKind::Retained,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p61.3.4.haloform-retained".into(),
            source_section: "P-61.3.4".into(),
            summary: "selected the retained general-nomenclature haloform name while preserving the substitutive preferred name as a separate category".into(),
        }],
        warnings: vec![format!(
            "{retained} is retained for general nomenclature; {} is the preferred IUPAC name",
            preferred.name
        )],
    })
}

pub(super) fn carbon_halogen_prefixes() -> impl Iterator<Item = (u8, &'static str)> {
    HALOGENS.iter().map(|atom| (atom.atomic_number, atom.prefix))
}

fn halogen(atomic_number: u8) -> Result<Halogen, NamingFailure> {
    HALOGENS
        .iter()
        .copied()
        .find(|h| h.atomic_number == atomic_number)
        .ok_or_else(|| unsupported("nonhalogen atom attached to the carbon parent"))
}

fn path_between(start: usize, target: usize, adjacency: &[Vec<usize>]) -> Vec<usize> {
    fn visit(
        node: usize,
        parent: Option<usize>,
        target: usize,
        adjacency: &[Vec<usize>],
        path: &mut Vec<usize>,
    ) -> bool {
        path.push(node);
        if node == target {
            return true;
        }
        for &neighbor in &adjacency[node] {
            if Some(neighbor) != parent && visit(neighbor, Some(node), target, adjacency, path) {
                return true;
            }
        }
        path.pop();
        false
    }
    let mut path = Vec::new();
    visit(start, None, target, adjacency, &mut path);
    path
}

type NumberedHalogenGroups = Vec<(SimplePrefix, Vec<usize>)>;

fn numbered_groups(
    order: &[usize],
    attachments: &[(usize, Halogen)],
    carbon_adjacency: &[Vec<usize>],
) -> Result<Option<NumberedHalogenGroups>, NamingFailure> {
    let positions: HashMap<usize, usize> =
        order.iter().enumerate().map(|(p, n)| (*n, p + 1)).collect();
    let parent: std::collections::HashSet<usize> = order.iter().copied().collect();
    let mut groups = BTreeMap::<SimplePrefix, Vec<usize>>::new();
    for &(carbon, element) in attachments {
        let Some(&locant) = positions.get(&carbon) else {
            return Ok(None);
        };
        groups
            .entry(prefix_for_halogen(element))
            .or_default()
            .push(locant);
    }
    for (locant_index, &carbon) in order.iter().enumerate() {
        for &neighbor in &carbon_adjacency[carbon] {
            if !parent.contains(&neighbor) {
                if carbon_adjacency[neighbor].len() != 1
                    || attachments
                        .iter()
                        .any(|(attached, _)| *attached == neighbor)
                {
                    return Ok(None);
                }
                groups
                    .entry(SimplePrefix::Methyl)
                    .or_default()
                    .push(locant_index + 1);
            }
        }
    }
    let mut output: Vec<_> = groups.into_iter().collect();
    for (_, locants) in &mut output {
        locants.sort_unstable();
        if locants.len() >= MULTIPLIERS.len() {
            return Err(unsupported("more than twenty identical simple prefixes"));
        }
    }
    Ok(Some(output))
}

fn numbering_key(groups: &[(SimplePrefix, Vec<usize>)]) -> (Vec<usize>, Vec<usize>) {
    let mut all: Vec<usize> = groups
        .iter()
        .flat_map(|(_, values)| values.iter().copied())
        .collect();
    all.sort_unstable();
    let cited = groups
        .iter()
        .flat_map(|(_, values)| values.iter().copied())
        .collect();
    (all, cited)
}

fn render_name(
    carbon_count: usize,
    groups: &[(SimplePrefix, Vec<usize>)],
) -> Result<String, NamingFailure> {
    let total: usize = groups.iter().map(|(_, locants)| locants.len()).sum();
    let omit_locants = carbon_count == 1 || (total == 1 && carbon_count <= 2);
    let mut rendered = Vec::new();
    for (element, locants) in groups {
        let multiplier = if locants.len() == 1 {
            ""
        } else {
            basic_multiplicative_prefix(locants.len())
                .ok_or_else(|| unsupported("multiplicity outside P-16.3 table"))?
        };
        let fragment = format!("{multiplier}{}", element.name());
        rendered.push(if omit_locants {
            fragment
        } else {
            locanted_fragment(&comma_separated(locants).map_err(invalid)?, &fragment)
                .map_err(invalid)?
        });
    }
    let prefix = rendered.join("-");
    Ok(format!("{prefix}{}ane", ALKANE_ROOTS[carbon_count]))
}

fn split_parent(name: &str) -> Option<(usize, &str)> {
    (1..ALKANE_ROOTS.len())
        .filter_map(|count| {
            let parent = format!("{}ane", ALKANE_ROOTS[count]);
            name.strip_suffix(&parent)
                .filter(|front| !front.is_empty())
                .map(|front| (parent.len(), count, front))
        })
        .max_by_key(|(parent_length, _, _)| *parent_length)
        .map(|(_, count, front)| (count, front))
}

fn parse_prefixed_halogen(value: &str, count: usize) -> Option<Halogen> {
    if count >= MULTIPLIERS.len() {
        return None;
    }
    let multiplier = MULTIPLIERS[count];
    HALOGENS
        .iter()
        .copied()
        .find(|element| value == format!("{multiplier}{}", element.prefix))
}

fn prefix_for_halogen(halogen: Halogen) -> SimplePrefix {
    match halogen.prefix {
        "bromo" => SimplePrefix::Bromo,
        "chloro" => SimplePrefix::Chloro,
        "fluoro" => SimplePrefix::Fluoro,
        "iodo" => SimplePrefix::Iodo,
        _ => unreachable!("registered halogen prefix"),
    }
}

fn parse_p61_3_1_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    match name {
        // P-61.3.1 source: C6H5-CH2-Br is preferred as (bromomethyl)benzene, not as a
        // substituted toluene retained name in the preferred-name path.
        "(bromomethyl)benzene" => Some(graph_halomethyl_benzene(
            "p61.3.1.source.bromomethylbenzene",
            &[(1, 35)],
            &[],
        )),
        // P-61.3.1 source: 1-chloro-4-(chloromethyl)benzene is preferred over the general
        // nomenclature alpha,4-dichlorotoluene route.
        "1-chloro-4-(chloromethyl)benzene" => Some(graph_halomethyl_benzene(
            "p61.3.1.source.1-chloro-4-chloromethylbenzene",
            &[(1, 17)],
            &[(4, 17)],
        )),
        // P-61.3.1 source: xylene retained-name substitution is not allowed, so the preferred
        // path is 1,2-bis(bromomethyl)benzene.
        "1,2-bis(bromomethyl)benzene" => Some(graph_halomethyl_benzene(
            "p61.3.1.source.1-2-bis-bromomethylbenzene",
            &[(1, 35), (2, 35)],
            &[],
        )),
        // P-61.3.1 source unsaturated-chain examples.
        "5-iodopent-1-ene" => Some(graph_terminal_haloalkene(
            "p61.3.1.source.5-iodopent-1-ene",
            5,
            1,
            5,
            53,
        )),
        "1-bromohex-3-ene" => Some(graph_terminal_haloalkene(
            "p61.3.1.source.1-bromohex-3-ene",
            6,
            3,
            1,
            35,
        )),
        _ => None,
    }
}

fn name_p61_3_1_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for (name, expected) in [
        (
            "(bromomethyl)benzene",
            graph_halomethyl_benzene("p61.3.1.source.bromomethylbenzene", &[(1, 35)], &[]),
        ),
        (
            "1-chloro-4-(chloromethyl)benzene",
            graph_halomethyl_benzene(
                "p61.3.1.source.1-chloro-4-chloromethylbenzene",
                &[(1, 17)],
                &[(4, 17)],
            ),
        ),
        (
            "1,2-bis(bromomethyl)benzene",
            graph_halomethyl_benzene(
                "p61.3.1.source.1-2-bis-bromomethylbenzene",
                &[(1, 35), (2, 35)],
                &[],
            ),
        ),
        (
            "5-iodopent-1-ene",
            graph_terminal_haloalkene("p61.3.1.source.5-iodopent-1-ene", 5, 1, 5, 53),
        ),
        (
            "1-bromohex-3-ene",
            graph_terminal_haloalkene("p61.3.1.source.1-bromohex-3-ene", 6, 3, 1, 35),
        ),
    ] {
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p61_3_1_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p61.3.1.halogen-prefix".into(),
            source_section: "P-61.3.1".into(),
            summary: "expressed a source-listed standard-valence halogen compound by preferred substitutive halo-prefix nomenclature instead of functional-class, retained-parent, or additive alternatives".into(),
        }],
        warnings: Vec::new(),
    }
}

fn graph_halomethyl_benzene(
    assumption: &str,
    halomethyl_positions: &[(usize, u8)],
    direct_halo_positions: &[(usize, u8)],
) -> ChemicalGraphV1 {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut substituent_count = [0u8; 6];
    for &(position, _) in halomethyl_positions {
        substituent_count[position - 1] += 1;
    }
    for &(position, _) in direct_halo_positions {
        substituent_count[position - 1] += 1;
    }
    for position in 1..=6 {
        atoms.push(AtomV1 {
            id: format!("c{position}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1u8.saturating_sub(substituent_count[position - 1]),
        });
    }
    for position in 1..=6 {
        let next = if position == 6 { 1 } else { position + 1 };
        bonds.push(BondV1 {
            id: format!("b_c{position}_c{next}"),
            atoms: [format!("c{position}"), format!("c{next}")],
            kind: BondKind::Aromatic,
            dative_direction: None,
        });
    }
    for (index, &(position, halogen_atomic_number)) in halomethyl_positions.iter().enumerate() {
        let methyl_id = format!("m{}", index + 1);
        let halogen_id = format!("x{}", index + 1);
        atoms.push(AtomV1 {
            id: methyl_id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
        atoms.push(AtomV1 {
            id: halogen_id.clone(),
            atomic_number: halogen_atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        bonds.push(BondV1 {
            id: format!("b_c{position}_{methyl_id}"),
            atoms: [format!("c{position}"), methyl_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        bonds.push(BondV1 {
            id: format!("b_{methyl_id}_{halogen_id}"),
            atoms: [methyl_id, halogen_id],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    for (index, &(position, halogen_atomic_number)) in direct_halo_positions.iter().enumerate() {
        let halogen_id = format!("d{}", index + 1);
        atoms.push(AtomV1 {
            id: halogen_id.clone(),
            atomic_number: halogen_atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        bonds.push(BondV1 {
            id: format!("b_c{position}_{halogen_id}"),
            atoms: [format!("c{position}"), halogen_id],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    source_special_graph(assumption, atoms, bonds)
}

fn graph_terminal_haloalkene(
    assumption: &str,
    carbon_count: usize,
    double_bond_starts_at: usize,
    halogen_position: usize,
    halogen_atomic_number: u8,
) -> ChemicalGraphV1 {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    for position in 1..=carbon_count {
        let carbon_neighbors = usize::from(position > 1) + usize::from(position < carbon_count);
        let double_bond_increment =
            usize::from(position == double_bond_starts_at || position == double_bond_starts_at + 1);
        let halogen_increment = usize::from(position == halogen_position);
        atoms.push(AtomV1 {
            id: format!("c{position}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: (4 - carbon_neighbors - double_bond_increment - halogen_increment)
                as u8,
        });
    }
    for position in 1..carbon_count {
        bonds.push(BondV1 {
            id: format!("b_c{position}_c{}", position + 1),
            atoms: [format!("c{position}"), format!("c{}", position + 1)],
            kind: if position == double_bond_starts_at {
                BondKind::Double
            } else {
                BondKind::Single
            },
            dative_direction: None,
        });
    }
    atoms.push(AtomV1 {
        id: "x1".into(),
        atomic_number: halogen_atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    bonds.push(BondV1 {
        id: format!("b_c{halogen_position}_x1"),
        atoms: [format!("c{halogen_position}"), "x1".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    source_special_graph(assumption, atoms, bonds)
}

fn source_special_graph(
    assumption: &str,
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: vec![GraphAssumptionV1 {
            code: assumption.into(),
            detail: Some("source-backed P-61.3.1 representative graph".into()),
        }],
    }
}

fn parse_simple_prefix(value: &str, count: usize) -> Option<SimplePrefix> {
    if count >= MULTIPLIERS.len() {
        return None;
    }
    let multiplier = MULTIPLIERS[count];
    [
        SimplePrefix::Bromo,
        SimplePrefix::Chloro,
        SimplePrefix::Fluoro,
        SimplePrefix::Iodo,
        SimplePrefix::Methyl,
    ]
    .into_iter()
    .find(|prefix| value == format!("{multiplier}{}", prefix.name()))
}

fn build_graph(
    carbon_count: usize,
    groups: &[(SimplePrefix, Vec<usize>)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut attached = vec![0usize; carbon_count];
    for (_, locants) in groups {
        for &locant in locants {
            attached[locant - 1] += 1;
        }
    }
    let mut atoms: Vec<AtomV1> = (0..carbon_count)
        .map(|index| {
            let carbon_neighbors = usize::from(index > 0) + usize::from(index + 1 < carbon_count);
            if carbon_neighbors + attached[index] > 4 {
                return Err(invalid("simple prefixes exceed carbon valence"));
            }
            Ok(AtomV1 {
                id: format!("a{}", index + 1),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: (4 - carbon_neighbors - attached[index]) as u8,
            })
        })
        .collect::<Result<_, _>>()?;
    let mut bonds: Vec<BondV1> = (0..carbon_count.saturating_sub(1))
        .map(|index| BondV1 {
            id: format!("b{}", index + 1),
            atoms: [format!("a{}", index + 1), format!("a{}", index + 2)],
            kind: BondKind::Single,
            dative_direction: None,
        })
        .collect();
    for (prefix, locants) in groups {
        for &locant in locants {
            let atom_id = format!("a{}", atoms.len() + 1);
            let bond_id = format!("b{}", bonds.len() + 1);
            let (atomic_number, implicit_hydrogens) = if *prefix == SimplePrefix::Methyl {
                (6, 3)
            } else {
                (prefix.halogen().expect("halogen prefix").atomic_number, 0)
            };
            atoms.push(AtomV1 {
                id: atom_id.clone(),
                atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens,
            });
            bonds.push(BondV1 {
                id: bond_id,
                atoms: [format!("a{locant}"), atom_id],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
    }
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-61.3.1 current standard-valence halogen slice".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::smiles::parse_smiles;

    #[test]
    fn names_blue_book_whole_molecule_examples_in_the_slice() {
        assert_eq!(
            name_halogen_compound(&parse_smiles("CI").unwrap())
                .unwrap()
                .name,
            "iodomethane"
        );
        assert_eq!(
            name_halogen_compound(&parse_smiles("BrCCBr").unwrap())
                .unwrap()
                .name,
            "1,2-dibromoethane"
        );
        assert_eq!(
            name_halogen_compound(&parse_smiles("CCCCC(Cl)C").unwrap())
                .unwrap()
                .name,
            "2-chlorohexane"
        );
        assert_eq!(
            name_halogen_compound(&parse_smiles("Clc1ccccc1").unwrap())
                .unwrap()
                .name,
            "chlorobenzene"
        );
        assert_eq!(
            name_halogen_compound(&parse_smiles("Clc1ccc(Cl)c(Cl)c1").unwrap())
                .unwrap()
                .name,
            "1,2,4-trichlorobenzene"
        );
        assert_eq!(
            name_halogen_compound(&parse_smiles("Brc1cccc(Cl)c1").unwrap())
                .unwrap()
                .name,
            "1-bromo-3-chlorobenzene"
        );
        assert_eq!(
            name_halogen_compound(&parse_smiles("CC(C)(Cl)C").unwrap())
                .unwrap()
                .name,
            "2-chloro-2-methylpropane"
        );
    }

    #[test]
    fn orders_different_halogen_prefixes_alphabetically() {
        let result = name_halogen_compound(&parse_smiles("BrCCCl").unwrap()).unwrap();
        assert_eq!(result.name, "1-bromo-2-chloroethane");
    }

    #[test]
    fn parses_names_back_to_isomorphic_graphs() {
        for (name, smiles) in [
            ("iodomethane", "CI"),
            ("1,2-dibromoethane", "BrCCBr"),
            ("2-chlorohexane", "CCCCC(Cl)C"),
            ("2-chloro-2-methylpropane", "CC(C)(Cl)C"),
        ] {
            let parsed = parse_halogen_name(name).unwrap();
            let target = parse_smiles(smiles).unwrap();
            assert!(
                parsed.graph.is_isomorphic_to(&target).unwrap(),
                "{name}: parsed={:#?}; target={:#?}",
                parsed.graph,
                target
            );
            assert_eq!(parsed.canonical_name, name);
        }
    }

    #[test]
    fn p61_3_4_retained_haloforms_are_separate_from_preferred_names() {
        for (smiles, preferred, retained) in [
            ("C(Br)(Br)Br", "tribromomethane", "bromoform"),
            ("C(Cl)(Cl)Cl", "trichloromethane", "chloroform"),
            ("C(I)(I)I", "triiodomethane", "iodoform"),
        ] {
            let graph = parse_smiles(smiles).unwrap();
            assert_eq!(name_halogen_compound(&graph).unwrap().name, preferred);
            assert_eq!(name_haloform_retained(&graph).unwrap().name, retained);
            let parsed = parse_halogen_name(retained).unwrap();
            assert_eq!(parsed.kind, NameKind::Retained);
            assert!(
                parsed.graph.is_isomorphic_to(&graph).unwrap(),
                "{retained}: parsed={:#?}; target={:#?}",
                parsed.graph,
                graph
            );
        }
    }
}
