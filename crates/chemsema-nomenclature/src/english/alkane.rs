use std::cmp::Ordering;
use std::collections::{BTreeMap, HashSet, VecDeque};

use super::fundamentals::basic_numerical_term;
use crate::graph::{BondKind, ChemicalGraphV1, IndexedGraph, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

pub(super) const ALKANE_ROOTS: [&str; 21] = [
    "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec",
    "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos",
];

pub(super) const ALKANE_STEM_LIMIT: usize = 9999;

pub(super) const MULTIPLIERS: [&str; 21] = [
    "",
    "",
    "di",
    "tri",
    "tetra",
    "penta",
    "hexa",
    "hepta",
    "octa",
    "nona",
    "deca",
    "undeca",
    "dodeca",
    "trideca",
    "tetradeca",
    "pentadeca",
    "hexadeca",
    "heptadeca",
    "octadeca",
    "nonadeca",
    "icosa",
];

const COMPLEX_MULTIPLIERS: [&str; 21] = [
    "",
    "",
    "bis",
    "tris",
    "tetrakis",
    "pentakis",
    "hexakis",
    "heptakis",
    "octakis",
    "nonakis",
    "decakis",
    "undecakis",
    "dodecakis",
    "tridecakis",
    "tetradecakis",
    "pentadecakis",
    "hexadecakis",
    "heptadecakis",
    "octadecakis",
    "nonadecakis",
    "icosakis",
];

pub(super) fn alkane_root(carbons: usize) -> Option<String> {
    match carbons {
        1..=20 => Some(ALKANE_ROOTS[carbons].to_owned()),
        21..=ALKANE_STEM_LIMIT => {
            let mut term = basic_numerical_term(carbons).ok()?;
            if !term.ends_with('a') {
                return None;
            }
            term.pop();
            Some(term)
        }
        _ => None,
    }
}

pub(super) fn alkane_parent_name(carbons: usize) -> Option<String> {
    Some(format!("{}ane", alkane_root(carbons)?))
}

#[derive(Debug, Clone)]
pub(super) struct Substituent {
    pub(super) locant: usize,
    pub(super) carbon_count: usize,
    pub(super) base_name: String,
    pub(super) alphabet_key: String,
    pub(super) complex: bool,
}

#[derive(Debug, Clone)]
pub(super) struct PrefixGroup {
    pub(super) base_name: String,
    pub(super) complex: bool,
    pub(super) locants: Vec<usize>,
}

#[derive(Debug, Clone)]
pub(super) struct SubstituentName {
    pub(super) rendered: String,
    pub(super) alphabet_key: String,
    pub(super) carbon_count: usize,
    pub(super) complex: bool,
}

#[derive(Debug, Clone)]
struct SubstituentCandidate {
    path_len: usize,
    free_valence_locant: usize,
    substituents: Vec<Substituent>,
    locants_sorted: Vec<usize>,
    citation_locants: Vec<usize>,
    rendered_name: String,
    carbon_count: usize,
}

#[derive(Debug, Clone)]
struct UnsaturatedCandidate {
    substituents: Vec<Substituent>,
    multiple_locants: Vec<usize>,
    double_locants: Vec<usize>,
    substituent_locants: Vec<usize>,
    citation_locants: Vec<usize>,
    rendered_name: String,
}

#[derive(Debug, Clone)]
struct HydrocarbonSubstituentCandidate {
    free_valence_locant: usize,
    substituents: Vec<Substituent>,
    multiple_locants: Vec<usize>,
    double_locants: Vec<usize>,
    substituent_locants: Vec<usize>,
    citation_locants: Vec<usize>,
    rendered_name: String,
}

pub(super) fn name_acyclic_hydrocarbon(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    if graph.bonds.iter().all(|bond| bond.kind == BondKind::Single) {
        return name_alkane(graph);
    }

    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    validate_unsaturated_hydrocarbon_scope(graph, &indexed)?;

    let paths = longest_paths(&indexed.adjacency);
    let parent_length = paths.first().map_or(1, Vec::len);
    if parent_length > ALKANE_STEM_LIMIT {
        return Err(NamingFailure::Unsupported {
            feature: format!("acyclic hydrocarbon parent chain with {parent_length} carbons"),
            rule_area: "English hydrocarbon stem table beyond Table 1.4".into(),
        });
    }

    let max_multiple_bonds = paths
        .iter()
        .map(|path| path_multiple_bond_count(path, &indexed))
        .max()
        .unwrap_or(0);
    let paths: Vec<Vec<usize>> = paths
        .into_iter()
        .filter(|path| path_multiple_bond_count(path, &indexed) == max_multiple_bonds)
        .collect();
    let max_double_bonds = paths
        .iter()
        .map(|path| path_double_bond_count(path, &indexed))
        .max()
        .unwrap_or(0);
    let paths: Vec<Vec<usize>> = paths
        .into_iter()
        .filter(|path| path_double_bond_count(path, &indexed) == max_double_bonds)
        .collect();

    let mut candidates = Vec::new();
    let mut unsupported_branch = false;
    for path in paths {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            match build_unsaturated_candidate(&oriented, &indexed) {
                Some(candidate) => candidates.push(candidate),
                None => unsupported_branch = true,
            }
        }
    }
    if unsupported_branch {
        return Err(NamingFailure::Unsupported {
            feature: "unsaturated or multiply attached substituent on a remaining senior parent candidate".into(),
            rule_area: "Blue Book P-32 and P-46 unsaturated substituent nomenclature".into(),
        });
    }
    candidates.sort_by(compare_unsaturated_candidates);
    let winner = candidates.first().ok_or_else(|| NamingFailure::Ambiguous {
        message: "no English acyclic hydrocarbon naming candidate survived".into(),
    })?;

    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.hydrocarbon.acyclic.scope".into(),
            source_section: "P-31.1.2".into(),
            summary: "validated one connected neutral acyclic carbon hydride with single, double, or triple bonds".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.3.2".into(),
            source_section: "P-44.3.2".into(),
            summary: format!("selected a longest parent chain containing {parent_length} carbons"),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.4.1.1".into(),
            source_section: "P-44.4.1.1".into(),
            summary: format!("retained longest chains with {max_multiple_bonds} multiple bonds"),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.4.1.2".into(),
            source_section: "P-44.4.1.2".into(),
            summary: format!("retained chains with {max_double_bonds} double bonds"),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p31.1.1.1".into(),
            source_section: "P-31.1.1".into(),
            summary: format!(
                "assigned multiple-bond locants {:?}, with double-bond locants {:?}",
                winner.multiple_locants, winner.double_locants
            ),
        },
    ];
    if !winner.substituents.is_empty() {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p45.2".into(),
            source_section: "P-45.2.1-P-45.2.3".into(),
            summary: "applied prefix count, prefix locants, and citation-order locants after unsaturation criteria".into(),
        });
    }
    let graph_multiple_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind != BondKind::Single)
        .count();
    if graph_multiple_bonds > max_multiple_bonds {
        decisions.extend([
            RuleDecision {
                rule_id: "en.iupac2013.p32.1.1".into(),
                source_section: "P-32.1.1".into(),
                summary: "formed unsaturated substituent prefixes with free-valence locants senior to unsaturation locants".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p46.1.unsaturated".into(),
                source_section: "P-46.1".into(),
                summary: "recursively selected longest unsaturated substituent chains before multiple-bond criteria".into(),
            },
        ]);
    }
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p31.1.2.2.1".into(),
        source_section: "P-31.1.2.1-P-31.1.2.2.1".into(),
        summary: "constructed the preferred acyclic alkene, alkyne, or enyne name".into(),
    });

    Ok(NamingResult {
        name: winner.rendered_name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

#[derive(Debug, Clone)]
struct Candidate {
    path_len: usize,
    substituents: Vec<Substituent>,
    locants_sorted: Vec<usize>,
    citation_locants: Vec<usize>,
    rendered_name: String,
}

pub fn name_alkane(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    validate_alkane_scope(graph, &indexed)?;

    let paths = longest_paths(&indexed.adjacency);
    let parent_length = paths.first().map_or(1, Vec::len);
    if parent_length > ALKANE_STEM_LIMIT {
        return Err(NamingFailure::Unsupported {
            feature: format!("alkane parent chain with {parent_length} carbons"),
            rule_area: "English alkane stem table beyond Table 1.4".into(),
        });
    }

    let max_substituents = paths
        .iter()
        .map(|path| substituent_count(path, &indexed.adjacency))
        .max()
        .unwrap_or(0);
    let parent_paths: Vec<Vec<usize>> = paths
        .into_iter()
        .filter(|path| substituent_count(path, &indexed.adjacency) == max_substituents)
        .collect();

    let mut candidates = Vec::new();
    let mut unsupported_complex = false;
    for path in parent_paths {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            match build_candidate(&oriented, &indexed.adjacency) {
                Ok(candidate) => candidates.push(candidate),
                Err(()) => unsupported_complex = true,
            }
        }
    }
    if unsupported_complex {
        return Err(NamingFailure::Unsupported {
            feature: "compound or complex alkyl substituent on a remaining senior parent candidate"
                .into(),
            rule_area: "Blue Book P-46 recursive substituent-chain selection".into(),
        });
    }

    candidates.sort_by(compare_candidates);
    let winner = candidates.first().ok_or_else(|| NamingFailure::Ambiguous {
        message: "no English alkane naming candidate survived".into(),
    })?;

    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.alkane.scope".into(),
            source_section: "P-15.1.7.1".into(),
            summary: "validated one connected, neutral, acyclic saturated hydrocarbon".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p21.2.1".into(),
            source_section: "P-21.2.1".into(),
            summary: format!(
                "formed the saturated acyclic hydrocarbon parent from a {parent_length}-carbon chain using retained C2-C4 names or the Table 1.4 numerical term"
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.3.2".into(),
            source_section: "P-44.3.2".into(),
            summary: format!("selected a longest parent chain containing {parent_length} carbons"),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p45.2.1".into(),
            source_section: "P-45.2.1".into(),
            summary: format!(
                "retained parent candidates with {max_substituents} substituent groups cited as prefixes"
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p45.2.2".into(),
            source_section: "P-45.2.2".into(),
            summary: format!(
                "selected lower substituent locant set {:?}",
                winner.locants_sorted
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p45.2.3".into(),
            source_section: "P-45.2.3".into(),
            summary: format!(
                "compared locants in order of citation {:?}",
                winner.citation_locants
            ),
        },
    ];
    if winner.substituents.iter().any(|item| item.complex) {
        decisions.extend([
            RuleDecision {
                rule_id: "en.iupac2013.p46.1".into(),
                source_section: "P-46.1".into(),
                summary: "recursively selected and numbered principal chains in compound alkyl substituents".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p57.1".into(),
                source_section: "P-57.1.1-P-57.1.4".into(),
                summary: "used preferred alkyl substituent prefixes, including retained tert-butyl where applicable".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p14.5.2".into(),
                source_section: "P-14.5.2".into(),
                summary: "ordered compound substituent prefixes by the first letter of the complete prefix name".into(),
            },
        ]);
    }
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p15.1.7.1".into(),
        source_section: "P-15.1.7.1.1-P-15.1.7.1.5".into(),
        summary: "constructed the preferred English alkane name".into(),
    });

    Ok(NamingResult {
        name: winner.rendered_name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn validate_alkane_scope(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<(), NamingFailure> {
    if original.components.len() != 1 || original.components[0].count != 1 {
        return Err(unsupported(
            "multiple components",
            "P-15 alkane nomenclature",
        ));
    }
    if !original.stereo.is_empty() {
        return Err(unsupported(
            "stereochemical elements",
            "P-9 stereochemistry",
        ));
    }
    for atom in &graph.atoms {
        if atom.atomic_number != 6 {
            return Err(unsupported(
                "noncarbon atom",
                "parent hydrides beyond hydrocarbons",
            ));
        }
        if atom.isotope.is_some() {
            return Err(unsupported(
                "isotopic modification",
                "P-8 isotopic modification",
            ));
        }
        if atom.formal_charge != 0 || atom.radical != RadicalState::None {
            return Err(unsupported("charge or radical", "P-7 radicals and ions"));
        }
    }
    if original
        .bonds
        .iter()
        .any(|bond| bond.kind != BondKind::Single)
    {
        return Err(unsupported(
            "multiple or aromatic bond",
            "P-31 unsaturated hydrocarbons",
        ));
    }
    if !graph.is_connected() {
        return Err(NamingFailure::InvalidInput {
            message: "single declared component is disconnected".into(),
        });
    }
    if original.bonds.len() + 1 != original.atoms.len() {
        return Err(unsupported(
            "cyclic hydrocarbon",
            "P-22 and later cyclic parent hydrides",
        ));
    }
    for (index, atom) in graph.atoms.iter().enumerate() {
        let degree = graph.adjacency[index].len();
        if degree > 4 || degree + usize::from(atom.implicit_hydrogens) != 4 {
            return Err(NamingFailure::InvalidInput {
                message: format!("atom {} has invalid saturated carbon valence", atom.id),
            });
        }
    }
    Ok(())
}

fn validate_unsaturated_hydrocarbon_scope(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<(), NamingFailure> {
    if original.components.len() != 1 || original.components[0].count != 1 {
        return Err(unsupported(
            "multiple components",
            "P-31 acyclic hydrocarbon nomenclature",
        ));
    }
    if !original.stereo.is_empty() {
        return Err(unsupported(
            "stereochemical elements",
            "P-9 stereochemistry",
        ));
    }
    for atom in &graph.atoms {
        if atom.atomic_number != 6 {
            return Err(unsupported(
                "noncarbon atom",
                "parent hydrides beyond hydrocarbons",
            ));
        }
        if atom.isotope.is_some() {
            return Err(unsupported(
                "isotopic modification",
                "P-8 isotopic modification",
            ));
        }
        if atom.formal_charge != 0 || atom.radical != RadicalState::None {
            return Err(unsupported("charge or radical", "P-7 radicals and ions"));
        }
    }
    if original.bonds.iter().any(|bond| {
        !matches!(
            bond.kind,
            BondKind::Single | BondKind::Double | BondKind::Triple
        )
    }) {
        return Err(unsupported(
            "aromatic, dative, or bond order above three",
            "acyclic hydrocarbon multiple-bond endings",
        ));
    }
    if !graph.is_connected() {
        return Err(NamingFailure::InvalidInput {
            message: "single declared component is disconnected".into(),
        });
    }
    if original.bonds.len() + 1 != original.atoms.len() {
        return Err(unsupported(
            "cyclic hydrocarbon",
            "P-22 and later cyclic parent hydrides",
        ));
    }
    for (index, atom) in graph.atoms.iter().enumerate() {
        let bond_order_sum: usize = graph.adjacency[index]
            .iter()
            .map(|neighbor| match graph.bond_kind(index, *neighbor) {
                Some(BondKind::Single) => 1,
                Some(BondKind::Double) => 2,
                Some(BondKind::Triple) => 3,
                _ => 0,
            })
            .sum();
        if bond_order_sum + usize::from(atom.implicit_hydrogens) != 4 {
            return Err(NamingFailure::InvalidInput {
                message: format!("atom {} has invalid carbon valence", atom.id),
            });
        }
    }
    Ok(())
}

fn path_multiple_bond_count(path: &[usize], graph: &IndexedGraph) -> usize {
    path.windows(2)
        .filter(|edge| graph.bond_kind(edge[0], edge[1]) != Some(BondKind::Single))
        .count()
}

fn path_double_bond_count(path: &[usize], graph: &IndexedGraph) -> usize {
    path.windows(2)
        .filter(|edge| graph.bond_kind(edge[0], edge[1]) == Some(BondKind::Double))
        .count()
}

fn unsupported(feature: &str, rule_area: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: rule_area.into(),
    }
}

fn longest_paths(adjacency: &[Vec<usize>]) -> Vec<Vec<usize>> {
    if adjacency.len() == 1 {
        return vec![vec![0]];
    }
    let leaves: Vec<usize> = adjacency
        .iter()
        .enumerate()
        .filter_map(|(node, neighbors)| (neighbors.len() == 1).then_some(node))
        .collect();
    let mut paths = Vec::new();
    let mut longest = 0usize;
    for (left_index, &left) in leaves.iter().enumerate() {
        for &right in &leaves[left_index + 1..] {
            let path = path_between(left, right, adjacency).expect("connected tree has a path");
            match path.len().cmp(&longest) {
                Ordering::Greater => {
                    longest = path.len();
                    paths.clear();
                    paths.push(path);
                }
                Ordering::Equal => paths.push(path),
                Ordering::Less => {}
            }
        }
    }
    paths
}

fn path_between(start: usize, target: usize, adjacency: &[Vec<usize>]) -> Option<Vec<usize>> {
    if start >= adjacency.len() || target >= adjacency.len() {
        return None;
    }
    let mut parent = vec![None; adjacency.len()];
    let mut visited = vec![false; adjacency.len()];
    let mut queue = VecDeque::from([start]);
    visited[start] = true;
    while let Some(node) = queue.pop_front() {
        if node == target {
            break;
        }
        for &neighbor in &adjacency[node] {
            if !visited[neighbor] {
                visited[neighbor] = true;
                parent[neighbor] = Some(node);
                queue.push_back(neighbor);
            }
        }
    }
    if !visited[target] {
        return None;
    }
    let mut path = Vec::new();
    let mut node = target;
    path.push(node);
    while node != start {
        node = parent[node]?;
        path.push(node);
    }
    path.reverse();
    Some(path)
}

fn substituent_count(path: &[usize], adjacency: &[Vec<usize>]) -> usize {
    let parent: HashSet<usize> = path.iter().copied().collect();
    path.iter()
        .map(|&node| {
            adjacency[node]
                .iter()
                .filter(|neighbor| !parent.contains(neighbor))
                .count()
        })
        .sum()
}

fn build_candidate(path: &[usize], adjacency: &[Vec<usize>]) -> Result<Candidate, ()> {
    let parent: HashSet<usize> = path.iter().copied().collect();
    let mut substituents = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        for &neighbor in &adjacency[node] {
            if parent.contains(&neighbor) {
                continue;
            }
            let named = name_alkyl_substituent(neighbor, node, adjacency).ok_or(())?;
            substituents.push(Substituent {
                locant: position + 1,
                carbon_count: named.carbon_count,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }
    let mut locants_sorted: Vec<usize> = substituents.iter().map(|item| item.locant).collect();
    locants_sorted.sort_unstable();

    let groups = group_substituents(&substituents);
    let citation_locants: Vec<usize> = groups
        .iter()
        .flat_map(|group| group.locants.iter().copied())
        .collect();
    let rendered_name = render_name(path.len(), &groups).ok_or(())?;
    Ok(Candidate {
        path_len: path.len(),
        substituents,
        locants_sorted,
        citation_locants,
        rendered_name,
    })
}

fn alkyl_name(carbons: usize) -> Option<String> {
    Some(format!("{}yl", alkane_root(carbons)?))
}

fn render_name(parent_carbons: usize, groups: &[PrefixGroup]) -> Option<String> {
    let parent = alkane_parent_name(parent_carbons)?;
    if groups.is_empty() {
        return Some(parent);
    }
    Some(format!("{}{parent}", render_prefix_groups(groups)?))
}

pub(super) fn group_substituents(substituents: &[Substituent]) -> Vec<PrefixGroup> {
    let mut grouped = BTreeMap::<(String, String, bool), Vec<usize>>::new();
    for substituent in substituents {
        grouped
            .entry((
                substituent.alphabet_key.clone(),
                substituent.base_name.clone(),
                substituent.complex,
            ))
            .or_default()
            .push(substituent.locant);
    }
    grouped
        .into_iter()
        .map(|((_alphabet_key, base_name, complex), mut locants)| {
            locants.sort_unstable();
            PrefixGroup {
                base_name,
                complex,
                locants,
            }
        })
        .collect()
}

pub(super) fn render_prefix_groups(groups: &[PrefixGroup]) -> Option<String> {
    let mut prefixes = Vec::new();
    for group in groups {
        let locants = group
            .locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let prefix = if group.complex {
            if group.locants.len() == 1 {
                format!("{locants}-({})", group.base_name)
            } else {
                let multiplier = COMPLEX_MULTIPLIERS.get(group.locants.len())?;
                format!("{locants}-{multiplier}({})", group.base_name)
            }
        } else {
            let multiplier = MULTIPLIERS.get(group.locants.len())?;
            format!("{locants}-{multiplier}{}", group.base_name)
        };
        prefixes.push(prefix);
    }
    Some(prefixes.join("-"))
}

fn build_unsaturated_candidate(
    path: &[usize],
    graph: &IndexedGraph,
) -> Option<UnsaturatedCandidate> {
    let parent: HashSet<usize> = path.iter().copied().collect();
    let mut substituents = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        for &neighbor in &graph.adjacency[node] {
            if parent.contains(&neighbor) {
                continue;
            }
            let named = name_hydrocarbon_substituent(neighbor, node, graph)?;
            substituents.push(Substituent {
                locant: position + 1,
                carbon_count: named.carbon_count,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }

    let mut double_locants = Vec::new();
    let mut triple_locants = Vec::new();
    for (index, edge) in path.windows(2).enumerate() {
        match graph.bond_kind(edge[0], edge[1])? {
            BondKind::Single => {}
            BondKind::Double => double_locants.push(index + 1),
            BondKind::Triple => triple_locants.push(index + 1),
            _ => return None,
        }
    }
    let mut multiple_locants = double_locants.clone();
    multiple_locants.extend(&triple_locants);
    multiple_locants.sort_unstable();

    let mut substituent_locants: Vec<usize> = substituents.iter().map(|item| item.locant).collect();
    substituent_locants.sort_unstable();
    let groups = group_substituents(&substituents);
    let citation_locants = groups
        .iter()
        .flat_map(|group| group.locants.iter().copied())
        .collect();
    let parent_name = render_unsaturated_parent(
        path.len(),
        &double_locants,
        &triple_locants,
        groups.is_empty(),
    )?;
    let rendered_name = if groups.is_empty() {
        parent_name
    } else {
        format!("{}{parent_name}", render_prefix_groups(&groups)?)
    };
    Some(UnsaturatedCandidate {
        substituents,
        multiple_locants,
        double_locants,
        substituent_locants,
        citation_locants,
        rendered_name,
    })
}

fn component_edges_are_single(component: &HashSet<usize>, graph: &IndexedGraph) -> bool {
    component.iter().all(|&left| {
        graph.adjacency[left].iter().all(|&right| {
            !component.contains(&right) || graph.bond_kind(left, right) == Some(BondKind::Single)
        })
    })
}

pub(super) fn name_hydrocarbon_substituent(
    attachment: usize,
    external_parent: usize,
    graph: &IndexedGraph,
) -> Option<SubstituentName> {
    let external_bond = graph.bond_kind(attachment, external_parent)?;
    let component = branch_component(attachment, external_parent, &graph.adjacency);
    if external_bond == BondKind::Single && component_edges_are_single(&component, graph) {
        return name_alkyl_substituent(attachment, external_parent, &graph.adjacency);
    }

    let paths = paths_containing(attachment, &component, &graph.adjacency);
    let max_length = paths.iter().map(Vec::len).max()?;
    let paths: Vec<Vec<usize>> = paths
        .into_iter()
        .filter(|path| path.len() == max_length)
        .collect();
    let max_multiple = paths
        .iter()
        .map(|path| path_multiple_bond_count(path, graph))
        .max()?;
    let paths: Vec<Vec<usize>> = paths
        .into_iter()
        .filter(|path| path_multiple_bond_count(path, graph) == max_multiple)
        .collect();
    let max_double = paths
        .iter()
        .map(|path| path_double_bond_count(path, graph))
        .max()?;
    let paths: Vec<Vec<usize>> = paths
        .into_iter()
        .filter(|path| path_double_bond_count(path, graph) == max_double)
        .collect();

    let mut candidates = Vec::new();
    for path in paths {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            candidates.push(build_hydrocarbon_substituent_candidate(
                &oriented,
                attachment,
                external_bond,
                &component,
                graph,
            )?);
        }
    }
    candidates.sort_by(compare_hydrocarbon_substituent_candidates);
    let winner = candidates.first()?;
    let simple_retained = matches!(
        winner.rendered_name.as_str(),
        "ethenyl" | "ethynyl" | "methylidene" | "ethylidene" | "methylidyne"
    );
    Some(SubstituentName {
        rendered: winner.rendered_name.clone(),
        alphabet_key: alphabetic_prefix_key(&winner.rendered_name),
        carbon_count: component.len(),
        complex: !simple_retained,
    })
}

fn build_hydrocarbon_substituent_candidate(
    path: &[usize],
    attachment: usize,
    external_bond: BondKind,
    component: &HashSet<usize>,
    graph: &IndexedGraph,
) -> Option<HydrocarbonSubstituentCandidate> {
    let principal: HashSet<usize> = path.iter().copied().collect();
    let free_valence_locant = path.iter().position(|node| *node == attachment)? + 1;
    let mut substituents = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        for &neighbor in &graph.adjacency[node] {
            if principal.contains(&neighbor) || !component.contains(&neighbor) {
                continue;
            }
            let named = name_hydrocarbon_substituent(neighbor, node, graph)?;
            substituents.push(Substituent {
                locant: position + 1,
                carbon_count: named.carbon_count,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }

    let mut double_locants = Vec::new();
    let mut triple_locants = Vec::new();
    for (index, edge) in path.windows(2).enumerate() {
        match graph.bond_kind(edge[0], edge[1])? {
            BondKind::Single => {}
            BondKind::Double => double_locants.push(index + 1),
            BondKind::Triple => triple_locants.push(index + 1),
            _ => return None,
        }
    }
    let mut multiple_locants = double_locants.clone();
    multiple_locants.extend(&triple_locants);
    multiple_locants.sort_unstable();
    let mut substituent_locants: Vec<usize> = substituents.iter().map(|item| item.locant).collect();
    substituent_locants.sort_unstable();
    let groups = group_substituents(&substituents);
    let citation_locants = groups
        .iter()
        .flat_map(|group| group.locants.iter().copied())
        .collect();
    let suffix = match external_bond {
        BondKind::Single => "yl",
        BondKind::Double => "ylidene",
        BondKind::Triple => "ylidyne",
        _ => return None,
    };
    let stem = render_unsaturated_substituent_stem(
        path.len(),
        &double_locants,
        &triple_locants,
        free_valence_locant,
        suffix,
    )?;
    let rendered_name = if groups.is_empty() {
        stem
    } else {
        format!("{}{stem}", render_prefix_groups(&groups)?)
    };
    Some(HydrocarbonSubstituentCandidate {
        free_valence_locant,
        substituents,
        multiple_locants,
        double_locants,
        substituent_locants,
        citation_locants,
        rendered_name,
    })
}

fn render_unsaturated_substituent_stem(
    carbons: usize,
    double_locants: &[usize],
    triple_locants: &[usize],
    free_valence_locant: usize,
    suffix: &str,
) -> Option<String> {
    if double_locants.is_empty() && triple_locants.is_empty() {
        return match (carbons, free_valence_locant, suffix) {
            (_, 1, "yl") => alkyl_name(carbons),
            (1, 1, "ylidene") => Some("methylidene".into()),
            (2, 1, "ylidene") => Some("ethylidene".into()),
            (1, 1, "ylidyne") => Some("methylidyne".into()),
            _ => Some(format!(
                "{}an-{free_valence_locant}-{suffix}",
                alkane_root(carbons)?
            )),
        };
    }
    if suffix == "yl" && free_valence_locant == 1 {
        match (carbons, double_locants, triple_locants) {
            (2, [1], []) => return Some("ethenyl".into()),
            (2, [], [1]) => return Some("ethynyl".into()),
            _ => {}
        }
    }

    let root = alkane_root(carbons)?;
    let multiplied = double_locants.len() > 1 || triple_locants.len() > 1;
    let mut name = format!("{root}{}", if multiplied { "a-" } else { "-" });
    if !double_locants.is_empty() {
        name.push_str(&render_unsaturation_ending(double_locants, "ene", true)?);
    }
    if !double_locants.is_empty() && !triple_locants.is_empty() {
        name.push('-');
    }
    if !triple_locants.is_empty() {
        name.push_str(&render_unsaturation_ending(triple_locants, "yne", true)?);
    }
    name.push_str(&format!("-{free_valence_locant}-{suffix}"));
    Some(name)
}

fn compare_hydrocarbon_substituent_candidates(
    left: &HydrocarbonSubstituentCandidate,
    right: &HydrocarbonSubstituentCandidate,
) -> Ordering {
    left.free_valence_locant
        .cmp(&right.free_valence_locant)
        .then_with(|| left.multiple_locants.cmp(&right.multiple_locants))
        .then_with(|| left.double_locants.cmp(&right.double_locants))
        .then_with(|| right.substituents.len().cmp(&left.substituents.len()))
        .then_with(|| left.substituent_locants.cmp(&right.substituent_locants))
        .then_with(|| left.citation_locants.cmp(&right.citation_locants))
        .then_with(|| left.rendered_name.cmp(&right.rendered_name))
}

fn render_unsaturated_parent(
    carbons: usize,
    double_locants: &[usize],
    triple_locants: &[usize],
    unsubstituted: bool,
) -> Option<String> {
    if double_locants.is_empty() && triple_locants.is_empty() {
        return alkane_parent_name(carbons);
    }
    if unsubstituted {
        match (carbons, double_locants, triple_locants) {
            (2, [1], []) => return Some("ethene".into()),
            (2, [], [1]) => return Some("acetylene".into()),
            (3, [1], []) => return Some("propene".into()),
            (3, [], [1]) => return Some("propyne".into()),
            (3, [1, 2], []) => return Some("propadiene".into()),
            _ => {}
        }
    }

    let root = alkane_root(carbons)?;
    let multiplied = double_locants.len() > 1 || triple_locants.len() > 1;
    let mut name = format!("{root}{}", if multiplied { "a-" } else { "-" });
    if !double_locants.is_empty() {
        name.push_str(&render_unsaturation_ending(
            double_locants,
            "ene",
            !triple_locants.is_empty(),
        )?);
    }
    if !double_locants.is_empty() && !triple_locants.is_empty() {
        name.push('-');
    }
    if !triple_locants.is_empty() {
        name.push_str(&render_unsaturation_ending(triple_locants, "yne", false)?);
    }
    Some(name)
}

fn render_unsaturation_ending(
    locants: &[usize],
    ending: &str,
    followed_by_vowel: bool,
) -> Option<String> {
    let locants_text = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let mut ending_text = if locants.len() == 1 {
        ending.to_owned()
    } else {
        format!("{}{ending}", MULTIPLIERS.get(locants.len())?)
    };
    if followed_by_vowel && ending_text.ends_with('e') {
        ending_text.pop();
    }
    Some(format!("{locants_text}-{ending_text}"))
}

fn compare_unsaturated_candidates(
    left: &UnsaturatedCandidate,
    right: &UnsaturatedCandidate,
) -> Ordering {
    left.multiple_locants
        .cmp(&right.multiple_locants)
        .then_with(|| left.double_locants.cmp(&right.double_locants))
        .then_with(|| right.substituents.len().cmp(&left.substituents.len()))
        .then_with(|| left.substituent_locants.cmp(&right.substituent_locants))
        .then_with(|| left.citation_locants.cmp(&right.citation_locants))
        .then_with(|| left.rendered_name.cmp(&right.rendered_name))
}

fn name_alkyl_substituent(
    attachment: usize,
    external_parent: usize,
    adjacency: &[Vec<usize>],
) -> Option<SubstituentName> {
    let component = branch_component(attachment, external_parent, adjacency);
    let paths = paths_containing(attachment, &component, adjacency);
    let max_length = paths.iter().map(Vec::len).max()?;
    let mut candidates = Vec::new();
    for path in paths.into_iter().filter(|path| path.len() == max_length) {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            candidates.push(build_substituent_candidate(
                &oriented, attachment, &component, adjacency,
            )?);
        }
    }
    candidates.sort_by(compare_substituent_candidates);
    let winner = candidates.first()?;
    let rendered = if winner.rendered_name == "2-methylpropan-2-yl" {
        "tert-butyl".to_owned()
    } else {
        winner.rendered_name.clone()
    };
    let alphabet_key = if rendered == "tert-butyl" {
        "butyl-tert".to_owned()
    } else {
        alphabetic_prefix_key(&rendered)
    };
    Some(SubstituentName {
        rendered,
        alphabet_key,
        carbon_count: winner.carbon_count,
        complex: winner.rendered_name != "2-methylpropan-2-yl"
            && (winner.free_valence_locant != 1 || !winner.substituents.is_empty()),
    })
}

fn branch_component(
    attachment: usize,
    external_parent: usize,
    adjacency: &[Vec<usize>],
) -> HashSet<usize> {
    fn visit(node: usize, parent: usize, adjacency: &[Vec<usize>], output: &mut HashSet<usize>) {
        output.insert(node);
        for &neighbor in &adjacency[node] {
            if neighbor != parent {
                visit(neighbor, node, adjacency, output);
            }
        }
    }
    let mut component = HashSet::new();
    visit(attachment, external_parent, adjacency, &mut component);
    component
}

fn paths_containing(
    required: usize,
    component: &HashSet<usize>,
    adjacency: &[Vec<usize>],
) -> Vec<Vec<usize>> {
    let mut nodes: Vec<usize> = component.iter().copied().collect();
    nodes.sort_unstable();
    let mut paths = Vec::new();
    for (left_index, &left) in nodes.iter().enumerate() {
        for &right in &nodes[left_index..] {
            if let Some(path) = path_between_within(left, right, component, adjacency)
                && path.contains(&required)
            {
                paths.push(path);
            }
        }
    }
    paths
}

fn path_between_within(
    start: usize,
    target: usize,
    allowed: &HashSet<usize>,
    adjacency: &[Vec<usize>],
) -> Option<Vec<usize>> {
    fn visit(
        node: usize,
        parent: Option<usize>,
        target: usize,
        allowed: &HashSet<usize>,
        adjacency: &[Vec<usize>],
        path: &mut Vec<usize>,
    ) -> bool {
        path.push(node);
        if node == target {
            return true;
        }
        for &neighbor in &adjacency[node] {
            if Some(neighbor) != parent
                && allowed.contains(&neighbor)
                && visit(neighbor, Some(node), target, allowed, adjacency, path)
            {
                return true;
            }
        }
        path.pop();
        false
    }
    let mut path = Vec::new();
    visit(start, None, target, allowed, adjacency, &mut path).then_some(path)
}

fn build_substituent_candidate(
    path: &[usize],
    attachment: usize,
    component: &HashSet<usize>,
    adjacency: &[Vec<usize>],
) -> Option<SubstituentCandidate> {
    let principal: HashSet<usize> = path.iter().copied().collect();
    let free_valence_locant = path.iter().position(|node| *node == attachment)? + 1;
    let mut substituents = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        for &neighbor in &adjacency[node] {
            if principal.contains(&neighbor) || !component.contains(&neighbor) {
                continue;
            }
            let named = name_alkyl_substituent(neighbor, node, adjacency)?;
            substituents.push(Substituent {
                locant: position + 1,
                carbon_count: named.carbon_count,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }
    let mut locants_sorted: Vec<usize> = substituents.iter().map(|item| item.locant).collect();
    locants_sorted.sort_unstable();
    let groups = group_substituents(&substituents);
    let citation_locants = groups
        .iter()
        .flat_map(|group| group.locants.iter().copied())
        .collect();
    let stem = if free_valence_locant == 1 {
        alkyl_name(path.len())?
    } else {
        format!("{}an-{free_valence_locant}-yl", alkane_root(path.len())?)
    };
    let rendered_name = if groups.is_empty() {
        stem
    } else {
        format!("{}{stem}", render_prefix_groups(&groups)?)
    };
    Some(SubstituentCandidate {
        path_len: path.len(),
        free_valence_locant,
        substituents,
        locants_sorted,
        citation_locants,
        rendered_name,
        carbon_count: component.len(),
    })
}

fn compare_substituent_candidates(
    left: &SubstituentCandidate,
    right: &SubstituentCandidate,
) -> Ordering {
    right
        .path_len
        .cmp(&left.path_len)
        .then_with(|| left.free_valence_locant.cmp(&right.free_valence_locant))
        .then_with(|| right.substituents.len().cmp(&left.substituents.len()))
        .then_with(|| left.locants_sorted.cmp(&right.locants_sorted))
        .then_with(|| left.citation_locants.cmp(&right.citation_locants))
        .then_with(|| left.rendered_name.cmp(&right.rendered_name))
}

fn alphabetic_prefix_key(name: &str) -> String {
    name.find(|character: char| character.is_ascii_alphabetic())
        .map_or_else(|| name.to_owned(), |start| name[start..].to_owned())
}

fn compare_candidates(left: &Candidate, right: &Candidate) -> Ordering {
    left.locants_sorted
        .cmp(&right.locants_sorted)
        .then_with(|| left.citation_locants.cmp(&right.citation_locants))
        .then_with(|| left.rendered_name.cmp(&right.rendered_name))
        .then_with(|| semantic_candidate_key(left).cmp(&semantic_candidate_key(right)))
}

fn semantic_candidate_key(candidate: &Candidate) -> (Vec<(usize, String, usize)>, usize) {
    let substituents = candidate
        .substituents
        .iter()
        .map(|item| (item.locant, item.base_name.clone(), item.carbon_count))
        .collect();
    (substituents, candidate.path_len)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn adjacency(edges: &[(usize, usize)], nodes: usize) -> Vec<Vec<usize>> {
        let mut graph = vec![Vec::new(); nodes];
        for &(left, right) in edges {
            graph[left].push(right);
            graph[right].push(left);
        }
        graph
    }

    #[test]
    fn p57_preferred_alkyl_prefixes_are_selected() {
        let propan_2_yl = adjacency(&[(0, 1), (0, 2), (0, 3)], 4);
        assert_eq!(
            name_alkyl_substituent(0, 3, &propan_2_yl)
                .expect("propan-2-yl")
                .rendered,
            "propan-2-yl"
        );

        let tert_butyl = adjacency(&[(0, 1), (0, 2), (0, 3), (0, 4)], 5);
        let named = name_alkyl_substituent(0, 4, &tert_butyl).expect("tert-butyl");
        assert_eq!(named.rendered, "tert-butyl");
        assert!(
            !named.complex,
            "retained tert-butyl is cited without parentheses"
        );
    }

    #[test]
    fn p46_selects_longest_chain_then_lowest_free_valence_locant() {
        let graph = adjacency(&[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (1, 7)], 8);
        assert_eq!(
            name_alkyl_substituent(1, 7, &graph)
                .expect("P-46 compound substituent")
                .rendered,
            "4-methylhexan-2-yl"
        );
    }

    #[test]
    fn p32_unsaturated_preferred_prefix_morphology_is_rendered() {
        assert_eq!(
            render_unsaturated_substituent_stem(4, &[3], &[], 1, "yl").as_deref(),
            Some("but-3-en-1-yl")
        );
        assert_eq!(
            render_unsaturated_substituent_stem(3, &[2], &[], 1, "yl").as_deref(),
            Some("prop-2-en-1-yl")
        );
        assert_eq!(
            render_unsaturated_substituent_stem(3, &[1], &[], 2, "yl").as_deref(),
            Some("prop-1-en-2-yl")
        );
        assert_eq!(
            render_unsaturated_substituent_stem(4, &[], &[3], 1, "yl").as_deref(),
            Some("but-3-yn-1-yl")
        );
        assert_eq!(
            render_unsaturated_substituent_stem(7, &[1], &[6], 4, "yl").as_deref(),
            Some("hept-1-en-6-yn-4-yl")
        );
    }
}
