use std::cmp::Ordering;
use std::collections::{HashSet, VecDeque};

use crate::graph::{BondKind, ChemicalGraphV1, IndexedGraph, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{
    ALKANE_ROOTS, MULTIPLIERS, Substituent, group_substituents, name_acyclic_hydrocarbon,
    name_hydrocarbon_substituent, render_prefix_groups,
};
use super::orthography::full_stop_separated;

#[derive(Debug, Clone)]
struct RingCandidate {
    rendered_name: String,
    compound_locant_count: usize,
    multiple_locants: Vec<usize>,
    double_locants: Vec<usize>,
    substituent_locants: Vec<usize>,
    citation_locants: Vec<usize>,
    substituent_count: usize,
}

pub fn name_hydrocarbon(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if let Some(result) = name_aromatic_benzene_parent(graph, &indexed)? {
        return Ok(result);
    }
    validate_common_scope(graph, &indexed)?;
    let cycle_rank = graph.bonds.len() + 1 - graph.atoms.len();
    match cycle_rank {
        0 => name_acyclic_hydrocarbon(graph),
        1 => name_monocycle(graph, &indexed),
        2 => name_cycle_rank_two(graph, &indexed),
        _ => Err(NamingFailure::Unsupported {
            feature: format!("hydrocarbon ring system with cycle rank {cycle_rank}"),
            rule_area: "Blue Book P-23 polycyclic hydrocarbon nomenclature".into(),
        }),
    }
}

fn name_aromatic_benzene_parent(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<Option<NamingResult>, NamingFailure> {
    if original.components.len() != 1
        || original.components[0].count != 1
        || !original.stereo.is_empty()
        || graph.atoms.len() != 6
        || original.bonds.len() != 6
        || !graph.is_connected()
    {
        return Ok(None);
    }
    for (index, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || atom.implicit_hydrogens != 1
            || graph.adjacency[index].len() != 2
            || !graph.adjacency[index].iter().all(|neighbor| {
                matches!(graph.bond_kind(index, *neighbor), Some(BondKind::Aromatic))
            })
        {
            return Ok(None);
        }
    }
    Ok(Some(NamingResult {
        name: "benzene".into(),
        language: NamingLanguage::English,
        kind: NameKind::Retained,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-22.1.3.benzene-aromatic-smiles".into(),
            source_section: "P-22.1.3".into(),
            summary: "recognized an aromatic six-carbon monocycle as the retained benzene parent"
                .into(),
        }],
        warnings: Vec::new(),
    }))
}

fn validate_common_scope(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<(), NamingFailure> {
    if original.components.len() != 1 || original.components[0].count != 1 {
        return Err(unsupported("multiple components", "P-22/P-23 hydrocarbons"));
    }
    if !original.stereo.is_empty() {
        return Err(unsupported(
            "stereochemical elements",
            "P-9 stereochemistry",
        ));
    }
    if !graph.is_connected() {
        return Err(NamingFailure::InvalidInput {
            message: "single declared component is disconnected".into(),
        });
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
    for (index, atom) in graph.atoms.iter().enumerate() {
        let bond_valence: usize = graph.adjacency[index]
            .iter()
            .map(|&neighbor| match graph.bond_kind(index, neighbor) {
                Some(BondKind::Single) => Ok(1),
                Some(BondKind::Double) => Ok(2),
                Some(BondKind::Triple) => Ok(3),
                _ => Err(unsupported(
                    "aromatic, dative, or higher-order bond",
                    "P-22/P-31 hydrocarbon parent hydrides",
                )),
            })
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .sum();
        if bond_valence + usize::from(atom.implicit_hydrogens) != 4 {
            return Err(NamingFailure::InvalidInput {
                message: format!("atom {} has invalid carbon valence", atom.id),
            });
        }
    }
    Ok(())
}

fn ring_core(graph: &IndexedGraph) -> HashSet<usize> {
    let mut degree: Vec<usize> = graph.adjacency.iter().map(Vec::len).collect();
    let mut removed = vec![false; graph.atoms.len()];
    let mut queue: VecDeque<usize> = degree
        .iter()
        .enumerate()
        .filter_map(|(node, &value)| (value < 2).then_some(node))
        .collect();
    while let Some(node) = queue.pop_front() {
        if removed[node] {
            continue;
        }
        removed[node] = true;
        for &neighbor in &graph.adjacency[node] {
            if !removed[neighbor] {
                degree[neighbor] -= 1;
                if degree[neighbor] == 1 {
                    queue.push_back(neighbor);
                }
            }
        }
    }
    removed
        .into_iter()
        .enumerate()
        .filter_map(|(node, value)| (!value).then_some(node))
        .collect()
}

fn name_monocycle(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let core = ring_core(graph);
    if core.len() < 3
        || core.iter().any(|&node| {
            graph.adjacency[node]
                .iter()
                .filter(|n| core.contains(n))
                .count()
                != 2
        })
    {
        return Err(unsupported(
            "cycle-rank-one graph without one simple carbon ring",
            "P-22 monocyclic hydrocarbons",
        ));
    }
    if core.len() >= ALKANE_ROOTS.len() {
        return Err(unsupported(
            &format!("monocyclic parent with {} carbons", core.len()),
            "English hydrocarbon stem table beyond C20",
        ));
    }
    let mut cycle = vec![*core.iter().min().expect("nonempty ring")];
    let mut previous = None;
    while cycle.len() < core.len() {
        let current = *cycle.last().expect("cycle node");
        let next = graph.adjacency[current]
            .iter()
            .copied()
            .filter(|node| core.contains(node) && Some(*node) != previous)
            .find(|node| !cycle.contains(node) || cycle.len() + 1 == core.len())
            .ok_or_else(|| NamingFailure::Ambiguous {
                message: "could not traverse the monocyclic parent".into(),
            })?;
        previous = Some(current);
        cycle.push(next);
    }

    let mut candidates = Vec::new();
    for start in 0..cycle.len() {
        for reverse in [false, true] {
            let order: Vec<usize> = (0..cycle.len())
                .map(|offset| {
                    let index = if reverse {
                        (start + cycle.len() - offset) % cycle.len()
                    } else {
                        (start + offset) % cycle.len()
                    };
                    cycle[index]
                })
                .collect();
            if let Some(candidate) = build_ring_candidate(&order, &core, graph, RingKind::Monocycle)
            {
                candidates.push(candidate);
            }
        }
    }
    candidates.sort_by(compare_ring_candidates);
    let winner = candidates
        .first()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "unsupported substituent attached to monocyclic parent".into(),
            rule_area: "P-29/P-32 substituent nomenclature".into(),
        })?;
    let mut decisions = vec![RuleDecision {
        rule_id: "en.iupac2013.p44.1.2.2".into(),
        source_section: "P-44.1.2.2".into(),
        summary: format!(
            "selected the {}-carbon ring in preference to attached chains",
            core.len()
        ),
    }];
    if winner.rendered_name == "benzene" {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p22.1.2".into(),
            source_section: "P-22.1.2".into(),
            summary: "selected the retained benzene parent for the covered six-membered monocycle"
                .into(),
        });
    } else {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p22.1.1".into(),
            source_section: "P-22.1.1".into(),
            summary: "formed a monocyclic hydrocarbon parent with the cyclo prefix".into(),
        });
    }
    if !winner.multiple_locants.is_empty() {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p31.1.3".into(),
            source_section: "P-31.1.3".into(),
            summary: format!(
                "assigned cyclic multiple-bond locants {:?}",
                winner.multiple_locants
            ),
        });
    }
    if winner.substituent_count > 0 {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p45.2".into(),
            source_section: "P-45.2".into(),
            summary: "selected substituent locants after cyclic unsaturation locants and cited prefixes alphabetically".into(),
        });
    }
    Ok(result(winner.rendered_name.clone(), decisions, original))
}

#[derive(Debug, Clone, Copy)]
enum RingKind {
    Monocycle,
    Bicyclo([usize; 3]),
    Spiro([usize; 2]),
}

fn build_ring_candidate(
    order: &[usize],
    core: &HashSet<usize>,
    graph: &IndexedGraph,
    kind: RingKind,
) -> Option<RingCandidate> {
    let mut substituents = Vec::new();
    for (position, &node) in order.iter().enumerate() {
        for &neighbor in &graph.adjacency[node] {
            if core.contains(&neighbor) {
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
    let mut double_locant_texts = Vec::new();
    let mut triple_locant_texts = Vec::new();
    let mut compound_locant_count = 0;
    match kind {
        RingKind::Monocycle => {
            for index in 0..order.len() {
                match graph.bond_kind(order[index], order[(index + 1) % order.len()])? {
                    BondKind::Single => {}
                    BondKind::Double => {
                        double_locants.push(index + 1);
                        double_locant_texts.push((index + 1).to_string());
                    }
                    BondKind::Triple => {
                        triple_locants.push(index + 1);
                        triple_locant_texts.push((index + 1).to_string());
                    }
                    _ => return None,
                }
            }
        }
        RingKind::Bicyclo(_) => {
            let mut positions = vec![None; graph.atoms.len()];
            for (position, &node) in order.iter().enumerate() {
                positions[node] = Some(position + 1);
            }
            for &left in core {
                for &right in &graph.adjacency[left] {
                    if left >= right || !core.contains(&right) {
                        continue;
                    }
                    let left_locant = positions[left]?;
                    let right_locant = positions[right]?;
                    let bond = graph.bond_kind(left, right)?;
                    let lower = left_locant.min(right_locant);
                    let higher = left_locant.max(right_locant);
                    let compound = left_locant.abs_diff(right_locant) != 1;
                    let locant_text = if compound {
                        format!("{lower}({higher})")
                    } else {
                        lower.to_string()
                    };
                    match bond {
                        BondKind::Single => {}
                        BondKind::Double => {
                            double_locants.push(lower);
                            double_locant_texts.push(locant_text);
                            compound_locant_count += usize::from(compound);
                        }
                        BondKind::Triple => {
                            triple_locants.push(lower);
                            triple_locant_texts.push(locant_text);
                            compound_locant_count += usize::from(compound);
                        }
                        _ => return None,
                    }
                }
            }
        }
        RingKind::Spiro(_) => {}
    }
    double_locants.sort_unstable();
    triple_locants.sort_unstable();
    double_locant_texts.sort_by_key(|text| locant_base(text));
    triple_locant_texts.sort_by_key(|text| locant_base(text));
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
    let parent = match kind {
        RingKind::Monocycle => render_monocyclic_parent(
            order.len(),
            &double_locants,
            &triple_locants,
            groups.is_empty(),
        )?,
        RingKind::Bicyclo(descriptor) => render_bicyclic_parent(
            descriptor,
            order.len(),
            &double_locant_texts,
            &triple_locant_texts,
        )?,
        RingKind::Spiro(descriptor) => format!(
            "spiro[{}]{}ane",
            full_stop_separated(&descriptor).ok()?,
            ALKANE_ROOTS.get(order.len())?
        ),
    };
    let rendered_name = if groups.is_empty() {
        parent
    } else {
        let mut prefix = render_prefix_groups(&groups)?;
        let omit_only_locant = matches!(kind, RingKind::Monocycle)
            && substituents.len() == 1
            && (multiple_locants.is_empty() || parent == "benzene");
        if omit_only_locant {
            prefix = prefix.strip_prefix("1-")?.to_owned();
        }
        format!("{prefix}{parent}")
    };
    Some(RingCandidate {
        rendered_name,
        compound_locant_count,
        multiple_locants,
        double_locants,
        substituent_locants,
        citation_locants,
        substituent_count: substituents.len(),
    })
}

fn render_monocyclic_parent(
    carbons: usize,
    double_locants: &[usize],
    triple_locants: &[usize],
    unsubstituted: bool,
) -> Option<String> {
    if carbons == 6 && triple_locants.is_empty() && double_locants.len() == 3 {
        let mut gaps: Vec<usize> = double_locants
            .windows(2)
            .map(|pair| pair[1] - pair[0])
            .collect();
        gaps.push(carbons + double_locants[0] - double_locants[2]);
        if gaps.iter().all(|gap| *gap == 2) {
            return Some("benzene".into());
        }
    }
    let root = ALKANE_ROOTS.get(carbons)?;
    if double_locants.is_empty() && triple_locants.is_empty() {
        return Some(format!("cyclo{root}ane"));
    }
    if unsubstituted && double_locants.len() + triple_locants.len() == 1 {
        return Some(format!(
            "cyclo{root}{}",
            if double_locants.is_empty() {
                "yne"
            } else {
                "ene"
            }
        ));
    }
    let multiplied = double_locants.len() > 1 || triple_locants.len() > 1;
    let mut name = format!("cyclo{root}{}", if multiplied { "a-" } else { "-" });
    if !double_locants.is_empty() {
        name.push_str(&unsaturation_ending(
            double_locants,
            "ene",
            !triple_locants.is_empty(),
        )?);
    }
    if !double_locants.is_empty() && !triple_locants.is_empty() {
        name.push('-');
    }
    if !triple_locants.is_empty() {
        name.push_str(&unsaturation_ending(triple_locants, "yne", false)?);
    }
    Some(name)
}

fn render_bicyclic_parent(
    descriptor: [usize; 3],
    carbons: usize,
    double_locants: &[String],
    triple_locants: &[String],
) -> Option<String> {
    let prefix = format!("bicyclo[{}]", full_stop_separated(&descriptor).ok()?);
    let root = ALKANE_ROOTS.get(carbons)?;
    if double_locants.is_empty() && triple_locants.is_empty() {
        return Some(format!("{prefix}{root}ane"));
    }
    let multiplied = double_locants.len() > 1 || triple_locants.len() > 1;
    let mut name = format!("{prefix}{root}{}", if multiplied { "a-" } else { "-" });
    if !double_locants.is_empty() {
        name.push_str(&unsaturation_text_ending(
            double_locants,
            "ene",
            !triple_locants.is_empty(),
        )?);
    }
    if !double_locants.is_empty() && !triple_locants.is_empty() {
        name.push('-');
    }
    if !triple_locants.is_empty() {
        name.push_str(&unsaturation_text_ending(triple_locants, "yne", false)?);
    }
    Some(name)
}

fn locant_base(text: &str) -> usize {
    text.split(['(', ')'])
        .next()
        .and_then(|value| value.parse().ok())
        .unwrap_or(usize::MAX)
}

fn unsaturation_text_ending(
    locants: &[String],
    ending: &str,
    followed_by_vowel: bool,
) -> Option<String> {
    let locants_text = locants.join(",");
    let mut text = if locants.len() == 1 {
        ending.to_owned()
    } else {
        format!("{}{ending}", MULTIPLIERS.get(locants.len())?)
    };
    if followed_by_vowel && text.ends_with('e') {
        text.pop();
    }
    Some(format!("{locants_text}-{text}"))
}

fn unsaturation_ending(locants: &[usize], ending: &str, followed_by_vowel: bool) -> Option<String> {
    let locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let mut text = if locants.matches(',').count() == 0 {
        ending.to_owned()
    } else {
        let count = locants.matches(',').count() + 1;
        format!("{}{ending}", MULTIPLIERS.get(count)?)
    };
    if followed_by_vowel && text.ends_with('e') {
        text.pop();
    }
    Some(format!("{locants}-{text}"))
}

fn compare_ring_candidates(left: &RingCandidate, right: &RingCandidate) -> Ordering {
    left.compound_locant_count
        .cmp(&right.compound_locant_count)
        .then_with(|| left.multiple_locants.cmp(&right.multiple_locants))
        .then_with(|| left.double_locants.cmp(&right.double_locants))
        .then_with(|| left.substituent_locants.cmp(&right.substituent_locants))
        .then_with(|| left.citation_locants.cmp(&right.citation_locants))
        .then_with(|| left.rendered_name.cmp(&right.rendered_name))
}

fn name_cycle_rank_two(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let core = ring_core(graph);
    let degrees: Vec<usize> = core
        .iter()
        .map(|node| {
            graph.adjacency[*node]
                .iter()
                .filter(|neighbor| core.contains(neighbor))
                .count()
        })
        .collect();
    if degrees.iter().filter(|degree| **degree == 4).count() == 1
        && degrees.iter().all(|degree| *degree == 2 || *degree == 4)
    {
        name_spiro(original, graph, &core)
    } else {
        name_bicyclo(original, graph)
    }
}

fn name_spiro(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
    core: &HashSet<usize>,
) -> Result<NamingResult, NamingFailure> {
    if original
        .bonds
        .iter()
        .any(|bond| bond.kind != BondKind::Single)
    {
        return Err(unsupported(
            "unsaturated monospiro hydrocarbon",
            "P-31.1.5 unsaturated spiro hydrocarbons",
        ));
    }
    if core.len() >= ALKANE_ROOTS.len() {
        return Err(unsupported(
            &format!("monospiro parent with {} carbons", core.len()),
            "English hydrocarbon stem table beyond C20",
        ));
    }
    let spiro = *core
        .iter()
        .find(|node| {
            graph.adjacency[**node]
                .iter()
                .filter(|neighbor| core.contains(neighbor))
                .count()
                == 4
        })
        .expect("validated spiro atom");
    let mut unseen = core.clone();
    unseen.remove(&spiro);
    let mut components = Vec::new();
    while let Some(&seed) = unseen.iter().next() {
        let mut component = Vec::new();
        let mut stack = vec![seed];
        unseen.remove(&seed);
        while let Some(node) = stack.pop() {
            component.push(node);
            for &neighbor in &graph.adjacency[node] {
                if neighbor != spiro && unseen.remove(&neighbor) {
                    stack.push(neighbor);
                }
            }
        }
        components.push(component);
    }
    if components.len() != 2 || components.iter().any(Vec::is_empty) {
        return Err(unsupported(
            "cycle-rank-two spiro system without two monocyclic components",
            "P-24.2.1 monospiro hydrocarbons",
        ));
    }
    let mut descriptor = [components[0].len(), components[1].len()];
    descriptor.sort_unstable();
    let mut candidates = Vec::new();
    for first_index in 0..2 {
        let second_index = 1 - first_index;
        if components[first_index].len() > components[second_index].len() {
            continue;
        }
        let first_paths = spiro_component_paths(spiro, &components[first_index], graph)?;
        let second_paths = spiro_component_paths(spiro, &components[second_index], graph)?;
        for first in &first_paths {
            for second in &second_paths {
                let mut order = first.clone();
                order.push(spiro);
                order.extend(second.iter().copied());
                if let Some(candidate) =
                    build_ring_candidate(&order, core, graph, RingKind::Spiro(descriptor))
                {
                    candidates.push(candidate);
                }
            }
        }
    }
    candidates.sort_by(compare_ring_candidates);
    let winner = candidates
        .first()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "unsupported substituent on monospiro parent".into(),
            rule_area: "P-24.2.1 monospiro hydrocarbons".into(),
        })?;
    let decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p24.2.1".into(),
            source_section: "P-24.2.1".into(),
            summary: format!(
                "formed ascending spiro descriptor [{}.{}] and numbered the smaller ring first",
                descriptor[0], descriptor[1]
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.1.2.2".into(),
            source_section: "P-44.1.2.2".into(),
            summary: "selected the spiro ring system in preference to attached chains".into(),
        },
    ];
    Ok(result(winner.rendered_name.clone(), decisions, original))
}

fn spiro_component_paths(
    spiro: usize,
    component: &[usize],
    graph: &IndexedGraph,
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    let component_set: HashSet<usize> = component.iter().copied().collect();
    let ends: Vec<usize> = component
        .iter()
        .copied()
        .filter(|node| graph.adjacency[*node].contains(&spiro))
        .collect();
    if ends.len() != 2 {
        return Err(unsupported(
            "spiro component without two attachments to the spiro atom",
            "P-24.2.1",
        ));
    }
    let mut paths = Vec::new();
    for start in ends {
        let mut path = vec![start];
        let mut previous = spiro;
        let mut current = start;
        while path.len() < component.len() {
            let next: Vec<usize> = graph.adjacency[current]
                .iter()
                .copied()
                .filter(|node| {
                    component_set.contains(node) && *node != previous && !path.contains(node)
                })
                .collect();
            if next.len() != 1 {
                return Err(unsupported("branched spiro ring component", "P-24.2.1"));
            }
            previous = current;
            current = next[0];
            path.push(current);
        }
        paths.push(path);
    }
    Ok(paths)
}

fn name_bicyclo(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let core = ring_core(graph);
    let bridgeheads: Vec<usize> = core
        .iter()
        .copied()
        .filter(|&node| {
            graph.adjacency[node]
                .iter()
                .filter(|n| core.contains(n))
                .count()
                == 3
        })
        .collect();
    if bridgeheads.len() != 2
        || core.iter().any(|node| {
            let degree = graph.adjacency[*node]
                .iter()
                .filter(|n| core.contains(n))
                .count();
            degree != 2 && degree != 3
        })
    {
        return Err(unsupported(
            "bicyclic system outside the two-bridgehead von Baeyer theta-graph slice",
            "P-23 polyalicyclic hydrocarbons",
        ));
    }
    if core.len() >= ALKANE_ROOTS.len() {
        return Err(unsupported(
            &format!("bicyclic parent with {} carbons", core.len()),
            "English hydrocarbon stem table beyond C20",
        ));
    }
    let mut paths = bridge_paths(bridgeheads[0], bridgeheads[1], &core, graph)?;
    if paths.len() != 3 {
        return Err(unsupported(
            "bicyclic system without exactly three bridges",
            "P-23.2",
        ));
    }
    let mut descriptor: Vec<usize> = paths.iter().map(|path| path.len() - 2).collect();
    descriptor.sort_unstable_by(|a, b| b.cmp(a));
    let descriptor = [descriptor[0], descriptor[1], descriptor[2]];

    let mut candidates = Vec::new();
    for start in bridgeheads {
        paths.sort_by_key(|path| path.len());
        for a in 0..3 {
            for b in 0..3 {
                for c in 0..3 {
                    if a == b || a == c || b == c {
                        continue;
                    }
                    let selected = [&paths[a], &paths[b], &paths[c]];
                    let lengths = selected.map(|path| path.len() - 2);
                    if lengths != descriptor {
                        continue;
                    }
                    let oriented: Vec<Vec<usize>> = selected
                        .iter()
                        .map(|path| orient_path(path, start))
                        .collect::<Option<_>>()
                        .ok_or_else(|| NamingFailure::Ambiguous {
                            message: "bridge path does not contain the selected bridgehead".into(),
                        })?;
                    let mut order = oriented[0].clone();
                    order.extend(oriented[1][1..oriented[1].len() - 1].iter().rev().copied());
                    order.extend(oriented[2][1..oriented[2].len() - 1].iter().copied());
                    if let Some(candidate) =
                        build_ring_candidate(&order, &core, graph, RingKind::Bicyclo(descriptor))
                    {
                        candidates.push(candidate);
                    }
                }
            }
        }
    }
    candidates.sort_by(compare_ring_candidates);
    let winner = candidates
        .first()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature:
                "von Baeyer unsaturation requiring compound locants or an unsupported substituent"
                    .into(),
            rule_area: "P-31.1.4.2 compound multiple-bond locants".into(),
        })?;
    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p44.1.2.2".into(),
            source_section: "P-44.1.2.2".into(),
            summary: "selected the bicyclic ring system in preference to attached chains".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p23.2.2".into(),
            source_section: "P-23.2.2".into(),
            summary: format!(
                "formed von Baeyer descriptor [{}.{}.{}]",
                descriptor[0], descriptor[1], descriptor[2]
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p23.2.3".into(),
            source_section: "P-23.2.3".into(),
            summary:
                "numbered from a bridgehead along the longest, next-longest, then shortest bridge"
                    .into(),
        },
    ];
    if !winner.multiple_locants.is_empty() {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p31.1.4.1".into(),
            source_section: "P-31.1.4".into(),
            summary: format!(
                "assigned simple von Baeyer multiple-bond locants {:?}",
                winner.multiple_locants
            ),
        });
    }
    Ok(result(winner.rendered_name.clone(), decisions, original))
}

fn bridge_paths(
    start: usize,
    end: usize,
    core: &HashSet<usize>,
    graph: &IndexedGraph,
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    let mut paths = Vec::new();
    for &first in graph.adjacency[start]
        .iter()
        .filter(|node| core.contains(node))
    {
        let mut path = vec![start, first];
        let mut previous = start;
        let mut current = first;
        while current != end {
            let next: Vec<usize> = graph.adjacency[current]
                .iter()
                .copied()
                .filter(|node| core.contains(node) && *node != previous)
                .collect();
            if next.len() != 1 || path.contains(&next[0]) {
                return Err(unsupported("branched or cyclic bridge", "P-23.2"));
            }
            previous = current;
            current = next[0];
            path.push(current);
        }
        paths.push(path);
    }
    Ok(paths)
}

fn orient_path(path: &[usize], start: usize) -> Option<Vec<usize>> {
    if path.first() == Some(&start) {
        Some(path.to_vec())
    } else if path.last() == Some(&start) {
        Some(path.iter().rev().copied().collect())
    } else {
        None
    }
}

fn result(name: String, decisions: Vec<RuleDecision>, _original: &ChemicalGraphV1) -> NamingResult {
    let kind = if name == "benzene" {
        NameKind::Retained
    } else {
        NameKind::Preferred
    };
    NamingResult {
        name,
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str, rule_area: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: rule_area.into(),
    }
}
