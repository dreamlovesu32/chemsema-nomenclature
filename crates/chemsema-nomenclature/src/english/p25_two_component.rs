//! Rule-driven P-25.3 two-component fusion construction and discovery.

use std::collections::BTreeSet;

use crate::english::advanced::{FusedRingName, ortho_fuse_graphs};
use crate::english::hantzsch_widman::parse_hantzsch_widman_name;
use crate::english::heteromonocycles::parse_retained_heteromonocycle;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct ComputableP25Parse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct FiveMemberedComponent {
    retained_name: &'static str,
    parent: &'static str,
    prefix: &'static str,
    cite_indicated_hydrogen: bool,
}

const FIVE_MEMBERED_COMPONENTS: &[FiveMemberedComponent] = &[
    FiveMemberedComponent {
        retained_name: "furan",
        parent: "furan",
        prefix: "furo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "thiophene",
        parent: "thiophene",
        prefix: "thieno",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "selenophene",
        parent: "selenophene",
        prefix: "selenopheno",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "tellurophene",
        parent: "tellurophene",
        prefix: "telluropheno",
        cite_indicated_hydrogen: false,
    },
    // P-25.3.2.1.2: these four retained oxazole/thiazole spellings are
    // replaced by locanted Hantzsch-Widman component names in PIN fusion
    // nomenclature.
    FiveMemberedComponent {
        retained_name: "oxazole",
        parent: "[1,3]oxazole",
        prefix: "[1,3]oxazolo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "isoxazole",
        parent: "[1,2]oxazole",
        prefix: "[1,2]oxazolo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "thiazole",
        parent: "[1,3]thiazole",
        prefix: "[1,3]thiazolo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "isothiazole",
        parent: "[1,2]thiazole",
        prefix: "[1,2]thiazolo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "selenazole",
        parent: "[1,3]selenazole",
        prefix: "[1,3]selenazolo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "isoselenazole",
        parent: "[1,2]selenazole",
        prefix: "[1,2]selenazolo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "tellurazole",
        parent: "[1,3]tellurazole",
        prefix: "[1,3]tellurazolo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "isotellurazole",
        parent: "[1,2]tellurazole",
        prefix: "[1,2]tellurazolo",
        cite_indicated_hydrogen: false,
    },
    FiveMemberedComponent {
        retained_name: "imidazole",
        parent: "imidazole",
        prefix: "imidazo",
        cite_indicated_hydrogen: true,
    },
    FiveMemberedComponent {
        retained_name: "2H-1,3-dioxole",
        parent: "[1,3]dioxole",
        prefix: "[1,3]dioxolo",
        cite_indicated_hydrogen: true,
    },
];

pub(crate) fn parse_computable_two_component_fusion(
    name: &str,
) -> Result<Option<ComputableP25Parse>, NamingFailure> {
    let parsed = match FusedRingName::parse(name) {
        Ok(parsed) => parsed,
        Err(_) => return Ok(None),
    };
    // P-25.3.2.5: this constructor owns the supported ortho-fused
    // two-component five-membered O/S/Se/Te and azole family. Higher-order
    // components, skeletal replacement, lambda, and indicated-H decoration
    // stay with their respective P-25 paths.
    if parsed.prefixes.len() != 1 || !parsed.replacements.is_empty() {
        return Ok(None);
    }
    let attached = match FIVE_MEMBERED_COMPONENTS
        .iter()
        .find(|component| component.prefix == parsed.prefixes[0].component)
    {
        Some(component) => *component,
        None => return Ok(None),
    };
    let parent = match FIVE_MEMBERED_COMPONENTS
        .iter()
        .find(|component| component.parent == parsed.parent)
    {
        Some(component) => *component,
        None => return Ok(None),
    };
    if !parsed.indicated_hydrogen.is_empty()
        && !parent.cite_indicated_hydrogen
        && !attached.cite_indicated_hydrogen
    {
        return Ok(None);
    }
    // P-25.3.2.4(a): the component containing the senior chalcogen must be
    // the parent cited last. Reject a syntactically plausible reversed name.
    if compare_component_seniority(parent, attached)
        .map_err(invalid)?
        .is_gt()
    {
        return Err(invalid(format!(
            "P-25.3.2.4 requires `{}` rather than `{}` as the parent component",
            attached.parent, parent.parent
        )));
    }
    let (attached_locants, parent_side) =
        parse_ortho_descriptor(&parsed.prefixes[0].descriptor).map_err(invalid)?;
    let graph = construct_five_membered_fusion(parent, attached, attached_locants, parent_side)
        .map_err(invalid)?;
    let canonical = canonical_five_membered_fusion_name(&graph).map_err(invalid)?;
    if canonical != name {
        return Err(invalid(format!(
            "P-25.3.2 fusion descriptor is not preferred; use `{canonical}`"
        )));
    }
    Ok(Some(ComputableP25Parse {
        graph,
        canonical_name: canonical,
        decisions: two_component_decisions(parent, attached),
    }))
}

pub(crate) fn name_computable_two_component_fusion(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let name = match canonical_five_membered_fusion_name(graph) {
        Ok(name) => name,
        Err(message)
            if message == "P-25.3 graph is outside the computable two-component family" =>
        {
            return Ok(None);
        }
        Err(message) => return Err(invalid(message)),
    };
    let parsed = FusedRingName::parse(&name).map_err(invalid)?;
    let attached = FIVE_MEMBERED_COMPONENTS
        .iter()
        .find(|component| component.prefix == parsed.prefixes[0].component)
        .copied()
        .expect("canonical candidate uses registered attached component");
    let parent = FIVE_MEMBERED_COMPONENTS
        .iter()
        .find(|component| component.parent == parsed.parent)
        .copied()
        .expect("canonical candidate uses registered parent component");
    Ok(Some(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: two_component_decisions(parent, attached),
        warnings: Vec::new(),
    }))
}

fn canonical_five_membered_fusion_name(graph: &ChemicalGraphV1) -> Result<String, String> {
    // P-25.3.1.3/P-25.3.2.5: enumerate component numberings, not stored
    // example names. Isomorphism identifies which descriptors express the
    // supplied graph; the source locant sequence chooses among equivalent
    // expressions.
    if graph.atoms.len() != 8 || graph.bonds.len() != 9 {
        return Err("P-25.3 graph is outside the computable two-component family".into());
    }
    let mut candidates = Vec::new();
    for parent in FIVE_MEMBERED_COMPONENTS {
        for attached in FIVE_MEMBERED_COMPONENTS {
            if compare_component_seniority(*parent, *attached)?.is_gt() {
                continue;
            }
            for parent_side in 0..5 {
                for start in 1..=5 {
                    let next = start % 5 + 1;
                    for attached_locants in [[start, next], [next, start]] {
                        let Ok(candidate) = construct_five_membered_fusion(
                            *parent,
                            *attached,
                            attached_locants,
                            parent_side,
                        ) else {
                            continue;
                        };
                        if graph.is_isomorphic_to(&candidate)? {
                            let letter = (b'a' + parent_side as u8) as char;
                            let base_name = format!(
                                "{}[{},{}-{}]{}",
                                attached.prefix,
                                attached_locants[0],
                                attached_locants[1],
                                letter,
                                parent.parent
                            );
                            let name = if parent.cite_indicated_hydrogen
                                || attached.cite_indicated_hydrogen
                            {
                                with_fused_indicated_hydrogen(
                                    &candidate,
                                    &base_name,
                                    attached_locants,
                                    parent_side,
                                )?
                            } else {
                                base_name
                            };
                            let mut set = attached_locants;
                            set.sort_unstable();
                            candidates.push((parent_side, set, attached_locants, name));
                        }
                    }
                }
            }
        }
    }
    candidates
        .into_iter()
        .min_by(|left, right| {
            // P-25.3.2.5 and P-25.3.4.2.4 locant logic: lower parent
            // letter first, then lower attached locant set, then citation
            // order. Spelling is only a deterministic equality fallback.
            left.0
                .cmp(&right.0)
                .then_with(|| left.1.cmp(&right.1))
                .then_with(|| left.2.cmp(&right.2))
                .then_with(|| left.3.cmp(&right.3))
        })
        .map(|candidate| candidate.3)
        .ok_or_else(|| "P-25.3 graph is outside the computable two-component family".into())
}

fn construct_five_membered_fusion(
    parent: FiveMemberedComponent,
    attached: FiveMemberedComponent,
    attached_locants: [usize; 2],
    parent_side: usize,
) -> Result<ChemicalGraphV1, String> {
    let mut parent_graph = five_membered_component_graph(parent)?;
    let mut attached_graph = five_membered_component_graph(attached)?;
    let parent_double_bonds = parent_graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double)
        .map(|bond| bond.atoms.clone())
        .collect::<Vec<_>>();
    let attached_double_bonds = attached_graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double)
        .map(|bond| bond.atoms.clone())
        .collect::<Vec<_>>();
    // P-25.3.1.3: component fusion describes topology. The complete fused
    // mancude system receives its maximum set of noncumulative double bonds;
    // a component-local Kekule placement must not be copied across the shared
    // bond because different descriptors can make those placements conflict.
    for graph in [&mut parent_graph, &mut attached_graph] {
        for bond in &mut graph.bonds {
            bond.kind = BondKind::Single;
        }
        for atom in &mut graph.atoms {
            atom.implicit_hydrogens = 0;
        }
    }
    let parent_atoms = [
        format!("a{}", parent_side + 1),
        format!("a{}", (parent_side + 1) % 5 + 1),
    ];
    let attached_atoms = [
        format!("a{}", attached_locants[0]),
        format!("a{}", attached_locants[1]),
    ];
    let mut graph = ortho_fuse_graphs(
        &parent_graph,
        &attached_graph,
        [&parent_atoms[0], &parent_atoms[1]],
        [&attached_atoms[0], &attached_atoms[1]],
    )?;
    let carbon_edges = graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let left = graph
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[0])?;
            let right = graph
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[1])?;
            (matches!(graph.atoms[left].atomic_number, 6 | 7)
                && matches!(graph.atoms[right].atomic_number, 6 | 7))
            .then_some((left, right))
        })
        .collect::<Vec<_>>();
    let graph_atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let map_parent_atom = |id: &str| format!("p-{id}");
    let map_attached_atom = |id: &str| {
        if id == attached_atoms[0] {
            format!("p-{}", parent_atoms[0])
        } else if id == attached_atoms[1] {
            format!("p-{}", parent_atoms[1])
        } else {
            format!("a-{id}")
        }
    };
    let preferred_double_edges = parent_double_bonds
        .iter()
        .map(|atoms| [map_parent_atom(&atoms[0]), map_parent_atom(&atoms[1])])
        .chain(
            attached_double_bonds
                .iter()
                .map(|atoms| [map_attached_atom(&atoms[0]), map_attached_atom(&atoms[1])]),
        )
        .filter_map(|atoms| {
            let left = graph_atom_index.get(atoms[0].as_str())?;
            let right = graph_atom_index.get(atoms[1].as_str())?;
            Some(if left < right {
                (*left, *right)
            } else {
                (*right, *left)
            })
        })
        .collect::<BTreeSet<_>>();
    let double_edges = preferred_maximum_noncumulative_double_bond_set(
        graph.atoms.len(),
        &carbon_edges,
        &preferred_double_edges,
    )?;
    for bond in &mut graph.bonds {
        let left = graph
            .atoms
            .iter()
            .position(|atom| atom.id == bond.atoms[0])
            .expect("validated bond endpoint");
        let right = graph
            .atoms
            .iter()
            .position(|atom| atom.id == bond.atoms[1])
            .expect("validated bond endpoint");
        let edge = if left < right {
            (left, right)
        } else {
            (right, left)
        };
        bond.kind = if double_edges.contains(&edge) {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    for index in 0..graph.atoms.len() {
        let valence = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&graph.atoms[index].id))
            .map(|bond| match bond.kind {
                BondKind::Double => 2,
                _ => 1,
            })
            .sum::<u8>();
        let normal_valence: u8 = match graph.atoms[index].atomic_number {
            6 => 4,
            7 => 3,
            _ => 2,
        };
        graph.atoms[index].implicit_hydrogens = normal_valence
            .checked_sub(valence)
            .ok_or("P-25.3 fused component exceeds normal valence")?;
    }
    graph.validate()?;
    Ok(graph)
}

fn preferred_maximum_noncumulative_double_bond_set(
    atom_count: usize,
    candidate_edges: &[(usize, usize)],
    preferred_edges: &BTreeSet<(usize, usize)>,
) -> Result<Vec<(usize, usize)>, String> {
    // P-25.3.1.3/P-25.7.1.1: maximize the complete fused system's
    // noncumulative double bonds. If several maximum matchings remain,
    // retain as many component-local double bonds as the fusion permits;
    // this preserves the compatible shared 4,5/d bond in the printed
    // dioxoloimidazole while still allowing conflicting component Kekulé
    // forms to be recomputed.
    let mut edges = candidate_edges
        .iter()
        .map(|&(left, right)| {
            if left == right || left >= atom_count || right >= atom_count {
                Err("P-25.7 candidate double-bond edge is invalid".to_owned())
            } else if left < right {
                Ok((left, right))
            } else {
                Ok((right, left))
            }
        })
        .collect::<Result<Vec<_>, _>>()?;
    edges.sort_unstable();
    edges.dedup();
    let mut best = Vec::new();
    let mut best_preferred = 0usize;
    fn search(
        edges: &[(usize, usize)],
        preferred_edges: &BTreeSet<(usize, usize)>,
        index: usize,
        used: &mut BTreeSet<usize>,
        selected: &mut Vec<(usize, usize)>,
        best: &mut Vec<(usize, usize)>,
        best_preferred: &mut usize,
    ) {
        if selected.len() + edges.len().saturating_sub(index) < best.len() {
            return;
        }
        if index == edges.len() {
            let preferred = selected
                .iter()
                .filter(|edge| preferred_edges.contains(edge))
                .count();
            if selected.len() > best.len()
                || selected.len() == best.len()
                    && (preferred > *best_preferred
                        || preferred == *best_preferred
                            && (best.is_empty() || selected.as_slice() < best.as_slice()))
            {
                *best = selected.clone();
                *best_preferred = preferred;
            }
            return;
        }
        let edge = edges[index];
        if !used.contains(&edge.0) && !used.contains(&edge.1) {
            used.insert(edge.0);
            used.insert(edge.1);
            selected.push(edge);
            search(
                edges,
                preferred_edges,
                index + 1,
                used,
                selected,
                best,
                best_preferred,
            );
            selected.pop();
            used.remove(&edge.0);
            used.remove(&edge.1);
        }
        search(
            edges,
            preferred_edges,
            index + 1,
            used,
            selected,
            best,
            best_preferred,
        );
    }
    search(
        &edges,
        preferred_edges,
        0,
        &mut BTreeSet::new(),
        &mut Vec::new(),
        &mut best,
        &mut best_preferred,
    );
    Ok(best)
}

fn five_membered_component_graph(
    component: FiveMemberedComponent,
) -> Result<ChemicalGraphV1, String> {
    parse_retained_heteromonocycle(component.retained_name)
        .or_else(|_| parse_hantzsch_widman_name(component.retained_name).map(|parsed| parsed.graph))
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct PeripheralFusedLocant {
    number: usize,
    fusion_letter: usize,
}

fn with_fused_indicated_hydrogen(
    graph: &ChemicalGraphV1,
    base_name: &str,
    attached_locants: [usize; 2],
    parent_side: usize,
) -> Result<String, String> {
    let mapping = two_component_peripheral_numbering(graph, attached_locants, parent_side)?;
    let mut indicated = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let has_multiple_bond = graph.bonds.iter().any(|bond| {
                bond.atoms.contains(&atom.id)
                    && matches!(
                        bond.kind,
                        BondKind::Double | BondKind::Triple | BondKind::Aromatic
                    )
            });
            (atom.implicit_hydrogens > 0 && !has_multiple_bond).then_some(mapping[index])
        })
        .collect::<Vec<_>>();
    indicated.sort_unstable();
    indicated.dedup();
    if indicated.is_empty() {
        return Ok(base_name.into());
    }
    if indicated.iter().any(|locant| locant.fusion_letter != 0) {
        return Err(
            "P-25.3.3 computed indicated H on a fusion atom outside the simple perimeter grammar"
                .into(),
        );
    }
    Ok(format!(
        "{}-{base_name}",
        indicated
            .iter()
            .map(|locant| format!("{}H", locant.number))
            .collect::<Vec<_>>()
            .join(",")
    ))
}

fn two_component_peripheral_numbering(
    graph: &ChemicalGraphV1,
    attached_locants: [usize; 2],
    parent_side: usize,
) -> Result<Vec<PeripheralFusedLocant>, String> {
    // P-25.3.3.1.1, PDF pp. 216-218: the fusion descriptor fixes the
    // orientation before the complete fused system is numbered clockwise.
    // Walk away from the shared bond through the attached ring, cross the
    // second fusion atom, and continue around the parent. Fusion atoms take
    // the lettered locant following the preceding ordinary number.
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let [attached_first, attached_second] = attached_locants;
    let parent_first = parent_side + 1;
    let parent_second = parent_first % 5 + 1;
    let advance =
        |locant: usize, step: isize| (locant as isize - 1 + step).rem_euclid(5) as usize + 1;
    let attached_step = if advance(attached_first, 1) == attached_second {
        -1
    } else {
        1
    };
    let parent_step = if advance(parent_second, 1) == parent_first {
        -1
    } else {
        1
    };
    let mut atom_ids = Vec::with_capacity(graph.atoms.len());
    let mut component_locant = advance(attached_first, attached_step);
    while component_locant != attached_second {
        atom_ids.push(format!("a-a{component_locant}"));
        component_locant = advance(component_locant, attached_step);
    }
    atom_ids.push(format!("p-a{parent_second}"));
    component_locant = advance(parent_second, parent_step);
    while component_locant != parent_first {
        atom_ids.push(format!("p-a{component_locant}"));
        component_locant = advance(component_locant, parent_step);
    }
    atom_ids.push(format!("p-a{parent_first}"));
    if atom_ids.len() != graph.atoms.len() {
        return Err("P-25.3.3 descriptor does not generate one complete perimeter".into());
    }
    let fusion_ids = [format!("p-a{parent_first}"), format!("p-a{parent_second}")];
    let mut mapping = vec![
        PeripheralFusedLocant {
            number: 0,
            fusion_letter: 0,
        };
        graph.atoms.len()
    ];
    let mut number = 0usize;
    let mut fusion_letter = 0usize;
    for id in atom_ids {
        let atom = *atom_index
            .get(id.as_str())
            .ok_or_else(|| format!("P-25.3.3 perimeter atom `{id}` is absent"))?;
        if fusion_ids.contains(&id) {
            if number == 0 {
                return Err("P-25.3.3 perimeter cannot start at a fusion atom".into());
            }
            fusion_letter += 1;
            mapping[atom] = PeripheralFusedLocant {
                number,
                fusion_letter,
            };
        } else {
            number += 1;
            fusion_letter = 0;
            mapping[atom] = PeripheralFusedLocant {
                number,
                fusion_letter: 0,
            };
        }
    }
    Ok(mapping)
}

fn parse_ortho_descriptor(descriptor: &str) -> Result<([usize; 2], usize), String> {
    let (attached, parent) = descriptor
        .split_once('-')
        .ok_or("P-25.3.1.3 ortho descriptor requires numeric locants and a parent letter")?;
    let locants = attached
        .split(',')
        .map(|value| {
            value
                .parse::<usize>()
                .map_err(|_| "P-25.3.1.3 attached fusion locant is not numeric".to_owned())
        })
        .collect::<Result<Vec<_>, _>>()?;
    if locants.len() != 2
        || locants.iter().any(|locant| !(1..=5).contains(locant))
        || !are_cyclic_neighbors(locants[0], locants[1])
    {
        return Err("P-25.3.1.3 attached locants must identify one ring bond".into());
    }
    let bytes = parent.as_bytes();
    if bytes.len() != 1 || !(b'a'..=b'e').contains(&bytes[0]) {
        return Err("P-25.3.1.3 parent descriptor must identify one side a-e".into());
    }
    Ok(([locants[0], locants[1]], usize::from(bytes[0] - b'a')))
}

fn are_cyclic_neighbors(left: usize, right: usize) -> bool {
    left % 5 + 1 == right || right % 5 + 1 == left
}

fn two_component_decisions(
    parent: FiveMemberedComponent,
    attached: FiveMemberedComponent,
) -> Vec<RuleDecision> {
    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-25.3.1.3".into(),
            source_section: "P-25.3.1.3".into(),
            summary:
                "constructed the fused skeleton from an attached component, descriptor, and parent component"
                    .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-25.3.2.4.a".into(),
            source_section: "P-25.3.2.4(a)".into(),
            summary: format!(
                "selected {} as parent over {} by chalcogen seniority",
                parent.parent, attached.parent
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-25.3.2.5".into(),
            source_section: "P-25.3.2.5".into(),
            summary:
                "assembled and canonically regenerated the two-component fusion name from the molecular graph"
                    .into(),
        },
    ];
    if parent.cite_indicated_hydrogen || attached.cite_indicated_hydrogen {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-25.3.3.1".into(),
            source_section: "P-25.3.3.1".into(),
            summary:
                "numbered the oriented fused perimeter and cited indicated hydrogen from the complete graph"
                    .into(),
        });
    }
    decisions
}

fn compare_component_seniority(
    left: FiveMemberedComponent,
    right: FiveMemberedComponent,
) -> Result<std::cmp::Ordering, String> {
    let left = component_seniority_profile(left)?;
    let right = component_seniority_profile(right)?;
    // P-25.3.2.4(a),(d),(e),(f),(h),(i): ring count, ring size, horizontal
    // row, and peripheral-fusion-carbon criteria tie for these monocycles.
    Ok(left
        .earliest_rank
        .cmp(&right.earliest_rank)
        .then_with(|| right.heteroatom_count.cmp(&left.heteroatom_count))
        .then_with(|| right.variety_count.cmp(&left.variety_count))
        .then_with(|| compare_descending_counts(&left.counts_by_f_rank, &right.counts_by_f_rank))
        .then_with(|| left.all_locants.cmp(&right.all_locants))
        .then_with(|| left.locants_by_f_rank.cmp(&right.locants_by_f_rank))
        .then_with(|| left.name.cmp(right.name)))
}

struct ComponentSeniorityProfile {
    name: &'static str,
    earliest_rank: usize,
    heteroatom_count: usize,
    variety_count: usize,
    counts_by_f_rank: [usize; 5],
    all_locants: Vec<usize>,
    locants_by_f_rank: [Vec<usize>; 5],
}

fn component_seniority_profile(
    component: FiveMemberedComponent,
) -> Result<ComponentSeniorityProfile, String> {
    let graph = five_membered_component_graph(component)?;
    let mut earliest_rank = usize::MAX;
    let mut heteroatom_count = 0;
    let mut kinds = BTreeSet::new();
    let mut counts_by_f_rank = [0; 5];
    let mut all_locants = Vec::new();
    let mut locants_by_f_rank: [Vec<usize>; 5] = Default::default();
    for atom in &graph.atoms {
        if atom.atomic_number == 6 {
            continue;
        }
        let locant = atom
            .id
            .strip_prefix('a')
            .and_then(|value| value.parse::<usize>().ok())
            .ok_or("P-25.3 component graph lacks locant-bearing atom ids")?;
        let a_rank = match atom.atomic_number {
            7 => 0,
            8 => 5,
            16 => 6,
            34 => 7,
            52 => 8,
            _ => return Err("P-25.3 component contains an unsupported heteroatom".into()),
        };
        let f_rank = match atom.atomic_number {
            8 => 0,
            16 => 1,
            34 => 2,
            52 => 3,
            7 => 4,
            _ => unreachable!("validated P-25.3 heteroatom"),
        };
        earliest_rank = earliest_rank.min(a_rank);
        heteroatom_count += 1;
        kinds.insert(atom.atomic_number);
        counts_by_f_rank[f_rank] += 1;
        all_locants.push(locant);
        locants_by_f_rank[f_rank].push(locant);
    }
    all_locants.sort_unstable();
    for locants in &mut locants_by_f_rank {
        locants.sort_unstable();
    }
    Ok(ComponentSeniorityProfile {
        name: component.parent,
        earliest_rank,
        heteroatom_count,
        variety_count: kinds.len(),
        counts_by_f_rank,
        all_locants,
        locants_by_f_rank,
    })
}

fn compare_descending_counts(left: &[usize], right: &[usize]) -> std::cmp::Ordering {
    left.iter()
        .zip(right)
        .find_map(|(left, right)| (left != right).then(|| right.cmp(left)))
        .unwrap_or(std::cmp::Ordering::Equal)
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::smiles::parse_smiles;

    #[test]
    fn source_selenophene_isomers_are_computed_without_a_name_graph_fixture() {
        for (name, source_smiles) in [
            ("selenopheno[2,3-b]selenophene", "C1=C[Se]C2=C1C=C[Se]2"),
            ("selenopheno[3,4-b]selenophene", "C1=C[Se]C2=C[Se]C=C21"),
            ("selenopheno[3,2-b]selenophene", "C1=C[Se]C2=C1[Se]C=C2"),
        ] {
            let parsed = parse_computable_two_component_fusion(name)
                .unwrap()
                .unwrap();
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&parse_smiles(source_smiles).unwrap())
                    .unwrap(),
                "{name}"
            );
            assert_eq!(
                name_computable_two_component_fusion(&parsed.graph)
                    .unwrap()
                    .unwrap()
                    .name,
                name
            );
        }
    }

    #[test]
    fn unprinted_mixed_chalcogen_pair_uses_the_senior_parent() {
        let name = "selenopheno[2,3-b]furan";
        let parsed = parse_computable_two_component_fusion(name)
            .unwrap()
            .unwrap();
        assert_eq!(
            name_computable_two_component_fusion(&parsed.graph)
                .unwrap()
                .unwrap()
                .name,
            name
        );
        assert!(parse_computable_two_component_fusion("furo[2,3-b]selenophene").is_err());
    }

    #[test]
    fn locanted_azole_components_use_the_complete_parent_priority_chain() {
        // P-25.3.2.1.2/P-25.3.2.4(f), PDF p. 214: both components contain
        // nitrogen, so the sulfur-bearing thiazole outranks the
        // selenium-bearing selenazole at the first differing heteroatom count.
        let name = "[1,3]selenazolo[5,4-d][1,3]thiazole";
        let parsed = parse_computable_two_component_fusion(name)
            .unwrap()
            .unwrap();
        assert_eq!(
            name_computable_two_component_fusion(&parsed.graph)
                .unwrap()
                .unwrap()
                .name,
            name
        );
        assert!(
            parse_computable_two_component_fusion("[1,3]thiazolo[5,4-d][1,3]selenazole").is_err()
        );
    }

    #[test]
    fn source_dioxoloimidazole_uses_computed_perimeter_hydrogen_locants() {
        // P-25.3.3.1, PDF p. 218: both indicated-H locants are obtained
        // from the preferred numbering of the complete fused graph.
        let name = "2H,4H-[1,3]dioxolo[4,5-d]imidazole";
        let parsed = parse_computable_two_component_fusion(name)
            .unwrap()
            .expect("two-component P-25 route");
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-25.3.3.1")
        );
        assert_eq!(
            name_computable_two_component_fusion(&parsed.graph)
                .unwrap()
                .unwrap()
                .name,
            name
        );
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles("O1COC2=C1N=CN2").unwrap())
                .unwrap()
        );
    }
}
