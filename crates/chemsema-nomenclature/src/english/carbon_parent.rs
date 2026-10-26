//! P-44/P-45 functional carbon-tree candidates consumed by the organic plan.
use super::*;
use crate::graph::IndexedGraph;
use crate::rules::{DecisionCriterion, run_decision_program};
use std::cmp::Reverse;
use std::collections::HashSet;

// P-44.3/P-44.4: this ordinary acyclic carbon domain has no skeletal
// heteroatoms, indicated H, fusion atoms, isotope, stereo or lambda competition.
// Ordinary ketones may become actual acyl/oxo children when they cannot all
// share one maximum-count parent. Other suffix joins retain all-site ownership.
pub(super) fn plan(
    g: &ChemicalGraphV1,
    carbons: &BTreeSet<String>,
    groups: &[GroupAssignment],
    ionic_oxygen:Option<&str>,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    if !(3..=20).contains(&carbons.len()) || g.bonds.len() + 1 != g.atoms.len() {
        return Ok(None);
    }
    let principals = groups
        .iter()
        .filter(|a| a.role.is_principal())
        .collect::<Vec<_>>();
    if principals.is_empty() || principals.len() > 2 && principals.iter().any(|a|!matches!(a.role,GroupRole::PrincipalKetone|GroupRole::PrincipalAlcohol)) {
        return Ok(None);
    }
    let partial_ketones=principals.iter().all(|a|matches!(a.role,GroupRole::PrincipalKetone|GroupRole::PrincipalAlcohol));
    let index = IndexedGraph::from_chemical_graph(g)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let component = index
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| carbons.contains(&a.id).then_some(i))
        .collect::<HashSet<_>>();
    let Some(root) = index
        .atoms
        .iter()
        .position(|a| a.id == principals[0].parent_atom)
    else {
        return Ok(None);
    };
    let mut reached = HashSet::new();
    let mut pending = vec![root];
    while let Some(node) = pending.pop() {
        if !reached.insert(node) {
            continue;
        }
        pending.extend(
            index.adjacency[node]
                .iter()
                .copied()
                .filter(|n| component.contains(n)),
        );
    }
    if reached != component
        || component
            .iter()
            .map(|i| {
                index.adjacency[*i]
                    .iter()
                    .filter(|n| component.contains(n))
                    .count()
            })
            .sum::<usize>()
            != 2 * (component.len() - 1)
    {
        return Ok(None);
    }
    let has_multiple = g.bonds.iter().any(|b| {
        carbons.contains(&b.atoms[0]) && carbons.contains(&b.atoms[1]) && b.kind != BondKind::Single
    });
    // P-31/P-63/P-65: preserve the existing reviewed unsaturation joins;
    // P-65.1.2.1 now joins incorporated acid endpoints; ester/alcohol
    // operations remain separately bounded. P-65.6.3.3.1 now consumes the
    // same actual incorporated acid parent for a monovalent O-bound ester.
    if has_multiple
        && principals.iter().any(|a| {
            !matches!(
                a.role,
                GroupRole::PrincipalAcid | GroupRole::PrincipalEster | GroupRole::PrincipalKetone | GroupRole::PrincipalAldehyde | GroupRole::PrincipalAmide | GroupRole::PrincipalNitrile | GroupRole::PrincipalAmine | GroupRole::PrincipalAlcohol
            )
        })
    {
        return Ok(None);
    }
    // P-44.1.1: a maximum-count parent may omit the first stored
    // principal. Enumerate the union containing any actual ketone occurrence.
    let roots=if partial_ketones {principals.iter().map(|a|
        index.atoms.iter().position(|atom|atom.id==a.parent_atom).unwrap()).collect::<Vec<_>>()}else{vec![root]};
    let mut distinct=std::collections::BTreeSet::new();
    for start in roots {distinct.extend(super::super::alkane::paths_containing(start,&component,&index.adjacency));}
    let paths=distinct.into_iter().map(|p|p.into_iter().map(|i|index.atoms[i].id.clone()).collect::<Vec<_>>())
        .filter(|p|if partial_ketones {principals.iter().any(|a|p.contains(&a.parent_atom))}else {
            principals.iter().all(|a|p.contains(&a.parent_atom)
                && (!matches!(a.role,GroupRole::PrincipalAldehyde|GroupRole::PrincipalAcid|GroupRole::PrincipalEster|GroupRole::PrincipalAmide|GroupRole::PrincipalNitrile)
                    || p.first()==Some(&a.parent_atom)||p.last()==Some(&a.parent_atom)))
        }).collect::<Vec<_>>();
    if paths.is_empty() {
        return Ok(None);
    }
    // P-44.3.2/P-44.4.1.1/.2: lower criteria cannot rescue a shorter
    // or less unsaturated eligible parent in this carbon-only domain.
    let rank = |p: &Vec<String>| {
        let bonds = p
            .windows(2)
            .map(|pair| {
                neighbors(g, &pair[0])
                    .into_iter()
                    .find(|(n, _)| *n == pair[1])
                    .unwrap()
                    .1
            })
            .collect::<Vec<_>>();
        (
            principals.iter().filter(|a|p.contains(&a.parent_atom)).count(),
            p.len(),
            bonds
                .iter()
                .filter(|k| matches!(k, BondKind::Double | BondKind::Triple))
                .count(),
            bonds.iter().filter(|k| **k == BondKind::Double).count(),
        )
    };
    struct PathCandidate {
        path: Vec<String>,
        rank: (usize, usize, usize, usize),
    }
    let profiled = paths
        .into_iter()
        .map(|path| PathCandidate {
            rank: rank(&path),
            path,
        })
        .collect::<Vec<_>>();
    let parent_criteria: [DecisionCriterion<PathCandidate>; 4] = [
        DecisionCriterion {rule_id:"en.iupac2013.p-44.1.1",compare:|a,b|Reverse(a.rank.0).cmp(&Reverse(b.rank.0))},
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.3.2",
            compare: |a, b| Reverse(a.rank.1).cmp(&Reverse(b.rank.1)),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.4.1.1",
            compare: |a, b| Reverse(a.rank.2).cmp(&Reverse(b.rank.2)),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.4.1.2",
            compare: |a, b| Reverse(a.rank.3).cmp(&Reverse(b.rank.3)),
        },
    ];
    let parent_outcome = run_decision_program(&profiled, &parent_criteria)
        .map_err(|message| NamingFailure::Internal { message })?;
    let paths = parent_outcome
        .winners
        .iter()
        .map(|p| p.path.clone())
        .collect::<Vec<_>>();
    let mut steps = parent_outcome.steps;
    let mut plans = Vec::new();
    for path in paths {
        let Some(candidate) =
            // P-72/P-44: the designated suffix site is part of every
            // candidate, not a fresh neutral-parent choice inside each path.
            plan_organic_graph_on_path(g, ionic_oxygen, None, Some(&path))?.and_then(|p| p.structure)
        else {
            // P-12/P-44/P-45: an unrepresented possible winner blocks PIN.
            return Err(NamingFailure::Unresolved {message:"a senior functional carbon-parent candidate has an unsupported mapped side component".into(),rule_area:"P-44/P-45 parent composition".into(),causes:vec![]});
        };
        plans.push(candidate);
    }
    let criteria: [DecisionCriterion<MappedNamePlan>; 6] = [
        DecisionCriterion {
            rule_id: "en.iupac2013.p-44.4.1.8",
            compare: |a, b| a.numbering_key().0.cmp(&b.numbering_key().0),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p-44.4.1.10",
            compare: |a, b| a.numbering_key().1.cmp(&b.numbering_key().1),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p14.4",
            compare: |a, b| a.numbering_key().2.cmp(&b.numbering_key().2),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.1",
            compare: |a, b| Reverse(a.prefixes().len()).cmp(&Reverse(b.prefixes().len())),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.2",
            compare: |a, b| a.numbering_key().3.cmp(&b.numbering_key().3),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.3",
            compare: |a, b| a.numbering_key().4.cmp(&b.numbering_key().4),
        },
    ];
    let outcome = run_decision_program(&plans, &criteria)
        .map_err(|message| NamingFailure::Internal { message })?;
    let mut selected = outcome.winners[0].clone();
    for other in &outcome.winners[1..] {
        if !equivalent(&selected, other) {
            return Err(NamingFailure::Unresolved {message:"non-equivalent functional parent mappings remain tied under applicable implemented criteria".into(),rule_area:"P-44/P-45".into(),causes:vec![]});
        }
    }
    steps.extend(outcome.steps);
    selected.parent_steps = steps;
    if outcome.winners.len() > 1 {
        selected.selection = SelectionState::SymmetryEquivalent {
            candidates: outcome.winners.len(),
        };
    }
    Ok(Some(NameConstructionPlan {
        structure: Some(selected),
        stereodescriptors: vec![],
        prefixes: vec![],
        parent: String::new(),
        unsaturation: None,
        suffix: None,
    }))
}

// P-44/P-45: the complete ordinary tree, with numbered parent-position
// colors, proves an automorphism; equal side-group carbon counts do not.
fn equivalent(a: &MappedNamePlan, b: &MappedNamePlan) -> bool {
    fn signature(p: &MappedNamePlan, id: &str, from: &str) -> String {
        let atom = p.graph.atoms.iter().find(|a| a.id == id).unwrap();
        let mut children = neighbors(&p.graph, id)
            .into_iter()
            .filter(|(n, _)| *n != from)
            .map(|(n, k)| format!("{k:?}{}", signature(p, n, id)))
            .collect::<Vec<_>>();
        children.sort();
        format!(
            "{}:{}:{}:{children:?}",
            atom.atomic_number,
            atom.implicit_hydrogens,
            p.numbering
                .iter()
                .position(|n| n.atom == id)
                .map(|i| i + 1)
                .unwrap_or(0)
        )
    }
    signature(a, &a.numbering[0].atom, "") == signature(b, &b.numbering[0].atom, "")
}

// P-44/P-45: the parser's first n created atoms are its written parent.
// Use the same complete tree and numbered-position colors on both sides.
pub(super) fn written_path_qualified(p: &MappedNamePlan, written: &[String]) -> bool {
    if p.graph.bonds.len() + 1 != p.graph.atoms.len() || written.len() != p.numbering.len() {
        return false;
    }
    fn signature(g: &ChemicalGraphV1, id: &str, from: &str, path: &[String]) -> String {
        let a = g.atoms.iter().find(|a| a.id == id).unwrap();
        let mut children = neighbors(g, id)
            .into_iter()
            .filter(|(n, _)| *n != from)
            .map(|(n, k)| format!("{k:?}{}", signature(g, n, id, path)))
            .collect::<Vec<_>>();
        children.sort();
        format!(
            "{}:{}:{}:{children:?}",
            a.atomic_number,
            a.implicit_hydrogens,
            path.iter()
                .position(|n| n == id)
                .map(|i| i + 1)
                .unwrap_or(0)
        )
    }
    if written
        .iter()
        .any(|id| !p.graph.atoms.iter().any(|a| &a.id == id))
    {
        return false;
    }
    let selected = p
        .numbering
        .iter()
        .map(|a| a.atom.clone())
        .collect::<Vec<_>>();
    signature(&p.graph, &written[0], "", written)
        == signature(&p.graph, &selected[0], "", &selected)
}
