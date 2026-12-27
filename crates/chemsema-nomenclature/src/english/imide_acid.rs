//! P-25.3.3/P-65.1/P-66.2.2. Number the fused parent independently
//! of its two external ports. The imide template contains no parent atoms.
use super::*;
use crate::english::{
    ester_owner::ester_assembly::{attach_fragments, fragment},
    general::NameDesignation as D,
    rooted_residue,
};
use crate::graph::BondKind;
use std::collections::BTreeSet;

const CHILDREN: [(&str, &str, &str); 2] = [
    (
        "1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl",
        "phthalimido",
        "O=C1NC(=O)c2ccccc12",
    ),
    ("2,5-dioxopyrrolidin-1-yl", "succinimido", "O=C1NC(=O)CC1"),
];
fn neighbors<'a>(g: &'a ChemicalGraphV1, id: &'a str) -> impl Iterator<Item = (&'a str, BondKind)> {
    g.bonds.iter().filter_map(move |b| {
        b.atoms
            .iter()
            .position(|a| a == id)
            .map(|i| (b.atoms[1 - i].as_str(), b.kind))
    })
}

fn numberings(g: &ChemicalGraphV1, ids: &BTreeSet<String>) -> Vec<Vec<String>> {
    if ids.len() != 10
        || g.atoms
            .iter()
            .any(|a| ids.contains(&a.id) && a.atomic_number != 6)
    {
        return vec![];
    }
    let next = |id: &str| {
        neighbors(g, id)
            .filter(|(a, _)| ids.contains(*a))
            .map(|(a, _)| a.to_owned())
            .collect::<Vec<_>>()
    };
    let fused = ids
        .iter()
        .filter(|a| next(a).len() == 3)
        .cloned()
        .collect::<Vec<_>>();
    if fused.len() != 2
        || !next(&fused[0]).contains(&fused[1])
        || ids.iter().any(|a| !matches!(next(a).len(), 2 | 3))
    {
        return vec![];
    }
    // Only a fully aromatic presentation or a complete Kekule matching.
    let aromatic = g
        .bonds
        .iter()
        .filter(|b| b.atoms.iter().all(|a| ids.contains(a)))
        .all(|b| b.kind == BondKind::Aromatic);
    if !aromatic
        && !ids.iter().all(|a| {
            let edges = neighbors(g, a)
                .filter(|(b, _)| ids.contains(*b))
                .map(|(_, k)| k)
                .collect::<Vec<_>>();
            edges
                .iter()
                .all(|k| matches!(k, BondKind::Single | BondKind::Double))
                && edges.iter().filter(|&&k| k == BondKind::Double).count() == 1
        })
    {
        return vec![];
    }
    let mut paths = Vec::new();
    for start in &fused {
        for first in next(start).into_iter().filter(|a| !fused.contains(a)) {
            let mut path = vec![start.clone(), first];
            while path.len() < 10 {
                let current = path.last().unwrap();
                let choices = next(current)
                    .into_iter()
                    .filter(|a| !path.contains(a))
                    .collect::<Vec<_>>();
                let [child] = choices.as_slice() else {
                    break;
                };
                path.push(child.clone());
            }
            if path.len() == 10 && fused.contains(&path[5]) && next(&path[9]).contains(start) {
                paths.push(path.into_iter().filter(|a| !fused.contains(a)).collect());
            }
        }
    }
    paths
}

pub(in crate::english) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    if !matches!(g.atoms.len(), 20 | 24)
        || g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || g.atoms.iter().any(|a| {
            a.formal_charge != 0
                || a.isotope.is_some()
                || a.radical != crate::graph::RadicalState::None
        })
    {
        return Ok(None);
    }
    let ids = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let ns = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7 && a.implicit_hydrogens == 0)
        .collect::<Vec<_>>();
    let [n] = ns.as_slice() else {
        return Ok(None);
    };
    let mut acids = Vec::new();
    for f in crate::chemistry::functional_occurrences(g).map_err(invalid)? {
        if let crate::chemistry::FunctionalOccurrence::Carboxyl { carbon, .. } = f {
            acids.push(carbon);
        }
    }
    let [acid] = acids.as_slice() else {
        return Ok(None);
    };
    for (port, k) in neighbors(g, &n.id) {
        if k != BondKind::Single {
            continue;
        }
        let branch = rooted_residue::component(g, &n.id, port, &ids);
        if branch.contains(acid) || !matches!(branch.len(), 7 | 11) {
            continue;
        }
        let mut child = fragment(g, &branch, &n.id).0;
        child
            .atoms
            .iter_mut()
            .find(|a| a.id == n.id)
            .unwrap()
            .implicit_hydrogens = 1;
        for (word, _, sm) in CHILDREN {
            let reference = crate::smiles::parse_smiles(sm).map_err(invalid)?;
            if !crate::chemistry::same_benzene_core_representation(&child, &reference)
                .map_err(invalid)?
            {
                continue;
            }
            for (site, bond) in neighbors(g, acid) {
                if bond != BondKind::Single || site == port {
                    continue;
                }
                let group = rooted_residue::component(g, acid, site, &ids);
                if group.len() != 3 || !group.is_disjoint(&branch) {
                    continue;
                }
                let parent = ids
                    .difference(&branch)
                    .filter(|a| !group.contains(*a))
                    .cloned()
                    .collect::<BTreeSet<_>>();
                let mut choices = vec![];
                for path in numberings(g, &parent) {
                    if let (Some(a), Some(b)) = (
                        path.iter().position(|x| x == site),
                        path.iter().position(|x| x == port),
                    ) {
                        choices.push((a + 1, b + 1, path));
                    }
                }
                // P-14.4: suffix before prefix. Both distinct ports on the
                // numbered naphthalene periphery fix the orientation.
                let Some((a, b, path)) = choices.into_iter().min_by_key(|(a, b, _)| (*a, *b))
                else {
                    continue;
                };
                let mut named = prefix_result(
                    &format!("{b}-({word})naphthalene-{a}-carboxylic acid"),
                    NameKind::Preferred,
                    &format!(
                        "numbered fused parent {:?}, external acid {} at {}, imide N {} at {}",
                        path, acid, site, n.id, port
                    ),
                );
                named.decisions[0].source_section = "P-66.2.2/P-25.3.3/P-65.1/P-14.4".into();
                return Ok(Some(named));
            }
        }
    }
    Ok(None)
}

pub(in crate::english) fn source(
    name: &str,
) -> Result<Option<(ChemicalGraphV1, Option<D>)>, NamingFailure> {
    let Some((prefix, body)) = name.split_once('-') else {
        return Ok(None);
    };
    for (word, general, sm) in CHILDREN {
        let (locant, d) = if let Some(num) = body
            .strip_prefix(&format!("({word})naphthalene-"))
            .and_then(|s| s.strip_suffix("-carboxylic acid"))
        {
            (num, D::Preferred)
        } else if let Some(num) = body
            .strip_prefix(&format!("{general}-"))
            .and_then(|s| s.strip_suffix("-naphthoic acid"))
        {
            (num, D::GeneralSystematic)
        } else {
            continue;
        };
        let (Ok(a), Ok(b)) = (locant.parse::<usize>(), prefix.parse::<usize>()) else {
            return Ok(None);
        };
        if !(1..=8).contains(&a)
            || !(1..=8).contains(&b)
            || a == b
            || locant != a.to_string()
            || prefix != b.to_string()
        {
            return Err(invalid("invalid naphthalene attachment locants"));
        }
        let base = crate::english::p25_fused_parents::p25_component_graph("naphthalene")
            .map_err(invalid)?;
        let paths = numberings(&base, &base.atoms.iter().map(|a| a.id.clone()).collect());
        let path = paths
            .first()
            .ok_or_else(|| invalid("missing fused parent numbering"))?;
        let mut fragments = vec![];
        for (smiles, z) in [("O=CO", 6), (sm, 7)] {
            let mut graph = crate::smiles::parse_smiles(smiles).map_err(invalid)?;
            let root = graph
                .atoms
                .iter_mut()
                .find(|a| a.atomic_number == z)
                .unwrap();
            root.implicit_hydrogens -= 1;
            let root = root.id.clone();
            fragments.push((graph, root));
        }
        let graph = attach_fragments(&base, &[&path[a - 1], &path[b - 1]], &fragments, &[0, 1])?;
        let best = paths
            .iter()
            .map(|p| {
                (
                    p.iter().position(|x| x == &path[a - 1]).unwrap() + 1,
                    p.iter().position(|x| x == &path[b - 1]).unwrap() + 1,
                )
            })
            .min();
        return Ok(Some((graph, (best == Some((a, b))).then_some(d))));
    }
    Ok(None)
}
