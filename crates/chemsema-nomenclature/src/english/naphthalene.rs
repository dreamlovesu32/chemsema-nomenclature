//! P-25.3.3: the two shared fusion atoms are not ordinary substitutable positions.
use crate::graph::{BondKind, ChemicalGraphV1};
use std::collections::BTreeSet;
pub(super) fn neighbors<'a>(
    g: &'a ChemicalGraphV1,
    id: &'a str,
) -> impl Iterator<Item = (&'a str, BondKind)> {
    g.bonds.iter().filter_map(move |b| {
        b.atoms
            .iter()
            .position(|a| a == id)
            .map(|i| (b.atoms[1 - i].as_str(), b.kind))
    })
}

pub(super) fn numberings(g: &ChemicalGraphV1, ids: &BTreeSet<String>) -> Vec<Vec<String>> {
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
