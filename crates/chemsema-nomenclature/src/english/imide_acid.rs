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
use crate::english::naphthalene::{neighbors,numberings};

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
