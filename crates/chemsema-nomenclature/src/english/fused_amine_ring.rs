// P-25.3.3 / P-14.4. Preserve the actual hydro positions separately
// from the mancude skeleton used for enumerating periphery numberings.
use super::{Builder, E, Parent, Ring, invalid};
use crate::english::naphthalene::numberings;
use crate::graph::*;
use std::collections::{BTreeMap, BTreeSet};
pub(super) fn map(g: &ChemicalGraphV1, root: &str) -> Result<Option<Ring>, E> {
    let ids = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let hydro = g
        .atoms
        .iter()
        .filter(|a| a.implicit_hydrogens == 2)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    if !matches!(hydro.len(), 0 | 4) || hydro.contains(root) {
        return Ok(None);
    }
    let mut parent = g.clone();
    if !hydro.is_empty() {
        // Require a real isolated benzene plus a saturated four-carbon bridge.
        if g.bonds
            .iter()
            .any(|b| b.atoms.iter().any(|id| hydro.contains(id)) && b.kind != BondKind::Single)
        {
            return Ok(None);
        }
        let mut ring = g.clone();
        ring.atoms.retain(|a| !hydro.contains(&a.id));
        ring.bonds
            .retain(|b| b.atoms.iter().all(|id| !hydro.contains(id)));
        ring.components[0].atoms.retain(|id| !hydro.contains(id));
        for a in &mut ring.atoms {
            a.implicit_hydrogens += crate::english::naphthalene::neighbors(g, &a.id)
                .filter(|(id, _)| hydro.contains(*id))
                .count() as u8;
        }
        if crate::chemistry::benzene_core_atoms(&ring)
            .map_err(invalid)?
            .is_none()
        {
            return Ok(None);
        }
        for b in &mut parent.bonds {
            b.kind = BondKind::Aromatic
        }
    }
    let site = numberings(&parent, &ids)
        .into_iter()
        .filter(|p| hydro.is_empty() || p[4..].iter().all(|id| hydro.contains(id)))
        .filter_map(|path| path.iter().position(|id| id == root))
        .min();
    Ok(site.map(|position| Ring {
        family: if hydro.is_empty() {
            Parent::Naphthalene
        } else {
            Parent::Tetrahydro
        },
        site: position + 1,
    }))
}
pub(super) fn append(r: Ring, b: &mut Builder, nh: usize) -> Result<(), E> {
    let mut g =
        crate::english::p25_fused_parents::p25_component_graph("naphthalene").map_err(invalid)?;
    for edge in &mut g.bonds {
        edge.kind = BondKind::Aromatic
    }
    let paths = numberings(&g, &g.atoms.iter().map(|a| a.id.clone()).collect());
    let path = paths
        .first()
        .ok_or_else(|| invalid("missing P-25 fused periphery"))?;
    let root = &path[r.site - 1];
    let saturated = |id: &String| r.family == Parent::Tetrahydro && path[4..].contains(id);
    let ids = g
        .atoms
        .iter()
        .map(|a| {
            let h = if !path.contains(&a.id) {
                0
            } else if saturated(&a.id) {
                2
            } else {
                u8::from(&a.id != root)
            };
            (&a.id, b.add(6, h))
        })
        .collect::<BTreeMap<_, _>>();
    for edge in &g.bonds {
        b.join(
            ids[&edge.atoms[0]],
            ids[&edge.atoms[1]],
            if edge.atoms.iter().any(saturated) {
                BondKind::Single
            } else {
                BondKind::Aromatic
            },
        );
    }
    b.join(nh, ids[root], BondKind::Single);
    Ok(())
}
