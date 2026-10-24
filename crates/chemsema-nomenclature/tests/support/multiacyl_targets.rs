use super::polyacid_targets;
use chemsema_nomenclature::graph::*;
pub fn target(
    n: usize,
    locants: &[usize],
    external: bool,
    extra: &[(usize, u8)],
    molecular: bool,
) -> (ChemicalGraphV1, ChemicalGraphV1) {
    let acid = polyacid_targets::target(n, locants, external, extra);
    let mut g = acid.clone();
    let mut removed = Vec::new();
    let mut sites = Vec::new();
    for a in &acid.atoms {
        if a.atomic_number != 8 || a.implicit_hydrogens != 1 {
            continue;
        }
        for b in acid
            .bonds
            .iter()
            .filter(|b| b.kind == BondKind::Single && b.atoms.contains(&a.id))
        {
            let c = b.atoms.iter().find(|id| **id != a.id).unwrap();
            if acid
                .bonds
                .iter()
                .any(|o| o.kind == BondKind::Double && o.atoms.contains(c))
            {
                removed.push(a.id.clone());
                sites.push(c.clone());
            }
        }
    }
    assert_eq!(sites.len(), locants.len());
    g.atoms.retain(|a| !removed.contains(&a.id));
    g.bonds
        .retain(|b| !b.atoms.iter().any(|a| removed.contains(a)));
    for c in &mut g.components {
        c.atoms.retain(|id| !removed.contains(id));
    }
    if molecular {
        for a in &mut g.atoms {
            if sites.contains(&a.id) {
                a.radical = RadicalState::Doublet;
            }
        }
    } else {
        g.set_free_valence_topology(FreeValenceTopologyV1 {
            sites: sites
                .into_iter()
                .map(|atom| FreeValenceSiteV1 {
                    atom,
                    order: FreeValenceOrderV1::Single,
                })
                .collect(),
        })
        .unwrap();
    }
    g.validate().unwrap();
    (g, acid)
}
