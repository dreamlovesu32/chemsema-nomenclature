//! P-29/P-62: actual rooted carbon children, independent of closed-molecule seniority.
use super::plan::{SubstituentAttachment as Attachment, SubstituentStructure as Structure};
use crate::NamingFailure;
use crate::graph::{BondKind, ChemicalGraphV1, FreeValenceOrderV1, RadicalState};
use std::collections::BTreeSet;

fn neighbors<'a>(g: &'a ChemicalGraphV1, id: &str) -> Vec<(&'a str, BondKind)> {
    g.bonds
        .iter()
        .filter_map(|b| {
            if b.atoms[0] == id {
                Some((b.atoms[1].as_str(), b.kind))
            } else if b.atoms[1] == id {
                Some((b.atoms[0].as_str(), b.kind))
            } else {
                None
            }
        })
        .collect()
}

// P-29.2/P-62.2.3: cutting one actual N-C attachment must produce a
// disjoint residue, never a second connection to the enclosing parent.
pub(super) fn component(
    g: &ChemicalGraphV1,
    root: &str,
    cut: &str,
    allowed: &BTreeSet<String>,
) -> BTreeSet<String> {
    let mut seen = BTreeSet::new();
    let mut todo = vec![root.to_owned()];
    while let Some(id) = todo.pop() {
        if id == cut || !allowed.contains(&id) || !seen.insert(id.clone()) {
            continue;
        }
        todo.extend(neighbors(g, &id).into_iter().map(|(a, _)| a.to_owned()));
    }
    seen
}

// P-29.3.2/P-32.1.1/P-62.2.3/P-41: the attachment supplies the substituent
// suffix; OH and N are prefix roles even when they would win in a closed molecule.
// This bounded family represents complete linear carbon components with actual single/double/triple bonds.
pub(super) fn carbon_child(
    g: &ChemicalGraphV1,
    carrier: &str,
    root: &str,
    allowed: &BTreeSet<String>,
    depth: usize,
) -> Result<Option<Attachment>, NamingFailure> {
    if depth > 16
        || allowed.len() > 256
        || allowed.is_empty()
        || !g.stereo.is_empty()
        || g.atoms
            .iter()
            .filter(|a| allowed.contains(&a.id))
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    let atom = |id: &str| g.atoms.iter().find(|a| a.id == id).unwrap();
    if atom(root).atomic_number != 6 {
        return Ok(None);
    }
    let mut carbons = BTreeSet::new();
    let mut todo = vec![root.to_owned()];
    while let Some(id) = todo.pop() {
        if !carbons.insert(id.clone()) {
            continue;
        }
        for (next, k) in neighbors(g, &id) {
            if next != carrier && allowed.contains(next) && atom(next).atomic_number == 6 {
                if !matches!(k, BondKind::Single | BondKind::Double | BondKind::Triple) {
                    return Ok(None);
                }
                todo.push(next.into());
            }
        }
    }
    let Some(mut path) = super::plan::carbon_chain(g, &carbons, true) else {
        return Ok(None);
    };
    let mut covered = carbons.clone();
    let mut branches = Vec::new();
    for carbon in &carbons {
        for (id, kind) in neighbors(g, carbon) {
            if carbons.contains(id) {
                continue;
            }
            if id == carrier {
                if carbon != root || kind != BondKind::Single {
                    return Ok(None);
                }
                continue;
            }
            if kind != BondKind::Single || !allowed.contains(id) || !covered.insert(id.into()) {
                return Ok(None);
            }
            let a = atom(id);
            let links = neighbors(g, id);
            let structure = match a.atomic_number {
                8 if links.len() == 1 && a.implicit_hydrogens == 1 => {
                    Structure::Hydroxy { oxygen: id.into() }
                }
                z @ (9 | 17 | 35 | 53) if links.len() == 1 && a.implicit_hydrogens == 0 => {
                    Structure::Halogen {
                        atomic_number: z,
                        atom: id.into(),
                    }
                }
                7 if links.len() + usize::from(a.implicit_hydrogens) == 3
                    && links
                        .iter()
                        .all(|(n, k)| *k == BondKind::Single && atom(n).atomic_number == 6) =>
                {
                    let mut children = Vec::new();
                    for (child, _) in links.iter().filter(|(n, _)| *n != carbon) {
                        let set = component(g, child, id, allowed);
                        if !covered.is_disjoint(&set) {
                            return Ok(None);
                        }
                        let Some(child) = carbon_child(g, id, child, &set, depth + 1)? else {
                            return Ok(None);
                        };
                        covered.extend(set);
                        children.push(child);
                    }
                    if children.is_empty() {
                        Structure::Amino {
                            nitrogen: id.into(),
                        }
                    } else {
                        Structure::SubstitutedAmino {
                            nitrogen: id.into(),
                            children,
                        }
                    }
                }
                _ => return Ok(None),
            };
            branches.push(Attachment {
                parent_atom: carbon.clone(),
                attachment_atom: id.into(),
                structure,
            });
        }
    }
    if &covered != allowed {
        return Ok(None);
    }
    // P-29.3.2.2/P-14.4: root locant, complete prefix locants, citation locants.
    let bonds = |path: &[String]| {
        path.windows(2)
            .enumerate()
            .filter_map(|(i, p)| {
                let kind = g
                    .bonds
                    .iter()
                    .find(|b| b.atoms.contains(&p[0]) && b.atoms.contains(&p[1]))
                    .unwrap()
                    .kind;
                matches!(kind, BondKind::Double | BondKind::Triple).then_some((i + 1, kind))
            })
            .collect::<Vec<_>>()
    };
    let key = |path: &[String]| -> Result<_, NamingFailure> {
        let root = path.iter().position(|id| id == root).unwrap() + 1;
        let prefixes = branches
            .iter()
            .map(|b| {
                let word = super::plan::residue_branch_word(b)?;
                Ok(super::alkane::Substituent {
                    locant: path.iter().position(|id| id == &b.parent_atom).unwrap() + 1,
                    base_name: word.clone(),
                    alphabet_key: word,
                    complex: false,
                })
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?;
        Ok(super::plan::carbon_residue_numbering_key(
            root,
            &bonds(path),
            &prefixes,
        ))
    };
    let reverse = path.iter().rev().cloned().collect::<Vec<_>>();
    if key(&reverse)? < key(&path)? {
        path = reverse;
    }
    let parent_multiple_bonds = bonds(&path);
    Ok(Some(Attachment {
        parent_atom: carrier.into(),
        attachment_atom: root.into(),
        structure: Structure::Hydrocarbyl {
            atoms: path,
            parent_multiple_bonds,
            order: FreeValenceOrderV1::Single,
            branches,
        },
    }))
}
