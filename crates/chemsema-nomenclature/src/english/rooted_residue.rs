//! P-29/P-62: actual rooted carbon children, independent of closed-molecule seniority.
use super::plan::{SubstituentAttachment as Attachment, SubstituentStructure as Structure};
use crate::graph::{BondKind, ChemicalGraphV1, FreeValenceOrderV1, RadicalState};
use crate::NamingFailure;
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
// This bounded family represents complete carbon trees with actual single/double/triple bonds, recursively mapped branches and one typed external attachment.
pub(super) fn carbon_child(
    g: &ChemicalGraphV1,
    carrier: &str,
    root: &str,
    allowed: &BTreeSet<String>,
    depth: usize,
) -> Result<Option<Attachment>, NamingFailure> {
    // P-29.2/P-29.3.2: the actual cut bond supplies the free-valence
    // order. A higher-order noncarbon carrier belongs to its own class owner.
    let Some((_, kind)) = neighbors(g, root)
        .into_iter()
        .find(|(id, _)| *id == carrier)
    else {
        return Ok(None);
    };
    let order = match kind {
        BondKind::Single => FreeValenceOrderV1::Single,
        BondKind::Double => FreeValenceOrderV1::Double,
        BondKind::Triple => FreeValenceOrderV1::Triple,
        _ => return Ok(None),
    };
    if order != FreeValenceOrderV1::Single
        && !g
            .atoms
            .iter()
            .any(|a| a.id == carrier && a.atomic_number == 6)
    {
        return Ok(None);
    }
    carbon_child_with_order(g, carrier, root, allowed, depth, order)
}

// P-29.3.2/P-46: source interpretation supplies its explicit typed free
// valence; an attached child supplies the actual cut bond. Neither is inferred
// from a preferred spelling or from the remaining hydrogen deficit.
fn carbon_child_with_order(
    g: &ChemicalGraphV1,
    carrier: &str,
    root: &str,
    allowed: &BTreeSet<String>,
    depth: usize,
    order: FreeValenceOrderV1,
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
    // P-64.5.1/P-65.1.7: root C=O is acyl, not a 1-oxoalkyl PIN.
    // Noncarbon carrier families retain their separately owned acyl operations.
    if neighbors(g, root)
        .iter()
        .any(|(id, k)| *k == BondKind::Double && atom(id).atomic_number == 8)
    {
        // P-64.5.1: an acyl attachment is Single; a multiply attached
        // carbonyl root is outside this reviewed acyl-child operation.
        if order != FreeValenceOrderV1::Single {
            return Ok(None);
        }
        if !g
            .atoms
            .iter()
            .any(|a| a.id == carrier && a.atomic_number == 6)
        {
            return Ok(None);
        }
        let Some(plan) = super::functional_acyl::plan_acyl_substituent(g, root, allowed)? else {
            return Ok(None);
        };
        return Ok(Some(Attachment {
            parent_atom: carrier.into(),
            attachment_atom: root.into(),
            structure: Structure::Acyl {
                plan: Box::new(plan),
            },
        }));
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
    // P-46.1.2/.4: this neutral standard-valence carbon-tree family has
    // no skeletal heteroatom criterion. Compare length and actual multiple
    // bond counts before constructing the lower-priority prefix candidates.
    if carbons.len() > 20 {
        return Ok(None);
    }
    let edges = carbons
        .iter()
        .map(|id| {
            neighbors(g, id)
                .iter()
                .filter(|(n, _)| carbons.contains(*n))
                .count()
        })
        .sum::<usize>();
    if edges != 2 * carbons.len().saturating_sub(1) {
        return Ok(None);
    }
    let leaves = carbons
        .iter()
        .filter(|id| {
            neighbors(g, id)
                .iter()
                .filter(|(n, _)| carbons.contains(*n))
                .count()
                <= 1
        })
        .cloned()
        .collect::<Vec<_>>();
    let mut paths = Vec::new();
    for start in &leaves {
        let mut todo = vec![(start.clone(), Vec::<String>::new())];
        while let Some((id, mut path)) = todo.pop() {
            if path.contains(&id) {
                continue;
            }
            path.push(id.clone());
            if leaves.contains(&id)
                && (path.len() > 1 || carbons.len() == 1)
                && path.iter().any(|n| n == root)
            {
                paths.push(path.clone());
            }
            for (next, _) in neighbors(g, &id) {
                if carbons.contains(next) && !path.iter().any(|n| n == next) {
                    todo.push((next.into(), path.clone()));
                }
            }
        }
    }
    let rank = |path: &Vec<String>| {
        let bonds = path
            .windows(2)
            .map(|p| {
                neighbors(g, &p[0])
                    .into_iter()
                    .find(|(n, _)| *n == p[1])
                    .unwrap()
                    .1
            })
            .collect::<Vec<_>>();
        (
            path.len(),
            bonds
                .iter()
                .filter(|k| matches!(k, BondKind::Double | BondKind::Triple))
                .count(),
            bonds.iter().filter(|k| **k == BondKind::Double).count(),
        )
    };
    let Some(best) = paths.iter().map(&rank).max() else {
        return Ok(None);
    };
    let mut candidates = Vec::new();
    for path in paths.into_iter().filter(|p| rank(p) == best) {
        let Some(candidate) = carbon_child_on_path(g, carrier, root, allowed, depth, path, order)?
        else {
            return Ok(None);
        };
        candidates.push(candidate);
    }
    // P-46.1.8-.13: reuse the reviewed profile comparator, not raw spelling.
    let profile = |a: &Attachment| -> Result<_, NamingFailure> {
        use super::preferred::*;
        let Structure::Hydrocarbyl {
            atoms,
            parent_multiple_bonds,
            branches,
            ..
        } = &a.structure
        else {
            unreachable!()
        };
        let site = atoms.iter().position(|n| n == root).unwrap() + 1;
        Ok(P46PrincipalSubstituentChainProfile {
            name: String::new(),
            method: if site == 1 {
                P46SubstituentMethod::AlkylMethod1
            } else {
                P46SubstituentMethod::AlkanylMethod2
            },
            skeletal_atoms: atoms.len(),
            heteroatoms: vec![],
            multiple_bonds: parent_multiple_bonds.len(),
            double_bonds: parent_multiple_bonds
                .iter()
                .filter(|(_, k)| *k == BondKind::Double)
                .count(),
            multiple_bond_locants: parent_multiple_bonds.iter().map(|(l, _)| *l).collect(),
            double_bond_locants: parent_multiple_bonds
                .iter()
                .filter_map(|(l, k)| (*k == BondKind::Double).then_some(*l))
                .collect(),
            free_valences: vec![FreeValence {
                locant: site,
                // P-29.3.2.2/P-46: preserve the actual attachment order
                // in the free-valence criterion as well as in realization.
                order: match order {
                    FreeValenceOrderV1::Single => FreeValenceOrder::Single,
                    FreeValenceOrderV1::Double => FreeValenceOrder::Double,
                    FreeValenceOrderV1::Triple => FreeValenceOrder::Triple,
                },
            }],
            nonstandard_bonding_atoms: vec![],
            substituents: branches
                .iter()
                .map(|b| {
                    Ok(SubstituentLocant {
                        name: super::plan::residue_branch_word(b)?,
                        locant: atoms.iter().position(|n| n == &b.parent_atom).unwrap() + 1,
                    })
                })
                .collect::<Result<Vec<_>, NamingFailure>>()?,
            high_bonding_number_substituents: vec![],
            isotopic_units: vec![],
            z_double_bonds: 0,
            r_chirality_centers: 0,
        })
    };
    let profiles = candidates
        .iter()
        .map(profile)
        .collect::<Result<Vec<_>, _>>()?;
    let compare = |a: usize, b: usize| {
        super::preferred::P46_PRINCIPAL_CHAIN_CRITERIA
            .iter()
            .map(|c| {
                super::preferred::compare_p46_principal_chain_profiles(
                    &profiles[a],
                    &profiles[b],
                    *c,
                )
            })
            .find(|o| !o.is_eq())
            .unwrap_or(std::cmp::Ordering::Equal)
    };
    let mut winner = 0;
    for i in 1..candidates.len() {
        if compare(i, winner).is_lt() {
            winner = i;
        }
    }
    // P-46 has no final lexical fallback. A tree automorphism respecting
    // every numbered parent position proves equivalence of tied mappings.
    fn signature(
        g: &ChemicalGraphV1,
        id: &str,
        from: &str,
        allowed: &BTreeSet<String>,
        path: &[String],
    ) -> String {
        let atom = g.atoms.iter().find(|a| a.id == id).unwrap();
        let mut children = neighbors(g, id)
            .into_iter()
            .filter(|(n, _)| *n != from && allowed.contains(*n))
            .map(|(n, k)| format!("{k:?}{}", signature(g, n, id, allowed, path)))
            .collect::<Vec<_>>();
        children.sort();
        format!(
            "{}:{}:{}:{children:?}",
            atom.atomic_number,
            atom.implicit_hydrogens,
            path.iter()
                .position(|n| n == id)
                .map(|i| i + 1)
                .unwrap_or(0)
        )
    }
    fn path(a: &Attachment) -> &[String] {
        match &a.structure {
            Structure::Hydrocarbyl { atoms, .. } => atoms.as_slice(),
            _ => unreachable!(),
        }
    }
    for i in 0..candidates.len() {
        if i != winner
            && compare(i, winner).is_eq()
            && signature(g, root, carrier, allowed, path(&candidates[i]))
                != signature(g, root, carrier, allowed, path(&candidates[winner]))
        {
            return Err(NamingFailure::Unresolved {
                message:
                    "non-equivalent rooted carbon paths remain tied under implemented P-46 criteria"
                        .into(),
                rule_area: "P-46.1".into(),
                causes: vec![],
            });
        }
    }
    Ok(Some(candidates.swap_remove(winner)))
}

// P-46.1/P-12.4: source qualification checks the written atom mapping,
// not whether a generated string reproduces the source word. Interpretation
// has already constructed this real ordinary tree independently.
pub(super) fn source_path_qualified(
    g: &ChemicalGraphV1,
    root: &str,
    written: &[String],
    order: FreeValenceOrderV1,
) -> bool {
    let allowed = g.atoms.iter().map(|a| a.id.clone()).collect();
    let Ok(Some(selected)) = carbon_child_with_order(g, "__external__", root, &allowed, 0, order)
    else {
        return false;
    };
    let Structure::Hydrocarbyl { atoms, .. } = &selected.structure else {
        return false;
    };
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
    signature(g, root, "__external__", written) == signature(g, root, "__external__", atoms)
}

// P-46.0/P-29.2: construct all actual off-path components recursively.
fn carbon_child_on_path(
    g: &ChemicalGraphV1,
    carrier: &str,
    root: &str,
    allowed: &BTreeSet<String>,
    depth: usize,
    mut path: Vec<String>,
    order: FreeValenceOrderV1,
) -> Result<Option<Attachment>, NamingFailure> {
    let atom = |id: &str| g.atoms.iter().find(|a| a.id == id).unwrap();
    let carbons = path.iter().cloned().collect::<BTreeSet<_>>();
    let mut covered = carbons.clone();
    let mut branches = Vec::new();
    for carbon in &carbons {
        for (id, kind) in neighbors(g, carbon) {
            if carbons.contains(id) {
                continue;
            }
            if id == carrier {
                let actual = match kind {
                    BondKind::Single => Some(FreeValenceOrderV1::Single),
                    BondKind::Double => Some(FreeValenceOrderV1::Double),
                    BondKind::Triple => Some(FreeValenceOrderV1::Triple),
                    _ => None,
                };
                if carbon != root || actual != Some(order) {
                    return Ok(None);
                }
                continue;
            }
            // P-64.5.1/P-66.6.1.3/P-46: an actual internal ketone
            // or terminal CHO becomes oxo in this numbered carbon branch;
            // unreviewed other carbonyl classes decline.
            if kind == BondKind::Double && atom(id).atomic_number == 8 {
                let occurrence = crate::chemistry::FunctionalOccurrence::Carbonyl {
                    carbon: carbon.clone(),
                    oxygen: id.into(),
                };
                if !allowed.contains(id)
                    || !covered.insert(id.into())
                    || !matches!(
                        super::plan::classical_carbonyl_class(g, &occurrence),
                        Some("ketones" | "aldehydes")
                    )
                {
                    return Ok(None);
                }
                branches.push(Attachment {
                    parent_atom: carbon.clone(),
                    attachment_atom: id.into(),
                    structure: Structure::Oxo { oxygen: id.into() },
                });
                continue;
            }
            // P-29.3.2: another actual C=C/C#C cut can be a recursively
            // mapped carbon child. Heteroatom roles retain their single bonds.
            if (kind != BondKind::Single
                && !(atom(id).atomic_number == 6
                    && matches!(kind, BondKind::Double | BondKind::Triple)))
                || !allowed.contains(id)
                || !covered.insert(id.into())
            {
                return Ok(None);
            }
            let a = atom(id);
            let links = neighbors(g, id);
            let structure = match a.atomic_number {
                6 => {
                    let set = component(g, id, carbon, allowed);
                    if !set.is_disjoint(&carbons)
                        || set.iter().any(|n| n != id && covered.contains(n))
                    {
                        return Ok(None);
                    }
                    let Some(child) = carbon_child(g, carbon, id, &set, depth + 1)? else {
                        return Ok(None);
                    };
                    covered.extend(set);
                    child.structure
                }
                8 if links.len() == 1 && a.implicit_hydrogens == 1 => {
                    Structure::Hydroxy { oxygen: id.into() }
                }
                // P-57.4/P-63.2.2: preserve a complete child beyond a real
                // divalent carrier. Never cut a second parent connection.
                8|16|34|52 if a.implicit_hydrogens==0 => {
                    let Some(child)=super::plan::chalcogen_residue::attachment(g,carbon,id,allowed,depth+1)? else {return Ok(None);};
                    let Structure::ChalcogenEther {atoms,..}=&child.structure else {unreachable!()};
                    if atoms.iter().any(|n|covered.contains(n)) {return Ok(None);}
                    covered.extend(atoms.iter().cloned());
                    child.structure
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
            order,
            branches,
        },
    }))
}
