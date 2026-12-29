//! P-29/P-62: actual rooted carbon children, independent of closed-molecule seniority.
use super::plan::{SubstituentAttachment as Attachment, SubstituentStructure as Structure};
use crate::graph::{BondKind, ChemicalGraphV1, FreeValenceOrderV1, RadicalState};
use crate::NamingFailure;
use std::collections::BTreeSet;

// P-65.1.2.2.3/P-66.5.1.1.4: a free-valence suffix is senior in
// a carbon child. Complete COOH/CN occurrences therefore remain prefixes,
// with their characteristic carbon outside the substituent hydride path.
fn terminal_prefixes(g:&ChemicalGraphV1)->Result<Vec<(String,BTreeSet<String>,Structure)>,NamingFailure> {
    let facts=crate::chemistry::functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let mut result=Vec::new();
    for f in facts {let value=match f {
        crate::chemistry::FunctionalOccurrence::Carboxyl {carbon,oxo,hydroxy}=>Some((carbon.clone(),BTreeSet::from([carbon.clone(),oxo.clone(),hydroxy.clone()]),Structure::Carboxy {carbon,oxo,hydroxy})),
        crate::chemistry::FunctionalOccurrence::Nitrile {carbon,nitrogen}=>Some((carbon.clone(),BTreeSet::from([carbon.clone(),nitrogen.clone()]),Structure::Cyano {carbon,nitrogen})),
        _=>None,
    };if let Some(value)=value {result.push(value);}}
    Ok(result)
}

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
    let child=mapped_carbon_child(g,carrier,root,allowed,depth)?;
    if let Some(issue)=child.as_ref().and_then(super::plan::substituent_preferred_issue) {return Err(issue);}
    Ok(child)
}

// A complete parent can carry its child's PIN issue to selection. Consumers
// without that capability must use the strict carbon_child boundary above.
pub(super) fn mapped_carbon_child(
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
    let Some(nitro)=super::p61_prefix::NitroSites::in_region(g,Some(allowed))? else{return Ok(None);};
    if allowed.is_empty()
        || !g.stereo.is_empty()
        || g.atoms
            .iter()
            .filter(|a| allowed.contains(&a.id))
            .any(|a| a.isotope.is_some() || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    super::plan::check_mapped_atom_budget(allowed.len())?;
    // P-46/P-12.4: bounded recursion is an implementation limit, not
    // a missing chemical parent or permission to discard a long child.
    if depth>16 {return Err(NamingFailure::ResourceLimit {resource:"mapped carbon child recursion depth".into(),limit:16,actual:depth,rule_area:"P-46 implementation budget".into()});}
    let atom = |id: &str| g.atoms.iter().find(|a| a.id == id).unwrap();
    if atom(root).atomic_number != 6 {
        return Ok(None);
    }
    // P-66.1.1.4.1.1 method2: a carbonyl attached directly outside
    // the parent is carbamoyl, retaining its original N and complete children.
    if order==FreeValenceOrderV1::Single&&let Some(structure)=super::plan::carbamoyl_prefix::exterior(g,root,allowed)? {
        return Ok(Some(Attachment {parent_atom:carrier.into(),attachment_atom:root.into(),structure}));
    }
    // P-46/P-65.6.3.2.3: directly exterior COOR is alkoxycarbonyl;
    // a carbonyl farther along a child path must remain eligible for its
    // actual longer parent with oxo/alkoxy, not be globally removed.
    if order==FreeValenceOrderV1::Single {
        for f in crate::chemistry::functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})? {
            if let crate::chemistry::FunctionalOccurrence::Ester {carbon,oxo,oxygen,organyl}=f&&carbon==root
                &&let Some((ids,structure))=super::plan::ester_prefix::alkoxycarbonyl(g,&carbon,&oxo,&oxygen,&organyl,allowed,depth)?
                &&ids==*allowed {return Ok(Some(Attachment {parent_atom:carrier.into(),attachment_atom:root.into(),structure}));}
        }
    }
    let terminals=terminal_prefixes(g)?;
    if let Some((_,ids,structure))=terminals.iter().find(|(id,_,_)|id==root) {
        if ids==allowed&&order==FreeValenceOrderV1::Single {
            return Ok(Some(Attachment {parent_atom:carrier.into(),attachment_atom:root.into(),structure:structure.clone()}));
        }
        return Ok(None);
    }
    // P-65.1.5.3: actual C(=Ch)-X-YH exterior acid derivative.
    if allowed.len()==4 && order==FreeValenceOrderV1::Single
        && g.atoms.iter().any(|a|a.id==carrier&&a.atomic_number==6)
        && let Some([d,p,t])=crate::chemistry::peroxy_chalcogens(g,root)
        && [d,p,t].iter().all(|a|allowed.contains(&a.id))
        && matches!((p.atomic_number,t.atomic_number),(8,16)|(16,8)) {
        return Ok(Some(Attachment{parent_atom:carrier.into(),attachment_atom:root.into(),
            structure:Structure::PeroxyAcyl{carbon:root.into(),double:d.id.clone(),proximal:p.id.clone(),distal:t.id.clone(),
                elements:[d.atomic_number,p.atomic_number,t.atomic_number]}}));
    }
    // P-65.1.5.1/P-65.2.1.6: the exterior atom is the free carbon,
    // not an HO or HS site. Require the entire localized component.
    if allowed.len()==3 && order==FreeValenceOrderV1::Single && g.atoms.iter().any(|a|a.id==carrier&&a.atomic_number==6)
        && let Some(pair)=crate::chemistry::terminal_chalcogens(g,root)
        && allowed.contains(&pair.single.id)&&allowed.contains(&pair.double.id)
        && (pair.single.atomic_number!=8||pair.double.atomic_number!=8) {
        return Ok(Some(Attachment{parent_atom:carrier.into(),attachment_atom:root.into(),
            structure:Structure::ChalcogenCarboxy{carbon:root.into(),double:pair.double.id.clone(),single:pair.single.id.clone(),
                double_z:pair.double.atomic_number,single_z:pair.single.atomic_number}}));
    }
    // P-64.5.1/P-65.1.7: root C=O is acyl, not a 1-oxoalkyl PIN.
    // Noncarbon carrier families retain their separately owned acyl operations.
    if neighbors(g, root)
        .iter()
        .any(|(id, k)| *k == BondKind::Double && matches!(atom(id).atomic_number,8|16|34|52))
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
        // P-100/P-103: the mapped parent carries this arm's scope
        // issue. Strict callers still reject it at carbon_child above.
        let Some(plan) = super::functional_acyl::plan_acyl_substituent_with_status(g, root, allowed)? else {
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
            if next != carrier && allowed.contains(next) && atom(next).atomic_number == 6
                && !terminals.iter().any(|(id,_,_)|id==next) {
                if !matches!(k, BondKind::Single | BondKind::Double | BondKind::Triple | BondKind::Aromatic) {
                    return Ok(None);
                }
                todo.push(next.into());
            }
        }
    }
    // P-29.2/P-57.1.5: the root either belongs to the physical ring,
    // or stays in its pendant tree with the complete ring as a child.
    if let Some(mut cycle)=crate::chemistry::simple_carbon_cycle(g,&carbons).map_err(|message|NamingFailure::InvalidInput{message})? {
        let core=cycle.iter().cloned().collect::<BTreeSet<_>>();
        let aromatic=super::plan::benzene_cycle(g,&core,&cycle[0]).is_some();
        let saturated=g.bonds.iter().filter(|b|b.atoms.iter().all(|id|core.contains(id))).all(|b|b.kind==BondKind::Single);
        if !aromatic&&!saturated {
            // P-32.1.2: one monocyclic ene path. Do not absorb mixed
            // aromatic encodings, cumulenes or triple bonds.
            let mut occupied=BTreeSet::new();
            for b in g.bonds.iter().filter(|b|b.atoms.iter().all(|id|core.contains(id))) {
                if b.kind==BondKind::Single {continue;}
                if b.kind!=BondKind::Double||b.atoms.iter().any(|id|!occupied.insert(id)) {return Ok(None);}
            }
        }
        if core.contains(root) {
            if order!=FreeValenceOrderV1::Single {return Ok(None);}
            let offset=cycle.iter().position(|id|id==root).unwrap();cycle.rotate_left(offset);
            return carbon_child_on_path(g,carrier,root,allowed,depth,cycle,order,Some(aromatic),&nitro);
        }
        let mut pendant=BTreeSet::new();let mut pending=vec![root.to_owned()];
        while let Some(id)=pending.pop() {if core.contains(&id)||!carbons.contains(&id)||!pendant.insert(id.clone()) {continue;}
            pending.extend(neighbors(g,&id).into_iter().map(|(n,_)|n.to_owned()));}
        carbons=pendant;
    }
    // P-46.1.2/.4: this neutral standard-valence carbon-tree family has
    // no skeletal heteroatom criterion. Compare length and actual multiple
    // bond counts before constructing the lower-priority prefix candidates.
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
                // Construct each undirected path once. Both numberings
                // are compared below, including the equivalence proof.
                && start <= &id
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
        let Some(candidate) = carbon_child_on_path(g, carrier, root, allowed, depth, path, order, None,&nitro)?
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
    // P-46/P-12: membership and numbered positions color the complete
    // real graph. Outside atoms cannot replace an unnumbered child atom.
    let colors=|path:&[String]|g.atoms.iter().map(|a|(a.id.clone(),path.iter().position(|n|n==&a.id).map_or(usize::from(allowed.contains(&a.id)),|i|i+2))).collect();
    fn path(a: &Attachment) -> &[String] {
        match &a.structure {
            Structure::Hydrocarbyl { atoms, .. } => atoms.as_slice(),
            _ => unreachable!(),
        }
    }
    for i in 0..candidates.len() {
        if i != winner
            && compare(i, winner).is_eq()
            && !g.is_isomorphic_to_with_atom_colors(g,&colors(path(&candidates[i])),&colors(path(&candidates[winner]))).map_err(|message|NamingFailure::InvalidInput{message})?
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
    let atoms=match &selected.structure {Structure::Hydrocarbyl {atoms,..}|Structure::CarbonRing {atoms,..}|Structure::Phenyl {atoms}=>atoms,_=>return false};
    // P-46/P-12: actual numbered source and selected parent maps,
    // with every side atom preserved by the exact graph certificate.
    numbered_graph_equivalent(g,written,atoms)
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
    cycle:Option<bool>,
    nitro:&super::p61_prefix::NitroSites,
) -> Result<Option<Attachment>, NamingFailure> {
    let atom = |id: &str| g.atoms.iter().find(|a| a.id == id).unwrap();
    let carbons = path.iter().cloned().collect::<BTreeSet<_>>();
    let mut covered = carbons.clone();
    let mut branches = Vec::new();
    if cycle==Some(true)&&!nitro.assign(&carbons,&mut covered,&mut branches) {return Ok(None);}
    // P-46/P-65.6.3.2.3: the rooted hydride parent retains an
    // incorporated ester carbon and both complete original oxygen roles.
    if path.len()>1 {
        for f in crate::chemistry::functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})? {
            let crate::chemistry::FunctionalOccurrence::Ester {carbon,oxo,oxygen,..}=f else{continue;};
            if !carbons.contains(&carbon) {continue;}
            let Some(arm)=super::plan::chalcogen_residue::mapped_attachment(g,&carbon,&oxygen,allowed,depth+1)? else{return Ok(None);};
            let Structure::ChalcogenEther {atoms,..}=&arm.structure else{unreachable!()};
            let mut ids=atoms.iter().cloned().collect::<BTreeSet<_>>();ids.extend([oxo.clone(),oxygen]);
            if !ids.is_subset(allowed)||!ids.is_disjoint(&covered) {return Ok(None);}
            covered.extend(ids);branches.extend([Attachment {parent_atom:carbon,attachment_atom:oxo.clone(),structure:Structure::Oxo {oxygen:oxo}},arm]);
        }
    }
    // P-66.1.1.4.1.1 method1: keep terminal amide carbon in this
    // selected multi-carbon child and bind its actual amino/oxo atoms.
    for site in super::plan::carbamoyl_prefix::sites(g,&carbons,allowed)? {
        if path.len()==1 {continue;}
        let hetero=site.atoms.iter().filter(|id|**id!=site.carbon).cloned().collect::<BTreeSet<_>>();
        if !hetero.is_disjoint(&covered) {return Ok(None);}
        covered.extend(hetero);branches.extend(super::plan::carbamoyl_prefix::amino_oxo(site));
    }
    let terminals=terminal_prefixes(g)?;
    for carbon in &carbons {
        for (id, kind) in neighbors(g, carbon) {
            if carbons.contains(id) {
                continue;
            }
            if branches.iter().any(|b|b.parent_atom==*carbon&&b.attachment_atom==id) {continue;}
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
            // P-65.1.2.2.3/P-66.5.1.1.4: bind the whole terminal
            // occurrence before recursively treating its carbon as a new path.
            if kind==BondKind::Single&&let Some((_,ids,structure))=terminals.iter().find(|(n,_,_)|n==id) {
                if !ids.is_subset(allowed)||!ids.is_disjoint(&covered){return Ok(None);}
                covered.extend(ids.iter().cloned());
                branches.push(Attachment {parent_atom:carbon.clone(),attachment_atom:id.into(),structure:structure.clone()});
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
                    let Some(child) = mapped_carbon_child(g, carbon, id, &set, depth + 1)? else {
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
                    let Some(child)=super::plan::chalcogen_residue::mapped_attachment(g,carbon,id,allowed,depth+1)? else {return Ok(None);};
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
                        .all(|(n, k)| *k == BondKind::Single && (atom(n).atomic_number == 6 || crate::chemistry::nitroso_oxygen(g,id,n).is_some())) =>
                {
                    let mut children = Vec::new();
                    for (child, _) in links.iter().filter(|(n, _)| *n != carbon) {
                        let set = component(g, child, id, allowed);
                        if !covered.is_disjoint(&set) {
                            return Ok(None);
                        }
                        // P-61.5.2: nitroso is a child on N in a
                        // substituent. Never lengthen the carbon chain.
                        if let Some(o)=crate::chemistry::nitroso_oxygen(g,id,child) {
                            let facts=crate::chemistry::functional_occurrences(g)
                                .map_err(|message|NamingFailure::InvalidInput{message})?;
                            if set.len()!=2 || !set.contains(o)
                                || super::plan::principal_functional_class(g,&facts)!=Some("esters")
                                || links.iter().filter(|(n,_)|atom(n).atomic_number==6).count()!=2 {
                                return Ok(None);
                            }
                            covered.extend(set);
                            children.push(Attachment {parent_atom:id.into(),attachment_atom:(*child).into(),
                                structure:Structure::Nitroso {nitrogen:(*child).into(),oxygen:o.into()}});
                            continue;
                        }
                        let Some(child) = mapped_carbon_child(g, id, child, &set, depth + 1)? else {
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
        // P-22.1.2/P-57.1.5: Kekule edges of phenyl are not ene locants.
        if cycle==Some(true) {return Vec::new();}
        // Include the closing edge when comparing the two orientations.
        // If the closing edge is a double bond the other direction starts at 1.
        let mut order=path.to_vec();
        if cycle.is_some(){order.push(path[0].clone());}
        order.windows(2)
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
        let prefixes = path_prefixes(path, &branches)?;
        Ok(super::plan::carbon_residue_numbering_key(
            root,
            &bonds(path),
            &prefixes,
        ))
    };
    let mut reverse=path.clone();
    if cycle.is_some() {reverse[1..].reverse();}else{reverse.reverse();}
    let direction=key(&reverse)?.cmp(&key(&path)?);
    if path!=reverse && direction.is_eq() {
        let mut reference=g.clone();
        if cycle==Some(true) {for bond in &mut reference.bonds {if bond.atoms.iter().all(|a|carbons.contains(a)) {bond.kind=BondKind::Aromatic;}}}
        let colors=|p:&[String]|reference.atoms.iter().map(|a|(
            a.id.clone(),p.iter().position(|n|n==&a.id).map_or(usize::from(allowed.contains(&a.id)),|i|i+2)
        )).collect();
        if !reference.is_isomorphic_to_with_atom_colors(&reference,&colors(&path),&colors(&reverse))
            .map_err(|message|NamingFailure::InvalidInput{message})? {
            return Err(NamingFailure::Unresolved {message:"non-equivalent numbered child directions remain tied".into(),rule_area:"P-29.2/P-46".into(),causes:vec![]});
        }
    }
    if direction.is_lt() {
        path = reverse;
    }
    let parent_multiple_bonds = bonds(&path);
    Ok(Some(Attachment {
        parent_atom: carrier.into(),
        attachment_atom: root.into(),
        structure: if cycle==Some(true)&&branches.is_empty() {Structure::Phenyl {atoms:path}}else if let Some(aromatic)=cycle {Structure::CarbonRing {atoms:path,aromatic,parent_multiple_bonds,branches}}else{Structure::Hydrocarbyl {
            atoms: path,
            parent_multiple_bonds,
            order,
            branches,
        }},
    }))
}

// P-29.2/P-57.1.5/P-16: cyclic prefixes keep free valence at1 and
// actual subordinate groups; unlimited substitution of phenyl is retained.
pub(super) fn ring_word(atoms:&[String],aromatic:bool,bonds:&[(usize,BondKind)],branches:&[Attachment])->Result<String,NamingFailure> {
    let unit=if aromatic {"phenyl".into()}else if bonds.is_empty(){format!("cyclo{}yl",super::plan::carbon_root(atoms.len())?)}else{
        let ene=bonds.iter().map(|(i,_)|*i).collect::<Vec<_>>();
        let stem=super::alkane::render_unsaturated_substituent_stem(atoms.len(),&ene,&[],1,"yl")
            .ok_or_else(||NamingFailure::Unsupported{feature:"cyclic ene stem".into(),rule_area:"P-32.1.2".into()})?;
        format!("cyclo{stem}")
    };
    if branches.is_empty(){return Ok(unit);}
    let prefixes=branches.iter().map(|b|{
        let word=super::plan::residue_branch_word(b)?;
        Ok(super::alkane::Substituent {locant:atoms.iter().position(|id|id==&b.parent_atom).unwrap()+1,
            complex:super::plan::residue_complex_with_word(b,&word),base_name:word.clone(),alphabet_key:word})
    }).collect::<Result<Vec<_>,NamingFailure>>()?;
    let groups=super::alkane::group_substituents(&prefixes);
    let words=prefixes.iter().filter(|p|p.complex).map(|p|p.base_name.clone()).collect::<BTreeSet<_>>();
    let simple=super::plan::simple_locanted_residue_words(branches)?;
    let text=super::plan::render_derived_residue_groups(&groups,&words,&simple).ok_or_else(||NamingFailure::Unsupported {feature:"cyclic child prefix multiplication".into(),rule_area:"P-16/P-57.1.5".into()})?;
    // P-14.3.4.5: replace the parent ring's actual H positions after
    // reserving the free valence; do not recursively recount introduced H.
    let uniform=groups.len()==1&&atoms.iter().enumerate().all(|(i,id)|branches.iter().filter(|b|&b.parent_atom==id).count()==if aromatic {usize::from(i!=0)}else{
        2-usize::from(i==0)-bonds.iter().filter(|(l,_)|*l==i||*l==i+1).count()
    });
    let text=if uniform {text.split_once('-').map_or(text.clone(),|(_,word)|word.to_owned())}else{text};
    Ok(format!("{text}{unit}"))
}

// P-22.1.2/P-14.4: actual benzene/Kekule encodings share one private
// comparison graph. Every atom/H/charge and all original output edges remain.
pub(super) fn numbered_graph_equivalent(g:&ChemicalGraphV1,left:&[String],right:&[String])->bool {
    if left.len()!=right.len(){return false;}
    let mut reference=g.clone();
    let mut cores=Vec::new();
    // A proved parent ring may coexist with another aromatic child. The
    // whole-molecule one-cycle fact must not reject that parent's certificate.
    for path in [left,right] {let core=path.iter().cloned().collect::<BTreeSet<_>>();
        if !path.is_empty()&&super::plan::benzene_cycle(g,&core,&path[0]).is_some() {cores.push(core);}}
    if let Ok(Some(core))=crate::chemistry::benzene_core_atoms(g) {cores.push(core);}
    for core in cores {for b in &mut reference.bonds {if b.atoms.iter().all(|id|core.contains(id)) {b.kind=BondKind::Aromatic;}}}
    let colors=|p:&[String]|p.iter().enumerate().map(|(i,n)|(n.clone(),i+1)).collect();
    reference.is_isomorphic_to_with_atom_colors(&reference,&colors(left),&colors(right)).unwrap_or(false)
}

// Share the actual branch citation order between residue numbering
// and competing alcohol parents under P-45.2.3.
pub(super) fn path_prefixes(
    path: &[String],
    branches: &[Attachment],
) -> Result<Vec<super::alkane::Substituent>, NamingFailure> {
    branches
        .iter()
        .map(|b| {
            let word = super::plan::residue_branch_word(b)?;
            Ok(super::alkane::Substituent {
                locant: path
                    .iter()
                    .position(|id| id == &b.parent_atom)
                    .ok_or_else(|| NamingFailure::Internal {
                        message: "residue branch outside numbered path".into(),
                    })?
                    + 1,
                base_name: word.clone(),
                alphabet_key: word,
                complex: false,
            })
        })
        .collect::<Result<Vec<_>, NamingFailure>>()
}
