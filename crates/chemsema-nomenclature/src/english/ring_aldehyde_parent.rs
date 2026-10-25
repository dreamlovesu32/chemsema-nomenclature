//! P-44.1.1/.1.2.2/P-66.6.1: actual single carbon-ring parent candidates.
use super::*;

// P-22.1/P-66.6.1.1.3: one topology predicate is shared with the
// P66 compatibility consumer, so unrelated acyclic/heterocyclic/multiring
// domains never enter this new provider merely because they contain CHO.
fn carbon_cycle(
    g: &ChemicalGraphV1,
    carbons: &BTreeSet<String>,
) -> Option<(BTreeSet<String>, Vec<String>, ParentFamily)> {
    if g.bonds.len() != g.atoms.len() {
        return None;
    }
    let mut core = carbons.clone();
    loop {
        let leaves = core
            .iter()
            .filter(|id| {
                neighbors(g, id)
                    .iter()
                    .filter(|(n, _)| core.contains(*n))
                    .count()
                    < 2
            })
            .cloned()
            .collect::<Vec<_>>();
        if leaves.is_empty() {
            break;
        }
        for id in leaves {
            core.remove(&id);
        }
    }
    if !(3..=20).contains(&core.len())
        || core.iter().any(|id| {
            neighbors(g, id)
                .iter()
                .filter(|(n, _)| core.contains(*n))
                .count()
                != 2
        })
    {
        return None;
    }
    let first = core.iter().next().unwrap().clone();
    let mut path = vec![first.clone()];
    let mut previous = String::new();
    let mut current = first.clone();
    loop {
        let next = neighbors(g, &current)
            .into_iter()
            .filter(|(n, _)| core.contains(*n) && *n != previous)
            .map(|(n, _)| n.to_string())
            .min();
        let Some(next) = next else {
            return None;
        };
        if next == first {
            break;
        }
        if path.contains(&next) {
            return None;
        }
        path.push(next.clone());
        previous = current;
        current = next;
    }
    if path.len() != core.len() {
        return None;
    }
    let saturated = g
        .bonds
        .iter()
        .filter(|b| b.atoms.iter().all(|a| core.contains(a)))
        .all(|b| b.kind == BondKind::Single);
    let family = if saturated {
        ParentFamily::SaturatedCarbonRing
    } else if crate::chemistry::benzene_core_atoms(g)
        .ok()
        .flatten()
        .is_some_and(|atoms| atoms == core)
    {
        ParentFamily::BenzeneParent
    } else {
        return None;
    };
    Some((core, path, family))
}

pub(super) fn applicable(g: &ChemicalGraphV1) -> bool {
    if g.atoms.len() > 256
        || g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || g.atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
        || !g.free_valence_topology().is_ok_and(|f| f.sites.is_empty())
    {
        return false;
    }
    let carbons = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect();
    carbon_cycle(g, &carbons).is_some()
}

// P-44/P-66.6.1.1.3: strip pendant carbon trees to discover the real core.
// One ordinary saturated cycle or benzene is represented; no ring is inferred
// from atom storage and no closure bond is discarded to make an acyclic parent.
pub(super) fn plan(
    g: &ChemicalGraphV1,
    carbons: &BTreeSet<String>,
    groups: &[GroupAssignment],
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    if groups.is_empty()
        || groups
            .iter()
            .any(|x| x.role != GroupRole::PrincipalAldehyde)
        || g.bonds.len() != g.atoms.len()
    {
        return Ok(None);
    }
    let Some((core, path, family)) = carbon_cycle(g, carbons) else {
        return Ok(None);
    };
    let first = path[0].clone();
    let mut suffix = Vec::new();
    let mut consumed = core.clone();
    for group in groups {
        let FunctionalOccurrence::Carbonyl { carbon, oxygen } = &group.occurrence else {
            return Ok(None);
        };
        let attached = neighbors(g, carbon)
            .into_iter()
            .filter(|(id, _)| *id != oxygen)
            .collect::<Vec<_>>();
        if attached.len() != 1 {
            return Ok(None);
        }
        if core.contains(attached[0].0) {
            suffix.push(GroupAssignment {
                occurrence: group.occurrence.clone(),
                role: GroupRole::PrincipalAldehyde,
                parent_atom: attached[0].0.into(),
            });
            consumed.extend([carbon.clone(), oxygen.clone()]);
        }
    }
    if suffix.is_empty() {
        return Ok(None);
    }
    // P-44.1.1 precedes P-44.1.2.2: every acyclic parent must stay in
    // one pendant C component. Its full aldehyde count bounds all its paths.
    // A potentially senior unrepresented component blocks PIN, never loses
    // because the ring happened to be discovered first.
    let mut unseen = carbons.difference(&core).cloned().collect::<BTreeSet<_>>();
    while let Some(root) = unseen.iter().next().cloned() {
        let mut component = BTreeSet::new();
        let mut pending = vec![root];
        while let Some(id) = pending.pop() {
            if !component.insert(id.clone()) {
                continue;
            }
            unseen.remove(&id);
            pending.extend(
                neighbors(g, &id)
                    .into_iter()
                    .filter(|(n, _)| carbons.contains(*n) && !core.contains(*n))
                    .map(|(n, _)| n.into()),
            );
        }
        let count = groups
            .iter()
            .filter(|a| component.contains(&a.parent_atom))
            .count();
        if count > suffix.len() {
            return Err(NamingFailure::Unresolved {message:"an acyclic aldehyde candidate may have more principal occurrences than the represented ring parent".into(),rule_area:"P-44.1.1/P-44.1.2.2".into(),causes:vec![]});
        }
    }
    let all = g
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let excluded = consumed.difference(&core).cloned().collect::<BTreeSet<_>>();
    let ethers = chalcogen_residue::attachments(g, &first, &excluded,None)?.unwrap_or_default();
    let facts =
        functional_occurrences(g).map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut substituents = Vec::new();
    for parent in &path {
        for (root, kind) in neighbors(g, parent) {
            if consumed.contains(root) {
                continue;
            }
            let allowed = all.difference(&consumed).cloned().collect::<BTreeSet<_>>();
            let set = super::super::rooted_residue::component(g, root, parent, &allowed);
            if set.is_empty() {
                return Ok(None);
            }
            let atom = g.atoms.iter().find(|a| a.id == root).unwrap();
            let attachment = if atom.atomic_number == 6 && matches!(kind,BondKind::Single|BondKind::Double|BondKind::Triple) {
                super::super::rooted_residue::carbon_child(g, parent, root, &set, 0)?
            } else if let Some(a) = ethers
                .iter()
                .find(|a| a.parent_atom == *parent && a.attachment_atom == root)
            {
                Some(a.clone())
            } else {
                // P-41/P-63/P-64/P-62: roles come from actual occurrences.
                let structure=if kind==BondKind::Single && set.len()==1 && matches!(atom.atomic_number,9|17|35|53) {Some(SubstituentStructure::Halogen {atom:root.into(),atomic_number:atom.atomic_number})}
                    else if facts.iter().any(|f|matches!(f,FunctionalOccurrence::Hydroxy {carbon,oxygen} if carbon==parent&&oxygen==root)) {Some(SubstituentStructure::Hydroxy {oxygen:root.into()})}
                    else if facts.iter().any(|f|matches!(f,FunctionalOccurrence::Amino {nitrogen,attached_atom} if attached_atom==parent&&nitrogen==root)) {Some(SubstituentStructure::Amino {nitrogen:root.into()})}
                    else if kind==BondKind::Double&&atom.atomic_number==8&&facts.iter().any(|f|matches!(f,FunctionalOccurrence::Carbonyl {carbon,oxygen} if carbon==parent&&oxygen==root)) {Some(SubstituentStructure::Oxo {oxygen:root.into()})}
                    else {None};
                structure.map(|structure| SubstituentAttachment {
                    parent_atom: parent.clone(),
                    attachment_atom: root.into(),
                    structure,
                })
            };
            let Some(a) = attachment else {
                return Err(NamingFailure::Unresolved {
                    message:
                        "selected carbon-ring aldehyde parent has an unrepresented actual child"
                            .into(),
                    rule_area: "P-44/P-46/P-66.6.1".into(),
                    causes: vec![],
                });
            };
            // P-41: keep the direct characteristic occurrence and role
            // alongside its typed child, not only the eventual prefix text.
            let record = match &a.structure {
                SubstituentStructure::Hydroxy { oxygen } => Some((
                    FunctionalOccurrence::Hydroxy {
                        carbon: parent.clone(),
                        oxygen: oxygen.clone(),
                    },
                    GroupRole::HydroxyPrefix,
                )),
                SubstituentStructure::Amino { nitrogen } => Some((
                    FunctionalOccurrence::Amino {
                        attached_atom: parent.clone(),
                        nitrogen: nitrogen.clone(),
                    },
                    GroupRole::AminoPrefix,
                )),
                SubstituentStructure::Oxo { oxygen } => Some((
                    FunctionalOccurrence::Carbonyl {
                        carbon: parent.clone(),
                        oxygen: oxygen.clone(),
                    },
                    GroupRole::OxoPrefix,
                )),
                SubstituentStructure::Acyl { plan } => Some((
                    FunctionalOccurrence::Carbonyl {
                        carbon: plan.carbon().into(),
                        oxygen: plan.oxygen().into(),
                    },
                    GroupRole::AcylPrefix,
                )),
                _ => None,
            };
            if let Some((occurrence, role)) = record {
                suffix.push(GroupAssignment {
                    occurrence,
                    role,
                    parent_atom: parent.clone(),
                });
            }
            consumed.extend(set);
            substituents.push(a);
        }
    }
    if consumed != all {
        return Ok(None);
    }
    // P-14.1/P-66.6.0: this parent provider retains the enclosing
    // ordinary neutral domain; a malformed valence is not a naming success.
    for a in &g.atoms {
        let used = neighbors(g, &a.id)
            .iter()
            .map(|(_, k)| match k {
                BondKind::Single => 2,
                BondKind::Double => 4,
                BondKind::Triple => 6,
                BondKind::Aromatic => 3,
                _ => 100,
            })
            .sum::<usize>()
            + 2 * usize::from(a.implicit_hydrogens);
        let normal = match a.atomic_number {
            6 => 8,
            7 => 6,
            8 | 16 | 34 | 52 => 4,
            9 | 17 | 35 | 53 => 2,
            _ => return Ok(None),
        };
        if used != normal {
            return Err(NamingFailure::Unsupported {
                feature: format!(
                    "bonding-number profile at {} is outside the ordinary carbon-ring parent domain",
                    a.id
                ),
                rule_area: "P-14.1/P-66.6.1".into(),
            });
        }
    }
    let make = |path: Vec<String>| MappedNamePlan {
        graph: g.clone(),
        family,
        numbering: path
            .into_iter()
            .enumerate()
            .map(|(i, atom)| AtomLocant {
                atom,
                locant: Locant::Arabic(i + 1),
            })
            .collect(),
        groups: suffix.clone(),
        substituents: substituents.clone(),
        selection: SelectionState::Unique,
        parent_steps: vec![],
    };
    let mut candidates = Vec::new();
    for i in 0..path.len() {
        let mut p = path.clone();
        p.rotate_left(i);
        candidates.push(make(p.clone()));
        p[1..].reverse();
        candidates.push(make(p));
    }
    candidates.sort_by_key(MappedNamePlan::numbering_key);
    let mut selected = candidates.remove(0);
    let tied = candidates
        .iter()
        .filter(|p| p.numbering_key() == selected.numbering_key())
        .collect::<Vec<_>>();
    if tied.iter().any(|p| {
        !numbered_equivalent(
            &selected,
            p.numbering
                .iter()
                .map(|n| n.atom.clone())
                .collect::<Vec<_>>()
                .as_slice(),
        )
    }) {
        return Err(NamingFailure::Unresolved {
            message: "nonequivalent ring numberings remain tied".into(),
            rule_area: "P-14.4/P-45".into(),
            causes: vec![],
        });
    }
    if !tied.is_empty() {
        selected.selection = SelectionState::SymmetryEquivalent {
            candidates: tied.len() + 1,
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

// P-44/P-45: numbered physical ring plus every pendant atom proves
// equivalence. Strings are structural signatures, never generated names.
pub(super) fn numbered_equivalent(p: &MappedNamePlan, written: &[String]) -> bool {
    let selected = p
        .numbering
        .iter()
        .map(|n| n.atom.clone())
        .collect::<Vec<_>>();
    if selected.len() != written.len()
        || selected.iter().collect::<BTreeSet<_>>() != written.iter().collect::<BTreeSet<_>>()
    {
        return false;
    }
    let core = selected.iter().cloned().collect::<BTreeSet<_>>();
    fn branch(g: &ChemicalGraphV1, id: &str, from: &str, core: &BTreeSet<String>) -> String {
        let a = g.atoms.iter().find(|a| a.id == id).unwrap();
        let mut children = neighbors(g, id)
            .into_iter()
            .filter(|(n, _)| *n != from && !core.contains(*n))
            .map(|(n, k)| format!("{k:?}{}", branch(g, n, id, core)))
            .collect::<Vec<_>>();
        children.sort();
        format!(
            "{}:{}:{:?}:{}:{:?}:{children:?}",
            a.atomic_number, a.implicit_hydrogens, a.isotope, a.formal_charge, a.radical
        )
    }
    let signature = |path: &[String]| {
        path.iter()
            .enumerate()
            .map(|(i, id)| {
                let next = &path[(i + 1) % path.len()];
                let edge = neighbors(&p.graph, id)
                    .into_iter()
                    .find(|(n, _)| *n == next)
                    .map(|(_, k)| k);
                // P-22.1.2: the fully validated benzene cycle's aromatic and
                // alternate Kekule edges have one chemical parent identity. Original
                // graph bonds stay untouched; only this equivalence certificate uses it.
                let edge = if edge.is_some() && p.family == ParentFamily::BenzeneParent {
                    Some(BondKind::Aromatic)
                } else {
                    edge
                };
                (edge, branch(&p.graph, id, "", &core))
            })
            .collect::<Vec<_>>()
    };
    signature(&selected) == signature(written)
}

// P-66.6.1.1.3/.1.2.1: the selected mapped ring and original CHO
// occurrences reach text only here, after their actual child/numbering choice.
pub(super) fn render(p: &MappedNamePlan) -> Result<NamingResult, NamingFailure> {
    let mut locants = p
        .groups
        .iter()
        .filter(|g| g.role == GroupRole::PrincipalAldehyde)
        .map(|g| p.locant(&g.parent_atom))
        .collect::<Vec<_>>();
    locants.sort_unstable();
    let count = locants.len();
    let benzene = p.family == ParentFamily::BenzeneParent;
    let name = if benzene && count == 1 {
        "benzaldehyde".into()
    } else {
        let hydride = if benzene {
            "benzene".into()
        } else {
            format!("cyclo{}ane", ALKANE_ROOTS[p.numbering.len()])
        };
        let positions = if count == 1 && p.substituents.is_empty() {
            String::new()
        } else {
            format!(
                "-{}-",
                locants
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            )
        };
        let term = if count == 1 {
            String::new()
        } else {
            super::super::fundamentals::basic_numerical_term(count).map_err(|e| unsupported(&e))?
        };
        format!("{hydride}{positions}{term}carbaldehyde")
    };
    let mut trace = decision(
        "P-66.6.1",
        "constructed counted external aldehyde suffixes from actual ring-attached CHO atoms",
    );
    trace.source_section = if benzene && count == 1 {
        "P-66.6.1.2.1"
    } else {
        "P-66.6.1.1.3"
    }
    .into();
    let mut decisions = vec![
        trace,
        decision(
            "P-44.1.1",
            "bounded every pendant acyclic candidate's actual principal occurrence count before selecting the ring",
        ),
        decision(
            "P-44.1.2.2",
            "selected the ring over no-more-senior same-class carbon-chain candidates",
        ),
    ];
    if !p.substituents.is_empty() {
        decisions.push(decision("P-66.6.4","retained the actual aldehyde parent and expressed mapped subordinate groups by prefixes under class and numbering priority"));
    }
    let facts = functional_occurrences(&p.graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if facts
        .iter()
        .filter(|f| {
            matches!(f, FunctionalOccurrence::Carbonyl { .. })
                && classical_carbonyl_class(&p.graph, f) == Some("aldehydes")
        })
        .count()
        > count
    {
        let mut d = decision(
            "P-66.6.1",
            "kept an actual terminal CHO in the numbered carbon child and expressed its oxygen by oxo",
        );
        d.source_section = "P-66.6.1.3".into();
        decisions.push(d);
    }
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: vec![],
    })
}
