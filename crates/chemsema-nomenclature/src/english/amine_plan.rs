//! Shared P-62.2.2 N-residue selection; original graph and private precursor stay distinct.
use super::plan::{
    MappedNamePlan, SubstituentAttachment, SubstituentStructure,
    plan_organic_graph_for_aminium_site, plan_organic_graph,
};
use crate::graph::{BondKind, ChemicalGraphV1, FreeValenceOrderV1, RadicalState};
use crate::{NamingFailure, NamingResult};
#[derive(Debug, Clone)]
pub struct MappedAminePlan {
    graph: ChemicalGraphV1,
    precursor: MappedNamePlan,
    nitrogen: String,
    n_substituents: Vec<SubstituentAttachment>,
    selection_steps: Vec<crate::rules::DecisionStep>,
}
impl MappedAminePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn parent(&self) -> &MappedNamePlan {
        &self.precursor
    }
    pub fn nitrogen(&self) -> &str {
        &self.nitrogen
    }
    pub fn nitrogen_children(&self) -> &[SubstituentAttachment] {
        &self.n_substituents
    }
    pub fn selection_steps(&self) -> &[crate::rules::DecisionStep] {
        &self.selection_steps
    }
    pub fn render(&self) -> Result<NamingResult, NamingFailure> {
        // P-62.2.2/P-73.1.2.1: the actual represented site selects suffix operation.
        let mut result = if self
            .graph
            .atoms
            .iter()
            .find(|a| a.id == self.nitrogen)
            .unwrap()
            .formal_charge
            == 0
        {
            self.precursor
                .render_amine_with_substituents(&self.nitrogen, &self.n_substituents)
        } else {
            self.precursor
                .render_aminium_with_substituents(&self.nitrogen, &self.n_substituents)
        }?;
        if !self.n_substituents.is_empty() {
            result.decisions.push(super::plan::decision("P-62.2.2","selected the actual senior N-bound carbon parent and retained every other residue as a mapped N child; identical unsubstituted residue ties are symmetry only"));
        }
        result
            .decisions
            .extend(selection_decisions(&self.selection_steps));
        Ok(result)
    }
    pub(crate) fn into_parts(
        self,
    ) -> (
        MappedNamePlan,
        String,
        Vec<SubstituentAttachment>,
        Vec<crate::rules::DecisionStep>,
    ) {
        (
            self.precursor,
            self.nitrogen,
            self.n_substituents,
            self.selection_steps,
        )
    }
}
pub fn plan_neutral_amine_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<MappedAminePlan>, NamingFailure> {
    // P-62.2.2: this monoamine family cannot select one of several neutral N sites.
    if graph.atoms.iter().filter(|a| a.atomic_number == 7).count() != 1 {
        return Ok(None);
    }
    crate::engine::validate_public_graph_semantics(graph)?;
    plan_amine_site(graph, 0)
}
pub(crate) fn plan_amine_site(
    graph: &ChemicalGraphV1,
    charge: i16,
) -> Result<Option<MappedAminePlan>, NamingFailure> {
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph
            .atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    let sites = graph
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7 && a.formal_charge == charge)
        .collect::<Vec<_>>();
    let [nitrogen] = sites.as_slice() else {
        return Ok(None);
    };
    let mut reference = graph.clone();
    let valence = if charge == 0 { 3 } else { 4 };
    // P-62.2.2/P-62.6.1: neutral N has three total bonds/H and N(+1)
    // has four. A zero-H site needs no fictitious removable hydron.
    if reference.atoms.iter().any(|a| {
        !matches!(a.atomic_number, 6 | 7 | 9 | 17 | 35 | 53)
            || (a.id != nitrogen.id && a.formal_charge != 0)
    }) {
        return Ok(None);
    }
    let bonds = reference
        .bonds
        .iter()
        .filter(|b| b.atoms.contains(&nitrogen.id))
        .collect::<Vec<_>>();
    if bonds.is_empty()
        || bonds.len() > valence
        || nitrogen.implicit_hydrogens as usize + bonds.len() != valence
        || bonds.iter().any(|b| {
            b.kind != BondKind::Single
                || !b.atoms.iter().any(|id| {
                    id != &nitrogen.id
                        && reference
                            .atoms
                            .iter()
                            .any(|a| &a.id == id && a.atomic_number == 6)
                })
        })
    {
        return Ok(None);
    }
    let mut n_substituents = Vec::new();
    let mut selection_steps = Vec::new();
    if bonds.len() > 1 {
        let Some((parent, children, steps)) = select_amine_residues(&reference, &nitrogen.id)?
        else {
            return Ok(None);
        };
        reference = parent;
        n_substituents = children;
        selection_steps = steps;
    }
    let site = reference
        .atoms
        .iter_mut()
        .find(|a| a.id == nitrogen.id)
        .unwrap();
    // P-62.6.1: formal primary-amine reference after removal of the mapped
    // N-substituent residues (or a hydron for a primary cation). This is not
    // actual deprotonation of a zero-H quaternary nitrogen; input stays intact.
    site.formal_charge = 0;
    site.implicit_hydrogens = 2;
    let Some(plan) = primary_amine_parent(&reference, &nitrogen.id)? else {
        return Ok(None);
    };
    let precursor = plan.structure.unwrap();
    // P-12.4: after an owning mapped precursor exists, do not erase its failure.
    let selected = MappedAminePlan {
        graph: graph.clone(),
        precursor,
        nitrogen: nitrogen.id.clone(),
        n_substituents,
        selection_steps,
    };
    selected.render()?;
    Ok(Some(selected))
}
// P-62.2.2/P-44.3.2: classify every actual N-separated residue before
// selection. Detachable halo atoms remain in the reference and typed children.
fn select_amine_residues(
    g: &ChemicalGraphV1,
    nitrogen: &str,
) -> Result<
    Option<(
        ChemicalGraphV1,
        Vec<SubstituentAttachment>,
        Vec<crate::rules::DecisionStep>,
    )>,
    NamingFailure,
> {
    use super::plan::ParentFamily;
    use std::collections::BTreeSet;
    let starts = g
        .bonds
        .iter()
        .filter(|b| b.atoms.iter().any(|a| a == nitrogen))
        .map(|b| {
            b.atoms
                .iter()
                .find(|a| a.as_str() != nitrogen)
                .unwrap()
                .clone()
        })
        .collect::<Vec<_>>();
    let mut seen = BTreeSet::new();
    let mut residues = Vec::new();
    for start in starts {
        let mut todo = vec![start];
        let mut atoms = BTreeSet::new();
        while let Some(id) = todo.pop() {
            if !atoms.insert(id.clone()) {
                continue;
            }
            if !seen.insert(id.clone()) {
                return Ok(None);
            }
            for b in g.bonds.iter().filter(|b| b.atoms.contains(&id)) {
                for other in &b.atoms {
                    if other != &id && other != nitrogen && !atoms.contains(other) {
                        todo.push(other.clone());
                    }
                }
            }
        }
        atoms.insert(nitrogen.to_owned());
        let mut sub = g.clone();
        sub.atoms.retain(|a| atoms.contains(&a.id));
        sub.bonds
            .retain(|b| b.atoms.iter().all(|a| atoms.contains(a)));
        sub.components[0].atoms.retain(|a| atoms.contains(a));
        let n = sub.atoms.iter_mut().find(|a| a.id == nitrogen).unwrap();
        n.formal_charge = 0;
        n.implicit_hydrogens = 2;
        residues.push(sub);
    }
    if seen.len() + 1 != g.atoms.len() {
        return Ok(None);
    }
    let mut plans = Vec::new();
    for sub in &residues {
        plans.push(classified_n_residue(sub, nitrogen)?);
    }
    if plans.iter().all(Option::is_none) {
        return Ok(None);
    }
    if plans.iter().any(Option::is_none) {
        return Err(unresolved(
            "unclassified N residue cannot silently lose to a recognized parent",
        ));
    }
    let plans = plans.into_iter().map(Option::unwrap).collect::<Vec<_>>();
    // P-29/P-46/P-62: build every complete R unit from its actual root,
    // independently of which primary-amine reference eventually wins.
    let mut all_children=Vec::new();
    for (i,p) in plans.iter().enumerate() {
        let root=p.groups()[0].parent_atom.clone();
        let child=if p.parent_family()==ParentFamily::AnilineParent {
            // P-29/P-46/P-62: the selected aromatic parent can retain its
            // own prefixes, but a losing modified aryl R needs a complete
            // child representation. Keep absence explicit, never bare-Phenyl it.
            if !p.substituents().is_empty() || p.groups().len()!=1 {None}
            else {Some(SubstituentAttachment {parent_atom:nitrogen.into(),attachment_atom:root,structure:SubstituentStructure::Phenyl {atoms:p.numbering().iter().map(|a|a.atom.clone()).collect()}})}
        } else {
            let allowed=residues[i].atoms.iter().filter(|a|a.id!=nitrogen).map(|a|a.id.clone()).collect();
            let Some(child)=super::rooted_residue::carbon_child(g,nitrogen,&root,&allowed,0)? else {return Err(unresolved("classified amine residue has no complete rooted carbon-child plan"));};
            Some(child)
        };
        all_children.push(child);
    }
    // P-62.2.2.2/P-44: the existing common comparison program
    // preserves all equal survivors and records actual criterion effects.
    let entries = plans
        .iter()
        .enumerate()
        .map(|(index, plan)| AmineParentCandidate { index, plan, p45:super::preferred::P45NameSelectionProfile {name:String::new(),prefix_substituents:vec![]} })
        .collect::<Vec<_>>();
    use crate::rules::DecisionCriterion as Criterion;
    let criteria = [
        Criterion {
            rule_id: "en.iupac2013.p-62.2.2",
            compare: |a: &AmineParentCandidate<'_>, b: &AmineParentCandidate<'_>| {
                amine_parent_profile(a.plan)
                    .0
                    .cmp(&amine_parent_profile(b.plan).0)
            },
        },
        Criterion {
            rule_id: "en.iupac2013.p44.3.2",
            compare: |a, b| {
                amine_parent_profile(a.plan)
                    .1
                    .cmp(&amine_parent_profile(b.plan).1)
            },
        },
        Criterion {
            rule_id: "en.iupac2013.p44.4.1.1",
            compare: |a, b| {
                amine_parent_profile(a.plan)
                    .2
                    .cmp(&amine_parent_profile(b.plan).2)
            },
        },
        Criterion {
            rule_id: "en.iupac2013.p44.4.1.2",
            compare: |a, b| {
                amine_parent_profile(a.plan)
                    .3
                    .cmp(&amine_parent_profile(b.plan).3)
            },
        },
        Criterion {
            rule_id: "en.iupac2013.p-44.4.1.8",
            compare: |a, b| {
                amine_parent_profile(a.plan)
                    .4
                    .cmp(&amine_parent_profile(b.plan).4)
            },
        },
        Criterion {
            rule_id: "en.iupac2013.p-44.4.1.10",
            compare: |a, b| {
                amine_parent_profile(a.plan)
                    .5
                    .cmp(&amine_parent_profile(b.plan).5)
            },
        },
        Criterion {
            rule_id: "en.iupac2013.p14.4",
            compare: |a, b| {
                amine_parent_profile(a.plan)
                    .6
                    .cmp(&amine_parent_profile(b.plan).6)
            },
        },
        // P-45.2.1-.3: all remaining N prefixes and actual carbon
        // prefixes participate together, with typed N/numeric locants.
        Criterion {rule_id:"en.iupac2013.p45.2.1",compare:|a,b|super::preferred::compare_p45_name_selection_profiles(&a.p45,&b.p45,super::preferred::P45NameSelectionCriterion::MaximumPrefixSubstituents)},
        Criterion {rule_id:"en.iupac2013.p45.2.2",compare:|a,b|super::preferred::compare_p45_name_selection_profiles(&a.p45,&b.p45,super::preferred::P45NameSelectionCriterion::LowerPrefixSubstituentLocants)},
        Criterion {rule_id:"en.iupac2013.p45.2.3",compare:|a,b|super::preferred::compare_p45_name_selection_profiles(&a.p45,&b.p45,super::preferred::P45NameSelectionCriterion::LowerPrefixSubstituentLocantsInCitationOrder)},
    ];
    // P-62/P-44 precede P-45. Do not require a rooted representation of
    // the winning parent as though it were its own N child. Only actual
    // later competitors need full C/N prefix profiles.
    let early = crate::rules::run_decision_program(&entries, &criteria[..7])
        .map_err(|message| NamingFailure::Internal { message })?;
    let mut candidates=early.winners.iter().map(|c|c.index).collect::<Vec<_>>();
    let mut steps=early.steps;
    if candidates.len()>1 {
        let finalists=candidates.iter().map(|&index|Ok(AmineParentCandidate {
            index,plan:&plans[index],p45:amine_p45_profile(&plans[index],&all_children,index)?
        })).collect::<Result<Vec<_>,NamingFailure>>()?;
        let selected=crate::rules::run_decision_program(&finalists,&criteria[7..])
            .map_err(|message|NamingFailure::Internal {message})?;
        candidates=selected.winners.iter().map(|c|c.index).collect();
        steps.extend(selected.steps);
    }
    let chosen = candidates[0];
    for &other in &candidates[1..] {
        let equivalent = if plans[chosen].parent_family() == ParentFamily::AnilineParent {
            // P-62.2.2/P-44: only bare phenyl symmetry has a complete child
            // representation here; decorated ring competition remains open.
            plans[chosen].substituents().is_empty()
                && plans[other].substituents().is_empty()
                && plans[chosen].groups().len() == 1
                && plans[other].groups().len() == 1
        } else {
            residues[chosen]
                .is_isomorphic_to(&residues[other])
                .map_err(|message| NamingFailure::InvalidInput { message })?
        };
        if !equivalent {
            return Err(unresolved(
                "remaining unequal amine parents require further applicable comparison criteria",
            ));
        }
    }
    let children=all_children.into_iter().enumerate().filter_map(|(i,c)|(i!=chosen).then_some(c))
        .map(|c|c.ok_or_else(||unresolved("losing aromatic N residue requires a complete rooted aryl child")))
        .collect::<Result<Vec<_>,_>>()?;
    Ok(Some((residues.remove(chosen), children, steps)))
}

// P-62.2.2/P-73.1.2: a unique neutral NH2 carrier is a real primary
// reference; the ordinary functional carbon-tree parent is shared with ions.
fn primary_amine_parent(graph:&ChemicalGraphV1,nitrogen:&str)->Result<Option<super::preferred::NameConstructionPlan>,NamingFailure> {
    if graph.atoms.iter().filter(|a|a.atomic_number==7).count()==1 {
        plan_organic_graph(graph)
    } else {plan_organic_graph_for_aminium_site(graph,nitrogen)}
}
// P-29.3.2.1/P-62.2.2/.3: the same endpoint-chain/ring residue
// classification serves a principal N and a subordinate amino attachment.
fn classified_n_residue(
    graph: &ChemicalGraphV1,
    nitrogen: &str,
) -> Result<Option<MappedNamePlan>, NamingFailure> {
    use super::plan::{GroupRole, ParentFamily};
    Ok(primary_amine_parent(graph, nitrogen)?
        .and_then(|p| p.structure)
        .filter(|p| {
            p.parent_family() == ParentFamily::AnilineParent
                || (matches!(
                    p.parent_family(),
                    ParentFamily::SaturatedCarbonChain | ParentFamily::UnsaturatedCarbonChain
                ) && p.groups().len() == 1
                    && p.groups()[0].role == GroupRole::PrincipalAmine
                    && p.substituents()
                        .iter()
                        .all(|s| matches!(s.structure, SubstituentStructure::Halogen { .. }|SubstituentStructure::Hydrocarbyl { .. })))
        }))
}

// P-41/P-62.2.3: the senior characteristic group fixes the mother;
// it must not compete with its own N children by amine-parent seniority.
pub(crate) fn subordinate_amino_children(
    g: &ChemicalGraphV1,
    nitrogen: &str,
    mother: &str,
) -> Result<
    Option<(
        Vec<SubstituentAttachment>,
        std::collections::BTreeSet<String>,
    )>,
    NamingFailure,
> {
    use super::plan::ParentFamily;
    use std::collections::BTreeSet;
    let starts = g
        .bonds
        .iter()
        .filter(|b| b.atoms.iter().any(|a| a == nitrogen))
        .filter_map(|b| {
            b.atoms
                .iter()
                .find(|a| a.as_str() != nitrogen && a.as_str() != mother)
                .cloned()
        })
        .collect::<Vec<_>>();
    let mut accounted = BTreeSet::from([nitrogen.to_owned()]);
    let mut children = Vec::new();
    for start in starts {
        let mut atoms = BTreeSet::new();
        let mut todo = vec![start.clone()];
        while let Some(id) = todo.pop() {
            // P-62.2.3: no cyclic reconnection or repeated residue may be cut
            // into independent substituents by dropping its other attachment.
            if id == mother {
                return Ok(None);
            }
            if !atoms.insert(id.clone()) {
                continue;
            }
            if !accounted.insert(id.clone()) {
                return Ok(None);
            }
            for b in g.bonds.iter().filter(|b| b.atoms.contains(&id)) {
                for other in &b.atoms {
                    if other != &id && other != nitrogen {
                        todo.push(other.clone());
                    }
                }
            }
        }
        // P-29/P-62.2.3: classify an actual rooted child before any
        // closed-molecule principal group could displace its attachment.
        if let Some(child) = super::rooted_residue::carbon_child(g, nitrogen, &start, &atoms, 0)? {
            children.push(child);
            continue;
        }
        atoms.insert(nitrogen.into());
        let mut reference = g.clone();
        reference.atoms.retain(|a| atoms.contains(&a.id));
        reference
            .bonds
            .retain(|b| b.atoms.iter().all(|id| atoms.contains(id)));
        reference.components[0]
            .atoms
            .retain(|id| atoms.contains(id));
        reference
            .atoms
            .iter_mut()
            .find(|a| a.id == nitrogen)
            .unwrap()
            .implicit_hydrogens = 2;
        let Some(plan) = classified_n_residue(&reference, nitrogen)? else {
            return Ok(None);
        };
        let atoms = plan
            .numbering()
            .iter()
            .map(|a| a.atom.clone())
            .collect::<Vec<_>>();
        let structure = if plan.parent_family() == ParentFamily::AnilineParent {
            // P-62.2.3/P-62.2.1.1: bare anilino is represented here;
            // ring-substituted children need their own mapped prefix nodes.
            if !plan.substituents().is_empty() || plan.groups().len() != 1 {
                return Ok(None);
            }
            SubstituentStructure::Phenyl {
                atoms: atoms.clone(),
            }
        } else {
            SubstituentStructure::Hydrocarbyl {
                atoms: atoms.clone(),
                parent_multiple_bonds: plan.parent_multiple_bonds(),
                order: FreeValenceOrderV1::Single,
                branches: plan.substituents().to_vec(),
            }
        };
        children.push(SubstituentAttachment {
            parent_atom: nitrogen.into(),
            attachment_atom: plan.groups()[0].parent_atom.clone(),
            structure,
        });
    }
    Ok(Some((children, accounted)))
}

fn unresolved(message: &str) -> NamingFailure {
    NamingFailure::Unresolved {
        message: message.into(),
        rule_area: "P-44/P-62.2.2 amine parent and residue comparison".into(),
        causes: vec![],
    }
}

// P-62.2.2/P-62.6.1/P-73.1.2.1: construct each actual N-C child from
// its typed source AST; neutral and ionic valence/H remain distinct.
pub(crate) fn append_n_children(
    graph: &mut ChemicalGraphV1,
    nitrogen: &str,
    children: &[super::ionic_plan::AmineNSubstituentAst],
    charge: i16,
) -> Result<(), NamingFailure> {
    use super::ionic_plan::AmineNSubstituentAst as Child;
    use crate::graph::{AtomV1, BondV1};
    let available = if charge == 0 {
        2
    } else if charge == 1 {
        3
    } else {
        return Err(NamingFailure::Internal {
            message: "unsupported amine-site AST charge".into(),
        });
    };
    if children.len() > available {
        return Err(NamingFailure::InvalidInput {
            message: "N-child count exceeds its actual valence".into(),
        });
    }
    let atom = graph
        .atoms
        .iter_mut()
        .find(|a| a.id == nitrogen)
        .ok_or_else(|| NamingFailure::Internal {
            message: "N-child AST lacks its actual nitrogen".into(),
        })?;
    atom.formal_charge = charge;
    atom.implicit_hydrogens = (available - children.len()) as u8;
    for (branch, child) in children.iter().enumerate() {
        if let Child::Hydrocarbyl {
            carbons,
            attachment_locant,
            parent_multiple_bonds,
            prefixes,
        } = child
        {
            // P-29.3.2.1/P-62.2.2: reuse the actual endpoint carbon
            // interpreter, preserving every detachable-prefix atom and bond.
            let (mut residue, root) = super::organic_parser::carbon_residue_graph_at(
                *carbons,
                *attachment_locant,
                FreeValenceOrderV1::Single,
                parent_multiple_bonds,
                prefixes,
            )?;
            let rename = |id: &str| format!("amine-{nitrogen}-N-{branch}:{id}");
            for atom in &mut residue.atoms {
                atom.id = rename(&atom.id);
            }
            for bond in &mut residue.bonds {
                bond.id = rename(&bond.id);
                bond.atoms = [rename(&bond.atoms[0]), rename(&bond.atoms[1])];
            }
            if let Some(component) = graph.components.first_mut() {
                component
                    .atoms
                    .extend(residue.atoms.iter().map(|a| a.id.clone()));
            }
            graph.atoms.extend(residue.atoms);
            graph.bonds.extend(residue.bonds);
            graph.bonds.push(BondV1 {
                id: format!("amine-{nitrogen}-N-link-{branch}"),
                atoms: [nitrogen.into(), rename(&root)],
                kind: BondKind::Single,
                dative_direction: None,
            });
            continue;
        }
        let (count, phenyl) = match child {
            Child::Alkyl { carbons } if (1..=20).contains(carbons) => (*carbons, false),
            Child::Phenyl => (6, true),
            _ => {
                return Err(NamingFailure::InvalidInput {
                    message: "N-child size outside actual residue grammar".into(),
                });
            }
        };
        let ids = (0..count)
            .map(|i| format!("amine-{nitrogen}-N-{branch}-{i}"))
            .collect::<Vec<_>>();
        for (i, id) in ids.iter().enumerate() {
            graph.atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: if phenyl {
                    u8::from(i != 0)
                } else if i + 1 == count {
                    3
                } else {
                    2
                },
            });
            if let Some(component) = graph.components.first_mut() {
                component.atoms.push(id.clone());
            }
            if i > 0 {
                graph.bonds.push(BondV1 {
                    id: format!("amine-{nitrogen}-N-child-{branch}-{i}"),
                    atoms: [ids[i - 1].clone(), id.clone()],
                    kind: if phenyl {
                        BondKind::Aromatic
                    } else {
                        BondKind::Single
                    },
                    dative_direction: None,
                });
            }
        }
        graph.bonds.push(BondV1 {
            id: format!("amine-{nitrogen}-N-link-{branch}"),
            atoms: [nitrogen.into(), ids[0].clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        if phenyl {
            graph.bonds.push(BondV1 {
                id: format!("amine-{nitrogen}-N-cycle-{branch}"),
                atoms: [ids[count - 1].clone(), ids[0].clone()],
                kind: BondKind::Aromatic,
                dative_direction: None,
            });
        }
    }
    Ok(())
}

struct AmineParentCandidate<'a> {
    index: usize,
    plan: &'a MappedNamePlan,
    p45:super::preferred::P45NameSelectionProfile,
}
// P-62.2.2.2/P-44.3.2/P-44.4.1(a,b,h,j)/P-14.4(e):
// c-g/k-l are equal by this carbon-only standard-valence, no-isotope/stereo
// domain. Unknown subsequent distinctions remain unresolved, not lexical.
fn amine_parent_profile(
    p: &MappedNamePlan,
) -> (
    u8,
    std::cmp::Reverse<usize>,
    std::cmp::Reverse<usize>,
    std::cmp::Reverse<usize>,
    usize,
    Vec<usize>,
    Vec<usize>,
) {
    let bonds = p.parent_multiple_bonds();
    let mut all = bonds.iter().map(|(l, _)| *l).collect::<Vec<_>>();
    all.sort_unstable();
    let mut doubles = bonds
        .iter()
        .filter_map(|(l, k)| (*k == BondKind::Double).then_some(*l))
        .collect::<Vec<_>>();
    doubles.sort_unstable();
    let suffix = p
        .numbering()
        .iter()
        .position(|n| n.atom == p.groups()[0].parent_atom)
        .unwrap()
        + 1;
    (
        u8::from(p.parent_family() != super::plan::ParentFamily::AnilineParent),
        std::cmp::Reverse(p.numbering().len()),
        std::cmp::Reverse(bonds.len()),
        std::cmp::Reverse(doubles.len()),
        suffix,
        all,
        doubles,
    )
}
// Source decisions are derived from the actual shared program survivors,
// including ionic consumers of the same precursor, rather than invented wins.
pub(super) fn selection_decisions(
    steps: &[crate::rules::DecisionStep],
) -> Vec<crate::RuleDecision> {
    steps.iter().map(|step| {
  let record=crate::rules::rule_record(step.rule_id).expect("comparison program validated its rule IDs");
  crate::RuleDecision {rule_id:step.rule_id.into(),source_section:if step.rule_id=="en.iupac2013.p-62.2.2" {"P-62.2.2.2".into()}else{record.source_section.into()},summary:format!("compared actual N-bound parent candidates by this applicable criterion: {} survivors before, {} after",step.survivors_before,step.survivors_after)}
 }).collect()
}

// P-45.2/P-14.3.5/P-14.5: compare real typed prefix occurrences, not
// complete rendered names. Internal R-group words supply citation order;
// outer multipliers never change that word or collapse occurrence counts.
fn amine_p45_profile(plan:&MappedNamePlan,children:&[Option<SubstituentAttachment>],parent:usize)->Result<super::preferred::P45NameSelectionProfile,NamingFailure> {
 use super::preferred::{P45NameSelectionProfile,P45PrefixSubstituent,compare_iupac_alphanumerical_names};
 use super::fundamentals::Locant;
 let prefix=|name:String,locant:Locant|P45PrefixSubstituent {name,locant,citation_index:0,directly_attached_bonding_number:None,isotopic_units:vec![],stereodescriptors:vec![],hydro_or_dehydro:false};
 let mut prefixes=Vec::new();
 for child in plan.substituents() {
  let Some(locant)=plan.numbering().iter().find(|a|a.atom==child.parent_atom).map(|a|a.locant.clone()) else {return Err(NamingFailure::Internal {message:"amine C-prefix lies outside its selected parent numbering".into()});};
  prefixes.push(prefix(super::plan::residue_branch_word(child)?,locant));
 }
 for (i,child) in children.iter().enumerate() {if i!=parent {
  let child=child.as_ref().ok_or_else(||unresolved("modified aromatic N residue needs its complete child for P45 competition"))?;
  let word=if matches!(child.structure,SubstituentStructure::Phenyl {..}) {"phenyl".into()}else{super::plan::residue_branch_word(child)?};
  prefixes.push(prefix(word,Locant::ItalicElement("N".into())));
 }}
 prefixes.sort_by(|a,b|compare_iupac_alphanumerical_names(&a.name,&b.name));
 let mut rank=0;let mut previous:Option<String>=None;
 for p in &mut prefixes {
  if previous.as_ref().is_some_and(|name|!compare_iupac_alphanumerical_names(name,&p.name).is_eq()) {rank+=1;}
  p.citation_index=rank;previous=Some(p.name.clone());
 }
 Ok(P45NameSelectionProfile {name:String::new(),prefix_substituents:prefixes})
}
