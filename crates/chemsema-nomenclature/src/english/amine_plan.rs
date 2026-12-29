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
    pub(crate) fn render_for(&self,kind:crate::NameKind)->Result<NamingResult,NamingFailure> {
        let mut result=self.render()?;
        if kind==crate::NameKind::Systematic
            && let Some(source)=super::functional_link::hydroxylamine_alternative(self)? {
            result.name=source;
            result.kind=crate::NameKind::Systematic;
        }
        Ok(result)
    }
    pub fn render(&self) -> Result<NamingResult, NamingFailure> {
        if let Some(issue)=self.n_substituents.iter().find_map(super::plan::substituent_preferred_issue) {return Err(issue);}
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
        // P-68.3.1.1.1.1/.3: the same oxygen operation applies to
        // amine parents; O-bound carbon never competes as an N-C parent.
        if self.n_substituents.iter().any(|c|matches!(c.structure,SubstituentStructure::Hydroxy {..}|SubstituentStructure::ChalcogenEther {atomic_number:8,..})) {
            result.decisions.push(crate::RuleDecision {
                rule_id:"en.iupac2013.p-62.4".into(),source_section:"P-62.4".into(),
                summary:"applied characteristic-class seniority to the original N-O site before selecting the N-bound amine parent".into(),
            });
            let oxy=self.n_substituents.iter().any(|c|matches!(c.structure,SubstituentStructure::ChalcogenEther {atomic_number:8,..}));
            result.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-68.3.1.1.1.mapped".into(),source_section:if oxy {"P-68.3.1.1.1.3"}else{"P-68.3.1.1.1.1"}.into(),summary:"retained actual N-O substitution while comparing only directly N-carbon-linked parent candidates".into()});
        }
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
    // P-68.3.1.1.1.1/.3/P-41: oxygen substitution decorates the
    // senior amine; it must neither become a carbon-parent candidate nor
    // erase an original senior function hidden within its complete child.
    if charge==0&&graph.bonds.iter().filter(|b|b.atoms.contains(&nitrogen.id)).any(|b|b.atoms.iter().any(|id|graph.atoms.iter().any(|a|&a.id==id&&a.atomic_number==8))) {
        let facts=crate::chemistry::functional_occurrences(graph).map_err(|message|NamingFailure::InvalidInput {message})?;
        let rank=super::preferred::p41_seniority_class_rank("amines").expect("amine class registered");
        if super::plan::principal_functional_class(graph,&facts).is_some_and(|c|super::preferred::p41_seniority_class_rank(c).is_some_and(|r|r<rank))||!super::acyl_class_plan::acyl_class_occurrences(graph)?.is_empty() {return Ok(None);}
        let all=graph.atoms.iter().map(|a|a.id.clone()).collect();
        let mut removed=std::collections::BTreeSet::new();let mut children=Vec::new();
        for b in graph.bonds.iter().filter(|b|b.atoms.contains(&nitrogen.id)) {
            let root=b.atoms.iter().find(|a|*a!=&nitrogen.id).unwrap();
            if !graph.atoms.iter().any(|a|&a.id==root&&a.atomic_number==8) {continue;}
            let ids=super::rooted_residue::component(graph,root,&nitrogen.id,&all);
            if ids.contains(&nitrogen.id)||!removed.is_disjoint(&ids) {return Ok(None);}
            let Some(child)=oxygen_n_child(graph,&nitrogen.id,root,&ids)? else{return Ok(None);};
            removed.extend(ids);children.push(child);
        }
        let mut reference=graph.clone();reference.atoms.retain(|a|!removed.contains(&a.id));reference.bonds.retain(|b|b.atoms.iter().all(|a|!removed.contains(a)));
        reference.components[0].atoms.retain(|a|!removed.contains(a));
        reference.atoms.iter_mut().find(|a|a.id==nitrogen.id).unwrap().implicit_hydrogens+=children.len() as u8;
        // P-44/P-45: these identical N-located oxygen units are common
        // to all remaining carbon candidates. Their removal changes no win;
        // restore the complete original units before final word realization.
        let Some(mut plan)=plan_amine_site(&reference,charge)? else{return Ok(None);};
        plan.graph=graph.clone();plan.n_substituents.extend(children);plan.render()?;return Ok(Some(plan));
    }
    let mut reference = graph.clone();
    let valence = if charge == 0 { 3 } else { 4 };
    // P-62.2.2/P-62.6.1: neutral N has three total bonds/H and N(+1)
    // has four. A zero-H site needs no fictitious removable hydron.
    // P-62.6.1/P-65.6.3.2.3: charge on the actual tetravalent
    // nitrogen establishes a suffix even in the presence of an ester.
    // Only admit oxygens accounted for by the reviewed ester operation.
    let mut ester_oxygens=std::collections::BTreeSet::new();
    if charge==1 && graph.atoms.iter().any(|a|a.atomic_number==8) {
        let facts=crate::chemistry::functional_occurrences(graph).map_err(|message|NamingFailure::InvalidInput{message})?;
        for f in facts {
            if let crate::chemistry::FunctionalOccurrence::Ester{oxo,oxygen,..}=f {
                ester_oxygens.extend([oxo,oxygen]);
            }
        }
    }
    if reference.atoms.iter().any(|a| {
        (!matches!(a.atomic_number, 6 | 7 | 9 | 17 | 35 | 53) && !ester_oxygens.contains(&a.id))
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
    let Some(plan) = primary_amine_parent(&reference, &nitrogen.id, charge==1)? else {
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
// Cut at actual N bonds. A reconnecting arm is not a separate parent.
pub(super) fn primary_references(g:&ChemicalGraphV1,nitrogen:&str)->Option<Vec<ChemicalGraphV1>> {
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
                return None;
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
        return None;
    }
    Some(residues)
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
    let Some(mut residues)=primary_references(g,nitrogen) else{return Ok(None)};
    let mut plans = Vec::new();
    let ionic = g.atoms.iter().any(|a| a.id == nitrogen && a.formal_charge == 1);
    for sub in &residues {
        plans.push(classified_n_residue(sub, nitrogen, ionic,true)?);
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
        let child={
            // P-29/P-46/P-62.2.2: every candidate, including a
            // decorated aromatic loser, retains its complete rooted R graph.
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
    // After P-62.2.2.2 all survivors are rings iff any ring was
    // eligible. Cite only the size criterion for the surviving domain.
    let size_rule=if plans.iter().any(ring_parent){"en.iupac2013.p-44.2.1.6"}else{"en.iupac2013.p44.3.2"};
    let seniority = [
        Criterion {
            rule_id: "en.iupac2013.p-62.2.2",
            compare: |a: &AmineParentCandidate<'_>, b: &AmineParentCandidate<'_>| {
                amine_parent_profile(a.plan).0.cmp(&amine_parent_profile(b.plan).0)
            },
        },
        Criterion {
            rule_id: size_rule,
            compare: |a,b| amine_parent_profile(a.plan).1.cmp(&amine_parent_profile(b.plan).1),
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
    ];
    let substitution:[Criterion<AmineParentCandidate<'_>>;3]=[
        // P-45.2.1-.3: all remaining N prefixes and actual carbon
        // prefixes participate together, with typed N/numeric locants.
        Criterion {rule_id:"en.iupac2013.p45.2.1",compare:|a,b|super::preferred::compare_p45_name_selection_profiles(&a.p45,&b.p45,super::preferred::P45NameSelectionCriterion::MaximumPrefixSubstituents)},
        Criterion {rule_id:"en.iupac2013.p45.2.2",compare:|a,b|super::preferred::compare_p45_name_selection_profiles(&a.p45,&b.p45,super::preferred::P45NameSelectionCriterion::LowerPrefixSubstituentLocants)},
        Criterion {rule_id:"en.iupac2013.p45.2.3",compare:|a,b|super::preferred::compare_p45_name_selection_profiles(&a.p45,&b.p45,super::preferred::P45NameSelectionCriterion::LowerPrefixSubstituentLocantsInCitationOrder)},
    ];
    // P-62/P-44 precede P-45. Do not require a rooted representation of
    // the winning parent as though it were its own N child. Only actual
    // later competitors need full C/N prefix profiles.
    let early = crate::rules::run_decision_program(&entries, &seniority)
        .map_err(|message| NamingFailure::Internal { message })?;
    let mut candidates=early.winners.iter().map(|c|c.index).collect::<Vec<_>>();
    let mut steps=early.steps;
    if candidates.len()>1 {
        let finalists=candidates.iter().map(|&index|Ok(AmineParentCandidate {
            index,plan:&plans[index],p45:amine_p45_profile(&plans[index],&all_children,index)?
        })).collect::<Result<Vec<_>,NamingFailure>>()?;
        let selected=crate::rules::run_decision_program(&finalists,&substitution)
            .map_err(|message|NamingFailure::Internal {message})?;
        candidates=selected.winners.iter().map(|c|c.index).collect();
        steps.extend(selected.steps);
    }
    let chosen = candidates[0];
    for &other in &candidates[1..] {
        let equivalent = if plans[chosen].parent_family() == ParentFamily::AnilineParent {
            // P-44/P-62.2.2: a remaining tie permits an internal
            // representative only when the complete N-rooted graphs agree.
            crate::chemistry::same_benzene_core_representation(&residues[chosen],&residues[other])
                .map_err(|message|NamingFailure::InvalidInput {message})?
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
fn primary_amine_parent(graph:&ChemicalGraphV1,nitrogen:&str,ionic:bool)->Result<Option<super::preferred::NameConstructionPlan>,NamingFailure> {
    if !(ionic&&graph.atoms.iter().any(|a|a.atomic_number==8)) && graph.atoms.iter().filter(|a|a.atomic_number==7).count()==1 {
        plan_organic_graph(graph)
    } else {plan_organic_graph_for_aminium_site(graph,nitrogen)}
}
// P-29.3.2.1/P-62.2.2/.3: the same endpoint-chain/ring residue
// classification serves a principal N and a subordinate amino attachment.
fn classified_n_residue(
    graph: &ChemicalGraphV1,
    nitrogen: &str,
    ionic:bool,
    parent_candidate:bool,
) -> Result<Option<MappedNamePlan>, NamingFailure> {
    use super::plan::{GroupRole, ParentFamily};
    Ok(primary_amine_parent(graph, nitrogen,ionic)?
        .and_then(|p| p.structure)
        .filter(|p| {
            if ionic && p.groups().iter().any(|a|a.role==GroupRole::EsterPrefix) {
                return matches!(p.parent_family(),ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)
                    &&p.groups()[0].role==GroupRole::PrincipalAmine
                    &&p.groups()[1..].iter().all(|a|a.role==GroupRole::EsterPrefix);
            }
            // P-62.2.2.2: only the mapped principal N competition
            // has a complete rooted cyclic child for each losing ring.
            (parent_candidate && !ionic && p.parent_family()==ParentFamily::SaturatedCarbonRing
                && p.groups().len()==1 && p.groups()[0].role==GroupRole::PrincipalAmine)
            || p.parent_family() == ParentFamily::AnilineParent
                || (matches!(
                    p.parent_family(),
                    ParentFamily::SaturatedCarbonChain | ParentFamily::UnsaturatedCarbonChain
                ) && p.groups().len() == 1
                    && p.groups()[0].role == GroupRole::PrincipalAmine
                    && p.substituents()
                        .iter()
                        .all(|s| matches!(s.structure, SubstituentStructure::Halogen { .. }|SubstituentStructure::Hydrocarbyl { .. }|SubstituentStructure::CarbonRing { .. }|SubstituentStructure::Phenyl {..})))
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
    amino_children(g, nitrogen, mother, false)
}

pub(super) fn ester_bridge_children(
    g: &ChemicalGraphV1,
    nitrogen: &str,
    mother: &str,
) -> Result<Option<(Vec<SubstituentAttachment>, std::collections::BTreeSet<String>)>, NamingFailure> {
    amino_children(g, nitrogen, mother, true)
}

fn amino_children(
    g: &ChemicalGraphV1,
    nitrogen: &str,
    mother: &str,
    allow_nitroso: bool,
) -> Result<Option<(Vec<SubstituentAttachment>, std::collections::BTreeSet<String>)>, NamingFailure> {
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
        if atoms.len()==1 && g.atoms.iter().any(|a|a.id==start&&crate::chemistry::terminal_n_silicon(g,a)) {
            children.push(SubstituentAttachment {
                parent_atom:nitrogen.into(),attachment_atom:start.clone(),
                structure:SubstituentStructure::Silyl {silicon:start},
            });
            continue;
        }
        if allow_nitroso && let Some(oxygen) = crate::chemistry::nitroso_oxygen(g, nitrogen, &start) {
            if atoms.len() != 2 || !atoms.contains(oxygen) {
                return Ok(None);
            }
            children.push(SubstituentAttachment {
                parent_atom: nitrogen.into(),
                attachment_atom: start.clone(),
                structure: SubstituentStructure::Nitroso {
                    nitrogen: start,
                    oxygen: oxygen.into(),
                },
            });
            continue;
        }
        // P-65.1.3.4/P-68.3.1.1.1: classify the actual oxygen
        // carrier before trying an N-carbon projection.
        if let Some(child)=oxygen_n_child(g,nitrogen,&start,&atoms)? {
            children.push(child);continue;
        }
        // P-66.1.1.4.3/P-66.1.2: a real N-C(=O) bond is an
        // acyl child. Never project its carbonyl away as an N-alkyl.
        if let Some(plan)=super::functional_acyl::plan_acyl_substituent(g,&start,&atoms)? {
            children.push(SubstituentAttachment {parent_atom:nitrogen.into(),attachment_atom:start.clone(),structure:SubstituentStructure::Acyl {plan:Box::new(plan)}});continue;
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
        let Some(plan) = classified_n_residue(&reference, nitrogen,false,false)? else {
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
    // P-62.2.2.2/.3/P-44/P-45: with two aromatic children, the same
    // actual amine comparison selects the anilino reference. The senior
    // mother's fixed N attachment cannot choose between its own two R groups.
    if children.iter().filter(|c|matches!(c.structure,SubstituentStructure::Phenyl {..}|SubstituentStructure::CarbonRing {aromatic:true,..})).count()>1 {
        let mut reference=g.clone();
        reference.atoms.retain(|a|accounted.contains(&a.id));
        reference.bonds.retain(|b|b.atoms.iter().all(|id|accounted.contains(id)));
        reference.components[0].atoms.retain(|id|accounted.contains(id));
        let n=reference.atoms.iter_mut().find(|a|a.id==nitrogen).unwrap();
        n.implicit_hydrogens=1;
        let Some((selected,_,_))=select_amine_residues(&reference,nitrogen)? else{return Err(unresolved("aromatic amino children lack a proved anilino reference"));};
        let index=children.iter().position(|c|selected.atoms.iter().any(|a|a.id==c.attachment_atom)).ok_or_else(||NamingFailure::Internal {message:"selected anilino reference lacks its original child".into()})?;
        children.swap(0,index);
    }
    Ok(Some((children, accounted)))
}

// P-62.2.2.2/.3/P-44/P-45: qualification of a supplied anilino
// reference is distinct from interpreting its full, valid molecular graph.
pub(super) fn anilino_reference_qualified(g:&ChemicalGraphV1,nitrogen:&str,ring:&std::collections::BTreeSet<String>)->Result<bool,NamingFailure> {
    let Some((selected,_,_))=select_amine_residues(g,nitrogen)? else{return Ok(false);};
    Ok(ring.iter().all(|id|selected.atoms.iter().any(|a|&a.id==id)))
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
    use crate::graph::{AtomV1,BondV1};
    // P-12.4/P-62/P-73: capacity follows actual existing N bonds.
    // A source-bound parent has one single bond; an isolated closed
    // azane precursor has none. Do not silently turn NH3 into NH2.
    let valence:usize=match charge {0=>3,1=>4,_=>return Err(NamingFailure::Internal {message:"unsupported amine-site AST charge".into()})};
    let bound=graph.bonds.iter().filter(|b|b.atoms.iter().any(|id|id==nitrogen)).try_fold(0usize,|sum,b| {
        Ok(sum+match b.kind {BondKind::Single=>1,BondKind::Double=>2,BondKind::Triple=>3,_=>return Err(NamingFailure::Unsupported {feature:"N-child source requires represented ordinary bonding".into(),rule_area:"P-12/P-62/P-73".into()})})
    })?;
    let available=valence.checked_sub(bound).ok_or_else(||NamingFailure::InvalidInput {message:"existing N bonds exceed its source valence".into()})?;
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
        // P-65.1.3.4/P-68.3.1.1.1: the typed source supplies a
        // genuine N-O bond. Oxygen is never silently contracted away.
        if matches!(child,Child::Nitroso) {
            let mut n=format!("nitroso-{nitrogen}-{branch}");
            while graph.atoms.iter().any(|a|a.id==n||a.id==format!("{n}-O")){n.push('_');}
            let o=format!("{n}-O");
            for (id,z) in [(&n,7),(&o,8)] {
                graph.atoms.push(AtomV1{id:id.clone(),atomic_number:z,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:0});
                if let Some(c)=graph.components.first_mut(){c.atoms.push(id.clone());}
            }
            for (a,b,kind) in [(nitrogen,&n,BondKind::Single),(n.as_str(),&o,BondKind::Double)] {
                let mut id=format!("nitroso-bond-{b}");
                while graph.bonds.iter().any(|x|x.id==id){id.push('_');}
                graph.bonds.push(BondV1{id,atoms:[a.into(),b.clone()],kind,dative_direction:None});
            }
            continue;
        }
        if matches!(child,Child::Hydroxy|Child::Silyl) {
            let (atomic_number,implicit_hydrogens,label)=if matches!(child,Child::Silyl){(14,3,"silicon")}else{(8,1,"oxygen")};
            let id=format!("amine-{nitrogen}-N-{label}-{branch}");
            graph.atoms.push(AtomV1 {id:id.clone(),atomic_number,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens});
            // P-12.4: the direct assembler may still be constructing
            // its one component; it installs final membership afterwards.
            if let Some(component)=graph.components.first_mut() {component.atoms.push(id.clone());}
            graph.bonds.push(BondV1 {id:format!("amine-{nitrogen}-N-link-{branch}"),atoms:[nitrogen.into(),id],kind:BondKind::Single,dative_direction:None});
            continue;
        }
        // P-29.2/P-62.2.2/.3/P-66.1.1.3.1.1: one real carbon AST
        // constructor preserves ring closures and every subordinate branch.
        use super::organic_parser::MononuclearSubstituentAst as Carbon;
        let (mut residue,mut root)=if let Child::Acyloxy {source}=child {
            if source.sites().len()!=1||!source.kinds().iter().all(|k|*k==super::functional_acyl::FunctionalAcylKind::Oxo) {
                return Err(NamingFailure::InvalidInput {message:"one N-O-acyl child needs one actual oxo acyl site".into()});
            }
            (source.graph().clone(),source.sites()[0].0.clone())
        }else if let Child::Acyl {acid}=child {
            super::plan::amido_prefix::acyl_graph(acid)?
        }else {
        let unit = match child {
            Child::Acyl {..}=>unreachable!("acyl handled by its typed constructor"),
            Child::Acyloxy {..}=>unreachable!("O-acyl handled by its typed constructor"),
            Child::Oxy {unit}=>unit.as_ref().clone(),
            Child::Nitroso|Child::Hydroxy|Child::Silyl=>unreachable!("heteroatom group constructed above"),
            Child::Located {..}=>return Err(NamingFailure::InvalidInput {message:"indexed N child must first be bound to its actual amide nitrogen".into()}),
            Child::Alkyl {carbons}=>Carbon::Hydrocarbyl {carbons:*carbons,attachment_locant:1,
                parent_multiple_bonds:vec![],order:FreeValenceOrderV1::Single,prefixes:vec![]},
            Child::Phenyl=>Carbon::Phenyl,
            Child::CarbonRing {carbons,aromatic,parent_multiple_bonds,prefixes}=>Carbon::CarbonRing {carbons:*carbons,aromatic:*aromatic,parent_multiple_bonds:parent_multiple_bonds.clone(),prefixes:prefixes.clone()},
            Child::Hydrocarbyl {carbons,attachment_locant,parent_multiple_bonds,prefixes}=>Carbon::Hydrocarbyl {
                carbons:*carbons,attachment_locant:*attachment_locant,parent_multiple_bonds:parent_multiple_bonds.clone(),
                order:FreeValenceOrderV1::Single,prefixes:prefixes.clone()},
        };
        super::organic_parser::carbon_child_ast_graph(&unit)?
        };
        if matches!(child,Child::Oxy {..}|Child::Acyloxy {..}) {
            let mut carrier=format!("oxygen-carrier-{}",residue.atoms.len());
            while residue.atoms.iter().any(|a|a.id==carrier) {carrier.push('o');}
            residue.atoms.push(AtomV1 {id:carrier.clone(),atomic_number:8,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:0});
            residue.components[0].atoms.push(carrier.clone());
            residue.bonds.push(BondV1 {id:format!("{carrier}-link"),atoms:[carrier.clone(),root],kind:BondKind::Single,dative_direction:None});root=carrier;
        }
        let rename=|id:&str|format!("amine-{nitrogen}-N-{branch}:{id}");
        for atom in &mut residue.atoms {atom.id=rename(&atom.id);}
        for bond in &mut residue.bonds {bond.id=rename(&bond.id);bond.atoms=[rename(&bond.atoms[0]),rename(&bond.atoms[1])];}
        if let Some(component)=graph.components.first_mut() {component.atoms.extend(residue.atoms.iter().map(|a|a.id.clone()));}
        graph.atoms.extend(residue.atoms);graph.bonds.extend(residue.bonds);
        graph.bonds.push(BondV1 {id:format!("amine-{nitrogen}-N-link-{branch}"),atoms:[nitrogen.into(),rename(&root)],kind:BondKind::Single,dative_direction:None});
    }
    Ok(())
}

// P-65.1.3.4/P-68.3.1.1.1: validate a complete actual N-OH/O-R
// cut component. Cyclic reconnection, peroxide or noncarbon second roots
// belong to distinct owners; neither missing atoms nor charge is repaired.
pub(crate) fn oxygen_n_child(g:&ChemicalGraphV1,nitrogen:&str,oxygen:&str,allowed:&std::collections::BTreeSet<String>)->Result<Option<SubstituentAttachment>,NamingFailure> {
    let Some(o)=g.atoms.iter().find(|a|a.id==oxygen&&a.atomic_number==8) else{return Ok(None);};
    if o.isotope.is_some()||o.formal_charge!=0||o.radical!=RadicalState::None {return Ok(None);}
    let links=g.bonds.iter().filter(|b|b.atoms.iter().any(|a|a==oxygen)).collect::<Vec<_>>();
    if links.iter().any(|b|b.kind!=BondKind::Single)||!links.iter().any(|b|b.atoms.iter().any(|a|a==nitrogen)) {return Ok(None);}
    if links.len()==1&&o.implicit_hydrogens==1&&allowed.len()==1 {
        return Ok(Some(SubstituentAttachment {parent_atom:nitrogen.into(),attachment_atom:oxygen.into(),structure:SubstituentStructure::Hydroxy {oxygen:oxygen.into()}}));
    }
    if links.len()!=2||o.implicit_hydrogens!=0 {return Ok(None);}
    let Some(root)=links.iter().flat_map(|b|b.atoms.iter()).find(|id|id.as_str()!=oxygen&&id.as_str()!=nitrogen) else{return Ok(None);};
    let atoms=allowed.iter().filter(|a|a.as_str()!=oxygen).cloned().collect::<std::collections::BTreeSet<_>>();
    let carbonyl=g.bonds.iter().filter(|b|b.atoms.contains(root)).any(|b|b.kind==BondKind::Double&&b.atoms.iter().any(|id|g.atoms.iter().any(|a|&a.id==id&&a.atomic_number==8)));
    let child=if carbonyl {
        // P-64.3/P-68.3.1.1.1.2/.5: this is a subordinate acyl
        // operation only under a genuinely senior whole-graph suffix.
        if !super::plan::has_senior_pseudoketone_suffix(g)? {return Ok(None);}
        let Some(plan)=super::functional_acyl::plan_acyl_substituent_with_status(g,root,&atoms)?else{return Ok(None);};
        SubstituentAttachment {parent_atom:oxygen.into(),attachment_atom:root.clone(),structure:SubstituentStructure::Acyl {plan:Box::new(plan)}}
    }else{let Some(child)=super::rooted_residue::carbon_child(g,oxygen,root,&atoms,0)? else{return Ok(None);};child};
    Ok(Some(SubstituentAttachment {parent_atom:nitrogen.into(),attachment_atom:oxygen.into(),structure:SubstituentStructure::ChalcogenEther {chalcogen:oxygen.into(),root:root.clone(),atoms:atoms.into_iter().collect(),atomic_number:8,child:Box::new(child)}}))
}

struct AmineParentCandidate<'a> {
    index: usize,
    plan: &'a MappedNamePlan,
    p45:super::preferred::P45NameSelectionProfile,
}
fn ring_parent(p:&MappedNamePlan)->bool{
    matches!(p.parent_family(),super::plan::ParentFamily::AnilineParent|super::plan::ParentFamily::SaturatedCarbonRing)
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
        u8::from(!ring_parent(p)),
        std::cmp::Reverse(p.numbering().len()),
        // A benzenoid parent has three double bonds in either
        // representation. No particular Kekule locants break a tie.
        std::cmp::Reverse(if p.parent_family()==super::plan::ParentFamily::AnilineParent{3}else{bonds.len()}),
        std::cmp::Reverse(if p.parent_family()==super::plan::ParentFamily::AnilineParent{3}else{doubles.len()}),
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
