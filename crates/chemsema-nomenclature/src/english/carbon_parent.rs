//! P-44/P-45 functional carbon-tree candidates consumed by the organic plan.
use super::*;
use crate::graph::IndexedGraph;
use crate::rules::{DecisionCriterion, run_decision_program};
use std::cmp::Reverse;
use std::collections::HashSet;

// P-44.3/P-44.4: this ordinary acyclic carbon domain has no skeletal
// heteroatoms, indicated H, fusion atoms, isotope, stereo or lambda competition.
// OH/NH2/ketone occurrences outside a maximum-count carbon path remain
// complete functional carbon children. Incorporated acid/amide/nitrile
// endpoints retain their separate all-site eligibility obligations.
pub(super) fn plan(g:&ChemicalGraphV1,carbons:&BTreeSet<String>,groups:&[GroupAssignment],ionic_oxygen:Option<&str>)->Result<Option<NameConstructionPlan>,NamingFailure> {
    plan_in_prefix_context(g,carbons,groups,ionic_oxygen,None)
}
// P-29/P-44/P-65.6: the same carbon-tree candidate generator can
// select an attachment reference without changing whole-molecule seniority.
pub(super) fn plan_prefix_reference(g:&ChemicalGraphV1,carbons:&BTreeSet<String>,groups:&[GroupAssignment],scope:&FunctionalPrefixScope)->Result<Option<NameConstructionPlan>,NamingFailure> {
    plan_in_prefix_context(g,carbons,groups,None,Some(scope))
}
fn plan_in_prefix_context(
    g: &ChemicalGraphV1,
    carbons: &BTreeSet<String>,
    groups: &[GroupAssignment],
    ionic_oxygen:Option<&str>,
    scope:Option<&FunctionalPrefixScope>,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    if carbons.len()<3 || g.bonds.len() + 1 != g.atoms.len() {
        return Ok(None);
    }
    let principals = groups
        .iter()
        .filter(|a| a.role.is_principal())
        .collect::<Vec<_>>();
    if principals.is_empty() || principals.len() > 2 && principals.iter().any(|a|!matches!(a.role,GroupRole::PrincipalKetone|GroupRole::PrincipalAlcohol|GroupRole::PrincipalAmine)) {
        return Ok(None);
    }
    let allows_off_path_groups=principals.iter().all(|a|matches!(a.role,GroupRole::PrincipalKetone|GroupRole::PrincipalAlcohol|GroupRole::PrincipalAmine));
    let index = IndexedGraph::from_chemical_graph(g)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let component = index
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| carbons.contains(&a.id).then_some(i))
        .collect::<HashSet<_>>();
    let Some(root) = index
        .atoms
        .iter()
        .position(|a| a.id == principals[0].parent_atom)
    else {
        return Ok(None);
    };
    let mut reached = HashSet::new();
    let mut pending = vec![root];
    while let Some(node) = pending.pop() {
        if !reached.insert(node) {
            continue;
        }
        pending.extend(
            index.adjacency[node]
                .iter()
                .copied()
                .filter(|n| component.contains(n)),
        );
    }
    if reached != component
        || component
            .iter()
            .map(|i| {
                index.adjacency[*i]
                    .iter()
                    .filter(|n| component.contains(n))
                    .count()
            })
            .sum::<usize>()
            != 2 * (component.len() - 1)
    {
        return Ok(None);
    }
    let has_multiple = g.bonds.iter().any(|b| {
        carbons.contains(&b.atoms[0]) && carbons.contains(&b.atoms[1]) && b.kind != BondKind::Single
    });
    // P-31/P-63/P-65: preserve the existing reviewed unsaturation joins;
    // P-65.1.2.1 now joins incorporated acid endpoints; ester/alcohol
    // operations remain separately bounded. P-65.6.3.3.1 now consumes the
    // same actual incorporated acid parent for a monovalent O-bound ester.
    if has_multiple
        && principals.iter().any(|a| {
            !matches!(
                a.role,
                GroupRole::PrincipalAcid | GroupRole::PrincipalEster | GroupRole::PrincipalKetone | GroupRole::PrincipalAldehyde | GroupRole::PrincipalAmide | GroupRole::PrincipalNitrile | GroupRole::PrincipalAmine | GroupRole::PrincipalAlcohol
            )
        })
    {
        return Ok(None);
    }
    // P-44.1.1: a maximum-count parent may omit the first stored
    // principal. Enumerate the union containing any actual ketone occurrence.
    let roots=if allows_off_path_groups {principals.iter().map(|a|
        index.atoms.iter().position(|atom|atom.id==a.parent_atom).unwrap()).collect::<std::collections::BTreeSet<_>>().into_iter().collect::<Vec<_>>()}else{vec![root]};
    let mut distinct=std::collections::BTreeSet::new();
    for start in roots {distinct.extend(super::super::alkane::paths_containing(start,&component,&index.adjacency));}
    let paths=distinct.into_iter().map(|p|p.into_iter().map(|i|index.atoms[i].id.clone()).collect::<Vec<_>>())
        .filter(|p|if allows_off_path_groups {principals.iter().any(|a|p.contains(&a.parent_atom))}else {
            principals.iter().all(|a|p.contains(&a.parent_atom)
                && (!matches!(a.role,GroupRole::PrincipalAldehyde|GroupRole::PrincipalAcid|GroupRole::PrincipalEster|GroupRole::PrincipalAmide|GroupRole::PrincipalNitrile)
                    || p.first()==Some(&a.parent_atom)||p.last()==Some(&a.parent_atom)))
        }).collect::<Vec<_>>();
    if let Some(scope)=scope {select_paths_for_prefix_reference(g,paths,groups,scope)}else{select_paths(g,paths,groups,ionic_oxygen)}
}

// P-44.3: enumerate within the actual connected pendant component.
pub(super) fn pendant_paths(root:usize,allowed:&HashSet<usize>,adjacency:&[Vec<usize>])->Vec<Vec<usize>> {
    let mut component=HashSet::new();let mut pending=vec![root];
    while let Some(id)=pending.pop() {if !allowed.contains(&id)||!component.insert(id) {continue;}
        pending.extend(adjacency[id].iter().copied());}
    super::super::alkane::paths_containing(root,&component,adjacency)
}

// P-44.1/P-52.2.8/P-45: shared actual candidate comparison, before words.
pub(super) fn select_paths(g:&ChemicalGraphV1,paths:Vec<Vec<String>>,groups:&[GroupAssignment],ionic_oxygen:Option<&str>)
    ->Result<Option<NameConstructionPlan>,NamingFailure> {
    select_paths_in_domain(g,paths,groups,ionic_oxygen,None)
}
// P-41/P-44/P-45: role assignment may separate true N-linked acid
// components; their paths still share the complete existing comparison program.
pub(super) fn select_paths_in_domain(g:&ChemicalGraphV1,paths:Vec<Vec<String>>,groups:&[GroupAssignment],ionic_oxygen:Option<&str>,domain:Option<&cross_n_acid::AcidRoleDomain>)
    ->Result<Option<NameConstructionPlan>,NamingFailure> {
    select_paths_in_context(g,paths,groups,ionic_oxygen,domain.map_or(ParentSelectionContext::CompleteMolecule,ParentSelectionContext::CrossNAcids))
}
pub(super) fn select_paths_for_prefix_reference(g:&ChemicalGraphV1,paths:Vec<Vec<String>>,groups:&[GroupAssignment],scope:&FunctionalPrefixScope)->Result<Option<NameConstructionPlan>,NamingFailure> {
    select_paths_in_context(g,paths,groups,None,ParentSelectionContext::FunctionalPrefix(scope))
}
#[derive(Clone,Copy)]
enum ParentSelectionContext<'a> {CompleteMolecule,CrossNAcids(&'a cross_n_acid::AcidRoleDomain),FunctionalPrefix(&'a FunctionalPrefixScope)}
// P-44.4.1.8/.10/P-14.4: parent-only numbering facts must be
// compared before constructing subordinate words. In this carbon domain,
// physical ring traversals and the two chain directions supply all allowed
// numbering maps; no child name or whole-molecule naming is consulted.
fn parent_locant_key(g:&ChemicalGraphV1,path:&[String],groups:&[GroupAssignment])->(Vec<usize>,Vec<usize>,Vec<usize>) {
    let cyclic=path.len()>=3&&neighbors(g,&path[0]).iter().any(|(id,_)|*id==path[path.len()-1]);
    let mut maps=Vec::new();
    for reversed in [false,true] {
        let mut order=path.to_vec();if reversed {order.reverse();}
        for offset in 0..if cyclic {order.len()}else{1} {
            let p=order.iter().cycle().skip(offset).take(order.len()).cloned().collect::<Vec<_>>();
            let assignments=if super::terminal_suffix_parent::role(groups).is_some() {
                super::terminal_suffix_parent::projection(g,&p,groups).unwrap_or_default()
            }else{groups.iter().filter(|a|a.role.is_principal()&&p.contains(&a.parent_atom)).cloned().collect()};
            let mut suffix=assignments.iter().map(|a|p.iter().position(|id|id==&a.parent_atom).unwrap()+1).collect::<Vec<_>>();suffix.sort_unstable();
            // P-31.1/P-22: the admitted cycles are saturated or retained
            // benzene, whose alternating representation is not an ene suffix.
            let bonds=if cyclic {Vec::new()}else{p.windows(2).enumerate().filter_map(|(i,pair)|neighbors(g,&pair[0]).into_iter().find(|(id,_)|*id==pair[1]).filter(|(_,k)|matches!(k,BondKind::Double|BondKind::Triple)).map(|(_,k)|(i+1,k))).collect::<Vec<_>>()};
            maps.push((suffix,bonds.iter().map(|(i,_)|*i).collect(),bonds.iter().filter(|(_,k)|*k==BondKind::Double).map(|(i,_)|*i).collect()));
        }
    }
    maps.into_iter().min().unwrap()
}
// P-44/P-52.2.8: one chemical parent-profile decision shared by
// full substitutive construction and multiplicative-parent eligibility.
// Keep every tied actual mapping; no name or storage-order discriminator.
pub(super) fn profiled_paths(g:&ChemicalGraphV1,paths:Vec<Vec<String>>,groups:&[GroupAssignment])
    ->Result<(Vec<Vec<String>>,Vec<crate::rules::DecisionStep>),NamingFailure> {
    let principals=groups.iter().filter(|a|a.role.is_principal()).collect::<Vec<_>>();
    if paths.is_empty() {
        return Ok((Vec::new(),Vec::new()));
    }
    // P-44.3.2/P-44.4.1.1/.2: lower criteria cannot rescue a shorter
    // or less unsaturated eligible parent in this carbon-only domain.
    let rank = |p: &Vec<String>| {
        let mut bonds = p
            .windows(2)
            .map(|pair| {
                neighbors(g, &pair[0])
                    .into_iter()
                    .find(|(n, _)| *n == pair[1])
                    .unwrap()
                    .1
            })
            .collect::<Vec<_>>();
        let cyclic=p.len()>=3&&neighbors(g,&p[0]).iter().any(|(id,_)|*id==p[p.len()-1]);
        if cyclic {bonds.push(neighbors(g,&p[p.len()-1]).into_iter().find(|(id,_)|*id==p[0]).unwrap().1);}
        // P-44.4.1.1/.2: a certified mancude benzene parent has
        // three noncumulative double bonds, in either aromatic or Kekule
        // encoding. Count the ring closure too; storage traversal is not
        // the chemical unsaturation criterion.
        let (multiple,doubles)=if cyclic&&benzene_cycle(g,&p.iter().cloned().collect(),&p[0]).is_some(){(3,3)}else{
            (bonds.iter().filter(|k|matches!(k,BondKind::Double|BondKind::Triple)).count(),bonds.iter().filter(|k|**k==BondKind::Double).count())
        };
        (
            if !groups.is_empty()&&groups.iter().all(|g|g.role==GroupRole::PrincipalAldehyde) {
                super::aldehyde_parent::projection(g,p,groups).map_or(0,|(_,a)|a.len())
            }else if super::terminal_suffix_parent::role(groups).is_some() {
                super::terminal_suffix_parent::projection(g,p,groups).map_or(0,|a|a.len())
            }else{principals.iter().filter(|a|p.contains(&a.parent_atom)).count()},
            p.len(),
            multiple,
            doubles,
        )
    };
    struct PathCandidate {
        path: Vec<String>,
        rank: (usize, usize, usize, usize),
        cyclic: bool,
        locants:(Vec<usize>,Vec<usize>,Vec<usize>),
    }
    let profiled = paths
        .into_iter()
        .map(|path| PathCandidate {
            rank: rank(&path),
            locants:parent_locant_key(g,&path,groups),
            cyclic: path.len()>=3 && neighbors(g,&path[0]).iter().any(|(id,_)|*id==path[path.len()-1]),
            path,
        })
        .collect::<Vec<_>>();
    let parent_criteria: [DecisionCriterion<PathCandidate>; 8] = [
        DecisionCriterion {rule_id:"en.iupac2013.p-44.1.1",compare:|a,b|Reverse(a.rank.0).cmp(&Reverse(b.rank.0))},
        // P-52.2.8: equal-class/equal-suffix-count ring precedes a chain.
        DecisionCriterion {rule_id:"en.iupac2013.p-52.2.8",compare:|a,b|Reverse(a.cyclic).cmp(&Reverse(b.cyclic))},
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.3.2",
            compare: |a, b| Reverse(a.rank.1).cmp(&Reverse(b.rank.1)),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.4.1.1",
            compare: |a, b| Reverse(a.rank.2).cmp(&Reverse(b.rank.2)),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p44.4.1.2",
            compare: |a, b| Reverse(a.rank.3).cmp(&Reverse(b.rank.3)),
        },
        DecisionCriterion {rule_id:"en.iupac2013.p-44.4.1.8",compare:|a,b|a.locants.0.cmp(&b.locants.0)},
        DecisionCriterion {rule_id:"en.iupac2013.p-44.4.1.10",compare:|a,b|a.locants.1.cmp(&b.locants.1)},
        DecisionCriterion {rule_id:"en.iupac2013.p14.4",compare:|a,b|a.locants.2.cmp(&b.locants.2)},
    ];
    let parent_outcome = run_decision_program(&profiled, &parent_criteria)
        .map_err(|message| NamingFailure::Internal { message })?;
    let paths = parent_outcome
        .winners
        .iter()
        .map(|p| p.path.clone())
        .collect::<Vec<_>>();
    Ok((paths,parent_outcome.steps))
}
// P-44.4.1.8/.10/P-14.4: mapped suffix and unsaturation locants
// belong to parent seniority, before P-45.1 multiplication or P-45.2
// substituent criteria. The same candidate construction serves both owners.
fn mapped_senior_plans(g:&ChemicalGraphV1,paths:Vec<Vec<String>>,groups:&[GroupAssignment],ionic_oxygen:Option<&str>,context:ParentSelectionContext<'_>)
    ->Result<(Vec<MappedNamePlan>,Vec<crate::rules::DecisionStep>),NamingFailure> {
    let (paths,mut steps)=profiled_paths(g,paths,groups)?;
    if paths.is_empty(){return Ok((Vec::new(),steps));}
    let mut plans = Vec::new();
    for path in paths {
        let Some(candidate) =
            // P-72/P-44: the designated suffix site is part of every
            // candidate, not a fresh neutral-parent choice inside each path.
            plan_organic_graph_on_path(g, ionic_oxygen, None, Some(&path),match context {
                ParentSelectionContext::CompleteMolecule=>ParentRoleContext::CompleteMolecule,
                ParentSelectionContext::CrossNAcids(d)=>ParentRoleContext::CrossNAcidComponent(d.component_for(&path).ok_or_else(||NamingFailure::Internal {message:"cross-N candidate escaped its certified acid component".into()})?),
                ParentSelectionContext::FunctionalPrefix(scope)=>ParentRoleContext::FunctionalPrefix(scope),
            })?.and_then(|p| p.structure)
        else {
            // P-12/P-44/P-45: an unrepresented possible winner blocks PIN.
            return Err(NamingFailure::Unresolved {message:"a senior functional carbon-parent candidate has an unsupported mapped side component".into(),rule_area:"P-44/P-45 parent composition".into(),causes:vec![]});
        };
        plans.push(candidate);
    }
    let criteria: [DecisionCriterion<MappedNamePlan>; 3] = [
        DecisionCriterion {
            rule_id: "en.iupac2013.p-44.4.1.8",
            compare: |a, b| a.numbering_key().0.cmp(&b.numbering_key().0),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p-44.4.1.10",
            compare: |a, b| a.numbering_key().1.cmp(&b.numbering_key().1),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p14.4",
            compare: |a, b| a.numbering_key().2.cmp(&b.numbering_key().2),
        },
    ];
    let outcome=run_decision_program(&plans,&criteria).map_err(|message|NamingFailure::Internal {message})?;
    let winners=outcome.winners.iter().map(|p|(*p).clone()).collect();steps.extend(outcome.steps);
    Ok((winners,steps))
}
pub(super) fn senior_acid_paths(g:&ChemicalGraphV1,paths:Vec<Vec<String>>,groups:&[GroupAssignment])
    ->Result<Vec<Vec<String>>,NamingFailure> {
    Ok(profiled_paths(g,paths,groups)?.0)
}
fn select_paths_in_context(g:&ChemicalGraphV1,paths:Vec<Vec<String>>,groups:&[GroupAssignment],ionic_oxygen:Option<&str>,context:ParentSelectionContext<'_>)->Result<Option<NameConstructionPlan>,NamingFailure> {
    let (plans,mut steps)=mapped_senior_plans(g,paths,groups,ionic_oxygen,context)?;
    if plans.is_empty(){return Ok(None);}
    let criteria: [DecisionCriterion<MappedNamePlan>; 3] = [
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.1",
            compare: |a, b| Reverse(a.prefixes().len()).cmp(&Reverse(b.prefixes().len())),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.2",
            compare: |a, b| a.numbering_key().3.cmp(&b.numbering_key().3),
        },
        DecisionCriterion {
            rule_id: "en.iupac2013.p45.2.3",
            compare: |a, b| a.numbering_key().4.cmp(&b.numbering_key().4),
        },
    ];
    let outcome = run_decision_program(&plans, &criteria)
        .map_err(|message| NamingFailure::Internal { message })?;
    let mut finalists=outcome.winners.iter().map(|p|(*p).clone()).collect::<Vec<_>>();
    // P-12.1/P-44/P-45: a different occurrence of the same P44-senior
    // parent can express a General name even when P45 prefix locants prefer
    // another mother. Keep only locally optimal numbered maps for each
    // actual parent; never admit a reversed/nonminimal numbering as General.
    let mut general_maps=if matches!(context,ParentSelectionContext::CrossNAcids(_))&&p45_5_simple_domain(g) {
        fn atoms(p:&MappedNamePlan)->BTreeSet<&str> {p.numbering.iter().map(|n|n.atom.as_str()).collect()}
        fn sites(p:&MappedNamePlan)->BTreeSet<&str> {p.groups.iter().filter(|g|g.role.is_principal()).map(|g|g.parent_atom.as_str()).collect()}
        plans.iter().filter(|p|!plans.iter().any(|other|
            p.family==other.family&&atoms(p)==atoms(other)&&sites(p)==sites(other)&&other.numbering_key()<p.numbering_key()))
            .map(|p|GeneralParentMap {family:p.family,path:p.numbering.iter().map(|n|n.atom.clone()).collect(),principals:p.groups.iter().filter(|g|g.role.is_principal()).cloned().collect()}).collect()
    }else{Vec::new()};
    steps.extend(outcome.steps);
    // P-45.3/P-45.4/P-45.5: only after earlier criteria are tied,
    // and no nonstandard bonding/isotope comparison remains applicable,
    // compare complete realized names using the existing normative key.
    // Rendering is fallible and never runs inside an infallible comparator.
    if finalists.iter().skip(1).any(|p|!equivalent(&finalists[0],p))&&p45_5_simple_domain(g) {
        general_maps.extend(finalists.iter().map(|p|GeneralParentMap {family:p.family,path:p.numbering.iter().map(|n|n.atom.clone()).collect(),principals:p.groups.iter().filter(|g|g.role.is_principal()).cloned().collect()}));
        let realized=finalists.into_iter().map(|p| {
            // This is word realization, not a new graph-to-name request or
            // a grant of PIN. All pending qualifications stay on the plan.
            let word=p.render_with_n_substituents(&[])?.name;
            Ok((p,word))
        }).collect::<Result<Vec<_>,NamingFailure>>()?;
        let last=run_decision_program(&realized,&[DecisionCriterion {
            rule_id:"en.iupac2013.p45.5",
            compare:|a,b|super::super::preferred::compare_iupac_alphanumerical_names(&a.1,&b.1),
        }]).map_err(|message|NamingFailure::Internal {message})?;
        finalists=last.winners.iter().map(|p|p.0.clone()).collect();steps.extend(last.steps);
    }
    let mut selected = finalists[0].clone();
    for other in &finalists[1..] {
        if !equivalent(&selected, other) {
            return Err(NamingFailure::Unresolved {message:"non-equivalent functional parent mappings remain tied under applicable implemented criteria".into(),rule_area:"P-44/P-45".into(),causes:vec![]});
        }
    }
    selected.parent_steps = steps;
    selected.p45_general_maps=general_maps;
    if finalists.len() > 1 {
        selected.selection = SelectionState::SymmetryEquivalent {
            candidates: finalists.len(),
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

// P-45.3/.4 precede P-45.5. In this neutral isotope-free ordinary
// C/N/O/halogen domain, every atom must have its standard bonding number.
// Other substituent domains retain Unresolved until their prior criteria
// are joined; name order cannot silently stand in for lambda/isotope rules.
pub(crate) fn p45_5_simple_domain(g:&ChemicalGraphV1)->bool {
    g.stereo.is_empty()&&g.atoms.iter().all(|a| {
        a.isotope.is_none()&&a.formal_charge==0&&a.radical==RadicalState::None
            &&matches!(a.atomic_number,6|7|8|9|17|35|53)
            // Twice the bond-order sum keeps aromatic carbon integral;
            // delocalized heteroatom valence retains its separate owner.
            &&neighbors(g,&a.id).iter().try_fold(2*usize::from(a.implicit_hydrogens),|sum,(_,k)| {
                Some(sum+match k {BondKind::Single=>2,BondKind::Double=>4,BondKind::Triple=>6,BondKind::Aromatic if a.atomic_number==6=>3,_=>return None})
            })==Some(match a.atomic_number {6=>8,7=>6,8=>4,_=>2})
    })
}

// P-44/P-45: the complete ordinary tree, with numbered parent-position
// colors, proves an automorphism; equal side-group carbon counts do not.
fn equivalent(a: &MappedNamePlan, b: &MappedNamePlan) -> bool {
    let path=|p:&MappedNamePlan|p.numbering.iter().map(|n|n.atom.clone()).collect::<Vec<_>>();
    super::super::rooted_residue::numbered_graph_equivalent(&a.graph,&path(a),&path(b))
}

// P-44/P-45/P-12: the written and selected numbered parents color the
// same complete graph. Exact identity preserves every atom, bond and role;
// recursive debug-string escaping must not become a size-dependent proof.
pub(super) fn written_path_qualified(p: &MappedNamePlan, written: &[String]) -> bool {
    if written.len()!=p.numbering.len() {return false;}
    let selected=p.numbering.iter().map(|n|n.atom.clone()).collect::<Vec<_>>();
    super::super::rooted_residue::numbered_graph_equivalent(&p.graph,written,&selected)
}
