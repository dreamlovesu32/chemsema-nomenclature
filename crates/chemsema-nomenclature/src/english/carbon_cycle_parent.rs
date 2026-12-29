//! P-44.1.1/P-44.1.2.2/P-52.2.8: actual single-carbon-ring and pendant paths.
use super::*;

// P-44/P-22: one physical saturated carbon ring or benzene; never cut
// a closure bond to manufacture an acyclic parent candidate.
fn candidate_paths(g:&ChemicalGraphV1, groups:&[GroupAssignment])
    ->Result<Option<Vec<Vec<String>>>,NamingFailure> {
    let bare=groups.is_empty()&&g.atoms.iter().all(|a|matches!(a.atomic_number,6|9|17|35|53));
    if g.bonds.len()!=g.atoms.len() || groups.is_empty()&&!bare
        ||groups.iter().any(|a|!matches!(a.role,GroupRole::PrincipalAlcohol|GroupRole::PrincipalAmine|GroupRole::PrincipalKetone)) {
        return Ok(None);
    }
    let carbons=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
    let Some(cycle)=crate::chemistry::simple_carbon_cycle(g,&carbons)
        .map_err(|message|NamingFailure::InvalidInput {message})? else{return Ok(None);};
    let core=cycle.iter().cloned().collect::<BTreeSet<_>>();
    let saturated=g.bonds.iter().filter(|b|b.atoms.iter().all(|id|core.contains(id))).all(|b|b.kind==BondKind::Single);
    // P-32.1.2: with every suffix site outside the cycle, its complete
    // rooted substituent independently verifies all ring bonds and positions.
    if !saturated && benzene_cycle(g,&core,&cycle[0]).is_none()
        && (bare||groups.iter().any(|a|core.contains(&a.parent_atom))) {return Ok(None);}
    let mut paths=Vec::new();
    if bare||groups.iter().any(|a|core.contains(&a.parent_atom)) {paths.push(cycle);}
    // P-44.1.1/P-44.3: each chain stays in a real pendant component.
    // Paths through every principal occurrence preserve maximum suffix count.
    let index=crate::graph::IndexedGraph::from_chemical_graph(g)
        .map_err(|message|NamingFailure::InvalidInput {message})?;
    let pendant=index.atoms.iter().enumerate().filter_map(|(i,a)|
        (carbons.contains(&a.id)&&!core.contains(&a.id)).then_some(i)).collect::<std::collections::HashSet<_>>();
    let mut distinct=BTreeSet::new();
    let roots=if bare {pendant.iter().filter(|&&i|index.adjacency[i].iter().filter(|n|pendant.contains(n)).count()<=1).copied().collect::<BTreeSet<_>>()}
        else {groups.iter().filter(|a|!core.contains(&a.parent_atom)).map(|a|index.atoms.iter().position(|n|n.id==a.parent_atom).unwrap()).collect()};
    for root in roots {distinct.extend(super::carbon_parent::pendant_paths(root,&pendant,&index.adjacency));}
    paths.extend(distinct.into_iter().map(|p|p.into_iter().map(|i|index.atoms[i].id.clone()).collect::<Vec<_>>()));
    Ok(Some(paths))
}

pub(super) fn plan(g:&ChemicalGraphV1,groups:&[GroupAssignment])->Result<Option<NameConstructionPlan>,NamingFailure> {
    let Some(paths)=candidate_paths(g,groups)? else{return Ok(None);};
    super::carbon_parent::select_paths(g,paths,groups,None)
}

// P-44.1.2.2(2)/P-52.2.8: a General chain choice is allowed with the
// same principal count. It must still be a proved eligible chain and retain
// its own complete numbering; merely losing to a ring is not invalid syntax.
pub(super) fn general_chain_source_qualified(g:&ChemicalGraphV1,written:&[String],role:Option<GroupRole>,supplied_sites:&BTreeSet<String>)->bool {
    let Ok(facts)=functional_occurrences(g) else{return false;};
    let class=principal_functional_class(g,&facts);
    let expected=match role {Some(GroupRole::PrincipalAlcohol)=>Some("hydroxy compounds"),Some(GroupRole::PrincipalAmine)=>Some("amines"),Some(GroupRole::PrincipalKetone)=>Some("ketones"),None=>None,_=>return false};
    // P-41/P-44.1.1: a General ring/chain choice cannot borrow a higher
    // class's suffix atoms just because their carbon locants coincide.
    if class!=expected {return false;}
    let groups=facts.iter().filter_map(|f|match f {
        FunctionalOccurrence::Hydroxy {carbon,..} if class==Some("hydroxy compounds")=>Some((carbon,GroupRole::PrincipalAlcohol)),
        FunctionalOccurrence::Amino {attached_atom,..} if class==Some("amines")=>Some((attached_atom,GroupRole::PrincipalAmine)),
        FunctionalOccurrence::Carbonyl {carbon,..} if class==Some("ketones")&&classical_carbonyl_class(g,f)==class=>Some((carbon,GroupRole::PrincipalKetone)),
        _=>None,
    }.map(|(id,role)|GroupAssignment {occurrence:f.clone(),role,parent_atom:id.clone()})).collect::<Vec<_>>();
    let Ok(Some(paths))=candidate_paths(g,&groups) else{return false;};
    let Ok(Some(best))=super::carbon_parent::select_paths(g,paths.clone(),&groups,None) else{return false;};
    let Some(best)=best.structure else{return false;};
    if !matches!(best.family,ParentFamily::SaturatedCarbonRing|ParentFamily::BenzeneParent|ParentFamily::PhenolParent|ParentFamily::AnilineParent) {return false;}
    let chains=paths.into_iter().filter(|p|p.len()<3||!neighbors(g,&p[0]).iter().any(|(id,_)|*id==p[p.len()-1])).collect();
    let Ok(Some(chain))=super::carbon_parent::select_paths(g,chains,&groups,None) else{return false;};
    let Some(chain)=chain.structure else{return false;};
    let actual_sites=chain.groups.iter().filter(|a|Some(a.role)==role).filter_map(|a|match &a.occurrence {
        FunctionalOccurrence::Hydroxy {oxygen,..}=>Some(oxygen.clone()),
        FunctionalOccurrence::Amino {nitrogen,..}=>Some(nitrogen.clone()),
        FunctionalOccurrence::Carbonyl {carbon,..}=>Some(carbon.clone()),_=>None,
    }).collect::<BTreeSet<_>>();
    &actual_sites==supplied_sites&&chain.groups.iter().filter(|a|a.role.is_principal()).count()==best.groups.iter().filter(|a|a.role.is_principal()).count()
        &&super::carbon_parent::written_path_qualified(&chain,written)
}
