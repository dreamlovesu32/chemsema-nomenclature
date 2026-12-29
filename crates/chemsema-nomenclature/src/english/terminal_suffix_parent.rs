//! Actual terminal characteristic sites on incorporated/external carbon parents.
use super::*;
use std::collections::HashSet;

// P-65.1.2/P-66.1.1.1/P-66.5.1.1/P-66.6.1: these are original
// chemical occurrences, never names or mutually exclusive molecule classes.
pub(super) fn parts(a:&GroupAssignment)->Option<(&str,Vec<&str>)> {
    match (&a.role,&a.occurrence) {
        (GroupRole::PrincipalEster,FunctionalOccurrence::Ester {carbon,oxo,oxygen,..})
            if carbon!=&a.parent_atom=>Some((carbon,vec![oxo,oxygen])),
        (GroupRole::PrincipalAcid,FunctionalOccurrence::Carboxyl {carbon,oxo,hydroxy})=>Some((carbon,vec![oxo,hydroxy])),
        (GroupRole::PrincipalAmide,FunctionalOccurrence::PrimaryCarboxamide {carbon,oxygen,nitrogen})=>Some((carbon,vec![oxygen,nitrogen])),
        (GroupRole::PrincipalNitrile,FunctionalOccurrence::Nitrile {carbon,nitrogen})=>Some((carbon,vec![nitrogen])),
        (GroupRole::PrincipalAldehyde,FunctionalOccurrence::Carbonyl {carbon,oxygen})=>Some((carbon,vec![oxygen])),
        _=>None,
    }
}
pub(super) fn role(groups:&[GroupAssignment])->Option<GroupRole> {
    let mut principals=groups.iter().filter(|a|a.role.is_principal());
    let first=principals.next()?;parts(first)?;
    principals.all(|a|a.role==first.role&&parts(a).is_some()).then_some(first.role)
}
// P-65.1.2.2/P-66.1.1.1.1/P-66.5.1.1: the same terminal carbon
// either belongs to an actual chain end or is attached outside the parent.
// Acyclic external suffixes require more than two represented occurrences.
pub(super) fn projection(g:&ChemicalGraphV1,path:&[String],groups:&[GroupAssignment])->Option<Vec<GroupAssignment>> {
    let role=role(groups)?;
    if role==GroupRole::PrincipalAldehyde {return super::aldehyde_parent::projection(g,path,groups).map(|(_,a)|a);}
    let cyclic=path.len()>=3&&neighbors(g,&path[0]).iter().any(|(id,_)|*id==path[path.len()-1]);
    let incorporated=!cyclic&&groups.iter().filter(|a|a.role==role).any(|a|parts(a).is_some_and(|(c,_)|path.iter().any(|id|id==c)));
    let mut out=Vec::new();
    for a in groups.iter().filter(|a|a.role==role) {
        let (carbon,_)=parts(a)?;
        let parent=if incorporated {
            (path.first().is_some_and(|id|id==carbon)||path.last().is_some_and(|id|id==carbon)).then(||carbon.to_owned())
        }else {
            let carriers=neighbors(g,carbon).into_iter().filter(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)).collect::<Vec<_>>();
            (carriers.len()==1&&path.iter().any(|id|id==carriers[0].0)).then(||carriers[0].0.to_owned())
        };
        if let Some(parent_atom)=parent {out.push(GroupAssignment {occurrence:a.occurrence.clone(),role,parent_atom});}
    }
    if out.is_empty()||!incorporated&&!cyclic&&out.len()<=2 {return None;}
    Some(out)
}

// P-44/P-52.2.8: shared physical topology for all terminal suffix
// families. Candidate generation does not supply chemical priority; the
// original principal roles and family-specific projection supply that part.
pub(super) fn candidate_paths(g:&ChemicalGraphV1,carbons:&BTreeSet<String>,groups:&[GroupAssignment])->Result<Option<Vec<Vec<String>>>,NamingFailure> {
    candidate_paths_in_component(g,carbons,groups,false)
}
// P-44/P-65.1.2: a caller with a proved separate acid role domain
// also needs ordinary incorporated mono/diacid paths from this same generator.
pub(super) fn candidate_paths_in_component(g:&ChemicalGraphV1,carbons:&BTreeSet<String>,groups:&[GroupAssignment],include_ordinary:bool)->Result<Option<Vec<Vec<String>>>,NamingFailure> {
    let Some(role)=role(groups) else{return Ok(None);};
    let sites=groups.iter().filter(|a|a.role==role).collect::<Vec<_>>();
    let terminals=sites.iter().filter_map(|a|parts(a).map(|(c,_)|c.to_owned())).collect::<BTreeSet<_>>();
    let carbons=carbons.union(&terminals).cloned().collect::<BTreeSet<_>>();
    if carbons.is_empty(){return Ok(None);}
    let index=crate::graph::IndexedGraph::from_chemical_graph(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let nodes=index.atoms.iter().enumerate().filter_map(|(i,a)|carbons.contains(&a.id).then_some(i)).collect::<HashSet<_>>();
    let root=*nodes.iter().next().unwrap();let mut reached=HashSet::new();let mut pending=vec![root];
    while let Some(i)=pending.pop(){if !nodes.contains(&i)||!reached.insert(i){continue;}pending.extend(index.adjacency[i].iter().copied());}
    let edges=nodes.iter().map(|i|index.adjacency[*i].iter().filter(|n|nodes.contains(n)).count()).sum::<usize>()/2;
    if reached!=nodes||edges+1<nodes.len(){return Ok(None);}
    // P-22/P-44: a heteroatom closing this carbon component belongs
    // to its heteroskeletal family, not a cut carbon-parent construction.
    if g.atoms.iter().filter(|a|!carbons.contains(&a.id)).any(|a|neighbors(g,&a.id).iter().filter(|(n,_)|carbons.contains(*n)).count()>1){return Ok(None);}
    // P-44.1.1/P-52.2.8. A separate cyclic acyl arm does not
    // disqualify a ring carrying every terminal group. Acyclic paths
    // cannot incorporate those sites without opening that ring.
    if edges>nodes.len() {
        if !matches!(role,GroupRole::PrincipalAcid|GroupRole::PrincipalAmide|GroupRole::PrincipalNitrile)
            ||include_ordinary {return Ok(None);}
        check_mapped_atom_budget(g.atoms.len())?;
        let blocks=crate::chemistry::biconnected_atom_blocks(g)
            .map_err(|message|NamingFailure::InvalidInput{message})?;
        let mut rings=Vec::new();
        let mut seen=BTreeSet::new();
        for block in blocks {
            let core=block.iter().map(|&i|g.atoms[i].id.clone()).collect::<BTreeSet<_>>();
            if !core.is_subset(&carbons)||!seen.is_disjoint(&core){return Ok(None);}
            seen.extend(core.iter().cloned());
            let Some(cycle)=crate::chemistry::simple_carbon_cycle(g,&core)
                .map_err(|message|NamingFailure::InvalidInput{message})? else{return Ok(None);};
            if cycle.len()!=core.len(){return Ok(None);}
            rings.push(cycle);
        }
        let mut candidates=Vec::new();
        for path in rings {
            if projection(g,&path,groups).is_none_or(|v|v.len()!=sites.len()){continue;}
            let core=path.iter().cloned().collect::<BTreeSet<_>>();
            if benzene_cycle(g,&core,&path[0]).is_none()&&alicyclic_parent(g,&core).is_none(){return Ok(None);}
            // Limit this expansion to rings wholly owned by a cut
            // C(=Ch) arm. Other ring assemblies have separate methods.
            let allowed=g.atoms.iter().filter(|a|!core.contains(&a.id)).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
            let mut covered=core.clone();
            for parent in &path {
                for (root,k) in neighbors(g,parent) {
                    if k!=BondKind::Single||!carbons.contains(root)||core.contains(root) {continue;}
                    if neighbors(g,root).iter().any(|(id,b)|*b==BondKind::Double&&g.atoms.iter().any(|a|a.id==*id&&matches!(a.atomic_number,8|16|34|52))) {
                        covered.extend(super::super::rooted_residue::component(g,root,parent,&allowed));
                    }
                }
            }
            if seen.is_subset(&covered){candidates.push(path);}
        }
        return Ok((!candidates.is_empty()).then_some(candidates));
    }
    // Preserve the established acyclic mono/di incorporated owner.
    if edges+1==nodes.len()&&sites.len()<=2&&!include_ordinary{return Ok(None);}
    let mut paths=Vec::new();let mut core=BTreeSet::new();
    if edges==nodes.len() {
        let Some(cycle)=crate::chemistry::simple_carbon_cycle(g,&carbons).map_err(|message|NamingFailure::InvalidInput {message})? else{return Ok(None);};
        core=cycle.iter().cloned().collect();
        if benzene_cycle(g,&core,&cycle[0]).is_none()&&alicyclic_parent(g,&core).is_none(){return Ok(None);}
        paths.push(cycle);
    }
    let pendant=nodes.iter().filter(|&&i|!core.contains(&index.atoms[i].id)).copied().collect::<HashSet<_>>();
    let external=pendant.iter().filter(|&&i|!terminals.contains(&index.atoms[i].id)).copied().collect::<HashSet<_>>();
    let mut distinct=BTreeSet::new();
    for site in sites {
        let (carbon,_)=parts(site).unwrap();let i=index.atoms.iter().position(|a|a.id==carbon).unwrap();
        if pendant.contains(&i){distinct.extend(super::carbon_parent::pendant_paths(i,&pendant,&index.adjacency));}
        for &j in &index.adjacency[i]{if external.contains(&j){distinct.extend(super::carbon_parent::pendant_paths(j,&external,&index.adjacency));}}
    }
    paths.extend(distinct.into_iter().map(|p|p.into_iter().map(|i|index.atoms[i].id.clone()).collect::<Vec<_>>()));
    paths.retain(|p|projection(g,p,groups).is_some());
    Ok(Some(paths))
}
pub(super) fn plan(g:&ChemicalGraphV1,carbons:&BTreeSet<String>,groups:&[GroupAssignment])->Result<Option<NameConstructionPlan>,NamingFailure> {
    let Some(paths)=candidate_paths(g,carbons,groups)? else{return Ok(None);};
    super::carbon_parent::select_paths(g,paths,groups,None)
}

// P-44.1.2.2/P-52.2.8: General chain emphasis must retain the same
// principal count and its own exact suffix identities/numbered map. A source
// using an inferior characteristic class cannot borrow this permission.
pub(super) fn general_chain_source_qualified(g:&ChemicalGraphV1,written:&[String],requested:GroupRole,supplied:&BTreeSet<String>)->bool {
    let Ok(facts)=functional_occurrences(g) else{return false;};
    let expected=match requested {GroupRole::PrincipalAcid=>"acids",GroupRole::PrincipalAmide=>"amides",GroupRole::PrincipalNitrile=>"nitriles",GroupRole::PrincipalAldehyde=>"aldehydes",_=>return false};
    if principal_functional_class(g,&facts)!=Some(expected){return false;}
    let groups=facts.iter().filter_map(|f|{
        let carbon=match (requested,f) {
            (GroupRole::PrincipalAcid,FunctionalOccurrence::Carboxyl {carbon,..})=>carbon,
            (GroupRole::PrincipalAmide,FunctionalOccurrence::PrimaryCarboxamide {carbon,..})=>carbon,
            (GroupRole::PrincipalNitrile,FunctionalOccurrence::Nitrile {carbon,..})=>carbon,
            (GroupRole::PrincipalAldehyde,FunctionalOccurrence::Carbonyl {carbon,..}) if classical_carbonyl_class(g,f)==Some("aldehydes")=>carbon,
            _=>return None,
        };Some(GroupAssignment {occurrence:f.clone(),role:requested,parent_atom:carbon.clone()})
    }).collect::<Vec<_>>();
    let Some(first)=groups.first() else{return false;};
    let mut carbons=BTreeSet::new();let mut pending=vec![first.parent_atom.clone()];
    while let Some(id)=pending.pop(){if !carbons.insert(id.clone()){continue;}pending.extend(neighbors(g,&id).into_iter().filter(|(n,_)|g.atoms.iter().any(|a|a.id==*n&&a.atomic_number==6)).map(|(n,_)|n.to_owned()));}
    let Ok(Some(paths))=candidate_paths(g,&carbons,&groups) else{return false;};
    let Ok(Some(best))=super::carbon_parent::select_paths(g,paths.clone(),&groups,None) else{return false;};let Some(best)=best.structure else{return false;};
    if !matches!(best.family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing|ParentFamily::BenzoicParent|ParentFamily::BenzamideParent){return false;}
    let chains=paths.into_iter().filter(|p|p.len()<3||!neighbors(g,&p[0]).iter().any(|(id,_)|*id==p[p.len()-1])).collect();
    let Ok(Some(chain))=super::carbon_parent::select_paths(g,chains,&groups,None) else{return false;};let Some(chain)=chain.structure else{return false;};
    let sites=|p:&MappedNamePlan|p.groups.iter().filter(|a|a.role==requested).filter_map(|a|parts(a).map(|(c,_)|c.to_owned())).collect::<BTreeSet<_>>();
    sites(&chain)==*supplied&&sites(&chain).len()==sites(&best).len()&&super::carbon_parent::written_path_qualified(&chain,written)
}

// P-65.1.2.2/P-66.1.1.1/P-66.5.1.1: external suffix identity is
// encoded by the actual terminal-carbon/carrier map, without a second flag.
pub(super) fn external_role(p:&MappedNamePlan)->Option<GroupRole> {
    let role=role(&p.groups)?;
    p.groups.iter().filter(|a|a.role==role).all(|a|parts(a).is_some_and(|(c,_)|c!=a.parent_atom)).then_some(role)
}
// P-65.1.7/P-16: realize a supplied suffix operation from the same
// mapped hydride/sites. Acid-derived acyl consumers change the operation,
// not the graph or the chemical parent selection.
pub(super) fn word(p:&MappedNamePlan,suffix:&str)->Result<String,NamingFailure> {
    word_with_substitution(p,suffix,false)
}
// P-14.3.4/P-15.3.2.1: the private completed parent omits the
// real external linker, whose additional substitution requires suffix locants.
pub(super) fn word_with_substitution(p:&MappedNamePlan,suffix:&str,additional_substitution:bool)->Result<String,NamingFailure> {
    let role=external_role(p).ok_or_else(||unsupported("external terminal suffix requires actual carrier map"))?;
    let mut locants=p.groups.iter().filter(|a|a.role==role).map(|a|p.locant(&a.parent_atom)).collect::<Vec<_>>();locants.sort_unstable();let count=locants.len();
    let benzene=matches!(p.family,ParentFamily::BenzeneParent|ParentFamily::BenzoicParent|ParentFamily::BenzamideParent);
        let parent=if benzene {"benzene".into()}else{p.carbon_parent_hydride_word()?};
        let multiple=p.parent_multiple_bonds();
        let exhaustive=!additional_substitution&&p.substituents.is_empty()&&p.numbering.iter().enumerate().all(|(i,n)|{
            let added=multiple.iter().filter(|(l,_)|*l==i||*l==i+1).map(|(_,k)|if *k==BondKind::Double {1}else{2}).sum::<usize>();
            let capacity:usize=if benzene {1}else if matches!(p.family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) {2}else if p.numbering.len()==1 {4}else if i==0||i+1==p.numbering.len(){3}else{2};
            p.groups.iter().filter(|a|a.role==role&&a.parent_atom==n.atom).count()==capacity.saturating_sub(added)
        });
        // P-14.3.4: the organyl bound to the ester oxygen does
        // not constitute an additional ring substituent.
        let substituted=p.substituents.iter().any(|s|!p.groups.iter().any(|a|
            a.role==GroupRole::PrincipalEster && matches!(&a.occurrence,FunctionalOccurrence::Ester {oxygen,organyl,..}
                if oxygen==&s.parent_atom && organyl==&s.attachment_atom)));
        let sites=if p.numbering.len()==1||exhaustive||count==1&&!substituted&&!additional_substitution&&p.family!=ParentFamily::UnsaturatedCarbonRing{String::new()}else{format!("-{}-",locants.iter().map(usize::to_string).collect::<Vec<_>>().join(","))};
        let term=if count==1 {String::new()}else{super::super::fundamentals::basic_numerical_term(count).map_err(|e|unsupported(&e))?};
    Ok(format!("{parent}{sites}{term}{suffix}"))
}
pub(super) fn render(p:&MappedNamePlan)->Result<NamingResult,NamingFailure> {
    let role=external_role(p).ok_or_else(||unsupported("external terminal suffix requires actual carrier map"))?;
    let count=p.groups.iter().filter(|a|a.role==role).count();
    let benzene=matches!(p.family,ParentFamily::BenzeneParent|ParentFamily::BenzoicParent|ParentFamily::BenzamideParent);
    let retained=if benzene&&count==1 {match role {GroupRole::PrincipalAcid|GroupRole::PrincipalEster=>Some("benzoic acid"),GroupRole::PrincipalAmide=>Some("benzamide"),GroupRole::PrincipalNitrile=>Some("benzonitrile"),_=>None}}else{None};
    let (suffix,section)=match role {GroupRole::PrincipalAcid|GroupRole::PrincipalEster=>("carboxylic acid","P-65.1.2.2"),GroupRole::PrincipalAmide=>("carboxamide","P-66.1.1.1"),GroupRole::PrincipalNitrile=>("carbonitrile","P-66.5.1"),_=>return Err(unsupported("external terminal suffix family"))};
    let name=if let Some(name)=retained {name.into()}else{word(p,suffix)?};
    let mut trace=decision(section,"realized actual terminal characteristic occurrences on their external mapped carbon-parent carriers");
    let ring=benzene || matches!(p.family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing);
    trace.source_section=match role {
        GroupRole::PrincipalAmide=>if retained.is_some(){"P-66.1.1.1.2.1"}else if ring{"P-66.1.1.1.1.3"}else{"P-66.1.1.1.1.2"},
        GroupRole::PrincipalNitrile=>if retained.is_some(){"P-66.5.1.2.1"}else if ring{"P-66.5.1.1.3"}else{"P-66.5.1.1.2"},
        _=>section,
    }.into();
    Ok(NamingResult {name,kind:NameKind::Preferred,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions:vec![trace],warnings:vec![]})
}
