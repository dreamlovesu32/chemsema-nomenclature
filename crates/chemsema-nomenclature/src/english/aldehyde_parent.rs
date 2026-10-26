//! P-44/P-52.2.8/P-66.6.1: actual incorporated/external CHO candidates.
use super::*;
use std::collections::HashSet;

// P-66.6.1.1.1–.3: suffix embedding follows the actual occurrence and
// selected parent map; it is independent of vocabulary or atom storage.
pub(super) fn projection(g:&ChemicalGraphV1,path:&[String],groups:&[GroupAssignment])
 ->Option<(AldehydeSuffixOperation,Vec<GroupAssignment>)> {
 let cyclic=path.len()>=3&&neighbors(g,&path[0]).iter().any(|(id,_)|*id==path[path.len()-1]);
 let incorporated=groups.iter().any(|a|matches!(&a.occurrence,FunctionalOccurrence::Carbonyl {carbon,..} if path.contains(carbon)));
 let mode=if cyclic||!incorporated {AldehydeSuffixOperation::External}else{AldehydeSuffixOperation::Incorporated};
 let mut assigned=Vec::new();
 for a in groups.iter().filter(|a|a.role==GroupRole::PrincipalAldehyde) {
  let FunctionalOccurrence::Carbonyl {carbon,oxygen}=&a.occurrence else{return None;};
  let parent=if mode==AldehydeSuffixOperation::Incorporated {
   if path.first()==Some(carbon)||path.last()==Some(carbon) {Some(carbon.clone())}else{None}
  }else {
   let attached=neighbors(g,carbon).into_iter().filter(|(id,_)|*id!=oxygen).collect::<Vec<_>>();
   (attached.len()==1&&attached[0].1==BondKind::Single&&path.iter().any(|id|id==attached[0].0)).then(||attached[0].0.to_owned())
  };
  if let Some(parent_atom)=parent {assigned.push(GroupAssignment {occurrence:a.occurrence.clone(),role:a.role,parent_atom});}
 }
 if assigned.is_empty()||mode==AldehydeSuffixOperation::External&&!cyclic&&assigned.len()<=2 {return None;}
 Some((mode,assigned))
}

// P-44.3/P-66.6.1: actual carbon topology supplies either one physical
// ring plus pendant trees, or a connected carbon tree. CHO leaves are
// included for al/dial and excluded for the external suffix operation.
pub(super) fn candidate_paths(g:&ChemicalGraphV1,carbons:&BTreeSet<String>,groups:&[GroupAssignment])
 ->Result<Option<Vec<Vec<String>>>,NamingFailure> {
 if groups.is_empty()||groups.iter().any(|a|a.role!=GroupRole::PrincipalAldehyde)||carbons.is_empty(){return Ok(None);}
 let index=crate::graph::IndexedGraph::from_chemical_graph(g).map_err(|message|NamingFailure::InvalidInput {message})?;
 let nodes=index.atoms.iter().enumerate().filter_map(|(i,a)|carbons.contains(&a.id).then_some(i)).collect::<HashSet<_>>();
 let root=*nodes.iter().next().unwrap();let mut reached=HashSet::new();let mut pending=vec![root];
 while let Some(i)=pending.pop() {if !nodes.contains(&i)||!reached.insert(i){continue;}pending.extend(index.adjacency[i].iter().copied());}
 let edges=nodes.iter().map(|i|index.adjacency[*i].iter().filter(|n|nodes.contains(n)).count()).sum::<usize>()/2;
 if reached!=nodes||edges+1<nodes.len()||edges>nodes.len(){return Ok(None);}
 // P-44/P-22: a heteroatom closing a path inside the carbon mother
 // belongs to a heteroskeletal parent family, not an acyclic carbon candidate.
 // Complete N/O-bound children outside that mother remain composable.
 if g.atoms.iter().filter(|a|!carbons.contains(&a.id)).any(|a|
  neighbors(g,&a.id).iter().filter(|(n,_)|carbons.contains(*n)).count()>1){return Ok(None);}
 // P-66.6.1.1.1: the existing acyclic al/dial provider already owns
 // trees with <=2 CHO. New comparison is needed for a real ring or the
 // external >2-CHO operation; do not preempt unrelated established consumers.
 if edges+1==nodes.len()&&groups.len()<=2{return Ok(None);}
 let mut paths=Vec::new();let mut core=BTreeSet::new();
 if edges==nodes.len() {
  let Some(cycle)=crate::chemistry::simple_carbon_cycle(g,carbons).map_err(|message|NamingFailure::InvalidInput {message})? else{return Ok(None);};
  core=cycle.iter().cloned().collect();
  if !g.bonds.iter().filter(|b|b.atoms.iter().all(|id|core.contains(id))).all(|b|b.kind==BondKind::Single)
   &&benzene_cycle(g,&core,&cycle[0]).is_none(){return Ok(None);}
  paths.push(cycle);
 }
 let cho=groups.iter().filter_map(|a|match &a.occurrence {FunctionalOccurrence::Carbonyl {carbon,..}=>Some(carbon.clone()),_=>None}).collect::<BTreeSet<_>>();
 let pendant=nodes.iter().filter(|&&i|!core.contains(&index.atoms[i].id)).copied().collect::<HashSet<_>>();
 let external=pendant.iter().filter(|&&i|!cho.contains(&index.atoms[i].id)).copied().collect::<HashSet<_>>();
 let mut distinct=BTreeSet::new();
 for a in groups {
  let FunctionalOccurrence::Carbonyl {carbon,..}=&a.occurrence else{unreachable!()};
  let i=index.atoms.iter().position(|a|&a.id==carbon).unwrap();
  if pendant.contains(&i){distinct.extend(super::carbon_parent::pendant_paths(i,&pendant,&index.adjacency));}
  for &j in &index.adjacency[i] {if external.contains(&j){distinct.extend(super::carbon_parent::pendant_paths(j,&external,&index.adjacency));}}
 }
 paths.extend(distinct.into_iter().map(|p|p.into_iter().map(|i|index.atoms[i].id.clone()).collect::<Vec<_>>()));
 paths.retain(|p|projection(g,p,groups).is_some());
 Ok(Some(paths))
}
pub(super) fn plan(g:&ChemicalGraphV1,carbons:&BTreeSet<String>,groups:&[GroupAssignment])->Result<Option<NameConstructionPlan>,NamingFailure> {
 let Some(paths)=candidate_paths(g,carbons,groups)? else{return Ok(None);};
 super::carbon_parent::select_paths(g,paths,groups,None)
}

// P-44/P-52.2.8/P-12: a General chain alternative retains its own
// actual CHO identities and numbering; ring preference never erases its graph.
pub(super) fn general_chain_source_qualified(g:&ChemicalGraphV1,written:&[String],supplied:&BTreeSet<String>)->bool {
 let Ok(facts)=functional_occurrences(g) else{return false;};
 if principal_functional_class(g,&facts)!=Some("aldehydes"){return false;}
 let groups=facts.iter().filter(|f|classical_carbonyl_class(g,f)==Some("aldehydes")).filter_map(|f|match f {
  FunctionalOccurrence::Carbonyl {carbon,..}=>Some(GroupAssignment {occurrence:f.clone(),role:GroupRole::PrincipalAldehyde,parent_atom:carbon.clone()}),_=>None}).collect::<Vec<_>>();
 let Some(first)=groups.first() else{return false;};
 let mut carbons=BTreeSet::new();let mut pending=vec![first.parent_atom.clone()];
 while let Some(id)=pending.pop(){if !carbons.insert(id.clone()){continue;}pending.extend(neighbors(g,&id).into_iter().filter(|(n,_)|g.atoms.iter().any(|a|a.id==*n&&a.atomic_number==6)).map(|(n,_)|n.to_owned()));}
 let Ok(Some(paths))=candidate_paths(g,&carbons,&groups) else{return false;};
 let Ok(Some(best))=super::carbon_parent::select_paths(g,paths.clone(),&groups,None) else{return false;};let Some(best)=best.structure else{return false;};
 if !matches!(best.family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing){return false;}
 let chains=paths.into_iter().filter(|p|p.len()<3||!neighbors(g,&p[0]).iter().any(|(id,_)|*id==p[p.len()-1])).collect();
 let Ok(Some(chain))=super::carbon_parent::select_paths(g,chains,&groups,None) else{return false;};let Some(chain)=chain.structure else{return false;};
 let sites=|p:&MappedNamePlan|p.groups.iter().filter(|a|a.role==GroupRole::PrincipalAldehyde).filter_map(|a|match &a.occurrence {FunctionalOccurrence::Carbonyl {carbon,..}=>Some(carbon.clone()),_=>None}).collect::<BTreeSet<_>>();
 sites(&chain)==*supplied&&sites(&chain).len()==sites(&best).len()&&super::carbon_parent::written_path_qualified(&chain,written)
}
