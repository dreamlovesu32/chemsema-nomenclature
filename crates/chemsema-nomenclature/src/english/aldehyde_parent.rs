//! P-44/P-52.2.8/P-66.6.1: actual incorporated/external CHO candidates.
use super::*;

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
 super::terminal_suffix_parent::candidate_paths(g,carbons,groups)
}
pub(super) fn plan(g:&ChemicalGraphV1,carbons:&BTreeSet<String>,groups:&[GroupAssignment])->Result<Option<NameConstructionPlan>,NamingFailure> {
 let Some(paths)=candidate_paths(g,carbons,groups)? else{return Ok(None);};
 super::carbon_parent::select_paths(g,paths,groups,None)
}
