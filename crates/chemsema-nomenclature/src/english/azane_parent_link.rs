//! P-15.3/P-45/P-66.1.2: one actual N joining carbonyl-bearing acid parents.
use super::*;
use super::super::plan::{SubstituentAttachment,SubstituentStructure};
#[derive(Debug,Clone)]
pub struct AzaneParentLinkPlan {graph:ChemicalGraphV1,pub nitrogen:String,pub parents:Vec<AcidParentPort>,modifier:Option<SubstituentAttachment>,issues:Vec<NamingFailure>}
impl AzaneParentLinkPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    pub(super) fn pin_issue(&self)->Option<NamingFailure> {self.issues.first().cloned()}
    fn link(&self)->Result<(String,bool),NamingFailure> {
        if self.parents.len()==3 {return Ok(("nitrilo".into(),false));}
        let prefix=if let Some(child)=&self.modifier {MappedNamePlan::ordinary_n_prefix_stem(std::slice::from_ref(child))?}else{String::new()};
        Ok((format!("{prefix}azanediyl"),self.modifier.is_some()))
    }
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind==NameKind::Retained{return Err(unsupported("a complete multiacyl-N multiplicative acid name is not a retained parent"));}
        let issue=self.pin_issue();if kind==NameKind::Preferred {if let Some(e)=&issue{return Err(e.clone());}}
        let (link,complex)=self.link()?;
        Ok(NamingResult {name:multiplied_acid_name(&self.parents,&link,complex)?,kind:if issue.is_some(){NameKind::Systematic}else{NameKind::Preferred},language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions:vec![RuleDecision {rule_id:"en.iupac2013.p-66.1.2.mapped-acid-n-ports".into(),source_section:"P-15.3/P-45.1/P-51.3/P-66.1.2".into(),summary:"retained the actual two/three N-carbonyl acid ports and complete acid-arm qualification before multiplying the independently numbered senior acid parents".into()}],warnings:issue.map(|e|vec![format!("General construction available; PIN unavailable: {e:?}")]).unwrap_or_default()})
    }
}
fn central_n<'a>(g:&'a ChemicalGraphV1,d:&super::super::preferred::P451RepeatedParentDecomposition)->Option<&'a AtomV1> {
    g.atoms.iter().find(|n|n.atomic_number==7&&d.center_atom_ids.contains(&n.id)&&n.implicit_hydrogens<=1&&{
        let links=adjacent(g,&n.id);links.len()+usize::from(n.implicit_hydrogens)==3&&links.iter().all(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|a|&a.id==*id&&a.atomic_number==6))
            &&d.occurrence_atom_ids.iter().all(|ids|links.iter().any(|(id,_)|**id==ids[0])&&super::super::plan::cross_n_acid::is_acyl_attachment(g,&ids[0],&n.id))
    })
}
pub(super) fn plan(original:&ChemicalGraphV1)->Result<Option<AzaneParentLinkPlan>,NamingFailure> {
    original.validate().map_err(invalid)?;crate::engine::validate_public_graph_semantics(original)?;
    if original.components.len()!=1||original.components[0].count!=1||!original.stereo.is_empty()||original.atoms.iter().any(|a|a.formal_charge!=0||a.isotope.is_some()||a.radical!=RadicalState::None)||!original.free_valence_topology().map_err(invalid)?.sites.is_empty(){return Ok(None);}
    if !original.atoms.iter().any(|n|n.atomic_number==7&&adjacent(original,&n.id).iter().filter(|(id,_)|super::super::plan::cross_n_acid::is_acyl_attachment(original,id,&n.id)).count()>=2){return Ok(None);}
    let normalized=crate::chemistry::normalized_benzene_representation(original).map_err(invalid)?;let g=&normalized;
    let facts=crate::chemistry::functional_occurrences(g).map_err(invalid)?;
    if super::super::plan::has_noncarbon_oxoacid(g)||super::super::plan::principal_functional_class(g,&facts)!=Some("acids"){return Ok(None);}
    let Some(senior_paths)=super::super::plan::cross_n_acid::senior_acid_paths(g)?else{return Ok(None);};
    let mut plans=Vec::new();
    for d in super::super::preferred::p45_1_repeated_parent_structure_candidates(g).map_err(invalid)? {
        if !(2..=3).contains(&d.occurrence_atom_ids.len())||d.linking_bond_kind!=BondKind::Single{continue;}
        let Some(n)=central_n(g,&d) else{continue;};
        let Some(parents)=acid_parent_ports(g,&d)?else{continue;};
        // P-44/P-45.1: multiplication is a later choice among senior
        // parents. A longer/more senior acid in the centre still competes.
        if !parents.iter().all(|p| {
            let ids=p.parent.numbering().iter().map(|a|a.atom.as_str()).collect::<BTreeSet<_>>();
            senior_paths.iter().any(|path|path.iter().map(String::as_str).collect::<BTreeSet<_>>()==ids)
        }) {continue;}
        let ids=d.center_atom_ids.iter().filter(|id|**id!=n.id).cloned().collect::<BTreeSet<_>>();
        let modifier=if ids.is_empty(){None}else {
            if parents.len()!=2{continue;}
            let roots=adjacent(g,&n.id).into_iter().filter(|(id,_)|ids.contains(*id)).collect::<Vec<_>>();let [(root,_)]=roots.as_slice()else{continue;};
            let child=if let Some(plan)=super::super::functional_acyl::plan_acyl_substituent(g,root,&ids)? {Some(SubstituentAttachment {parent_atom:n.id.clone(),attachment_atom:(*root).clone(),structure:SubstituentStructure::Acyl {plan:Box::new(plan)}})}else{super::super::rooted_residue::carbon_child(g,&n.id,root,&ids,0)?};
            let Some(child)=child else{return Err(NamingFailure::Unresolved {message:"a senior repeated acid parent has an unrepresented actual N-centre child".into(),rule_area:"P-44/P-45.1/P-66.1.2".into(),causes:vec![]});};Some(child)
        };
        let Some(issues)=super::super::plan::cross_n_acid::preferred_issues(g)?else{return Err(NamingFailure::Unresolved {message:"actual multiacyl-N acid arms lack a complete retained-parent qualification certificate".into(),rule_area:"P-41/P-44/P-103".into(),causes:vec![]});};
        plans.push(AzaneParentLinkPlan {graph:original.clone(),nitrogen:n.id.clone(),parents,modifier,issues});
    }
    // P-45.1.2/P-51.3.2.1: among eligible senior parent choices,
    // multiply the maximum number of identical actual parents.
    if let Some(count)=plans.iter().map(|p|p.parents.len()).max(){plans.retain(|p|p.parents.len()==count);}
    if plans.len()>1{return Err(NamingFailure::Unresolved {message:"several actual N/acid-parent decompositions remain tied after maximum parent multiplication".into(),rule_area:"P-45.1/P-66.1.2".into(),causes:vec![]});}
    Ok(plans.pop())
}
pub(super) fn parse_core(body:&str)->Result<Option<SourceCore<'_>>,NamingFailure> {
    let (word,tail,frame)=if let Some((w,t,m))=super::super::orthography::split_source_enclosure(body).map_err(invalid)? {(w,t,Some(m))}else {
        let Some(end)=body.find("azanediyl").map(|i|i+9).or_else(||body.strip_prefix("nitrilo").map(|_|7))else{return Ok(None);};(&body[..end],&body[end..],None)
    };
    let (count,modifier)=if word=="nitrilo" {(3,"")}else if let Some(p)=word.strip_suffix("azanediyl"){(2,p)}else{return Ok(None);};
    let (children,syntax,general)=if modifier.is_empty(){(vec![],true,false)}else {
        let Some(p)=super::super::amine_parser::group_units(modifier,1)?else{return Ok(None);};(p.nodes,p.syntax_qualified,p.general_form)
    };
    let mut graph=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms:vec![AtomV1 {id:"source-N-core".into(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:3}],bonds:vec![],components:vec![ComponentV1 {id:"source-N-core".into(),atoms:vec!["source-N-core".into()],count:1}],stereo:vec![],assumptions:vec![]};
    super::super::amine_plan::append_n_children(&mut graph,"source-N-core",&children,0)?;graph.validate().map_err(invalid)?;
    let qualified=syntax&&frame.is_some()==!children.is_empty()&&frame.is_none_or(|m|m==super::super::plan::derived_residue_marks(word).0);
    Ok(Some(SourceCore {graph,ports:vec!["source-N-core".into();count],tail,qualified,general,role:SourceCoreRole::CarbonylParentPorts}))
}
