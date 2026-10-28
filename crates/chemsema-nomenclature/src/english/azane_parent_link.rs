//! P-15.3/P-45/P-66.1.2: one actual N joining carbonyl-bearing acid parents.
use super::*;
use super::super::plan::{SubstituentAttachment,SubstituentStructure};
#[derive(Debug,Clone)]
enum AzanePorts {Nitrogen,ExternalCarbonyl(Vec<String>)}
#[derive(Debug,Clone)]
pub struct AzaneParentLinkPlan {graph:ChemicalGraphV1,pub nitrogen:String,pub parents:Vec<AcidParentPort>,ports:AzanePorts,modifier:Option<SubstituentAttachment>,issues:Vec<NamingFailure>}
impl AzaneParentLinkPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    pub(super) fn pin_issue(&self)->Option<NamingFailure> {super::super::general::select_preferred_issue(self.issues.iter().cloned().chain(self.modifier.as_ref().and_then(super::super::plan::substituent_preferred_issue)))}
    fn link(&self)->Result<(String,bool),NamingFailure> {
        let prefix=if let Some(child)=&self.modifier {MappedNamePlan::ordinary_n_prefix_stem(std::slice::from_ref(child))?}else{String::new()};
        let central=if self.parents.len()==3 {"nitrilo".into()}else{format!("{prefix}azanediyl")};
        // P-15.3.1.2.2/P-16.3.6(b): the outward carbonyls are
        // repeated components, not incorporated atoms of the acid mother.
        Ok(match &self.ports {AzanePorts::Nitrogen=>(central,self.modifier.is_some()),AzanePorts::ExternalCarbonyl(carbons)=>{
            // P-16.5.1.1: a substituted central group is a complete
            // compound/complex component before the outward multiplier.
            let central=if self.modifier.is_some(){let(a,b)=super::super::plan::derived_residue_marks(&central);format!("{a}{central}{b}")}else{central};
            (format!("{central}{}(carbonyl)",super::super::fundamentals::complex_numerical_term(carbons.len()).map_err(invalid)?),true)
        }})
    }
    pub fn centre_ports(&self)->Vec<&str> {match &self.ports {AzanePorts::Nitrogen=>vec![self.nitrogen.as_str();self.parents.len()],AzanePorts::ExternalCarbonyl(carbons)=>carbons.iter().map(String::as_str).collect()}}
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind==NameKind::Retained{return Err(unsupported("a complete multiacyl-N multiplicative acid name is not a retained parent"));}
        let issue=self.pin_issue();if kind==NameKind::Preferred {if let Some(e)=&issue{return Err(e.clone());}}
        let (link,complex)=self.link()?;
        let mut decisions=vec![RuleDecision {rule_id:"en.iupac2013.p-66.1.2.mapped-acid-n-ports".into(),source_section:"P-15.3/P-45.1/P-51.3/P-66.1.2".into(),summary:"retained the actual two/three N-carbonyl acid ports and complete acid-arm qualification before multiplying the independently numbered senior acid parents".into()}];
        if self.modifier.as_ref().is_some_and(|c|matches!(c.structure,SubstituentStructure::Hydroxy {..}|SubstituentStructure::ChalcogenEther {atomic_number:8,..})) {
            let acyl=self.modifier.as_ref().is_some_and(super::super::plan::is_o_acyl_child);
            decisions.push(RuleDecision {rule_id:"en.iupac2013.p-68.3.1.1.1.mapped".into(),source_section:if acyl {"P-68.3.1.1.1.2/.3/.5"}else{"P-68.3.1.1.1.1/.3/.5"}.into(),summary:"kept the actual N-hydroxy, N-O-organyl or distinctly typed O-acyl child in the complete multiplicative prefix under the senior acid suffix".into()});
        }
        Ok(NamingResult {name:multiplied_acid_name(&self.parents,&link,complex)?,kind:if issue.is_some(){NameKind::Systematic}else{NameKind::Preferred},language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,warnings:issue.map(|e|vec![format!("General construction available; PIN unavailable: {e:?}")]).unwrap_or_default()})
    }
}
fn central_n<'a>(g:&'a ChemicalGraphV1,d:&super::super::preferred::P451RepeatedParentDecomposition)->Option<(&'a AtomV1,AzanePorts,BTreeSet<String>)> {
    for n in g.atoms.iter().filter(|n|n.atomic_number==7&&d.center_atom_ids.contains(&n.id)&&n.implicit_hydrogens<=1) {
        let links=adjacent(g,&n.id);
        // P-68.3.1.1.1.5/P-66: actual C/O ligands retain neutral
        // trivalent N; the modifier owner proves the complete oxygen child.
        if links.len()+usize::from(n.implicit_hydrogens)!=3||!links.iter().all(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|a|&a.id==*id&&matches!(a.atomic_number,6|8))){continue;}
        let mut occupied=BTreeSet::from([n.id.clone()]);
        if d.occurrence_atom_ids.iter().all(|ids|links.iter().any(|(id,_)|**id==ids[0])&&super::super::plan::cross_n_acid::is_acyl_attachment(g,&ids[0],&n.id)) {return Some((n,AzanePorts::Nitrogen,occupied));}
        let mut carbons=Vec::new();
        for ids in &d.occurrence_atom_ids {
            let candidates=links.iter().filter(|(id,_)|d.center_atom_ids.contains(*id)&&super::super::plan::cross_n_acid::is_acyl_attachment(g,id,&n.id)&&adjacent(g,id).iter().any(|(a,k)|**a==ids[0]&&*k==BondKind::Single)).collect::<Vec<_>>();
            let [(carbon,_)]=candidates.as_slice()else{break;};
            let oxygen=adjacent(g,carbon).into_iter().find(|(id,k)|*k==BondKind::Double&&g.atoms.iter().any(|a|&a.id==*id&&a.atomic_number==8)).unwrap().0;
            if !d.center_atom_ids.contains(oxygen)||!occupied.insert((*carbon).clone()){break;}
            occupied.insert(oxygen.clone());carbons.push((*carbon).clone());
        }
        if carbons.len()==d.occurrence_atom_ids.len(){return Some((n,AzanePorts::ExternalCarbonyl(carbons),occupied));}
    }
    None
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
    // P-15.3/P-45.1/P-66.1.2: first bind a real neutral N's
    // incorporated or external carbonyl ports. Each group has at most the
    // three actual valence ports; this is not a powerset of graph branches.
    let mut port_groups=Vec::new();
    for n in g.atoms.iter().filter(|n|n.atomic_number==7&&n.implicit_hydrogens<=1) {
        let links=adjacent(g,&n.id);
        if links.len()+usize::from(n.implicit_hydrogens)!=3 {continue;}
        let acyls=links.iter().filter(|(id,k)|*k==BondKind::Single&&super::super::plan::cross_n_acid::is_acyl_attachment(g,id,&n.id)).map(|(id,_)|(*id).clone()).collect::<Vec<_>>();
        if acyls.len()<2 {continue;}
        port_groups.push(acyls.iter().map(|c|super::super::preferred::P451ParentBoundary {root:c.clone(),central_atom:n.id.clone()}).collect());
        let external=acyls.iter().flat_map(|c|adjacent(g,c).into_iter().filter(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|a|&a.id==*id&&a.atomic_number==6)).map(|(root,_)|super::super::preferred::P451ParentBoundary {root:root.clone(),central_atom:c.clone()})).collect::<Vec<_>>();
        if external.len()>=2 {port_groups.push(external);}
    }
    for d in super::super::preferred::p45_1_repeated_parents_at_port_groups(g,&port_groups).map_err(invalid)? {
        if !(2..=3).contains(&d.occurrence_atom_ids.len())||d.linking_bond_kind!=BondKind::Single{continue;}
        let Some((n,ports,occupied))=central_n(g,&d) else{continue;};
        let Some(parents)=acid_parent_ports(g,&d)?else{continue;};
        // P-44/P-45.1: multiplication is a later choice among senior
        // parents. A longer/more senior acid in the centre still competes.
        if !parents.iter().all(|p| {
            let ids=p.parent.numbering().iter().map(|a|a.atom.as_str()).collect::<BTreeSet<_>>();
            senior_paths.iter().any(|path|path.iter().map(String::as_str).collect::<BTreeSet<_>>()==ids)
        }) {continue;}
        let ids=d.center_atom_ids.iter().filter(|id|!occupied.contains(*id)).cloned().collect::<BTreeSet<_>>();
        let modifier=if ids.is_empty(){None}else {
            if parents.len()!=2{continue;}
            let roots=adjacent(g,&n.id).into_iter().filter(|(id,_)|ids.contains(*id)).collect::<Vec<_>>();let [(root,_)]=roots.as_slice()else{continue;};
            let child=if g.atoms.iter().any(|a|&a.id==*root&&a.atomic_number==8) {
                super::super::amine_plan::oxygen_n_child(g,&n.id,root,&ids)?
            }else if let Some(plan)=super::super::functional_acyl::plan_acyl_substituent(g,root,&ids)? {Some(SubstituentAttachment {parent_atom:n.id.clone(),attachment_atom:(*root).clone(),structure:SubstituentStructure::Acyl {plan:Box::new(plan)}})}else{super::super::rooted_residue::carbon_child(g,&n.id,root,&ids,0)?};
            let Some(child)=child else{return Err(NamingFailure::Unresolved {message:"a senior repeated acid parent has an unrepresented actual N-centre child".into(),rule_area:"P-44/P-45.1/P-66.1.2".into(),causes:vec![]});};Some(child)
        };
        let Some(issues)=super::super::plan::cross_n_acid::preferred_issues(g)?else{return Err(NamingFailure::Unresolved {message:"actual multiacyl-N acid arms lack a complete retained-parent qualification certificate".into(),rule_area:"P-41/P-44/P-103".into(),causes:vec![]});};
        plans.push(AzaneParentLinkPlan {graph:original.clone(),nitrogen:n.id.clone(),parents,ports,modifier,issues});
    }
    // P-45.1.2/P-51.3.2.1: among eligible senior parent choices,
    // multiply the maximum number of identical actual parents.
    if let Some(count)=plans.iter().map(|p|p.parents.len()).max(){plans.retain(|p|p.parents.len()==count);}
    if plans.len()>1{return Err(NamingFailure::Unresolved {message:"several actual N/acid-parent decompositions remain tied after maximum parent multiplication".into(),rule_area:"P-45.1/P-66.1.2".into(),causes:vec![]});}
    Ok(plans.pop())
}
pub(super) fn parse_core(body:&str)->Result<Option<SourceCore<'_>>,NamingFailure> {
    let (word,tail,frame)=if let Some((w,t,m))=super::super::orthography::split_source_enclosure(body).map_err(invalid)? {(w,t,Some(m))}else {
        let Some(mut end)=body.find("azanediyl").map(|i|i+9).or_else(||body.strip_prefix("nitrilo").map(|_|7))else{return Ok(None);};
        for term in ["bis(carbonyl)","di(carbonyl)","tris(carbonyl)","tri(carbonyl)"] {if body[end..].starts_with(term){end+=term.len();break;}}
        (&body[..end],&body[end..],None)
    };
    // P-15.3.1.2.2/P-16.3.6(b): parse the real outward carbonyl
    // components before the N modifier; lexical basic/complex terms do
    // not change the graph, but remain distinct source qualifications.
    let external=[("bis(carbonyl)",2,true),("di(carbonyl)",2,false),("tris(carbonyl)",3,true),("tri(carbonyl)",3,false)].into_iter().find_map(|(term,count,q)|word.strip_suffix(term).map(|central|(central,count,q)));
    let central=external.map_or(word,|(central,_,_)|central);
    let (central,central_frame)=if external.is_some() {if let Some((central,rest,mark))=super::super::orthography::split_source_enclosure(central).map_err(invalid)? {if !rest.is_empty(){return Ok(None);}(central,Some(mark))}else{(central,None)}}else{(central,None)};
    let (count,modifier)=if central=="nitrilo" {(3,"")}else if let Some(p)=central.strip_suffix("azanediyl"){(2,p)}else{return Ok(None);};
    if external.is_some_and(|(_,ports,_)|ports!=count){return Err(invalid("outward carbonyl count differs from actual nitrogen valence ports"));}
    let (children,syntax,general)=if modifier.is_empty(){(vec![],true,false)}else {
        let parsed=super::super::amine_parser::group_units(modifier,1)?;
        let parsed=match parsed {Some(p)=>Some(p),None=>super::super::amine_parser::single_unframed_group(modifier)?};
        let Some(p)=parsed else{return Ok(None);};(p.nodes,p.syntax_qualified,p.general_form)
    };
    let mut graph=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms:vec![AtomV1 {id:"source-N-core".into(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:3}],bonds:vec![],components:vec![ComponentV1 {id:"source-N-core".into(),atoms:vec!["source-N-core".into()],count:1}],stereo:vec![],assumptions:vec![]};
    super::super::amine_plan::append_n_children(&mut graph,"source-N-core",&children,0)?;
    let (ports,role)=if external.is_some() {
        let n=graph.atoms.iter_mut().find(|a|a.id=="source-N-core").unwrap();n.implicit_hydrogens=n.implicit_hydrogens.checked_sub(count as u8).ok_or_else(||invalid("central N has insufficient H for actual carbonyl arms"))?;
        let mut ports=Vec::new();
        for i in 0..count {
            let mut c=format!("source-carbonyl-{i}");while graph.atoms.iter().any(|a|a.id==c){c.push('x');}
            let mut o=format!("source-oxo-{i}");while graph.atoms.iter().any(|a|a.id==o){o.push('x');}
            graph.atoms.extend([AtomV1 {id:c.clone(),atomic_number:6,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:1},AtomV1 {id:o.clone(),atomic_number:8,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:0}]);
            graph.bonds.extend([BondV1 {id:format!("source-acyl-N-{i}"),atoms:["source-N-core".into(),c.clone()],kind:BondKind::Single,dative_direction:None},BondV1 {id:format!("source-acyl-O-{i}"),atoms:[c.clone(),o.clone()],kind:BondKind::Double,dative_direction:None}]);
            graph.components[0].atoms.extend([c.clone(),o]);ports.push(c);
        }
        (ports,SourceCoreRole::ExternalCarbonylPorts)
    }else{(vec!["source-N-core".into();count],SourceCoreRole::CarbonylParentPorts)};
    graph.validate().map_err(invalid)?;
    let central_qualified=external.is_none()||central_frame.is_some()==!children.is_empty()&&central_frame.is_none_or(|m|m==super::super::plan::derived_residue_marks(central).0);
    let qualified=syntax&&central_qualified&&external.is_none_or(|(_,_,q)|q)&&frame.is_some()==(!children.is_empty()||external.is_some())&&frame.is_none_or(|m|m==super::super::plan::derived_residue_marks(word).0);
    Ok(Some(SourceCore {graph,ports,tail,qualified,general,role}))
}
