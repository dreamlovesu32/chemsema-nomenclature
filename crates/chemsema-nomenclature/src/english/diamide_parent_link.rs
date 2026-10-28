//! P-66.1.1.4.3/.5.2: two real primary-amide N ports linking acid parents.
use super::*;
use crate::chemistry::FunctionalOccurrence as F;

#[derive(Debug,Clone)]
pub struct AmideLinkPort {pub nitrogen:String,pub carbonyl:String,pub parent_root:String}
#[derive(Debug,Clone)]
pub struct DiamideParentLinkPlan {
    graph:ChemicalGraphV1,
    pub parents:Vec<AcidParentPort>,
    pub ports:Vec<AmideLinkPort>,
    amide:MappedNamePlan,
    acyl:super::super::functional_acyl::MappedFunctionalAcyl,
}
impl DiamideParentLinkPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    fn oxamide(&self)->bool {
        // P-66.1.1.4.5.2: the actual C2/O2 diacyl skeleton, not a
        // complete molecule label, selects the oxamide concatenated prefix.
        self.acyl.fragment.atoms.len()==4&&self.acyl.sites.len()==2
            &&self.acyl.fragment.atoms.iter().filter(|a|a.atomic_number==6).count()==2
    }
    pub(super) fn pin_issue(&self)->Option<NamingFailure> {
        parent_pin_issue(&self.parents).or_else(||(!self.acyl.pin_is_resolved()).then(||NamingFailure::Unresolved {message:"central amino-acyl preferred-prefix qualification remains unresolved".into(),rule_area:"P-65.1.7/P-103".into(),causes:vec![]}))
    }
    fn link(&self)->Result<(String,bool),NamingFailure> {
        if self.oxamide(){return Ok((format!("{}bis(azanediyl)",self.acyl.word()?),true));}
        let name=self.amide.render()?.name;
        let Some(stem)=name.strip_suffix('e') else{return Err(NamingFailure::Internal {message:"mapped diamide lacks final e".into()});};
        let word=format!("{stem}o");let complex=!self.amide.substituents().is_empty()||word.chars().any(|c|!c.is_ascii_alphabetic());
        Ok((word,complex))
    }
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind==NameKind::Retained{return Err(unsupported("a complete diamide-linked multiplicative name is not a retained parent"));}
        let issue=self.pin_issue();if kind==NameKind::Preferred {if let Some(e)=&issue{return Err(e.clone());}}
        let (link,complex)=self.link()?;
        Ok(NamingResult {name:multiplied_acid_name(&self.parents,&link,complex)?,kind:if issue.is_some(){NameKind::Systematic}else{NameKind::Preferred},language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions:vec![RuleDecision {rule_id:if self.oxamide(){"en.iupac2013.p-66.1.1.4.5.2.mapped-diamide-link"}else{"en.iupac2013.p-66.1.1.4.3.mapped-diamide-link"}.into(),source_section:if self.oxamide(){"P-66.1.1.4.5.2/P-15.3/P-45.1"}else{"P-66.1.1.4.3/P-15.3/P-45.1"}.into(),summary:"retained two distinct original amide N/carbonyl ports and proved the repeated acid parents before realizing their mapped central link".into()}],warnings:issue.map(|e|vec![format!("General construction available; PIN unavailable: {e:?}")]).unwrap_or_default()})
    }
}

// P-66.1.1.4.3/.5.2: direct link AST, with two independent N sites.
// No generated whole name is used to admit the source graph.
pub(super) fn parse_core(body:&str)->Result<Option<SourceCore<'_>>,NamingFailure> {
    use super::super::organic_parser::{OrganicPrincipalAst as P,OrganicPrincipalGroupAtoms as B};
    let (word,tail,frame)=if let Some((w,t,m))=super::super::orthography::split_source_enclosure(body).map_err(invalid)? {(w,t,Some(m))}
        else {let Some(end)=body.find("amido").map(|i|i+5) else{return Ok(None);};(&body[..end],&body[end..],None)};
    let (graph,ports,qualified,general,complex)=if let Some(source_acyl)=word.strip_suffix("bis(azanediyl)") {
      let (acyl_word,acyl_frame)=if let Some((inner,rest,mark))=super::super::orthography::split_source_enclosure(source_acyl).map_err(invalid)? {if !rest.is_empty(){return Ok(None);}(inner,Some(mark))}else{(source_acyl,None)};
      if let Some(parsed)=super::super::p65_acyl_classes::parse_mapped_carboacyl(acyl_word)? {
        if parsed.sites.len()!=2{return Ok(None);}
        let mut graph=parsed.fragment.clone();graph.set_free_valence_topology(FreeValenceTopologyV1 {sites:vec![]}).map_err(invalid)?;
        let oxamide=graph.atoms.len()==4&&graph.atoms.iter().filter(|a|a.atomic_number==6).count()==2;
        let mut ports=Vec::new();
        for (i,(carbon,_)) in parsed.sites.iter().enumerate() {
            let n=format!("diamide-source-N-{i}");graph.atoms.push(AtomV1 {id:n.clone(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:2});
            graph.components[0].atoms.push(n.clone());graph.bonds.push(BondV1 {id:format!("diamide-source-link-{i}"),atoms:[carbon.clone(),n.clone()],kind:BondKind::Single,dative_direction:None});ports.push(n);
        }
        // P-16.5.1.1: source acyl component frames are qualified
        // from their own AST, not from the subsequently selected amide.
        let inner_qualified=if oxamide {acyl_frame.is_none()}else {
            // General P-16.5 permits unambiguous omission for the simple
            // unsaturated acyl component; substitution stays explicitly scoped.
            (!parsed.compound||acyl_frame.is_some())&&acyl_frame.is_none_or(|m|m==super::super::plan::derived_residue_marks(acyl_word).0)
        };
        let q=parsed.qualified&&super::super::plan::amido_prefix::acyl_source_qualified(&parsed.acid_ast)?&&inner_qualified;
        (graph,ports,q,parsed.general||!oxamide,true)
      }else if let Some((graph,ports,qualified))=compound_diamide_core(acyl_word)? {(graph,ports,qualified&&acyl_frame.is_none(),true,true)}else{return Ok(None);}
    }else {
        let Some(stem)=word.strip_suffix('o').filter(|s|s.ends_with("amid")) else{return Ok(None);};
        let Some(ast)=super::super::organic_parser::parse_organic_ast(&format!("{stem}e"))? else{return Ok(None);};
        if !ast.nitrogen_children.is_empty()||!(matches!(&ast.principal,P::Amide {count:2})||matches!(&ast.principal,P::ExternalAmide {locants} if locants.len()==2)){return Ok(None);}
        let (graph,binding)=super::super::organic_parser::interpret_suffix_parent_ast(&ast)?;
        let Some(B::Amide {sites})=binding.filter(|b|matches!(b,B::Amide {sites} if sites.len()==2)) else{return Ok(None);};
        let carbons=sites.iter().map(|(c,_,_)|c.clone()).collect();
        let qualified=if let Some(p)=super::super::plan::plan_amido_reference(&graph,&carbons)?.and_then(|p|p.structure) {super::super::plan::source_parent_plan_qualified(&p,&graph,ast.carbons)}else{false};
        let oxamide=graph.atoms.len()==6&&graph.atoms.iter().filter(|a|a.atomic_number==6).count()==2;
        let complex=!ast.prefixes.is_empty()||!ast.parent_multiple_bonds.is_empty()||word.chars().any(|c|!c.is_ascii_alphabetic());
        (graph,sites.into_iter().map(|(_,_,n)|n).collect(),qualified&&!ast.unqualified_syntax,ast.general_form||oxamide,complex)
    };
    graph.validate().map_err(invalid)?;
    // P-16: oxalylbis(azanediyl) is compound; ordinary unsubstituted
    // alkanediamido is simple. Locants/substitution retain enclosure.
    let qualified=qualified&&frame.is_some()==complex&&frame.is_none_or(|m|m==super::super::plan::derived_residue_marks(word).0);
    Ok(Some(SourceCore {graph,ports,tail,qualified,general}))
}

// P-65.1.7.1/P-66.1.1.4.3 method2: compound General linking
// groups such as 1,4-dioxobutane-1,4-diyl express the same two actual
// carbonyl ports. Transform typed oxo/free-valence sites to the private
// primary-amide AST; every other substituent is retained. No C20 limit.
fn compound_diamide_core(word:&str)->Result<Option<(ChemicalGraphV1,Vec<String>,bool)>,NamingFailure> {
    use super::super::organic_parser::{OrganicPrincipalAst as P,OrganicPrincipalGroupAtoms as B,OrganicPrefixAst as X};
    let Some(before)=word.strip_suffix("-diyl") else{return Ok(None);};let Some((hydride,locants))=before.rsplit_once('-') else{return Ok(None);};
    let Some(mut ast)=super::super::organic_parser::parse_organic_ast(hydride)? else{return Ok(None);};
    if ast.principal!=P::Hydride||!matches!(ast.family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)||ast.carbons<2{return Ok(None);}
    let Ok(sites)=locants.split(',').map(str::parse::<usize>).collect::<Result<Vec<_>,_>>() else{return Ok(None);};
    if sites.len()!=2||sites.iter().any(|n|*n==0||*n>ast.carbons)||sites[0]==sites[1]{return Ok(None);}
    let end_sites=BTreeSet::from([1,ast.carbons]);
    if sites.iter().copied().collect::<BTreeSet<_>>()!=end_sites{return Ok(None);}
    if end_sites.iter().any(|site|ast.prefixes.iter().filter(|p|matches!(p,X::Oxo {locant} if locant==site)).count()!=1){return Ok(None);}
    let syntax=!ast.unqualified_syntax&&locants==format!("1,{}",ast.carbons);
    ast.prefixes.retain(|p|!matches!(p,X::Oxo {locant} if end_sites.contains(locant)));ast.principal=P::Amide {count:2};
    let (graph,binding)=super::super::organic_parser::interpret_suffix_parent_ast(&ast)?;
    let Some(B::Amide {sites})=binding.filter(|b|matches!(b,B::Amide {sites} if sites.len()==2)) else{return Ok(None);};
    let carbons=sites.iter().map(|(c,_,_)|c.clone()).collect();
    let qualified=if let Some(p)=super::super::plan::plan_amido_reference(&graph,&carbons)?.and_then(|p|p.structure) {super::super::plan::source_parent_plan_qualified(&p,&graph,ast.carbons)}else{false};
    Ok(Some((graph,sites.into_iter().map(|(_,_,n)|n).collect(),syntax&&qualified)))
}

pub(super) fn plan(original:&ChemicalGraphV1)->Result<Option<DiamideParentLinkPlan>,NamingFailure> {
    original.validate().map_err(invalid)?;crate::engine::validate_public_graph_semantics(original)?;
    // P-66.1.1.4.3: each primary-amide link port retains one N-H;
    // a ring/shared N or an N-substituted port has a different operation.
    if original.components.len()!=1||original.components[0].count!=1||!original.stereo.is_empty()
        ||original.atoms.iter().any(|a|a.formal_charge!=0||a.isotope.is_some()||a.radical!=RadicalState::None)
        ||!original.free_valence_topology().map_err(invalid)?.sites.is_empty()
        ||original.atoms.iter().filter(|a|a.atomic_number==7&&a.implicit_hydrogens==1&&adjacent(original,&a.id).len()==2).count()<2{return Ok(None);}
    let normalized=crate::chemistry::normalized_benzene_representation(original).map_err(invalid)?;let g=&normalized;
    let facts=crate::chemistry::functional_occurrences(g).map_err(invalid)?;
    if super::super::plan::has_noncarbon_oxoacid(g)||super::super::plan::principal_functional_class(g,&facts)!=Some("acids"){return Ok(None);}
    let acids=facts.iter().filter_map(|f|match f {F::Carboxyl {carbon,..}=>Some(carbon),_=>None}).collect::<BTreeSet<_>>();if acids.len()<2{return Ok(None);}
    super::super::plan::check_mapped_atom_budget(g.atoms.len())?;
    let mut plans=Vec::new();
    for d in super::super::preferred::p45_1_discover_repeated_parent_decompositions(g).map_err(invalid)? {
        if d.occurrence_atom_ids.len()!=2||d.linking_bond_kind!=BondKind::Single {continue;}
        let center=d.center_atom_ids.iter().cloned().collect::<BTreeSet<_>>();
        if acids.iter().any(|id|center.contains(*id)){continue;}
        let mut ports=Vec::new();
        for ids in &d.occurrence_atom_ids {
            let root=&ids[0];if acids.contains(root)||!g.atoms.iter().any(|a|&a.id==root&&a.atomic_number==6){break;}
            let ns=adjacent(g,root).into_iter().filter_map(|(id,k)|g.atoms.iter().find(|a|&a.id==id&&a.atomic_number==7&&a.implicit_hydrogens==1&&center.contains(id)&&k==BondKind::Single)).collect::<Vec<_>>();
            let [n]=ns.as_slice() else{break;};let links=adjacent(g,&n.id);
            if links.len()!=2||links.iter().any(|(_,k)|*k!=BondKind::Single){break;}
            let carbon=links.iter().find_map(|(id,_)|(center.contains(*id)&&facts.iter().any(|f|matches!(f,F::Carbonyl {carbon,..} if carbon==*id))).then_some((*id).clone()));
            let Some(carbonyl)=carbon else{break;};
            ports.push(AmideLinkPort {nitrogen:n.id.clone(),carbonyl,parent_root:root.clone()});
        }
        if ports.len()!=2||ports[0].nitrogen==ports[1].nitrogen||ports[0].carbonyl==ports[1].carbonyl{continue;}
        let reference=capped_fragment(g,&d.center_atom_ids,&ports.iter().map(|p|p.nitrogen.as_str()).collect::<Vec<_>>())?;
        let sites=ports.iter().map(|p|p.carbonyl.clone()).collect::<BTreeSet<_>>();
        let Some(amide)=super::super::plan::plan_amido_reference(&reference,&sites)?.and_then(|p|p.structure) else{continue;};
        if amide.groups().iter().filter(|p|p.role==GroupRole::PrincipalAmide).count()!=2{continue;}
        // P-65.1.7/P-66: expose these same two carbonyl sites in
        // the General acyl reference; retain every other core atom/bond.
        let mut fragment=reference.clone();let ns=ports.iter().map(|p|p.nitrogen.clone()).collect::<BTreeSet<_>>();
        fragment.atoms.retain(|a|!ns.contains(&a.id));fragment.bonds.retain(|b|b.atoms.iter().all(|id|!ns.contains(id)));fragment.components[0].atoms.retain(|id|!ns.contains(id));
        fragment.set_free_valence_topology(FreeValenceTopologyV1 {sites:sites.iter().map(|id|FreeValenceSiteV1 {atom:id.clone(),order:FreeValenceOrderV1::Single}).collect()}).map_err(invalid)?;
        let Some(acyl)=super::super::functional_acyl::plan_functional_acyl(&fragment)? else{continue;};
        if !acyl.all_oxo()||acyl.sites.len()!=2{continue;}
        let Some(parents)=acid_parent_ports(g,&d)? else{continue;};
        plans.push(DiamideParentLinkPlan {graph:original.clone(),parents,ports,amide,acyl});
    }
    if plans.len()>1{return Err(NamingFailure::Unresolved {message:"several eligible actual diamide/acid-parent decompositions require further comparison".into(),rule_area:"P-45.1/P-66.1.1.4.3".into(),causes:vec![]});}
    Ok(plans.pop())
}
