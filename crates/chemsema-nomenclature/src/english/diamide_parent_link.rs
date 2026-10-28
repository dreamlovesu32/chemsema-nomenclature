//! P-66.1.1.4.3/.5.2: counted actual amide N ports and complete mapped N children.
use super::*;
use crate::chemistry::FunctionalOccurrence as F;

#[derive(Debug,Clone)]
pub struct AmideLinkPort {pub nitrogen:String,pub carbonyl:String,pub parent_root:String}
// P-15.3.1.2.2/P-66.1.1.4: actual outward free valences on
// each successive N, distinct from the number of amide sites in the core.
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
enum AmideAttachmentArity {Monovalent,Divalent}
impl AmideAttachmentArity {
    fn count(self)->usize {match self {Self::Monovalent=>1,Self::Divalent=>2}}
}
/// Counted amide-link operation; the historical public type name is
/// retained for compatibility. `ports` and `parents` carry the actual count.
#[derive(Debug,Clone)]
pub struct DiamideParentLinkPlan {
    graph:ChemicalGraphV1,
    pub parents:Vec<AcidParentPort>,
    pub ports:Vec<AmideLinkPort>,
    amide:super::super::amide_plan::MappedAmidePlan,
    acyl:super::super::functional_acyl::MappedFunctionalAcyl,
    issues:Vec<NamingFailure>,
    arity:AmideAttachmentArity,
}
impl DiamideParentLinkPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    fn oxamide(&self)->bool {
        // P-66.1.1.4.5.2: the actual C2/O2 diacyl skeleton, not a
        // complete molecule label, selects the oxamide concatenated prefix.
        self.acyl.fragment.atoms.len()==4&&self.acyl.sites.len()==2
            &&self.acyl.fragment.atoms.iter().filter(|a|a.atomic_number==6).count()==2
    }
    // P-15.3.1.2.2.3: compare the successive N components, not
    // automorphism of the central acyl group. Temporary fragments expose
    // the same real N free valence and retain every original N child.
    fn azanediyl_branch_word(&self)->Result<Option<String>,NamingFailure> {
        let g=self.amide.graph();let core=self.acyl.fragment.atoms.iter().map(|a|a.id.clone()).collect::<BTreeSet<_>>();
        let allowed=g.atoms.iter().filter(|a|!core.contains(&a.id)).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
        let mut branches=Vec::new();
        for port in &self.ports {
            let mut ids=BTreeSet::new();let mut pending=vec![port.nitrogen.clone()];
            while let Some(id)=pending.pop(){if !allowed.contains(&id)||!ids.insert(id.clone()){continue;}pending.extend(adjacent(g,&id).into_iter().filter(|(id,_)|allowed.contains(*id)).map(|(id,_)|id.clone()));}
            let mut branch=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms:g.atoms.iter().filter(|a|ids.contains(&a.id)).cloned().collect(),bonds:g.bonds.iter().filter(|b|b.atoms.iter().all(|id|ids.contains(id))).cloned().collect(),components:vec![ComponentV1 {id:"N-link-component".into(),atoms:ids.into_iter().collect(),count:1}],stereo:vec![],assumptions:vec![]};
            branch.set_free_valence_topology(FreeValenceTopologyV1 {sites:vec![FreeValenceSiteV1 {atom:port.nitrogen.clone(),order:FreeValenceOrderV1::Single}]}).map_err(invalid)?;
            branch.validate().map_err(invalid)?;branches.push(branch);
        }
        if !branches[0].is_isomorphic_to(&branches[1]).map_err(invalid)? {return Ok(None);}
        let children=self.amide.nitrogen_children().iter().filter(|c|c.parent_atom==self.ports[0].nitrogen).cloned().collect::<Vec<_>>();
        Ok(Some(format!("{}azanediyl",MappedNamePlan::ordinary_n_prefix_stem(&children)?)))
    }
    pub(super) fn pin_issue(&self)->Option<NamingFailure> {
        parent_pin_issue(&self.parents).or_else(||self.issues.first().cloned()).or_else(||(!self.acyl.pin_is_resolved()).then(||NamingFailure::Unresolved {message:"central amino-acyl preferred-prefix qualification remains unresolved".into(),rule_area:"P-65.1.7/P-103".into(),causes:vec![]}))
    }
    // P-15.3.1.2.2.3/.4/P-66.1.1.4.5.2: proof that this
    // Preferred method is inapplicable is not a failed whole-molecule
    // choice. Other typed failures remain owned and must propagate.
    pub(super) fn preferred_method(&self)->crate::family::FamilyAttempt<()> {
        use crate::family::FamilyAttempt as A;
        if self.oxamide()&&self.arity==AmideAttachmentArity::Monovalent {
            return match self.azanediyl_branch_word() {Ok(None)=>A::NotApplicable,Ok(Some(_))=>A::Owned(Ok(())),Err(e)=>A::Owned(Err(e))};
        }
        A::Owned(Ok(()))
    }
    fn link(&self)->Result<(String,bool),NamingFailure> {
        // P-15.3.1.2.2.1/P-66.1.1.4.5.2: the central acyl
        // consumes one nitrilo valence, leaving two actual parent ports.
        if self.arity==AmideAttachmentArity::Divalent {
            let word=self.acyl.word()?;
            let word=if word.chars().all(|c|c.is_ascii_alphabetic()){word}else{let(a,b)=super::super::plan::derived_residue_marks(&word);format!("{a}{word}{b}")};
            let count=self.ports.iter().map(|p|&p.nitrogen).collect::<BTreeSet<_>>().len();
            return Ok((format!("{word}{}nitrilo",super::super::fundamentals::basic_numerical_term(count).map_err(invalid)?),true));
        }
        if self.oxamide(){if let Some(branch)=self.azanediyl_branch_word()? {let(open,close)=super::super::plan::derived_residue_marks(&branch);return Ok((format!("{}bis{open}{branch}{close}",self.acyl.word()?),true));}}
        let name=self.amide.render()?.name;
        let Some(stem)=name.strip_suffix('e') else{return Err(NamingFailure::Internal {message:"mapped diamide lacks final e".into()});};
        let word=format!("{stem}o");let complex=!self.amide.parent().substituents().is_empty()||!self.amide.nitrogen_children().is_empty()||word.chars().any(|c|!c.is_ascii_alphabetic());
        Ok((word,complex))
    }
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind==NameKind::Retained{return Err(unsupported("a complete diamide-linked multiplicative name is not a retained parent"));}
        let general_only=match self.preferred_method() {crate::family::FamilyAttempt::NotApplicable=>true,crate::family::FamilyAttempt::Owned(result)=>{result?;false}};
        if kind==NameKind::Preferred&&general_only{return Err(unsupported("unlike oxamide N components do not qualify for the concatenated Preferred method"));}
        let issue=self.pin_issue();if kind==NameKind::Preferred {if let Some(e)=&issue{return Err(e.clone());}}
        let (link,complex)=self.link()?;
        let mut named=NamingResult {name:multiplied_acid_name(&self.parents,&link,complex)?,kind:if issue.is_some()||general_only {NameKind::Systematic}else{NameKind::Preferred},language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions:vec![RuleDecision {rule_id:if self.oxamide(){"en.iupac2013.p-66.1.1.4.5.2.mapped-diamide-link"}else{"en.iupac2013.p-66.1.1.4.3.mapped-diamide-link"}.into(),source_section:if self.oxamide(){"P-66.1.1.4.5.2/P-15.3/P-45.1"}else{"P-66.1.1.4.3/P-15.3/P-45.1"}.into(),summary:"retained two distinct original amide N/carbonyl ports and proved the repeated acid parents before realizing their mapped central link".into()}],warnings:issue.map(|e|vec![format!("General construction available; PIN unavailable: {e:?}")]).unwrap_or_default()};
        if general_only {named.warnings.push("P-15.3.1.2.2.3/P-66.1.1.4.5.2: unlike successive N components retain a General amido construction; Preferred selection uses another method".into());}
        if self.amide.nitrogen_children().iter().any(|s|matches!(s.structure,super::super::plan::SubstituentStructure::Hydroxy {..}|super::super::plan::SubstituentStructure::ChalcogenEther {atomic_number:8,..})) {
            let acyl=self.amide.nitrogen_children().iter().any(super::super::plan::is_o_acyl_child);
            named.decisions.push(RuleDecision {rule_id:"en.iupac2013.p-68.3.1.1.1.mapped-amide-ports".into(),source_section:if acyl {"P-68.3.1.1.1.2/.3/.5"}else{"P-68.3.1.1.1.1/.3/.5"}.into(),summary:"retained the complete actual N-O modifier on each original amide N port while selecting the shared multiplicative amido method".into()});
        }
        Ok(named)
    }
}

// P-66.1.1.4.3/.5.2: direct link AST, with counted independent N sites.
// No generated whole name is used to admit the source graph.
pub(super) fn parse_core(body:&str)->Result<Option<SourceCore<'_>>,NamingFailure> {
    use super::super::organic_parser::{OrganicPrincipalAst as P,OrganicPrincipalGroupAtoms as B};
    let (word,tail,frame)=if let Some((w,t,m))=super::super::orthography::split_source_enclosure(body).map_err(invalid)? {(w,t,Some(m))}
        else {let Some(end)=body.find("amido").map(|i|i+5) else{return Ok(None);};(&body[..end],&body[end..],None)};
    let (graph,ports,qualified,general,complex)=if let Some((source_acyl,n_count,arity,children,n_qualified,n_general))=acyl_n_parts(word)? {
      let (acyl_word,acyl_frame)=if let Some((inner,rest,mark))=super::super::orthography::split_source_enclosure(source_acyl).map_err(invalid)? {if !rest.is_empty(){return Ok(None);}(inner,Some(mark))}else{(source_acyl,None)};
      if let Some(parsed)=super::super::p65_acyl_classes::parse_mapped_carboacyl(acyl_word)? {
        if parsed.sites.len()!=n_count{return Ok(None);}
        let mut graph=parsed.fragment.clone();graph.set_free_valence_topology(FreeValenceTopologyV1 {sites:vec![]}).map_err(invalid)?;
        let oxamide=graph.atoms.len()==4&&graph.atoms.iter().filter(|a|a.atomic_number==6).count()==2;
        let mut ports=Vec::new();
        for (i,(carbon,_)) in parsed.sites.iter().enumerate() {
            let n=format!("diamide-source-N-{i}");graph.atoms.push(AtomV1 {id:n.clone(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:2});
            graph.components[0].atoms.push(n.clone());graph.bonds.push(BondV1 {id:format!("diamide-source-link-{i}"),atoms:[carbon.clone(),n.clone()],kind:BondKind::Single,dative_direction:None});
            super::super::amine_plan::append_n_children(&mut graph,&n,&children,0)?;
            for _ in 0..arity.count(){ports.push(n.clone());}
        }
        // P-16.5.1.1: source acyl component frames are qualified
        // from their own AST, not from the subsequently selected amide.
        let inner_qualified=if oxamide {acyl_frame.is_none()}else {
            // General P-16.5 permits unambiguous omission for the simple
            // unsaturated acyl component; substitution stays explicitly scoped.
            (!parsed.compound||acyl_frame.is_some())&&acyl_frame.is_none_or(|m|m==super::super::plan::derived_residue_marks(acyl_word).0)
        };
        let q=parsed.qualified&&super::super::plan::amido_prefix::acyl_source_qualified(&parsed.acid_ast)?&&inner_qualified&&n_qualified;
        (graph,ports,q,parsed.general||n_general||(!oxamide&&arity==AmideAttachmentArity::Monovalent),true)
      }else if let Some((graph,ports,qualified))=compound_diamide_core(acyl_word)? {if n_count!=2||!children.is_empty(){return Ok(None);}let ports=ports.into_iter().flat_map(|n|(0..arity.count()).map(move |_|n.clone())).collect();(graph,ports,qualified&&acyl_frame.is_none(),true,true)}else{return Ok(None);}
    }else {
        let Some(stem)=word.strip_suffix('o').filter(|s|s.ends_with("amid")) else{return Ok(None);};
        let Some(ast)=super::super::organic_parser::parse_organic_ast(&format!("{stem}e"))? else{return Ok(None);};
        if !(matches!(&ast.principal,P::Amide {count} if *count>=2)||matches!(&ast.principal,P::ExternalAmide {locants} if locants.len()>=2)){return Ok(None);}
        let (graph,binding)=super::super::organic_parser::interpret_suffix_parent_ast(&ast)?;
        let Some(B::Amide {sites})=binding.filter(|b|matches!(b,B::Amide {sites} if sites.len()>=2)) else{return Ok(None);};
        let precursor=super::super::amide_plan::plan_amido_link_reference(&graph,&sites.iter().map(|(_,_,n)|n.clone()).collect())?;
        let qualified=precursor.as_ref().is_some_and(|p|p.source_numbering_qualified(ast.carbons,&sites));
        let oxamide=precursor.as_ref().is_some_and(|p|p.parent().graph().atoms.len()==6&&p.parent().numbering().len()==2);
        let complex=!ast.nitrogen_children.is_empty()||!ast.prefixes.is_empty()||!ast.parent_multiple_bonds.is_empty()||word.chars().any(|c|!c.is_ascii_alphabetic());
        (graph,sites.into_iter().map(|(_,_,n)|n).collect(),qualified&&!ast.unqualified_syntax,ast.general_form||oxamide,complex)
    };
    graph.validate().map_err(invalid)?;
    // P-16: oxalylbis(azanediyl) is compound; ordinary unsubstituted
    // alkanediamido is simple. Locants/substitution retain enclosure.
    let qualified=qualified&&frame.is_some()==complex&&frame.is_none_or(|m|m==super::super::plan::derived_residue_marks(word).0);
    Ok(Some(SourceCore {graph,ports,tail,qualified,general,role:SourceCoreRole::AmidoPorts}))
}

// P-15.3/P-66: actual identical N-component modifiers use the
// existing monovalent carbon N-child grammar; do not parse a whole answer.
fn acyl_n_parts(word:&str)->Result<Option<(&str,usize,AmideAttachmentArity,Vec<super::super::amine_parser::AmineNSubstituentAst>,bool,bool)>,NamingFailure> {
    use super::super::amine_parser::AmineNSubstituentAst as N;
    let mut depth=0usize;
    for (i,c) in word.char_indices() {
        // P-15.3.1.2.2.1/P-16: simple nitrilo uses basic di/tri;
        // source interpretation counts N sites before duplicating their ports.
        if depth==0 {
            if let Some((count,term))=super::super::orthography::source_multipliers(&word[i..]).into_iter().find(|(n,t)|*n>=2&&!t.is_empty()&&word[i..].strip_prefix(*t)==Some("nitrilo")) {
                let qualified=term==super::super::fundamentals::basic_numerical_term(count).map_err(invalid)?;
                return Ok(Some((&word[..i],count,AmideAttachmentArity::Divalent,vec![],qualified,false)));
            }
        }
        if depth==0 {if let Some((count,term))=super::super::orthography::source_multipliers(&word[i..]).into_iter().find(|(n,t)| {
            *n>=2&&!t.is_empty()&&word[i..].strip_prefix(*t).is_some_and(|tail|matches!(tail.chars().next(),Some('('| '['|'{')))
        }) {
            let Some((unit,rest,mark))=super::super::orthography::split_source_enclosure(&word[i+term.len()..]).map_err(invalid)? else{return Ok(None);};
            if !rest.is_empty(){return Ok(None);}
            if unit=="nitrilo" {return Ok(Some((&word[..i],count,AmideAttachmentArity::Divalent,vec![],false,false)));}
            let Some(modifier)=unit.strip_suffix("azanediyl") else{return Ok(None);};
            let syntax=term==super::super::fundamentals::complex_numerical_term(count).map_err(invalid)?&&mark==super::super::plan::derived_residue_marks(unit).0;
            if modifier.is_empty(){return Ok(Some((&word[..i],count,AmideAttachmentArity::Monovalent,vec![],syntax,false)));}
            let Some(parsed)=super::super::amine_parser::group_units(modifier,1)? else{return Ok(None);};
            if parsed.nodes.len()!=1||parsed.nodes.iter().any(|n|!matches!(n,N::Alkyl {..}|N::Phenyl|N::CarbonRing {..}|N::Hydrocarbyl {..}|N::Hydroxy|N::Oxy {..}|N::Acyloxy {..})){return Ok(None);}
            return Ok(Some((&word[..i],count,AmideAttachmentArity::Monovalent,parsed.nodes,syntax&&parsed.syntax_qualified,parsed.general_form)));
        }
        }
        match c {'('| '['|'{' =>depth+=1,')'|']'|'}'=>depth=depth.saturating_sub(1),_=>{}}
    }
    Ok(None)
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

// P-15.3/P-45/P-66: bind N ports to the same actual amide centre.
// Cutting its amide N atoms preserves O/other bridges inside the centre;
// ordinary amino branches are not additional amide attachment slots.
fn amide_parent_port_groups(g:&ChemicalGraphV1,senior_paths:&[Vec<String>])
    ->Result<Vec<Vec<super::super::preferred::P451ParentBoundary>>,NamingFailure> {
    let ns=g.atoms.iter().filter(|n|n.atomic_number==7&&n.implicit_hydrogens<=1
        &&adjacent(g,&n.id).len()+usize::from(n.implicit_hydrogens)==3
        &&adjacent(g,&n.id).iter().any(|(root,_)|super::super::plan::cross_n_acid::is_acyl_attachment(g,root,&n.id))).collect::<Vec<_>>();
    let cut=ns.iter().map(|n|n.id.clone()).collect::<BTreeSet<_>>();
    let mut visited=cut.clone();let mut groups=Vec::new();
    for a in &g.atoms {
        if visited.contains(&a.id){continue;}
        let mut core=BTreeSet::new();let mut pending=vec![a.id.clone()];
        while let Some(id)=pending.pop(){if cut.contains(&id)||!core.insert(id.clone()){continue;}
            pending.extend(adjacent(g,&id).into_iter().filter(|(id,_)|!cut.contains(*id)).map(|(id,_)|id.clone()));}
        visited.extend(core.iter().cloned());
        let ports=ns.iter().filter(|n|adjacent(g,&n.id).iter().any(|(c,_)|core.contains(*c)&&super::super::plan::cross_n_acid::is_acyl_attachment(g,c,&n.id))).collect::<Vec<_>>();
        if ports.len()<2{continue;}
        let mut eligible=Vec::new();
        for n in ports {
            let roots=adjacent(g,&n.id).into_iter().filter(|(root,k)|*k==BondKind::Single&&!core.contains(*root)
                &&g.atoms.iter().any(|a|&a.id==*root&&a.atomic_number==6)
                &&senior_paths.iter().any(|path|path.contains(*root))).collect::<Vec<_>>();
            if !roots.is_empty(){eligible.push((n,roots));}
        }
        // P-45.1/P-66.1.1.4: establish independent participating N
        // sites before diagnosing unresolved polyvalence in this method.
        // One participating N belongs to a different link operation.
        if eligible.len()<2{continue;}
        // P-15.3.1.2.2.3/P-45.1.2: equal successive arities form
        // candidate groups. Other N sites stay in the complete centre;
        // a 2+2+1 centre still has a legitimate four-parent candidate.
        let mut by_arity=std::collections::BTreeMap::<usize,(usize,Vec<super::super::preferred::P451ParentBoundary>)>::new();
        for (n,roots) in eligible {
            let (sites,group)=by_arity.entry(roots.len()).or_default();*sites+=1;
            for (root,_) in roots {group.push(super::super::preferred::P451ParentBoundary {root:root.clone(),central_atom:n.id.clone()});}
        }
        groups.extend(by_arity.into_values().filter(|(sites,_)|*sites>=2).map(|(_,group)|group));
    }
    Ok(groups)
}
pub(super) fn plan(original:&ChemicalGraphV1)->Result<Option<DiamideParentLinkPlan>,NamingFailure> {
    original.validate().map_err(invalid)?;crate::engine::validate_public_graph_semantics(original)?;
    // P-66.1.1.4.3: each independent N port replaces one actual H
    // in its closed amide reference. Carbon N children remain mapped;
    // a ring/shared N is a different operation.
    if original.components.len()!=1||original.components[0].count!=1||!original.stereo.is_empty()
        ||original.atoms.iter().any(|a|a.formal_charge!=0||a.isotope.is_some()||a.radical!=RadicalState::None)
        ||!original.free_valence_topology().map_err(invalid)?.sites.is_empty()
        ||original.atoms.iter().filter(|a|a.atomic_number==7&&a.implicit_hydrogens<=1&&adjacent(original,&a.id).len()+usize::from(a.implicit_hydrogens)==3).count()<2{return Ok(None);}
    let normalized=crate::chemistry::normalized_benzene_representation(original).map_err(invalid)?;let g=&normalized;
    let facts=crate::chemistry::functional_occurrences(g).map_err(invalid)?;
    if super::super::plan::has_noncarbon_oxoacid(g)||super::super::plan::principal_functional_class(g,&facts)!=Some("acids"){return Ok(None);}
    let acids=facts.iter().filter_map(|f|match f {F::Carboxyl {carbon,..}=>Some(carbon),_=>None}).collect::<BTreeSet<_>>();if acids.len()<2{return Ok(None);}
    super::super::plan::check_mapped_atom_budget(g.atoms.len())?;
    let Some(senior_paths)=super::super::plan::cross_n_acid::senior_acid_paths(g)?else{return Ok(None);};
    let port_groups=amide_parent_port_groups(g,&senior_paths)?;
    let mut plans=Vec::new();
    for d in super::super::preferred::p45_1_repeated_parents_at_port_groups(g,&port_groups).map_err(invalid)? {
        if d.occurrence_atom_ids.len()<2||d.linking_bond_kind!=BondKind::Single {continue;}
        let center=d.center_atom_ids.iter().cloned().collect::<BTreeSet<_>>();
        let mut ports=Vec::new();
        for ids in &d.occurrence_atom_ids {
            let root=&ids[0];if acids.contains(root)||!g.atoms.iter().any(|a|&a.id==root&&a.atomic_number==6){break;}
            let ns=adjacent(g,root).into_iter().filter_map(|(id,k)|g.atoms.iter().find(|a|&a.id==id&&a.atomic_number==7&&a.implicit_hydrogens<=1&&center.contains(id)&&k==BondKind::Single)).collect::<Vec<_>>();
            let [n]=ns.as_slice() else{break;};let links=adjacent(g,&n.id);
            // Actual N-OH/O-organyl/O-acyl is a complete third ligand,
            // not a reason to erase this eligible primary-amide centre.
            if links.len()+usize::from(n.implicit_hydrogens)!=3||links.iter().any(|(id,k)|*k!=BondKind::Single||!g.atoms.iter().any(|a|&a.id==*id&&matches!(a.atomic_number,6|8))){break;}
            let carbon=links.iter().find_map(|(id,_)|(center.contains(*id)&&facts.iter().any(|f|matches!(f,F::Carbonyl {carbon,..} if carbon==*id))).then_some((*id).clone()));
            let Some(carbonyl)=carbon else{break;};
            ports.push(AmideLinkPort {nitrogen:n.id.clone(),carbonyl,parent_root:root.clone()});
        }
        if ports.len()!=d.occurrence_atom_ids.len(){continue;}
        let ns=ports.iter().map(|p|p.nitrogen.clone()).collect::<BTreeSet<_>>();
        let sites=ports.iter().map(|p|p.carbonyl.clone()).collect::<BTreeSet<_>>();
        if ns.len()<2||sites.len()!=ns.len(){continue;}
        let per_n=ns.iter().map(|n|ports.iter().filter(|p|&p.nitrogen==n).count()).collect::<BTreeSet<_>>();
        let arity=match per_n.iter().copied().collect::<Vec<_>>().as_slice() {[1]=>AmideAttachmentArity::Monovalent,[2]=>AmideAttachmentArity::Divalent,_=>continue};
        let Some(parents)=acid_parent_ports(g,&d)? else{continue;};
        // P-44 precedes constructing a P-45 central word. An O-child
        // with a senior acid must not be blocked by an irrelevant amide ref.
        if !parents.iter().all(|p| {
            let ids=p.parent.numbering().iter().map(|a|a.atom.as_str()).collect::<BTreeSet<_>>();
            senior_paths.iter().any(|path|path.iter().map(String::as_str).collect::<BTreeSet<_>>()==ids)
        }) {continue;}
        let reference=capped_fragment(g,&d.center_atom_ids,&ports.iter().map(|p|p.nitrogen.as_str()).collect::<Vec<_>>())?;
        let missing=||NamingFailure::Unresolved {message:"larger repeated-parent N candidate has an unrepresented complete central amide/acyl operation".into(),rule_area:"P-15.3.1.2.2.3/P-44/P-45.1.2/P-66.1.1.4".into(),causes:vec![]};
        let Some(amide)=super::super::amide_plan::plan_amido_link_reference(&reference,&ns)? else{if arity==AmideAttachmentArity::Divalent{return Err(missing());}continue;};
        if amide.parent().groups().iter().filter(|p|p.role==GroupRole::PrincipalAmide).count()!=ns.len(){if arity==AmideAttachmentArity::Divalent{return Err(missing());}continue;}
        // P-65.1.7/P-66: expose these same actual carbonyl sites in
        // the General acyl reference; retain every other core atom/bond.
        let mut fragment=amide.parent().graph().clone();
        fragment.atoms.retain(|a|!ns.contains(&a.id));fragment.bonds.retain(|b|b.atoms.iter().all(|id|!ns.contains(id)));fragment.components[0].atoms.retain(|id|!ns.contains(id));
        fragment.set_free_valence_topology(FreeValenceTopologyV1 {sites:sites.iter().map(|id|FreeValenceSiteV1 {atom:id.clone(),order:FreeValenceOrderV1::Single}).collect()}).map_err(invalid)?;
        let Some(acyl)=super::super::functional_acyl::plan_functional_acyl(&fragment)? else{if arity==AmideAttachmentArity::Divalent{return Err(missing());}continue;};
        if !acyl.all_oxo()||acyl.sites.len()!=ns.len(){if arity==AmideAttachmentArity::Divalent{return Err(missing());}continue;}
        let Some(issues)=super::super::plan::cross_n_acid::preferred_issues(g)?else{return Err(NamingFailure::Unresolved {message:"actual multi-N acid arms lack complete original parent qualification".into(),rule_area:"P-41/P-44/P-103".into(),causes:vec![]});};
        plans.push(DiamideParentLinkPlan {graph:original.clone(),parents,ports,amide,acyl,issues,arity});
    }
    // P-45.1.2: an eligible larger repeated-parent count precedes
    // a partial construction retaining another same-class acid in its centre.
    if let Some(count)=plans.iter().map(|p|p.parents.len()).max(){plans.retain(|p|p.parents.len()==count);}
    if plans.len()>1{return Err(NamingFailure::Unresolved {message:"several eligible actual diamide/acid-parent decompositions require further comparison".into(),rule_area:"P-45.1/P-66.1.1.4.3".into(),causes:vec![]});}
    Ok(plans.pop())
}

#[cfg(test)]
mod typed_port_tests {
    use super::*;
    #[test]
    fn one_participating_n_does_not_claim_a_multi_n_link() {
        let g=crate::smiles::parse_smiles("O=C(O)CCCCN(CCCCC(=O)O)C(=O)CCC(=O)NC").unwrap();
        let cs=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect::<Vec<_>>();
        let paths=vec![cs[..5].to_vec(),cs[5..10].to_vec()];
        assert!(amide_parent_port_groups(&g,&paths).unwrap().is_empty());
    }
    #[test]
    fn unlike_n_arities_do_not_claim_uniform_concatenation() {
        let g=crate::smiles::parse_smiles("O=C(O)CCCCN(CCCCC(=O)O)C(=O)CCC(=O)NCCCCC(=O)O").unwrap();
        let cs=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect::<Vec<_>>();
        let paths=vec![cs[..5].to_vec(),cs[5..10].to_vec(),cs[14..].to_vec()];
        assert!(amide_parent_port_groups(&g,&paths).unwrap().is_empty());
    }
    #[test]
    fn ordinary_anilino_arm_is_not_a_primary_amide_port() {
        let g=crate::smiles::parse_smiles("O=C(O)c1ccc(NC(=O)C(Nc2ccc(C(=O)O)cc2)CC(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
        let ns=g.atoms.iter().filter(|a|a.atomic_number==7).map(|a|a.id.clone()).collect::<Vec<_>>();
        // All C roots are eligible for this role-only check; the two
        // terminal amide N atoms are N0/N2, the middle N1 is anilino.
        let groups=amide_parent_port_groups(&g,&[g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect()]).unwrap();
        assert_eq!(groups.len(),1);
        let actual=groups[0].iter().map(|p|p.central_atom.clone()).collect::<BTreeSet<_>>();
        assert_eq!(actual,BTreeSet::from([ns[0].clone(),ns[2].clone()]));
    }
}
