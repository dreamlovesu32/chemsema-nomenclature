//! P-68.3.1.1.1.2: actual functional-parent ports over shared carbon plans.
use super::plan::{MappedNamePlan,ParentFamily,GroupRole,SubstituentAttachment};
use crate::graph::*;
use crate::{NamingFailure,NamingResult,NameKind,NamingLanguage,RuleSetId};
use std::collections::BTreeSet;
#[derive(Debug,Clone)]
pub struct FunctionalPort {pub nitrogen:String,pub oxygen:String,pub carbon:String}
#[derive(Debug,Clone)]
enum CarbonLink {Single(SubstituentAttachment),Multiple(MappedNamePlan)}
#[derive(Debug,Clone)]
pub struct HydroxylamineLinkPlan {graph:ChemicalGraphV1,ports:Vec<FunctionalPort>,carbon:CarbonLink}
fn invalid(message:&str)->NamingFailure {NamingFailure::InvalidInput {message:message.into()}}
fn unsupported(message:&str)->NamingFailure {NamingFailure::Unsupported {feature:message.into(),rule_area:"P-68.3.1.1.1.2 functional-parent links".into()}}
fn adjacent<'a>(g:&'a ChemicalGraphV1,id:&str)->Vec<(&'a String,BondKind)> {
    g.bonds.iter().filter(|b|b.atoms.iter().any(|a|a==id)).map(|b|(if b.atoms[0]==id {&b.atoms[1]}else{&b.atoms[0]},b.kind)).collect()
}
// P-68.3.1.1.1.2/P-12.4: this exact structural domain has only
// actual NH2-O-C ports. All other functions and attachment patterns keep
// their owners; no atom is replaced in the original molecule.
pub fn plan_hydroxylamine_links(g:&ChemicalGraphV1)->Result<Option<HydroxylamineLinkPlan>,NamingFailure> {
    g.validate().map_err(|e|invalid(&e))?;
    crate::engine::validate_public_graph_semantics(g)?;
    if g.components.len()!=1||g.components[0].count!=1||!g.stereo.is_empty()
        ||g.atoms.iter().any(|a|a.formal_charge!=0||a.isotope.is_some()||a.radical!=RadicalState::None)
        ||!g.free_valence_topology().map_err(|e|invalid(&e))?.sites.is_empty() {return Ok(None);}
    let ns=g.atoms.iter().filter(|a|a.atomic_number==7).collect::<Vec<_>>();if ns.is_empty(){return Ok(None);}
    // P-41/P-68: selecting this functional parent cannot erase a
    // real acid, alcohol, carbonyl or other senior function in its link.
    let facts=crate::chemistry::functional_occurrences(g).map_err(|e|invalid(&e))?;
    let rank=super::preferred::p41_seniority_class_rank("amines").expect("amine class registered");
    if super::plan::principal_functional_class(g,&facts).is_some_and(|c|super::preferred::p41_seniority_class_rank(c).is_some_and(|r|r<rank))||!super::acyl_class_plan::acyl_class_occurrences(g)?.is_empty(){return Ok(None);}
    let mut ports=Vec::new();let mut used=BTreeSet::new();
    for n in ns {
        let links=adjacent(g,&n.id);let [(oxygen,BondKind::Single)]=links.as_slice() else{return Ok(None);};
        if n.implicit_hydrogens!=2 {return Ok(None);}
        let Some(o)=g.atoms.iter().find(|a|&a.id==*oxygen&&a.atomic_number==8&&a.implicit_hydrogens==0) else{return Ok(None);};
        let links=adjacent(g,&o.id);if links.len()!=2||links.iter().any(|(_,b)|*b!=BondKind::Single)||!used.insert(o.id.clone()){return Ok(None);}
        let Some(c)=links.iter().find(|(id,_)|**id!=n.id).map(|(id,_)|*id) else{return Ok(None);};
        if !g.atoms.iter().any(|a|&a.id==c&&a.atomic_number==6) {return Ok(None);}
        // P-68.3.1.1.1.2: O-acyl uses the pseudoketone operation,
        // not a hydrocarbyl functional-parent link.
        if adjacent(g,c).iter().any(|(id,k)|*k==BondKind::Double&&g.atoms.iter().any(|a|&a.id==*id&&a.atomic_number==8)){return Ok(None);}
        ports.push(FunctionalPort {nitrogen:n.id.clone(),oxygen:o.id.clone(),carbon:c.clone()});
    }
    super::plan::check_mapped_atom_budget(g.atoms.len())?;
    let carbon=if ports.len()==1 {
        let p=&ports[0];let allowed=g.atoms.iter().filter(|a|a.id!=p.oxygen&&a.id!=p.nitrogen).map(|a|a.id.clone()).collect();
        let Some(child)=super::rooted_residue::carbon_child(g,&p.oxygen,&p.carbon,&allowed,0)? else{return Err(unsupported("actual O-organyl functional parent lacks a resolved complete rooted carbon plan"));};
        CarbonLink::Single(child)
    }else{
        // P-29.3.2/.3/P-68: equivalent O ports become OH only in a
        // private reference. Shared parent selection retains every port.
        let removed=ports.iter().map(|p|p.nitrogen.clone()).collect::<BTreeSet<_>>();
        let mut reference=g.clone();reference.atoms.retain(|a|!removed.contains(&a.id));reference.bonds.retain(|b|b.atoms.iter().all(|a|!removed.contains(a)));
        reference.components[0].atoms.retain(|a|!removed.contains(a));
        for p in &ports {reference.atoms.iter_mut().find(|a|a.id==p.oxygen).unwrap().implicit_hydrogens=1;}
        let Some(parent)=super::plan::plan_organic_graph(&reference)?.and_then(|p|p.structure) else{return Err(unsupported("actual hydroxylamine linker has no resolved shared carbon parent"));};
        let assigned=parent.groups().iter().filter(|g|g.role.is_principal()).collect::<Vec<_>>();
        if assigned.len()!=ports.len()||assigned.iter().any(|a|a.role!=GroupRole::PrincipalAlcohol)
            ||ports.iter().any(|p|!parent.numbering().iter().any(|a|a.atom==p.carbon)) {return Err(unsupported("multiple functional-parent ports need a composite carbon linker"));}
        // P-41/P-68: every reference suffix is an original mapped port;
        // a real additional OH or senior function cannot be silently removed.
        let os=assigned.iter().filter_map(|a|match &a.occurrence {crate::chemistry::FunctionalOccurrence::Hydroxy {oxygen,..}=>Some(oxygen.clone()),_=>None}).collect::<BTreeSet<_>>();
        if os!=ports.iter().map(|p|p.oxygen.clone()).collect(){return Ok(None);}
        CarbonLink::Multiple(parent)
    };
    Ok(Some(HydroxylamineLinkPlan {graph:g.clone(),ports,carbon}))
}
impl HydroxylamineLinkPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    pub fn ports(&self)->&[FunctionalPort] {&self.ports}
    // P-29/P-56.4/P-57: realize the already selected carbon map;
    // its port multiplicity is distinct from any prefix multiplication.
    fn link_word(&self)->Result<String,NamingFailure> {
        let CarbonLink::Multiple(p)=&self.carbon else {let CarbonLink::Single(c)=&self.carbon else{unreachable!()};return super::plan::residue_branch_word(c);};
        let mut sites=self.ports.iter().map(|port|p.numbering().iter().position(|a|a.atom==port.carbon).unwrap()+1).collect::<Vec<_>>();sites.sort_unstable();
        let positions=sites.iter().map(usize::to_string).collect::<Vec<_>>().join(",");
        let prefix=p.suffix_operation_prefixes(false)?;let root=super::plan::carbon_root(p.numbering().len())?;
        if p.numbering().len()==1&&sites.len()==2 {return Ok(format!("{prefix}methylene"));}
        if p.parent_family()==ParentFamily::BenzeneParent&&sites.len()==2 {return Ok(format!("{prefix}{}{positions}-phenylene",if prefix.is_empty(){""}else{"-"}));}
        let parent=match p.parent_family() {
            ParentFamily::SaturatedCarbonChain=>format!("{root}ane"),
            ParentFamily::SaturatedCarbonRing=>format!("cyclo{root}ane"),
            ParentFamily::BenzeneParent=>"benzene".into(),
            ParentFamily::UnsaturatedCarbonChain=>{
                let bs=p.parent_multiple_bonds();super::advanced::unsaturation_ending(&root,&bs.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>(),&bs.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>()).map_err(|e|invalid(&e))?
            },_=>return Err(unsupported("carbon-link parent family needs its own multivalent operation")),
        };
        let term=super::fundamentals::basic_numerical_term(sites.len()).map_err(|e|invalid(&e))?;
        let locants=if p.numbering().len()==1 {String::new()}else{format!("-{positions}")};
        Ok(if locants.is_empty(){format!("{prefix}{parent}{term}yl")}else{format!("{prefix}{parent}{locants}-{term}yl")})
    }
    pub fn render(&self)->Result<NamingResult,NamingFailure> {
        let link=self.link_word()?;
        let name=if let CarbonLink::Single(child)=&self.carbon {
            let word=if super::plan::residue_branch_complex(child)||link.chars().any(|c|c.is_ascii_digit()) {let(a,b)=super::plan::derived_residue_marks(&link);format!("{a}{link}{b}")}else{link};
            format!("O-{word}hydroxylamine")
        }else{
            super::general::validate_multiplicative_domain(self.ports.len(),super::general::MultiplicativeLinkSymmetry::Unsymmetric,true).map_err(|e|invalid(&e))?;
            let locants=(0..self.ports.len()).map(|i|Ok(format!("O{}",super::orthography::render_primes(i).map_err(|e|invalid(&e))?))).collect::<Result<Vec<String>,NamingFailure>>()?;
            // P-15.3.2.1: simple methylene has no redundant enclosure;
            // locanted or substituted linking groups retain enclosing marks.
            let complex=matches!(&self.carbon,CarbonLink::Multiple(p) if !p.substituents().is_empty())||link.chars().any(|c|c.is_ascii_digit());
            let (a,b)=super::plan::derived_residue_marks(&link);let framed=if complex {format!("{a}{link}{b}")}else{link};
            super::general::form_multiplicative_name(&super::general::MultiplicativeName {attachment_locants:&locants.iter().map(String::as_str).collect::<Vec<_>>(),linking_group:&framed,identical_parent_count:self.ports.len(),identical_parent_name:"hydroxylamine",parent_is_mononuclear_hydride:false,parent_needs_enclosure:true,multiplier_style:super::general::MultiplicativeMultiplierStyle::Complex}).map_err(|e|invalid(&e))?
        };
        Ok(NamingResult {name,kind:NameKind::Preferred,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions:vec![crate::RuleDecision {rule_id:"en.iupac2013.p-68.3.1.1.1.mapped".into(),source_section:"P-68.3.1.1.1.2".into(),summary:"selected actual O-substituted functional hydroxylamine parents and retained their complete carbon-link and N/O port maps before skeletal-replacement alternatives".into()}],warnings:vec![]})
    }
}

struct ParsedLink {section:&'static str,graph:ChemicalGraphV1,designation:Option<super::general::NameDesignation>,selected:Result<NamingResult,NamingFailure>}
// P-65.6.3.4.1/P-68.3.1.1.1.2-.3. The O-acyl and N-alkyl
// locants describe different atoms. Decode the actual acyl carbon
// and both equal N children before asking for a preferred construction.
fn o_acyl_source(head:&str)->Result<Option<ParsedLink>,NamingFailure> {
    let (acyl,size,ordered)=if let Some((acyl,alkyl))=head.split_once("-N,N-di") {
        let Some(size)=alkyl.strip_suffix("yl").and_then(super::alkane::parse_alkane_root) else{return Ok(None)};
        (acyl,size,super::preferred::compare_iupac_alphanumerical_names(acyl,alkyl).is_lt())
    } else {(head,0,true)};
    if acyl!="benzoyl" && !super::p65_acyl_classes::parse_linear_monoacyl_name(acyl).is_some_and(|n|n>=2) {return Ok(None);}
    let Some(part)=super::p65_acyl_classes::parse_mapped_monoacyl(acyl)? else{return Ok(None)};
    let mut graph=part.fragment;
    super::plan::check_mapped_atom_budget(graph.atoms.len()+2*size+2)?;
    graph.set_free_valence_topology(FreeValenceTopologyV1{sites:vec![]}).map_err(|e|invalid(&e))?;
    for (id,z,root) in [("link-O",8,part.carbon.as_str()),("link-N",7,"link-O")] {
        graph.atoms.push(AtomV1{id:id.into(),atomic_number:z,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:0});
        graph.components[0].atoms.push(id.into());
        graph.bonds.push(BondV1{id:format!("bond-{id}"),atoms:[root.into(),id.into()],kind:BondKind::Single,dative_direction:None});
    }
    let children=if size==0 {vec![]} else {vec![super::amine_parser::AmineNSubstituentAst::Alkyl{carbons:size};2]};
    super::amine_plan::append_n_children(&mut graph,"link-N",&children,0)?;
    graph.validate().map_err(|e|invalid(&e))?;
    crate::engine::validate_public_graph_semantics(&graph)?;
    let selected=super::plan::plan_organic_graph(&graph)
        .and_then(|p|p.and_then(|p|p.structure).ok_or_else(||unsupported("O-acyl hydroxylamine lacks a mapped carbonyl parent")))
        .and_then(|p|p.render());
    // P-14.5: O-acyl precedes the N prefix only in citation order.
    let designation=(ordered&&part.qualified).then_some(super::general::NameDesignation::GeneralSystematic);
    Ok(Some(ParsedLink{section:"P-65.6.3.4.1/P-68.3.1.1.1.2/.3",graph,designation,selected}))
}
// P-68.3.1.1.1.2/P-29/P-12.4: construct complete parent/carrier
// graphs directly. Name generation is a subsequent optional analysis.
fn parse_source(name:&str)->Result<Option<ParsedLink>,NamingFailure> {
    use super::organic_parser::{OrganicPrincipalAst as Principal,OrganicPrincipalGroupAtoms as Group};
    if let Some(parsed)=substituted_hydroxylamine::parse(name)? {return Ok(Some(parsed));}
    if !name.starts_with('O') {return Ok(None);}
    let Some((ls,body))=name.split_once('-') else{return Ok(None);};
    let locants=ls.split(',').collect::<Vec<_>>();
    if locants.iter().any(|l|!l.strip_prefix('O').is_some_and(|s|s.chars().all(|c|matches!(c,'′'|'\''|'″'|'‴'|' ')))) {return Ok(None);}
    if name.len()>4096 {return Err(NamingFailure::ResourceLimit {resource:"functional-parent source bytes".into(),limit:4096,actual:name.len(),rule_area:"P-12.4 parser budget".into()});}
    let n=locants.len();let canonical=(0..n).map(|i|Ok(format!("O{}",super::orthography::render_primes(i).map_err(|e|invalid(&e))?))).collect::<Result<Vec<String>,NamingFailure>>()?;
    let mut qualified=locants.iter().map(|s|s.to_string()).collect::<Vec<_>>()==canonical;let mut general=false;
    let (word,frame)=if n==1 {
        let Some(head)=body.strip_suffix("hydroxylamine") else{return Ok(None);};
        // P-68.3.1.1.1.3: N-substitution changes the parent family;
        // keep that source with its N/O substitution grammar, not this R word.
        if ls=="O" && let Some(parsed)=o_acyl_source(head)? {return Ok(Some(parsed));}
        if head.contains("-N") {return Ok(None);}
        if let Some((inside,tail,mark))=super::orthography::split_source_enclosure(head).map_err(|e|invalid(&e))? {if !tail.is_empty(){return Ok(None);}(inside,Some(mark))}else{(head,None)}
    }else{
        let (word,tail,frame)=if let Some((word,tail,mark))=super::orthography::split_source_enclosure(body).map_err(|e|invalid(&e))? {(word,tail,Some(mark))}
        else {
            let Some(head)=body.strip_suffix("(hydroxylamine)") else{return Ok(None);};
            let Some(offset)=head.char_indices().skip(1).find_map(|(i,_)|super::fundamentals::parse_complex_numerical_term(&head[i..]).or_else(|_|super::fundamentals::parse_basic_numerical_term(&head[i..])).ok().map(|_|i)) else{return Ok(None);};
            (&head[..offset],&body[offset..],None)
        };
        let Some((count,term))=super::orthography::source_multipliers(tail).into_iter().find(|(_,t)|tail.strip_prefix(t).is_some_and(|s|s=="(hydroxylamine)")) else{return Ok(None);};
        if count!=n {return Err(invalid("functional-parent O locants and multiplication disagree"));}
        qualified &= super::fundamentals::complex_numerical_term(n).map_err(|e|invalid(&e))?==term;
        (word,frame)
    };
    let (graph,written,source_complex)=if n==1 {
        let Some(p)=super::organic_parser::parse_carbon_residue_word(word)? else{return Ok(None);};
        // P-68.3.1.1.1.2/P-29: replacing O-H supplies exactly one
        // single free valence. A ylidene/ylidyne must not lose bond order
        // while its constructor has already removed two/three hydrogens.
        if matches!(p.unit,super::organic_parser::MononuclearSubstituentAst::Hydrocarbyl {order,..} if order!=FreeValenceOrderV1::Single) {return Err(invalid("O-substitution of hydroxylamine requires a single-valence organyl"));}
        // P-16/P-57: source component spelling determines its marks.
        // A bare General isopropyl must not inherit propan-2-yl's locants
        // from the separately selected preferred carbon residue.
        let compound=!matches!(word,"tert-butyl"|"benzyl")&&match &p.unit {
            super::organic_parser::MononuclearSubstituentAst::Hydrocarbyl {prefixes,..}|super::organic_parser::MononuclearSubstituentAst::CarbonRing {prefixes,..}=>!prefixes.is_empty(),_=>false,
        };
        let source_complex=compound||word.chars().any(|c|c.is_ascii_digit());
        qualified &= p.syntax_qualified;general |= p.general_form;
        let (mut g,root)=super::organic_parser::carbon_child_ast_graph(&p.unit)?;
        let o=format!("functional-O-{}",g.atoms.len());let nitrogen=format!("functional-N-{}",g.atoms.len());
        g.atoms.push(AtomV1 {id:o.clone(),atomic_number:8,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:0});
        g.atoms.push(AtomV1 {id:nitrogen.clone(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:2});
        g.bonds.push(BondV1 {id:format!("{o}-C"),atoms:[o.clone(),root],kind:BondKind::Single,dative_direction:None});
        g.bonds.push(BondV1 {id:format!("{o}-N"),atoms:[o.clone(),nitrogen.clone()],kind:BondKind::Single,dative_direction:None});
        g.components[0].atoms.extend([o,nitrogen]);(g,None,Some(source_complex))
    }else{
        let term=super::fundamentals::basic_numerical_term(n).map_err(|e|invalid(&e))?;
        let ol=format!("{}ol",term.trim_end_matches('a'));
        let polyol=if n==2&&word.ends_with("methylene") {format!("{}methanediol",word.strip_suffix("methylene").unwrap())}
            else if n==2&&word=="ethylene" {general=true;"ethane-1,2-diol".into()}
            else if n==2&&word.ends_with("phenylene") {
                let head=word.strip_suffix("phenylene").unwrap().trim_end_matches('-');
                let (prefix,positions)=head.rsplit_once('-').unwrap_or(("",head));
                format!("{prefix}benzene-{positions}-diol")
            }else if let Some(head)=word.strip_suffix(&format!("{term}yl")) {format!("{head}{ol}")}
            else{return Ok(None);};
        let Some(ast)=super::organic_parser::parse_organic_ast(&polyol)? else{return Ok(None);};
        qualified &= !ast.unqualified_syntax;general |= ast.general_form;
        let Principal::Polyol {ref locants}=ast.principal else{return Ok(None);};
        if locants.len()!=n {return Err(invalid("linker free-valence count differs from functional-parent count"));}
        let (mut g,group)=super::organic_parser::interpret_suffix_parent_ast(&ast)?;
        let Some(Group::Polyol {sites})=group else{return Err(invalid("functional-parent source lost its suffix port map"));};
        let written=g.atoms.iter().take(ast.carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
        for (i,(_,oxygen)) in sites.iter().enumerate() {
            let o=g.atoms.iter_mut().find(|a|&a.id==oxygen).unwrap();if o.implicit_hydrogens!=1{return Err(invalid("functional oxygen suffix lacks its one replaced H"));}o.implicit_hydrogens=0;
            let nitrogen=format!("functional-parent-N-{i}");
            g.atoms.push(AtomV1 {id:nitrogen.clone(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:2});
            g.components[0].atoms.push(nitrogen.clone());g.bonds.push(BondV1 {id:format!("functional-parent-link-{i}"),atoms:[oxygen.clone(),nitrogen],kind:BondKind::Single,dative_direction:None});
        }
        (g,Some(written),None)
    };
    graph.validate().map_err(|e|invalid(&e))?;
    let planned=plan_hydroxylamine_links(&graph);
    if let Ok(Some(p))=&planned {
        let complex=match &p.carbon {CarbonLink::Single(_)=>source_complex.unwrap_or(false),CarbonLink::Multiple(parent)=>!parent.substituents().is_empty()||word.chars().any(|c|c.is_ascii_digit())};
        qualified &= frame.is_some()==complex&&frame.is_none_or(|mark|mark==super::plan::derived_residue_marks(word).0);
        match (&p.carbon,&written) {
            (CarbonLink::Multiple(parent),Some(path))=>qualified &= super::rooted_residue::numbered_graph_equivalent(&graph,path,&parent.numbering().iter().map(|a|a.atom.clone()).collect::<Vec<_>>()),
            (CarbonLink::Single(_),None)=>{},_=>qualified=false,
        }
        // P-56.4/P-57: the systematic alternative to retained
        // methylene/phenylene is General, not silently promoted to PIN.
        if n==2&&matches!(&p.carbon,CarbonLink::Multiple(parent) if parent.numbering().len()==1||parent.parent_family()==ParentFamily::BenzeneParent)&&!word.ends_with("methylene")&&!word.ends_with("phenylene") {general=true;}
    }else {qualified=false;}
    let designation=qualified.then_some(if general {super::general::NameDesignation::GeneralSystematic}else{super::general::NameDesignation::Preferred});
    let selected=planned.and_then(|p|p.ok_or_else(||unsupported("constructed functional-parent source has no selected owner"))).and_then(|p|p.render());
    Ok(Some(ParsedLink {section:"P-12.4/P-29/P-68.3.1.1.1.2",graph,designation,selected}))
}

// P-68.3.1.1.1/.2/P-41: a standard acyclic N-Ch single bond
// reserves hydroxylamine/oxime functionality and its chalcogen analogues.
// The acyclic hydride caller supplies the graph-domain test; rings keep
// their separate heterocycle construction and are not reclassified here.
pub(crate) fn has_hydroxylamine_function(g:&ChemicalGraphV1)->bool {
    g.bonds.iter().filter(|b|b.kind==BondKind::Single).any(|b| {
        let atoms=b.atoms.iter().filter_map(|id|g.atoms.iter().find(|a|&a.id==id)).collect::<Vec<_>>();
        atoms.len()==2&&atoms.iter().all(|a|a.formal_charge==0&&a.radical==RadicalState::None)
            &&atoms.iter().any(|a|a.atomic_number==7&&adjacent(g,&a.id).iter().all(|(_,k)|matches!(k,BondKind::Single|BondKind::Double))&&adjacent(g,&a.id).iter().map(|(_,k)|if *k==BondKind::Double {2}else{1}).sum::<usize>()+usize::from(a.implicit_hydrogens)==3)
            &&atoms.iter().any(|a|matches!(a.atomic_number,8|16|34|52)&&adjacent(g,&a.id).iter().all(|(_,k)|*k==BondKind::Single)&&adjacent(g,&a.id).len()+usize::from(a.implicit_hydrogens)==2)
    })
}
pub(crate) fn source_designation(name:&str)->Option<Option<super::general::NameDesignation>> {parse_source(name).ok().flatten().map(|p|p.designation)}
pub(crate) fn parse_public(input:&crate::NameInput,evidence:&mut Option<crate::name_analysis::NameEvidence>)->Result<Option<crate::NameParseResult>,NamingFailure> {
    let Some(p)=parse_source(&input.name)? else{return Ok(None);};
    *evidence=Some(crate::name_analysis::NameEvidence::from_selection(&input.name,p.designation,Some(false),&p.selected,p.section));
    if let Some(kind)=input.kind {if !p.designation.is_some_and(|d|d.satisfies(kind)){return Err(unsupported("supplied functional-parent source lacks requested qualification"));}}
    let (canonical_name,kind,decisions,warnings)=match p.selected {
        Ok(n)=>(n.name,n.kind,n.decisions,n.warnings),
        Err(e)=>(input.name.clone(),NameKind::Systematic,vec![],vec![format!("structure interpreted; functional-parent selection unavailable: {e:?}")]),
    };
    Ok(Some(crate::NameParseResult {graph:p.graph,canonical_name,kind,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions,warnings}))
}


#[path = "substituted_hydroxylamine.rs"]
mod substituted_hydroxylamine;
pub(super) use substituted_hydroxylamine::hydroxylamine_alternative;
