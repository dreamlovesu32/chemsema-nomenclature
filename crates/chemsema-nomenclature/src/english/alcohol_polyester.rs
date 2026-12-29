//! P-65.6.3.3.3: actual single-polyol/multiple-acid construction and grammar.
use super::*;
use super::super::{plan::{MappedNamePlan,ParentFamily,GroupRole},functional_acyl::{AcylSubstituentPlan,plan_acyl_substituent_with_status},organic_parser as parser};
use super::ester_assembly::{EsterComponents,allocate,fragment,same_rooted_component};
use std::collections::BTreeMap;
#[path="compound_organyl.rs"]
mod compound;
#[path="polyol_geometry.rs"]
mod geometry;
#[path="heteroaryl_ester.rs"]
pub(super) mod heteroaryl;
const SECTION:&str="P-65.6.3.3.3/P-14.3/P-14.5/P-16";
fn pending(message:&str)->NamingFailure {NamingFailure::Unresolved {message:message.into(),rule_area:SECTION.into(),causes:vec![]}}
// P29/P65: one typed reference plan serves single-polyol esters and
// network centres. Local component maps remain structural until realization.
#[derive(Debug,Clone)]
pub(crate) enum AlcoholOrganylPlan {Simple(MappedNamePlan),Compound(compound::CompoundOrganyl)}
impl AlcoholOrganylPlan {
 pub(super) fn bridge_decision(&self)->Option<RuleDecision> {
    self.compound()?.bridge_decision()
 }
 pub(crate) fn parent(&self)->Option<&MappedNamePlan> {match self{Self::Simple(p)=>Some(p),Self::Compound(p)=>p.carbon_parent()}}
 pub(crate) fn compound(&self)->Option<&compound::CompoundOrganyl>{match self{Self::Compound(p)=>Some(p),_=>None}}
 pub(crate) fn numbering(&self)->Vec<String>{match self{Self::Simple(p)=>p.numbering().iter().map(|a|a.atom.clone()).collect(),Self::Compound(p)=>p.numbering()}}
 pub(crate) fn word(&self,numbering:&[String],carriers:&[String])->Result<String,NamingFailure>{
  if let Self::Compound(p)=self{return p.word();}let p=self.parent().ok_or_else(||pending("missing carbon parent"))?;let mut sites=carriers.iter().map(|a|locant(numbering,a)).collect::<Result<Vec<_>,_>>()?;sites.sort_unstable();let labels=sites.iter().map(usize::to_string).collect::<Vec<_>>().join(",");
  let root=if p.numbering().len()==1{if sites.len()==2{"methylene".into()}else{format!("methane{}yl",multiplier(sites.len())?)}}else if p.parent_family()==ParentFamily::BenzeneParent&&sites.len()==2{format!("{labels}-phenylene")}else{format!("{}-{labels}-{}yl",p.carbon_parent_hydride_word()?,multiplier(sites.len())?)};
  let prefix=p.suffix_operation_prefixes(false)?;let boundary=if !prefix.is_empty()&&root.starts_with(|c:char|c.is_ascii_digit())&&!prefix.ends_with('-'){"-"}else{""};Ok(format!("{prefix}{boundary}{root}"))
 }
}
pub(crate) fn plan_alcohol_organyl(reference:&ChemicalGraphV1,oxygens:&BTreeSet<String>)->Result<Option<AlcoholOrganylPlan>,NamingFailure>{
 if let Some(p)=compound::plan(reference,oxygens)?{return Ok(Some(AlcoholOrganylPlan::Compound(p)));}
 Ok(super::super::plan::plan_alcohol_attachment_reference(reference,oxygens)?.and_then(|p|p.structure).map(AlcoholOrganylPlan::Simple))
}
#[derive(Debug,Clone)]
pub struct PolyolAcidArm {pub oxygen:String,pub carrier:String,pub acyl:AcylSubstituentPlan}
#[derive(Debug,Clone)]
pub struct AlcoholPolyesterPlan {geometry:Option<(String,geometry::Descriptor)>,chain_rule:Option<&'static str>,graph:ChemicalGraphV1,alcohol:AlcoholOrganylPlan,pub arms:Vec<PolyolAcidArm>,pub numbering:Vec<String>,pub locants_required:bool}
pub(super) struct Anion {pub(super) word:String,pub(super) substituted:bool}
pub(super) fn anion(acyl:&AcylSubstituentPlan)->Result<Anion,NamingFailure> {
    let acid=acyl.acid_reference_parent();
    if let Some((word,substituted))=super::super::plan::amido_prefix::retained_amino_carboxylate(acid)? {return Ok(Anion {word,substituted});}
    let named=if acid.preferred_issue().is_some(){acid.render_general_amino_parent()?}else{acid.render()?};
    // P-72.2.2.2.1/P-65.6: morphology is applied only to the
    // structurally selected acid suffix, at the final realization boundary.
    let stem=named.name.strip_suffix("ic acid").ok_or_else(||pending("mapped acid has no carboxylate suffix operation"))?;
    Ok(Anion {word:format!("{stem}ate"),substituted:!acid.suffix_operation_prefix_records().is_empty()})
}
fn locant(numbering:&[String],atom:&str)->Result<usize,NamingFailure> {numbering.iter().position(|a|a==atom).map(|i|i+1).ok_or_else(||pending("polyvalent alcohol attachment is outside the selected parent; its compound organyl operation is pending"))}
// P-16.3.4(e). A retained Greek locant is still part of the
// multiplied acid component, just like a numerical unsaturation locant.
fn enclose_simple_anion(word: &str) -> bool {
    word.chars().any(|c| c.is_ascii_digit())
        || word.split_once('-').is_some_and(|(locant, _)| {
            locant.chars().count() == 1 && locant.starts_with(|c| ('α'..='ω').contains(&c))
        })
        || multiplied_simple_enclosure(word)
}

pub(super) fn multiplied_anion(word:&str,substituted:bool,n:usize)->Result<String,NamingFailure> {
    if substituted {
        let term=super::super::fundamentals::complex_numerical_term(n).map_err(|m|invalid(&m))?;
        Ok(format!("{term}{}",enclose(word)))
    } else {
        let body=if enclose_simple_anion(word){enclose(word)}else{word.into()};
        Ok(format!("{}{body}",multiplier(n)?))
    }
}
fn multiplier(n:usize)->Result<String,NamingFailure> {super::super::fundamentals::basic_numerical_term(n).map_err(|m|invalid(&m))}
fn positions(numbering:&[String],arms:&[PolyolAcidArm])->Result<Vec<usize>,NamingFailure> {arms.iter().map(|a|locant(numbering,&a.carrier)).collect()}
impl AlcoholPolyesterPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    fn issue(&self)->Option<NamingFailure> {super::super::general::select_preferred_issue(self.alcohol.parent().and_then(MappedNamePlan::preferred_issue).into_iter().chain(self.arms.iter().filter_map(|a|a.acyl.preferred_issue().cloned())))}
    pub(super) fn mapping_decision(&self)->RuleDecision {
        if let Some(c)=self.alcohol.compound() {
            let section=if c.extra_sites().is_empty() {
                "P-15.3.1.2.2/P-29.4.2/P-65.6.3.3.3"
            }else{
                "P-15.3.1.2.2.4/P-29.2/P-29.3.2.2/P-65.6.3.3.3"
            };
            let arms=c.arms.iter().map(|a|(&a.central,&a.path,&a.oxygen)).collect::<Vec<_>>();
            trace(section,&format!("central atoms, ordered arm carbons and terminal ester oxygen {arms:?}; additional carrier-oxygen pairs {:?}",c.extra_sites()))
        }else{
            trace(SECTION,&format!("retained {} actual ester C/O/O ports, one hydrolytic alcohol parent and its original atom numbering",self.arms.len()))
        }
    }
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind==NameKind::Retained{return Err(failure("a complete polyvalent functional-class ester name is not a retained parent"));}
        let issue=self.issue();
        let anions=self.arms.iter().map(|a|anion(&a.acyl)).collect::<Result<Vec<_>,_>>()?;
        let mut sites=if self.alcohol.compound().is_some(){Vec::new()}else{positions(&self.numbering,&self.arms)?};sites.sort_unstable();
        let organyl=self.alcohol.word(&self.numbering,&self.arms.iter().map(|a|a.carrier.clone()).collect::<Vec<_>>())?;
        let mut groups=BTreeMap::<String,Vec<usize>>::new();for (i,a) in anions.iter().enumerate(){groups.entry(a.word.clone()).or_default().push(i);}
        let mut groups=groups.into_iter().collect::<Vec<_>>();groups.sort_by(|a,b|super::super::preferred::compare_iupac_alphanumerical_names(&a.0,&b.0));
        let mut words=Vec::new();
        for (word,indices) in groups {
            let mut ls=indices.iter().map(|i|locant(&self.numbering,&self.arms[*i].carrier)).collect::<Result<Vec<_>,_>>()?;ls.sort_unstable();
            let label=if !self.locants_required {
                String::new()
            } else if let Some(layout)=self.alcohol.compound().and_then(compound::CompoundOrganyl::paired_arms) {
                let mut labels=ls.iter().map(|&i|compound::ArmPosition::from_index(i,layout)).collect::<Result<Vec<_>,_>>()?;
                labels.sort_unstable();
                format!("{}-",labels.into_iter().map(|l|l.spelling()).collect::<Vec<_>>().join(","))
            } else {format!("{}-",ls.iter().map(usize::to_string).collect::<Vec<_>>().join(","))};
            let multiplied=if indices.len()==1 {
                if let Some((_,d))=self.geometry.as_ref().filter(|(carbon,_)|carbon==self.arms[indices[0]].acyl.carbon()){
                    let part=d.word(&word);
                    if self.locants_required {enclose(&part)} else {part}
                } else if self.locants_required && word.starts_with(|c: char| c.is_ascii_digit()) {
                    enclose(&word)
                } else {word}
            }
                else {multiplied_anion(&word,anions[indices[0]].substituted,indices.len())?};
            words.push(format!("{label}{multiplied}"));
        }
        // A real construction failure must surface before a deferred PIN
        // marker can mask it. Components have now all been realized.
        if kind==NameKind::Preferred {if let Some(e)=&issue{return Err(e.clone());}}
        let mut named=result(format!("{organyl} {}",words.join(" ")),if issue.is_some(){NameKind::Systematic}else{NameKind::Preferred},SECTION);
        if self.locants_required && self.alcohol.compound().is_some() {
            named.decisions.push(trace("P-14.3/P-15.3.1.2.2.4/P-65.6.3.3.3.2","distinguished equivalent arms by local locants and primes in anion citation order"));
        }
        if let Some(decision)=self.alcohol.bridge_decision() {
            named.decisions.push(decision);
        } else if self.alcohol.compound().is_some_and(|c|c.arms.len()==2&&c.arms[0].central==c.arms[1].central) {
            named.decisions.push(trace("P-65.6.3.3.4.2/P-15.3.1.2.2","multiplied two equivalent terminal arms on the same ring atom and preserved the other ester as a mapped acyloxyalkyl prefix"));
        }
        if self.geometry.is_some() {
            named.decisions.push(trace("P-92.2.1/P-92.4.1/P-93.4.2.1.1","the two carbon references on CH=CH outrank hydrogen; mapped onto the acid chain"));
        }
        if let Some(rule)=self.chain_rule {
            named.decisions.push(trace("P-65.6.3.3.4.2","compared two mapped alcohol parents while retaining off-parent esters as prefixes"));
            let detail=match rule {
                "P-44.1.1"=>"more ester-bearing sites on the alcohol parent",
                "P-44.3.2"=>"longer chain after equal ester site counts",
                "P-44.4.1.8"=>"lower free-valence locants after equal chain lengths",
                "P-45.2.1"=>"more prefixes on the alcohol parent",
                "P-45.2.2"=>"lower prefix locants after equal free-valence locants",
                "P-45.2.3"=>"lower prefix locants in citation order",
                _=>"compared both complete functional class names after the parent and prefix criteria tied",
            };
            named.decisions.push(trace(rule,detail));
        }
        named.decisions.push(self.mapping_decision());if self.alcohol.compound().is_none(){named.decisions.push(trace("P-14.4/P-65.6.3.3.3",&format!("compared equivalent physical alcohol maps and acid citation locants; selected ester positions {sites:?}; acid-component locants required {}",self.locants_required)));}named.decisions.extend(self.alcohol.parent().into_iter().flat_map(MappedNamePlan::parent_selection_steps).map(|_|trace("P-44/P-45","used the shared mapped alcohol-parent comparison" )).take(1));
        if let Some(e)=issue {named.warnings.push(format!("General construction; complete Preferred qualification unavailable: {e:?}"));}
        Ok(named)
    }
}
pub fn plan_alcohol_polyester(g:&ChemicalGraphV1)->Result<Option<AlcoholPolyesterPlan>,NamingFailure> {
    if !g.stereo.is_empty(){return geometry::plan(g);}
    if !closed(g){return Ok(None);}
    let facts=crate::chemistry::functional_occurrences(g).map_err(|m|invalid(&m))?;
    if super::super::plan::principal_functional_class(g,&facts)!=Some("esters")||!super::super::acyl_class_plan::acyl_class_occurrences(g)?.is_empty(){return Ok(None);}
    let Some(parts)=EsterComponents::from_facts(g,&facts)? else{return Ok(None);};
    let alcohols=parts.sites.iter().map(|s|s.alcohol_component).collect::<BTreeSet<_>>();
    let acids=parts.sites.iter().map(|s|s.acid_component).collect::<BTreeSet<_>>();
    // P-65.6.3.3.3 vs .4/.5: topology, not first successful name,
    // proves this single-alcohol and independent monoacid method applicable.
    if alcohols.len()!=1||acids.len()!=parts.sites.len()||!acids.is_disjoint(&alcohols)||parts.components.len()!=parts.sites.len()+1{return Ok(None);}
    super::super::plan::check_mapped_atom_budget(g.atoms.len())?;
    // One ester remains a prefix in the competing ring/chain domain.
    if parts.senior_alcohol_site(g)?.is_some(){return Ok(None);}
    let index=*alcohols.first().unwrap();
    if let Some(plan)=compound::repeated_pair(g,&parts,index)? {return Ok(Some(plan));}
    if let Some(plan)=compound::competing_chains(g,&parts,index)?{return Ok(Some(plan));}
    let reference=parts.alcohol_reference(g,index)?;
    let recovered=parts.sites.iter().map(|s|s.oxygen.clone()).collect::<BTreeSet<_>>();
    if let Some(layout) = compound::polyvalent(&reference, &recovered)? {
        let compound = match layout {
            compound::ArmLayout::Equivalent(p) => p,
            compound::ArmLayout::Competing(paths) => {
                let selected = compound::select_chain(g, &parts, &reference, paths)?;
                let chosen = selected.ok_or_else(|| {
                    pending("competing alcohol arms require a complete acid and prefix comparison")
                })?;
                return Ok(Some(chosen));
            }
        };
        return finish_alcohol_plan(g,&parts,reference,recovered,AlcoholOrganylPlan::Compound(compound));
    }
    let Some(alcohol)=plan_alcohol_organyl(&reference,&recovered)?else{return Err(pending("actual alcoholic component needs its complete compound/polyvalent parent operation"));};
    finish_alcohol_plan(g,&parts,reference,recovered,alcohol)
}
fn finish_alcohol_plan(g:&ChemicalGraphV1,parts:&EsterComponents,reference:ChemicalGraphV1,recovered:BTreeSet<String>,alcohol:AlcoholOrganylPlan)->Result<Option<AlcoholPolyesterPlan>,NamingFailure>{
    let reference_facts=crate::chemistry::functional_occurrences(&reference).map_err(|m|invalid(&m))?;
    let hydroxyls=reference_facts.iter().filter_map(|a|match a {crate::chemistry::FunctionalOccurrence::Hydroxy {oxygen,..}=>Some(oxygen.clone()),_=>None}).collect::<BTreeSet<_>>();
    if !recovered.is_subset(&hydroxyls){return Err(pending("actual ester oxygen is absent from its hydrolytic alcohol reference"));}
    if alcohol.parent().is_some_and(|p|p.groups().iter().any(|g|g.role.is_principal()&&g.role!=GroupRole::PrincipalAlcohol)){return Err(pending("alcoholic component has another principal suffix operation"));}
    let mut arms=Vec::new();
    for site in parts.sites.iter().filter(|s|recovered.contains(&s.oxygen)) {let Some(acyl)=plan_acyl_substituent_with_status(g,&site.carbon,&parts.components[site.acid_component])? else{return Err(pending("actual acid component lacks its complete carboxylate parent"));};arms.push(PolyolAcidArm {oxygen:site.oxygen.clone(),carrier:site.organyl.clone(),acyl});}
    // P65.6.3.3.3.2: different anions do not by themselves require
    // locants. The full allocation test below proves whether all
    // assignments to a concatenated group give the same graph.
    let selected=alcohol.numbering();let mut numberings=Vec::new();
    let pair=alcohol.compound().and_then(compound::CompoundOrganyl::paired_arms);
    if let (Some(layout),Some(c))=(pair,alcohol.compound()) {
        numberings=layout.alternatives(&selected,[&c.arms[0].central,&c.arms[1].central]);
    }else if alcohol.compound().is_some(){numberings.push(selected.clone());}else if matches!(alcohol.parent().map(MappedNamePlan::parent_family),Some(ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)) {for reverse in [false,true]{let mut n=selected.clone();if reverse{n.reverse();}for _ in 0..n.len(){numberings.push(n.clone());n.rotate_left(1);}}}else{numberings.push(selected.clone());numberings.push(selected.iter().rev().cloned().collect());}
    // P-29.3.2/P-14.4 precedes acid citation order. Hydrolysis can
    // make a free OH and an ester-derived OH chemically equal; only maps
    // preserving the already selected actual free-valence locant set remain.
    let mut suffix_positions=positions(&selected,&arms)?;suffix_positions.sort_unstable();
    let mut equivalent=Vec::new();
    for n in numberings {if super::super::rooted_residue::numbered_graph_equivalent(&reference,&selected,&n) {
        let mut p=positions(&n,&arms)?;p.sort_unstable();if p==suffix_positions {equivalent.push(n);}
    }}
    let numberings=equivalent;
    let anions=arms.iter().map(|a|anion(&a.acyl)).collect::<Result<Vec<_>,_>>()?;let mut words=anions.iter().map(|a|a.word.clone()).collect::<Vec<_>>();words.sort_by(|a,b|super::super::preferred::compare_iupac_alphanumerical_names(a,b));words.dedup();
    // P-14.3.5/P-65.6.3.3.3.2: compare the actual cited local
    // numbers, placing a prime immediately after its unprimed locant.
    let key=|n:&[String]|->Result<Vec<Vec<(usize,bool)>>,NamingFailure>{
        words.iter().map(|word|{
            let mut labels=Vec::new();
            for (a,anion) in arms.iter().zip(&anions) {
                if anion.word != *word {continue;}
                let index=locant(n,&a.carrier)?;
                labels.push(match pair {
                    Some(layout)=>compound::ArmPosition::from_index(index,layout)?.key(),
                    None=>(index,false),
                });
            }
            labels.sort_unstable();
            Ok(labels)
        }).collect()
    };
    let mut keyed=numberings.into_iter().map(|n|Ok((key(&n)?,n))).collect::<Result<Vec<_>,NamingFailure>>()?;keyed.sort_by(|a,b|a.0.cmp(&b.0));let (best,numbering)=keyed.first().ok_or_else(||pending("no equivalent alcohol numbering remains"))?.clone();
    for (_,other) in keyed.iter().filter(|(k,_)|*k==best){if !super::super::rooted_residue::numbered_graph_equivalent(g,&numbering,other){return Err(pending("acid citation criteria leave nonequivalent whole-ester numberings"));}}
    let sites=arms.iter().map(|a|(a.carrier.clone(),a.carrier.clone(),a.oxygen.clone())).collect::<Vec<_>>();
    let fragments=parts.sites.iter().filter(|s|recovered.contains(&s.oxygen)).map(|s|fragment(g,&parts.components[s.acid_component],&s.carbon)).collect::<Vec<_>>();let bindings=(0..arms.len()).map(|i|(i,None)).collect::<Vec<_>>();
    let (_,ambiguous)=allocate(&reference,&sites,&positions(&numbering,&arms)?,&fragments,&bindings)?;
    if ambiguous && alcohol.compound().is_some() && pair.is_none(){
        return Err(pending("nonequivalent compound alcohol sites require composite attachment locants"));
    }
    Ok(Some(AlcoholPolyesterPlan {geometry:None,chain_rule:None,graph:g.clone(),alcohol,arms,numbering,locants_required:ambiguous}))
}
pub(crate) fn top_words(text:&str)->Result<Vec<&str>,NamingFailure> {let mut depth=0usize;let mut parts=Vec::new();let mut start=0;for(i,c)in text.char_indices(){match c {'('| '['|'{'=>depth+=1,')'|']'|'}'=>depth=depth.checked_sub(1).ok_or_else(||invalid("unbalanced ester component"))?,' ' if depth==0=>{parts.push(&text[start..i]);start=i+1;},_=>()}}if depth!=0{return Err(invalid("unclosed ester component"));}parts.push(&text[start..]);Ok(parts)}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub(crate) enum AlcoholPositions { Parent, Compound, Paired(compound::PairedArms) }
pub(crate) struct WrittenAlcohol {pub(crate) positions:AlcoholPositions,pub(crate) graph:ChemicalGraphV1,pub(crate) sites:Vec<(String,String)>,pub(crate) numbering:Vec<String>,pub(crate) qualified:bool}
pub(crate) fn written_alcohol(word:&str)->Result<Option<WrittenAlcohol>,NamingFailure> {
    if let Some(compound)=compound::parse(word)? {return Ok(Some(compound));}
    let mononuclear=matches!(word,"methylene"|"methanetriyl"|"methanetetrayl");
    let (text,mut qualified)=if word=="methylene"{("methane-1,1-diol".into(),true)}else if let Some(term)=word.strip_prefix("methane").and_then(|w|w.strip_suffix("yl")) {
        let Some(count)=(3..=4).find(|n|multiplier(*n).is_ok_and(|t|t==term))else{return Ok(None);};
        let basic=multiplier(count)?;let ol=basic.strip_suffix('a').unwrap_or(&basic);(format!("methane-{}-{ol}ol",vec!["1";count].join(",")),true)
    }else if let Some(head)=word.strip_suffix("-phenylene") {
        let (prefix,labels)=head.rsplit_once('-').map_or(("",head),|(p,l)|(p,l));
        (format!("{prefix}benzene-{labels}-diol"),true)
    }else{
        let Some(head)=word.strip_suffix("yl")else{return Ok(None);};let Some((head,term))=head.rsplit_once('-')else{return Ok(None);};let Some((base,labels))=head.rsplit_once('-')else{return Ok(None);};let count=labels.split(',').count();if count<2{return Ok(None);}
        let expected=multiplier(count)?;let ol=expected.strip_suffix('a').unwrap_or(&expected);(format!("{base}-{labels}-{ol}ol"),term==expected)
    };
    let Some(ast)=parser::parse_organic_ast(&text)?else{return Ok(None);};
    if !mononuclear{qualified &= !ast.unqualified_syntax&&!ast.general_form;}
    let (graph,binding)=parser::interpret_suffix_parent_ast(&ast)?;let Some(parser::OrganicPrincipalGroupAtoms::Polyol {sites})=binding else{return Ok(None);};
    let numbering=graph.atoms.iter().take(ast.carbons).map(|a|a.id.clone()).collect();Ok(Some(WrittenAlcohol {graph,sites,numbering,qualified,positions:AlcoholPositions::Parent}))
}
pub(super) struct WrittenAnion {pub(super) graph:ChemicalGraphV1,pub(super) root:String,word:String,substituted:bool,pub(super) qualified:bool,general:bool}
pub(super) fn written_anion(word:&str)->Result<Option<WrittenAnion>,NamingFailure> {
    let Some(stem)=word.strip_suffix("ate")else{return Ok(None);};
    let ordinary=match parser::parse_organic_ast(&format!("{stem}ic acid")) {Ok(a)=>a,Err(NamingFailure::InvalidInput {..})=>None,Err(e)=>return Err(e)};
    // P-103.2.6: the retained e->ate operation is supplied by the
    // existing shared amino-parent grammar, never a second parent dictionary.
    let ast=if let Some(ast)=ordinary {ast}else {
        let Some(ast)=super::super::plan::amido_prefix::parse_small_amino_ast(&format!("{stem}e"))?else{return Ok(None);};ast
    };
    let (mut graph,binding)=parser::interpret_suffix_parent_ast(&ast)?;
    let (carbon,oxygen)=match binding {Some(parser::OrganicPrincipalGroupAtoms::Acid {carbon,hydroxy,..})=>(carbon,hydroxy),Some(parser::OrganicPrincipalGroupAtoms::Polyacid {sites})if sites.len()==1=>(sites[0].0.clone(),sites[0].2.clone()),_=>return Ok(None)};
    let parent=super::super::plan::plan_organic_graph(&graph)?.and_then(|p|p.structure);
    let qualified=!ast.unqualified_syntax&&parent.as_ref().is_some_and(|p|super::super::plan::source_parent_plan_qualified(p,&graph,ast.carbons));
    let substituted=if ast.source_method==parser::OrganicSourceMethod::RetainedAminoAcid {
        parent.as_ref().map(super::super::plan::amido_prefix::retained_amino_carboxylate).transpose()?.flatten().map_or(true,|(_,s)|s)
    }else{!ast.prefixes.is_empty()||!ast.nitrogen_children.is_empty()};
    graph.atoms.retain(|a|a.id!=oxygen);graph.bonds.retain(|b|!b.atoms.contains(&oxygen));graph.components[0].atoms.retain(|a|a!=&oxygen);
    graph.set_free_valence_topology(FreeValenceTopologyV1 {sites:vec![FreeValenceSiteV1 {atom:carbon.clone(),order:FreeValenceOrderV1::Single}]}).map_err(|m|invalid(&m))?;
    Ok(Some(WrittenAnion {graph,root:carbon,word:word.into(),substituted,qualified,general:ast.general_form}))
}
fn counted_anion(word:&str)->Result<Option<(WrittenAnion,usize,bool)>,NamingFailure> {
    // An acid's own di-/tri- substitution is not an ester multiplicity.
    let naked=word.strip_prefix('[').and_then(|w|w.strip_suffix(']')).unwrap_or(word);
    if let Some((d,unit))=geometry::split(naked)? {
        let Some(mut a)=written_anion(unit)? else{return Ok(None)};
        let count=a.graph.atoms.iter().filter(|a|a.atomic_number==6).count();
        geometry::insert(&mut a.graph,count,d)?;
        return Ok(Some((a,1,true)));
    }
    if let Some((inner, "", mark)) = super::super::orthography::split_source_enclosure(word)
        .map_err(|m| invalid(&m))?
        && inner.starts_with(|c: char| c.is_ascii_digit())
        && let Some(a) = written_anion(inner)?
    {
        return Ok(Some((a, 1, mark == super::super::plan::derived_residue_marks(inner).0)));
    }
    if let Some(a)=written_anion(word)?{return Ok(Some((a,1,true)));}
    for (count,term) in super::super::orthography::source_multipliers(word).into_iter().filter(|(n,_)|*n>=2) {
        let Some(rest)=word.strip_prefix(term)else{continue;};
        let (inner,mark)=if let Some((inner,tail,mark))=super::super::orthography::split_source_enclosure(rest).map_err(|m|invalid(&m))? {if !tail.is_empty(){continue;}(inner,Some(mark))}else{(rest,None)};
        if let Some(a)=written_anion(inner)? {
            let expected=if a.substituted{super::super::fundamentals::complex_numerical_term(count)}else{super::super::fundamentals::basic_numerical_term(count)}.map_err(|m|invalid(&m))?;
            let enclosed=a.substituted||enclose_simple_anion(inner);
            let qualified=term==expected&&mark.is_some()==enclosed&&mark.is_none_or(|m|m==super::super::plan::derived_residue_marks(inner).0);
            return Ok(Some((a,count,qualified)));
        }
    }Ok(None)
}
pub(super) struct Allocation {
    pub(super) graph: ChemicalGraphV1,
    pub(super) syntax: bool,
    pub(super) general: bool,
    pub(super) explicit: bool,
    pub(super) all_explicit: bool,
    pub(super) groups: usize,
}

// P-65.6.3.3.3: the carrier numbering may come from a substitutive
// parent or a numbered stereoparent. The acid grammar is identical.
pub(super) fn bind_anions(alcohol:&WrittenAlcohol,words:&[&str])->Result<Option<Allocation>,NamingFailure>{
    let mut fragments=Vec::new();let mut bindings=Vec::new();let mut acid_words=Vec::new();let mut syntax=alcohol.qualified;let mut general=false;let mut explicit=false;let mut all_explicit=true;
    // P-65.6.3.3.3.2. If a separate anion requires an alcohol locant
    // (e.g. 2-acetate), the other initial labels belong to the same
    // allocation. Otherwise retain acid-local locants such as 2-methyl.
    let mut labelled = false;
    for part in words {
        let Some((digits, body)) = part.split_once('-') else { continue };
        if !digits.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '′')) {
            continue;
        }
        match counted_anion(part) {
            Ok(Some(_)) => continue,
            Ok(None) | Err(NamingFailure::InvalidInput { .. }) => {
                if counted_anion(body)?.is_some() {
                    labelled = true;
                    break;
                }
            }
            Err(e) => return Err(e),
        }
    }
    for &part in words {
        // A plain second anion may still be assignable by elimination.
        // Preserve that graph, but all_explicit below prevents qualification.
        let unlabelled = if labelled && part.contains('-') { None } else { counted_anion(part)? };
        let (labels,parsed)=if let Some(a)=unlabelled{all_explicit=false;(None,a)}else{
            let Some((labels,body))=part.split_once('-')else{return Ok(None);};
            let labels=if let AlcoholPositions::Paired(layout)=alcohol.positions {
                let (indices,qualified)=compound::ArmPosition::read_group(labels,layout)?;
                syntax &= qualified;
                indices
            }else{
                let written=labels.split(',').collect::<Vec<_>>();
                let labels=written.iter().map(|s|s.parse::<usize>()).collect::<Result<Vec<_>,_>>().map_err(|_|invalid("invalid alcohol ester anion locants"))?;
                syntax &= written.iter().zip(&labels).all(|(s,n)|ordinary_locant_spelling(s,*n));
                syntax &= labels.windows(2).all(|w|w[0]<=w[1]);
                labels
            };
            let Some(a)=counted_anion(body)?else{return Ok(None);};explicit=true;(Some(labels),a)
        };
        let (acid,count,q)=parsed;if count>alcohol.sites.len(){return Err(invalid("anion multiplicity exceeds actual organyl free valences"));}if labels.as_ref().is_some_and(|l|l.len()!=count){return Err(invalid("anion multiplicity and alcohol positions disagree"));}
        if count == 1 && acid.graph.stereo.is_empty()
            && acid.word.starts_with(|c: char| c.is_ascii_digit())
        {
            let enclosed = if labels.is_some() {
                part.split_once('-').is_some_and(|(_, body)| body.starts_with(['(', '[', '{']))
            } else {
                part.starts_with(['(', '[', '{'])
            };
            syntax &= enclosed == labels.is_some();
        }
        if !acid.graph.stereo.is_empty(){
            syntax &= if labels.is_some(){part.split_once('-').is_some_and(|(_,s)|s.starts_with('['))}else{part.starts_with('(')};
        }
        syntax &= acid.qualified&&q;general |= acid.general;
        let i=fragments.len();fragments.push((acid.graph,acid.root));for j in 0..count{bindings.push((i,labels.as_ref().map(|l|l[j])));}acid_words.push(acid.word);
    }
    if bindings.len()!=alcohol.sites.len(){return Err(invalid("anion count differs from actual multivalent organyl free valences"));}
    // P-65.6.3.3.3.1: actual identical acids form one multiplied
    // component even if the source splits them under lexical aliases.
    syntax &= super::ester_assembly::distinct_written_groups(&fragments)?;
    syntax &= acid_words.windows(2).all(|w|super::super::preferred::compare_iupac_alphanumerical_names(&w[0],&w[1]).is_lt());
    if explicit && alcohol.positions==AlcoholPositions::Compound{
        return Err(pending("compound alcohol positions require local component locants, not flattened arm positions"));
    }
    let sites=alcohol.sites.iter().map(|(c,o)|(c.clone(),c.clone(),o.clone())).collect::<Vec<_>>();let pos=alcohol.sites.iter().map(|(c,_)|locant(&alcohol.numbering,c)).collect::<Result<Vec<_>,_>>()?;
    let (graph,ambiguous)=allocate(&alcohol.graph,&sites,&pos,&fragments,&bindings)?;if ambiguous{return Err(NamingFailure::Ambiguous {message:"polyol ester source omits acid positions distinguishing different structures".into()});}
    Ok(Some(Allocation {graph,syntax,general,explicit,all_explicit,groups:fragments.len()}))
}

pub(super) fn analyze_source(name:&str)->Result<Option<OwnerSource>,NamingFailure> {
    let words=top_words(name)?;if words.len()<2{return Ok(None);}
    let dioyl=compound::dioyl(words[0])?;
    let is_dioyl=dioyl.is_some();
    let alcohol=if let Some(d)=dioyl {d}else{let Some(a)=written_alcohol(words[0])?else{return Ok(None);};a};
    let Some(Allocation {graph,mut syntax,general,explicit,all_explicit,..})=bind_anions(&alcohol,&words[1..])? else{return Ok(None)};
    if is_dioyl {
        // P15.3.1.2.2/P65.6.3.3.4.2: the two equivalent ends
        // do not supply flattened whole-molecule attachment locants.
        let construction=super::plan_carboxylic_polyester(&graph)?.map(EsterOwnerConstruction::CarboxylicPolyester);
        let selected=construction.as_ref().ok_or_else(||pending("diacyl assembly requires further parent selection")).and_then(|p|p.render(NameKind::Preferred));
        let designation=syntax.then_some(D::GeneralSystematic);
        return Ok(Some(OwnerSource {family:EsterOwnerFamily::CarboxylicPolyester,graph,construction,designation,selected,section:"P-65.6.3.3.4.2/P-15.3.1.2.2"}));
    }
    let plan=plan_alcohol_polyester(&graph)?;
    if let Some(p)=&plan {
        // Reconstructing the same molecule does not qualify a source
        // that moved one of the selected arms into the prefix.
        syntax &= p.arms.len()==alcohol.sites.len() && alcohol.sites.iter().all(|(_,o)|p.arms.iter().any(|a|a.oxygen==*o));
        syntax &= explicit==p.locants_required&&(!explicit||all_explicit);
        syntax &= if explicit {super::super::rooted_residue::numbered_graph_equivalent(&graph,&alcohol.numbering,&p.numbering)}else{super::super::rooted_residue::numbered_graph_equivalent(&alcohol.graph,&alcohol.numbering,&p.numbering)};
    }
    let selected=plan.as_ref().ok_or_else(||pending("polyol source has an unimplemented complete component operation")).and_then(|p|p.render(NameKind::Preferred));
    let available=plan.as_ref().is_some_and(|p|p.render(NameKind::Systematic).is_ok());
    let designation=(syntax&&available).then_some(if general||selected.is_err(){D::GeneralSystematic}else{D::Preferred});
    Ok(Some(OwnerSource {family:EsterOwnerFamily::AlcoholPolyester,graph,construction:plan.map(EsterOwnerConstruction::AlcoholPolyester),designation,selected,section:SECTION}))
}

// P-65.6.3.3.3.2 method2: the existing monoester/acyloxy AST
// builds the full structure, while this complete component plan proves
// that the supplied substitutive method is General rather than PIN.
pub(super) fn analyze_substitutive_source(name:&str)->Result<Option<OwnerSource>,NamingFailure> {
    let Some((organyl,anion_word))=name.rsplit_once(' ')else{return Ok(None);};
    if !anion_word.ends_with("ate")||!name.contains("oxy")||top_words(organyl)?.len()!=1{return Ok(None);}
    let descriptor=geometry::split(anion_word)?;
    let plain=descriptor.map(|(_,word)|format!("{organyl} {word}"));
    let ast=match parser::parse_organic_ast(plain.as_deref().unwrap_or(name)) {Ok(Some(a))=>a,Ok(None)|Err(NamingFailure::InvalidInput {..})=>return Ok(None),Err(e)=>return Err(e)};
    if !matches!(ast.principal,parser::OrganicPrincipalAst::Ester {double_chalcogen:8,carrier:8,..}){return Ok(None);}
    let (mut graph,binding)=parser::interpret_suffix_parent_ast(&ast)?;
    if let Some((d,_))=descriptor {
        if !organyl.contains("oxy"){return Ok(None);}
        geometry::insert(&mut graph,ast.carbons,d)?;
    }
    let Some(parser::OrganicPrincipalGroupAtoms::Ester {carbon,..})=binding else{return Ok(None);};
    // Interpret once. Equal acid or alcohol candidates keep the
    // original source binding; method 2 applies to unlike anions only.
    if descriptor.is_none(){if let Some(source)=super::carboxylic_polyester::competing_source(&ast,&graph,&carbon)? {return Ok(Some(source));}}
    if !organyl.contains("oxy"){return Ok(None);}
    let Some(plan)=plan_alcohol_polyester(&graph)?else{return Ok(None);};
    // P-65.6.3.3.3.2 explicitly qualifies this General method for
    // different anions. Other substitutive General forms keep their own
    // unresolved source qualification; do not infer permission from parsing.
    let first=&plan.arms[0].acyl;let mut different=false;
    for a in &plan.arms[1..] {if !same_rooted_component(first.fragment(),first.carbon(),a.acyl.fragment(),a.acyl.carbon())?{different=true;break;}}
    if !different{return Ok(None);}
    let arm=plan.arms.iter().find(|a|a.acyl.carbon()==carbon).ok_or_else(||pending("written principal anion is absent from the actual polyol ester ports"))?;
    // P-14/P-29/P-65: source grammar proves the rooted organyl;
    // the written acid path must match its own complete capped acid map.
    let syntax=!ast.unqualified_syntax&&super::super::plan::source_parent_plan_qualified(arm.acyl.acid_reference_parent(),&graph,ast.carbons);
    let available=plan.render(NameKind::Systematic).is_ok();
    let selected=plan.render(NameKind::Preferred);
    Ok(Some(OwnerSource {family:EsterOwnerFamily::AlcoholPolyester,graph,construction:Some(EsterOwnerConstruction::AlcoholPolyester(plan)),designation:(syntax&&available).then_some(D::GeneralSystematic),selected,section:"P-65.6.3.3.3.2 method2/P-14/P-29"}))
}
