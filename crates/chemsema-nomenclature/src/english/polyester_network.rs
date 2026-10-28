//! P65.6.3.3.4.1/P15/P29: actual polyol-centred acid/alcohol networks.
use super::*;
use super::ester_assembly::{EsterComponents,attach,fragment,same_rooted_component};
use crate::english::{plan::{MappedNamePlan,ParentFamily,GroupRole},organic_parser as parser};
const SECTION:&str="P-65.6.3.3.4.1/P-15.3/P-29/P-16";
fn unresolved(m:&str)->NamingFailure {NamingFailure::Unresolved {message:m.into(),rule_area:SECTION.into(),causes:vec![]}}
#[derive(Debug,Clone)]
pub struct NetworkArm {pub central_carbon:String,pub central_oxygen:String,pub acid_carbon:String,pub terminal_carbon:String,pub acid:MappedNamePlan,pub terminal:SubstituentAttachment}
#[derive(Debug,Clone)]
pub struct EsterNetworkPlan {graph:ChemicalGraphV1,components:EsterComponents,central_index:usize,alcohol:AlcoholOrganylPlan,numbering:Vec<String>,arms:Vec<NetworkArm>,preferred_issue:Option<NamingFailure>}
impl EsterNetworkPlan {
 pub fn graph(&self)->&ChemicalGraphV1{&self.graph}
 pub(crate) fn mapping_decision(&self)->RuleDecision {let mut d=trace(SECTION,&format!("retained {} real components, central component {}, complete alcohol maps and acid/terminal ports {:?}",self.components.components.len(),self.central_index,self.arms.iter().map(|a|(&a.central_carbon,&a.central_oxygen,&a.acid_carbon,&a.terminal_carbon)).collect::<Vec<_>>()));d.rule_id="en.iupac2013.p65.ester-network-component-map".into();d}
 pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure>{
  if kind==NameKind::Retained{return Err(failure("the complete ester network is not a retained parent"));}
  let count=self.arms.len();let first=&self.arms[0];let terminal=crate::english::plan::residue_branch_word(&first.terminal)?;let terminal=multiplied_organyl_word(&terminal,&first.terminal,count)?;
  let acid=first.acid.render()?;let stem=acid.name.strip_suffix("ic acid").ok_or_else(||unresolved("actual network acid lacks its carboxylate operation"))?;let anion=format!("{stem}ate");
  let substituted=!first.acid.suffix_operation_prefix_records().is_empty();
  let multiplier=if substituted{crate::english::fundamentals::complex_numerical_term(count)}else{crate::english::fundamentals::basic_numerical_term(count)}.map_err(|m|invalid(&m))?;
  let anion=if substituted||anion.chars().any(|c|c.is_ascii_digit())||multiplied_simple_enclosure(&anion){enclose(&anion)}else{anion};
  let central=self.alcohol.word(&self.numbering,&self.arms.iter().map(|a|a.central_carbon.clone()).collect::<Vec<_>>())?;
  // Complete realization precedes the optional Preferred choice. A
  // proved General functional-class name survives a pending higher method.
  if kind==NameKind::Preferred{if let Some(e)=&self.preferred_issue{return Err(e.clone());}}
  let mut n=result(format!("{terminal} {central} {multiplier}{anion}"),if self.preferred_issue.is_some(){NameKind::Systematic}else{NameKind::Preferred},SECTION);
  if let Some(e)=&self.preferred_issue{n.warnings.push(format!("General network construction; Preferred method unresolved: {e:?}"));}n.decisions.extend(acid.decisions);n.decisions.push(self.mapping_decision());Ok(n)
 }
}
pub(crate) fn plan_network(g:&ChemicalGraphV1)->Result<Option<EsterNetworkPlan>,NamingFailure>{
 if !closed(g){return Ok(None);}let facts=crate::chemistry::functional_occurrences(g).map_err(|m|invalid(&m))?;
 if crate::english::plan::principal_functional_class(g,&facts)!=Some("esters")||!crate::english::acyl_class_plan::acyl_class_occurrences(g)?.is_empty(){return Ok(None);}
 let Some(parts)=EsterComponents::from_facts(g,&facts)?else{return Ok(None);};
 let acids=parts.sites.iter().map(|s|s.acid_component).collect::<BTreeSet<_>>();let alcohols=parts.sites.iter().map(|s|s.alcohol_component).collect::<BTreeSet<_>>();let count=acids.len();
 // A physical star has one polyvalent alcoholic centre, one independent
 // terminal alcohol per two-port acid, and no hidden or cyclic component.
 if count<2||parts.sites.len()!=2*count||parts.components.len()!=2*count+1||alcohols.len()!=count+1||!acids.is_disjoint(&alcohols){return Ok(None);}
 let centres=alcohols.iter().filter(|i|parts.sites.iter().filter(|s|s.alcohol_component==**i).count()>1).copied().collect::<Vec<_>>();let [central_index]=centres.as_slice()else{return Ok(None);};let central_index=*central_index;
 if parts.sites.iter().filter(|s|s.alcohol_component==central_index).count()!=count{return Ok(None);}
 for i in &acids {let sites=parts.sites.iter().filter(|s|s.acid_component==*i).collect::<Vec<_>>();if sites.len()!=2||sites[0].carbon==sites[1].carbon||sites.iter().filter(|s|s.alcohol_component==central_index).count()!=1{return Ok(None);}}
 crate::english::plan::check_mapped_atom_budget(g.atoms.len())?;
 let reference=parts.alcohol_reference(g,central_index)?;let oxygens=parts.sites.iter().filter(|s|s.alcohol_component==central_index).map(|s|s.oxygen.clone()).collect::<BTreeSet<_>>();
 let Some(alcohol)=plan_alcohol_organyl(&reference,&oxygens)?else{return Err(unresolved("actual network centre lacks its complete alcohol organyl operation"));};let numbering=alcohol.numbering();
 let mut arms=Vec::new();let mut preferred_issue=None;let mut acid_reference:Option<(ChemicalGraphV1,String)>=None;let mut terminal_reference:Option<(ChemicalGraphV1,String)>=None;
 for index in acids {
  let sites=parts.sites.iter().filter(|s|s.acid_component==index).collect::<Vec<_>>();let inner=*sites.iter().find(|s|s.alcohol_component==central_index).unwrap();let outer=*sites.iter().find(|s|s.alcohol_component!=central_index).unwrap();
  let acid_graph=parts.acid_reference(g,index)?;
  // This carbon-parent domain cannot certify an unimplemented heterocyclic,
  // replacement or phane competitor. Do not turn a partial method into PIN.
  if acid_graph.atoms.iter().any(|a|!matches!(a.atomic_number,6|8|9|17|35|53)){return Err(unresolved("network acid has a further hetero-parent/method obligation"));}
  let Some(acid)=crate::english::plan::plan_organic_graph(&acid_graph)?.and_then(|p|p.structure)else{return Err(unresolved("actual network acid lacks a complete mapped parent"));};
  if !matches!(acid.parent_family(),ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain){preferred_issue=Some(unresolved("network cyclic acid requires its full parent and higher-method comparison"));}
  let actual=acid.groups().iter().filter_map(|a|if a.role==GroupRole::PrincipalAcid{if let crate::chemistry::FunctionalOccurrence::Carboxyl{carbon,..}=&a.occurrence{Some(carbon.clone())}else{None}}else{None}).collect::<BTreeSet<_>>();
  if actual!=BTreeSet::from([inner.carbon.clone(),outer.carbon.clone()]){return Err(unresolved("network acid parent does not retain both actual carboxyl ports"));}
  if !same_rooted_component(&acid_graph,&inner.carbon,&acid_graph,&outer.carbon)?{return Err(unresolved("nonequivalent acid ports require explicit component attachment locants"));}
  if let Some((other,root))=&acid_reference {if !same_rooted_component(&acid_graph,&inner.carbon,other,root)?{return Err(unresolved("different network acid components require parent/method and attachment comparison"));}}else{acid_reference=Some((acid_graph.clone(),inner.carbon.clone()));}
  let mut allowed=parts.components[outer.alcohol_component].clone();allowed.remove(&outer.oxygen);
  if g.atoms.iter().filter(|a|allowed.contains(&a.id)).any(|a|!matches!(a.atomic_number,6|9|17|35|53)){return Err(unresolved("terminal network alcohol needs its further functional/replacement operation"));}
  let Some(terminal)=crate::english::rooted_residue::carbon_child(g,&outer.oxygen,&outer.organyl,&allowed,0)?else{return Err(unresolved("terminal network organyl has no complete rooted plan"));};
  if !matches!(terminal.structure,SubstituentStructure::Hydrocarbyl{..}|SubstituentStructure::Phenyl{..}|SubstituentStructure::CarbonRing{..}){return Err(unresolved("terminal components lack their complete carbon organyl operation"));}
  if matches!(terminal.structure,SubstituentStructure::Phenyl{..}|SubstituentStructure::CarbonRing{..}){preferred_issue=Some(unresolved("cyclic terminal components require the full network higher-method comparison"));}
  let (leaf,root)=fragment(g,&allowed,&outer.organyl);if let Some((other,other_root))=&terminal_reference{if !same_rooted_component(&leaf,&root,other,other_root)?{return Err(unresolved("unequal terminal components require their real component locants"));}}else{terminal_reference=Some((leaf,root));}
  arms.push(NetworkArm {central_carbon:inner.organyl.clone(),central_oxygen:inner.oxygen.clone(),acid_carbon:inner.carbon.clone(),terminal_carbon:outer.organyl.clone(),acid,terminal});
 }
 Ok(Some(EsterNetworkPlan {graph:g.clone(),components:parts,central_index,alcohol,numbering,arms,preferred_issue}))
}
struct WrittenAcid {graph:ChemicalGraphV1,sites:Vec<(String,String,String)>,qualified:bool,general:bool,substituted:bool}
fn written_acid(word:&str)->Result<Option<WrittenAcid>,NamingFailure>{
 let Some(stem)=word.strip_suffix("ate")else{return Ok(None);};let source_acid=format!("{stem}ic acid");let Some(ast)=parser::parse_organic_ast(&source_acid)?else{return Ok(None);};
 if !matches!(&ast.principal,parser::OrganicPrincipalAst::Polyacid{locants,..} if locants.len()==2){return Ok(None);}
 let (graph,binding)=parser::interpret_suffix_parent_ast(&ast)?;let Some(parser::OrganicPrincipalGroupAtoms::Polyacid{sites})=binding else{return Ok(None);};
 let parent=crate::english::plan::plan_organic_graph(&graph)?.and_then(|p|p.structure);// P65.1.1.2.2: the retained General diacid vocabulary allows
 // functionalization, not substitution. Its prefix graph can still be read.
 let retained_substitution=parser::retained_diacid_source_parent(&source_acid).is_some()&&!ast.prefixes.is_empty();
 let qualified=!ast.unqualified_syntax&&!retained_substitution&&parent.as_ref().is_some_and(|p|crate::english::plan::source_parent_plan_qualified(p,&graph,ast.carbons));
 Ok(Some(WrittenAcid {graph,sites,qualified,general:ast.general_form,substituted:!ast.prefixes.is_empty()}))
}
fn counted_acid(word:&str,count:usize)->Result<Option<(WrittenAcid,bool)>,NamingFailure>{
 for (n,term) in crate::english::orthography::source_multipliers(word){if n!=count{continue;}let body=word.strip_prefix(term).unwrap();
  let (unit,mark)=if let Some((unit,tail,mark))=crate::english::orthography::split_source_enclosure(body).map_err(|m|invalid(&m))?{if !tail.is_empty(){continue;}(unit,Some(mark))}else{(body,None)};
  if let Some(a)=written_acid(unit)?{let expected=if a.substituted{crate::english::fundamentals::complex_numerical_term(count)}else{crate::english::fundamentals::basic_numerical_term(count)}.map_err(|m|invalid(&m))?;let enclosed=a.substituted||unit.chars().any(|c|c.is_ascii_digit())||multiplied_simple_enclosure(unit);let q=term==expected&&mark.is_some()==enclosed&&mark.is_none_or(|m|m==crate::english::plan::derived_residue_marks(unit).0);return Ok(Some((a,q)));}
 }Ok(None)
}
fn organyl(word:&str)->Result<Option<((ChemicalGraphV1,String),usize,bool,bool)>,NamingFailure>{
 let Some((tail,count,unit,_,qualified,general))=parser::carbon_branch_token(word,false,false)?else{return Ok(None);};if !tail.is_empty(){return Ok(None);}
 match &unit{parser::MononuclearSubstituentAst::Hydrocarbyl{order,..} if *order!=FreeValenceOrderV1::Single=>return Err(invalid("ester terminal organyl requires one single free valence")),parser::MononuclearSubstituentAst::Hydrocarbyl{..}|parser::MononuclearSubstituentAst::Phenyl|parser::MononuclearSubstituentAst::CarbonRing{..}=>(),_=>return Err(invalid("ester alcoholic component requires a carbon attachment"))}
 Ok(Some((parser::carbon_child_ast_graph(&unit)?,count,qualified,general)))
}
pub(crate) fn analyze_source(name:&str)->Result<Option<OwnerSource>,NamingFailure>{
 let words=top_words(name)?;
 let (central,acid,terminal,mut syntax,general)=if words.len()==3{
  let Some(central)=written_alcohol(words[1])?else{return Ok(None);};let count=central.sites.len();let Some((acid,aq))=counted_acid(words[2],count)?else{return Ok(None);};let Some((terminal,n,tq,tg))=organyl(words[0])?else{return Ok(None);};if n!=count{return Err(invalid("terminal and central network multiplicities disagree"));}let general=acid.general||tg;let syntax=central.qualified&&acid.qualified&&aq&&tq;(central,acid,terminal,syntax,general)
 }else if words.len()==2{
  let Some(central)=written_alcohol(words[0])?else{return Ok(None);};let count=central.sites.len();let mut group=None;
  for (n,term) in crate::english::orthography::source_multipliers(words[1]){if n!=count{continue;}let body=words[1].strip_prefix(term).unwrap();let Some((inside,tail,mark))=crate::english::orthography::split_source_enclosure(body).map_err(|m|invalid(&m))?else{continue;};if !tail.is_empty(){continue;}group=Some((inside,term,mark));break;}
  let Some((inside,term,mark))=group else{return Ok(None);};let inner=top_words(inside)?;if inner.len()!=2{return Ok(None);}let Some((terminal,n,tq,_))=organyl(inner[0])?else{return Ok(None);};if n!=1{return Err(invalid("each repeated acid arm has exactly one terminal organyl"));}let Some(acid)=written_acid(inner[1])?else{return Ok(None);};let syntax=central.qualified&&acid.qualified&&tq&&term==crate::english::fundamentals::complex_numerical_term(count).map_err(|m|invalid(&m))?&&mark==crate::english::plan::derived_residue_marks(inside).0;(central,acid,terminal,syntax,true)
 }else{return Ok(None);};
 // Omitted acid attachment positions can be used only when both ports are
 // chemically equivalent; no arbitrary first site chooses a constitution.
 if !same_rooted_component(&acid.graph,&acid.sites[0].0,&acid.graph,&acid.sites[1].0)?{return Err(NamingFailure::Ambiguous{message:"network acid source omits nonequivalent attachment positions".into()});}
 let atoms=acid.graph.atoms.len().saturating_sub(1).saturating_add(terminal.0.atoms.len()).saturating_mul(central.sites.len()).saturating_add(central.graph.atoms.len());crate::english::plan::check_mapped_atom_budget(atoms)?;
 let outer=&acid.sites[1];let mut arm=attach(&acid.graph,&[(outer.0.clone(),outer.1.clone(),outer.2.clone())],&[terminal],&[0])?;
 let root=acid.sites[0].0.clone();let removed=&acid.sites[0].2;arm.atoms.retain(|a|&a.id!=removed);arm.bonds.retain(|b|!b.atoms.contains(removed));arm.components[0].atoms.retain(|a|a!=removed);
 let sites=central.sites.iter().map(|(c,o)|(c.clone(),c.clone(),o.clone())).collect::<Vec<_>>();let graph=attach(&central.graph,&sites,&[(arm,root)],&vec![0;sites.len()])?;
 // P41/P65/P29: General permission is proved from original class,
 // complete source components, equivalent acid ports and a valid central
 // source map. An optional Preferred-method failure cannot erase it.
 let source_facts=crate::chemistry::functional_occurrences(&graph).map_err(|m|invalid(&m))?;
 syntax &= crate::english::plan::principal_functional_class(&graph,&source_facts)==Some("esters")&&crate::english::acyl_class_plan::acyl_class_occurrences(&graph)?.is_empty();
 let central_oxygens=central.sites.iter().map(|(_,o)|o.clone()).collect::<BTreeSet<_>>();
 let central_source=plan_alcohol_organyl(&central.graph,&central_oxygens);
 syntax &= match &central_source {Ok(Some(p))=>crate::english::rooted_residue::numbered_graph_equivalent(&central.graph,&central.numbering,&p.numbering()),_=>false};
 let planned=plan_network(&graph);let (construction,selected)=match planned {Ok(Some(p))=>{syntax &= crate::english::rooted_residue::numbered_graph_equivalent(&central.graph,&central.numbering,&p.numbering);let selected=p.render(NameKind::Preferred);(Some(EsterOwnerConstruction::Network(p)),selected)},Ok(None)=>(None,Err(unresolved("direct network graph requires its full method operation"))),Err(e)=>(None,Err(e))};
 let available=construction.as_ref().is_some_and(|p|p.render(NameKind::Systematic).is_ok());
 let designation=(syntax&&available).then_some(if general||selected.is_err(){D::GeneralSystematic}else{D::Preferred});
 Ok(Some(OwnerSource{family:EsterOwnerFamily::Network,graph,construction,designation,selected,section:SECTION}))
}
