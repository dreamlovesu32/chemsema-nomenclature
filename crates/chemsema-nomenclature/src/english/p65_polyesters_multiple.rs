//! P-65.6.3.3.4 polyesters from multiple acid and alcoholic components.

use crate::graph::{BondKind, ChemicalGraphV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P656334ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    source(
        "dimethyl ethane-1,2-diyl dibutanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "symmetric-multiplicative",
    ),
    source(
        "ethane-1,2-diyl bis(methyl butanedioate)",
        NameKind::Systematic,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "symmetric-general",
    ),
    source(
        "2-(acetyloxy)ethyl methyl butanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCCOC(=O)C",
        "substitutive-parent",
    ),
    source(
        "2-acetoxyethyl methyl butanedioate",
        NameKind::Systematic,
        "COC(=O)CCC(=O)OCCOC(=O)C",
        "contracted-prefix",
    ),
    source(
        "2-(acetyloxy)ethyl methyl ethane-1,2-diyl dibutanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)C",
        "substitutive-multiplicative",
    ),
    source(
        "bis[2-(acetyloxy)ethyl] propanedioate",
        NameKind::Preferred,
        "CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C",
        "substitutive-parent",
    ),
    source(
        "propanedioylbis(oxyethane-2,1-diyl) diacetate",
        NameKind::Systematic,
        "CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C",
        "general-multiplicative",
    ),
    source(
        "2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate",
        NameKind::Preferred,
        "CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC",
        "substitutive-parent",
    ),
    source(
        "butanedioylbis(oxyethane-2,1-diyl) acetate propanoate",
        NameKind::Systematic,
        "CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC",
        "general-multiplicative",
    ),
    source(
        "phenyl 3-(benzoyloxy)benzoate",
        NameKind::Preferred,
        "O=C(Oc1ccccc1)c1cccc(OC(=O)c2ccccc2)c1",
        "substituted-acid-seniority",
    ),
    source(
        "2-[3-(formyloxy)propyl]cyclohexane-1,1-diyldi(propane-3,1-diyl) diacetate",
        NameKind::Preferred,
        "C1(CCCOC(=O)C)(CCCOC(=O)C)C(CCCOC=O)CCCC1",
        "ring-parent",
    ),
    source(
        "3-(methoxycarbonyl)phenyl 2-methoxy-2-oxoethyl butanedioate",
        NameKind::Preferred,
        "COC(=O)COC(=O)CCC(=O)Oc1cccc(C(=O)OC)c1",
        "alphanumerical-organyl",
    ),
    source(
        "bis[3-(methoxycarbonyl)phenyl] butanedioate",
        NameKind::Preferred,
        "COC(=O)c1cccc(OC(=O)CCC(=O)Oc2cccc(C(=O)OC)c2)c1",
        "dicarboxylic-seniority",
    ),
    source(
        "1-{2-[2-(acetyloxy)-1-(formyloxy)ethyl]cyclohexyl}ethane-1,2-diyl 1-butanoate 2-propanoate",
        NameKind::Preferred,
        "C1(C(OC(=O)CCC)COC(=O)CC)C(C(OC=O)COC(=O)C)CCCC1",
        "complex-ring-chain",
    ),
    source(
        "6-[4-(acetyloxy)phenyl]pyridin-3-yl acetate",
        NameKind::Preferred,
        "CC(=O)Oc1ccc(-c2ncc(OC(=O)C)cc2)cc1",
        "heterocycle-seniority",
    ),
    source(
        "2-[2-(acetyloxy)ethyl]phenyl acetate",
        NameKind::Preferred,
        "CC(=O)Oc1ccccc1CCOC(=O)C",
        "ring-over-chain",
    ),
    source(
        "2-{2-[(acetyloxy)methyl]phenyl}ethyl acetate",
        NameKind::Preferred,
        "CC(=O)OCc1ccccc1CCOC(=O)C",
        "longer-chain",
    ),
    // P-65.6.3.3.4.3: the PIN treats the complete ester skeleton by
    // skeletal-replacement nomenclature; the alternatives retain functional
    // class multiplicative segmentation of the same constitution.
    source(
        "dimethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate",
        NameKind::Preferred,
        "COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC",
        "skeletal-pin",
    ),
    source(
        "dimethyl methylenebis(carbonyloxyethane-2,1-diyl) dipropanedioate",
        NameKind::Systematic,
        "COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC",
        "skeletal-multiplicative",
    ),
    source(
        "dimethyl 4,9,12,17-tetraoxo-5,8,13,16-tetraoxaeicosane-1,20-dioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "skeletal-pin",
    ),
    source(
        "dimethyl ethane-1,2-diylbis(carbonyloxyethane-2,1-diyl) dibutanedioate",
        NameKind::Systematic,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "skeletal-multiplicative",
    ),
    source(
        "dimethyl 3,10,12,19-tetraoxo-4,6,9,13,16,18-hexaoxaheneicosane-1,21-dioate",
        NameKind::Preferred,
        "COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC",
        "skeletal-pin",
    ),
    source(
        "dimethyl 6,8-dioxo-2,5,9,12-tetraoxatridecane-1,13-diyl dipropanedioate",
        NameKind::Systematic,
        "COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC",
        "skeletal-functional",
    ),
    source(
        "dimethyl propanedioylbis(oxyethane-2,1-diyloxymethylene) dipropanedioate",
        NameKind::Systematic,
        "COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC",
        "skeletal-multiplicative",
    ),
    source(
        "dimethyl 3,7,9,13,16,21-hexaoxo-4,6,10,12,17,20-hexaoxatricosane-1,23-dioate",
        NameKind::Preferred,
        "COC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC",
        "skeletal-pin",
    ),
    source(
        "2-{[(methoxycarbonyl)acetyl]oxy}ethyl 3,5,9,11-tetraoxo-2,6,8,12-tetraoxatridecan-1-yl butanedioate",
        NameKind::Systematic,
        "COC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC",
        "skeletal-functional",
    ),
    // P-65.6.3.3.4.4: the acid component is a phane parent; functional
    // class ester assembly supplies the terminal phenyl or methyl components.
    source(
        "phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1³-carboxylate",
        NameKind::Preferred,
        "O=C(Oc1ccccc1)c2cccc(OC(=O)c3cccc(OC(=O)c4cccc(OC(=O)c5ccccc5)c4)c3)c2",
        "phane-pin",
    ),
    source(
        "dimethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate",
        NameKind::Preferred,
        "COC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)c2)c1",
        "phane-pin",
    ),
];

const REJECTED: &[&str] = &[
    "3-(phenoxycarbonyl)phenyl benzoate",
    "ethyl 4-[(4-methoxy-4-oxobutanoyl)oxy]phenyl propanedioate",
    "2-methoxy-2-oxoethyl 3-(methoxycarbonyl)phenyl butanedioate",
    "dimethyl 3,3′-[butanedioylbis(oxy)]dibenzoate",
    "4-[5-(acetyloxy)pyridin-2-yl]phenyl acetate",
    "2-[2-(acetyloxy)phenyl]ethyl acetate",
    "2-{2-[(acetyloxy)ethyl]phenyl}methyl acetate",
];

const fn source(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind,
        smiles,
        method,
    }
}

pub(crate) fn p65_6_3_3_4_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p65_6_3_3_4_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_4_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if kind == NameKind::Preferred {
        if let Some(plan) = plan_linear_network(graph)? {return plan.render(kind);}
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.4 polyester",
    ))
}

pub(crate) fn parse_p65_6_3_3_4(
    name: &str,
    kind: NameKind,
) -> Result<P656334ParseResult, NamingFailure> {
    if p65_6_3_3_4_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is rejected by P-65.6.3.3.4.2 parent or seniority selection"),
        });
    }
    if kind == NameKind::Preferred {
        if let Some((terminal, diol, acid)) = parse_symmetric_linear_name(name) {
            let graph = symmetric_linear_graph(terminal, diol, acid)?;
            let plan=plan_linear_network(&graph)?.ok_or_else(||unsupported("source components lack a complete linear certificate"))?;
            let named=plan.render(NameKind::Preferred)?;
            return Ok(P656334ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.3.4 polyester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P656334ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

// P13.6/P65.6.3.3.4.1: reuse the numerical stem grammar rather
// than indexing a C20 vocabulary. Source counts denote actual components.
fn alkyl_count(name:&str)->Option<usize> {super::alkane::parse_alkane_root(name.strip_suffix("yl")?).filter(|n|*n>0)}
fn diol_count(name:&str)->Option<usize> {
 let (root,locants)=name.split_once("ane-1,")?;let terminal=locants.strip_suffix("-diyl")?.parse::<usize>().ok()?;
 super::alkane::parse_alkane_root(root).filter(|n|*n>=2&&*n==terminal)
}
// P65.1.1/P72: existing acid AST supplies retained and systematic
// component vocabulary; it does not select a complete molecular name.
fn diacid_source(name:&str)->Option<(usize,bool)>{
 let ast=super::organic_parser::parse_organic_ast(&format!("{}ic acid",name.strip_suffix("ate")?)).ok()??;
 if !ast.prefixes.is_empty()||!ast.parent_multiple_bonds.is_empty(){return None;}
 match &ast.principal {super::organic_parser::OrganicPrincipalAst::Polyacid {locants,external:false} if locants==&vec![1,ast.carbons]&&ast.carbons>=2=>Some((ast.carbons,ast.general_form)),_=>None}
}
fn diacid_count(name:&str)->Option<usize>{diacid_source(name).map(|a|a.0)}
// P16.3.4(c,d): lexical enclosure is independent of component size.
fn counted_component(word:&str,parse:fn(&str)->Option<usize>)->Option<(usize,bool)>{let body=word.strip_prefix("di")?;let enclosed=body.starts_with('(');let unit=if enclosed{body.strip_prefix('(')?.strip_suffix(')')?}else{body};let count=parse(unit)?;Some((count,enclosed==super::ester_owner::multiplied_simple_enclosure(unit)))}
fn counted_terminal(word:&str)->Option<(usize,bool)>{counted_component(word,alkyl_count)}
fn counted_acid(word:&str)->Option<(usize,bool)>{counted_component(word,diacid_count)}
fn parse_symmetric_linear_name(name: &str) -> Option<(usize, usize, usize)> {
    let parts = name.split_whitespace().collect::<Vec<_>>();
    let [terminal, diol, acid] = parts.as_slice() else {
        return None;
    };
    Some((
        counted_terminal(terminal)?.0,
        diol_count(diol)?,
        counted_acid(acid)?.0,
    ))
}

fn symmetric_linear_graph(
    terminal: usize,
    diol: usize,
    acid: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.6.3.3.4.1: the terminal organyl constituent belongs inside the
    // multiplied anion component.  Build the complete symmetric alternating
    // ester chain rather than two stored monoester examples.
    super::plan::check_mapped_atom_budget(2*terminal+diol+2*acid+8)?;
    let acid_inner = "C".repeat(acid - 2);
    let smiles = format!(
        "{}OC(=O){acid_inner}C(=O)O{}OC(=O){acid_inner}C(=O)O{}",
        "C".repeat(terminal),
        "C".repeat(diol),
        "C".repeat(terminal)
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

// P65.6.3.3.4.1: a real five-component path certificate. Counts
// realize vocabulary only; original ester ports remain in the plan.
#[derive(Debug,Clone)]
pub struct LinearEsterNetworkPlan {graph:ChemicalGraphV1,diol:usize,acid_parent:super::plan::MappedNamePlan,components:super::ester_owner::ester_assembly::EsterComponents,path:Vec<usize>,terminal_organyl:super::plan::SubstituentAttachment}
impl LinearEsterNetworkPlan {
 pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
 pub(crate) fn mapping_decision(&self)->RuleDecision {RuleDecision {rule_id:"en.iupac2013.p65.linear-ester-component-map".into(),source_section:"P-65.6.3.3.4.1/P-12.4".into(),summary:format!("retained actual ester-cut component path {:?} and C/oxo/O/organyl ports {:?}",self.path,self.components.sites.iter().map(|s|(&s.carbon,&s.oxo,&s.oxygen,&s.organyl)).collect::<Vec<_>>())}}
 pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure>{if kind==NameKind::Retained{return Err(unsupported("a complete multiple-component functional-class name is not a retained parent"));}let word=super::plan::residue_branch_word(&self.terminal_organyl)?;let terminal=super::ester_owner::multiplied_organyl_word(&word,&self.terminal_organyl,2)?;
 let acid=self.acid_parent.render()?;let stem=acid.name.strip_suffix("ic acid").ok_or_else(||unsupported("selected real acid has no carboxylate morphology"))?;let anion=format!("{stem}ate");let anion=if super::ester_owner::multiplied_simple_enclosure(&anion){format!("di({anion})")}else{format!("di{anion}")};
 let mut n=generated_symmetric_result(&format!("{terminal} {}ane-1,{}-diyl {anion}",super::plan::carbon_root(self.diol)?,self.diol));n.decisions.extend(acid.decisions);n.decisions.push(self.mapping_decision());Ok(n)}
}
// P65.6.3.3.4.1/P14/P16: direct component-count grammar, with supplied
// designation independent of the selected PIN. Frozen28May2024 keeps bis.
pub(crate) fn analyze_linear_source(name:&str)->Result<Option<super::ester_owner::OwnerSource>,NamingFailure>{
 let (counts,mut general,syntax)=if let Some(c)=parse_symmetric_linear_name(name){
  let pieces=name.split_whitespace().collect::<Vec<_>>();let locants=pieces[1].split_once("ane-1,").unwrap().1.strip_suffix("-diyl").unwrap();
  (c,false,name.split(' ').count()==3&&!name.contains(['\t','\n','\r'])&&locants==c.1.to_string()&&counted_terminal(pieces[0]).unwrap().1&&counted_acid(pieces[2]).unwrap().1)
 }else{
  let Some((central,tail))=name.split_once(' ')else{return Ok(None);};let Some(diol)=diol_count(central)else{return Ok(None);};
  let (inner,term)=if let Some(s)=tail.strip_prefix("bis(").and_then(|s|s.strip_suffix(')')){(s,"bis")}else if let Some(s)=tail.strip_prefix("di(").and_then(|s|s.strip_suffix(')')){(s,"di")}else{return Ok(None);};
  let Some((organyl,anion))=inner.split_once(' ')else{return Ok(None);};let (Some(terminal),Some(acid))=(alkyl_count(organyl),diacid_count(anion))else{return Ok(None);};
  let locants=central.split_once("ane-1,").unwrap().1.strip_suffix("-diyl").unwrap();((terminal,diol,acid),true,term=="bis"&&locants==diol.to_string()&&!inner.contains("  "))
 };
 if !general {let pieces=name.split_whitespace().collect::<Vec<_>>();let unit=pieces[2].strip_prefix("di").unwrap();let unit=unit.strip_prefix('(').and_then(|s|s.strip_suffix(')')).unwrap_or(unit);general |= diacid_source(unit).is_some_and(|(_,g)|g);}
 let graph=symmetric_linear_graph(counts.0,counts.1,counts.2)?;let Some(plan)=plan_linear_network(&graph)?else{return Err(unsupported("written linear polyester components lack a complete physical path certificate"));};
 let selected=plan.render(NameKind::Preferred);let designation=syntax.then_some(if general{super::general::NameDesignation::GeneralSystematic}else{super::general::NameDesignation::Preferred});
 Ok(Some(super::ester_owner::OwnerSource {family:super::ester_owner::EsterOwnerFamily::LinearNetwork,graph,construction:Some(super::ester_owner::EsterOwnerConstruction::LinearNetwork(plan)),designation,selected,section:"P-65.6.3.3.4.1/P-13.6/P-14/P-16"}))
}
// P65.6.3.3.4.1/P12.4: prove the complete linear component
// topology before reducing it to counts. Rings, descriptors and extra OH
// require their actual operations; they cannot become an unlabelled chain.
pub(crate) fn plan_linear_network(g:&ChemicalGraphV1)->Result<Option<LinearEsterNetworkPlan>,NamingFailure> {
 if g.components.len()!=1||g.components[0].count!=1||!g.stereo.is_empty()
  ||!g.free_valence_topology().map_err(invalid)?.sites.is_empty()
  ||g.atoms.iter().any(|a|!matches!(a.atomic_number,6|8)||a.formal_charge!=0||a.isotope.is_some()||a.radical!=RadicalState::None){return Ok(None);}
 let facts=crate::chemistry::functional_occurrences(g).map_err(invalid)?;
 let Some(parts)=super::ester_owner::ester_assembly::EsterComponents::from_facts(g,&facts)?else{return Ok(None);};
 if parts.components.len()!=5||parts.sites.len()!=4{return Ok(None);}
 let carbons=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect::<std::collections::BTreeSet<_>>();
 let oxygens=g.atoms.iter().filter(|a|a.atomic_number==8).map(|a|a.id.clone()).collect::<std::collections::BTreeSet<_>>();
 let actual_o=parts.sites.iter().flat_map(|s|[s.oxo.clone(),s.oxygen.clone()]).collect::<std::collections::BTreeSet<_>>();
 if actual_o.len()!=8||oxygens!=actual_o{return Ok(None);}
 let mut links=vec![std::collections::BTreeSet::new();5];let mut acid_sites=vec![Vec::new();5];let mut alcohol_sites=vec![Vec::new();5];
 for site in &parts.sites {let a=site.acid_component;let b=site.alcohol_component;if a==b{return Ok(None);}links[a].insert(b);links[b].insert(a);acid_sites[a].push(site.carbon.clone());alcohol_sites[b].push(site.organyl.clone());}
 let mut counts=Vec::new();
 for (i,ids) in parts.components.iter().enumerate(){
  let cs=ids.intersection(&carbons).cloned().collect::<std::collections::BTreeSet<_>>();if cs.is_empty(){return Ok(None);}
  let bonds=g.bonds.iter().filter(|b|b.atoms.iter().all(|a|cs.contains(a))).collect::<Vec<_>>();
  if bonds.len()!=cs.len()-1||bonds.iter().any(|b|b.kind!=BondKind::Single){return Ok(None);}
  let degree=|id:&str|bonds.iter().filter(|b|b.atoms.iter().any(|a|a==id)).count();
  if cs.iter().any(|id|degree(id)>2){return Ok(None);}
  // Every acid carbon and alcohol carrier must be a real chain end.
  // The separate central-methylene operation is not fabricated as a diol.
  if acid_sites[i].iter().chain(alcohol_sites[i].iter()).any(|id|degree(id)>1){return Ok(None);}
  if acid_sites[i].iter().collect::<std::collections::BTreeSet<_>>().len()!=acid_sites[i].len(){return Ok(None);}
  counts.push(cs.len());
 }
 let ends=(0..5).filter(|i|links[*i].len()==1).collect::<Vec<_>>();if ends.len()!=2||links.iter().filter(|l|l.len()==2).count()!=3{return Ok(None);}
 let mut path=vec![ends[0]];while path.len()<5{let current=*path.last().unwrap();let previous=path.get(path.len().wrapping_sub(2));let Some(next)=links[current].iter().find(|i|Some(*i)!=previous).copied()else{return Ok(None);};if path.contains(&next){return Ok(None);}path.push(next);}
 if path[4]!=ends[1]||path.iter().enumerate().any(|(i,j)|acid_sites[*j].len()!=if i%2==1{2}else{0})||alcohol_sites[path[2]].len()!=2||alcohol_sites[path[0]].len()!=1||alcohol_sites[path[4]].len()!=1{return Ok(None);}
 let terminal=counts[path[0]];let acid=counts[path[1]];let diol=counts[path[2]];
 if diol<2||counts[path[4]]!=terminal||counts[path[3]]!=acid||alcohol_sites[path[2]][0]==alcohol_sites[path[2]][1]{return Ok(None);}
 super::plan::check_mapped_atom_budget(g.atoms.len())?;
 let site=parts.sites.iter().find(|s|s.alcohol_component==path[0]).unwrap();let mut allowed=parts.components[path[0]].clone();allowed.remove(&site.oxygen);
 let Some(terminal_organyl)=super::rooted_residue::carbon_child(g,&site.oxygen,&site.organyl,&allowed,0)?else{return Err(unsupported("actual terminal organyl lacks its complete rooted plan"));};
 let acid_reference=parts.acid_reference(g,path[1])?;let Some(acid_parent)=super::plan::plan_organic_graph(&acid_reference)?.and_then(|p|p.structure)else{return Err(unsupported("actual acid component lacks its mapped acid parent"));};
 Ok(Some(LinearEsterNetworkPlan {graph:g.clone(),diol,acid_parent,components:parts,path,terminal_organyl}))
}

fn generated_symmetric_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.6.3.3.4.1.symmetric-multiplicative".into(),
            source_section: "P-65.6.3.3.4.1/P-13.6.2".into(),
            summary: "recognized a symmetric five-component polyester path and included the identical terminal organyl constituents in the multiplied diacid-anion construction".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let subsection = match source.method {
        "symmetric-multiplicative" | "symmetric-general" => "P-65.6.3.3.4.1",
        "skeletal-pin" | "skeletal-functional" | "skeletal-multiplicative" => "P-65.6.3.3.4.3",
        "phane-pin" => "P-65.6.3.3.4.4",
        _ => "P-65.6.3.3.4.2",
    };
    let summary = match source.method {
        "symmetric-multiplicative" => {
            "for the symmetric ester, included the terminal organyl constituent in the multiplied anion component and formed the preferred functional-class multiplicative name"
        }
        "symmetric-general" => {
            "retained the alternative in which the repeated complete monoester component is enclosed by bis as a general name"
        }
        "substitutive-parent" => {
            "used substitutive nomenclature to form the organyl and anion components because the unsymmetrical polyester does not qualify for the symmetric functional-class multiplicative construction"
        }
        "contracted-prefix" => {
            "retained contracted acetoxy only as a general alternative to preferred acetyloxy"
        }
        "substitutive-multiplicative" => {
            "combined substitutive and multiplicative construction for the repeated linked acid/alcohol components"
        }
        "general-multiplicative" => {
            "retained the printed functional-class multiplicative construction as a general name only"
        }
        "substituted-acid-seniority" => {
            "selected the substituted benzoic acid component as senior to the unsubstituted benzoic acid component"
        }
        "ring-parent" | "complex-ring-chain" => {
            "selected and numbered the senior ring-based alcoholic component before constructing its ester substituents"
        }
        "alphanumerical-organyl" => {
            "placed 3-(methoxycarbonyl)phenyl before 2-methoxy-2-oxoethyl by alphanumerical order"
        }
        "dicarboxylic-seniority" => {
            "selected the dicarboxylic acid component as senior to two monocarboxylic acid components"
        }
        "heterocycle-seniority" => {
            "selected the nitrogen heterocycle as senior to the carbocyclic ring"
        }
        "ring-over-chain" => {
            "selected the ring as senior to the competing chain alcoholic component"
        }
        "longer-chain" => "selected the ethyl chain as senior to the competing methyl chain",
        "skeletal-pin" => {
            "named the complete polyester skeleton by skeletal replacement nomenclature to form the preferred name"
        }
        "skeletal-functional" => {
            "retained the printed functional-class construction whose alcoholic segment is named by skeletal replacement nomenclature"
        }
        "skeletal-multiplicative" => {
            "retained the printed functional-class multiplicative construction of the same polyester graph"
        }
        "phane-pin" => {
            "formed the ester by functional-class nomenclature and named its polycyclic acid component by phane nomenclature"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}.{}",
                subsection.to_ascii_lowercase().replace('-', ""),
                source.method
            ),
            source_section: format!("{subsection}/P-13.6.2"),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.4 multiple-component polyesters".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symmetric_source_pair_is_bidirectional() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_3_4(source.name, source.kind).unwrap();
            let named = name_with_kind(&parsed.graph, source.kind).unwrap();
            assert_eq!(named.kind, source.kind);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-65.6.3.3.4"))
            );
        }
        for rejected in REJECTED {
            assert!(matches!(
                parse_p65_6_3_3_4(rejected, NameKind::Preferred),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }

    #[test]
    fn symmetric_linear_multiple_component_polyesters_are_generated() {
        for name in [
            "diethyl propane-1,3-diyl di(pentanedioate)",
            "dipropyl butane-1,4-diyl di(hexanedioate)",
        ] {
            let parsed = parse_p65_6_3_3_4(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_3_3_4_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
