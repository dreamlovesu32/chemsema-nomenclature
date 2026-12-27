//! P15.3.1.2.2/P29.4.2/P65.6.3.3.3: mapped central groups and terminal carbon arms.
use super::super::ester_assembly::{Bridge, CompoundArm, alcohol_bridge};
use super::*;
#[derive(Debug, Clone)]
pub(crate) struct CompoundOrganyl {
    central: Central,
    pub arms: Vec<CompoundArm>,
}
#[derive(Debug, Clone)]
enum Central {
    Carbon(MappedNamePlan),
    Bridge { atom: String, group: Bridge },
}
impl CompoundOrganyl {
    pub(super) fn carbon_parent(&self) -> Option<&MappedNamePlan> {
        match &self.central {
            Central::Carbon(p) => Some(p),
            Central::Bridge { .. } => None,
        }
    }

    pub(crate) fn dioxy_chain(&self) -> bool {
        matches!(
            &self.central,
            Central::Bridge {
                group: Bridge::DioxyChain(_),
                ..
            }
        )
    }
    pub(super) fn bridge_decision(&self) -> Option<RuleDecision> {
        let Central::Bridge { atom, group } = &self.central else {
            return None;
        };
        let (section, modifier) = match group {
            Bridge::DioxyChain(path) => (
                "P-15.3.1.2.2.4/P-16.3.6",
                format!(
                    "bridging chain {path:?} between {} and {}",
                    self.arms[0].central, self.arms[1].central
                ),
            ),
            Bridge::Oxy => ("P-15.3.1.2.2/P-16.3.6", "oxy".to_owned()),
            Bridge::Azanediyl => ("P-15.3.1.2.2/P-62.2.5.1", "azanediyl".to_owned()),
            Bridge::Alkyl(path) => (
                "P-15.3.1.2.2/P-29.1.3/P-62.2.5.1",
                format!("N-alkyl {path:?}"),
            ),
            Bridge::Nitroso { nitrogen, oxygen } => (
                "P-15.3.1.2.2/P-61.5.2/P-62.2.5.1",
                format!("nitroso {nitrogen}={oxygen}"),
            ),
        };
        Some(trace(
            section,
            &format!("equivalent linear arms share bridge atom {atom} with {modifier}"),
        ))
    }

    pub fn numbering(&self) -> Vec<String> {
        let mut ids = match &self.central {
            Central::Carbon(p) => p
                .numbering()
                .iter()
                .map(|a| a.atom.clone())
                .collect::<Vec<_>>(),
            Central::Bridge {
                group: Bridge::DioxyChain(path),
                ..
            } => path.clone(),
            Central::Bridge { atom, .. } => vec![atom.clone()],
        };
        ids.extend(self.arms.iter().flat_map(|a| a.path.iter().rev().cloned()));
        ids
    }
    pub fn word(&self) -> Result<String, NamingFailure> {
        let head = match &self.central {
            Central::Carbon(central) => {
                let mut sites = self
                    .arms
                    .iter()
                    .map(|a| {
                        locant(
                            &central
                                .numbering()
                                .iter()
                                .map(|a| a.atom.clone())
                                .collect::<Vec<_>>(),
                            &a.central,
                        )
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                sites.sort_unstable();
                let labels = sites
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
                let root =
                    if central.parent_family() == ParentFamily::BenzeneParent && sites.len() == 2 {
                        format!("{labels}-phenylene")
                    } else {
                        format!(
                            "{}-{labels}-{}yl",
                            central.carbon_parent_hydride_word()?,
                            multiplier(sites.len())?
                        )
                    };
                let prefixes = central.suffix_operation_prefixes(false)?;
                let join = if !prefixes.is_empty() && root.starts_with(|c: char| c.is_ascii_digit())
                {
                    "-"
                } else {
                    ""
                };
                format!("{prefixes}{join}{root}")
            }
            Central::Bridge { group, .. } => match group {
                Bridge::DioxyChain(path) if path.len() == 1 => "methylene".into(),
                Bridge::DioxyChain(path) => format!(
                    "{}ane-1,{}-diyl",
                    crate::english::plan::carbon_root(path.len())?,
                    path.len()
                ),
                Bridge::Oxy => "oxy".into(),
                Bridge::Azanediyl => "azanediyl".into(),
                Bridge::Alkyl(path) => format!(
                    "({}ylazanediyl)",
                    crate::english::plan::carbon_root(path.len())?
                ),
                Bridge::Nitroso { .. } => "(nitrosoazanediyl)".into(),
            },
        };
        // P15.3.1.2.2.4 and frozen24June2020 P65 erratum: terminal
        // component's low locant faces the multiplied ester; cite that end last.
        let n = self.arms[0].path.len();
        let arm = if n == 1 {
            "methylene".into()
        } else {
            format!("{}ane-{n},1-diyl", crate::english::plan::carbon_root(n)?)
        };
        if self.dioxy_chain() {
            return Ok(format!("{head}bis(oxy{arm})"));
        }
        if !self.arms[0].halogens.is_empty() {
            use crate::english::alkane::{Substituent, group_substituents, render_prefix_groups};
            let prefixes = self.arms[0]
                .halogens
                .iter()
                .map(|h| {
                    let (_, word) = crate::english::halogen::carbon_halogen_prefixes()
                        .find(|(z, _)| *z == h.element)
                        .ok_or_else(|| pending(&format!("unmapped halo atom {}", h.atom)))?;
                    Ok(Substituent {
                        locant: h.locant,
                        base_name: word.into(),
                        alphabet_key: word.into(),
                        complex: false,
                    })
                })
                .collect::<Result<Vec<_>, NamingFailure>>()?;
            let label = render_prefix_groups(&group_substituents(&prefixes))
                .ok_or_else(|| pending("unsupported arm halogen multiplicity"))?;
            return Ok(format!("{head}bis({label}{arm})"));
        }
        let term = if n == 1 {
            crate::english::fundamentals::complex_numerical_term(self.arms.len())
        } else {
            crate::english::fundamentals::basic_numerical_term(self.arms.len())
        }
        .map_err(|m| invalid(&m))?;
        Ok(format!("{head}{term}({arm})"))
    }
}
// A single bridge atom or a carbon ring connects equal terminal arms.
pub(super) fn plan(
    g: &ChemicalGraphV1,
    oxygens: &BTreeSet<String>,
) -> Result<Option<CompoundOrganyl>, NamingFailure> {
    if let Some((group, [x, y])) = alcohol_bridge(g, oxygens)? {
        if !x.equivalent_path(&y) {
            return Ok(None);
        }
        return Ok(Some(CompoundOrganyl {
            central: Central::Bridge {
                atom: x.central.clone(),
                group,
            },
            arms: vec![x, y],
        }));
    }
    plan_with_pendant(g, oxygens, false)
}
fn plan_with_pendant(g:&ChemicalGraphV1,oxygens:&BTreeSet<String>,pendant:bool)->Result<Option<CompoundOrganyl>,NamingFailure> {
 let carbons=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
 let Some(cycle)=crate::chemistry::simple_carbon_cycle(g,&carbons).map_err(|m|invalid(&m))?else{return Ok(None);};let core=cycle.iter().cloned().collect::<BTreeSet<_>>();
 let mut arms=Vec::new();let mut outside=BTreeSet::new();
 for oxygen in oxygens {
  let os=adjacent(g,oxygen);let [(end,BondKind::Single)]=os.as_slice()else{return Ok(None);};if end.atomic_number!=6||core.contains(&end.id){return Ok(None);}
  let Some((central,path))=super::super::ester_assembly::alcohol_arm(g,oxygen,&end.id,&core,&mut outside) else{return Ok(None);};
  arms.push(CompoundArm {central,path,oxygen:oxygen.clone(),halogens:vec![]});
 }
 if arms.len()<2||arms.iter().any(|a|a.path.len()!=arms[0].path.len()){return Ok(None);}
 let distinct=arms.iter().map(|a|&a.central).collect::<BTreeSet<_>>().len();
 if pendant {
    if arms.len()!=2 || distinct!=1 {return Ok(None);}
 } else if distinct!=arms.len(){return Ok(None);}
 let retained=g.atoms.iter().filter(|a|if pendant {!outside.contains(&a.id)&&!oxygens.contains(&a.id)}else{core.contains(&a.id)||matches!(a.atomic_number,9|17|35|53)}).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
 // Every atom is accounted for; an extra OH/side chain cannot disappear.
 if g.atoms.iter().any(|a|!retained.contains(&a.id)&&!outside.contains(&a.id)&&!oxygens.contains(&a.id)){return Ok(None);}
 if !pendant&&g.atoms.iter().filter(|a|retained.contains(&a.id)&&a.atomic_number!=6).any(|a|adjacent(g,&a.id).len()!=1||!adjacent(g,&a.id).iter().all(|(n,k)|core.contains(&n.id)&&*k==BondKind::Single)){return Ok(None);}
 let mut reference=g.clone();reference.atoms.retain(|a|retained.contains(&a.id));reference.bonds.retain(|b|b.atoms.iter().all(|a|retained.contains(a)));reference.assumptions.clear();
 let mut sites=BTreeSet::new();
 for (i,arm) in arms.iter().enumerate(){let mut id=format!("compound-reference-O-{i}");while reference.atoms.iter().any(|a|a.id==id){id.push('_');}sites.insert(id.clone());reference.atoms.push(AtomV1 {id:id.clone(),atomic_number:8,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:1});let mut bid=format!("compound-reference-b-{i}");while reference.bonds.iter().any(|b|b.id==bid){bid.push('_');}reference.bonds.push(BondV1 {id:bid,atoms:[arm.central.clone(),id],kind:BondKind::Single,dative_direction:None});}
 reference.components=vec![ComponentV1 {id:"compound-central-reference".into(),atoms:reference.atoms.iter().map(|a|a.id.clone()).collect(),count:1}];
 crate::engine::validate_public_graph_semantics(&reference)?;
 let Some(central)=crate::english::plan::plan_alcohol_attachment_reference(&reference,&sites)?.and_then(|p|p.structure)else{return Ok(None);};
 if !matches!(central.parent_family(),ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing){return Ok(None);}
 arms.sort_by_key(|a|central.numbering().iter().position(|n|n.atom==a.central).unwrap());
 Ok(Some(CompoundOrganyl {central:Central::Carbon(central),arms}))
}
// P-65.6.3.3.4.2 (PDF619), P-15.3.1.2.2. In a three-arm
// saturated ring assembly two equal terminal groups on a single carbon
// can multiply. Leave the other ester intact as a mapped carbon branch.
// Ordinary linear polyols and unlike arm allocations still use .3.3.
pub(super) fn repeated_pair(g:&ChemicalGraphV1,parts:&EsterComponents,index:usize)
 -> Result<Option<AlcoholPolyesterPlan>,NamingFailure> {
    if parts.sites.len()!=3 {return Ok(None);}
 // The simple carbon cycle must be the only ring in the whole assembly.
 // No replacement or competing heterocyclic parent is selected here.
 if g.bonds.len()!=g.atoms.len() || g.atoms.iter().any(|a|!matches!(a.atomic_number,6|8|9|17|35|53)){return Ok(None);}
    let carbons=parts.components[index].iter().filter(|id|g.atoms.iter().any(|a|a.id==**id&&a.atomic_number==6)).cloned().collect();
    let Some(ring)=crate::chemistry::simple_carbon_cycle(g,&carbons).map_err(|m|invalid(&m))? else{return Ok(None);};
    if ring.iter().any(|id|adjacent(g,id).iter().any(|(_,k)|*k!=BondKind::Single)){return Ok(None);}
    let mut equal=Vec::new();
    for i in 0..3 {
        let a=&parts.sites[(i+1)%3];let b=&parts.sites[(i+2)%3];
        let (x,xr)=fragment(g,&parts.components[a.acid_component],&a.carbon);
        let (y,yr)=fragment(g,&parts.components[b.acid_component],&b.carbon);
        if same_rooted_component(&x,&xr,&y,&yr)? {equal.push(i);}
    }
    let [other]=equal.as_slice() else{return Ok(None);};
    let pendant=&parts.sites[*other];
    let mut keep=parts.components[index].clone();
    keep.extend(parts.components[pendant.acid_component].iter().cloned());
    let (mut reference,_)=fragment(g,&keep,&ring[0]);
    let mut oxygens=BTreeSet::new();
    let mut arms=Vec::new();
    for site in parts.sites.iter().filter(|s|s.oxygen!=pendant.oxygen) {
        oxygens.insert(site.oxygen.clone());
        reference.atoms.iter_mut().find(|a|a.id==site.oxygen).ok_or_else(||invalid("missing terminal oxygen"))?.implicit_hydrogens=1;
        let Some(acyl)=plan_acyl_substituent_with_status(g,&site.carbon,&parts.components[site.acid_component])? else{return Ok(None);};
        arms.push(PolyolAcidArm {oxygen:site.oxygen.clone(),carrier:site.organyl.clone(),acyl});
    }
    reference.assumptions.clear();
    crate::engine::validate_public_graph_semantics(&reference)?;
    let Some(plan)=plan_with_pendant(&reference,&oxygens,true)? else{return Ok(None);};
    let Some(central)=plan.carbon_parent() else{return Ok(None);};
    if central.parent_family()!=ParentFamily::SaturatedCarbonRing
        || !central.substituents().iter().any(super::super::carboxylic_polyester::has_acyloxy) {return Ok(None);}
    let numbering=plan.numbering();
    Ok(Some(AlcoholPolyesterPlan {geometry:None,chain_rule:None,graph:g.clone(),alcohol:AlcoholOrganylPlan::Compound(plan),arms,numbering,locants_required:false}))
}
// P15/P29/P65: direct composition AST. Central and arm source syntax are
// interpreted independently; no generated full name is compared for admission.
pub(super) fn parse(word:&str)->Result<Option<WrittenAlcohol>,NamingFailure> {
 // The terminal unbranched arm is the last framed component;
 // earlier frames remain owned by the central substituent AST.
 let Some((head,inside))=word.rsplit_once('(')else{return Ok(None);};let Some(inside)=inside.strip_suffix(')')else{return Ok(None);};
 if let Some(bridge)=written_bridge(head,inside)?{return Ok(Some(bridge));}
 let mut central=None;
 for (i,_) in head.char_indices().skip(1) {if let Ok(n)=crate::english::fundamentals::parse_basic_numerical_term(&head[i..]).or_else(|_|crate::english::fundamentals::parse_complex_numerical_term(&head[i..])) {if n>=2 {if let Some(c)=written_alcohol(&head[..i])? {if c.sites.len()==n {central=Some((c,n,&head[i..]));break;}}}}}
 let Some((mut central,n,term))=central else{return Ok(None);};
 let Some((length,direction))=linear_arm(inside)? else{return Ok(None);};
 central.qualified &= direction && if length==1 {term==crate::english::fundamentals::complex_numerical_term(n).map_err(|m|invalid(&m))?}else{term==multiplier(n)?};
 extend_arms(central,length)
}
fn linear_arm(inside:&str)->Result<Option<(usize,bool)>,NamingFailure>{
 if inside=="methylene"{return Ok(Some((1,true)));}
  let Some(head)=inside.strip_suffix("-diyl")else{return Ok(None);};let Some((parent,labels))=head.rsplit_once('-')else{return Ok(None);};
  let Some(ast)=parser::parse_organic_ast(&format!("{parent}-1-ol"))?else{return Ok(None);};
  if ast.carbons<2||parent!=format!("{}ane",crate::english::plan::carbon_root(ast.carbons)?){return Ok(None);}
  let expected=format!("{},1",ast.carbons);
  // P15.3.1.2.2.4: a nonterminal locant changes actual topology.
  // Never silently interpret an unimplemented branch as the terminal chain.
  if labels!=expected&&labels!=format!("1,{}",ast.carbons){return Err(pending("nonterminal compound arm needs its explicit branched attachment operation"));}
 Ok(Some((ast.carbons,labels==expected)))
}
// P-65.6.3.3.4.2 General multiplicative method. Each diacid OH
// oxygen becomes a bridge. Only the outer OHs receive anion groups.
pub(super) fn dioyl(word:&str)->Result<Option<WrittenAlcohol>,NamingFailure>{
 let Some((base,arm))=word.split_once("dioylbis(oxy")else{return Ok(None);};
 let Some(inside)=arm.strip_suffix(')')else{return Ok(None);};
 if inside.contains(['(',')','[',']','{','}']) {return Ok(None);}
 let Some((length,direction))=linear_arm(inside)? else{return Ok(None);};
 let Some(ast)=parser::parse_organic_ast(&format!("{base}dioic acid"))? else{return Ok(None);};
 if ast.carbons<3 || base!=format!("{}ane",crate::english::plan::carbon_root(ast.carbons)?)
     || !matches!(ast.principal,parser::OrganicPrincipalAst::Polyacid {external:false,..}) {return Ok(None);}
 let (mut graph,group)=parser::interpret_suffix_parent_ast(&ast)?;
 let Some(parser::OrganicPrincipalGroupAtoms::Polyacid {sites})=group else{return Ok(None);};
 if sites.len()!=2{return Ok(None);}
 let mut roots=Vec::new();
 for (_,_,oxygen) in sites {
    graph.atoms.iter_mut().find(|a|a.id==oxygen).ok_or_else(||invalid("missing diacid oxygen"))?.implicit_hydrogens=0;
    roots.push(oxygen);
 }
 let numbering=graph.atoms.iter().take(ast.carbons).map(|a|a.id.clone()).collect();
 append_arms(graph,roots,numbering,length,direction&&!ast.unqualified_syntax&&!ast.general_form)
}
fn extend_arms(central:WrittenAlcohol,length:usize)->Result<Option<WrittenAlcohol>,NamingFailure>{

 let mut graph=central.graph;let removed=central.sites.iter().map(|(_,o)|o.clone()).collect::<BTreeSet<_>>();graph.atoms.retain(|a|!removed.contains(&a.id));graph.bonds.retain(|b|b.atoms.iter().all(|a|!removed.contains(a)));
 append_arms(graph,central.sites.into_iter().map(|(c,_)|c).collect(),central.numbering,length,central.qualified)
}
fn append_arms(mut graph:ChemicalGraphV1,roots:Vec<String>,mut numbering:Vec<String>,length:usize,qualified:bool)->Result<Option<WrittenAlcohol>,NamingFailure>{
 crate::english::plan::check_mapped_atom_budget(graph.atoms.len()+roots.len()*(length+1))?;
 let mut sites=Vec::new();let mut serial=0usize;
 for root in roots {
  let mut previous=root;let mut arm=Vec::new();
  for _ in 0..length {let id=loop{let s=format!("compound-source-C-{serial}");serial+=1;if !graph.atoms.iter().any(|a|a.id==s){break s;}};graph.atoms.push(AtomV1 {id:id.clone(),atomic_number:6,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:2});let bid=next_bond_id(&graph);graph.bonds.push(BondV1 {id:bid,atoms:[previous,id.clone()],kind:BondKind::Single,dative_direction:None});previous=id.clone();arm.push(id);}
  let oxygen=loop{let s=format!("compound-source-O-{serial}");serial+=1;if !graph.atoms.iter().any(|a|a.id==s){break s;}};graph.atoms.push(AtomV1 {id:oxygen.clone(),atomic_number:8,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:1});let bid=next_bond_id(&graph);graph.bonds.push(BondV1 {id:bid,atoms:[previous.clone(),oxygen.clone()],kind:BondKind::Single,dative_direction:None});sites.push((previous,oxygen));numbering.extend(arm.iter().rev().cloned());
 }
 graph.components[0].atoms=graph.atoms.iter().map(|a|a.id.clone()).collect();crate::engine::validate_public_graph_semantics(&graph)?;
 Ok(Some(WrittenAlcohol {graph,sites,numbering,qualified,positions:AlcoholPositions::Compound}))
}
fn next_bond_id(g:&ChemicalGraphV1)->String {let mut n=g.bonds.len();while g.bonds.iter().any(|b|b.id==format!("compound-source-b-{n}")){n+=1;}format!("compound-source-b-{n}")}

// P-65.6.3.3.4.2. Two disjoint pendant polyol chains. Establish
// the P44 key on the entire polyol before building local references.
pub(super) fn competing_chains(g:&ChemicalGraphV1,parts:&EsterComponents,index:usize)->Result<Option<AlcoholPolyesterPlan>,NamingFailure>{
    if parts.sites.len()<3 || g.bonds.len()!=g.atoms.len() || !crate::english::plan::p45_5_simple_domain(g){return Ok(None);}
    let ids=&parts.components[index];
    let carbons=g.atoms.iter().filter(|a|ids.contains(&a.id)&&a.atomic_number==6).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
    if ids.len()!=carbons.len()+parts.sites.len(){return Ok(None);}
    let Some(cycle)=crate::chemistry::simple_carbon_cycle(g,&carbons).map_err(|m|invalid(&m))? else{return Ok(None);};
    let ring=cycle.iter().cloned().collect::<BTreeSet<_>>();
    let benzene=crate::english::plan::benzene_cycle(g,&ring,&cycle[0]).is_some();
    if g.bonds.iter().any(|b|b.atoms.iter().all(|id|ids.contains(id))&&b.kind!=BondKind::Single
        && !(benzene && b.atoms.iter().all(|id|ring.contains(id)))){return Ok(None);}
    let mut outside=carbons.difference(&ring).cloned().collect::<BTreeSet<_>>();
    let carriers=parts.sites.iter().map(|s|s.organyl.clone()).collect::<BTreeSet<_>>();
    if !carriers.is_subset(&outside) || carriers.len()!=parts.sites.len(){return Ok(None);}
    // Saturated unbranched monoacids. Unlike arms cannot multiply.
    for site in &parts.sites {
        let acid=&parts.components[site.acid_component];
        if g.atoms.iter().filter(|a|acid.contains(&a.id)&&a.id!=site.oxo).any(|a|
            a.atomic_number!=6||adjacent(g,&a.id).iter().filter(|(n,_)|n.atomic_number==6).count()>2||
            adjacent(g,&a.id).iter().any(|(n,k)|n.id!=site.oxo&&*k!=BondKind::Single)){return Ok(None);}
    }
    let mut paths=Vec::new();
    for anchor in &ring {
        let mut next=adjacent(g,anchor).into_iter().filter(|(n,_)|outside.contains(&n.id)).map(|(n,_)|n.id.clone()).collect::<Vec<_>>();
        if next.is_empty(){continue;}
        let mut path=Vec::new();
        while let Some(id)=next.pop(){
            if !next.is_empty()||!outside.remove(&id){return Ok(None);}
            next.extend(adjacent(g,&id).into_iter().filter(|(n,_)|outside.contains(&n.id)).map(|(n,_)|n.id.clone()));
            path.push(id);
        }
        paths.push(path);
    }
    if !outside.is_empty()||paths.len()!=2||paths.iter().any(|path|!path.iter().any(|id|carriers.contains(id))){return Ok(None);}
    // Multiplication is possible only for equivalent alcohol arms.
    // Use the complete component rooted at the ring-side carbon, including
    // all ester-derived OH positions. Preserve that case for a separate
    // decision when any monoacid is repeated across the two arms.
    let polyol=parts.alcohol_reference(g,index)?;
    let normalized=crate::chemistry::normalized_benzene_representation(&polyol).map_err(|m|invalid(&m))?;
    if same_rooted_component(&normalized,&paths[0][0],&normalized,&paths[1][0])? {
        let acids=|path:&[String]|parts.sites.iter().filter(|s|path.contains(&s.organyl))
            .map(|s|parts.components[s.acid_component].len()).collect::<BTreeSet<_>>();
        if !acids(&paths[0]).is_disjoint(&acids(&paths[1])){return Ok(None);}
    }
    let ports=parts.sites.iter().map(|s|s.oxygen.clone()).collect();
    let (paths,steps)=crate::english::plan::alcohol_parent_paths(&polyol,paths,&ports)?;
    let candidate=|path:&[String]|->Result<AlcoholPolyesterPlan,NamingFailure>{
        let mut keep=g.atoms.iter().map(|a|a.id.clone()).collect::<BTreeSet<_>>();
        let mut recovered=BTreeSet::new();
        for site in parts.sites.iter().filter(|s|path.contains(&s.organyl)){
            recovered.insert(site.oxygen.clone());
            for id in &parts.components[site.acid_component]{keep.remove(id);}
        }
        let (mut reference,_)=fragment(g,&keep,&path[0]);
        reference.assumptions.clear();
        for a in &mut reference.atoms {if recovered.contains(&a.id){a.implicit_hydrogens=1;}}
        crate::engine::validate_public_graph_semantics(&reference)?;
        let mapped=crate::english::plan::plan_alcohol_chain_reference(&reference,path,&recovered)?.and_then(|p|p.structure)
            .ok_or_else(||pending("pendant polyol requires a complete substituted ring prefix"))?;
        finish_alcohol_plan(g,parts,reference,recovered,AlcoholOrganylPlan::Simple(mapped))?
            .ok_or_else(||pending("missing pendant alcohol plan"))
    };
    let (mut selected,rule)=match paths.as_slice(){
        [winner]=>{
            let step=steps.iter().find(|s|s.survivors_before>s.survivors_after);
            let rule=match step.map(|s|s.rule_id) {
                Some("en.iupac2013.p-44.1.1")=>"P-44.1.1",
                Some("en.iupac2013.p44.3.2")=>"P-44.3.2",
                Some("en.iupac2013.p-44.4.1.8")=>"P-44.4.1.8",
                _=>return Err(pending("unexpected parent criterion on saturated pendant chains")),
            };
            (candidate(winner)?,rule)
        }
        [left,right]=>{
            let (a,b)=(candidate(left)?,candidate(right)?);
            // Both paths have exactly one ring prefix. With no other
            // substituent, citation order cannot distinguish equal locants.
            let key=|p:&AlcoholPolyesterPlan|p.alcohol.parent().map(|m|m.prefix_locant_key().0).ok_or_else(||pending("missing pendant parent"));
            let (x,y)=(key(&a)?,key(&b)?);
            if x.len()!=1||y.len()!=1{return Err(pending("expected a single mapped ring prefix per pendant chain"));}
            match x.cmp(&y){
                std::cmp::Ordering::Less=>(a,"P-45.2.2"),
                std::cmp::Ordering::Greater=>(b,"P-45.2.2"),
                std::cmp::Ordering::Equal=>(super::super::ester_assembly::preferred_finalist(g,a,b,|p|p.render(NameKind::Preferred))?,"P-45.5"),
            }
        }
        _=>return Err(pending("no pendant alcohol parent survived")),
    };
    selected.chain_rule=Some(rule);
    Ok(Some(selected))
}

// P15.3.1.2.2: a single oxygen or trivalent nitrogen may be
// the common atom. Test the whole reference, including any N child.
fn written_bridge(head: &str, inside: &str) -> Result<Option<WrittenAlcohol>, NamingFailure> {
    let Some((centre, term)) = head
        .strip_suffix("bis")
        .map(|s| (s, "bis"))
        .or_else(|| head.strip_suffix("di").map(|s| (s, "di")))
    else {
        return Ok(None);
    };
    if let Some(arm) = inside
        .strip_prefix("oxy")
        .filter(|_| centre.ends_with("-diyl") || centre == "methylene")
    {
        let Some((length, direction)) = linear_arm(arm)? else {
            return Ok(None);
        };
        let Some(central) = written_alcohol(centre)? else {
            return Ok(None);
        };
        if central.sites.len() != 2 || central.positions != AlcoholPositions::Parent {
            return Ok(None);
        }
        let mut graph = central.graph;
        let mut roots = Vec::new();
        for (_, oxygen) in central.sites {
            graph
                .atoms
                .iter_mut()
                .find(|a| a.id == oxygen)
                .ok_or_else(|| invalid("missing central ether oxygen"))?
                .implicit_hydrogens = 0;
            roots.push(oxygen);
        }
        return append_arms(
            graph,
            roots,
            central.numbering,
            length,
            central.qualified && direction && term == "bis",
        );
    }
    let (z, h, modifier) = match centre {
        "oxy" => (8, 0, None),
        "azanediyl" => (7, 1, None),
        _ => {
            let Some(child) = centre
                .strip_prefix('(')
                .and_then(|s| s.strip_suffix("azanediyl)"))
            else {
                return Ok(None);
            };
            let node = if child == "nitroso" {
                crate::english::amine_parser::AmineNSubstituentAst::Nitroso
            } else {
                let Some(n) = child
                    .strip_suffix("yl")
                    .and_then(crate::english::alkane::parse_alkane_root)
                else {
                    return Ok(None);
                };
                crate::english::amine_parser::AmineNSubstituentAst::Alkyl { carbons: n }
            };
            (7, 0, Some(node))
        }
    };
    if z == 8 && inside.starts_with(|c: char| c.is_ascii_digit()) {
        return written_halo_arms(inside, term);
    }
    let Some((length, direction)) = linear_arm(inside)? else {
        return Ok(None);
    };
    let qualified = direction && term == if length == 1 { "bis" } else { "di" };
    build_bridge(z, h, modifier, length, qualified)
}
fn build_bridge(
    z: u8,
    h: u8,
    modifier: Option<crate::english::amine_parser::AmineNSubstituentAst>,
    length: usize,
    qualified: bool,
) -> Result<Option<WrittenAlcohol>, NamingFailure> {
    let id = String::from("bridge-centre");
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        stereo: vec![],
        assumptions: vec![],
        bonds: vec![],
        atoms: vec![AtomV1 {
            id: id.clone(),
            atomic_number: z,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: h,
        }],
        components: vec![ComponentV1 {
            id: "bridge".into(),
            count: 1,
            atoms: vec![id.clone()],
        }],
    };
    if let Some(child) = modifier {
        crate::english::amine_plan::append_n_children(&mut graph, &id, &[child], 0)?;
        // Reserve the two N valences for the arms before final validation.
        graph.atoms[0].implicit_hydrogens = 0;
    }
    append_arms(
        graph,
        vec![id.clone(), id.clone()],
        vec![id],
        length,
        qualified,
    )
}

// P-15.3.1.2.2.4. Read the arm as a local numbered chain. The
// carbon connected to the central oxygen is cited first in "-diyl".
fn written_halo_arms(inside: &str, term: &str) -> Result<Option<WrittenAlcohol>, NamingFailure> {
    let Some((base, labels)) = inside
        .strip_suffix("-diyl")
        .and_then(|s| s.rsplit_once('-'))
    else {
        return Ok(None);
    };
    let Some(stem) = base.strip_suffix('e') else {
        return Ok(None);
    };
    let Some(ast) = parser::parse_organic_ast(&format!("{stem}-1-ol"))? else {
        return Ok(None);
    };
    let n = ast.carbons;
    if n < 2
        || ast.family != ParentFamily::SaturatedCarbonChain
        || ast.prefixes.is_empty()
        || !ast.parent_multiple_bonds.is_empty()
        || !ast.nitrogen_children.is_empty()
        || !base.ends_with(&format!("{}ane", crate::english::plan::carbon_root(n)?))
    {
        return Ok(None);
    }
    let forward = labels == format!("{n},1");
    if !forward && labels != format!("1,{n}") {
        return Err(pending("nonterminal oxyalkylene arm"));
    }
    let mut groups = Vec::new();
    for prefix in &ast.prefixes {
        let parser::OrganicPrefixAst::Halogen {
            locant,
            atomic_number,
        } = *prefix
        else {
            return Ok(None);
        };
        if locant == 0 || locant > n {
            return Err(invalid("arm substituent outside chain"));
        }
        groups.push((if forward { locant } else { n + 1 - locant }, atomic_number));
    }
    let qualified = forward && term == "bis" && !ast.unqualified_syntax && !ast.general_form;
    let Some(mut written) = build_bridge(8, 0, None, n, qualified)? else {
        return Ok(None);
    };
    crate::english::plan::check_mapped_atom_budget(written.graph.atoms.len() + 2 * groups.len())?;
    let graph = &mut written.graph;
    for path in written.numbering[1..].chunks_exact(n) {
        for &(locant, z) in &groups {
            let parent = &path[locant - 1];
            let c = graph
                .atoms
                .iter_mut()
                .find(|a| &a.id == parent)
                .ok_or_else(|| invalid("missing arm carbon"))?;
            c.implicit_hydrogens = c
                .implicit_hydrogens
                .checked_sub(1)
                .ok_or_else(|| invalid("too many arm substituents"))?;
            let id = format!("arm-halo-{}", graph.atoms.len());
            graph.atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: z,
                formal_charge: 0,
                implicit_hydrogens: 0,
                isotope: None,
                radical: RadicalState::None,
            });
            graph.components[0].atoms.push(id.clone());
            graph.bonds.push(BondV1 {
                id: next_bond_id(graph),
                atoms: [parent.clone(), id],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
    }
    crate::engine::validate_public_graph_semantics(graph)?;
    Ok(Some(written))
}
