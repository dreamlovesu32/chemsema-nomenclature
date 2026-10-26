//! P-65: actual ester-owner constructions carry source evidence to both APIs.
use std::collections::BTreeSet;
use crate::{*,graph::*};
use super::{alkane::ALKANE_ROOTS,general::NameDesignation as D,plan::{SubstituentAttachment,SubstituentStructure}};

fn failure(message:&str)->NamingFailure {NamingFailure::Unsupported {feature:message.into(),rule_area:"P-65 ester owner construction and source qualification".into()}}
fn invalid(message:&str)->NamingFailure {NamingFailure::InvalidInput {message:message.into()}}
fn trace(section:&str,message:&str)->RuleDecision {RuleDecision {rule_id:"en.iupac2013.ester-owner-construction".into(),source_section:section.into(),summary:message.into()}}
fn closed(g:&ChemicalGraphV1)->bool {
    // P-12.4: an owner cannot drop unrepresented descriptors or components.
    g.components.len()==1&&g.components[0].count==1&&g.stereo.is_empty()
        && g.free_valence_topology().is_ok_and(|f|f.sites.is_empty())
        && g.atoms.iter().all(|a|a.isotope.is_none()&&a.formal_charge==0&&a.radical==RadicalState::None)
}
fn adjacent<'a>(g:&'a ChemicalGraphV1,id:&str)->Vec<(&'a AtomV1,BondKind)> {
    g.bonds.iter().filter_map(|b|b.atoms.iter().position(|x|x==id).map(|i|(&b.atoms[1-i],b.kind)))
        .map(|(id,k)|(g.atoms.iter().find(|a|&a.id==id).unwrap(),k)).collect()
}
fn result(name:String,kind:NameKind,section:&str)->NamingResult {
    NamingResult {name,kind,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions:vec![trace(section,"constructed the name from actual mapped ester-owner atoms and independently qualified source grammar")],warnings:vec![]}
}

/// P-65.6.3.5.1: physical O-containing cycle and exocyclic chalcogen,
/// numbered by adjacency from the actual ring O toward the suffix carbon.
#[derive(Debug,Clone)]
pub struct CyclicEsterPlan {graph:ChemicalGraphV1,pub ring:Vec<String>,pub double_atom:String,pub double_element:u8}
fn cyclic_stem(size:usize)->String {
    match size {4=>"oxetan".into(),5=>"oxolan".into(),6=>"oxan".into(),7=>"oxepan".into(),8=>"oxocan".into(),9=>"oxonan".into(),10=>"oxecan".into(),n=>format!("1-oxacyclo{}an",ALKANE_ROOTS[n])}
}
fn cyclic_word(size:usize,z:u8,locant:usize)->String {
    let stem=cyclic_stem(size);
    if z==8 {format!("{stem}-{locant}-one")}
    else {format!("{stem}e-{locant}-{}",match z {16=>"thione",34=>"selone",52=>"tellone",_=>unreachable!()})}
}
impl CyclicEsterPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {
        // P-65.6.3.5.1 methods1/2: general hydroxy-acid nomenclature
        // does not acquire PIN status from an available heterocyclic name.
        if kind==NameKind::Retained {return Err(failure("complete cyclic ester has no retained designation in this construction"));}
        if kind==NameKind::Systematic && self.double_element==8 {
            let n=self.ring.len()-1;
            return Ok(result(format!("{}ano-{n}-lactone",ALKANE_ROOTS[n]),NameKind::Systematic,"P-65.6.3.5.1"));
        }
        Ok(result(cyclic_word(self.ring.len(),self.double_element,2),NameKind::Preferred,"P-65.6.3.5.1/P-22/P-64.6"))
    }
}
pub fn plan_cyclic(g:&ChemicalGraphV1)->Result<Option<CyclicEsterPlan>,NamingFailure> {
    g.validate().map_err(|m|invalid(&m))?;
    if !closed(g)||!(5..=21).contains(&g.atoms.len()) {return Ok(None);}
    let doubles=g.bonds.iter().filter(|b|b.kind==BondKind::Double).collect::<Vec<_>>();
    let [double]=doubles.as_slice() else {return Ok(None);};
    let Some((carbon,terminal))=double.atoms.iter().find_map(|id| {
        let c=g.atoms.iter().find(|a|&a.id==id)?;let t=g.atoms.iter().find(|a|double.atoms.contains(&a.id)&&a.id!=c.id)?;
        (c.atomic_number==6&&matches!(t.atomic_number,8|16|34|52)&&adjacent(g,&t.id).len()==1&&t.implicit_hydrogens==0).then_some((c,t))
    }) else {return Ok(None);};
    let ring_atoms=g.atoms.iter().filter(|a|a.id!=terminal.id).collect::<Vec<_>>();
    let oxygens=ring_atoms.iter().filter(|a|a.atomic_number==8).collect::<Vec<_>>();
    let [oxygen]=oxygens.as_slice() else {return Ok(None);};
    if ring_atoms.iter().any(|a|a.atomic_number!=6&&a.id!=oxygen.id)
        || oxygen.implicit_hydrogens!=0||carbon.implicit_hydrogens!=0
        || !adjacent(g,&oxygen.id).iter().any(|(a,k)|a.id==carbon.id&&*k==BondKind::Single) {return Ok(None);}
    // P-22/P-65.6.3.5: walk actual bonds; storage order is irrelevant.
    let mut ring=vec![oxygen.id.clone(),carbon.id.clone()];
    while ring.len()<ring_atoms.len() {
        let current=ring.last().unwrap();let previous=&ring[ring.len()-2];
        let next=adjacent(g,current).into_iter().filter(|(a,_)|a.id!=terminal.id&&&a.id!=previous).collect::<Vec<_>>();
        let [(next,BondKind::Single)]=next.as_slice() else {return Ok(None);};
        if ring.contains(&next.id) {return Ok(None);}ring.push(next.id.clone());
    }
    let members=ring.iter().cloned().collect::<BTreeSet<_>>();
    for a in &ring_atoms {
        let neighbors=adjacent(g,&a.id).into_iter().filter(|(n,_)|n.id!=terminal.id).collect::<Vec<_>>();
        if neighbors.len()!=2||neighbors.iter().any(|(n,k)|!members.contains(&n.id)||*k!=BondKind::Single)
            || a.atomic_number==6&&a.id!=carbon.id&&a.implicit_hydrogens!=2 {return Ok(None);}
    }
    if !adjacent(g,ring.last().unwrap()).iter().any(|(a,k)|a.id==oxygen.id&&*k==BondKind::Single) {return Ok(None);}
    Ok(Some(CyclicEsterPlan {graph:g.clone(),ring,double_atom:terminal.id.clone(),double_element:terminal.atomic_number}))
}

#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub enum EsterOwnerFamily {Carbonic,Cyclic}
#[derive(Debug,Clone)]
pub enum EsterOwnerConstruction {Carbonic(CarbonicEsterPlan),Cyclic(CyclicEsterPlan)}
impl EsterOwnerConstruction {
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {match self {Self::Carbonic(p)=>p.render(kind),Self::Cyclic(p)=>p.render(kind)}}
    pub fn graph(&self)->&ChemicalGraphV1 {match self {Self::Carbonic(p)=>p.graph(),Self::Cyclic(p)=>p.graph()}}
    fn mapping_evidence(&self)->RuleDecision {
        // P-12.4/P-65: carry the actual construction map into the existing
        // source-evidence consumer; mapping does not itself grant source PIN.
        match self {
            Self::Carbonic(p)=>trace("P-65.2.1.2/P-65.6.3.3.7.2.1",&format!("mapped carbon {}, double chalcogen {}, and organyl carriers {:?}",p.carbon,p.double_atom,p.arms.iter().map(|a|a.attachment_atom.as_str()).collect::<Vec<_>>())),
            Self::Cyclic(p)=>trace("P-65.6.3.5.1/P-22",&format!("mapped numbered physical cycle {:?} and exocyclic suffix atom {}",p.ring,p.double_atom)),
        }
    }
}
#[derive(Debug,Clone)]
pub struct OwnerSource {pub family:EsterOwnerFamily,pub graph:ChemicalGraphV1,pub construction:Option<EsterOwnerConstruction>,pub designation:Option<D>,pub selected:Result<NamingResult,NamingFailure>,pub section:&'static str}

/// P-65.2.1/P-65.6.3.3.7.2: an actual carbonic ester has three
/// chalcogen roles, not a fictitious formic/carboxylic acid parent.
#[derive(Debug,Clone)]
pub struct CarbonicEsterPlan {graph:ChemicalGraphV1,pub carbon:String,pub double_atom:String,pub arms:Vec<SubstituentAttachment>}
fn symbol(z:u8)->&'static str {match z {8=>"O",16=>"S",34=>"Se",52=>"Te",_=>unreachable!()}}
fn element(s:&str)->Option<u8> {match s {"O"=>Some(8),"S"=>Some(16),"Se"=>Some(34),"Te"=>Some(52),_=>None}}
fn carbonic_suffix(elements:&[u8])->String {
    // P-15.5.2/P-65.2.1.2: unlike replacement infixes are alphabetic;
    // their multiplicity counts actual atoms, regardless of their bond role.
    let mut affixes=String::new();
    for (z,word) in [(34,"seleno"),(52,"telluro"),(16,"thio")] {
        let count=elements.iter().filter(|x|**x==z).count();
        if count>0 {affixes.push_str(match count {1=>"",2=>"di",3=>"tri",_=>unreachable!()});affixes.push_str(word);}
    }
    if affixes.is_empty() {"carbonate".into()}else{format!("carbono{affixes}ate")}
}
fn child(arm:&SubstituentAttachment)->&SubstituentAttachment {
    let SubstituentStructure::ChalcogenEther {child,..}=&arm.structure else {unreachable!()};child
}
fn arm_element(arm:&SubstituentAttachment)->u8 {
    let SubstituentStructure::ChalcogenEther {atomic_number,..}=arm.structure else {unreachable!()};atomic_number
}
fn enclose(word:&str)->String {let (a,b)=super::plan::derived_residue_marks(word);format!("{a}{word}{b}")}
// P-16.3.4(c)/(d): basic multipliers still enclose these simple words.
fn multiplied_simple_enclosure(word:&str)->bool { ["dec","dodec","tridec","tetradec","pentadec","hexadec","heptadec","octadec","nonadec"].iter().any(|p|word.starts_with(p)) }
fn organyl_fragment(g:&ChemicalGraphV1,arm:&SubstituentAttachment)->(ChemicalGraphV1,String) {
    let SubstituentStructure::ChalcogenEther {atoms,root,..}=&arm.structure else {unreachable!()};
    let ids=atoms.iter().cloned().collect::<BTreeSet<_>>();
    (ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms:g.atoms.iter().filter(|a|ids.contains(&a.id)).cloned().collect(),bonds:g.bonds.iter().filter(|b|b.atoms.iter().all(|id|ids.contains(id))).cloned().collect(),components:vec![ComponentV1 {id:"organyl".into(),atoms:atoms.clone(),count:1}],stereo:vec![],assumptions:vec![]},root.clone())
}
impl CarbonicEsterPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind==NameKind::Retained {return Err(failure("the complete carbonic ester is not a retained parent name"));}
        let z=self.graph.atoms.iter().find(|a|a.id==self.double_atom).unwrap().atomic_number;
        let elements=[z,arm_element(&self.arms[0]),arm_element(&self.arms[1])];
        let modified=elements.iter().any(|z|*z!=8);
        let mut units=self.arms.iter().map(|a| {
            let word=super::plan::residue_branch_word(child(a))?;
            // P-16.3.4/.5: a simple locanted/unsaturated group needs
            // enclosing marks but does not thereby require bis/tris.
            let compound=word!="tert-butyl"&&matches!(&child(a).structure,SubstituentStructure::Hydrocarbyl {branches,..} if !branches.is_empty());
            Ok((word,arm_element(a),super::plan::residue_branch_complex(child(a)),compound))
        })
            .collect::<Result<Vec<_>,NamingFailure>>()?;
        // P-65.6.3.3.1/P-14.5: organyl citation order is a writing rule,
        // never an arbitrary tie-breaker for competing chemical parents.
        units.sort_by(|a,b|super::preferred::compare_iupac_alphanumerical_names(&a.0,&b.0).then_with(||symbol(a.1).cmp(symbol(b.1))));
        let (left,lr)=organyl_fragment(&self.graph,&self.arms[0]);let (right,rr)=organyl_fragment(&self.graph,&self.arms[1]);
        let same=left.is_isomorphic_to_with_atom_colors(&right,&[(lr,1)].into_iter().collect(),&[(rr,1)].into_iter().collect()).map_err(|m|invalid(&m))?;
        if same!=(units[0].0==units[1].0) {return Err(NamingFailure::Unresolved {message:"organyl name equivalence and actual mapped fragment equivalence disagree".into(),rule_area:"P-16.3/P-65.6.3.3.1".into(),causes:vec![]});}
        let organyls=if same {
            let word=&units[0].0;
            let labels=if modified {format!("{},{}-",symbol(units[0].1),symbol(units[1].1))}else{String::new()};
            let group=if units[0].3 {format!("bis{}",enclose(word))}
                else if units[0].2||multiplied_simple_enclosure(word) {format!("di{}",enclose(word))}
                else if word.starts_with("tert-") {format!("di-{word}")}else{format!("di{word}")};
            format!("{labels}{group}")
        }else{units.iter().map(|(word,z,complex,_)| {
            let word=if *complex {enclose(word)}else{word.clone()};
            if modified {format!("{}-{word}",symbol(*z))}else{word}
        }).collect::<Vec<_>>().join(" ")};
        let section=if modified {"P-65.6.3.3.7.2.1/P-65.2.1.2"}else{"P-65.6.3.2.1/P-65.2.1"};
        Ok(result(format!("{organyls} {}",carbonic_suffix(&elements)),NameKind::Preferred,section))
    }
}
pub fn plan_carbonic(g:&ChemicalGraphV1)->Result<Option<CarbonicEsterPlan>,NamingFailure> {
    g.validate().map_err(|m|invalid(&m))?;
    // Implementation-domain bound shared with the mapped organic migration;
    // decline huge unrelated graphs before repeated local adjacency scans.
    if g.atoms.len()>256||!closed(g) {return Ok(None);}
    let mut candidates=vec![];
    for c in g.atoms.iter().filter(|a|a.atomic_number==6&&a.implicit_hydrogens==0) {
        let ns=adjacent(g,&c.id);
        if ns.len()==3&&ns.iter().all(|(a,_)|matches!(a.atomic_number,8|16|34|52))
            && ns.iter().filter(|(_,k)|*k==BondKind::Double).count()==1&&ns.iter().filter(|(_,k)|*k==BondKind::Single).count()==2 {candidates.push(c);}
    }
    let [center]=candidates.as_slice() else {return Ok(None);};
    let ns=adjacent(g,&center.id);let double=ns.iter().find(|(_,k)|*k==BondKind::Double).unwrap().0;
    if adjacent(g,&double.id).len()!=1||double.implicit_hydrogens!=0 {return Ok(None);}
    // P-41/P-65.2: a senior characteristic group or another ester owner
    // needs a real class comparison, not the first carbonic local occurrence.
    let facts=crate::chemistry::functional_occurrences(g).map_err(|m|invalid(&m))?;
    if facts.iter().any(|f|match f {
        crate::chemistry::FunctionalOccurrence::Carboxyl {..}|crate::chemistry::FunctionalOccurrence::PrimaryCarboxamide {..}|crate::chemistry::FunctionalOccurrence::Nitrile {..}=>true,
        crate::chemistry::FunctionalOccurrence::Ester {carbon,..}|crate::chemistry::FunctionalOccurrence::ChalcogenEster {carbon,..}=>carbon!=&center.id,_=>false,
    }) {return Ok(None);}
    let mut covered=BTreeSet::from([center.id.clone(),double.id.clone()]);let mut arms=vec![];
    for (carrier,_) in ns.iter().filter(|(_,k)|*k==BondKind::Single) {
        let allowed=g.atoms.iter().filter(|a|a.id!=center.id).map(|a|a.id.clone()).collect();
        let Some(arm)=super::plan::chalcogen_residue::attachment(g,&center.id,&carrier.id,&allowed,0)? else {return Ok(None);};
        let SubstituentStructure::ChalcogenEther {atoms,..}=&arm.structure else {unreachable!()};
        let mut ids=atoms.iter().cloned().collect::<BTreeSet<_>>();ids.insert(carrier.id.clone());
        if !covered.is_disjoint(&ids) {return Ok(None);}covered.extend(ids);arms.push(arm);
    }
    if covered.len()!=g.atoms.len() {return Ok(None);}
    Ok(Some(CarbonicEsterPlan {graph:g.clone(),carbon:center.id.clone(),double_atom:double.id.clone(),arms}))
}

fn carbonic_source(name:&str)->Result<Option<OwnerSource>,NamingFailure> {
    let Some((groups,parent))=name.rsplit_once(' ') else {return Ok(None);};
    if !parent.starts_with("carbon")||!parent.ends_with("ate") {return Ok(None);}
    let mut elements=None;
    // P-65.2.1.2: finite infix morphology determines a multiset, not a
    // generated candidate molecular graph or an answer inventory.
    for o in 0..=3 {for s in 0..=3-o {for se in 0..=3-o-s {
        let te=3-o-s-se;let zs=[vec![8;o],vec![16;s],vec![34;se],vec![52;te]].concat();
        if carbonic_suffix(&zs)==parent {elements=Some(zs);}
    }}}
    let Some(mut remaining)=elements else {return Ok(None);};
    let modified=remaining.iter().any(|z|*z!=8);
    let mut parts=vec![];let mut start=0;let mut depth=0;
    for (i,c) in groups.char_indices() {match c {'('| '['|'{'=>depth+=1,')'|']'|'}'=>depth-=1,' ' if depth==0=>{parts.push(&groups[start..i]);start=i+1;},_=>()}}
    parts.push(&groups[start..]);if parts.len()>2 {return Ok(None);}
    let mut units=vec![];let mut syntax=true;let mut general=false;let mut citation=vec![];
    for part in parts {
        let (labels,word)=if let Some((prefix,tail))=part.split_once('-') {
            let labels=prefix.split(',').map(element).collect::<Option<Vec<_>>>();
            if let Some(labels)=labels {(labels,tail)}else{(vec![],part)}
        }else{(vec![],part)};
        let count=if labels.is_empty() {if word.starts_with("bis")||word.starts_with("di") {2}else{1}}else{labels.len()};
        if !(1..=2).contains(&count) {return Err(invalid("carbonic ester has two organyl carrier sites"));}
        let (body,multiplier)=if count==2 {
            if let Some(w)=word.strip_prefix("bis") {(w,"bis")}
            else if let Some(w)=word.strip_prefix("di-") {(w,"di")}
            else if let Some(w)=word.strip_prefix("di") {(w,"di")}
            else{return Err(invalid("repeated carbonic ester organyl requires its actual count"));}
        }else{(word,"")};
        let (unit,outer)=if let Some((unit,tail,mark))=super::orthography::split_source_enclosure(body).map_err(|m|invalid(&m))? {
            if !tail.is_empty() {return Err(invalid("trailing carbonic organyl enclosure"));}(unit,Some(mark))
        }else{(body,None)};
        let Some(parsed)=super::organic_parser::parse_carbon_residue_word(unit)? else {return Ok(None);};
        let super::organic_parser::MononuclearSubstituentAst::Hydrocarbyl {carbons,attachment_locant,parent_multiple_bonds,order:FreeValenceOrderV1::Single,prefixes}=&parsed.unit else {return Ok(None);};
        let retained_simple=matches!(unit,"tert-butyl"|"isopropyl"|"isopropenyl"|"vinyl"|"allyl");
        let compound=!retained_simple&&!prefixes.is_empty();
        let enclosed=!retained_simple&&(compound||unit.chars().any(|c|c.is_ascii_digit())||*attachment_locant!=1||!parent_multiple_bonds.is_empty()&&*carbons>2)
            || count==2&&multiplied_simple_enclosure(unit);
        // P-16.5: unambiguous omission is General-only. An incorrect
        // multiplier or nesting mark is not rescued by a General child.
        syntax &= parsed.syntax_qualified && outer.is_none_or(|m|enclosed&&m==super::plan::derived_residue_marks(unit).0);
        general |= enclosed&&outer.is_none();
        if count==2 {syntax &= if compound {multiplier=="bis"}else{multiplier=="di"};}
        general |= parsed.general_form;
        let labels=if labels.is_empty() {if modified {return Err(NamingFailure::Ambiguous {message:"modified carbonic ester requires actual organyl carrier element locants".into()});}vec![8;count]}else{labels};
        if !modified && part.split_once('-').is_some_and(|(prefix,_)|prefix.split(',').all(|label|element(label).is_some())) {
            // P-14.3/P-65.6.3.3.1: the retained carbonate root has no
            // replacement-site ambiguity; extra carrier locants lack a
            // proved Preferred/General writing permission in this domain.
            syntax=false;
        }
        syntax &= labels.windows(2).all(|p|symbol(p[0])<=symbol(p[1]));citation.push(unit.to_owned());
        for z in labels {
            let Some(index)=remaining.iter().position(|x|*x==z) else {return Err(invalid("carbonic suffix contradicts the organyl carrier elements"));};remaining.remove(index);
            let (fragment,root)=super::organic_parser::carbon_residue_graph_at(*carbons,*attachment_locant,FreeValenceOrderV1::Single,parent_multiple_bonds,prefixes)?;
            units.push((z,fragment,root));
        }
    }
    if units.len()!=2||remaining.len()!=1 {return Err(invalid("carbonic ester source must identify two complete organyl sites and one double chalcogen"));}
    if citation.len()==2 {
        // P-16.3/P-65.6.3.3.1: grouping follows real attached fragments,
        // even if two General aliases describe the same organyl structure.
        let same=units[0].1.is_isomorphic_to_with_atom_colors(&units[1].1,&[(units[0].2.clone(),1)].into_iter().collect(),&[(units[1].2.clone(),1)].into_iter().collect()).map_err(|m|invalid(&m))?;
        syntax &= !same;
    }
    syntax &= citation.windows(2).all(|p|super::preferred::compare_iupac_alphanumerical_names(&p[0],&p[1]).is_lt());
    let mut graph=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms:vec![atom(0,6,0),atom(1,remaining[0],0)],bonds:vec![BondV1 {id:"double".into(),atoms:["owner0".into(),"owner1".into()],kind:BondKind::Double,dative_direction:None}],components:vec![],stereo:vec![],assumptions:vec![]};
    for (z,fragment,root) in units {
        let carrier=graph.atoms.len();graph.atoms.push(atom(carrier,z,0));let carrier_id=graph.atoms[carrier].id.clone();
        graph.bonds.push(BondV1 {id:format!("carrier{carrier}"),atoms:["owner0".into(),carrier_id.clone()],kind:BondKind::Single,dative_direction:None});
        let mut ids=std::collections::HashMap::new();
        for a in fragment.atoms {let id=format!("owner{}",graph.atoms.len());ids.insert(a.id.clone(),id.clone());graph.atoms.push(AtomV1 {id,..a});}
        for b in fragment.bonds {graph.bonds.push(BondV1 {id:format!("bond{}",graph.bonds.len()),atoms:b.atoms.map(|id|ids[&id].clone()),..b});}
        graph.bonds.push(BondV1 {id:format!("root{}",graph.bonds.len()),atoms:[carrier_id,ids[&root].clone()],kind:BondKind::Single,dative_direction:None});
    }
    graph.components.push(ComponentV1 {id:"carbonic-ester".into(),atoms:graph.atoms.iter().map(|a|a.id.clone()).collect(),count:1});crate::engine::validate_public_graph_semantics(&graph)?;
    let construction=plan_carbonic(&graph)?.map(EsterOwnerConstruction::Carbonic);
    let selected=construction.as_ref().ok_or_else(||failure("interpreted carbonic ester requires an unimplemented class/child selection")).and_then(|p|p.render(NameKind::Preferred));
    let designation=(syntax&&selected.is_ok()).then_some(if general {D::GeneralSystematic}else{D::Preferred});
    Ok(Some(OwnerSource {family:EsterOwnerFamily::Carbonic,graph,construction,designation,selected,section:"P-65.2.1.2/P-65.6.3.3.7.2.1/P-12.4"}))
}
fn atom(index:usize,z:u8,h:u8)->AtomV1 {AtomV1 {id:format!("owner{index}"),atomic_number:z,isotope:None,formal_charge:0,implicit_hydrogens:h,radical:RadicalState::None}}
fn cycle_graph(size:usize,z:u8,locant:usize)->Result<ChemicalGraphV1,NamingFailure> {
    if !(4..=20).contains(&size)||!(2..=size).contains(&locant) {return Err(invalid("cyclic suffix position outside carbon ring sites"));}
    let mut atoms=(0..size).map(|i|atom(i,if i==0 {8}else{6},if i==0||i+1==locant {0}else{2})).collect::<Vec<_>>();atoms.push(atom(size,z,0));
    let mut bonds=(0..size).map(|i|BondV1 {id:format!("ring{i}"),atoms:[format!("owner{i}"),format!("owner{}",(i+1)%size)],kind:BondKind::Single,dative_direction:None}).collect::<Vec<_>>();
    bonds.push(BondV1 {id:"suffix".into(),atoms:[format!("owner{}",locant-1),format!("owner{size}")],kind:BondKind::Double,dative_direction:None});
    let g=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),components:vec![ComponentV1 {id:"cyclic-ester".into(),atoms:atoms.iter().map(|a|a.id.clone()).collect(),count:1}],atoms,bonds,stereo:vec![],assumptions:vec![]};
    crate::engine::validate_public_graph_semantics(&g)?;Ok(g)
}
pub fn analyze_source(name:&str)->Result<Option<OwnerSource>,NamingFailure> {
    if let Some(source)=carbonic_source(name)? {return Ok(Some(source));}
    if !name.ends_with("one")&&!name.ends_with("selone")&&!name.ends_with("tellone")&&!name.ends_with("lactone") {return Ok(None);}
    // P-65.6.3.5.1: lexical ring vocabulary and suffix operation first;
    // graph construction is independent of graph-to-name success.
    let mut source=None;
    for size in 4..=20 {
        let stem=cyclic_stem(size);
        for z in [8,16,34,52] {
            let suffix=match z {8=>"one",16=>"thione",34=>"selone",_=>"tellone"};
            for mother in [stem.clone(),format!("{stem}e")] {
                let Some(tail)=name.strip_prefix(&format!("{mother}-")) else {continue;};
                let Some(number)=tail.strip_suffix(&format!("-{suffix}")) else {continue;};
                let Ok(locant)=number.parse::<usize>() else {continue;};
                // P-14.3.1/P-65.6.3.5.1: preserve numerical meaning
                // separately from the written ordinary Arabic locant.
                let qualified=ordinary_locant_spelling(number,locant)&&mother==if z==8 {stem.clone()}else{format!("{stem}e")};source=Some((size,z,locant,qualified,false));
            }
        }
        let n=size-1;
        if name==format!("{}ano-{n}-lactone",ALKANE_ROOTS[n]) {source=Some((size,8,2,true,true));}
    }
    // P-65.6.3.5.1/P-54.4.2: retained hydrogenated parent vocabulary
    // carries a separate General source property; locants still build atoms.
    if let Some(number)=name.strip_prefix("tetrahydrofuran-").and_then(|s|s.strip_suffix("-one"))
        && let Ok(locant)=number.parse::<usize>() {source=Some((5,8,locant,ordinary_locant_spelling(number,locant),true));}
    let Some((size,z,locant,syntax,general))=source else {return Ok(None);};
    let graph=cycle_graph(size,z,locant)?;
    let construction=plan_cyclic(&graph)?.map(EsterOwnerConstruction::Cyclic);
    let selected=construction.as_ref().ok_or_else(||failure("interpreted cyclic pseudoketone lies outside the proved P-65.6.3.5 lactone owner; its actual P-64 selection is unresolved")).and_then(|p|p.render(NameKind::Preferred));
    // P-14.4/P-22/P-65.6.3.5.1: ring O is1 and the adjacent
    // suffix carbon is2. An interpretable opposite-direction locant is
    // not a source PIN even when it describes the same complete molecule.
    let designation=(syntax&&locant==2&&selected.is_ok()).then_some(if general {D::GeneralSystematic}else{D::Preferred});
    Ok(Some(OwnerSource {family:EsterOwnerFamily::Cyclic,graph,construction,designation,selected,section:"P-65.6.3.5.1/P-12.4"}))
}
// P-14.3.1: the ordinary positive Arabic locant has neither a sign nor
// padding. Other locant types and charge signs belong to their own grammars.
fn ordinary_locant_spelling(written:&str,value:usize)->bool {
    value>0&&written==value.to_string()
}
pub(crate) fn parse_public(input:&NameInput,evidence:&mut Option<crate::name_analysis::NameEvidence>)->Result<Option<NameParseResult>,NamingFailure> {
    let Some(source)=analyze_source(&input.name)? else {return Ok(None);};
    let mut proof=crate::name_analysis::NameEvidence::from_selection(&input.name,source.designation,source.designation.map(|_|false),&source.selected,source.section);
    if let Some(construction)=&source.construction {proof.supplied.evidence.push(construction.mapping_evidence());}
    if source.designation.is_none() {
        // P-12.4: preserve the actual owning selection failure. Syntax/
        // writing failure is distinct from an unrelated legacy route nonmatch.
        proof.supplied.qualification_issue=Some(source.selected.as_ref().err().cloned().unwrap_or_else(||failure("source organyl multiplier, enclosure, citation order or suffix spelling is not qualified")));
    }
    // P-12.4: both strict admission and analysis consume the same proof.
    proof.supplied.check(input.kind)?;*evidence=Some(proof);
    let (canonical_name,kind,decisions,warnings)=source.selected.map_or_else(|error|(input.name.clone(),NameKind::Systematic,vec![],vec![format!("{error:?}")]),|n|(n.name,n.kind,n.decisions,n.warnings));
    Ok(Some(NameParseResult {graph:source.graph,canonical_name,kind,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions,warnings}))
}
