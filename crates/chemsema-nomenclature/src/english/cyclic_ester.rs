//! P-22/P-64.5/.6/P-65.6.3.5: physical cyclic parents and complete children.
use super::*;
use crate::english::{amine_plan,organic_parser as parser,plan,rooted_residue};

#[derive(Debug,Clone)]
pub struct CyclicEsterPlan {
    graph:ChemicalGraphV1,
    pub ring:Vec<String>,
    pub ring_element:u8,
    pub double_atom:String,
    pub double_element:u8,
    pub substituents:Vec<SubstituentAttachment>,
}
// P-22.2.2.1/Table2.4/.5: one group16 skeletal replacement prefix
// and the saturated Hantzsch-Widman stem; P-22.2.3 for larger cycles.
fn cyclic_stem(size:usize,element:u8)->String {
    let prefix=match element {8=>"ox",16=>"thi",34=>"selen",52=>"tellur",_=>unreachable!()};
    if size<=10 {format!("{prefix}{}",match size {3=>"iran",4=>"etan",5=>"olan",6=>"an",7=>"epan",8=>"ocan",9=>"onan",10=>"ecan",_=>unreachable!()})}
    else {format!("1-{prefix}acyclo{}an",ALKANE_ROOTS[size])}
}
fn cyclic_word(size:usize,element:u8,z:u8,locant:usize)->String {
    let stem=cyclic_stem(size,element);
    // P-14.3.4.4/.6: the two carbon atoms of this single-heteroatom
    // three-cycle are equivalent; moving/interchanging suffix and children
    // cannot yield another constitutional isomer. Omit the suffix locant too.
    if size==3 {
        return if z==8 {format!("{stem}one")}else{format!("{stem}e{}",match z {16=>"thione",34=>"selone",52=>"tellone",_=>unreachable!()})};
    }
    if z==8 {format!("{stem}-{locant}-one")}
    else {format!("{stem}e-{locant}-{}",match z {16=>"thione",34=>"selone",52=>"tellone",_=>unreachable!()})}
}
impl CyclicEsterPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    pub(super) fn mapping_decision(&self)->RuleDecision {
        trace("P-22/P-64.5.2.1/P-65.6.3.5.1",&format!("mapped numbered physical cycle {:?}, exocyclic suffix atom {}, and child (parent, root) bindings {:?}",self.ring,self.double_atom,self.substituents.iter().map(|s|(&s.parent_atom,&s.attachment_atom)).collect::<Vec<_>>()))
    }
    // P-14.3.4.5/.6: prefix omission is independent of whether the
    // selected complete structural unit also requires its suffix locant.
    fn omit_prefix_locants(&self)->bool {
        self.ring.len()==3 || self.substituents.len()==2*(self.ring.len()-2)
            &&self.substituents.first().is_some_and(|first|matches!(first.structure,SubstituentStructure::Halogen {..})
                &&self.substituents.iter().all(|s|matches!((&first.structure,&s.structure),(SubstituentStructure::Halogen {atomic_number:a,..},SubstituentStructure::Halogen {atomic_number:b,..}) if a==b)))
    }
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind==NameKind::Retained {return Err(failure("complete cyclic pseudoketone has no retained designation in this construction"));}
        // P-65.6.3.5.1 method2 is retained here for the existing unsubstituted
        // O-lactones only; do not drop actual branches to reuse that spelling.
        if kind==NameKind::Systematic&&self.ring_element==8&&self.double_element==8&&self.substituents.is_empty() {
            let n=self.ring.len()-1;
            return Ok(result(format!("{}ano-{n}-lactone",ALKANE_ROOTS[n]),NameKind::Systematic,"P-65.6.3.5.1"));
        }
        let mut prefixes=vec![];let mut derived=BTreeSet::new();
        for attachment in &self.substituents {
            let word=plan::residue_branch_word(attachment)?;let complex=plan::residue_branch_complex(attachment);
            if complex {derived.insert(word.clone());}
            let locant=self.ring.iter().position(|id|id==&attachment.parent_atom).ok_or_else(||failure("cyclic child lost its actual parent map"))?+1;
            prefixes.push(crate::english::alkane::Substituent {locant,alphabet_key:word.clone(),base_name:word,complex});
        }
        // P-14.5/P-16: only writing follows selection; shared complete
        // branch words determine citation and derived enclosing marks.
        let groups=crate::english::alkane::group_substituents(&prefixes);
        let simple_locanted=plan::simple_locanted_residue_words(&self.substituents)?;
        let prefix=if self.omit_prefix_locants() {
            // P-16.5.1.3.2: the actual three-cycle has one parent
            // substitution position, shared with the ordinary parent grammar.
            plan::render_unlocanted_residue_groups(&groups,&derived,&simple_locanted,self.ring.len()==3)
        }else{plan::render_derived_residue_groups(&groups,&derived,&simple_locanted)}.ok_or_else(||failure("cyclic child multiplier outside current lexical vocabulary"))?;
        let parent=cyclic_word(self.ring.len(),self.ring_element,self.double_element,2);
        let name=if prefix.is_empty() {parent}else{format!("{prefix}{}{parent}",if parent.starts_with(|c:char|c.is_ascii_digit()) {"-"}else{""})};
        let mut named=result(name,NameKind::Preferred,"P-65.6.3.5.1/P-22.2.2/P-22.2.3/P-64.5.2.1/P-64.6/P-14.3.4/P-16");
        named.decisions.push(self.mapping_decision());Ok(named)
    }
}

/// P-22/P-65.6.3.5: leaf pruning extracts the actual single cycle.
/// Multiple/fused cycles require their own parent algorithms, not an atom list.
fn physical_cycle(g:&ChemicalGraphV1)->Option<BTreeSet<String>> {
    let mut core=g.atoms.iter().map(|a|a.id.clone()).collect::<BTreeSet<_>>();
    loop {
        let leaves=core.iter().filter(|id|adjacent(g,id).iter().filter(|(a,_)|core.contains(&a.id)).count()<2).cloned().collect::<Vec<_>>();
        if leaves.is_empty() {break;}for id in leaves {core.remove(&id);}
    }
    if !(3..=20).contains(&core.len())||core.iter().any(|id|adjacent(g,id).iter().filter(|(a,_)|core.contains(&a.id)).count()!=2) {return None;}
    Some(core)
}
pub fn plan_cyclic(g:&ChemicalGraphV1)->Result<Option<CyclicEsterPlan>,NamingFailure> {
    // P-12/P-14.1: exported plans must preserve actual valence and H,
    // including callers that did not first enter the public graph facade.
    crate::engine::validate_public_graph_semantics(g)?;
    // P-12.4: descriptors/components remain in scope but cannot be erased.
    if !closed(g)||g.atoms.len()>256 {return Ok(None);}
    let Some(core)=physical_cycle(g) else {return Ok(None);};
    let hetero=g.atoms.iter().filter(|a|core.contains(&a.id)&&a.atomic_number!=6).collect::<Vec<_>>();
    let [hetero]=hetero.as_slice() else {return Ok(None);};
    if !matches!(hetero.atomic_number,8|16|34|52)||hetero.implicit_hydrogens!=0 {return Ok(None);}
    if core.iter().any(|id|adjacent(g,id).iter().any(|(a,k)|core.contains(&a.id)&&*k!=BondKind::Single)) {return Ok(None);}
    let candidates=adjacent(g,&hetero.id).into_iter().filter(|(a,k)|core.contains(&a.id)&&a.atomic_number==6&&*k==BondKind::Single)
        .flat_map(|(carbon,_)|adjacent(g,&carbon.id).into_iter().filter(|(a,k)|!core.contains(&a.id)&&matches!(a.atomic_number,8|16|34|52)&&*k==BondKind::Double&&adjacent(g,&a.id).len()==1&&a.implicit_hydrogens==0).map(move |(double,_)|(carbon,double))).collect::<Vec<_>>();
    let [(carbon,double)]=candidates.as_slice() else {return Ok(None);};
    // P-41/P-64.5.2.1/P-65.6.3.5.1: an acid/ester/nitrile/amide or
    // competing carbonyl needs an actual class/parent comparison first.
    let facts=crate::chemistry::functional_occurrences(g).map_err(|m|invalid(&m))?;
    if facts.iter().any(|f|match f {
        crate::chemistry::FunctionalOccurrence::Carboxyl {..}|crate::chemistry::FunctionalOccurrence::PrimaryCarboxamide {..}|crate::chemistry::FunctionalOccurrence::Nitrile {..}=>true,
        crate::chemistry::FunctionalOccurrence::Carbonyl {carbon:c,..}|crate::chemistry::FunctionalOccurrence::Ester {carbon:c,..}|crate::chemistry::FunctionalOccurrence::ChalcogenEster {carbon:c,..}=>c!=&carbon.id,_=>false,
    }) {return Ok(None);}
    // P-22/P-14.4/P-65: heteroatom1, suffix carbon2; walk real bonds.
    let mut ring=vec![hetero.id.clone(),carbon.id.clone()];
    while ring.len()<core.len() {
        let previous=&ring[ring.len()-2];
        let next=adjacent(g,ring.last().unwrap()).into_iter().filter(|(a,_)|core.contains(&a.id)&&&a.id!=previous).collect::<Vec<_>>();
        let [(next,BondKind::Single)]=next.as_slice() else {return Ok(None);};
        if ring.contains(&next.id) {return Ok(None);}ring.push(next.id.clone());
    }
    if !adjacent(g,ring.last().unwrap()).iter().any(|(a,k)|a.id==hetero.id&&*k==BondKind::Single) {return Ok(None);}
    let mut covered=core.clone();covered.insert(double.id.clone());let mut substituents=vec![];
    let allowed=g.atoms.iter().filter(|a|!core.contains(&a.id)&&a.id!=double.id).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
    for parent in &ring {
        for (atom,kind) in adjacent(g,parent) {
            if core.contains(&atom.id)||atom.id==double.id {continue;}
            if covered.contains(&atom.id) {return Ok(None);}
            let (attachment,atoms)=match atom.atomic_number {
                6=>{
                    let atoms=rooted_residue::component(g,&atom.id,parent,&allowed);
                    let Some(child)=rooted_residue::carbon_child(g,parent,&atom.id,&atoms,0)? else {return Ok(None);};
                    (child,atoms)
                }
                7 if kind==BondKind::Single=>{
                    // P-62.2.3: keep every actual N-bound child below
                    // the more senior cyclic pseudoketone suffix.
                    let Some((children,atoms))=amine_plan::subordinate_amino_children(g,&atom.id,parent)? else {return Ok(None);};
                    let structure=if children.is_empty() {SubstituentStructure::Amino {nitrogen:atom.id.clone()}}else{SubstituentStructure::SubstitutedAmino {nitrogen:atom.id.clone(),children}};
                    (SubstituentAttachment {parent_atom:parent.clone(),attachment_atom:atom.id.clone(),structure},atoms)
                }
                8 if kind==BondKind::Single&&atom.implicit_hydrogens==1&&adjacent(g,&atom.id).len()==1=>
                    // P-63.1/P-65.6.3.5.1: actual OH is hydroxy here.
                    (SubstituentAttachment {parent_atom:parent.clone(),attachment_atom:atom.id.clone(),structure:SubstituentStructure::Hydroxy {oxygen:atom.id.clone()}},BTreeSet::from([atom.id.clone()])),
                8|16|34|52 if kind==BondKind::Single=>{
                    // P-63.2.2: share the complete actual carrier child.
                    let Some(child)=plan::chalcogen_residue::attachment(g,parent,&atom.id,&allowed,0)? else {return Ok(None);};
                    let SubstituentStructure::ChalcogenEther {atoms,..}=&child.structure else {unreachable!()};
                    let mut atoms=atoms.iter().cloned().collect::<BTreeSet<_>>();atoms.insert(atom.id.clone());(child,atoms)
                }
                9|17|35|53 if kind==BondKind::Single&&atom.implicit_hydrogens==0&&adjacent(g,&atom.id).len()==1=>
                    // P-61.3: a terminal actual halogen prefix.
                    (SubstituentAttachment {parent_atom:parent.clone(),attachment_atom:atom.id.clone(),structure:SubstituentStructure::Halogen {atomic_number:atom.atomic_number,atom:atom.id.clone()}},BTreeSet::from([atom.id.clone()])),
                _=>return Ok(None),
            };
            if atoms.iter().any(|a|covered.contains(a)) {return Ok(None);}
            covered.extend(atoms);substituents.push(attachment);
        }
    }
    if covered.len()!=g.atoms.len() {return Ok(None);}
    let plan=CyclicEsterPlan {graph:g.clone(),ring,ring_element:hetero.atomic_number,double_atom:double.id.clone(),double_element:double.atomic_number,substituents};
    plan.render(NameKind::Preferred)?;Ok(Some(plan))
}

pub(super) fn analyze_source(name:&str)->Result<Option<OwnerSource>,NamingFailure> {
    if !name.ends_with("one")&&!name.ends_with("lactone") {return Ok(None);}
    let mut source=None;
    // P-22/P-64/P-65: finite parent morphemes, not candidate molecular graphs.
    for size in 3..=20 {for ring_element in [8,16,34,52] {
        let stem=cyclic_stem(size,ring_element);
        for z in [8,16,34,52] {
            let suffix=match z {8=>"one",16=>"thione",34=>"selone",_=>"tellone"};
            for mother in [stem.clone(),format!("{stem}e")] {
                let Some((prefix,tail))=name.rsplit_once(&format!("{mother}-")) else {continue;};
                let Some(number)=tail.strip_suffix(&format!("-{suffix}")) else {continue;};
                let Ok(locant)=number.parse::<usize>() else {continue;};
                let separation=prefix.is_empty()||prefix.ends_with('-')==mother.starts_with(|c:char|c.is_ascii_digit());
                let syntax=size!=3&&separation&&ordinary_locant_spelling(number,locant)&&mother==if z==8 {stem.clone()}else{format!("{stem}e")};
                source=Some((size,ring_element,z,locant,prefix.strip_suffix('-').unwrap_or(prefix),syntax,false));
            }
            // P-14.3.4.4/.6: omitted source suffix position expresses
            // the unique three-cycle operation; graph assembly still gets
            // an explicit typed carbon site, separate from source spelling.
            if size==3 {
                for mother in [stem.clone(),format!("{stem}e")] {
                    if let Some(prefix)=name.strip_suffix(&format!("{mother}{suffix}")) {
                        let syntax=mother==if z==8 {stem.clone()}else{format!("{stem}e")};
                        source=Some((size,ring_element,z,2,prefix,syntax,false));
                    }
                }
            }
        }
        if ring_element==8&&name==format!("{}ano-{}-lactone",ALKANE_ROOTS[size-1],size-1) {source=Some((size,8,8,2,"",true,true));}
    }}
    // P-54.4.2/P-65.6.3.5.1: General retained hydrogenated O-parent.
    if let Some((prefix,tail))=name.rsplit_once("tetrahydrofuran-")
        && let Some(number)=tail.strip_suffix("-one")&&let Ok(locant)=number.parse::<usize>() {
        source=Some((5,8,8,locant,prefix.strip_suffix('-').unwrap_or(prefix),!prefix.ends_with('-')&&ordinary_locant_spelling(number,locant),true));
    }
    let Some((size,ring_element,z,locant,prefix,syntax,general))=source else {return Ok(None);};
    let Some(ast)=parser::cyclic_pseudoketone_ast(prefix,size,ring_element,locant,z)? else {return Ok(None);};
    let mut syntax=syntax&&!ast.unqualified_syntax;let general=general||ast.general_form;
    let graph=parser::graph_from_organic_ast(&ast)?;
    let construction=plan_cyclic(&graph)?.map(EsterOwnerConstruction::Cyclic);
    // P-14.3.4.5/.6: redundant written prefix locants cannot borrow
    // Preferred status from the selected uniformly/uniquely substituted plan.
    if let Some(EsterOwnerConstruction::Cyclic(plan))=&construction {
        syntax &= !plan.omit_prefix_locants()||!prefix.starts_with(|c:char|c.is_ascii_digit());
    }
    let selected=construction.as_ref().ok_or_else(||failure("cyclic pseudoketone requires an unimplemented parent, senior-class or child comparison")).and_then(|p|p.render(NameKind::Preferred));
    // P-14/P-22/P-65: suffix carbon2 fixes direction in this actual
    // domain. Source child General/Unknown remains independent of output.
    let designation=(syntax&&locant==2&&selected.is_ok()).then_some(if general {D::GeneralSystematic}else{D::Preferred});
    Ok(Some(OwnerSource {family:EsterOwnerFamily::Cyclic,graph,construction,designation,selected,section:"P-14.3.4/P-22/P-64.5.2.1/P-64.6/P-65.6.3.5.1/P-12.4"}))
}
