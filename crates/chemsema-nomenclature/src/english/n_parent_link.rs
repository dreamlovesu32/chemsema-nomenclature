//! P-66.1.1.4.4/P-15.3: actual N-acyl links between equivalent acid parents.
use super::plan::{MappedNamePlan,ParentFamily,GroupRole};
use super::functional_acyl::AcylSubstituentPlan;
use crate::graph::*;
use crate::{NamingFailure,NamingResult,NameKind,NamingLanguage,RuleSetId,RuleDecision};
use std::collections::BTreeSet;

fn invalid(message:impl Into<String>)->NamingFailure {NamingFailure::InvalidInput {message:message.into()}}
fn unsupported(message:&str)->NamingFailure {NamingFailure::Unsupported {feature:message.into(),rule_area:"P-66.1.1.4/P-15.3/P-45.1".into()}}
fn pending()->NamingFailure {NamingFailure::Unresolved {message:"amino-acid retained/systematic PIN choice overlaps P-100 with the multiplicative N-acyl construction".into(),rule_area:"P-100/P-103/P-66.1.1.4.4/P-45.1".into(),causes:vec![]}}
fn adjacent<'a>(g:&'a ChemicalGraphV1,id:&str)->Vec<(&'a String,BondKind)> {
    g.bonds.iter().filter(|b|b.atoms.iter().any(|a|a==id)).map(|b|(if b.atoms[0]==id {&b.atoms[1]}else{&b.atoms[0]},b.kind)).collect()
}
// P-15.3.2.1/.3/.4/P-16.3.4(c-f): the same typed enclosure
// rule governs both realization and source qualification, including dec
// and numerical stems, without changing basic di into complex bis.
fn parent_needs_enclosure(word:&str,substituted:bool)->bool {
    use super::orthography::MultipliedComponent as C;
    let kind=if substituted {C::CompoundOrComplexPrefix}
        else if word.chars().any(|c|c.is_ascii_digit()) {C::FunctionalizedParentWithLocants}
        else if word.contains(['(','[','{']) {C::SimpleContainingBrackets}
        else if word.starts_with("dec") {C::SimpleBeginningWithDec}
        else if super::orthography::begins_with_multiplicative_prefix(word) {C::SimpleBeginningWithMultiplicativePrefix}
        else {C::RetainedOrSystematicComponent};
    super::orthography::requires_parentheses(kind)
}
#[derive(Debug,Clone)]
pub struct AcidParentPort {pub root:String,pub parent:MappedNamePlan}
#[derive(Debug,Clone)]
pub struct NAcylParentLinkPlan {graph:ChemicalGraphV1,pub nitrogen:String,pub parents:Vec<AcidParentPort>,pub acyl:AcylSubstituentPlan,issues:Vec<NamingFailure>}
#[path="diamide_parent_link.rs"]
mod diamide;
#[path="azane_parent_link.rs"]
mod azane;
pub use azane::AzaneParentLinkPlan;
pub use diamide::{DiamideParentLinkPlan,AmideLinkPort};
// P-66.1.1.4.3/.4: one shared N and two separate amide N ports
// are distinct actual link operations under one parent-selection owner.
#[derive(Debug,Clone)]
pub enum NParentLinkPlan {SharedN(NAcylParentLinkPlan),Diamide(DiamideParentLinkPlan),Azane(AzaneParentLinkPlan)}
impl NParentLinkPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {match self {Self::SharedN(p)=>p.graph(),Self::Diamide(p)=>p.graph(),Self::Azane(p)=>p.graph()}}
    pub fn render(&self,kind:NameKind)->Result<NamingResult,NamingFailure> {match self {Self::SharedN(p)=>p.render(kind),Self::Diamide(p)=>p.render(kind),Self::Azane(p)=>p.render(kind)}}
    fn parents(&self)->&[AcidParentPort] {match self {Self::SharedN(p)=>&p.parents,Self::Diamide(p)=>&p.parents,Self::Azane(p)=>&p.parents}}
    fn pin_issue(&self)->Option<NamingFailure> {match self {Self::SharedN(p)=>p.pin_issue(),Self::Diamide(p)=>p.pin_issue(),Self::Azane(p)=>p.pin_issue()}}
    pub(crate) fn preferred_method(&self)->crate::family::FamilyAttempt<()> {match self {Self::Diamide(p)=>p.preferred_method(),_=>crate::family::FamilyAttempt::Owned(Ok(()))}}
}
// P-15.3.4/P-45/P-66.1.1.4.5: only a proved inapplicable
// Preferred method releases ownership to the existing complete substitutive
// candidate comparator. Unresolved/unsupported owned choices never disappear.
pub(crate) fn name_selected_plan(plan:&NParentLinkPlan,kind:NameKind)->Result<NamingResult,NamingFailure> {
    if kind==NameKind::Preferred {match plan.preferred_method() {
        crate::family::FamilyAttempt::NotApplicable=>{
            let Some(p)=super::plan::plan_organic_graph(plan.graph())?.and_then(|p|p.structure) else{return Err(unsupported("inapplicable oxamide multiplication lacks its complete substitutive parent plan"));};
            let mut named=p.render()?;
            named.decisions.push(RuleDecision {rule_id:"en.iupac2013.p15.3.4.oxamide-method".into(),source_section:"P-15.3.1.2.2.3/P-15.3.4/P-66.1.1.4.5".into(),summary:"excluded the proved nonidentical successive-N multiplicative method and compared complete substitutive parent maps".into()});
            return Ok(named);
        },
        crate::family::FamilyAttempt::Owned(result)=>result?,
    }}
    plan.render(kind)
}
pub fn plan_n_parent_links(g:&ChemicalGraphV1)->Result<Option<NParentLinkPlan>,NamingFailure> {
    let mut plans=Vec::new();
    if let Some(p)=diamide::plan(g)?{plans.push(NParentLinkPlan::Diamide(p));}
    // P-45.1.2: compare actual parent counts. A trivalent single N
    // can supply at most three aza ports or two acylazanediyl ports;
    // a proven larger construction excludes those junior candidates
    // before attempting to realize their optional central fragments.
    if !plans.iter().any(|p|p.parents().len()>3) {
        if let Some(p)=azane::plan(g)?{plans.push(NParentLinkPlan::Azane(p));}
    }
    if !plans.iter().any(|p|p.parents().len()>2) {
        if let Some(p)=plan_n_acyl_parent_links(g)?{plans.push(NParentLinkPlan::SharedN(p));}
    }
    if let Some(count)=plans.iter().map(|p|p.parents().len()).max(){plans.retain(|p|p.parents().len()==count);}
    if plans.len()>1{return Err(NamingFailure::Unresolved {message:"distinct N/acid-parent constructions require a composite comparison".into(),rule_area:"P-45.1/P-66.1.1.4/P-66.1.2".into(),causes:vec![]});}
    Ok(plans.pop())
}

// P-15.3/P-45.1/P-51.3: common actual acid-parent maps and full
// multiplicative eligibility, independent of the number of central N atoms.
fn acid_parent_ports(g:&ChemicalGraphV1,d:&super::preferred::P451RepeatedParentDecomposition)->Result<Option<Vec<AcidParentPort>>,NamingFailure> {
    Ok(eligible_acid_ports(g,d)?.map(|(p,_)|p))
}
pub(super) fn eligible_acid_ports(g:&ChemicalGraphV1,d:&super::preferred::P451RepeatedParentDecomposition)->Result<Option<(Vec<AcidParentPort>,super::preferred::P513MultiplicativeUseProfile)>,NamingFailure> {
    let mut parents=Vec::new();
    for ids in &d.occurrence_atom_ids {
        let reference=capped_parent(g,ids,&ids[0])?;
        let Some(parent)=super::plan::plan_organic_graph(&reference)?.and_then(|p|p.structure) else{return Ok(None);};
        if parent.groups().iter().any(|g|g.role.is_principal()&&g.role!=GroupRole::PrincipalAcid)||!parent.groups().iter().any(|g|g.role==GroupRole::PrincipalAcid){return Ok(None);}
        // P-15.3.1.1: an atom outside the selected parent belongs to
        // the connecting group, not to this parent's numbered junction.
        if !parent.numbering().iter().any(|a|a.atom==ids[0]){return Ok(None);}
        let parent=parent.with_multiplicative_attachment(&ids[0])?;
        parents.push(AcidParentPort {root:ids[0].clone(),parent});
    }
    let locants=parents.iter().map(|p|NAcylParentLinkPlan::position(p).to_string()).collect::<Vec<_>>();
    let eligibility=super::preferred::p45_1_center_subgraph_eligibility(g,&d.center_atom_ids.iter().map(String::as_str).collect::<Vec<_>>(),&locants.iter().map(String::as_str).collect::<Vec<_>>()).map_err(invalid)?;
    Ok(super::preferred::p51_3_1_multiplicative_criteria_met(eligibility.into()).then_some((parents,eligibility.into())))
}

// P-15.3.1.1/.3: cap only the severed single junction in a private
// parent reference. The plan retains the original graph and every actual port.
fn capped_parent(g:&ChemicalGraphV1,ids:&[String],root:&str)->Result<ChemicalGraphV1,NamingFailure> {capped_fragment(g,ids,&[root])}
fn capped_fragment(g:&ChemicalGraphV1,ids:&[String],roots:&[&str])->Result<ChemicalGraphV1,NamingFailure> {
    let allowed=ids.iter().collect::<BTreeSet<_>>();
    let mut p=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms:g.atoms.iter().filter(|a|allowed.contains(&a.id)).cloned().collect(),bonds:g.bonds.iter().filter(|b|b.atoms.iter().all(|a|allowed.contains(a))).cloned().collect(),components:vec![ComponentV1 {id:"multiplied-parent".into(),atoms:ids.to_vec(),count:1}],stereo:vec![],assumptions:vec![]};
    for root in roots {let a=p.atoms.iter_mut().find(|a|a.id==*root).ok_or_else(||invalid("missing parent junction"))?;
    a.implicit_hydrogens=a.implicit_hydrogens.checked_add(1).ok_or_else(||invalid("junction hydrogen overflow"))?;
    }
    p.validate().map_err(invalid)?;Ok(p)
}

pub fn plan_n_acyl_parent_links(g:&ChemicalGraphV1)->Result<Option<NAcylParentLinkPlan>,NamingFailure> {
    g.validate().map_err(invalid)?;crate::engine::validate_public_graph_semantics(g)?;
    // P-12.4/P-15.3: unmodified closed neutral connectivity only here;
    // no charge/isotope/stereo is removed to fit a multiplied parent.
    if g.components.len()!=1||g.components[0].count!=1||!g.stereo.is_empty()
        ||g.atoms.iter().any(|a|a.formal_charge!=0||a.isotope.is_some()||a.radical!=RadicalState::None)
        ||!g.free_valence_topology().map_err(invalid)?.sites.is_empty(){return Ok(None);}
    // P-66.1.1.4.4: establish an actual trivalent N-acyl site before
    // asking for graph decompositions; unrelated polyacids keep their owner
    // and do not pay for or acquire this operation's resource budget.
    if !g.atoms.iter().any(|a|a.atomic_number==7&&a.implicit_hydrogens==0&&{
        let links=adjacent(g,&a.id);links.len()==3&&links.iter().all(|(_,k)|*k==BondKind::Single)
            &&links.iter().any(|(id,_)|g.atoms.iter().any(|c|&c.id==*id&&c.atomic_number==6)
                &&adjacent(g,id).iter().any(|(o,k)|*k==BondKind::Double&&g.atoms.iter().any(|a|&a.id==*o&&a.atomic_number==8)))
    }) {return Ok(None);}
    // Daylight SMILES3.4.2/P-15.3: compare certified benzene encodings
    // on a private representation with unchanged IDs. Retain the complete
    // original graph, including its bond encoding, in the public plan.
    let original=g;let normalized=crate::chemistry::normalized_benzene_representation(g).map_err(invalid)?;let g=&normalized;
    let facts=crate::chemistry::functional_occurrences(g).map_err(invalid)?;
    if super::plan::has_noncarbon_oxoacid(g)||super::plan::principal_functional_class(g,&facts)!=Some("acids"){return Ok(None);}
    let acids=facts.iter().filter_map(|f|match f {crate::chemistry::FunctionalOccurrence::Carboxyl {carbon,..}=>Some(carbon),_=>None}).collect::<BTreeSet<_>>();
    if acids.len()<2{return Ok(None);}
    super::plan::check_mapped_atom_budget(g.atoms.len())?;
    let Some(senior_paths)=super::plan::cross_n_acid::senior_acid_paths(g)?else{return Ok(None);};
    // P-66.1.1.4.4/P-15.3: bind the actual divalent N centre
    // before comparing its parent sides. Another identical acid behind
    // a different N must not greedily swallow this legitimate pair.
    let mut groups=Vec::new();
    for n in g.atoms.iter().filter(|a|a.atomic_number==7&&a.implicit_hydrogens==0) {
        let links=adjacent(g,&n.id);
        if links.len()!=3||links.iter().any(|(_,k)|*k!=BondKind::Single){continue;}
        // P-66.1.1.4.4: this N itself has one actual acyl ligand;
        // a remote amide does not turn an ordinary amine into this owner.
        if links.iter().filter(|(root,_)|super::plan::cross_n_acid::is_acyl_attachment(g,root,&n.id)).count()!=1{continue;}
        let roots=links.iter().filter(|(root,_)|g.atoms.iter().any(|a|&a.id==*root&&a.atomic_number==6)
            &&!super::plan::cross_n_acid::is_acyl_attachment(g,root,&n.id)
            &&senior_paths.iter().any(|p|p.contains(*root))).map(|(root,_)|super::preferred::P451ParentBoundary {root:(*root).clone(),central_atom:n.id.clone()}).collect::<Vec<_>>();
        if roots.len()==2{groups.push(roots);}
    }
    let decompositions=super::preferred::p45_1_repeated_parents_at_port_groups(g,&groups).map_err(invalid)?;
    let mut candidates=Vec::new();
    for d in decompositions {
        if d.occurrence_atom_ids.len()!=2||d.linking_bond_kind!=BondKind::Single {continue;}
        let center=d.center_atom_ids.iter().cloned().collect::<BTreeSet<_>>();
        let ns=g.atoms.iter().filter(|a|center.contains(&a.id)&&a.atomic_number==7&&a.implicit_hydrogens==0
            &&d.occurrence_atom_ids.iter().all(|ids|adjacent(g,&a.id).iter().any(|(id,_)|**id==ids[0]))).collect::<Vec<_>>();
        let [n]=ns.as_slice() else{continue;};
        let links=adjacent(g,&n.id);if links.len()!=3||links.iter().any(|(_,k)|*k!=BondKind::Single){continue;}
        if d.occurrence_atom_ids.iter().any(|ids|!links.iter().any(|(id,_)|**id==ids[0])||!g.atoms.iter().any(|a|a.id==ids[0]&&a.atomic_number==6)){continue;}
        // P-65.1.8.1/P-65.2.1.4: direct N-to-carboxyl-carbon
        // attachment belongs to carbonic/carbamic functional replacement,
        // not multiplication of H-substituted formic-acid parents.
        if d.occurrence_atom_ids.iter().any(|ids|acids.contains(&ids[0])){continue;}
        // Carbonyl-bearing acid parents use the shared actual aza-core
        // operation; do not mistake their N for an amino-acid attachment.
        if d.occurrence_atom_ids.iter().all(|ids|super::plan::cross_n_acid::is_acyl_attachment(g,&ids[0],&n.id)){continue;}
        let acyl_ids=center.iter().filter(|id|**id!=n.id).cloned().collect::<BTreeSet<_>>();
        let Some(root)=links.iter().find(|(id,_)|acyl_ids.contains(*id)).map(|(id,_)|*id) else{continue;};
        let Some(parents)=acid_parent_ports(g,&d)? else{continue;};
        // P-44 precedes P-45.1.2. A centre may retain another acid
        // (P-15.3.3.2.1), but every multiplied parent must remain senior
        // against all actual original arms, including the central one.
        if !parents.iter().all(|p| {
            let ids=p.parent.numbering().iter().map(|a|a.atom.as_str()).collect::<BTreeSet<_>>();
            senior_paths.iter().any(|path|path.iter().map(String::as_str).collect::<BTreeSet<_>>()==ids)
        }) {continue;}
        let Some(acyl)=super::functional_acyl::plan_acyl_substituent_with_status(g,root,&acyl_ids)? else{return Err(NamingFailure::Unresolved {message:"eligible divalent N parents retain an unrepresented complete acyl centre".into(),rule_area:"P-44/P-45.1/P-66.1.1.4.4".into(),causes:vec![]});};
        let Some(issues)=super::plan::cross_n_acid::preferred_issues(g)?else{return Err(NamingFailure::Unresolved {message:"actual divalent N acid arms lack complete original parent qualification".into(),rule_area:"P-41/P-44/P-103".into(),causes:vec![]});};
        candidates.push(NAcylParentLinkPlan {graph:original.clone(),nitrogen:n.id.clone(),parents,acyl,issues});
    }
    // P-45.1.2: this exact trivalent N/acyl domain has at most two
    // peripheral acid parents. Distinct eligible decompositions remain undecided.
    if candidates.len()>1 {return Err(NamingFailure::Unresolved {message:"distinct eligible N-acyl parent decompositions require further parent comparison".into(),rule_area:"P-45.1/P-51.3".into(),causes:vec![]});}
    Ok(candidates.pop())
}
// P-103.0/.1.1.3/.2.3: a plain monocarboxylic chain attached to N
// at C4 or beyond has no listed retained parent obtained by the allowed
// operations. In particular it is not ornithine/lysine with alpha-NH2
// silently deleted. Other chain domains retain their actual obligations.
fn ordinary_nonretained_amino_port(p:&AcidParentPort)->bool {
    p.parent.parent_family()==ParentFamily::SaturatedCarbonChain&&p.parent.substituents().is_empty()
        &&NAcylParentLinkPlan::position(p)>=4&&p.parent.groups().iter().filter(|g|g.role.is_principal()).count()==1
        &&p.parent.groups().iter().any(|g|g.role==GroupRole::PrincipalAcid)
        &&p.parent.graph().atoms.iter().all(|a|matches!(a.atomic_number,6|8))
}
fn parent_pin_issue(parents:&[AcidParentPort])->Option<NamingFailure> {
        // P-100/P-103.1.1: a complete glycine/alanine/beta parent
        // attached through its real N has an edition-deferred overall PIN,
        // independently of the multiplicative/systematic spelling.
        if parents.iter().any(|p|p.parent.parent_family()==ParentFamily::SaturatedCarbonChain&&p.parent.substituents().is_empty()&&super::plan::amido_prefix::RetainedAminoParent::from_skeleton(p.parent.numbering().len(),NAcylParentLinkPlan::position(p)).is_some()) {
            return super::general::preferred_name_domain_issue(super::general::PreferredNameDomain::NaturalProductWithoutSelectedPin);
        }
        // P-100/P-103: beta-alanine C-substitution and other chain
        // qualifications are not decided by successful string generation.
        // Do not invent a retained competitor for every carbon chain.
        if parents.iter().any(|p|matches!(p.parent.parent_family(),ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)&&!ordinary_nonretained_amino_port(p)){return Some(NamingFailure::Unresolved {message:"PIN qualification of this N-linked chain remains unresolved outside the certified nonretained amino-chain domain; General construction remains available".into(),rule_area:"P-45/P-51/P-100/P-103 chain qualification".into(),causes:vec![]});}
        None
    }

// P-15.3.2/P-16: shared rendering of original numbered acid ports.
pub(super) fn multiplied_acid_name(parents:&[AcidParentPort],link:&str,complex:bool)->Result<String,NamingFailure> {
    let p=&parents[0];let parent=p.parent.render_multiplicative_acid_parent()?.name;
    let (a,b)=super::plan::derived_residue_marks(link);let link=if complex {format!("{a}{link}{b}")}else{link.to_owned()};
    let locants=parents.iter().enumerate().map(|(i,p)|Ok(format!("{}{}",NAcylParentLinkPlan::position(p),super::orthography::render_primes(i).map_err(invalid)?))).collect::<Result<Vec<_>,NamingFailure>>()?;
    let substituted=!p.parent.substituents().is_empty();
    let parent=if parent_needs_enclosure(&parent,substituted) {let(a,b)=super::plan::derived_residue_marks(&parent);format!("{a}{parent}{b}")}else{parent};
    let multiplier=if substituted {super::fundamentals::complex_numerical_term(parents.len())}else {super::fundamentals::basic_numerical_term(parents.len())}.map_err(invalid)?;
    Ok(format!("{}-{link}{multiplier}{parent}",locants.join(",")))
}

impl NAcylParentLinkPlan {
    pub fn graph(&self)->&ChemicalGraphV1 {&self.graph}
    fn position(p:&AcidParentPort)->usize {p.parent.numbering().iter().position(|a|a.atom==p.root).unwrap()+1}
    // P-100/P-103: the already identified glycine/alanine/beta-alanine
    // parent domains keep their deferred/overlapping PIN choice under N substitution.
    fn pin_issue(&self)->Option<NamingFailure> {super::general::select_preferred_issue(parent_pin_issue(&self.parents).into_iter().chain(self.issues.iter().cloned()).chain(self.acyl.preferred_issue().cloned()))}
    fn acyl_word(&self)->Result<String,NamingFailure> {let word=self.acyl.word()?;Ok(if self.acyl.complex(){let(a,b)=super::plan::derived_residue_marks(&word);format!("{a}{word}{b}")}else{word})}
    fn name(&self)->Result<String,NamingFailure> {multiplied_acid_name(&self.parents,&format!("{}azanediyl",self.acyl_word()?),true)}
    pub fn render(&self,requested:NameKind)->Result<NamingResult,NamingFailure> {
        if requested==NameKind::Retained {return Err(unsupported("the complete multiplicative name is not a retained parent name"));}
        let issue=self.pin_issue();if requested==NameKind::Preferred {if let Some(e)=&issue{return Err(e.clone());}}
        Ok(NamingResult {name:self.name()?,kind:if issue.is_some(){NameKind::Systematic}else{NameKind::Preferred},language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions:vec![RuleDecision {rule_id:"en.iupac2013.p66.1.1.4.4.mapped-parent-link".into(),source_section:"P-66.1.1.4.4/P-15.3/P-45.1/P-51.3.1".into(),summary:"proved actual equivalent acid parents, identical N junctions and mapped numbering before the N-acyl multiplicative construction".into()}],warnings:issue.map(|e|vec![format!("general multiplicative construction is available; PIN selection unresolved: {e:?}")]).unwrap_or_default()})
    }
}

struct SourceLink {graph:ChemicalGraphV1,designation:Option<super::general::NameDesignation>,qualified:bool,pin_issue:Option<NamingFailure>}
// P-15.3/P-66: a closed private precursor plus exact N ports. Repeated
// entries represent two bonds to one N; distinct entries retain two N atoms.
enum SourceCoreRole {AcylBridge,AmidoPorts,CarbonylParentPorts,ExternalCarbonylPorts}
struct SourceCore<'a> {graph:ChemicalGraphV1,ports:Vec<String>,tail:&'a str,qualified:bool,general:bool,role:SourceCoreRole}
fn shared_source_core(body:&str)->Result<Option<SourceCore<'_>>,NamingFailure> {
    let Some((link,tail,frame))=super::orthography::split_source_enclosure(body).map_err(invalid)? else{return Ok(None);};
    let Some(acyl)=link.strip_suffix("azanediyl") else{return Ok(None);};
    let (word,acyl_frame)=if let Some((word,rest,mark))=super::orthography::split_source_enclosure(acyl).map_err(invalid)? {if !rest.is_empty(){return Ok(None);}(word,Some(mark))}else{(acyl,None)};
    let Some(acyl)=super::p65_acyl_classes::parse_mapped_monoacyl(word)? else{return Ok(None);};
    let complex=acyl.compound||!acyl.acid_ast.parent_multiple_bonds.is_empty();
    let qualified=acyl.qualified&&super::plan::amido_prefix::acyl_source_qualified(&acyl.acid_ast)?
        &&frame==super::plan::derived_residue_marks(link).0&&acyl_frame.is_some()==complex
        &&acyl_frame.is_none_or(|m|m==super::plan::derived_residue_marks(word).0);
    let mut graph=acyl.fragment;graph.set_free_valence_topology(FreeValenceTopologyV1 {sites:vec![]}).map_err(invalid)?;
    let nitrogen=(0..).map(|i|format!("source-link-N-{i}")).find(|id|graph.atoms.iter().all(|a|&a.id!=id)).unwrap();
    graph.atoms.push(AtomV1 {id:nitrogen.clone(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:2});
    graph.components[0].atoms.push(nitrogen.clone());graph.bonds.push(BondV1 {id:"source-core-N-link".into(),atoms:[nitrogen.clone(),acyl.carbon],kind:BondKind::Single,dative_direction:None});graph.validate().map_err(invalid)?;
    Ok(Some(SourceCore {graph,ports:vec![nitrogen.clone(),nitrogen],tail,qualified,general:acyl.general,role:SourceCoreRole::AcylBridge}))
}
// P-15.3/P-66.1.1.4.4: copy the actual source structures, relabel
// their internal IDs, and join named carbon sites to the same real nitrogen.
fn append_fragment(g:&mut ChemicalGraphV1,f:&ChemicalGraphV1,prefix:&str)->Result<std::collections::BTreeMap<String,String>,NamingFailure> {
    if !f.stereo.is_empty(){return Err(unsupported("stereochemical source copying requires its complete mapped operation"));}
    let ids=f.atoms.iter().map(|a|(a.id.clone(),format!("{prefix}:{}",a.id))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &f.atoms {let mut a=a.clone();a.id=ids[&a.id].clone();g.atoms.push(a);}
    for b in &f.bonds {let mut b=b.clone();b.id=format!("{prefix}:{}",b.id);b.atoms=[ids[&b.atoms[0]].clone(),ids[&b.atoms[1]].clone()];g.bonds.push(b);}
    Ok(ids)
}
fn parse_source(name:&str)->Result<Option<SourceLink>,NamingFailure> {
    use super::general::NameDesignation as D;
    let Some((positions,body))=name.split_once('-') else{return Ok(None);};
    // P-14.3/P-15.3: every parent has its own counted prime index.
    // Source count is constrained by the real core ports, not fixed at two.
    let positions=positions.replace('′',"'").replace('″',"''").replace('‴',&"'".repeat(3));
    let mut locants=Vec::new();let mut lexical_positions=true;
    for (i,field) in positions.split(',').enumerate() {
        let primes=super::orthography::render_primes(i).map_err(invalid)?.replace('′',"'");
        let Some(number)=field.strip_suffix(&primes) else{return Ok(None);};
        let Ok(locant)=number.parse::<usize>() else{return Ok(None);};
        lexical_positions &=number==locant.to_string();locants.push(locant);
    }
    if locants.len()<2{return Ok(None);}
    let core=if let Some(core)=shared_source_core(body)? {core}else if let Some(core)=diamide::parse_core(body)? {core}else if let Some(core)=azane::parse_core(body)? {core}else{return Ok(None);};
    if core.ports.len()!=locants.len(){return Err(invalid("multiplicative locant count differs from actual N ports"));}
    let tail=core.tail;
    // P-16: basic tri and complex tris share a lexical prefix.
    // Interpret the actual parent after each counted term; first textual
    // prefix success cannot decide the source structure.
    let mut parent_sources=Vec::new();
    for (_,term) in super::orthography::source_multipliers(tail).into_iter().filter(|(n,t)|*n==locants.len()&&!t.is_empty()&&tail.starts_with(*t)) {
        let parent_tail=tail.strip_prefix(term).unwrap();
        let (parent_word,parent_frame)=if let Some((word,rest,mark))=super::orthography::split_source_enclosure(parent_tail).map_err(invalid)? {if !rest.is_empty(){continue;}(word,Some(mark))}else{(parent_tail,None)};
        let Some(ast)=super::organic_parser::parse_multiplicative_parent_ast(parent_word)?else{continue;};
        if matches!(ast.principal,super::organic_parser::OrganicPrincipalAst::Acid|super::organic_parser::OrganicPrincipalAst::Polyacid {..}) {parent_sources.push((term,parent_word,parent_frame,ast));}
    }
    if parent_sources.len()>1{return Err(NamingFailure::Ambiguous {message:"multiplicative source has several counted acid-parent interpretations".into()});}
    let Some((term,parent_word,parent_frame,ast))=parent_sources.pop() else{return Ok(None);};
    if locants.iter().any(|n|*n==0||*n>ast.carbons){return Err(invalid("multiplicative junction outside its acid parent"));}
    let interpreted=super::organic_parser::interpret_mapped_organic_ast(ast)?;
    let ast=&interpreted.ast;
    let parent_substituted=!ast.prefixes.is_empty();
    let needs_parent_frame=parent_needs_enclosure(parent_word,parent_substituted);
    let expected_term=if parent_substituted {super::fundamentals::complex_numerical_term(locants.len())}else{super::fundamentals::basic_numerical_term(locants.len())}.map_err(invalid)?;
    let qualified=lexical_positions&&!ast.unqualified_syntax&&core.qualified
        &&term==expected_term&&parent_frame.is_some()==needs_parent_frame
        &&parent_frame.is_none_or(|m|m==super::plan::derived_residue_marks(parent_word).0);
    let equal_junctions=locants.iter().all(|n|*n==locants[0]);
    let general=ast.general_form||core.general||!equal_junctions;
    let amino_pending=ast.family==ParentFamily::SaturatedCarbonChain&&ast.prefixes.is_empty()
        &&locants.iter().any(|l|matches!((ast.carbons,*l),(2,2)|(3,2)|(3,3)));
    let mut g=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms:vec![],bonds:vec![],components:vec![],stereo:vec![],assumptions:vec![]};
    super::plan::check_mapped_atom_budget(core.graph.atoms.len().saturating_add(interpreted.graph.atoms.len().saturating_mul(locants.len())))?;
    let central_ids=append_fragment(&mut g,&core.graph,"central-link")?;
    let mut source_roots=Vec::new();
    for (i,locant) in locants.iter().copied().enumerate() {
        // P-12.4/P-15.3: the direct AST assembler creates its numbered
        // carbon skeleton first; this explicit source map is not input order.
        let root=&interpreted.graph.atoms[locant-1].id;
        let ids=append_fragment(&mut g,&interpreted.graph,&format!("parent-{i}"))?;
        let root=ids[root].clone();
        let a=g.atoms.iter_mut().find(|a|a.id==root).unwrap();
        a.implicit_hydrogens=a.implicit_hydrogens.checked_sub(1).ok_or_else(||invalid("acid-parent junction has no replaceable hydrogen"))?;
        let port=central_ids[&core.ports[i]].clone();
        let a=g.atoms.iter_mut().find(|a|a.id==port).unwrap();a.implicit_hydrogens=a.implicit_hydrogens.checked_sub(1).ok_or_else(||invalid("source centre port has no replaceable hydrogen"))?;
        g.bonds.push(BondV1 {id:format!("parent-link-{i}"),atoms:[port,root.clone()],kind:BondKind::Single,dative_direction:None});source_roots.push(root);
    }
    g.components.push(ComponentV1 {id:"linked-acids".into(),atoms:g.atoms.iter().map(|a|a.id.clone()).collect(),count:1});g.validate().map_err(invalid)?;
    // P-66.1.2: this aza source owner joins actual carbonyl-bearing
    // acid parents. Plain amino/hydroxylamino parent junctions retain
    // their separate owner, even when they share the azanediyl lexeme.
    if matches!(core.role,SourceCoreRole::CarbonylParentPorts)&&source_roots.iter().enumerate().any(|(i,root)|
        !super::plan::cross_n_acid::is_acyl_attachment(&g,root,&central_ids[&core.ports[i]])) {return Ok(None);}
    if matches!(core.role,SourceCoreRole::ExternalCarbonylPorts)&&core.ports.iter().any(|port| {
        let carbon=&central_ids[port];
        !adjacent(&g,carbon).iter().any(|(n,_)|central_ids.values().any(|id|id==*n)&&g.atoms.iter().any(|a|&a.id==*n&&a.atomic_number==7)&&super::plan::cross_n_acid::is_acyl_attachment(&g,carbon,n))
    }) {return Ok(None);}
    // P-45/P-14.4: preserve the source graph even if the written point
    // of attachment has a lower equivalent numbering. Qualification uses
    // actual maps and eligibility, never a generated whole-name equality.
    let facts=crate::chemistry::functional_occurrences(&g).map_err(invalid)?;
    let central_acid=facts.iter().any(|f|matches!(f,crate::chemistry::FunctionalOccurrence::Carboxyl {carbon,..} if central_ids.values().any(|id|id==carbon)));
    let mut qualified=qualified&&!super::plan::has_noncarbon_oxoacid(&g)
        &&super::plan::principal_functional_class(&g,&facts)==Some("acids");
    // P-15.3.1.3/.2.1.1: even General unequal-junction sources
    // retain each parent's numbering and assign the greater prime to the
    // higher attachment locant. No optional naming result can prove this.
    qualified &=locants.windows(2).all(|pair|pair[0]<=pair[1]);
    match super::plan::plan_organic_graph(&interpreted.graph) {
        Ok(Some(p))=>if let Some(p)=p.structure {
            for locant in locants.iter().copied() {
                let root=&interpreted.graph.atoms[locant-1].id;
                let is_acid_carbon=crate::chemistry::functional_occurrences(&interpreted.graph).map_err(invalid)?.iter().any(|f|matches!(f,crate::chemistry::FunctionalOccurrence::Carboxyl {carbon,..} if carbon==root));
                qualified &=!is_acid_carbon&&p.with_multiplicative_attachment(root).is_ok_and(|p|p.numbering().iter().position(|a|&a.atom==root)==Some(locant-1));
            }
        }else{qualified=false;},
        _=>qualified=false,
    }
    let mut issue=if amino_pending {Some(pending())}else{None};
    if equal_junctions {
        match plan_n_parent_links(&g) {
            Ok(Some(p))=>{qualified &=p.parents().len()==locants.len()&&p.parents().iter().all(|p|source_roots.contains(&p.root)&&NAcylParentLinkPlan::position(p)==locants[0]);issue=p.pin_issue();},
            Ok(None)=>qualified=false,
            Err(e)=>{qualified=false;issue=Some(e);},
        }
    }else if central_acid {qualified=false;}
    let designation=if !qualified||issue.is_some() {None}else if general {Some(D::GeneralSystematic)}else{Some(D::Preferred)};
    Ok(Some(SourceLink {graph:g,designation,qualified,pin_issue:issue}))
}
pub(crate) fn source_designation(name:&str)->Option<Option<super::general::NameDesignation>> {parse_source(name).ok().flatten().map(|p|p.designation)}
pub(crate) fn parse_public(input:&crate::NameInput,evidence:&mut Option<crate::name_analysis::NameEvidence>)->Result<Option<crate::NameParseResult>,NamingFailure> {
    let Some(p)=parse_source(&input.name)? else{return Ok(None);};
    // P-45.1.1: unequal junctions retain their legal General source,
    // while the original complete graph enters substitutive comparison.
    // Its optional result never becomes a parser-admission condition.
    let selected=match plan_n_parent_links(&p.graph) {
        Ok(Some(plan))=>name_selected_plan(&plan,NameKind::Preferred),
        Ok(None)=>super::plan::plan_organic_graph(&p.graph)
            .and_then(|p|p.and_then(|p|p.structure).ok_or_else(||unsupported("nonidentical parent junctions lack a substitutive parent plan")))
            .and_then(|p|p.render()),
        Err(e)=>Err(e),
    };
    let mut e=crate::name_analysis::NameEvidence::from_selection(&input.name,p.designation,Some(false),&selected,"P-66.1.1.4.4/P-15.3/P-45.1/P-100");
    if p.qualified&&p.pin_issue.is_some() {e.supplied.general_use=Some(true);e.supplied.qualification_issue=p.pin_issue.clone();}
    *evidence=Some(e);
    if let Some(kind)=input.kind {if !p.designation.is_some_and(|d|d.satisfies(kind))&&!(kind==NameKind::Systematic&&p.qualified&&p.pin_issue.is_some()){return Err(if p.qualified {p.pin_issue.unwrap_or_else(||unsupported("supplied multiplicative N-acyl source lacks requested qualification"))}else{unsupported("supplied multiplicative N-acyl source lacks requested qualification")});}}
    let (canonical_name,kind,decisions,warnings)=match selected {Ok(n)=>(n.name,n.kind,n.decisions,n.warnings),Err(e)=>(input.name.clone(),NameKind::Systematic,vec![],vec![format!("complete multiplicative source interpreted; preferred selection unavailable: {e:?}")])};
    Ok(Some(crate::NameParseResult {graph:p.graph,canonical_name,kind,decisions,warnings,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN}))
}
