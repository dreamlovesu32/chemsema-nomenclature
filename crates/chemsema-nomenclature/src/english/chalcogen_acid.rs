//! P-65.1.5/P-72.2.2.2.1.1: actual localized chalcogen acid-anion sites.
//! The original graph is authoritative; the oxide reference is private.
use crate::{graph::*,NameKind,NamingFailure,NamingResult};
use super::plan::{MappedNamePlan,ParentFamily,GroupRole};

pub const LOCALIZED_ANION_WARNING:&str="P-72.2.2.2.1.1: this mixed-chalcogen acid-anion name denotes resonance contributors; name interpretation uses a localized representative with the higher-atomic-number chalcogen singly bonded and negatively charged. This does not assert exact localized graph identity with another contributor.";

/// P-65.1.5.1/P-72: every atom keeps its actual bond/charge role.
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct ChalcogenAcidAnionSite {
    pub carbon:String,
    pub double_chalcogen:String,
    pub single_chalcogen:String,
    pub double_atomic_number:u8,
    pub single_atomic_number:u8,
}
impl ChalcogenAcidAnionSite {
    pub(crate) fn prefix_atoms(&mut self,prefix:&str) {
        for id in [&mut self.carbon,&mut self.double_chalcogen,&mut self.single_chalcogen] {*id=format!("{prefix}{id}");}
    }
    pub fn is_mixed(&self)->bool {self.double_atomic_number!=self.single_atomic_number}
    // P-15.5.2: different replacement affixes follow alphabetical order;
    // repeated affixes have an explicit multiplicative suffix enclosure.
    fn suffix(&self)->String {anion_suffix(self.double_atomic_number,self.single_atomic_number)}
    pub(crate) fn render(&self,reference:&MappedNamePlan,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind==NameKind::Retained {return Err(unsupported("retained chalcogen-anion source construction not established"));}
        // P-65.1.5.2: functional replacement uses a systematic root even
        // for the ordinary formic/acetic/benzoic acid reference families.
        let (word,decisions)=reference.render_oxygen_anion(&self.single_chalcogen,true)?;
        let suffix=self.suffix();
        let name=if let Some(stem)=word.strip_suffix("carboxylate") {
            format!("{stem}carbo{}",suffix.trim_start_matches('(').trim_end_matches(')'))
        } else if let Some(stem)=word.strip_suffix("oate") {
            format!("{stem}e{suffix}")
        } else {return Err(unsupported("unrepresented functional acid suffix realization"));};
        let mut result=reference.render()?;
        result.name=name;result.kind=NameKind::Preferred;result.decisions=decisions;
        result.decisions.push(trace("P-65.1.5.1","realized the actual two-chalcogen suffix site on its mapped carbon parent; no original atom, bond, hydrogen or charge was normalized"));
        result.decisions.push(trace("P-65.1.5.2","used the systematic functional-replacement root independently of the retained identity of an ordinary oxide reference"));
        result.decisions.push(trace("P-15.5.2","cited unlike replacement affixes alphabetically, independently of atomic number or storage order"));
        result.decisions.push(trace("P-72.2.2.2.1.1","derived the acid-anion suffix from its actual localized charged chalcogen site; mixed contributors share a source name"));
        if self.is_mixed() {result.warnings.push(LOCALIZED_ANION_WARNING.into());}
        Ok(result)
    }
}

// P-15.5.2/P-65.1.5.1/P-65.6.2.1: lexical affixes, never complete molecule rows.
pub(crate) fn anion_suffix(a:u8,b:u8)->String {
    let affix=|z|match z {16=>"thio",34=>"seleno",52=>"telluro",_=>""};
    if a==b {format!("(di{}ate)",affix(a))}
    else {let mut words=[affix(a),affix(b)];words.sort();format!("{}{}ate",words[0],words[1])}
}

/// P-72: recognize one actual terminal chalcogen(-1) bonded to a carbon
/// with one terminal double-bonded chalcogen. Other charge sites are not moved.
pub(crate) fn plan_chalcogen_acid_anion(graph:&ChemicalGraphV1)->Result<Option<(MappedNamePlan,ChalcogenAcidAnionSite)>,NamingFailure> {
    let charged=graph.atoms.iter().filter(|a|a.formal_charge!=0).collect::<Vec<_>>();
    let [single]=charged.as_slice() else {return Ok(None);};
    if !matches!(single.atomic_number,8|16|34|52)||single.formal_charge!=-1||single.implicit_hydrogens!=0 {return Ok(None);}
    let adjacent=|id:&str|graph.bonds.iter().filter(|b|b.atoms.iter().any(|x|x==id)).collect::<Vec<_>>();
    let one=adjacent(&single.id);let [bond]=one.as_slice() else {return Ok(None);};
    if bond.kind!=BondKind::Single {return Ok(None);}
    let carbon_id=bond.atoms.iter().find(|id|*id!=&single.id).unwrap();
    let carbon=graph.atoms.iter().find(|a|&a.id==carbon_id).unwrap();
    if carbon.atomic_number!=6 {return Ok(None);}
    let doubles=adjacent(&carbon.id).into_iter().filter(|b|b.kind==BondKind::Double).collect::<Vec<_>>();
    let [double_bond]=doubles.as_slice() else {return Ok(None);};
    let double_id=double_bond.atoms.iter().find(|id|*id!=&carbon.id).unwrap();
    let double=graph.atoms.iter().find(|a|&a.id==double_id).unwrap();
    if !matches!(double.atomic_number,8|16|34|52)||double.implicit_hydrogens!=0||adjacent(&double.id).len()!=1
        || single.atomic_number==8&&double.atomic_number==8 {return Ok(None);}
    let site=ChalcogenAcidAnionSite {carbon:carbon.id.clone(),double_chalcogen:double.id.clone(),single_chalcogen:single.id.clone(),double_atomic_number:double.atomic_number,single_atomic_number:single.atomic_number};
    // P-12.4/P-65.1.5.1: unsupported isotopes/radicals/stereo are not
    // erased by the private oxide construction.
    if graph.components.len()!=1||graph.components[0].count!=1||!graph.stereo.is_empty()
        ||graph.atoms.iter().any(|a|a.isotope.is_some()||a.radical!=RadicalState::None) {return Ok(None);}
    let mut oxide=graph.clone();
    for a in &mut oxide.atoms {
        if a.id==site.double_chalcogen {a.atomic_number=8;}
        if a.id==site.single_chalcogen {a.atomic_number=8;a.formal_charge=0;a.implicit_hydrogens=1;}
    }
    let Some(plan)=super::plan::plan_organic_graph_for_ionic_site(&oxide,Some(&site.single_chalcogen))? else {return Ok(None);};
    let reference=plan.structure.unwrap();
    if !matches!(reference.parent_family(),ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain|ParentFamily::BenzoicParent)
        || !reference.groups().iter().any(|g|g.role==GroupRole::PrincipalAcid&&g.parent_atom==site.carbon
            ||g.role==GroupRole::PrincipalAcid&&matches!(&g.occurrence,crate::chemistry::FunctionalOccurrence::Carboxyl{carbon,..} if carbon==&site.carbon)) {return Ok(None);}
    site.render(&reference,NameKind::Preferred)?;
    Ok(Some((reference,site)))
}

/// P-65.1.5/P-72: direct suffix grammar and mapped construction, independent
/// of graph-to-name success. Prefix provenance remains in the reference AST.
pub(crate) fn parse_chalcogen_acid_anion(word:&str)->Result<Option<(super::organic_parser::ParsedOrganicName,ChalcogenAcidAnionSite)>,NamingFailure> {
    let mut endings=Vec::new();
    for a in [8,16,34,52] {for b in [16,34,52] {if a<=b {
        let suffix=anion_suffix(a,b);
        if a==b {endings.push((suffix.trim_start_matches('(').trim_end_matches(')').into(),a,b));}
        endings.push((suffix,a,b));
    }}}
    endings.sort_by_key(|(s,_,_)|std::cmp::Reverse(s.len()));
    let Some((stem,a,b))=endings.iter().find_map(|(suffix,a,b)|word.strip_suffix(suffix).map(|stem|(stem,*a,*b))) else {return Ok(None);};
    // P-65.1.5.2: selecting retained vocabulary for a private ordinary
    // reference prevents its general systematic status contaminating this
    // systematic functional-replacement root. All actual prefix parsing stays.
    let reference_word=if let Some(prefix)=stem.strip_suffix("benzenecarbo") {format!("{prefix}benzoic acid")}
        else if let Some(prefix)=stem.strip_suffix("methane") {format!("{prefix}formic acid")}
        else if let Some(prefix)=stem.strip_suffix("ethane") {format!("{prefix}acetic acid")}
        else if let Some(prefix)=stem.strip_suffix('e') {format!("{prefix}oic acid")}
        else {return Ok(None);};
    let Some(mut parsed)=super::organic_parser::parse_organic_name_for_ionic_anion(&reference_word)? else {return Ok(None);};
    // P-16.5/P-65.6.2.1: a repeated replacement suffix on an incorporated
    // carbon has a source enclosure. An omitted enclosure preserves structure
    // but does not acquire qualification by matching a normalized output.
    if a==b && !stem.ends_with("carbo") && !word.ends_with(')') {parsed.ast.unqualified_syntax=true;}
    let Some(super::organic_parser::OrganicPrincipalGroupAtoms::Acid {carbon,oxo,hydroxy})=&parsed.principal_group else {return Ok(None);};
    let site=ChalcogenAcidAnionSite {carbon:carbon.clone(),double_chalcogen:oxo.clone(),single_chalcogen:hydroxy.clone(),double_atomic_number:a,single_atomic_number:b};
    for atom in &mut parsed.graph.atoms {
        if atom.id==*oxo {atom.atomic_number=a;}
        if atom.id==*hydroxy {atom.atomic_number=b;atom.formal_charge=-1;atom.implicit_hydrogens=0;}
    }
    crate::engine::validate_public_graph_semantics(&parsed.graph)?;
    parsed.graph.validate().map_err(|message|NamingFailure::InvalidInput {message})?;
    Ok(Some((parsed,site)))
}
fn unsupported(feature:&str)->NamingFailure {NamingFailure::Unsupported {feature:feature.into(),rule_area:"P-65.1.5/P-72.2.2.2.1.1".into()}}
fn trace(section:&str,summary:&str)->crate::RuleDecision {crate::RuleDecision {rule_id:format!("en.iupac2013.{}",section.to_lowercase()),source_section:section.into(),summary:summary.into()}}
