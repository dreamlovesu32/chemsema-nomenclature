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

// P-43.1/Table 4.3 and P-65.1.5.1–2. Actual ordered sites are
// retained separately from the private ordinary carboxyl reference.
const ELEMENTS:[(u8,&str,&str);4]=[(8,"O",""),(16,"S","thio"),(34,"Se","seleno"),(52,"Te","telluro")];
fn acid_suffix(d:u8,s:u8,localized:bool)->String {
    let token=anion_suffix(d,s);
    let head=token.trim_matches(['(',')']).strip_suffix("ate").unwrap();
    if localized&&d!=s {
        let symbol=ELEMENTS.iter().find(|e|e.0==s).unwrap().1;
        format!("{head}ic {symbol}-acid")
    }else{format!("{head}ic acid")}
}
// P-43.1, Table 4.3 and P-65.1.5.3. The last two entries
// are ordered from the acyl carbon towards the acidic hydrogen.
const PEROXY:[([u8;3],&str);5]=[
    ([8,8,16],"(thioperoxoic) OS-acid"),
    ([8,16,8],"(thioperoxoic) SO-acid"),
    ([16,8,8],"peroxothioic acid"),
    ([34,8,8],"peroxoselenoic acid"),
    ([34,16,16],"(dithioperoxo)selenoic acid"),
];
struct AcidSite<'a> {
    carbon:&'a String,
    double:&'a crate::graph::AtomV1,
    single:&'a crate::graph::AtomV1,
    distal:Option<&'a crate::graph::AtomV1>,
    suffix:String,
}
impl AcidSite<'_> {
    fn rank(&self)->Option<u8>{
        // Table 4.3 explicitly cites the OO path. P-65.1.5.3
        // omits the redundant OO in the rendered suffix.
        let word=match self.suffix.as_str(){
            "peroxothioic acid"=>"peroxothioic OO-acid",
            word=>word
        };
        super::preferred::p43_table_4_3_acid_replacement_analogue_rank(&format!("carbo{word}"))
    }
}

pub(crate) fn neutral_acid(g:&ChemicalGraphV1,kind:NameKind)->Result<Option<NamingResult>,NamingFailure>{
    use crate::chemistry::{terminal_chalcogens,FunctionalOccurrence};
    if !g.atoms.iter().any(|a|matches!(a.atomic_number,16|34|52))||
        g.components.len()!=1||g.components[0].count!=1||!g.stereo.is_empty()||
        g.atoms.iter().any(|a|a.isotope.is_some()||a.radical!=RadicalState::None||a.formal_charge!=0)||
        !g.free_valence_topology().map_err(|message|NamingFailure::InvalidInput{message})?.sites.is_empty(){return Ok(None);}
    let mut sites=Vec::new();
    for c in g.atoms.iter().filter(|a|a.atomic_number==6) {
        let site=if let Some(pair)=terminal_chalcogens(g,&c.id) {
            let (d,s)=(pair.double.atomic_number,pair.single.atomic_number);
            if (d,s)==(8,8){return Ok(None);}
            AcidSite{carbon:&c.id,double:pair.double,single:pair.single,distal:None,suffix:acid_suffix(d,s,true)}
        }else if let Some([d,p,t])=crate::chemistry::peroxy_chalcogens(g,&c.id) {
            let z=[d.atomic_number,p.atomic_number,t.atomic_number];
            let Some((_,word))=PEROXY.iter().find(|(a,_)|*a==z) else{return Ok(None);};
            AcidSite{carbon:&c.id,double:d,single:p,distal:Some(t),suffix:(*word).into()}
        }else{continue;};
        if !g.bonds.iter().any(|b|b.atoms.contains(&c.id)&&b.kind==BondKind::Single&&b.atoms.iter().any(|id|*id!=c.id&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)))
            &&!(c.implicit_hydrogens==1&&g.atoms.len()==3+usize::from(site.distal.is_some())){return Ok(None);}
        sites.push(site);
    }
    if sites.is_empty()||sites.len()>2{return Ok(None);}
    if sites.len()==2&&sites[0].suffix!=sites[1].suffix {
        let (Some(a),Some(b))=(sites[0].rank(),sites[1].rank()) else{return Err(NamingFailure::Unresolved{
            message:"unranked distinct chalcogen acid sites".into(),rule_area:"P-43.1/Table 4.3".into(),causes:vec![]});};
        if a==b{return Ok(None);}
        if b<a{sites.swap(0,1);}
        sites.truncate(1);
    }
    let peroxy=sites[0].distal.is_some();
    if peroxy&&sites.len()>1{return Ok(None);}
    let mut oxide=g.clone();
    for site in &sites {
        if let Some(t)=site.distal{super::acid_replacement::remove_terminal(&mut oxide,&t.id);}
        for a in &mut oxide.atoms {
            if a.id==site.double.id||a.id==site.single.id{a.atomic_number=8;}
            if a.id==site.single.id{a.implicit_hydrogens=1;}
        }
    }
    let Some(p)=super::plan::plan_organic_graph(&oxide)?.and_then(|p|p.structure) else{return Ok(None);};
    let principal=p.groups().iter().filter(|a|a.role.is_principal()).collect::<Vec<_>>();
    if principal.len()!=sites.len()||!sites.iter().all(|site|principal.iter().any(|a|
        a.role==GroupRole::PrincipalAcid&&matches!(&a.occurrence,FunctionalOccurrence::Carboxyl{carbon,oxo,hydroxy}
        if carbon==site.carbon&&oxo==&site.double.id&&hydroxy==&site.single.id))){return Ok(None);}
    if kind==NameKind::Retained{return Err(unsupported("retained identity of the replacement acid is not established"));}
    if let Some(issue)=p.preferred_parent_issue(){return Err(issue.clone());}
    let suffix=&sites[0].suffix;
    let external=sites.iter().all(|site|!p.numbering().iter().any(|a|&a.atom==site.carbon));
    let root=if external{
        p.external_acid_operation(&format!("carbo{suffix}"))?
    }else if matches!(p.parent_family(),ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)
        &&sites.iter().all(|site|p.numbering().iter().any(|a|&a.atom==site.carbon)) {
        let parent=p.carbon_parent_hydride_word()?;
        if sites.len()==2 {format!("{parent}bis({suffix})")}
        else if !peroxy&&sites[0].double.atomic_number==sites[0].single.atomic_number{format!("{parent}({suffix})")}
        else{format!("{parent}{suffix}")}
    }else{return Ok(None);};
    let name=format!("{}{root}",p.suffix_operation_prefixes(false)?);
    Ok(Some(NamingResult{name,kind:NameKind::Preferred,language:crate::NamingLanguage::English,
        rule_set:crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions:vec![crate::RuleDecision{
            rule_id:"en.iupac2013.p65.1.5.suffix-letter-locant".into(),source_section:if peroxy{"P-65.1.5.3/P-43.1"}else{"P-65.1.5.1/P-65.1.5.2/P-43.1"}.into(),
            summary:"selected the actual principal acid sites before specifying each hydrogen-bearing chalcogen".into()}],warnings:vec![]}))
}

// P-65.1.5 and P-15.5.2. Decode the suffix before invoking the
// ordinary acid grammar. Never infer atom roles from its SMILES order.
fn neutral_source(name:&str)->Result<Option<(super::acid_replacement::Source,bool)>,NamingFailure>{
    use super::organic_parser::{parse_organic_ast,interpret_suffix_parent_ast,OrganicPrincipalGroupAtoms as G};
    if !name.ends_with("acid")&&!name.ends_with("acid)"){return Ok(None);}
    // P-65.1.5.2 permits a replacement prefix on a retained
    // monocarboxylic basis only. The letter still selects the H site.
    let retained=ELEMENTS[1..].iter().find_map(|(_,_,affix)|{
        let tail=name.strip_prefix(affix)?;
        [("formic ","methane"),("acetic ","ethane"),("benzoic ","benzenecarbo")]
            .iter().find_map(|(basis,root)|tail.strip_prefix(basis).map(|end|format!("{root}{affix}ic {end}")))
    });
    let name=retained.as_deref().unwrap_or(name);
    let mut endings=PEROXY.map(|([d,s,t],word)|(word.to_owned(),d,s,false,Some(t))).to_vec();
    for (d,_,_) in ELEMENTS {
        for (s,_,_) in ELEMENTS {
            if d==8&&s==8{continue;}
            endings.push((acid_suffix(d,s,true),d,s,false,None));
            if d<s{endings.push((acid_suffix(d,s,false),d,s,true,None));}
        }
    }
    endings.sort_by_key(|(word,..)|std::cmp::Reverse(word.len()));
    let plain=name.strip_suffix(')').unwrap_or(name);
    let enclosed=plain.len()!=name.len();
    let Some((stem,mut d,mut s,unspecified,terminal))=endings.iter().find_map(|(end,d,s,u,t)|plain.strip_suffix(end).map(|stem|(stem,*d,*s,*u,*t))) else{
        return Ok(None);
    };
    let (base,count,external)=if enclosed {
        if let Some(parent)=stem.strip_suffix("bis("){(parent,2,false)}
        else if let Some(parent)=stem.strip_suffix('('){(parent,1,false)}
        else{return Ok(None);}
    }else if let Some(parent)=stem.strip_suffix("dicarbo"){(parent,2,true)}
    else if let Some(parent)=stem.strip_suffix("carbo"){(parent,1,true)}
    else{(stem,1,false)};
    if terminal.is_some()&&(count!=1||enclosed){return Ok(None);}
    let reference=if external {
        if count==2 {format!("{base}dicarboxylic acid")}
        else if let Some(pre)=base.strip_suffix("benzene"){format!("{pre}benzoic acid")}
        else{format!("{base}carboxylic acid")}
    }else if count==2 {
        if base=="ethane"{"oxalic acid".into()}else{format!("{base}dioic acid")}
    }else if let Some(prefix)=base.strip_suffix("methane") {format!("{prefix}formic acid")}
    else if let Some(prefix)=base.strip_suffix("ethane"){format!("{prefix}acetic acid")}
    else if let Some(prefix)=base.strip_suffix('e'){format!("{prefix}oic acid")}
    else{return Ok(None);};
    // P-65.1.5.2: a localized carbothioic suffix and a
    // position-free thiocarboxy prefix have independent assignments.
    let mixed=if external&&count==1&&!unspecified&&terminal.is_none()
        &&matches!((d,s),(8,16)|(16,8)) {
        base.strip_suffix("-(thiocarboxy)benzene-1-").and_then(|v|match v {
            "2"=>Some(2),"3"=>Some(3),"4"=>Some(4),_=>None
        })
    }else{None};
    let Some(mut ast)=parse_organic_ast(if mixed.is_some(){"benzoic acid"}else{&reference})? else{return Ok(None);};
    if let Some(locant)=mixed {
        ast.prefixes.push(super::organic_parser::OrganicPrefixAst::ChalcogenCarboxy{
            locant,double:16,single:8,word:"thiocarboxy".into()
        });
    }
    let (mut graph,sites)=interpret_suffix_parent_ast(&ast)?;
    // A systematic ring parent can be general for the private oxygen
    // reference but required after replacement. Localized qualification
    // uses the actual replacement plan in finish().
    let mut qualified=!ast.unqualified_syntax;
    if unspecified {
        // An ordinary acid is the formal basis for the suffix operation.
        // Check its numbering without ranking the arbitrary tautomer.
        let Some(plan)=super::plan::plan_organic_graph(&graph)?.and_then(|p|p.structure) else{
            return Err(unsupported("position-free acid lacks a supported parent"));
        };
        qualified &= plan.render()?.name==reference;
        // A localized competing replacement might outrank one of
        // the possible assignments. The oxygen view cannot prove PIN.
        qualified &= !graph.atoms.iter().filter(|a|a.atomic_number==6).any(|c|{
            crate::chemistry::terminal_chalcogens(&graph,&c.id).is_some_and(|pair|
                pair.double.atomic_number!=8||pair.single.atomic_number!=8)
            ||crate::chemistry::peroxy_chalcogens(&graph,&c.id).is_some()
        });
        qualified &= if external { !enclosed }else{ enclosed==(count==2) };
    }
    let positions=match sites {
        Some(G::Acid{carbon,oxo,hydroxy})=>vec![(carbon,oxo,hydroxy)],
        Some(G::Polyacid{sites})=>sites,
        _=>return Ok(None),
    };
    if positions.len()!=count{return Ok(None);}
    if unspecified&&external&&count==2{std::mem::swap(&mut d,&mut s);}
    for (i,(_,double,single)) in positions.into_iter().enumerate(){
        // For a position-free pair, choose one documented representative.
        // No evidence for this particular tautomer is attributed to the input.
        let (a,b)=if unspecified&&count==2&&!external&&i==0{(s,d)}else{(d,s)};
        for atom in &mut graph.atoms {
            if atom.id==double{atom.atomic_number=a;}
            if atom.id==single{atom.atomic_number=b;if terminal.is_some(){atom.implicit_hydrogens=0;}}
        }
        if let Some(z)=terminal {
            let id=super::acid_replacement::attach(&mut graph,&single,z);
            graph.atoms.iter_mut().find(|a|a.id==id).unwrap().implicit_hydrogens=1;
        }
    }
    Ok(Some((super::acid_replacement::Source{graph,qualified,general:retained.is_some()},unspecified||mixed.is_some())))
}

pub(crate) fn parse_neutral(input:&crate::NameInput,context:crate::NameInterpretationContext,
    evidence:&mut Option<crate::name_analysis::NameEvidence>)->Result<Option<crate::NameParseResult>,NamingFailure>{
    let Some((source,unspecified))=neutral_source(&input.name)? else{return Ok(None);};
    if unspecified {
        if context==crate::NameInterpretationContext::Substituent {
            return Err(unsupported("acid requires molecular context"));
        }
        source.graph.validate().map_err(|message|NamingFailure::InvalidInput{message})?;
        crate::engine::validate_public_graph_semantics(&source.graph)?;
        use super::general::NameDesignation as D;
        let section=if source.general||input.name.contains("(thiocarboxy)"){"P-65.1.5.2"}else{"P-65.1.5.1"};
        let properties=if source.qualified {
            crate::NameProperties::known(&input.name,if source.general{D::GeneralSystematic}else{D::Preferred},Some(false),section)
        }else{crate::NameProperties::unknown(&input.name,"unqualified position-free acid basis")};
        properties.check(input.kind)?;
        *evidence=Some(crate::name_analysis::NameEvidence{migrated:true,supplied:properties.clone(),canonical:properties});
        return Ok(Some(crate::NameParseResult{
            graph:source.graph,canonical_name:input.name.clone(),language:crate::NamingLanguage::English,
            kind:if source.general||!source.qualified{NameKind::Systematic}else{NameKind::Preferred},
            rule_set:crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions:vec![trace(section,"interpreted the stated pair without assigning a unique hydrogen site")],
            warnings:vec!["P-65.1.5: mixed chalcogen position unspecified. The graph represents just one possible assignment.".into()],
        }));
    }
    let section=if source.general{"P-65.1.5.2"}
        else if source.graph.atoms.iter().any(|c|c.atomic_number==6&&crate::chemistry::peroxy_chalcogens(&source.graph,&c.id).is_some()){"P-65.1.5.3"}
        else{"P-65.1.5.1"};
    super::acid_replacement::finish(input,context,evidence,source,section,neutral_acid)
}
