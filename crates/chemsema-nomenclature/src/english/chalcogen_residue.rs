//! P-63.2.2 rooted carrier attachments shared by mapped principal families.
use super::*;

// P-63.2.2.2/P-57.4: retained C1–4 endpoint alkoxy components are fully
// substitutable. Eligibility uses the selected typed parent, not a name table.
fn contracted_stem(child:&SubstituentAttachment)->Option<&'static str> {
    // P-63.2.2.2: phenoxy is fully substitutable; benzyl instead
    // keeps its own preferred prefix in the concatenated benzyloxy form.
    if matches!(child.structure,SubstituentStructure::Phenyl {..}|SubstituentStructure::CarbonRing {aromatic:true,..}) {return Some("phen");}
    if residue_branch_word(child).is_ok_and(|w|w=="benzyl") {return None;}
    let SubstituentStructure::Hydrocarbyl {atoms,parent_multiple_bonds,order,..}=&child.structure else {return None;};
    if *order!=crate::graph::FreeValenceOrderV1::Single || !parent_multiple_bonds.is_empty()
        || atoms.first()!=Some(&child.attachment_atom) {return None;}
    match atoms.len() {1=>Some("meth"),2=>Some("eth"),3=>Some("prop"),4=>Some("but"),_=>None}
}

pub(super) fn render(z:u8,child:&SubstituentAttachment)->Result<String,NamingFailure> {
    let word=residue_branch_word(child)?;
    let suffix=match z {8=>"oxy",16=>"sulfanyl",34=>"selanyl",52=>"tellanyl",_=>return Err(unsupported("chalcogen carrier element"))};
    if z==8 {
        // P-63.2.2.2: tert-butoxy is retained but cannot be substituted.
        // The existing carbon renderer establishes the actual tert-butyl tree.
        if word=="tert-butyl" {return Ok("tert-butoxy".into());}
        if let Some(stem)=contracted_stem(child) {
            let ending=format!("{stem}yl");
            let prefix=word.strip_suffix(&ending).ok_or_else(||unsupported("typed alkoxy morphology unresolved"))?;
            return Ok(format!("{prefix}{stem}oxy"));
        }
    }
    // P-63.2.2.1.1/.1.2/P-16.5.4: derive enclosure from the child,
    // preserving complete nested groups until this final realization.
    let word=if residue_branch_complex(child) {let (a,b)=derived_residue_marks(&word);format!("{a}{word}{b}")}else{word};
    Ok(format!("{word}{suffix}"))
}

// P-63.2.2/P-57.4: bind one local bridge occurrence to a mapped root.
// A chemical occurrence may overlap an ester; the principal owner excludes
// its atoms. A carbonyl child or cyclic reconnection cannot become an ether.
pub(crate) fn attachment(g:&ChemicalGraphV1,parent:&str,carrier:&str,allowed:&BTreeSet<String>,depth:usize)
    ->Result<Option<SubstituentAttachment>,NamingFailure> {
    let facts=crate::chemistry::functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let Some(carbons)=facts.iter().find_map(|f|match f {
        FunctionalOccurrence::DivalentChalcogenBridge {chalcogen,carbons} if chalcogen==carrier=>Some(carbons),_=>None,
    }) else {return Ok(None);};
    let Some(root)=carbons.iter().find(|c|c.as_str()!=parent).filter(|_|carbons.iter().any(|c|c==parent)) else {return Ok(None);};
    let atom=g.atoms.iter().find(|a|a.id==carrier).unwrap();
    if atom.isotope.is_some() || !g.stereo.is_empty() {return Ok(None);}
    let atoms=super::super::rooted_residue::component(g,root,carrier,allowed);
    if atoms.contains(parent) || atoms.is_empty() {return Ok(None);}
    // P-65.6.3.2.3: O-C(=O)-R is an actual acyloxy operation,
    // not an ether with a fabricated saturated carbon child.
    let acyloxy=atom.atomic_number==8&&facts.iter().any(|f|matches!(f,FunctionalOccurrence::Ester {carbon,oxygen,organyl,..} if carbon==root&&oxygen==carrier&&organyl==parent));
    let child=if acyloxy {
        let Some(plan)=super::super::functional_acyl::plan_acyl_substituent(g,root,&atoms)? else{return Ok(None);};
        SubstituentAttachment {parent_atom:carrier.into(),attachment_atom:root.into(),structure:SubstituentStructure::Acyl {plan:Box::new(plan)}}
    }else{let Some(child)=super::super::rooted_residue::carbon_child(g,carrier,root,&atoms,depth)? else{return Ok(None);};child};
    render(atom.atomic_number,&child)?;
    Ok(Some(SubstituentAttachment {parent_atom:parent.into(),attachment_atom:carrier.into(),
        structure:SubstituentStructure::ChalcogenEther {chalcogen:carrier.into(),root:root.clone(),atoms:atoms.into_iter().collect(),atomic_number:atom.atomic_number,child:Box::new(child)}}))
}

pub(super) fn attachments(g:&ChemicalGraphV1,anchor:&str,excluded:&BTreeSet<String>,numbered_path:Option<&[String]>)
    ->Result<Option<Vec<SubstituentAttachment>>,NamingFailure> {
    let mut mother=BTreeSet::new();let mut todo=vec![anchor.to_owned()];
    while let Some(id)=todo.pop() {
        if !mother.insert(id.clone()) {continue;}
        for (next,_) in neighbors(g,&id) {if g.atoms.iter().any(|a|a.id==next&&a.atomic_number==6) {todo.push(next.into());}}
    }
    let allowed=g.atoms.iter().map(|a|a.id.clone()).collect::<BTreeSet<_>>();
    let facts=crate::chemistry::functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let mut result=Vec::new();let mut used=BTreeSet::new();
    for fact in facts {
        let FunctionalOccurrence::DivalentChalcogenBridge {chalcogen,carbons}=fact else {continue;};
        if excluded.contains(&chalcogen) {continue;}
        let inner=carbons.iter().filter(|id|mother.contains(*id)).collect::<Vec<_>>();
        if inner.is_empty() {continue;}
        if inner.len()!=1 {return Ok(None);}
        // P-44/P-46/P-57.4/P-63.2.2: a carrier on an off-path carbon
        // belongs to that recursive carbon child, not the mother's prefix list.
        if numbered_path.is_some_and(|path|!path.contains(inner[0])) {continue;}
        let Some(child)=attachment(g,inner[0],&chalcogen,&allowed,0)? else {return Ok(None);};
        let SubstituentStructure::ChalcogenEther {atoms,..}=&child.structure else {unreachable!()};
        if atoms.iter().any(|a|used.contains(a)||mother.contains(a)||excluded.contains(a)) {return Ok(None);}
        used.extend(atoms.iter().cloned());used.insert(chalcogen);
        result.push(child);
    }
    Ok(Some(result))
}

pub(crate) struct ParsedToken<'a> {
    pub tail:&'a str,
    pub citation_word:&'a str,
    pub count:usize,
    pub atomic_number:u8,
    pub unit:super::super::organic_parser::MononuclearSubstituentAst,
    pub qualified:bool,
    pub general:bool,
}
// P-16.5: all source carrier units share the balanced group scanner.
fn enclosed(text:&str)->Result<Option<(&str,&str,char)>,NamingFailure> {
    super::super::orthography::split_source_enclosure(text)
        .map_err(|message|NamingFailure::InvalidInput {message})
}

// P-63.2.2/P-16.5: source grammar constructs an independent typed child;
// qualification is separate and no forward renderer admits the structure.
pub(crate) fn parse_token(word:&str,later_simple:bool)->Result<Option<ParsedToken<'_>>,NamingFailure> {
    use super::super::organic_parser::{parse_carbon_residue_word,MononuclearSubstituentAst as Unit};
    // P-63.2.2.2/P-16.5.1.3.2: retained simple carrier words have
    // actual carbon children; positional marks do not change that child.
    for n in 1..=20 {
        for (word_part,child_word,general) in [("methoxy","methyl",false),("ethoxy","ethyl",false),("propoxy","propyl",false),("butoxy","butyl",false),("phenoxy","phenyl",false),("tert-butoxy","tert-butyl",false),("isopropoxy","isopropyl",true)] {
            let Some(text)=word.strip_prefix(super::super::alkane::MULTIPLIERS[n]) else {continue;};
            let candidate=if let Some((inner,tail,mark))=enclosed(text)? {
                (inner==word_part).then_some((tail,Some(mark)))
            }else{text.strip_prefix(word_part).map(|tail|(tail,None))};
            if let Some((tail,mark))=candidate {
                let p=parse_carbon_residue_word(child_word)?.unwrap();
                let qualified=p.syntax_qualified && mark.is_some()==later_simple && mark.is_none_or(|c|c=='(');
                return Ok(Some(ParsedToken {tail,citation_word:word_part,count:n,atomic_number:8,unit:p.unit,qualified,general}));
            }
        }
    }
    let mut count=1;let mut body=word;
    for n in 2..=20 {if let Some(tail)=word.strip_prefix(super::super::alkane::COMPLEX_MULTIPLIERS[n]) {count=n;body=tail;break;}}
    let Some((unit,tail,outer))=enclosed(body)? else {return Ok(None);};
    let Some((residue,z))=[("sulfanyl",16),("selanyl",34),("tellanyl",52),("oxy",8)].into_iter()
        .find_map(|(s,z)|unit.strip_suffix(s).map(|r|(r,z))) else {return Ok(None);};
    let (residue,inner)=if let Some((r,t,mark))=enclosed(residue)? {
        if !t.is_empty() {return Ok(None);}(r,Some(mark))
    }else{(residue,None)};
    let mut contracted=false;
    let mut source=residue.to_owned();
    // P-63.2.2.2: interpret modified retained alkoxy as its full C1–4
    // carbon component. This is suffix morphology, not a whole-name fixture.
    if z==8 && inner.is_none() {
        for stem in ["meth","eth","prop","but","phen"] {
            if let Some(prefix)=residue.strip_suffix(stem) {source=format!("{prefix}{stem}yl");contracted=true;break;}
        }
    }
    let Some(p)=parse_carbon_residue_word(&source)? else {return Ok(None);};
    let (eligible,child_complex)=match &p.unit {
        Unit::Hydrocarbyl {carbons,attachment_locant,order,parent_multiple_bonds,prefixes}=> {
            if *order!=crate::graph::FreeValenceOrderV1::Single {return Ok(None);}
            (*carbons<=4&&*attachment_locant==1&&parent_multiple_bonds.is_empty()&&source!="benzyl",
                !matches!(source.as_str(),"tert-butyl"|"benzyl")&&(!prefixes.is_empty()||source.contains('-')||*attachment_locant!=1||!parent_multiple_bonds.is_empty()&&*carbons>2))
        },
        Unit::Phenyl=>(true,false),
        Unit::CarbonRing {aromatic,prefixes,..}=>(*aromatic,!prefixes.is_empty()),
        _=>return Ok(None),
    };
    // P-16.5.4: derived marks follow actual nested source components.
    let expected_inner=derived_residue_marks(residue).0;
    let framing=if contracted {inner.is_none() && eligible}
        else {inner.is_some()==child_complex && inner.is_none_or(|mark|mark==expected_inner)};
    // P-63.2.2.2: a retained alkoxy parent is fully substitutable, so
    // a smaller source component can be General (e.g. 1-methylethoxy).
    // Its nested source syntax still has to qualify independently.
    let source_qualified=if contracted {p.syntax_without_parent_selection}else{p.syntax_qualified};
    let qualified=source_qualified && framing && outer==derived_residue_marks(unit).0;
    // P-58.1/P-63.2.2.2: a valid expanded retained alkoxy form or
    // General child never acquires PIN status from the enclosing mother.
    let general=p.general_form || contracted && !p.syntax_qualified || z==8 && eligible && !contracted;
    Ok(Some(ParsedToken {tail,citation_word:unit,count,atomic_number:z,unit:p.unit,qualified,general}))
}
