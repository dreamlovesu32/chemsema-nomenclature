//! P-65.6.3.2.3/.3.5: complete ester prefixes, preserving attachment direction.
use super::*;
use super::super::organic_parser::MononuclearSubstituentAst as Unit;

pub(super) fn alkoxycarbonyl_word(child:&SubstituentAttachment)->Result<String,NamingFailure> {
    let oxy=chalcogen_residue::render(8,child)?;
    // P-16.5.2.4/.4: preserve the complete already-modified alkoxy
    // component inside the next carbonyl operation.
    let inner=if oxy.chars().any(|c|c.is_ascii_digit()) {
        let (a,b)=derived_residue_marks(&oxy);format!("{a}{oxy}{b}")
    }else{oxy};
    Ok(format!("{inner}carbonyl"))
}

// P-65.6.3.2.3/P-29: a complete off-parent COOR occurrence includes
// every real alcohol-side atom. Shared/reconnecting carriers are not cut.
pub(crate) fn alkoxycarbonyl(g:&ChemicalGraphV1,carbon:&str,oxo:&str,oxygen:&str,root:&str,allowed:&BTreeSet<String>,depth:usize)
    ->Result<Option<(BTreeSet<String>,SubstituentStructure)>,NamingFailure> {
    if ![carbon,oxo,oxygen,root].iter().all(|id|allowed.contains(*id)) {return Ok(None);}
    let atoms=super::super::rooted_residue::component(g,root,oxygen,allowed);
    if atoms.contains(carbon)||atoms.contains(oxo) {return Ok(None);}
    let Some(child)=super::super::rooted_residue::carbon_child(g,oxygen,root,&atoms,depth+1)? else{return Ok(None);};
    if !matches!(child.structure,SubstituentStructure::Hydrocarbyl {order:FreeValenceOrderV1::Single,..}|SubstituentStructure::Phenyl {..}|SubstituentStructure::CarbonRing {..}) {return Ok(None);}
    alkoxycarbonyl_word(&child)?;
    let mut ids=atoms;ids.extend([carbon.to_owned(),oxo.to_owned(),oxygen.to_owned()]);
    Ok(Some((ids,SubstituentStructure::Alkoxycarbonyl {carbon:carbon.into(),oxo:oxo.into(),oxygen:oxygen.into(),child:Box::new(child)})))
}

// P-42.1/.2 and P-65.2.1: one carbonic acid diester has
// two C-O ester facts at the same carbonyl. Keep both original facts
// for the directional prefix operation, but never count them as two
// carboxylic suffix candidates.
pub(crate) fn carbonate_centers(facts:&[FunctionalOccurrence])->BTreeSet<&str> {
    let mut sites=std::collections::BTreeMap::new();
    for f in facts {
        if let FunctionalOccurrence::Ester {carbon,oxo,oxygen,..}=f {
            sites.entry((carbon,oxo)).or_insert_with(BTreeSet::new).insert(oxygen);
        }
    }
    sites.into_iter().filter_map(|((c,_),ports)|(ports.len()==2).then_some(c.as_str())).collect()
}

pub(crate) enum SourceUnit {
    Alkoxycarbonyl(Unit),
    Alkoxycarbonyloxy(Unit),
    Acyloxy(super::super::functional_acyl::ParsedFunctionalAcyl),
}
pub(crate) struct Token<'a> {pub tail:&'a str,pub count:usize,pub unit:SourceUnit,pub word:String,pub qualified:bool,pub general:bool}

// P-16.5/P-65.6.3.2.3: read a complete source group before ordinary
// acyl/alkyl tokens, which would otherwise stop at an internal yl ending.
pub(crate) fn parse_token(word:&str,unlocanted:bool)->Result<Option<Token<'_>>,NamingFailure> {
    // P-12.4: retain the shared source-byte/nesting budgets before
    // this new token family can bypass the ordinary carbon-prefix scanner.
    if word.len()>4096 {return Err(NamingFailure::ResourceLimit {resource:"ester prefix source bytes".into(),limit:4096,actual:word.len(),rule_area:"P-12/P-65 parser budget".into()});}
    let nesting=word.chars().filter(|c|matches!(c,'('|'['|'{')).count();
    if nesting>16 {return Err(NamingFailure::ResourceLimit {resource:"ester prefix source enclosing units".into(),limit:16,actual:nesting,rule_area:"P-12/P-65 parser budget".into()});}
    for (count,multiplier) in super::super::orthography::source_multipliers(word) {
        let Some(body)=word.strip_prefix(multiplier) else{continue;};
        let (inner,tail,outer)=if let Some((inside,tail,mark))=super::super::orthography::split_source_enclosure(body).map_err(|m|NamingFailure::InvalidInput {message:m})? {
            (inside,tail,Some(mark))
        }else{
            let Some(end)=body.find("carbonyl").map(|i|i+8).or_else(||body.find("oxy").map(|i|i+3)) else{continue;};
            (&body[..end],&body[end..],None)
        };
        if !tail.is_empty()&&!tail.starts_with('-')&&!unlocanted {continue;}
        let enclosure=outer==Some(derived_residue_marks(inner).0);
        let multiplication=super::super::alkane::prefix_multiplier(count,true).as_deref()==Some(multiplier);
        if let Some((unit,qualified,general))=alkoxycarbonyl_source(inner)? {
            return Ok(Some(Token {tail,count,unit:SourceUnit::Alkoxycarbonyl(unit),word:inner.into(),
                qualified:qualified&&multiplication&&(enclosure||outer.is_none()),general:general||outer.is_none()}));
        }
        if let Some(acyl)=inner.strip_suffix("oxy") {
            let (acyl,framed)=if let Some((inside,rest,mark))=super::super::orthography::split_source_enclosure(acyl).map_err(|m|NamingFailure::InvalidInput {message:m})? {
                if !rest.is_empty() {continue;}(inside,Some(mark))
            }else{(acyl,None)};
            // P-65.6.3.2.3/P-16.5: retain the second oxygen as
            // a real attachment. The inner carbonyl takes exactly one
            // rooted alkoxy child, including its own source restrictions.
            if let Some((unit,qualified,general))=alkoxycarbonyl_source(acyl)? {
                return Ok(Some(Token {tail,count,word:inner.into(),unit:SourceUnit::Alkoxycarbonyloxy(unit),
                    qualified:multiplication&&qualified&&framed==Some(derived_residue_marks(acyl).0)&&enclosure,
                    general}));
            }
            let contracted=inner=="acetoxy";
            let acyl=if contracted {"acetyl"}else{acyl};
            let Some(p)=super::super::functional_acyl::parse_functional_acyl_structure(acyl)? else{continue;};
            if p.sites().len()!=1||!p.kinds().iter().all(|k|*k==super::super::functional_acyl::FunctionalAcylKind::Oxo) {continue;}
            let compound=p.reference.compound||acyl.chars().any(|c|c.is_ascii_digit());
            let inner_qualified=framed.is_some()==compound&&framed.is_none_or(|mark|mark==derived_residue_marks(acyl).0);
            return Ok(Some(Token {tail,count,word:inner.into(),qualified:p.source_qualified()&&multiplication&&inner_qualified&&(enclosure||outer.is_none()),
                general:contracted||p.reference.general||outer.is_none(),unit:SourceUnit::Acyloxy(p)}));
        }
    }
    Ok(None)
}

// P-65.6.3.2.3: both direct -COOR and -O-COOR share the
// same inner unit. Enclosures outside that unit belong to its caller.
fn alkoxycarbonyl_source(word:&str)->Result<Option<(Unit,bool,bool)>,NamingFailure> {
    let Some(oxy)=word.strip_suffix("carbonyl") else{return Ok(None);};
    let (oxy,framed)=if let Some((inside,rest,mark))=super::super::orthography::split_source_enclosure(oxy).map_err(|m|NamingFailure::InvalidInput {message:m})? {
        if !rest.is_empty() {return Ok(None);}(inside,Some(mark))
    }else{(oxy,None)};
    // P-63.2.2/P-16: reuse the source alkoxy grammar, including
    // its General retained words. The virtual frame is grammatical
    // context only; actual source frames are checked independently.
    let wrapped={let (a,b)=derived_residue_marks(oxy);format!("{a}{oxy}{b}")};
    let token=if let Some(p)=chalcogen_residue::parse_token(oxy,false)? {Some(p)}else{chalcogen_residue::parse_token(&wrapped,false)?};
    let Some(p)=token else{return Ok(None);};
    if !p.tail.is_empty()||p.atomic_number!=8 {return Ok(None);}
    // P-12.4/P-65.6.3.2.3: one -C(=O)-OR site has one
    // monovalent alkoxy group. Inner di/tri cannot be discarded;
    // outer bis/tris multiplies distinct complete ester prefixes.
    if p.count!=1 {return Err(NamingFailure::InvalidInput {message:"one alkoxycarbonyl site requires exactly one inner alkoxy group".into()});}
    let need_inner=oxy.chars().any(|c|c.is_ascii_digit());
    let inner_qualified=framed.is_some()==need_inner&&framed.is_none_or(|mark|mark==derived_residue_marks(oxy).0);
    Ok(Some((p.unit,p.qualified&&inner_qualified,p.general)))
}
