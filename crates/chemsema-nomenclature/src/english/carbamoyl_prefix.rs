//! P-66.1.1.4.1.1/P-41: actual carbon-attached subordinate amide operations.
use super::*;
// P-14.5/P-16.3: whole units are in citation order and identical
// units are combined by one multiplier, not merely separately interpretable.
fn n_stream_qualified(words:&[String])->bool {words.windows(2).all(|p|super::super::preferred::compare_iupac_alphanumerical_names(&p[0],&p[1]).is_lt())}
#[derive(Clone)]
pub(crate) struct Site {pub carbon:String,pub oxygen:String,pub nitrogen:String,pub children:Vec<SubstituentAttachment>,pub atoms:BTreeSet<String>}

pub(super) fn word(children:&[SubstituentAttachment])->Result<String,NamingFailure> {
    Ok(format!("{}carbamoyl",MappedNamePlan::ordinary_n_prefix_stem(children)?))
}
// P-65.1.6.2: N-aryl sources use the anilic operation only for
// a directly attached phenyl ring; benzyl has a carbon spacer.
pub(super) fn anilic_attachments(children:&[SubstituentAttachment])->bool {
    children.iter().any(|c|matches!(&c.structure,SubstituentStructure::Phenyl {..})||
        matches!(&c.structure,SubstituentStructure::CarbonRing {aromatic:true,atoms,..} if atoms.len()==6))
}
pub(crate) fn anilic_children(children:&[super::super::amine_parser::AmineNSubstituentAst])->bool {
    use super::super::amine_parser::AmineNSubstituentAst as C;
    children.iter().any(|c|matches!(c,C::Phenyl|C::CarbonRing {aromatic:true,carbons:6,..}))
}
// P-65.1.1.1/P-66.1.1.3.5: retained oxamic acid is a real C2
// functional parent permitting N substitution and ester functionalization.
pub(crate) fn oxamic_parts(p:&MappedNamePlan)->Option<(&[SubstituentAttachment],Option<&str>)> {
    if p.family!=ParentFamily::SaturatedCarbonChain||p.numbering.len()!=2||!p.parent_multiple_bonds().is_empty() {return None;}
    let principals=p.groups.iter().filter(|g|g.role.is_principal()).collect::<Vec<_>>();let [principal]=principals.as_slice() else{return None;};
    if principal.parent_atom!=p.numbering[0].atom {return None;}
    let oxygen=match &principal.occurrence {
        FunctionalOccurrence::Carboxyl {..} if principal.role==GroupRole::PrincipalAcid=>None,
        FunctionalOccurrence::Ester {oxygen,..} if principal.role==GroupRole::PrincipalEster=>Some(oxygen.as_str()),_=>return None,
    };
    let inline=p.substituents.iter().filter(|s|s.parent_atom==p.numbering[1].atom).collect::<Vec<_>>();
    if inline.len()!=2||!inline.iter().any(|s|matches!(s.structure,SubstituentStructure::Oxo {..})) {return None;}
    let children=inline.iter().find_map(|s|match &s.structure {SubstituentStructure::Amino {..}=>Some(&[][..]),SubstituentStructure::SubstitutedAmino {children,..}=>Some(children.as_slice()),_=>None});
    let children=children?;
    if p.substituents.len()!=2+usize::from(oxygen.is_some()){return None;}
    Some((children,oxygen))
}
pub(super) fn oxamic_parent(p:&MappedNamePlan)->Result<Option<NamingResult>,NamingFailure> {
    let Some((children,oxygen))=oxamic_parts(p) else{return Ok(None);};
    // P-65.1.6.2 (V3 p.587): on a free anilic acid, prefer
    // the incorporated anilino + oxo construction even at C2.
    if oxygen.is_none()&&anilic_attachments(children) {
        return Ok(None);
    }
    let units=MappedNamePlan::n_prefix_units(children)?.into_iter().map(|(_,w)|w).collect::<Vec<_>>().join("-");
    let base=format!("{units}oxam{}",if oxygen.is_some(){"ate"}else{"ic acid"});
    let name=if let Some(o)=oxygen {
        let Some(child)=p.substituents.iter().find(|s|s.parent_atom==o) else{return Ok(None);};
        let word=residue_branch_word(child)?;
        let word=if residue_branch_complex(child)||word.chars().any(|c|c.is_ascii_digit()) {enclose_derived_residue(&word)}else{word};
        format!("{word} {base}")
    }else {base};
    let mut trace=decision("P-65.1.1","selected retained oxamic acid on its actual carbonyl/carboxyl skeleton, preserving original N children and acid/ester roles");trace.source_section="P-65.1.1.1".into();
    Ok(Some(NamingResult {name,kind:NameKind::Preferred,language:crate::NamingLanguage::English,rule_set:crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions:vec![trace],warnings:vec![]}))
}
// P-66.1.1.4.1.2/P-65.1.1.1: an acyl operation on this retained
// acid uses oxamoyl, with original N children. Do not strip an acid string.
pub(crate) fn oxamoyl_word(p:&MappedNamePlan)->Result<Option<String>,NamingFailure> {
    let Some((children,None))=oxamic_parts(p) else{return Ok(None);};
    Ok(Some(format!("{}oxamoyl",MappedNamePlan::ordinary_n_prefix_stem(children)?)))
}
// P-66.1.1.4.1.2/.5.1: directly assemble the retained oxamoyl
// acid reference from its real N children; no generated-name admission.
pub(crate) fn parse_oxamoyl_ast(word:&str)->Result<Option<super::super::organic_parser::OrganicNameAst>,NamingFailure> {
    use super::super::organic_parser::*;
    let Some(before)=word.strip_suffix("oxamoyl") else{return Ok(None);};
    let (children,qualified,general)=if before.is_empty(){(vec![],true,false)}else {
        let Some(p)=super::super::amine_parser::group_units(before,2)? else{return Ok(None);};
        (p.nodes,p.syntax_qualified&&n_stream_qualified(&p.citation_words),p.general_form)
    };
    let amino=if children.is_empty(){OrganicPrefixAst::Amino {locant:2}}else{OrganicPrefixAst::SubstitutedAmino {locant:2,children,citation_word:"amino".into()}};
    Ok(Some(OrganicNameAst {carbonyl_spelling:None,source_method:OrganicSourceMethod::Substitutive,family:ParentFamily::SaturatedCarbonChain,carbons:2,parent_multiple_bonds:vec![],principal:OrganicPrincipalAst::Acid,prefixes:vec![amino,OrganicPrefixAst::Oxo {locant:2}],nitrogen_children:vec![],general_form:general,unqualified_syntax:!qualified}))
}
// P-66.1.1.4.5.1: the direct acid-reference AST has the same
// exact C2 amino/oxo operation as oxamic_parts on mapped plans.
pub(crate) fn oxamoyl_ast_children(ast:&super::super::organic_parser::OrganicNameAst)->Option<&[super::super::amine_parser::AmineNSubstituentAst]> {
    use super::super::organic_parser::{OrganicPrincipalAst as P,OrganicPrefixAst as X};
    if ast.family!=ParentFamily::SaturatedCarbonChain||ast.carbons!=2||ast.principal!=P::Acid||!ast.parent_multiple_bonds.is_empty()||!ast.nitrogen_children.is_empty()||ast.prefixes.len()!=2{return None;}
    if ast.prefixes.iter().filter(|p|matches!(p,X::Oxo {locant:2})).count()!=1{return None;}
    ast.prefixes.iter().find_map(|p|match p {X::Amino {locant:2}=>Some(&[][..]),X::SubstitutedAmino {locant:2,children,..}=>Some(children.as_slice()),_=>None})
}
// P-65.1.1.1/P-13: build the real retained C2/O3/N parent, then
// attach typed N/organyl units; no complete compound answers are stored.
pub(crate) fn parse_oxamic_ast(name:&str)->Result<Option<super::super::organic_parser::OrganicNameAst>,NamingFailure> {
    use super::super::organic_parser::*;
    let (n_word,principal,mut qualified,mut general)=if let Some(head)=name.strip_suffix("oxamic acid") {(head,OrganicPrincipalAst::Acid,true,false)}
        else if let Some(head)=name.strip_suffix("oxamate") {
            let Some((organyl,nword))=head.split_once(' ') else{return Ok(None);};
            let Some((tail,count,unit,_,qualified,general))=carbon_branch_token(organyl,false,false)? else{return Ok(None);};
            if count!=1||!tail.is_empty() {return Err(NamingFailure::InvalidInput {message:"one oxamate carrier requires one monovalent organyl".into()});}
            (nword,OrganicPrincipalAst::Ester {organyl:Box::new(unit),double_chalcogen:8,carrier:8},qualified,general)
        }else{return Ok(None);};
    let children=super::super::amine_parser::n_units(n_word)?;
    if !children.tail.is_empty()||!children.carbon_prefixes.is_empty()||children.nodes.len()>2 {return Ok(None);}
    if principal==OrganicPrincipalAst::Acid && anilic_children(&children.nodes) {general=true;}
    qualified &= children.syntax_qualified&&n_stream_qualified(&children.citation_words);general |= children.general_form;
    let amino=if children.nodes.is_empty() {OrganicPrefixAst::Amino {locant:2}}
        else{OrganicPrefixAst::SubstitutedAmino {locant:2,children:children.nodes,citation_word:"amino".into()}};
    Ok(Some(OrganicNameAst {carbonyl_spelling:None,source_method:OrganicSourceMethod::Substitutive,family:ParentFamily::SaturatedCarbonChain,carbons:2,parent_multiple_bonds:vec![],principal,
        prefixes:vec![amino,OrganicPrefixAst::Oxo {locant:2}],nitrogen_children:vec![],general_form:general,unqualified_syntax:!qualified}))
}
// P-66.1.1.4.1.1/P-12.4: only one real amide N on this carbonyl,
// with independent monovalent children. Urea, N-cycle and reconnections have
// separate owners; no fictitious NH2 precursor substitutes for their graphs.
pub(crate) fn sites(g:&ChemicalGraphV1,eligible:&BTreeSet<String>,allowed:&BTreeSet<String>)->Result<Vec<Site>,NamingFailure> {
    let facts=functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let mut result=Vec::new();
    for fact in facts {
        let FunctionalOccurrence::Carbonyl {carbon,oxygen}=fact else{continue;};
        if !eligible.contains(&carbon)||!allowed.contains(&oxygen) {continue;}
        let ns=neighbors(g,&carbon);let nitrogen=ns.iter().filter(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==7)).map(|(id,_)|*id).collect::<Vec<_>>();
        let [nitrogen]=nitrogen.as_slice() else{continue;};
        // P-12.4/P-66: the actual N must belong to this fragment.
        // In particular, do not recurse back through a removed imide N.
        if !allowed.contains(*nitrogen) {continue;}
        // P-12.4/P-46: validate the full cut component before invoking
        // recursive naming. A recursion may not escape its actual fragment.
        let all=g.atoms.iter().map(|a|a.id.clone()).collect::<BTreeSet<_>>();
        let outside=neighbors(g,nitrogen).iter().filter(|(id,_)|*id!=carbon).any(|(root,k)| {
            let full=super::super::rooted_residue::component(g,root,nitrogen,&all);
            *k!=BondKind::Single||full.contains(&carbon)||!full.is_subset(allowed)
        });
        if outside {continue;}
        if ns.iter().any(|(id,_)|*id!=oxygen&&*id!=*nitrogen&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number!=6)) {continue;}
        let Some((children,mut atoms))=super::super::amine_plan::subordinate_amino_children(g,nitrogen,&carbon)? else{continue;};
        if children.len()>2 {continue;}
        atoms.extend([carbon.clone(),oxygen.clone()]);if !atoms.is_subset(allowed) {continue;}word(&children)?;
        result.push(Site {carbon,oxygen,nitrogen:(*nitrogen).into(),children,atoms});
    }
    Ok(result)
}
pub(crate) fn exterior(g:&ChemicalGraphV1,root:&str,allowed:&BTreeSet<String>)->Result<Option<SubstituentStructure>,NamingFailure> {
    let Some(s)=sites(g,&BTreeSet::from([root.into()]),allowed)?.into_iter().find(|s|s.carbon==root&&s.atoms==*allowed) else{return Ok(None);};
    Ok(Some(SubstituentStructure::Carbamoyl {carbon:s.carbon,oxygen:s.oxygen,nitrogen:s.nitrogen,children:s.children}))
}
// P-66.1.1.4.1.1 methods2/3: one exterior terminal carbamoyl may
// replace the last amino/oxo carbon in a General source. Supply possible
// actual extensions; the caller still proves its selected complete map.
pub(crate) fn terminal_extensions(g:&ChemicalGraphV1,written:&[String])->Result<Vec<Vec<String>>,NamingFailure> {
    let Some(last)=written.last() else{return Ok(vec![]);};
    let all=g.atoms.iter().map(|a|a.id.clone()).collect::<BTreeSet<_>>();
    let eligible=neighbors(g,last).into_iter().filter(|(id,k)|*k==BondKind::Single&&!written.iter().any(|a|a==id)&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)).map(|(id,_)|id.to_owned()).collect();
    Ok(sites(g,&eligible,&all)?.into_iter().map(|s|{let mut extended=written.to_vec();extended.push(s.carbon);extended}).collect())
}
// P-66.1.1.4.1.1 method1: represent every on-path amide atom; an
// off-path carbonyl remains available to a complete carbamoyl child instead.
pub(crate) fn incorporate(g:&ChemicalGraphV1,groups:&[GroupAssignment],path:Option<&[String]>,excluded:&mut BTreeSet<String>,substituents:&mut Vec<SubstituentAttachment>)->Result<bool,NamingFailure> {
    let Some(anchor)=groups.first().map(|g|g.parent_atom.clone()) else{return Ok(true);};
    let mut mother=BTreeSet::new();let mut pending=vec![anchor];
    while let Some(id)=pending.pop(){if !mother.insert(id.clone()){continue;}pending.extend(neighbors(g,&id).into_iter().filter(|(n,_)|g.atoms.iter().any(|a|a.id==*n&&a.atomic_number==6)).map(|(n,_)|n.to_owned()));}
    let eligible=mother.iter().filter(|id|path.is_none_or(|p|p.contains(id))
        &&!groups.iter().any(|a|a.role==GroupRole::PrincipalAmide&&a.parent_atom==**id)).cloned().collect();
    let all=g.atoms.iter().map(|a|a.id.clone()).collect();
    for s in sites(g,&eligible,&all)? {
        if !mother.contains(&s.carbon)||path.is_some_and(|p|!p.contains(&s.carbon)) {continue;}
        let hetero=s.atoms.iter().filter(|id|**id!=s.carbon).cloned().collect::<BTreeSet<_>>();
        if !hetero.is_disjoint(excluded)||!hetero.is_disjoint(&mother) {return Ok(false);}
        excluded.extend(hetero);
        substituents.extend(amino_oxo(s));
    }
    Ok(true)
}
// P-66.1.1.4.1.1 method1 is the same actual two-prefix operation
// in a mother chain and a recursively numbered carbon child.
pub(crate) fn amino_oxo(s:Site)->[SubstituentAttachment;2] {
    [SubstituentAttachment {parent_atom:s.carbon.clone(),attachment_atom:s.oxygen.clone(),structure:SubstituentStructure::Oxo {oxygen:s.oxygen}},
     SubstituentAttachment {parent_atom:s.carbon,attachment_atom:s.nitrogen.clone(),structure:if s.children.is_empty() {SubstituentStructure::Amino {nitrogen:s.nitrogen}}else{SubstituentStructure::SubstitutedAmino {nitrogen:s.nitrogen,children:s.children}}}]
}

pub(crate) struct Token<'a> {pub tail:&'a str,pub count:usize,pub children:Vec<super::super::amine_parser::AmineNSubstituentAst>,pub word:String,pub qualified:bool,pub general:bool}
// P-66.1.1.4.1.1/P-16: N-substitution belongs inside the carbamoyl
// unit; its actual capacity is distinct from outer multiplication.
pub(crate) fn parse_token(text:&str,unlocanted:bool)->Result<Option<Token<'_>>,NamingFailure> {
    // P-12.4: preserve the existing shared parser computation boundary.
    if text.len()>4096 {return Err(NamingFailure::ResourceLimit {resource:"amide prefix source bytes".into(),limit:4096,actual:text.len(),rule_area:"P-12/P-66 parser budget".into()});}
    let nesting=text.chars().filter(|c|matches!(c,'('|'['|'{')).count();
    if nesting>16 {return Err(NamingFailure::ResourceLimit {resource:"amide prefix enclosing units".into(),limit:16,actual:nesting,rule_area:"P-12/P-66 parser budget".into()});}
    for (count,term) in super::super::orthography::source_multipliers(text) {
        let Some(body)=text.strip_prefix(term) else{continue;};
        let (inner,tail,outer)=if let Some((word,tail,mark))=super::super::orthography::split_source_enclosure(body).map_err(|message|NamingFailure::InvalidInput {message})? {(word,tail,Some(mark))}
            else {let Some(end)=body.find("carbamoyl").map(|i|i+9).or_else(||body.find("carbonyl").map(|i|i+8)) else{continue;};(&body[..end],&body[end..],None)};
        if !tail.is_empty()&&!tail.starts_with('-')&&!unlocanted {continue;}
        let (before,method3,inner_mark)=if let Some(before)=inner.strip_suffix("carbamoyl") {(before,false,None)}
            else if let Some(amino)=inner.strip_suffix("carbonyl") {
                let (amino,mark)=if let Some((word,rest,mark))=super::super::orthography::split_source_enclosure(amino).map_err(|message|NamingFailure::InvalidInput {message})? {if !rest.is_empty(){continue;}(word,Some(mark))}else{(amino,None)};
                let Some(before)=amino.strip_suffix("amino") else{continue;};(before,true,mark)
            }else{continue;};
        let (children,mut qualified,mut general)=if before.is_empty() {(vec![],true,false)}else{
            let Some(p)=super::super::amine_parser::group_units(before,2)? else{continue;};let syntax=p.syntax_qualified&&n_stream_qualified(&p.citation_words);(p.nodes,syntax,p.general_form)
        };
        if method3 {qualified &= inner_mark.is_some()==!children.is_empty();general=true;}
        let compound=method3||!children.is_empty();
        qualified &= super::super::alkane::prefix_multiplier(count,compound).as_deref()==Some(term)
            && outer.is_none_or(|mark|mark==derived_residue_marks(inner).0)
            && (outer.is_some()==compound || outer.is_none()&&compound);
        general |= compound&&outer.is_none();
        return Ok(Some(Token {tail,count,children,word:inner.into(),qualified,general}));
    }Ok(None)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn printed_mixed_n_group_source_keeps_its_parent_prefix_boundaries() {
        let p=parse_token("[methyl(phenyl)carbamoyl]",false).unwrap().expect("complete source unit");
        assert_eq!(p.children.len(),2);assert!(p.qualified);
        let ast=super::super::super::organic_parser::parse_organic_ast("5-methyl-2-[methyl(phenyl)carbamoyl]benzoic acid").unwrap();
        assert!(ast.is_some(),"compound unit exists, complete source AST missing");
    }
}
