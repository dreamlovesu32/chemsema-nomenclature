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

pub(crate) fn render(z:u8,child:&SubstituentAttachment)->Result<String,NamingFailure> {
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

// P-68.3.1.1.1.5/P-66.1.1.4.3: O-N is a real prefix
// interface under a senior suffix. Reuse complete amino/amido children;
// do not reclassify the N atom or discard its other acyl arms.
// P-64.3/.5.2: actual acyclic aminooxy pseudoketone site. This
// identifies the interface only; complete child validation/accounting still
// belongs to aminooxy_attachment and the selected original-graph plan.
pub(crate) fn aminooxy_carbonyl_site(g:&ChemicalGraphV1,carbon:&str,oxo:&str)->bool {
    let links=neighbors(g,carbon);
    let mut found=false;
    for (root,kind) in links {
        if root==oxo {if kind!=BondKind::Double{return false;}continue;}
        if kind!=BondKind::Single{return false;}
        let Some(a)=g.atoms.iter().find(|a|a.id==root)else{return false;};
        if a.atomic_number==6{continue;}
        if a.atomic_number!=8{return false;}
        let outward=neighbors(g,root).into_iter().filter(|(id,_)|*id!=carbon).collect::<Vec<_>>();
        let [(n,BondKind::Single)]=outward.as_slice()else{return false;};
        if !g.atoms.iter().any(|a|a.id==*n&&a.atomic_number==7){return false;}
        found=true;
    }
    found
}
// P-64.3.2/P-65.6.3.4.1: a single R-C(=O)-O-N port.
// Formyl and carbonate centres lack the required carbon neighbour.
pub(crate) fn aminooxy_ketone(g:&ChemicalGraphV1,carbon:&str,oxo:&str)->bool {
    let links=neighbors(g,carbon);
    links.len()==3 && links.iter().any(|(id,_)|g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6))
        && aminooxy_carbonyl_site(g,carbon,oxo)
}
fn aminooxy_attachment(g:&ChemicalGraphV1,parent:&str,oxygen:&str,allowed:&BTreeSet<String>)
    ->Result<Option<SubstituentAttachment>,NamingFailure> {
    let Some(o)=g.atoms.iter().find(|a|a.id==oxygen&&a.atomic_number==8&&a.implicit_hydrogens==0&&a.formal_charge==0&&a.isotope.is_none()&&a.radical==crate::graph::RadicalState::None)else{return Ok(None);};
    if !g.stereo.is_empty(){return Ok(None);}
    let links=neighbors(g,&o.id);if links.len()!=2||links.iter().any(|(_,k)|*k!=BondKind::Single)||!links.iter().any(|(id,_)|*id==parent){return Ok(None);}
    let n=links.iter().find_map(|(id,_)|g.atoms.iter().find(|a|a.id==*id&&a.atomic_number==7));let Some(n)=n else{return Ok(None);};
    // P-64.3/.5.2/P-68: a senior suffix may subordinate the
    // actual pseudoketone, but its carbonyl can never disappear.
    if neighbors(g,parent).iter().any(|(id,k)|*k==BondKind::Double&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==8)
        && !aminooxy_ketone(g,parent,id)) && !has_senior_pseudoketone_suffix(g)? {return Ok(None);}
    let ns=neighbors(g,&n.id);if n.formal_charge!=0||n.isotope.is_some()||n.radical!=crate::graph::RadicalState::None||ns.len()+usize::from(n.implicit_hydrogens)!=3||ns.iter().any(|(_,k)|*k!=BondKind::Single){return Ok(None);}
    let Some((children,atoms))=super::super::amine_plan::subordinate_amino_children(g,&n.id,oxygen)?else{return Ok(None);};
    if children.len()>2||children.len()+usize::from(n.implicit_hydrogens)!=2||!atoms.is_subset(allowed)||atoms.contains(parent)||atoms.contains(oxygen){return Ok(None);}
    let child=SubstituentAttachment {parent_atom:oxygen.into(),attachment_atom:n.id.clone(),structure:if children.is_empty(){SubstituentStructure::Amino {nitrogen:n.id.clone()}}else{SubstituentStructure::SubstitutedAmino {nitrogen:n.id.clone(),children}}};
    Ok(Some(SubstituentAttachment {parent_atom:parent.into(),attachment_atom:oxygen.into(),structure:SubstituentStructure::ChalcogenEther {chalcogen:oxygen.into(),root:n.id.clone(),atoms:atoms.into_iter().collect(),atomic_number:8,child:Box::new(child)}}))
}

// P-63.2.2/P-57.4: bind one local bridge occurrence to a mapped root.
// A chemical occurrence may overlap an ester; the principal owner excludes
// its atoms. A carbonyl child or cyclic reconnection cannot become an ether.
pub(crate) fn attachment(g:&ChemicalGraphV1,parent:&str,carrier:&str,allowed:&BTreeSet<String>,depth:usize)
    ->Result<Option<SubstituentAttachment>,NamingFailure> {
    let child=mapped_attachment(g,parent,carrier,allowed,depth)?;
    if let Some(issue)=child.as_ref().and_then(substituent_preferred_issue){return Err(issue);}
    Ok(child)
}

// P-65.6.3.3.4.2/P-100: a junior ester still has a real acyl group
// when its recovered amino-acid parent has no selected overall PIN.
pub(crate) fn mapped_attachment(g:&ChemicalGraphV1,parent:&str,carrier:&str,allowed:&BTreeSet<String>,depth:usize)
    ->Result<Option<SubstituentAttachment>,NamingFailure> {
    let facts=crate::chemistry::functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let Some(carbons)=facts.iter().find_map(|f|match f {
        FunctionalOccurrence::DivalentChalcogenBridge {chalcogen,carbons} if chalcogen==carrier=>Some(carbons),_=>None,
    }) else {return aminooxy_attachment(g,parent,carrier,allowed);};
    let Some(root)=carbons.iter().find(|c|c.as_str()!=parent).filter(|_|carbons.iter().any(|c|c==parent)) else {return Ok(None);};
    let atom=g.atoms.iter().find(|a|a.id==carrier).unwrap();
    if atom.isotope.is_some() || !g.stereo.is_empty() {return Ok(None);}
    let atoms=super::super::rooted_residue::component(g,root,carrier,allowed);
    if atoms.contains(parent) || atoms.is_empty() {return Ok(None);}
    // P-65.6.3.2.3: O-C(=O)-R is an actual acyloxy operation,
    // not an ether with a fabricated saturated carbon child.
    let acyloxy=atom.atomic_number==8&&facts.iter().any(|f|matches!(f,FunctionalOccurrence::Ester {carbon,oxygen,organyl,..} if carbon==root&&oxygen==carrier&&organyl==parent));
    let child=if acyloxy && ester_prefix::carbonate_centers(&facts).contains(root.as_str()) {
        // P-65.6.3.2.3: avoid treating the other -OR as a formyl
        // substitution. The incoming O fixes which ester arm is external.
        let Some(FunctionalOccurrence::Ester {oxo,oxygen,organyl,..})=facts.iter().find(|f|
            matches!(f,FunctionalOccurrence::Ester {carbon,oxygen,..} if carbon==root && oxygen!=carrier)) else{return Ok(None);};
        let Some((ids,structure))=ester_prefix::alkoxycarbonyl(g,root,oxo,oxygen,organyl,&atoms,depth)? else{return Ok(None);};
        if ids!=atoms{return Ok(None);}
        SubstituentAttachment {parent_atom:carrier.into(),attachment_atom:root.into(),structure}
    }else if acyloxy {
        let Some(plan)=super::super::functional_acyl::plan_acyl_substituent_with_status(g,root,&atoms)? else{return Ok(None);};
        SubstituentAttachment {parent_atom:carrier.into(),attachment_atom:root.into(),structure:SubstituentStructure::Acyl {plan:Box::new(plan)}}
    }else{let Some(child)=super::super::rooted_residue::mapped_carbon_child(g,carrier,root,&atoms,depth)? else{return Ok(None);};child};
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
    let mut junctions=Vec::new();
    for fact in facts {
        let FunctionalOccurrence::DivalentChalcogenBridge {chalcogen,carbons}=fact else {continue;};
        if excluded.contains(&chalcogen) {continue;}
        let inner=carbons.iter().filter(|id|mother.contains(*id)).collect::<Vec<_>>();
        if inner.is_empty() {continue;}
        if inner.len()!=1 {return Ok(None);}
        junctions.push((inner[0].clone(),chalcogen));
    }
    // P-68.3.1.1.1.5: the oxygen's other endpoint may be N,
    // so the carbon-carbon ether occurrence alone cannot discover it.
    for o in g.atoms.iter().filter(|a|a.atomic_number==8&&!excluded.contains(&a.id)) {
        let links=neighbors(g,&o.id);
        if links.len()!=2||links.iter().any(|(_,k)|*k!=BondKind::Single)||!links.iter().any(|(id,_)|g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==7)){continue;}
        if let Some((parent,_))=links.iter().find(|(id,_)|mother.contains(*id)){junctions.push(((*parent).into(),o.id.clone()));}
    }
    let mut result=Vec::new();let mut used=BTreeSet::new();
    for (parent,chalcogen) in junctions {
        // P-44/P-46: off-path carriers belong to their complete
        // recursive carbon child, through this same attachment operation.
        if numbered_path.is_some_and(|path|!path.contains(&parent)){continue;}
        let Some(child)=mapped_attachment(g,&parent,&chalcogen,&allowed,0)?else{return Ok(None);};
        let SubstituentStructure::ChalcogenEther {atoms,..}=&child.structure else{unreachable!()};
        if atoms.iter().any(|a|used.contains(a)||mother.contains(a)||excluded.contains(a)){return Ok(None);}
        used.extend(atoms.iter().cloned());used.insert(chalcogen);result.push(child);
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
pub(crate) struct ParsedAminoOxy<'a> {pub tail:&'a str,pub citation_word:&'a str,pub count:usize,pub children:Vec<super::super::amine_parser::AmineNSubstituentAst>,pub qualified:bool,pub general:bool}
// P-68.3.1.1.1.5/P-66.1.1.4.3: concatenate an independently
// interpreted amino/amido free-N operation with the real oxygen carrier.
pub(crate) fn aminooxy_source(text:&str)->Result<Option<ParsedAminoOxy<'_>>,NamingFailure> {
    for (count,term) in super::super::orthography::source_multipliers(text) {
        let Some(body)=text.strip_prefix(term)else{continue;};
        let (unit,tail,outer)=if let Some((unit,tail,mark))=enclosed(body)?{(unit,tail,Some(mark))}
            else if let Some(tail)=body.strip_prefix("aminooxy"){("aminooxy",tail,None)}else{continue;};
        let Some(n_source)=unit.strip_suffix("oxy")else{continue;};
        let (children,syntax,general)=if n_source=="amino"{(vec![],true,false)}
            else if let Some(p)=super::amido_prefix::parse_token(n_source,false)? {if p.count!=1||!p.tail.is_empty(){continue;}(p.children,p.syntax_qualified,p.general_form)}
            else if let Some(p)=super::super::amine_parser::amino_prefix_token(n_source,false)? {if p.count!=1||!p.tail.is_empty(){continue;}(p.children,p.syntax_qualified,p.general_form)}
            else{continue;};
        let expected=if count==1{String::new()}else{super::super::fundamentals::complex_numerical_term(count).map_err(|message|NamingFailure::InvalidInput {message})?};
        let qualified=syntax&&term==expected&&outer==Some(derived_residue_marks(unit).0);
        return Ok(Some(ParsedAminoOxy {tail,citation_word:unit,count,children,qualified,general}));
    }
    Ok(None)
}
// P-16.5: all source carrier units share the balanced group scanner.
fn enclosed(text:&str)->Result<Option<(&str,&str,char)>,NamingFailure> {
    super::super::orthography::split_source_enclosure(text)
        .map_err(|message|NamingFailure::InvalidInput {message})
}

// P-16.5/P-63.2.2.1.1. A numerical start can belong to the
// complete alkyl root (tridecyl) or multiply a shorter one (tri x
// decyl). Only the parent grammar knows the written site count.
// Never consume a multiplier inside a monovalent carbonyl or N child.
pub(crate) fn parse_parent_token(
    word: &str, later_simple: bool, sites: Option<usize>,
) -> Result<Option<ParsedToken<'_>>, NamingFailure> {
    if let Some(token) = parse_token(word,later_simple)? {return Ok(Some(token));}
    let Some((stem,tail)) = word.split_once("yloxy") else {return Ok(None)};
    let mut found = None;
    for (count,term) in super::super::orthography::source_multipliers(stem) {
        if sites.is_some_and(|n|n!=count) {continue;}
        let root = &stem[term.len()..];
        if !super::super::alkane::parse_alkane_root(root).is_some_and(|k| k>4) {continue;}
        let whole = &word[term.len()..stem.len()+5];
        let Some(child) = super::super::organic_parser::parse_carbon_residue_word(
            &whole[..whole.len()-3])? else {continue};
        if found.is_some() {
            return Err(NamingFailure::Ambiguous {
                message:"unframed alkyloxy prefix admits different carbon roots and multiplicities".into(),
            });
        }
        // P-16.5 permits omission of unambiguous enclosing marks
        // in General names only. A basic multiplier never qualifies.
        found=Some(ParsedToken {
            tail,citation_word:whole,count,atomic_number:8,unit:child.unit,
            qualified:count==1 && child.syntax_qualified,general:count==1,
        });
    }
    Ok(found)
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
