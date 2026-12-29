//! P-66.1.1.4.3: one real N-acyl operation shared by senior functional parents.
use super::*;
use super::super::organic_parser::{OrganicNameAst, OrganicPrincipalAst as Principal, OrganicPrincipalGroupAtoms as Binding};
use super::super::amine_parser::{AmineNSubstituentAst as Child, ParsedAminoPrefix};
use crate::graph::*;

// P-65.1.7.2.1/.2.4: the source-bound HOOC-CO- operation has a
// one-carbon suffix reference with one actual carboxy substituent.
pub(crate) fn is_oxalo_acid_ast(ast:&OrganicNameAst)->bool {
    ast.family==ParentFamily::SaturatedCarbonChain&&ast.carbons==1&&ast.principal==Principal::Acid
        &&ast.parent_multiple_bonds.is_empty()&&ast.nitrogen_children.is_empty()
        &&matches!(ast.prefixes.as_slice(),[super::super::organic_parser::OrganicPrefixAst::Carboxy {locant:1}])
}

// P-66.1.1.4.3 method1: select the actual primary amide precursor,
// retain every other N child, then perform the prescribed final e -> o.
// The precursor is private; it never replaces the original molecular graph.
pub(crate) fn word(children:&[SubstituentAttachment])->Result<Option<String>,NamingFailure> {
    let acyls=children.iter().filter_map(|c|match &c.structure {SubstituentStructure::Acyl {plan}=>Some((c,plan)),_=>None}).collect::<Vec<_>>();
    // P-66.1.2: the two acyl children may themselves form a secondary
    // amide-derived prefix. Restore only the severed N-H in a private graph,
    // then reuse the same structural primary-parent selection as whole amides.
    if acyls.len()==2 {
        let nitrogen=&acyls[0].0.parent_atom;
        let mut graph=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms:vec![AtomV1 {id:nitrogen.clone(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:1}],bonds:vec![],components:vec![],stereo:vec![],assumptions:vec![]};
        for (i,(_,acyl)) in acyls.iter().enumerate() {
            if acyl.fragment().atoms.iter().any(|a|graph.atoms.iter().any(|b|a.id==b.id)){return Err(unsupported("N-acyl prefix components reconnect"));}
            graph.atoms.extend(acyl.fragment().atoms.clone());graph.bonds.extend(acyl.fragment().bonds.clone());
            let mut id=format!("amido-N-link-{i}");while graph.bonds.iter().any(|b|b.id==id){id.push('x');}
            graph.bonds.push(BondV1 {id,atoms:[nitrogen.clone(),acyl.carbon().into()],kind:BondKind::Single,dative_direction:None});
        }
        graph.components.push(ComponentV1 {id:"amido-reference".into(),atoms:graph.atoms.iter().map(|a|a.id.clone()).collect(),count:1});
        let Some(plan)=super::super::amide_plan::plan_amido_prefix_reference(&graph,nitrogen)?else{return Err(unsupported("secondary amido parent remains outside the mapped operation"));};
        let name=plan.render()?.name;
        return Ok(Some(format!("{}o",name.strip_suffix('e').ok_or_else(||NamingFailure::Internal {message:"secondary amide lacks terminal e".into()})?)));
    }
    let [(attachment,acyl)]=acyls.as_slice() else {
        if acyls.is_empty(){return Ok(None);}
        return Err(unsupported("multiple N-acyl prefix seniority requires P-66.1.2 comparison"));
    };
    let nitrogen=&attachment.parent_atom;
    // P-65.1.7.2.4 explicitly retains oxaloamino for HOOC-CO-NH-;
    // it does not become a prohibited carboxyformyl-derived prefix.
    // P-66.1.1.4.5.1: a real oxamide-derived monovalent prefix
    // uses oxamoylamino, preserving independent children on both Ns.
    if acyl.is_oxalo()||matches!(super::carbamoyl_prefix::oxamic_parts(acyl.acid_reference_parent()),Some((_,None))) {return Ok(Some(format!("{}amino",MappedNamePlan::ordinary_n_prefix_stem(children)?)));}
    let mut precursor=acyl.fragment().clone();
    if precursor.atoms.iter().any(|a|&a.id==nitrogen) {return Err(unsupported("N-acyl prefix reconnects to its own nitrogen"));}
    precursor.set_free_valence_topology(FreeValenceTopologyV1 {sites:vec![]}).map_err(|message|NamingFailure::InvalidInput {message})?;
    precursor.atoms.push(AtomV1 {id:nitrogen.clone(),atomic_number:7,isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:2});
    precursor.components[0].atoms.push(nitrogen.clone());
    let mut bond_id="amido-reference-bond".to_owned();
    while precursor.bonds.iter().any(|b|b.id==bond_id){bond_id.push('x');}
    precursor.bonds.push(BondV1 {id:bond_id,atoms:[acyl.carbon().into(),nitrogen.clone()],kind:BondKind::Single,dative_direction:None});
    let Some(parent)=super::super::amide_plan::plan_amido_prefix_reference(&precursor,nitrogen)? else {return Err(unsupported("N-acyl prefix has no mapped primary amide operation"));};
    let others=children.iter().filter(|c|!std::ptr::eq(*c,*attachment)).cloned().collect::<Vec<_>>();
    let named=parent.parent().render_amide_with_substituents(nitrogen,&others)?;
    let Some(stem)=named.name.strip_suffix('e') else{return Err(NamingFailure::Internal {message:"mapped primary amide lacks terminal e".into()});};
    Ok(Some(format!("{stem}o")))
}

// P-16.3/.5: the simple amido stem is not a compound amino prefix.
// N modifiers and real acyl-side substitution still require enclosure.
pub(super) fn complex(children:&[SubstituentAttachment])->bool {
    children.len()!=1||children.iter().any(|c|matches!(&c.structure,SubstituentStructure::Acyl {plan} if plan.complex()||plan.is_oxalo()||matches!(super::carbamoyl_prefix::oxamic_parts(plan.acid_reference_parent()),Some((_,None)))))
}

// P-65.1.7/P-66.1.1.4.3: an acid AST specifies the complete
// carbonyl fragment; remove only its exact OH and expose its actual C site.
// P-44/P-45/P-14.4: a written N-acyl parent has its own complete
// structural choice, independent of the enclosing senior functional parent.
pub(crate) fn acyl_source_qualified(ast:&OrganicNameAst)->Result<bool,NamingFailure> {
    Ok(acyl_source_status(ast)?.qualified)
}
#[derive(Clone,Copy,PartialEq,Eq)]
enum AcylPrefixFamily {Ordinary,Oxamoyl}
struct AcylSourceStatus {qualified:bool,family:AcylPrefixFamily}
fn acyl_source_status(ast:&OrganicNameAst)->Result<AcylSourceStatus,NamingFailure> {
    let (graph,binding)=super::super::organic_parser::interpret_suffix_parent_ast(ast)?;
    let sites=match binding {
        Some(Binding::Acid {carbon,..})=>BTreeSet::from([carbon]),
        Some(Binding::Polyacid {sites})=>sites.into_iter().map(|(c,_,_)|c).collect(),
        _=>return Ok(AcylSourceStatus {qualified:false,family:AcylPrefixFamily::Ordinary}),
    };
    // P-65.1.7.1/P-65.1.2.2.3: source acyl qualification compares
    // the exact free-valence parent; remaining carboxy is not a new suffix.
    let plan=super::plan_acyl_reference(&graph,&sites)?.and_then(|p|p.structure);
    Ok(AcylSourceStatus {qualified:plan.as_ref().is_some_and(|p|super::source_parent_plan_qualified(p,&graph,ast.carbons)),family:if plan.as_ref().is_some_and(|p|matches!(super::carbamoyl_prefix::oxamic_parts(p),Some((_,None)))) {AcylPrefixFamily::Oxamoyl}else{AcylPrefixFamily::Ordinary}})
}

pub(crate) fn acyl_graph(ast:&OrganicNameAst)->Result<(ChemicalGraphV1,String),NamingFailure> {
    let (mut graph,binding)=super::super::organic_parser::interpret_suffix_parent_ast(ast)?;
    let (carbon,hydroxy)=match binding {
        Some(Binding::Acid {carbon,hydroxy,..})=>(carbon,hydroxy),
        Some(Binding::Polyacid {sites}) if sites.len()==1=>(sites[0].0.clone(),sites[0].2.clone()),
        _=>return Err(unsupported("N-acyl AST requires one actual carboxylic site")),
    };
    graph.atoms.retain(|a|a.id!=hydroxy);graph.bonds.retain(|b|!b.atoms.contains(&hydroxy));
    graph.components[0].atoms.retain(|a|a!=&hydroxy);
    graph.set_free_valence_topology(FreeValenceTopologyV1 {sites:vec![FreeValenceSiteV1 {atom:carbon.clone(),order:FreeValenceOrderV1::Single}]}).map_err(|message|NamingFailure::InvalidInput {message})?;
    Ok((graph,carbon))
}

// P-66.1.1.4.3/P-13: amido is a grammar operation on a complete
// amide AST, not a stored compound name or a forward-name equality test.
pub(crate) fn parse_token(text:&str,unlocanted:bool)->Result<Option<ParsedAminoPrefix<'_>>,NamingFailure> {
    for (count,term) in super::super::orthography::source_multipliers(text) {
        let Some(body)=text.strip_prefix(term) else{continue;};
        let (inner,tail,outer)=if let Some((word,tail,mark))=super::super::orthography::split_source_enclosure(body).map_err(|message|NamingFailure::InvalidInput {message})? {(word,tail,Some(mark))}
            else {let Some(end)=body.find("amido").map(|i|i+5) else{continue;};
                // P-16.5: an unframed simple amido unit cannot swallow
                // another locanted prefix. Compound amido sources are enclosed.
                if !body[..end].chars().all(|c|c.is_ascii_alphabetic()){continue;}
                (&body[..end],&body[end..],None)};
        if !tail.is_empty()&&!tail.starts_with('-')&&!unlocanted {continue;}
        let Some(stem)=inner.strip_suffix('o').filter(|s|s.ends_with("amid")) else{continue;};
        let Some(mut ast)=super::super::organic_parser::parse_organic_ast(&format!("{stem}e"))? else{continue;};
        // P-66.1.2/P-44/P-14.4: source qualification includes the
        // whole written amide precursor and its N-acyl competition, not only
        // the carbon path obtained after removing N children.
        let source_qualified=if ast.nitrogen_children.len()<=1 {
            // P-29/P-66.1.1.4.3: certify the actual N-free-valence
            // amido operation and its complete N-child map. A higher acid
            // in that child does not make the local prefix a whole-molecule
            // amide PIN; the enclosing original graph decides its suffix.
            let (reference,binding)=super::super::organic_parser::interpret_suffix_parent_ast(&ast)?;
            if let Some(Binding::Amide {sites})=binding.filter(|g|matches!(g,Binding::Amide {sites} if sites.len()==1)) {
                super::super::amide_plan::plan_amido_prefix_reference(&reference,&sites[0].2)?.is_some_and(|p|p.source_numbering_qualified(ast.carbons,&sites))
            }else{false}
        }else{false};
        let mut children=std::mem::take(&mut ast.nitrogen_children);
        if children.len()>1 {return Err(NamingFailure::InvalidInput {message:"amido prefix N has only one additional monovalent child".into()});}
        ast.principal=match &ast.principal {
            Principal::Amide {count:1}=>Principal::Acid,
            Principal::ExternalAmide {locants} if locants.len()==1=>Principal::Polyacid {locants:locants.clone(),external:true},
            _=>continue,
        };
        if ast.family==ParentFamily::BenzamideParent {ast.family=ParentFamily::BenzoicParent;}
        let complex=!children.is_empty()||!ast.prefixes.is_empty()||!ast.parent_multiple_bonds.is_empty();
        let expected=if count==1 {String::new()}else if complex {super::super::fundamentals::complex_numerical_term(count).map_err(|message|NamingFailure::InvalidInput {message})?}else {super::super::fundamentals::basic_numerical_term(count).map_err(|message|NamingFailure::InvalidInput {message})?};
        let acyl_status=acyl_source_status(&ast)?;
        let qualified=source_qualified&&!ast.unqualified_syntax&&acyl_status.qualified&&term==expected&&outer.is_some()==complex
            &&outer.is_none_or(|mark|mark==super::super::plan::derived_residue_marks(inner).0);
        // P-66.1.1.4.5.1: amino(oxo)acetamido remains a General
        // alternative; its source cannot inherit oxamoylamino preference.
        let general=ast.general_form||acyl_status.family==AcylPrefixFamily::Oxamoyl;
        children.insert(0,Child::Acyl {acid:Box::new(ast)});
        return Ok(Some(ParsedAminoPrefix {tail,count,children,citation_word:inner.into(),syntax_qualified:qualified,general_form:general}));
    }
    Ok(None)
}

// P-103.1.1.1 Table10.4/P-103.2: recognize a complete ordinary
// amino-acid parent, not an arbitrary amino-acid fragment of a larger parent.
fn amino_parent_parts(p:&MappedNamePlan,parent:RetainedAminoParent)->Option<(&[SubstituentAttachment],Option<&str>)> {
    let (carbons,position)=parent.skeleton();
    if p.family!=ParentFamily::SaturatedCarbonChain||p.numbering.len()!=carbons||!p.parent_multiple_bonds().is_empty(){return None;}
    let principals=p.groups.iter().filter(|g|g.role.is_principal()).collect::<Vec<_>>();
    let [principal]=principals.as_slice() else{return None;};
    if principal.parent_atom!=p.numbering[0].atom{return None;}
    let ester=match (&principal.occurrence,principal.role) {
        (FunctionalOccurrence::Carboxyl {..},GroupRole::PrincipalAcid)=>None,
        (FunctionalOccurrence::Ester {oxygen,..},GroupRole::PrincipalEster)=>Some(oxygen.as_str()),_=>return None,
    };
    let amino=p.substituents.iter().find(|s|s.parent_atom==p.numbering[position-1].atom)?;
    let children=match &amino.structure {SubstituentStructure::Amino {..}=>&[][..],SubstituentStructure::SubstitutedAmino {children,..}=>children.as_slice(),_=>return None};
    // Table 10.4: a free terminal C3–OH distinguishes serine from
    // alanine. The ester oxygen, N children and ethers cannot supply it.
    let serine=parent==RetainedAminoParent::Serine;
    if p.substituents.len()!=1+usize::from(ester.is_some())+usize::from(serine){return None;}
    if serine&&!p.substituents.iter().any(|s|s.parent_atom==p.numbering[2].atom
        &&matches!(&s.structure,SubstituentStructure::Hydroxy {..})){return None;}
    Some((children,ester))
}

// These are complete, H-capped amino-parent references with the original
// N attachment. Do not infer a retained parent from an arbitrary fragment.
pub(super) fn amino_reference_rule(p:&MappedNamePlan,nitrogen:&str)->Option<&'static str> {
    // P-103.1/.2.3 includes C-substituted alpha-amino parents (for
    // example serine), not just the unsubstituted glycine/alanine cores.
    // Bind the actual original N to the complete acyclic acid parent.
    let amino_at=|position|matches!(p.family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)
        &&p.numbering.len()>=position
        &&p.groups.iter().any(|g|g.role==GroupRole::PrincipalAcid&&g.parent_atom==p.numbering[0].atom)
        &&p.substituents.iter().any(|s|s.parent_atom==p.numbering[position-1].atom
            &&matches!(&s.structure,SubstituentStructure::Amino {nitrogen:n}|SubstituentStructure::SubstitutedAmino {nitrogen:n,..} if n==nitrogen));
    if amino_at(2) {
        Some("P-100/P-103.1.1/P-103.2.3")
    }else if amino_at(3) {
        Some("P-100/P-103.1.1.2/P-66.1.1.4.3")
    }else if p.requires_general_amino_parent_result() {
        Some("P-103.1.1 retained amino-parent candidate comparison")
    }else{None}
}

// P-103.1.1 Tables10.4/10.5: identity of an actually recognized
// functional parent, shared by mapping, direct grammar and qualification.
#[derive(Clone,Copy,PartialEq,Eq)]
pub(in crate::english) enum RetainedAminoParent {Glycine,Alanine,BetaAlanine,Serine}
impl RetainedAminoParent {
    fn skeleton(self)->(usize,usize) {match self {Self::Glycine=>(2,2),Self::Alanine|Self::Serine=>(3,2),Self::BetaAlanine=>(3,3)}}
    fn stem(self)->&'static str {match self {Self::Glycine=>"glycin",Self::Alanine=>"alanin",Self::Serine=>"serin",Self::BetaAlanine=>"β-alanin"}}
    pub(in crate::english) fn from_skeleton(carbons:usize,position:usize)->Option<Self> {match (carbons,position) {(2,2)=>Some(Self::Glycine),(3,2)=>Some(Self::Alanine),(3,3)=>Some(Self::BetaAlanine),_=>None}}
}
// P-103.2.5: -ine -> -yl for these unmodified functional parents.
// Cysteinyl and dicarboxylic amino acids have separate rules.
// Match β-alanine before its shorter suffix alanine.
const SIMPLE_AMINO_PARENTS:[RetainedAminoParent;4]=[RetainedAminoParent::BetaAlanine,RetainedAminoParent::Glycine,RetainedAminoParent::Alanine,RetainedAminoParent::Serine];
impl RetainedAminoParent {
    fn acyl(self)->String {format!("{}yl",self.stem().strip_suffix("in").unwrap())}
}
pub(crate) fn retained_acyl_parent(word:&str)->Option<String>{
    let stem=word.strip_suffix("yl")?;
    SIMPLE_AMINO_PARENTS.into_iter().find(|p|p.stem().strip_suffix("in")==Some(stem)).map(|p|format!("{}e",p.stem()))
}
pub(crate) fn retained_acyl_word(p:&MappedNamePlan)->Option<String>{
    let (parent,[],None)=retained_parent_parts(p)? else{return None};
    Some(parent.acyl())
}
fn retained_parent_parts(p:&MappedNamePlan)->Option<(RetainedAminoParent,&[SubstituentAttachment],Option<&str>)> {
    SIMPLE_AMINO_PARENTS.into_iter().find_map(|parent| {
        amino_parent_parts(p,parent).map(|(children,ester)|(parent,children,ester))
    })
}
// P-100/P-103.1.1.1/.2.3/.2.6: preserve existing general spelling
// choices while keeping overall PIN assignment separate from realization.
pub(super) fn small_amino_parent(p:&MappedNamePlan)->Result<Option<NamingResult>,NamingFailure> {
    let Some((parent,children,ester))=retained_parent_parts(p)else{return Ok(None);};
    if parent==RetainedAminoParent::BetaAlanine{return Ok(None);}
    render_retained_amino_parent(p,parent.stem(),children,ester)
}
// P-103.1.1/.2: an explicit retained request uses the same real
// functional parent and N/ester operations across the certified identities.
pub(crate) fn retained_amino_parent(p:&MappedNamePlan)->Result<Option<NamingResult>,NamingFailure> {
    let Some((parent,children,ester))=retained_parent_parts(p)else{return Ok(None);};
    render_retained_amino_parent(p,parent.stem(),children,ester)
}

// P-103.2.3/.6: acid and ester component operations share the same
// actual parent vocabulary, N children and Greek-locant boundary.
fn retained_amino_base_word(stem:&str,children:&[SubstituentAttachment],ester:bool)->Result<String,NamingFailure> {
    let units=MappedNamePlan::n_prefix_units(children)?.into_iter().map(|(_,w)|w).collect::<Vec<_>>().join("-");
    let separator=if stem.starts_with('β')&&!units.is_empty(){"-"}else{""};
    Ok(format!("{units}{separator}{stem}{}",if ester {"ate"}else{"e"}))
}
pub(crate) fn retained_amino_carboxylate(p:&MappedNamePlan)->Result<Option<(String,bool)>,NamingFailure> {
    let Some((parent,children,ester))=retained_parent_parts(p)else{return Ok(None);};
    if ester.is_some(){return Ok(None);}
    Ok(Some((retained_amino_base_word(parent.stem(),children,true)?,!children.is_empty())))
}
// P-103.2.3/.6/P-16.2.4.1: retain every actual N/ester child and
// separate the following Greek locant from the preceding N prefix.
fn render_retained_amino_parent(p:&MappedNamePlan,stem:&str,children:&[SubstituentAttachment],ester:Option<&str>)->Result<Option<NamingResult>,NamingFailure> {
    let base=retained_amino_base_word(stem,children,ester.is_some())?;
    let name=if let Some(oxygen)=ester {
        let Some(child)=p.substituents.iter().find(|s|s.parent_atom==oxygen)else{return Ok(None);};
        let word=residue_branch_word(child)?;
        let word=if residue_branch_complex(child)||word.chars().any(|c|c.is_ascii_digit()){enclose_derived_residue(&word)}else{word};
        format!("{word} {base}")
    }else{base};
    Ok(Some(NamingResult {name,kind:NameKind::Systematic,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions:vec![RuleDecision {rule_id:"en.iupac2013.p-103.small-amino-parent.mapped".into(),source_section:"P-100/P-103.1.1.1/P-103.1.1.2/P-103.2.3/P-103.2.6".into(),summary:"recognized the complete retained amino-acid carboxyl/amino skeleton with every mapped N child and any ester organyl; did not invent a deferred PIN choice".into()}],
        warnings:if explicit_free_amino_pin(p){vec![]}else{vec!["P-100: the frozen 2013 rules defer PIN selection between semisystematic natural-product names and systematic names".into()]}}))
}

// P-100/P-103.1.1/.2.3/.2.6: these complete certified parents
// have verified General constructions and no selected overall edition PIN.
pub(super) fn amino_parent_without_selected_pin(p:&MappedNamePlan)->bool {
    retained_parent_parts(p).is_some()
}
// P-62.2.3 p.514 marks this complete free parent as PIN, independently
// of P-100 and Table 10.5. A capped reference cannot confer that status.
pub(super) fn explicit_free_amino_pin(p:&MappedNamePlan)->bool {
    matches!(retained_parent_parts(p),Some((RetainedAminoParent::BetaAlanine,[],None)))
}
fn source_parent(ast:&OrganicNameAst)->Option<RetainedAminoParent> {
    use super::super::organic_parser::OrganicPrefixAst as Prefix;
    if ast.family!=ParentFamily::SaturatedCarbonChain||!ast.parent_multiple_bonds.is_empty()
        ||!matches!(ast.principal,Principal::Acid|Principal::Ester {double_chalcogen:8,carrier:8,..}) {return None;}
    if ast.carbons==3 && ast.prefixes.len()==2
        &&ast.prefixes.iter().any(|p|matches!(p,Prefix::Hydroxy{locant:3}))
        &&ast.prefixes.iter().any(|p|matches!(p,Prefix::Amino{locant:2}|Prefix::SubstitutedAmino{locant:2,..})){
        return Some(RetainedAminoParent::Serine);
    }
    let position=match ast.prefixes.as_slice() {[Prefix::Amino {locant}|Prefix::SubstitutedAmino {locant,..}]=>*locant,_=>return None};
    RetainedAminoParent::from_skeleton(ast.carbons,position)
}
pub(crate) fn amino_source_without_selected_pin(ast:&OrganicNameAst)->bool {
    source_parent(ast).is_some()&&!free_beta_source(ast)
}
fn free_beta_source(ast:&OrganicNameAst)->bool {
    source_parent(ast)==Some(RetainedAminoParent::BetaAlanine)
        &&matches!(ast.principal,Principal::Acid)
        &&matches!(ast.prefixes.as_slice(),[super::super::organic_parser::OrganicPrefixAst::Amino{locant:3}])
}
// P-100/P-12: source identity belongs to its actual grammar rather
// than a generated-name comparison or a suffix-only retained-name guess.
pub(crate) fn amino_source_designation(name:&str)->Option<Option<super::super::general::NameDesignation>> {
    use super::super::{organic_parser::OrganicSourceMethod as M,general::NameDesignation as D};
    let p=super::super::organic_parser::parse_organic_name(name).ok()??;
    source_parent(&p.ast)?;
    Some((!p.ast.unqualified_syntax).then_some(if p.ast.source_method==M::RetainedAminoAcid {D::RetainedGeneral}
        else if free_beta_source(&p.ast)&&!p.ast.general_form {D::Preferred}
        else{D::GeneralSystematic}))
}

// P-103/P-13: construct the actual retained parent AST and every N
// attachment directly. This vocabulary stores parents, never compound answers.
pub(crate) fn parse_small_amino_ast(name:&str)->Result<Option<OrganicNameAst>,NamingFailure> {
    use super::super::organic_parser::*;
    if !name.ends_with("ine")&&!name.ends_with("inate"){return Ok(None);}
    for parent in SIMPLE_AMINO_PARENTS {
        let (carbons,position)=parent.skeleton();
        let acid=format!("{}e",parent.stem());
        let ester=format!("{}ate",parent.stem());
        let (n_word,principal,mut qualified,_general)=if let Some(head)=name.strip_suffix(&acid) {(head,Principal::Acid,true,false)}
            else if let Some(head)=name.strip_suffix(&ester) {
                let Some((organyl,nword))=head.split_once(' ')else{return Ok(None);};
                // P-65.6.3.2.1/P-103.2.6: an entire ester organyl is
                // independent of the enclosed detachable-prefix grammar.
                let (unit,q,g)=if let Some(child)=parse_carbon_residue_word(organyl)? {
                    (child.unit,child.syntax_qualified,child.general_form)
                } else {
                    let Some((tail,count,unit,_,q,g))=carbon_branch_token(organyl,false,false)?else{return Ok(None);};
                    if count!=1||!tail.is_empty(){return Err(NamingFailure::InvalidInput {message:"one amino-acid ester requires one monovalent organyl".into()});}
                    (unit,q,g)
                };
                if matches!(&unit,MononuclearSubstituentAst::Hydrocarbyl {order,..} if *order!=FreeValenceOrderV1::Single) {
                    return Err(NamingFailure::InvalidInput {message:"amino-acid ester requires a single attachment".into()});
                }
                (nword,Principal::Ester {organyl:Box::new(unit),double_chalcogen:8,carrier:8},q,g)
            }else{continue;};
        // P-16.2.4.1/P-103.1.1.2: beta is a following locant.
        // Consume its boundary here, leaving internal N punctuation to n_units.
        let n_word=if position==3&&!n_word.is_empty() {
            if let Some(word)=n_word.strip_suffix('-'){word}else{qualified=false;n_word}
        }else{n_word};
        let units=super::super::amine_parser::n_units(n_word)?;
        if !units.tail.is_empty()||!units.carbon_prefixes.is_empty()||units.nodes.len()>2{return Ok(None);}
        qualified &=units.syntax_qualified&&units.citation_words.windows(2).all(|p|super::super::preferred::compare_iupac_alphanumerical_names(&p[0],&p[1]).is_lt());
        let amino=if units.nodes.is_empty(){OrganicPrefixAst::Amino {locant:position}}else{OrganicPrefixAst::SubstitutedAmino {locant:position,children:units.nodes,citation_word:"amino".into()}};
        let mut prefixes=vec![amino];
        if parent==RetainedAminoParent::Serine{prefixes.push(OrganicPrefixAst::Hydroxy{locant:3});}
        return Ok(Some(OrganicNameAst {carbonyl_spelling:None,source_method:OrganicSourceMethod::RetainedAminoAcid,family:ParentFamily::SaturatedCarbonChain,carbons,parent_multiple_bonds:vec![],principal,prefixes,nitrogen_children:vec![],general_form:true,unqualified_syntax:!qualified}));
    }
    Ok(None)
}
