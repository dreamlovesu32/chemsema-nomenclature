//! Direct inverse grammar for the migrated organic domain. Graph construction
//! has no dependency on the graph-to-name renderer or enumerated candidate graphs.
use super::alkane::{alkane_root, parse_alkane_root, COMPLEX_MULTIPLIERS, MULTIPLIERS};
use super::plan::{ParentFamily, plan_organic_graph};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::{NamingFailure, NamingResult};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OrganicPrincipalAst {
    /// P-64.5/.6/P-65.6.3.5: actual ring carbon and terminal double atom.
    CyclicPseudoketone {locants:Vec<usize>,double_chalcogen:u8},
    Ketone {locants:Vec<usize>},
    Aldehyde {locants:Vec<usize>},
    /// P-66.6.1.1.3: CHO carbon lies outside the numbered ring.
    ExternalAldehyde {locants:Vec<usize>},
    /// P-66.1.1.1.1.2/.3: original amide carbon lies outside the hydride.
    ExternalAmide {locants:Vec<usize>},
    /// P-66.5.1.1.2/.3: original nitrile carbon lies outside the hydride.
    ExternalNitrile {locants:Vec<usize>},
    Amide {count:usize},
    Nitrile,
    Dinitrile,
    Hydride,
    Alcohol { locant: usize },
    /// P-63.1.2: every suffix OH has its own written C site.
    Polyol { locants:Vec<usize> },
    Amine { locant: usize },
    Polyamine { locants: Vec<usize> },
    Acid,
    /// P-65.1.2: inline endpoints or counted external carboxyl groups.
    Polyacid {locants:Vec<usize>,external:bool},
    /// P-65.6.3.3.1: actual monovalent alcohol-side child and root,
    /// independently numbered from the acid parent.
    Ester { organyl: Box<MononuclearSubstituentAst>, double_chalcogen:u8, carrier:u8 },
}
impl OrganicPrincipalAst {
    // P-65.1.2.2/P-66.1.1.1/P-66.5.1.1: these AST operations
    // specify external characteristic carbons, not another mother classifier.
    fn external_terminal_role(&self)->Option<super::plan::GroupRole> {
        use super::plan::GroupRole as R;
        match self {Self::Polyacid {external:true,..}=>Some(R::PrincipalAcid),Self::ExternalAmide {..}=>Some(R::PrincipalAmide),Self::ExternalNitrile {..}=>Some(R::PrincipalNitrile),_=>None}
    }
    fn external_locants(&self)->Option<&[usize]> {
        match self {Self::Polyacid {locants,external:true}|Self::ExternalAmide {locants}|Self::ExternalNitrile {locants}|Self::ExternalAldehyde {locants}=>Some(locants),_=>None}
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OrganicPrefixAst {
    Acyl {locant:usize,source:Box<super::functional_acyl::ParsedFunctionalAcyl>,citation_word:String},
    /// P-65.6.3.2.3: these source operations bind opposite ends of an
    /// ester and must never be interchanged by string suffix matching.
    Alkoxycarbonyloxy {locant:usize,unit:Box<MononuclearSubstituentAst>,citation_word:String},
    Alkoxycarbonyl {locant:usize,unit:Box<MononuclearSubstituentAst>,citation_word:String},
    Acyloxy {locant:usize,source:Box<super::functional_acyl::ParsedFunctionalAcyl>,citation_word:String},
    /// P-66.1.1.4.1.1: actual exterior C/O/N with independent N units.
    Hydroxyimino {locant:usize},
    Nitro {locant:usize},
    Carbamoyl {locant:usize,children:Vec<super::amine_parser::AmineNSubstituentAst>,citation_word:String},
    /// P-46/P-29: recursive carbon branch with its own actual free-valence site.
    CarbonChild {locant:usize,unit:Box<MononuclearSubstituentAst>,citation_word:String},
    Oxo {locant:usize},
    /// P-65.6.3.3.7.1: localized double-chalcogen prefix below a senior suffix.
    Chalcogenylidene {locant:usize,atomic_number:u8},
    ChalcogenHydride {locant:usize,atomic_number:u8},
    PeroxyArm {locant:usize,proximal:u8},
    PeroxyAcyl {locant:usize,elements:[u8;3],word:String},
    ChalcogenCarboxy {locant:usize,double:u8,single:u8,word:String},
    Cyano {locant:usize},
    ChalcogenEther {locant:usize,atomic_number:u8,unit:Box<MononuclearSubstituentAst>,citation_word:String},
    /// P-68.3.1.1.1.5/P-66: actual C-O-N interface and complete
    /// N children, including the preferred local amido source operation.
    AminoOxy {locant:usize,children:Vec<super::amine_parser::AmineNSubstituentAst>,citation_word:String},
    Carboxy {
        locant: usize,
    },
    Halogen {
        locant: usize,
        atomic_number: u8,
    },
    HalogenChalcogen {
        locant: usize,
        atomic_number: u8,
        ligands: Vec<u8>,
    },
    Hydroxy {
        locant: usize,
    },
    Amino {
        locant: usize,
    },
    SubstitutedAmino {
        locant: usize,
        children: Vec<super::amine_parser::AmineNSubstituentAst>,
        citation_word: String,
    },
    Alkoxy {
        locant: usize,
        carbons: usize,
    },
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum CarbonPrefixKind { Simple, Cyano, Oxo, Hydroxyimino, Nitro }

// P-14.3.3/.4/P-62: an omitted locant is a semantic constraint, not
// permission to allocate a prefix before later N attachments are known.
struct ParsedCarbonPrefixUnit {
    kind: CarbonPrefixKind,
    locants: Option<Vec<usize>>,
    count: usize,
    atomic_number: u8,
    alkoxy_carbons: Option<usize>,
    oxo_ligands: Option<Vec<u8>>,
    amino_children: Option<(Vec<super::amine_parser::AmineNSubstituentAst>, String)>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OrganicSourceMethod {
    Substitutive,
    /// P-103.2: source-bound retained functional parent, General use;
    /// its N derivatives need not select the systematic planner's parent.
    RetainedAminoAcid,
    /// P-63.1.2 method2: organyl + alcohol, General nomenclature.
    AlcoholFunctionalClass,
    /// P-62.2.2.1 methods (2)/(3): all R units are source prefixes.
    NitrogenParentPrefixes,
}
/// P-64.2.1.2/P-66.6.1.2.1: source parent vocabulary has its own
/// retained/general policy, independent of the eventual preferred parent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CarbonylParentSpelling { Systematic, Acetone, Formaldehyde, Acetaldehyde, Benzaldehyde, RetainedBenzeneDialdehyde }
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OrganicNameAst {
    pub carbonyl_spelling: Option<CarbonylParentSpelling>,
    pub source_method: OrganicSourceMethod,
    pub family: ParentFamily,
    pub carbons: usize,
    /// P-31.1.1: lower locant and actual parent-edge order, independent of suffix.
    pub parent_multiple_bonds: Vec<(usize,BondKind)>,
    pub principal: OrganicPrincipalAst,
    pub prefixes: Vec<OrganicPrefixAst>,
    pub nitrogen_children: Vec<super::amine_parser::AmineNSubstituentAst>,
    /// Source-backed general spellings (P-14.3.3/P-65.1.1), independent of parsing success.
    pub general_form: bool,
    /// P-12.4/P-16: interpretable syntax with unproved source qualification.
    /// A general parent cannot override an invalid child multiplier/enclosure.
    pub unqualified_syntax: bool,
}
/// Actual suffix-group atoms recorded during AST interpretation, never
/// guessed later from atom storage or a list of similar functional groups.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OrganicPrincipalGroupAtoms {
    Carbonyl {sites:Vec<(String,String)>},
    /// P-64.3.1/P-65.7.7: ring carbonyl sites have their own parent
    /// roles; they are not the acyclic classical ketone/aldehyde contract.
    CyclicCarbonyl {sites:Vec<(String,String)>},
    Amide {sites:Vec<(String,String,String)>},
    Nitrile {carbon:String,nitrogen:String},
    Dinitrile {sites:Vec<(String,String)>},
    ExternalNitrile {sites:Vec<(String,String)>},
    Alcohol {
        carbon: String,
        oxygen: String,
    },
    Polyol { sites:Vec<(String,String)> },
    Amine {
        carbon: String,
        nitrogen: String,
    },
    Polyamine {
        sites: Vec<(String, String)>,
    },
    Acid {
        carbon: String,
        oxo: String,
        hydroxy: String,
    },
    Polyacid {sites:Vec<(String,String,String)>},
    Ester {
        carbon: String,
        oxo: String,
        oxygen: String,
    },
}

impl OrganicPrincipalGroupAtoms {
    /// P-72.2.2.2: only a unique suffix site determines the departing proton.
    /// The external carboxylic acid grammar also represents a single site.
    pub(super) fn single_anion_oxygen(&self) -> Option<&String> {
        match self {
            Self::Alcohol { oxygen, .. } => Some(oxygen),
            Self::Acid { hydroxy, .. } => Some(hydroxy),
            Self::Polyacid { sites } => match sites.as_slice() {
                [(_, _, hydroxy)] => Some(hydroxy),
                _ => None,
            },
            _ => None,
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParsedOrganicName {
    pub ast: OrganicNameAst,
    pub graph: ChemicalGraphV1,
    pub principal_group: Option<OrganicPrincipalGroupAtoms>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OrganicNameAnalysis {
    pub parsed: ParsedOrganicName,
    pub preferred: Result<NamingResult, NamingFailure>,
    pub input_is_preferred: Option<bool>,
    /// Complete-graph obligation, independent of the written parent family.
    pub source_preference_issue: Option<NamingFailure>,
}

fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "bounded direct P-62/P-63/P-65 inverse grammar".into(),
    }
}

// P-14.3.4.6: all skeletal parent H share carbon2 for these actual suffix
// topologies. Child/carrier hydrogens are not parent numbering positions.
// P-14.3.4.5/P-22: both simple prefixes and complete carbon children
// occupy the hydrogens left by the written ring and its suffix operations.
fn cyclic_hydrogen_count(family: ParentFamily, locants: &[usize], i: usize) -> usize {
    if i == 1 {
        usize::from(matches!(family,ParentFamily::SaturatedNitrogenRing|ParentFamily::MancudeDioneRing {atomic_number:7}))
    } else if locants.contains(&i) {
        0
    } else {
        2
    }
}

fn sole_parent_prefix_position(principal:&OrganicPrincipalAst,carbons:usize,family:ParentFamily)->Option<usize> {
    // P-14.3.4.2(a)/P-16.5.1.3.2: methanol has one skeletal position;
    // an amino suffix instead has independently substitutable N-H sites.
    if carbons==1 && matches!(principal,OrganicPrincipalAst::Ketone {..}|OrganicPrincipalAst::Alcohol {locant:1}|OrganicPrincipalAst::Polyol {..}|OrganicPrincipalAst::Hydride) {return Some(1);}
    // P-14.3.4.6/P-22: in a three-membered chalcogen pseudoketone,
    // only carbon3 bears H. Ring N would also have a substitutable H.
    if family!=ParentFamily::SaturatedNitrogenRing&&carbons==3&&matches!(principal,OrganicPrincipalAst::CyclicPseudoketone {locants,..} if locants.as_slice()==[2]) {return Some(3);}
    // P-14.3.4.3/P-16.5.1.3.2: both actual inline acid endpoints
    // leave carbon2 as the only skeletal substitution position.
    if carbons==3&&matches!(principal,OrganicPrincipalAst::Polyacid {locants,external:false} if locants.as_slice()==[1,3]) {return Some(2);}
    ((carbons==2 && matches!(principal,OrganicPrincipalAst::Nitrile|OrganicPrincipalAst::Acid|OrganicPrincipalAst::Ester {..}|OrganicPrincipalAst::Aldehyde {..}))
        || (carbons==3 && matches!(principal,OrganicPrincipalAst::Dinitrile))).then_some(2)
}

// P-66.5.1.3.1: alpha belongs to the actual CN endpoint, not a literal
// spelling/whole-molecule row. Two-ended nitriles have two alpha positions.
fn alpha_oxo_nitrile(principal:&OrganicPrincipalAst,carbons:usize,prefixes:&[OrganicPrefixAst])->bool {
    prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::Oxo {locant}
        if (*locant==2 && matches!(principal,OrganicPrincipalAst::Nitrile|OrganicPrincipalAst::Dinitrile))
            || (*locant+1==carbons && matches!(principal,OrganicPrincipalAst::Dinitrile))))
}

// P-22/P-52.2.8: typed cyclic children distinguish this migration from
// ordinary acyclic hydrides, whose existing grammar keeps ownership.
fn cyclic_carbon_unit(unit:&MononuclearSubstituentAst)->bool {
    match unit {MononuclearSubstituentAst::Phenyl|MononuclearSubstituentAst::CarbonRing {..}=>true,
        MononuclearSubstituentAst::Hydrocarbyl {prefixes,..}=>prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::CarbonChild {unit,..} if cyclic_carbon_unit(unit))),_=>false}
}
fn hydride_cycle_source_ast(ast:&OrganicNameAst)->bool {
    ast.principal==OrganicPrincipalAst::Hydride&&(matches!(ast.family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)
        ||ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::CarbonChild {unit,..} if cyclic_carbon_unit(unit))))
}
fn carbon_halogen_prefixes(prefixes:&[OrganicPrefixAst])->bool {
    prefixes.iter().all(|p|match p {OrganicPrefixAst::Halogen {..}=>true,OrganicPrefixAst::CarbonChild {unit,..}=>match unit.as_ref() {
        MononuclearSubstituentAst::Phenyl=>true,MononuclearSubstituentAst::CarbonRing {prefixes,..}|MononuclearSubstituentAst::Hydrocarbyl {prefixes,..}=>carbon_halogen_prefixes(prefixes),_=>false},_=>false})
}
// P-46/P-65.6.3.2.3: the same typed ester operation may lie inside
// a complete carbon/ether child; source proof is not limited to top-level words.
fn contains_ester_prefix(prefixes:&[OrganicPrefixAst])->bool {
    prefixes.iter().any(|p|match p {
        OrganicPrefixAst::Alkoxycarbonyloxy {..}|OrganicPrefixAst::Alkoxycarbonyl {..}|OrganicPrefixAst::Acyloxy {..}=>true,
        OrganicPrefixAst::CarbonChild {unit,..}|OrganicPrefixAst::ChalcogenEther {unit,..}=>match unit.as_ref() {
            MononuclearSubstituentAst::Hydrocarbyl {prefixes,..}|MononuclearSubstituentAst::CarbonRing {prefixes,..}=>contains_ester_prefix(prefixes),_=>false,
        },_=>false,
    })
}
// P-66.1.1.4.1.1: methods1/2/3 share actual amide chemistry;
// detect the AST operation, including an incorporated amino+oxo C site.
fn contains_amide_prefix(prefixes:&[OrganicPrefixAst])->bool {
    prefixes.iter().any(|p|match p {
        OrganicPrefixAst::SubstitutedAmino {children,..}|OrganicPrefixAst::AminoOxy {children,..}=>children.iter().any(|c|matches!(c,super::amine_parser::AmineNSubstituentAst::Acyl {..})),
        OrganicPrefixAst::Carbamoyl {..}=>true,
        OrganicPrefixAst::Oxo {locant}=>prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::Amino {locant:l}|OrganicPrefixAst::SubstitutedAmino {locant:l,..} if l==locant)),
        OrganicPrefixAst::CarbonChild {unit,..}|OrganicPrefixAst::ChalcogenEther {unit,..}|OrganicPrefixAst::Alkoxycarbonyloxy {unit,..}|OrganicPrefixAst::Alkoxycarbonyl {unit,..}=>match unit.as_ref() {
            MononuclearSubstituentAst::Hydrocarbyl {prefixes,..}|MononuclearSubstituentAst::CarbonRing {prefixes,..}=>contains_amide_prefix(prefixes),_=>false,
        },_=>false,
    })
}

/// P-63.1.2/P-65.1.1/P-65.6.3.2: recognize parent/suffix tokens, interpret
/// locants and prefixes, and construct connectivity without naming that graph.
pub fn parse_organic_name(name: &str) -> Result<Option<ParsedOrganicName>, NamingFailure> {
    let Some(ast) = parse_organic_ast(name)? else {
        return Ok(None);
    };
    // P-65.1.2.2.3/P-12.4: a neutral carboxy prefix is interpreted
    // directly; the actual principal-group/parent proof below qualifies it.
    if ast.principal==OrganicPrincipalAst::Hydride&&(ast.family==ParentFamily::UnsaturatedCarbonChain||ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::CarbonChild {..})))&&!hydride_cycle_source_ast(&ast) {return Ok(None);}
    if hydride_cycle_source_ast(&ast)&&!carbon_halogen_prefixes(&ast.prefixes) {return Ok(None);}
    interpret_parsed_organic_ast(ast)
}
// P-72.7/P-73.7/P-74.1.1: the actual ionic suffix sites, added by the
// caller's typed AST, determine numbering. A neutral hydride's halo-only
// numbering cannot reject that private reference before the sites exist.
pub(crate) fn parse_carbon_ion_parent(
    name: &str,
    sites: &[usize],
) -> Result<Option<ParsedOrganicName>, NamingFailure> {
    parse_carbon_operation_parent(name, sites, false)
}
// P-29.2/P-71.6/P-74.1.1: interpret the same typed hydride AST without
// prematurely applying neutral numbering before its suffix sites are bound.
pub(crate) fn parse_carbon_operation_parent(
    name: &str,
    sites: &[usize],
    allow_hydroxy:bool,
) -> Result<Option<ParsedOrganicName>, NamingFailure> {
    let Some(ast) = parse_organic_ast_with_suffix_sites(name, Some(sites), 0, OrganicParentContext::Neutral)? else {
        return Ok(None);
    };
    if ast.family != ParentFamily::SaturatedCarbonChain
        || ast.principal != OrganicPrincipalAst::Hydride
        || ast
            .prefixes
            .iter()
            .any(|p| !matches!(p, OrganicPrefixAst::Halogen { .. })
                && !(allow_hydroxy && matches!(p,OrganicPrefixAst::Hydroxy {..})))
    {
        return Ok(None);
    }
    let (graph, principal_group) =
        interpret_organic_ast_with_group(&ast, OrganicNumberingDomain::SuffixOperationParent)?;
    Ok(Some(ParsedOrganicName {
        ast,
        graph,
        principal_group,
    }))
}
pub(crate) fn parse_organic_name_for_ionic_anion(
    name: &str,
) -> Result<Option<ParsedOrganicName>, NamingFailure> {
    if let Some(ast)=super::plan::carbamoyl_prefix::parse_oxamic_ast(name)? {return interpret_mapped_organic_ast_in_context(ast,OrganicParentContext::OxygenAnion).map(Some);}
    let Some(ast) = parse_organic_ast_with_suffix_sites(name,None,0,OrganicParentContext::OxygenAnion)? else {
        return Ok(None);
    };
    // P-72.2.2.2.1/.2/P-63.8.3: the neutral graph is a structural
    // reference for the mapped anion operation, not a complete neutral PIN.
    interpret_mapped_organic_ast_in_context(ast, OrganicParentContext::OxygenAnion).map(Some)
}
fn interpret_parsed_organic_ast(
    ast: OrganicNameAst,
) -> Result<Option<ParsedOrganicName>, NamingFailure> {
    interpret_mapped_organic_ast(ast).map(Some)
}
// P-65.6.2.3.1: structural reference assembly is not a claim that this
// formal neutral reference is a selected complete neutral-compound name.
pub(crate) fn interpret_mapped_organic_ast(
    ast: OrganicNameAst,
) -> Result<ParsedOrganicName, NamingFailure> {
    interpret_mapped_organic_ast_in_context(ast, OrganicParentContext::Neutral)
}
// P-65.6.2.3.1/P-72.2.2.2.2: direct hydrogen-salt AST references
// use the designated anionic suffix even before the explicit charge is added.
// Neutral diacid PIN selection cannot disqualify this General salt source.
pub(crate) fn interpret_mapped_organic_ast_for_ionic_anion(ast:OrganicNameAst)->Result<ParsedOrganicName,NamingFailure> {
    interpret_mapped_organic_ast_in_context(ast,OrganicParentContext::OxygenAnion)
}
// P-12.4/P-72.2.2.2: source construction and parent eligibility use the
// enclosing operation. Syntax/child qualification remains on the original AST.
#[derive(Clone, Copy)]
enum OrganicParentContext { Neutral, OxygenAnion, MultiplicativeParent }
impl OrganicParentContext {fn is_neutral(self)->bool {!matches!(self,Self::OxygenAnion)}}
fn interpret_mapped_organic_ast_in_context(
    mut ast: OrganicNameAst,
    context: OrganicParentContext,
) -> Result<ParsedOrganicName, NamingFailure> {
    // P-12.4/P-14.4: carbonyl/phenol site locants determine connectivity even
    // when their numbering is nonpreferred; preserve that real graph.
    let carbonyl=matches!(ast.principal,OrganicPrincipalAst::Ketone {..}|OrganicPrincipalAst::Aldehyde {..}|OrganicPrincipalAst::ExternalAldehyde {..});
    let hydroxy=matches!(ast.principal,OrganicPrincipalAst::Alcohol {..}|OrganicPrincipalAst::Polyol {..});
    let ester_prefix=contains_ester_prefix(&ast.prefixes);
    let amide_prefix=contains_amide_prefix(&ast.prefixes);
    let terminal=ast.principal.external_terminal_role().is_some()
        ||matches!(ast.family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) && matches!(ast.principal,OrganicPrincipalAst::Ester {..})
        ||matches!(ast.principal,OrganicPrincipalAst::Amide {..})&&!ast.nitrogen_children.is_empty()
        ||ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::Carboxy {..}|OrganicPrefixAst::PeroxyAcyl {..}|OrganicPrefixAst::ChalcogenCarboxy {..}))
        ||matches!(ast.principal,OrganicPrincipalAst::Ester {..})&&ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::Alkoxycarbonyloxy {..}))
        ||ester_prefix&&matches!(ast.principal,OrganicPrincipalAst::Acid|OrganicPrincipalAst::Polyacid {..}|OrganicPrincipalAst::Amide {..}|OrganicPrincipalAst::Nitrile|OrganicPrincipalAst::Dinitrile);
    let terminal=terminal||amide_prefix&&matches!(ast.principal,OrganicPrincipalAst::Acid|OrganicPrincipalAst::Polyacid {..}|OrganicPrincipalAst::Ester {..});
    let mapped_numbering=carbonyl||hydroxy||terminal||ester_prefix||amide_prefix||matches!(ast.principal,OrganicPrincipalAst::Amine {..}|OrganicPrincipalAst::Polyamine {..})||matches!(ast.family,ParentFamily::PhenolParent|ParentFamily::BenzoicParent)||hydride_cycle_source_ast(&ast);
    let (graph, principal_group) = interpret_organic_ast_with_group(&ast,
        if mapped_numbering {OrganicNumberingDomain::SuffixOperationParent}else{OrganicNumberingDomain::CompleteParent})?;
    // P-14.3.4.5: in the unlocanted unique C3 full-OH construction,
    // inferred assembly positions are not written locant claims. Its actual
    // parent set/OH ownership is checked below; invalid writing flags remain.
    let unlocanted_intrinsic_full_oh=hydroxy&&ast.carbons==3&&ast.family==ParentFamily::UnsaturatedCarbonChain
        &&ast.parent_multiple_bonds.len()==1&&ast.prefixes.is_empty()
        &&graph.atoms.iter().filter(|a|a.atomic_number==6).all(|a|a.implicit_hydrogens==0);
    let indexed_polyamine=matches!(ast.principal,OrganicPrincipalAst::Polyamine {..})&&!ast.nitrogen_children.is_empty();
    let amide_n_source=matches!(ast.principal,OrganicPrincipalAst::Amide {..}|OrganicPrincipalAst::ExternalAmide {..})&&!ast.nitrogen_children.is_empty();
    if mapped_numbering&&!unlocanted_intrinsic_full_oh&&!amide_n_source&&!indexed_polyamine {ast.unqualified_syntax |= validate_organic_numbering(&ast).is_err();}
    // P-44/P-45/P-12: construct first, then assess the written parent
    // mapping. An unproved/inferior source choice never destroys the graph.
    if !indexed_polyamine && ast.source_method==OrganicSourceMethod::Substitutive && ast.carbonyl_spelling!=Some(CarbonylParentSpelling::Acetone) && (ast.principal!=OrganicPrincipalAst::Hydride||hydride_cycle_source_ast(&ast)) && (hydroxy||terminal||ester_prefix||amide_prefix||hydride_cycle_source_ast(&ast)||ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::CarbonChild {..}|OrganicPrefixAst::Acyl {..}))) {
        // P-72.2.2.2/P-77.2.2: force only the actual suffix-mapped O;
        // another neutral OH cannot preselect this ionic source parent.
        let mut general_parent_alternative=false;
        let parent_qualified=match context {
            OrganicParentContext::Neutral|OrganicParentContext::MultiplicativeParent if hydroxy=>{
                // P-59.2.1.3: a valid single-chain construction remains
                // General when P-51.3 selects several equal chains.
                hydroxy_parent_map_qualified(&graph,&principal_group,&ast,&mut general_parent_alternative)
            },
            OrganicParentContext::Neutral|OrganicParentContext::MultiplicativeParent if terminal=>match terminal_parent_map_qualification(&graph,&principal_group,&ast) {
                ParentMapQualification::Preferred=>true,
                ParentMapQualification::GeneralAlternative=>{general_parent_alternative=true;false},
                ParentMapQualification::Unqualified=>false,
            },
            // P-41/P-65.6.3.2.3: a lower ketone/amine suffix cannot
            // borrow PIN merely because its ester prefix parsed correctly.
            // The full multi-acid ester operation has its own later proof.
            OrganicParentContext::Neutral|OrganicParentContext::MultiplicativeParent if ester_prefix||amide_prefix=>false,
            OrganicParentContext::Neutral|OrganicParentContext::MultiplicativeParent=>super::plan::source_parent_path_qualified(&graph,ast.carbons),
            OrganicParentContext::OxygenAnion=>principal_group.as_ref()
                .and_then(OrganicPrincipalGroupAtoms::single_anion_oxygen)
                .is_some_and(|oxygen|super::plan::source_parent_path_qualified_for_ionic_site(&graph,ast.carbons,oxygen)),
        };
        if !parent_qualified&&context.is_neutral()
            &&(general_parent_alternative||matches!(ast.family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)
            &&general_chain_alternative_qualified(&graph,&ast,&principal_group)) {
            // P-52.2.8: eligible alternative chain is General, not PIN.
            ast.general_form=true;
        }else {ast.unqualified_syntax |= !parent_qualified;}
    }
    // P-66.6.3: interpretation preserves an external H-C(=Ch)
    // but a lower functional suffix has no source qualification.
    if super::plan::has_chalcogen_aldehyde(&graph)&&matches!(ast.principal,
        OrganicPrincipalAst::Alcohol {..}|OrganicPrincipalAst::Polyol {..}|OrganicPrincipalAst::Ketone {..}|
        OrganicPrincipalAst::Amine {..}|OrganicPrincipalAst::Polyamine {..}) {ast.unqualified_syntax=true;}
    // P-103.2.2/.3: retained functional-parent permission changes the
    // parent-choice method, never the complete input's P-41 senior class.
    if ast.source_method==OrganicSourceMethod::RetainedAminoAcid {
        let expected=match ast.principal {OrganicPrincipalAst::Acid=>Some("acids"),OrganicPrincipalAst::Ester {..}=>Some("esters"),_=>None};
        let facts=crate::chemistry::functional_occurrences(&graph).map_err(|message|NamingFailure::InvalidInput {message})?;
        ast.unqualified_syntax |= expected.is_none()||super::plan::principal_functional_class(&graph,&facts)!=expected;
    }
    // P-22.1.3/P-53: a systematic expansion of an unmodified
    // retained PIN parent is still a real General source, not that PIN.
    if hydride_cycle_source_ast(&ast)&&carbon_halogen_prefixes(&ast.prefixes)
        &&super::retained_hydrocarbons::retained_hydrocarbon_name(&graph).ok().flatten().is_some_and(|p|p.preferred()) {ast.general_form=true;}
    // P-63.1 introduction/P-63.1.2 method2: this source method is
    // restricted to a simple aliphatic organyl and one actual OH. A compound
    // residue cannot acquire permission just because its syntax was parsed.
    if ast.source_method==OrganicSourceMethod::AlcoholFunctionalClass {
        ast.unqualified_syntax |= graph.atoms.iter().filter(|a|a.atomic_number==8).count()!=1
            ||graph.atoms.iter().any(|a|!matches!(a.atomic_number,6|8))
            ||graph.bonds.iter().any(|b|!matches!(b.kind,BondKind::Single|BondKind::Double|BondKind::Triple));
    }
    Ok(ParsedOrganicName {
        ast,
        graph,
        principal_group,
    })
}

// P-65.1.7.5/P-14.4: a functional-acyl AST supplies its own complete
// prefix set. A neutral oxide reference cannot preselect its numbering.
pub(crate) fn interpret_acyl_projection_ast(ast:OrganicNameAst)->Result<ParsedOrganicName,NamingFailure>{
    let (graph,principal_group)=interpret_organic_ast_with_group(&ast,OrganicNumberingDomain::SuffixOperationParent)?;
    Ok(ParsedOrganicName{ast,graph,principal_group})
}

// P-12.4/P-29.3.2.1: lexical/grammar interpretation is shared; endpoint
// substituent numbering is a separate semantic domain from a complete parent.
// P65.1.1.1/.1.2.2: one source vocabulary drives parsing and
// retained-parent policy; General child prefixes are a separate dimension.
const RETAINED_DIACID_PARENTS:[(&str,usize,bool);4]=[("oxalic acid",2,false),("malonic acid",3,true),("succinic acid",4,true),("glutaric acid",5,true)];
pub(crate) fn retained_diacid_source_parent(word:&str)->Option<&'static str>{RETAINED_DIACID_PARENTS.iter().find_map(|(name,_,_)|word.ends_with(name).then_some(*name))}
#[path="anilide_source.rs"]
mod anilide_source;
// P-15.6.1.1–.3/P-65.1.2.4: one exterior acid at the
// attachment and one unbranched acid side chain. The Greek position
// counts from the side-chain COOH, excluding that carbon. Translate
// these operations into the shared external acid and rooted child AST.
fn conjunctive_oxo_acid(name:&str)->Result<Option<OrganicNameAst>,NamingFailure>{
    let Some(body)=name.strip_suffix("anoic acid").and_then(|s|s.strip_prefix("1-carboxy-")) else{return Ok(None);};
    let Some((head,components))=body.split_once("-oxocyclo") else{return Ok(None);};
    let (hydroxy,greek)=if let Some((h,g))=head.split_once("-hydroxy-") {
        let Some(n)=h.parse::<usize>().ok() else{return Ok(None);};
        (Some((n,h)),g)
    }else{(None,head)};
    let Some(distance)=(1..=12).find(|d|super::general::conjunctive_greek_locant(*d,None).as_deref()==Ok(greek)) else{return Ok(None);};
    let Some((last,side))=components.rsplit_once("ene") else{return Ok(None);};
    let Some(length)=parse_alkane_root(side) else{return Ok(None);};
    if length<3 || distance>=length {return Ok(None);}
    let Some((prefix,family,carbons,bonds,qualified))=hydride_tokens(&format!("cyclo{last}ene"),true) else{return Ok(None);};
    if !prefix.is_empty()||family!=ParentFamily::UnsaturatedCarbonRing{return Ok(None);}
    if hydroxy.is_some_and(|(n,_)|!(1..=carbons).contains(&n)) {return Err(invalid("conjunctive hydroxy position outside ring"));}
    super::plan::check_mapped_atom_budget(carbons+length+6+usize::from(hydroxy.is_some()))?;
    let end=length-1;
    let oxo=length-distance;
    let child=MononuclearSubstituentAst::Hydrocarbyl{carbons:end,attachment_locant:1,
        parent_multiple_bonds:vec![],order:crate::graph::FreeValenceOrderV1::Single,
        prefixes:vec![OrganicPrefixAst::Carboxy{locant:end},OrganicPrefixAst::Oxo{locant:oxo}]};
    let mut prefixes=vec![OrganicPrefixAst::CarbonChild{locant:1,unit:Box::new(child),
        citation_word:format!("{end}-carboxy-{oxo}-oxo{}yl",super::plan::carbon_root(end)?)}];
    if let Some((locant,_))=hydroxy {prefixes.push(OrganicPrefixAst::Hydroxy{locant});}
    Ok(Some(OrganicNameAst{carbonyl_spelling:None,source_method:OrganicSourceMethod::Substitutive,
        family,carbons,parent_multiple_bonds:bonds,principal:OrganicPrincipalAst::Polyacid{locants:vec![1],external:true},
        nitrogen_children:vec![],prefixes,general_form:true,unqualified_syntax:!qualified||hydroxy.is_some_and(|(n,w)|n.to_string()!=w)}))
}
pub(crate) fn parse_organic_ast(name: &str) -> Result<Option<OrganicNameAst>, NamingFailure> {
    if let Some(ast)=conjunctive_oxo_acid(name)? {return Ok(Some(ast));}
    if let Some(stem)=name.strip_suffix("anilide") {
        return anilide_source::parse(stem);
    }
    if let Some(ast)=anilide_source::modified_diacid(name)? {return Ok(Some(ast));}
    // P-65.1.3.4: the General hydroxamic suffix specifies an actual
    // N-OH amide operation. Expand source grammar into the same AST, never
    // ask a graph-to-name generator to admit the supplied name.
    if let Some(stem)=name.strip_suffix("hydroxamic acid") {
        let amide=if let Some(parent)=stem.strip_suffix("carbo") {format!("{parent}carboxamide")}
            else if stem=="propiono" {"propanamide".into()}
            else if let Some(parent)=stem.strip_suffix('o') {format!("{parent}amide")}
            else {return Ok(None);};
        let Some(mut ast)=parse_organic_ast_with_suffix_sites(&amide,None,0,OrganicParentContext::Neutral)? else{return Ok(None);};
        if !matches!(ast.principal,OrganicPrincipalAst::Amide {..}|OrganicPrincipalAst::ExternalAmide {..}) {return Ok(None);}
        // P-65.1.3.4: OH is implied by this functional suffix, not a
        // written N-prefix. Do not invent a prefix stream whose ordering or
        // duplicate-merging checks could reject legitimate N substitution.
        ast.nitrogen_children.push(super::amine_parser::AmineNSubstituentAst::Hydroxy);
        ast.general_form=true;return Ok(Some(ast));
    }
    if let Some(ast)=super::plan::amido_prefix::parse_small_amino_ast(name)? {return Ok(Some(ast));}
    if let Some(ast)=super::plan::carbamoyl_prefix::parse_oxamic_ast(name)? {return Ok(Some(ast));}
    parse_organic_ast_with_suffix_sites(name, None, 0, OrganicParentContext::Neutral)
}
// P-15.3.2.1/P-14.3.4: the real external junction counts as carbon
// substitution for suffix locants; other source General flags remain intact.
pub(crate) fn parse_multiplicative_parent_ast(name:&str)->Result<Option<OrganicNameAst>,NamingFailure> {
    parse_organic_ast_with_suffix_sites(name,None,0,OrganicParentContext::MultiplicativeParent)
}
// P-62.6.1/P-73.1.2.1/P-14.3.4: charged N has one more H slot.
// The source prefix AST must use that context before private NH2 construction.
pub(crate) fn parse_organic_ast_for_aminium(
    name: &str,
) -> Result<Option<OrganicNameAst>, NamingFailure> {
    parse_organic_ast_with_suffix_sites(name, None, 1, OrganicParentContext::Neutral)
}
// P-14.3.4.2/.4/.5: omissions are evaluated on the final suffix-bearing
// structure, not on the private neutral hydride reference.
// P-14.3/P-31.1.1: local hydride-word spelling shared by functional
// suffixes and rooted children; it never constructs a graph or chooses a name.
fn hydride_parent_word_qualified(written:&str,ast:&super::parser::EnglishHydrocarbonNameAst)->bool {
    let (n,cycle)=match ast.parent {super::EnglishHydrocarbonParentAst::Acyclic{carbons}=>(carbons,false),super::EnglishHydrocarbonParentAst::Monocycle{carbons}=>(carbons,true),_=>return false};
    let bonds=ast.double_bonds.iter().map(|l|(l.lower,BondKind::Double)).chain(ast.triple_bonds.iter().map(|l|(l.lower,BondKind::Triple))).collect::<Vec<_>>();
        let numbers=written.split(|c:char|!c.is_ascii_digit()).filter(|t|!t.is_empty()).collect::<Vec<_>>();
    let numeric=numbers.iter().all(|t|t.parse::<usize>().is_ok_and(|n|n>0&&*t==n.to_string()))&&!written.contains('+');
    let ascending=ast.double_bonds.windows(2).all(|w|w[0].lower<w[1].lower)&&ast.triple_bonds.windows(2).all(|w|w[0].lower<w[1].lower);
    // P-14.3.4.4, PDF70: ethen/ethyn has no independent
    // variable bond position, including a locanted attached group.
    let positions=if n==2&&!bonds.is_empty() {numbers.is_empty()}else{numbers.len()==bonds.len()};
    // P-31.1.1.1/.2: check only this lexical hydride unit
    // against its AST morphology (connector a, ene before yne,
    // final-e elision). No graph candidate or complete name is rendered.
    let lexical_parent=alkane_root(n).and_then(|root| {
        if bonds.is_empty() {Some(format!("{}{root}ane",if cycle {"cyclo"}else{""}))}
        else if n==2 {Some(format!("{root}{}e",if bonds[0].1==BondKind::Double {"en"}else{"yn"}))}
        else {let root=if cycle {format!("cyclo{root}")}else{root};super::advanced::unsaturation_ending(&root,&ast.double_bonds.iter().map(|l|l.lower).collect::<Vec<_>>(),&ast.triple_bonds.iter().map(|l|l.lower).collect::<Vec<_>>()).ok()}
    });
    let morphology=lexical_parent.is_some_and(|w|w==written);
    numeric&&ascending&&positions&&morphology
}

// P-21.2.1/P-14.2: decode only numerical stems actually present in
// the supplied lexical units. The short vocabulary retains existing C1-C20
// morphemes; it is not a size bound and no candidate molecule is generated.
fn carbon_root_candidates(text:&str)->Vec<usize> {
    let mut counts=(1..=20).collect::<std::collections::BTreeSet<_>>();
    for word in text.split(|c:char|!c.is_ascii_alphabetic()).filter(|s|!s.is_empty()) {
        for ending in ["","ane","an","anoic","anedioic","anoate","anedioate","anamide","anediamide","anenitrile","anedinitrile","anal","anedial","anone","anol","anamine","yl","ylidene","ylidyne","anyl","anylidene","anylidyne","oxy"] {
            let Some(head)=word.strip_suffix(ending) else{continue;};
            for (offset,_) in head.char_indices() {if let Some(n)=parse_alkane_root(&head[offset..]) {counts.insert(n);}}
        }
    }
    let mut counts=counts.into_iter().collect::<Vec<_>>();
    counts.sort_by_key(|&n|std::cmp::Reverse(alkane_root(n).map_or(0,|r|r.len())));counts
}

// P-14.3.4.5/P-29.2: intrinsic parent capacities minus explicitly
// reserved free-valence/bond sites. New substituent H is not parent H.
fn reserved_parent_hydrogen_positions(n:usize,family:ParentFamily,removed:&[usize])->Option<Vec<usize>> {
    let capacities=(1..=n).map(|i| {
        let h=match family {ParentFamily::BenzeneParent=>1usize,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing=>2,_=>if n==1 {4}else if i==1||i==n {3}else{2}};
        h.checked_sub(removed.iter().filter(|&&r|r==i).count())
    }).collect::<Option<Vec<_>>>()?;
    Some(capacities.into_iter().enumerate().flat_map(|(i,h)|std::iter::repeat_n(i+1,h)).collect())
}

// P-14.2/P-16.7.1(c)/P-62.2.4.1.2/P-64.2.2.1:
// a counted suffix is read from its own term and locants. Its written
// morphology qualifies the source independently of the constructed graph.
struct CountedSuffix<'a> {parent:&'a str,locants:Vec<usize>,count:usize,qualified:bool}
fn suffix_multiplier_count(term:&str)->Option<usize> {
    if term.is_empty(){return Some(1);}
    super::fundamentals::parse_basic_numerical_term(term).ok().or_else(||super::fundamentals::parse_basic_numerical_term(&format!("{term}a")).ok()).filter(|n|*n>=2)
}
fn locanted_counted_suffix<'a>(body:&'a str,suffix:&str)->Result<Option<CountedSuffix<'a>>,NamingFailure> {
    let Some((head,term))=body.strip_suffix(suffix).and_then(|s|s.rsplit_once('-')) else{return Ok(None);};
    let Some(count)=suffix_multiplier_count(term) else{return Ok(None);};
    let Some((parent,numbers))=head.rsplit_once('-') else{return Ok(None);};
    let locants=match numbers.split(',').map(str::parse::<usize>).collect::<Result<Vec<_>,_>>() {
        Ok(values)=>values,
        // P-12.4/P-14.3: this integer-locant grammar cannot claim an
        // unsupported heterocyclic parent with composite/indicated-H locants.
        // Malformed integer sites on a recognized carbon parent still fail.
        Err(_) if carbon_parent_tokens(parent).or_else(||carbon_parent_tokens(&format!("{parent}e"))).is_none()=>return Ok(None),
        Err(_)=>return Err(invalid("counted suffix locant is not an integer")),
    };
    if locants.len()!=count {return Err(invalid("suffix multiplier and locant count disagree"));}
    let term_ok=count==1&&term.is_empty()||count>1&&super::fundamentals::basic_numerical_term(count).is_ok_and(|t|if suffix.starts_with(['a','e','i','o','u']) {t.trim_end_matches('a')==term}else{t==term});
    let qualified=term_ok&&numbers.split(',').zip(&locants).all(|(t,n)|*n>0&&t==n.to_string())&&locants.windows(2).all(|w|w[0]<=w[1]);
    Ok(Some(CountedSuffix{parent,locants,count,qualified}))
}

// P-21/P-22/P-31: shared lexical hydride tokens, without graph construction.
fn carbon_parent_tokens(stem:&str)->Option<(String,ParentFamily,usize,Vec<(usize,BondKind)>,bool)> {
    hydride_tokens(stem,false)
}
fn hydride_tokens(stem:&str,external:bool)->Option<(String,ParentFamily,usize,Vec<(usize,BondKind)>,bool)> {
    for (offset,_) in stem.char_indices() {
        if &stem[offset..]=="benzene" {return Some((stem[..offset].into(),ParentFamily::BenzeneParent,6,vec![],true));}
        let Ok(ast)=super::parser::parse_hydrocarbon_ast(&stem[offset..]) else {continue;};
        if !ast.substituents.is_empty(){continue;}
        let (n,cycle)=match ast.parent {super::EnglishHydrocarbonParentAst::Acyclic{carbons}=>(carbons,false),super::EnglishHydrocarbonParentAst::Monocycle{carbons}=>(carbons,true),_=>continue};
        if cycle&&(!ast.triple_bonds.is_empty()||!external&&!ast.double_bonds.is_empty()){continue;}
        let mut bonds=vec![];
        for (locants,kind) in [(&ast.double_bonds,BondKind::Double),(&ast.triple_bonds,BondKind::Triple)] {for l in locants {if l.higher.is_some(){return None;}bonds.push((l.lower,kind));}}
        let family=if cycle&&!bonds.is_empty() {
            if bonds.iter().any(|(l,_)|*l==0||*l>=n)||bonds.windows(2).any(|w|w[0].0.abs_diff(w[1].0)<2) {continue;}
            ParentFamily::UnsaturatedCarbonRing
        }else if cycle {ParentFamily::SaturatedCarbonRing}else if bonds.is_empty(){ParentFamily::SaturatedCarbonChain}else{ParentFamily::UnsaturatedCarbonChain};
        let qualified=hydride_parent_word_qualified(&stem[offset..],&ast)
            && !(family==ParentFamily::UnsaturatedCarbonRing&&n==6&&bonds.len()==3);
        return Some((stem[..offset].into(),family,n,bonds,qualified));
    }
    None
}

// P-65.1.2.2/P-66.1.1.1/P-66.5.1.1/P-14.3.4/P-16.7:
// external suffixes share lexical parent/locant/multiplicity operations.
// Family-specific retained-name and principal-class properties remain outside.
struct ExternalSuffixToken {prefix:String,family:ParentFamily,carbons:usize,locants:Vec<usize>,bonds:Vec<(usize,BondKind)>,qualified:bool,general:bool}
fn external_suffix_tokens_with_substitution(body:&str,suffix:&str,extra_atoms:usize,additional_substitution:bool)->Result<Vec<ExternalSuffixToken>,NamingFailure> {
    let mut sources=Vec::new();
    if let Some(p)=locanted_counted_suffix(body,suffix)? {sources.push((p.parent.to_owned(),p.locants,p.count,true,p.qualified));}
    else if let Some(head)=body.strip_suffix(suffix) {
        sources.push((head.into(),vec![1],1,false,true));
        for (offset,_) in head.char_indices() {
            let Some(count)=suffix_multiplier_count(&head[offset..]).filter(|&n|n>1) else{continue;};
            if let Some((prefix,family,n,bonds,qualified))=hydride_tokens(&head[..offset],true) {
                let removed=bonds.iter().flat_map(|(l,k)|std::iter::repeat_n([*l,l+1],if *k==BondKind::Double {1}else{2})).flatten().collect::<Vec<_>>();
                let capacity=reserved_parent_hydrogen_positions(n,family,&removed).ok_or_else(||invalid("external suffix exceeds actual hydride capacity"))?;
                let locants=if n==1 {if count>4{return Err(invalid("external suffix exceeds carbon capacity"));}vec![1;count]}
                    else if prefix.is_empty()&&capacity.len()==count {capacity}else{continue;};
                let proper=super::fundamentals::basic_numerical_term(count).is_ok_and(|t|t==head[offset..]);
                sources.push((head[..offset].into(),locants,count,false,qualified&&proper));
            }
        }
    }
    let mut out=Vec::new();
    for (stem,locants,count,explicit,qualified) in sources {
        let Some((prefix,family,carbons,bonds,parent_qualified))=hydride_tokens(&stem,true) else{continue;};
        if locants.iter().any(|l|*l==0||*l>carbons) {return Err(invalid("external terminal suffix locant outside parent"));}
        super::plan::check_mapped_atom_budget(carbons.saturating_add(count.saturating_mul(extra_atoms)))?;
        let removed=bonds.iter().flat_map(|(l,k)|std::iter::repeat_n([*l,l+1],if *k==BondKind::Double {1}else{2})).flatten().collect::<Vec<_>>();
        let capacity=reserved_parent_hydrogen_positions(carbons,family,&removed).ok_or_else(||invalid("external suffix exceeds actual hydride capacity"))?;
        let exhaustive=prefix.is_empty()&&locants==capacity;
        let qualified=qualified&&parent_qualified&&(explicit||exhaustive||family!=ParentFamily::UnsaturatedCarbonRing)&&!(explicit&&(carbons==1||exhaustive))
            &&(!matches!(family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)||count>2);
        // P-14.3.4/P-66.1.1.3: N-only substitution does not make
        // the sole ring-carbon suffix position ambiguous. Mixed C/N units
        // retain their actual carbon modifiers from the shared source grammar.
        let carbon_modified=additional_substitution||super::amine_parser::n_units(&prefix).map_or(!prefix.is_empty(),|p|!p.tail.trim_start_matches('-').is_empty()||!p.carbon_prefixes.is_empty());
        let general=family==ParentFamily::BenzeneParent&&count==1
            ||family==ParentFamily::SaturatedCarbonRing&&count==1&&explicit!=carbon_modified;
        out.push(ExternalSuffixToken {prefix,family,carbons,locants,bonds,qualified,general});
    }
    Ok(out)
}

// P-63.1.2/P-14.2/P-14.3: suffix morphology binds written OH sites.
// Parent hydride AST provides bonds; no complete graph/namer is consulted.
pub(super) fn repeated_alcohol_tokens(word:&str)->Result<Option<(usize,Vec<usize>,bool)>,NamingFailure>{
    let Some((prefix,ParentFamily::SaturatedCarbonChain,n,sites,bonds,valid))=
        hydroxy_parent_tokens(word,OrganicParentContext::MultiplicativeParent)? else{return Ok(None)};
    if !prefix.is_empty()||!bonds.is_empty(){return Ok(None);}
    Ok(Some((n,sites,valid && !(n==2&&word=="ethanol"))))
}
fn hydroxy_parent_tokens(body:&str,context:OrganicParentContext)->Result<Option<(String,ParentFamily,usize,Vec<usize>,Vec<(usize,BondKind)>,bool)>,NamingFailure> {
    fn count(term:&str)->Option<usize> {suffix_multiplier_count(term)}
    let Some(word)=body.strip_suffix("ol") else {return Ok(None);};
    if let Some((head,term))=word.rsplit_once('-') {
        if let Some(count)=count(term) {
            if let Some((stem,numbers))=head.rsplit_once('-') {
                let restored=if stem.ends_with('e') {stem.into()}else{format!("{stem}e")};
                if let Some((prefix,family,n,bonds,parent_qualified))=carbon_parent_tokens(&restored) {
                    if family==ParentFamily::BenzeneParent&&count==1 {return Ok(None);}
                    let locants=numbers.split(',').map(str::parse::<usize>).collect::<Result<Vec<_>,_>>().map_err(|_|invalid("polyol suffix locant is not an integer"))?;
                    if count!=locants.len()||locants.iter().any(|&l|l==0||l>n) {return Err(invalid("OH suffix count and actual parent sites disagree"));}
                    let mut qualified=parent_qualified&&numbers.split(',').zip(&locants).all(|(s,n)|s==n.to_string())
                        &&stem.ends_with('e')==(count>1)
                        &&(count==1||super::fundamentals::basic_numerical_term(count).is_ok_and(|v|term==v.trim_end_matches('a')));
                    // P-14.3.4: C1 positions are omitted; benzene full OH
                    // occupation has no positional isomer. Other units keep sites.
                    let maximum=match family {ParentFamily::BenzeneParent=>n,ParentFamily::SaturatedCarbonRing=>2*n,_=>(2*n+2).checked_sub(2*bonds.iter().map(|(_,k)|if *k==BondKind::Double {1}else{2}).sum::<usize>()).ok_or_else(||invalid("parent multiple-bond operations exceed carbon valence capacity"))?};
                    // P-72.2.2.2/P-63.8.1: retained anion words use an
                    // explicitly mapped private neutral reference. Its scalar
                    // OH suffix position is not supplied neutral-name writing;
                    // raw numeric/prefix/child flags above remain untouched.
                    if context.is_neutral()||count!=1 {
                        qualified &= n!=1&&!(prefix.is_empty()&&count==maximum)
                            &&!(count==1&&prefix.is_empty()&&(family==ParentFamily::SaturatedCarbonRing||family==ParentFamily::UnsaturatedCarbonChain&&n==2));
                    }
                    return Ok(Some((prefix,family,n,locants,bonds,qualified)));
                }
            }
        }
    }
    // P-14.3.4.2/.4/.5: infer only unique mononuclear, simple C2,
    // monosubstituted ring or fully occupied parent-H positions.
    for offset in word.char_indices().map(|(i,_)|i).chain(std::iter::once(word.len())) {
        let term=&word[offset..];let Some(count)=count(term) else {continue;};
        let stem=&word[..offset];let restored=if stem.ends_with('e') {stem.into()}else{format!("{stem}e")};
        let Some((prefix,family,n,bonds,parent_qualified))=carbon_parent_tokens(&restored) else {continue;};
        if family==ParentFamily::BenzeneParent&&count==1 {continue;}
        let mut slots=if family==ParentFamily::BenzeneParent {vec![1;n]}
            else if family==ParentFamily::SaturatedCarbonRing {vec![2;n]}
            else if n==1 {vec![4]}else{(0..n).map(|i|if i==0||i+1==n {3}else{2}).collect::<Vec<usize>>()};
        for &(lower,kind) in &bonds {let extra=if kind==BondKind::Double {1}else{2};
            if lower==0||lower>=n||slots[lower-1]<extra||slots[lower]<extra {return Err(invalid("hydroxy parent has contradictory multiple-bond sites"));}
            slots[lower-1]-=extra;slots[lower]-=extra;}
        let sites=if n==1 {vec![1;count]}
            else if count==1&&(family==ParentFamily::SaturatedCarbonRing||n==2) {vec![1]}
            else if slots.iter().sum::<usize>()==count {slots.iter().enumerate().flat_map(|(i,&h)|std::iter::repeat_n(i+1,h)).collect()}
            else{continue;};
        let proper_term=count==1||super::fundamentals::basic_numerical_term(count).is_ok_and(|v|term==v.trim_end_matches('a'));
        let parent_qualified=if prefix.is_empty()&&n==3&&bonds.len()==1&&slots.iter().sum::<usize>()==count {
            // P-14.3.4.5/P-31.1.1: all H positions have the same
            // replacement; the single-unsaturation C3 core is unambiguous.
            restored==format!("{}{}e",super::plan::carbon_root(n)?,if bonds[0].1==BondKind::Double {"en"}else{"yn"})
        }else{parent_qualified};
        let qualified=parent_qualified&&proper_term&&stem.ends_with('e')==(count>1)
            &&(count!=1||prefix.is_empty()||family==ParentFamily::SaturatedCarbonChain&&n<=2);
        return Ok(Some((prefix,family,n,sites,bonds,qualified)));
    }
    Ok(None)
}

fn parse_organic_ast_with_suffix_sites(
    name: &str,
    removed_h_sites: Option<&[usize]>,
    amine_charge: usize,
    context: OrganicParentContext,
) -> Result<Option<OrganicNameAst>, NamingFailure> {
    if super::p65_1_8_rejected_source_name(name) {
        return Err(invalid("displaced formic construction under P-65.1.8"));
    }
    // P-62.2.1.2/.2.1: general N parent methods have their own source AST.
    // No graph generator decides admission or input designation.
    if let Some(ast) = super::amine_parser::general_amine_ast(name, 0)? {
        return Ok(Some(ast));
    }
    // P-63.1.2 method2: an actual organyl AST supplies the alcohol
    // attachment site. This is not a retained whole-compound answer.
    if context.is_neutral() && let Some(word)=name.strip_suffix(" alcohol") {
        if let Some(parsed)=parse_carbon_residue_word(word)? {
            let unit=match parsed.unit {
                MononuclearSubstituentAst::Hydrocarbyl {carbons,attachment_locant,parent_multiple_bonds,order:crate::graph::FreeValenceOrderV1::Single,prefixes}=>Some((carbons,attachment_locant,if parent_multiple_bonds.is_empty(){ParentFamily::SaturatedCarbonChain}else{ParentFamily::UnsaturatedCarbonChain},parent_multiple_bonds,prefixes)),
                MononuclearSubstituentAst::CarbonRing {carbons,aromatic:false,parent_multiple_bonds,prefixes} if prefixes.is_empty()&&parent_multiple_bonds.is_empty()=>Some((carbons,1,ParentFamily::SaturatedCarbonRing,vec![],prefixes)),
                _=>None,
            };
            if let Some((carbons,attachment_locant,family,parent_multiple_bonds,prefixes))=unit {
                return Ok(Some(OrganicNameAst {carbonyl_spelling:None,source_method:OrganicSourceMethod::AlcoholFunctionalClass,
                    family,carbons,parent_multiple_bonds,principal:OrganicPrincipalAst::Alcohol {locant:attachment_locant},prefixes,nitrogen_children:vec![],general_form:true,unqualified_syntax:!parsed.syntax_qualified}));
            }
        }
        return Ok(None);
    }
    // P-65.6.3.3.7.1/P-65.1.5.2: parse the actual carrier locant and
    // double-chalcogen suffix before reusing ordinary acid-parent grammar.
    // This lexical projection is not a molecule lookup or graph renaming gate.
    let (mut ester_double,mut ester_carrier)=(8,8);
    let mut source_writing_qualified=true;
    let mut projected_name=String::new();
    if let Some((first,rest))=name.split_once(' ') {
        for (label,carrier) in [("O-",8),("S-",16),("Se-",34),("Te-",52)] {
            let Some(written)=first.strip_prefix(label) else {continue;};
            let (unit,outer)=if let Some((inner,tail,outer))=super::orthography::split_source_enclosure(written).map_err(|m|invalid(&m))? {
                if !tail.is_empty() {return Err(invalid("trailing text after ester organyl enclosure"));}
                (inner,Some(outer))
            }else{(written,None)};
            let Some(child)=parse_carbon_residue_word(unit)? else {return Ok(None);};
            let complex=!matches!(unit,"tert-butyl"|"isopropyl"|"isopropenyl"|"vinyl"|"allyl") && matches!(&child.unit,MononuclearSubstituentAst::Hydrocarbyl {attachment_locant,parent_multiple_bonds,prefixes,..}
                if !prefixes.is_empty()||*attachment_locant!=1||parent_multiple_bonds.len()>0 && unit!="ethenyl");
            source_writing_qualified=outer.map_or(!complex,|mark|complex&&mark==super::plan::derived_residue_marks(unit).0);
            let mut matched=false;
            for double in [8,16,34,52] {
                if double==8&&carrier==8 {continue;}
                let ending=super::chalcogen_acid::anion_suffix(double,carrier);
                let suffix=ending.trim_start_matches('(').trim_end_matches(')');
                let (stem,framed)=if let Some(stem)=rest.strip_suffix(&ending) {(stem,true)}
                    else if ending.starts_with('(') {if let Some(stem)=rest.strip_suffix(suffix) {(stem,false)}else{continue;}}
                    else {continue;};
                let ordinary=if let Some(parent)=stem.strip_suffix("carbo") {format!("{parent}carboxylate")}
                    else if let Some(parent)=stem.strip_suffix('e') {format!("{parent}oate")}
                    else {continue;};
                projected_name=format!("{unit} {ordinary}");ester_double=double;ester_carrier=carrier;
                source_writing_qualified &= framed;matched=true;break;
            }
            if !matched {return Ok(None);}
            break;
        }
    }
    let functional_ester=!projected_name.is_empty();
    let name=if functional_ester {projected_name.as_str()}else{name};
    let (alkyl, body) = if let Some((first, rest)) = name.split_once(' ') {
        // P-65.6.3.2.1/P-29: an organyl source is a typed child, not a
        // carbon count. An yl word reserves exactly one O-C attachment.
        if first.ends_with("yl") {
            if let Some(mut parsed)=parse_carbon_residue_word(first)? {
                // P-65.6.3.3.1 prints this systematic General alternative
                // to tert-butyl. The real AST remains unchanged; this source
                // exception does not alter preferred child selection.
                if first=="1,1-dimethylethyl" && matches!(&parsed.unit,MononuclearSubstituentAst::Hydrocarbyl {carbons:2,attachment_locant:1,order:crate::graph::FreeValenceOrderV1::Single,parent_multiple_bonds,prefixes}
                    if parent_multiple_bonds.is_empty()&&prefixes.len()==2&&prefixes.iter().all(|p|matches!(p,OrganicPrefixAst::CarbonChild {locant:1,unit,..} if matches!(unit.as_ref(),MononuclearSubstituentAst::Hydrocarbyl {carbons:1,attachment_locant:1,order:crate::graph::FreeValenceOrderV1::Single,parent_multiple_bonds,prefixes} if parent_multiple_bonds.is_empty()&&prefixes.is_empty())))) {
                    parsed.general_form=true;parsed.syntax_qualified=true;
                }
                // P-65.6.3.3.1: the actual hydroxylic component can
                // be alkyl or aryl; retain its complete single-root ring AST.
                if matches!(parsed.unit,MononuclearSubstituentAst::Hydrocarbyl {order:crate::graph::FreeValenceOrderV1::Single,..}|MononuclearSubstituentAst::Phenyl|MononuclearSubstituentAst::CarbonRing {..}) {(Some(parsed),rest)}else{(None,name)}
            }else{(None,name)}
        }else{(None,name)}
    } else {
        (None, name)
    };
    let mut parent = None;
    let mut carbonyl_spelling=None;
    let mut parent_multiple_bonds=Vec::new();
    if alkyl.is_none() {
        if let Some((prefix,family,n,locants,bonds,qualified))=hydroxy_parent_tokens(body,context)? {
            parent=Some((prefix,family,n,if locants.len()==1 {OrganicPrincipalAst::Alcohol {locant:locants[0]}}else{OrganicPrincipalAst::Polyol {locants}},false));
            parent_multiple_bonds=bonds;source_writing_qualified &= qualified;
        }
    }
    // P-65.1.2.2/P-66.1.1.1/P-66.5.1.1: one counted lexical
    // operation supplies actual external C/O/N sites on the written hydride.
    if parent.is_none()&&alkyl.is_none() {
        // P-66.5.1.2.1: a real retained functional parent word, with
        // the same external CN AST and unrestricted prefix substitution.
        if let Some(prefix)=body.strip_suffix("benzonitrile") {
            parent=Some((prefix.into(),ParentFamily::BenzeneParent,6,OrganicPrincipalAst::ExternalNitrile {locants:vec![1]},false));
        }
        for (suffix,extra,kind) in [("carboxylic acid",3,0),("carboxamide",3,1),("carbonitrile",2,2)] {
            if parent.is_some(){break;}
            if let Some(t)=external_suffix_tokens_with_substitution(body,suffix,extra,matches!(context,OrganicParentContext::MultiplicativeParent))?.into_iter().next() {
                source_writing_qualified &= t.qualified;parent_multiple_bonds=t.bonds;
                let principal=match kind {0=>OrganicPrincipalAst::Polyacid {locants:t.locants,external:true},1=>OrganicPrincipalAst::ExternalAmide {locants:t.locants},_=>OrganicPrincipalAst::ExternalNitrile {locants:t.locants}};
                parent=Some((t.prefix,t.family,t.carbons,principal,t.general));break;
            }
        }
    }
    // P-66.1.1.1.1/.2: vocabulary and suffix operations identify a parent,
    // never a complete-compound answer. Actual O/N bonds are assembled later.
    if alkyl.is_none()&&parent.is_none() {
        for (word,family,n,count,general) in [
            ("formamide",ParentFamily::SaturatedCarbonChain,1,1,false),
            ("acetamide",ParentFamily::SaturatedCarbonChain,2,1,false),
            ("oxamide",ParentFamily::SaturatedCarbonChain,2,2,false),
            ("benzamide",ParentFamily::BenzamideParent,6,1,false),
            ("benzenecarboxamide",ParentFamily::BenzamideParent,6,1,true)] {
            if let Some(prefix)=body.strip_suffix(word) {
                parent=Some((prefix.into(),family,n,OrganicPrincipalAst::Amide {count},general));break;
            }
        }
        if parent.is_none() {
            let roots=carbon_root_candidates(body);
            for n in roots {
                for count in 1..=2 {
                    if count==2&&n<2 {continue;}
                    let ending=if count==1 {format!("{}anamide",super::plan::carbon_root(n)?)}else{format!("{}anediamide",super::plan::carbon_root(n)?)};
                    if let Some(prefix)=body.strip_suffix(&ending) {
                        parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,n,OrganicPrincipalAst::Amide {count},n<=2));break;
                    }
                }
                if parent.is_some() {break;}
            }
        }
    }
    // P-66.5.1.1/.2: lexical suffix construction, not generated answers.
    if alkyl.is_none() && parent.is_none() {
        let stems=carbon_root_candidates(body);
        for n in stems {
            // P-66.5.1.1.1/.2.1: both suffix carbons and both actual N atoms
            // belong to the direct AST, including the retained C2 boundary.
            if n>=2 {
                for (ending,general) in [
                    (format!("{}anedinitrile",super::plan::carbon_root(n)?),n==2),
                    (if n==2 {"oxalonitrile".into()}else{String::new()},false)] {
                    if !ending.is_empty() {
                        if let Some(prefix)=body.strip_suffix(&ending) {
                            parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,n,OrganicPrincipalAst::Dinitrile,general));break;
                        }
                    }
                }
                if parent.is_some() {break;}
            }
            let retained=match n {1=>Some("formonitrile"),2=>Some("acetonitrile"),_=>None};
            for (ending,general) in retained.into_iter().map(|s|(s.to_owned(),false))
                .chain(std::iter::once((format!("{}anenitrile",super::plan::carbon_root(n)?),n<=2))) {
                if let Some(prefix)=body.strip_suffix(&ending) {
                    parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,n,OrganicPrincipalAst::Nitrile,general));break;
                }
            }
            if parent.is_some() {break;}
        }
    }
    // P-31.1/P-66.1.1.1/P-66.5.1.1.1: read the supplied ene/yne parent without
    // standalone hydrocarbon PIN numbering or graph enumeration. The prefix
    // stream is subsequently read by the common organic grammar below.
    if parent.is_none() && alkyl.is_none() {
        let polyamine=locanted_counted_suffix(body,"amine")?.filter(|p|p.count>=2).map(|p|{
            source_writing_qualified &= p.qualified;
            (p.parent.to_owned(),OrganicPrincipalAst::Polyamine {locants:p.locants})
        });
        let written=body.strip_suffix("dinitrile").map(|stem|(stem.to_owned(),OrganicPrincipalAst::Dinitrile))
            // P-31/P-62.2.4.1.2: preserve the complete amine suffix
            // locant vector while reading the actual unsaturated parent.
            .or(polyamine)
            .or_else(||body.strip_suffix("nitrile").map(|stem|(stem.to_owned(),OrganicPrincipalAst::Nitrile)))
            .or_else(||body.strip_suffix("diamide").map(|stem|(stem.to_owned(),OrganicPrincipalAst::Amide {count:2})))
            .or_else(||body.strip_suffix("amide").map(|stem|(format!("{stem}e"),OrganicPrincipalAst::Amide {count:1})))
            // P-62.2.1.2/P-31: retain the supplied amino suffix site.
            .or_else(||body.strip_suffix("-amine").and_then(|stem|stem.rsplit_once('-')).and_then(|(stem,number)|number.parse::<usize>().ok().map(|locant|(format!("{stem}e"),OrganicPrincipalAst::Amine {locant}))))
            .or_else(||body.strip_suffix("ethenamine").map(|prefix|(format!("{prefix}ethene"),OrganicPrincipalAst::Amine {locant:1})))
            .or_else(||body.strip_suffix("ethynamine").map(|prefix|(format!("{prefix}ethyne"),OrganicPrincipalAst::Amine {locant:1})));
        if let Some((stem,principal))=written {
            for (offset,_) in stem.char_indices() {
                let Ok(ast)=super::parser::parse_hydrocarbon_ast(&stem[offset..]) else {continue;};
                let super::EnglishHydrocarbonParentAst::Acyclic {carbons}=ast.parent else {continue;};
                if !ast.substituents.is_empty()
                    || ast.double_bonds.is_empty()&&ast.triple_bonds.is_empty() {continue;}
                // P-14.3/P-31.1.1: keep the supplied hydride's numeric
                // and morphological writing, independently of later renaming.
                source_writing_qualified &= hydride_parent_word_qualified(&stem[offset..],&ast);
                for (locants,kind) in [(&ast.double_bonds,BondKind::Double),(&ast.triple_bonds,BondKind::Triple)] {
                    for l in locants {
                        if l.higher.is_some() {return Err(invalid("nonconsecutive bond locants in an acyclic parent"));}
                        parent_multiple_bonds.push((l.lower,kind));
                    }
                }
                parent=Some((stem[..offset].into(),ParentFamily::UnsaturatedCarbonChain,carbons,principal,false));
                break;
            }
        }
    }
    // P-66.6.1.1.3/.1.2.1/.2: source parent vocabulary and external
    // suffixes build a real ring plus CHO atoms, independent of naming.
    if parent.is_none() && alkyl.is_none() {
        for (word,locants,general) in [("benzaldehyde",vec![1],false),("isophthalaldehyde",vec![1,3],true),("terephthalaldehyde",vec![1,4],true),("phthalaldehyde",vec![1,2],true)] {
            if let Some(prefix)=body.strip_suffix(word) {
                parent=Some((prefix.into(),ParentFamily::BenzeneParent,6,OrganicPrincipalAst::ExternalAldehyde {locants},general));
                carbonyl_spelling=Some(if general {CarbonylParentSpelling::RetainedBenzeneDialdehyde}else{CarbonylParentSpelling::Benzaldehyde});break;
            }
        }
        if parent.is_none() {
            let mut sources=Vec::new();
            if let Some(parsed)=locanted_counted_suffix(body,"carbaldehyde")? {
                sources.push((parsed.parent.to_owned(),parsed.locants,parsed.count,true,parsed.qualified));
            }else if let Some(head)=body.strip_suffix("carbaldehyde") {
                // P-14.3.4.2/.5: an omitted position must be chemically
                // unique (one parent atom or exhaustive uniform replacement).
                sources.push((head.to_owned(),vec![1],1,false,true));
                for (offset,_) in head.char_indices() {
                    let Some(count)=suffix_multiplier_count(&head[offset..]).filter(|&n|n>1) else{continue;};
                    if let Some((prefix,family,n,bonds,qualified))=carbon_parent_tokens(&head[..offset]) {
                        super::plan::check_mapped_atom_budget(n.checked_add(count.checked_mul(2).unwrap_or(usize::MAX)).unwrap_or(usize::MAX))?;
                        let removed=bonds.iter().flat_map(|(l,k)|std::iter::repeat_n([*l,l+1],if *k==BondKind::Double {1}else{2})).flatten().collect::<Vec<_>>();
                        let positions=reserved_parent_hydrogen_positions(n,family,&removed).ok_or_else(||invalid("external suffix exceeds parent valence"))?;
                        let locants=if n==1 {if count>4{return Err(invalid("external suffix exceeds a carbon atom's H capacity"));}vec![1;count]}
                            else if prefix.is_empty()&&positions.len()==count {positions}else{continue;};
                        let proper=super::fundamentals::basic_numerical_term(count).is_ok_and(|w|w==head[offset..]);
                        sources.push((head[..offset].to_owned(),locants,count,false,qualified&&proper));
                    }
                }
            }
            for (stem,locants,count,explicit,qualified) in sources {
                let Some((prefix,family,n,bonds,parent_qualified))=carbon_parent_tokens(&stem) else{continue;};
                if locants.iter().any(|l|*l==0||*l>n){return Err(invalid("external aldehyde locant outside parent"));}
                super::plan::check_mapped_atom_budget(n.checked_add(count.checked_mul(2).unwrap_or(usize::MAX)).unwrap_or(usize::MAX))?;
                let removed=bonds.iter().flat_map(|(l,k)|std::iter::repeat_n([*l,l+1],if *k==BondKind::Double {1}else{2})).flatten().collect::<Vec<_>>();
                let capacity=reserved_parent_hydrogen_positions(n,family,&removed).ok_or_else(||invalid("external suffix exceeds parent valence"))?;
                let exhaustive=prefix.is_empty()&&locants==capacity;
                source_writing_qualified &= qualified&&parent_qualified&&!(explicit&&(n==1||exhaustive));
                // P-66.6.1.1.1/.2/.2.1: a chain uses carbaldehyde for
                // more than two CHO; retained benzaldehyde remains its PIN.
                // P-66.6.1.1.1/.2: the chain's mono/dial operation is
                // incorporated; no General permission is invented for a
                // carbaldehyde expansion with only one or two CHO groups.
                source_writing_qualified &= !matches!(family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)||count>2;
                let general=family==ParentFamily::BenzeneParent&&count==1
                    ||family==ParentFamily::SaturatedCarbonRing&&count==1&&explicit!=!prefix.is_empty();
                parent_multiple_bonds=bonds;
                parent=Some((prefix,family,n,OrganicPrincipalAst::ExternalAldehyde {locants},general));
                carbonyl_spelling=Some(CarbonylParentSpelling::Systematic);break;
            }
        }
    }

    // P-64.2.2.1/P-66.6.1: suffix tokens supply actual carbonyl sites.
    // Restore the hydride's e before reading its grammar; never enumerate graphs.
    if parent.is_none() && alkyl.is_none() {
        let mut written=None;
        for (word,n,locants,general) in [
            ("formaldehyde",1,vec![1],false),("acetaldehyde",2,vec![1],false),
            ("acetone",3,vec![2],true)] {
            if let Some(prefix)=body.strip_suffix(word) {
                // P-64.2.1.2/P-66.6.1.2.1: retain source-parent spelling;
                // general acetone substitution is permitted on real C-H sites.
                carbonyl_spelling=Some(match word {"acetone"=>CarbonylParentSpelling::Acetone,"formaldehyde"=>CarbonylParentSpelling::Formaldehyde,_=>CarbonylParentSpelling::Acetaldehyde});
                let principal=if word=="acetone" {OrganicPrincipalAst::Ketone {locants}}else{OrganicPrincipalAst::Aldehyde {locants}};
                parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,n,principal,general));
                break;
            }
        }
        // P-64.3.2/P-68.3.1.1.1.2: only a single carbon belongs
        // to the parent when the other carbon is in a ring child.
        if parent.is_none() && let Some(prefix)=body.strip_suffix("methanone")
            && prefix.contains("aminooxy") {
            carbonyl_spelling=Some(CarbonylParentSpelling::Systematic);
            parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,1,OrganicPrincipalAst::Ketone {locants:vec![1]},false));
        }
        // P-64.2.2.1/P-14.3.4: one unsubstituted ring ketone omits1;
        // the actual numerical stem has no separate C20 source vocabulary.
        if parent.is_none() {for n in carbon_root_candidates(body) {if n<3 {continue;}
            if let Some(prefix)=body.strip_suffix(&format!("cyclo{}anone",super::plan::carbon_root(n)?)) {
                source_writing_qualified &= prefix.is_empty();carbonyl_spelling=Some(CarbonylParentSpelling::Systematic);
                parent=Some((prefix.into(),ParentFamily::SaturatedCarbonRing,n,OrganicPrincipalAst::Ketone {locants:vec![1]},false));break;
            }
        }}
        if parent.is_none() {
            if let Some(p)=locanted_counted_suffix(body,"one")? {
                source_writing_qualified &= p.qualified;
                written=Some((if p.count==1 {format!("{}e",p.parent)}else{p.parent.into()},false,p.locants));
            }
            if written.is_none() {
                if let Some(stem)=body.strip_suffix("dial") {written=Some((stem.into(),true,vec![]));}
                else if let Some(stem)=body.strip_suffix("al") {written=Some((format!("{stem}e"),true,vec![1]));}
            }
            if let Some((stem,aldehyde,mut locants))=written {
                for (offset,_) in stem.char_indices() {
                    let Ok(ast)=super::parser::parse_hydrocarbon_ast(&stem[offset..]) else {continue;};
                    let (carbons,cycle)=match ast.parent {super::EnglishHydrocarbonParentAst::Acyclic{carbons}=>(carbons,false),super::EnglishHydrocarbonParentAst::Monocycle{carbons} if !aldehyde&&ast.double_bonds.is_empty()&&ast.triple_bonds.is_empty()=>(carbons,true),_=>continue};
                    if !ast.substituents.is_empty() {continue;}
                    source_writing_qualified &= hydride_parent_word_qualified(&stem[offset..],&ast);
                    if aldehyde && locants.is_empty() {locants=vec![1,carbons];}
                    let mut bonds=Vec::new();
                    for (ls,kind) in [(&ast.double_bonds,BondKind::Double),(&ast.triple_bonds,BondKind::Triple)] {
                        for l in ls {
                            if l.higher.is_some() {return Err(invalid("nonconsecutive acyclic carbonyl parent bond"));}
                            bonds.push((l.lower,kind));
                        }
                    }
                    let family=if cycle {ParentFamily::SaturatedCarbonRing}else if bonds.is_empty() {ParentFamily::SaturatedCarbonChain}else{ParentFamily::UnsaturatedCarbonChain};
                    let general=aldehyde && carbons<=2 && locants.len()==1 && bonds.is_empty();
                    parent_multiple_bonds=bonds;
                    carbonyl_spelling=Some(CarbonylParentSpelling::Systematic);
                    parent=Some((stem[..offset].into(),family,carbons,if aldehyde {OrganicPrincipalAst::Aldehyde {locants}}else{OrganicPrincipalAst::Ketone {locants}},general));
                    break;
                }
            }
        }
    }
    // P-65.1.2.1/P-31.1.1: parse an actual unsaturated hydride
    // before adding one/two terminal acid groups. This is also the independent
    // reference grammar for P-65.1.7.4.1 unsaturated acyl children.
    if parent.is_none() {
        // P-65.6.3.3.1: the same actual acid stem supplies an unsaturated
        // monoester anion; the organyl is structurally independent of it.
        let endings=if alkyl.is_some() {vec![("oate",false)]}else{vec![("dioic acid",true),("oic acid",false)]};
        for (ending,two) in endings {
            let Some(stem)=body.strip_suffix(ending) else {continue;};
            let hydride=if two {stem.to_owned()}else{format!("{stem}e")};
            for (offset,_) in hydride.char_indices() {
                let Ok(ast)=super::parser::parse_hydrocarbon_ast(&hydride[offset..]) else {continue;};
                let super::EnglishHydrocarbonParentAst::Acyclic {carbons}=ast.parent else {continue;};
                if !ast.substituents.is_empty() || ast.double_bonds.is_empty()&&ast.triple_bonds.is_empty() {continue;}
                // P-14.3/P-31.1.1/P-65.1.2.1: actual acid/ester
                // construction does not erase source hydride spelling.
                source_writing_qualified &= hydride_parent_word_qualified(&hydride[offset..],&ast);
                let mut bonds=Vec::new();
                for (locants,kind) in [(&ast.double_bonds,BondKind::Double),(&ast.triple_bonds,BondKind::Triple)] {
                    for l in locants {
                        if l.higher.is_some() {return Err(invalid("nonconsecutive acyclic acid parent bond"));}
                        bonds.push((l.lower,kind));
                    }
                }
                parent_multiple_bonds=bonds;
                parent=Some((hydride[..offset].into(),ParentFamily::UnsaturatedCarbonChain,carbons,
                    if let Some(child)=&alkyl {OrganicPrincipalAst::Ester {organyl:Box::new(child.unit.clone()),double_chalcogen:ester_double,carrier:ester_carrier}}
                    else if two {OrganicPrincipalAst::Polyacid {locants:vec![1,carbons],external:false}}else{OrganicPrincipalAst::Acid},false));
                break;
            }
            if parent.is_some() {break;}
        }
    }
    // P-65.1.2.1/.2.1: count and all suffix locants are direct operations.
    if alkyl.is_none() {
        for (suffix,n,general) in RETAINED_DIACID_PARENTS {
            if let Some(prefix)=body.strip_suffix(suffix) {
                parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,n,
                    OrganicPrincipalAst::Polyacid {locants:vec![1,n],external:false},general));break;
            }
        }
        if parent.is_none() {
            let roots=carbon_root_candidates(body);
            for n in roots {
                // P-14.3.4.2(a): omitted locants on the one-atom parent
                // still create every explicitly counted external acid group.
                if n==1 {
                    for count in [3,4] {
                        let term=super::fundamentals::basic_numerical_term(count).map_err(|_|unsupported("polyacid multiplier"))?;
                        if let Some(prefix)=body.strip_suffix(&format!("methane{term}carboxylic acid")) {
                            parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,1,OrganicPrincipalAst::Polyacid {locants:vec![1;count],external:true},false));break;
                        }
                    }
                    if parent.is_some() {break;}
                }
                if n>=2 {
                    if let Some(prefix)=body.strip_suffix(&format!("{}anedioic acid",super::plan::carbon_root(n)?)) {
                        parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,n,
                            OrganicPrincipalAst::Polyacid {locants:vec![1,n],external:false},n==2));break;
                    }
                }
                if let Some(before)=body.strip_suffix("carboxylic acid") {
                    if let Some((head,multiplier))=before.rsplit_once('-') {
                        if let Ok(count)=super::fundamentals::parse_basic_numerical_term(multiplier) {
                            if count>=3 {
                                if let Some((stem,locs))=head.rsplit_once('-') {
                                    if let Some(prefix)=stem.strip_suffix(&format!("{}ane",super::plan::carbon_root(n)?)) {
                                        let locants=locs.split(',').map(|l|l.parse::<usize>().map_err(|_|invalid("invalid polyacid locant"))).collect::<Result<Vec<_>,_>>()?;
                                        if locants.len()!=count || locants.iter().any(|&l|l==0||l>n) {return Err(invalid("polyacid count/locants disagree with parent"));}
                                        parent=Some((prefix.into(),ParentFamily::SaturatedCarbonChain,n,
                                            OrganicPrincipalAst::Polyacid {locants,external:true},false));break;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    // P-44.1.2.2(2)/P-31: General may emphasize an actual unsaturated
    // carbon chain with a cyclic child. The established hydride AST supplies
    // its written bonds; unmodified bare chains keep their existing owner.
    if parent.is_none()&&alkyl.is_none() {
        for (offset,_) in body.char_indices() {
            let Ok(ast)=super::parser::parse_hydrocarbon_ast(&body[offset..]) else{continue;};
            let super::EnglishHydrocarbonParentAst::Acyclic {carbons}=ast.parent else{continue;};
            if !ast.substituents.is_empty()||ast.double_bonds.is_empty()&&ast.triple_bonds.is_empty() {continue;}
            source_writing_qualified &= hydride_parent_word_qualified(&body[offset..],&ast);
            for (locants,kind) in [(&ast.double_bonds,BondKind::Double),(&ast.triple_bonds,BondKind::Triple)] {for l in locants {
                if l.higher.is_some(){return Err(invalid("nonconsecutive source chain bond"));}parent_multiple_bonds.push((l.lower,kind));}}
            parent=Some((body[..offset].into(),ParentFamily::UnsaturatedCarbonChain,carbons,OrganicPrincipalAst::Hydride,false));break;
        }
    }
    // P-57.1.5.2: retained phenyl supports unlimited detachable prefixes.
    if parent.is_none() {if let Some(prefix)=body.strip_suffix("benzene") {
        // P-15/P-28 primed/composite assemblies retain their own grammar.
        if !prefix.contains(['\'', '′', ':']) {parent=Some((prefix.into(),ParentFamily::BenzeneParent,6,OrganicPrincipalAst::Hydride,false));}
    }}
    // P-62.2.1/.4/P-22: saturated ring NH2 suffixes share the counted
    // token and actual hydride AST; source digits remain qualified separately.
    if parent.is_none()&&alkyl.is_none() {
        if let Some(p)=locanted_counted_suffix(body,"amine")? {
            let stem=if p.count==1 {format!("{}e",p.parent)}else{p.parent.into()};
            for (offset,_) in stem.char_indices() {
                let Ok(ast)=super::parser::parse_hydrocarbon_ast(&stem[offset..]) else{continue;};
                let super::EnglishHydrocarbonParentAst::Monocycle {carbons}=ast.parent else{continue;};
                if !ast.substituents.is_empty()||!ast.double_bonds.is_empty()||!ast.triple_bonds.is_empty() {continue;}
                source_writing_qualified &= p.qualified&&hydride_parent_word_qualified(&stem[offset..],&ast);
                parent=Some((stem[..offset].into(),ParentFamily::SaturatedCarbonRing,carbons,
                    if p.count==1 {OrganicPrincipalAst::Amine {locant:p.locants[0]}}else{OrganicPrincipalAst::Polyamine {locants:p.locants.clone()}},false));break;
            }
        }
        if parent.is_none() {for n in carbon_root_candidates(body) {if n<3 {continue;}
            if let Some(prefix)=body.strip_suffix(&format!("cyclo{}anamine",super::plan::carbon_root(n)?)) {
                // P-14.3.4/P-62.2.2.2: N-only substituents leave a
                // single equivalent ring attachment, as in N-butylcyclopropanamine.
                source_writing_qualified &= prefix.is_empty() || super::amine_parser::n_units(prefix)
                    .is_ok_and(|units|units.tail.trim_start_matches('-').is_empty()&&units.carbon_prefixes.is_empty());
                parent=Some((prefix.into(),ParentFamily::SaturatedCarbonRing,n,OrganicPrincipalAst::Amine {locant:1},false));break;
            }
        }}
    }
    // P-62.2.4.1.2/P-16.3: the suffix count and its full locant list
    // are grammar, not a request to look up or regenerate a complete name.
    if alkyl.is_none() && parent.is_none() {
        let mut parents = carbon_root_candidates(body).into_iter()
            .map(|n| {
                (
                    format!("{}ane", alkane_root(n).unwrap()),
                    ParentFamily::SaturatedCarbonChain,
                    n,
                )
            })
            .collect::<Vec<_>>();
        parents.push(("benzene".into(), ParentFamily::BenzeneParent, 6));
        parents.sort_by_key(|(word, _, _)| std::cmp::Reverse(word.len()));
        if let Some(p)=locanted_counted_suffix(body,"amine")?.filter(|p|p.count>=2) {
            for (word,family,n) in &parents {
                if let Some(prefix)=p.parent.strip_suffix(word) {
                    source_writing_qualified &= p.qualified;
                    parent=Some((prefix.to_owned(),*family,*n,OrganicPrincipalAst::Polyamine {locants:p.locants.clone()},false));break;
                }
            }
        }
    }
    // P-63.1.1.1: phenol fixes its actual OH-bearing ring carbon at1.
    if alkyl.is_none() && parent.is_none() {
        if let Some(prefix) = body.strip_suffix("phenol") {
            parent = Some((prefix.to_owned(), ParentFamily::PhenolParent, 6,
                OrganicPrincipalAst::Alcohol { locant: 1 }, false));
        }
    }
    // P-62.2.1.1: a retained functional parent token is an actual ring/N AST;
    // benzenamine is structurally interpretable with its own general status.
    if alkyl.is_none() {
        for (suffix, general) in [("aniline", false), ("benzenamine", true)] {
            if parent.is_some() {
                break;
            }
            if let Some(prefix) = body.strip_suffix(suffix) {
                parent = Some((
                    prefix.to_owned(),
                    ParentFamily::AnilineParent,
                    6,
                    OrganicPrincipalAst::Amine { locant: 1 },
                    general,
                ));
                break;
            }
        }
    }
    // P-65.1.1.1: these systematic general forms retain their own input status;
    // parsing them does not require generating the retained PIN first.
    for (suffix, family, n, general) in [
        ("benzoic acid", ParentFamily::BenzoicParent, 6, false),
        (
            "benzenecarboxylic acid",
            ParentFamily::BenzoicParent,
            6,
            true,
        ),
        ("acetic acid", ParentFamily::SaturatedCarbonChain, 2, false),
        ("formic acid", ParentFamily::SaturatedCarbonChain, 1, false),
    ] {
        if alkyl.is_none() && parent.is_none() {
            if let Some(prefix) = body.strip_suffix(suffix) {
                parent = Some((
                    prefix.to_owned(),
                    family,
                    n,
                    OrganicPrincipalAst::Acid,
                    general,
                ));
                break;
            }
        }
    }
    // P-65.6.3.2.1: apply the acid suffix grammar to the
    // anion word and bind the independently parsed organyl to oxygen.
    if let Some(child)=&alkyl && ester_double==8 && ester_carrier==8
        && let Some(t)=external_suffix_tokens_with_substitution(body,"carboxylate",3,false)?
            .into_iter().find(|t|matches!(t.family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) && t.locants==[1])
    {
        source_writing_qualified &= t.qualified;parent_multiple_bonds=t.bonds;
        parent=Some((t.prefix,t.family,t.carbons,OrganicPrincipalAst::Ester {
            organyl:Box::new(child.unit.clone()),double_chalcogen:8,carrier:8
        },t.general));
    }
    if let Some(child) = &alkyl {
        for (suffix, family, n, general) in [
            ("benzoate", ParentFamily::BenzoicParent, 6, false),
            ("benzenecarboxylate", ParentFamily::BenzoicParent, 6, true),
            ("acetate", ParentFamily::SaturatedCarbonChain, 2, false),
            ("formate", ParentFamily::SaturatedCarbonChain, 1, false),
        ] {
            if let Some(prefix) = body.strip_suffix(suffix) {
                parent = Some((
                    prefix.to_owned(),
                    family,
                    n,
                    OrganicPrincipalAst::Ester { organyl: Box::new(child.unit.clone()),double_chalcogen:ester_double,carrier:ester_carrier },
                    general,
                ));
                break;
            }
        }
    }
    if parent.is_none() {
        // P-21 lexical vocabulary: longest parent token first. `methane`
        // contains the shorter suffix `ethane`, and tetradecane contains decane;
        // carbon count order is therefore not a valid tokenization strategy.
        let roots = carbon_root_candidates(body);
        for n in roots {
            let ending = if alkyl.is_some() {
                format!("{}anoate", super::plan::carbon_root(n)?)
            } else {
                format!("{}anoic acid", super::plan::carbon_root(n)?)
            };
            if let Some(prefix) = body.strip_suffix(&ending) {
                parent = Some((
                    prefix.to_owned(),
                    ParentFamily::SaturatedCarbonChain,
                    n,
                    alkyl.as_ref().map_or(OrganicPrincipalAst::Acid, |child| {
                        OrganicPrincipalAst::Ester { organyl: Box::new(child.unit.clone()),double_chalcogen:ester_double,carrier:ester_carrier }
                    }),
                    n <= 2,
                ));
                break;
            }
            if alkyl.is_none() {
                // P-21.2.1/P-61.3.1: carbon parent and monovalent halo prefixes
                // use the same AST and attachment grammar as alcohol parents.
                // P-29/P-57: private cyclic child grammar retains its actual closure.
                {
                    let word=format!("cyclo{}ane",super::plan::carbon_root(n)?);
                    if n>=3 {if let Some(prefix)=body.strip_suffix(&word) {parent=Some((prefix.into(),ParentFamily::SaturatedCarbonRing,n,OrganicPrincipalAst::Hydride,false));break;}}
                    if n==6 {if let Some(prefix)=body.strip_suffix("benzene") {parent=Some((prefix.into(),ParentFamily::BenzeneParent,6,OrganicPrincipalAst::Hydride,false));break;}}
                }
                if let Some(prefix) = body.strip_suffix(&format!("{}ane", super::plan::carbon_root(n)?)) {
                    parent = Some((
                        prefix.to_owned(),
                        ParentFamily::SaturatedCarbonChain,
                        n,
                        OrganicPrincipalAst::Hydride,
                        false,
                    ));
                    break;
                }
                // P-62.2.1.2: the same carbon grammar supports a primary
                // amine suffix; N-substitution remains a separate grammar.
                if n <= 2 {
                    if let Some(prefix) = body.strip_suffix(&format!("{}anamine", super::plan::carbon_root(n)?))
                    {
                        parent = Some((
                            prefix.to_owned(),
                            ParentFamily::SaturatedCarbonChain,
                            n,
                            OrganicPrincipalAst::Amine { locant: 1 },
                            false,
                        ));
                        break;
                    }
                }
                if let Some(stem) = body.strip_suffix("-amine") {
                    if let Some((before, number)) = stem.rsplit_once('-') {
                        if let Some(prefix) = before.strip_suffix(&format!("{}an", super::plan::carbon_root(n)?))
                        {
                            let locant = number
                                .parse::<usize>()
                                .map_err(|_| invalid("amine locant is not a single integer"))?;
                            parent = Some((
                                prefix.to_owned(),
                                ParentFamily::SaturatedCarbonChain,
                                n,
                                OrganicPrincipalAst::Amine { locant },
                                false,
                            ));
                            break;
                        }
                    }
                }
                if n <= 2 {
                    if let Some(prefix) = body.strip_suffix(&format!("{}anol", super::plan::carbon_root(n)?)) {
                        parent = Some((
                            prefix.to_owned(),
                            ParentFamily::SaturatedCarbonChain,
                            n,
                            OrganicPrincipalAst::Alcohol { locant: 1 },
                            false,
                        ));
                        break;
                    }
                }
                // P-63.1.2: the suffix has its own explicit attachment locant.
                if let Some(stem) = body.strip_suffix("-ol") {
                    if let Some((before, locant)) = stem.rsplit_once('-') {
                        if let Some(prefix) = before.strip_suffix(&format!("{}an", super::plan::carbon_root(n)?))
                        {
                            let locant = locant
                                .parse::<usize>()
                                .map_err(|_| invalid("alcohol locant is not a single integer"))?;
                            parent = Some((
                                prefix.to_owned(),
                                ParentFamily::SaturatedCarbonChain,
                                n,
                                OrganicPrincipalAst::Alcohol { locant },
                                false,
                            ));
                            break;
                        }
                    }
                }
            }
        }
    }
    finish_selected_organic_ast(parent, body, carbonyl_spelling, parent_multiple_bonds,
        source_writing_qualified, alkyl, functional_ester, removed_h_sites, amine_charge,0)
}

// P-14/P-16/P-29: shared detachable-prefix grammar after the actual
// parent/suffix tokens have been recognized; no graph generator is consulted.
fn finish_selected_organic_ast(
    parent:Option<(String,ParentFamily,usize,OrganicPrincipalAst,bool)>,
    body:&str, carbonyl_spelling:Option<CarbonylParentSpelling>,
    parent_multiple_bonds:Vec<(usize,BondKind)>, source_writing_qualified:bool,
    alkyl:Option<ParsedCarbonResidueWord>, functional_ester:bool,
    removed_h_sites:Option<&[usize]>, amine_charge:usize, reserved_n_hydrogens:usize,
) -> Result<Option<OrganicNameAst>,NamingFailure> {
    let Some((prefix, family, carbons, principal, mut general_form)) = parent else {
        return Ok(None);
    };
    // P-21/P-12.4: unmodified large hydrocarbon words retain their
    // existing independent bare-parent owner. This mapped functional budget
    // must not intercept them merely because their numerical stem is known.
    if principal==OrganicPrincipalAst::Hydride&&prefix.is_empty()&&removed_h_sites.is_none()&&family==ParentFamily::SaturatedCarbonChain&&carbons>super::plan::MAPPED_ATOM_BUDGET {return Ok(None);}
    // P-14.5/P-62.2.2/P-16.6.2: directly interpret one supplied prefix
    // stream. Removing all N units first would destroy their order relative
    // to carbon prefixes, allowing a general parent to mask invalid citation.
    let mut nitrogen_children = Vec::new();
    // P-65.6.3.3.1/P-12: an acid spelling cannot confer qualification
    // on an inferior or General alcohol-side source child.
    let mut syntax_qualified = source_writing_qualified && alkyl.as_ref().is_none_or(|c|c.syntax_qualified);
    // P-65.1.5.2: systematic functional replacement of C1/C2/benzoic
    // roots does not inherit the General-only oxide root spelling.
    if functional_ester {general_form=false;}
    general_form |= alkyl.as_ref().is_some_and(|c|c.general_form);
    let mut citation_words = Vec::new();
    let mut carbon_units = Vec::new();
    let mut prefixes = Vec::new();
    let mut rest = prefix.as_str();
    while !rest.is_empty() {
        if super::amine_parser::starts_n_locant_unit(rest) {
            let parsed = match super::amine_parser::suffix_n_units(rest,matches!(principal,OrganicPrincipalAst::Polyamine {..})) {
                Ok(v) => v,
                Err(NamingFailure::Unsupported { .. }) => return Ok(None),
                Err(e) => return Err(e),
            };
            if parsed.nodes.iter().any(|n|matches!(n,super::amine_parser::AmineNSubstituentAst::Located {..}))
                && !matches!(principal,OrganicPrincipalAst::Amide {..}|OrganicPrincipalAst::ExternalAmide {..}|OrganicPrincipalAst::Polyamine {..}) {return Ok(None);}
            syntax_qualified &= parsed.syntax_qualified;
            general_form |= parsed.general_form;
            citation_words.extend(parsed.citation_words);
            nitrogen_children.extend(parsed.nodes);
            prefixes.extend(parsed.carbon_prefixes);
            let n_capacity=match &principal {OrganicPrincipalAst::Amide {count}=>2*count,OrganicPrincipalAst::ExternalAmide {locants}|OrganicPrincipalAst::Polyamine {locants}=>2*locants.len(),_=>3};
            if nitrogen_children.len() > n_capacity {
                return Err(invalid("N prefix count exceeds available suffix valences"));
            }
            rest = parsed.tail.strip_prefix('-').unwrap_or(parsed.tail);
            continue;
        }
        let (locants, word) = if rest.as_bytes()[0].is_ascii_digit() {
            let Some((numbers, tail)) = rest.split_once('-') else {
                return Err(invalid("prefix locants require a separator"));
            };
            // P-14.3/P-45.1: primed/component locants belong to other parent
            // grammars. A matching acid suffix alone does not make this simple
            // numeric-prefix parser authoritative for a multiplicative name.
            if numbers.chars().any(|c| !c.is_ascii_digit() && c != ',') {
                return Ok(None);
            }
            let locants = numbers
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid("invalid prefix locant list"))?;
            // P-14.3.5: actual attachment sites survive interpretation,
            // but descending written locant citation is not qualified syntax.
            syntax_qualified &= locants.windows(2).all(|w|w[0]<=w[1]);
            // P-14.3.1: source numeric locants retain written qualification.
            syntax_qualified &= numbers.split(',').zip(&locants).all(|(written,value)|written==value.to_string());
            (Some(locants), tail)
        } else {
            (None, rest)
        };
        // P-16.5.1.3.2: the source grouping depends on the selected
        // parent's actual substitutable positions, not its generated spelling.
        let unlocanted=locants.is_none() && sole_parent_prefix_position(&principal,carbons,family).is_some();
        let first_simple_after_peroxy=matches!(prefixes.as_slice(),[OrganicPrefixAst::PeroxyArm {..}])&&citation_words.len()==1;
        let later_simple=unlocanted && !citation_words.is_empty() && !first_simple_after_peroxy;
        // P-66.1.1.4.3: a complete amido source is the same actual
        // substituted N node with an acid-derived carbonyl child.
        if let Some(token)=super::plan::amido_prefix::parse_token(word,unlocanted)? {
            let positions=if let Some(ls)=locants {ls}else if let Some(l)=sole_parent_prefix_position(&principal,carbons,family) {vec![l;token.count]}else{return Err(unsupported("amido prefix requires actual parent locants"));};
            if positions.len()!=token.count {return Err(invalid("amido multiplier and locants disagree"));}
            syntax_qualified &= token.syntax_qualified;general_form |= token.general_form;citation_words.push(token.citation_word.clone());
            for locant in positions {prefixes.push(OrganicPrefixAst::SubstitutedAmino {locant,children:token.children.clone(),citation_word:token.citation_word.clone()});}
            rest=token.tail.strip_prefix('-').unwrap_or(token.tail);continue;
        }
        if let Some(token)=super::plan::carbamoyl_prefix::parse_token(word,unlocanted)? {
            let positions=if let Some(ls)=locants {ls}else if let Some(l)=sole_parent_prefix_position(&principal,carbons,family) {vec![l;token.count]}else{return Err(unsupported("carbamoyl prefix requires actual parent locants"));};
            if positions.len()!=token.count {return Err(invalid("carbamoyl count and locants disagree"));}
            syntax_qualified &= token.qualified;general_form |= token.general;
            citation_words.push(token.word.clone());
            for locant in positions {prefixes.push(OrganicPrefixAst::Carbamoyl {locant,children:token.children.clone(),citation_word:token.word.clone()});}
            rest=token.tail.strip_prefix('-').unwrap_or(token.tail);continue;
        }
        // P-65.6.3.2.3/P-16: retain the complete ester direction and
        // child grammar before an internal acyl/alkyl ending can match.
        if let Some(token)=super::plan::ester_prefix::parse_token(word,unlocanted)? {
            let positions=if let Some(ls)=locants {ls}else if let Some(l)=sole_parent_prefix_position(&principal,carbons,family) {vec![l;token.count]}else{return Err(unsupported("ester prefix requires actual parent locants"));};
            if positions.len()!=token.count {return Err(invalid("ester prefix multiplier and locants disagree"));}
            syntax_qualified &= token.qualified;general_form |= token.general;
            citation_words.push(token.word.clone());
            for locant in positions {prefixes.push(match &token.unit {
                super::plan::ester_prefix::SourceUnit::Alkoxycarbonyloxy(unit)=>OrganicPrefixAst::Alkoxycarbonyloxy {locant,unit:Box::new(unit.clone()),citation_word:token.word.clone()},
                super::plan::ester_prefix::SourceUnit::Alkoxycarbonyl(unit)=>OrganicPrefixAst::Alkoxycarbonyl {locant,unit:Box::new(unit.clone()),citation_word:token.word.clone()},
                super::plan::ester_prefix::SourceUnit::Acyloxy(source)=>OrganicPrefixAst::Acyloxy {locant,source:Box::new(source.clone()),citation_word:token.word.clone()},
            });}
            rest=token.tail.strip_prefix('-').unwrap_or(token.tail);continue;
        }
        // P-65.1.5.1/P-65.2.1.6: a localized compound prefix
        // carries both atoms, including which one holds the hydrogen.
        if matches!(principal,OrganicPrincipalAst::Acid|OrganicPrincipalAst::Polyacid {..}) {
            let mut localized=None;
            for (count,m) in super::orthography::source_multipliers(word) {
                let Some(text)=word.strip_prefix(m) else{continue;};
                let Some((inner,tail,mark))=super::orthography::split_source_enclosure(text).map_err(|m|invalid(&m))? else{continue;};
                if matches!(inner,"sulfanyloxy"|"hydroxysulfanyl"){
                    let p=if inner=="sulfanyloxy"{8}else{16};
                    localized=Some((count,m,inner,tail,mark,0,p,None,false));break;
                }
                if let Some((d,s,t,general))=super::p65_carbonic::peroxy_source(inner) {
                    localized=Some((count,m,inner,tail,mark,d,s,Some(t),general));break;
                }
                if let Some((d,s,general))=super::p65_carbonic::localized_source(inner) {
                    localized=Some((count,m,inner,tail,mark,d,s,None,general));break;
                }
            }
            if let Some((count,m,inner,tail,mark,double,single,distal,general))=localized {
                let positions=if let Some(ls)=locants {ls}
                    else if let Some(l)=sole_parent_prefix_position(&principal,carbons,family) {vec![l;count]}
                    else{return Err(unsupported("compound carboxy prefix requires a locant"));};
                if positions.len()!=count{return Err(invalid("compound carboxy locant count"));}
                syntax_qualified&=mark==super::plan::derived_residue_marks(inner).0&&super::alkane::prefix_multiplier(count,true).as_deref()==Some(m);
                general_form|=general;
                citation_words.push(inner.to_owned());
                for locant in positions {prefixes.push(if double==0 {OrganicPrefixAst::PeroxyArm{locant,proximal:single}}
                else if let Some(t)=distal {
                    OrganicPrefixAst::PeroxyAcyl{locant,elements:[double,single,t],word:inner.into()}
                }else{OrganicPrefixAst::ChalcogenCarboxy{locant,double,single,word:inner.into()}});}
                rest=tail.strip_prefix('-').unwrap_or(tail);continue;
            }
        }
        // P-64.5.1/P-65.1.7/P-16: reuse the independently interpreted
        // acid-reference/free-valence child, never an enumerated whole graph.
        if let Some((tail,count,source,citation_word,qualified))=acyl_prefix_token(word,later_simple,unlocanted)? {
            let positions=if let Some(ls)=locants {ls}
                else if let Some(l)=sole_parent_prefix_position(&principal,carbons,family) {vec![l;count]}
                else {return Err(unsupported("acyl prefix requires its actual parent locants"));};
            if positions.len()!=count {return Err(invalid("acyl multiplier and locants disagree"));}
            citation_words.push(citation_word.clone());syntax_qualified &= qualified;
            general_form |= source.reference.general;
            for locant in positions {prefixes.push(OrganicPrefixAst::Acyl {locant,source:Box::new(source.clone()),citation_word:citation_word.clone()});}
            rest=tail.strip_prefix('-').unwrap_or(tail);continue;
        }
        // P-62.2.3/P-16.3/.5: parse a complete nested amino unit before
        // looking for its simple carbon-prefix vocabulary. No renderer is used.
        // P-46.0/P-16: parse a complete carbon branch before simple
        // characteristic prefixes. Explicit parent locants remain structural.
        if let Some((tail,count,unit,citation_word,child_qualified,child_general))=carbon_branch_token(word,later_simple,unlocanted)? {
            // P-44/P-46/P-29: rooted hydrides carry explicit free-valence
            // constraints; functional acyclic mothers have mapping-based source
            // qualification. Unsuffixed hydrides and ring grammars remain separate.
            // P-66.6.1.1.3/.1.3: external-aldehyde ring mothers now
            // own the same typed carbon children and physical map proof.
            let mapped_ring=matches!(principal,OrganicPrincipalAst::Amine {..}|OrganicPrincipalAst::Polyamine {..}|OrganicPrincipalAst::Ketone {..})&&matches!(family,ParentFamily::SaturatedCarbonRing|ParentFamily::BenzeneParent|ParentFamily::AnilineParent)
                // P-65.1.1.1/P-66.1.1.3.5: retained benzoic acid
                // and benzamide permit ordinary mapped carbon substitution.
                // P-65.6.3.3.1: esterification retains the benzoic
                // parent's carbon prefixes and their ring positions.
                ||matches!(principal,OrganicPrincipalAst::Acid|OrganicPrincipalAst::Ester {carrier:8,double_chalcogen:8,..})&&family==ParentFamily::BenzoicParent
                ||matches!(principal,OrganicPrincipalAst::Ester {..})&&matches!(family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing)
                ||matches!(principal,OrganicPrincipalAst::Amide {..})&&family==ParentFamily::BenzamideParent
                ||removed_h_sites.is_some()&&matches!(family,ParentFamily::SaturatedCarbonRing|ParentFamily::BenzeneParent)
                ||principal.external_locants().is_some()
                && matches!(family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing|ParentFamily::BenzeneParent)
                ||family==ParentFamily::PhenolParent&&principal==(OrganicPrincipalAst::Alcohol {locant:1})
                ||matches!(family,ParentFamily::SaturatedChalcogenRing {..}|ParentFamily::SaturatedNitrogenRing|ParentFamily::MancudeDioneRing {..})
                ||matches!(principal,OrganicPrincipalAst::Alcohol {..}|OrganicPrincipalAst::Polyol {..})&&matches!(family,ParentFamily::SaturatedCarbonRing|ParentFamily::BenzeneParent);
            if !matches!(family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)&&!mapped_ring
                &&!(principal==OrganicPrincipalAst::Hydride&&matches!(family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)) {return Ok(None);}
            // P-66.1.1.3: retained dimethylformamide and related source
            // grammars must retain applicability; this numeric C-prefix
            // grammar cannot seize their unlocanted retained N words.
            let positions=if let Some(positions)=locants {
                if sole_parent_prefix_position(&principal,carbons,family).is_some() {general_form=true;}
                positions
            } else if let Some(position)=sole_parent_prefix_position(&principal,carbons,family) {
                // P-14.3.4.6: e.g. methylpropanedinitrile has one
                // substitutable skeletal position; keep the actual attachment.
                vec![position;count]
            } else if let OrganicPrincipalAst::CyclicPseudoketone {locants,..}=&principal
                && count>1 && prefixes.is_empty() && carbon_units.is_empty() && tail.is_empty()
                && matches!(&unit,MononuclearSubstituentAst::Hydrocarbyl {order:crate::graph::FreeValenceOrderV1::Single,..}) {
                let sites=(1..=carbons).flat_map(|i|std::iter::repeat_n(i,cyclic_hydrogen_count(family,locants,i).saturating_sub(usize::from(matches!(family,ParentFamily::MancudeDioneRing {..})&&matches!(i,3|4))))).collect::<Vec<_>>();
                if sites.len()!=count {return Ok(None);}
                sites
            } else if principal==OrganicPrincipalAst::Hydride&&removed_h_sites.is_none()
                &&(matches!(family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)||carbons==2)
                &&count==1&&prefixes.is_empty()&&carbon_units.is_empty()&&tail.is_empty() {vec![1]}
            else if let Some(sites)=removed_h_sites.or_else(||(principal==OrganicPrincipalAst::Hydride&&matches!(family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)).then_some(&[][..])).filter(|_|prefixes.is_empty()&&carbon_units.is_empty()&&count>1)
                && matches!(&unit,MononuclearSubstituentAst::Phenyl|MononuclearSubstituentAst::CarbonRing {..}|MononuclearSubstituentAst::Hydrocarbyl {order:crate::graph::FreeValenceOrderV1::Single,..}) {
                let sites=reserved_parent_hydrogen_positions(carbons,family,sites).ok_or_else(||invalid("root operation removes too many parent H"))?;
                if sites.len()!=count {return Ok(None);}sites
            } else if carbonyl_spelling==Some(CarbonylParentSpelling::Acetone) && count==1
                && tail.is_empty() && prefixes.is_empty() && carbon_units.is_empty() {
                // P-14.3.4.3: one kind of substitutable H in the symmetric
                // retained parent. This proves only one complete modifier.
                vec![1]
            } else {return Ok(None);};
            if positions.len()!=count || positions.iter().any(|l|*l==0||*l>carbons) {return Err(invalid("carbon branch count or locants outside parent"));}
            citation_words.push(citation_word.clone());
            for locant in positions {prefixes.push(OrganicPrefixAst::CarbonChild {locant,unit:Box::new(unit.clone()),citation_word:citation_word.clone()});}
            // P-12/P-46: child source properties do not come from its renderer.
            syntax_qualified &= child_qualified;
            general_form |= child_general;
            rest=tail.strip_prefix('-').unwrap_or(tail);
            continue;
        }
        if let Some(parsed) = super::amine_parser::amino_prefix_token(word,later_simple)? {
            syntax_qualified &= parsed.syntax_qualified;
            general_form |= parsed.general_form;
            citation_words.push(parsed.citation_word.clone());
            carbon_units.push(ParsedCarbonPrefixUnit {
                kind:CarbonPrefixKind::Simple,
                locants, count: parsed.count, atomic_number: 7,
                alkoxy_carbons: None, oxo_ligands: None,
                amino_children: Some((parsed.children, parsed.citation_word)),
            });
            rest = parsed.tail.strip_prefix('-').unwrap_or(parsed.tail);
            if parsed.tail == "-" { return Err(invalid("dangling amino prefix separator")); }
            continue;
        }
        let mut matched = None;
        // P-68.3.1.1.1.5/P-66.1.1.4.3: the carrier is O and
        // its outward root is N; a carbon-residue AST cannot represent it.
        if let Some(token)=super::plan::chalcogen_residue::aminooxy_source(word)? {
            let positions=if let Some(locs)=locants {
                if locs.len()!=token.count{return Err(invalid("aminooxy count and locants disagree"));}
                // P-14.3.4.6: source structure remains available, but an
                // explicit unique substitution locant is not preferred.
                if sole_parent_prefix_position(&principal,carbons,family).is_some(){general_form=true;}
                locs
            }
                else if let Some(position)=sole_parent_prefix_position(&principal,carbons,family){vec![position;token.count]}
                else{return Err(unsupported("aminooxy prefix requires explicit parent locants"));};
            // P-16.2.4.1(b): a following locant needs its separator;
            // a terminal parent word must not acquire a dangling one.
            let missing_separator=token.tail.chars().next().is_some_and(|c|c.is_ascii_digit());
            let sole_aminooxy=carbons==1 && matches!(principal,OrganicPrincipalAst::Ketone {..}) && token.children.is_empty();
            syntax_qualified &= (if sole_aminooxy {word.starts_with("aminooxy") && token.count==1} else {token.qualified})
                && token.tail!="-" && !missing_separator;
            general_form |=token.general;citation_words.push(token.citation_word.into());
            for locant in positions {prefixes.push(OrganicPrefixAst::AminoOxy {locant,children:token.children.clone(),citation_word:token.citation_word.into()});}
            rest=token.tail.strip_prefix('-').unwrap_or(token.tail);continue;
        }
        // P-63.2.2/P-16: retain the rooted child AST and actual carrier,
        // including inner unsaturation and attachment locants.
        if let Some(token)=super::plan::chalcogen_residue::parse_parent_token(word,later_simple,locants.as_ref().map(Vec::len))? {
            let positions=if let Some(locs)=locants {
                if locs.len()!=token.count {return Err(invalid("chalcogen prefix count and locants disagree"));}
                if sole_parent_prefix_position(&principal,carbons,family).is_some() {general_form=true;}
                locs
            } else if let Some(position)=sole_parent_prefix_position(&principal,carbons,family) {vec![position;token.count]}
                // P-14.3.4.2(b,c): unlike unique-position parents,
                // equivalent positions permit omission only for one
                // complete substituent, never an ambiguous polysubstitution.
                else if principal==OrganicPrincipalAst::Hydride && parent_multiple_bonds.is_empty()
                    && (matches!(family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)
                        || (family==ParentFamily::SaturatedCarbonChain&&carbons==2))
                    && token.count==1 && token.tail.is_empty() && prefixes.is_empty() && carbon_units.is_empty() {vec![1]}
                else {return Err(unsupported("chalcogen prefix requires explicit parent locants"));};
            syntax_qualified &= token.qualified;
            general_form |= token.general;
            citation_words.push(token.citation_word.into());
            for locant in positions {prefixes.push(OrganicPrefixAst::ChalcogenEther {locant,atomic_number:token.atomic_number,unit:Box::new(token.unit.clone()),citation_word:token.citation_word.into()});}
            rest=token.tail.strip_prefix('-').unwrap_or(token.tail);
            continue;
        }
        // P-16.3.2/.4(c)/.6: outer multiplicity applies to the complete
        // enclosed group. It never alters the internal ligand counts.
        let framed = std::iter::once((1, ""))
            .chain((2..=20).flat_map(|n| [(n, MULTIPLIERS[n]), (n, COMPLEX_MULTIPLIERS[n])]));
        for (count, multiplier) in framed {
            if let Some(inner) = word
                .strip_prefix(multiplier)
                .and_then(|s| s.strip_prefix('('))
            {
                if let Some((unit, tail)) = inner.split_once(')') {
                    if let Some((length, halogen, ligands)) =
                        super::p67_prefixes::parse_halogen_chalcogen_token(unit)
                    {
                        if length == unit.len() {
                            matched = Some((tail, count, halogen, None, Some(ligands), unit));
                            break;
                        }
                    }
                }
            }
        }
        // P-67.1.4.5/Table 5.1: parse the complete compulsory group before
        // simple halo words (chlorosyl must not become chloro + syl).
        // Internal chalcogen counts are distinct from an outer multiplier.
        for count in 1..=20 {
            if matched.is_some() {
                break;
            }
            if let Some(token) = word.strip_prefix(MULTIPLIERS[count]) {
                if let Some((length, halogen, ligands)) =
                    super::p67_prefixes::parse_halogen_chalcogen_token(token)
                {
                    matched = Some((
                        &token[length..],
                        count,
                        halogen,
                        None,
                        Some(ligands),
                        &token[..length],
                    ));
                    break;
                }
            }
        }
        // P-63.2.2.2: retained simple alkoxy prefixes carry their own carbon size.
        for (base, z, alkoxy_carbons) in [
            ("bromo", 35, None),
            ("chloro", 17, None),
            ("fluoro", 9, None),
            ("iodo", 53, None),
            ("hydroxyimino", 7, None),
            ("hydroxy", 8, None),
            ("oxo", 8, None),     // P-41/P-66.5.2: actual C=O below the suffix.
            ("sulfanylidene",16,None), // P-65.6.3.3.7.1: actual C=S.
            ("selanylidene",34,None),
            ("tellanylidene",52,None),
            ("sulfanyl",16,None),("selanyl",34,None),("tellanyl",52,None),
            ("nitro", 7, None),
            ("amino", 7, None),   // P-62.2.3: subordinate NH2 attachment.
            ("carboxy", 6, None), // P-65.6.2.3.1: complete free COOH prefix.
            ("carbononitridoyl", 6, None), // P-65.2.2: General synonym of cyano.
            ("cyano", 6, None),   // P-66.5.1.1.4: complete external C#N.
            ("methoxy", 8, Some(1)),
            ("ethoxy", 8, Some(2)),
            ("propoxy", 8, Some(3)),
            ("butoxy", 8, Some(4)),
        ] {
            if matched.is_some() {
                break;
            }
            if base=="hydroxyimino" && !matches!(principal,OrganicPrincipalAst::Acid|OrganicPrincipalAst::Polyacid {..}|OrganicPrincipalAst::Ester {..}) {continue;}
            if matches!(base,"sulfanyl"|"selanyl"|"tellanyl")&&!matches!(principal,OrganicPrincipalAst::Acid|OrganicPrincipalAst::Polyacid {..}) {continue;}
            if base=="nitro" {
                let aryl=family==ParentFamily::BenzeneParent && removed_h_sites.is_some();
                let acid=family==ParentFamily::BenzoicParent && matches!(principal,
                    OrganicPrincipalAst::Acid|OrganicPrincipalAst::Ester {carrier:8,double_chalcogen:8,..});
                if !aryl && !acid {continue;}
            }
            for (count,term) in super::orthography::source_multipliers(word) {
                // P-16.3.5(a): a substituted imino group uses bis/tris.
                // Preserve a readable basic multiplier as unqualified syntax.
                let correct=super::alkane::prefix_multiplier(count,base=="hydroxyimino").as_deref()==Some(term);
                if !correct && (base!="hydroxyimino" || super::alkane::prefix_multiplier(count,false).as_deref()!=Some(term)) {continue;}
                let Some(text)=word.strip_prefix(term) else {continue;};
                let framed=super::orthography::split_source_enclosure(text).map_err(|m|invalid(&m))?;
                let candidate=if let Some((inner,tail,mark))=framed {
                    (inner==base).then_some((tail,Some(mark)))
                }else{text.strip_prefix(base).map(|tail|(tail,None))};
                if let Some((tail,mark))=candidate {
                    // P-16.5.1.3.1/.3.2: source interpretation preserves
                    // even nonpreferred marks, but only the required form qualifies.
                    syntax_qualified &= correct && mark.is_some()==(later_simple||base=="hydroxyimino") && mark.is_none_or(|c|c=='(');
                    matched=Some((tail,count,z,alkoxy_carbons,None,base));break;
                }
            }
            if matched.is_some() {
                break;
            }
        }
        let Some((tail, count, z, alkoxy_carbons, oxo_ligands, citation_word)) = matched else {
            return Ok(None);
        }; // other prefix families retain their legacy parser
        general_form |= citation_word == "carbononitridoyl";
        citation_words.push(citation_word.to_owned());
        carbon_units.push(ParsedCarbonPrefixUnit {
            kind:match citation_word {
                "cyano"|"carbononitridoyl"=>CarbonPrefixKind::Cyano,
                "oxo"|"sulfanylidene"|"selanylidene"|"tellanylidene"=>CarbonPrefixKind::Oxo,
                "hydroxyimino"=>CarbonPrefixKind::Hydroxyimino,
                "nitro"=>CarbonPrefixKind::Nitro,
                _=>CarbonPrefixKind::Simple,
            },
            locants,
            count,
            atomic_number: z,
            alkoxy_carbons,
            oxo_ligands,
            amino_children: None,
        });
        // P-14.3.4.6: concatenated unlocanted units also apply to a
        // two-carbon retained parent whose only substitutable site is carbon2.
        // P-14.3.4/P-64.2.1.2: lexical reading of an omitted-locant
        // retained prefix stream does not prove a unique site allocation.
        let omitted_locant_prefix_stream=sole_parent_prefix_position(&principal,carbons,family).is_some()
            || carbonyl_spelling==Some(CarbonylParentSpelling::Acetone);
        if !tail.is_empty() && !tail.starts_with('-') && carbons != 1 && !omitted_locant_prefix_stream {
            return Ok(None);
        }
        rest = tail.strip_prefix('-').unwrap_or(tail);
        if tail == "-" {
            return Err(invalid("dangling prefix separator"));
        }
    }
    // P-14.5.1/.2/.4: compare actual source group words, preserving internal
    // multiplicity/locants and ignoring only already-parsed outer multiplicity.
    // This qualifies supplied syntax, not structural parsing or PIN selection.
    syntax_qualified &= citation_words.windows(2).all(|pair| {
        !super::preferred::compare_iupac_alphanumerical_names(&pair[0], &pair[1]).is_gt()
    });
    // P-16.3.1/.3(b): identical complete prefixes are one multiplied
    // unit, including a joint C/N locant list. Separate source units still
    // determine connectivity but do not inherit preferred spelling status.
    syntax_qualified &= citation_words.windows(2).all(|pair|pair[0]!=pair[1]);
    let amide=matches!(principal,OrganicPrincipalAst::Amide {..}|OrganicPrincipalAst::ExternalAmide {..});
    if !nitrogen_children.is_empty() && !matches!(principal, OrganicPrincipalAst::Amine { .. }|OrganicPrincipalAst::Polyamine {..})&&!amide {
        return Err(unsupported(
            "N-substituted polyamine or non-amine suffix requires site-specific grammar",
        ));
    }
    if nitrogen_children.iter().any(|n|matches!(n,super::amine_parser::AmineNSubstituentAst::Located {..})) {
        if !amide&&!matches!(principal,OrganicPrincipalAst::Polyamine {..}) {return Err(unsupported("indexed N locants require actual suffix sites"));}
        let count=match &principal {OrganicPrincipalAst::Amide {count}=>*count,OrganicPrincipalAst::ExternalAmide {locants}|OrganicPrincipalAst::Polyamine {locants}=>locants.len(),_=>unreachable!()};
        syntax_qualified &= count>1;
    }
    // P-62.2.2/P-62.6.1/P-14.3.4.5: keep the complete mother N
    // substitution state. R groups have their own already-bound source units.
    let nitrogen_hydrogens = match &principal {
        OrganicPrincipalAst::Amide {count}=>(2*count).checked_sub(nitrogen_children.len()).ok_or_else(||invalid("amide N children exceed actual hydrogen capacity"))?,
        OrganicPrincipalAst::ExternalAmide {locants}=>(2*locants.len()).checked_sub(nitrogen_children.len()).ok_or_else(||invalid("external amide N children exceed actual H capacity"))?,
        OrganicPrincipalAst::Amine { .. } => (2 + amine_charge)
            .checked_sub(reserved_n_hydrogens).ok_or_else(||invalid("reserved N free valences exceed capacity"))?
            .checked_sub(nitrogen_children.len())
            .ok_or_else(|| invalid("N-child count exceeds its actual valence"))?,
        OrganicPrincipalAst::Polyamine { locants } => (2*locants.len()).checked_sub(nitrogen_children.len()).ok_or_else(||invalid("polyamine N children exceed available H capacity"))?,
        _ => 0,
    };
    // P-14.3.4.3/.5/P-12.4: terminal symmetry proves one modifier,
    // not two-to-four unlocanted halogen replacements. Allocating these
    // on one vs both methyl ends yields nonisomorphic complete structures.
    if carbonyl_spelling==Some(CarbonylParentSpelling::Acetone) && prefixes.is_empty()
        && carbon_units.iter().all(|u|u.locants.is_none() && matches!(u.atomic_number,9|17|35|53)
            && u.oxo_ligands.is_none() && u.amino_children.is_none() && u.kind==CarbonPrefixKind::Simple)
        && (2..=4).contains(&carbon_units.iter().map(|u|u.count).sum::<usize>()) {
        return Err(NamingFailure::Ambiguous {message:"P-14.3.4/P-64.2.1.2: omitted retained-acetone prefix locants allow distinct allocations across its two methyl ends".into()});
    }
    let carbon_unit_count = carbon_units.len();
    for (index, unit) in carbon_units.into_iter().enumerate() {
        let ParsedCarbonPrefixUnit {
            kind,
            locants,
            count,
            atomic_number: z,
            alkoxy_carbons,
            oxo_ligands,
            amino_children,
        } = unit;
        let last_carbon_unit = index + 1 == carbon_unit_count;
        // P-14.3.3/.4.3/.4.4/.4.5: C-H saturation is insufficient if
        // an unassigned mother N-H can instead be substituted. Full N/C
        // allocation is not implemented here; do not silently select C-only.
        if locants.is_none() && nitrogen_hydrogens > 0 {
            return Err(unsupported(
                "omitted prefix locants require complete nitrogen/carbon site assignment; remaining N-H prevents a C-only uniqueness proof",
            ));
        }
        let positions = if let Some(locants) = locants {
            if locants.len() != count {
                return Err(invalid("prefix multiplier and locant count disagree"));
            }
            locants
        } else if carbonyl_spelling==Some(CarbonylParentSpelling::Acetone)
            && carbon_unit_count==1 && count==1 && prefixes.is_empty() {
            // P-14.3.4.3: all six parent H are one symmetry class for
            // monosubstitution; two modifiers would require an allocation.
            vec![1]
        } else if carbons == 1 && family == ParentFamily::SaturatedCarbonChain {
            vec![1; count]
        } else if let Some(sites) = removed_h_sites {
            // P-14.3.4.5: complete uniform substitution is structurally
            // determined after reserving each actually removed suffix H.
            let positions=reserved_parent_hydrogen_positions(carbons,family,sites).ok_or_else(||invalid("suffix removes too many parent hydrogens"))?;
            if prefixes.is_empty()&&last_carbon_unit&&count>1&&positions.len()==count {positions}
            else {return Err(unsupported("omitted prefix locants require equivalence of the complete suffix-bearing structure"));}
        } else if principal==OrganicPrincipalAst::Hydride&&removed_h_sites.is_none()&&matches!(family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)
            &&count==1&&carbon_unit_count==1&&prefixes.is_empty() {vec![1]}
        else if carbons == 2 && count == 1 && principal == OrganicPrincipalAst::Hydride {
            // P-14.3.4.2(b): a monosubstituted homogeneous two-atom chain.
            vec![1]
        } else if let Some(position)=sole_parent_prefix_position(&principal,carbons,family) {
            // P-14.3.4.6/P-65.1.1: the acetic parent has one substitutable
            // skeletal position. P-14.3.4.6 is independent of whether the
            // acid reference spelling is retained or General systematic; its
            // source designation remains a separate AST property.
            vec![position; count]
        } else if carbons==3 && matches!(principal,OrganicPrincipalAst::Polyacid {external:false,..}) {
            // P-14.3.4.3: actual carbon2 is the sole carbon substitution site.
            vec![2;count]
        } else if count > 1 && last_carbon_unit && prefixes.is_empty() {
            // P-14.3.4.5: an unlocanted uniform prefix must occupy every carbon H.
            let capacity = (1..=carbons)
                .map(|i| {
                    let mut h = if matches!(
                        family,
                        ParentFamily::BenzoicParent | ParentFamily::BenzamideParent | ParentFamily::AnilineParent | ParentFamily::PhenolParent
                    ) {
                        usize::from(i != 1)
                    } else if family == ParentFamily::BenzeneParent {
                        1
                    } else if let OrganicPrincipalAst::CyclicPseudoketone {locants,..}=&principal {
                        cyclic_hydrogen_count(family,locants,i)
                    } else if family==ParentFamily::SaturatedCarbonRing {2
                    } else if carbons == 1 {
                        4
                    } else if i == 1 || i == carbons {
                        3
                    } else {
                        2
                    };
                    // P-66.6.1.1.3/P-14.3.4.5: each external CHO
                    // consumes one actual ring-carbon H, not two ring valences.
                    if let Some(locants)=principal.external_locants() {h=h.saturating_sub(locants.iter().filter(|l|**l==i).count());}
                    // P-14.3.4.5/P-62.2.4.1.2: all principal NH2
                    // attachments consume carbon H before exhaustive prefixes.
                    if let OrganicPrincipalAst::Polyamine { ref locants } = principal {
                        h = h.saturating_sub(locants.iter().filter(|&&n| n == i).count());
                    }
                    if matches!(family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain) {
                        match principal {
                            OrganicPrincipalAst::Alcohol { locant }
                            | OrganicPrincipalAst::Amine { locant }
                                if i == locant =>
                            {
                                h -= 1
                            }
                            OrganicPrincipalAst::Acid | OrganicPrincipalAst::Ester { .. }
                                if i == 1 =>
                            {
                                h = usize::from(carbons == 1)
                            }
                            // P-64/P-66.6: suffix oxygen consumes two C valences.
                            OrganicPrincipalAst::Ketone {ref locants}|OrganicPrincipalAst::Aldehyde {ref locants} if locants.contains(&i)=>h=h.saturating_sub(2),
                            OrganicPrincipalAst::Nitrile if i==1 => h=usize::from(carbons==1),
                            OrganicPrincipalAst::Amide {count} if i==1 || count==2&&i==carbons => h=usize::from(carbons==1),
                            OrganicPrincipalAst::Dinitrile if i==1||i==carbons => h=0,
                            OrganicPrincipalAst::Polyacid {ref locants,external}=>{
                                if !external&&locants.contains(&i) {h=0;}
                            }
                            _ => (),
                        }
                    };
                    // P-14.3.4.5/P-31.1: exhaustive prefixes replace only
                    // hydrogens actually available after parent multiple bonds.
                    for &(lower,kind) in &parent_multiple_bonds {
                        if i==lower || i==lower+1 {
                            h=h.saturating_sub(if kind==BondKind::Double {1}else{2});
                        }
                    }
                    vec![i; h]
                })
                .flatten()
                .collect::<Vec<_>>();
            if capacity.len() != count {
                return Err(invalid(
                    "omitted prefix locants do not describe complete uniform substitution",
                ));
            }
            capacity
        } else {
            return Err(unsupported(
                "omitted prefix locants outside C1 or complete uniform substitution",
            ));
        };
        for locant in positions {
            if locant == 0 || locant > carbons {
                return Err(invalid("prefix locant outside the parent"));
            }
            prefixes.push(if kind==CarbonPrefixKind::Oxo {if z==8 {OrganicPrefixAst::Oxo {locant}}
                else {OrganicPrefixAst::Chalcogenylidene {locant,atomic_number:z}}}
            else if kind==CarbonPrefixKind::Hydroxyimino {OrganicPrefixAst::Hydroxyimino {locant}}
            else if kind==CarbonPrefixKind::Nitro {OrganicPrefixAst::Nitro {locant}}
            else if kind==CarbonPrefixKind::Cyano {OrganicPrefixAst::Cyano {locant}}
            else if let Some((children, citation_word)) = &amino_children {
                if children.is_empty() {
                    OrganicPrefixAst::Amino { locant }
                } else {
                    OrganicPrefixAst::SubstitutedAmino { locant,
                        children: children.clone(), citation_word: citation_word.clone() }
                }
            } else if let Some(ligands) = &oxo_ligands {
                OrganicPrefixAst::HalogenChalcogen {
                    locant,
                    atomic_number: z,
                    ligands: ligands.clone(),
                }
            } else if let Some(carbons) = alkoxy_carbons {
                OrganicPrefixAst::Alkoxy { locant, carbons }
            } else if z == 6 {
                OrganicPrefixAst::Carboxy { locant }
            } else if z == 7 {
                OrganicPrefixAst::Amino { locant }
            } else if matches!(z,16|34|52) {
                OrganicPrefixAst::ChalcogenHydride {locant,atomic_number:z}
            } else if z == 8 {
                OrganicPrefixAst::Hydroxy { locant }
            } else {
                OrganicPrefixAst::Halogen {
                    locant,
                    atomic_number: z,
                }
            });
        }
    }
    // P-14.3.3: a general two-carbon alcohol spelling omits the suffix locant
    // even though its halo prefix requires locants. This is legal, but not PIN.
    if matches!(principal, OrganicPrincipalAst::Alcohol { .. })
        && carbons == 2
        && !prefixes.is_empty()
        && body.ends_with("ethanol")
        && prefix.as_bytes().first().is_some_and(u8::is_ascii_digit)
    {
        general_form = true;
    }
    // P-66.5.1.3.1: oxo-nitrile forms remain legal general names even
    // though class seniority selects an acyl cyanide PIN. Do not borrow that
    // qualification for an unreviewed extra heteroattachment at the oxo site.
    if alpha_oxo_nitrile(&principal,carbons,&prefixes)
        && prefixes.iter().filter_map(|p|if let OrganicPrefixAst::Oxo {locant}=p {Some(*locant)}else{None})
            .all(|site|prefixes.iter().all(|p|matches!(p,OrganicPrefixAst::Oxo {..}) || organic_prefix_word_locant(p).1!=site)) {
        general_form=true;
    }
    // P-14.3.5: written site citation is not a sorted comparison key.
    // Preserve a real graph but do not qualify a descending suffix list.
    if let OrganicPrincipalAst::Ketone {ref locants}|OrganicPrincipalAst::Aldehyde {ref locants}=principal {
        syntax_qualified &= locants.windows(2).all(|w|w[0]<w[1]);
    }
    // P-66.6.1.1.3/P-14.3.5: repeated carrier locants are required
    // for distinct external groups at the same saturated ring atom.
    if let OrganicPrincipalAst::ExternalAldehyde {ref locants}|OrganicPrincipalAst::Polyol {ref locants}=principal {syntax_qualified &= locants.windows(2).all(|w|w[0]<=w[1]);}
    if principal==OrganicPrincipalAst::Hydride&&removed_h_sites.is_none()
        &&(matches!(family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)||carbons<=2)
        &&prefixes.len()==1&&prefix.chars().next().is_some_and(|c|c.is_ascii_digit()) {syntax_qualified=false;}
    // P-14.3.4.5: complete uniform substitution omits outer parent
    // locants; child locants inside its enclosure are a separate claim.
    if principal==OrganicPrincipalAst::Hydride&&removed_h_sites.is_none()&&matches!(family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)
        &&prefix.chars().next().is_some_and(|c|c.is_ascii_digit()) {
        let words=prefixes.iter().map(organic_prefix_word_locant).map(|(w,_)|w).collect::<std::collections::BTreeSet<_>>();
        let single=prefixes.iter().all(|p|match p {OrganicPrefixAst::Halogen {..}=>true,OrganicPrefixAst::CarbonChild {unit,..}=>matches!(unit.as_ref(),MononuclearSubstituentAst::Phenyl|MononuclearSubstituentAst::CarbonRing {..}|MononuclearSubstituentAst::Hydrocarbyl {order:crate::graph::FreeValenceOrderV1::Single,..}),_=>false});
        if single&&words.len()==1&&prefixes.len()==if family==ParentFamily::BenzeneParent {carbons}else{2*carbons} {syntax_qualified=false;}
    }
    // P-65.1.1.1: systematic amino/oxo expansions of this actual C2
    // parent are General. P-65.1.6.2 instead selects the actual
    // anilino + oxo operation on free acids, including the C2 case.
    let anilic=principal==OrganicPrincipalAst::Acid&&prefixes.iter().any(|p|
        matches!(p,OrganicPrefixAst::SubstitutedAmino {locant:2,children,..} if super::plan::carbamoyl_prefix::anilic_children(children)));
    if !anilic&&carbons==2&&matches!(principal,OrganicPrincipalAst::Acid|OrganicPrincipalAst::Ester {..})
        &&prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::Oxo {locant:2}))
        &&prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::Amino {locant:2}|OrganicPrefixAst::SubstitutedAmino {locant:2,..})) {general_form=true;}
    let ast = OrganicNameAst {
        carbonyl_spelling,
        source_method:OrganicSourceMethod::Substitutive,
        family,
        carbons,
        parent_multiple_bonds,
        principal,
        prefixes,
        nitrogen_children,
        general_form,
        unqualified_syntax: !syntax_qualified,
    };
    Ok(Some(ast))
}

// P-41/P-64.5.2.1: external suffixes occupy real ring carbon
// positions; oxo units stay in the independently parsed prefix stream.
pub(crate) fn cyclic_acid_ast(prefix:&str,size:usize,z:u8,locants:Vec<usize>)
    ->Result<Option<OrganicNameAst>,NamingFailure> {
    let family=if z==7 {ParentFamily::SaturatedNitrogenRing}else{ParentFamily::SaturatedChalcogenRing {atomic_number:z}};
    finish_selected_organic_ast(Some((prefix.into(),family,size,OrganicPrincipalAst::Polyacid {locants,external:true},false)),
        "",None,vec![],true,None,false,None,0,0)
}

// P-22/P-64.5/.6/P-65.6.3.5: reuse the detachable-prefix grammar on
// an actual typed cyclic parent, never a fictitious chain/name projection.
pub(crate) fn cyclic_pseudoketone_ast(prefix:&str,size:usize,ring_element:u8,locants:&[usize],double_chalcogen:u8,mancude:bool)
    ->Result<Option<OrganicNameAst>,NamingFailure> {
    finish_selected_organic_ast(Some((prefix.into(),if mancude {ParentFamily::MancudeDioneRing {atomic_number:ring_element}}else if ring_element==7 {ParentFamily::SaturatedNitrogenRing}else{ParentFamily::SaturatedChalcogenRing {atomic_number:ring_element}},size,
        OrganicPrincipalAst::CyclicPseudoketone {locants:locants.to_vec(),double_chalcogen},false)),"",None,if mancude {vec![(3,BondKind::Double)]}else{vec![]},true,None,false,None,0,0)
}

// P-62.2.1.1.1/.3: anilino shares aniline's actual ring/N prefix
// grammar, with one original N-H reserved for attachment to the senior parent.
// This is direct AST construction, independent of any generated name.
pub(crate) fn anilino_children(prefix:&str)->Result<Option<(Vec<super::amine_parser::AmineNSubstituentAst>,bool,bool)>,NamingFailure> {
    use super::amine_parser::AmineNSubstituentAst;
    // P-14.3.4.5: a single exhaustive carbon modifier replaces every
    // original available H, including the remaining N-H. No allocation is
    // guessed for a partial count or a stream with other kinds of modifier.
    let exhaustive=if let Some((tail,count,unit,word,qualified,general))=carbon_branch_token(prefix,false,true)? {
        if tail.is_empty()&&count==6 {
            let Some(n)=super::amine_parser::source_carbon_group(&word)? else{return Ok(None);};
            Some((unit,word,n,qualified,general))
        }else{None}
    }else{None};
    let omitted=exhaustive.is_some();
    let selected_prefix=if omitted {""}else{prefix};
    let Some(mut ast)=finish_selected_organic_ast(Some((selected_prefix.into(),ParentFamily::AnilineParent,6,
        OrganicPrincipalAst::Amine {locant:1},false)),"",None,vec![],true,None,false,None,0,1)? else {return Ok(None);};
    if let Some((unit,word,n,qualified,general))=exhaustive {
        ast.nitrogen_children.push(n);
        ast.prefixes.extend((2..=6).map(|locant|OrganicPrefixAst::CarbonChild {locant,unit:Box::new(unit.clone()),citation_word:word.clone()}));
        ast.unqualified_syntax |= !qualified;ast.general_form |= general;
    }
    if ast.nitrogen_children.len()>1 {return Err(invalid("anilino has only one additional N substitution site"));}
    let unit=MononuclearSubstituentAst::CarbonRing {carbons:6,aromatic:true,parent_multiple_bonds:vec![],prefixes:ast.prefixes.clone()};
    let (graph,root)=carbon_child_ast_graph(&unit)?;
    let written=graph.atoms.iter().take(6).map(|a|a.id.clone()).collect::<Vec<_>>();
    let exhaustive=if let [n]=ast.nitrogen_children.as_slice() {
        ast.prefixes.len()==5&&(2..=6).all(|site|ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::CarbonChild {locant,unit,..} if *locant==site&&super::amine_parser::carbon_node(n).as_ref()==Some(unit.as_ref()))))
    }else{false};
    let mut qualified=!ast.unqualified_syntax&&(!exhaustive||omitted)&&super::rooted_residue::source_path_qualified(&graph,&root,&written,crate::graph::FreeValenceOrderV1::Single);
    if ast.nitrogen_children.iter().any(|c|matches!(c,AmineNSubstituentAst::Phenyl|AmineNSubstituentAst::CarbonRing {aromatic:true,..})) {
        // P-62.2.2.2/.3/P-44/P-45: two possible aromatic references
        // require actual parent comparison as a source property, never as
        // admission to the direct chemical interpretation above.
        let whole=graph_from_organic_ast(&ast)?;
        let first=&whole.atoms[0].id;
        let nitrogen=whole.atoms.iter().find(|a|a.atomic_number==7&&whole.bonds.iter().any(|b|b.atoms.contains(first)&&b.atoms.contains(&a.id)))
            .ok_or_else(||invalid("anilino reference lacks its actual nitrogen"))?;
        let ring=whole.atoms.iter().take(6).map(|a|a.id.clone()).collect();
        match super::amine_plan::anilino_reference_qualified(&whole,&nitrogen.id,&ring) {
            Ok(value)=>qualified &= value,
            Err(NamingFailure::Unresolved {..}|NamingFailure::Unsupported {..})=>qualified=false,
            Err(error)=>return Err(error),
        }
    }
    ast.nitrogen_children.push(if ast.prefixes.is_empty(){AmineNSubstituentAst::Phenyl}else{AmineNSubstituentAst::CarbonRing {carbons:6,aromatic:true,parent_multiple_bonds:vec![],prefixes:ast.prefixes}});
    Ok(Some((ast.nitrogen_children,qualified,ast.general_form)))
}

/// P-62/P-63/P-65: chemical interpretation of the AST, independent of preferred-name generation.
pub fn graph_from_organic_ast(ast: &OrganicNameAst) -> Result<ChemicalGraphV1, NamingFailure> {
    interpret_organic_ast(ast, OrganicNumberingDomain::CompleteParent)
}

#[derive(Clone, Copy)]
enum OrganicNumberingDomain {
    CompleteParent,
    SuffixOperationParent,
    EndpointSubstituent,
}
// P-21/P-29/P-61: lossless AST atom/bond assembly shared by the interpreters.
// P-29/P-61.5.1: retain the child's actual atom properties across
// the cut. Only identity and the final valence-derived H count are local.
fn attach_carbon_child(g:&mut ChemicalGraphV1,site:usize,unit:&MononuclearSubstituentAst,kind:BondKind)
    -> Result<(),NamingFailure> {
    let (child,root)=carbon_child_ast_graph(unit)?;
    if !child.stereo.is_empty() {return Err(unsupported("stereo carbon child needs mapped stereo references"));}
    let mut ids=std::collections::HashMap::new();
    for mut a in child.atoms {
        let i=g.atoms.len();
        ids.insert(a.id,i);
        a.id=format!("atom-{i}");
        g.atoms.push(a);
    }
    for b in child.bonds {bond(g,ids[&b.atoms[0]],ids[&b.atoms[1]],b.kind);}
    bond(g,site,ids[&root],kind);
    Ok(())
}

fn add(g: &mut ChemicalGraphV1, z: u8) -> usize {
    let i = g.atoms.len();
    g.atoms.push(AtomV1 {
        id: format!("atom-{i}"),
        atomic_number: z,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    i
}
fn bond(g: &mut ChemicalGraphV1, a: usize, b: usize, kind: BondKind) {
    g.bonds.push(BondV1 {
        id: format!("bond-{}", g.bonds.len()),
        atoms: [g.atoms[a].id.clone(), g.atoms[b].id.clone()],
        kind,
        dative_direction: None,
    });
}
fn interpret_organic_ast(
    ast: &OrganicNameAst,
    domain: OrganicNumberingDomain,
) -> Result<ChemicalGraphV1, NamingFailure> {
    interpret_organic_ast_with_group(ast, domain).map(|(graph, _)| graph)
}
// P-12.4/P-13: another source operation can consume exact suffix
// atoms without applying a premature complete-parent numbering test.
pub(crate) fn interpret_suffix_parent_ast(ast:&OrganicNameAst)->Result<(ChemicalGraphV1,Option<OrganicPrincipalGroupAtoms>),NamingFailure> {
    interpret_organic_ast_with_group(ast,OrganicNumberingDomain::SuffixOperationParent)
}
fn interpret_organic_ast_with_group(
    ast: &OrganicNameAst,
    domain: OrganicNumberingDomain,
) -> Result<(ChemicalGraphV1, Option<OrganicPrincipalGroupAtoms>), NamingFailure> {
    if matches!(
        ast.family,
        ParentFamily::MononuclearHydride { .. } | ParentFamily::HomogeneousHydride { .. }
    ) {
        return Err(unsupported(
            "use the mononuclear parent AST instead of a carbon-count parent",
        ));
    }
    if ast.carbons == 0
        || matches!(ast.family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) && ast.carbons<3
        || (matches!(
            ast.family,
            ParentFamily::BenzoicParent | ParentFamily::BenzamideParent | ParentFamily::AnilineParent | ParentFamily::PhenolParent | ParentFamily::BenzeneParent
        ) && ast.carbons != 6)
    {
        return Err(invalid("parent size outside the direct grammar"));
    }
    super::plan::check_mapped_atom_budget(ast.carbons)?;
    // P-64.2.1.2/P-66.6.1.2.1: lexical parent metadata must agree
    // with its structural parent/suffix; it cannot label a different graph.
    let spelling_valid=match ast.carbonyl_spelling {
        Some(CarbonylParentSpelling::Acetone)=>ast.family==ParentFamily::SaturatedCarbonChain && ast.carbons==3
            && matches!(&ast.principal,OrganicPrincipalAst::Ketone {locants} if locants.as_slice()==[2]),
        Some(CarbonylParentSpelling::Formaldehyde|CarbonylParentSpelling::Acetaldehyde)=>ast.family==ParentFamily::SaturatedCarbonChain
            && ast.carbons==if ast.carbonyl_spelling==Some(CarbonylParentSpelling::Formaldehyde) {1}else{2}
            && matches!(&ast.principal,OrganicPrincipalAst::Aldehyde {locants} if locants.as_slice()==[1]),
        Some(CarbonylParentSpelling::Benzaldehyde)=>ast.family==ParentFamily::BenzeneParent && matches!(&ast.principal,OrganicPrincipalAst::ExternalAldehyde {locants} if locants.as_slice()==[1]),
        Some(CarbonylParentSpelling::RetainedBenzeneDialdehyde)=>ast.family==ParentFamily::BenzeneParent && matches!(&ast.principal,OrganicPrincipalAst::ExternalAldehyde {locants} if locants.len()==2),
        Some(CarbonylParentSpelling::Systematic)=>matches!(ast.principal,OrganicPrincipalAst::Ketone {..}|OrganicPrincipalAst::Aldehyde {..}|OrganicPrincipalAst::ExternalAldehyde {..}),
        None=>true,
    };
    if !spelling_valid {return Err(invalid("retained carbonyl spelling contradicts its typed parent and suffix"));}
    // P-63.1.1.1: a phenol parent cannot promise another suffix/site.
    if ast.family == ParentFamily::PhenolParent
        && ast.principal != (OrganicPrincipalAst::Alcohol { locant: 1 }) {
        return Err(invalid("phenol parent requires its actual1-hydroxy suffix site"));
    }
    if ast.family == ParentFamily::AnilineParent
        && ast.principal != (OrganicPrincipalAst::Amine { locant: 1 })
    {
        return Err(invalid(
            "aniline functional parent requires its actual1-amino suffix site",
        ));
    }
    if ast.family == ParentFamily::BenzoicParent
        && matches!(
            ast.principal,
            OrganicPrincipalAst::Alcohol { .. } | OrganicPrincipalAst::Polyol { .. }
                | OrganicPrincipalAst::Amine { .. }
                | OrganicPrincipalAst::Polyamine { .. }
                | OrganicPrincipalAst::Hydride
        )
    {
        return Err(unsupported(
            "benzene alcohol/amine parent belongs to its retained-parent grammar",
        ));
    }
    let mut g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![],
        bonds: vec![],
        stereo: vec![],
        components: vec![],
        assumptions: vec![],
    };
    // P-31.1.1/P-66.5: explicit bounds and uniqueness are chemical syntax
    // checks; the generator is not an admission oracle for the inverse graph.
    let mut multiple=std::collections::BTreeMap::new();
    for &(lower,kind) in &ast.parent_multiple_bonds {
        if lower==0 || lower>=ast.carbons || !matches!(kind,BondKind::Double|BondKind::Triple)
            || multiple.insert(lower,kind).is_some() {
            return Err(invalid("conflicting or out-of-range parent multiple-bond locants"));
        }
    }
    // P-65.6.3.3.1/P-31: ester anion suffix formation keeps the acid
    // parent's actual unsaturation rather than manufacturing a saturated stem.
    let dione=matches!(ast.family,ParentFamily::MancudeDioneRing {atomic_number:7|8})
        && ast.carbons==5 && ast.parent_multiple_bonds==[(3,BondKind::Double)]
        && matches!(&ast.principal,OrganicPrincipalAst::CyclicPseudoketone {locants,double_chalcogen:8} if locants==&[2,5]);
    // P-32.1.2/P-62.2.2: an N-parent projection preserves the
    // first group's free valence at position 1, not a closed ring PIN.
    let ring_projection=ast.family==ParentFamily::UnsaturatedCarbonRing && (
        ast.principal.external_locants().is_some()||matches!(ast.principal,OrganicPrincipalAst::Ester {..})
        ||ast.principal==OrganicPrincipalAst::Hydride&&matches!(domain,OrganicNumberingDomain::EndpointSubstituent)
        ||ast.source_method==OrganicSourceMethod::NitrogenParentPrefixes&&matches!(ast.principal,OrganicPrincipalAst::Amine{locant:1}));
    if (!multiple.is_empty()) != (ast.family==ParentFamily::UnsaturatedCarbonChain||dione||ring_projection)
        || (ast.family==ParentFamily::UnsaturatedCarbonChain && ast.principal.external_locants().is_none() && !matches!(ast.principal,OrganicPrincipalAst::Alcohol {..}|OrganicPrincipalAst::Polyol {..}|OrganicPrincipalAst::Acid|OrganicPrincipalAst::Ester {..}|OrganicPrincipalAst::Polyacid {external:false,..}|OrganicPrincipalAst::Ketone {..}|OrganicPrincipalAst::Aldehyde {..}|OrganicPrincipalAst::Nitrile|OrganicPrincipalAst::Dinitrile|OrganicPrincipalAst::Amide {..}|OrganicPrincipalAst::Amine {..}|OrganicPrincipalAst::Polyamine {..})
            // P-32.1.1: a rooted carbon hydride AST has an actual free
            // valence operation; it is not a closed unsaturated molecule route.
            && !(ast.principal==OrganicPrincipalAst::Hydride&&(matches!(domain,OrganicNumberingDomain::EndpointSubstituent)||hydride_cycle_source_ast(ast)))) {
        return Err(unsupported("parent multiple bonds require a reviewed incorporated suffix or rooted hydride AST family"));
    }
    for i in 0..ast.carbons {
        // P-22/P-65.6.3.5: this numbered skeleton contains its real heteroatom.
        let z=if i==0 {if ast.family==ParentFamily::SaturatedNitrogenRing {7}else if let ParentFamily::SaturatedChalcogenRing {atomic_number}|ParentFamily::MancudeDioneRing {atomic_number}=ast.family {atomic_number}else{6}}else{6};
        add(&mut g, z);
    }
    for i in 1..ast.carbons {
        bond(
            &mut g,
            i - 1,
            i,
            if matches!(
                ast.family,
                ParentFamily::BenzoicParent
                    | ParentFamily::BenzamideParent
                    | ParentFamily::AnilineParent
                    | ParentFamily::PhenolParent
                    | ParentFamily::BenzeneParent
            ) {
                BondKind::Aromatic
            } else {
                multiple.get(&i).copied().unwrap_or(BondKind::Single)
            },
        );
    }
    if matches!(
        ast.family,
        ParentFamily::BenzoicParent | ParentFamily::BenzamideParent | ParentFamily::AnilineParent | ParentFamily::PhenolParent | ParentFamily::BenzeneParent
    ) {
        bond(&mut g, 5, 0, BondKind::Aromatic);
    }
    let mut principal_group = None;
    // P-22.1/P-66.6.1.1.3: preserve the actual saturated closure.
    if matches!(ast.family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing)||matches!(ast.family,ParentFamily::SaturatedChalcogenRing {..}|ParentFamily::SaturatedNitrogenRing|ParentFamily::MancudeDioneRing {..}) {bond(&mut g,ast.carbons-1,0,BondKind::Single);}
    match ast.principal {
        OrganicPrincipalAst::CyclicPseudoketone {ref locants,double_chalcogen} => {
            // P-64.5/.6/P-65.6.3.5: an actual exocyclic double atom;
            // cyclic owner construction, not classical ketone validation,
            // retains and qualifies the corresponding principal atom map.
            if !dione&&!matches!(ast.family,ParentFamily::SaturatedChalcogenRing {atomic_number:8|16|34|52}|ParentFamily::SaturatedNitrogenRing)||ast.carbons<3
                ||ast.family==ParentFamily::SaturatedNitrogenRing&&(locants.len()>2||double_chalcogen!=8)
                ||locants.is_empty()||locants.iter().any(|&l|l<2||l>ast.carbons)
                ||locants.iter().collect::<std::collections::BTreeSet<_>>().len()!=locants.len()
                ||!matches!(double_chalcogen,8|16|34|52) {return Err(invalid("cyclic pseudoketone parent/suffix is inconsistent"));}
            // P-64.3.1/P-65.7.7.1: every actual suffix carbon receives
            // its own terminal double atom; none is a detachable prefix.
            let mut sites=Vec::new();
            for &locant in locants {
                let atom=add(&mut g,double_chalcogen);bond(&mut g,locant-1,atom,BondKind::Double);
                sites.push((g.atoms[locant-1].id.clone(),g.atoms[atom].id.clone()));
            }
            principal_group=Some(OrganicPrincipalGroupAtoms::CyclicCarbonyl {sites});
        }
        OrganicPrincipalAst::ExternalAldehyde {ref locants} => {
            let mut sites=Vec::new();
            for &l in locants {
                // P-66.6.1.1.3/P-14.3.5: two distinct CHO groups can
                // share a saturated ring carrier. Ordinary valence validation
                // limits multiplicity; source locants need not be unique.
                if l==0||l>ast.carbons {return Err(invalid("out-of-range external aldehyde site"));}
                let c=add(&mut g,6);let o=add(&mut g,8);bond(&mut g,l-1,c,BondKind::Single);bond(&mut g,c,o,BondKind::Double);
                sites.push((g.atoms[c].id.clone(),g.atoms[o].id.clone()));
            }
            principal_group=Some(OrganicPrincipalGroupAtoms::Carbonyl {sites});
        }
        OrganicPrincipalAst::Ketone {ref locants}|OrganicPrincipalAst::Aldehyde {ref locants} => {
            // P-64.1.1/P-64.3.2/P-66.6.1.1.1: classical or O-N pseudoketone
            // carbonyl sites on this acyclic parent; valence checked afterward.
            let aldehyde=matches!(ast.principal,OrganicPrincipalAst::Aldehyde {..});
            if !matches!(ast.family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain) && !(ast.family==ParentFamily::SaturatedCarbonRing&&!aldehyde)
                || locants.is_empty() || aldehyde&&locants.len()>2
                || locants.iter().copied().collect::<std::collections::BTreeSet<_>>().len()!=locants.len()
                || locants.iter().any(|&l|l==0||l>ast.carbons||if aldehyde {l!=1&&l!=ast.carbons}else{ast.family!=ParentFamily::SaturatedCarbonRing&&(l==1||l==ast.carbons)
                    // P-64.1.1: a written chain endpoint may still have two
                    // actual carbon attachments when a real carbon child is present.
                    // P-65.6.3.4.1 requires the O-N child at this very
                    // suffix site. An alkoxy child remains an ester.
                    &&!(ast.carbons>=2 && ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::AminoOxy {locant,..} if *locant==l)))
                    &&!ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::CarbonChild {locant,unit,..}
                        if *locant==l&&matches!(unit.as_ref(),MononuclearSubstituentAst::Phenyl|MononuclearSubstituentAst::CarbonRing {..}|MononuclearSubstituentAst::Hydrocarbyl {order:crate::graph::FreeValenceOrderV1::Single,..})))}) {
                return Err(invalid("invalid classical carbonyl suffix sites"));
            }
            let mut sites=Vec::new();
            for &l in locants {
                // P-64.1.1/P-64.3.2: neither suffix construction permits a ketene.
                if !aldehyde && (multiple.contains_key(&(l-1))||multiple.contains_key(&l))
                    || aldehyde && (multiple.contains_key(&l)||l==ast.carbons&&multiple.contains_key(&(l-1))) {
                    return Err(invalid("classical carbonyl suffix requires single carbon attachments"));
                }
                let o=add(&mut g,8);bond(&mut g,l-1,o,BondKind::Double);
                sites.push((g.atoms[l-1].id.clone(),g.atoms[o].id.clone()));
            }
            principal_group=Some(OrganicPrincipalGroupAtoms::Carbonyl {sites});
        }
        OrganicPrincipalAst::ExternalAmide {ref locants}|OrganicPrincipalAst::ExternalNitrile {ref locants}=>{
            if locants.is_empty()||locants.iter().any(|l|*l==0||*l>ast.carbons){return Err(invalid("external amide/nitrile sites outside parent"));}
            let amide=matches!(ast.principal,OrganicPrincipalAst::ExternalAmide {..});
            let mut amide_sites=Vec::new();let mut nitrile_sites=Vec::new();
            for locant in locants {
                let c=add(&mut g,6);bond(&mut g,*locant-1,c,BondKind::Single);
                if amide {
                    let o=add(&mut g,8);bond(&mut g,c,o,BondKind::Double);
                    let n=add(&mut g,7);bond(&mut g,c,n,BondKind::Single);
                    amide_sites.push((g.atoms[c].id.clone(),g.atoms[o].id.clone(),g.atoms[n].id.clone()));
                }else {let n=add(&mut g,7);bond(&mut g,c,n,BondKind::Triple);nitrile_sites.push((g.atoms[c].id.clone(),g.atoms[n].id.clone()));}
            }
            principal_group=Some(if amide {OrganicPrincipalGroupAtoms::Amide {sites:amide_sites}}else{OrganicPrincipalGroupAtoms::ExternalNitrile {sites:nitrile_sites}});
        }
        OrganicPrincipalAst::Amide {count} => {
            // P-66.1.1.1.1/.2: ring carbonyl is external, while an acyclic
            // suffix includes its actual terminal carbon. All NH2 atoms are real.
            if !(1..=2).contains(&count) || count==2&&ast.carbons<2 {return Err(invalid("invalid primary amide count/parent"));}
            if ast.family==ParentFamily::BenzamideParent&&count!=1 {return Err(unsupported("multiple benzene carboxamide suffix parent"));}
            let carbons=if ast.family==ParentFamily::BenzamideParent {
                let c=add(&mut g,6);bond(&mut g,0,c,BondKind::Single);vec![c]
            } else if count==2 {vec![0,ast.carbons-1]}else{vec![0]};
            let mut sites=Vec::new();
            for c in carbons {
                let o=add(&mut g,8);bond(&mut g,c,o,BondKind::Double);
                let n=add(&mut g,7);bond(&mut g,c,n,BondKind::Single);
                sites.push((g.atoms[c].id.clone(),g.atoms[o].id.clone(),g.atoms[n].id.clone()));
            }
            principal_group=Some(OrganicPrincipalGroupAtoms::Amide {sites});
        }
        OrganicPrincipalAst::Dinitrile => {
            // P-66.5.1.1.1/.2.1: every endpoint has its own N triple bond;
            // no stored name, generated graph or hydrogen deletion is used.
            if ast.carbons<2 {return Err(invalid("dinitrile parent requires two distinct carbons"));}
            let mut sites=Vec::new();
            for c in [0,ast.carbons-1] {
                let n=add(&mut g,7);bond(&mut g,c,n,BondKind::Triple);
                sites.push((g.atoms[c].id.clone(),g.atoms[n].id.clone()));
            }
            principal_group=Some(OrganicPrincipalGroupAtoms::Dinitrile {sites});
        }
        OrganicPrincipalAst::Nitrile => {
            // P-66.5.1.1.1: actual parent carbon1 has a terminal N triple bond.
            let n=add(&mut g,7);bond(&mut g,0,n,BondKind::Triple);
            principal_group=Some(OrganicPrincipalGroupAtoms::Nitrile {carbon:g.atoms[0].id.clone(),nitrogen:g.atoms[n].id.clone()});
        }
        OrganicPrincipalAst::Hydride => (),
        OrganicPrincipalAst::Alcohol { locant } => {
            if locant == 0 || locant > ast.carbons {
                return Err(invalid("alcohol locant outside the parent"));
            }
            let o = add(&mut g, 8);
            bond(&mut g, locant - 1, o, BondKind::Single);
            principal_group = Some(OrganicPrincipalGroupAtoms::Alcohol {
                carbon: g.atoms[locant - 1].id.clone(),
                oxygen: g.atoms[o].id.clone(),
            });
        }
        OrganicPrincipalAst::Polyol {ref locants} => {
            // P-63.1.2: geminal OH repeats a carbon locant, not an O atom.
            if locants.len()<2||locants.iter().any(|&l|l==0||l>ast.carbons) {return Err(invalid("polyol count/site outside its actual parent"));}
            let mut sites=vec![];
            for &locant in locants {let o=add(&mut g,8);bond(&mut g,locant-1,o,BondKind::Single);sites.push((g.atoms[locant-1].id.clone(),g.atoms[o].id.clone()));}
            principal_group=Some(OrganicPrincipalGroupAtoms::Polyol {sites});
        }
        OrganicPrincipalAst::Amine { locant } => {
            // P-62.2.1.2: an actual standard-valence N-C bond, never a tag.
            if locant == 0 || locant > ast.carbons {
                return Err(invalid("amine locant outside the parent"));
            }
            let nitrogen = add(&mut g, 7);
            bond(&mut g, locant - 1, nitrogen, BondKind::Single);
            principal_group = Some(OrganicPrincipalGroupAtoms::Amine {
                carbon: g.atoms[locant - 1].id.clone(),
                nitrogen: g.atoms[nitrogen].id.clone(),
            });
        }
        OrganicPrincipalAst::Polyamine { ref locants } => {
            // P-62.2.4.1.2: every occurrence creates an actual N-C bond;
            // repeated parent locants denote distinct geminal amino atoms.
            if locants.len() < 2 {
                return Err(invalid("polyamine requires at least two amino sites"));
            }
            let mut sites = Vec::new();
            for &locant in locants {
                if locant == 0 || locant > ast.carbons {
                    return Err(invalid("polyamine locant outside the parent"));
                }
                let nitrogen = add(&mut g, 7);
                bond(&mut g, locant - 1, nitrogen, BondKind::Single);
                sites.push((g.atoms[locant - 1].id.clone(), g.atoms[nitrogen].id.clone()));
            }
            principal_group = Some(OrganicPrincipalGroupAtoms::Polyamine { sites });
        }
        OrganicPrincipalAst::Polyacid {ref locants,external} => {
            // P-65.1.2: all exact C/oxo/OH bindings precede optional naming.
            if locants.is_empty() || (!external && (locants.as_slice()!=[1,ast.carbons] || ast.carbons<2)) {return Err(invalid("polyacid endpoint/count operation is inconsistent"));}
            let mut sites=Vec::new();
            for &loc in locants {
                if loc==0||loc>ast.carbons {return Err(invalid("polyacid locant outside parent"));}
                let c=if external {let c=add(&mut g,6);bond(&mut g,loc-1,c,BondKind::Single);c}else{loc-1};
                let oxo=add(&mut g,8);bond(&mut g,c,oxo,BondKind::Double);
                let hydroxy=add(&mut g,8);bond(&mut g,c,hydroxy,BondKind::Single);
                sites.push((g.atoms[c].id.clone(),g.atoms[oxo].id.clone(),g.atoms[hydroxy].id.clone()));
            }
            principal_group=Some(OrganicPrincipalGroupAtoms::Polyacid {sites});
        }
        OrganicPrincipalAst::Acid | OrganicPrincipalAst::Ester { .. } => {
            let c = if ast.family == ParentFamily::BenzoicParent || matches!(ast.family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) && matches!(ast.principal,OrganicPrincipalAst::Ester {..}) {
                let c = add(&mut g, 6);
                bond(&mut g, 0, c, BondKind::Single);
                c
            } else {
                0
            };
            let (double_chalcogen,carrier)=if let OrganicPrincipalAst::Ester {double_chalcogen,carrier,..}=ast.principal {(double_chalcogen,carrier)}else{(8,8)};
            let oxo = add(&mut g, double_chalcogen);
            bond(&mut g, c, oxo, BondKind::Double);
            let oxygen = add(&mut g, carrier);
            bond(&mut g, c, oxygen, BondKind::Single);
            principal_group = Some(if matches!(ast.principal, OrganicPrincipalAst::Acid) {
                OrganicPrincipalGroupAtoms::Acid {
                    carbon: g.atoms[c].id.clone(),
                    oxo: g.atoms[oxo].id.clone(),
                    hydroxy: g.atoms[oxygen].id.clone(),
                }
            } else {
                OrganicPrincipalGroupAtoms::Ester {
                    carbon: g.atoms[c].id.clone(),
                    oxo: g.atoms[oxo].id.clone(),
                    oxygen: g.atoms[oxygen].id.clone(),
                }
            });
            if let OrganicPrincipalAst::Ester {ref organyl,..} = ast.principal {
                // P-65.6.3.3.1/P-29: independently build the source
                // child, then join its actual Single root to this ester oxygen.
                if !matches!(organyl.as_ref(),MononuclearSubstituentAst::Hydrocarbyl {order:crate::graph::FreeValenceOrderV1::Single,..}|MononuclearSubstituentAst::Phenyl|MononuclearSubstituentAst::CarbonRing {..}) {return Err(unsupported("non-monovalent/noncarbon ester organyl source"));}
                // P-65.6.3.3.1/P-29: reuse the same actual carbon
                // child constructor as N and ether consumers, not a new ring.
                attach_carbon_child(&mut g,oxygen,organyl,BondKind::Single)?;
            }
        }
    }
    let mut halogen_centers = std::collections::BTreeMap::new();
    if !ast.nitrogen_children.is_empty() {
        if let Some(sites)=match &principal_group {
            Some(OrganicPrincipalGroupAtoms::Amide {sites})=>Some(sites.iter().map(|(c,_,n)|(c,n)).collect::<Vec<_>>()),
            Some(OrganicPrincipalGroupAtoms::Polyamine {sites})=>Some(sites.iter().map(|(c,n)|(c,n)).collect::<Vec<_>>()),
            _=>None,
        } {
            // Bind the supplied index/prime to the actual source suffix N.
            // Repeated carrier positions create independent geminal slots.
            let mut slots=std::collections::BTreeMap::<(usize,usize),String>::new();
            let mut counts=std::collections::BTreeMap::<usize,usize>::new();
            for &(carbon,nitrogen) in &sites {
                let carrier=(0..ast.carbons).find(|i|g.atoms[*i].id==*carbon).or_else(||(0..ast.carbons).find(|i|g.bonds.iter().any(|b|b.atoms.contains(carbon)&&b.atoms.contains(&g.atoms[*i].id)))).ok_or_else(||invalid("amide suffix lacks its source carrier"))?+1;
                let prime=counts.entry(carrier).or_default();slots.insert((carrier,*prime),nitrogen.clone());*prime+=1;
            }
            let mut attached=std::collections::BTreeMap::<String,Vec<super::amine_parser::AmineNSubstituentAst>>::new();
            for child in &ast.nitrogen_children {
                let (nitrogen,child)=match child {
                    super::amine_parser::AmineNSubstituentAst::Located {site,primes,child}=>(slots.get(&(*site,*primes)).ok_or_else(||invalid("N locant does not identify an actual suffix site"))?,child.as_ref()),
                    _ if sites.len()==1=>(sites[0].1,child),
                    _=>return Err(NamingFailure::Ambiguous {message:"multiple suffix nitrogens require indexed N locants".into()}),
                };
                attached.entry(nitrogen.clone()).or_default().push(child.clone());
            }
            for (nitrogen,children) in attached {super::amine_plan::append_n_children(&mut g,&nitrogen,&children,0)?;}
        }else {
            let Some(OrganicPrincipalGroupAtoms::Amine {nitrogen,..})=&principal_group else{return Err(unsupported("N children lack their actual suffix site"));};
            super::amine_plan::append_n_children(&mut g,nitrogen,&ast.nitrogen_children,0)?;
        }
    }
    for prefix in &ast.prefixes {
        if let OrganicPrefixAst::Hydroxyimino {locant}=*prefix {
            if !(1..=ast.carbons).contains(&locant) {return Err(invalid("hydroxyimino site outside the parent"));}
            let n=add(&mut g,7);let o=add(&mut g,8);
            bond(&mut g,locant-1,n,BondKind::Double);bond(&mut g,n,o,BondKind::Single);
            continue;
        }
        if let OrganicPrefixAst::Nitro {locant}=*prefix {
            if !(1..=ast.carbons).contains(&locant)||!matches!(ast.family,ParentFamily::BenzeneParent|ParentFamily::BenzoicParent) {return Err(invalid("nitro site outside an aromatic parent"));}
            let n=add(&mut g,7);let oxo=add(&mut g,8);let anion=add(&mut g,8);
            g.atoms[n].formal_charge=1;g.atoms[anion].formal_charge=-1;
            bond(&mut g,locant-1,n,BondKind::Single);bond(&mut g,n,oxo,BondKind::Double);bond(&mut g,n,anion,BondKind::Single);
            continue;
        }
        if let OrganicPrefixAst::Carbamoyl {locant,children,..}=prefix {
            // P-66.1.1.4.1.1 method2/3: identical complete real
            // connectivity, separate source choice/qualification above.
            if *locant==0||*locant>ast.carbons||children.len()>2 {return Err(invalid("carbamoyl attachment or N capacity outside parent"));}
            let c=add(&mut g,6);let o=add(&mut g,8);let n=add(&mut g,7);
            bond(&mut g,*locant-1,c,BondKind::Single);bond(&mut g,c,o,BondKind::Double);bond(&mut g,c,n,BondKind::Single);
            let nitrogen=g.atoms[n].id.clone();super::amine_plan::append_n_children(&mut g,&nitrogen,children,0)?;continue;
        }
        if let OrganicPrefixAst::Acyl {locant,source,..}|OrganicPrefixAst::Acyloxy {locant,source,..}=prefix {
            // P-65.1.7.1/P-64.5.1: bind the actual carbonyl free valence.
            if *locant==0 || *locant>ast.carbons {return Err(invalid("acyl parent locant outside skeleton"));}
            let fragment=source.graph();let sites=source.sites();
            if sites.len()!=1 || !(matches!(prefix,OrganicPrefixAst::Acyl {..})&&source.chalcogen_acyl())&&!source.kinds().iter().all(|k|*k==super::functional_acyl::FunctionalAcylKind::Oxo)
                || !fragment.stereo.is_empty() || fragment.atoms.iter().any(|a|a.isotope.is_some()||a.formal_charge!=0||a.radical!=RadicalState::None) {return Err(unsupported("nonordinary acyl child requires its own composition"));}
            let mut ids=std::collections::HashMap::new();
            for a in &fragment.atoms {let i=add(&mut g,a.atomic_number);let id=g.atoms[i].id.clone();g.atoms[i]=a.clone();g.atoms[i].id=id;ids.insert(a.id.clone(),i);}
            for b in &fragment.bonds {bond(&mut g,ids[&b.atoms[0]],ids[&b.atoms[1]],b.kind);}
            let parent=if matches!(prefix,OrganicPrefixAst::Acyloxy {..}) {
                // P-65.6.3.2.3: the source attaches the original acyl
                // carbon through a new real oxygen to this numbered parent.
                let oxygen=add(&mut g,8);bond(&mut g,*locant-1,oxygen,BondKind::Single);oxygen
            }else{*locant-1};
            bond(&mut g,parent,ids[&sites[0].0],BondKind::Single);continue;
        }
        if let OrganicPrefixAst::CarbonChild {locant,unit,..}=prefix {
            // P-29.2/P-46.0: construct the actual branch independently of
            // naming, then join its actual typed free valence to this carbon.
            if *locant==0 || *locant>ast.carbons {return Err(invalid("carbon branch outside parent"));}
            let order=match unit.as_ref() {MononuclearSubstituentAst::Hydrocarbyl {order,..}=>*order,MononuclearSubstituentAst::CarbonRing {..}|MononuclearSubstituentAst::Phenyl=>crate::graph::FreeValenceOrderV1::Single,_=>return Err(unsupported("noncarbon branch in carbon child AST"))};
            // P-29.3.2: ylidene/ylidyne consume two/three parent
            // valences. Final ordinary valence validation includes this bond.
            let attachment_kind=match order {crate::graph::FreeValenceOrderV1::Single=>BondKind::Single,crate::graph::FreeValenceOrderV1::Double=>BondKind::Double,crate::graph::FreeValenceOrderV1::Triple=>BondKind::Triple};
            attach_carbon_child(&mut g,*locant-1,unit,attachment_kind)?;continue;
        }
        if let OrganicPrefixAst::Oxo {locant}=*prefix {
            // P-41/P-65.1.2.4/P-66.5.2: an oxo token makes a double
            // bond to a real O; final valence checks reserve two H slots.
            if locant==0 || locant>ast.carbons {return Err(invalid("oxo locant outside parent"));}
            let oxygen=add(&mut g,8);bond(&mut g,locant-1,oxygen,BondKind::Double);
            continue;
        }
        if let OrganicPrefixAst::ChalcogenHydride {locant,atomic_number}=*prefix {
            if locant==0||locant>ast.carbons||!matches!(atomic_number,16|34|52) {return Err(invalid("single chalcogen outside parent"));}
            let atom=add(&mut g,atomic_number);bond(&mut g,locant-1,atom,BondKind::Single);continue;
        }
        if let OrganicPrefixAst::Chalcogenylidene {locant,atomic_number}=*prefix {
            // P-65.6.3.3.7.1/P-65.1.5.1: the localized prefix creates
            // an actual terminal double bond, preserving its element.
            if locant==0||locant>ast.carbons||!matches!(atomic_number,16|34|52) {return Err(invalid("double chalcogen outside parent"));}
            let atom=add(&mut g,atomic_number);bond(&mut g,locant-1,atom,BondKind::Double);continue;
        }
        if let OrganicPrefixAst::Cyano {locant}=prefix {
            // P-66.5.1.1.4: cyano carbon is additional to the parent atoms.
            if *locant==0 || *locant>ast.carbons {return Err(invalid("cyano locant outside parent"));}
            let c=add(&mut g,6);bond(&mut g,*locant-1,c,BondKind::Single);
            let n=add(&mut g,7);bond(&mut g,c,n,BondKind::Triple);continue;
        }
        if let OrganicPrefixAst::AminoOxy {locant,children,..}=prefix {
            // P-13/P-68.3.1.1.1.5: direct AST construction retains
            // both heteroatoms and every N child, independent of re-naming.
            if *locant==0||*locant>ast.carbons||children.len()>2{return Err(invalid("aminooxy attachment/count outside actual valence"));}
            let o=add(&mut g,8);let n=add(&mut g,7);bond(&mut g,*locant-1,o,BondKind::Single);bond(&mut g,o,n,BondKind::Single);
            let nitrogen=g.atoms[n].id.clone();super::amine_plan::append_n_children(&mut g,&nitrogen,children,0)?;continue;
        }
        if let OrganicPrefixAst::ChalcogenEther {locant,atomic_number,unit,..}=prefix {
            if *locant==0 || *locant>ast.carbons || !matches!(atomic_number,8|16|34|52) {return Err(invalid("chalcogen attachment outside parent"));}
            let c=add(&mut g,*atomic_number);bond(&mut g,*locant-1,c,BondKind::Single);
            // P-29/P-63.2.2: construct the typed residue independently of
            // preferred naming; preserve all atoms and the written root.
            if matches!(unit.as_ref(),MononuclearSubstituentAst::Hydrocarbyl {order,..} if *order!=crate::graph::FreeValenceOrderV1::Single) {return Err(invalid("divalent chalcogen requires a monovalent carbon child"));}
            attach_carbon_child(&mut g,c,unit,BondKind::Single)?;
            continue;
        }
        if let OrganicPrefixAst::Alkoxycarbonyl {locant,unit,..}|OrganicPrefixAst::Alkoxycarbonyloxy {locant,unit,..}=prefix {
            if *locant==0||*locant>ast.carbons {return Err(invalid("alkoxycarbonyl attachment outside parent"));}
            // P-65.6.3.2.3: the carbonyl carbon is additional to the
            // written parent, with both oxygens and the complete real child.
            let carbon=add(&mut g,6);let oxo=add(&mut g,8);let oxygen=add(&mut g,8);
            // P-65.6.3.2.3: an additional O is essential for the
            // carbonate direction. It cannot be lost in an inner token.
            let carrier=if matches!(prefix,OrganicPrefixAst::Alkoxycarbonyloxy {..}) {
                let o=add(&mut g,8);bond(&mut g,*locant-1,o,BondKind::Single);o
            } else {*locant-1};
            bond(&mut g,carrier,carbon,BondKind::Single);bond(&mut g,carbon,oxo,BondKind::Double);bond(&mut g,carbon,oxygen,BondKind::Single);
            attach_carbon_child(&mut g,oxygen,unit,BondKind::Single)?;continue;
        }
        if let OrganicPrefixAst::SubstitutedAmino { locant, children, .. } = prefix {
            // P-62.2.3: every source R creates its own real N-C attachment.
            if *locant == 0 || *locant > ast.carbons || children.is_empty() || children.len() > 2 {
                return Err(invalid("substituted amino attachment/count outside actual N valence"));
            }
            let n = add(&mut g, 7);
            bond(&mut g, *locant - 1, n, BondKind::Single);
            let nitrogen = g.atoms[n].id.clone();
            super::amine_plan::append_n_children(&mut g, &nitrogen, children, 0)?;
            continue;
        }
        // P-65.6.2.3.1: construct all three carboxy atoms at their real
        // attachment; suffix-group mapping stays distinct from these prefixes.
        if let OrganicPrefixAst::PeroxyArm{locant,proximal}=*prefix {
            if locant==0||locant>ast.carbons||!matches!(proximal,8|16){return Err(invalid("peroxy arm outside parent"));}
            let p=add(&mut g,proximal);bond(&mut g,locant-1,p,BondKind::Single);
            let t=add(&mut g,if proximal==8{16}else{8});bond(&mut g,p,t,BondKind::Single);continue;
        }
        if let OrganicPrefixAst::PeroxyAcyl{locant,elements:[d,p,t],..}=*prefix {
            if locant==0||locant>ast.carbons||!matches!(d,8|16|34|52)||!matches!((p,t),(16,8)|(8,16)){return Err(invalid("peroxyacyl outside parent"));}
            let c=add(&mut g,6);bond(&mut g,locant-1,c,BondKind::Single);
            let double=add(&mut g,d);bond(&mut g,c,double,BondKind::Double);
            let proximal=add(&mut g,p);bond(&mut g,c,proximal,BondKind::Single);
            let distal=add(&mut g,t);bond(&mut g,proximal,distal,BondKind::Single);continue;
        }
        if let OrganicPrefixAst::ChalcogenCarboxy{locant,double,single,..}=*prefix {
            if locant==0||locant>ast.carbons||![double,single].iter().all(|z|matches!(z,8|16|34|52)){return Err(invalid("localized carboxy prefix outside domain"));}
            let c=add(&mut g,6);bond(&mut g,locant-1,c,BondKind::Single);
            let d=add(&mut g,double);bond(&mut g,c,d,BondKind::Double);
            let s=add(&mut g,single);bond(&mut g,c,s,BondKind::Single);continue;
        }
        if let OrganicPrefixAst::Carboxy { locant } = *prefix {
            if locant == 0 || locant > ast.carbons {
                return Err(invalid("carboxy locant outside parent"));
            }
            let carbon = add(&mut g, 6);
            bond(&mut g, locant - 1, carbon, BondKind::Single);
            let oxo = add(&mut g, 8);
            bond(&mut g, carbon, oxo, BondKind::Double);
            let hydroxy = add(&mut g, 8);
            bond(&mut g, carbon, hydroxy, BondKind::Single);
            continue;
        }
        // P-61.3.2.3/P-67.1.4.5: interpret actual X=Ch bonds at the
        // parent locant. The AST has no fixture marker or generated answer.
        if let OrganicPrefixAst::HalogenChalcogen {
            locant,
            atomic_number,
            ligands,
        } = prefix
        {
            if *locant == 0
                || *locant > ast.carbons
                || super::p67_prefixes::halogen_chalcogen_prefix_name(*atomic_number, ligands)
                    .is_none()
            {
                return Err(invalid(
                    "invalid halogen/chalcogen prefix attachment or composition",
                ));
            }
            let center = add(&mut g, *atomic_number);
            bond(&mut g, *locant - 1, center, BondKind::Single);
            halogen_centers.insert(g.atoms[center].id.clone(), 2 + 4 * ligands.len());
            for &element in ligands {
                let ligand = add(&mut g, element);
                bond(&mut g, center, ligand, BondKind::Double);
            }
            continue;
        }
        // P-63.2.2.2/P-63.2.4.1: build the actual O-alkyl attachment;
        // no generated name is consulted to determine connectivity.
        if let OrganicPrefixAst::Alkoxy { locant, carbons } = *prefix {
            if locant == 0 || locant > ast.carbons || !(1..=4).contains(&carbons) {
                return Err(invalid(
                    "alkoxy attachment or carbon size outside the grammar",
                ));
            }
            let oxygen = add(&mut g, 8);
            bond(&mut g, locant - 1, oxygen, BondKind::Single);
            let mut previous = oxygen;
            for _ in 0..carbons {
                let carbon = add(&mut g, 6);
                bond(&mut g, previous, carbon, BondKind::Single);
                previous = carbon;
            }
            continue;
        }
        let (locant, z) = match *prefix {
            OrganicPrefixAst::Halogen {
                locant,
                atomic_number,
            } if matches!(atomic_number, 9 | 17 | 35 | 53) => (locant, atomic_number),
            OrganicPrefixAst::Hydroxy { locant } => (locant, 8),
            OrganicPrefixAst::Amino { locant } => (locant, 7), // P-62.2.3.
            _ => return Err(invalid("unsupported prefix element")),
        };
        if locant == 0 || locant > ast.carbons {
            return Err(invalid("prefix locant outside the parent"));
        }
        let p = add(&mut g, z);
        bond(&mut g, locant - 1, p, BondKind::Single);
    }
    // P-12.4: budget all constructed atoms, not only the parent carbons.
    super::plan::check_mapped_atom_budget(g.atoms.len())?;
    for atom in &mut g.atoms {
        let valence = g
            .bonds
            .iter()
            .filter(|b| b.atoms.contains(&atom.id))
            .map(|b| match b.kind {
                BondKind::Single => 2,
                BondKind::Double => 4,
                BondKind::Triple => 6,
                BondKind::Aromatic => 3,
                _ => 100,
            })
            .sum::<usize>();
        let expected = match atom.atomic_number {
            7 if atom.formal_charge==1 => 8,
            8 if atom.formal_charge== -1 => 2,
            6 | 14 => 8,
            7 => 6,
            8 | 16 | 34 | 52 => 4,
            // P-14.1.2/P-67.1.4.5: retain the declared neutral covalent
            // high-valence X center, with no inferred halogen hydrogen.
            9 | 17 | 35 | 53 => halogen_centers.get(&atom.id).copied().unwrap_or(2),
            _ => 2,
        };
        if valence > expected || (expected - valence) % 2 != 0 {
            return Err(invalid(
                "name attachments exceed or conflict with atomic valence",
            ));
        }
        atom.implicit_hydrogens = ((expected - valence) / 2) as u8;
    }
    // P-64.1.1/P-66.6.1.2.1: detachable prefixes must not replace
    // CHO hydrogen or turn a classical ketone suffix into an acyl heterone.
    if let Some(OrganicPrincipalGroupAtoms::Carbonyl {sites})=&principal_group {
        let aldehyde=matches!(ast.principal,OrganicPrincipalAst::Aldehyde {..}|OrganicPrincipalAst::ExternalAldehyde {..});
        for (carbon,oxygen) in sites {
            let atom=g.atoms.iter().find(|a|&a.id==carbon).unwrap();
            let neighbors=g.bonds.iter().filter(|b|b.atoms.contains(carbon))
                .filter_map(|b|b.atoms.iter().find(|id|*id!=carbon).map(|id|(id,b.kind)))
                .filter(|(id,_)|*id!=oxygen).collect::<Vec<_>>();
            // P-66.6.1.1.2/.1.2.1: an external CHO always has one
            // carbon carrier and one H, even on a one-carbon parent. Only
            // actual incorporated methanal has no carbon neighbor and two H.
            let formaldehyde=matches!(ast.principal,OrganicPrincipalAst::Aldehyde {..})&&ast.carbons==1;
            // P-64.3.2: verify the actual O-N bonds after attaching the
            // child. Other terminal heteroatoms cannot satisfy this suffix.
            if !aldehyde && super::plan::chalcogen_residue::aminooxy_ketone(&g,carbon,oxygen) {continue;}
            if !aldehyde && ast.carbons==1 && ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::AminoOxy{..})) {
                return Err(invalid("methanone needs a carbon residue and the actual aminooxy group"));
            }
            let expected=if aldehyde {usize::from(!formaldehyde)}else{2};
            if neighbors.len()!=expected || neighbors.iter().any(|(id,k)|*k!=BondKind::Single || !g.atoms.iter().any(|a|&a.id==*id&&a.atomic_number==6))
                || usize::from(atom.implicit_hydrogens)!=if aldehyde {if formaldehyde {2}else{1}}else{0} {
                return Err(invalid("prefix operations contradict the actual classical carbonyl suffix"));
            }
        }
    }
    g.components.push(ComponentV1 {
        id: "molecule".into(),
        atoms: g.atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    });
    g.validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if matches!(domain, OrganicNumberingDomain::CompleteParent) {
        validate_organic_numbering(ast)?;
    }
    // P-29.3.2.1: an endpoint substituent is numbered from its attachment
    // site, not reversed to optimize a closed hydrocarbon's halo locants.
    Ok((g, principal_group))
}

// P-14.4/P-14.5: one typed prefix vocabulary for direct AST comparison.
pub(crate) fn organic_prefix_word_locant(p:&OrganicPrefixAst)->(String,usize){
match p {
                    OrganicPrefixAst::Carbamoyl {locant,citation_word,..}|OrganicPrefixAst::Acyl {locant,citation_word,..}|OrganicPrefixAst::Acyloxy {locant,citation_word,..}|OrganicPrefixAst::Alkoxycarbonyloxy {locant,citation_word,..}|OrganicPrefixAst::Alkoxycarbonyl {locant,citation_word,..}=>(citation_word.clone(),*locant),
                    OrganicPrefixAst::CarbonChild {locant,citation_word,..}=>(citation_word.clone(),*locant),
                    OrganicPrefixAst::Hydroxyimino {locant} => ("hydroxyimino".into(),*locant),
                    OrganicPrefixAst::Nitro {locant} => ("nitro".into(),*locant),
                    OrganicPrefixAst::Oxo {locant} => ("oxo".into(),*locant),
                    OrganicPrefixAst::ChalcogenHydride {locant,atomic_number} => (super::plan::chalcogen_hydride(*atomic_number).into(),*locant),
                    OrganicPrefixAst::Chalcogenylidene {locant,atomic_number} => (match atomic_number {16=>"sulfanylidene",34=>"selanylidene",52=>"tellanylidene",_=>unreachable!()}.into(),*locant),
                    OrganicPrefixAst::Hydroxy { locant } => ("hydroxy".to_string(), *locant),
                    OrganicPrefixAst::Amino { locant } => ("amino".to_string(), *locant),
                    OrganicPrefixAst::SubstitutedAmino { locant, citation_word, .. } => (citation_word.clone(), *locant),
                    OrganicPrefixAst::PeroxyArm{locant,proximal}=>((if *proximal==8{"sulfanyloxy"}else{"hydroxysulfanyl"}).into(),*locant),
                    OrganicPrefixAst::PeroxyAcyl{locant,word,..}|OrganicPrefixAst::ChalcogenCarboxy{locant,word,..}=>(word.clone(),*locant),
                    OrganicPrefixAst::Carboxy { locant } => ("carboxy".to_string(), *locant),
                    OrganicPrefixAst::Cyano {locant} => ("cyano".into(),*locant),
                    OrganicPrefixAst::ChalcogenEther {locant,citation_word,..}|OrganicPrefixAst::AminoOxy {locant,citation_word,..} => (citation_word.clone(),*locant),
                    OrganicPrefixAst::Alkoxy { locant, carbons } => (
                        match carbons {
                            1 => "methoxy",
                            2 => "ethoxy",
                            3 => "propoxy",
                            4 => "butoxy",
                            _ => unreachable!("validated alkoxy"),
                        }
                        .into(),
                        *locant,
                    ),
                    OrganicPrefixAst::Halogen {
                        locant,
                        atomic_number,
                    } => (
                        match atomic_number {
                            9 => "fluoro",
                            17 => "chloro",
                            35 => "bromo",
                            53 => "iodo",
                            _ => unreachable!("validated halo"),
                        }
                        .into(),
                        *locant,
                    ),
                    OrganicPrefixAst::HalogenChalcogen {
                        locant,
                        atomic_number,
                        ligands,
                    } => (
                        super::p67_prefixes::halogen_chalcogen_prefix_name(*atomic_number, ligands)
                            .expect("validated halogen/chalcogen AST"),
                        *locant,
                    ),
                }
}

// P-14.4(c,f,g)/P-63.1.2: interpret numbering constraints directly on the AST,
// rather than asking whether the generator reproduces the input string. This
// rejects 5-chlorohexane but still admits the source-permitted general alcohol
// and acid spellings, which have the same chemical numbering as their PINs.
fn validate_organic_numbering(ast: &OrganicNameAst) -> Result<(), NamingFailure> {
    // P-22/P-65.6.3.5: the actual cyclic owner qualifies its numbered
    // parent/suffix map; the carbon-chain comparator cannot authorize it.
    if matches!(ast.family,ParentFamily::SaturatedChalcogenRing {..}|ParentFamily::SaturatedNitrogenRing|ParentFamily::MancudeDioneRing {..}) {return Ok(());}
    let reverse = |n: usize| {
        if matches!(
            ast.family,
            ParentFamily::BenzoicParent | ParentFamily::BenzamideParent | ParentFamily::AnilineParent | ParentFamily::PhenolParent
        ) {
            if n == 1 { 1 } else { ast.carbons + 2 - n }
        } else {
            ast.carbons + 1 - n
        }
    };
    let key = |offset: usize, reversed: bool| {
        let position = |n| {
            if matches!(ast.family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) {
                ((if reversed { ast.carbons + 1 - n } else { n - 1 }) + offset) % ast.carbons + 1
            } else if reversed {
                reverse(n)
            } else {
                n
            }
        };
        let edge=|l:usize| if ast.family==ParentFamily::UnsaturatedCarbonRing {
            // The edge starts at its written second atom after reversal.
            position(if reversed {l+1}else{l})
        } else if reversed {ast.carbons-l}else{l};
        let mut suffix = match ast.principal {
            OrganicPrincipalAst::Ketone {ref locants}|OrganicPrincipalAst::Aldehyde {ref locants}|OrganicPrincipalAst::ExternalAldehyde {ref locants} => locants.iter().map(|&l|position(l)).collect(),
            OrganicPrincipalAst::Hydride => vec![],
            OrganicPrincipalAst::Alcohol { locant } | OrganicPrincipalAst::Amine { locant } => {
                vec![position(locant)]
            }
            OrganicPrincipalAst::Polyamine { ref locants }|OrganicPrincipalAst::Polyol {ref locants} => {
                locants.iter().map(|&n| position(n)).collect()
            }
            OrganicPrincipalAst::Polyacid {ref locants,..}|OrganicPrincipalAst::ExternalAmide {ref locants}|OrganicPrincipalAst::ExternalNitrile {ref locants}=>locants.iter().map(|&n|position(n)).collect(),
            OrganicPrincipalAst::Dinitrile=>vec![position(1),position(ast.carbons)],
            OrganicPrincipalAst::Amide {count:2}=>vec![position(1),position(ast.carbons)],
            _ => vec![position(1)],
        };
        suffix.sort_unstable();
        let mut prefixes = ast
            .prefixes
            .iter()
            .map(|p| {
                let (word,locant)=organic_prefix_word_locant(p);
                (word, position(locant))
            })
            .collect::<Vec<_>>();
        let mut all = prefixes.iter().map(|(_, n)| *n).collect::<Vec<_>>();
        all.sort_unstable();
        // P-14.4/P-14.5: inverse numbering uses the same own-group
        // comparison as realization; an attachment N locant is not a letter.
        prefixes.sort_by(|a, b| super::preferred::compare_iupac_alphanumerical_names(&a.0, &b.0)
            .then_with(|| a.1.cmp(&b.1)));
        let edges=ast.parent_multiple_bonds.iter().map(|&(l,k)|(edge(l),k)).collect::<Vec<_>>();
        let (multiple,doubles)=super::plan::bond_locants(&edges,ast.carbons);
        (
            suffix,
            multiple,
            doubles,
            all,
            prefixes.into_iter().map(|(_, n)| n).collect::<Vec<_>>(),
        )
    };
    // P-14.4/P-62.2.4: unanchored benzene needs all starts/directions;
    // no generator output is consulted for this topology-level constraint.
    let offsets = if matches!(ast.family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) {
        ast.carbons
    } else {
        1
    };
    if (0..offsets).any(|offset| {
        [false, true]
            .into_iter()
            .any(|reverse| key(offset, reverse) < key(0, false))
    }) {
        return Err(invalid(
            "P-14.4 parent numbering is inferior to the opposite direction",
        ));
    }
    Ok(())
}

/// Optional second step. A generator failure remains analysis information and
/// does not retroactively turn a successfully interpreted name into a syntax error.
pub fn analyze_organic_name(name: &str) -> Result<Option<OrganicNameAnalysis>, NamingFailure> {
    let Some(parsed) = parse_organic_name(name)? else {
        return Ok(None);
    };
    // P-52.2.5: preserve direct AST interpretation, but leave four or
    // more ring systems to the phane/multiplicative name owner.
    if let Some(OrganicPrincipalGroupAtoms::Polyamine {..})=&parsed.principal_group
        && !parsed.ast.nitrogen_children.is_empty()
        && parsed.graph.bonds.len()>=parsed.graph.atoms.len()+3 {
        return Ok(None);
    }
    Ok(Some(analyze_parsed_organic_name(name, parsed)))
}

// P-44/P-65.1.2.2/P-66.1.1.1/P-66.5.1.1: bind the exact supplied
// suffix atoms and written parent numbering to the selected actual plan.
// No generated word or name comparison is used as an interpretation gate.
// P-45.5: preference loss alone does not invalidate a complete source map.
#[derive(Clone,Copy)]
enum ParentMapQualification {Preferred,GeneralAlternative,Unqualified}
fn terminal_parent_map_qualification(graph:&ChemicalGraphV1,group:&Option<OrganicPrincipalGroupAtoms>,ast:&OrganicNameAst)->ParentMapQualification {
    use super::plan::GroupRole as R;
    let Some(role)=ast.principal.external_terminal_role().or_else(||match ast.principal {
        OrganicPrincipalAst::Acid|OrganicPrincipalAst::Polyacid {..}=>Some(R::PrincipalAcid),
        OrganicPrincipalAst::Ester {..}=>Some(R::PrincipalEster),
        OrganicPrincipalAst::Amide {..}=>Some(R::PrincipalAmide),
        OrganicPrincipalAst::Nitrile|OrganicPrincipalAst::Dinitrile=>Some(R::PrincipalNitrile),_=>None,
    }) else{return ParentMapQualification::Unqualified;};
    let expected=match group {
        Some(OrganicPrincipalGroupAtoms::Polyacid {sites})=>sites.iter().map(|(c,_,_)|c.clone()).collect::<std::collections::BTreeSet<_>>(),
        Some(OrganicPrincipalGroupAtoms::Acid {carbon,..})=>std::collections::BTreeSet::from([carbon.clone()]),
        Some(OrganicPrincipalGroupAtoms::Ester {carbon,..})=>std::collections::BTreeSet::from([carbon.clone()]),
        Some(OrganicPrincipalGroupAtoms::Amide {sites})=>sites.iter().map(|(c,_,_)|c.clone()).collect(),
        Some(OrganicPrincipalGroupAtoms::ExternalNitrile {sites})=>sites.iter().map(|(c,_)|c.clone()).collect(),
        Some(OrganicPrincipalGroupAtoms::Dinitrile {sites})=>sites.iter().map(|(c,_)|c.clone()).collect(),
        Some(OrganicPrincipalGroupAtoms::Nitrile {carbon,..})=>std::collections::BTreeSet::from([carbon.clone()]),
        _=>return ParentMapQualification::Unqualified,
    };
    // P-66.1.1.3: a unique actual N-substituted amide uses the
    // existing complete N-child/primary-reference plan. Only this parent
    // reference participates in numbering; the returned source graph stays full.
    let p=if !ast.nitrogen_children.is_empty()&&role==R::PrincipalAmide {
        let Ok(Some(plan))=super::amide_plan::plan_substituted_amide(graph) else{return ParentMapQualification::Unqualified;};
        let Some(OrganicPrincipalGroupAtoms::Amide {sites})=group else{return ParentMapQualification::Unqualified;};
        // P-12/P-66: source numbering and General construction are
        // independent of a subordinate acyl's deferred PIN selection.
        return if !plan.source_numbering_qualified(ast.carbons,sites) {ParentMapQualification::Unqualified}
            else if plan.preferred_issue().is_some() {ParentMapQualification::GeneralAlternative}
            else {ParentMapQualification::Preferred};
    }else {let Ok(Some(plan))=plan_organic_graph(graph) else{return ParentMapQualification::Unqualified;};let Some(p)=plan.structure else{return ParentMapQualification::Unqualified;};p};
    if p.groups().iter().any(|a|a.role.is_principal()&&a.role!=role){return ParentMapQualification::Unqualified;}
    let selected=p.groups().iter().filter(|a|a.role==role).filter_map(|a|match &a.occurrence {
        crate::chemistry::FunctionalOccurrence::Carboxyl {carbon,..}|crate::chemistry::FunctionalOccurrence::Ester {carbon,..}|crate::chemistry::FunctionalOccurrence::PrimaryCarboxamide {carbon,..}|crate::chemistry::FunctionalOccurrence::Nitrile {carbon,..}=>Some(carbon.clone()),_=>None,
    }).collect::<std::collections::BTreeSet<_>>();
    if selected==expected&&super::plan::source_parent_plan_qualified(&p,graph,ast.carbons) {
        // P-12/P-100: correct numbering does not discharge the
        // subordinate acyl's independent preferred-parent obligation.
        if p.preferred_parent_issue().is_some() {ParentMapQualification::GeneralAlternative}
        else {ParentMapQualification::Preferred}
    }
    else if p.p45_general_parent_map(graph,ast.carbons,role,&expected) {ParentMapQualification::GeneralAlternative}
    else {ParentMapQualification::Unqualified}
}

// P-12.1/P-65.1.2.2/P-66.1.1.1/P-66.5.1.1: qualification belongs
// to the directly interpreted terminal operation and its actual parent map.
pub(crate) fn external_terminal_name_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    use super::general::NameDesignation as D;
    let ast=parse_organic_ast(name).ok()??;ast.principal.external_terminal_role()?;
    let p=match interpret_mapped_organic_ast(ast) {Ok(p)=>p,Err(_)=>return Some(None)};
    Some(if p.ast.unqualified_syntax {None}else{Some(if p.ast.general_form {D::GeneralSystematic}else if name=="benzonitrile" {D::RetainedPreferred}else{D::Preferred})})
}

// P-12.1/.3/P-66.1.1.1.2: name properties follow the interpreted amide
// parent and mapped source selection. A request tag is not retained-PIN proof.
pub(crate) fn amide_name_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    use super::general::NameDesignation as D;
    if !name.ends_with("amide") {return None;}
    let ast=match parse_organic_ast(name) {Ok(Some(ast))=>ast,_=>return None};
    if !matches!(ast.principal,OrganicPrincipalAst::Amide {..}) {return None;}
    let parsed=match interpret_mapped_organic_ast(ast) {Ok(p)=>p,Err(_)=>return Some(None)};
    if parsed.ast.unqualified_syntax {return Some(None);}
    if parsed.ast.general_form {return Some(Some(D::GeneralSystematic));}
    if !parsed.ast.nitrogen_children.is_empty() {
        if matches!(parsed.ast.principal,OrganicPrincipalAst::Amide {count} if count>1) {return Some(Some(D::Preferred));}
        // P-66.1.1.3/P-66.1.2/P-14.4: the complete original graph,
        // suffix atoms and written numbering establish source qualification.
        return Some(match terminal_parent_map_qualification(&parsed.graph,&parsed.principal_group,&parsed.ast) {
            ParentMapQualification::Preferred=>Some(D::Preferred),
            ParentMapQualification::GeneralAlternative=>Some(D::GeneralSystematic),
            ParentMapQualification::Unqualified=>None,
        });
    }
    let plan=match plan_organic_graph(&parsed.graph) {Ok(Some(p))=>p.structure.unwrap(),_=>return Some(None)};
    if !plan.render().is_ok_and(|r|r.name==name) {return Some(None);}
    let count=plan.groups().iter().filter(|g|g.role==super::plan::GroupRole::PrincipalAmide).count();
    let retained=plan.substituents().is_empty() && (plan.parent_family()==ParentFamily::BenzamideParent
        || plan.parent_family()==ParentFamily::SaturatedCarbonChain
            && ((count==1&&plan.numbering().len()<=2)||(count==2&&plan.numbering().len()==2)));
    Some(Some(if retained {D::RetainedPreferred}else{D::Preferred}))
}

// P-12/P-64.2.1/P-66.6.1.2.1: retained status is independent of
// compatibility kind. These are real suffix operations, never answer graphs.
pub(crate) fn carbonyl_name_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    use super::general::NameDesignation as D;
    if !name.ends_with("one") && !name.ends_with("al") && !name.ends_with("aldehyde") {return None;}
    let ast=parse_organic_ast(name).ok()??;
    if !matches!(ast.principal,OrganicPrincipalAst::Ketone {..}|OrganicPrincipalAst::Aldehyde {..}|OrganicPrincipalAst::ExternalAldehyde {..}) {return None;}
    let parsed=interpret_mapped_organic_ast(ast).ok()?;
    if parsed.ast.unqualified_syntax {return Some(None);}
    if parsed.ast.carbonyl_spelling==Some(CarbonylParentSpelling::RetainedBenzeneDialdehyde) {
        let facts=crate::chemistry::functional_occurrences(&parsed.graph).ok()?;
        return Some((super::plan::principal_functional_class(&parsed.graph,&facts)==Some("aldehydes")).then_some(D::RetainedGeneral));
    }
    if parsed.ast.carbonyl_spelling==Some(CarbonylParentSpelling::Acetone) {
        // P-64.2.1.2/P-41: a retained source need not choose the PIN's
        // parent, but a senior suffix class cannot be hidden by this word.
        let facts=crate::chemistry::functional_occurrences(&parsed.graph).ok()?;
        return Some((super::plan::principal_functional_class(&parsed.graph,&facts)==Some("ketones"))
            .then_some(D::RetainedGeneral));
    }
    // P-52.2.8: a separately proved General chain alternative need not
    // cite the preferred ring's actual carbonyl atoms as its own suffix set.
    if parsed.ast.general_form&&general_chain_alternative_qualified(&parsed.graph,&parsed.ast,&parsed.principal_group) {return Some(Some(D::GeneralSystematic));}
    // P-41/P-12: do not confer PIN when the written suffix omits
    // another principal occurrence or the actual mapped choice is unresolved.
    let plan=match plan_organic_graph(&parsed.graph) {Ok(Some(p))=>p.structure?,_=>return Some(None)};
    let role=if matches!(parsed.ast.principal,OrganicPrincipalAst::Ketone {..}) {super::plan::GroupRole::PrincipalKetone}else{super::plan::GroupRole::PrincipalAldehyde};
    let Some(OrganicPrincipalGroupAtoms::Carbonyl {sites})=&parsed.principal_group else {return Some(None);};
    let expected=sites.iter().map(|(c,_)|c.clone()).collect::<std::collections::BTreeSet<_>>();
    let actual=plan.groups().iter().filter(|g|g.role==role).filter_map(|g|if let crate::chemistry::FunctionalOccurrence::Carbonyl {carbon,..}=&g.occurrence {Some(carbon.clone())}else{None}).collect::<std::collections::BTreeSet<_>>();
    // P-44/P-45/P-12: tied symmetric source paths may use different
    // actual atom IDs. A numbered whole-tree automorphism proves equivalence.
    if expected.len()!=actual.len() || expected!=actual && !super::plan::source_parent_path_qualified(&parsed.graph,parsed.ast.carbons) {return Some(None);}
    // A preferred suffix and parent do not upgrade a General-only acyl child.
    if parsed.ast.general_form || plan.preferred_parent_issue().is_some() {return Some(Some(D::GeneralSystematic));}
    Some(Some(if matches!(name,"formaldehyde"|"acetaldehyde"|"benzaldehyde") {D::RetainedPreferred}else{D::Preferred}))
}

// P-41/P-44.1.1/P-52.2.8: source class and actual suffix identities
// are part of the General alternative certificate, not only carbon numbering.
fn general_chain_alternative_qualified(graph:&ChemicalGraphV1,ast:&OrganicNameAst,group:&Option<OrganicPrincipalGroupAtoms>)->bool {
    use super::plan::GroupRole as R;
    let (role,sites)=match (&ast.principal,group) {
        (OrganicPrincipalAst::Alcohol {..},Some(OrganicPrincipalGroupAtoms::Alcohol {oxygen,..}))=>(Some(R::PrincipalAlcohol),std::collections::BTreeSet::from([oxygen.clone()])),
        (OrganicPrincipalAst::Polyol {..},Some(OrganicPrincipalGroupAtoms::Polyol {sites}))=>(Some(R::PrincipalAlcohol),sites.iter().map(|(_,o)|o.clone()).collect()),
        (OrganicPrincipalAst::Amine {..},Some(OrganicPrincipalGroupAtoms::Amine {nitrogen,..}))=>(Some(R::PrincipalAmine),std::collections::BTreeSet::from([nitrogen.clone()])),
        (OrganicPrincipalAst::Polyamine {..},Some(OrganicPrincipalGroupAtoms::Polyamine {sites}))=>(Some(R::PrincipalAmine),sites.iter().map(|(_,n)|n.clone()).collect()),
        (OrganicPrincipalAst::Ketone {..},Some(OrganicPrincipalGroupAtoms::Carbonyl {sites}))=>(Some(R::PrincipalKetone),sites.iter().map(|(c,_)|c.clone()).collect()),
        (OrganicPrincipalAst::Aldehyde {..}|OrganicPrincipalAst::ExternalAldehyde {..},Some(OrganicPrincipalGroupAtoms::Carbonyl {sites}))=>(Some(R::PrincipalAldehyde),sites.iter().map(|(c,_)|c.clone()).collect()),
        (OrganicPrincipalAst::Acid,Some(OrganicPrincipalGroupAtoms::Acid {carbon,..}))=>(Some(R::PrincipalAcid),std::collections::BTreeSet::from([carbon.clone()])),
        (OrganicPrincipalAst::Polyacid {..},Some(OrganicPrincipalGroupAtoms::Polyacid {sites}))=>(Some(R::PrincipalAcid),sites.iter().map(|(c,_,_)|c.clone()).collect()),
        (OrganicPrincipalAst::Amide {..}|OrganicPrincipalAst::ExternalAmide {..},Some(OrganicPrincipalGroupAtoms::Amide {sites}))=>(Some(R::PrincipalAmide),sites.iter().map(|(c,_,_)|c.clone()).collect()),
        (OrganicPrincipalAst::Nitrile,Some(OrganicPrincipalGroupAtoms::Nitrile {carbon,..}))=>(Some(R::PrincipalNitrile),std::collections::BTreeSet::from([carbon.clone()])),
        (OrganicPrincipalAst::Dinitrile,Some(OrganicPrincipalGroupAtoms::Dinitrile {sites}))|(OrganicPrincipalAst::ExternalNitrile {..},Some(OrganicPrincipalGroupAtoms::ExternalNitrile {sites}))=>(Some(R::PrincipalNitrile),sites.iter().map(|(c,_)|c.clone()).collect()),
        (OrganicPrincipalAst::Hydride,None)=>(None,std::collections::BTreeSet::new()),
        _=>return false,
    };
    // P-65.1.5.1: a terminal compound prefix on a shorter
    // acyclic acid is General. Verify the same suffix, entire written
    // path and actual localized final site in the longer parent.
    if role==Some(R::PrincipalAcid)&&ast.family==ParentFamily::SaturatedCarbonChain
        &&ast.carbons>=2&&let [OrganicPrefixAst::ChalcogenCarboxy{locant,..}|OrganicPrefixAst::PeroxyAcyl{locant,..}]=ast.prefixes.as_slice()
        &&*locant==ast.carbons&&let Ok(Some(plan))=plan_organic_graph(graph)&&let Some(p)=plan.structure
        &&p.parent_family()==ParentFamily::SaturatedCarbonChain&&p.numbering().len()==ast.carbons+1
        &&p.numbering().iter().take(ast.carbons).zip(&graph.atoms).all(|(n,a)|n.atom==a.id)
        &&sites.len()==1&&sites.contains(&p.numbering()[0].atom)
        &&let Some(end)=p.numbering().last()
    {
        return match &ast.prefixes[0] {
            OrganicPrefixAst::ChalcogenCarboxy{double,single,..}=>crate::chemistry::terminal_chalcogens(graph,&end.atom)
                .is_some_and(|pair|(pair.double.atomic_number,pair.single.atomic_number)==(*double,*single)),
            OrganicPrefixAst::PeroxyAcyl{elements,..}=>crate::chemistry::peroxy_chalcogens(graph,&end.atom)
                .is_some_and(|atoms|atoms.map(|a|a.atomic_number)==*elements),
            _=>false,
        };
    }
    // P-65.1.6.3: a terminal formyl on an unbranched acid may
    // describe the same chain with one fewer numbered carbon. Require
    // the exact suffix atom, the complete written path and a final CHO.
    if role==Some(R::PrincipalAcid)&&ast.family==ParentFamily::SaturatedCarbonChain
        &&ast.carbons>=2&&matches!(ast.prefixes.as_slice(),[OrganicPrefixAst::Acyl {locant,source,..}]
            if *locant==ast.carbons&&source.graph().atoms.len()==2)
        &&let Ok(Some(plan))=plan_organic_graph(graph)&&let Some(p)=plan.structure
        &&p.parent_family()==ParentFamily::SaturatedCarbonChain&&p.numbering().len()==ast.carbons+1
        &&p.numbering().iter().take(ast.carbons).zip(&graph.atoms).all(|(n,a)|n.atom==a.id)
        &&sites.len()==1&&sites.contains(&p.numbering()[0].atom)
        &&let Some(end)=p.numbering().last()
        &&graph.atoms.iter().any(|a|a.id==end.atom&&a.implicit_hydrogens==1)
        &&p.groups().iter().any(|g|g.role==R::OxoPrefix&&g.parent_atom==end.atom) {
        return true;
    }
    // P-66.1.1.4.1.1: a terminal carbamoyl source is explicitly
    // General beside amino/oxo. Its acid/ester suffix set must be unchanged.
    if contains_amide_prefix(&ast.prefixes)&&ast.carbons>=2&&matches!(role,Some(R::PrincipalAcid)) {
        if let Ok(Some(plan))=plan_organic_graph(graph)&&let Some(p)=plan.structure {
            let actual=p.groups().iter().filter(|g|g.role.is_principal()).filter_map(|g|match &g.occurrence {
                crate::chemistry::FunctionalOccurrence::Carboxyl {carbon,..} if g.role==R::PrincipalAcid=>Some(carbon.clone()),_=>None,
            }).collect::<std::collections::BTreeSet<_>>();
            let selected=p.numbering().iter().map(|n|n.atom.clone()).collect::<Vec<_>>();
            let written=graph.atoms.iter().take(ast.carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
            if actual==sites&&selected.len()==written.len()+1&&matches!(p.parent_family(),ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)
                &&super::plan::carbamoyl_prefix::terminal_extensions(graph,&written).is_ok_and(|xs|xs.iter().any(|x|super::rooted_residue::numbered_graph_equivalent(graph,x,&selected))) {return true;}
        }
    }
    super::plan::general_ring_chain_source_qualified(graph,ast.carbons,role,&sites)
}

// P-63.1.2/P-44/P-14: exact actual OH atoms and a complete numbered
// graph prove the source parent; no generated word/string is an admission gate.
fn hydroxy_parent_map_qualified(graph:&ChemicalGraphV1,group:&Option<OrganicPrincipalGroupAtoms>,ast:&OrganicNameAst,general:&mut bool)->bool {
    let expected=match group {
        Some(OrganicPrincipalGroupAtoms::Alcohol {oxygen,..})=>std::collections::BTreeSet::from([oxygen.clone()]),
        Some(OrganicPrincipalGroupAtoms::Polyol {sites})=>sites.iter().map(|(_,o)|o.clone()).collect(),
        _=>return false,
    };
    let Ok(Some(plan))=plan_organic_graph(graph) else{return false;};let Some(p)=plan.structure else{return false;};
    if let Some(mut arms)=p.repeated_alcohol_arms(){
        let path=graph.atoms.iter().take(ast.carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
        *general=arms.any(|(ids,_)|ids==path && expected==p.groups().iter().filter_map(|g|{
            if let crate::chemistry::FunctionalOccurrence::Hydroxy {carbon,oxygen}=&g.occurrence
                && ids.contains(carbon){Some(oxygen.clone())}else{None}
        }).collect());
        return false;
    }
    if p.groups().iter().any(|g|g.role.is_principal()&&g.role!=super::plan::GroupRole::PrincipalAlcohol) {return false;}
    let selected=p.groups().iter().filter(|g|g.role==super::plan::GroupRole::PrincipalAlcohol).filter_map(|g|
        if let crate::chemistry::FunctionalOccurrence::Hydroxy {oxygen,..}=&g.occurrence {Some(oxygen.clone())}else{None}).collect::<std::collections::BTreeSet<_>>();
    if expected!=selected {return false;}
    let full=super::plan::hydroxy_fully_occupied(&p);
    // P-14.3.4.5: an unlocanted, fully OH-occupied unique C3 parent
    // does not assert the assembler's arbitrary implicit site orientation.
    if full&&ast.carbons==3&&ast.family==ParentFamily::UnsaturatedCarbonChain&&ast.parent_multiple_bonds.len()==1&&ast.prefixes.is_empty() {
        let written=graph.atoms.iter().take(ast.carbons).map(|a|a.id.clone()).collect::<std::collections::BTreeSet<_>>();
        return p.numbering().iter().map(|n|n.atom.clone()).collect::<std::collections::BTreeSet<_>>()==written;
    }
    super::plan::source_parent_plan_qualified(&p,graph,ast.carbons)
}
pub(crate) fn hydroxy_name_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    use super::general::NameDesignation as D;
    if !name.ends_with("ol") {return None;}
    let ast=parse_organic_ast(name).ok()??;
    if !matches!(ast.principal,OrganicPrincipalAst::Alcohol {..}|OrganicPrincipalAst::Polyol {..}) {return None;}
    let parsed=match interpret_mapped_organic_ast(ast) {Ok(p)=>p,Err(_)=>return Some(None)};
    if parsed.ast.unqualified_syntax {return Some(None);}
    if parsed.ast.general_form {return Some(Some(D::GeneralSystematic));}
    // P-12.1/.3/P-63.1.1.1: reuse the existing retained-name profile;
    // identifying a retained mother does not create a second name classifier.
    if parsed.ast.family==ParentFamily::PhenolParent {return None;}
    Some(Some(D::Preferred))
}

// P-12/P-44/P-45: migrated branched source properties follow actual
// written parent maps, independently of re-rendered name-string equality.
pub(crate) fn branched_parent_name_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    let ast=parse_organic_ast(name).ok()??;
    if ast.principal==OrganicPrincipalAst::Hydride || !ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::CarbonChild {..})) {return None;}
    let parsed=interpret_mapped_organic_ast(ast).ok()?;
    if parsed.ast.unqualified_syntax || retained_amino_ast_preference_pending(&parsed.ast) {return Some(None);}
    Some(Some(if parsed.ast.general_form {super::general::NameDesignation::GeneralSystematic}else{super::general::NameDesignation::Preferred}))
}

// This structural method comparison is also consumed by public name
// properties, before individual suffix owners can grant a designation.
fn amido_multiplicative_parent(parsed:&mut ParsedOrganicName)->Result<Option<super::n_parent_link::NParentLinkPlan>,NamingFailure> {
    if !contains_amide_prefix(&parsed.ast.prefixes) {return Ok(None);}
    let plan=super::n_parent_link::plan_n_parent_links(&parsed.graph)?;
    if let Some(p)=&plan {match p.preferred_method() {
        crate::family::FamilyAttempt::NotApplicable=>return Ok(None),
        crate::family::FamilyAttempt::Owned(result)=>result?,
    }}
    if plan.is_some()&&!parsed.ast.unqualified_syntax {parsed.ast.general_form=true;}
    Ok(plan)
}

pub(crate) fn amido_method_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    // Lexical rejection only saves unrelated parses; chemical eligibility
    // is proved from the interpreted AST and original graph below.
    if !name.contains("amido") {return None;}
    let mut parsed=parse_organic_name(name).ok()??;
    match amido_multiplicative_parent(&mut parsed) {
        Ok(None)=>match plan_organic_graph(&parsed.graph) {
            Ok(Some(p)) if p.structure.as_ref().is_some_and(|p|p.preferred_parent_issue().is_some())=>
                Some((!parsed.ast.unqualified_syntax).then_some(super::general::NameDesignation::GeneralSystematic)),
            Err(_)=>Some(None),
            _=>None,
        },
        Err(_)=>Some(None),
        Ok(Some(_))=>Some((!parsed.ast.unqualified_syntax).then_some(super::general::NameDesignation::GeneralSystematic)),
    }
}

/// P-12.4/P-14.3.3: optional preferred-form analysis consumes the graph from
/// the already completed direct parse; it is not parser admission.
pub(super) fn analyze_parsed_organic_name(
    name: &str,
    mut parsed: ParsedOrganicName,
) -> OrganicNameAnalysis {
    // P-41/P-66.5.1.3.1: a legal oxo-nitrile AST may select a functional-
    // class acyl cyanide rather than this substitutive suffix family. Resolve
    // the owning class after construction, without changing parser admission.
    // P-45.1.1: local substitutive parent/numbering validity does not
    // outrank an eligible multiplicative construction. The graph has already
    // been interpreted; this comparison changes name properties only.
    let multiplied=amido_multiplicative_parent(&mut parsed);
    let mut source_preference_issue=None;
    let preferred = match multiplied {
        Ok(Some(plan))=>{
            plan.render(crate::NameKind::Preferred)
        },
        Err(error)=>Err(error),
        Ok(None)=>if alpha_oxo_nitrile(&parsed.ast.principal,parsed.ast.carbons,&parsed.ast.prefixes) {
        super::p66_nitriles::name_p66_5_preferred(&parsed.graph)
    } else if matches!(parsed.ast.principal,OrganicPrincipalAst::Amide {..}|OrganicPrincipalAst::ExternalAmide {..}) && !parsed.ast.nitrogen_children.is_empty() {
        super::amide_plan::plan_substituted_amide(&parsed.graph).and_then(|p|p.ok_or_else(||unsupported("amide parent selection remains outside migrated domain"))).and_then(|p|{
            source_preference_issue=p.preferred_issue();
            p.render()
        })
    } else if matches!(parsed.ast.principal,OrganicPrincipalAst::Polyamine {..}) && !parsed.ast.nitrogen_children.is_empty() {
        super::linear_polyamine::name(&parsed.graph).and_then(|n|match n {
            Some(n)=>Ok(n),
            None=>super::indexed_polyamine::name(&parsed.graph).and_then(|n|n.ok_or_else(||unsupported("indexed amine parent comparison outside proved scope"))),
        })
    } else {match super::amine_plan::plan_neutral_amine_graph(&parsed.graph) {
        Ok(Some(plan)) => plan.render(),
        Err(error) => Err(error),
        Ok(None) => plan_organic_graph(&parsed.graph)
            .and_then(|p| {
                p.ok_or_else(|| unsupported("parsed structure is outside the preferred planner"))
            })
            .and_then(|p| {
                let p=p.structure.as_ref().unwrap();
                source_preference_issue=p.preferred_parent_issue();
                if source_preference_issue.is_some()&&!parsed.ast.unqualified_syntax {parsed.ast.general_form=true;}
                p.render()
            }),
    }}};
    // P-63.1.2/P-44/P-14: the OH source is proved by its typed
    // suffix identities, selected parent map and independent writing rules.
    let hydroxy=matches!(parsed.ast.principal,OrganicPrincipalAst::Alcohol {..}|OrganicPrincipalAst::Polyol {..});
    let terminal=parsed.ast.principal.external_terminal_role().is_some()
        ||matches!(parsed.ast.family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) && matches!(parsed.ast.principal,OrganicPrincipalAst::Ester {..})
        ||matches!(parsed.ast.principal,OrganicPrincipalAst::Amide {..})&&!parsed.ast.nitrogen_children.is_empty()
        ||contains_ester_prefix(&parsed.ast.prefixes)||contains_amide_prefix(&parsed.ast.prefixes);
    let input_is_preferred=preferred.as_ref().ok().map(|r|!parsed.ast.unqualified_syntax&&!parsed.ast.general_form&&(hydroxy||terminal||r.name==name||matches!(parsed.ast.principal,OrganicPrincipalAst::Polyamine {..})&&!parsed.ast.nitrogen_children.is_empty()&&super::indexed_polyamine::plain(name)==r.name));
    OrganicNameAnalysis {
        parsed,
        preferred,
        input_is_preferred,
        source_preference_issue,
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MononuclearSubstituentAst {
    Phenyl,
    /// P-29.2/P-57.1.5: real ring skeleton and prefix AST, free valence at1.
    CarbonRing {carbons:usize,aromatic:bool,parent_multiple_bonds:Vec<(usize,BondKind)>,prefixes:Vec<OrganicPrefixAst>},
    Halogen {
        atomic_number: u8,
    },
    Hydrocarbyl {
        carbons: usize,
        attachment_locant: usize,
        parent_multiple_bonds: Vec<(usize,BondKind)>,
        order: crate::graph::FreeValenceOrderV1,
        prefixes: Vec<OrganicPrefixAst>,
    },
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MononuclearNameAst {
    pub parent_atomic_number: u8,
    pub substituents: Vec<MononuclearSubstituentAst>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParsedMononuclearName {
    pub ast: MononuclearNameAst,
    pub graph: ChemicalGraphV1,
    /// P-16/P-57: supplied source spelling, independent of selection.
    pub syntax_qualified: bool,
    pub general_form: bool,
}

// P-29/P-57/P-16: the source word and its actual residue are separate.
pub(crate) struct ParsedCarbonResidueWord {
    /// P-63.2.2.2: retained substitutable components can admit a General
    /// source parent different from the selected ordinary carbon parent.
    pub syntax_without_parent_selection:bool,
    pub unit: MononuclearSubstituentAst,
    pub general_form: bool,
    pub syntax_qualified: bool,
}
// P-46.0/P-16.3/.5: consume a complete source carbon unit with balanced
// derived marks; recursive calls always interpret a shorter inner word.
// P-16.3/.5/P-65.1.7: source child parsing is independent of naming.
fn acyl_prefix_token(word:&str,later_simple:bool,unlocanted:bool)->Result<Option<(&str,usize,super::functional_acyl::ParsedFunctionalAcyl,String,bool)>,NamingFailure> {
    let frames=super::orthography::source_multipliers(word);
    for (count,term) in frames {
        let Some(text)=word.strip_prefix(term) else {continue;};
        let framed=text.starts_with(['(','[','{']);
        let (inner,tail)=if framed {
            let mut stack=Vec::new();let mut close=None;
            for (i,ch) in text.char_indices() {match ch {
                '('=>stack.push(')'), '['=>stack.push(']'), '{'=>stack.push('}'),
                ')'|']'|'}'=>{if stack.pop()!=Some(ch) {return Err(invalid("mismatched acyl enclosure"));}if stack.is_empty(){close=Some(i);break;}},_=>()
            }}
            let Some(i)=close else {return Err(invalid("unclosed acyl child"));};(&text[1..i],&text[i+1..])
        } else {
            // P-65.1.7.3.1: acryloyl contains an earlier `yl`
            // inside its retained stem; consume the complete acyl ending.
            let Some(i)=text.find("oyl").map(|i|i+3).or_else(||text.find("yl").map(|i|i+2)) else {continue;};
            if !text[..i].bytes().all(|b|b.is_ascii_alphabetic()) {continue;}
            (&text[..i],&text[i..])
        };
        if !tail.is_empty()&&!tail.starts_with('-')&&!unlocanted {continue;}
        let Some(source)=super::functional_acyl::parse_functional_acyl_structure(inner)? else {continue;};
        if source.sites().len()!=1 || !source.chalcogen_acyl()&&!source.kinds().iter().all(|k|*k==super::functional_acyl::FunctionalAcylKind::Oxo) {continue;}
        // P-16.5.1.1/.2: retained acryloyl has no internal locant;
        // a systematic prop-2-enoyl does, even for the same actual fragment.
        let complex=source.chalcogen_acyl()||source.reference.compound || inner.contains('-') && source.graph().bonds.iter().any(|b|
            matches!(b.kind,BondKind::Double|BondKind::Triple)&&b.atoms.iter().all(|id|source.graph().atoms.iter().any(|a|&a.id==id&&a.atomic_number==6)));
        let marks=super::plan::derived_residue_marks(inner);
        let qualified=source.source_qualified() && framed==(complex||later_simple) && (!framed||text.starts_with(marks.0))
            && super::alkane::prefix_multiplier(count,complex).as_deref()==Some(term);
        return Ok(Some((tail,count,source,inner.into(),qualified)));
    }
    Ok(None)
}

pub(super) fn carbon_branch_token(word:&str,later_simple:bool,unlocanted:bool)->Result<Option<(&str,usize,MononuclearSubstituentAst,String,bool,bool)>,NamingFailure> {
    if word.len()>4096 {return Err(NamingFailure::ResourceLimit {resource:"carbon branch source bytes".into(),limit:4096,actual:word.len(),rule_area:"P-12/P-46 parser budget".into()});}
    let nesting=word.chars().filter(|c|matches!(c,'('|'['|'{')).count();
    if nesting>16 {return Err(NamingFailure::ResourceLimit {resource:"carbon branch source enclosing units".into(),limit:16,actual:nesting,rule_area:"P-12/P-46 parser budget".into()});}
    for (count,multiplier) in super::orthography::source_multipliers(word) {
            let Some(text)=word.strip_prefix(multiplier) else {continue;};
            let (inner,tail)=if matches!(text.chars().next(),Some('('|'['|'{')) {
                let mut stack=Vec::new();let mut end=None;
                for (i,ch) in text.char_indices() {match ch {
                    '('=>stack.push(')'), '['=>stack.push(']'), '{'=>stack.push('}'),
                    ')'|']'|'}'=>{if stack.pop()!=Some(ch) {return Err(invalid("mismatched carbon branch enclosure"));} if stack.is_empty() {end=Some(i);break;}},_=>()
                }}
                let Some(end)=end else {return Err(invalid("unclosed carbon branch enclosure"));};
                (&text[1..end],&text[end+1..])
            } else {
                // P-29.3.2: consume the complete yl/ylidene/ylidyne
                // suffix; stopping inside ylidene discards a real double bond.
                // Numbered compound words keep their enclosing marks above.
                let Some(mut end)=text.find("yl").map(|i|i+2) else {continue;};
                if text[end..].starts_with("idene") || text[end..].starts_with("idyne") {end+=5;}
                (&text[..end],&text[end..])
            };
            if !tail.is_empty() && !tail.starts_with('-') && !unlocanted {continue;}
            // P-16.5/P-62.2.3: an unframed simple token cannot consume
            // an yl ending inside a different nested prefix grammar.
            if !text.starts_with(['(','[','{']) && !inner.bytes().all(|b|b.is_ascii_alphabetic()) && inner!="tert-butyl" {continue;}
            let Some(parsed)=parse_carbon_residue_word(inner)? else {continue;};
            if !matches!(parsed.unit,MononuclearSubstituentAst::Hydrocarbyl {..}|MononuclearSubstituentAst::CarbonRing {..}|MononuclearSubstituentAst::Phenyl) {continue;}
            // P-57.1.2/.3/P-16: retained simple words do not acquire
            // written locants merely from their internal structural root.
            // P-16.3.2/.4(a,b): having a locant requires enclosure,
            // but only actual substitution makes this component compound.
            let retained=matches!(inner,"acetonyl"|"tert-butyl"|"benzyl"|"benzylidene"|"benzylidyne"|"isopropyl"|"isopropylidene");
            let complex=!retained && matches!(&parsed.unit,MononuclearSubstituentAst::Hydrocarbyl {prefixes,..}|MononuclearSubstituentAst::CarbonRing {prefixes,..} if !prefixes.is_empty());
            let has_locants=!retained && (matches!(&parsed.unit,MononuclearSubstituentAst::Hydrocarbyl {attachment_locant,parent_multiple_bonds,..} if *attachment_locant!=1 || !parent_multiple_bonds.is_empty() && inner.contains('-'))
                ||matches!(&parsed.unit,MononuclearSubstituentAst::CarbonRing {parent_multiple_bonds,..} if !parent_multiple_bonds.is_empty()));
            let framed=text.starts_with(['(','[','{']);
            let marks=super::plan::derived_residue_marks(inner);
            // P-16.5.1.3.2: a required positional enclosure does not
            // make a simple group compound or change its multiplier series.
            let qualified=parsed.syntax_qualified && framed==(complex||has_locants||later_simple||count>1&&(inner.starts_with("dec")||super::orthography::begins_with_multiplicative_prefix(inner))) && (!framed || text.starts_with(marks.0)) && super::alkane::prefix_multiplier(count,complex).as_deref()==Some(multiplier);
            return Ok(Some((tail,count,parsed.unit,inner.into(),qualified,parsed.general_form)));
    }
    Ok(None)
}
// P-29.2/P-29.3.2/P-57.1.1.1/P-57.1.3: actual terminal/internal roots,
// including General-only endpoint method2 and unsubstituted isopropyl.
pub(crate) fn parse_carbon_residue_word(unit: &str) -> Result<Option<ParsedCarbonResidueWord>, NamingFailure> {
    // P-64.5.1/.2.1: acetonyl has a methylene root; acetyl
    // attaches directly at its carbonyl and is parsed by the acyl grammar.
    if unit=="acetonyl" {
        return parsed_carbon_residue(3,1,crate::graph::FreeValenceOrderV1::Single,&[],"2-oxo",true,true);
    }
    let simple=|unit|Some(ParsedCarbonResidueWord {unit,general_form:false,syntax_qualified:true,syntax_without_parent_selection:true});
    // P-57.1.2: retain a real four-carbon tert-butyl tree; no substitution
    // is applied to the retained word itself.
    if unit=="tert-butyl" {return Ok(simple(MononuclearSubstituentAst::Hydrocarbyl {carbons:3,attachment_locant:2,parent_multiple_bonds:vec![],order:crate::graph::FreeValenceOrderV1::Single,prefixes:vec![OrganicPrefixAst::CarbonChild {locant:2,unit:Box::new(MononuclearSubstituentAst::Hydrocarbyl {carbons:1,attachment_locant:1,parent_multiple_bonds:vec![],order:crate::graph::FreeValenceOrderV1::Single,prefixes:vec![]}),citation_word:"methyl".into()}]}));}
    // P-57.1.2: retained prefix templates are real C1-plus-C6 structures,
    // never full-compound answer graphs; substitution is not inferred here.
    for (word,order) in [("benzyl",crate::graph::FreeValenceOrderV1::Single),("benzylidene",crate::graph::FreeValenceOrderV1::Double),("benzylidyne",crate::graph::FreeValenceOrderV1::Triple)] {
        if unit==word {return Ok(simple(MononuclearSubstituentAst::Hydrocarbyl {carbons:1,attachment_locant:1,parent_multiple_bonds:vec![],order,
            prefixes:vec![OrganicPrefixAst::CarbonChild {locant:1,unit:Box::new(MononuclearSubstituentAst::Phenyl),citation_word:"phenyl".into()}]}));}
    }
    if unit=="phenyl" {return Ok(simple(MononuclearSubstituentAst::Phenyl));}
    if let Some(parsed)=parse_carbon_ring_residue(unit)? {return Ok(Some(parsed));}
    for (word,z) in [("bromo",35),("chloro",17),("fluoro",9),("iodo",53)] {
        if unit==word {return Ok(simple(MononuclearSubstituentAst::Halogen{atomic_number:z}));}
    }
    // P-57.1.3: these retained words cannot carry further substitution.
    if matches!(unit,"isopropyl"|"isopropylidene") {
        return Ok(Some(ParsedCarbonResidueWord {unit:MononuclearSubstituentAst::Hydrocarbyl {
            carbons:3,attachment_locant:2,parent_multiple_bonds:vec![],order:if unit=="isopropyl" {crate::graph::FreeValenceOrderV1::Single}else{crate::graph::FreeValenceOrderV1::Double},prefixes:vec![]},
            general_form:true,syntax_qualified:true,syntax_without_parent_selection:true}));
    }
    // P-32.3, PDF339: retained vinyl/allyl allow prefix substitution
    // without extending their carbon chain; isopropenyl is unsubstitutable.
    // These source words are General even when their actual graph has a PIN.
    if unit=="isopropenyl" {return parsed_carbon_residue(3,2,crate::graph::FreeValenceOrderV1::Single,&[(1,BondKind::Double)],"",true,true);}
    for (word,carbons,bond) in [("vinyl",2,1),("allyl",3,2)] {
        if let Some(prefix)=unit.strip_suffix(word) {
            return parsed_carbon_residue(carbons,1,crate::graph::FreeValenceOrderV1::Single,&[(bond,BondKind::Double)],prefix,true,true);
        }
    }
    // P-32.1.1: lexical parent interpretation preserves the written
    // multiple bonds without applying standalone hydrocarbon PIN numbering.
    if let Some(parsed)=parse_unsaturated_carbon_residue(unit)? {return Ok(Some(parsed));}
    let roots=carbon_root_candidates(unit);
    for n in roots {
        for (ending,order) in [("ylidyne",crate::graph::FreeValenceOrderV1::Triple),("ylidene",crate::graph::FreeValenceOrderV1::Double),("yl",crate::graph::FreeValenceOrderV1::Single)] {
            if let Some(stem)=unit.strip_suffix(&format!("-{ending}")) {
                if let Some((parent,number))=stem.rsplit_once('-') {
                    if let Some(prefix)=parent.strip_suffix(&format!("{}an",super::plan::carbon_root(n)?)) {
                        let root=number.parse::<usize>().map_err(|_|invalid("invalid carbon attachment locant"))?;
                        // P-29.2/P-14.3.4.6: mononuclear and ylidyne
                        // endpoint locants are not restored by a General label.
                        let qualified=number==root.to_string()&&!(root==1 && (n==1 || order==crate::graph::FreeValenceOrderV1::Triple));
                        return parsed_carbon_residue(n,root,order,&[],prefix,root==1,qualified);
                    }
                }
            }
            if n==1 || order==crate::graph::FreeValenceOrderV1::Triple {
                if let Some(prefix)=unit.strip_suffix(&format!("{}an{ending}",super::plan::carbon_root(n)?)) {
                    return parsed_carbon_residue(n,1,order,&[],prefix,true,true);
                }
            }
            if let Some(prefix)=unit.strip_suffix(&format!("{}{ending}",super::plan::carbon_root(n)?)) {
                // P-14.3.4.5/P-29.2: the suffix-site-aware interpreter
                // proves complete uniform substitution of this actual residue.
                // Partial unlocanted modifiers still fail that proof; an
                // unconditional numeric-prefix test would reject C2F5 itself.
                return parsed_carbon_residue(n,1,order,&[],prefix,false,true);
            }
        }
    }
    Ok(None)
}
// P-14.3.4.5/P-29.2: reserve the actual free-valence H before
// interpreting an exhaustive modifier; closed-hydrocarbon capacity is wrong.
fn parsed_carbon_residue(carbons:usize,attachment_locant:usize,order:crate::graph::FreeValenceOrderV1,parent_multiple_bonds:&[(usize,BondKind)],prefix:&str,general_form:bool,qualified:bool)
    ->Result<Option<ParsedCarbonResidueWord>,NamingFailure> {
    if attachment_locant==0 || attachment_locant>carbons {return Err(invalid("carbon attachment locant outside its parent"));}
    let removed=match order {crate::graph::FreeValenceOrderV1::Single=>1,crate::graph::FreeValenceOrderV1::Double=>2,crate::graph::FreeValenceOrderV1::Triple=>3};
    let mut sites=vec![attachment_locant;removed];
    // P-14.3.4.5/P-32: reserve each actual bond's additional valence
    // before resolving unlocanted exhaustive modifiers in the source stream.
    for (locant,kind) in parent_multiple_bonds {
        if *locant==0 || *locant>=carbons || !matches!(kind,BondKind::Double|BondKind::Triple) {return Err(invalid("invalid rooted carbon multiple bond"));}
        for _ in 0..if *kind==BondKind::Double {1}else{2} {sites.extend([*locant,locant+1]);}
    }
    // P-29.3.2: the residue grammar has already identified the carbon
    // parent. Enter the shared prefix parser directly with reserved sites,
    // without rediscovering a synthetic complete parent at every level.
    let parent=Some((prefix.to_owned(),ParentFamily::SaturatedCarbonChain,carbons,OrganicPrincipalAst::Hydride,false));
    let Some(ast)=finish_selected_organic_ast(parent,prefix,None,Vec::new(),true,None,false,Some(&sites),0,0)?
        else {return Ok(None);};
    if ast.family!=ParentFamily::SaturatedCarbonChain || ast.principal!=OrganicPrincipalAst::Hydride
        || ast.prefixes.iter().any(|p|!matches!(p,OrganicPrefixAst::AminoOxy {..}|OrganicPrefixAst::Carbamoyl {..}|OrganicPrefixAst::Carboxy {..}|OrganicPrefixAst::Cyano {..}|OrganicPrefixAst::ChalcogenEther {..}|OrganicPrefixAst::Alkoxycarbonyloxy {..}|OrganicPrefixAst::Alkoxycarbonyl {..}|OrganicPrefixAst::Acyloxy {..}|OrganicPrefixAst::Alkoxy {..}|OrganicPrefixAst::Acyl {..}|OrganicPrefixAst::Oxo {..}|OrganicPrefixAst::PeroxyAcyl {..}|OrganicPrefixAst::ChalcogenCarboxy {..}|OrganicPrefixAst::ChalcogenHydride {..}|OrganicPrefixAst::Chalcogenylidene {..}|OrganicPrefixAst::CarbonChild {..}|OrganicPrefixAst::Halogen{..}|OrganicPrefixAst::Hydroxy {..}|OrganicPrefixAst::Amino {..}|OrganicPrefixAst::SubstitutedAmino {..})) {return Ok(None);}
    // P-46/P-12: compare the written path mapping against structural
    // candidates only as a source property; never gate graph construction.
    let (branch_qualified,terminal_general)={
        let (g,root)=carbon_residue_graph_at(carbons,attachment_locant,order,parent_multiple_bonds,&ast.prefixes)?;
        let written=g.atoms.iter().take(carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
        let preferred=super::rooted_residue::source_path_qualified(&g,&root,&written,order);
        let general=!preferred&&contains_amide_prefix(&ast.prefixes)&&super::plan::carbamoyl_prefix::terminal_extensions(&g,&written)?.iter().any(|x|super::rooted_residue::source_path_qualified(&g,&root,x,order));
        // P-65.6.3.2.3: a terminal alkoxycarbonyl prefix is a
        // General alternative only if adding that actual ester carbon
        // proves the complete rooted parent. No internal path may be lost.
        let mut ester_general=false;
        if !preferred && !general && ast.prefixes.iter().any(|p|
            matches!(p,OrganicPrefixAst::Alkoxycarbonyl{locant,..} if *locant==carbons))
            && let Some(last)=written.last()
        {
            for f in crate::chemistry::functional_occurrences(&g).map_err(|m|invalid(&m))? {
                let crate::chemistry::FunctionalOccurrence::Ester{carbon,..}=f else{continue;};
                if written.contains(&carbon)||!g.bonds.iter().any(|b|b.kind==crate::graph::BondKind::Single
                    &&b.atoms.contains(last)&&b.atoms.contains(&carbon)) {continue;}
                let mut path=written.clone();
                path.push(carbon);
                if super::rooted_residue::source_path_qualified(&g,&root,&path,order) {
                    ester_general=true;
                    break;
                }
            }
        }
        (preferred||general||ester_general,general||ester_general)
    };
    // P-57.1.2: a valid systematic expansion of this retained preferred
    // prefix remains General; source spelling is independent of its graph.
    let retained_general=carbons==3 && attachment_locant==2 && parent_multiple_bonds.is_empty() && ast.prefixes.len()==1 && matches!(&ast.prefixes[0],OrganicPrefixAst::CarbonChild {locant:2,unit,..} if matches!(unit.as_ref(),MononuclearSubstituentAst::Hydrocarbyl {carbons:1,attachment_locant:1,parent_multiple_bonds,order:crate::graph::FreeValenceOrderV1::Single,prefixes} if parent_multiple_bonds.is_empty()&&prefixes.is_empty()));
    let retained_general=retained_general||carbons==1&&attachment_locant==1&&parent_multiple_bonds.is_empty()&&ast.prefixes.len()==1
        &&matches!(&ast.prefixes[0],OrganicPrefixAst::CarbonChild {locant:1,unit,..} if matches!(unit.as_ref(),MononuclearSubstituentAst::Phenyl));
    Ok(Some(ParsedCarbonResidueWord {unit:MononuclearSubstituentAst::Hydrocarbyl {carbons,attachment_locant,parent_multiple_bonds:parent_multiple_bonds.to_vec(),order,prefixes:ast.prefixes},
        // P-58.1/P-63.2.2.2: wrappers retain General-only component
        // properties independently of the selected preferred rendering.
        general_form:general_form||retained_general||ast.general_form||terminal_general,syntax_without_parent_selection:qualified && !ast.unqualified_syntax,syntax_qualified:qualified && branch_qualified && !ast.unqualified_syntax}))
}

// P-61.3.2.1/P-16.5.1.3.1: parse complete parent-prefix units; grouping
// and outer multiplicity are distinct from the child's own locants/prefixes.
pub fn parse_mononuclear_name(name: &str) -> Result<Option<ParsedMononuclearName>, NamingFailure> {
    let Some((prefix,z))=super::plan::MONONUCLEAR_HALOGEN_ELEMENTS.iter().filter_map(|&z| {
        let p=super::plan::mononuclear_halogen_parent(z)?;
        name.strip_suffix(p.name).map(|prefix|(prefix,z))
    }).max_by_key(|(prefix,_)|name.len()-prefix.len()) else {return Ok(None);};
    if prefix.is_empty(){return Ok(None);}
    let mut rest=prefix;
    let mut units=Vec::new();
    let mut last_bare_halogen=false;
    let mut direct_halogen=false;
    let mut last_citation:Option<String>=None;
    let mut syntax_qualified=true;
    let mut general_form=false;
    while !rest.is_empty() {
        let mut matched=None;
        // P-16.3/.5: retain the actual outer term rather than only its count.
        let framed=std::iter::once((1, "")).chain((2..=4).flat_map(|n|[(n,MULTIPLIERS[n]),(n,COMPLEX_MULTIPLIERS[n])]));
        for (count,term) in framed {
            let Some(text)=rest.strip_prefix(term) else {continue;};
            if let Some((inner,tail,outer))=super::orthography::split_source_enclosure(text).map_err(|message|invalid(&message))? {
                let Some(mut source)=parse_carbon_residue_word(inner)? else {
                    // P-16.5.1.3.1: an internal di is not an outer multiplier.
                    for n in 2..=4 {
                        if let Some(base)=inner.strip_prefix(MULTIPLIERS[n]) {
                            if parse_carbon_residue_word(base)?.is_some() {return Err(invalid("outer mononuclear multiplier must remain outside the group enclosure"));}
                        }
                    }
                    return Ok(None);
                };
                // P-16.5.4: this grammar represents ordinary derived child
                // marks; wrong balanced marks affect properties, not atoms.
                source.syntax_qualified &= outer==super::plan::derived_residue_marks(inner).0;
                matched=Some((source,count,tail,true,inner.to_owned(),term));break;
            }
        }
        if matched.is_none() {
            // P-29/P-57: lexical carbon roots, not complete-molecule answers.
            // Longest tokens prevent tridecyl from becoming tri + decyl.
            let mut tokens=vec!["bromo".to_string(),"chloro".into(),"fluoro".into(),"iodo".into(),"phenyl".into(),"isopropyl".into(),"isopropylidene".into()];
            for n in carbon_root_candidates(rest) {
                for ending in ["ylidyne","ylidene","yl"] {
                    tokens.push(format!("{}{ending}",super::plan::carbon_root(n)?));
                    if n==1 || ending=="ylidyne" {tokens.push(format!("{}an{ending}",super::plan::carbon_root(n)?));}
                    // P-29.3.2.2: syntactic root locants remain part of the token.
                    for root in 1..=n {tokens.push(format!("{}an-{root}-{ending}",super::plan::carbon_root(n)?));}
                }
            }
            tokens.sort_by_key(|t|std::cmp::Reverse(t.len()));
            for count in 1..=4 {
                let term=MULTIPLIERS[count];
                if let Some(text)=rest.strip_prefix(term) {
                    if let Some(token)=tokens.iter().find(|t|text.starts_with(t.as_str())) {
                        let source=parse_carbon_residue_word(token)?.unwrap();
                        matched=Some((source,count,&text[token.len()..],false,token.clone(),term));break;
                    }
                }
            }
        }
        let Some((source,count,tail,enclosed,citation,term))=matched else{return Ok(None);};
        let compound=matches!(&source.unit,MononuclearSubstituentAst::Hydrocarbyl{prefixes,..} if !prefixes.is_empty());
        // P-16.3.4/.5: actual compound structure selects bis, not the presence
        // of locants alone. Invalid source grammar cannot inherit General status.
        syntax_qualified &= source.syntax_qualified && super::orthography::qualified_carbon_group_word(
            &citation,compound,count,if term.is_empty(){None}else{Some(term)},enclosed);
        general_form |= source.general_form;
        if let Some(previous)=&last_citation {
            // P-14.5: supplied order and grouping are writing qualifications;
            // the interpreted bonds do not disappear when these rules fail.
            syntax_qualified &= !super::preferred::compare_iupac_alphanumerical_names(previous,&citation).is_gt() && previous!=&citation;
            if !enclosed {
                // P-16.5.1.3.1: preserve only an unambiguous simple omission.
                general_form=true;
            }
        } else if enclosed && count==1 && !compound && !citation.chars().any(|c|c.is_ascii_digit()) {
            // P-16.5.1.3.1: redundant first simple enclosure is not proved here.
            syntax_qualified=false;
        }
        last_citation=Some(citation);
        let is_halo=matches!(source.unit,MononuclearSubstituentAst::Halogen{..});
        // P-12.4/P-16.5: chloromethylsilane has genuinely ambiguous grouping.
        if !is_halo && !enclosed && count==1 && last_bare_halogen {
            return Err(NamingFailure::Ambiguous{message:"unseparated halo/carbon prefix units require enclosing marks to identify the structure".into()});
        }
        direct_halogen |= is_halo;last_bare_halogen=is_halo && !enclosed;
        units.extend(std::iter::repeat_n(source.unit,count));rest=tail;
    }
    if !direct_halogen{return Ok(None);}
    let ast=MononuclearNameAst{parent_atomic_number:z,substituents:units};
    let graph=graph_from_mononuclear_ast(&ast)?;
    // P-61.3.2.2/P-41: construction is independent of applicability.
    // An unrepresented senior class cannot borrow a General child label.
    syntax_qualified &= super::plan::mononuclear_prefix_only_domain(&graph);
    Ok(Some(ParsedMononuclearName{ast,graph,syntax_qualified,general_form}))
}

// P-13.1/P-29.3.2.1: join actual child free valences to the parent. No
// graph-to-name function is called to decide whether construction succeeds.
pub fn graph_from_mononuclear_ast(
    ast: &MononuclearNameAst,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let parent = super::plan::mononuclear_halogen_parent(ast.parent_atomic_number)
        .ok_or_else(|| unsupported("mononuclear halogen parent outside its source domain"))?;
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![AtomV1 {
            id: "parent".into(),
            atomic_number: ast.parent_atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: parent.hydrogen_count,
        }],
        bonds: vec![],
        components: vec![],
        stereo: vec![],
        assumptions: vec![],
    };
    for (i, unit) in ast.substituents.iter().enumerate() {
        let (root, order) = match unit {
            // P-57.1.5.2: real C6H5 template for a retained prefix; the
            // complete parent composition is still assembled from the AST.
            MononuclearSubstituentAst::Phenyl => {
                for n in 0..6 {
                    graph.atoms.push(AtomV1 {
                        id: format!("phenyl{i}:{n}"),
                        atomic_number: 6,
                        isotope: None,
                        formal_charge: 0,
                        radical: RadicalState::None,
                        implicit_hydrogens: if n == 0 { 0 } else { 1 },
                    });
                }
                for n in 0..6 {
                    graph.bonds.push(BondV1 {
                        id: format!("phenyl{i}:b{n}"),
                        atoms: [
                            format!("phenyl{i}:{n}"),
                            format!("phenyl{i}:{}", (n + 1) % 6),
                        ],
                        kind: BondKind::Aromatic,
                        dative_direction: None,
                    });
                }
                (
                    format!("phenyl{i}:0"),
                    crate::graph::FreeValenceOrderV1::Single,
                )
            }
            MononuclearSubstituentAst::Halogen { atomic_number } => {
                if !matches!(atomic_number, 9 | 17 | 35 | 53) {
                    return Err(invalid("nonhalogen element in mononuclear halo AST"));
                }
                let id = format!("halo{i}");
                graph.atoms.push(AtomV1 {
                    id: id.clone(),
                    atomic_number: *atomic_number,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens: 0,
                });
                (id, crate::graph::FreeValenceOrderV1::Single)
            }
            MononuclearSubstituentAst::Hydrocarbyl {..}|MononuclearSubstituentAst::CarbonRing {..} => {
                let order=match unit {MononuclearSubstituentAst::Hydrocarbyl{order,..}=>*order,_=>crate::graph::FreeValenceOrderV1::Single};
                // P-29/P-61.3.2.1/P-63: the common typed constructor
                // preserves complete children; source class qualification
                // is checked separately after whole-graph construction.
                let (mut child, attachment) = carbon_child_ast_graph(unit)?;
                for atom in &mut child.atoms {
                    atom.id = format!("child{i}:{}", atom.id);
                }
                for bond in &mut child.bonds {
                    bond.id = format!("child{i}:{}", bond.id);
                    for id in &mut bond.atoms {
                        *id = format!("child{i}:{id}");
                    }
                }
                let root = format!("child{i}:{attachment}");
                graph.atoms.extend(child.atoms);
                graph.bonds.extend(child.bonds);
                (root, order)
            }
        };
        let (bond, used) = match order {
            crate::graph::FreeValenceOrderV1::Single => (BondKind::Single, 1),
            crate::graph::FreeValenceOrderV1::Double => (BondKind::Double, 2),
            crate::graph::FreeValenceOrderV1::Triple => (BondKind::Triple, 3),
        };
        if graph.atoms[0].implicit_hydrogens < used {
            return Err(invalid(
                "substituents exceed the parent hydride bonding capacity",
            ));
        }
        graph.atoms[0].implicit_hydrogens -= used;
        graph.bonds.push(BondV1 {
            id: format!("parent-bond{i}"),
            atoms: ["parent".into(), root],
            kind: bond,
            dative_direction: None,
        });
    }
    if !ast
        .substituents
        .iter()
        .any(|s| matches!(s, MononuclearSubstituentAst::Halogen { .. }))
    {
        return Err(unsupported(
            "mononuclear halogen AST requires an actual parent-bound halogen",
        ));
    }
    graph.components.push(ComponentV1 {
        id: "molecule".into(),
        atoms: graph.atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    });
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

/// P-21.2.2/P-61.3.2: a parent and mapped prefix occurrences, not an example name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HomogeneousHalideAst {
    pub parent_atomic_number: u8,
    pub parent_atoms: usize,
    pub halogens: Vec<(usize, u8)>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParsedHomogeneousHalide {
    pub ast: HomogeneousHalideAst,
    pub graph: ChemicalGraphV1,
}
// P-21.2.2/P-14.2/P-14.3.4: direct parent/multiplier/locant tokens.
// No name generator is called in this grammar or its graph interpreter.
pub fn parse_homogeneous_halide_name(
    name: &str,
) -> Result<Option<ParsedHomogeneousHalide>, NamingFailure> {
    let mut parent = None;
    for (i, _) in name.char_indices() {
        if let Ok((element, n)) =
            super::parent_hydrides::parse_homogeneous_acyclic_parent(&name[i..])
        {
            let z = super::parent_graph::atomic_number(element);
            if super::plan::HOMOGENEOUS_HALIDE_ELEMENTS.contains(&z) {
                parent = Some((i, z, n));
                break;
            }
        }
    }
    let Some((i, z, n)) = parent else {
        return Ok(None);
    };
    // Engineering resource bound, not a chemical chain-length rule.
    if n > 256 {
        return Err(unsupported(
            "homogeneous inverse resource limit (256 skeletal atoms)",
        ));
    }
    let mut text = &name[..i];
    // A P-21.2.4 lambda head belongs to the hydride grammar, even
    // when its base is also a valid homogeneous halide parent.
    if text.is_empty() || text.strip_suffix('-').is_some_and(|head|head.contains('λ')&&!head.contains('-')) {
        return Ok(None);
    }
    let mut groups = Vec::new();
    while !text.is_empty() {
        let mut locants = None;
        if text.as_bytes()[0].is_ascii_digit() {
            let Some((digits, tail)) = text.split_once('-') else {
                return Err(invalid("missing prefix locant separator"));
            };
            let ns = digits
                .split(',')
                .map(|d| {
                    d.parse::<usize>()
                        .map_err(|_| invalid("invalid homogeneous locant"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            if ns.windows(2).any(|w| w[0] > w[1]) {
                return Err(invalid("prefix locants must be increasing"));
            }
            locants = Some(ns);
            text = tail;
        }
        let mut found = None;
        for (word, hz) in [("bromo", 35), ("chloro", 17), ("fluoro", 9), ("iodo", 53)] {
            if let Some(end) = text.find(word) {
                let count = if end == 0 {
                    1
                } else {
                    match super::fundamentals::parse_basic_numerical_term(&text[..end]) {
                        Ok(n) if n >= 2 => n,
                        _ => continue,
                    }
                };
                found = Some((end + word.len(), hz, count));
                break;
            }
        }
        let Some((end, hz, count)) = found else {
            return Ok(None);
        };
        if count > 1024 {
            return Err(unsupported("homogeneous prefix resource limit"));
        }
        let tail = &text[end..];
        if !tail.is_empty() && !tail.starts_with('-') {
            return Ok(None);
        }
        groups.push((hz, count, locants));
        text = tail.strip_prefix('-').unwrap_or(tail);
        if !tail.is_empty() && text.is_empty() {
            return Err(invalid("trailing prefix separator"));
        }
    }
    let capacity = super::parent_hydrides::standard_mononuclear_hydride(
        super::parent_graph::element_from_atomic_number(z).unwrap(),
    )
    .hydrogen_count as usize;
    let mut halogens = Vec::new();
    for (hz, count, locants) in &groups {
        let positions = if let Some(ns) = locants {
            if ns.len() != *count {
                return Err(invalid("homogeneous multiplier/locant count disagreement"));
            }
            ns.clone()
        } else if groups.len() == 1 && n == 2 && *count == 1 {
            vec![1]
        } else if groups.len() == 1 && *count == n * (capacity - 2) + 2 {
            // P-14.3.4.5: explicitly reconstruct full uniform substitution.
            (1..=n)
                .flat_map(|i| {
                    std::iter::repeat_n(i, capacity - if i == 1 || i == n { 1 } else { 2 })
                })
                .collect()
        } else {
            return Err(NamingFailure::Ambiguous {
                message: "unlocanted homogeneous substitution has no established unique positions"
                    .into(),
            });
        };
        halogens.extend(positions.into_iter().map(|i| (i, *hz)));
    }
    let ast = HomogeneousHalideAst {
        parent_atomic_number: z,
        parent_atoms: n,
        halogens,
    };
    let graph = graph_from_homogeneous_halide_ast(&ast)?;
    Ok(Some(ParsedHomogeneousHalide { ast, graph }))
}
// P-21.2.2/P-61.3.2: assemble the actual standard-valence skeletal path
// and each halogen leaf; capacity/locants are semantic validity constraints.
pub fn graph_from_homogeneous_halide_ast(
    ast: &HomogeneousHalideAst,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !super::plan::HOMOGENEOUS_HALIDE_ELEMENTS.contains(&ast.parent_atomic_number)
        || !(2..=256).contains(&ast.parent_atoms)
    {
        return Err(unsupported("homogeneous parent AST domain"));
    }
    if ast.halogens.is_empty() {
        return Err(invalid(
            "homogeneous halide AST requires an actual halogen occurrence",
        ));
    }
    let mut g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![],
        bonds: vec![],
        components: vec![],
        stereo: vec![],
        assumptions: vec![],
    };
    let capacity = super::parent_hydrides::standard_mononuclear_hydride(
        super::parent_graph::element_from_atomic_number(ast.parent_atomic_number).unwrap(),
    )
    .hydrogen_count as usize;
    for i in 0..ast.parent_atoms {
        add(&mut g, ast.parent_atomic_number);
        if i > 0 {
            bond(&mut g, i - 1, i, BondKind::Single)
        }
    }
    for &(loc, z) in &ast.halogens {
        if loc == 0 || loc > ast.parent_atoms || !matches!(z, 9 | 17 | 35 | 53) {
            return Err(invalid("homogeneous halogen or locant out of range"));
        }
        let child = add(&mut g, z);
        bond(&mut g, loc - 1, child, BondKind::Single);
    }
    for i in 0..ast.parent_atoms {
        let degree = g
            .bonds
            .iter()
            .filter(|b| b.atoms.contains(&g.atoms[i].id))
            .count();
        if degree > capacity {
            return Err(invalid(
                "homogeneous parent substitution exceeds standard bonding number",
            ));
        }
        g.atoms[i].implicit_hydrogens = (capacity - degree) as u8;
    }
    g.components = vec![ComponentV1 {
        id: "molecule".into(),
        atoms: g.atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    }];
    g.validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    crate::engine::validate_public_graph_semantics(&g)?;
    Ok(g)
}

// P-29.3.2.2/P-14.4: the actual free-valence root precedes detachable
// prefixes in numbering and in the atom used by the following attachment.
pub(crate) fn carbon_residue_graph_at(
    carbons: usize,
    attachment_locant: usize,
    order: crate::graph::FreeValenceOrderV1,
    parent_multiple_bonds: &[(usize,BondKind)],
    prefixes: &[OrganicPrefixAst],
) -> Result<(ChemicalGraphV1, String), NamingFailure> {
    if attachment_locant == 0 || attachment_locant > carbons { return Err(invalid("carbon residue attachment outside parent")); }
    if prefixes
        .iter()
        .any(|p| !matches!(p, OrganicPrefixAst::AminoOxy {..}|OrganicPrefixAst::Carbamoyl {..}|OrganicPrefixAst::Carboxy {..}|OrganicPrefixAst::Cyano {..}|OrganicPrefixAst::ChalcogenEther {..}|OrganicPrefixAst::Alkoxycarbonyloxy {..}|OrganicPrefixAst::Alkoxycarbonyl {..}|OrganicPrefixAst::Acyloxy {..}|OrganicPrefixAst::Alkoxy {..}|OrganicPrefixAst::Acyl {..}|OrganicPrefixAst::Oxo {..}|OrganicPrefixAst::PeroxyAcyl {..}|OrganicPrefixAst::ChalcogenCarboxy {..}|OrganicPrefixAst::ChalcogenHydride {..}|OrganicPrefixAst::Chalcogenylidene {..}|OrganicPrefixAst::CarbonChild {..}|OrganicPrefixAst::Halogen { .. }|OrganicPrefixAst::Hydroxy {..}|OrganicPrefixAst::Amino {..}|OrganicPrefixAst::SubstitutedAmino {..}))
    {
        return Err(unsupported(
            "carbon residue prefix class outside migrated attachment grammar",
        ));
    }
    let ast = OrganicNameAst {
        carbonyl_spelling:None,
        source_method:OrganicSourceMethod::Substitutive,
        family: if parent_multiple_bonds.is_empty() {ParentFamily::SaturatedCarbonChain}else{ParentFamily::UnsaturatedCarbonChain},
        carbons,
        parent_multiple_bonds:parent_multiple_bonds.to_vec(),
        principal: OrganicPrincipalAst::Hydride,
        prefixes: prefixes.to_vec(),
        nitrogen_children: vec![],
        general_form: false,
        unqualified_syntax: false,
    };
    let mut graph = interpret_organic_ast(&ast, OrganicNumberingDomain::EndpointSubstituent)?;
    // P-29.3.2.2: the AST carbon locant maps to that exact created atom.
    let root_index = attachment_locant - 1;
    let root = graph.atoms[root_index].id.clone();
    // P-12.4/P-29.3.2.2: numbering qualification belongs to the source
    // physical-path comparison, not this constructor. A nonpreferred root
    // still expresses this exact bond/H graph and cannot lose it to a PIN test.
    let removed = match order {
        crate::graph::FreeValenceOrderV1::Single => 1,
        crate::graph::FreeValenceOrderV1::Double => 2,
        crate::graph::FreeValenceOrderV1::Triple => 3,
    };
    if graph.atoms[root_index].implicit_hydrogens < removed {
        return Err(invalid(
            "carbon residue lacks hydrogens at its actual free-valence site",
        ));
    }
    graph.atoms[root_index].implicit_hydrogens -= removed;
    Ok((graph, root))
}

// P-12.1/P-65.1.2: properties of the directly interpreted polyacid
// grammar precede compatibility hydride/retained-name guesses.
pub(crate) fn polyacid_name_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    let p=parse_organic_name(name).ok()??;
    if !matches!(p.ast.principal,OrganicPrincipalAst::Polyacid {..}) {return None;}
    if p.ast.unqualified_syntax || retained_amino_ast_preference_pending(&p.ast) {return Some(None);}
    if p.ast.general_form {return Some(Some(super::general::retained_acid_designation(name)
        .unwrap_or(super::general::NameDesignation::GeneralSystematic)));}
    Some(Some(if name=="oxalic acid" {super::general::NameDesignation::RetainedPreferred}else{super::general::NameDesignation::Preferred}))
}

// P-65.6.3.2.3/P-12: source parent mapping and complete prefix AST,
// not equality with a generated full name, determine this source property.
pub(crate) fn ester_prefix_name_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    let p=parse_organic_name(name).ok()??;
    if !contains_ester_prefix(&p.ast.prefixes) {return None;}
    if p.ast.unqualified_syntax||retained_amino_ast_preference_pending(&p.ast) {return Some(None);}
    Some(Some(if p.ast.general_form {super::general::NameDesignation::GeneralSystematic}else{super::general::NameDesignation::Preferred}))
}
pub(crate) fn carbamoyl_name_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    let p=parse_organic_name(name).ok()??;
    if !contains_amide_prefix(&p.ast.prefixes) {return None;}
    if p.ast.unqualified_syntax||retained_amino_ast_preference_pending(&p.ast) {return Some(None);}
    Some(Some(if p.ast.general_form {super::general::NameDesignation::GeneralSystematic}else{super::general::retained_acid_designation(name).unwrap_or(super::general::NameDesignation::Preferred)}))
}

// P-103.1.1: AST-level source property; no generated name decides parsing.
pub(crate) fn retained_amino_ast_preference_pending(ast:&OrganicNameAst)->bool {
    let diacid=ast.family==ParentFamily::SaturatedCarbonChain && matches!(ast.carbons,4|5)
        && matches!(ast.principal,OrganicPrincipalAst::Polyacid {external:false,..})
        && ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::Amino {..}|OrganicPrefixAst::SubstitutedAmino {..}));
    // P-103.1.1.1: source status is separate from the independently
    // interpreted carbon-branch graph and its ordinary P44/P45 numbering.
    let mono=ast.family==ParentFamily::SaturatedCarbonChain && matches!(ast.carbons,4|5)
        && ast.principal==OrganicPrincipalAst::Acid && ast.prefixes.len()==2
        && ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::Amino {locant:2}))
        && ast.prefixes.iter().any(|p|matches!(p,OrganicPrefixAst::CarbonChild {locant,unit,..}
            if (*locant==3 || ast.carbons==5&&*locant==4) && matches!(unit.as_ref(),MononuclearSubstituentAst::Hydrocarbyl {carbons:1,parent_multiple_bonds,prefixes,order:crate::graph::FreeValenceOrderV1::Single,..} if parent_multiple_bonds.is_empty()&&prefixes.is_empty())));
    diacid || mono || super::plan::amido_prefix::amino_source_without_selected_pin(ast)
}

// P-32.1.1/P-29: recognize one supplied unsaturated root and its own
// detachable prefix stream, not an inventory of candidate molecular graphs.
fn parse_unsaturated_carbon_residue(unit:&str)->Result<Option<ParsedCarbonResidueWord>,NamingFailure> {
    use crate::graph::FreeValenceOrderV1 as Order;
    let written=if let Some(prefix)=unit.strip_suffix("ethenyl") {Some((format!("{prefix}ethene"),1,Order::Single,true))}
        else if let Some(prefix)=unit.strip_suffix("ethynyl") {Some((format!("{prefix}ethyne"),1,Order::Single,true))}
        else {[("ylidyne",Order::Triple),("ylidene",Order::Double),("yl",Order::Single)].into_iter().find_map(|(ending,order)| {
            let stem=unit.strip_suffix(&format!("-{ending}"))?;let (body,number)=stem.rsplit_once('-')?;
            let root=number.parse::<usize>().ok()?;
            Some((format!("{body}e"),root,order,number==root.to_string()))
        })};
    let Some((written,root,order,root_qualified))=written else {return Ok(None);};
    for (offset,_) in written.char_indices() {
        let Ok(parent)=super::parser::parse_hydrocarbon_ast(&written[offset..]) else {continue;};
        let super::EnglishHydrocarbonParentAst::Acyclic {carbons}=parent.parent else {continue;};
        if !parent.substituents.is_empty() || parent.double_bonds.is_empty()&&parent.triple_bonds.is_empty() {continue;}
        let mut bonds=Vec::new();
        for (list,kind) in [(&parent.double_bonds,BondKind::Double),(&parent.triple_bonds,BondKind::Triple)] {
            for locant in list {if locant.higher.is_some() {return Ok(None);}bonds.push((locant.lower,kind));}
        }
        bonds.sort_by_key(|(l,_)|*l);
        let implicit_c2=carbons==2 && (unit.ends_with("ethenyl")||unit.ends_with("ethynyl"));
        let qualified=root_qualified&&hydride_parent_word_qualified(&written[offset..],&parent)
            &&!(implicit_c2 && written[..offset].chars().any(|c|c.is_ascii_digit()));
        return parsed_carbon_residue(carbons,root,order,&bonds,&written[..offset],false,qualified);
    }
    Ok(None)
}

// P-29.2/P-57.1.5: cyclic source words are parsed once, then built from
// their explicit AST. A selected renderer is not a parser admission gate.
fn parse_carbon_ring_residue(unit:&str)->Result<Option<ParsedCarbonResidueWord>,NamingFailure> {
    let mut words=Vec::new();
    if let Some(prefix)=unit.strip_suffix("phenyl") {words.push((prefix,6,true,true));}
    for n in carbon_root_candidates(unit) {if n<3 {continue;}
        let root=super::plan::carbon_root(n)?;
        if let Some(prefix)=unit.strip_suffix(&format!("cyclo{root}yl")) {words.push((prefix,n,false,true));}
        if let Some(prefix)=unit.strip_suffix(&format!("cyclo{root}anyl")) {words.push((prefix,n,false,false));}
    }
    let mut sources=words.into_iter().map(|(p,n,a,w)|(p.to_owned(),n,a,w,vec![])).collect::<Vec<_>>();
    if let Some(stem)=unit.strip_suffix("-1-yl").filter(|s|s.contains("cyclo"))
        && let Some((prefix,ParentFamily::UnsaturatedCarbonRing,n,bonds,qualified))=hydride_tokens(&format!("{stem}e"),true) {
        sources.push((prefix,n,false,qualified,bonds));
    }
    for (prefix,n,aromatic,preferred_word,bonds) in sources {
        let parent=if aromatic {"benzene".into()}else{format!("cyclo{}ane",super::plan::carbon_root(n)?)};
        let mut reserved=vec![1];
        for (site,_) in &bonds{reserved.extend([*site,*site+1]);}
        let Some(ast)=parse_organic_ast_with_suffix_sites(&format!("{prefix}{parent}"),Some(&reserved),0,OrganicParentContext::Neutral)? else{continue;};
        let uniform_words=ast.prefixes.iter().map(organic_prefix_word_locant).map(|(word,_)|word).collect::<std::collections::BTreeSet<_>>();
        let unit=MononuclearSubstituentAst::CarbonRing {carbons:n,aromatic,parent_multiple_bonds:bonds,prefixes:ast.prefixes};
        let (graph,root)=carbon_child_ast_graph(&unit)?;
        let written=graph.atoms.iter().take(n).map(|a|a.id.clone()).collect::<Vec<_>>();
        let qualified=super::rooted_residue::source_path_qualified(&graph,&root,&written,crate::graph::FreeValenceOrderV1::Single);
        let uniform=uniform_words.len()==1&&graph.atoms.iter().take(n).all(|a|a.implicit_hydrogens==0);
        let explicit=prefix.chars().next().is_some_and(|c|c.is_ascii_digit());
        // P-14.3.4.5/P-67.1.2.6.1 example: introduced methyl/amino
        // H does not change which original parent H positions were replaced.
        let writing=!ast.unqualified_syntax&&!(uniform&&explicit);
        return Ok(Some(ParsedCarbonResidueWord {unit,general_form:!preferred_word||ast.general_form,
            syntax_qualified:writing&&qualified,syntax_without_parent_selection:writing}));
    }
    Ok(None)
}
// P-13.1/P-29.2: attach the source's actual single free valence after
// constructing every ring atom, closure and subordinate prefix.
pub(super) fn carbon_child_ast_graph(unit:&MononuclearSubstituentAst)->Result<(ChemicalGraphV1,String),NamingFailure> {
    let (carbons,aromatic,bonds,prefixes)=match unit {
        MononuclearSubstituentAst::Hydrocarbyl {carbons,attachment_locant,order,parent_multiple_bonds,prefixes}=>return carbon_residue_graph_at(*carbons,*attachment_locant,*order,parent_multiple_bonds,prefixes),
        MononuclearSubstituentAst::CarbonRing {carbons,aromatic,parent_multiple_bonds,prefixes}=>(*carbons,*aromatic,parent_multiple_bonds.as_slice(),prefixes.as_slice()),
        MononuclearSubstituentAst::Phenyl=>(6,true,&[][..],&[][..]),
        _=>return Err(unsupported("noncarbon rooted AST")),
    };
    let ast=OrganicNameAst {carbonyl_spelling:None,source_method:OrganicSourceMethod::Substitutive,
        family:if aromatic {ParentFamily::BenzeneParent}else if bonds.is_empty(){ParentFamily::SaturatedCarbonRing}else{ParentFamily::UnsaturatedCarbonRing},carbons,
        parent_multiple_bonds:bonds.to_vec(),principal:OrganicPrincipalAst::Hydride,prefixes:prefixes.to_vec(),nitrogen_children:vec![],general_form:false,unqualified_syntax:false};
    let mut graph=interpret_organic_ast(&ast,OrganicNumberingDomain::EndpointSubstituent)?;
    if graph.atoms[0].implicit_hydrogens==0 {return Err(invalid("cyclic root lacks an actual replaceable H"));}
    graph.atoms[0].implicit_hydrogens-=1;let root=graph.atoms[0].id.clone();Ok((graph,root))
}

// P-12/P-22.1.3/P-52.2.8: real hydride source properties, including
// valid General chain alternatives and systematic retained-parent expansions.
pub(crate) fn carbon_ring_hydride_designation(name:&str)->Option<Option<super::general::NameDesignation>> {
    use super::general::NameDesignation as D;
    if !name.ends_with("ane")&&!name.ends_with("ene")&&!name.ends_with("yne") {return None;}
    let ast=parse_organic_ast(name).ok()??;
    if !hydride_cycle_source_ast(&ast)||!carbon_halogen_prefixes(&ast.prefixes) {return None;}
    let parsed=interpret_mapped_organic_ast(ast).ok()?;
    if parsed.ast.unqualified_syntax {return Some(None);}
    if parsed.ast.general_form {return Some(Some(D::GeneralSystematic));}
    if let Ok(Some(p))=super::retained_hydrocarbons::retained_hydrocarbon_name(&parsed.graph) {
        if p.preferred()&&p.name()!=name {return Some(Some(D::GeneralSystematic));}
    }
    Some(Some(if name=="benzene" {D::RetainedPreferred}else{D::Preferred}))
}
