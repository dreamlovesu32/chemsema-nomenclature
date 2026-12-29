//! Atom-mapped construction for a deliberately bounded, composable organic domain.
//! Candidate generation follows the parent topology, not storage order or a whole-name inventory.
use std::collections::BTreeSet;

// P-41/P-64.3/P-64.7/P-68.3.1.1.1.5: an O-acyl prefix
// cannot itself authorize an amine mother over an actual pseudoketone.
// The original graph, not a capped reference or local source, owns this test.
pub(crate) fn has_senior_pseudoketone_suffix(g:&ChemicalGraphV1)->Result<bool,NamingFailure> {
    let facts=functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let ketone_rank=super::preferred::p41_seniority_class_rank("ketones").expect("ketone seniority registered");
    Ok(principal_functional_class(g,&facts).and_then(super::preferred::p41_seniority_class_rank).is_some_and(|rank|rank<ketone_rank))
}
// P-12/P-44/P-65/P-103: local realization is not local PIN proof.
// Keep a subordinate acyl's unresolved choice on the complete mapped plan.
pub(crate) fn substituent_preferred_issue(s:&SubstituentAttachment)->Option<NamingFailure> {
    match &s.structure {
        SubstituentStructure::Acyl {plan}=>super::general::select_preferred_issue(plan.preferred_issue().cloned().into_iter().chain(plan.acid_reference_parent().substituents().iter().filter_map(substituent_preferred_issue))),
        SubstituentStructure::ChalcogenEther {child,..}|SubstituentStructure::Alkoxycarbonyl {child,..}=>substituent_preferred_issue(child),
        SubstituentStructure::SubstitutedAmino {children,..}|SubstituentStructure::Carbamoyl {children,..}=>super::general::select_preferred_issue(children.iter().filter_map(substituent_preferred_issue)),
        SubstituentStructure::Hydrocarbyl {branches,..}|SubstituentStructure::CarbonRing {branches,..}=>super::general::select_preferred_issue(branches.iter().filter_map(substituent_preferred_issue)),
        _=>None,
    }
}
pub(crate) fn is_o_acyl_child(s:&SubstituentAttachment)->bool {
    matches!(&s.structure,SubstituentStructure::ChalcogenEther {atomic_number:8,child,..} if matches!(child.structure,SubstituentStructure::Acyl {..}))
}

use super::alkane::{alkane_root, Substituent, group_substituents, render_prefix_groups};

// P-21.2.1/P-14.2.1: one numerical stem grammar for every mapped
// carbon parent and residue. A short table is not a chemical size rule.
pub(super) fn carbon_root(n:usize)->Result<String,NamingFailure> {
    alkane_root(n).ok_or_else(||unsupported("carbon count is outside the reviewed numerical word grammar"))
}
// P-62.2.3/P-46: subordinate amino remains a prefix when nested
// inside an actual carbon residue; its trace follows the mapped structure.
fn has_amino_prefix(s:&SubstituentAttachment)->bool {
    match &s.structure {
        SubstituentStructure::Amino {..}|SubstituentStructure::SubstitutedAmino {..}=>true,
        SubstituentStructure::Hydrocarbyl {branches,..}|SubstituentStructure::CarbonRing {branches,..}=>branches.iter().any(has_amino_prefix),
        SubstituentStructure::ChalcogenEther {child,..}|SubstituentStructure::Alkoxycarbonyl {child,..}=>has_amino_prefix(child),
        SubstituentStructure::Acyl {plan}=>plan.acid_reference_parent().substituents().iter().any(has_amino_prefix),
        _=>false,
    }
}
// P-68.3.1.1.1.5: carrier orientation is semantic. Here the
// senior carbon parent binds O, then the complete amino/amido N child.
fn has_aminooxy_prefix(s:&SubstituentAttachment)->bool {
    match &s.structure {
        SubstituentStructure::ChalcogenEther {atomic_number:8,child,..} if matches!(child.structure,SubstituentStructure::Amino {..}|SubstituentStructure::SubstitutedAmino {..})=>true,
        SubstituentStructure::ChalcogenEther {child,..}|SubstituentStructure::Alkoxycarbonyl {child,..}=>has_aminooxy_prefix(child),
        SubstituentStructure::Hydrocarbyl {branches,..}|SubstituentStructure::CarbonRing {branches,..}=>branches.iter().any(has_aminooxy_prefix),
        _=>false,
    }
}
// P-61.5.1/P-66.5.1.1.4: a nitro or cyano occurrence remains subordinate when its
// carrier is in a recursively numbered child rather than the main parent.
fn contains_prefix(s:&SubstituentAttachment, matches:fn(&SubstituentStructure)->bool)->bool {
    if matches(&s.structure) {return true;}
    match &s.structure {
        SubstituentStructure::Hydrocarbyl {branches,..}|SubstituentStructure::CarbonRing {branches,..}=>branches.iter().any(|c|contains_prefix(c,matches)),
        SubstituentStructure::SubstitutedAmino {children,..}=>children.iter().any(|c|contains_prefix(c,matches)),
        SubstituentStructure::ChalcogenEther {child,..}|SubstituentStructure::Alkoxycarbonyl {child,..}=>contains_prefix(child,matches),
        SubstituentStructure::Acyl {plan}=>plan.acid_reference_parent().substituents().iter().any(|c|contains_prefix(c,matches)),
        _=>false,
    }
}
// P-65.4.1 also governs a carbon-bound acyl on a nested ring.
// A direct O-acyl is instead an ester operation.
fn has_carbon_acyl(s:&SubstituentAttachment)->bool {
    match &s.structure {
        SubstituentStructure::Acyl {..}=>true,
        SubstituentStructure::Hydrocarbyl {branches,..}|SubstituentStructure::CarbonRing {branches,..}=>branches.iter().any(has_carbon_acyl),
        SubstituentStructure::ChalcogenEther {child,..}|SubstituentStructure::Alkoxycarbonyl {child,..}=>!matches!(child.structure,SubstituentStructure::Acyl {..}) && has_carbon_acyl(child),
        _=>false,
    }
}
// P-65.6.3.2.3: ester operations remain visible inside recursively
// mapped carbon children, not only in the complete parent's prefix list.
pub(super) fn has_ester_prefix(s:&SubstituentAttachment)->bool {
    match &s.structure {
        SubstituentStructure::Hydroxyimino {..}|SubstituentStructure::Alkoxycarbonyl {..}=>true,
        SubstituentStructure::ChalcogenEther {child,..}=>matches!(child.structure,SubstituentStructure::Acyl {..})||has_ester_prefix(child),
        SubstituentStructure::Hydrocarbyl {branches,..}|SubstituentStructure::CarbonRing {branches,..}=>branches.iter().any(has_ester_prefix)
            || branches.iter().any(|oxo|matches!(oxo.structure,SubstituentStructure::Oxo {..})
                && branches.iter().any(|a|a.parent_atom==oxo.parent_atom && matches!(a.structure,
                    SubstituentStructure::ChalcogenEther {atomic_number:8,..}|SubstituentStructure::Alkoxy {..}))),
        _=>false,
    }
}
pub(super) const MAPPED_ATOM_BUDGET:usize=256;
// P-12.4: declared computation limits preserve the distinction between
// unsupported chemistry, invalid input and an unproved selected name.
pub(super) fn check_mapped_atom_budget(actual:usize)->Result<(),NamingFailure> {
    if actual>MAPPED_ATOM_BUDGET {Err(NamingFailure::ResourceLimit {resource:"mapped organic total atoms".into(),limit:MAPPED_ATOM_BUDGET,actual,rule_area:"P-12.4/P-21/P-44 implementation budget".into()})}else{Ok(())}
}
use super::functional::{OxygenFunctionClass, render_functional_result};
use super::fundamentals::Locant;
use super::preferred::NameConstructionPlan;
use crate::chemistry::{FunctionalOccurrence, functional_occurrences};
use crate::graph::{BondKind, ChemicalGraphV1, FreeValenceOrderV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[path = "chalcogen_residue.rs"]
pub(crate) mod chalcogen_residue;
#[path="ester_prefix.rs"]
pub(crate) mod ester_prefix;
#[path="carbamoyl_prefix.rs"]
pub(crate) mod carbamoyl_prefix;
#[path="amido_prefix.rs"]
pub(crate) mod amido_prefix;
#[path="cross_n_acid.rs"]
pub(super) mod cross_n_acid;
#[path = "carbon_parent.rs"]
mod carbon_parent;
pub(crate) use carbon_parent::p45_5_simple_domain;
#[path="carbon_cycle_parent.rs"]
mod carbon_cycle_parent;
#[path="hydroxy_parent.rs"]
mod hydroxy_parent;
#[path="repeated_alcohol.rs"]
pub(crate) mod repeated_alcohol;
#[path="aldehyde_parent.rs"]
mod aldehyde_parent;
#[path="terminal_suffix_parent.rs"]
mod terminal_suffix_parent;
#[path="amide_numbering.rs"]
mod amide_numbering;
#[path = "ring_aldehyde_parent.rs"]
mod ring_aldehyde_parent;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomLocant {
    pub atom: String,
    pub locant: Locant,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParentFamily {
    /// P-22/P-64.5/P-65.6.3.5: a real saturated single-chalcogen cycle.
    SaturatedChalcogenRing { atomic_number:u8 },
    /// P-66.1.5.1: ring nitrogen with one possible attachment.
    SaturatedNitrogenRing,
    /// P-22.2.1/P-58.2: residual 3=4 after the two suffix operations.
    MancudeDioneRing {atomic_number:u8},
    SaturatedCarbonChain,
    /// P-31.1/P-66.5: actual acyclic C=C/C#C parent bonds, not a saturated projection.
    UnsaturatedCarbonChain,
    /// P-22.1/P-66.6.1.1.3: one actual saturated carbon cycle.
    SaturatedCarbonRing,
    /// P-31.1.3: a nonaromatic monocycle with explicit double bonds.
    UnsaturatedCarbonRing,
    BenzoicParent,
    /// P-66.1.1.1.2.1: retained real external carboxamide on a benzene ring.
    BenzamideParent,
    /// P-62.2.1.1: retained C6 ring functional parent with an actual principal amino site.
    AnilineParent,
    /// P-63.1.1.1: real OH-anchored benzene, retained phenol PIN.
    PhenolParent,
    /// P-62.2.4: an unanchored real benzene parent, not retained aniline.
    BenzeneParent,
    MononuclearHydride {
        atomic_number: u8,
    },
    HomogeneousHydride {
        atomic_number: u8,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GroupRole {
    AcylPrefix,
    PrincipalKetone,
    PrincipalAldehyde,
    PrincipalNitrile,
    PrincipalAmide,
    OxoPrefix,
    CyanoPrefix,
    PrincipalAlcohol,
    PrincipalAmine,
    PrincipalAcid,
    PrincipalEster,
    /// P-65.6.3.2.3/.3.5: subordinate real ester on a senior acid parent.
    EsterPrefix,
    HydroxyPrefix,
    AminoPrefix,
    CarboxyPrefix,
}

impl GroupRole {
    // P-41: prefixes are not suffix-bearing principal occurrences.
    pub(crate) fn is_principal(self) -> bool {
        matches!(
            self,
            Self::PrincipalKetone | Self::PrincipalAldehyde | Self::PrincipalAmide | Self::PrincipalNitrile | Self::PrincipalAlcohol
                | Self::PrincipalAmine
                | Self::PrincipalAcid
                | Self::PrincipalEster
        )
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GroupAssignment {
    pub occurrence: FunctionalOccurrence,
    pub role: GroupRole,
    pub parent_atom: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SubstituentStructure {
    Acyl { plan:Box<super::functional_acyl::AcylSubstituentPlan> },
    /// P-65.6.3.2.3: the carbonyl C is outside the parent; preserve
    /// both actual oxygens and the complete independently rooted organyl.
    Alkoxycarbonyl {carbon:String,oxo:String,oxygen:String,child:Box<SubstituentAttachment>},
    /// P-66.1.1.4.1.1: complete exterior amide and original N children.
    Carbamoyl {carbon:String,oxygen:String,nitrogen:String,children:Vec<SubstituentAttachment>},
    /// P-41/P-66.5.2: actual double-bonded oxygen, not a hydroxy token.
    Oxo {oxygen:String},
    /// P-65.6.3.3.7.1: actual nonoxygen double-chalcogen atom and role.
    Chalcogenylidene {atom:String,kind:super::functional_acyl::FunctionalAcylKind},
    /// P-65.1.5.1: actual single-bound Ch-H and exterior C(=Ch)Ch'H.
    ChalcogenHydride {atom:String,atomic_number:u8},
    PeroxyArm {proximal:String,distal:String,proximal_z:u8},
    PeroxyAcyl {carbon:String,double:String,proximal:String,distal:String,elements:[u8;3]},
    ChalcogenCarboxy {carbon:String,double:String,single:String,double_z:u8,single_z:u8},
    Cyano {carbon:String,nitrogen:String},
    Hydroxyimino {nitrogen:String,oxygen:String},
    Nitro {nitrogen:String,oxo:String,anion:String},
    Nitroso {nitrogen:String,oxygen:String},
    /// P-63.2.2/P-68.3.1.1.1.5: real divalent carrier and rooted
    /// component; an aminooxy interface retains N and its complete children.
    ChalcogenEther { chalcogen: String, root: String, atoms: Vec<String>, atomic_number:u8, child:Box<SubstituentAttachment> },
    /// P-65.6.2.3.1: the complete actual free carboxy group is a prefix.
    Carboxy {
        carbon: String,
        oxo: String,
        hydroxy: String,
    },
    Amino {
        nitrogen: String,
    },
    /// P-62.2.3: original subordinate nitrogen and every mapped N-C child.
    SubstitutedAmino {
        nitrogen: String,
        children: Vec<SubstituentAttachment>,
    },
    Halogen {
        atomic_number: u8,
        atom: String,
    },
    HalogenChalcogen {
        halogen: String,
        ligands: Vec<String>,
    },
    /// P-62.2.3: a terminal SiH3 ligand bonded directly to nitrogen.
    Silyl { silicon: String },
    Hydroxy {
        oxygen: String,
    },
    /// Ether oxygen and its actual endpoint-attached saturated carbon residue.
    Alkoxy {
        oxygen: String,
        atoms: Vec<String>,
    },
    /// Actual carbon residue, ordered by its own free-valence numbering.
    /// Single/double/triple free valence is part of the structure, not a word tag.
    /// P-57.1.5.2 retained phenyl prefix; substitution migration is separate.
    Phenyl {
        atoms: Vec<String>,
    },
    /// P-29.2/P-57.1.5: numbered real single carbon cycle with root1.
    CarbonRing {atoms:Vec<String>,aromatic:bool,parent_multiple_bonds:Vec<(usize,BondKind)>,branches:Vec<SubstituentAttachment>},
    Hydrocarbyl {
        atoms: Vec<String>,
        /// P-32.1.1: actual adjacent parent bonds in this child's numbering.
        parent_multiple_bonds: Vec<(usize,BondKind)>,
        order: FreeValenceOrderV1,
        branches: Vec<SubstituentAttachment>,
    },
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SubstituentAttachment {
    pub parent_atom: String,
    pub attachment_atom: String,
    pub structure: SubstituentStructure,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SelectionState {
    Unique,
    SymmetryEquivalent { candidates: usize },
}

/// Private fields keep a validated plan immutable. Accessors expose the chemical decisions.
/// P-66.6.1.1.1–.3: a mapped suffix operation, not a molecule class.
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub enum AldehydeSuffixOperation {Incorporated,External}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MappedNamePlan {
    graph: ChemicalGraphV1,
    family: ParentFamily,
    numbering: Vec<AtomLocant>,
    groups: Vec<GroupAssignment>,
    substituents: Vec<SubstituentAttachment>,
    selection: SelectionState,
    parent_steps: Vec<crate::rules::DecisionStep>,
    // Obligations belong to the complete graph, including unselected arms.
    preferred_issues: Vec<NamingFailure>,
    // P-45.5: valid original-graph maps surviving every earlier criterion
    // remain General source alternatives; these are atom maps, not answers.
    p45_general_maps: Vec<GeneralParentMap>,
    repeated_alcohol: Option<repeated_alcohol::Repeat>,
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub(super) struct GeneralParentMap {family:ParentFamily,path:Vec<String>,principals:Vec<GroupAssignment>}

impl MappedNamePlan {
    pub(crate) fn preferred_parent_issue(&self)->Option<NamingFailure> {
        super::general::select_preferred_issue(self.preferred_issues.iter().cloned()
            .chain(self.substituents.iter().filter_map(substituent_preferred_issue)))
    }
    pub(crate) fn p45_general_parent_map(&self,graph:&ChemicalGraphV1,carbons:usize,role:GroupRole,sites:&BTreeSet<String>)->bool {
        let written=graph.atoms.iter().take(carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
        self.p45_general_maps.iter().any(|m| {
            let selected=m.principals.iter().filter_map(|g|terminal_suffix_parent::parts(g).map(|(c,_)|c.to_owned())).collect::<BTreeSet<_>>();
            m.principals.iter().all(|g|g.role==role)&&&selected==sites&&if matches!(m.family,ParentFamily::PhenolParent|ParentFamily::AnilineParent|ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing|ParentFamily::BenzeneParent) {
                ring_aldehyde_parent::numbered_mapping_equivalent(graph,m.family,&m.path,&written)
            }else{super::rooted_residue::numbered_graph_equivalent(graph,&m.path,&written)}
        })
    }
    // P-66.6.1: the original Carbonyl and its mapped carrier encode this
    // operation without duplicating or changing any chemical graph fact.
    pub fn aldehyde_suffix_operation(&self)->Option<AldehydeSuffixOperation> {
        let groups=self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAldehyde).collect::<Vec<_>>();
        if groups.is_empty(){return None;}
        if groups.iter().all(|g|matches!(&g.occurrence,FunctionalOccurrence::Carbonyl {carbon,..} if carbon==&g.parent_atom)) {Some(AldehydeSuffixOperation::Incorporated)}
        else if groups.iter().all(|g|matches!(&g.occurrence,FunctionalOccurrence::Carbonyl {carbon,..} if carbon!=&g.parent_atom)) {Some(AldehydeSuffixOperation::External)}else{None}
    }
    // P-65.1.7.1/.2: an actual externally attached acid-site map
    // realizes carbonyl without changing its parent or reparsing acid text.
    pub(crate) fn external_carbonyl_word(&self)->Result<String,NamingFailure> {
        self.external_acid_operation("carbonyl")
    }
    // P-68.2.5/P-66.5.1: the longer General prefixes share the
    // carrier atom, suffix locants and ring orientation of the N-Si plan.
    pub(super) fn silanyl_alternative(&self)->Result<Option<NamingResult>,NamingFailure> {
        if terminal_suffix_parent::external_role(self)!=Some(GroupRole::PrincipalNitrile) {return Ok(None);}
        let [s]=self.substituents.as_slice() else{return Ok(None)};
        let SubstituentStructure::SubstitutedAmino {children,..}=&s.structure else{return Ok(None)};
        if !children.iter().all(|c|matches!(c.structure,SubstituentStructure::Silyl {..})) {return Ok(None);}
        let word=match children.len() {1=>"silanyl",2=>"bis(silanyl)",_=>return Ok(None)};
        let mut named=terminal_suffix_parent::render(self)?;
        let prefix=enclose_derived_residue(&format!("{word}amino"));
        named.name=format!("{}-{prefix}{}",self.locant(&s.parent_atom),named.name);
        named.kind=NameKind::Systematic;
        named.decisions.push(decision("P-68.2.5","used the general silanyl form on the mapped amino group below the senior nitrile suffix"));
        Ok(Some(named))
    }

    pub(crate) fn external_acid_operation(&self,suffix:&str)->Result<String,NamingFailure> {
        if terminal_suffix_parent::external_role(self)!=Some(GroupRole::PrincipalAcid) {return Err(unsupported("suffix operation lacks its external acid map"));}
        terminal_suffix_parent::word(self,suffix)
    }

    // P-62.2.3/P-16.3.4/.5/P-16.5.1.1: subordinate R groups are
    // expressed on amino; retained anilino keeps its own N locants.
    fn substituted_amino_word(
        children: &[SubstituentAttachment],
    ) -> Result<String, NamingFailure> {
        if children.is_empty() || children.len() > 2 {
            return Err(unsupported("subordinate N requires one or two mapped R groups"));
        }
        // P-66.1.1.4.3: an actual N-acyl child uses amido before
        // any ordinary amine retained-prefix competition.
        if let Some(word)=amido_prefix::word(children)? {return Ok(word);}
        // P-62.2.1.1.1/.3/P-14.5: anilino is a substitutable retained
        // prefix. Ring and N modifiers belong to one typed citation stream;
        // identical modifiers at both kinds of site form one multiplied unit.
        if let Some(index)=children.iter().position(|c|matches!(&c.structure,SubstituentStructure::Phenyl {..}|SubstituentStructure::CarbonRing {aromatic:true,..})) {
            if matches!(children[index].structure,SubstituentStructure::Phenyl {..}) {
                let others=children.iter().enumerate().filter(|(i,_)|*i!=index).map(|(_,c)|c.clone()).collect::<Vec<_>>();
                return Ok(format!("{}anilino",Self::n_prefix_units(&others)?.into_iter().map(|(_,w)|w).collect::<Vec<_>>().join("-")));
            }
            let SubstituentStructure::CarbonRing {atoms,branches,..}=&children[index].structure else {unreachable!()};
            let mut words=std::collections::BTreeMap::new();
            for branch in branches {
                let site=atoms.iter().position(|id|id==&branch.parent_atom).ok_or_else(||NamingFailure::Internal {message:"anilino modifier lacks its mapped ring atom".into()})?+1;
                let word=residue_branch_word(branch)?;
                let simple_locants=simple_locanted_residue_words(std::slice::from_ref(branch))?;
                words.entry((word.clone(),residue_branch_complex(branch),simple_locants.contains(&word))).or_insert_with(Vec::new).push(Locant::Arabic(site));
            }
            for (i,child) in children.iter().enumerate() {if i!=index {
                words.entry(Self::n_child_word(child)?).or_insert_with(Vec::new).push(Locant::ItalicElement("N".into()));
            }}
            // P-14.3.4.5: the original anilino parent has five ring H
            // and one N-H after reserving the free valence to the senior parent.
            let exhaustive=words.len()==1&&children.len()==2&&atoms.iter().enumerate().all(|(i,id)|branches.iter().filter(|b|&b.parent_atom==id).count()==usize::from(i!=0));
            let units=Self::typed_prefix_units(words,exhaustive)?;
            return Ok(format!("{}anilino",units.into_iter().map(|(_,w)|w).collect::<Vec<_>>().join("-")));
        }
        Ok(format!("{}amino",Self::ordinary_n_prefix_stem(children)?))
    }
    // P-16/P-66.1.1.4.1.1: the generic child stream is shared, but
    // carbamoyl does not acquire amino's retained anilino parent choice.
    pub(super) fn ordinary_n_prefix_stem(children:&[SubstituentAttachment])->Result<String,NamingFailure> {
        let mut units = Self::n_prefix_units(children)?;
        units.sort_by(|a, b| super::preferred::compare_iupac_alphanumerical_names(&a.0, &b.0));
        let mut word = String::new();
        for (i, (_, unit)) in units.into_iter().enumerate() {
            let term = unit.split_once('-').ok_or_else(|| unsupported("mapped N prefix lacks locants"))?.1;
            if i == 0 || term.starts_with(['(', '[', '{']) {
                word.push_str(term);
            } else {
                word.push_str(&enclose_derived_residue(term));
            }
        }
        Ok(word)
    }

    // P-62.2.2: N-child composition uses one known principal site. Multiple
    // principal N sites require their distinct N locants before this realization.
    pub(crate) fn render_amine_with_substituents(
        &self,
        nitrogen: &str,
        children: &[SubstituentAttachment],
    ) -> Result<NamingResult, NamingFailure> {
        if self.groups.iter().filter(|g| g.role==GroupRole::PrincipalAmine).count()!=1
            || !self.groups.iter().any(|g|g.role==GroupRole::PrincipalAmine && matches!(&g.occurrence,FunctionalOccurrence::Amino {nitrogen:n,..} if n==nitrogen)) {
            return Err(unsupported("N substitution requires one mapped principal amino site"));
        }
        if children.iter().any(|s| s.parent_atom != nitrogen) {
            return Err(NamingFailure::Internal {
                message: "N child is detached from its principal nitrogen".into(),
            });
        }
        self.render_with_n_substituents(children)
    }
    // P-66.1.1.3.1.1: one amide site uses plain N; actual children
    // replace its formal precursor H without altering the original input graph.
    pub(crate) fn render_amide_with_substituents(&self,nitrogen:&str,children:&[SubstituentAttachment])->Result<NamingResult,NamingFailure> {
        if self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAmide).count()!=1
            || !self.groups.iter().any(|g|matches!(&g.occurrence,FunctionalOccurrence::PrimaryCarboxamide {nitrogen:n,..} if n==nitrogen))
            || children.len()>2 || children.iter().any(|c|c.parent_atom!=nitrogen) {
            return Err(unsupported("N children require their unique actual amide site"));
        }
        let mut result=self.render_with_n_substituents(children)?;
        // P-66.1.1.3.1.1, PDF640: preserve the explicitly illustrated
        // dimethylformamide PIN; do not infer arbitrary retained amide names.
        let simple=children.iter().all(|c|matches!(&c.structure,SubstituentStructure::Hydrocarbyl {branches,parent_multiple_bonds,..} if branches.is_empty() && parent_multiple_bonds.is_empty()));
        if self.family==ParentFamily::SaturatedCarbonChain && simple {
            result.decisions.push(RuleDecision {rule_id:"en.iupac2013.p66.1.1.3.linear-n-alkyl-amide.mapped".into(),source_section:"P-66.1.1.3.1.1".into(),summary:"realized the migrated linear N-alkyl amide from mapped parent and children".into()});
            if self.numbering.len()==1 && children.len()==2 && children.iter().all(|c|matches!(&c.structure,SubstituentStructure::Hydrocarbyl {atoms,..} if atoms.len()==1)) {
                result.name="dimethylformamide".into();
            }
        }
        result.decisions.push(RuleDecision {rule_id:"en.iupac2013.p66.1.1.3.mapped-n-children".into(),source_section:"P-66.1.1.3.1.1".into(),summary:"cited the complete rooted carbon children on the unique actual amide nitrogen with plain N locants".into()});
        Ok(result)
    }
    pub(crate) fn render_amide_sites_with_substituents(&self,children:&[SubstituentAttachment],locants:&std::collections::BTreeMap<String,Locant>)->Result<NamingResult,NamingFailure> {
        let mut result=self.render_with_n_context(children,None,Some(locants))?;
        let mut trace=decision("P-66.1.1.3","attached every complete N residue to its actual indexed amide nitrogen");
        trace.source_section="P-66.1.1.3.1.1".into();result.decisions.push(trace);
        if locants.values().any(|l|matches!(l,Locant::Composite(s) if s.contains('′'))) {
            let mut trace=decision("P-66.1.1.3","assigned actual geminal N slots by decreasing substitution count, then first-cited complete N residue");
            trace.source_section="P-66.1.1.3.1.2".into();result.decisions.push(trace);
        }
        result.decisions.push(decision("P-14.4","recompared suffix, unsaturation and joint C/N prefix locants on the complete N-substituted molecule"));
        Ok(result)
    }
    // P-74.1.1/P-72.7/P-73.7/P-14.4: select numbering using actual
    // ion sites before detachable prefixes. Topology is still supplied by
    // the shared saturated carbon parent, not a second parent algorithm.
    pub(crate) fn with_carbon_ion_numbering(
        &self,
        negative: &[String],
        positive: &[String],
    ) -> Result<Self, NamingFailure> {
        self.with_site_numbering(&[negative, positive])
    }

    // P-70.4/P-71.6/P-29.2. Once the actual carbon radical or
    // attachment is selected, hydroxy sites become detachable prefixes.
    pub(super) fn carbon_yl_parent(mut self,site:&str)->Result<Self,NamingFailure> {
        if self.groups.is_empty() {
            return self.with_site_numbering(&[&[site.to_owned()]]);
        }
        for g in &mut self.groups {
            let FunctionalOccurrence::Hydroxy {carbon,oxygen}=&g.occurrence else {
                return Err(unsupported("unmapped characteristic group on yl parent"));
            };
            if g.role!=GroupRole::PrincipalAlcohol || !self.numbering.iter().any(|n|n.atom==*carbon) {
                return Err(unsupported("yl hydroxy group outside selected parent"));
            }
            g.role=GroupRole::HydroxyPrefix;
            self.substituents.push(SubstituentAttachment {
                parent_atom:carbon.clone(),attachment_atom:oxygen.clone(),
                structure:SubstituentStructure::Hydroxy{oxygen:oxygen.clone()},
            });
        }
        self.with_attachment_prefix_numbering(&[site.to_owned()],&[])
    }

    // P-29.2/P-71.6/P-74.1.1: the calling rule family supplies the ordered
    // site classes. Shared topology/comparison does not choose chemical seniority.
    pub(crate) fn with_site_numbering(
        &self,
        priority_sites: &[&[String]],
    ) -> Result<Self, NamingFailure> {
        // P-65.1.2.3/P-65.5.2.1: two inline acid endpoints have the
        // same suffix-locant set; the class family supplies site priorities.
        let acid_ends=self.groups.len()==2 && self.groups.iter().all(|g|g.role==GroupRole::PrincipalAcid
            && (self.numbering.first().is_some_and(|n|n.atom==g.parent_atom)||self.numbering.last().is_some_and(|n|n.atom==g.parent_atom)));
        if self.family != ParentFamily::SaturatedCarbonChain || (!self.groups.is_empty() && !acid_ends) {
            return Err(unsupported(
                "mapped suffix-site parent family or characteristic-group competition",
            ));
        }
        let locants = |p: &Self, sites: &[String]| {
            let mut out = sites.iter().map(|s| p.locant(s)).collect::<Vec<_>>();
            out.sort_unstable();
            out
        };
        let key = |p: &Self| {
            (
                priority_sites
                    .iter()
                    .map(|sites| locants(p, sites))
                    .collect::<Vec<_>>(),
                p.numbering_key(),
            )
        };
        let mut reverse = self.clone();
        reverse.numbering.reverse();
        for (i, a) in reverse.numbering.iter_mut().enumerate() {
            a.locant = Locant::Arabic(i + 1);
        }
        let (mut winner, other) = if key(self) <= key(&reverse) {
            (self.clone(), reverse)
        } else {
            (reverse, self.clone())
        };
        if key(&winner) == key(&other) {
            if winner.equivalent_pattern() != other.equivalent_pattern() {
                return Err(NamingFailure::Ambiguous {
                    message:
                        "applicable suffix-site and prefix criteria leave nonequivalent numberings"
                            .into(),
                });
            }
            winner.selection = SelectionState::SymmetryEquivalent {
                candidates: if self.numbering.len() > 1 { 2 } else { 1 },
            };
        } else {
            winner.selection = SelectionState::Unique;
        }
        Ok(winner)
    }

    // P-14.4(c,f,g)/P-65.1.7.5: the caller binds actual suffix sites and
    // characteristic prefixes before numbering. Compare all prefix locants
    // together before citation locants; no type is privileged by input order.
    pub(crate) fn with_attachment_prefix_numbering(&self, sites:&[String], extra:&[(String,String)]) -> Result<Self,NamingFailure> {
        if self.family!=ParentFamily::SaturatedCarbonChain {return Err(unsupported("attachment/prefix numbering requires a reviewed chain"));}
        let key=|p:&Self| {
            let mut prefixes=p.prefixes();
            prefixes.extend(extra.iter().map(|(atom,word)|Substituent {locant:p.locant(atom),base_name:word.clone(),alphabet_key:word.clone(),complex:false}));
            carbon_attachments_numbering_key(&sites.iter().map(|s|p.locant(s)).collect::<Vec<_>>(),&prefixes)
        };
        let mut reverse=self.clone();reverse.numbering.reverse();
        for (i,n) in reverse.numbering.iter_mut().enumerate(){n.locant=Locant::Arabic(i+1);}
        let (mut winner,other)=if key(self)<=key(&reverse){(self.clone(),reverse)}else{(reverse,self.clone())};
        if key(&winner)==key(&other) {
            let extra_pattern=|p:&Self|{let mut v=extra.iter().map(|(a,w)|(p.locant(a),w.clone())).collect::<Vec<_>>();v.sort();v};
            if winner.equivalent_pattern()!=other.equivalent_pattern() || extra_pattern(&winner)!=extra_pattern(&other) {
                return Err(NamingFailure::Unresolved {message:"attachment/prefix criteria leave distinct mapped patterns".into(),rule_area:"P-14.4/P-65.1.7.5".into(),causes:vec![]});
            }
            winner.selection=SelectionState::SymmetryEquivalent{candidates:2};
        } else {winner.selection=SelectionState::Unique;}
        Ok(winner)
    }

    // P-15.3.1.3/P-15.3.2.1: retain the identical parent unit's
    // numbering; among its equivalent numberings lower the actual junction.
    pub(crate) fn with_multiplicative_attachment(&self,root:&str)->Result<Self,NamingFailure> {
        if !self.numbering.iter().any(|n|n.atom==root) {return Err(unsupported("multiplicative junction lies outside its mapped parent"));}
        let cyclic=matches!(self.family,ParentFamily::SaturatedCarbonRing|ParentFamily::BenzeneParent|ParentFamily::BenzoicParent);
        if !cyclic&&!matches!(self.family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain) {return Err(unsupported("multiplicative parent numbering family"));}
        let mut candidates=Vec::new();
        for reverse in [false,true] {
            let mut entries=self.numbering.clone();if reverse {entries.reverse();}
            for shift in 0..if cyclic {entries.len()}else{1} {
                let mut p=self.clone();p.numbering=entries.iter().cycle().skip(shift).take(entries.len()).cloned().collect();
                for (i,n) in p.numbering.iter_mut().enumerate(){n.locant=Locant::Arabic(i+1);}
                candidates.push(p);
            }
        }
        let key=|p:&Self|(p.numbering_key(),p.locant(root));
        let mut winner=candidates.remove(0);
        for p in candidates {match key(&p).cmp(&key(&winner)) {
            std::cmp::Ordering::Less=>winner=p,
            std::cmp::Ordering::Equal if winner.equivalent_pattern()!=p.equivalent_pattern()=>return Err(NamingFailure::Unresolved {message:"identical-parent numbering leaves distinct mapped patterns".into(),rule_area:"P-15.3.1.3/P-14.4".into(),causes:vec![]}),
            _=>(),
        }}
        Ok(winner)
    }
    // Structural prefix records remain mapped until the final realization.
    pub(super) fn suffix_operation_prefix_records(&self)->Vec<Substituent>{self.prefixes()}

    // P-16.5.2.4/P-16.5.4: suffix/retained-root operations reuse the
    // same typed ordinary derived-prefix nesting as the complete plan.
    fn render_mapped_prefix_groups(&self,groups:&[super::alkane::PrefixGroup])->Result<String,NamingFailure> {
        let words=self.substituents.iter().filter(|b|residue_branch_complex(b)).map(residue_branch_word).collect::<Result<BTreeSet<_>,_>>()?;
        let simple_locanted=simple_locanted_residue_words(&self.substituents)?;
        render_derived_residue_groups(groups,&words,&simple_locanted).ok_or_else(||unsupported("mapped prefix multiplicity or enclosing marks"))
    }

    // P-61.3.1/P-14.4: realize already selected mapped prefixes at the end
    // of structural decisions; this helper makes no chemical choices.
    // P-14.3.4.5: caller proves uniform replacement of every remaining
    // substitutable H on the final suffix-bearing structure before omission.
    pub(crate) fn suffix_operation_prefixes(
        &self,
        complete_uniform_substitution: bool,
    ) -> Result<String, NamingFailure> {
        let groups = group_substituents(&self.prefixes());
        if self.numbering.len() == 1 || complete_uniform_substitution {
            // P-14.3.4 and P-16.5.1.3.2. Omitting the only carbon
            // position (including acetyl C2) still requires the later
            // simple prefixes to be enclosed. Uniform substitution at
            // several positions does not establish a sole position.
            let words=self.substituents.iter().filter(|b|residue_branch_complex(b))
                .map(residue_branch_word).collect::<Result<BTreeSet<_>,_>>()?;
            let simple_locanted=simple_locanted_residue_words(&self.substituents)?;
            let sole=groups.iter().flat_map(|g|&g.locants).collect::<BTreeSet<_>>().len()==1;
            return render_unlocanted_residue_groups(&groups,&words,&simple_locanted,sole)
                .ok_or_else(||unsupported("unlocanted suffix prefix multiplicity or enclosing marks"));
        }
        // P-16.5.4: preserve typed nested branches even when a local
        // locant precedes the first enclosure of a compound group.
        self.render_mapped_prefix_groups(&groups)
    }

    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn parent_family(&self) -> ParentFamily {
        self.family
    }
    // P-21/P-22/P-31: realize the already selected physical carbon
    // parent, independently of the suffix operation consuming that map.
    pub(crate) fn carbon_parent_hydride_word(&self)->Result<String,NamingFailure> {
        let root=carbon_root(self.numbering.len())?;
        Ok(match self.family {
            ParentFamily::BenzeneParent=>"benzene".into(),
            ParentFamily::SaturatedCarbonRing=>format!("cyclo{root}ane"),
            ParentFamily::SaturatedCarbonChain=>format!("{root}ane"),
            ParentFamily::UnsaturatedCarbonChain|ParentFamily::UnsaturatedCarbonRing=>{
                let bonds=self.parent_multiple_bonds();
                let root=if self.family==ParentFamily::UnsaturatedCarbonRing {
                    if bonds.iter().any(|(l,_)|*l==self.numbering.len()) {return Err(unsupported("ring closure requires a compound bond locant"));}
                    format!("cyclo{root}")
                }else{root};
                let doubles=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
                let triples=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
                super::advanced::unsaturation_ending(&root,&doubles,&triples).map_err(|message|NamingFailure::Internal {message})?
            },
            _=>return Err(unsupported("selected parent needs its family-specific polyvalent organyl operation")),
        })
    }

    pub fn numbering(&self) -> &[AtomLocant] {
        &self.numbering
    }
    pub fn groups(&self) -> &[GroupAssignment] {
        &self.groups
    }
    pub fn substituents(&self) -> &[SubstituentAttachment] {
        &self.substituents
    }
    pub fn selection(&self) -> &SelectionState {
        &self.selection
    }
    pub fn parent_selection_steps(&self)->&[crate::rules::DecisionStep] {
        &self.parent_steps
    }

    fn locant(&self, atom: &str) -> usize {
        self.numbering
            .iter()
            .find_map(|entry| {
                if entry.atom == atom {
                    if let Locant::Arabic(n) = entry.locant {
                        return Some(n);
                    }
                }
                None
            })
            .expect("validated parent attachment")
    }

    /// P-12.1/.2: the selected parent basis does not itself grant organic PIN status.
    pub(crate) fn mononuclear_designation(&self) -> super::general::NameDesignation {
        use super::general::{
            NameDesignation, PreferredNameDomain, preferred_name_designation_for_domain,
        };
        let ParentFamily::MononuclearHydride { atomic_number } = self.family else {
            unreachable!("designation domain requires a mononuclear parent");
        };
        if !self.graph.atoms.iter().any(|a| a.atomic_number == 6) {
            return preferred_name_designation_for_domain(
                PreferredNameDomain::NoncarbonParentOrComponent,
            )
            .unwrap();
        }
        if matches!(atomic_number, 13 | 31 | 49 | 81) {
            return NameDesignation::GeneralSystematic;
        }
        preferred_name_designation_for_domain(PreferredNameDomain::OrganicCompound).unwrap()
    }

    // P-29.3.2.1/.2/P-57.1.1.1: terminal alkyl and internal alkanyl
    // forms share one actual chain; its attachment atom determines the word.
    pub(crate) fn hydrocarbyl_word_at(
        atoms: &[String],
        attachment: &str,
        order: FreeValenceOrderV1,
        parent_multiple_bonds: &[(usize,BondKind)],
        branches: &[SubstituentAttachment],
    ) -> Result<String, NamingFailure> {
        let locant=atoms.iter().position(|a| a==attachment).ok_or_else(||unsupported("carbon attachment is outside residue"))?+1;
        // P-57.1.2, PDF463: this complete unsubstituted retained
        // prefix takes priority over its systematic compound-prefix form.
        if atoms.len()==3 && locant==2 && order==FreeValenceOrderV1::Single && parent_multiple_bonds.is_empty() && branches.len()==1 && branches[0].parent_atom==atoms[1]
            && matches!(&branches[0].structure,SubstituentStructure::Hydrocarbyl {atoms,parent_multiple_bonds,order:FreeValenceOrderV1::Single,branches} if atoms.len()==1 && parent_multiple_bonds.is_empty() && branches.is_empty()) {
            return Ok("tert-butyl".into());
        }
        // P-57.1.2: unmodified actual C6H5-CH(3-order) has the
        // retained benzyl/benzylidene/benzylidyne preferred prefix.
        if atoms.len()==1&&branches.len()==1&&branches[0].parent_atom==atoms[0]
            &&matches!(&branches[0].structure,SubstituentStructure::Phenyl {atoms} if atoms.len()==6) {
            return Ok(match order {FreeValenceOrderV1::Single=>"benzyl",FreeValenceOrderV1::Double=>"benzylidene",FreeValenceOrderV1::Triple=>"benzylidyne"}.into());
        }
        let stem=carbon_root(atoms.len())?;
        let ending = match order {
            FreeValenceOrderV1::Single => "yl",
            FreeValenceOrderV1::Double => "ylidene",
            FreeValenceOrderV1::Triple => "ylidyne",
        };
        // P-32.1.1: reuse the existing source-backed unsaturated carbon stem.
        let mut unit = if !parent_multiple_bonds.is_empty() {
            let doubles=parent_multiple_bonds.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
            let triples=parent_multiple_bonds.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
            super::alkane::render_unsaturated_substituent_stem(atoms.len(),&doubles,&triples,locant,ending).ok_or_else(||unsupported("unsaturated child stem outside vocabulary"))?
        } else if locant==1 {format!("{stem}{ending}")} else {format!("{stem}an-{locant}-{ending}")};
        if branches.is_empty() {
            return Ok(unit);
        }
        let prefixes = branches
            .iter()
            .map(|b| {
                let word=residue_branch_word(b)?;
                Ok(Substituent {
                    locant: atoms.iter().position(|a| a == &b.parent_atom).unwrap() + 1,
                    complex: residue_complex_with_word(b,&word),
                    base_name: word.clone(),
                    alphabet_key: word,
                })
            })
            .collect::<Result<Vec<_>,NamingFailure>>()?;
        let words=prefixes.iter().filter(|p|p.complex).map(|p|p.base_name.clone()).collect::<BTreeSet<_>>();
        let simple_locanted=simple_locanted_residue_words(branches)?;
        let render_groups=|groups:&[super::alkane::PrefixGroup]|render_derived_residue_groups(groups,&words,&simple_locanted);
        let mut groups = group_substituents(&prefixes);
        // P-16.5: enclosing a compound group containing round marks uses square marks.
        for group in &mut groups {if group.base_name.contains('(') {group.use_square_brackets=true;}}
        // P-14.3.4.5/.6: full uniform replacement omits detachable
        // prefix locants, while the parent's essential attachment stays typed.
        // P-14.3.4.5/P-29.2: child atoms need not occur in the private
        // mother reference graph. Count the H sites of this mapped path after
        // reserving the actual external bond; do not consult mother H counts.
        let external_order = match order {
            FreeValenceOrderV1::Single => 1usize,
            FreeValenceOrderV1::Double => 2,
            FreeValenceOrderV1::Triple => 3,
        };
        let uniform = groups.len() == 1 && atoms.iter().enumerate().all(|(i,id)| {
            let chain_bonds = usize::from(i > 0) + usize::from(i + 1 < atoms.len())
                + parent_multiple_bonds.iter().filter(|(l,_)|*l==i || *l==i+1).map(|(_,k)|if *k==BondKind::Double {1}else{2}).sum::<usize>();
            let external = if id == attachment { external_order } else { 0 };
            4usize.checked_sub(chain_bonds + external).is_some_and(|capacity|
                branches.iter().filter(|b| &b.parent_atom == id).count() == capacity)
        });
        // P-14.3.3/.4.4, PDF70:2-chloroethen-1-yl; only
        // complete uniform substitution can omit all these child locants.
        if atoms.len()==2 && !parent_multiple_bonds.is_empty() && !uniform && order==FreeValenceOrderV1::Single {
            unit=format!("eth{}-{locant}-yl",if parent_multiple_bonds[0].1==BondKind::Double {"en"}else{"yn"});
        }
        let text = if atoms.len() == 1 || uniform {
            groups
                .iter()
                .map(|g| {
                    let text = render_groups(std::slice::from_ref(g))
                        .ok_or_else(|| unsupported("child prefix multiplicity"))?;
                    Ok(text.split_once('-').unwrap().1.to_owned())
                })
                .collect::<Result<Vec<_>, NamingFailure>>()?
                .join("")
        } else {
            render_groups(&groups).ok_or_else(|| unsupported("child prefix multiplicity"))?
        };
        Ok(format!("{text}{unit}"))
    }

    // P-61.3.2.1/P-67.1.2.5.2/P-16.5.1.3.1: first/next and compound
    // facts come from the selected parent and real child structures.
    fn render_mononuclear(&self, atomic_number: u8) -> Result<NamingResult, NamingFailure> {
        use super::orthography::{
            MultipliedComponent, multiplicative_style,
            render_multiplicative_prefix,
        };
        let parent = mononuclear_halogen_parent(atomic_number).expect("qualified parent");
        let mut words = Vec::new();
        for child in &self.substituents {
            let (word, compound, has_locants) = match &child.structure {
                SubstituentStructure::Halogen { atomic_number, .. } => {
                    (halogen_word(*atomic_number).into(), false, false)
                }
                SubstituentStructure::Phenyl { .. } => ("phenyl".into(), false, false),
                SubstituentStructure::Hydrocarbyl {
                    atoms,
                    parent_multiple_bonds,
                    order,
                    branches,
                } => (
                    Self::hydrocarbyl_word_at(atoms, &child.attachment_atom, *order, parent_multiple_bonds, branches)?,
                    !branches.is_empty(),
                    atoms.first()!=Some(&child.attachment_atom) || (!parent_multiple_bonds.is_empty() && atoms.len()>2),
                ),
                _ => unreachable!("qualified mononuclear substituent"),
            };
            let (compound,has_locants)=if matches!(word.as_str(),"tert-butyl"|"benzyl"|"benzylidene"|"benzylidyne") {(false,false)}else{(compound,has_locants)};
            words.push((word, compound, has_locants));
        }
        // P-14.5.1/.2/.4: compare the complete unit before outer multiplication.
        words.sort_by(|a, b| super::preferred::compare_iupac_alphanumerical_names(&a.0, &b.0));
        let mut rendered = String::new();
        let mut index = 0;
        while index < words.len() {
            let (word, compound, has_locants) = &words[index];
            let count = words[index..]
                .iter()
                .take_while(|v| **v == words[index])
                .count();
            let numerical = super::alkane::MULTIPLIERS
                .iter()
                .filter(|s| !s.is_empty())
                .any(|s| word.starts_with(s));
            let kind = if *compound {
                MultipliedComponent::CompoundOrComplexPrefix
            } else if word.starts_with("dec") {
                MultipliedComponent::SimpleBeginningWithDec
            } else if numerical {
                MultipliedComponent::SimpleBeginningWithMultiplicativePrefix
            } else {
                MultipliedComponent::SimpleSubstituent { has_locants: *has_locants }
            };
            let wrapped = *compound
                || *has_locants
                || index > 0
                || (count > 1 && super::orthography::requires_parentheses(kind));
            let component = if wrapped {
                // P-16.5.4: the migrated ordinary child marks are derived,
                // so the mononuclear wrapper advances the same nesting cycle.
                enclose_derived_residue(word)
            } else {
                word.clone()
            };
            if count > 1 {
                rendered.push_str(
                    &render_multiplicative_prefix(count, multiplicative_style(kind))
                        .map_err(|message| NamingFailure::InvalidInput { message })?,
                );
            }
            rendered.push_str(&component);
            index += count;
        }
        let designation = self.mononuclear_designation();
        let mut decisions = vec![
            decision(
                "P-61.3.2",
                "selected the actual standard-valence mononuclear parent and its complete mapped halogen/carbon residues",
            ),
            decision(
                "P-14.5.1",
                "ordered complete substituent units before applying outer multiplicity",
            ),
            decision(
                "P-16.5.1",
                "enclosed later mononuclear substituents and compound first substituents, keeping the multiplier outside",
            ),
        ];
        if self
            .substituents
            .iter()
            .any(|s| matches!(s.structure, SubstituentStructure::Hydrocarbyl { .. }))
        {
            decisions.push(decision("P-29.3.2","named actual endpoint carbon residues from their single/double/triple attachments and mapped halo branches"));
        }
        if self
            .substituents
            .iter()
            .any(|s| matches!(s.structure, SubstituentStructure::Phenyl { .. }))
        {
            let mut retained = decision(
                "P-57.1.5",
                "used the retained preferred phenyl prefix for the complete mapped C6H5 residue",
            );
            retained.source_section = "P-57.1.5.2".into();
            decisions.push(retained);
        }
        if matches!(atomic_number, 5 | 14) {
            // P-67.1.2.5.2: these acid-halide derivatives require the
            // substitutive parent method rather than an acid-halide class name.
            let mut method = decision(
                "P-67.1.2.5",
                "selected substitutive borane/silane naming for the actual parent halide derivative",
            );
            method.source_section = "P-67.1.2.5.2".into();
            decisions.push(method);
        }
        if designation != super::general::NameDesignation::Preferred {
            decisions.push(decision("P-12.2","kept carbon-free preselected parents and non-PIN Al/Ga/In/Tl derivatives outside organic PIN status"));
        }
        Ok(NamingResult {
            name: format!("{rendered}{}", parent.name),
            language: NamingLanguage::English,
            kind: if designation == super::general::NameDesignation::Preferred {
                NameKind::Preferred
            } else {
                NameKind::Systematic
            },
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        })
    }

    // P-14.4(c,e,f,g): suffix, all multiple bonds, double bonds, all prefixes,
    // then citation-order locants. This is a
    // complete ordering criterion only for the explicitly validated simple parents here.
    fn numbering_key(&self) -> (Vec<usize>, BondLocants, BondLocants, Vec<usize>, Vec<usize>) {
        let mut suffix = self
            .groups
            .iter()
            .filter(|g| g.role.is_principal())
            .map(|g| self.locant(&g.parent_atom))
            .collect::<Vec<_>>();
        suffix.sort_unstable();
        let (all, cited) = self.prefix_locant_key();
        let bonds=self.parent_multiple_bonds();
        let (multiple,doubles)=bond_locants(&bonds,self.numbering.len());
        (suffix, multiple, doubles, all, cited)
    }

    // Shared P-14.4(f,g) numbering and P-45.2.2-.3 parent comparisons.
    pub(super) fn prefix_locant_key(&self) -> (Vec<usize>, Vec<usize>) {
        let prefixes = self.prefixes();
        let mut all = prefixes.iter().map(|p| p.locant).collect::<Vec<_>>();
        all.sort_unstable();
        let cited = group_substituents(&prefixes)
            .into_iter()
            .flat_map(|g| g.locants)
            .collect();
        (all, cited)
    }

    // P-31.1.1: retain the actual numbered parent-edge kind. A child multiple
    // bond or the terminal CN bond is not a parent hydride ene/yne ending.
    pub(crate) fn parent_multiple_bonds(&self) -> Vec<(usize,BondKind)> {
        // P-31.1/P-22.1.2: alternating bonds in a retained benzene
        // representation are not independently numbered ene/yne endings.
        if !matches!(self.family,ParentFamily::UnsaturatedCarbonChain|ParentFamily::UnsaturatedCarbonRing) {return Vec::new();}
        numbered_edges(&self.graph,self.numbering.iter().map(|n|n.atom.as_str()),self.family==ParentFamily::UnsaturatedCarbonRing)
    }

    // P-66.5.1.1.1/.2.1/P-31.1: this suffix constructor consumes every
    // actual incorporated CN site, not just the first successful occurrence.
    fn render_nitrile_parent(&self) -> Result<NamingResult,NamingFailure> {
        let count=self.groups.iter().filter(|g|g.role==GroupRole::PrincipalNitrile).count();
        if !(1..=2).contains(&count) {return Err(unsupported("mapped incorporated nitrile count"));}
        let bonds=self.parent_multiple_bonds();
        let name=if bonds.is_empty() {
            if count==1 {match self.numbering.len() {1=>"formonitrile".into(),2=>"acetonitrile".into(),n=>format!("{}anenitrile",carbon_root(n)?)}}
            else if self.numbering.len()==2 {"oxalonitrile".into()}
            else {format!("{}anedinitrile",carbon_root(self.numbering.len())?)}
        } else {
            let doubles=bonds.iter().filter(|(_,k)|*k==BondKind::Double).map(|(l,_)|*l).collect::<Vec<_>>();
            let triples=bonds.iter().filter(|(_,k)|*k==BondKind::Triple).map(|(l,_)|*l).collect::<Vec<_>>();
            let parent=super::advanced::unsaturation_ending(&carbon_root(self.numbering.len())?,&doubles,&triples)
                .map_err(|message|NamingFailure::Internal {message})?;
            format!("{parent}{}nitrile",if count==2 {"di"}else{""})
        };
        let mut d=decision("P-66.5.1","included every actual terminal nitrile carbon in the mapped acyclic suffix parent");
        d.source_section="P-66.5.1.1.1".into();
        let mut decisions=vec![d];
        if bonds.is_empty() && self.numbering.len()<=2 {
            let mut d=decision("P-66.5.1","selected the retained formonitrile/acetonitrile/oxalonitrile parent prescribed for this actual topology");
            d.source_section="P-66.5.1.2.1".into();decisions.push(d);
        }
        if !bonds.is_empty() {decisions.push(decision("P-31.1.1","expressed every mapped parent double/triple bond after suffix numbering"));}
        Ok(NamingResult {name,language:NamingLanguage::English,kind:NameKind::Preferred,
            rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions,warnings:vec![]})
    }

    // P-66.1.1.1.1.1/.2.1/.2.2/P-31.1: every mapped endpoint is real;
    // retained parent vocabulary does not stand in for a complete molecule.
    fn render_amide_parent(&self)->Result<NamingResult,NamingFailure> {
        let count=self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAmide).count();
        if !(1..=2).contains(&count) {return Err(unsupported("mapped incorporated amide count"));}
        let n=self.numbering.len();let bonds=self.parent_multiple_bonds();
        let name=if self.family==ParentFamily::BenzamideParent {"benzamide".into()}
            else if bonds.is_empty() {
                if count==1 {match n {1=>"formamide".into(),2=>"acetamide".into(),_=>format!("{}anamide",carbon_root(n)?)}}
                else if n==2 {"oxamide".into()}else{format!("{}anediamide",carbon_root(n)?)}
            } else {
                let doubles=bonds.iter().filter(|(_,k)|*k==BondKind::Double).map(|(l,_)|*l).collect::<Vec<_>>();
                let triples=bonds.iter().filter(|(_,k)|*k==BondKind::Triple).map(|(l,_)|*l).collect::<Vec<_>>();
                let parent=super::advanced::unsaturation_ending(&carbon_root(n)?,&doubles,&triples)
                    .map_err(|message|NamingFailure::Internal {message})?;
                if count==1 {format!("{}amide",parent.strip_suffix('e').unwrap())}else{format!("{parent}diamide")}
            };
        let mut trace=decision("P-66.1.1.1","constructed the actual incorporated mono/diamide suffix from every mapped terminal carbonyl/N site");
        trace.source_section="P-66.1.1.1.1.1".into();
        let mut decisions=vec![trace];
        if self.family==ParentFamily::BenzamideParent || bonds.is_empty() && (n==2 || n==1) {
            let mut retained=decision("P-66.1.1.1","applied the retained functional parent prescribed for this actual mapped amide topology");
            retained.source_section=if n==1 {"P-66.1.1.1.2.2"}else{"P-66.1.1.1.2.1"}.into();
            decisions.push(retained);
        }
        Ok(NamingResult {name,language:NamingLanguage::English,kind:NameKind::Preferred,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,warnings:vec![]})
    }

    fn prefixes(&self) -> Vec<Substituent> {
        self.substituents
            .iter()
            .filter_map(|s| {
                let word = match &s.structure {
                    SubstituentStructure::Acyl {plan} => plan.word().expect("validated mapped acyl child"),
                    SubstituentStructure::Alkoxycarbonyl {child,..}=>ester_prefix::alkoxycarbonyl_word(child).expect("validated complete ester prefix"),
                    SubstituentStructure::Carbamoyl {children,..}=>carbamoyl_prefix::word(children).expect("validated complete amide prefix"),
                    SubstituentStructure::Oxo {..} => "oxo".into(),
                    SubstituentStructure::PeroxyArm {proximal_z,..}=>if *proximal_z==8{"sulfanyloxy".into()}else{"hydroxysulfanyl".into()},
                    SubstituentStructure::PeroxyAcyl {elements:[d,p,t],..}=>super::p65_carbonic::peroxy_word(*d,*p,*t),
                    SubstituentStructure::ChalcogenCarboxy {double_z,single_z,..}=>super::p65_carbonic::localized_word(*double_z,*single_z),
                    SubstituentStructure::ChalcogenHydride {atomic_number,..}=>chalcogen_hydride(*atomic_number).into(),
                    SubstituentStructure::Chalcogenylidene {kind,..} => kind.prefix().into(),
                    SubstituentStructure::Hydroxyimino {..} => "hydroxyimino".into(),
                    SubstituentStructure::Nitro {..} => "nitro".into(),
                    SubstituentStructure::Nitroso {..} => "nitroso".into(),
                    SubstituentStructure::Cyano {..} => "cyano".into(),
                    SubstituentStructure::ChalcogenEther { atomic_number, child, .. } =>
                        chalcogen_residue::render(*atomic_number,child).expect("validated rooted chalcogen residue"),
                    SubstituentStructure::Halogen { atomic_number, .. } => {
                        halogen_word(*atomic_number).to_owned()
                    }
                    SubstituentStructure::HalogenChalcogen { halogen, ligands } => {
                        halogen_chalcogen_word(&self.graph, halogen, ligands)
                    }
                    SubstituentStructure::Silyl { .. } => "silyl".into(),
                    SubstituentStructure::Hydroxy { .. } => "hydroxy".into(),
                    SubstituentStructure::Amino { .. } => "amino".into(),
                    SubstituentStructure::SubstitutedAmino { children, .. } => Self::substituted_amino_word(children).expect("validated mapped subordinate N residues"),
                    SubstituentStructure::Carboxy { .. } => "carboxy".into(),
                    SubstituentStructure::Alkoxy { atoms, .. } => {
                        super::p63_chalcogen::name_p63_2_2_chalcogen_ether_substituent_group(
                            atoms.len(),
                            super::p63_chalcogen::P6322SubstituentChalcogen::Oxygen,
                        )
                        .expect("validated C1-C4 alkoxy residue")
                        .substituent_name
                    }
                    SubstituentStructure::CarbonRing {..} | SubstituentStructure::Phenyl {..} if self.numbering.iter().any(|n|n.atom==s.parent_atom) => residue_branch_word(s).expect("validated mapped ring child"),
                    SubstituentStructure::CarbonRing {..} => return None,
                    SubstituentStructure::Hydrocarbyl { .. } if self.numbering.iter().any(|n|n.atom==s.parent_atom) => residue_branch_word(s).expect("validated mapped carbon side group"),
                    SubstituentStructure::Hydrocarbyl { .. } | SubstituentStructure::Phenyl { .. } => return None,
                };
                // P-16.3.2/.6: multiply a chalcogen-modified group as a
                // whole when bare di/tri would instead change its ligands.
                let modified = matches!(&s.structure, SubstituentStructure::HalogenChalcogen { ligands, .. }
                    if ligands.iter().any(|id| self.graph.atoms.iter().find(|a| &a.id == id).unwrap().atomic_number != 8));
                // P-16.3.4(c): a simple dithio/diseleno/... unit instead
                // uses the basic multiplier with parentheses.
                let complex = modified && !word.starts_with("di") && !word.starts_with("tri") && self.substituents.iter().filter(|other| match &other.structure {
                    SubstituentStructure::HalogenChalcogen { halogen, ligands } => halogen_chalcogen_word(&self.graph, halogen, ligands) == word,
                    _ => false,
                }).count() > 1;
                Some(Substituent {
                    locant: self.locant(&s.parent_atom),
                    base_name: word.clone(),
                    alphabet_key: word.clone(),
                    complex: complex || residue_branch_complex(s) || (matches!(&s.structure, SubstituentStructure::ChalcogenEther { .. }) && !matches!(word.as_str(),"methoxy"|"ethoxy"|"propoxy"|"butoxy"|"phenoxy"|"tert-butoxy")),
                })
            })
            .collect()
    }

    // P-14.4: tied candidates are interchangeable only if every numbered atom
    // has the same element, H count and attached group roles. No isotope/stereo
    // is admitted to this domain, so a tied pattern proves its reversal symmetry.
    fn equivalent_pattern(&self) -> Vec<(u8, Vec<String>)> {
        self.numbering
            .iter()
            .map(|entry| {
                let atom = self
                    .graph
                    .atoms
                    .iter()
                    .find(|a| a.id == entry.atom)
                    .unwrap();
                let mut roles = self
                    .groups
                    .iter()
                    .filter(|g| g.parent_atom == entry.atom)
                    .map(|g| format!("{:?}", g.role))
                    .collect::<Vec<_>>();
                roles.extend(
                    self.substituents
                        .iter()
                        .filter(|s| s.parent_atom == entry.atom)
                        .map(|s| match &s.structure {
                            SubstituentStructure::Acyl {plan} => plan.word().expect("validated acyl child"),
                            SubstituentStructure::Alkoxycarbonyl {child,..}=>ester_prefix::alkoxycarbonyl_word(child).expect("validated complete ester prefix"),
                            SubstituentStructure::Carbamoyl {children,..}=>carbamoyl_prefix::word(children).expect("validated complete amide prefix"),
                            SubstituentStructure::Oxo {..} => "oxo".into(),
                            SubstituentStructure::PeroxyArm {proximal_z,..}=>if *proximal_z==8{"sulfanyloxy".into()}else{"hydroxysulfanyl".into()},
                    SubstituentStructure::PeroxyAcyl {elements:[d,p,t],..}=>super::p65_carbonic::peroxy_word(*d,*p,*t),
                    SubstituentStructure::ChalcogenCarboxy {double_z,single_z,..}=>super::p65_carbonic::localized_word(*double_z,*single_z),
                    SubstituentStructure::ChalcogenHydride {atomic_number,..}=>chalcogen_hydride(*atomic_number).into(),
                    SubstituentStructure::Chalcogenylidene {kind,..} => kind.prefix().into(),
                            SubstituentStructure::Hydroxyimino {..} => "hydroxyimino".into(),
                            SubstituentStructure::Nitro {..} => "nitro".into(),
                    SubstituentStructure::Nitroso {..} => "nitroso".into(),
                    SubstituentStructure::Cyano {..} => "cyano".into(),
                            SubstituentStructure::ChalcogenEther { atomic_number, child, .. } =>
                                chalcogen_residue::render(*atomic_number,child).expect("validated rooted chalcogen residue"),
                            SubstituentStructure::Halogen { atomic_number, .. } => {
                                format!("element-{atomic_number}")
                            }
                            SubstituentStructure::HalogenChalcogen { halogen, ligands } => {
                                halogen_chalcogen_word(&self.graph, halogen, ligands)
                            }
                            SubstituentStructure::Silyl { .. } => "silyl".into(),
                            SubstituentStructure::Hydroxy { .. } => "hydroxy".into(),
                            SubstituentStructure::Amino { .. } => "amino".into(),
                            SubstituentStructure::SubstitutedAmino { children, .. } => Self::substituted_amino_word(children).expect("validated mapped subordinate N residues"),
                            SubstituentStructure::Carboxy { .. } => "carboxy".into(),
                            SubstituentStructure::Alkoxy { atoms, .. } => {
                                format!("alkoxy-{}", atoms.len())
                            }
                            SubstituentStructure::CarbonRing {..} => residue_branch_word(s).expect("validated mapped ring child"),
                            SubstituentStructure::Phenyl { .. } => "phenyl".into(),
                            SubstituentStructure::Hydrocarbyl { atoms, .. } => {
                                format!("alkyl-{}", atoms.len())
                            }
                        }),
                );
                roles.sort();
                (atom.implicit_hydrogens, roles)
            })
            .collect()
    }

    /// P-62.2.1/.3/P-63.1.2/P-65.1.1/P-65.6.3.2.1: render only after atom-role and numbering selection.
    // P-103.1.1: common amino-diacid retained competition is a real
    // candidate obligation, not proof that generic construction is a PIN.
    pub(crate) fn requires_general_amino_parent_result(&self)->bool {
        let diacid=self.family==ParentFamily::SaturatedCarbonChain && matches!(self.numbering.len(),4|5)
            && self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAcid).count()==2
            && self.groups.iter().any(|g|g.role==GroupRole::AminoPrefix);
        // P-103.1.1.1, Table10.4: known branched common alpha-amino
        // parents add retained/configuration competition to the new tree domain.
        let mono=self.family==ParentFamily::SaturatedCarbonChain && matches!(self.numbering.len(),4|5)
            && self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAcid).count()==1
            && self.groups.iter().any(|g|g.role==GroupRole::AminoPrefix&&self.locant(&g.parent_atom)==2)
            && self.substituents.len()==2 && self.substituents.iter().any(|s|
                matches!(&s.structure,SubstituentStructure::Hydrocarbyl {atoms,parent_multiple_bonds,branches,..} if atoms.len()==1&&parent_multiple_bonds.is_empty()&&branches.is_empty())
                && (self.locant(&s.parent_atom)==3 || self.numbering.len()==5&&self.locant(&s.parent_atom)==4));
        diacid || mono || (amido_prefix::amino_parent_without_selected_pin(self)&&!amido_prefix::explicit_free_amino_pin(self)) || !self.preferred_issues.is_empty()
            || self.substituents.iter().any(|s|substituent_preferred_issue(s).is_some())
    }
    // P-12/P-44/P-100/P-103: own the actual preferred-parent status
    // once; recursive acyl consumers must not recreate it from a bool.
    pub(crate) fn preferred_issue(&self)->Option<NamingFailure> {
        self.selection_issue(amido_prefix::amino_parent_without_selected_pin(self))
    }
    fn selection_issue(&self,edition_pending:bool)->Option<NamingFailure> {
        let edition_scope=edition_pending.then(||
            super::general::preferred_name_domain_issue(super::general::PreferredNameDomain::NaturalProductWithoutSelectedPin)).flatten();
        if let Some(issue)=self.preferred_parent_issue().or(edition_scope){return Some(issue);}
        if self.requires_general_amino_parent_result() {
            return Some(NamingFailure::Unresolved {
                message:"common amino-acid retained/systematic preferred comparison is unfinished; general construction remains available".into(),
                rule_area:"P-65.1.2/P-103.1.1 common amino parents".into(),causes:vec![]});
        }
        None
    }
    /// Each repeated parent has its own numbering and actual attachment.
    pub fn repeated_alcohol_arms(&self) -> Option<impl Iterator<Item=(&[String],usize)> + '_> {
        self.repeated_alcohol.as_ref().map(|r|r.arm_maps())
    }
    pub fn render(&self) -> Result<NamingResult, NamingFailure> {
        if let Some(r)=&self.repeated_alcohol {return r.render(self);}
        let explicit=amido_prefix::explicit_free_amino_pin(self);
        if let Some(issue)=self.selection_issue(!explicit&&amido_prefix::amino_parent_without_selected_pin(self)){return Err(issue);}
        let mut named=self.render_with_n_substituents(&[])?;
        // P-59.2.3.1 and P-59.2.4: use the selected parent's edge
        // locants, never the substring "en" in a name or its children.
        if !self.parent_multiple_bonds().is_empty() {
            if self.groups.iter().any(|g|g.role.is_principal()) {
                named.decisions.push(decision("P-59.2.3","ranked principal suffix positions before numbered parent multiple bonds"));
            }
            if !self.substituents.is_empty() {
                named.decisions.push(decision("P-59.2.4","ranked numbered parent multiple bonds before detachable prefixes"));
            }
        }
        if self.family==ParentFamily::SaturatedCarbonChain && self.substituents.len()>1
            && self.substituents.iter().all(|s|matches!(s.structure,SubstituentStructure::Halogen {..})) {
            named.decisions.push(decision("P-59.2.5","ranked the combined halo locants before prefix citation order"));
        }
        if self.family==ParentFamily::SaturatedCarbonRing && !self.substituents.is_empty() {
            named.decisions.push(decision("P-59.2.4","the saturated ring has no ene or yne locants ahead of its detachable prefixes"));
            named.decisions.push(decision("P-59.2.5","compared all ring prefix positions together before individual citation order"));
        }
        // P-68.3.1.1.1.5: the shared N-O occurrence is expressed as
        // hydroxyamino/alkoxyamino beneath the actual senior suffix.
        if self.substituents.iter().any(|s|has_aminooxy_prefix(s)||matches!(&s.structure,SubstituentStructure::SubstitutedAmino {children,..} if children.iter().any(|c|matches!(c.structure,SubstituentStructure::Hydroxy {..}|SubstituentStructure::ChalcogenEther {atomic_number:8,..})))) {
            named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-68.3.1.1.1.mapped".into(),source_section:"P-68.3.1.1.1.5".into(),summary:"retained the actual N-O or O-N amino/amido prefix and complete children below the senior characteristic group".into()});
        }
        if self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::SubstitutedAmino {children,..} if children.iter().any(is_o_acyl_child))) {
            named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-68.3.1.1.1.2.mapped-prefix".into(),source_section:"P-68.3.1.1.1.2/.5".into(),summary:"retained a real oxygen-carried acyl on N below the senior suffix, distinct from N-carbon-acyl and ordinary O-organyl".into()});
        }
        if self.groups.iter().any(|g|g.role==GroupRole::OxoPrefix&&matches!(&g.occurrence,FunctionalOccurrence::Carbonyl {carbon,oxygen} if chalcogen_residue::aminooxy_carbonyl_site(&self.graph,carbon,oxygen))) {
            named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-64.5.2.mapped-aminooxy".into(),source_section:"P-64.3/P-64.5.2.2/P-68.3.1.1.1.2/.5".into(),summary:"preserved the original O-bound carbonyl as an oxo pseudoketone prefix with its complete aminooxy group below the senior suffix".into()});
        }
        if self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::SubstitutedAmino {children,..} if children.iter().any(|c|matches!(c.structure,SubstituentStructure::Acyl {..})))) {
            // P-66.1.1.4.5.1: expose the actual special operation in
            // the public trace as well as in the structural word builder.
            let oxamoyl=self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::SubstitutedAmino {children,..} if children.iter().any(|c|matches!(&c.structure,SubstituentStructure::Acyl {plan} if matches!(carbamoyl_prefix::oxamic_parts(plan.acid_reference_parent()),Some((_,None)))))));
            named.decisions.push(crate::RuleDecision {rule_id:if oxamoyl {"en.iupac2013.p-66.1.1.4.5.1.mapped"}else{"en.iupac2013.p-66.1.1.4.3.mapped"}.into(),source_section:if oxamoyl {"P-66.1.1.4.5.1"}else{"P-66.1.1.4.3"}.into(),summary:if oxamoyl {"used the actual oxamoylamino operation below the senior suffix, retaining independent children on both original amide nitrogens"}else{"used the mapped amido operation below the original senior characteristic group, retaining the complete N-acyl and other N children"}.into()});
        }
        Ok(named)
    }
    // P-15.3.2.1/P-14.3.4: a real junction is additional substitution
    // even though its H-capped private reference has no such prefix.
    pub(crate) fn render_multiplicative_acid_parent(&self)->Result<NamingResult,NamingFailure> {
        let mut named=self.render()?;
        if self.family==ParentFamily::SaturatedCarbonRing&&terminal_suffix_parent::external_role(self)==Some(GroupRole::PrincipalAcid) {
            let prefix=self.suffix_operation_prefixes(false)?;
            let word=terminal_suffix_parent::word_with_substitution(self,"carboxylic acid",true)?;
            named.name=format!("{prefix}{word}");
        }
        Ok(named)
    }
    // P-65.1.2/P-103.1.1.3: verified general construction is independent
    // of whether the retained-parent preferred comparison is implemented.
    pub(crate) fn render_general_amino_parent(&self)->Result<NamingResult,NamingFailure> {
        let mut result=self.render_with_n_substituents(&[])?;
        if self.requires_general_amino_parent_result() {result.kind=NameKind::Systematic;}
        for issue in &self.preferred_issues {
            result.warnings.push(format!("complete-graph preferred-parent status: {issue:?}"));
        }
        for issue in self.substituents.iter().filter_map(substituent_preferred_issue) {
            result.warnings.push(format!("subordinate preferred-parent choice remains unresolved: {issue:?}"));
        }
        if !self.preferred_issues.is_empty() {
            result.decisions.push(RuleDecision {
                rule_id:"en.iupac2013.p100-p103.complete-acid-arms".into(),
                source_section:"P-100/P-103/P-44".into(),
                summary:"preserved retained amino-parent obligations from every actual N-linked acid arm, independently of the selected carbon parent".into(),
            });
        }
        if amido_prefix::amino_parent_without_selected_pin(self) {
            result.warnings.push("P-100/P-103: the frozen edition has not selected an overall PIN for this retained amino-acid parent domain; the complete General construction is verified".into());
            result.decisions.push(RuleDecision {rule_id:"en.iupac2013.p-100".into(),source_section:"P-100/P-103.1.1/P-103.2.3/P-103.2.6".into(),summary:"retained the complete permitted General construction while distinguishing unassigned edition PIN scope from an unimplemented selection rule".into()});
        }
        Ok(result)
    }

    // P-62.2.2/P-14.5/P-16.6.2: bind N-child prefixes before realization,
    // alongside carbon locants, rather than editing an already completed name.
    fn render_with_n_substituents(
        &self,
        n_substituents: &[SubstituentAttachment],
    ) -> Result<NamingResult, NamingFailure> {
        self.render_with_n_context(n_substituents, None, None)
    }

    // P-14.3.4.5/.6/P-62.2.2/P-73.1.2.1: the private NH2 reference
    // does not encode the original N-child count or cation's extra H capacity.
    pub(super) fn render_with_n_context(
        &self,
        n_substituents: &[SubstituentAttachment],
        ionic_nitrogens: Option<&[String]>,
        n_locants: Option<&std::collections::BTreeMap<String,Locant>>,
    ) -> Result<NamingResult, NamingFailure> {
        if let ParentFamily::MononuclearHydride { atomic_number } = self.family {
            return self.render_mononuclear(atomic_number);
        }
        if let ParentFamily::HomogeneousHydride { atomic_number } = self.family {
            return self.render_homogeneous_halide(atomic_number);
        }
        let principal = self.groups.iter().find(|g| g.role.is_principal());
        let principal_role = principal.map(|g| g.role);
        if let Some(retained)=amido_prefix::small_amino_parent(self)? {return Ok(retained);}
        if let Some(retained)=carbamoyl_prefix::oxamic_parent(self)? {return Ok(retained);}
        // P-22.1.3/P-53: these real retained hydrocarbon parents have
        // narrower substitution policies than benzene. Match full structure.
        if principal.is_none()&&self.family==ParentFamily::BenzeneParent {
            if let Some(parent)=super::retained_hydrocarbons::retained_hydrocarbon_name(&self.graph).map_err(|message|NamingFailure::InvalidInput {message})?.filter(|p|p.preferred()) {
                return Ok(NamingResult {name:parent.name().into(),language:NamingLanguage::English,kind:NameKind::Retained,
                    rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions:vec![decision("P-22.1.3","selected an unsubstituted retained PIN parent by its complete real molecular graph")],warnings:vec![]});
            }
        }
        let mut principal_n_h = false;
        // P-14.3.4.5/P-66.1.1.3: amide N-H is also substitutable;
        // complete carbon substitution alone cannot prove omitted locants.
        principal_n_h |= self.groups.iter().any(|g|g.role==GroupRole::PrincipalAmide
            && matches!(&g.occurrence,FunctionalOccurrence::PrimaryCarboxamide {nitrogen,..}
                if self.graph.atoms.iter().any(|a|&a.id==nitrogen&&a.implicit_hydrogens>0)));
        for g in self.groups.iter().filter(|g| g.role == GroupRole::PrincipalAmine) {
            if let FunctionalOccurrence::Amino { nitrogen, .. } = &g.occurrence {
                let atom = self.graph.atoms.iter().find(|a| &a.id == nitrogen)
                    .ok_or_else(|| unsupported("mapped principal nitrogen is absent"))?;
                let capacity = usize::from(atom.implicit_hydrogens)
                    + usize::from(ionic_nitrogens.is_some_and(|sites| sites.contains(nitrogen)));
                let children = n_substituents.iter().filter(|s| &s.parent_atom == nitrogen).count();
                principal_n_h |= capacity.checked_sub(children)
                    .ok_or_else(|| unsupported("N attachments exceed mapped hydrogen capacity"))? > 0;
            }
        }
        let mut result = if terminal_suffix_parent::external_role(self).is_some_and(|r|r!=GroupRole::PrincipalAldehyde) {
            terminal_suffix_parent::render(self)?
        } else {match self.family {
            // P-22/P-65.6.3.5: the cyclic owner consumes the actual
            // graph and map rather than a carbon-chain string fallback.
            ParentFamily::SaturatedChalcogenRing {..}|ParentFamily::SaturatedNitrogenRing|ParentFamily::MancudeDioneRing {..} => return super::ester_owner::plan_pseudoketone(&self.graph)?
                .ok_or_else(||unsupported("cyclic parent requires its mapped pseudoketone owner"))?.render(NameKind::Preferred),
            ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing if principal.is_none()=>NamingResult {
                name:self.carbon_parent_hydride_word()?,
                language:NamingLanguage::English,kind:NameKind::Preferred,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions:vec![decision("P-52.2.8","selected the actual same-class carbon ring before any pendant chain, independent of chain length"),decision("P-22.1","retained physical ring connectivity and numbered its complete mapped children")],warnings:vec![]},
            ParentFamily::SaturatedCarbonChain if principal.is_none() => NamingResult {
                name: self.carbon_parent_hydride_word()?,
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![decision(
                    if self.numbering.len() == 1 {
                        "P-21.1.1"
                    } else {
                        "P-21.2.1"
                    },
                    "constructed the validated saturated carbon parent hydride",
                )],
                warnings: vec![],
            },
            ParentFamily::SaturatedCarbonChain | ParentFamily::UnsaturatedCarbonChain | ParentFamily::BenzeneParent | ParentFamily::SaturatedCarbonRing
                if principal_role == Some(GroupRole::PrincipalAmine) =>
            {
                // P-62.2.1.2: use the suffix on the selected carbon parent.
                let n = self.numbering.len();
                let locant = self.locant(&principal.unwrap().parent_atom);
                let mut sites = self
                    .groups
                    .iter()
                    .filter(|g| g.role == GroupRole::PrincipalAmine)
                    .map(|g| self.locant(&g.parent_atom))
                    .collect::<Vec<_>>();
                sites.sort_unstable();
                // P-62.2.4.1.2: every eligible NH2 is a suffix occurrence;
                // preserve repeated locants and elide multiplier terminal a.
                let name = if sites.len() > 1 {
                    let parent = if self.family == ParentFamily::BenzeneParent {
                        "benzene".into()
                    } else if self.family==ParentFamily::UnsaturatedCarbonChain {
                        // P-31/P-62.2.4.1.2: counted amine suffixes do not
                        // remove the selected parent's actual ene/yne bonds.
                        let bonds=self.parent_multiple_bonds();
                        let doubles=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
                        let triples=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
                        super::advanced::unsaturation_ending(&carbon_root(n)?,&doubles,&triples).map_err(|message|NamingFailure::Internal {message})?
                    } else {format!("{}{}ane",if self.family==ParentFamily::SaturatedCarbonRing {"cyclo"}else{""},carbon_root(n)?)};
                    let locants=sites.iter().map(usize::to_string).collect::<Vec<_>>().join(",");
                    if ionic_nitrogens.is_some() {
                        // P-73.1.2.1/P-16.3.5(c): aminium is a cumulative
                        // characteristic suffix; its own multiplicity is bis/tris.
                        let term=super::fundamentals::complex_numerical_term(sites.len())
                            .map_err(|_|unsupported("polyaminium suffix multiplicity"))?;
                        format!("{parent}-{locants}-{term}(aminium)")
                    } else {
                        // P-62.2.4.1.2: neutral polyamine retains the basic
                        // series and its parent locants, including mononuclear1.
                        let term=super::fundamentals::basic_numerical_term(sites.len())
                            .map_err(|_|unsupported("polyamine suffix multiplicity"))?;
                        format!("{parent}-{locants}-{}amine",term.trim_end_matches('a'))
                    }
                } else if self.family==ParentFamily::UnsaturatedCarbonChain {
                    // P-31/P-62.2.1.2/P-14.3.4.2(b),.4: dinuclear
                    // unsubstituted parent has one suffix position; locanted
                    // modifiers retain the suffix locant during realization.
                    let bonds=self.parent_multiple_bonds();
                    if n==2 {format!("eth{}amine",if bonds[0].1==BondKind::Double {"en"}else{"yn"})}
                    else {
                        let doubles=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
                        let triples=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
                        let parent=super::advanced::unsaturation_ending(&carbon_root(n)?,&doubles,&triples).map_err(|message|NamingFailure::Internal {message})?;
                        format!("{}-{locant}-amine",parent.strip_suffix('e').unwrap())
                    }
                } else if self.family==ParentFamily::SaturatedCarbonRing {
                    if self.substituents.is_empty() {format!("cyclo{}anamine",carbon_root(n)?)}else{format!("cyclo{}an-{locant}-amine",carbon_root(n)?)}
                } else if n <= 2 {
                    format!("{}anamine", carbon_root(n)?)
                } else {
                    format!("{}an-{locant}-amine", carbon_root(n)?)
                };
                NamingResult {
                    name,
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: vec![decision(
                        if sites.len() > 1 {
                            "P-62.2.4"
                        } else {
                            "P-62.2.1"
                        },
                        "expressed all mapped principal NH2 occurrences by the amine suffix on the carbon parent",
                    )],
                    warnings: vec![],
                }
            }
            ParentFamily::SaturatedCarbonChain | ParentFamily::UnsaturatedCarbonChain
                if self.aldehyde_suffix_operation()==Some(AldehydeSuffixOperation::External)=>ring_aldehyde_parent::render(self)?,
            ParentFamily::SaturatedCarbonChain | ParentFamily::UnsaturatedCarbonChain
                if matches!(principal_role,Some(GroupRole::PrincipalKetone|GroupRole::PrincipalAldehyde)) => {
                // P-64.2.2.1/P-66.6.1/P-31: actual suffix sites and
                // parent bonds survive selection until the common realizer.
                let mut sites=self.groups.iter().filter(|g|Some(g.role)==principal_role)
                    .map(|g|self.locant(&g.parent_atom)).collect::<Vec<_>>();
                sites.sort_unstable();
                let multiple=self.parent_multiple_bonds();
                let doubles=multiple.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
                let triples=multiple.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
                let mut named=render_functional_result(if principal_role==Some(GroupRole::PrincipalKetone) {OxygenFunctionClass::Ketone}else{OxygenFunctionClass::Aldehyde},self.numbering.len(),&sites,&doubles,&triples)?;
                let pseudo=self.groups.iter().filter(|g|g.role==GroupRole::PrincipalKetone
                    && matches!(&g.occurrence,FunctionalOccurrence::Carbonyl {carbon,oxygen} if chalcogen_residue::aminooxy_ketone(&self.graph,carbon,oxygen))).count();
                if pseudo>0 {
                    // P-14.3.4/P-68.3.1.1.1.2 (V3 p.746): methanone
                    // has a single carbon position for suffix and prefixes.
                    if self.numbering.len()==1 {named.name="methanone".into();}
                    if pseudo==sites.len() {named.decisions.retain(|d|!d.source_section.starts_with("P-64.2")&&d.source_section!="P-64.1.1");}
                    named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-64.3.2".into(),source_section:"P-64.3.2".into(),summary:"numbered the actual acyclic pseudoketone carbonyls with every other suffix carbonyl".into()});
                    named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-65.6.3.4.1".into(),source_section:"P-65.6.3.4.1".into(),summary:"retained the complete O-bound amino group with its N substituents at the suffix carbon".into()});
                }
                if principal_role==Some(GroupRole::PrincipalAldehyde) {
                    // P-66.6.1.1.1/.2.1: this branch really used either
                    // incorporated chain al/dial or its retained C1/C2 parent.
                    // Preserve leaf specificity when replacing the old route.
                    let section=if self.family==ParentFamily::SaturatedCarbonChain && self.numbering.len()<=2 && sites.len()==1 {"P-66.6.1.2.1"}else{"P-66.6.1.1.1"};
                    for d in named.decisions.iter_mut().filter(|d|d.source_section=="P-66.6.1") {
                        d.source_section=section.into();
                        d.summary=if section=="P-66.6.1.2.1" {"used the retained formaldehyde/acetaldehyde functional parent"}else{"incorporated the actual one or two terminal aldehyde carbons and realized al/dial on the selected parent"}.into();
                    }
                }
                // P-66.6.1.2.1: the retained category and PIN property coexist.
                named
            }
            // P-65.1.2.1/P-31.1.1: incorporated acid endpoints keep
            // every actual parent multiple bond until suffix realization.
            ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain|ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing
                if principal_role==Some(GroupRole::PrincipalAlcohol) => hydroxy_parent::render(self)?,
            ParentFamily::UnsaturatedCarbonChain if matches!(principal_role,Some(GroupRole::PrincipalAcid|GroupRole::PrincipalEster)) => {
                let mut sites=self.groups.iter().filter(|g|Some(g.role)==principal_role)
                    .map(|g|self.locant(&g.parent_atom)).collect::<Vec<_>>();sites.sort_unstable();
                let multiple=self.parent_multiple_bonds();
                let doubles=multiple.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
                let triples=multiple.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
                render_functional_result(OxygenFunctionClass::CarboxylicAcid,self.numbering.len(),&sites,&doubles,&triples)?
            }
            ParentFamily::UnsaturatedCarbonChain => {
                // P-66.5.1.1.1/P-31.1.1: suffix1 fixes the direction before
                // multiple bonds; keep the final e before consonantal nitrile.
                if principal_role==Some(GroupRole::PrincipalAmide) {self.render_amide_parent()?}
                else {if principal_role!=Some(GroupRole::PrincipalNitrile) {
                    return Err(unsupported("unsaturated mapped suffix family is not yet joined"));
                }
                self.render_nitrile_parent()?}
            }
            ParentFamily::SaturatedCarbonChain => {
                if principal_role==Some(GroupRole::PrincipalAmide) {self.render_amide_parent()?}
                else if principal_role == Some(GroupRole::PrincipalNitrile) {
                    self.render_nitrile_parent()?
                } else {
                // P-65.1.2.1/.2.1: every actual suffix occurrence participates.
                let acids=self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAcid).collect::<Vec<_>>();
                if acids.len()>1 {
                    let mut locants=acids.iter().map(|g|self.locant(&g.parent_atom)).collect::<Vec<_>>();locants.sort_unstable();
                    let external=acids.iter().all(|g|matches!(&g.occurrence,FunctionalOccurrence::Carboxyl {carbon,..} if !self.numbering.iter().any(|n|&n.atom==carbon)));
                    if external {
                        // P-14.3.4.2(a): a single parent atom has no variable locant.
                        let positions=if self.numbering.len()==1 {String::new()}else{format!("-{}-",locants.iter().map(usize::to_string).collect::<Vec<_>>().join(","))};
                        NamingResult {name:format!("{}ane{}{}carboxylic acid",carbon_root(self.numbering.len())?,positions,super::fundamentals::basic_numerical_term(locants.len()).map_err(|e|unsupported(&e))?),
                            language:NamingLanguage::English,kind:NameKind::Preferred,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                            decisions:vec![decision("P-65.1.2.2","P-65.1.2.2.1: expressed all actual external carboxyl groups by a counted and locanted suffix")],warnings:vec![]}
                    } else {
                        render_functional_result(OxygenFunctionClass::CarboxylicAcid,self.numbering.len(),&locants,&[],&[])?
                    }
                } else {
                let class = if principal_role == Some(GroupRole::PrincipalAlcohol) {
                    OxygenFunctionClass::Alcohol
                } else {
                    OxygenFunctionClass::CarboxylicAcid
                };
                render_functional_result(
                    class,
                    self.numbering.len(),
                    &[self.locant(&principal.unwrap().parent_atom)],
                    &[],
                    &[],
                )?
                }
                }
            }
            ParentFamily::MononuclearHydride { .. } | ParentFamily::HomogeneousHydride { .. } => {
                unreachable!("handled before carbon-parent rendering")
            }
            // P-64.2.2.1: actual saturated cyclic ketones retain their parent.
            ParentFamily::SaturatedCarbonRing if principal_role==Some(GroupRole::PrincipalKetone)=> {
                let mut sites=self.groups.iter().filter(|a|a.role==GroupRole::PrincipalKetone).map(|a|self.locant(&a.parent_atom)).collect::<Vec<_>>();sites.sort_unstable();
                let count=sites.len();let multiplier=if count==1 {"one".into()}else{format!("{}one",super::functional::counted_functional_suffix(count)?)};
                let name=if count==1&&self.substituents.is_empty(){format!("cyclo{}anone",carbon_root(self.numbering.len())?)}else{
                    format!("cyclo{}{}-{}-{multiplier}",carbon_root(self.numbering.len())?,if count==1 {"an"}else{"ane"},sites.iter().map(usize::to_string).collect::<Vec<_>>().join(","))};
                NamingResult {name,language:NamingLanguage::English,kind:NameKind::Preferred,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions:vec![decision("P-64.2.2.1","realized the selected physical carbon ring and actual ketone suffix atoms")],warnings:vec![]}
            },
            ParentFamily::BenzeneParent | ParentFamily::SaturatedCarbonRing
                if principal_role==Some(GroupRole::PrincipalAldehyde) => ring_aldehyde_parent::render(self)?,
            ParentFamily::BenzeneParent | ParentFamily::SaturatedCarbonRing | ParentFamily::UnsaturatedCarbonRing => {
                return Err(unsupported(
                    "benzene parent suffix family is not represented",
                ));
            }
            ParentFamily::AnilineParent => NamingResult {
                name: "aniline".into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![decision(
                    "P-62.2.1",
                    "used the retained aniline functional parent on its actual C6 ring and amino site",
                )],
                warnings: vec![],
            },
            ParentFamily::PhenolParent => NamingResult {
                name: "phenol".into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![decision("P-63.1.1",
                    "used the retained phenol parent on its actual OH-anchored six-carbon cycle")],
                warnings: vec![],
            },
            ParentFamily::BenzamideParent => self.render_amide_parent()?,
            ParentFamily::BenzoicParent => NamingResult {
                name: "benzoic acid".into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![],
                warnings: vec![],
            },
        }};
        if principal_role == Some(GroupRole::PrincipalEster) {
            // P-65.6.3.2.1: acid-derived anion follows the O-bound organyl name.
            // P-65.6.3.3.1/P-72.2.2.2.1: apply the anion ending to
            // the selected actual acid parent, keeping its retained/ene/yne stem.
            if let FunctionalOccurrence::ChalcogenEster {oxo,chalcogen,..}=&principal.unwrap().occurrence {
                // P-65.6.3.3.7.1/P-65.1.5.2: actual replacement atoms
                // require a systematic acid root, including C1/C2 and benzene.
                let z=|id:&String|self.graph.atoms.iter().find(|a|&a.id==id).unwrap().atomic_number;
                let suffix=super::chalcogen_acid::anion_suffix(z(oxo),z(chalcogen));
                result.name=match self.family {
                    ParentFamily::BenzoicParent=>format!("benzenecarbo{}",suffix.trim_start_matches('(').trim_end_matches(')')),
                    ParentFamily::SaturatedCarbonChain=>format!("{}ane{suffix}",carbon_root(self.numbering.len())?),
                    ParentFamily::UnsaturatedCarbonChain=>format!("{}e{suffix}",result.name.strip_suffix("oic acid").ok_or_else(||unsupported("functional ester unsaturated acid stem"))?),
                    _=>return Err(unsupported("functional ester parent family requires its owning replacement rule")),
                };
                let mut trace=decision("P-65.6.3.3.7","P-65.6.3.3.7.1: retained the actual double chalcogen and organyl carrier on the systematic acid parent");
                trace.source_section="P-65.6.3.3.7.1".into();result.decisions.push(trace);
            } else {
                let stem=result.name.strip_suffix("ic acid").ok_or_else(||unsupported("selected ester acid parent has no mapped carboxylate suffix"))?;
                result.name=format!("{stem}ate");
            }
        }
        if self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::Hydrocarbyl{atoms,..} if atoms.len()>1)) {
            result.decisions.push(decision("P-46.0","used the rooted substituent chain and its free-valence position independently of the functional parent numbering"));
        }
        if self.substituents.iter().chain(n_substituents).any(|s|contains_prefix(s,|v|matches!(v,SubstituentStructure::CarbonRing{parent_multiple_bonds,..} if !parent_multiple_bonds.is_empty()))) {
            result.decisions.push(RuleDecision {rule_id:"en.iupac2013.p-32.1.2".into(),source_section:"P-32.1.2".into(),summary:"fixed the cyclic free valence at 1 before comparing double-bond and detachable prefix positions in both directions".into()});
        }
        // P-32.1.1: the actual child bond map is retained through final realization.
        if self.substituents.iter().chain(n_substituents).any(has_unsaturated_child) {
            result.decisions.push(RuleDecision {rule_id:"en.iupac2013.p32.1.1.mapped-child".into(),source_section:"P-32.1.1".into(),summary:"retained actual ene/yne child bonds and assigned free-valence locants before unsaturation and detachable prefixes".into()});
        }
        if self.substituents.iter().chain(n_substituents).any(has_branched_child) {
            result.decisions.push(RuleDecision {rule_id:"en.iupac2013.p46.1.2".into(),source_section:"P-46.1.2".into(),summary:"retained the selected root-containing principal carbon path and recursively mapped every off-path carbon component before realization".into()});
        }
        let prefixes = self.prefixes();
        let words=self.substituents.iter().filter(|b|residue_branch_complex(b)).map(residue_branch_word).collect::<Result<BTreeSet<_>,_>>()?;
        let simple_locanted=simple_locanted_residue_words(&self.substituents)?;
        let render_groups=|groups:&[super::alkane::PrefixGroup]|render_derived_residue_groups(groups,&words,&simple_locanted);

        let mut groups = group_substituents(&prefixes);
        // P-16.5.2.4: these typed N groups contain derived (not intrinsic
        // parent-hydride) enclosures; propagate that fact to realization.
        for s in &self.substituents {
            if let SubstituentStructure::ChalcogenEther {atomic_number,child,..}=&s.structure {
                let word=chalcogen_residue::render(*atomic_number,child)?;
                // The unmodified aminooxy prefix precedes later simple
                // groups at the sole methanone site without outer marks.
                if principal_role==Some(GroupRole::PrincipalKetone) && self.numbering.len()==1
                    && *atomic_number==8 && matches!(child.structure,SubstituentStructure::Amino {..}) {
                    if let Some(g)=groups.iter_mut().find(|g|g.base_name==word) {g.complex=false;}
                }
                // P-16.5.2.4: compound child parentheses require square
                // outer brackets for both a single group and bis/tris groups.
                if word.contains('(') {
                    if let Some(g)=groups.iter_mut().find(|g|g.base_name==word) {g.use_square_brackets=true;}
                }
            }
            if let SubstituentStructure::SubstitutedAmino { children, .. } = &s.structure {
                let word = Self::substituted_amino_word(children)?;
                if word.contains('(') {
                    if let Some(g) = groups.iter_mut().find(|g| g.base_name == word) {
                        g.use_square_brackets = true;
                    }
                }
            }
        }
        if !groups.is_empty() || !n_substituents.is_empty() {
            // P-14.3.4.6: in the retained acetic parent all skeletal
            // substitutable H sites are carbon2 (acid O-H excluded). This
            // property survives salt/ester functionalization of its OH.
            let acetic_single_position = self.family == ParentFamily::SaturatedCarbonChain
                && self.numbering.len() == 2
                && !principal.is_some_and(|g|matches!(g.occurrence,FunctionalOccurrence::ChalcogenEster {..}))
                && matches!(
                    principal_role,
                    Some(GroupRole::PrincipalAcid | GroupRole::PrincipalEster | GroupRole::PrincipalNitrile | GroupRole::PrincipalAldehyde)
                );
            // P-14.3.4.5/.6: omit unambiguous C1 locants, or locants for complete
            // uniform halogen substitution. Acid/alcohol O-H is not substitutable here.
            // P-14.3.4.3, originalPDF69: chloropropanedioic acid has
            // one carbon substitution position; no scalar acid guess is used.
            let polyacid_single_position=self.family==ParentFamily::SaturatedCarbonChain && self.numbering.len()==3
                && self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAcid).count()==2;
            let nitrile_single_position=self.family==ParentFamily::SaturatedCarbonChain && self.numbering.len()==3
                && self.groups.iter().filter(|g|g.role==GroupRole::PrincipalNitrile).count()==2;
            let omit = acetic_single_position || polyacid_single_position || nitrile_single_position
                ||principal.is_none()&&matches!(self.family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing)&&prefixes.len()==1
                || (self.family == ParentFamily::SaturatedCarbonChain
                    && ((self.numbering.len() == 1 && !principal_n_h)
                        || (principal.is_none()
                            && self.numbering.len() == 2
                            && prefixes.len() == 1)))
                || (groups.len() == 1
                    // P-14.3.3/.4.5: N locants remain essential, and N-H
                    // on a principal amino suffix is substitutable too.
                    // Carbon saturation alone cannot prove uniform replacement.
                    && n_substituents.is_empty()
                    && !principal_n_h
                    && self.numbering.iter().all(|n| {
                        self.graph
                            .atoms
                            .iter()
                            .find(|a| a.id == n.atom)
                            .unwrap()
                            .implicit_hydrogens
                            == 0
                    }));
            // P-14.3.3, PDF p.67 explicitly contrasts the general name
            // 2-chloroethanol with the PIN 2-chloroethan-1-ol. Essential
            // prefix locants require the alcohol suffix locant as well.
            if !groups.is_empty()
                && !omit
                && self.family == ParentFamily::SaturatedCarbonChain
                && self.numbering.len() == 2
                && principal_role == Some(GroupRole::PrincipalAlcohol)
                && self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAlcohol).count()==1
            {
                result.name = format!("ethan-{}-ol", self.locant(&principal.unwrap().parent_atom));
            }
            // P-14.3.3/P-62.2.1: essential prefix locants retain the C2
            // parent-unit suffix locant, as for the alcohol parent.
            if !groups.is_empty()
                && !omit
                && self.family == ParentFamily::SaturatedCarbonChain
                && self.numbering.len() == 2
                && principal_role == Some(GroupRole::PrincipalAmine)
                && self
                    .groups
                    .iter()
                    .filter(|g| g.role == GroupRole::PrincipalAmine)
                    .count()
                    == 1
            {
                result.name = format!(
                    "ethan-{}-amine",
                    self.locant(&principal.unwrap().parent_atom)
                );
            }
            // P-14.3.3/.4.4, PDF70: ethen/ethyn needs its suffix1
            // when a locanted carbon modifier makes that parent unit ambiguous.
            if self.family==ParentFamily::UnsaturatedCarbonChain && self.numbering.len()==2
                && principal_role==Some(GroupRole::PrincipalAmine) && !groups.is_empty() && !omit {
                result.name=format!("eth{}-1-amine",if self.parent_multiple_bonds()[0].1==BondKind::Double {"en"}else{"yn"});
            }
            let prefix = if !n_substituents.is_empty() {
                // P-14.5/P-16.3/P-62/P-66.1.1.3: C and N occurrences
                // of the same complete modifier share a typed multiplied
                // unit. Keep unique-position omissions only for separate C
                // units; never split strings to decide chemical grouping.
                let mut words=std::collections::BTreeMap::<(String,bool,bool),Vec<Locant>>::new();
                for child in n_substituents {words.entry(Self::n_child_word(child)?).or_default().push(match n_locants {
                    Some(map)=>map.get(&child.parent_atom).cloned().ok_or_else(||unsupported("suffix child has no mapped N locant"))?,
                    None=>Locant::ItalicElement("N".into()),
                });}
                let mut units=Vec::new();
                for g in &groups {
                    let key=(g.base_name.clone(),g.complex,simple_locanted.contains(&g.base_name));
                    if omit&&!words.contains_key(&key) {
                        let rendered=render_groups(std::slice::from_ref(g)).ok_or_else(||unsupported("prefix multiplicity exceeds the migrated renderer"))?;
                        units.push((g.base_name.clone(),rendered.split_once('-').ok_or_else(||unsupported("locanted C prefix lacks separator"))?.1.to_owned()));
                    }else {words.entry(key).or_default().extend(g.locants.iter().map(|n|Locant::Arabic(*n)));}
                }
                units.extend(Self::typed_prefix_units(words,false)?);
                units.sort_by(|a, b| {
                    super::preferred::compare_iupac_alphanumerical_names(&a.0, &b.0)
                });
                units
                    .into_iter()
                    .map(|(_, word)| word)
                    .collect::<Vec<_>>()
                    .join("-")
            } else if omit {
                // P-16.5.1.3.2: omitted locants do not erase the
                // boundary between independent simple substituent groups.
                render_unlocanted_residue_groups(&groups, &words, &simple_locanted,
                    acetic_single_position || polyacid_single_position || nitrile_single_position
                        || self.numbering.len()==1 && !principal_n_h)
                    .ok_or_else(||unsupported("unlocanted prefix multiplicity outside migrated renderer"))?
            } else {
                render_groups(&groups).ok_or_else(|| {
                    unsupported("prefix multiplicity exceeds the migrated renderer")
                })?
            };
            result.name = format!("{prefix}{}", result.name);
        }
        if principal_role == Some(GroupRole::PrincipalEster) {
            // P-65.6.3.2.1/.3.1: bind this organyl to the original
            // ester O-C pair, never the first carbon child of the acid parent.
            let (oxygen,organyl)=match &principal.unwrap().occurrence {
                FunctionalOccurrence::Ester {oxygen,organyl,..}=>(oxygen,organyl),
                FunctionalOccurrence::ChalcogenEster {chalcogen,organyl,..}=>(chalcogen,organyl),
                _=>return Err(unsupported("ester suffix lacks its actual carrier-bound organyl occurrence")),
            };
            let child=self.substituents.iter().find(|s|&s.parent_atom==oxygen&&&s.attachment_atom==organyl)
                .ok_or_else(||unsupported("mapped ester organyl attachment is missing"))?;
            // P-65.6.3.3.1: organyl includes actual alkyl and aryl
            // groups; the shared rooted cyclic variants each have one bond.
            if !matches!(child.structure,SubstituentStructure::Hydrocarbyl {order:FreeValenceOrderV1::Single,..}|SubstituentStructure::Phenyl {..}|SubstituentStructure::CarbonRing {..}) {return Err(unsupported("ester functional-class organyl requires one actual single attachment"));}
            let word=residue_branch_word(child)?;
            let organyl=if matches!(principal.unwrap().occurrence,FunctionalOccurrence::ChalcogenEster {..}) {
                // P-65.6.3.3.7.1/P-16: element locants describe the actual
                // carrier attachment; derived child enclosures remain typed.
                let symbol=match self.graph.atoms.iter().find(|a|&a.id==oxygen).unwrap().atomic_number {8=>"O",16=>"S",34=>"Se",52=>"Te",_=>unreachable!()};
                let word=if residue_branch_complex(child) {enclose_derived_residue(&word)}else{word};
                format!("{symbol}-{word}")
            }else{word};
            result.name = format!("{organyl} {}",result.name);
        }
        result.kind = if matches!(self.family, ParentFamily::AnilineParent | ParentFamily::PhenolParent)
            && prefixes.is_empty()
            && n_substituents.is_empty()
        {
            NameKind::Retained
        } else if principal_role==Some(GroupRole::PrincipalAldehyde)
            && (self.family==ParentFamily::SaturatedCarbonChain && self.numbering.len()<=2 || self.family==ParentFamily::BenzeneParent)
            && self.groups.iter().filter(|g|g.role==GroupRole::PrincipalAldehyde).count()==1
            && prefixes.is_empty() && n_substituents.is_empty() {
            // P-66.6.1.2.1: preserve the retained identity in legacy helpers;
            // public request eligibility separately admits retained PINs.
            NameKind::Retained
        } else if principal_role == Some(GroupRole::PrincipalAcid)
            && prefixes.is_empty()
            && (self.family == ParentFamily::BenzoicParent || self.numbering.len() <= 2)
        {
            NameKind::Retained
        } else {
            NameKind::Preferred
        };
        for (section, summary) in [
            (
                "P-14.4",
                "compared every direction of the validated parent using suffix, prefix and citation-order locants",
            ),
            (
                "P-14.3.3",
                "retained every required parent-unit locant when a detachable prefix makes locants essential",
            ),
            (
                "P-14.5.1",
                "grouped structured prefixes alphabetically only during final rendering",
            ),
        ] {
            result.decisions.push(decision(section, summary));
        }
        if self.family == ParentFamily::BenzoicParent
            || matches!(
                principal_role,
                Some(GroupRole::PrincipalAcid | GroupRole::PrincipalEster)
            )
        {
            result.decisions.push(decision(
                "P-65.1.1",
                "applied retained acid parent policy to the mapped acid component",
            ));
        }
        if principal_role == Some(GroupRole::PrincipalEster) {
            result.decisions.push(decision(
                "P-65.6.3.2",
                "rendered the original O-bound organyl component before the acid-derived anion",
            ));
            result.decisions.push(decision("P-65.6.3.3.1", "constructed a monoester from one monobasic acid component and one monohydroxylic organyl component"));
        }
        if self
            .groups
            .iter()
            .any(|g| g.role == GroupRole::HydroxyPrefix)
        {
            result.decisions.push(decision("P-63.1.4", "expressed the separately mapped hydroxy group as a prefix below the selected senior characteristic group"));
        }
        if self
            .groups
            .iter()
            .any(|g| g.role == GroupRole::CarboxyPrefix)
        {
            result.decisions.push(decision("P-65.6.2","kept complete free carboxyl groups as mapped prefixes in the private partial-salt reference"));
        }
        if self.groups.iter().any(|g| g.role == GroupRole::AminoPrefix)
            || self.substituents.iter().any(has_amino_prefix) {
            result.decisions.push(decision("P-62.2.3", if amido_prefix::explicit_free_amino_pin(self) {
                "applied the explicit free beta-amino acid PIN on p.514 independently of P-100 and P-103.1.1.2"
            }else{"expressed the actual subordinate amino occurrence and its complete mapped N children, including amino groups nested in carbon residues"}));
        }
        if principal_role==Some(GroupRole::PrincipalAlcohol)
            && self.groups.iter().any(|g|g.role==GroupRole::AminoPrefix) {
            result.decisions.push(decision("P-63.7","retained hydroxy as suffix ahead of the actual subordinate amino group"));
        }
        // P-64.8: an acyloin requires a direct C(OH)-C(=O) linkage.
        if principal_role==Some(GroupRole::PrincipalKetone) && self.groups.iter().any(|k|
            k.role==GroupRole::PrincipalKetone && classical_carbonyl_class(&self.graph,&k.occurrence)==Some("ketones")
            && self.groups.iter().any(|h|h.role==GroupRole::HydroxyPrefix &&
                neighbors(&self.graph,&k.parent_atom).iter().any(|(id,b)|*id==h.parent_atom && *b==BondKind::Single))) {
            result.decisions.push(decision("P-64.8","expressed the adjacent hydroxy group as a prefix on the actual ketone parent"));
        }
        // P-64.5.1(b): only an actual ketone carbonyl supports this
        // decision. A terminal CHO has a separate aldehyde operation.
        if self.groups.iter().any(|g|g.role==GroupRole::OxoPrefix
            && classical_carbonyl_class(&self.graph,&g.occurrence)==Some("ketones")) {
            if principal_role==Some(GroupRole::PrincipalAcid){
                result.decisions.push(decision("P-64.7.1","retained the senior acid suffix over an actual ketone carbonyl"));
            }
            result.decisions.push(decision("P-64.5.1","expressed an incorporated ketone carbonyl as oxo below the senior suffix"));
        }
        if principal_role==Some(GroupRole::PrincipalAcid)
            && self.groups.iter().any(|g|g.role==GroupRole::OxoPrefix) {
            result.decisions.push(decision("P-65.1.2.4","retained the acid suffix and separately mapped subordinate oxo sites"));
        }
        if self.substituents.iter().any(|s|contains_prefix(s,|b|matches!(b,SubstituentStructure::Silyl {..}))) {
            result.decisions.push(decision("P-68.2.2","realized terminal nitrogen-bound SiH3 as silyl with its actual multiplicity"));
            result.decisions.push(decision("P-68.2.5","kept the senior characteristic suffix above the silyl-bearing amino prefix"));
        }
        if principal_role==Some(GroupRole::PrincipalNitrile) && !self.substituents.is_empty() {
            result.decisions.push(decision("P-66.5.2","kept the actual nitrile principal and expressed the complete subordinate occurrences as mapped prefixes"));
        }
        if self.substituents.iter().any(has_carbon_acyl) {
            result.decisions.push(decision("P-65.4.1","kept the mapped acyl name unchanged as a substituent prefix"));
        }
        if self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::Acyl {plan} if plan.chalcogen_acyl()&&!plan.methanechalcogenoyl())) {
            result.decisions.push(crate::RuleDecision {
                rule_id:"en.iupac2013.p65.1.5.preferred-acyl-prefix".into(),
                source_section:"P-65.1.5.1/P-65.1.7".into(),
                summary:"retained the actual C=Ch site in the external carbon-bound acyl prefix".into(),
            });
        }
        if self.groups.iter().any(|g|g.role==GroupRole::AcylPrefix) {
            result.decisions.push(decision("P-64.5.1","named actual non-incorporated root carbonyl by its mapped preferred acyl prefix"));
        }
        if self.groups.iter().any(|g|g.role==GroupRole::CyanoPrefix) || self.substituents.iter().any(|s|contains_prefix(s,|x|matches!(x,SubstituentStructure::Cyano {..}))) {
            result.decisions.push(decision("P-65.2.2", "selected cyano as the preferred prefix for the external nitrile carbon"));
            let mut trace=decision("P-66.5.1","kept actual subordinate CN atoms outside the selected suffix parent and expressed them by cyano prefixes, including recursively mapped children");
            trace.source_section="P-66.5.1.1.4".into();result.decisions.push(trace);
        }
        if principal_role==Some(GroupRole::PrincipalAmide) {
            result.decisions.push(decision("P-66.1.7","retained every actual primary amide suffix site and expressed lower characteristic occurrences as mapped prefixes"));
            if self.family==ParentFamily::UnsaturatedCarbonChain {
                result.decisions.push(decision("P-31.1.1","retained all actual parent multiple bonds below amide suffix numbering"));
            }
        }
        if principal_role==Some(GroupRole::PrincipalAcid) {
            if self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::PeroxyAcyl {..}|SubstituentStructure::PeroxyArm {..})) {
                result.decisions.push(crate::RuleDecision{rule_id:"en.iupac2013.p65.1.5.compound-prefix".into(),source_section:"P-65.1.5.3/P-65.2.1.7".into(),summary:"localized the two singly bound atoms from the exterior carbon outward".into()});
            }
            if self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::ChalcogenCarboxy {..})) {
                result.decisions.push(crate::RuleDecision{rule_id:"en.iupac2013.p65.1.5.compound-prefix".into(),source_section:"P-65.1.5.1/P-65.2.1.6".into(),summary:"cited the complete exterior localized chalcogen carboxy unit on a senior acid".into()});
            }
            if self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::ChalcogenHydride {..}|SubstituentStructure::Chalcogenylidene {..})&&crate::chemistry::terminal_chalcogens(&self.graph,&s.parent_atom).is_some()) {
                result.decisions.push(crate::RuleDecision{rule_id:"en.iupac2013.p65.1.5.terminal-simple-prefixes".into(),source_section:"P-65.1.5.1".into(),summary:"kept both localized terminal chalcogens as separate prefixes on the selected acid parent".into()});
            }
            if self.substituents.iter().any(|s|matches!(&s.structure,SubstituentStructure::Acyl {plan} if plan.methanechalcogenoyl())) {
                result.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p66.6.3.subordinate-methanechalcogenoyl.mapped".into(),source_section:"P-66.6.3/Table 6.4/P-41".into(),summary:"kept the complete external H-C(=Ch) attachment under the senior acid".into()});
            }
            for g in self.groups.iter().filter(|g|matches!(g.role,GroupRole::OxoPrefix|GroupRole::AcylPrefix)
                &&classical_carbonyl_class(&self.graph,&g.occurrence)==Some("aldehydes")) {
                let (method,summary)=match (g.role,self.family) {
                    (GroupRole::OxoPrefix,ParentFamily::SaturatedCarbonChain)=>("terminal-oxo-alkanoic-acid","kept CHO at the end of the numbered acid chain as oxo"),
                    (GroupRole::AcylPrefix,ParentFamily::SaturatedCarbonRing)=>("formyl-cycloalkane-carboxylic-acid","cited the external aldehyde carbon as formyl on the numbered cycloalkane"),
                    _=>("aldehydic-acid","distinguished an incorporated terminal aldehyde from an external formyl group under the senior acid suffix"),
                };
                result.decisions.push(decision("P-65.1.6.3",summary));
                result.decisions.push(crate::RuleDecision {rule_id:format!("en.iupac2013.p66.6.1.3.{method}.mapped"),source_section:"P-66.6.1.3".into(),summary:summary.into()});
            }
        }
        // P-66.1.1.4.1.1/P-41: a complete senior acid/ester plan
        // accounts for actual carbonyl-bound N through mapped prefixes.
        if matches!(principal_role,Some(GroupRole::PrincipalAcid|GroupRole::PrincipalEster))
            &&functional_occurrences(&self.graph).map_err(|message|NamingFailure::InvalidInput {message})?.iter().any(|f|matches!(f,FunctionalOccurrence::Carbonyl {carbon,..} if neighbors(&self.graph,carbon).iter().any(|(id,k)|*k==BondKind::Single&&self.graph.atoms.iter().any(|a|a.id==*id&&a.atomic_number==7)))) {
            result.decisions.push(decision("P-66.1.1.4.1.1","kept actual subordinate amide atoms and every original N child, using incorporated amino/oxo or complete exterior carbamoyl according to the selected parent map"));
            if principal_role==Some(GroupRole::PrincipalAcid)&&self.family==ParentFamily::BenzoicParent {
                for s in &self.substituents {
                    if let SubstituentStructure::Carbamoyl {children,..}=&s.structure {
                        result.decisions.push(decision(if carbamoyl_prefix::anilic_attachments(children) {"P-65.1.6.2"}else{"P-65.1.6.1"},
                            "kept the exterior carbamoyl carbon and its N children outside the benzoic acid ring"));
                    }
                }
            }
            if principal_role==Some(GroupRole::PrincipalAcid)&&self.family==ParentFamily::SaturatedCarbonChain
                &&let Some(end)=self.numbering.last()
                &&self.substituents.iter().any(|s|s.parent_atom==end.atom&&matches!(s.structure,SubstituentStructure::Oxo {..}))
                &&let Some(children)=self.substituents.iter().filter(|s|s.parent_atom==end.atom).find_map(|s|match &s.structure{
                    SubstituentStructure::Amino {..}=>Some(&[][..]),
                    SubstituentStructure::SubstitutedAmino {children,..}=>Some(children.as_slice()),_=>None})
            {
                let anilic=carbamoyl_prefix::anilic_attachments(children);
                result.decisions.push(decision(if anilic {"P-65.1.6.2"}else{"P-65.1.6.1"},
                    "kept the terminal amide carbon in the free acid chain with its nitrogen and oxo prefixes"));
            }
        }
        if self.substituents.iter().any(|s|matches!(s.structure,SubstituentStructure::ChalcogenEther {..})) {
            result.decisions.push(decision("P-63.2.2","named real rooted carbon children on their divalent chalcogen carriers, retaining attachment and internal bond orders"));
        }
        if matches!(principal_role,Some(GroupRole::PrincipalAcid|GroupRole::PrincipalEster))&&self.substituents.iter().any(has_ester_prefix) {
            // P-42.1/.2: a carbonate has two real C-O-R ports on
            // the same C=O, subordinate to the suffix-bearing acid class.
            let facts=functional_occurrences(&self.graph).map_err(|message|NamingFailure::InvalidInput {message})?;
            if !ester_prefix::carbonate_centers(&facts).is_empty() {
                result.decisions.push(RuleDecision {rule_id:"en.iupac2013.p42.carbonate-prefix".into(),
                    source_section:"P-42.1/P-42.2/P-65.2.1".into(),
                    summary:"retained the senior carboxylic acid or ester and both O attachments on each subordinate carbonic ester".into()});
            }
            if self.groups.iter().any(|g|g.role==GroupRole::PrincipalAcid)
                && !super::acid_replacement::junctions(&functional_occurrences(&self.graph).map_err(|message|NamingFailure::InvalidInput{message})?).is_empty(){
                result.decisions.push(decision("P-65.7.6","retained the senior free acid with the actual subordinate acyloxy and oxo groups"));
            }else{
                result.decisions.push(decision("P-65.6.3.2.3","expressed complete actual ester prefixes in their original carbonyl-bound or oxygen-bound direction, including recursive children"));
            }
        }
        if principal_role==Some(GroupRole::PrincipalAmine) && ionic_nitrogens.is_none()
            && self.family==ParentFamily::UnsaturatedCarbonChain {
            // P-62.2.6.1(d,f): record the actual selected parent edges,
            // not multiple bonds internal to an N or C substituent.
            let (suffix,multiple,doubles,_,_)=self.numbering_key();
            result.decisions.push(RuleDecision{
                rule_id:"en.iupac2013.p62.2.6.unsaturation-modification".into(),
                source_section:"P-62.2.6".into(),
                summary:format!("ranked amine suffix positions {suffix:?} before parent multiple bonds {:?} and double bonds {:?}",multiple.0,doubles.0),
            });
        }
        if principal_role==Some(GroupRole::PrincipalAmine) && ionic_nitrogens.is_some()
            && (self.groups.iter().any(|g|g.role==GroupRole::EsterPrefix)||n_substituents.iter().any(has_ester_prefix)) {
            result.decisions.push(decision("P-65.6.3.2.3","retained the aminium suffix and mapped the ester on its actual parent or N-bound residue"));
        }
        if principal_role==Some(GroupRole::PrincipalAcid)&&(self.groups.iter().any(|g|g.role==GroupRole::EsterPrefix)||self.substituents.iter().any(has_ester_prefix)) {
            // P-65.6.3.3.5/.6: distinguish a partial ester of the same
            // C-C acid component from acyloxy on another acid component.
            let mut component=BTreeSet::new();let mut pending=self.groups.iter().filter_map(|g|match &g.occurrence {
                FunctionalOccurrence::Carboxyl {carbon,..} if g.role==GroupRole::PrincipalAcid=>Some(carbon.clone()),_=>None,
            }).collect::<Vec<_>>();
            while let Some(id)=pending.pop() {if !component.insert(id.clone()) {continue;}pending.extend(neighbors(&self.graph,&id).into_iter().filter(|(n,_)|self.graph.atoms.iter().any(|a|a.id==*n&&a.atomic_number==6)).map(|(n,_)|n.to_owned()));}
            let partial=functional_occurrences(&self.graph).map_err(|message|NamingFailure::InvalidInput {message})?.iter().any(|f|matches!(f,FunctionalOccurrence::Ester {carbon,..}|FunctionalOccurrence::ChalcogenEster {carbon,..} if component.contains(carbon)));
            result.decisions.push(decision(if partial {"P-65.6.3.3.5"}else{"P-65.6.3.3.6"},"kept the actual free-acid suffix and all subordinate ester atoms through mapped incorporated oxo/alkoxy or complete exterior ester-prefix operations"));
        }
        // P-66.6.4: substituted aldehydes keep the chosen suffix while
        // the actual lower groups and carbon children are realized as prefixes.
        if principal_role==Some(GroupRole::PrincipalAldehyde) && !prefixes.is_empty()
            && !result.decisions.iter().any(|d|d.source_section=="P-66.6.4") {
            result.decisions.push(decision("P-66.6.4","composed actual lower functional and carbon-child prefixes on the mapped aldehyde parent"));
        }
        // P-29.3.2: the physical double/triple child attachment survives
        // to realization; it is not a saturated child with a renamed suffix.
        if self.substituents.iter().any(|s|matches!(s.structure,SubstituentStructure::Hydrocarbyl {order:FreeValenceOrderV1::Double|FreeValenceOrderV1::Triple,..})) {
            result.decisions.push(decision("P-29.3.2","realized the actual cut carbon bond as a typed ylidene or ylidyne attachment"));
        }
        if self.substituents.iter().any(|s|matches!(s.structure,SubstituentStructure::Hydroxyimino {..})) {
            result.decisions.push(decision("P-68.3.1.1.2","retained the complete C=N-OH site as a hydroxyimino prefix below the senior carboxylic function"));
        }
        if self.substituents.iter().any(|s|contains_prefix(s,|x|matches!(x,SubstituentStructure::Nitro {..}))) {
            result.decisions.push(decision("P-61.5.1","assigned the complete carbon-bound nitro group including both charged sites"));
        }
        if self.substituents.iter().any(|s|matches!(s.structure,SubstituentStructure::Nitro {..})) {
            result.decisions.push(decision("P-65.1.2.4","numbered subordinate prefixes on the acid component"));
        }
        if self.family==ParentFamily::UnsaturatedCarbonRing {
            result.decisions.push(decision("P-31.1.1","numbered the actual ring double bonds after the external suffix sites and before detachable prefixes"));
        }
        if principal.is_some() {
            result.decisions.push(decision("P-41", "assigned principal and subordinate roles to actual, possibly overlapping functional occurrences"));
        }
        if self
            .substituents
            .iter()
            .any(|s| matches!(s.structure, SubstituentStructure::Halogen { .. }))
        {
            result.decisions.push(decision("P-61.3.1", "expressed standard-valence carbon-bound halogens by substitutive prefixes rather than skeletal replacement"));
        }
        if self
            .substituents
            .iter()
            .any(|s| matches!(s.structure, SubstituentStructure::HalogenChalcogen { .. }))
        {
            result.decisions.push(decision("P-67.1.4.5", "formed a compulsory halogen/chalcogen prefix from its mapped center and terminal ligand atoms and attached it to the selected parent"));
        }
        if self.groups.iter().any(|g|g.role==GroupRole::PrincipalAlcohol
            && self.substituents.iter().any(|s| s.parent_atom==g.parent_atom &&
                matches!(&s.structure,SubstituentStructure::ChalcogenEther{atomic_number:8,child,..}
                    if matches!(child.structure,SubstituentStructure::Hydrocarbyl {..})) ))
        {
            result.decisions.push(decision("P-66.6.5.2","the alcohol carbon also bears an O-bound carbon residue"));
        }
        if self.groups.is_empty() && self.family == ParentFamily::SaturatedCarbonChain
            && self.substituents.len() <= 2 && self.graph.atoms.iter().filter(|a|a.atomic_number==8).count() == self.substituents.len()
            && self
            .substituents
            .iter()
            .any(|s| matches!(s.structure, SubstituentStructure::Alkoxy { .. } | SubstituentStructure::ChalcogenEther {atomic_number:8,..}))
        {
            result.decisions.push(decision("P-51.1.1", "selected substitutive nomenclature over functional-class ether nomenclature using the P-51.2 exception policy"));
            let mut sites = BTreeSet::new();
            if self.substituents.iter().any(|s| matches!(s.structure,SubstituentStructure::Alkoxy { .. } | SubstituentStructure::ChalcogenEther {atomic_number:8,..})
                && !sites.insert(&s.parent_atom))
            {
                result.decisions.push(decision("P-66.6.5.1.1","two distinct oxygen residues share the same acetal carbon on the mapped parent"));
            }
            result.decisions.push(decision("P-63.2.4", "selected a substitutive ether name from the complete mapped carbon parent and actual O-bound alkyl residues"));
            result.decisions.push(decision("P-51.4.1", "excluded skeletal replacement because fewer than four isolated ether heterounits occur in the validated acyclic C/O structure"));
        }
        for step in &self.parent_steps {
            let record=crate::rules::rule_record(step.rule_id).expect("shared comparison validated registered criteria");
            result.decisions.push(RuleDecision {rule_id:step.rule_id.into(),source_section:record.source_section.into(),summary:format!("compared mapped functional parent candidates: {} survivors before, {} after",step.survivors_before,step.survivors_after)});
        }
        Ok(result)
    }
}

pub(crate) fn decision(section: &str, summary: &str) -> RuleDecision {
    let record = crate::rules::ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|r| r.source_section == section)
        .expect("reviewed section is registered");
    RuleDecision {
        rule_id: record.rule_id.into(),
        source_section: section.into(),
        summary: summary.into(),
    }
}

// P-29.3.2.2/P-14.4: for one free-valence site, its locant is senior
// to detachable-prefix sets and then citation-order locants.
pub(super) fn carbon_attachment_numbering_key(
    root: usize,
    prefixes: &[Substituent],
) -> (usize, Vec<usize>, Vec<usize>) {
    let (_,all,cited)=carbon_attachments_numbering_key(&[root],prefixes);
    (root,all,cited)
}
// P-14.4(c,f,g): all actual free-valence suffix sites precede the common
// detachable-prefix set and then citation locants.
pub(super) fn carbon_attachments_numbering_key(sites:&[usize],prefixes:&[Substituent])->(Vec<usize>,Vec<usize>,Vec<usize>){
    let mut suffix=sites.to_vec();suffix.sort_unstable();
    let mut all=prefixes.iter().map(|p|p.locant).collect::<Vec<_>>();all.sort_unstable();
    let cited=group_substituents(prefixes).into_iter().flat_map(|g|g.locants).collect();
    (suffix,all,cited)
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-14.4/P-41/P-62/P-63.1.2/P-65 mapped organic domain".into(),
    }
}

// P-44/P-45/P-12: source interpretation and preferred-parent analysis
// remain separate. Secondary amides use their existing primary precursor,
// preserving source atom IDs and the enclosing N-child operation.
// P-66.6.1.1.3: compatibility helpers use the same actual one-cycle
// scope predicate before asking the migrated provider for an owning decision.
pub(crate) fn ordinary_carbon_ring_domain(g:&ChemicalGraphV1)->bool {ring_aldehyde_parent::applicable(g)}

// P-14.3.4.5/P-14.4(c): full occupation changes writing, not the
// suffix-first numbering; generation and source analysis share this fact.
pub(crate) fn hydroxy_fully_occupied(p:&MappedNamePlan)->bool {
    hydroxy_parent::exhausts_parent_hydrogens(p,p.groups.iter().filter(|g|g.role==GroupRole::PrincipalAlcohol).count())
}

// P-63.1.2 method2 compatibility consumer of the real organyl plan.
pub(crate) fn name_hydroxy_functional_class(g:&ChemicalGraphV1)->Result<Option<NamingResult>,NamingFailure> {hydroxy_parent::functional_class(g)}

pub(crate) fn source_parent_path_qualified(graph:&ChemicalGraphV1,carbons:usize)->bool {
    fn selected(graph:&ChemicalGraphV1)->Result<Option<MappedNamePlan>,NamingFailure> {
        if let Some(p)=super::amide_plan::plan_substituted_amide(graph)? {return Ok(Some(p.parent().clone()));}
        let sites=graph.atoms.iter().filter(|a|a.atomic_number==7).collect::<Vec<_>>();
        if let [n]=sites.as_slice() {
            if matches!(n.formal_charge,0|1) {
                if let Some(p)=super::amine_plan::plan_amine_site(graph,n.formal_charge)? {return Ok(Some(p.parent().clone()));}
            }
        }
        Ok(plan_organic_graph(graph)?.and_then(|p|p.structure))
    }
    // Qualification failure keeps the interpreted graph and stays unknown;
    // an owning unresolved/error result cannot lose to a later successful route.
    let selected=selected(graph).ok().flatten();
    selected.is_some_and(|p|source_parent_plan_qualified(&p,graph,carbons))
}
// P-72.2.2.2.1/.2/P-63.8.3/P-77.2.2: use the same actual suffix-site
// parent decision as ionic construction, without rendering or matching names.
pub(crate) fn source_parent_path_qualified_for_ionic_site(graph:&ChemicalGraphV1,carbons:usize,oxygen:&str)->bool {
    plan_organic_graph_for_ionic_site(graph,Some(oxygen)).ok().flatten()
        .and_then(|p|p.structure).is_some_and(|p|source_parent_plan_qualified(&p,graph,carbons))
}
// P-52.2.8: General source qualification keeps the explicit numbered
// chain; it is separate from selection of the preferred ring parent.
pub(crate) fn general_ring_chain_source_qualified(graph:&ChemicalGraphV1,carbons:usize,role:Option<GroupRole>,sites:&BTreeSet<String>)->bool {
    if let Some(role)=role.filter(|r|matches!(r,GroupRole::PrincipalAcid|GroupRole::PrincipalAmide|GroupRole::PrincipalNitrile|GroupRole::PrincipalAldehyde)) {
        let written=graph.atoms.iter().take(carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
        return terminal_suffix_parent::general_chain_source_qualified(graph,&written,role,sites);
    }
    let written=graph.atoms.iter().take(carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
    carbon_cycle_parent::general_chain_source_qualified(graph,&written,role,sites)
}
// P-14.4/P-44/P-45: both source contexts consume one complete numbered
// equivalence certificate; the enclosing operation alone chooses its parent.
pub(crate) fn source_parent_plan_qualified(p:&MappedNamePlan,graph:&ChemicalGraphV1,carbons:usize)->bool {
    let written=graph.atoms.iter().take(carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
    if matches!(p.family,ParentFamily::PhenolParent|ParentFamily::AnilineParent|ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing|ParentFamily::BenzeneParent) {
        ring_aldehyde_parent::numbered_equivalent(p,&written)
    }else{carbon_parent::written_path_qualified(p,&written)}
}
fn halogen_word(z: u8) -> &'static str {
    match z {
        9 => "fluoro",
        17 => "chloro",
        35 => "bromo",
        53 => "iodo",
        _ => unreachable!(),
    }
}
// P-61.3.2.3/P-67.1.4.5: realization consumes the actual mapped group,
// sharing the compulsory prefix policy with the open-group helper.
fn halogen_chalcogen_word(graph: &ChemicalGraphV1, center: &str, ligands: &[String]) -> String {
    let z = |id: &str| {
        graph
            .atoms
            .iter()
            .find(|a| a.id == id)
            .unwrap()
            .atomic_number
    };
    super::p67_prefixes::halogen_chalcogen_prefix_name(
        z(center),
        &ligands.iter().map(|id| z(id)).collect::<Vec<_>>(),
    )
    .expect("qualified halogen/chalcogen occurrence")
}
fn neighbors<'a>(graph: &'a ChemicalGraphV1, id: &str) -> Vec<(&'a str, BondKind)> {
    graph
        .bonds
        .iter()
        .filter_map(|b| {
            if b.atoms[0] == id {
                Some((b.atoms[1].as_str(), b.kind))
            } else if b.atoms[1] == id {
                Some((b.atoms[0].as_str(), b.kind))
            } else {
                None
            }
        })
        .collect()
}

// P-44.3.2/P-14.4: linear carbon parents have exactly two orientations. This
// traversal checks the complete set without enumerating arbitrary graph paths.
pub(super) fn chain(graph: &ChemicalGraphV1, atoms: &BTreeSet<String>) -> Option<Vec<String>> {
    carbon_chain(graph,atoms,false)
}

// P-31.1.1/P-44.3.2: topology is independent of permitted parent-edge kinds.
// Other saturated family callers keep their old all-single eligibility.
pub(super) fn carbon_chain(graph: &ChemicalGraphV1, atoms: &BTreeSet<String>, allow_multiple:bool) -> Option<Vec<String>> {
    if atoms.is_empty() {
        return None;
    }
    if atoms.len() == 1 {
        return Some(atoms.iter().cloned().collect());
    }
    let adjacent = |id: &str| {
        neighbors(graph, id)
            .into_iter()
            .filter(|(a, _)| atoms.contains(*a))
            .collect::<Vec<_>>()
    };
    let ends = atoms
        .iter()
        .filter(|a| adjacent(a).len() == 1)
        .collect::<Vec<_>>();
    if ends.len() != 2
        || atoms.iter().any(|a| {
            adjacent(a).len() > 2 || adjacent(a).iter().any(|(_, k)|
                *k != BondKind::Single && !(allow_multiple && matches!(k,BondKind::Double|BondKind::Triple)))
        })
    {
        return None;
    }
    let mut path = vec![ends[0].clone()];
    while let Some(next) = adjacent(path.last().unwrap())
        .into_iter()
        .find(|(a, _)| !path.iter().any(|p| p == a))
    {
        path.push(next.0.to_owned());
    }
    (path.len() == atoms.len()).then_some(path)
}

// P-22.1.2/P-65.1.1: the carbon bearing the carboxyl component is ring position
// one. Recognize a connected C6 cycle using actual aromatic or alternating bonds.
pub(crate) fn benzene_cycle(
    graph: &ChemicalGraphV1,
    atoms: &BTreeSet<String>,
    start: &str,
) -> Option<Vec<String>> {
    if atoms.len() != 6 || !atoms.contains(start) {
        return None;
    }
    let adjacent = |id: &str| {
        neighbors(graph, id)
            .into_iter()
            .filter(|(a, _)| atoms.contains(*a))
            .collect::<Vec<_>>()
    };
    if atoms.iter().any(|a| adjacent(a).len() != 2) {
        return None;
    }
    let mut path = vec![start.to_owned()];
    while path.len() < 6 {
        let next = adjacent(path.last()?)
            .into_iter()
            .find(|(a, _)| !path.iter().any(|p| p == a))?;
        path.push(next.0.to_owned());
    }
    let mut kinds = Vec::new();
    for i in 0..6 {
        kinds.push(
            adjacent(&path[i])
                .into_iter()
                .find(|(a, _)| *a == path[(i + 1) % 6])?
                .1,
        );
    }
    let aromatic = kinds.iter().all(|k| *k == BondKind::Aromatic);
    let kekule = kinds.iter().enumerate().all(|(i, k)| {
        *k == if i % 2 == 0 {
            BondKind::Single
        } else {
            BondKind::Double
        }
    }) || kinds.iter().enumerate().all(|(i, k)| {
        *k == if i % 2 == 0 {
            BondKind::Double
        } else {
            BondKind::Single
        }
    });
    (aromatic || kekule).then_some(path)
}



// P-22/P-31.1.3: after physical cycle and benzene checks. Cumulenes
// and triple bonds have separate selection obligations.
fn alicyclic_parent(g:&ChemicalGraphV1,core:&BTreeSet<String>)->Option<ParentFamily>{
    let mut ends=BTreeSet::new();
    for b in g.bonds.iter().filter(|b|b.atoms.iter().all(|id|core.contains(id))){
        match b.kind{
          BondKind::Single=>(),
          BondKind::Double if b.atoms.iter().all(|id|ends.insert(id))=>(),
          _=>return None,
        }
    }
    Some(if ends.is_empty(){ParentFamily::SaturatedCarbonRing}else{ParentFamily::UnsaturatedCarbonRing})
}

// Keep the physical edge index for construction. For numbering, N--1
// has lower endpoint 1 (P-31.1.1.1), never N. Only prefer the simple
// spelling for otherwise equal locant sets; P-31.1.4.2 is polycyclic.
pub(super) type BondLocants = (Vec<usize>, bool);
pub(super) fn bond_locants(edges: &[(usize, BondKind)], n: usize) -> (BondLocants, BondLocants) {
    let key = |doubles_only| {
        let mut closure = false;
        let mut values = Vec::new();
        for &(start, kind) in edges {
            if doubles_only && kind != BondKind::Double { continue; }
            closure |= start == n;
            values.push(if start == n { 1 } else { start });
        }
        values.sort_unstable();
        (values, closure)
    };
    (key(false), key(true))
}

// P-31.1.1. Include the final edge when comparing both ring directions.
pub(super) fn numbered_edges<'a>(g:&ChemicalGraphV1,ids:impl Iterator<Item=&'a str>,ring:bool)->Vec<(usize,BondKind)> {
    let ids=ids.collect::<Vec<_>>();
    ids.iter().enumerate().filter_map(|(i,id)|{
        let next=if i+1<ids.len(){ids[i+1]}else if ring {ids[0]}else{return None;};
        neighbors(g,id).into_iter().find(|(x,_)|*x==next)
          .filter(|(_,k)|matches!(k,BondKind::Double|BondKind::Triple)).map(|(_,k)|(i+1,k))
    }).collect()
}

/// `None` means outside the migrated domain. Once recognized, invalid chemistry or
/// an unresolved comparison is an error and must not silently fall back to an old route.
pub fn plan_organic_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    if let Some(plan)=cross_n_acid::plan(graph)? {return Ok(Some(plan));}
    plan_organic_graph_for_ionic_site(graph, None)
}

// P-72.2.2.2.2/P-63.8.3: a designated anionic suffix site outranks
// remaining neutral hydroxy prefixes. The reference graph stays neutral;
// only the ionic plan may consume this private precursor operation.
pub(crate) fn plan_organic_graph_for_ionic_site(
    graph: &ChemicalGraphV1,
    ionic_oxygen: Option<&str>,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    plan_organic_graph_for_ionic_sites(graph, ionic_oxygen, None)
}

// P-73.1.2.1/P-77.1.2: an actual protonated amino site is the suffix;
// the neutral reference cannot choose a different NH2 merely by storage order.
pub(crate) fn plan_organic_graph_for_aminium_site(
    graph: &ChemicalGraphV1,
    nitrogen: &str,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    plan_organic_graph_for_aminium_sites(graph, &[nitrogen.to_owned()])
}
// P-73.1.2.1/P-62.2.4: the complete designated N set supplies suffix
// seniority; carbon topology and all numbering criteria remain shared.
pub(crate) fn plan_organic_graph_for_aminium_sites(
    graph: &ChemicalGraphV1,
    nitrogens: &[String],
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    if nitrogens.is_empty() {
        return Ok(None);
    }
    plan_organic_graph_for_ionic_sites(graph, None, Some(nitrogens))
}

fn plan_organic_graph_for_ionic_sites(
    graph: &ChemicalGraphV1,
    ionic_oxygen: Option<&str>,
    ionic_nitrogens: Option<&[String]>,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    plan_organic_graph_on_path(graph,ionic_oxygen,ionic_nitrogens,None,ParentRoleContext::CompleteMolecule)
}

// P-64.1.1/P-66.6.1: actual attachment chemistry, shared by parent
// planning and source qualification; no candidate name or renderer is consulted.
pub(crate) fn classical_carbonyl_class(graph:&ChemicalGraphV1,fact:&FunctionalOccurrence)->Option<&'static str> {
        let FunctionalOccurrence::Carbonyl {carbon,oxygen}=fact else {return None;};
        let atom=graph.atoms.iter().find(|a|&a.id==carbon)?;
        let adjacent=neighbors(graph,carbon);
        let mut carbon_count=0;
        let mut hydrogen_count=usize::from(atom.implicit_hydrogens);
        for (id,kind) in adjacent {
            if id==oxygen {continue;}
            let neighbor=graph.atoms.iter().find(|a|a.id==id)?;
            if kind!=BondKind::Single {return None;}
            match neighbor.atomic_number {6=>carbon_count+=1,1=>hydrogen_count+=1,_=>return None,}
        }
        match (carbon_count,hydrogen_count) {
            (2,0)=>Some("ketones"), (1,1)|(0,2)=>Some("aldehydes"), _=>None,
        }
}

// P-41/P-64.3.2: suffix seniority is shared with classical ketones,
// while the O-N connection remains a mapped child of the actual carbonyl.
fn carbonyl_suffix_class(graph:&ChemicalGraphV1,fact:&FunctionalOccurrence)->Option<&'static str> {
    classical_carbonyl_class(graph,fact).or_else(||match fact {
        FunctionalOccurrence::Carbonyl {carbon,oxygen} if chalcogen_residue::aminooxy_ketone(graph,carbon,oxygen)=>Some("ketones"),
        _=>None,
    })
}

// P-41/P-65.3/P-67: real noncarbon oxoacid sites have senior acid
// ownership. The carboxylic C/O/N terminal operation does not own their
// full parent grammar; preserve them for that domain before local projection.
pub(crate) fn has_noncarbon_oxoacid(g:&ChemicalGraphV1)->bool {
    g.atoms.iter().filter(|a|a.atomic_number!=6&&a.atomic_number!=8).any(|a| {
        let links=neighbors(g,&a.id);
        let hydroxyls=links.iter().filter(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|o|o.id==**id&&o.atomic_number==8&&o.implicit_hydrogens==1)).count();
        (links.iter().any(|(id,k)|*k==BondKind::Double&&g.atoms.iter().any(|o|o.id==*id&&o.atomic_number==8))&&hydroxyls>0)
            // P-67.1.1/P-103.2.3: azonous acid is N(OH)2 with
            // a remaining H or substitutive junction, not necessarily N=O.
            ||a.atomic_number==7&&a.formal_charge==0&&hydroxyls>=2&&links.iter().all(|(_,k)|*k==BondKind::Single)
    })
}

// P-41 Table4.1: this existing bounded functional-occurrence vocabulary
// has one class order for source qualification and mapped parent generation.
// P-41 class11/16/P-66.1.3/.5: a ring nitrogen belongs to a
// heterocyclic pseudoketone operation, not an ordinary amide suffix.
fn nitrogen_in_ring(graph:&ChemicalGraphV1,nitrogen:&str)->bool {
    let adjacent=neighbors(graph,nitrogen).into_iter().map(|(id,_)|id).collect::<Vec<_>>();
    for (i,start) in adjacent.iter().enumerate() {
        let mut seen=std::collections::BTreeSet::new();
        let mut pending=vec![*start];
        while let Some(id)=pending.pop() {
            if !seen.insert(id) {continue;}
            if adjacent[i+1..].contains(&id) {return true;}
            pending.extend(neighbors(graph,id).into_iter().map(|(next,_)|next).filter(|next|*next!=nitrogen));
        }
    }
    false
}

pub(crate) fn principal_functional_class(graph:&ChemicalGraphV1,facts:&[FunctionalOccurrence])->Option<&'static str> {
    if has_noncarbon_oxoacid(graph) {return Some("acids");}
    // P-41, classes 7, 8 and 9. Do not split one bridging
    // oxygen into two independent alcohol ports.
    if !super::acid_replacement::junctions(facts).is_empty() {
        return Some(if facts.iter().any(|f| matches!(f,
            FunctionalOccurrence::Carboxyl { .. } | FunctionalOccurrence::Peroxycarboxyl { .. }
        )) { "acids" } else { "anhydrides" });
    }
    facts
        .iter()
        .filter_map(|f| match f {
            // P-41 classes11/16/P-66.1.3/.5/P-64.7.1: ordinary
            // N-substituted amides keep amide seniority; an N already in
            // a ring instead supplies the actual pseudoketone class.
            FunctionalOccurrence::Carbonyl {carbon,oxygen} if neighbors(graph,carbon).iter().any(|(id,k)|
                *id!=oxygen&&*k==BondKind::Single&&graph.atoms.iter().any(|a|a.id==*id&&a.atomic_number==7&&a.formal_charge==0&&a.radical==RadicalState::None))=> {
                let ordinary=neighbors(graph,carbon).iter().any(|(id,k)|*id!=oxygen&&*k==BondKind::Single
                    &&graph.atoms.iter().any(|a|a.id==*id&&a.atomic_number==7&&a.formal_charge==0&&a.radical==RadicalState::None)
                    &&!nitrogen_in_ring(graph,id));
                Some(if ordinary {"amides"} else {"ketones"})
            },
            FunctionalOccurrence::Carbonyl {..} => carbonyl_suffix_class(graph,f),
            FunctionalOccurrence::PrimaryCarboxamide {..} => Some("amides"),
            FunctionalOccurrence::Nitrile { .. } => Some("nitriles"),
            FunctionalOccurrence::Carboxyl { .. } => Some("acids"),
            FunctionalOccurrence::Ester { .. }|FunctionalOccurrence::ChalcogenEster {..} => Some("esters"),
            FunctionalOccurrence::Hydroxy { .. } => Some("hydroxy compounds"),
            FunctionalOccurrence::Amino { .. } => Some("amines"),
            _ => None,
        })
        .min_by_key(|label| {
            super::preferred::p41_seniority_class_rank(label).expect("registered P-41 class")
        })
}

// P-66.6.3/Table 6.4: only an external, singly carbon-bound
// H-C(=Ch) group is in this competing aldehyde domain.
pub(crate) fn has_chalcogen_aldehyde(g:&ChemicalGraphV1)->bool {
    g.atoms.iter().filter(|a|matches!(a.atomic_number,16|34|52)&&a.formal_charge==0&&a.implicit_hydrogens==0).any(|a|{
        let links=neighbors(g,&a.id);
        let [(c,BondKind::Double)]=links.as_slice() else{return false;};
        g.atoms.iter().any(|atom|atom.id==*c&&atom.atomic_number==6&&atom.implicit_hydrogens==1)
            &&neighbors(g,c).iter().any(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|b|b.id==*id&&b.atomic_number==6))
    })
}

// P-44/P-45: a candidate supplies its actual path; chemical roles and
// complete accounting remain in the same public organic plan constructor.
#[derive(Clone,Copy)]
pub(super) enum ParentRoleContext<'a> {
    CompleteMolecule,
    CrossNAcidComponent(&'a BTreeSet<String>),
    FunctionalPrefix(&'a FunctionalPrefixScope),
}
// P-65.1.2.2.3/P-65.1.7.1/P-66.1.1.4.3: a local prefix operation
// binds exact source/restored suffix sites; all remaining COOH stay real
// carboxy prefixes. This context is never a whole-molecule P41 override.
pub(super) struct FunctionalPrefixScope {role:GroupRole,sites:BTreeSet<String>}
pub(crate) fn plan_acyl_reference(g:&ChemicalGraphV1,sites:&BTreeSet<String>)->Result<Option<NameConstructionPlan>,NamingFailure> {
    plan_functional_prefix_reference(g,GroupRole::PrincipalAcid,sites)
}
pub(crate) fn plan_amido_reference(g:&ChemicalGraphV1,sites:&BTreeSet<String>)->Result<Option<NameConstructionPlan>,NamingFailure> {
    plan_functional_prefix_reference(g,GroupRole::PrincipalAmide,sites)
}
// P-29.3.2/P-65.6.3.3.3: only the actual esterified OH sites
// supply the organyl free valences. Remaining OH/oxo groups are prefixes.
// Oxygen identities keep distinct geminal occurrences on the same carbon.
fn alcohol_reference_groups(g:&ChemicalGraphV1,oxygens:&BTreeSet<String>)->Result<Option<Vec<GroupAssignment>>,NamingFailure> {
    let facts=functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let groups=facts.iter().filter_map(|f|match f {FunctionalOccurrence::Hydroxy {carbon,oxygen}if oxygens.contains(oxygen)=>Some(GroupAssignment {occurrence:f.clone(),role:GroupRole::PrincipalAlcohol,parent_atom:carbon.clone()}),_=>None}).collect::<Vec<_>>();
    if groups.len()!=oxygens.len()||groups.is_empty(){return Ok(None);}
    Ok(Some(groups))
}

// Parent ranking precedes prefix construction. Use all the hydrolysed
// ester ports for the P44 comparison, then recover only the winning
// ports when constructing each local alcohol reference.
pub(crate) fn alcohol_parent_paths(g:&ChemicalGraphV1, paths:Vec<Vec<String>>, oxygens:&BTreeSet<String>)
 ->Result<(Vec<Vec<String>>,Vec<crate::rules::DecisionStep>),NamingFailure> {
    let groups=alcohol_reference_groups(g,oxygens)?.ok_or_else(||NamingFailure::Internal {message:"competing alcohol ports do not match physical hydroxyl sites".into()})?;
    carbon_parent::profiled_paths(g,paths,&groups)
}
pub(crate) fn plan_alcohol_chain_reference(g:&ChemicalGraphV1,path:&[String],oxygens:&BTreeSet<String>)->Result<Option<NameConstructionPlan>,NamingFailure> {
    let Some(groups)=alcohol_reference_groups(g,oxygens)? else{return Ok(None);};
    if groups.iter().any(|a|!path.contains(&a.parent_atom)){return Ok(None);}
    let scope=FunctionalPrefixScope {role:GroupRole::PrincipalAlcohol,sites:oxygens.clone()};
    carbon_parent::select_paths_for_prefix_reference(g,vec![path.to_vec(),path.iter().rev().cloned().collect()],&groups,&scope)
}
pub(crate) fn plan_alcohol_attachment_reference(g:&ChemicalGraphV1,oxygens:&BTreeSet<String>)->Result<Option<NameConstructionPlan>,NamingFailure> {
    let Some(groups)=alcohol_reference_groups(g,oxygens)? else{return Ok(None);};
    let mut carbons=BTreeSet::new();let mut todo=vec![groups[0].parent_atom.clone()];
    while let Some(id)=todo.pop(){if !carbons.insert(id.clone()){continue;}todo.extend(neighbors(g,&id).into_iter().filter(|(id,_)|g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)).map(|(id,_)|id.to_owned()));}
    if groups.iter().any(|a|!carbons.contains(&a.parent_atom)){return Ok(None);}
    let scope=FunctionalPrefixScope {role:GroupRole::PrincipalAlcohol,sites:oxygens.clone()};
    if let Some(p)=carbon_parent::plan_prefix_reference(g,&carbons,&groups,&scope)?{return Ok(Some(p));}
    let paths=if carbons.len()<=2 {let ids=carbons.iter().cloned().collect::<Vec<_>>();vec![ids.clone(),ids.into_iter().rev().collect()]}
        else if let Some(cycle)=crate::chemistry::simple_carbon_cycle(g,&carbons).map_err(|message|NamingFailure::InvalidInput {message})? {
            let mut paths=Vec::new();for reverse in [false,true]{let mut ids=cycle.clone();if reverse{ids.reverse();}for _ in 0..ids.len(){paths.push(ids.clone());ids.rotate_left(1);}}paths
        }else{return Ok(None);};
    carbon_parent::select_paths_for_prefix_reference(g,paths,&groups,&scope)
}
fn plan_functional_prefix_reference(g:&ChemicalGraphV1,role:GroupRole,sites:&BTreeSet<String>)->Result<Option<NameConstructionPlan>,NamingFailure> {
    let facts=functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    let groups=facts.iter().filter_map(|f|match (role,f) {
        (GroupRole::PrincipalAcid,FunctionalOccurrence::Carboxyl {carbon,..})|
        (GroupRole::PrincipalAmide,FunctionalOccurrence::PrimaryCarboxamide {carbon,..}) if sites.contains(carbon)=>Some(GroupAssignment {occurrence:f.clone(),role,parent_atom:carbon.clone()}),_=>None,
    }).collect::<Vec<_>>();
    if groups.len()!=sites.len()||sites.is_empty(){return Ok(None);}
    let subordinate_acids=facts.iter().filter_map(|f|match f {FunctionalOccurrence::Carboxyl {carbon,..} if role!=GroupRole::PrincipalAcid||!sites.contains(carbon)=>Some(carbon.clone()),_=>None}).collect::<BTreeSet<_>>();
    let mut component=BTreeSet::new();let mut pending=vec![sites.first().unwrap().clone()];
    while let Some(id)=pending.pop(){if subordinate_acids.contains(&id)||!component.insert(id.clone()){continue;}
        pending.extend(neighbors(g,&id).into_iter().filter(|(id,_)|g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)).map(|(id,_)|id.to_owned()));}
    if !sites.is_subset(&component){return Ok(None);}
    let Some(paths)=terminal_suffix_parent::candidate_paths_in_component(g,&component,&groups,true)?else{return Ok(None);};
    let scope=FunctionalPrefixScope {role,sites:sites.clone()};
    carbon_parent::select_paths_for_prefix_reference(g,paths,&groups,&scope)
}
fn plan_organic_graph_on_path(
    graph:&ChemicalGraphV1,
    ionic_oxygen:Option<&str>,
    ionic_nitrogens:Option<&[String]>,
    forced_path:Option<&[String]>,
    context:ParentRoleContext<'_>,
)->Result<Option<NameConstructionPlan>,NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    crate::engine::validate_public_graph_semantics(graph)?;
    if ionic_oxygen.is_none() && ionic_nitrogens.is_none() && forced_path.is_none()
        && matches!(context, ParentRoleContext::CompleteMolecule)
        && let Some(p)=repeated_alcohol::select(graph)? {return Ok(Some(p));}
    if has_noncarbon_oxoacid(graph) {return Ok(None);}
    // P-12.4/P-29.2/P-56.4: a typed open attachment belongs to a
    // substituent graph, not the closed molecular plan migrated here.
    if !graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?
        .sites
        .is_empty()
    {
        return Ok(None);
    }
    if let Some(plan) = plan_homogeneous_halogen_graph(graph)? {
        return Ok(Some(plan));
    }
    if let Some(plan) = plan_mononuclear_halogen_graph(graph)? {
        return Ok(Some(plan));
    }
    // P-62/P-63/P-65: only neutral, isotope-free, stereo-free closed single molecules in this
    // migration. Other domains retain their existing separately bounded routes.
    // P-12/P-21/P-44: domain eligibility precedes computation budget;
    // a pure hydrocarbon or another cyclic parent family may still use its
    // existing large-graph provider. The budget owns recognized ordinary trees.
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.atoms.iter().any(|a| {
            a.isotope.is_some()
                || a.radical != RadicalState::None
                || (!matches!(a.atomic_number, 6 | 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53)
                    && !crate::chemistry::terminal_n_silicon(graph,a))
        })
    {
        return Ok(None);
    }
    // P-61.5.1: only complete carbon-bound nitro groups can account
    // for charge. Leave standalone hydrocarbon prefixes to P-61.
    let Some(nitro_sites)=super::p61_prefix::NitroSites::in_region(graph,None)? else{return Ok(None);};
    if graph.atoms.len()>MAPPED_ATOM_BUDGET {
        let functional=graph.atoms.iter().any(|a|matches!(a.atomic_number,7|8));
        let tree=graph.bonds.len()+1==graph.atoms.len()&&graph.atoms.iter().any(|a|a.atomic_number==6);
        let cycle=if graph.bonds.len()==graph.atoms.len() {
            let carbon=graph.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect();
            let facts=functional_occurrences(graph).map_err(|message|NamingFailure::InvalidInput {message})?;
            (matches!(principal_functional_class(graph,&facts),Some("hydroxy compounds"|"amines"|"ketones"|"aldehydes"|"acids"|"amides"|"nitriles"))
                ||graph.atoms.iter().all(|a|matches!(a.atomic_number,6|9|17|35|53)))
                &&crate::chemistry::simple_carbon_cycle(graph,&carbon).map_err(|message|NamingFailure::InvalidInput{message})?.is_some()
        }else{false};
        if functional&&tree||cycle {check_mapped_atom_budget(graph.atoms.len())?;}
        return Ok(None);
    }
    if let Some(plan) = plan_acyclic_ether(graph)? {
        return Ok(Some(plan));
    }
    let facts =
        functional_occurrences(graph).map_err(|message| NamingFailure::InvalidInput { message })?;
    // P-41: a free carboxyl remains senior. The incorporated
    // carbonyl and complete O-bound acyl child remain on that parent.
    if !super::acid_replacement::junctions(&facts).is_empty()
        && !facts.iter().any(|f|matches!(f,FunctionalOccurrence::Carboxyl {..})) {
        return Ok(None);
    }
    // P-41/P-66.6.3: an ordinary lower suffix cannot displace a
    // chalcogen aldehyde. Let its suffix provider own the complete graph.
    if has_chalcogen_aldehyde(graph)&&!matches!(principal_functional_class(graph,&facts),
        Some("acids"|"esters"|"amides"|"nitriles"|"aldehydes")) {return Ok(None);}
    let acids = facts
        .iter()
        // P-41/P-44: only suffix roles are scoped by a proved actual
        // N-cut domain. The original graph and full fact set remain intact.
        .filter(|f| matches!(f, FunctionalOccurrence::Carboxyl {carbon,..} if match context {
            ParentRoleContext::CompleteMolecule=>true,
            ParentRoleContext::CrossNAcidComponent(set)=>set.contains(carbon),
            ParentRoleContext::FunctionalPrefix(scope)=>scope.role==GroupRole::PrincipalAcid&&scope.sites.contains(carbon),
        }))
        .collect::<Vec<_>>();
    // P-42.1/.2/P-65.6.3.2.3: a carboxylate outranks a
    // carbonate. Only a separately mapped carboxylic suffix can
    // delegate those two coincident ports to the prefix grammar.
    let carbonates=ester_prefix::carbonate_centers(&facts);
    let esters=facts.iter().filter(|f|match f {
        FunctionalOccurrence::Ester {carbon,..}=>!carbonates.contains(carbon.as_str()),
        FunctionalOccurrence::ChalcogenEster {..}=>true,
        _=>false,
    }).collect::<Vec<_>>();
    if !nitro_sites.is_empty() && acids.is_empty() && esters.is_empty() {return Ok(None);}
    if !carbonates.is_empty() && (acids.len()+esters.len()!=1 || ionic_oxygen.is_some()
        || ionic_nitrogens.is_some() || !matches!(context,ParentRoleContext::CompleteMolecule)) {return Ok(None);}
    // P-65.6.3.3.7.2: overlapping acid/ester roles on one carbonyl
    // carbon belong to a carbonic-acid owner, not separate carboxylic sites.
    if acids.iter().any(|a|matches!(a,FunctionalOccurrence::Carboxyl {carbon,..}
        if esters.iter().any(|e|matches!(e,FunctionalOccurrence::Ester {carbon:c,..}|FunctionalOccurrence::ChalcogenEster {carbon:c,..} if c==carbon)))) {return Ok(None);}
    // P-65.1.2.1/.2.1: keep every neutral principal acid; ionic partial
    // acid references retain their separate actual site operation.
    // P-44/P-45.1.2: senior acids in separate C-C components need
    // a genuine multiparent/heteroskeletal operation. Do not make a terminal
    // amido prefix by hiding another principal acid in its private child.
    if acids.len()>1&&ionic_oxygen.is_none()&&ionic_nitrogens.is_none() {
        let FunctionalOccurrence::Carboxyl {carbon:first,..}=acids[0]else{unreachable!()};
        let mut component=BTreeSet::new();let mut pending=vec![first.clone()];
        while let Some(id)=pending.pop(){if !component.insert(id.clone()){continue;}
            pending.extend(neighbors(graph,&id).into_iter().filter(|(n,_)|graph.atoms.iter().any(|a|a.id==*n&&a.atomic_number==6)).map(|(n,_)|n.to_owned()));}
        if acids.iter().any(|a|matches!(a,FunctionalOccurrence::Carboxyl {carbon,..} if !component.contains(carbon))){return Ok(None);}
    }
    let neutral_polyacids=acids.len()>1 && ionic_oxygen.is_none() && ionic_nitrogens.is_none();
    // P-62.6.1/P-65.6.3.2.3: only the explicit ionic reference
    // can give an aminium suffix priority over a neutral ester.
    let aminium_ester=ionic_nitrogens.is_some_and(|n|n.len()==1)
        && acids.is_empty() && matches!(esters.as_slice(),[FunctionalOccurrence::Ester{..}]);
    // P-41/P-65.6.3.2.3/.3.5: free acid groups remain principal;
    // ordinary ester occurrences are subordinate mapped operations.
    // The existing one-acid ionic reference may participate only at its
    // explicitly bound carboxylate oxygen. Other ionic acid sets retain
    // their own method/parent owners; no proton transfer is inferred.
    let partial_ester_roles=!acids.is_empty() && !esters.is_empty() && ionic_nitrogens.is_none()
        && (ionic_oxygen.is_none() || acids.len()==1 && ionic_oxygen.is_some_and(|site|acids.iter().any(|f|
            matches!(f,FunctionalOccurrence::Carboxyl {hydroxy,..} if hydroxy==site))));
    // P65.6.3.3.4.2: residual ester sites inside the complete
    // substituent of a private alcohol reference only. Its O can
    // be attached directly to a numbered carbon; the ester carbon
    // must remain outside the path. The mapped chalcogen operation
    // below retains the complete acyl branch in both cases.
    let child_esters=acids.is_empty() && matches!(context,ParentRoleContext::FunctionalPrefix(scope) if scope.role==GroupRole::PrincipalAlcohol)
        && forced_path.is_some_and(|path|esters.iter().all(|f|matches!(f,FunctionalOccurrence::Ester {carbon,..} if !path.contains(carbon))));
    if acids.len() + esters.len() > 1 && !neutral_polyacids && !partial_ester_roles && !child_esters {
        // P-65.6.2.3.1: only the private ionic reference may select one
        // actual charged acid site and keep the remaining neutral acids as
        // prefixes. Ordinary neutral polyacid suffix selection is unchanged.
        if !esters.is_empty()
            || !ionic_oxygen.is_some_and(|site| {
                acids.iter().any(
                    |f| matches!(f, FunctionalOccurrence::Carboxyl {hydroxy,..} if hydroxy==site),
                )
            })
        {
            return Ok(None);
        }
    }
    let principal_class = if aminium_ester {Some("amines")} else {match context {
        ParentRoleContext::FunctionalPrefix(scope)=>Some(match scope.role {GroupRole::PrincipalAcid=>"acids",GroupRole::PrincipalAmide=>"amides",GroupRole::PrincipalAlcohol=>"hydroxy compounds",_=>unreachable!("typed functional prefix scope has an unsupported role")}),
        _=>principal_functional_class(graph,&facts),
    }};
    let mut excluded = BTreeSet::new();
    let mut groups = Vec::new();
    let mut substituents = Vec::new();
    let mut suffix_carbon = None;
    let principal = if matches!(principal_class, Some("acids" | "esters")) {
        let fact = if let Some(site) = ionic_oxygen {
            acids
                .iter()
                .copied()
                .find(|f| matches!(f,FunctionalOccurrence::Carboxyl {hydroxy,..} if hydroxy==site))
                .or_else(|| acids.first().copied())
                .or_else(|| esters.first().copied())
                .unwrap()
        } else {
            *acids.first().or(esters.first()).unwrap()
        };
        let (carbon, oxo, oxygen, organyl) = match fact {
            FunctionalOccurrence::Carboxyl {
                carbon,
                oxo,
                hydroxy,
            } => (carbon, oxo, hydroxy, None),
            FunctionalOccurrence::Ester {
                carbon,
                oxo,
                oxygen,
                organyl,
            } => (carbon, oxo, oxygen, Some(organyl)),
            FunctionalOccurrence::ChalcogenEster {carbon,oxo,chalcogen,organyl} => (carbon,oxo,chalcogen,Some(organyl)),
            _ => unreachable!(),
        };
        excluded.extend([oxo.clone(), oxygen.clone()]);
        if let Some(organyl) = organyl {
            // P-65.6.3.2.1/P-29/P-46: cut the actual ester O-C bond
            // and keep the whole rooted carbon child with all pendant atoms.
            let allowed=graph.atoms.iter().filter(|a|&a.id!=oxygen).map(|a|a.id.clone()).collect();
            let atoms=super::rooted_residue::component(graph,organyl,oxygen,&allowed);
            if atoms.contains(carbon) || atoms.contains(oxo) {return Ok(None);}
            let Some(child)=super::rooted_residue::carbon_child(graph,oxygen,organyl,&atoms,0)? else {return Ok(None);};
            // P-65.6.3.1.1/.3.1: phenol and cyclic alcohol components
            // retain their whole real rooted group on the ester carrier.
            if !matches!(child.structure,SubstituentStructure::Hydrocarbyl {order:FreeValenceOrderV1::Single,..}|SubstituentStructure::Phenyl {..}|SubstituentStructure::CarbonRing {..}) {return Ok(None);}
            excluded.extend(atoms);substituents.push(child);
        }
        suffix_carbon = Some(carbon.clone());
        Some(GroupAssignment {
            occurrence: fact.clone(),
            role: if organyl.is_some() {
                GroupRole::PrincipalEster
            } else {
                GroupRole::PrincipalAcid
            },
            parent_atom: carbon.clone(),
        })
    } else if principal_class==Some("amides") {
        // P-41/P-66.1.1.1/P-66.1.7: keep every actual incorporated
        // primary amide endpoint. Urea/carbonic and acyl-cyanide classes
        // must not acquire a guessed suffix from overlapping local facts.
        let amides=facts.iter().filter(|f|matches!(f,FunctionalOccurrence::PrimaryCarboxamide {carbon,..} if match context {
            ParentRoleContext::FunctionalPrefix(scope)=>scope.role==GroupRole::PrincipalAmide&&scope.sites.contains(carbon),_=>true,
        })).collect::<Vec<_>>();
        let centers=amides.iter().filter_map(|f|if let FunctionalOccurrence::PrimaryCarboxamide {carbon,..}=f {Some(carbon)}else{None}).collect::<BTreeSet<_>>();
        if amides.is_empty() || centers.len()!=amides.len() {return Ok(None);}
        for fact in &amides {
            let FunctionalOccurrence::PrimaryCarboxamide {carbon,oxygen,nitrogen}=fact else {unreachable!()};
            if neighbors(graph,carbon).iter().any(|(id,_)|*id!=oxygen&&*id!=nitrogen
                && (graph.atoms.iter().any(|a|a.id==*id&&!matches!(a.atomic_number,1|6))
                    || facts.iter().any(|f|matches!(f,FunctionalOccurrence::Nitrile {carbon:cn,..} if cn==id)))) {return Ok(None);}
            excluded.extend([oxygen.clone(),nitrogen.clone()]);
            groups.push(GroupAssignment {occurrence:(**fact).clone(),role:GroupRole::PrincipalAmide,parent_atom:carbon.clone()});
        }
        if amides.len()==1 {
            let FunctionalOccurrence::PrimaryCarboxamide {carbon,..}=amides[0] else {unreachable!()};
            suffix_carbon=Some(carbon.clone());
        }
        None
    } else if principal_class == Some("nitriles") {
        // P-66.5.1.1/.2/P-66.5.2: this join migrates one/two incorporated
        // nitriles; external poly/ring and alpha-oxo class candidates remain
        // in their existing owning routes rather than being guessed here.
        let nitriles=facts.iter().filter(|f|matches!(f,FunctionalOccurrence::Nitrile {..})).collect::<Vec<_>>();
        if nitriles.is_empty() {return Ok(None);}
        // P-66.5.1.3.1/P-41: actual alpha-oxo CN has acyl-cyanide class
        // priority. Senior amides/other acid derivatives cannot be admitted
        // as nitrile suffixes merely because they also have a local C=O.
        for fact in &facts {
            let FunctionalOccurrence::Carbonyl {carbon,oxygen}=fact else {continue;};
            let adjacent=neighbors(graph,carbon);
            if nitriles.iter().any(|n|matches!(n,FunctionalOccurrence::Nitrile {carbon:cn,..}
                if adjacent.iter().any(|(id,_)|*id==cn)))
                || adjacent.iter().any(|(id,_)|*id!=oxygen && graph.atoms.iter().any(|a|a.id==*id && !matches!(a.atomic_number,1|6))) {
                return Ok(None);
            }
        }
        for fact in nitriles {
            let FunctionalOccurrence::Nitrile {carbon,nitrogen}=fact else {unreachable!()};
            excluded.insert(nitrogen.clone());
            groups.push(GroupAssignment {occurrence:fact.clone(),role:GroupRole::PrincipalNitrile,parent_atom:carbon.clone()});
        }
        None
    } else if matches!(principal_class,Some("aldehydes"|"ketones")) {
        // P-64.2.2.1/P-66.6.1.1.1: retain every suffix C/O pair.
        let sites=facts.iter().filter(|f|carbonyl_suffix_class(graph,f)==principal_class).collect::<Vec<_>>();
        // P-66.6.1/P-44: a forced path owns only its represented CHO
        // occurrences, with their actual incorporated or external carrier.
        if principal_class==Some("aldehydes") {
            if let Some(path)=forced_path {
                let candidates=sites.iter().map(|f|match f {FunctionalOccurrence::Carbonyl {carbon,..}=>GroupAssignment {occurrence:(*f).clone(),role:GroupRole::PrincipalAldehyde,parent_atom:carbon.clone()},_=>unreachable!()}).collect::<Vec<_>>();
                let Some((mode,selected))=aldehyde_parent::projection(graph,path,&candidates) else{return Ok(None);};
                for a in selected {if let FunctionalOccurrence::Carbonyl {carbon,oxygen}=&a.occurrence {excluded.insert(oxygen.clone());if mode==AldehydeSuffixOperation::External {excluded.insert(carbon.clone());}}groups.push(a);}
            }else {for fact in &sites {let FunctionalOccurrence::Carbonyl {carbon,oxygen}=fact else{unreachable!()};excluded.insert(oxygen.clone());groups.push(GroupAssignment {occurrence:(*fact).clone(),role:GroupRole::PrincipalAldehyde,parent_atom:carbon.clone()});}}
        }
        for fact in sites {
            if principal_class==Some("aldehydes"){continue;}
            let FunctionalOccurrence::Carbonyl {carbon,oxygen}=fact else {unreachable!()};
            // P-44.1.1/P-64.5.1: an omitted ketone's O belongs to its
            // actual side component, not the chosen suffix exclusion set.
            if principal_class==Some("ketones") && forced_path.is_some_and(|p|!p.contains(carbon)) {continue;}
            excluded.insert(oxygen.clone());
            groups.push(GroupAssignment {occurrence:fact.clone(),role:if principal_class==Some("aldehydes") {GroupRole::PrincipalAldehyde}else{GroupRole::PrincipalKetone},parent_atom:carbon.clone()});
        }
        None
    } else if principal_class == Some("hydroxy compounds") {
        let hydroxy = facts
            .iter()
            .filter(|f| matches!(f, FunctionalOccurrence::Hydroxy { .. }))
            .collect::<Vec<_>>();
        // P-63.1.2/P-44.1.1: every neutral OH is a real suffix
        // candidate. A forced carbon path owns only its actual OH sites;
        // the others remain complete off-path children (P-63.1.4).
        let selected=if let Some(id)=ionic_oxygen {
            hydroxy.iter().copied().filter(|f|matches!(f,FunctionalOccurrence::Hydroxy {oxygen,..} if oxygen==id)).collect::<Vec<_>>()
        }else{hydroxy.iter().copied().filter(|f|matches!(f,FunctionalOccurrence::Hydroxy {carbon,oxygen} if forced_path.is_none_or(|p|p.contains(carbon))
            &&match context {ParentRoleContext::FunctionalPrefix(scope)if scope.role==GroupRole::PrincipalAlcohol=>scope.sites.contains(oxygen),_=>true})).collect::<Vec<_>>()};
        if selected.is_empty() {return Ok(None);}
        if ionic_oxygen.is_none() && selected.len()>1 {
            // P-51.3/P-44: OH in different carbon components may need a
            // multiplicative/heteroskeletal parent. Do not steal a child OH.
            let FunctionalOccurrence::Hydroxy {carbon:first,..}=selected[0] else{unreachable!()};
            let mut component=BTreeSet::new();let mut pending=vec![first.clone()];
            while let Some(id)=pending.pop() {if !component.insert(id.clone()){continue;}
                for (next,_) in neighbors(graph,&id) {if graph.atoms.iter().any(|a|a.id==next&&a.atomic_number==6) {pending.push(next.into());}}}
            if selected.iter().any(|f|matches!(f,FunctionalOccurrence::Hydroxy {carbon,..} if !component.contains(carbon))) {return Ok(None);}
        }
        for fact in selected {
            let FunctionalOccurrence::Hydroxy {carbon,oxygen}=fact else{unreachable!()};
            excluded.insert(oxygen.clone());groups.push(GroupAssignment {occurrence:fact.clone(),role:GroupRole::PrincipalAlcohol,parent_atom:carbon.clone()});
        }
        None
    } else if principal_class == Some("amines") {
        // P-62.2.4.1.2: retain the complete primary-amino suffix set.
        let amino = facts
            .iter()
            // P-62.2/P-68.3.1.1.1.5: this carbon-parent suffix
            // owns C-bound amino N. An O-bound NH2 remains the complete
            // aminooxy prefix; its shared local fact is not a second
            // amine suffix on an oxygen masquerading as parent carbon.
            .filter(|f| matches!(f, FunctionalOccurrence::Amino {attached_atom,..} if graph.atoms.iter().any(|a|&a.id==attached_atom&&a.atomic_number==6)))
            .collect::<Vec<_>>();
        // P-73.1.2.1/P-77.1.2: the private ionic reference designates
        // the complete charged suffix set among the neutral amino groups.
        let selected = match ionic_nitrogens {
            Some(sites) => amino
                .iter()
                .copied()
                .filter(|f| {
                    matches!(f,
                FunctionalOccurrence::Amino { nitrogen, .. } if sites.contains(nitrogen))
                })
                .collect::<Vec<_>>(),
            // P-44.1.1/P-62.2.4.1.2: a selected carbon path owns
            // only its actual suffix nitrogens; off-path NH2 remains
            // in a complete amino carbon child instead of disappearing.
            None => amino.into_iter().filter(|f|matches!(f,FunctionalOccurrence::Amino {attached_atom,..} if forced_path.is_none_or(|p|p.contains(attached_atom)))).collect(),
        };
        if selected.is_empty() {
            return Ok(None);
        }
        for fact in selected {
            let FunctionalOccurrence::Amino {
                attached_atom,
                nitrogen,
            } = fact
            else {
                unreachable!()
            };
            excluded.insert(nitrogen.clone());
            groups.push(GroupAssignment {
                occurrence: fact.clone(),
                role: GroupRole::PrincipalAmine,
                parent_atom: attached_atom.clone(),
            });
        }
        None
    } else {
        None
    };
    groups.extend(principal);
    // P-41/P-66.1.1.4.1.1: a senior acid/ester retains its parent;
    // actual incorporated amide carbons have amino/oxo prefix roles.
    if matches!(principal_class,Some("acids"|"esters"))
        ||matches!(context,ParentRoleContext::FunctionalPrefix(scope) if scope.role==GroupRole::PrincipalAmide) {
        // P-66.1.1.4.1/.4.3: in a source-bound monovalent amido
        // precursor, other actual amide carbons retain amino/oxo roles;
        // never reclassify the exact principal amide port itself.
        if !carbamoyl_prefix::incorporate(graph,&groups,forced_path,&mut excluded,&mut substituents)? {return Ok(None);}
    }
    if partial_ester_roles || aminium_ester {
        // P-65.6.3.2.3: this incorporated-carbon join retains one actual
        // C-C mother component. External acyloxy/alkoxycarbonyl owners are
        // not replaced by an invented oxo on an unrelated parent atom.
        let anchor=groups.iter().find(|g|g.role.is_principal()).unwrap().parent_atom.clone();
        let mut component=BTreeSet::new();let mut pending=vec![anchor];
        while let Some(id)=pending.pop() {
            if !component.insert(id.clone()) {continue;}
            for (next,_) in neighbors(graph,&id) {if graph.atoms.iter().any(|a|a.id==next&&a.atomic_number==6) {pending.push(next.into());}}
        }
        for fact in &esters {
            let (carbon,oxo)=match fact {
                FunctionalOccurrence::Ester {carbon,oxo,..}|FunctionalOccurrence::ChalcogenEster {carbon,oxo,..}=>(carbon,oxo),
                _=>unreachable!(),
            };
            // P-65.6.3.2.3: a carbonyl outside this C-C component may
            // be an O-bound acyl child. Its complete carrier operation below
            // must account for it; it cannot become oxo on this parent.
            if !component.contains(carbon) {if aminium_ester{return Ok(None);}continue;}
            // P-44/P-46: an off-path ester remains in its complete carbon
            // child. Failure to represent that child must still block PIN.
            if forced_path.is_some_and(|path|!path.contains(carbon)) {continue;}
            excluded.insert(oxo.clone());
            groups.push(GroupAssignment {occurrence:(**fact).clone(),role:GroupRole::EsterPrefix,parent_atom:carbon.clone()});
            // P-65.6.3.3.7.1: an incorporated subordinate ester keeps
            // the actual double atom; C=S must never be realized as oxo.
            let kind=match graph.atoms.iter().find(|a|&a.id==oxo).unwrap().atomic_number {
                8=>None,16=>Some(super::functional_acyl::FunctionalAcylKind::Thio),
                34=>Some(super::functional_acyl::FunctionalAcylKind::Seleno),52=>Some(super::functional_acyl::FunctionalAcylKind::Telluro),_=>unreachable!(),
            };
            let structure=kind.map_or_else(||SubstituentStructure::Oxo {oxygen:oxo.clone()},|kind|SubstituentStructure::Chalcogenylidene {atom:oxo.clone(),kind});
            substituents.push(SubstituentAttachment {parent_atom:carbon.clone(),attachment_atom:oxo.clone(),structure});
        }
    }
    // P-66.5.1.1.4/P-41: a senior acid/ester/amide keeps the CN carbon outside
    // its parent; the real nitrile occurrence becomes a cyano prefix.
    if matches!(principal_class,Some("acids"|"esters"|"amides")) {
        for fact in &facts {
            let FunctionalOccurrence::Nitrile {carbon,nitrogen}=fact else {continue;};
            let attached=neighbors(graph,carbon).into_iter().filter(|(id,k)|*k==BondKind::Single
                && graph.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)).collect::<Vec<_>>();
            let [(anchor,_)]=attached.as_slice() else {return Ok(None);};
            excluded.extend([carbon.clone(),nitrogen.clone()]);
            groups.push(GroupAssignment {occurrence:fact.clone(),role:GroupRole::CyanoPrefix,parent_atom:(*anchor).into()});
            substituents.push(SubstituentAttachment {parent_atom:(*anchor).into(),attachment_atom:carbon.clone(),
                structure:SubstituentStructure::Cyano {carbon:carbon.clone(),nitrogen:nitrogen.clone()}});
        }
    }
    if neutral_polyacids {
        for fact in &acids {
            let FunctionalOccurrence::Carboxyl {carbon,oxo,hydroxy}=fact else {unreachable!()};
            if suffix_carbon.as_ref()==Some(carbon) {continue;}
            excluded.extend([oxo.clone(),hydroxy.clone()]);
            groups.push(GroupAssignment {occurrence:(**fact).clone(),role:GroupRole::PrincipalAcid,parent_atom:carbon.clone()});
        }
        // P-65.1.2.2.1: above two, every carboxyl carbon is external.
        if acids.len()>2 {
            for g in groups.iter_mut().filter(|g|g.role==GroupRole::PrincipalAcid) {
                let FunctionalOccurrence::Carboxyl {carbon,..}=&g.occurrence else {unreachable!()};
                let attached=neighbors(graph,carbon).into_iter().filter(|(id,k)|*k==BondKind::Single
                    && graph.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)).collect::<Vec<_>>();
                let [(anchor,_)]=attached.as_slice() else {return Ok(None);};
                excluded.insert(carbon.clone());g.parent_atom=(*anchor).to_owned();
            }
            suffix_carbon=None;
        }
    }
    // P-65.1.2.2/P-66.1.1.1/P-66.5.1.1: an actual forced parent
    // map chooses incorporated terminal carbons or external carriers. Only
    // represented suffix atoms enter exclusion; other groups remain real.
    if let Some(path)=forced_path.filter(|_|(esters.is_empty()||partial_ester_roles)&&ionic_oxygen.is_none()&&ionic_nitrogens.is_none()
        &&matches!(principal_class,Some("acids"|"amides"|"nitriles"))) {
        let Some(selected)=terminal_suffix_parent::projection(graph,path,&groups) else{return Ok(None);};
        let role=terminal_suffix_parent::role(&groups).unwrap();
        for old in groups.iter().filter(|a|a.role==role) {
            let (carbon,hetero)=terminal_suffix_parent::parts(old).unwrap();excluded.remove(carbon);
            for id in hetero {excluded.remove(id);}
        }
        groups.retain(|a|a.role!=role);
        for a in selected {
            let (carbon,hetero)=terminal_suffix_parent::parts(&a).unwrap();
            excluded.extend(hetero.into_iter().map(str::to_owned));
            if carbon!=a.parent_atom {excluded.insert(carbon.to_owned());}
            groups.push(a);
        }
        suffix_carbon=None;
    }
    // P-65.6.2.3.1/P-77.3.2: the known remaining free acids are complete
    // carboxy attachments, not extra atoms silently included in the suffix parent.
    for fact in &acids {
        let FunctionalOccurrence::Carboxyl {
            carbon,
            oxo,
            hydroxy,
        } = fact
        else {
            unreachable!()
        };
        if groups.iter().any(|a|a.role==GroupRole::PrincipalAcid&&matches!(&a.occurrence,FunctionalOccurrence::Carboxyl {carbon:c,..} if c==carbon)) {
            continue;
        }
        let attachments = neighbors(graph, carbon)
            .into_iter()
            .filter(|(id, kind)| {
                *kind == BondKind::Single
                    && graph
                        .atoms
                        .iter()
                        .any(|a| &a.id == *id && a.atomic_number == 6)
            })
            .collect::<Vec<_>>();
        let [(attached, _)] = attachments.as_slice() else {
            return Ok(None);
        };
        // P-65.1.2.2.3/P-46: a carboxyl outside the selected parent
        // belongs to its complete rooted carbon child, not a detached prefix
        // forced onto a nonparent carrier.
        if forced_path.is_some_and(|path|!path.iter().any(|id|id==*attached)) {continue;}
        excluded.extend([carbon.clone(), oxo.clone(), hydroxy.clone()]);
        groups.push(GroupAssignment {
            occurrence: (**fact).clone(),
            role: GroupRole::CarboxyPrefix,
            parent_atom: (*attached).to_owned(),
        });
        substituents.push(SubstituentAttachment {
            parent_atom: (*attached).to_owned(),
            attachment_atom: carbon.clone(),
            structure: SubstituentStructure::Carboxy {
                carbon: carbon.clone(),
                oxo: oxo.clone(),
                hydroxy: hydroxy.clone(),
            },
        });
    }
    // P-63.1.1.1/P-63.8.1: known ring membership prevents an off-ring
    // O/N carrier from being stolen from a complete carbon child.
    // P-44.1.1/P-52.2.8: count complete ring and pendant-chain suffix sets
    // before selecting either family. Recursion consumes a forced actual map.
    if forced_path.is_none()&&ionic_oxygen.is_none()&&ionic_nitrogens.is_none() {
        if let Some(plan)=carbon_cycle_parent::plan(graph,&groups)? {return Ok(Some(plan));}
    }
    let hydroxy_cycle=if forced_path.is_none()&&principal_class==Some("hydroxy compounds") {
        hydroxy_parent::cycle(graph,&groups)?
    }else{None};
    let phenol_ring=hydroxy_cycle.as_ref().map(|(_,path)|path.clone());
    let attachment_path=forced_path.or(phenol_ring.as_deref());
    // P-41/P-62.2.3: first select the senior functional mother. Its C-C
    // component determines the attachment; other N-bound C residues are
    // mapped children, not extra atoms competing to form the mother chain.
    if let Some(anchor) = groups.first().filter(|g| matches!(g.role,
        GroupRole::PrincipalAcid | GroupRole::PrincipalEster | GroupRole::PrincipalAlcohol | GroupRole::PrincipalAmide | GroupRole::PrincipalKetone | GroupRole::PrincipalAldehyde | GroupRole::PrincipalNitrile)) {
        let mut mother = BTreeSet::new();
        let mut todo = vec![anchor.parent_atom.clone()];
        while let Some(id) = todo.pop() {
            if !mother.insert(id.clone()) { continue; }
            for (next, _) in neighbors(graph, &id) {
                if graph.atoms.iter().any(|a| a.id == next && a.atomic_number == 6) {
                    todo.push(next.to_owned());
                }
            }
        }
        // P-61.5.2/P-62.2.3. A nitroso group may qualify a subordinate
        // amino prefix in the mapped ester reference.
        let bridge_groups = if child_esters && !esters.is_empty() {
            crate::chemistry::nitroso_amino_bridges(graph)
        } else {
            Vec::new()
        };
        let ordinary = facts.iter().map(|fact| (fact, false));
        let bridges = bridge_groups.iter().map(|fact| (fact, true));
        for (fact, nitroso_bridge) in ordinary.chain(bridges) {
            let FunctionalOccurrence::SubstitutedAmino { nitrogen, attached_atoms } = fact else { continue; };
            if excluded.contains(nitrogen) {continue;}
            let attached = attached_atoms.iter().filter(|id| mother.contains(*id)).collect::<Vec<_>>();
            if attached.is_empty() { continue; }
            if attachment_path.is_some_and(|path|!path.contains(attached[0])) {continue;}
            // P-62.2.3/P-66: carbonyl-bound N is not an ordinary amine;
            // a reconnecting/cyclic N is not a detachable amino prefix.
            if attached.len() != 1 || facts.iter().any(|f|
                matches!(f, FunctionalOccurrence::Carbonyl { carbon, .. } if carbon == attached[0])) {
                return Ok(None);
            }
            let children_for = if nitroso_bridge {
                super::amine_plan::ester_bridge_children
            } else {
                super::amine_plan::subordinate_amino_children
            };
            let Some((children, atoms)) = children_for(graph, nitrogen, attached[0])? else {
                return Ok(None);
            };
            if !excluded.is_disjoint(&atoms) { return Ok(None); }
            excluded.extend(atoms);
            groups.push(GroupAssignment { occurrence: fact.clone(), role: GroupRole::AminoPrefix,
                parent_atom: attached[0].clone() });
            substituents.push(SubstituentAttachment { parent_atom: attached[0].clone(),
                attachment_atom: nitrogen.clone(), structure: SubstituentStructure::SubstitutedAmino {
                    nitrogen: nitrogen.clone(), children,
                }});
        }
    }
    // P-63.2.2/P-41: the principal occurrence fixes the mother component;
    // rooted chalcogen children remain mapped attachments, not parent carbons.
    if let Some(anchor)=groups.first().map(|g|g.parent_atom.clone()) {
        let Some(children)=chalcogen_residue::attachments(graph,&anchor,&excluded,attachment_path)? else {return Ok(None);};
        for child in children {
            if let SubstituentStructure::ChalcogenEther {chalcogen,atoms,..}=&child.structure {
                excluded.insert(chalcogen.clone());excluded.extend(atoms.iter().cloned());
            }
            substituents.push(child);
        }
    }
    let carbons = graph
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6 && !excluded.contains(&a.id))
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    // P-65.1.2.1/P-66.1.1.1/P-66.5/P-31: ordinary incorporated acid,
    // amide and nitrile parents retain actual multiple bonds. Ionic/ester
    // consumers still enforce their own projection and realization bounds.
    // P-44.1.1/.1.2.2/P-66.6.1.1.3: actual ring/acyclic candidate
    // comparison is owned by the mapped parent provider, before realization.
    if forced_path.is_none() && ionic_oxygen.is_none() && ionic_nitrogens.is_none() && principal_class==Some("aldehydes") {
        if let Some(plan)=aldehyde_parent::plan(graph,&carbons,&groups)? {return Ok(Some(plan));}
    }
    // P-44/P-52.2.8/P-65.1.2/P-66.1.1.1/P-66.5.1.1: all
    // terminal families reuse actual ring/pendant topology and comparison.
    if forced_path.is_none()&&ionic_oxygen.is_none()&&ionic_nitrogens.is_none()&&(esters.is_empty()||partial_ester_roles)
        &&matches!(principal_class,Some("acids"|"amides"|"nitriles")) {
        if let Some(plan)=terminal_suffix_parent::plan(graph,&carbons,&groups)? {return Ok(Some(plan));}
    }
    let chain_path=forced_path.map(|path|path.to_vec()).or_else(||chain(graph,&carbons)).or_else(|| {
        matches!(principal_class,Some("acids"|"esters"|"nitriles"|"amides"|"aldehydes"|"ketones"|"hydroxy compounds"|"amines")).then(||carbon_chain(graph,&carbons,true)).flatten()
    });
    if chain_path.is_none() && forced_path.is_none() && ionic_nitrogens.is_none() {
        // P-72/P-44/P-45: keep the actual designated oxygen/oxide site
        // through the shared candidate comparison instead of losing it.
        if let Some(plan)=carbon_parent::plan(graph,&carbons,&groups,ionic_oxygen)? {return Ok(Some(plan));}
    }
    let (family, mut path) = if let Some(path) = chain_path {
        // P-66.6.1.1.1: incorporated CHO suffixes are chain endpoints.
        if groups.iter().any(|g|g.role==GroupRole::PrincipalAldehyde
            &&matches!(&g.occurrence,FunctionalOccurrence::Carbonyl {carbon,..} if carbon==&g.parent_atom)
            && path.first()!=Some(&g.parent_atom)&&path.last()!=Some(&g.parent_atom)) {return Ok(None);}
        // P-65.1.2.1: incorporated acid carbons are actual endpoints.
        if neutral_polyacids && acids.len()==2 && groups.iter().filter(|g|g.role==GroupRole::PrincipalAcid)
            .any(|g|terminal_suffix_parent::parts(g).is_some_and(|(carbon,_)|carbon==g.parent_atom)
                &&path.first()!=Some(&g.parent_atom)&&path.last()!=Some(&g.parent_atom)) {return Ok(None);}
        if suffix_carbon
            .as_ref()
            .is_some_and(|a| path.first() != Some(a) && path.last() != Some(a))
        {
            return Ok(None);
        }
        let multiple=path.windows(2).any(|pair|neighbors(graph,&pair[0]).iter()
            .any(|(id,k)|*id==pair[1] && matches!(k,BondKind::Double|BondKind::Triple)));
        // P-22/P-44: a forced physical cycle remains closed in the mapped plan.
        let cyclic=path.len()>=3&&neighbors(graph,&path[0]).iter().any(|(id,_)|*id==path[path.len()-1]);
        let family=if cyclic {
            let core=path.iter().cloned().collect();
            if benzene_cycle(graph,&core,&path[0]).is_some() {
                if principal_class==Some("hydroxy compounds")&&groups.iter().filter(|a|a.role.is_principal()).count()==1 {ParentFamily::PhenolParent}
                else if principal_class==Some("amines")&&groups.iter().filter(|a|a.role.is_principal()).count()==1 {ParentFamily::AnilineParent}
                else if principal_class==Some("acids")&&groups.iter().filter(|a|a.role.is_principal()).count()==1 {ParentFamily::BenzoicParent}
                else if principal_class==Some("amides")&&groups.iter().filter(|a|a.role.is_principal()).count()==1 {ParentFamily::BenzamideParent}
                else {ParentFamily::BenzeneParent}
            }else if let Some(family)=alicyclic_parent(graph,&core){family}else{return Ok(None);}
        }else if multiple {ParentFamily::UnsaturatedCarbonChain}else{ParentFamily::SaturatedCarbonChain};
        (family,path)
    } else if neutral_polyacids {
        // P-65.1.2.2.2: cyclic polyacids require their own parent family.
        return Ok(None);
    } else if let Some(suffix_c) = &suffix_carbon {
        let mut ring = carbons.clone();
        ring.remove(suffix_c);
        // P-65.6.3.3.1: keep the detached organyl out of
        // the acid skeleton. Use the same physical cycle for both
        // aromatic and saturated parents, including pendant groups.
        let ester_cycle = if matches!(groups.first(),Some(GroupAssignment {
            role:GroupRole::PrincipalEster,occurrence:FunctionalOccurrence::Ester {..},..
        })) {
            let Some(cycle)=crate::chemistry::simple_carbon_cycle(graph,&ring)
                .map_err(|message|NamingFailure::InvalidInput {message})? else{return Ok(None);};
            ring=cycle.iter().cloned().collect();
            Some(cycle)
        } else {None};
        let attached = neighbors(graph, suffix_c)
            .into_iter()
            .filter(|(a, k)| ring.contains(*a) && *k == BondKind::Single)
            .collect::<Vec<_>>();
        if attached.len() != 1 {
            return Ok(None);
        }
        let (family,path) = if let Some(path) = benzene_cycle(graph, &ring, attached[0].0) {
            (if principal_class==Some("amides") {ParentFamily::BenzamideParent}else{ParentFamily::BenzoicParent}, path)
        } else if let Some(mut cycle) = ester_cycle {
            // P-65.6.3.2.1: keep the acid ring and its real endocyclic bonds.
            let Some(start) = cycle.iter().position(|a|a==attached[0].0) else {return Ok(None);};
            let Some(family)=alicyclic_parent(graph,&ring) else{return Ok(None);};
            cycle.rotate_left(start);
            (family,cycle)
        } else {return Ok(None);};
        excluded.insert(suffix_c.clone());
        groups[0].parent_atom = path[0].clone();
        (family,path)
    } else if groups.first().is_some_and(|g|g.role==GroupRole::PrincipalAlcohol) {
        // P-63.1.1/.2: a physical mono/polyol cycle has its own
        // complete suffix set; all starts/directions are considered later.
        let Some(selected)=hydroxy_cycle else {return Ok(None);};selected
    } else if let Some(group) = groups.first().filter(|g| g.role == GroupRole::PrincipalAlcohol) {
        // P-63.1.1.1/P-14.4: phenol anchors the OH-bearing C at1;
        // actual cycle adjacency supplies both candidate directions.
        let Some(path) = phenol_ring.or_else(||benzene_cycle(graph, &carbons, &group.parent_atom)) else { return Ok(None); };
        (ParentFamily::PhenolParent, path)
    } else if let Some(group) = groups
        .first()
        .filter(|g| g.role == GroupRole::PrincipalAmine)
    {
        // P-62.2.1.1/P-14.4: aniline fixes the amino-bearing carbon as1;
        // only actual adjacency supplies the two possible ring directions.
        let Some(path) = benzene_cycle(graph, &carbons, &group.parent_atom) else {
            return Ok(None);
        };
        (
            if groups.len() > 1 {
                ParentFamily::BenzeneParent
            } else {
                ParentFamily::AnilineParent
            },
            path,
        )
    } else {
        return Ok(None);
    };
    if matches!(family,ParentFamily::PhenolParent|ParentFamily::AnilineParent|ParentFamily::BenzoicParent|ParentFamily::BenzamideParent) {
        let anchor=&groups.iter().find(|a|a.role.is_principal()).unwrap().parent_atom;
        let offset=path.iter().position(|id|id==anchor).unwrap();path.rotate_left(offset);
    }
    let parent = path.iter().cloned().collect::<BTreeSet<_>>();
    // P-66.5.1.1.1: every incorporated CN carbon is an actual chain end.
    // Branches and external carbonitrile parents require their own candidates.
    if matches!(family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)
        && groups.iter().filter(|g|matches!(g.role,GroupRole::PrincipalNitrile|GroupRole::PrincipalAmide))
        .any(|g|terminal_suffix_parent::parts(g).is_some_and(|(c,_)|c==g.parent_atom)
            &&path.first()!=Some(&g.parent_atom)&&path.last()!=Some(&g.parent_atom)) {return Ok(None);}
    // P-66.5.1.1.3/P-65.1.8: a heteroatom-bound CN or substituted HCN
    // belongs to its own method, not a guessed prefix on formonitrile.
    if groups.first().is_some_and(|g|g.role==GroupRole::PrincipalNitrile)
        && path.len()==1 && graph.atoms.len()!=2
        && groups.iter().any(|g|g.role==GroupRole::PrincipalNitrile&&terminal_suffix_parent::parts(g).is_some_and(|(c,_)|c==g.parent_atom)) {return Ok(None);}
    if groups
        .iter()
        .any(|g| g.role == GroupRole::CarboxyPrefix && !parent.contains(&g.parent_atom))
    {
        return Ok(None);
    }
    let mut accounted = excluded.clone();
    accounted.extend(parent.iter().cloned());
    // P-44/P-46: all actual off-path components are mapped branches.
    // The ester O-side organyl remains outside the numbered carbon parent.
    if forced_path.is_some() || matches!(family,ParentFamily::PhenolParent|ParentFamily::BenzoicParent)
        || matches!(family,ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) && principal_class==Some("esters") {
        let allowed=graph.atoms.iter().map(|a|a.id.clone()).filter(|id|!parent.contains(id)&&!excluded.contains(id)).collect::<BTreeSet<_>>();
        for carbon in &path {
            for (root,kind) in neighbors(graph,carbon) {
                if !allowed.contains(root) || !graph.atoms.iter().any(|a|a.id==root&&a.atomic_number==6) {continue;}
                // P-29.3.2/P-44.3: retain the actual external C-C order
                // when the senior functional path leaves this carbon child out.
                if !matches!(kind,BondKind::Single|BondKind::Double|BondKind::Triple) {return Ok(None);}
                let set=super::rooted_residue::component(graph,root,carbon,&allowed);
                if !accounted.is_disjoint(&set) {return Ok(None);}
                let Some(child)=super::rooted_residue::mapped_carbon_child(graph,carbon,root,&set,0)? else {return Ok(None);};
                if let SubstituentStructure::Acyl {plan}=&child.structure && !plan.chalcogen_acyl() {
                    groups.push(GroupAssignment {occurrence:FunctionalOccurrence::Carbonyl {carbon:plan.carbon().into(),oxygen:plan.oxygen().into()},role:GroupRole::AcylPrefix,parent_atom:carbon.clone()});
                }
                accounted.extend(set);substituents.push(child);
            }
        }
    }
    // P-68.3.1.1.2 (V3 p.748): a ketoxime on the numbered acid
    // component is a hydroxyimino prefix. A terminal imidic acid has
    // another heteroatom on this carbon and is handled independently.
    if matches!(principal_class,Some("acids"|"esters")) {
        for n in graph.atoms.iter().filter(|a|a.atomic_number==7) {
            let Some((super::functional_acyl::FunctionalAcylKind::Hydroxyimino,Some(o)))=
                super::imidic_site::terminal(graph,n) else {continue;};
            let Some((c,_))=neighbors(graph,&n.id).into_iter().find(|(_,k)|*k==BondKind::Double) else {continue;};
            if !parent.contains(c) || accounted.contains(&n.id) || accounted.contains(o) {continue;}
            if neighbors(graph,c).into_iter().filter(|(id,k)|*k==BondKind::Single &&
                graph.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6)).count()!=2 {continue;}
            accounted.insert(n.id.clone());
            accounted.insert(o.to_owned());
            substituents.push(SubstituentAttachment {parent_atom:c.into(),attachment_atom:n.id.clone(),
                structure:SubstituentStructure::Hydroxyimino {nitrogen:n.id.clone(),oxygen:o.into()}});
        }
    }
    // P-65.1.2.4/P-61.5.1. The numbered ring owns its direct
    // attachments. A remote residue has already claimed its own atoms.
    if family==ParentFamily::BenzoicParent && matches!(principal_class,Some("acids"|"esters"))
        && !nitro_sites.assign(&parent,&mut accounted,&mut substituents) {return Ok(None);}
    // P-65.1.5.1: localized subordinate acid ends on this
    // parent split into two independently numbered prefixes. Ordinary
    // O sites still use the shared hydroxy and carbonyl facts below.
    let mut terminal_oxo=BTreeSet::new();
    if principal_class==Some("acids") {
        for carbon in &path {
            let site=if let Some([double,single,t])=crate::chemistry::peroxy_chalcogens(graph,carbon)
                && matches!((single.atomic_number,t.atomic_number),(8,16)|(16,8)) {
                if [double,single,t].iter().any(|a|accounted.contains(&a.id)){continue;}
                accounted.insert(t.id.clone());
                accounted.insert(single.id.clone());
                substituents.push(SubstituentAttachment{parent_atom:carbon.clone(),attachment_atom:single.id.clone(),
                    structure:SubstituentStructure::PeroxyArm{proximal:single.id.clone(),distal:t.id.clone(),proximal_z:single.atomic_number}});
                crate::chemistry::TerminalChalcogens{double,single}
            }else{
                let Some(site)=crate::chemistry::terminal_chalcogens(graph,carbon) else {continue;};
                if site.double.atomic_number==8&&site.single.atomic_number==8 {continue;}
                if accounted.contains(&site.double.id)||accounted.contains(&site.single.id){continue;}
                site
            };
            if site.double.atomic_number!=8 {
                let kind=match site.double.atomic_number {
                    16=>super::functional_acyl::FunctionalAcylKind::Thio,
                    34=>super::functional_acyl::FunctionalAcylKind::Seleno,
                    52=>super::functional_acyl::FunctionalAcylKind::Telluro,_=>unreachable!(),
                };
                accounted.insert(site.double.id.clone());
                substituents.push(SubstituentAttachment {parent_atom:carbon.clone(),attachment_atom:site.double.id.clone(),
                    structure:SubstituentStructure::Chalcogenylidene {atom:site.double.id.clone(),kind}});
            } else {terminal_oxo.insert(site.double.id.clone());}
            if site.single.atomic_number!=8 && !accounted.contains(&site.single.id) {
                accounted.insert(site.single.id.clone());
                substituents.push(SubstituentAttachment {parent_atom:carbon.clone(),attachment_atom:site.single.id.clone(),
                    structure:SubstituentStructure::ChalcogenHydride {atom:site.single.id.clone(),atomic_number:site.single.atomic_number}});
            }
        }
    }
    for fact in &facts {
        match fact {
            FunctionalOccurrence::Carbonyl {carbon,oxygen}
                if parent.contains(carbon) && !excluded.contains(oxygen)
                    && (matches!(principal_class,Some("nitriles"|"acids"|"esters"|"amides"|"aldehydes"))
                        // P-29.3.2/P-65.6: actual organyl free valences
                        // are fixed in the local alcohol reference; a C=O
                        // remains an oxo prefix under the complete ester class.
                        ||matches!(context,ParentRoleContext::FunctionalPrefix(scope)if scope.role==GroupRole::PrincipalAlcohol)) => {
                // P-41/P-65.1.2.4/P-66.5.2: lower aldehyde/ketone C=O
                // retains its real oxygen; principal acid/ester O is excluded.
                // P-41/P-65.1.7.2.4: for a senior acid (including a
                // restored acyl site), an incorporated terminal C(=O)X
                // contributes separate halo and oxo prefixes. Require the
                // actual terminal halogen fact and the parent C-C bond.
                let adjacent = neighbors(graph, carbon);
                let halo_end = principal_class == Some("acids") && adjacent.len() == 3
                    && adjacent.iter().any(|(id,k)| *k == BondKind::Single && parent.contains(*id))
                    && facts.iter().any(|f| matches!(f,
                        FunctionalOccurrence::Halogen { carbon: c, atomic_number: 9|17|35|53, .. } if c == carbon));
                if !halo_end && !terminal_oxo.contains(oxygen) && adjacent.iter().any(|(id,_)|*id!=oxygen
                    && graph.atoms.iter().any(|a|a.id==*id && !matches!(a.atomic_number,1|6)))
                    && !chalcogen_residue::aminooxy_carbonyl_site(graph,carbon,oxygen) {return Ok(None);}
                accounted.insert(oxygen.clone());
                groups.push(GroupAssignment {occurrence:fact.clone(),role:GroupRole::OxoPrefix,parent_atom:carbon.clone()});
                substituents.push(SubstituentAttachment {parent_atom:carbon.clone(),attachment_atom:oxygen.clone(),
                    structure:SubstituentStructure::Oxo {oxygen:oxygen.clone()}});
            }
            FunctionalOccurrence::HalogenChalcogen {
                carbon,
                halogen,
                ligands,
            } if parent.contains(carbon) => {
                // P-61.3.2.3/P-67.1.4.5/Table 5.1: this is always a
                // prefix; every real ligand atom is part of its attachment.
                accounted.insert(halogen.clone());
                accounted.extend(ligands.iter().cloned());
                substituents.push(SubstituentAttachment {
                    parent_atom: carbon.clone(),
                    attachment_atom: halogen.clone(),
                    structure: SubstituentStructure::HalogenChalcogen {
                        halogen: halogen.clone(),
                        ligands: ligands.clone(),
                    },
                });
            }
            FunctionalOccurrence::Halogen {
                carbon,
                atom,
                atomic_number,
            } if parent.contains(carbon) => {
                if neighbors(graph, atom).len() != 1 {
                    return Ok(None);
                }
                accounted.insert(atom.clone());
                substituents.push(SubstituentAttachment {
                    parent_atom: carbon.clone(),
                    attachment_atom: atom.clone(),
                    structure: SubstituentStructure::Halogen {
                        atomic_number: *atomic_number,
                        atom: atom.clone(),
                    },
                });
            }
            FunctionalOccurrence::Amino {
                attached_atom,
                nitrogen,
            } if parent.contains(attached_atom) && !excluded.contains(nitrogen) => {
                // P-41/P-62.2.3: an actual NH2 remains subordinate to acid,
                // ester or alcohol; it is not a second principal suffix.
                if groups
                    .first()
                    .is_none_or(|g| g.role == GroupRole::PrincipalAmine && ionic_nitrogens.is_none())
                {
                    return Ok(None);
                }
                accounted.insert(nitrogen.clone());
                groups.push(GroupAssignment {
                    occurrence: fact.clone(),
                    role: GroupRole::AminoPrefix,
                    parent_atom: attached_atom.clone(),
                });
                substituents.push(SubstituentAttachment {
                    parent_atom: attached_atom.clone(),
                    attachment_atom: nitrogen.clone(),
                    structure: SubstituentStructure::Amino {
                        nitrogen: nitrogen.clone(),
                    },
                });
            }
            FunctionalOccurrence::Hydroxy { carbon, oxygen }
                if parent.contains(carbon) && !excluded.contains(oxygen) =>
            {
                // P-41/P-63.1.2: a separate OH remains a hydroxy prefix; the acid
                // OH already consumed above must not become a second group.
                if groups
                    .first()
                    .is_none_or(|g| g.role == GroupRole::PrincipalAlcohol && ionic_oxygen.is_none()
                        && !matches!(context,ParentRoleContext::FunctionalPrefix(scope) if scope.role==GroupRole::PrincipalAlcohol))
                {
                    return Ok(None);
                }
                accounted.insert(oxygen.clone());
                groups.push(GroupAssignment {
                    occurrence: fact.clone(),
                    role: GroupRole::HydroxyPrefix,
                    parent_atom: carbon.clone(),
                });
                substituents.push(SubstituentAttachment {
                    parent_atom: carbon.clone(),
                    attachment_atom: oxygen.clone(),
                    structure: SubstituentStructure::Hydroxy {
                        oxygen: oxygen.clone(),
                    },
                });
            }
            _ => (),
        }
    }
    if accounted.len() != graph.atoms.len() {
        return Ok(None);
    }
    // P-65.1.8/P-65.2: halogen replacement at the formyl hydrogen changes the
    // applicable carbonic-acid derivative family; it is not a substituted formic PIN.
    if family == ParentFamily::SaturatedCarbonChain
        && path.len() == 1
        && suffix_carbon.is_some()
        && substituents
            .iter()
            .any(|s| !matches!(s.structure, SubstituentStructure::Hydrocarbyl { .. }))
    {
        return Ok(None);
    }
    // P-62/P-63/P-65: validate exact supported valences (including aromatic carbon)
    // after topology recognition. Bad chemistry in this domain is not a route miss.
    for atom in &graph.atoms {
        let ns = neighbors(graph, &atom.id);
        let aromatic = ns.iter().filter(|(_, k)| *k == BondKind::Aromatic).count();
        let valence = ns
            .iter()
            .map(|(_, k)| match k {
                BondKind::Single => 2,
                BondKind::Double => 4,
                BondKind::Triple => 6,
                BondKind::Aromatic => 3,
                _ => 100,
            })
            .sum::<usize>()
            + 2 * usize::from(atom.implicit_hydrogens);
        let expected = match atom.atomic_number {
            6 | 14 => 8,
            // P-61.5.1: NitroSites already proved the complete
            // C-N(+)(=O)-O(-) group, including the charged sites.
            7 if atom.formal_charge==1 => 8,
            8 if atom.formal_charge== -1 => 2,
            7 => 6,
            8 | 16 | 34 | 52 => 4,
            9 | 17 | 35 | 53 => substituents
                .iter()
                .find_map(|s| match &s.structure {
                    SubstituentStructure::HalogenChalcogen { halogen, ligands }
                        if *halogen == atom.id =>
                    {
                        Some(2 + 4 * ligands.len())
                    }
                    _ => None,
                })
                .unwrap_or(2),
            _ => 2,
        };
        if valence != expected || (aromatic != 0 && aromatic != 2) {
            return Err(NamingFailure::InvalidInput {
                message: format!("unsupported valence at mapped atom {}", atom.id),
            });
        }
    }
    let make = |path: Vec<String>| MappedNamePlan {
        graph: graph.clone(),
        family,
        numbering: path
            .into_iter()
            .enumerate()
            .map(|(i, atom)| AtomLocant {
                atom,
                locant: Locant::Arabic(i + 1),
            })
            .collect(),
        groups: groups.clone(),
        substituents: substituents.clone(),
        selection: SelectionState::Unique,
        parent_steps:vec![],
            preferred_issues:vec![],
            p45_general_maps:vec![],repeated_alcohol:None,
    };
    // P-62.2.3/P-16: validate each typed child realization before the
    // otherwise infallible numbering-key construction uses its citation word.
    for s in &substituents {
        if let SubstituentStructure::SubstitutedAmino { children, .. } = &s.structure {
            MappedNamePlan::substituted_amino_word(children)?;
        }
    }
    let mut reverse = path.clone();
    if matches!(
        family,
        ParentFamily::BenzoicParent | ParentFamily::BenzamideParent | ParentFamily::AnilineParent | ParentFamily::PhenolParent
    ) {
        reverse[1..].reverse();
    } else {
        reverse.reverse();
    }
    let mut candidates = vec![make(path.clone())];
    if reverse != path {
        candidates.push(make(reverse));
    }
    // P-14.4/P-62.2.4: a polyamine benzene has no retained fixed site1.
    // Enumerate the12 traversals of this actual adjacency-derived six-cycle.
    if matches!(family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing|ParentFamily::UnsaturatedCarbonRing) {
        candidates.clear();
        for offset in 0..path.len() {
            let mut cycle = path.clone();
            cycle.rotate_left(offset);
            candidates.push(make(cycle.clone()));
            cycle[1..].reverse();
            candidates.push(make(cycle));
        }
    }
    candidates.sort_by_key(MappedNamePlan::numbering_key);
    let mut selected = candidates.remove(0);
    let tied = candidates
        .iter()
        .filter(|p| p.numbering_key() == selected.numbering_key())
        .collect::<Vec<_>>();
    if !tied.is_empty() {
        if tied
            .iter()
            .any(|p| !super::rooted_residue::numbered_graph_equivalent(&selected.graph,
                &selected.numbering.iter().map(|n|n.atom.clone()).collect::<Vec<_>>(),
                &p.numbering.iter().map(|n|n.atom.clone()).collect::<Vec<_>>()))
        {
            return Err(NamingFailure::Ambiguous {
                message: "P-14.4 criteria leave nonequivalent mapped parent candidates".into(),
            });
        }
        selected.selection = SelectionState::SymmetryEquivalent {
            candidates: tied.len() + 1,
        };
    }
    Ok(Some(NameConstructionPlan {
        structure: Some(selected),
        stereodescriptors: vec![],
        prefixes: vec![],
        parent: String::new(),
        unsaturation: None,
        suffix: None,
    }))
}

fn plan_acyclic_ether(
    graph: &ChemicalGraphV1,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    // P-51.4.1.1/P-63.2.4.1: this migrated substitutive domain has one or
    // two isolated ether O atoms, no principal characteristic group, an
    // unbranched saturated carbon runs, and terminal alkoxy residues.
    // More complex recursive residues remain a distinct unimplemented domain.
    if graph
        .atoms
        .iter()
        .any(|a| !matches!(a.atomic_number, 6 | 8))
        || graph.bonds.iter().any(|b| b.kind != BondKind::Single)
        || graph.bonds.len() + 1 != graph.atoms.len()
    {
        return Ok(None);
    }
    // P-51.1.1/P-51.2.2: ordinary ethers are not a functional-class PIN
    // exception. This policy is the same one used in candidate comparison.
    if super::preferred::p51_functional_class_is_preferred("ethers") {
        return Err(NamingFailure::Unsupported {
            feature: "functional-class ether construction is not represented by this plan".into(),
            rule_area: "P-51.1.1".into(),
        });
    }
    let oxygen = graph
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 8)
        .collect::<Vec<_>>();
    if !(1..=2).contains(&oxygen.len()) {
        return Ok(None);
    }
    let by_id = graph
        .atoms
        .iter()
        .map(|a| (a.id.as_str(), a))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &graph.atoms {
        let ns = neighbors(graph, &atom.id);
        // Count only C-C neighbours when testing a carbon run.
        // One internal ether or two geminal O sites can be present.
        if atom.atomic_number == 6
            && ns.iter().filter(|(id,_)| by_id[id].atomic_number == 6).count() > 2
        {
            return Ok(None);
        }
        if atom.atomic_number == 8
            && (ns.len() != 2 || ns.iter().any(|(id, _)| by_id[id].atomic_number != 6))
        {
            return Ok(None);
        }
        if ns.len() + usize::from(atom.implicit_hydrogens)
            != if atom.atomic_number == 6 { 4 } else { 2 }
        {
            return Err(NamingFailure::InvalidInput {
                message: format!("invalid saturated ether valence at {}", atom.id),
            });
        }
    }
    let mut unseen = graph
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<BTreeSet<_>>();
    let mut runs = Vec::new();
    while let Some(start) = unseen.iter().next().cloned() {
        let mut todo = vec![start];
        let mut members = BTreeSet::new();
        while let Some(id) = todo.pop() {
            if !members.insert(id.clone()) {
                continue;
            }
            unseen.remove(&id);
            for (next, _) in neighbors(graph, &id) {
                if by_id[next].atomic_number == 6 {
                    todo.push(next.to_owned());
                }
            }
        }
        let Some(path) = chain(graph, &members) else {
            return Ok(None);
        };
        runs.push(path);
    }
    // P-44.3.2 then P-45.2.1. Two directly attached oxygens
    // on an acetal carbon give two prefixes. On a tied terminal
    // chain the entire remaining component gives only one.
    use crate::rules::{DecisionCriterion, run_decision_program};
    let choices = runs.iter().map(|path| {
        let attached = oxygen.iter().filter(|o| neighbors(graph,&o.id).iter()
            .any(|(c,_)| path.iter().any(|x| x == c))).count();
        (path, attached)
    }).collect::<Vec<_>>();
    let outcome = run_decision_program(&choices, &[
        DecisionCriterion { rule_id: "en.iupac2013.p44.3.2", compare: |a,b| b.0.len().cmp(&a.0.len()) },
        DecisionCriterion { rule_id: "en.iupac2013.p45.2.1", compare: |a,b| b.1.cmp(&a.1) },
    ]).map_err(|message| NamingFailure::Internal {message})?;
    let parents = outcome.winners.iter().map(|v| v.0);
    let mut candidates = Vec::new();
    for parent in parents {
        let mut substituents = Vec::new();
        let mut accounted = parent.iter().cloned().collect::<BTreeSet<_>>();
        for atom in &oxygen {
            let ns = neighbors(graph, &atom.id);
            let Some((attachment, _)) = ns.iter().find(|(id, _)| parent.iter().any(|p| p == id))
            else {
                return Ok(None);
            };
            let other = ns.iter().find(|(id, _)| id != attachment).unwrap().0;
            let Some(residue) = runs.iter().find(|p| p.iter().any(|id| id == other)) else {
                return Ok(None);
            };
            let mut residue = residue.clone();
            if residue.last().map(String::as_str) == Some(other) {
                residue.reverse();
            }
            if residue.first().map(String::as_str) != Some(other) {
                return Ok(None);
            }
            accounted.insert(atom.id.clone());
            accounted.extend(residue.clone());
            if residue.len() > 4 {
                let allowed = residue.iter().cloned().collect();
                let Some(child) = chalcogen_residue::attachment(graph,attachment,&atom.id,&allowed,0)?
                    else {return Ok(None)};
                if let Some(issue) = substituent_preferred_issue(&child) { return Err(issue); }
                substituents.push(child);
                continue;
            }
            substituents.push(SubstituentAttachment {
                parent_atom: (*attachment).to_owned(),
                attachment_atom: atom.id.clone(),
                structure: SubstituentStructure::Alkoxy {
                    oxygen: atom.id.clone(),
                    atoms: residue,
                },
            });
        }
        if accounted.len() != graph.atoms.len() {
            return Ok(None);
        }
        for reverse in [false, true] {
            let mut path = (*parent).clone();
            if reverse {
                path.reverse();
            }
            candidates.push(MappedNamePlan {
                graph: graph.clone(),
                family: ParentFamily::SaturatedCarbonChain,
                numbering: path
                    .into_iter()
                    .enumerate()
                    .map(|(i, atom)| AtomLocant {
                        atom,
                        locant: Locant::Arabic(i + 1),
                    })
                    .collect(),
                groups: vec![],
                substituents: substituents.clone(),
                selection: SelectionState::Unique,
                parent_steps:outcome.steps.clone(),
            preferred_issues:vec![],
            p45_general_maps:vec![],repeated_alcohol:None,
            });
        }
    }
    candidates.sort_by_key(MappedNamePlan::numbering_key);
    let mut selected = candidates.remove(0);
    let tied = candidates
        .iter()
        .filter(|p| p.numbering_key() == selected.numbering_key())
        .collect::<Vec<_>>();
    if tied
        .iter()
        .any(|p| p.equivalent_pattern() != selected.equivalent_pattern())
    {
        return Err(NamingFailure::Ambiguous {
            message: "ether parent criteria leave non-equivalent mapped candidates".into(),
        });
    }
    if !tied.is_empty() {
        selected.selection = SelectionState::SymmetryEquivalent {
            candidates: tied.len() + 1,
        };
    }
    Ok(Some(NameConstructionPlan {
        structure: Some(selected),
        stereodescriptors: vec![],
        prefixes: vec![],
        parent: String::new(),
        unsaturation: None,
        suffix: None,
    }))
}

// P-61.3.2.1: parent eligibility is a chemical family rule, not a name table.
pub(crate) const MONONUCLEAR_HALOGEN_ELEMENTS: [u8; 10] = [5, 13, 31, 49, 81, 14, 32, 50, 82, 83];

// P-61.3.2.1/.2/P-41: this standard heterohydride owner covers ordinary
// carbon/ether/halo prefixes. A suffix-bearing or unrepresented local class
// must retain its own parent selection rather than inherit this one.
pub(crate) fn mononuclear_prefix_only_domain(g:&ChemicalGraphV1)->bool {
    functional_occurrences(g).is_ok_and(|facts|facts.iter().all(|f|matches!(f,
        FunctionalOccurrence::DivalentChalcogenBridge {..}|FunctionalOccurrence::Halogen {..})))
}
pub(crate) fn mononuclear_halogen_parent(
    z: u8,
) -> Option<super::parent_hydrides::MononuclearHydride> {
    if !MONONUCLEAR_HALOGEN_ELEMENTS.contains(&z) {
        return None;
    }
    Some(super::parent_hydrides::standard_mononuclear_hydride(
        super::parent_graph::element_from_atomic_number(z).ok()?,
    ))
}

// P-61.3.2.1/P-67.1.2.5.2/P-29.3.2.1: one parent atom, terminal standard
// halogens, and endpoint unbranched saturated carbon residues. The parent is
// unique by topology; no spelling/first-success comparison chooses it.
pub(crate) fn plan_mononuclear_halogen_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    crate::engine::validate_public_graph_semantics(graph)?;
    if graph.atoms.len() > 256
        || graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || !graph
            .free_valence_topology()
            .map_err(|message| NamingFailure::InvalidInput { message })?
            .sites
            .is_empty()
        || graph
            .atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    let centers = graph
        .atoms
        .iter()
        .filter_map(|a| mononuclear_halogen_parent(a.atomic_number).map(|p| (a, p)))
        .collect::<Vec<_>>();
    let [(center, parent)] = centers.as_slice() else {
        return Ok(None);
    };
    // P-21.1.2.1: lambda parents are outside this standard-hydride
    // generator. Their different bonding number is not itself bad chemistry.
    let parent_bonding = neighbors(graph, &center.id)
        .iter()
        .map(|(_, b)| match b {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => 100,
        })
        .sum::<usize>()
        + usize::from(center.implicit_hydrogens);
    if parent_bonding != usize::from(parent.hydrogen_count) {
        return Ok(None);
    }

    if !mononuclear_prefix_only_domain(graph) {return Ok(None);}
    let mut covered = BTreeSet::from([center.id.clone()]);
    let mut children = Vec::new();
    let mut halogen_count = 0;
    for (id, bond) in neighbors(graph, &center.id) {
        let atom = graph.atoms.iter().find(|a| a.id == id).unwrap();
        if matches!(atom.atomic_number, 9 | 17 | 35 | 53)
            && bond == BondKind::Single
            && neighbors(graph, id).len() == 1
            && atom.implicit_hydrogens == 0
        {
            covered.insert(id.to_owned());
            halogen_count += 1;
            children.push(SubstituentAttachment {
                parent_atom: center.id.clone(),
                attachment_atom: id.into(),
                structure: SubstituentStructure::Halogen {
                    atomic_number: atom.atomic_number,
                    atom: id.into(),
                },
            });
            continue;
        }
        if atom.atomic_number != 6
            || !matches!(bond, BondKind::Single | BondKind::Double | BondKind::Triple)
        {
            return Ok(None);
        }
        let mut residue = BTreeSet::new();
        let mut pending = vec![id.to_owned()];
        while let Some(next) = pending.pop() {
            if next == center.id || !residue.insert(next.clone()) {
                continue;
            }
            pending.extend(
                neighbors(graph, &next)
                    .into_iter()
                    .filter(|(a, _)| *a != center.id)
                    .map(|(a, _)| a.to_owned()),
            );
        }
        if !covered.is_disjoint(&residue)
            || residue
                .iter()
                .map(|a| {
                    neighbors(graph, a)
                        .iter()
                        .filter(|(n, _)| *n == center.id)
                        .count()
                })
                .sum::<usize>()
                != 1
        {
            return Ok(None);
        }
        // P-61.3.2.1/P-29/P-46/P-63.2.2: use the same complete typed
        // single-bond carbon child as organic and N consumers. Cyclic and
        // higher-order parent operations retain their existing owners below.
        if bond==BondKind::Single {
            if let Some(child)=super::rooted_residue::carbon_child(graph,&center.id,id,&residue,0)? {
                covered.extend(residue);children.push(child);continue;
            }
        }
        let carbons = residue
            .iter()
            .filter(|id| {
                graph
                    .atoms
                    .iter()
                    .find(|a| &a.id == *id)
                    .unwrap()
                    .atomic_number
                    == 6
            })
            .cloned()
            .collect::<BTreeSet<_>>();
        let Some(mut path) = chain(graph, &carbons) else {
            // P-57.1.5.2/P-29.6.1: recognize the retained phenyl group
            // from its complete real cycle and one parent attachment.
            if bond == BondKind::Single && residue == carbons {
                if let Some(ring) = benzene_cycle(graph, &carbons, id) {
                    covered.extend(residue);
                    children.push(SubstituentAttachment {
                        parent_atom: center.id.clone(),
                        attachment_atom: id.into(),
                        structure: SubstituentStructure::Phenyl { atoms: ring },
                    });
                    continue;
                }
            }
            return Ok(None);
        };
        if path.last().is_some_and(|a| a == id) {
            path.reverse();
        }
        let mut branches = Vec::new();
        for leaf in residue.difference(&carbons) {
            let a = graph.atoms.iter().find(|a| &a.id == leaf).unwrap();
            let ns = neighbors(graph, leaf);
            if !matches!(a.atomic_number, 9 | 17 | 35 | 53)
                || a.implicit_hydrogens != 0
                || ns.len() != 1
                || ns[0].1 != BondKind::Single
                || !carbons.contains(ns[0].0)
            {
                return Ok(None);
            }
            branches.push(SubstituentAttachment {
                parent_atom: ns[0].0.into(),
                attachment_atom: leaf.clone(),
                structure: SubstituentStructure::Halogen {
                    atomic_number: a.atomic_number,
                    atom: leaf.clone(),
                },
            });
        }
        // P-29.3.2.2: compare actual attachment before the halo prefixes;
        // neither endpoint storage order nor a closed-hydrocarbon key suffices.
        let key=|path:&[String]| {
            let root=path.iter().position(|a|a==id).expect("root belongs to chain")+1;
            let prefixes=branches.iter().map(|b| {
                let SubstituentStructure::Halogen {atomic_number,..}=b.structure else {unreachable!("validated halo leaf")};
                Substituent {locant:path.iter().position(|a|a==&b.parent_atom).unwrap()+1,
                    base_name:halogen_word(atomic_number).into(),alphabet_key:halogen_word(atomic_number).into(),complex:false}
            }).collect::<Vec<_>>();carbon_attachment_numbering_key(root,&prefixes)
        };
        let mut reversed=path.clone();reversed.reverse();if key(&reversed)<key(&path){path=reversed;}
        covered.extend(residue);
        children.push(SubstituentAttachment {
            parent_atom: center.id.clone(),
            attachment_atom: id.into(),
            structure: SubstituentStructure::Hydrocarbyl {
                atoms: path,
                parent_multiple_bonds: vec![],
                branches,
                order: match bond {
                    BondKind::Single => FreeValenceOrderV1::Single,
                    BondKind::Double => FreeValenceOrderV1::Double,
                    BondKind::Triple => FreeValenceOrderV1::Triple,
                    _ => unreachable!(),
                },
            },
        });
    }
    if halogen_count == 0 || covered.len() != graph.atoms.len() {
        return Ok(None);
    }
    // P-14.1.2/P-21.1.1: exact ordinary valence after complete topology accounting.
    for a in &graph.atoms {
        let bonded = neighbors(graph, &a.id)
            .iter()
            .map(|(_, b)| match b {
                BondKind::Single => 2,
                BondKind::Double => 4,
                BondKind::Triple => 6,
                BondKind::Aromatic => 3,
                _ => 100,
            })
            .sum::<usize>();
        let capacity = if a.id == center.id {
            usize::from(parent.hydrogen_count)
        } else {match a.atomic_number {
            6=>4,7=>3,8|16|34|52=>2,9|17|35|53=>1,_=>return Ok(None),
        }};
        if bonded + 2 * usize::from(a.implicit_hydrogens) != 2 * capacity {
            return Err(NamingFailure::InvalidInput {
                message: format!("invalid valence at mononuclear mapped atom {}", a.id),
            });
        }
    }
    Ok(Some(NameConstructionPlan {
        structure: Some(MappedNamePlan {
            graph: graph.clone(),
            family: ParentFamily::MononuclearHydride {
                atomic_number: center.atomic_number,
            },
            numbering: vec![AtomLocant {
                atom: center.id.clone(),
                locant: Locant::Arabic(1),
            }],
            groups: vec![],
            substituents: children,
            selection: SelectionState::Unique,
        parent_steps:vec![],
            preferred_issues:vec![],
            p45_general_maps:vec![],repeated_alcohol:None,
        }),
        stereodescriptors: vec![],
        prefixes: vec![],
        parent: String::new(),
        unsaturation: None,
        suffix: None,
    }))
}

// P-21.2.2/P-61.3.2/P-68.3.2.1: homogeneous standard-valence chains,
// excluding N/chalcogen halides and any acid-bearing or carbon-bearing graph.
// Expanding this eligibility needs the corresponding class-priority algorithm.
pub(crate) const HOMOGENEOUS_HALIDE_ELEMENTS: [u8; 8] = [14, 32, 50, 82, 15, 33, 51, 83];

impl MappedNamePlan {
    // P-14.3.4.2(b)/.5: omission is proved from parent topology and complete
    // uniform substitution, not simply the absence of a found alternative.
    fn homogeneous_omits_locants(&self) -> bool {
        (self.numbering.len()==2 && self.substituents.len()==1)
        || (!self.substituents.is_empty()
            && self.graph.atoms.iter().all(|a| a.implicit_hydrogens==0)
            && self.substituents.iter().all(|s| s.structure==self.substituents[0].structure
                || matches!((&s.structure,&self.substituents[0].structure),
                    (SubstituentStructure::Halogen{atomic_number:a,..},SubstituentStructure::Halogen{atomic_number:b,..}) if a==b)))
    }
    // P-21.2.2/P-14.4(f,g)/P-61.3.2: only final realization uses text.
    fn render_homogeneous_halide(&self, z: u8) -> Result<NamingResult, NamingFailure> {
        let e = super::parent_graph::element_from_atomic_number(z).unwrap();
        let parent = super::parent_hydrides::homogeneous_acyclic_parent(e, self.numbering.len())
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        let subs = self
            .substituents
            .iter()
            .map(|s| {
                let SubstituentStructure::Halogen { atomic_number, .. } = s.structure else {
                    unreachable!()
                };
                let word = halogen_word(atomic_number).to_string();
                Substituent {
                    locant: self.locant(&s.parent_atom),
                    base_name: word.clone(),
                    alphabet_key: word,
                    complex: false,
                }
            })
            .collect::<Vec<_>>();
        let groups = group_substituents(&subs);
        let omit = self.homogeneous_omits_locants();
        let mut parts = Vec::new();
        for group in groups {
            let mut text = render_prefix_groups(std::slice::from_ref(&group))
                .ok_or_else(|| unsupported("homogeneous chain prefix multiplicity"))?;
            if omit {
                text = text.split_once('-').unwrap().1.into();
            }
            parts.push(text);
        }
        Ok(NamingResult {
            name: format!("{}{parent}", parts.join("-")),
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: vec![
                decision(
                    "P-21.2.2",
                    "constructed the mapped homogeneous standard-valence chain",
                ),
                decision(
                    "P-14.4",
                    "compared both real endpoint numberings by whole prefix locants then citation-order locants",
                ),
                decision(
                    "P-61.3.2",
                    "applied halogen prefixes to the qualified carbon-free homogeneous parent without acid-class competitors",
                ),
                decision(
                    "P-12.2",
                    "kept this carbon-free parent derivative preselected rather than an organic PIN",
                ),
            ],
            warnings: vec![],
        })
    }
}

// P-21.2.2/P-14.4: adjacency establishes the chain; a storage permutation
// never becomes an alternative chemical numbering.
pub(crate) fn plan_homogeneous_halogen_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<NameConstructionPlan>, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    crate::engine::validate_public_graph_semantics(graph)?;
    // P-12.4/P-21.1.2/P-41: preserve unsupported descriptors and class domains.
    if graph.atoms.len() > 256
        || graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph
            .atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
        || !graph
            .free_valence_topology()
            .map_err(|message| NamingFailure::InvalidInput { message })?
            .sites
            .is_empty()
        || graph.bonds.iter().any(|b| b.kind != BondKind::Single)
    {
        return Ok(None);
    }
    let centers = graph
        .atoms
        .iter()
        .filter(|a| HOMOGENEOUS_HALIDE_ELEMENTS.contains(&a.atomic_number))
        .collect::<Vec<_>>();
    if centers.len() < 2 {
        return Ok(None);
    }
    let z = centers[0].atomic_number;
    if centers.iter().any(|a| a.atomic_number != z) {
        return Ok(None);
    }
    let capacity = super::parent_hydrides::standard_mononuclear_hydride(
        super::parent_graph::element_from_atomic_number(z).unwrap(),
    )
    .hydrogen_count as usize;
    let ids = centers
        .iter()
        .map(|a| a.id.as_str())
        .collect::<BTreeSet<_>>();
    let mut children = Vec::new();
    for a in &graph.atoms {
        let ns = neighbors(graph, &a.id);
        if ids.contains(a.id.as_str()) {
            // P-21.1.2: a different bonding number belongs to lambda scope,
            // and is not evidence that the graph itself is invalid.
            if ns.len() + a.implicit_hydrogens as usize != capacity {
                return Ok(None);
            }
            if ns.iter().filter(|(id, _)| ids.contains(id)).count() > 2 {
                return Ok(None);
            }
        } else {
            // P-61.3.2: every nonparent atom must be an actual terminal halo.
            if !matches!(a.atomic_number, 9 | 17 | 35 | 53)
                || ns.len() != 1
                || a.implicit_hydrogens != 0
                || !ids.contains(ns[0].0)
            {
                return Ok(None);
            }
            children.push(SubstituentAttachment {
                parent_atom: ns[0].0.into(),
                attachment_atom: a.id.clone(),
                structure: SubstituentStructure::Halogen {
                    atomic_number: a.atomic_number,
                    atom: a.id.clone(),
                },
            });
        }
    }
    if children.is_empty() {
        return Ok(None);
    }
    let ends = centers
        .iter()
        .filter(|a| {
            neighbors(graph, &a.id)
                .iter()
                .filter(|(id, _)| ids.contains(id))
                .count()
                == 1
        })
        .collect::<Vec<_>>();
    if ends.len() != 2 {
        return Ok(None);
    }
    let mut chain = vec![ends[0].id.clone()];
    loop {
        let next = neighbors(graph, chain.last().unwrap())
            .into_iter()
            .find(|(id, _)| ids.contains(id) && !chain.iter().any(|a| a == id));
        match next {
            Some((id, _)) => chain.push(id.into()),
            None => break,
        }
    }
    if chain.len() != centers.len() {
        return Ok(None);
    }
    // P-14.4(f): all locants first. P-14.4(g): prefix citation order
    // resolves any remaining difference, never atom id or output-string order.
    let key = |path: &[String]| {
        let mut all = Vec::new();
        let mut cited = std::collections::BTreeMap::<String, Vec<usize>>::new();
        for s in &children {
            let loc = path.iter().position(|id| id == &s.parent_atom).unwrap() + 1;
            let SubstituentStructure::Halogen { atomic_number, .. } = s.structure else {
                unreachable!()
            };
            all.push(loc);
            cited
                .entry(halogen_word(atomic_number).into())
                .or_default()
                .push(loc);
        }
        all.sort_unstable();
        let mut secondary = Vec::new();
        for v in cited.values_mut() {
            v.sort_unstable();
            secondary.extend(v.iter().copied());
        }
        (all, secondary)
    };
    let reverse = chain.iter().rev().cloned().collect::<Vec<_>>();
    let a = key(&chain);
    let b = key(&reverse);
    let selection = if a == b {
        SelectionState::SymmetryEquivalent { candidates: 2 }
    } else {
        SelectionState::Unique
    };
    if b < a {
        chain = reverse
    }
    Ok(Some(NameConstructionPlan {
        structure: Some(MappedNamePlan {
            graph: graph.clone(),
            family: ParentFamily::HomogeneousHydride { atomic_number: z },
            numbering: chain
                .into_iter()
                .enumerate()
                .map(|(i, atom)| AtomLocant {
                    atom,
                    locant: Locant::Arabic(i + 1),
                })
                .collect(),
            groups: vec![],
            substituents: children,
            selection,
            parent_steps:vec![],
            preferred_issues:vec![],
            p45_general_maps:vec![],repeated_alcohol:None,
        }),
        stereodescriptors: vec![],
        prefixes: vec![],
        parent: String::new(),
        unsaturation: None,
        suffix: None,
    }))
}

impl MappedNamePlan {
    // P-63.8.1/P-72.2.2.2.2: the unsubstitutable retained parent is
    // C(CH3)3-OH in the private neutral reference, checked by actual adjacency.
    fn tert_butoxide_parent(&self,oxygen:&str)->bool {
        if self.graph.atoms.len()!=5 || self.groups.len()!=1 {return false;}
        let Some(group)=self.groups.iter().find(|g|g.role==GroupRole::PrincipalAlcohol
            && matches!(&g.occurrence,FunctionalOccurrence::Hydroxy {oxygen:site,..} if site==oxygen)) else {return false;};
        let Some(center)=self.graph.atoms.iter().find(|a|a.id==group.parent_atom) else {return false;};
        let adjacent=neighbors(&self.graph,&center.id);
        center.atomic_number==6&&center.implicit_hydrogens==0&&adjacent.len()==4
            && adjacent.iter().all(|(id,k)|*k==BondKind::Single && self.graph.atoms.iter().any(|a|a.id==*id
                && if a.id==oxygen {a.atomic_number==8&&a.implicit_hydrogens==1&&neighbors(&self.graph,id).len()==1}
                else {a.atomic_number==6&&a.implicit_hydrogens==3&&neighbors(&self.graph,id).len()==1}))
    }
    // P-72.2.2.2.2/P-63.8.1/.3/P-77.2.2: one structural eligibility
    // predicate serves both word formation and standalone name properties.
    // Remaining neutral hydroxy groups require the partial-polyol suffix.
    pub(crate) fn retained_alkoxide_root(&self, oxygen: &str) -> Option<&'static str> {
        if self.tert_butoxide_parent(oxygen) {return Some("tert-butoxide");}
        let principal = self.groups.iter().find(|g| {
            g.role == GroupRole::PrincipalAlcohol
                && matches!(&g.occurrence, FunctionalOccurrence::Hydroxy { oxygen: site, .. } if site == oxygen)
        })?;
        // P-63.8.1/P-72.2.2.2.2: the retained aromatic parent is
        // substitutable; partial-polyol parent selection is a separate join.
        if self.family==ParentFamily::PhenolParent && self.locant(&principal.parent_atom)==1
            && !self.groups.iter().any(|g|g.role==GroupRole::HydroxyPrefix) {return Some("phenoxide");}
        (self.family == ParentFamily::SaturatedCarbonChain
            && (1..=4).contains(&self.numbering.len())
            && self.locant(&principal.parent_atom) == 1
            && !self
                .groups
                .iter()
                .any(|g| g.role == GroupRole::HydroxyPrefix))
        .then(|| ["", "methoxide", "ethoxide", "propoxide", "butoxide"][self.numbering.len()])
    }

    // P-72.2.2.2.1/.2/P-63.8.1: functional suffix formation acts after
    // structural selection; no name string determines parent or attachment.
    pub(crate) fn render_oxygen_anion(
        &self,
        oxygen: &str,
        systematic: bool,
    ) -> Result<(String, Vec<RuleDecision>), NamingFailure> {
        let principal = self
            .groups
            .iter()
            .find(|g| g.role.is_principal())
            .ok_or_else(|| unsupported("no ionic suffix group"))?;
        let actual = match &principal.occurrence {
            FunctionalOccurrence::Carboxyl { hydroxy, .. } => hydroxy,
            FunctionalOccurrence::Hydroxy { oxygen, .. } => oxygen,
            _ => {
                return Err(unsupported(
                    "ionic suffix outside oxygen acid/alcohol groups",
                ));
            }
        };
        if actual != oxygen {
            return Err(unsupported(
                "deprotonated site is not the selected principal group",
            ));
        }
        let named = self.render()?;
        if principal.role == GroupRole::PrincipalAcid {
            if systematic {
                // P-12.1/P-65.6.1: select the actual systematic acid basis;
                // its general/selected status is determined after construction.
                let alternative = match (self.family, self.numbering.len()) {
                    (ParentFamily::BenzoicParent, _) => Some("benzenecarboxylate"),
                    (ParentFamily::SaturatedCarbonChain, 1) => Some("methanoate"),
                    (ParentFamily::SaturatedCarbonChain, 2) => Some("ethanoate"),
                    _ => None,
                };
                if let Some(base) = alternative {
                    // P-14.3.4.6 is not restricted to retained names. This
                    // explicit-locant general form is our current spelling
                    // choice, not proof an omitted-locant systematic input is
                    // illegal. Its wider inverse grammar remains unimplemented.
                    let prefix = self.render_mapped_prefix_groups(&group_substituents(&self.prefixes()))?;
                    return Ok((format!("{prefix}{base}"), named.decisions));
                }
            }
            let root = named
                .name
                .strip_suffix("ic acid")
                .ok_or_else(|| unsupported("carboxylic acid suffix"))?;
            return Ok((format!("{root}ate"), named.decisions));
        }
        if principal.role != GroupRole::PrincipalAlcohol {
            return Err(unsupported("ionic suffix class"));
        }
        // P-63.8.1: the unsubstitutable isopropoxide root remains a
        // general retained alternative; it never replaces the preferred suffix.
        if systematic
            && self.family == ParentFamily::SaturatedCarbonChain
            && self.numbering.len() == 3
            && self.locant(&principal.parent_atom) == 2
            && self.substituents.is_empty()
            && self.groups.len() == 1
        {
            return Ok(("isopropoxide".into(), named.decisions));
        }
        // P-63.8.3: partial polyol salts use the substitutive anion suffix.
        if let Some(root) = (!systematic)
            .then(|| self.retained_alkoxide_root(oxygen))
            .flatten()
        {
            // P-63.8.1: the three methyl arms are part of this complete
            // retained parent; they must not be recited as extra prefixes.
            if self.tert_butoxide_parent(oxygen) {return Ok((root.into(),named.decisions));}
            let groups = group_substituents(&self.prefixes());
            let prefix = if self.numbering.len() == 1 {
                groups
                    .iter()
                    .map(|g| {
                        self.render_mapped_prefix_groups(std::slice::from_ref(g))
                            .map(|s| s.split_once('-').unwrap().1.to_owned())
                    })
                    .collect::<Result<Vec<_>,_>>()?
                    .join("")
            } else {
                self.render_mapped_prefix_groups(&groups)?
            };
            Ok((format!("{prefix}{root}"), named.decisions))
        } else {
            Ok((format!("{}ate", named.name), named.decisions))
        }
    }
}

impl MappedNamePlan {
    // P-73.1.2.1/P-62.2.4: actual multiple cationic characteristic
    // groups share the existing parent/role/numbering realization.
    pub(crate) fn render_polyaminium(
        &self,
        nitrogens: &[String],
    ) -> Result<NamingResult, NamingFailure> {
        let sites = self
            .groups
            .iter()
            .filter(|g| g.role == GroupRole::PrincipalAmine)
            .collect::<Vec<_>>();
        if nitrogens.len()<2 || sites.len()!=nitrogens.len() || sites.iter().any(|g|
            !matches!(&g.occurrence,FunctionalOccurrence::Amino{nitrogen,..} if nitrogens.contains(nitrogen))) {
            return Err(unsupported("polycation sites differ from mapped principal N occurrences"));
        }
        let mut result = self.render_with_n_context(&[], Some(nitrogens), None)?;
        result.kind = NameKind::Preferred;
        result.decisions.push(decision(
            "P-73.1.2.1",
            "formed cumulative aminium suffixes at every actual mapped protonated N site",
        ));
        result.decisions.push(decision("P-16.3.5","used complex multiplication for the cumulative cationic suffix, independent of component counts"));
        Ok(result)
    }

    // P-73.1.2.1/Table7.4: modify the actual mapped amine suffix, not an
    // arbitrary final substring or whole-molecule answer. This private reference
    // remains neutral; the ionic plan retains the original N(+1)/H3 graph.
    pub(crate) fn render_aminium_with_substituents(
        &self,
        nitrogen: &str,
        children: &[SubstituentAttachment],
    ) -> Result<NamingResult, NamingFailure> {
        if !self.groups.iter().any(|g| g.role == GroupRole::PrincipalAmine
            && matches!(&g.occurrence, FunctionalOccurrence::Amino { nitrogen: n, .. } if n == nitrogen)) {
            return Err(unsupported("cationic nitrogen is not the mapped principal amino site"));
        }
        if children.iter().any(|s| s.parent_atom != nitrogen) {
            return Err(NamingFailure::Internal {
                message: "N-child attachment is not the principal nitrogen".into(),
            });
        }
        let mut result = self.render_with_n_context(children, Some(&[nitrogen.to_owned()]), None)?;
        // P-73.1.2.1: retained neutral names retain their own stem, with
        // vowel elision at final realization; aniline gives anilinium.
        let (ending, replacement) = if self.family == ParentFamily::AnilineParent {
            ("aniline", "anilinium")
        } else {
            ("amine", "aminium")
        };
        let Some(stem) = result.name.strip_suffix(ending) else {
            return Err(NamingFailure::Internal {
                message: "mapped neutral amine omitted its promised parent suffix".into(),
            });
        };
        result.name = format!("{stem}{replacement}");
        result.kind = NameKind::Preferred;
        Ok(result)
    }

    // P-16.3/P-16.6.2: simple mapped N-carbon chains use typed N locants;
    // their whole word, before multiplication, supplies the citation key.
    fn n_prefix_units(
        children: &[SubstituentAttachment],
    ) -> Result<Vec<(String, String)>, NamingFailure> {
        let mut words = std::collections::BTreeMap::<(String, bool, bool), Vec<Locant>>::new();
        for child in children {
            words.entry(Self::n_child_word(child)?).or_default().push(Locant::ItalicElement("N".into()));
        }
        Self::typed_prefix_units(words,false)
    }

    // P-57/P-62.2.3/P-16: chemical residue facts supply word and
    // enclosure class independently of the parent atom carrying its locant.
    pub(super) fn n_child_word(child:&SubstituentAttachment)->Result<(String,bool,bool),NamingFailure> {
            let word = match &child.structure {
                // P-66.1.2: preserve the actual carbonyl-bound N child.
                SubstituentStructure::Acyl {plan}=>(plan.word()?,plan.complex(),plan.acid_reference_parent().parent_family()==ParentFamily::SaturatedCarbonRing),
                // P-65.1.3.4/P-68.3.1.1.1: a real N-O carrier
                // keeps its complete mapped carbon child through rendering.
                SubstituentStructure::Nitroso {..}=>("nitroso".into(),false,false),
                SubstituentStructure::Silyl {..}=>("silyl".into(),false,false),
                SubstituentStructure::Hydroxy {..}=>("hydroxy".into(),false,false),
                SubstituentStructure::ChalcogenEther {atomic_number:8,..}=> {
                    let word=residue_branch_word(child)?;
                    let complex=residue_branch_complex(child);
                    let locanted=word.chars().any(|c|c.is_ascii_digit());
                    (word,complex,locanted)
                },
                SubstituentStructure::Hydrocarbyl {
                    atoms,
                    parent_multiple_bonds,
                    order,
                    branches,
                } => (
                    Self::hydrocarbyl_word_at(atoms, &child.attachment_atom, *order, parent_multiple_bonds, branches)?,
                    !branches.is_empty(),
                    atoms.first()!=Some(&child.attachment_atom) || (!parent_multiple_bonds.is_empty() && atoms.len()>2),
                ),
                // P-62.2.3/P-57.1.5: actual cyclic R groups share their
                // complete rooted ring renderer, including all prefix atoms.
                SubstituentStructure::CarbonRing {atoms,aromatic,parent_multiple_bonds,branches} =>
                    (super::rooted_residue::ring_word(atoms,*aromatic,parent_multiple_bonds,branches)?,!branches.is_empty(),!parent_multiple_bonds.is_empty()),
                SubstituentStructure::Phenyl { .. } => ("phenyl".into(), false, false),
                _ => return Err(unsupported("unmigrated N-child structure")),
            };
            // P-57.1.2/P-16.5: retained simple prefixes do not inherit
            // compound enclosure from the graph used to recognize them.
            let word=if matches!(word.0.as_str(),"tert-butyl"|"benzyl") {(word.0,false,false)}else{word};
            Ok(word)
    }

    // P-14.5.2/.4/P-16: group complete words before multiplication,
    // sort actual typed locants, then realize punctuation only at the end.
    pub(super) fn typed_prefix_units(words:std::collections::BTreeMap<(String,bool,bool),Vec<Locant>>,omit_locants:bool)->Result<Vec<(String,String)>,NamingFailure> {
        use super::orthography::{MultipliedComponent,multiply_component};
        let mut units=words
            .into_iter()
            .map(|((word, compound, has_locants), mut locants)| {
                locants.sort_by(|a,b|super::general::compare_typed_locant_sets(std::slice::from_ref(a),std::slice::from_ref(b)).expect("mapped N and Arabic locants are valid"));
                let count = locants.len();
                let class = if compound {
                    // P-16.3.5/P-16.5.1.1: actual substitution, not its
                    // leading letters, determines compound multiplication.
                    MultipliedComponent::CompoundOrComplexPrefix
                } else if word.starts_with("dec") {
                    MultipliedComponent::SimpleBeginningWithDec
                } else if super::alkane::MULTIPLIERS
                    .iter()
                    .filter(|p| !p.is_empty())
                    .any(|p| word.starts_with(p))
                {
                    MultipliedComponent::SimpleBeginningWithMultiplicativePrefix
                } else {
                    MultipliedComponent::SimpleSubstituent { has_locants }
                };
                let term = if count == 1 {
                    if compound || has_locants {
                        enclose_derived_residue(&word)
                    } else {
                        word.clone()
                    }
                } else if compound {
                    // P-16.3.5/P-16.5.4: multiplicity does not reset nesting depth.
                    let prefix=super::orthography::render_multiplicative_prefix(count,super::orthography::multiplicative_style(class)).map_err(|message|NamingFailure::InvalidInput {message})?;
                    format!("{prefix}{}",enclose_derived_residue(&word))
                } else {
                    multiply_component(count, &word, class)
                        .map_err(|message| NamingFailure::InvalidInput { message })?
                };
                let locants = locants
                    .iter()
                    .map(|l| {
                        l.render()
                            .map(|s| s.plain_text())
                            .map_err(|message| NamingFailure::InvalidInput { message })
                    })
                    .collect::<Result<Vec<_>, _>>()?
                    .join(",");
                Ok((word, if omit_locants {term}else{format!("{locants}-{term}")}))
            })
            .collect::<Result<Vec<_>,NamingFailure>>()?;
        units.sort_by(|a,b|super::preferred::compare_iupac_alphanumerical_names(&a.0,&b.0));
        Ok(units)
    }
}

impl MappedNamePlan {
    // P-65.6.2.3.1: only an unmodified symmetric terminal straight-chain
    // diacid has an unlocalized hydrogen description that determines the same
    // single represented structure. No proton site is guessed on an asymmetric
    // or substituted multiacid. Other general grammars remain separate.
    pub(crate) fn hydrogen_diacid_anion(
        &self,
        retained: bool,
    ) -> Result<Option<String>, NamingFailure> {
        if self.family != ParentFamily::SaturatedCarbonChain
            || self.substituents.len() != 1
            || !self
                .groups
                .iter()
                .any(|g| g.role == GroupRole::PrincipalAcid)
        {
            return Ok(None);
        }
        let free = self
            .groups
            .iter()
            .filter(|g| g.role == GroupRole::CarboxyPrefix)
            .collect::<Vec<_>>();
        let [free] = free.as_slice() else {
            return Ok(None);
        };
        if !matches!(
            self.substituents[0].structure,
            SubstituentStructure::Carboxy { .. }
        ) || self.locant(&free.parent_atom) != self.numbering.len()
        {
            return Ok(None);
        }
        let n = self.numbering.len() + 1;
        if !(3..=20).contains(&n) {
            return Err(unsupported(
                "hydrogen-diacid word outside current C3-C20 interpretation",
            ));
        }
        let word = if retained {
            // P-65.1.1.2.2/P-65.6.2.1: retained parent words allow salt
            // functionalization, but this operation never substitutes them.
            match n {
                3 => "malonate",
                4 => "succinate",
                5 => "glutarate",
                6 => "adipate",
                _ => {
                    return Err(unsupported(
                        "no reviewed retained general diacid basis in this lexical vocabulary",
                    ));
                }
            }
            .to_owned()
        } else {
            format!("{}anedioate", carbon_root(n)?)
        };
        Ok(Some(format!("hydrogen {word}")))
    }
}

// P-16.3.5/P-46.0: recursive compound carbon branches share derived marks.
pub(super) fn residue_branch_complex(b:&SubstituentAttachment)->bool {
    match &b.structure {
        SubstituentStructure::Hydrocarbyl {..} | SubstituentStructure::ChalcogenEther {..}
        | SubstituentStructure::SubstitutedAmino {..} =>
            residue_branch_word(b).is_ok_and(|word|residue_complex_with_word(b,&word)),
        _=>residue_complex_with_word(b,""),
    }
}

// P-16.5: the already computed child word decides the few retained
// exceptions. Re-rendering the whole subtree at each level is exponential.
pub(super) fn residue_complex_with_word(b:&SubstituentAttachment,word:&str)->bool {
    match &b.structure {
        SubstituentStructure::Carbamoyl {children,..}=>!children.is_empty(),
        SubstituentStructure::Hydroxyimino {..}|SubstituentStructure::Alkoxycarbonyl {..}=>true,
        SubstituentStructure::ChalcogenEther {..}=>!matches!(word,"methoxy"|"ethoxy"|"propoxy"|"butoxy"|"phenoxy"|"tert-butoxy"),
        SubstituentStructure::ChalcogenCarboxy {..}|SubstituentStructure::PeroxyAcyl {..}|SubstituentStructure::PeroxyArm {..}=>true,
        SubstituentStructure::Acyl {plan}=>plan.complex(),
        SubstituentStructure::CarbonRing {branches,parent_multiple_bonds,..}=>!branches.is_empty()||!parent_multiple_bonds.is_empty(),
        // P-62.2.3/P-16.5: the existing retained anilino prefix remains
        // simple even though its graph contains a real N-bound phenyl child.
        SubstituentStructure::SubstitutedAmino {children,..}=>if children.iter().any(|c|matches!(c.structure,SubstituentStructure::Acyl {..})) {amido_prefix::complex(children)}else {word!="anilino"},
        SubstituentStructure::Hydrocarbyl {atoms,parent_multiple_bonds,branches,..}=>
            (!branches.is_empty() || atoms.first()!=Some(&b.attachment_atom) || !parent_multiple_bonds.is_empty() && atoms.len()>2) && !matches!(word,"tert-butyl"|"benzyl"|"benzylidene"|"benzylidyne"),
        _=>false,
    }
}
// P-29/P-62.2.3/P-63: one typed prefix vocabulary for rooted children.
pub(crate) fn chalcogen_hydride(z:u8)->&'static str {
    match z {8=>"hydroxy",16=>"sulfanyl",34=>"selanyl",52=>"tellanyl",_=>unreachable!("terminal chalcogen")}
}
pub(super) fn residue_branch_word(branch:&SubstituentAttachment)->Result<String,NamingFailure> {
    Ok(match &branch.structure {
        SubstituentStructure::Carbamoyl {children,..}=>carbamoyl_prefix::word(children)?,
        SubstituentStructure::Alkoxycarbonyl {child,..}=>ester_prefix::alkoxycarbonyl_word(child)?,
        SubstituentStructure::ChalcogenEther {atomic_number,child,..}=>chalcogen_residue::render(*atomic_number,child)?,
        SubstituentStructure::Acyl {plan}=>plan.word()?,
        SubstituentStructure::Phenyl {..}=>"phenyl".into(),
        SubstituentStructure::CarbonRing {atoms,aromatic,parent_multiple_bonds,branches}=>super::rooted_residue::ring_word(atoms,*aromatic,parent_multiple_bonds,branches)?,
        SubstituentStructure::Oxo {..}=>"oxo".into(),
        SubstituentStructure::Carboxy {..}=>"carboxy".into(),
        SubstituentStructure::Hydroxyimino {..} => "hydroxyimino".into(),
        SubstituentStructure::Nitro {..}=>"nitro".into(),
        SubstituentStructure::Nitroso {..}=>"nitroso".into(),
        SubstituentStructure::Cyano {..}=>"cyano".into(),
        SubstituentStructure::PeroxyArm {proximal_z,..}=>if *proximal_z==8{"sulfanyloxy".into()}else{"hydroxysulfanyl".into()},
                    SubstituentStructure::PeroxyAcyl {elements:[d,p,t],..}=>super::p65_carbonic::peroxy_word(*d,*p,*t),
                    SubstituentStructure::ChalcogenCarboxy {double_z,single_z,..}=>super::p65_carbonic::localized_word(*double_z,*single_z),
                    SubstituentStructure::ChalcogenHydride {atomic_number,..}=>chalcogen_hydride(*atomic_number).into(),
                    SubstituentStructure::Chalcogenylidene {kind,..}=>kind.prefix().into(),
        SubstituentStructure::Halogen {atomic_number,..}=>halogen_word(*atomic_number).into(),
        SubstituentStructure::Silyl {..}=>"silyl".into(),
        SubstituentStructure::Hydroxy {..}=>"hydroxy".into(),
        SubstituentStructure::Amino {..}=>"amino".into(),
        SubstituentStructure::SubstitutedAmino {children,..}=>MappedNamePlan::substituted_amino_word(children)?,
        // P-46.0/P-29.2: actual recursively mapped carbon branches.
        SubstituentStructure::Hydrocarbyl {atoms,parent_multiple_bonds,order,branches}=>MappedNamePlan::hydrocarbyl_word_at(atoms,&branch.attachment_atom,*order,parent_multiple_bonds,branches)?,
        _=>return Err(unsupported("rooted carbon prefix outside migrated class")),
    })
}

// P-16.5.4: all marks in the migrated acyclic/phenyl N residues are
// derived enclosing marks; their maximum nesting depth cycles outward.
// Intrinsic fused/spiro/indicated-H marks are outside this residue family.
pub(super) fn derived_residue_marks(word:&str)->(char,char) {
    let mut depth=0usize;let mut maximum=0;
    for ch in word.chars() {match ch {
        '('|'['|'{'=>{depth+=1;maximum=maximum.max(depth);},
        ')'|']'|'}'=>depth=depth.saturating_sub(1),_=>(),
    }}
    match maximum%3 {0=>('(',')'),1=>('[',']'),_=>('{','}')}
}
pub(super) fn enclose_derived_residue(word:&str)->String {
    let (open,close)=derived_residue_marks(word);format!("{open}{word}{close}")
}
// P-16.3.5/P-16.5.4: the explicitly typed amino and recursive carbon residue words
// use this derived-mark rule. Other prefix families keep their own semantics.
pub(super) fn render_derived_residue_groups(groups:&[super::alkane::PrefixGroup],words:&BTreeSet<String>,simple_locanted:&BTreeSet<String>)->Option<String> {
    groups.iter().map(|g| {
        // P-16.3.3(b)/.4(a,b): an unsubstituted carbon parent remains
        // simple even with an internal root/unsaturation locant. Enclosure
        // does not change its basic numerical series into bis/tris.
        if simple_locanted.contains(&g.base_name) {
            let term=super::alkane::prefix_multiplier(g.locants.len(),false)?;
            let locants=g.locants.iter().map(usize::to_string).collect::<Vec<_>>().join(",");
            return Some(format!("{locants}-{term}{}",enclose_derived_residue(&g.base_name)));
        }
        if !g.complex || !words.contains(&g.base_name) {return render_prefix_groups(std::slice::from_ref(g));}
        let count=g.locants.len();let term=super::alkane::prefix_multiplier(count,true)?;
        let locants=g.locants.iter().map(usize::to_string).collect::<Vec<_>>().join(",");
        Some(format!("{locants}-{term}{}",enclose_derived_residue(&g.base_name)))
    }).collect::<Option<Vec<_>>>().map(|v|v.join("-"))
}

// P-14.3.4.5/.6/P-16.5.1.3.1/.3.2: locant omission and component
// enclosure are independent operations. Keep a basic multiplier outside
// a later simple group's marks; compound groups retain their own grammar.
pub(super) fn render_unlocanted_residue_groups(
    groups:&[super::alkane::PrefixGroup], words:&BTreeSet<String>, simple_locanted:&BTreeSet<String>, sole_position:bool,
)->Option<String> {
    groups.iter().enumerate().map(|(index,g)| {
        // P-16.5.1.3.2/P-65.1.5.3: in an acetic acid with a
        // compound peroxy arm the oxo is the first simple prefix.
        let first_simple=index==1 && groups[0].complex
            && matches!(groups[0].base_name.as_str(),"hydroxysulfanyl"|"sulfanyloxy");
        if sole_position && index>0 && !g.complex && !first_simple {
            let term=super::alkane::prefix_multiplier(g.locants.len(),false)?;
            return Some(format!("{term}{}",enclose_derived_residue(&g.base_name)));
        }
        let rendered=render_derived_residue_groups(std::slice::from_ref(g),words,simple_locanted)?;
        let token=format!("{}-",g.locants.iter().map(usize::to_string).collect::<Vec<_>>().join(","));
        rendered.strip_prefix(&token).map(str::to_owned)
    }).collect::<Option<Vec<_>>>().map(|v|v.join(""))
}

// P-16.3.2(a,c)/.4(a,b): derive the multiplication class from the
// selected child structure, independently of its need for enclosing marks.
pub(super) fn simple_locanted_residue_words(branches:&[SubstituentAttachment])->Result<BTreeSet<String>,NamingFailure> {
    branches.iter().filter(|b|matches!(&b.structure,SubstituentStructure::Hydrocarbyl {branches,..}|SubstituentStructure::CarbonRing {branches,..} if branches.is_empty())
        &&residue_branch_complex(b)).map(residue_branch_word).collect()
}

// P-32.1.1/P-14.4: the actual free-valence site precedes unsaturation,
// then double-bond locants, then detachable/citation-order prefix locants.
pub(super) fn carbon_residue_numbering_key(root:usize,bonds:&[(usize,BondKind)],prefixes:&[Substituent])->(usize,Vec<usize>,Vec<usize>,Vec<usize>,Vec<usize>) {
    let (_,all,cited)=carbon_attachment_numbering_key(root,prefixes);
    let mut multiple=bonds.iter().map(|(l,_)|*l).collect::<Vec<_>>();multiple.sort_unstable();
    let mut double=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();double.sort_unstable();
    (root,multiple,double,all,cited)
}

fn has_unsaturated_child(child:&SubstituentAttachment)->bool {
    match &child.structure {
        SubstituentStructure::Hydrocarbyl {parent_multiple_bonds,branches,..}|SubstituentStructure::CarbonRing {parent_multiple_bonds,branches,..}=>!parent_multiple_bonds.is_empty()||branches.iter().any(has_unsaturated_child),
        SubstituentStructure::ChalcogenEther {child,..}=>has_unsaturated_child(child),
        SubstituentStructure::SubstitutedAmino {children,..}=>children.iter().any(has_unsaturated_child),_=>false,
    }
}
// P-46.0/.1.2: observe the actual recursive plan, not the name's spelling.
fn has_branched_child(child:&SubstituentAttachment)->bool {
    match &child.structure {
        SubstituentStructure::Hydrocarbyl {branches,..}=>branches.iter().any(|b|matches!(b.structure,SubstituentStructure::Hydrocarbyl {..})||has_branched_child(b)),
        SubstituentStructure::ChalcogenEther {child,..}=>has_branched_child(child),
        SubstituentStructure::SubstitutedAmino {children,..}=>children.iter().any(has_branched_child),_=>false,
    }
}
