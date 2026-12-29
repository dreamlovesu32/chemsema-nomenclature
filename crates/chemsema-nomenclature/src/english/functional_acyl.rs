//! P-65.1.7/P-71.3.1: actual functional acyl sites over one mapped oxide reference.
#[path="acyl_substitutive.rs"]
mod substitutive;
use super::alkane::{ Substituent, group_substituents, render_prefix_groups};
use super::p65_acyl_classes::{
    MappedCarboacyl, ParsedCarboacyl, parse_carboacyl_reference, parse_mapped_carboacyl,
    plan_mapped_carboacyl,
};
use super::plan::{ParentFamily, carbon_attachments_numbering_key};
use crate::{NamingFailure, graph::*};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalAcylKind {
    Oxo,
    Thio,
    Seleno,
    Telluro,
    Imino,
    Hydroxyimino,
    Hydrazinylidene,
}
impl FunctionalAcylKind {
    pub fn atomic_number(self) -> u8 {
        match self {
            Self::Oxo => 8,
            Self::Thio => 16,
            Self::Seleno => 34,
            Self::Telluro => 52,
            Self::Imino | Self::Hydroxyimino | Self::Hydrazinylidene => 7,
        }
    }
    fn from_atom(a: &AtomV1) -> Option<Self> {
        match (a.atomic_number, a.implicit_hydrogens) {
            (8, 0) => Some(Self::Oxo),
            (16, 0) => Some(Self::Thio),
            (34, 0) => Some(Self::Seleno),
            (52, 0) => Some(Self::Telluro),
            (7, 1) => Some(Self::Imino),
            _ => None,
        }
    }
    fn hydrogen(self) -> u8 {
        u8::from(self == Self::Imino)
    }
    pub(crate) fn prefix(self) -> &'static str {
        match self {
            Self::Oxo => "oxo",
            Self::Thio => "sulfanylidene",
            Self::Seleno => "selanylidene",
            Self::Telluro => "tellanylidene",
            Self::Imino => "imino",
            Self::Hydroxyimino => "hydroxyimino",
            Self::Hydrazinylidene => "hydrazinylidene",
        }
    }
    fn suffix(self) -> &'static str {
        match self {
            Self::Oxo => "oyl",
            Self::Thio => "thioyl",
            Self::Seleno => "selenoyl",
            Self::Telluro => "telluroyl",
            Self::Imino => "imidoyl",
            Self::Hydroxyimino => "imidoyl",
            Self::Hydrazinylidene => "hydrazonoyl",
        }
    }
    fn external_suffix(self) -> &'static str {
        match self {
            Self::Oxo => "carbonyl",
            Self::Thio => "carbothioyl",
            Self::Seleno => "carboselenoyl",
            Self::Telluro => "carbotelluroyl",
            Self::Imino => "carboximidoyl",
            Self::Hydroxyimino => "carboximidoyl",
            Self::Hydrazinylidene => "carbohydrazonoyl",
        }
    }
    fn from_prefix(word: &str) -> Option<(Self, bool)> {
        [
            Self::Oxo,
            Self::Thio,
            Self::Seleno,
            Self::Telluro,
            Self::Imino,
        ]
        .into_iter()
        .find(|k| k.prefix() == word)
        .map(|k| (k, false))
        .or_else(|| (word == "thioxo").then_some((Self::Thio, true)))
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MappedFunctionalAcyl {
    /// Private all-oxide reference, not the original molecule.
    pub base: MappedCarboacyl,
    pub fragment: ChemicalGraphV1,
    pub(crate) kinds: Vec<FunctionalAcylKind>,
    pub sites: Vec<(String, String)>,
}
impl MappedFunctionalAcyl {
    pub fn all_oxo(&self) -> bool {
        self.kinds.iter().all(|k| *k == FunctionalAcylKind::Oxo)
    }
    pub fn functional_source_clause(&self) -> &'static str {
        if self.mixed() {
            return "P-65.1.7.5";
        }
        let n = self.base.parent.numbering().len();
        let retained_basis = self.base.parent.parent_family() == ParentFamily::BenzoicParent
            || (self.sites.len() == 1 && n <= 2)
            || (self.sites.len() == 2 && n == 2);
        if retained_basis {
            return if self.kinds[0].atomic_number() == 7 {
                "P-65.1.7.2.2"
            } else {
                "P-65.1.7.2.3"
            };
        }
        if self
            .sites
            .iter()
            .all(|(c, _)| !self.base.parent.numbering().iter().any(|p| &p.atom == c))
        {
            "P-65.1.7.4.2"
        } else if self.sites.len() == 2
            && (3..=5).contains(&n)
            && self.kinds[0].atomic_number() != 7
        {
            "P-65.1.7.4.3"
        } else {
            "P-65.1.7.4.1"
        }
    }
    pub fn pin_is_resolved(&self) -> bool {
        self.base.pin_is_resolved()
    }
    // P-65.1.7/P-103.2.5: preserve the actual parent cause through
    // oxide-reference conversion and every recursive carrier operation.
    pub(crate) fn preferred_issue(&self)->Option<NamingFailure> {self.base.preferred_issue()}
    pub fn mixed(&self) -> bool {
        self.kinds.iter().any(|k| *k != self.kinds[0])
    }
    pub fn word(&self) -> Result<String, NamingFailure> {
        if self.all_oxo() {
            return self.base.word();
        }
        if !self.mixed() && self.kinds[0].atomic_number() == 7 {
            return super::imidic_site::word(self, super::imidic_site::Operation::Acyl);
        }
        let parent = &self.base.parent;
        let n = parent.numbering().len();
        if self.mixed() {
            // P-65.1.7.5: mixed terminal groups use compound alkanediyl,
            // with the shared complete attachment/prefix comparison.
            if self.sites.len() != 2
                || parent.parent_family() != ParentFamily::SaturatedCarbonChain
                || !self.sites.iter().all(|(c, _)| {
                    parent.numbering().first().is_some_and(|p| p.atom == *c)
                        || parent.numbering().last().is_some_and(|p| p.atom == *c)
                })
            {
                return Err(unresolved(
                    "mixed acyl parent/site grammar is not yet implemented",
                ));
            }
            let numbered = parent;
            let mut prefixes = numbered.suffix_operation_prefix_records();
            for ((c, _), kind) in self.sites.iter().zip(&self.kinds) {
                let locant = numbered
                    .numbering()
                    .iter()
                    .position(|a| &a.atom == c)
                    .unwrap()
                    + 1;
                prefixes.push(prefix(locant, kind.prefix()));
            }
            let text = render_prefix_groups(&group_substituents(&prefixes))
                .ok_or_else(|| unsupported("mixed acyl prefix realization"))?;
            return Ok(format!("{text}{}ane-1,{n}-diyl", super::plan::carbon_root(n)?));
        }
        // P-65.1.7.2.2/.3/.4: functional replacement removes the retained
        // all-oxygen root exception; each represented site keeps its actual kind.
        let kind = self.kinds[0];
        let external = self
            .sites
            .iter()
            .all(|(c, _)| !parent.numbering().iter().any(|p| &p.atom == c));
        let root = if external {
            parent.external_acid_operation(kind.external_suffix())?
        } else if matches!(parent.parent_family(),ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain)
            && self.sites.len() == 1
        {
            // P-65.1.7.3.3: the unelided ene/yne stem precedes thioyl etc.
            format!("{}{}", parent.carbon_parent_hydride_word()?, kind.suffix())
        } else if parent.parent_family() == ParentFamily::SaturatedCarbonChain
            && self.sites.len() == 2
        {
            format!("{}anebis({})", super::plan::carbon_root(n)?, kind.suffix())
        } else {
            return Err(unsupported("functional acyl suffix family"));
        };
        // P-14.3.4: do not let a remaining imino N-H borrow an exhaustive
        // C-only omission proof. Carbon-bound locants stay explicit there.
        let sole = kind != FunctionalAcylKind::Imino
            && ((self.sites.len() == 1 && n == 2)
                || (self.sites.len() == 2
                    && !external
                    && n == 3
                    && parent.substituents().len() == 1));
        let uniform =
            super::p65_acyl_classes::complete_uniform_acyl_halogenation(parent, &self.fragment);
        Ok(format!(
            "{}{root}",
            parent.suffix_operation_prefixes(sole || uniform)?
        ))
    }
}

// P-65.1.7/P-71.3.1: project only a validated terminal C=X profile. Keep
// all original atoms/charges/H in fragment; replacements are explicit evidence.
pub(crate) fn plan_functional_acyl(
    fragment: &ChemicalGraphV1,
) -> Result<Option<MappedFunctionalAcyl>, NamingFailure> {
    fragment.validate().map_err(invalid)?;
    let free = fragment.free_valence_topology().map_err(invalid)?;
    if free.sites.is_empty() {
        return Ok(None);
    }
    if !fragment.stereo.is_empty() || fragment.components.len()!=1 || fragment.components[0].count!=1
        || fragment.atoms.iter().any(|a|a.formal_charge!=0 || a.isotope.is_some() || a.radical!=RadicalState::None) {return Ok(None);}
    let mut projection = fragment.clone();
    let mut kinds = Vec::new();
    let mut sites = Vec::new();
    for site in &free.sites {
        if site.order != FreeValenceOrderV1::Single {
            return Ok(None);
        }
        let hetero = fragment
            .bonds
            .iter()
            .filter(|b| b.kind == BondKind::Double && b.atoms.contains(&site.atom))
            .filter_map(|b| b.atoms.iter().find(|id| **id != site.atom))
            .collect::<Vec<_>>();
        let [id] = hetero.as_slice() else {
            return Ok(None);
        };
        let atom = fragment.atoms.iter().find(|a| &a.id == *id).unwrap();
        let kind = if let Some((kind, child)) = super::imidic_site::terminal(fragment, atom) {
            if let Some(id) = child {
                super::acid_replacement::remove_terminal(&mut projection, id);
            }
            kind
        } else {
            let Some(kind) = FunctionalAcylKind::from_atom(atom) else {return Ok(None)};
            if fragment.bonds.iter().filter(|b|b.atoms.contains(&atom.id)).count()!=1 {return Ok(None);}
            kind
        };
        let projected = projection
            .atoms
            .iter_mut()
            .find(|a| a.id == atom.id)
            .unwrap();
        projected.atomic_number = 8;
        projected.implicit_hydrogens = 0;
        kinds.push(kind);
        sites.push((site.atom.clone(), atom.id.clone()));
    }
    let Some(base) = plan_mapped_carboacyl(&projection)? else {
        return Ok(None);
    };
    let mut result = MappedFunctionalAcyl {
        base,
        fragment: fragment.clone(),
        kinds,
        sites,
    };
    if result.mixed() && result.kinds.iter().any(|k|matches!(k,FunctionalAcylKind::Hydroxyimino|FunctionalAcylKind::Hydrazinylidene)){
        return Err(unresolved("mixed N-substituted acyl sites need a separate prefix comparison"));
    }
    // P-65.1.7.5/P-14.4: store the actual winning mapping in the plan,
    // rather than selecting an alternative only while rendering a string.
    if result.mixed()
        && result.sites.len() == 2
        && result
            .sites
            .iter()
            .all(|(c, _)| result.base.parent.numbering().iter().any(|a| &a.atom == c))
    {
        let extra = result
            .sites
            .iter()
            .zip(&result.kinds)
            .map(|((c, _), k)| (c.clone(), k.prefix().into()))
            .collect::<Vec<_>>();
        result.base.parent = result.base.parent.with_attachment_prefix_numbering(
            &result
                .sites
                .iter()
                .map(|(c, _)| c.clone())
                .collect::<Vec<_>>(),
            &extra,
        )?;
    }
    result.word()?;
    Ok(Some(result))
}

/// P-64.5.1/P-65.1.7: recursive acyl with its selected reference parent
/// and the complete original open fragment (no fictitious completed molecule).
#[derive(Debug,Clone,PartialEq,Eq)]
pub struct AcylSubstituentPlan { acyl: MappedFunctionalAcyl, preferred_issue:Option<NamingFailure> }
// P-65.1.7.2.3/.4.1: the actual double-bonded chalcogen
// determines the prefix. This test is never an amide/ester port test.
fn chalcogen_acyl(kinds:&[FunctionalAcylKind])->bool {
    matches!(kinds,[FunctionalAcylKind::Thio|FunctionalAcylKind::Seleno|FunctionalAcylKind::Telluro])
}
impl AcylSubstituentPlan {
    pub(crate) fn chalcogen_acyl(&self)->bool {chalcogen_acyl(&self.acyl.kinds)}
    pub fn double_bonded_atom(&self)->&str {&self.acyl.sites[0].1}
    pub fn kind(&self)->FunctionalAcylKind {self.acyl.kinds[0]}
    pub(crate) fn methanechalcogenoyl(&self)->bool {self.chalcogen_acyl()&&self.fragment().atoms.len()==2&&self.fragment().atoms.iter().any(|a|a.id==self.carbon()&&a.implicit_hydrogens==1)}
    pub fn fragment(&self)->&ChemicalGraphV1 {&self.acyl.fragment}
    pub fn carbon(&self)->&str {&self.acyl.sites[0].0}
    pub fn oxygen(&self)->&str {&self.acyl.sites[0].1}
    pub fn acid_reference_parent(&self)->&super::plan::MappedNamePlan {&self.acyl.base.parent}
    pub fn word(&self)->Result<String,NamingFailure> {self.acyl.word()}
    pub(crate) fn preferred_issue(&self)->Option<&NamingFailure> {self.preferred_issue.as_ref()}
    pub(crate) fn is_oxalo(&self)->bool {super::p65_acyl_classes::is_oxalo_fragment(self.fragment(),self.carbon())}
    pub(crate) fn complex(&self)->bool {
        if self.chalcogen_acyl(){return true;}
        if self.is_oxalo(){return false;}
        // P-66.1.1.4.5.1: intrinsic NH2/oxo does not make bare
        // oxamoyl compound; actual N children do require their enclosure.
        if let Some((children,None))=super::plan::carbamoyl_prefix::oxamic_parts(self.acid_reference_parent()){return !children.is_empty();}
        !self.acyl.base.parent.substituents().is_empty() || self.acyl.fragment.bonds.iter().any(|b|
            matches!(b.kind,BondKind::Double|BondKind::Triple) && b.atoms.iter().all(|id|
                self.acyl.fragment.atoms.iter().any(|a|&a.id==id&&a.atomic_number==6)))
    }
}
// P-64.5.1/P-65.1.7.1: cutting the actual carrier bond exposes one
// typed free valence. The established private OH reference selects its parent.
pub(crate) fn plan_acyl_substituent(g:&ChemicalGraphV1,root:&str,allowed:&std::collections::BTreeSet<String>)
    ->Result<Option<AcylSubstituentPlan>,NamingFailure> {
    let plan=plan_acyl_substituent_with_status(g,root,allowed)?;
    if let Some(issue)=plan.as_ref().and_then(AcylSubstituentPlan::preferred_issue) {return Err(issue.clone());}
    Ok(plan)
}
// A subordinate operation may retain its verified General realization while
// its typed issue travels to the complete plan. Strict legacy consumers above
// keep their previous failure behavior until they consume that status too.
pub(crate) fn plan_acyl_substituent_with_status(g:&ChemicalGraphV1,root:&str,allowed:&std::collections::BTreeSet<String>)
    ->Result<Option<AcylSubstituentPlan>,NamingFailure> {
    let mut fragment=ChemicalGraphV1 {
        schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms:g.atoms.iter().filter(|a|allowed.contains(&a.id)).cloned().collect(),
        bonds:g.bonds.iter().filter(|b|b.atoms.iter().all(|a|allowed.contains(a))).cloned().collect(),
        stereo:vec![],components:vec![ComponentV1 {id:"acyl-child".into(),atoms:allowed.iter().cloned().collect(),count:1}],assumptions:vec![],
    };
    fragment.set_free_valence_topology(FreeValenceTopologyV1 {sites:vec![FreeValenceSiteV1 {atom:root.into(),order:FreeValenceOrderV1::Single}]}).map_err(invalid)?;
    let Some(acyl)=plan_functional_acyl(&fragment)? else {return Ok(None);};
    if acyl.sites.len()!=1 {return Ok(None);}
    if !acyl.all_oxo() {
        // This operation attaches through a C-C bond. It cannot extend
        // an ester or amide consumer's oxygen-only fragment contract.
        if !chalcogen_acyl(&acyl.kinds) || !g.bonds.iter().any(|b|
            b.kind==BondKind::Single&&b.atoms.iter().any(|id|id==root)&&b.atoms.iter().any(|id|
                !allowed.contains(id)&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6))) {return Ok(None);}
    }
    let preferred_issue=acyl.preferred_issue();
    Ok(Some(AcylSubstituentPlan {acyl,preferred_issue}))
}

/// Direct acid-reference AST plus actual functional replacements. The private
/// oxide AST alone is never the interpreted chemical structure.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParsedFunctionalAcyl {
    pub(crate) reference: ParsedCarboacyl,
    pub(crate) source_issue: Option<NamingFailure>,
    kinds: Vec<FunctionalAcylKind>,
}
// P-65.1.7/P-66: reuse the typed acid AST when the same source
// acyl unit has both C and N locants. Do not recover a graph from a word.
pub(crate) fn oxo_source_from_acid_ast(ast:&super::organic_parser::OrganicNameAst)->Result<ParsedFunctionalAcyl,NamingFailure> {
    let (fragment,carbon)=super::plan::amido_prefix::acyl_graph(ast)?;
    let oxygen=fragment.bonds.iter().filter(|b|b.kind==BondKind::Double&&b.atoms.contains(&carbon))
        .filter_map(|b|b.atoms.iter().find(|id|*id!=&carbon))
        .find(|id|fragment.atoms.iter().any(|a|&a.id==*id&&a.atomic_number==8)).cloned()
        .ok_or_else(||invalid("acid-derived acyl lacks its actual oxo atom"))?;
    Ok(ParsedFunctionalAcyl {reference:ParsedCarboacyl {acid_ast:ast.clone(),fragment,
        sites:vec![(carbon,oxygen)],general:ast.general_form,qualified:!ast.unqualified_syntax,compound:!ast.prefixes.is_empty()},
        source_issue:None,kinds:vec![FunctionalAcylKind::Oxo]})
}
impl ParsedFunctionalAcyl {
    pub(crate) fn chalcogen_acyl(&self)->bool {chalcogen_acyl(&self.kinds)}
    pub fn kinds(&self) -> &[FunctionalAcylKind] {
        &self.kinds
    }
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.reference.fragment
    }
    pub fn sites(&self) -> &[(String, String)] {
        &self.reference.sites
    }
    pub fn source_qualified(&self) -> bool {
        self.reference.qualified
    }
}

// P-65.1.7.2.2/.3/.4: suffix morphology supplies types before any
// naming analysis. It does not ask the generator to accept a complete word.
pub fn parse_functional_acyl_structure(
    word: &str,
) -> Result<Option<ParsedFunctionalAcyl>, NamingFailure> {
    if let Some(parsed)=substitutive::parse(word)? {return Ok(Some(parsed));}
    if let Some((reference, kind)) = super::imidic_site::parse(word, super::imidic_site::Operation::Acyl)? {
        let kinds = vec![kind;reference.sites.len()];
        return Ok(Some(qualify_reference(reference,kinds)));
    }
    if let Some(parsed) = parse_mixed(word)? {
        return Ok(Some(parsed));
    }
    for kind in [
        FunctionalAcylKind::Thio,
        FunctionalAcylKind::Seleno,
        FunctionalAcylKind::Telluro,
    ] {
        // P-65.1.7.2.3/.3.3: only monocarboxylic retained roots.
        let modifier=kind.suffix().strip_suffix("yl").unwrap();
        if let Some(base)=word.strip_prefix(modifier)
            && matches!(base,"formyl"|"acetyl"|"benzoyl"|"propionyl"|"butyryl"|"acryloyl"|"methacryloyl")
            && let Some(mut reference)=parse_mapped_carboacyl(base)?
            && reference.sites.len()==1 {
            reference.general=true;
            apply_kinds(&mut reference,&[kind])?;
            return Ok(Some(qualify_reference(reference,vec![kind])));
        }
        let normalized = if let Some(stem) = word.strip_suffix(kind.external_suffix()) {
            Some(format!("{stem}carbonyl"))
        } else if let Some(stem) = word
            .strip_suffix(&format!("bis({})", kind.suffix()))
            .and_then(|s| s.strip_suffix('e'))
        {
            Some(format!("{stem}edioyl"))
        } else {
            word.strip_suffix(kind.suffix())
                .and_then(|s| s.strip_suffix('e'))
                .map(|stem| format!("{stem}oyl"))
        };
        if let Some(normalized) = normalized {
            let Some(mut reference) = parse_mapped_carboacyl(&normalized)? else {
                return Ok(None);
            };
            // P-65.1.7.2.4: a remaining complete carboxy group belongs
            // to partial-acyl grammar, outside this all-site operation. Keep
            // its existing real-graph route; do not claim it then lose its PIN.
            if kind!=FunctionalAcylKind::Oxo && reference
                .acid_ast
                .prefixes
                .iter()
                .any(|p| matches!(p, super::organic_parser::OrganicPrefixAst::Carboxy { .. }))
            {
                return Ok(None);
            }
            // Preferred functional suffixes are systematic even when the oxide
            // reference uses a General alternative to acetic/oxalic/benzoic acid.
            reference.general = false;
            let kinds = vec![kind; reference.sites.len()];
            apply_kinds(&mut reference, &kinds)?;
            return Ok(Some(qualify_reference(reference, kinds)));
        }
    }
    Ok(parse_mapped_carboacyl(word)?.map(|reference| {
        let kinds = vec![FunctionalAcylKind::Oxo; reference.sites.len()];
        qualify_reference(reference, kinds)
    }))
}
// P-65.1.8.1/.3: named formyl-H replacement by ordinary halogen or
// primary amino is not sanctioned as a General formyl/acyl spelling. The
// real interpreted graph survives; its appropriate family is carbonic-acid
// nomenclature. Qualification is structural, never a generator admission gate.
fn qualify_reference(
    mut reference: ParsedCarboacyl,
    kinds: Vec<FunctionalAcylKind>,
) -> ParsedFunctionalAcyl {
    use super::organic_parser::{OrganicPrefixAst, OrganicPrincipalAst};
    let excluded = reference.acid_ast.family == ParentFamily::SaturatedCarbonChain
        && reference.acid_ast.carbons == 1
        && reference.acid_ast.principal == OrganicPrincipalAst::Acid
        && reference.acid_ast.prefixes.iter().any(|p| {
            matches!(
                p,
                OrganicPrefixAst::Halogen { .. } | OrganicPrefixAst::Amino { .. }
            )
        });
    let source_issue = excluded.then(|| unsupported_formyl_source());
    if excluded {
        reference.qualified = false;
    }
    ParsedFunctionalAcyl {
        reference,
        kinds,
        source_issue,
    }
}
fn unsupported_formyl_source() -> NamingFailure {
    NamingFailure::Unsupported{feature:"these formyl-H replacements require carbonic-acid nomenclature; the source formyl spelling is not qualified for general use".into(),rule_area:"P-65.1.8.1/P-65.1.8.3".into()}
}

fn apply_kinds(
    reference: &mut ParsedCarboacyl,
    kinds: &[FunctionalAcylKind],
) -> Result<(), NamingFailure> {
    // P-65.1.7: modify the exact double-bond atom bindings, never atom storage positions.
    for ((_, hetero), kind) in reference.sites.iter().zip(kinds) {
        if *kind==FunctionalAcylKind::Hydrazinylidene {
            super::imidic_site::install_ligand(&mut reference.fragment,hetero,*kind)?;
            continue;
        }
        let atom = reference
            .fragment
            .atoms
            .iter_mut()
            .find(|a| &a.id == hetero)
            .unwrap();
        atom.atomic_number = kind.atomic_number();
        atom.implicit_hydrogens = kind.hydrogen();
    }
    reference.fragment.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(&reference.fragment)?;
    Ok(())
}
// P-16: split only top-level separators; child locants remain inside their enclosure.
fn top_level_units(text: &str) -> Result<Vec<String>, NamingFailure> {
    let mut depth = 0usize;
    let mut start = 0;
    let mut out = Vec::new();
    for (i, c) in text.char_indices() {
        match c {
            '(' | '[' => depth += 1,
            ')' | ']' => {
                depth = depth
                    .checked_sub(1)
                    .ok_or_else(|| invalid("unbalanced acyl prefix enclosure"))?;
            }
            '-' if depth == 0 => {
                out.push(text[start..i].into());
                start = i + 1;
            }
            _ => (),
        }
    }
    if depth != 0 {
        return Err(invalid("unbalanced acyl prefix enclosure"));
    }
    out.push(text[start..].into());
    Ok(out)
}
fn prefix(locant: usize, word: &str) -> Substituent {
    Substituent {
        locant,
        base_name: word.into(),
        alphabet_key: word.into(),
        complex: false,
    }
}
fn parse_mixed(word: &str) -> Result<Option<ParsedFunctionalAcyl>, NamingFailure> {
    let Some(before) = word.strip_suffix("-diyl") else {
        return Ok(None);
    };
    let Some((head, locants)) = before.rsplit_once('-') else {
        return Ok(None);
    };
    // P-21.2.1/P-65.1.7.5: decode the root present after the
    // second terminal prefix, including numerical stems beyond icos.
    let Some(stem)=head.strip_suffix("ane") else{return Ok(None);};
    for (i, _) in stem.char_indices() {
        let (source_prefix,root)=stem.split_at(i);
        if !source_prefix.contains('-') {continue;}
        let Some(n) = super::alkane::parse_alkane_root(root).filter(|&n| n >= 2) else {continue;};
        let units = top_level_units(source_prefix)?;
        let mut ordinary = Vec::new();
        let mut functional = Vec::new();
        let mut i = 0;
        while i < units.len() {
            if i + 1 < units.len() {
                if let (Ok(loc), Some((kind, general))) = (
                    units[i].parse::<usize>(),
                    FunctionalAcylKind::from_prefix(&units[i + 1]),
                ) {
                    functional.push((loc, kind, general, units[i + 1].clone()));
                    i += 2;
                    continue;
                }
            }
            ordinary.push(units[i].clone());
            i += 1;
        }
        if functional.len() != 2 || functional[0].1 == functional[1].1 {
            return Ok(None);
        }
        let mut sites = locants
            .split(',')
            .map(|s| {
                s.parse::<usize>()
                    .map_err(|_| invalid("invalid mixed acyl suffix locant"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        sites.sort_unstable();
        let mut ends = functional.iter().map(|(l, _, _, _)| *l).collect::<Vec<_>>();
        ends.sort_unstable();
        if sites != [1, n] || ends != sites {
            return Err(invalid(
                "mixed acyl groups must bind both actual suffix endpoints",
            ));
        }
        let normal = format!("{}{}anedioyl", ordinary.join("-"), root);
        let Some(mut reference) = parse_carboacyl_reference(&normal, false)? else {
            return Ok(None);
        };
        let mut kinds = Vec::new();
        for loc in [1, n] {
            kinds.push(functional.iter().find(|(l, _, _, _)| *l == loc).unwrap().1);
        }
        let mut prefixes = reference
            .acid_ast
            .prefixes
            .iter()
            .map(|p| {
                let (word, loc) = super::organic_parser::organic_prefix_word_locant(p);
                let mut pfx = prefix(loc, &word);
                pfx.complex = matches!(
                    p,
                    super::organic_parser::OrganicPrefixAst::SubstitutedAmino { .. }
                ) && word != "anilino";
                pfx
            })
            .collect::<Vec<_>>();
        prefixes.extend(
            functional
                .iter()
                .map(|(loc, _, _, word)| prefix(*loc, word)),
        );
        let source_key = carbon_attachments_numbering_key(&sites, &prefixes);
        let mut reverse = prefixes.clone();
        for p in &mut reverse {
            p.locant = n + 1 - p.locant;
        }
        let prefix_text = render_prefix_groups(&group_substituents(&prefixes))
            .ok_or_else(|| unsupported("mixed acyl source prefix grammar"))?;
        reference.qualified &= locants == format!("1,{n}")
            && source_key <= carbon_attachments_numbering_key(&sites, &reverse)
            && prefix_text == source_prefix;
        reference.general = functional.iter().any(|(_, _, general, _)| *general);
        apply_kinds(&mut reference, &kinds)?;
        return Ok(Some(qualify_reference(reference, kinds)));
    }
    Ok(None)
}
fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn unsupported(message: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.into(),
        rule_area: "P-65.1.7 functional acyl composition".into(),
    }
}
fn unresolved(message: &str) -> NamingFailure {
    NamingFailure::Unresolved {
        message: message.into(),
        rule_area: "P-65.1.7.5 mixed acyl comparison".into(),
        causes: vec![],
    }
}
