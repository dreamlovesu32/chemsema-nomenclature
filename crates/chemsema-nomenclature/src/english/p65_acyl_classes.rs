//! P-65.5/Table 6.3 halide and pseudohalide class vocabulary and topology.

use super::alkane::{alkane_root,parse_alkane_root};
use crate::NamingFailure;
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum AcylLeavingClass {
    Fluoride,
    Chloride,
    Bromide,
    Iodide,
    Azide,
    Cyanide,
    Isocyanide,
    Isocyanate,
    Isothiocyanate,
    Isoselenocyanate,
    Isotellurocyanate,
}

pub(crate) const TABLE_6_3_CLASSES: &[AcylLeavingClass] = &[
    AcylLeavingClass::Fluoride,
    AcylLeavingClass::Chloride,
    AcylLeavingClass::Bromide,
    AcylLeavingClass::Iodide,
    AcylLeavingClass::Azide,
    AcylLeavingClass::Cyanide,
    AcylLeavingClass::Isocyanide,
    AcylLeavingClass::Isocyanate,
    AcylLeavingClass::Isothiocyanate,
    AcylLeavingClass::Isoselenocyanate,
    AcylLeavingClass::Isotellurocyanate,
];

pub(crate) const PSEUDOHALIDE_SENIORITY: &[AcylLeavingClass] = &[
    AcylLeavingClass::Azide,
    AcylLeavingClass::Cyanide,
    AcylLeavingClass::Isocyanide,
    AcylLeavingClass::Isocyanate,
    AcylLeavingClass::Isothiocyanate,
    AcylLeavingClass::Isoselenocyanate,
    AcylLeavingClass::Isotellurocyanate,
];

// P-21.2.1/P-14.2.1/P-65.1.7: use shared numerical stems,
// retaining only the source-defined formyl/acetyl/oxalyl exceptions.
pub(crate) fn linear_monoacyl_name(carbons: usize) -> Result<String,NamingFailure> {
    Ok(match carbons {1=>"formyl".into(),2=>"acetyl".into(),n=>format!("{}anoyl",alkane_root(n).ok_or_else(||NamingFailure::Unsupported {feature:"acyl carbon count exceeds the numerical grammar".into(),rule_area:"P-21.2.1/P-65.1.7".into()})?)})
}
pub(crate) fn parse_linear_monoacyl_name(name: &str) -> Option<usize> {
    match name {"formyl"=>Some(1),"acetyl"=>Some(2),_=>parse_alkane_root(name.strip_suffix("anoyl")?).filter(|n|*n>=3)}
}
pub(crate) fn linear_diacyl_name(carbons: usize) -> Result<String,NamingFailure> {
    Ok(if carbons==2 {"oxalyl".into()}else{format!("{}anedioyl",alkane_root(carbons).ok_or_else(||NamingFailure::Unsupported {feature:"diacyl carbon count exceeds the numerical grammar".into(),rule_area:"P-21.2.1/P-65.1.7".into()})?)})
}

/// P-65.1.7.1: an actual open acyl fragment with a mapped acid reference.
/// The synthetic reference OH is never part of the original fragment.
#[derive(Debug, Clone)]
pub(crate) struct MappedMonoacyl {
    pub fragment: ChemicalGraphV1,
    pub carbon: String,
    pub oxo: String,
    pub parent: super::plan::MappedNamePlan,
}
impl MappedMonoacyl {
    // P-65.1.7/P-103.2.5: the original reference owns its exact
    // cause; compatibility bool queries do not recreate a new failure.
    pub(crate) fn preferred_issue(&self)->Option<NamingFailure> {acyl_reference_issue(&self.parent,1)}
    pub fn pin_is_resolved(&self)->bool {self.preferred_issue().is_none()}
    // P-65.1.7.2.1/.4.1: select the acyl root structurally; never
    // remove a suffix from an already generated complete acid name.
    pub fn word(&self) -> Result<String, NamingFailure> {
        use super::plan::ParentFamily;
        // P-65.1.2.2.3/P-65.1.7.2.1: the real HOOC-CO- unit
        // retains oxalo; carboxyformyl is expressly not recommended.
        if is_oxalo_fragment(&self.fragment,&self.carbon) {return Ok("oxalo".into());}
        // P-66.1.1.4.1.2: retained oxamoyl outranks concatenating
        // amino/oxo onto the generic C2 acyl root.
        if let Some(word)=super::plan::carbamoyl_prefix::oxamoyl_word(&self.parent)? {return Ok(word);}
        let root = match self.parent.parent_family() {
            ParentFamily::SaturatedCarbonChain => {
                linear_monoacyl_name(self.parent.numbering().len())?
            }
            // P-65.1.7.4.1/P-31.1.1: derive oyl from the mapped
            // unsaturated hydride stem, retaining every original ene/yne site.
            ParentFamily::UnsaturatedCarbonChain => {
                let multiple=self.parent.parent_multiple_bonds();
                let doubles=multiple.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
                let triples=multiple.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
                let hydride=super::advanced::unsaturation_ending(&super::plan::carbon_root(self.parent.numbering().len())?,&doubles,&triples).map_err(invalid)?;
                format!("{}oyl",hydride.strip_suffix('e').unwrap_or(&hydride))
            }
            ParentFamily::BenzoicParent => "benzoyl".into(),
            ParentFamily::SaturatedCarbonRing=>self.parent.external_carbonyl_word()?,
            _ => return Err(invalid("unreviewed mapped acyl parent family")),
        };
        // P-14.3.4.5/.6: retain the acid parent's sole substitutable
        // carbon position for acetyl, or prove uniform actual halo replacement.
        let same_position = self.parent.parent_family() == ParentFamily::SaturatedCarbonChain
            && self.parent.numbering().len() == 2;
        let uniform = complete_uniform_acyl_halogenation(&self.parent, &self.fragment);
        Ok(format!(
            "{}{root}",
            self.parent
                .suffix_operation_prefixes(same_position || uniform)?
        ))
    }
    pub fn is_compound(&self) -> bool {
        !self.parent.substituents().is_empty()
    }
}
pub(crate) fn is_oxalo_fragment(g:&ChemicalGraphV1,carbon:&str)->bool {
    g.atoms.len()==5&&g.atoms.iter().filter(|a|a.atomic_number==6).count()==2
        &&crate::chemistry::functional_occurrences(g).is_ok_and(|facts|facts.iter().any(|f|
            matches!(f,crate::chemistry::FunctionalOccurrence::Carboxyl {carbon:c,..} if c!=carbon&&g.bonds.iter().any(|b|b.kind==BondKind::Single&&b.atoms.contains(c)&&b.atoms.iter().any(|id|id==carbon)))))
}

// P-14.3.4.5: prove identical ordinary halogen substitution at every
// substitutable H of the actual acyl fragment. Other prefix kinds cannot
// borrow this omission merely because the carbon skeleton is saturated.
pub(crate) fn complete_uniform_acyl_halogenation(
    parent: &super::plan::MappedNamePlan,
    fragment: &ChemicalGraphV1,
) -> bool {
    use super::plan::SubstituentStructure;
    let halos = parent
        .substituents()
        .iter()
        .map(|s| match s.structure {
            SubstituentStructure::Halogen { atomic_number, .. } => Some(atomic_number),
            _ => None,
        })
        .collect::<Option<Vec<_>>>();
    halos.is_some_and(|v| !v.is_empty() && v.iter().all(|z| *z == v[0]))
        && fragment
            .atoms
            .iter()
            .all(|a| matches!(a.atomic_number, 8 | 16 | 34 | 52) || a.implicit_hydrogens == 0)
}

// P-65.1.7/P-103.2.5: preserve actual parent/child failures first;
// a short amino-acyl operation outside certified parents remains unfinished.
fn acyl_reference_issue(parent:&super::plan::MappedNamePlan,sites:usize)->Option<NamingFailure> {
    parent.preferred_issue().or_else(|| {
        (sites==1&&parent.parent_family()==super::plan::ParentFamily::SaturatedCarbonChain
            &&parent.numbering().len()<=3&&parent.groups().iter().any(|g|g.role==super::plan::GroupRole::AminoPrefix))
            .then(||NamingFailure::Unresolved {message:"attached amino acyl has an unimplemented retained-parent construction or comparison".into(),rule_area:"P-65.1.7/P-44/P-45/P-103.2.5".into(),causes:vec![]})
    })
}

/// P-65.1.7: actual carbonyl sites and one shared neutral acid reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MappedCarboacyl {
    pub fragment: ChemicalGraphV1,
    pub sites: Vec<(String, String)>,
    pub parent: super::plan::MappedNamePlan,
}
impl MappedCarboacyl {
    // P-65.1.7/P-103.2.5: mono/polyacyl use the same actual cause.
    pub(crate) fn preferred_issue(&self)->Option<NamingFailure> {acyl_reference_issue(&self.parent,self.sites.len())}
    pub fn pin_is_resolved(&self)->bool {self.preferred_issue().is_none()}
    // P-65.1.7.1/.2.1/.4.1/.4.2: suffix mode follows actual acid roles.
    pub fn word(&self) -> Result<String, NamingFailure> {
        if self.sites.len() == 1 {
            return MappedMonoacyl {
                fragment: self.fragment.clone(),
                carbon: self.sites[0].0.clone(),
                oxo: self.sites[0].1.clone(),
                parent: self.parent.clone(),
            }
            .word();
        }
        let external=self.sites.iter().all(|(c,_)|!self.parent.numbering().iter().any(|n|&n.atom==c));
        if external {
            let root=self.parent.external_carbonyl_word()?;
            return Ok(format!("{}{root}",self.parent.suffix_operation_prefixes(complete_uniform_acyl_halogenation(&self.parent,&self.fragment))?));
        }
        // P-65.1.7.4.1/P-31.1.1: both incorporated terminal acid
        // sites use dioyl, preserving the mapped ene/yne locants. External
        // carbonyl sites keep their separate operation above.
        let root = match (self.parent.parent_family(),self.sites.len()) {
            (super::plan::ParentFamily::SaturatedCarbonChain,2)=>linear_diacyl_name(self.parent.numbering().len())?,
            (super::plan::ParentFamily::UnsaturatedCarbonChain,2)=>{
                let multiple=self.parent.parent_multiple_bonds();
                let doubles=multiple.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
                let triples=multiple.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
                let hydride=super::advanced::unsaturation_ending(&super::plan::carbon_root(self.parent.numbering().len())?,&doubles,&triples).map_err(invalid)?;
                format!("{hydride}dioyl")
            },
            _=>return Err(NamingFailure::Unsupported {feature:"mixed incorporated/external or nonchain multiacyl suffix mode".into(),rule_area:"P-65.1.7.4.1/.4.2".into()}),
        };
        // P-14.3.4.3: a monosubstituted propanedioyl carbon skeleton has one position.
        let sole = self.parent.numbering().len() == 3
            && self.parent.substituents().len() == 1;
        Ok(format!(
            "{}{root}",
            self.parent.suffix_operation_prefixes(
                sole || complete_uniform_acyl_halogenation(&self.parent, &self.fragment)
            )?
        ))
    }
}
// P-65.1.7.1: restore every actual open carbonyl as a private OH. No
// original atom, H, charge, spin, bond or component count is altered.
pub(crate) fn plan_mapped_carboacyl(
    fragment: &ChemicalGraphV1,
) -> Result<Option<MappedCarboacyl>, NamingFailure> {
    use super::plan::{GroupRole, plan_organic_graph};
    use crate::chemistry::FunctionalOccurrence;
    fragment.validate().map_err(invalid)?;
    if fragment.components.len() != 1
        || fragment.components[0].count != 1
        || !fragment.stereo.is_empty()
        || fragment
            .atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    let free = fragment.free_valence_topology().map_err(invalid)?;
    if free.sites.is_empty()
        || free
            .sites
            .iter()
            .any(|s| s.order != FreeValenceOrderV1::Single)
    {
        return Ok(None);
    }
    let mut sites = Vec::new();
    for site in &free.sites {
        let c = fragment.atoms.iter().find(|a| a.id == site.atom).unwrap();
        if c.atomic_number != 6 {
            return Ok(None);
        }
        let adjacent = fragment
            .bonds
            .iter()
            .filter(|b| b.atoms.contains(&c.id))
            .collect::<Vec<_>>();
        let oxo = adjacent
            .iter()
            .filter_map(|b| {
                let id = b.atoms.iter().find(|id| *id != &c.id)?;
                fragment.atoms.iter().find(|a| {
                    &a.id == id
                        && a.atomic_number == 8
                        && a.implicit_hydrogens == 0
                        && b.kind == BondKind::Double
                })
            })
            .collect::<Vec<_>>();
        let [oxo] = oxo.as_slice() else {
            return Ok(None);
        };
        let other = adjacent
            .iter()
            .filter(|b| !b.atoms.contains(&oxo.id))
            .collect::<Vec<_>>();
        let carbon_r = other.len() == 1
            && other[0].kind == BondKind::Single
            && other[0].atoms.iter().any(|id| {
                id != &c.id
                    && fragment
                        .atoms
                        .iter()
                        .any(|a| &a.id == id && a.atomic_number == 6)
            });
        // P-65.1.7.1: carbonic/functional-replacement groups have distinct profiles.
        if !((other.is_empty() && c.implicit_hydrogens == 1)
            || (carbon_r && c.implicit_hydrogens == 0))
        {
            return Ok(None);
        }
        sites.push((c.id.clone(), oxo.id.clone()));
    }
    let mut reference = fragment.clone();
    reference
        .set_free_valence_topology(FreeValenceTopologyV1 { sites: vec![] })
        .map_err(invalid)?;
    let mut restored = Vec::new();
    for (c, o) in &sites {
        let h = (0..)
            .map(|i| format!("acyl-reference-oh-{i}"))
            .find(|id| reference.atoms.iter().all(|a| &a.id != id))
            .unwrap();
        let bond = (0..)
            .map(|i| format!("acyl-reference-bond-{i}"))
            .find(|id| reference.bonds.iter().all(|b| &b.id != id))
            .unwrap();
        reference.atoms.push(AtomV1 {
            id: h.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 1,
            radical: RadicalState::None,
        });
        reference.bonds.push(BondV1 {
            id: bond,
            atoms: [c.clone(), h.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        reference.components[0].atoms.push(h.clone());
        restored.push((c.clone(), o.clone(), h));
    }
    // P-65.1.2.2.3/P-65.1.7.1: free valences select these exact
    // restored OH sites. Original free COOH remains a complete carboxy
    // prefix, rather than becoming another removed OH in an all-site acyl.
    let remaining_acids=crate::chemistry::functional_occurrences(fragment).map_err(invalid)?.iter().any(|f|matches!(f,FunctionalOccurrence::Carboxyl {..}));
    let reference_plan=if remaining_acids {
        super::plan::plan_acyl_reference(&reference,&sites.iter().map(|(c,_)|c.clone()).collect())?
    }else {plan_organic_graph(&reference)?};
    let Some(plan) = reference_plan else {
        return Ok(None);
    };
    let Some(parent) = plan.structure else {
        return Err(invalid("acid reference has no mapped plan"));
    };
    let acids = parent
        .groups()
        .iter()
        .filter(|g| g.role == GroupRole::PrincipalAcid)
        .collect::<Vec<_>>();
    if acids.len()!=sites.len() || restored.iter().any(|(c,o,h)|!acids.iter().any(|g|
        matches!(&g.occurrence,FunctionalOccurrence::Carboxyl {carbon,oxo,hydroxy} if carbon==c&&oxo==o&&hydroxy==h))) {return Ok(None);}
    let result = MappedCarboacyl {
        fragment: fragment.clone(),
        sites,
        parent,
    };
    result.word()?;
    Ok(Some(result))
}
// P-65.1.7: compatibility mono consumer uses the same restoration operation.
pub(crate) fn plan_mapped_monoacyl(
    fragment: &ChemicalGraphV1,
) -> Result<Option<MappedMonoacyl>, NamingFailure> {
    if fragment
        .free_valence_topology()
        .map_err(invalid)?
        .sites
        .len()
        != 1
    {
        return Ok(None);
    }
    let Some(p) = plan_mapped_carboacyl(fragment)? else {
        return Ok(None);
    };
    Ok(Some(MappedMonoacyl {
        fragment: p.fragment,
        carbon: p.sites[0].0.clone(),
        oxo: p.sites[0].1.clone(),
        parent: p.parent,
    }))
}

#[derive(Debug, Clone)]
pub(crate) struct ParsedMonoacyl {
    pub acid_ast: super::organic_parser::OrganicNameAst,
    pub oxo: String,
    pub fragment: ChemicalGraphV1,
    pub carbon: String,
    pub general: bool,
    pub qualified: bool,
    pub compound: bool,
}

// P-65.1.7.3.1: bare benzene diacyl vocabulary, indexed by the
// second principal attachment on a ring numbered from the first.
pub(super) const PHTHALOYL_ROOTS: [(usize, &str); 3] =
    [(2, "phthaloyl"), (3, "isophthaloyl"), (4, "terephthaloyl")];

// P-65.1.7.1/.2.1/.3.1/.4.1: interpret a child suffix into the
// existing acid AST, then remove its exact mapped OH. No forward-name gate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ParsedCarboacyl {
    pub acid_ast: super::organic_parser::OrganicNameAst,
    pub fragment: ChemicalGraphV1,
    pub sites: Vec<(String, String)>,
    pub general: bool,
    pub qualified: bool,
    pub compound: bool,
}
pub(crate) fn parse_mapped_carboacyl(word: &str) -> Result<Option<ParsedCarboacyl>, NamingFailure> {
    parse_carboacyl_reference(word,true)
}
// P-65.1.7.5: complete functional prefixes determine final numbering.
pub(crate) fn parse_carboacyl_reference(word:&str,complete_numbering:bool)->Result<Option<ParsedCarboacyl>,NamingFailure>{
    use super::organic_parser::{
        OrganicPrincipalAst, OrganicPrincipalGroupAtoms, interpret_mapped_organic_ast,
        parse_organic_ast,
    };
    let mut general = false;
    // P-65.1.2.2.3/P-65.1.7.2.1: retained oxalo and its General
    // compound synonym share one real acid AST. The prohibited formyl
    // spelling may still be interpreted, but receives no qualification.
    let oxalo_alias=matches!(word,"oxalo"|"carboxycarbonyl"|"carboxyformyl");
    let amino=super::plan::amido_prefix::retained_acyl_parent(word);
    let amino_source=amino.is_some();
    let acid = if let Some(parent)=amino {general=true;parent} else if oxalo_alias {"formic acid".into()} else if let Some((prefix, base)) = [
        ("formyl", "formic acid"),
        ("acetyl", "acetic acid"),
        ("benzoyl", "benzoic acid"),
        ("oxalyl", "oxalic acid"),
    ]
    .into_iter()
    .find_map(|(end, acid)| word.strip_suffix(end).map(|prefix| (prefix, acid)))
    {
        // P-65.1.7.2.4: a halide replaces one oxalic OH. Only
        // the other carbonyl supplies a free valence. Keep both
        // prefix atoms on C2 of the monoacid reference.
        if base == "oxalic acid" && !prefix.is_empty() {
            let Some(halo) = AcylLeavingClass::from_prefix(prefix).filter(|c| c.is_halide()) else {
                return Ok(None);
            };
            general = true;
            format!("{}(oxo)acetic acid", halo.prefix())
        } else {
            format!("{prefix}{base}")
        }
    } else if let Some((site, _)) = PHTHALOYL_ROOTS.iter().find(|(_, root)| word == *root) {
        general = true;
        format!("benzene-1,{site}-dicarboxylic acid")
    } else if let Some(base) = [
        ("malonyl", "propanedioic acid"),
        ("succinyl", "butanedioic acid"),
        ("glutaryl", "pentanedioic acid"),
    ]
    .into_iter()
    .find_map(|(w, a)| (word == w).then_some(a))
    {
        general = true;
        base.into()
    } else if word == "phenylcarbonyl" {
        // P-34.2/P-65.6.3.2.3: compound General prefix for benzoyl.
        general = true;
        "benzoic acid".into()
    } else if let Some(prefix) = word.strip_suffix("benzenecarbonyl") {
        general = true;
        format!("{prefix}benzoic acid")
    } else if let Ok(rule) = super::functional::p65_1_7_acyl_group_rule(word)
        && rule.kind == super::functional::P6517AcylGroupKind::RetainedGeneralOnly
    {
        general = true;
        let Some(stem) = rule.preferred_prefix.strip_suffix("oyl") else {
            return Ok(None);
        };
        format!("{stem}oic acid")
    } else if let Some(stem) = word.strip_suffix("carbonyl") {
        format!("{stem}carboxylic acid")
    } else if let Some(stem) = word.strip_suffix("oyl") {
        format!("{stem}oic acid")
    } else {
        return Ok(None);
    };
    let oxamoyl=super::plan::carbamoyl_prefix::parse_oxamoyl_ast(word)?;
    let oxamoyl_source=oxamoyl.is_some();
    let Some(mut ast) = (if oxamoyl.is_some(){oxamoyl}else{parse_organic_ast(&acid)?}) else {
        return Ok(None);
    };
    if oxalo_alias {
        ast.prefixes.push(super::organic_parser::OrganicPrefixAst::Carboxy {locant:1});
        ast.general_form=word=="carboxycarbonyl";
        ast.unqualified_syntax=word=="carboxyformyl";
    }
    // P-66.1.1.4.1.2/.5.1: an equivalent amino/oxo acyl spelling
    // does not borrow the retained oxamoyl source's Preferred property.
    if !oxamoyl_source&&super::plan::carbamoyl_prefix::oxamoyl_ast_children(&ast).is_some(){ast.general_form=true;}
    if ast.principal != OrganicPrincipalAst::Acid
        && !matches!(ast.principal, OrganicPrincipalAst::Polyacid { .. })
    {
        return Ok(None);
    }
    // P-65.1.7.3.1/P-16.5.1.1: a retained source word can imply
    // branches in its systematic reference (methacryloyl). Those branches
    // do not turn the original bare vocabulary word into a compound prefix.
    let bare_retained=super::functional::p65_1_7_acyl_group_rule(word).is_ok_and(|r|
        matches!(r.kind,super::functional::P6517AcylGroupKind::RetainedPreferred|super::functional::P6517AcylGroupKind::RetainedGeneralOnly));
    let compound = word == "phenylcarbonyl" || !amino_source && !matches!(word,"oxalo"|"oxamoyl") && !bare_retained && !ast.prefixes.is_empty();
    let general = general || ast.general_form;
    let partial_acyl=word.ends_with("oxamoyl")||ast.prefixes.iter().any(|p|matches!(p,super::organic_parser::OrganicPrefixAst::Carboxy {..}));
    // P-65.1.2.2.3/P-65.1.7.1: a partial-acyl source must not
    // inherit whole neutral diacid parent qualification. Compare its exact
    // suffix operation separately; preserve all original syntax/child flags.
    let qualified = !ast.unqualified_syntax&&(!partial_acyl||!complete_numbering||super::plan::amido_prefix::acyl_source_qualified(&ast)?);
    let parsed = if complete_numbering&&!partial_acyl {interpret_mapped_organic_ast(ast)?}
        else {super::organic_parser::interpret_acyl_projection_ast(ast)?};
    let bindings = match parsed.principal_group {
        Some(OrganicPrincipalGroupAtoms::Acid {
            carbon,
            oxo,
            hydroxy,
        }) => vec![(carbon, oxo, hydroxy)],
        Some(OrganicPrincipalGroupAtoms::Polyacid { sites }) => sites,
        _ => return Ok(None),
    };
    let mut fragment = parsed.graph;
    for (_, _, h) in &bindings {
        fragment.atoms.retain(|a| &a.id != h);
        fragment.bonds.retain(|b| !b.atoms.contains(h));
        fragment.components[0].atoms.retain(|a| a != h);
    }
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: bindings
                .iter()
                .map(|(c, _, _)| FreeValenceSiteV1 {
                    atom: c.clone(),
                    order: FreeValenceOrderV1::Single,
                })
                .collect(),
        })
        .map_err(invalid)?;
    fragment.validate().map_err(invalid)?;
    let qualified=qualified&&!(bindings.len()==1&&is_oxalo_fragment(&fragment,&bindings[0].0)&&word.contains("formyl"));
    Ok(Some(ParsedCarboacyl {
        acid_ast: parsed.ast,
        sites: bindings.into_iter().map(|(c, o, _)| (c, o)).collect(),
        fragment,
        general,
        qualified,
        compound,
    }))
}

// P-65.1.7: mono callers cannot silently accept a multi-attachment acyl.
pub(crate) fn parse_mapped_monoacyl(word: &str) -> Result<Option<ParsedMonoacyl>, NamingFailure> {
    let Some(p) = parse_mapped_carboacyl(word)? else {
        return Ok(None);
    };
    if p.sites.len() != 1 {
        return Ok(None);
    }
    Ok(Some(ParsedMonoacyl {
        acid_ast: p.acid_ast,
        carbon: p.sites[0].0.clone(),
        oxo: p.sites[0].1.clone(),
        fragment: p.fragment,
        general: p.general,
        qualified: p.qualified,
        compound: p.compound,
    }))
}

pub(crate) fn parse_linear_diacyl_name(name: &str) -> Option<usize> {
    if name == "oxalyl" {
        return Some(2);
    }
    let root = name.strip_suffix("anedioyl")?;
    parse_alkane_root(root).filter(|count|*count>=3)
}

pub(crate) fn render_class_words(classes: &[AcylLeavingClass]) -> Result<String, NamingFailure> {
    if classes.is_empty() {
        return Err(invalid(
            "an acyl class-name suffix requires at least one group",
        ));
    }
    let mut counts = std::collections::BTreeMap::<&str, usize>::new();
    for class in classes {
        if AcylLeavingClass::from_class_word(class.class_word()) != Some(*class)
            || AcylLeavingClass::from_prefix(class.prefix()) != Some(*class)
        {
            return Err(invalid("inconsistent Table 6.3 vocabulary"));
        }
        class.free_valence_graph()?;
        *counts.entry(class.class_word()).or_default() += 1;
    }
    counts
        .into_iter()
        .map(|(word, count)| {
            // P-14.2.1/P-65.5.1: use the common basic multiplier; one
            // class occurrence has no mono prefix. Six is not a chemical limit.
            let multiplier = if count == 1 {
                String::new()
            } else {
                super::fundamentals::basic_numerical_term(count).map_err(|feature| {
                    NamingFailure::Unsupported {
                        feature,
                        rule_area: "P-14.2.1 class multiplicity".into(),
                    }
                })?
            };
            Ok(format!("{multiplier}{word}"))
        })
        .collect::<Result<Vec<_>, _>>()
        .map(|words| words.join(" "))
}

pub(crate) fn parse_class_words(words: &str) -> Result<Vec<AcylLeavingClass>, NamingFailure> {
    let mut classes = Vec::new();
    for token in words.split_whitespace() {
        let mut parsed = None;
        // P-14.2.1/P-65.5.1: split the actual class word from its
        // numerical prefix, not a fixed list of whole counted class words.
        for &class in TABLE_6_3_CLASSES {
            let Some(multiplier) = token.strip_suffix(class.class_word()) else {
                continue;
            };
            let count = if multiplier.is_empty() {
                1
            } else {
                let Ok(count) = super::fundamentals::parse_basic_numerical_term(multiplier) else {
                    continue;
                };
                if count == 1 {
                    continue;
                }
                count
            };
            parsed = Some((class, count));
            break;
        }
        let (class, count) =
            parsed.ok_or_else(|| invalid(format!("unknown Table 6.3 class word `{token}`")))?;
        classes.extend(std::iter::repeat_n(class, count));
    }
    if render_class_words(&classes)? != words {
        return Err(invalid("Table 6.3 class words are not in canonical order"));
    }
    Ok(classes)
}

pub(crate) fn attach_classes_to_free_valences(
    fragment: &ChemicalGraphV1,
    classes: &[AcylLeavingClass],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let topology = fragment.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != classes.len()
        || topology
            .sites
            .iter()
            .any(|site| site.order != FreeValenceOrderV1::Single)
    {
        return Err(invalid(
            "Table 6.3 groups must fill every typed single free valence of the acyl group",
        ));
    }
    let mut graph = fragment.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    for site in &topology.sites {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == site.atom)
            .ok_or_else(|| invalid("acyl free-valence atom is absent"))?;
        atom.radical = RadicalState::None;
    }

    for (ordinal, (site, class)) in topology.sites.iter().zip(classes).enumerate() {
        let mut leaving = class.free_valence_graph()?;
        let leaving_topology = leaving.free_valence_topology().map_err(invalid)?;
        let proximal = leaving_topology.sites[0].atom.clone();
        leaving
            .set_free_valence_topology(FreeValenceTopologyV1::default())
            .map_err(invalid)?;
        let tag = format!("p6553-l{}", ordinal + 1);
        let ids = leaving
            .atoms
            .iter()
            .map(|atom| (atom.id.clone(), format!("{tag}-{}", atom.id)))
            .collect::<std::collections::BTreeMap<_, _>>();
        for atom in &mut leaving.atoms {
            atom.id = ids[&atom.id].clone();
        }
        for bond in &mut leaving.bonds {
            bond.id = format!("{tag}-{}", bond.id);
            bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
        }
        let proximal = ids[&proximal].clone();
        let component = graph
            .components
            .first_mut()
            .ok_or_else(|| invalid("acyl fragment has no component"))?;
        component
            .atoms
            .extend(leaving.atoms.iter().map(|atom| atom.id.clone()));
        graph.atoms.extend(leaving.atoms);
        graph.bonds.extend(leaving.bonds);
        graph.bonds.push(BondV1 {
            id: format!("{tag}-attachment"),
            atoms: [site.atom.clone(), proximal],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

impl AcylLeavingClass {
    pub(crate) fn class_word(self) -> &'static str {
        match self {
            Self::Fluoride => "fluoride",
            Self::Chloride => "chloride",
            Self::Bromide => "bromide",
            Self::Iodide => "iodide",
            Self::Azide => "azide",
            Self::Cyanide => "cyanide",
            Self::Isocyanide => "isocyanide",
            Self::Isocyanate => "isocyanate",
            Self::Isothiocyanate => "isothiocyanate",
            Self::Isoselenocyanate => "isoselenocyanate",
            Self::Isotellurocyanate => "isotellurocyanate",
        }
    }

    pub(crate) fn prefix(self) -> &'static str {
        match self {
            Self::Fluoride => "fluoro",
            Self::Chloride => "chloro",
            Self::Bromide => "bromo",
            Self::Iodide => "iodo",
            Self::Azide => "azido",
            Self::Cyanide => "cyano",
            Self::Isocyanide => "isocyano",
            Self::Isocyanate => "isocyanato",
            Self::Isothiocyanate => "isothiocyanato",
            Self::Isoselenocyanate => "isoselenocyanato",
            Self::Isotellurocyanate => "isotellurocyanato",
        }
    }

    pub(crate) fn is_halide(self) -> bool {
        matches!(
            self,
            Self::Fluoride | Self::Chloride | Self::Bromide | Self::Iodide
        )
    }

    pub(crate) fn pseudohalide_rank(self) -> Option<usize> {
        PSEUDOHALIDE_SENIORITY
            .iter()
            .position(|candidate| *candidate == self)
    }

    pub(crate) fn site_seniority_key(self) -> (u8, usize) {
        if self.is_halide() {
            // P-41 Table4.1/class10: all halides precede pseudohalides,
            // but their own site seniority is F > Cl > Br > I. Alphabetical
            // class-word citation remains an independent P-65.5 operation.
            (
                0,
                match self {
                    Self::Fluoride => 0,
                    Self::Chloride => 1,
                    Self::Bromide => 2,
                    Self::Iodide => 3,
                    _ => unreachable!(),
                },
            )
        } else {
            (
                1,
                self.pseudohalide_rank()
                    .expect("every nonhalide Table 6.3 class is a pseudohalide"),
            )
        }
    }

    pub(crate) fn from_class_word(word: &str) -> Option<Self> {
        TABLE_6_3_CLASSES
            .iter()
            .copied()
            .find(|class| class.class_word() == word)
    }

    pub(crate) fn from_prefix(prefix: &str) -> Option<Self> {
        TABLE_6_3_CLASSES
            .iter()
            .copied()
            .find(|class| class.prefix() == prefix)
    }

    /// P-65.5/Table 6.3, PDF p. 608: construct the class group with a typed
    /// single free valence at the atom that bonds to the acyl centre.
    pub(crate) fn free_valence_graph(self) -> Result<ChemicalGraphV1, NamingFailure> {
        let specification: &[(u8, i16, Option<BondKind>)] = match self {
            Self::Fluoride => &[(9, 0, None)],
            Self::Chloride => &[(17, 0, None)],
            Self::Bromide => &[(35, 0, None)],
            Self::Iodide => &[(53, 0, None)],
            Self::Azide => &[
                (7, 0, None),
                (7, 1, Some(BondKind::Double)),
                (7, -1, Some(BondKind::Double)),
            ],
            Self::Cyanide => &[(6, 0, None), (7, 0, Some(BondKind::Triple))],
            Self::Isocyanide => &[(7, 1, None), (6, -1, Some(BondKind::Triple))],
            Self::Isocyanate => &[
                (7, 0, None),
                (6, 0, Some(BondKind::Double)),
                (8, 0, Some(BondKind::Double)),
            ],
            Self::Isothiocyanate => &[
                (7, 0, None),
                (6, 0, Some(BondKind::Double)),
                (16, 0, Some(BondKind::Double)),
            ],
            Self::Isoselenocyanate => &[
                (7, 0, None),
                (6, 0, Some(BondKind::Double)),
                (34, 0, Some(BondKind::Double)),
            ],
            Self::Isotellurocyanate => &[
                (7, 0, None),
                (6, 0, Some(BondKind::Double)),
                (52, 0, Some(BondKind::Double)),
            ],
        };
        let atoms = specification
            .iter()
            .enumerate()
            .map(|(index, &(atomic_number, formal_charge, _))| AtomV1 {
                id: format!("lc-a{}", index + 1),
                atomic_number,
                isotope: None,
                formal_charge,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            })
            .collect::<Vec<_>>();
        let bonds = specification
            .iter()
            .enumerate()
            .skip(1)
            .map(|(index, &(_, _, kind))| BondV1 {
                id: format!("lc-b{index}"),
                atoms: [atoms[index - 1].id.clone(), atoms[index].id.clone()],
                kind: kind.expect("every nonproximal class atom has a preceding bond"),
                dative_direction: None,
            })
            .collect();
        let mut graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            components: vec![ComponentV1 {
                id: "lc-c1".into(),
                atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
                count: 1,
            }],
            atoms,
            bonds,
            stereo: Vec::new(),
            assumptions: Vec::new(),
        };
        graph
            .set_free_valence_topology(FreeValenceTopologyV1 {
                sites: vec![FreeValenceSiteV1 {
                    atom: graph.atoms[0].id.clone(),
                    order: FreeValenceOrderV1::Single,
                }],
            })
            .map_err(invalid)?;
        graph.validate().map_err(invalid)?;
        Ok(graph)
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_table_6_3_class_has_vocabulary_topology_and_priority_data() {
        for class in TABLE_6_3_CLASSES {
            assert_eq!(
                AcylLeavingClass::from_class_word(class.class_word()),
                Some(*class)
            );
            assert_eq!(AcylLeavingClass::from_prefix(class.prefix()), Some(*class));
            let topology = class.free_valence_graph().unwrap();
            assert_eq!(topology.free_valence_topology().unwrap().sites.len(), 1);
            assert_eq!(class.is_halide(), class.pseudohalide_rank().is_none());
            if !class.is_halide() {
                assert!(AcylLeavingClass::Iodide.site_seniority_key() < class.site_seniority_key());
            }
        }
        for pair in PSEUDOHALIDE_SENIORITY.windows(2) {
            assert!(pair[0].pseudohalide_rank() < pair[1].pseudohalide_rank());
        }
        assert_eq!(
            render_class_words(&[AcylLeavingClass::Chloride, AcylLeavingClass::Chloride]).unwrap(),
            "dichloride"
        );
        assert_eq!(
            render_class_words(&[AcylLeavingClass::Chloride, AcylLeavingClass::Bromide]).unwrap(),
            "bromide chloride"
        );
        assert_eq!(
            render_class_words(&[
                AcylLeavingClass::Isothiocyanate,
                AcylLeavingClass::Isothiocyanate,
            ])
            .unwrap(),
            "diisothiocyanate"
        );
        assert_eq!(
            parse_class_words("bromide chloride").unwrap(),
            vec![AcylLeavingClass::Bromide, AcylLeavingClass::Chloride]
        );
        let carbonyl = crate::english::parse_p65_2_1_carbonic_group("carbonyl")
            .unwrap()
            .graph;
        let derivative = attach_classes_to_free_valences(
            &carbonyl,
            &[AcylLeavingClass::Chloride, AcylLeavingClass::Chloride],
        )
        .unwrap();
        assert_eq!(derivative.atoms.len(), carbonyl.atoms.len() + 2);
    }
}
