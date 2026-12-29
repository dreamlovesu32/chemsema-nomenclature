//! P-66.1.1.3/P-66.1.7: actual amide N children and a distinct primary precursor.
use super::plan::{GroupRole, MappedNamePlan, SubstituentAttachment};
use crate::graph::{BondKind, ChemicalGraphV1, RadicalState};
use crate::{NamingFailure, NamingResult};

#[derive(Debug, Clone)]
pub struct MappedAmidePlan {
    graph: ChemicalGraphV1,
    parent: MappedNamePlan,
    children: Vec<SubstituentAttachment>,
    nitrogen_locants: std::collections::BTreeMap<String,super::fundamentals::Locant>,
}
impl MappedAmidePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn parent(&self) -> &MappedNamePlan {
        &self.parent
    }
    pub fn nitrogen_children(&self) -> &[SubstituentAttachment] {
        &self.children
    }
    pub fn render(&self) -> Result<NamingResult, NamingFailure> {
        self.render_for(crate::NameKind::Preferred)
    }
    // P-12.1/.4/P-66.1.1.3/P-68.3.1.1.1.3: a verified General
    // subordinate word remains usable while its PIN choice is unresolved.
    // Other failures are not permission to manufacture a General name.
    pub(crate) fn preferred_issue(&self)->Option<NamingFailure> {
        self.children.iter().find_map(super::plan::substituent_preferred_issue)
    }
    pub fn render_for(&self,kind:crate::NameKind)->Result<NamingResult,NamingFailure> {
        let issue=self.preferred_issue();
        if let Some(issue)=&issue {
            // P-100/P-103.2.5/P-66: this child already has a complete
            // General construction. An edition-unassigned PIN is admissible
            // in General mode, separately from an unsupported operation.
            let edition_scope=super::general::preferred_name_domain_issue(super::general::PreferredNameDomain::NaturalProductWithoutSelectedPin);
            if kind!=crate::NameKind::Systematic||!(matches!(issue,NamingFailure::Unresolved {..})||edition_scope.as_ref()==Some(issue)) {return Err(issue.clone());}
        }
        let mut named=if self.nitrogen_locants.len()==1 {
            self.parent.render_amide_with_substituents(self.nitrogen_locants.keys().next().unwrap(),&self.children)
        }else {self.parent.render_amide_sites_with_substituents(&self.children,&self.nitrogen_locants)}?;
        if self.children.iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Phenyl {..}|super::plan::SubstituentStructure::CarbonRing {aromatic:true,..})) {
            named.decisions.push(crate::RuleDecision{rule_id:"en.iupac2013.p-66.1.1.3.4".into(),source_section:"P-66.1.1.3.4".into(),
                summary:"expressed the amide N-bound phenyl group and its own numbered children as an N substituent".into()});
        }
        // P-65.1.3.4/P-68.3.1.1.1: retain the actual oxygen-specific
        // operation in the public trace, independently of amide numbering.
        if self.children.iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Hydroxy {..}|super::plan::SubstituentStructure::ChalcogenEther {atomic_number:8,..})) {
            if self.children.iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Hydroxy {..})
                &&self.graph.atoms.iter().any(|a|a.id==c.parent_atom&&a.atomic_number==7&&a.implicit_hydrogens==1)) {
                named.decisions.push(crate::RuleDecision {
                    rule_id:"en.iupac2013.p-65.1.3.4.hydroxamic".into(),
                    source_section:"P-65.1.3.4".into(),
                    summary:"the actual C(=O)-NH-OH linkage admits the general hydroxamic suffix and selects an N-hydroxy amide for the preferred name".into(),
                });
                named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-66.1.1.3.2.n-hydroxy-amide".into(),
                    source_section:"P-66.1.1.3.2".into(),summary:"named the actual carbonyl-bound NH-OH group as an N-hydroxy amide".into()});
            }
            let oxy=self.children.iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::ChalcogenEther {atomic_number:8,..}));
            let acyl=self.children.iter().any(super::plan::is_o_acyl_child);
            named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-68.3.1.1.1.mapped".into(),source_section:if acyl {"P-68.3.1.1.1.2/.3"}else if oxy {"P-68.3.1.1.1.3"}else{"P-68.3.1.1.1.1"}.into(),summary:"preserved actual N-OH, N-O-organyl or distinct O-acyl substitution on the senior amide, including complete oxygen-bound children".into()});
        }
        if self.children.iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Acyl {..})) {
            named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p-66.1.2.mapped".into(),source_section:"P-66.1.2".into(),summary:"selected the senior actual primary-amide component by the shared P44 profile and retained every junior acyl as a mapped N child".into()});
        }
        // P-66.2.1: on an acyclic N-acyl primary amide, the same NH
        // carries the selected carbonyl and one distinct acyl child.
        for child in &self.children {
            if matches!(child.structure,super::plan::SubstituentStructure::Acyl {..})
                && self.graph.atoms.iter().any(|a|a.id==child.parent_atom && a.atomic_number==7 && a.implicit_hydrogens==1) {
                named.decisions.push(crate::RuleDecision {
                    rule_id:"en.iupac2013.p66.2.1.mapped-n-acyl".into(),
                    source_section:"P-66.2.1/P-66.1.2.1".into(),
                    summary:format!("retained the distinct acyl carbon {} on amide NH {}",child.attachment_atom,child.parent_atom),
                });
            }
        }
        if let Some(issue)=issue {
            named.kind=crate::NameKind::Systematic;
            named.warnings.push(format!("subordinate preferred-parent status: {issue:?}"));
            named.decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p12.general-amide-child".into(),source_section:"P-12.1/P-12.4/P-66.1.1.3".into(),summary:"retained the verified complete General amide construction without granting the subordinate acyl a preferred-parent designation".into()});
        }
        Ok(named)
    }
    pub fn nitrogen_locants(&self)->&std::collections::BTreeMap<String,super::fundamentals::Locant>{&self.nitrogen_locants}
    // The source suffix atoms are supplied by the direct AST, not rediscovered
    // by storage order or by comparing the generator's complete name.
    pub(crate) fn source_numbering_qualified(&self,carbons:usize,sites:&[(String,String,String)])->bool {
        if carbons!=self.parent.numbering().len()||sites.len()!=self.nitrogen_locants.len(){return false;}
        let mut source=self.graph.atoms.iter().take(carbons).map(|a|a.id.clone()).collect::<Vec<_>>();
        let mut positions=std::collections::BTreeMap::<usize,Vec<String>>::new();
        for (carbon,_,nitrogen) in sites {
            let carrier=source.iter().position(|id|id==carbon).or_else(||self.graph.bonds.iter().filter(|b|b.atoms.contains(carbon)).find_map(|b|source.iter().position(|id|b.atoms.contains(id))));
            let Some(carrier)=carrier else{return false;};positions.entry(carrier+1).or_default().push(nitrogen.clone());
        }
        source.extend(positions.into_values().flatten());
        super::rooted_residue::numbered_graph_equivalent(&self.graph,&source,&self.parent.amide_numbering_anchors(&self.nitrogen_locants))
    }
}

// P-66.1.1.3.1.1/P-41: carbonyl-bound N determines this suffix operation;
// the primary reference selects the corresponding acid parent with unchanged
// lower functions. Every independent amide site is collected before a shared
// precursor is selected; a shared N or carbonyl belongs to a different owner.
pub fn plan_substituted_amide(
    g: &ChemicalGraphV1,
) -> Result<Option<MappedAmidePlan>, NamingFailure> {
    plan_in_context(g,AmideParentContext::CompleteMolecule)
}
// P-29/P-66.1.1.4.3: an actual source amido unit exposes one N
// free valence; its closed H-capped reference is not a complete molecule PIN.
pub(crate) fn plan_amido_prefix_reference(g:&ChemicalGraphV1,nitrogen:&str)->Result<Option<MappedAmidePlan>,NamingFailure> {
    let Some(n)=g.atoms.iter().find(|a|a.id==nitrogen&&a.atomic_number==7&&a.implicit_hydrogens>=1) else{return Ok(None);};
    plan_in_context(g,AmideParentContext::AmidoPrefix {nitrogen:&n.id})
}
// P-66.1.1.4.3: an actual multiplicative amido centre exposes
// these exact N ports; retain its N children in the complete mapped amide.
pub(crate) fn plan_amido_link_reference(g:&ChemicalGraphV1,nitrogens:&std::collections::BTreeSet<String>)->Result<Option<MappedAmidePlan>,NamingFailure> {
    plan_in_context(g,AmideParentContext::AmidoLink {nitrogens})
}
#[derive(Clone,Copy)]
pub(crate) enum AmideParentContext<'a> {CompleteMolecule,AmidoPrefix {nitrogen:&'a str},AmidoLink {nitrogens:&'a std::collections::BTreeSet<String>}}
fn plan_in_context(g:&ChemicalGraphV1,context:AmideParentContext<'_>)->Result<Option<MappedAmidePlan>,NamingFailure> {
    g.validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    // Implementation bound shared with the migrated parent/residue families;
    // decline before local perception on a large unrelated carbon graph.
    if g.atoms.len() > 256 || !g.atoms.iter().any(|a| a.atomic_number == 7) {
        return Ok(None);
    }
    if g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || g.atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    crate::engine::validate_public_graph_semantics(g)?;
    // P-66.1.1.4/P-66.1.2: open amido fragments have a different
    // operation; a closed primary precursor must not inherit their free sites.
    if !g.free_valence_topology().map_err(|message|NamingFailure::InvalidInput {message})?.sites.is_empty(){return Ok(None);}
    // P-41/P-65.3/P-67: the original senior noncarbon acid is not
    // erased by constructing an amide precursor.
    if super::plan::has_noncarbon_oxoacid(g) {return Ok(None);}
    let facts = crate::chemistry::functional_occurrences(g)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let carbonyls = facts
        .iter()
        .filter_map(|f| {
            if let crate::chemistry::FunctionalOccurrence::Carbonyl { carbon, .. } = f {
                Some(carbon)
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let mut sites = Vec::new();
    for carbon in carbonyls {
        for b in g
            .bonds
            .iter()
            .filter(|b| b.kind == BondKind::Single && b.atoms.contains(carbon))
        {
            let other = b.atoms.iter().find(|id| *id != carbon).unwrap();
            if let Some(n) = g
                .atoms
                .iter()
                .find(|a| &a.id == other && a.atomic_number == 7)
            {
                sites.push((carbon, n));
            }
        }
    }
    use std::collections::BTreeSet;
    // P-66.1.1.4.3: only this source-bound N is the prefix site;
    // other genuine amide functions remain within its complete N children.
    match context {
        AmideParentContext::AmidoPrefix {nitrogen}=>sites.retain(|(_,n)|n.id==nitrogen),
        AmideParentContext::AmidoLink {nitrogens}=>{
            sites.retain(|(_,n)|nitrogens.contains(&n.id));
            if sites.iter().map(|(_,n)|n.id.clone()).collect::<BTreeSet<_>>()!=*nitrogens{return Ok(None);}
        },
        AmideParentContext::CompleteMolecule=>{},
    }
    if sites.is_empty() || sites.iter().map(|(c,_)|*c).collect::<BTreeSet<_>>().len()!=sites.len() {return Ok(None);}
    // P-41: a private NH2 precursor cannot erase a senior occurrence from
    // an N child. Compare the original graph, including actual class-10 acyl
    // halide/pseudohalide sites which the ordinary suffix facts do not cover.
    let amide_rank=super::preferred::p41_seniority_class_rank("amides").expect("registered amide class");
    if matches!(context,AmideParentContext::CompleteMolecule)&&super::plan::principal_functional_class(g,&facts).is_some_and(|class|
        super::preferred::p41_seniority_class_rank(class).is_some_and(|rank|rank<amide_rank))
        || !super::acyl_class_plan::acyl_class_occurrences(g)?.is_empty() {return Ok(None);}
    // P-66.1.2: two/three acyl groups on one nitrogen use the senior
    // primary amide as parent. Junior carbonyls remain complete typed N
    // children; the original graph and all its senior groups stay unchanged.
    let unique_n=sites.iter().map(|(_,n)|n.id.clone()).collect::<BTreeSet<_>>();
    if unique_n.len()!=sites.len() {
        if unique_n.len()!=1{return Ok(None);}
        let Some(carbon)=super::p66_secondary_hidden_amides::mapped_carbon_multiacyl_center(g,unique_n.first().unwrap(),context)?else{return Ok(None);};
        sites.retain(|(c,_)|**c==carbon);
    }
    let site_atoms=sites.iter().flat_map(|(c,n)|[(*c).clone(),n.id.clone()]).collect::<BTreeSet<_>>();
    let mut all_children=Vec::new();let mut removed=BTreeSet::new();
    for (carbon,n) in &sites {
        let links = g
        .bonds
        .iter()
        .filter(|b| b.atoms.contains(&n.id))
        .collect::<Vec<_>>();
    if links.len() + usize::from(n.implicit_hydrogens) != 3
        || links.iter().any(|b| {
            b.kind != BondKind::Single
                || !b
                    .atoms
                    .iter()
                    .filter(|id| *id != &n.id)
                    // P-65.1.3.4/P-68.3.1.1.1: actual N-O children
                    // are ordinary substituted amides, not lost N-C groups.
                    .all(|id| g.atoms.iter().any(|a| &a.id == id && matches!(a.atomic_number,6|8)))
        })
    {
        return Ok(None);
    }
    let Some((children, accounted)) =
        super::amine_plan::subordinate_amino_children(g, &n.id, carbon)?
    else {
        return Ok(None);
    };
    if children.len()>2 || children.len()+usize::from(n.implicit_hydrogens)!=2 {return Ok(None);}
    let atoms=accounted.into_iter().filter(|id|id!=&n.id).collect::<BTreeSet<_>>();
    if !atoms.is_disjoint(&site_atoms)||!atoms.is_disjoint(&removed){return Ok(None);}
    removed.extend(atoms);
    // Each attachment retains its original parent N identity.
    all_children.extend(children);
    }
    // A primary amide is still a valid H-capped amido precursor. Only
    // complete-molecule dispatch requires actual N substitution here;
    // otherwise every simple acetamido prefix loses its source proof.
    if all_children.is_empty()&&matches!(context,AmideParentContext::CompleteMolecule){return Ok(None);}
    let mut reference = g.clone();
    reference
        .atoms
        .retain(|a| !removed.contains(&a.id));
    reference.bonds.retain(|b| {
        b.atoms
            .iter()
            .all(|id| reference.atoms.iter().any(|a| &a.id == id))
    });
    reference.components[0]
        .atoms
        .retain(|id| reference.atoms.iter().any(|a| &a.id == id));
    for (_,n) in &sites {reference.atoms.iter_mut().find(|a|a.id==n.id).unwrap().implicit_hydrogens=2;}
    // P-66.1.1.4.3/P-65.1.2.2.3: only a source-bound amido
    // operation may keep free COOH as carboxy while its exact primary
    // amide site supplies the prefix suffix. Whole molecules retain P41.
    let reference_plan=match context {
        AmideParentContext::CompleteMolecule=>super::plan::plan_organic_graph(&reference)?,
        AmideParentContext::AmidoPrefix {..}|AmideParentContext::AmidoLink {..}=>super::plan::plan_amido_reference(&reference,&sites.iter().map(|(c,_)|(*c).clone()).collect())?,
    };
    let Some(parent) = reference_plan.and_then(|p| p.structure)
    else {
        return Ok(None);
    };
    if parent
        .groups()
        .iter()
        .filter(|g| g.role == GroupRole::PrincipalAmide)
        .count()
        != sites.len()
    {
        return Ok(None);
    }
    let (parent,nitrogen_locants)=if sites.len()==1 {(parent,std::collections::BTreeMap::from([(sites[0].1.id.clone(),super::fundamentals::Locant::ItalicElement("N".into()))]))}
        else {parent.with_suffix_n_numbering(g,&all_children)?};
    let plan = MappedAmidePlan {
        graph: g.clone(),
        parent,
        children: all_children,
        nitrogen_locants,
    };
    // P-12/P-66: construction validity does not require a resolved PIN.
    // Strict callers still use render(), while General consumers retain status.
    plan.render_for(crate::NameKind::Systematic)?;
    Ok(Some(plan))
}
