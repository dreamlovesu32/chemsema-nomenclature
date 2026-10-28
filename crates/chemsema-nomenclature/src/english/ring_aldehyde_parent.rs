//! P-44.1.1/.1.2.2/P-66.6.1: actual single carbon-ring parent candidates.
use super::*;

// P-22.1/P-66.6.1.1.3: one topology predicate is shared with the
// P66 compatibility consumer, so unrelated acyclic/heterocyclic/multiring
// domains never enter this new provider merely because they contain CHO.
fn carbon_cycle(
    g: &ChemicalGraphV1,
    carbons: &BTreeSet<String>,
) -> Option<(BTreeSet<String>, Vec<String>, ParentFamily)> {
    if g.bonds.len() != g.atoms.len() {
        return None;
    }
    let path=crate::chemistry::simple_carbon_cycle(g,carbons).ok()??;
    if path.len()<3 {return None;}
    let core=path.iter().cloned().collect::<BTreeSet<_>>();
    let saturated = g
        .bonds
        .iter()
        .filter(|b| b.atoms.iter().all(|a| core.contains(a)))
        .all(|b| b.kind == BondKind::Single);
    let family = if saturated {
        ParentFamily::SaturatedCarbonRing
    } else if crate::chemistry::benzene_core_atoms(g)
        .ok()
        .flatten()
        .is_some_and(|atoms| atoms == core)
    {
        ParentFamily::BenzeneParent
    } else {
        return None;
    };
    Some((core, path, family))
}

pub(super) fn applicable(g: &ChemicalGraphV1) -> bool {
    if g.atoms.len() > 256
        || g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || g.atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
        || !g.free_valence_topology().is_ok_and(|f| f.sites.is_empty())
    {
        return false;
    }
    let carbons = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect();
    carbon_cycle(g, &carbons).is_some()
}

// P-44/P-66.6.1.1.3: strip pendant carbon trees to discover the real core.
// One ordinary saturated cycle or benzene is represented; no ring is inferred
// from atom storage and no closure bond is discarded to make an acyclic parent.
// P-14.4/P-44/P-45: numbered physical ring plus every pendant atom
// proves equivalence. Full colored-graph comparison also retains cyclic
// side groups; it does not recursively assume every pendant is a tree.
pub(super) fn numbered_equivalent(p: &MappedNamePlan, written: &[String]) -> bool {
    let selected = p
        .numbering
        .iter()
        .map(|n| n.atom.clone())
        .collect::<Vec<_>>();
    numbered_mapping_equivalent(&p.graph,p.family,&selected,written)
}
pub(super) fn numbered_mapping_equivalent(graph:&ChemicalGraphV1,family:ParentFamily,selected:&[String],written:&[String])->bool {
    if selected.len() != written.len()
        || selected.iter().collect::<BTreeSet<_>>() != written.iter().collect::<BTreeSet<_>>()
    {
        return false;
    }
    let core = selected.iter().cloned().collect::<BTreeSet<_>>();
    let mut reference=graph.clone();
    // P-22.1.2: only a validated actual benzene core receives the private
    // encoding certificate. Neither H/charge nor original edges are repaired.
    if matches!(family,ParentFamily::BenzeneParent|ParentFamily::PhenolParent) {
        if benzene_cycle(&reference,&core,&selected[0]).is_none() {return false;}
        for bond in &mut reference.bonds {if bond.atoms.iter().all(|a|core.contains(a)) {bond.kind=BondKind::Aromatic;}}
    }
    let colors=|path:&[String]|path.iter().enumerate().map(|(i,id)|(id.clone(),i+1)).collect();
    reference.is_isomorphic_to_with_atom_colors(&reference,&colors(&selected),&colors(written)).unwrap_or(false)
}

// P-66.6.1.1.3/.1.2.1: the selected mapped ring and original CHO
// occurrences reach text only here, after their actual child/numbering choice.
pub(super) fn render(p: &MappedNamePlan) -> Result<NamingResult, NamingFailure> {
    let mut locants = p
        .groups
        .iter()
        .filter(|g| g.role == GroupRole::PrincipalAldehyde)
        .map(|g| p.locant(&g.parent_atom))
        .collect::<Vec<_>>();
    locants.sort_unstable();
    let count = locants.len();
    let benzene = p.family == ParentFamily::BenzeneParent;
    let name = if benzene && count == 1 {
        "benzaldehyde".into()
    } else {
        let hydride = if benzene {
            "benzene".into()
        } else if p.family==ParentFamily::SaturatedCarbonRing {
            format!("cyclo{}ane", carbon_root(p.numbering.len())?)
        } else if p.family==ParentFamily::UnsaturatedCarbonChain {
            let bonds=p.parent_multiple_bonds();
            super::super::advanced::unsaturation_ending(&carbon_root(p.numbering.len())?,
                &bonds.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>(),
                &bonds.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>()).map_err(|e|unsupported(&e))?
        } else {format!("{}ane",carbon_root(p.numbering.len())?)};
        // P-14.3.4.2/.5: one parent atom or full uniform replacement
        // has no independently variable suffix position.
        let exhaustive=p.substituents.is_empty()&&p.numbering.iter().enumerate().all(|(i,n)|
            p.groups.iter().filter(|g|g.role==GroupRole::PrincipalAldehyde&&g.parent_atom==n.atom).count()==
                if benzene {1}else if p.family==ParentFamily::SaturatedCarbonRing {2}else{
                    let used=p.parent_multiple_bonds().iter().filter(|(l,_)|*l==i||*l==i+1).map(|(_,k)|if *k==BondKind::Double {1}else{2}).sum::<usize>();
                    (if p.numbering.len()==1 {4usize}else if i==0||i+1==p.numbering.len(){3}else{2}).saturating_sub(used)});
        let positions = if p.numbering.len()==1||exhaustive||count == 1 && p.substituents.is_empty() {
            String::new()
        } else {
            format!(
                "-{}-",
                locants
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            )
        };
        let term = if count == 1 {
            String::new()
        } else {
            super::super::fundamentals::basic_numerical_term(count).map_err(|e| unsupported(&e))?
        };
        format!("{hydride}{positions}{term}carbaldehyde")
    };
    let mut trace = decision(
        "P-66.6.1",
        "constructed counted external aldehyde suffixes from actual CHO occurrences and their mapped carriers",
    );
    trace.source_section = if benzene && count == 1 {
        "P-66.6.1.2.1"
    } else if matches!(p.family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain) {
        "P-66.6.1.1.2"
    } else {"P-66.6.1.1.3"}
    .into();
    let mut decisions = vec![
        trace,
        decision(
            "P-44.1.1",
            "compared actual incorporated and external principal occurrence counts before lower parent criteria",
        ),
        decision(
            "P-44.1.2.2",
            "applied ring preference only after maximum suffix occurrence count",
        ),
    ];
    if !p.substituents.is_empty() {
        decisions.push(decision("P-66.6.4","retained the actual aldehyde parent and expressed mapped subordinate groups by prefixes under class and numbering priority"));
    }
    let facts = functional_occurrences(&p.graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if facts
        .iter()
        .filter(|f| {
            matches!(f, FunctionalOccurrence::Carbonyl { .. })
                && classical_carbonyl_class(&p.graph, f) == Some("aldehydes")
        })
        .count()
        > count
    {
        let mut d = decision(
            "P-66.6.1",
            "kept an actual terminal CHO in the numbered carbon child and expressed its oxygen by oxo",
        );
        d.source_section = "P-66.6.1.3".into();
        decisions.push(d);
    }
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: vec![],
    })
}
