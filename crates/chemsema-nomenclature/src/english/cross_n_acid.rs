//! P-41/P-44/P-45/P-66.1.1.4: separate acid roles across an actual N-acyl site.
use super::*;

// This certificate is built only from real connected components after
// deleting the actual acyclic amide-N ports. It is never a caller-supplied preferred-name hint.
pub(super) struct AcidRoleDomain {components:Vec<BTreeSet<String>>}
// P-13/P-15/P-103: private acid references cap the actual cut
// interface. An N-O-C port is capped at O, not replaced by amino N.
#[derive(Clone)]
enum AcidArmCap {Nitrogen(String),Oxygen(String)}
struct AcidArmReference {atoms:BTreeSet<String>,caps:Vec<AcidArmCap>}
impl AcidRoleDomain {
    pub(super) fn component_for(&self,path:&[String])->Option<&BTreeSet<String>> {
        self.components.iter().find(|set|path.iter().all(|id|set.contains(id)))
    }
}
// P-66.1.1.4: recognize the actual amide attachment, independently of
// whether an isolated acyl fragment already has a name. A free acid on
// that arm is still a principal-acid candidate, not a failed acyl lookup.
pub(in crate::english) fn is_acyl_attachment(g:&ChemicalGraphV1,root:&str,nitrogen:&str)->bool {
    let links=neighbors(g,root);
    let oxygens=links.iter().filter(|(id,k)|*k==BondKind::Double&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==8)).count();
    oxygens==1&&links.iter().all(|(id,k)| {
        if *id==nitrogen {*k==BondKind::Single}
        else {g.atoms.iter().any(|a|a.id==*id&&match a.atomic_number {8=>*k==BondKind::Double,6=>*k==BondKind::Single,_=>false})}
    })
}
fn component(g:&ChemicalGraphV1,root:&str,cut:Option<&str>,carbon_only:bool)->BTreeSet<String> {
    let mut result=BTreeSet::new();let mut pending=vec![root.to_owned()];
    while let Some(id)=pending.pop(){if cut==Some(id.as_str())||!result.insert(id.clone()){continue;}
        pending.extend(neighbors(g,&id).into_iter().filter(|(n,_)|cut!=Some(*n)&&(!carbon_only||g.atoms.iter().any(|a|a.id==*n&&a.atomic_number==6))).map(|(n,_)|n.to_owned()));
    }result
}

// P-103: restore all actual amino ports on one complete acid arm,
// not a fragment with another intrinsic amino group silently omitted.
fn amino_parent_issues(g:&ChemicalGraphV1,arm:&AcidArmReference)->Result<Vec<NamingFailure>,NamingFailure> {
    let mut ids=arm.atoms.clone();ids.extend(arm.caps.iter().filter_map(|cap|if let AcidArmCap::Nitrogen(n)=cap {Some(n.clone())}else{None}));
    let mut reference=g.clone();reference.atoms.retain(|a|ids.contains(&a.id));
    reference.bonds.retain(|b|b.atoms.iter().all(|id|ids.contains(id)));
    for cap in &arm.caps {match cap {
        AcidArmCap::Nitrogen(n)=>reference.atoms.iter_mut().find(|a|&a.id==n).unwrap().implicit_hydrogens=2,
        AcidArmCap::Oxygen(o)=>{
            let a=reference.atoms.iter_mut().find(|a|&a.id==o).unwrap();
            a.implicit_hydrogens=a.implicit_hydrogens.checked_add(1).ok_or_else(||NamingFailure::InvalidInput {message:"acid-arm oxygen H cap overflow".into()})?;
        },
    }}
    reference.components[0].atoms.retain(|id|ids.contains(id));
    reference.validate().map_err(|message|NamingFailure::InvalidInput {message})?;
    let Some(p)=super::plan_organic_graph(&reference)?.and_then(|p|p.structure) else {
        return Err(NamingFailure::Unresolved {message:"a complete N-linked acid arm lacks its amino-parent candidate interpretation".into(),rule_area:"P-44/P-103 amino parent candidates".into(),causes:vec![]});
    };
    // P-103: an intrinsic alpha/beta amino group also defines a retained
    // parent obligation when a different N port (e.g. ornithine side-chain
    // N) is acylated. Inspect the complete reference, not only the cut N.
    Ok(reference.atoms.iter().filter(|a|a.atomic_number==7)
        // An incorporated primary amide can render as amino+oxo; it is
        // not an alpha/beta amino-acid nitrogen merely by that text role.
        .filter(|n|!neighbors(&reference,&n.id).iter().any(|(root,_)|is_acyl_attachment(&reference,root,&n.id)))
        .filter_map(|n|amido_prefix::amino_reference_rule(&p,&n.id).map(|rule| {
            // P-100/P-103: preserve a certified complete beta-alanine
            // arm's edition scope even when another original parent wins.
            if amido_prefix::beta_amino_parent_without_selected_pin(&p) {
                if let Some(issue)=super::super::general::preferred_name_domain_issue(super::super::general::PreferredNameDomain::NaturalProductWithoutSelectedPin){return issue;}
            }
            NamingFailure::Unresolved {
        message:format!("original N-linked acid arm retains its complete amino-parent obligation at {} even when another carbon parent wins; semisystematic/systematic PIN selection has not been established",n.id),
        rule_area:rule.into(),causes:vec![],
    }})).collect())
}

// P-41/P-44/P-66: remove actual amide N ports simultaneously, then
// certify the quotient as a tree. Carbon rings inside a component remain
// intact. A reconnecting N/O path is not an independently detachable arm.
fn acid_role_domain(g:&ChemicalGraphV1,ns:&[&crate::graph::AtomV1],acids:&[&FunctionalOccurrence])
    ->Option<(AcidRoleDomain,Vec<AcidArmReference>)> {
    let cut=ns.iter().map(|n|n.id.clone()).collect::<BTreeSet<_>>();
    let mut seen=cut.clone();let mut components=Vec::new();
    for atom in &g.atoms {
        if seen.contains(&atom.id){continue;}
        let mut part=BTreeSet::new();let mut pending=vec![atom.id.clone()];
        while let Some(id)=pending.pop(){if cut.contains(&id)||!part.insert(id.clone()){continue;}
            pending.extend(neighbors(g,&id).into_iter().filter(|(id,_)|!cut.contains(*id)).map(|(id,_)|id.to_owned()));}
        seen.extend(part.iter().cloned());components.push(part);
    }
    let mut edges=0;let mut caps=vec![Vec::new();components.len()];
    for n in ns {
        let links=neighbors(g,&n.id);
        if links.iter().filter(|(id,_)|is_acyl_attachment(g,id,&n.id)).count()==0{return None;}
        let mut attached=BTreeSet::new();
        for (root,_) in links {
            let i=components.iter().position(|c|c.contains(root))?;
            if !attached.insert(i){return None;}
            // Restore the complete acid scaffold including primary-amide
            // N ports. Intrinsic amino groups may occur on the acyl side
            // (glutamine); the local prefix reference cannot erase them.
            caps[i].push(if g.atoms.iter().any(|a|a.id==root&&a.atomic_number==8) {AcidArmCap::Oxygen(root.into())}else{AcidArmCap::Nitrogen(n.id.clone())});
            edges+=1;
        }
    }
    if edges+1!=components.len()+ns.len(){return None;}
    let mut parts=Vec::new();let mut amino_refs=Vec::new();
    for (i,arm) in components.into_iter().enumerate() {
        let acid_sites=acids.iter().filter_map(|f|if let FunctionalOccurrence::Carboxyl {carbon,..}=f {arm.contains(carbon).then_some(carbon)}else{None}).collect::<Vec<_>>();
        if acid_sites.is_empty(){continue;}
        let cc=component(g,acid_sites[0],None,true);
        if acid_sites.iter().any(|id|!cc.contains(*id)){return None;}
        // P-68.3.1.1.1.5/P-41: ordinary N-O-C is a real acid
        // interface too. Preserve its carbon scaffold and cap O only in
        // the private reference. An O-acyl port retains its real carbonyl;
        // its mapped pseudoketone prefix is owned separately from this cap.
        for n in ns {for (root,_) in neighbors(g,&n.id).into_iter().filter(|(id,_)|arm.contains(*id)) {
            if g.atoms.iter().any(|a|a.id==root&&a.atomic_number==8) {
                let links=neighbors(g,root);let other=links.iter().filter(|(id,_)|*id!=n.id).collect::<Vec<_>>();
                let [(carbon,k)]=other.as_slice()else{return None;};
                if *k!=BondKind::Single||!cc.contains(*carbon)||acid_sites.iter().any(|id|id.as_str()==*carbon){return None;}
            }else if !cc.contains(root)||acid_sites.iter().any(|id|id.as_str()==root){return None;}
        }}
        if !caps[i].is_empty(){amino_refs.push(AcidArmReference {atoms:arm,caps:caps[i].clone()});}
        parts.push(cc);
    }
    (parts.len()>=2).then_some((AcidRoleDomain {components:parts},amino_refs))
}
struct AcidRoleContext {domain:AcidRoleDomain,amino_refs:Vec<AcidArmReference>,acids:Vec<FunctionalOccurrence>}
fn recognize(g:&ChemicalGraphV1)->Result<Option<AcidRoleContext>,NamingFailure> {
    // P-66.1.1.4: establish this real N-acyl operation before any
    // computation budget or parent role can affect an unrelated graph.
    let ns=g.atoms.iter().filter(|n|n.atomic_number==7&&n.implicit_hydrogens<=1&&n.formal_charge==0&&n.radical==RadicalState::None).filter(|n| {
        // P-68.3.1.1.1/P-66.1.1.3.2: a real oxygen child does not
        // erase the two carbon-acyl acid arms or change neutral N valence.
        let links=neighbors(g,&n.id);links.len()+usize::from(n.implicit_hydrogens)==3&&links.iter().all(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|a|a.id==*id&&matches!(a.atomic_number,6|8)))
            &&links.iter().any(|(id,_)|is_acyl_attachment(g,id,&n.id))
            &&links.iter().enumerate().all(|(i,(root,_))|links[i+1..].iter().all(|(other,_)|!component(g,root,Some(&n.id),false).contains(*other)))
    }).collect::<Vec<_>>();
    if ns.is_empty(){return Ok(None);}
    g.validate().map_err(|message|NamingFailure::InvalidInput {message})?;crate::engine::validate_public_graph_semantics(g)?;
    if g.components.len()!=1||g.components[0].count!=1||!g.stereo.is_empty()
        ||g.atoms.iter().any(|a|a.isotope.is_some()||a.formal_charge!=0||a.radical!=RadicalState::None)
        ||!g.free_valence_topology().map_err(|message|NamingFailure::InvalidInput {message})?.sites.is_empty()
        ||has_noncarbon_oxoacid(g){return Ok(None);}
    let facts=functional_occurrences(g).map_err(|message|NamingFailure::InvalidInput {message})?;
    if principal_functional_class(g,&facts)!=Some("acids"){return Ok(None);}
    let acid_facts=facts.iter().filter(|f|matches!(f,FunctionalOccurrence::Carboxyl {..})).collect::<Vec<_>>();if acid_facts.len()<2{return Ok(None);}
    let Some((domain,amino_refs))=acid_role_domain(g,&ns,&acid_facts) else{return Ok(None);};
    check_mapped_atom_budget(g.atoms.len())?;
    Ok(Some(AcidRoleContext {domain,amino_refs,acids:acid_facts.into_iter().cloned().collect()}))
}
fn reference_issues(g:&ChemicalGraphV1,refs:&[AcidArmReference])->Result<Vec<NamingFailure>,NamingFailure> {
    let mut issues=Vec::new();for arm in refs {issues.extend(amino_parent_issues(g,arm)?);}Ok(issues)
}
// Shared qualification of the complete original acid arms; consumers cannot
// infer it from a locally selected acyl name or an amino+oxo spelling.
pub(in crate::english) fn preferred_issues(g:&ChemicalGraphV1)->Result<Option<Vec<NamingFailure>>,NamingFailure> {
    recognize(g)?.map(|context|reference_issues(g,&context.amino_refs)).transpose()
}
// P-41/P-44: enumerate every real acid component once for both
// substitutive planning and the prior eligibility of repeated parents.
fn acid_candidates(g:&ChemicalGraphV1,context:&AcidRoleContext)->Result<(Vec<Vec<String>>,Vec<GroupAssignment>),NamingFailure> {
    let acid_facts=context.acids.iter().collect::<Vec<_>>();
    let mut paths=Vec::new();let mut groups=Vec::new();
    for cc in &context.domain.components {
        let local=acid_facts.iter().filter_map(|f|match f {FunctionalOccurrence::Carboxyl {carbon,..} if cc.contains(carbon)=>Some(GroupAssignment {occurrence:(**f).clone(),role:GroupRole::PrincipalAcid,parent_atom:carbon.clone()}),_=>None}).collect::<Vec<_>>();
        let Some(candidates)=terminal_suffix_parent::candidate_paths_in_component(g,cc,&local,true)? else {
            return Err(NamingFailure::Unresolved {message:"an actual senior acid component lacks its full parent candidate generator".into(),rule_area:"P-44/P-45 cross-N acid roles".into(),causes:vec![]});
        };
        paths.extend(candidates);groups.extend(local);
    }
    Ok((paths,groups))
}
// P-44 precedes P-45.1: a repeated parent cannot displace a senior
// acid elsewhere in the actual molecule. Compare the same mapped paths,
// not H-capped names or the number of repeated fragments alone.
pub(in crate::english) fn senior_acid_paths(g:&ChemicalGraphV1)->Result<Option<Vec<Vec<String>>>,NamingFailure> {
    let Some(context)=recognize(g)?else{return Ok(None);};
    let (paths,groups)=acid_candidates(g,&context)?;
    Ok(Some(carbon_parent::senior_acid_paths(g,paths,&groups)?))
}
pub(super) fn plan(g:&ChemicalGraphV1)->Result<Option<NameConstructionPlan>,NamingFailure> {
    let Some(AcidRoleContext {domain,amino_refs,acids})=recognize(g)? else{return Ok(None);};
    let context=AcidRoleContext {domain,amino_refs,acids};
    let preferred_issues=reference_issues(g,&context.amino_refs)?;
    let (paths,groups)=acid_candidates(g,&context)?;
    let mut result=carbon_parent::select_paths_in_domain(g,paths,&groups,None,Some(&context.domain))?;
    if let Some(plan)=result.as_mut().and_then(|p|p.structure.as_mut()) {plan.preferred_issues.extend(preferred_issues);}
    Ok(result)
}
