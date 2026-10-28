//! P-41/P-44/P-45/P-66.1.1.4: separate acid roles across an actual N-acyl site.
use super::*;

// This certificate is built only from real connected components after
// deleting one actual N. It is never a caller-supplied preferred-name hint.
pub(super) struct AcidRoleDomain {components:Vec<BTreeSet<String>>,amino_arms:Vec<BTreeSet<String>>,nitrogen:String}
impl AcidRoleDomain {
    pub(super) fn component_for(&self,path:&[String])->Option<&BTreeSet<String>> {
        self.components.iter().find(|set|path.iter().all(|id|set.contains(id)))
    }
}
// P-66.1.1.4: recognize the actual amide attachment, independently of
// whether an isolated acyl fragment already has a name. A free acid on
// that arm is still a principal-acid candidate, not a failed acyl lookup.
fn is_acyl_attachment(g:&ChemicalGraphV1,root:&str,nitrogen:&str)->bool {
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

// A private reference proves whether this complete arm is an amino parent.
// Only the two removed N junctions are H-capped; this view never replaces
// the original input or its other arms in the selected naming plan.
fn amino_parent_issue(g:&ChemicalGraphV1,arm:&BTreeSet<String>,nitrogen:&str)->Result<Option<NamingFailure>,NamingFailure> {
    let mut ids=arm.clone();ids.insert(nitrogen.into());
    let mut reference=g.clone();
    reference.atoms.retain(|a|ids.contains(&a.id));
    reference.bonds.retain(|b|b.atoms.iter().all(|id|ids.contains(id)));
    let n=reference.atoms.iter_mut().find(|a|a.id==nitrogen).unwrap();n.implicit_hydrogens=2;
    reference.components[0].atoms.retain(|id|ids.contains(id));
    reference.validate().map_err(|message|NamingFailure::InvalidInput {message})?;
    let Some(p)=super::plan_organic_graph(&reference)?.and_then(|p|p.structure) else {
        return Err(NamingFailure::Unresolved {message:"a complete N-linked acid arm lacks its amino-parent candidate interpretation".into(),rule_area:"P-44/P-103 amino parent candidates".into(),causes:vec![]});
    };
    Ok(amido_prefix::amino_reference_rule(&p,nitrogen).map(|rule|NamingFailure::Unresolved {
        message:format!("original N-linked acid arm at {nitrogen} retains its amino-parent obligation even when another carbon parent wins; semisystematic/systematic PIN selection has not been established"),
        rule_area:rule.into(),causes:vec![],
    }))
}
pub(super) fn plan(g:&ChemicalGraphV1)->Result<Option<NameConstructionPlan>,NamingFailure> {
    // P-66.1.1.4: establish this real N-acyl operation before any
    // computation budget or parent role can affect an unrelated graph.
    let ns=g.atoms.iter().filter(|n|n.atomic_number==7&&n.implicit_hydrogens<=1&&n.formal_charge==0&&n.radical==RadicalState::None).filter(|n| {
        let links=neighbors(g,&n.id);links.len()+usize::from(n.implicit_hydrogens)==3&&links.iter().all(|(id,k)|*k==BondKind::Single&&g.atoms.iter().any(|a|a.id==*id&&a.atomic_number==6))
            &&links.iter().any(|(id,_)|is_acyl_attachment(g,id,&n.id))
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
    let mut domains=Vec::new();
    for n in ns {
        let arms=neighbors(g,&n.id).iter().map(|(root,_)|component(g,root,Some(&n.id),false)).collect::<Vec<_>>();
        // P-29/P-66: a reconnection is a ring operation, not independent
        // independent N children. Every original atom must belong once.
        if arms.iter().enumerate().any(|(i,a)|arms[i+1..].iter().any(|b|!a.is_disjoint(b)))||arms.iter().map(BTreeSet::len).sum::<usize>()+1!=g.atoms.len(){continue;}
        let mut parts=Vec::new();let mut acyl_arms=0;let mut amino_arms=Vec::new();let mut valid=true;
        for arm in arms {
            let root=neighbors(g,&n.id).into_iter().find(|(root,_)|arm.contains(*root)).unwrap().0;
            let acyl=is_acyl_attachment(g,root,&n.id);
            if acyl {acyl_arms+=1;}
            let acids=acid_facts.iter().filter_map(|f|if let FunctionalOccurrence::Carboxyl {carbon,..}=f {arm.contains(carbon).then_some(carbon)}else{None}).collect::<Vec<_>>();
            if acids.is_empty(){continue;}
            let cc=component(g,acids[0],None,true);
            // P-65.1.8: carbonic/carbamic sites do not become N-substituted
            // formic acids. More composite acidic arms retain their owner.
            // P-44/P-66: this certificate owns a directly N-attached
            // carbon acid domain. Reaching its acid through a second N/O
            // is a composite port operation, not the same carbon parent.
            if !cc.contains(root)||acids.iter().any(|id|!cc.contains(*id))||acids.iter().any(|id|id.as_str()==root){valid=false;break;}
            // P-100/P-103: only an organyl-linked N can define an amino
            // acid reference. Capping an acyl-linked N gives an amide.
            if !acyl {amino_arms.push(arm);}
            parts.push(cc);
        }
        if valid&&parts.len()>=2&&acyl_arms==1{domains.push(AcidRoleDomain {components:parts,amino_arms,nitrogen:n.id.clone()});}
    }
    if domains.is_empty(){return Ok(None);}
    if domains.len()!=1{return Err(NamingFailure::Unresolved {message:"several actual N-acyl acid domains require a composite parent comparison".into(),rule_area:"P-44/P-45 cross-N acid roles".into(),causes:vec![]});}
    check_mapped_atom_budget(g.atoms.len())?;
    let domain=domains.pop().unwrap();let mut paths=Vec::new();let mut groups=Vec::new();
    let mut preferred_issues=Vec::new();
    for arm in &domain.amino_arms {
        if let Some(issue)=amino_parent_issue(g,arm,&domain.nitrogen)? {preferred_issues.push(issue);}
    }
    for cc in &domain.components {
        let local=acid_facts.iter().filter_map(|f|match f {FunctionalOccurrence::Carboxyl {carbon,..} if cc.contains(carbon)=>Some(GroupAssignment {occurrence:(**f).clone(),role:GroupRole::PrincipalAcid,parent_atom:carbon.clone()}),_=>None}).collect::<Vec<_>>();
        let Some(candidates)=terminal_suffix_parent::candidate_paths_in_component(g,cc,&local,true)? else {
            return Err(NamingFailure::Unresolved {message:"an actual senior acid component lacks its full parent candidate generator".into(),rule_area:"P-44/P-45 cross-N acid roles".into(),causes:vec![]});
        };
        paths.extend(candidates);groups.extend(local);
    }
    let mut result=carbon_parent::select_paths_in_domain(g,paths,&groups,None,Some(&domain))?;
    if let Some(plan)=result.as_mut().and_then(|p|p.structure.as_mut()) {plan.preferred_issues.extend(preferred_issues);}
    Ok(result)
}
