//! P-63.1.1/.2/.4: actual OH suffix sets on shared carbon parents.
use super::*;

pub(super) fn cycle(g:&ChemicalGraphV1,groups:&[GroupAssignment])->Result<Option<(ParentFamily,Vec<String>)>,NamingFailure> {
    let sites=groups.iter().filter(|x|x.role==GroupRole::PrincipalAlcohol).collect::<Vec<_>>();
    let Some(first)=sites.first() else{return Ok(None);};
    let mut carbons=BTreeSet::new();let mut pending=vec![first.parent_atom.clone()];
    while let Some(id)=pending.pop() {if !carbons.insert(id.clone()){continue;}
        for (next,_) in neighbors(g,&id) {if g.atoms.iter().any(|a|a.id==next&&a.atomic_number==6) {pending.push(next.into());}}}
    let Some(mut path)=crate::chemistry::simple_carbon_cycle(g,&carbons).map_err(|message|NamingFailure::InvalidInput{message})? else{return Ok(None);};
    let core=path.iter().cloned().collect::<BTreeSet<_>>();
    let on=sites.iter().filter(|x|core.contains(&x.parent_atom)).count();
    if on==0 {return Ok(None);}
    // P-44.1.1/.1.2.2: mixed ring/side-chain suffix competition is a
    // separate provider join; never silently discard off-ring OH candidates.
    if on!=sites.len() {return Err(NamingFailure::Unresolved {message:"hydroxy suffixes compete between carbon ring and side-chain parents".into(),rule_area:"P-44.1/P-63.1.2 ring-chain parent comparison".into(),causes:vec![]});}
    if g.bonds.iter().filter(|b|b.atoms.iter().all(|a|core.contains(a))).all(|b|b.kind==BondKind::Single) {
        return Ok(Some((ParentFamily::SaturatedCarbonRing,path)));
    }
    // P-22.1.2/P-63.1.1.1: a single OH selects retained phenol;
    // multiple OH select an unanchored benzene polyol parent.
    let Some(aromatic)=benzene_cycle(g,&core,&first.parent_atom) else{return Ok(None);};path=aromatic;
    Ok(Some((if sites.len()==1 {ParentFamily::PhenolParent}else{ParentFamily::BenzeneParent},path)))
}

// P-14.3.4.5: each replaceable parent C-H site is occupied by OH.
// This is a structural capacity proof, not a test-name exception.
pub(super) fn exhausts_parent_hydrogens(p:&MappedNamePlan,count:usize)->bool {
    if !p.substituents.is_empty() {return false;}
    let ids=p.numbering.iter().map(|n|n.atom.clone()).collect::<BTreeSet<_>>();
    let twice=p.graph.bonds.iter().filter(|b|b.atoms.iter().all(|a|ids.contains(a)))
        .map(|b|match b.kind {BondKind::Single=>2,BondKind::Double=>4,BondKind::Triple=>6,BondKind::Aromatic=>3,_=>0}).sum::<usize>();
    count==4*ids.len()-twice
}

pub(super) fn render(p:&MappedNamePlan)->Result<NamingResult,NamingFailure> {
    // P-63.1.2: actual mapped appearances, including geminal repeated C
    // sites, determine multiplicity; every oxygen remains independently owned.
    let mut sites=p.groups.iter().filter(|g|g.role==GroupRole::PrincipalAlcohol).map(|g|p.locant(&g.parent_atom)).collect::<Vec<_>>();sites.sort_unstable();
    if sites.is_empty(){return Err(unsupported("hydroxy parent has no mapped suffix sites"));}
    let n=p.numbering.len();let root=carbon_root(n)?;
    if sites.len()==1 && matches!(p.family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain) {
        let bonds=p.parent_multiple_bonds();
        let ds=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>();
        let ts=bonds.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>();
        let mut named=render_functional_result(OxygenFunctionClass::Alcohol,n,&sites,&ds,&ts)?;
        // P-14.3.4.4: the unsubstituted ethen/ethyn unit has one OH
        // position up to reversal, while essential prefix locants retain it.
        if p.family==ParentFamily::UnsaturatedCarbonChain&&n==2 {
            let infix=if ds.is_empty() {"yn"}else{"en"};
            let position=if p.substituents.is_empty(){String::new()}else{format!("-{}-",sites[0])};
            named.name=format!("{root}{infix}{position}ol");
        }
        return Ok(named);
    }
    let parent=match p.family {
        ParentFamily::SaturatedCarbonChain=>format!("{root}ane"),
        ParentFamily::UnsaturatedCarbonChain=>{
            let bonds=p.parent_multiple_bonds();
            // P-14.3.4.5/P-31.1.1: a fully OH-occupied unique C3
            // single-unsaturation parent keeps its intrinsic propene/propyne
            // identity, independent of the omitted OH numbering orientation.
            if n==2||n==3&&bonds.len()==1&&exhausts_parent_hydrogens(p,sites.len()) {format!("{root}{}e",if bonds[0].1==BondKind::Double {"en"}else{"yn"})}else{
            super::super::advanced::unsaturation_ending(&root,&bonds.iter().filter_map(|(l,k)|(*k==BondKind::Double).then_some(*l)).collect::<Vec<_>>(),&bonds.iter().filter_map(|(l,k)|(*k==BondKind::Triple).then_some(*l)).collect::<Vec<_>>()).map_err(|message|NamingFailure::InvalidInput{message})?}
        },
        ParentFamily::BenzeneParent=>"benzene".into(),
        ParentFamily::SaturatedCarbonRing=>format!("cyclo{root}ane"),
        _=>return Err(unsupported("hydroxy suffix family requires its own parent construction")),
    };
    // P-14.4(c)/(e)/P-63.1.2: number the actual OH groups before
    // unsaturation. P-14.3.4.5 omits written modification locants later;
    // it does not renumber the suffix-bearing compound as a bare hydride.
    let omit=n==1||exhausts_parent_hydrogens(p,sites.len())||sites.len()==1&&p.family==ParentFamily::SaturatedCarbonRing&&p.substituents.is_empty();
    let positions=if omit {String::new()}else{format!("-{}-",sites.iter().map(usize::to_string).collect::<Vec<_>>().join(","))};
    // P-63.1.2: retain parent e before multiplied ol; elide multiplier a.
    let word=if sites.len()==1 {format!("{}{}ol",parent.strip_suffix('e').unwrap_or(&parent),positions)}else {
        let multiplier=super::super::fundamentals::basic_numerical_term(sites.len()).map_err(|e|unsupported(&e))?;
        format!("{parent}{positions}{}ol",multiplier.trim_end_matches('a'))
    };
    Ok(NamingResult{name:word,language:NamingLanguage::English,kind:NameKind::Preferred,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions:vec![decision("P-63.1.2","counted and numbered every actual principal OH on the selected carbon parent"),decision("P-44.1.1","retained maximum suffix occurrences before parent length and lower criteria")],warnings:vec![]})
}

// P-63.1.2 method2: name the real monovalent hydrocarbon residue;
// preferred substitutive naming remains a separate selected construction.
pub(super) fn functional_class(g:&ChemicalGraphV1)->Result<Option<NamingResult>,NamingFailure> {
    crate::engine::validate_public_graph_semantics(g)?;
    // P-63.1/P-63.1.2: a simple alicyclic group is also permitted,
    // whereas phenyl alcohol cannot replace retained phenol.
    if g.components.len()!=1||g.components[0].count!=1||!g.stereo.is_empty()
        ||g.atoms.iter().any(|a|!matches!(a.atomic_number,6|8)||a.formal_charge!=0||a.isotope.is_some()||a.radical!=RadicalState::None)
        ||!g.free_valence_topology().is_ok_and(|f|f.sites.is_empty())
        ||g.bonds.iter().any(|b|!matches!(b.kind,BondKind::Single|BondKind::Double|BondKind::Triple)) {return Ok(None);}
    let oxygens=g.atoms.iter().filter(|a|a.atomic_number==8).collect::<Vec<_>>();let [oxygen]=oxygens.as_slice() else{return Ok(None);};
    let adjacent=neighbors(g,&oxygen.id);let [(carbon,BondKind::Single)]=adjacent.as_slice() else{return Ok(None);};
    if oxygen.implicit_hydrogens!=1 {return Ok(None);}
    let atoms=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect();
    let Some(child)=super::super::rooted_residue::carbon_child(g,&oxygen.id,carbon,&atoms,0)? else{return Ok(None);};
    if g.bonds.len()+1!=g.atoms.len()&&!matches!(&child.structure,
        SubstituentStructure::CarbonRing {aromatic:false,branches,..} if branches.is_empty()) {return Ok(None);}
    let word=residue_branch_word(&child)?;
    Ok(Some(NamingResult {name:format!("{word} alcohol"),language:NamingLanguage::English,kind:NameKind::Systematic,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions:vec![decision("P-63.1.2","method2: joined the actual mapped hydrocarbon organyl with alcohol as a General functional-class name")],warnings:vec![]}))
}
