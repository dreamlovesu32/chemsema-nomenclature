//! P-62.2.4/P-66.1.1.3.1/P-14.4: actual N attachments refine a primary precursor.
use super::*;
use std::collections::BTreeMap;

fn cmp_words(a:&[String],b:&[String])->std::cmp::Ordering {
    for (a,b) in a.iter().zip(b) {let c=super::super::preferred::compare_iupac_alphanumerical_names(a,b);if !c.is_eq(){return c;}}
    a.len().cmp(&b.len())
}
fn cmp_sites(a:&[Locant],b:&[Locant])->std::cmp::Ordering {
    // The caller sorts the complete set, but citation-order groups must retain
    // their order. Comparing them as a newly sorted set loses P-14.4(g).
    for (a,b) in a.iter().zip(b) {let c=super::super::general::compare_typed_locant_sets(std::slice::from_ref(a),std::slice::from_ref(b)).expect("validated mapped C/N locants");if !c.is_eq(){return c;}}
    a.len().cmp(&b.len())
}
fn nitrogen_map(p:&MappedNamePlan,g:&ChemicalGraphV1,children:&[SubstituentAttachment])->Result<BTreeMap<String,Locant>,NamingFailure> {
    let mut sites=BTreeMap::<usize,Vec<(String,Vec<String>)>>::new();
    for group in p.groups.iter().filter(|a|matches!(a.role,GroupRole::PrincipalAmide|GroupRole::PrincipalAmine)) {
        let (FunctionalOccurrence::PrimaryCarboxamide {nitrogen,..}|FunctionalOccurrence::Amino {nitrogen,..})=&group.occurrence else{return Err(unsupported("suffix occurrence lacks its actual nitrogen"));};
        let mut words=children.iter().filter(|c|&c.parent_atom==nitrogen).map(|c|MappedNamePlan::n_child_word(c).map(|w|w.0)).collect::<Result<Vec<_>,_>>()?;
        words.sort_by(|a,b|super::super::preferred::compare_iupac_alphanumerical_names(a,b));
        sites.entry(p.locant(&group.parent_atom)).or_default().push((nitrogen.clone(),words));
    }
    let count=sites.values().map(Vec::len).sum::<usize>();
    let mut map=BTreeMap::new();
    for (site,mut ns) in sites {
        ns.sort_by(|a,b|b.1.len().cmp(&a.1.len()).then_with(||cmp_words(&a.1,&b.1)));
        for pair in ns.windows(2).filter(|w|w[0].1.len()==w[1].1.len()&&cmp_words(&w[0].1,&w[1].1).is_eq()) {
            let mut a=p.numbering.iter().map(|n|n.atom.clone()).collect::<Vec<_>>();let mut b=a.clone();
            a.extend([pair[0].0.clone(),pair[1].0.clone()]);b.extend([pair[1].0.clone(),pair[0].0.clone()]);
            if !super::super::rooted_residue::numbered_graph_equivalent(g,&a,&b) {return Err(NamingFailure::Unresolved {message:"tied geminal N residues are not proved symmetry-equivalent".into(),rule_area:"P-16.9.3/P-66.1.1.3.1.2".into(),causes:vec![]});}
        }
        for (primes,(n,_)) in ns.into_iter().enumerate() {
            map.insert(n,if count==1 {Locant::ItalicElement("N".into())}else{Locant::Composite(super::super::amine_parser::indexed_n_word(site,primes))});
        }
    }
    Ok(map)
}
fn prefix_keys(p:&MappedNamePlan,children:&[SubstituentAttachment],map:&BTreeMap<String,Locant>)->Result<(Vec<Locant>,Vec<Locant>),NamingFailure> {
    let mut words=BTreeMap::<String,Vec<Locant>>::new();
    for s in p.prefixes(){words.entry(s.base_name).or_default().push(Locant::Arabic(s.locant));}
    for c in children {words.entry(MappedNamePlan::n_child_word(c)?.0).or_default().push(map[&c.parent_atom].clone());}
    let mut all=words.values().flatten().cloned().collect::<Vec<_>>();
    super::super::general::compare_typed_locant_sets(&all,&all).map_err(|message|NamingFailure::Internal {message})?;
    all.sort_by(|a,b|cmp_sites(std::slice::from_ref(a),std::slice::from_ref(b)));
    let mut words=words.into_iter().collect::<Vec<_>>();words.sort_by(|a,b|super::super::preferred::compare_iupac_alphanumerical_names(&a.0,&b.0));
    let cited=words.into_iter().flat_map(|(_,mut ls)|{ls.sort_by(|a,b|cmp_sites(std::slice::from_ref(a),std::slice::from_ref(b)));ls}).collect();
    Ok((all,cited))
}
pub(crate) fn anchors(p:&MappedNamePlan,map:&BTreeMap<String,Locant>)->Vec<String> {
    let mut ns=map.iter().collect::<Vec<_>>();ns.sort_by(|a,b|cmp_sites(std::slice::from_ref(a.1),std::slice::from_ref(b.1)));
    p.numbering.iter().map(|n|n.atom.clone()).chain(ns.into_iter().map(|(n,_)|n.clone())).collect()
}
impl MappedNamePlan {
    pub(crate) fn with_suffix_n_numbering(&self,g:&ChemicalGraphV1,children:&[SubstituentAttachment])->Result<(Self,BTreeMap<String,Locant>),NamingFailure> {
        let ring=matches!(self.family,ParentFamily::BenzeneParent|ParentFamily::SaturatedCarbonRing);
        if !ring&&!matches!(self.family,ParentFamily::SaturatedCarbonChain|ParentFamily::UnsaturatedCarbonChain|ParentFamily::BenzamideParent) {return Err(unsupported("multiple suffix N numbering requires a reviewed carbon parent"));}
        // P-16.9.2 and P-62.2.4.1.2 (V3 pp.135,515): N⁴,2, not N²,4.
        // For polyamines establish carbon prefix positions and citation order before
        // refining equivalent orientations by indexed N. Citation still uses
        // the ordinary P-14.3.5 letter-before-number order.
        let polyamine=self.groups.iter().any(|g|g.role==GroupRole::PrincipalAmine);
        let mut candidates=Vec::new();
        for reversed in [false,true] {for shift in 0..if ring {self.numbering.len()}else{1} {
            let mut p=self.clone();if reversed {p.numbering.reverse();}p.numbering.rotate_left(shift);
            for (i,n) in p.numbering.iter_mut().enumerate(){n.locant=Locant::Arabic(i+1);}
            let map=nitrogen_map(&p,g,children)?;let prefix=prefix_keys(&p,children,&map)?;let key=p.numbering_key();
            candidates.push((p,map,(key.0,key.1,key.2),prefix));
        }}
        let cmp=|a:&(Self,BTreeMap<String,Locant>,(Vec<usize>,BondLocants,BondLocants),(Vec<Locant>,Vec<Locant>)),b:&(Self,BTreeMap<String,Locant>,(Vec<usize>,BondLocants,BondLocants),(Vec<Locant>,Vec<Locant>))|a.2.cmp(&b.2).then_with(||if polyamine {a.0.prefix_locant_key().cmp(&b.0.prefix_locant_key())}else{std::cmp::Ordering::Equal}).then_with(||cmp_sites(&a.3.0,&b.3.0)).then_with(||cmp_sites(&a.3.1,&b.3.1));
        candidates.sort_by(cmp);let first=&candidates[0];let mut tied=0;
        for other in candidates.iter().take_while(|c|cmp(first,c).is_eq()) {
            tied+=1;
            if !super::super::rooted_residue::numbered_graph_equivalent(g,&anchors(&first.0,&first.1),&anchors(&other.0,&other.1)) {return Err(NamingFailure::Unresolved {message:"joint C/N criteria leave nonequivalent suffix numberings".into(),rule_area:"P-14.4/P-16.9".into(),causes:vec![]});}
        }
        let (mut p,map,_,_)=candidates.remove(0);p.selection=if tied>1 {SelectionState::SymmetryEquivalent {candidates:tied}}else{SelectionState::Unique};Ok((p,map))
    }
    pub(crate) fn amide_numbering_anchors(&self,map:&BTreeMap<String,Locant>)->Vec<String>{anchors(self,map)}
}
