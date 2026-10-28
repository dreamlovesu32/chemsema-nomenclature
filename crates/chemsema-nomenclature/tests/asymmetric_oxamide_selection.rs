//! P-15.3.1.2.2.3/P-66.1.1.4.5: independent complete graphs,
//! legal method selection, source qualification and arbitrary storage.
use chemsema_nomenclature::*;
fn permuted(g:&ChemicalGraphV1,mut seed:u64)->ChemicalGraphV1 {
    let mut p=g.clone();for i in (1..p.atoms.len()).rev(){seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);p.atoms.swap(i,seed as usize%(i+1));}
    let ids=p.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("oxamide-{}",i*37))).collect::<std::collections::BTreeMap<_,_>>();
    for a in &mut p.atoms{a.id=ids[&a.id].clone();}for b in &mut p.bonds{b.atoms=[ids[&b.atoms[1]].clone(),ids[&b.atoms[0]].clone()];}p.bonds.reverse();
    for c in &mut p.components{c.atoms=c.atoms.iter().rev().map(|a|ids[a].clone()).collect();}p
}
#[test]
fn asymmetric_oxamide_compares_other_complete_parent_methods() {
    for (sm,word) in [
        ("O=C(O)c1ccc(N(C)C(=O)C(=O)Nc2ccc(C(=O)O)cc2)cc1","4-{[(4-carboxyphenyl)(methyl)oxamoyl]amino}benzoic acid"),
        ("O=C(O)c1ccc(N(CC)C(=O)C(=O)Nc2ccc(C(=O)O)cc2)cc1","4-{[(4-carboxyphenyl)(ethyl)oxamoyl]amino}benzoic acid"),
        ("O=C(O)c1ccc(N(C)C(=O)C(=O)N(CC)c2ccc(C(=O)O)cc2)cc1","4-{[(4-carboxyphenyl)(ethyl)oxamoyl](methyl)amino}benzoic acid"),
    ] {
        let target=smiles::parse_smiles(sm).unwrap();
        for graph in [target.clone(),permuted(&target,19),permuted(&target,71)] {
            let named=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
            assert_eq!(named.name,word);
            assert!(named.decisions.iter().any(|d|d.source_section.contains("P-15.3.4")));
            assert!(named.decisions.iter().any(|d|d.source_section=="P-66.1.1.4.5.1"));
        }
        let source=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&source.graph,&target).unwrap());
    }
}
#[test]
fn monovalent_oxamoylamino_uses_the_same_real_acyl_operation() {
    for (sm,word) in [
        ("NC(=O)C(=O)Nc1ccc(C(=O)O)cc1","4-(oxamoylamino)benzoic acid"),
        ("NC(=O)C(=O)NCCCCC(=O)O","5-(oxamoylamino)pentanoic acid"),
    ] {
        let target=smiles::parse_smiles(sm).unwrap();
        let named=structure_to_name(&target,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(named.name,word);assert!(named.decisions.iter().any(|d|d.source_section=="P-66.1.1.4.5.1"));
        let source=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&source.graph,&target).unwrap());
    }
}
#[test]
fn general_oxamide_sources_do_not_inherit_the_selected_pin() {
    let target=smiles::parse_smiles("O=C(O)c1ccc(N(C)C(=O)C(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    for word in ["4,4′-(N¹-methyloxamido)dibenzoic acid","4-[2-(4-carboxyanilino)-N-methyl-2-oxoacetamido]benzoic acid","4-{[2-(4-carboxyanilino)-2-oxoacetyl](methyl)amino}benzoic acid"] {
        let source=name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)}).unwrap();
        assert!(chemistry::same_benzene_core_representation(&source.graph,&target).unwrap());
        assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
    }
}
#[test]
fn oxamoyl_source_status_cannot_approve_missing_n_group_marks() {
    let word="4-{[(4-carboxyphenyl)methyloxamoyl]amino}benzoic acid";
    let target=smiles::parse_smiles("O=C(O)c1ccc(N(C)C(=O)C(=O)Nc2ccc(C(=O)O)cc2)cc1").unwrap();
    let parsed=english::organic_parser::parse_organic_name(word).unwrap().unwrap();
    assert!(chemistry::same_benzene_core_representation(&parsed.graph,&target).unwrap());
    for kind in [NameKind::Preferred,NameKind::Systematic] {assert!(name_to_structure(&NameInput {name:word.into(),language:NamingLanguage::English,kind:Some(kind)}).is_err());}
}
