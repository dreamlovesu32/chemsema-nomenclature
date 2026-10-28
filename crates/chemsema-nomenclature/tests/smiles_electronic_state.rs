//! Independent actual H/charge/electronic fields, never a name-roundtrip oracle.
use chemsema_nomenclature::{graph::*,*};
#[path="support/acyl_n_targets.rs"] mod independent;
#[test]
fn explicit_bracket_counts_determine_one_electron_states_after_connections() {
    for (s,z,h,q,spin) in [
        ("[CH3]",6,3,0,RadicalState::Doublet),("[NH2]",7,2,0,RadicalState::Doublet),("[OH]",8,1,0,RadicalState::Doublet),
        ("[O-]",8,0,-1,RadicalState::Doublet),("[OH2+]",8,2,1,RadicalState::Doublet),("[CH2+]",6,2,1,RadicalState::Doublet),("[CH2-]",6,2,-1,RadicalState::Doublet),
        ("[SiH3]",14,3,0,RadicalState::Doublet),("[PH2]",15,2,0,RadicalState::Doublet),("[SH]",16,1,0,RadicalState::Doublet),("[Cl]",17,0,0,RadicalState::Doublet),
        ("[NH4+]",7,4,1,RadicalState::None),("[CH3+]",6,3,1,RadicalState::None),("[CH3-]",6,3,-1,RadicalState::None),("[Cl-]",17,0,-1,RadicalState::None),("[BH3]",5,3,0,RadicalState::None),("[BH4-]",5,4,-1,RadicalState::None),
    ] {
        let g=smiles::parse_smiles(s).unwrap();assert_eq!(g.atoms.len(),1);let a=&g.atoms[0];
        assert_eq!((a.atomic_number,a.implicit_hydrogens,a.formal_charge,a.radical.clone()),(z,h,q,spin),"{s}");
    }
    // A token that could be a free radical becomes closed after its real bond.
    for s in ["[CH3][NH2]","[NH2][CH3]"] {let g=smiles::parse_smiles(s).unwrap();assert!(g.atoms.iter().all(|a|a.radical==RadicalState::None));}
}
#[test]
fn real_n_radical_anion_reaches_the_existing_public_naming_kernel() {
    let target=independent::target(2,false,&[]);
    let g=smiles::parse_smiles("CC(=O)[N-]").unwrap();assert!(g.is_isomorphic_to(&target).unwrap());
    let n=EnglishIupac2013Engine.name_smiles(&SmilesNamingRequest {smiles:"CC(=O)[N-]".into(),language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
    assert_eq!(n.name,"acetylazanidyl");
    let anion=smiles::parse_smiles("CC(=O)[NH-]").unwrap();assert_eq!(anion.atoms.iter().find(|a|a.atomic_number==7).unwrap().radical,RadicalState::None);
}
#[test]
fn ambiguous_multiple_electron_state_is_not_a_syntax_error_or_closed_graph() {
    for s in ["[CH2]","[CH]","[C]"] {
        assert!(smiles::parse_smiles(s).is_err(),"{s}");
        let n=EnglishIupac2013Engine.name_smiles(&SmilesNamingRequest {smiles:s.into(),language:NamingLanguage::English,kind:NameKind::Preferred});
        assert!(matches!(n,Err(NamingFailure::Unsupported {..})),"{s}: {n:?}");
    }
    assert!(matches!(EnglishIupac2013Engine.name_smiles(&SmilesNamingRequest {smiles:"[C".into(),language:NamingLanguage::English,kind:NameKind::Preferred}),Err(NamingFailure::InvalidInput {..})));
}

#[test]
fn isotope_explicit_hydrogen_and_aromatic_roles_keep_real_electronic_fields() {
    let isotope=smiles::parse_smiles("[13CH3]").unwrap();
    assert_eq!(isotope.atoms[0].isotope,Some(13));
    assert_eq!(isotope.atoms[0].radical,RadicalState::Doublet);
    let explicit=smiles::parse_smiles("[H][C]([H])[H]").unwrap();
    assert_eq!(explicit.atoms.iter().filter(|a|a.atomic_number==1).count(),3);
    assert_eq!(explicit.atoms.iter().find(|a|a.atomic_number==6).unwrap().radical,RadicalState::Doublet);
    for s in ["[nH]1cccc1","[nH+]1ccccc1","[13cH]1ccccc1","[n]1ccccc1"] {
        let g=smiles::parse_smiles(s).unwrap();
        assert!(g.atoms.iter().all(|a|a.radical==RadicalState::None),"{s}: {:?}",g.atoms);
    }
    let phenyl=smiles::parse_smiles("[c]1ccccc1").unwrap();
    assert_eq!(phenyl.atoms.iter().filter(|a|a.radical==RadicalState::Doublet).count(),1);
    let acyl=smiles::parse_smiles("CC(N)[C]=O").unwrap();
    let radical=acyl.atoms.iter().find(|a|a.radical==RadicalState::Doublet).unwrap();
    assert_eq!((radical.atomic_number,radical.implicit_hydrogens),(6,0));
    assert_eq!(acyl.atoms.iter().filter(|a|a.radical!=RadicalState::None).count(),1);
}

#[test]
fn aromatic_chalcogen_cations_agree_with_explicit_pi_bond_electronic_state() {
    // Literal pyrylium/thiopyrylium/selenopyrylium: positive heteroatom,
    // H0, two ring neighbours, closed-shell; not a naming roundtrip.
    for (aromatic,kekule,z) in [("[o+]1ccccc1","[O+]1=CC=CC=C1",8),("[s+]1ccccc1","[S+]1=CC=CC=C1",16),("[se+]1ccccc1","[Se+]1=CC=CC=C1",34)] {
        for s in [aromatic,kekule] {
            let g=smiles::parse_smiles(s).unwrap();
            let a=g.atoms.iter().find(|a|a.atomic_number==z).unwrap();
            assert_eq!((a.formal_charge,a.implicit_hydrogens,a.radical.clone()),(1,0,RadicalState::None),"{s}");
            assert!(g.atoms.iter().all(|a|a.radical==RadicalState::None),"{s}");
        }
    }
}

#[test]
fn isolated_s_block_single_electron_does_not_change_closed_salt_ions() {
    for s in ["[Li]","[Na]","[K]","[Mg+]","[Ca+]"] {
        assert_eq!(smiles::parse_smiles(s).unwrap().atoms[0].radical,RadicalState::Doublet,"{s}");
    }
    for s in ["[Na+].[Cl-]","[Mg]","[Mg+2].[Cl-].[Cl-]"] {
        assert!(smiles::parse_smiles(s).unwrap().atoms.iter().all(|a|a.radical==RadicalState::None),"{s}");
    }
}

#[test]
fn protonated_aromatic_donors_do_not_acquire_a_pi_radical_from_folded_h() {
    for s in ["[sH+]1cccc1","[seH+]1cccc1","[s+]1([H])cccc1","[se+]1([H])cccc1"] {
        let g=smiles::parse_smiles(s).unwrap();
        assert!(g.atoms.iter().all(|a|a.radical==RadicalState::None),"{s}");
    }
}
#[test]
fn unavailable_legacy_source_spin_cannot_panic_unrelated_public_naming() {
    let result=EnglishIupac2013Engine.name_smiles(&SmilesNamingRequest {smiles:"[NH2]".into(),language:NamingLanguage::English,kind:NameKind::Preferred});
    assert!(!matches!(result,Err(NamingFailure::Internal {..})),"{result:?}");
}

#[test]
fn neutral_lambda5_nitrogen_retains_opensmiles_valence_without_relaxing_carbon_anion() {
    // OpenSMILES3.1.5 N3/5; frozen P-62.5/PDF523 formal N5-oxo group.
    let g=smiles::parse_smiles("[CH2]C[NH2]=O").unwrap();
    let n=g.atoms.iter().find(|a|a.atomic_number==7).unwrap();
    assert_eq!((n.implicit_hydrogens,n.formal_charge,n.radical.clone()),(2,0,RadicalState::None));
    assert_eq!(g.atoms.iter().filter(|a|a.radical==RadicalState::Doublet).count(),1);
    assert!(smiles::parse_smiles("[CH5-]").is_err());
}
#[test]
fn silanthrene_source_contains_real_sih_centres_and_mancude_bonds() {
    // P-25.2.2.2 PDF202 image: right-hand X=SiH drawing has 7 double
    // bonds. Independent literal nodes/edges, not parsed from target SMILES.
    let hs=[1,1,1,0,0,1,1,0,1,1,1,1,0,1];
    let ids:Vec<String>=(1..=14).map(|i|format!("gold-{i}")).collect();
    let atoms=(0..14).map(|i|AtomV1 {id:ids[i].clone(),atomic_number:if i==6||i==13 {14}else{6},isotope:None,formal_charge:0,radical:RadicalState::None,implicit_hydrogens:hs[i]}).collect();
    let edges=[(1,2,true),(2,3,false),(3,4,true),(4,5,false),(5,6,true),(6,1,false),(5,7,false),(7,8,true),(8,9,false),(9,10,true),(10,11,false),(11,12,true),(12,13,false),(13,8,false),(13,14,true),(14,4,false)];
    let bonds=edges.iter().enumerate().map(|(i,(a,b,double))|BondV1 {id:format!("edge-{i}"),atoms:[ids[a-1].clone(),ids[b-1].clone()],kind:if *double {BondKind::Double}else{BondKind::Single},dative_direction:None}).collect();
    let target=ChemicalGraphV1 {schema:CHEMICAL_GRAPH_V1_SCHEMA.into(),atoms,bonds,stereo:vec![],components:vec![ComponentV1 {id:"molecule".into(),atoms:ids,count:1}],assumptions:vec![]};
    target.validate().unwrap();
    let parsed=name_to_structure(&NameInput {name:"silanthrene".into(),language:NamingLanguage::English,kind:None}).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
}
