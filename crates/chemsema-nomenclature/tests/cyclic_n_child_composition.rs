//! P-62.2.3/P-57.1.2/.5/P-66.1.1.3.1.1: actual cyclic R groups on N.
use chemsema_nomenclature::*;
fn input(name:&str)->NameInput {NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}}
fn check(smiles:&str,name:&str) {
 let graph=smiles::parse_smiles(smiles).unwrap();
 let output=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{name}: {e:?}"));
 assert_eq!(output.name,name);
 let parsed=name_to_structure(&input(name)).unwrap_or_else(|e|panic!("{name}: {e:?}"));
 assert!(chemistry::same_benzene_core_representation(&parsed.graph,&graph).unwrap(),"{name}");
}
#[test]
fn cyclic_r_groups_compose_with_senior_alcohol_and_acid_in_both_directions() {
 for (s,n) in [
  ("OCCNC1CC1","2-(cyclopropylamino)ethan-1-ol"),
  ("OCCN(C)C1CC1","2-[cyclopropyl(methyl)amino]ethan-1-ol"),
  ("OCCNC1CCC(Cl)CC1","2-[(4-chlorocyclohexyl)amino]ethan-1-ol"),
 ] {check(s,n);}
}
#[test]
fn retained_benzyl_is_simple_inside_an_amino_prefix() {
 check("OCCNCc1ccccc1","2-(benzylamino)ethan-1-ol");
}
#[test]
fn the_same_complete_ring_ast_attaches_to_actual_amide_nitrogen() {
 check("CC(=O)NC1CC1","N-cyclopropylacetamide");
 check("O=C(NC1CC1)c1ccccc1","N-cyclopropylbenzamide");
}
#[test]
fn n_group_words_and_assembly_do_not_have_a_separate_c20_limit() {
 check(&format!("OCCN{}","C".repeat(21)),"2-(henicosylamino)ethan-1-ol");
 check(&format!("OCCNC1{}1","C".repeat(20)),"2-(cyclohenicosylamino)ethan-1-ol");
}
#[test]
fn general_n_parent_source_keeps_every_ring_atom_without_claiming_pin() {
 let graph=smiles::parse_smiles("CNC1CC1").unwrap();
 let a=analyze_name(&input("cyclopropyl(methyl)azane"),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
 assert!(a.input_requirement.is_err());
 assert!(name_to_structure(&NameInput {kind:Some(NameKind::Systematic),..input("cyclopropyl(methyl)azane")}).is_ok());
}

#[test]
fn source_ring_locants_and_general_cycloalkanyl_word_keep_their_own_properties() {
 let graph=smiles::parse_smiles("OCCNC1CCC(Cl)CC1").unwrap();
 for name in ["2-[(04-chlorocyclohexyl)amino]ethan-1-ol","2-((4-chlorocyclohexyl)amino)ethan-1-ol"] {
  let a=analyze_name(&input(name),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
  assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
  assert_eq!(a.supplied.designation,None,"{name}");assert!(a.input_requirement.is_err());
 }
 let name="2-(cyclopropanylamino)ethan-1-ol";
 let a=analyze_name(&input(name),&Default::default()).unwrap();
 assert!(a.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("OCCNC1CC1").unwrap()).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));assert!(a.input_requirement.is_err());
}
#[test]
fn cyclic_n_children_keep_actual_connectivity_under_storage_permutations_and_v2() {
 let graph=smiles::parse_smiles("OCCNC1CCC(Cl)CC1").unwrap();let name="2-[(4-chlorocyclohexyl)amino]ethan-1-ol";
 let mut seed=73u64;
 for _ in 0..12 {
  let mut permuted=graph.clone();
  for i in (1..permuted.atoms.len()).rev() {seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);permuted.atoms.swap(i,(seed as usize)%(i+1));}
  permuted.bonds.reverse();permuted.components[0].atoms.reverse();
  assert_eq!(structure_to_name(&permuted,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
 }
 let parsed=name_to_structure_v2(&input(name)).unwrap();
 assert!(parsed.graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&graph)).unwrap());
}

#[test]
fn expanded_decorated_phenylamino_is_not_silently_labelled_pin() {
 // P-62.2.1.1.1/.3: the retained construction is preferred; its
 // expanded General alternative must preserve the same independent structure.
 let graph=smiles::parse_smiles("OCCNc1ccc(Cl)cc1").unwrap();
 assert_eq!(structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,"2-(4-chloroanilino)ethan-1-ol");
 let a=analyze_name(&input("2-[(4-chlorophenyl)amino]ethan-1-ol"),&Default::default()).unwrap();
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&graph).unwrap());
 assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
 assert!(a.input_requirement.is_err());
}

#[test]
fn exhaustive_anilino_substitution_counts_original_ring_and_n_hydrogens() {
 check("OCCN(C)c1c(C)c(C)c(C)c(C)c1C","2-(hexamethylanilino)ethan-1-ol");
 check("OCCNc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl","2-(2,3,4,5,6-pentachloroanilino)ethan-1-ol");
 let graph=smiles::parse_smiles("OCCN(C)c1c(C)c(C)c(C)c(C)c1C").unwrap();
 let a=analyze_name(&input("2-(N,2,3,4,5,6-hexamethylanilino)ethan-1-ol"),&Default::default()).unwrap();
 assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&graph).unwrap());
 assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
}

#[test]
fn substituted_anilino_numbering_uses_connectivity_under_arbitrary_storage_order() {
 let graph=smiles::parse_smiles("OCCN(C)c1cc(Br)c(C)cc1Cl").unwrap();
 let expected=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name;
 let mut seed=381u64;
 for _ in 0..16 {
  let mut g=graph.clone();
  for i in (1..g.atoms.len()).rev() {seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);g.atoms.swap(i,(seed as usize)%(i+1));}
  g.bonds.reverse();g.components[0].atoms.rotate_left(3);
  assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,expected);
 }
 let parsed=name_to_structure_v2(&input(&expected)).unwrap();
 assert!(chemistry::same_benzene_core_representation(&parsed.graph.try_into_v1().unwrap(),&graph).unwrap());
}

#[test]
fn two_aromatic_n_children_use_actual_parent_competition_before_realization() {
 // P-45.2.1-.3: equal prefix counts and complete locant sets leave
 // citation-order locants. Chlorophenyl at N precedes methyl at4.
 check("OCCN(c1ccc(Cl)cc1)c1ccc(C)cc1","2-[N-(4-chlorophenyl)-4-methylanilino]ethan-1-ol");
 let alternative="2-[4-chloro-N-(4-methylphenyl)anilino]ethan-1-ol";
 let source=analyze_name(&input(alternative),&Default::default()).unwrap();
 assert!(source.parsed.graph.is_isomorphic_to(&smiles::parse_smiles("OCCN(c1ccc(Cl)cc1)c1ccc(C)cc1").unwrap()).unwrap());
 assert_eq!(source.supplied.designation,None);assert!(source.input_requirement.is_err());
 for smiles in ["OCCN(c1ccc(Cl)cc1)c1ccc(C)cc1","OCCN(c1ccccc1)c1ccc(Cl)cc1","OCCN(c1ccc(Cl)cc1)c1ccc(Cl)cc1"] {
  let graph=smiles::parse_smiles(smiles).unwrap();
  let expected=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap_or_else(|e|panic!("{smiles}: {e:?}"));
  let mut reversed=graph.clone();reversed.atoms.reverse();reversed.bonds.reverse();reversed.components[0].atoms.rotate_left(3);
  assert_eq!(structure_to_name(&reversed,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,expected.name);
  let parsed=name_to_structure(&input(&expected.name)).unwrap_or_else(|e|panic!("{}: {e:?}",expected.name));
  // Both independent target and parsed source use the same validated
  // all-aromatic encoding, so this checks the entire two-ring graph.
  assert!(parsed.graph.is_isomorphic_to(&graph).unwrap(),"{}",expected.name);
 }
}

#[test]
fn anilino_ring_and_n_modifiers_share_one_typed_prefix_stream() {
 for (s,n) in [
  ("OCCNc1ccc(Cl)cc1","2-(4-chloroanilino)ethan-1-ol"),
  ("OCCN(C)c1ccc(Cl)cc1","2-(4-chloro-N-methylanilino)ethan-1-ol"),
  ("OCCN(C)c1ccc(C)cc1","2-(N,4-dimethylanilino)ethan-1-ol"),
 ] {check(s,n);}
}

#[test]
fn anilino_raw_ring_locants_keep_structure_without_preferred_qualification() {
 let graph=smiles::parse_smiles("OCCN(C)c1ccc(C)cc1").unwrap();
 for name in ["2-(N,04-dimethylanilino)ethan-1-ol","2-(4,N-dimethylanilino)ethan-1-ol","2-(N-methyl-4-methylanilino)ethan-1-ol"] {
  let a=analyze_name(&input(name),&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
  assert!(chemistry::same_benzene_core_representation(&a.parsed.graph,&graph).unwrap());
  assert_eq!(a.supplied.designation,None,"{name}");
  assert!(a.input_requirement.is_err());
 }
}

// P-100/P-103.1.1.2/P-103.2.3: N-substitution retains the beta-alanine
// domain. Test both complete directions and the independent PIN boundary.
#[test]
fn cyclic_n_children_on_beta_alanine_keep_general_status() {
    for (s, name) in [
        ("O=C(O)CCNC1CC1", "3-(cyclopropylamino)propanoic acid"),
        (
            "O=C(O)CCN(C)c1ccc(C)cc1",
            "3-(N,4-dimethylanilino)propanoic acid",
        ),
    ] {
        let target = smiles::parse_smiles(s).unwrap();
        let options = |kind| NamingOptions {
            language: NamingLanguage::English,
            kind,
        };
        let scope = |e: &NamingFailure| matches!(e, NamingFailure::Unsupported {rule_area,..} if rule_area.contains("P-100"));
        assert!(
            structure_to_name(&target, &options(NameKind::Preferred))
                .as_ref()
                .is_err_and(scope)
        );
        let named = structure_to_name(&target, &options(NameKind::Systematic)).unwrap();
        assert_eq!(named.name, name);
        assert_eq!(named.kind, NameKind::Systematic);
        let report = analyze_name(&input(name), &Default::default()).unwrap();
        assert_eq!(
            report.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert!(report.input_requirement.as_ref().is_err_and(scope));
        let parsed = name_to_structure(&NameInput {
            kind: Some(NameKind::Systematic),
            ..input(name)
        })
        .unwrap();
        assert!(chemistry::same_benzene_core_representation(&parsed.graph, &target).unwrap());
    }
}
