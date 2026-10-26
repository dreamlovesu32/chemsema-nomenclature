//! P-64.2.1.3/P-64.3.1: actual retained-parent operations, independent structures.
use chemsema_nomenclature::{*,graph::*};
fn benzene_view(g:&ChemicalGraphV1)->ChemicalGraphV1 {
 let mut g=g.clone();let carbons=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect();
 if let Some(core)=chemistry::simple_carbon_cycle(&g,&carbons).unwrap() {
  assert_eq!(core.len(),6);let set=core.into_iter().collect::<std::collections::BTreeSet<_>>();
  if g.bonds.iter().filter(|b|b.atoms.iter().all(|id|set.contains(id))&&b.kind==BondKind::Double).count()==3 {
   for b in &mut g.bonds {if b.atoms.iter().all(|id|set.contains(id)){b.kind=BondKind::Aromatic;}}
  }
 }g
}
#[test]
fn printed_lactams_and_a_derived_position_keep_actual_n_and_added_h() {
 for (name,literal) in [("isoquinolin-1(2H)-one","O=C1NC=CC2=CC=CC=C12"),("quinolin-2(1H)-one","O=C1C=CC2=CC=CC=C2N1"),("isoquinolin-3(2H)-one","O=C1NC=C2C=CC=CC2=C1")] {
  let expected=smiles::parse_smiles(literal).unwrap();
  let parsed=name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap_or_else(|e|panic!("{name}: {e:?}"));
  assert!(benzene_view(&parsed.graph).is_isomorphic_to(&benzene_view(&expected)).unwrap(),"{name}");
  let nitrogen=parsed.graph.atoms.iter().find(|a|a.atomic_number==7).unwrap();assert_eq!(nitrogen.implicit_hydrogens,1);
  assert_eq!(structure_to_name(&expected,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
 }
}
#[test]
fn former_imine_methylene_tautomer_cannot_borrow_the_lactam_name() {
 let graph=smiles::parse_smiles("O=C1N=CCc2ccccc12").unwrap();
 let output=structure_to_name(&graph,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred});
 assert!(!output.is_ok_and(|n|n.name=="isoquinolin-1(2H)-one"));
}
#[test]
fn physical_parent_mapping_survives_atom_order_and_benzene_encoding() {
 for (literal,name) in [("O=C1NC=CC2=CC=CC=C12","isoquinolin-1(2H)-one"),("O=C1C=CC2=CC=CC=C2N1","quinolin-2(1H)-one")] {
  let graph=smiles::parse_smiles(literal).unwrap();let mut shuffled=benzene_view(&graph);shuffled.atoms.reverse();shuffled.atoms.rotate_left(3);shuffled.bonds.reverse();shuffled.components[0].atoms.reverse();
  assert_eq!(structure_to_name(&shuffled,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
 }
}

#[test]
fn raw_carbonyl_and_added_h_digits_keep_structure_without_pin_credit() {
 let expected=smiles::parse_smiles("O=C1NC=CC2=CC=CC=C12").unwrap();
 for name in ["isoquinolin-01(2H)-one","isoquinolin-1(02H)-one"] {
  let source=NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)};
  let a=analyze_name(&source,&Default::default()).unwrap_or_else(|e|panic!("{name}: {e:?}"));
  assert!(benzene_view(&a.parsed.graph).is_isomorphic_to(&benzene_view(&expected)).unwrap());
  assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
  assert_eq!(a.canonical.designation,Some(english::general::NameDesignation::Preferred));
  assert!(name_to_structure(&source).is_err());
  assert!(name_to_structure(&NameInput {kind:None,..source}).is_ok());
 }
}
