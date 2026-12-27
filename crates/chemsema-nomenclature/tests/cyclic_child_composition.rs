//! P-22/P-64/P-65: independent complete targets across actual cyclic children.
use chemsema_nomenclature::{*,english::{ester_owner as owner,general::NameDesignation as D}};
fn input(name:&str,kind:NameKind)->NameInput {NameInput {name:name.into(),kind:Some(kind),language:NamingLanguage::English}}
fn options()->NamingOptions {NamingOptions {kind:NameKind::Preferred,language:NamingLanguage::English}}
const TARGETS:&[(&str,&str)]=&[
    ("O=C1CCC(O)O1","5-hydroxyoxolan-2-one"),
    ("O=C1C(Cl)CCO1","3-chlorooxolan-2-one"),
    ("O=C1CC(C)CO1","4-methyloxolan-2-one"),
    ("O=C1CCC(CCO)O1","5-(2-hydroxyethyl)oxolan-2-one"),
    ("O=C1CCC(N)O1","5-aminooxolan-2-one"),
    ("O=C1CCC(N(C)C)O1","5-(dimethylamino)oxolan-2-one"),
    ("O=C1CCC(OCCO)O1","5-(2-hydroxyethoxy)oxolan-2-one"),
    ("O=C1CCC(OCCN(C)C)O1","5-[2-(dimethylamino)ethoxy]oxolan-2-one"),
    ("O=C1CCC(C(C)C)O1","5-(propan-2-yl)oxolan-2-one"),
    ("O=C1CCC(C=C)O1","5-ethenyloxolan-2-one"),
    ("S=C1OC(Cl)CC1","5-chlorooxolane-2-thione"),
    ("O=C1OC1","oxiranone"),
    ("O=C1SCCC1","thiolan-2-one"),
    ("O=C1[Se]CCC1","selenolan-2-one"),
    ("O=C1[Te]CCCC1","telluran-2-one"),
    ("O=C1C(Cl)C(C)C(O)O1","3-chloro-5-hydroxy-4-methyloxolan-2-one"),
    ("O=C1C(C)CC(C)O1","3,5-dimethyloxolan-2-one"),
    ("O=C1OCCCCCCCCCC1Cl","3-chloro-1-oxacyclododecan-2-one"),
    ("O=C1C(Cl)(Cl)C(Cl)(Cl)C(Cl)(Cl)O1","hexachlorooxolan-2-one"),
    ("O=C1OC1Cl","chlorooxiranone"),
    ("OC1OC1=O","hydroxyoxiranone"),
];
#[test]
fn real_cycles_and_complete_children_share_public_forward_and_direct_inverse() {
    for &(smiles,name) in TARGETS {
        let target=smiles::parse_smiles(smiles).unwrap();
        let p=owner::plan_cyclic(&target).unwrap().expect(name);assert_eq!(p.graph(),&target);assert_eq!(p.render(NameKind::Preferred).unwrap().name,name);
        assert_eq!(structure_to_name(&target,&options()).unwrap().name,name);
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");assert_eq!(a.supplied.designation,Some(D::Preferred),"{name}");assert!(a.input_requirement.is_ok(),"{name}");
        assert!(name_to_structure(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&target).unwrap());
        assert!(name_to_structure_v2(&input(name,NameKind::Preferred)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&target)).unwrap());
    }
}
#[test]
fn complete_children_keep_source_general_and_invalid_writing_separate() {
    for (name,smiles,designation) in [
        ("5-isopropyloxolan-2-one","O=C1CCC(C(C)C)O1",Some(D::GeneralSystematic)),
        ("5-hydroxy-3-chlorooxolan-2-one","O=C1C(Cl)CC(O)O1",None),
        ("05-hydroxyoxolan-2-one","O=C1CCC(O)O1",None),
        ("5-(propan-3-yl)oxolan-2-one","O=C1CCC(CCC)O1",None),
        ("4-hydroxyoxolan-5-one","O=C1C(O)CCO1",None),
        ("3-chlorooxiran-2-one","O=C1OC1Cl",None),
        ("oxiran-2-one","O=C1OC1",None),
        ("chlorooxiran-2-one","O=C1OC1Cl",None),
        ("hydroxyoxiran-2-one","OC1OC1=O",None),
        ("3,3,4,4,5,5-hexachlorooxolan-2-one","O=C1C(Cl)(Cl)C(Cl)(Cl)C(Cl)(Cl)O1",None),
    ] {
        let target=smiles::parse_smiles(smiles).unwrap();
        let a=analyze_name(&input(name,NameKind::Preferred),&Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(),"{name}");assert_eq!(a.supplied.designation,designation,"{name}");assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&input(name,NameKind::Preferred)).is_err());
        assert_eq!(name_to_structure(&input(name,NameKind::Systematic)).is_ok(),designation.is_some(),"{name}");
    }
}
#[test]
fn arbitrary_storage_and_ids_preserve_actual_numbering_and_all_prefixes() {
    for &(smiles,name) in TARGETS.iter().step_by(3) {
        let target=smiles::parse_smiles(smiles).unwrap();
        for seed in 1..=8usize {
            let mut g=target.clone();let ids=g.atoms.iter().enumerate().map(|(i,a)|(a.id.clone(),format!("p{}",i*53+seed*19))).collect::<std::collections::HashMap<_,_>>();
            for a in &mut g.atoms {a.id=ids[&a.id].clone();}
            for b in &mut g.bonds {b.atoms=b.atoms.clone().map(|id|ids[&id].clone());if seed%2==0 {b.atoms.swap(0,1);}}
            for c in &mut g.components {c.atoms=c.atoms.iter().map(|id|ids[id].clone()).collect();c.atoms.reverse();}
            let mut state=seed as u64;for i in (1..g.atoms.len()).rev() {state=state.wrapping_mul(6364136223846793005).wrapping_add(1);g.atoms.swap(i,state as usize%(i+1));}g.bonds.reverse();
            g.assumptions.push(graph::GraphAssumptionV1 {code:"source-note".into(),detail:Some("not a chemical naming input".into())});
            assert!(g.is_isomorphic_to(&target).unwrap());assert_eq!(structure_to_name(&g,&options()).unwrap().name,name);
            assert_eq!(EnglishIupac2013GraphV2Engine.name_graph_v2(&ChemicalGraphV2::from_v1(&g),&options()).unwrap().name,name);
        }
    }
}
#[test]
fn senior_groups_and_multicycles_are_not_swallowed_by_a_local_lactone() {
    for smiles in ["O=C1C(C(=O)O)CCO1","O=C1C(C#N)CCO1","O=C1C(C(=O)OC)CCO1","O=C1C(C(=O)N)CCO1","O=C1OCCC1C2CCCC2"] {
        let target=smiles::parse_smiles(smiles).unwrap();assert!(owner::plan_cyclic(&target).unwrap().is_none(),"{smiles}");
    }
}

#[test]
fn external_acid_outranks_both_carbonyl_and_prefix_numbering() {
    for (sm, word, kind) in [
        (
            "O=C(O)C1CCC(=O)O1",
            "5-oxooxolane-2-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "O=C(O)C1COC(=O)C1",
            "5-oxooxolane-3-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "O=C(O)C1CCOC1=O",
            "2-oxooxolane-3-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "O=C(O)C1CCC(=O)N1",
            "5-oxopyrrolidine-2-carboxylic acid",
            NameKind::Systematic,
        ),
        (
            "O=C(O)C1CCNC1=O",
            "2-oxopyrrolidine-3-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "O=C(O)C1CCN(C)C1=O",
            "1-methyl-2-oxopyrrolidine-3-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "O=C(O)C1COC(=O)CC1",
            "6-oxooxane-3-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "O=C(O)C1CC(=O)OC(=O)C1",
            "2,6-dioxooxane-4-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "O=C(O)C1C(=O)NC(=O)C1",
            "2,5-dioxopyrrolidine-3-carboxylic acid",
            NameKind::Preferred,
        ),
        (
            "O=C(O)C1CC(C(=O)O)OC1=O",
            "5-oxooxolane-2,4-dicarboxylic acid",
            NameKind::Preferred,
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(3);
        g.bonds.reverse();
        let result = structure_to_name(&g, &NamingOptions { kind, ..options() })
            .unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert_eq!(result.name, word);
        assert_eq!(result.kind, kind);
        let report = analyze_name(&input(word, NameKind::Preferred), &Default::default())
            .unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(report.parsed.graph.is_isomorphic_to(&g).unwrap(), "{word}");
        assert_eq!(
            report.input_requirement.is_ok(),
            kind == NameKind::Preferred,
            "{word}"
        );
        assert!(
            name_to_structure(&input(word, kind))
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap()
        );
    }
}

#[test]
fn acid_numbering_is_checked_separately_from_structure() {
    for (sm, name) in [
        (
            "O=C(O)C1CC(C(=O)O)OC1=O",
            "2-oxooxolane-3,5-dicarboxylic acid",
        ),
        ("O=C(O)C1CCC(=O)O1", "2-oxooxolane-5-carboxylic acid"),
        (
            "O=C(O)C1CC(=O)OC(=O)C1",
            "2,6-dioxooxane-04-carboxylic acid",
        ),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let a = analyze_name(&input(name, NameKind::Preferred), &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.supplied.designation.is_none());
        assert!(a.input_requirement.is_err());
    }
    let g = smiles::parse_smiles("O=C(O)C1CCC(=O)N1").unwrap();
    assert!(
        matches!(structure_to_name(&g,&options()),Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100"))
    );
}
