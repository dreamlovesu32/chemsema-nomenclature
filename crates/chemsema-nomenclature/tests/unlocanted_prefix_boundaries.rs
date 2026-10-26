//! P-16.5.1.3.1/.3.2: independent substituents retain their group boundaries.
use chemsema_nomenclature::{*, english::general::NameDesignation as D};

const TARGETS: &[(&str, &str)] = &[
    ("O=C1OC1(C)Cl", "chloro(methyl)oxiranone"),
    ("[Se]=C1OC1(Cl)C", "chloro(methyl)oxiraneselone"),
    ("O=C1OC1(Br)Cl", "bromo(chloro)oxiranone"),
    ("O=C1OC1(Cl)O", "chloro(hydroxy)oxiranone"),
    ("O=C1OC1(Cl)OC", "chloro(methoxy)oxiranone"),
    ("O=C1OC1(Cl)N", "amino(chloro)oxiranone"),
    ("O=C(O)C(Br)Cl", "bromo(chloro)acetic acid"),
    ("N#CC(Cl)F", "chloro(fluoro)acetonitrile"),
    ("N#CC(Br)(F)F", "bromodi(fluoro)acetonitrile"),
    ("N#CC(Cl)(F)C#N", "chloro(fluoro)propanedinitrile"),
    ("O=C1OC1CCl", "(chloromethyl)oxiranone"),
    ("O=C1OC1(C)C", "dimethyloxiranone"),
    ("ClC(F)O", "chloro(fluoro)methanol"),
    ("O=C1OC1(C(C)C)C(C)C", "di(propan-2-yl)oxiranone"),
    ("O=C(O)C(Br)(Cl)C(=O)O", "bromo(chloro)propanedioic acid"),
];

fn input(name: &str) -> NameInput {
    NameInput { name: name.into(), language: NamingLanguage::English, kind: Some(NameKind::Preferred) }
}

#[test]
fn independent_groups_compose_across_actual_parent_families() {
    let options = NamingOptions { language: NamingLanguage::English, kind: NameKind::Preferred };
    for &(smiles, name) in TARGETS {
        // Literal structures are independently specified, never made by the name parser.
        let target = smiles::parse_smiles(smiles).unwrap();
        assert_eq!(structure_to_name(&target, &options).unwrap().name, name, "{smiles}");
        let a = analyze_name(&input(name), &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(), "{name}");
        assert_eq!(a.supplied.designation, Some(D::Preferred), "{name}");
        assert!(a.input_requirement.is_ok(), "{name}");
        assert!(name_to_structure(&input(name)).unwrap().graph.is_isomorphic_to(&target).unwrap());
        assert!(name_to_structure_v2(&input(name)).unwrap().graph.is_isomorphic_to(&ChemicalGraphV2::from_v1(&target)).unwrap());
    }
}

#[test]
fn compound_child_and_independent_parent_children_are_distinct_graphs() {
    let compound = smiles::parse_smiles("O=C1OC1CCl").unwrap();
    let independent = smiles::parse_smiles("O=C1OC1(C)Cl").unwrap();
    assert!(!compound.is_isomorphic_to(&independent).unwrap());
    for (source, target, designation) in [
        ("(chloromethyl)oxiranone", &compound, Some(D::Preferred)),
        ("chloro(methyl)oxiranone", &independent, Some(D::Preferred)),
        // Missing an intrinsic compound enclosure preserves the different child graph.
        ("chloromethyloxiranone", &compound, None),
        // P-16.5.1.3.1: a first simple group cannot borrow a redundant enclosure.
        ("(chloro)(methyl)oxiranone", &independent, None),
        ("chloro[methyl]oxiranone", &independent, None),
        ("chloro(chloro)oxiranone", &smiles::parse_smiles("O=C1OC1(Cl)Cl").unwrap(), None),
        ("chlorohydroxyacetonitrile", &smiles::parse_smiles("N#CC(O)Cl").unwrap(), None),
        ("bis(propan-2-yl)oxiranone", &smiles::parse_smiles("O=C1OC1(C(C)C)C(C)C").unwrap(), None),
        ("chloro(hydroxy)oxiran-2-one", &smiles::parse_smiles("O=C1OC1(Cl)O").unwrap(), None),
    ] {
        let a = analyze_name(&input(source), &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(target).unwrap(), "{source}");
        assert_eq!(a.supplied.designation, designation, "{source}");
        assert_eq!(a.input_requirement.is_ok(), designation.is_some(), "{source}");
    }
}

#[test]
fn first_multiplied_simple_amino_source_keeps_its_graph_and_own_group_syntax() {
    // This is a direct grammar check, not a claim that principal-parent
    // selection already supports the full aromatic-child molecule.
    let target=smiles::parse_smiles("N#CC(Nc1ccccc1)Nc1ccccc1").unwrap();
    let parsed=english::organic_parser::parse_organic_name("dianilinoacetonitrile").unwrap().unwrap();
    assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
    assert!(!parsed.ast.unqualified_syntax);
}

#[test]
fn group_boundaries_survive_nonchemical_storage_permutations() {
    let options = NamingOptions { language: NamingLanguage::English, kind: NameKind::Preferred };
    for &(smiles, name) in TARGETS.iter().step_by(2) {
        let target = smiles::parse_smiles(smiles).unwrap();
        for seed in 1..=6u64 {
            let mut g = target.clone();
            let mut state = seed;
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, state as usize % (i + 1));
            }
            g.bonds.reverse();
            for b in &mut g.bonds { b.atoms.swap(0, 1); }
            assert!(g.is_isomorphic_to(&target).unwrap());
            assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
        }
    }
}
