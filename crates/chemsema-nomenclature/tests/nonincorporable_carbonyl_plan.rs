//! P44.1.1/P64.5.1: independent carbon-tree inventories, including missing suffix occurrences.
use chemsema_nomenclature::{graph::*, *};
fn tree(arms: &[(usize, Option<usize>)]) -> ChemicalGraphV1 {
    let mut rows = vec![(6, 4 - arms.len() as u8)];
    let mut edges = Vec::new();
    for &(len, carbonyl) in arms {
        let mut previous = 0;
        for position in 1..=len {
            let c = rows.len();
            rows.push((
                6,
                if carbonyl == Some(position) {
                    0
                } else if position == len {
                    3
                } else {
                    2
                },
            ));
            edges.push((previous, c, BondKind::Single));
            previous = c;
            if carbonyl == Some(position) {
                let o = rows.len();
                rows.push((8, 0));
                edges.push((c, o, BondKind::Double));
            }
        }
    }
    let atoms = rows
        .iter()
        .enumerate()
        .map(|(i, &(z, h))| AtomV1 {
            id: format!("literal{i}"),
            atomic_number: z,
            implicit_hydrogens: h,
            formal_charge: 0,
            isotope: None,
            radical: RadicalState::None,
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "whole".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, &(a, b, kind))| BondV1 {
                id: format!("edge{i}"),
                atoms: [atoms[a].id.clone(), atoms[b].id.clone()],
                kind,
                dative_direction: None,
            })
            .collect(),
        atoms,
        stereo: vec![],
        assumptions: vec![],
    }
}
fn cases() -> Vec<(ChemicalGraphV1, &'static str)> {
    vec![
        (
            tree(&[(4, Some(1)), (4, Some(1)), (2, Some(1))]),
            "5-acetylnonane-4,6-dione",
        ),
        (
            tree(&[(4, Some(1)), (4, Some(1)), (3, Some(1))]),
            "5-propanoylnonane-4,6-dione",
        ),
        (
            tree(&[(5, Some(1)), (4, Some(1)), (2, Some(1))]),
            "5-acetyldecane-4,6-dione",
        ),
        (
            tree(&[(3, Some(1)), (3, Some(1)), (3, Some(1))]),
            "4-propanoylheptane-3,5-dione",
        ),
        (
            tree(&[(3, Some(1)), (3, Some(1)), (2, Some(1)), (2, Some(1))]),
            "4,4-diacetylheptane-3,5-dione",
        ),
        (
            tree(&[(4, Some(1)), (4, Some(1)), (3, Some(2))]),
            "5-(2-oxopropyl)nonane-4,6-dione",
        ),
        // A longer11-carbon path has only one suffix and loses to this7-carbon two-suffix parent.
        (
            tree(&[(3, Some(1)), (3, Some(1)), (7, None)]),
            "4-heptylheptane-3,5-dione",
        ),
    ]
}
#[test]
fn suffix_occurrence_count_precedes_length_and_remaining_carbonyls_are_real_children() {
    let mut missing = Vec::new();
    for (g, name) in cases() {
        let Some(p) = english::plan::plan_organic_graph(&g).unwrap() else {
            missing.push(name);
            continue;
        };
        let p = p.structure.unwrap();
        assert_eq!(p.graph(), &g);
        assert_eq!(p.render().unwrap().name, name);
        assert!(
            p.groups()
                .iter()
                .filter(|g| g.role == english::plan::GroupRole::PrincipalKetone)
                .count()
                == 2
        );
        rules::validate_decision_trace(&p.render().unwrap().decisions).unwrap();
        let options = NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        };
        assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
        assert_eq!(
            EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options)
                .unwrap()
                .name,
            name
        );
    }
    assert!(
        missing.is_empty(),
        "missing common candidate/child composition: {missing:?}"
    );
}
#[test]
fn direct_inverse_children_reconstruct_the_independent_whole_graph() {
    let mut missing = Vec::new();
    for (g, name) in cases() {
        let Some(p) = english::organic_parser::parse_organic_name(name).unwrap() else {
            missing.push(name);
            continue;
        };
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        let input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        };
        assert!(
            name_to_structure(&input)
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap(),
            "{name}"
        );
    }
    assert!(
        missing.is_empty(),
        "missing direct acyl/oxo child syntax: {missing:?}"
    );
}

#[test]
fn recursive_acyl_keeps_original_atoms_free_valence_and_selected_reference_mapping() {
    for (g, _) in cases().into_iter().take(5) {
        let p = english::plan::plan_organic_graph(&g)
            .unwrap()
            .unwrap()
            .structure
            .unwrap();
        let mut count = 0;
        for child in p.substituents() {
            if let english::plan::SubstituentStructure::Acyl { plan } = &child.structure {
                count += 1;
                let f = plan.fragment();
                for atom in &f.atoms {
                    assert_eq!(Some(atom), g.atoms.iter().find(|a| a.id == atom.id));
                }
                for bond in &f.bonds {
                    assert!(g.bonds.contains(bond));
                }
                let free = f.free_valence_topology().unwrap();
                assert_eq!(free.sites.len(), 1);
                assert_eq!(free.sites[0].atom, plan.carbon());
                assert_eq!(free.sites[0].order, FreeValenceOrderV1::Single);
                assert!(g.bonds.iter().any(|b| b.kind == BondKind::Single
                    && b.atoms.contains(&child.parent_atom)
                    && b.atoms.iter().any(|a| a == plan.carbon())));
                assert!(
                    plan.acid_reference_parent()
                        .numbering()
                        .iter()
                        .all(|n| f.atoms.iter().any(|a| a.id == n.atom))
                );
            }
        }
        assert!(count > 0);
    }
}
#[test]
fn every_principal_root_and_arbitrary_storage_permutation_give_one_chemical_result() {
    for (original, name) in cases() {
        for seed in 1..=12u64 {
            let mut g = original.clone();
            let mut state = seed;
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, state as usize % (i + 1));
            }
            let ids = g
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("seed{seed}_{i}")))
                .collect::<std::collections::HashMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
                for a in &mut b.atoms {
                    *a = ids[a].clone();
                }
                b.atoms.reverse();
            }
            g.bonds.reverse();
            for c in &mut g.components {
                for a in &mut c.atoms {
                    *a = ids[a].clone();
                }
                c.atoms.reverse();
            }
            assert!(g.is_isomorphic_to(&original).unwrap());
            let result = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
            assert_eq!(result.name, name, "seed{seed}");
            assert!(
                result
                    .decisions
                    .iter()
                    .any(|d| d.source_section == "P-44.1.1")
            );
        }
    }
}
#[test]
fn a_valid_general_acyl_word_does_not_inherit_the_selected_pin_spelling() {
    let g = cases().remove(0).0;
    let name = "5-ethanoylnonane-4,6-dione";
    let a = analyze_name(
        &NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        },
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.supplied.designation,
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "5-acetylnonane-4,6-dione"
    );
    assert!(
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred)
        })
        .is_err()
    );
}
#[test]
fn a_senior_candidate_with_an_unrepresented_acyl_cannot_fall_through_to_a_pin() {
    let mut g = tree(&[(4, Some(1)), (4, Some(1)), (3, Some(1))]);
    // P-103.2.5/P-65.1.7: the short amino-acyl reference has a
    // retained parent outside the frozen PIN scope; it must not become an arbitrary PIN.
    let carbons=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect::<Vec<_>>();
    let middle=carbons[carbons.len()-2].clone();
    g.atoms.iter_mut().find(|a|a.id==middle).unwrap().implicit_hydrogens-=1;
    let nitrogen="independent_amino".to_string();
    g.atoms.push(AtomV1 {id:nitrogen.clone(),atomic_number:7,implicit_hydrogens:2,formal_charge:0,isotope:None,radical:RadicalState::None});
    g.bonds.push(BondV1 {id:"amino_bond".into(),atoms:[middle,nitrogen.clone()],kind:BondKind::Single,dative_direction:None});
    g.components[0].atoms.push(nitrogen);
    g.validate().unwrap();
    // P-100 leaves the overall PIN unassigned. An unresolved comparison
    // in an implemented PIN domain is a distinct failure.
    let reference=smiles::parse_smiles("CCCC(=O)C(C(=O)C(N)C)C(=O)CCC").unwrap();
    assert!(g.is_isomorphic_to(&reference).unwrap());
    let language=NamingLanguage::English;
    for (graph,name) in [
        (g,"5-(2-aminopropanoyl)nonane-4,6-dione"),
        (smiles::parse_smiles("CCCC(=O)C(C(=O)CCN)C(=O)CCC").unwrap(),"5-(3-aminopropanoyl)nonane-4,6-dione"),
        (smiles::parse_smiles("CCCC(=O)C(C(=O)CN)C(=O)CCC").unwrap(),"5-(aminoacetyl)nonane-4,6-dione"),
    ] {
        let pin=structure_to_name(&graph,&NamingOptions{language,kind:NameKind::Preferred});
        assert!(matches!(&pin,Err(NamingFailure::Unsupported{rule_area,..}) if rule_area.contains("P-100")),"{name} {pin:?}");
        let general=structure_to_name(&graph,&NamingOptions{language,kind:NameKind::Systematic}).unwrap();
        assert_eq!(general.name,name);
        assert_eq!(general.iupac_designation(),Some(english::general::NameDesignation::GeneralSystematic));
        assert!(general.warnings.iter().any(|w|w.contains("P-100")));
        let mut input=NameInput{name:name.into(),language,kind:Some(NameKind::Systematic)};
        let parsed=name_to_structure(&input).unwrap_or_else(|e|panic!("{name} {e:?}"));
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
        input.kind=Some(NameKind::Preferred);
        assert!(name_to_structure(&input).is_err());
    }
}
