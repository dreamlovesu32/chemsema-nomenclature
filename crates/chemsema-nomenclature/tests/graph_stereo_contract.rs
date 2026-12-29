use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    ConformationDescriptorV1, DoubleBondRelationV1, EnhancedStereoKindV1, ExtendedStereoClassV1,
    RadicalState, StereoCarrierV1, StereoElementV1, StereoReferenceV1, TetrahedralParityV1,
    UnspecifiedStereoDescriptorV1,
};

fn tetrahedral_graph(prefix: &str, parity: TetrahedralParityV1) -> ChemicalGraphV1 {
    let ids = [
        format!("{prefix}c"),
        format!("{prefix}f"),
        format!("{prefix}cl"),
        format!("{prefix}br"),
        format!("{prefix}i"),
    ];
    let atomic_numbers = [6, 9, 17, 35, 53];
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: ids
            .iter()
            .zip(atomic_numbers)
            .map(|(id, atomic_number)| AtomV1 {
                id: id.clone(),
                atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            })
            .collect(),
        bonds: (1..5)
            .map(|index| BondV1 {
                id: format!("{prefix}b{index}"),
                atoms: [ids[0].clone(), ids[index].clone()],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![
            StereoElementV1::Tetrahedral {
                id: format!("{prefix}s"),
                center: ids[0].clone(),
                references: [
                    StereoReferenceV1::Atom(ids[1].clone()),
                    StereoReferenceV1::Atom(ids[2].clone()),
                    StereoReferenceV1::Atom(ids[3].clone()),
                    StereoReferenceV1::Atom(ids[4].clone()),
                ],
                parity,
            },
            StereoElementV1::EnhancedGroup {
                id: format!("{prefix}g"),
                group_kind: EnhancedStereoKindV1::Absolute,
                members: vec![format!("{prefix}s")],
            },
        ],
        components: vec![ComponentV1 {
            id: format!("{prefix}component"),
            atoms: ids.to_vec(),
            count: 1,
        }],
        assumptions: vec![],
    }
}

#[test]
fn typed_tetrahedral_stereo_is_id_and_array_order_independent() {
    let left = tetrahedral_graph("left-", TetrahedralParityV1::Clockwise);
    let mut right = tetrahedral_graph("right-", TetrahedralParityV1::Clockwise);
    right.atoms.reverse();
    right.bonds.reverse();
    right.stereo.reverse();
    right.components[0].atoms.reverse();
    assert!(left.validate().is_ok());
    assert!(right.validate().is_ok());
    assert!(left.is_isomorphic_to(&right).unwrap());
}

#[test]
fn tetrahedral_parity_is_part_of_graph_identity() {
    let clockwise = tetrahedral_graph("a-", TetrahedralParityV1::Clockwise);
    let anticlockwise = tetrahedral_graph("b-", TetrahedralParityV1::Anticlockwise);
    assert!(!clockwise.is_isomorphic_to(&anticlockwise).unwrap());
}

#[test]
fn enhanced_stereo_groups_reject_missing_members() {
    let mut graph = tetrahedral_graph("bad-", TetrahedralParityV1::Clockwise);
    graph.stereo[1] = StereoElementV1::EnhancedGroup {
        id: "bad-group".into(),
        group_kind: EnhancedStereoKindV1::Or,
        members: vec!["missing".into()],
    };
    assert!(
        graph
            .validate()
            .unwrap_err()
            .contains("enhanced stereo group")
    );
}

fn but_2_ene(prefix: &str, relation: DoubleBondRelationV1) -> ChemicalGraphV1 {
    let ids: Vec<String> = (1..=4).map(|index| format!("{prefix}c{index}")).collect();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: ids
            .iter()
            .enumerate()
            .map(|(index, id)| AtomV1 {
                id: id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: if index == 0 || index == 3 { 3 } else { 1 },
            })
            .collect(),
        bonds: vec![
            BondV1 {
                id: format!("{prefix}b1"),
                atoms: [ids[0].clone(), ids[1].clone()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: format!("{prefix}b2"),
                atoms: [ids[1].clone(), ids[2].clone()],
                kind: BondKind::Double,
                dative_direction: None,
            },
            BondV1 {
                id: format!("{prefix}b3"),
                atoms: [ids[2].clone(), ids[3].clone()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: vec![StereoElementV1::DoubleBond {
            id: format!("{prefix}s1"),
            bond: format!("{prefix}b2"),
            left_reference: ids[0].clone(),
            right_reference: ids[3].clone(),
            relation,
        }],
        components: vec![ComponentV1 {
            id: format!("{prefix}component"),
            atoms: ids,
            count: 1,
        }],
        assumptions: vec![],
    }
}

#[test]
fn double_bond_stereo_survives_bond_direction_and_storage_reversal() {
    let left = but_2_ene("left-", DoubleBondRelationV1::Opposite);
    let mut right = but_2_ene("right-", DoubleBondRelationV1::Opposite);
    right.atoms.reverse();
    right.bonds.reverse();
    right.bonds[1].atoms.reverse();
    right.stereo[0] = StereoElementV1::DoubleBond {
        id: "unrelated-stereo-id".into(),
        bond: "right-b2".into(),
        left_reference: "right-c4".into(),
        right_reference: "right-c1".into(),
        relation: DoubleBondRelationV1::Opposite,
    };
    right.components[0].atoms.reverse();
    assert!(left.validate().is_ok());
    assert!(right.validate().is_ok());
    assert!(left.is_isomorphic_to(&right).unwrap());
}

#[test]
fn double_bond_relation_is_part_of_graph_identity() {
    let opposite = but_2_ene("a-", DoubleBondRelationV1::Opposite);
    let together = but_2_ene("b-", DoubleBondRelationV1::Together);
    assert!(!opposite.is_isomorphic_to(&together).unwrap());
}

#[test]
fn typed_stereo_json_wire_shape_is_stable() {
    let graph = but_2_ene("json-", DoubleBondRelationV1::Opposite);
    let encoded = serde_json::to_value(&graph).unwrap();
    assert_eq!(encoded["stereo"][0]["kind"], "doubleBond");
    assert_eq!(encoded["stereo"][0]["leftReference"], "json-c1");
    assert_eq!(encoded["stereo"][0]["relation"], "opposite");
    let decoded: ChemicalGraphV1 = serde_json::from_value(encoded).unwrap();
    assert_eq!(decoded, graph);
}

#[test]
fn unspecified_stereo_json_and_identity_are_stable() {
    let mut left = but_2_ene("left-", DoubleBondRelationV1::Opposite);
    left.stereo.clear();
    left.stereo.push(StereoElementV1::Unspecified {
        id: "left-unknown".into(),
        descriptor: UnspecifiedStereoDescriptorV1::CapitalXi,
        carriers: vec![StereoCarrierV1::Bond("left-b2".into())],
    });

    let encoded = serde_json::to_value(&left).unwrap();
    assert_eq!(encoded["stereo"][0]["kind"], "unspecified");
    assert_eq!(encoded["stereo"][0]["descriptor"], "capital-xi");
    let decoded: ChemicalGraphV1 = serde_json::from_value(encoded).unwrap();
    assert_eq!(decoded, left);

    let mut right = but_2_ene("right-", DoubleBondRelationV1::Opposite);
    right.stereo.clear();
    right.stereo.push(StereoElementV1::Unspecified {
        id: "right-any-id".into(),
        descriptor: UnspecifiedStereoDescriptorV1::CapitalXi,
        carriers: vec![StereoCarrierV1::Bond("right-b2".into())],
    });
    assert!(left.is_isomorphic_to(&right).unwrap());

    let mut changed = right.clone();
    if let StereoElementV1::Unspecified { descriptor, .. } = &mut changed.stereo[0] {
        *descriptor = UnspecifiedStereoDescriptorV1::LowerXi;
    }
    assert!(!left.is_isomorphic_to(&changed).unwrap());
}

#[test]
fn extended_stereo_and_conformation_are_graph_identity_not_assumptions() {
    let mut left = but_2_ene("left-", DoubleBondRelationV1::Opposite);
    left.stereo.push(StereoElementV1::Extended {
        id: "left-axis".into(),
        class: ExtendedStereoClassV1::Axial,
        descriptor: "axR".into(),
        carriers: vec![StereoCarrierV1::Axis(["left-c2".into(), "left-c3".into()])],
    });
    left.stereo.push(StereoElementV1::Conformation {
        id: "left-torsion".into(),
        descriptor: ConformationDescriptorV1::Antiperiplanar,
        carriers: vec![StereoCarrierV1::Torsion([
            "left-c1".into(),
            "left-c2".into(),
            "left-c3".into(),
            "left-c4".into(),
        ])],
    });

    let mut right = but_2_ene("right-", DoubleBondRelationV1::Opposite);
    right.stereo.push(StereoElementV1::Conformation {
        id: "right-any-id".into(),
        descriptor: ConformationDescriptorV1::Antiperiplanar,
        carriers: vec![StereoCarrierV1::Torsion([
            "right-c1".into(),
            "right-c2".into(),
            "right-c3".into(),
            "right-c4".into(),
        ])],
    });
    right.stereo.push(StereoElementV1::Extended {
        id: "right-axis".into(),
        class: ExtendedStereoClassV1::Axial,
        descriptor: "axR".into(),
        carriers: vec![StereoCarrierV1::Axis([
            "right-c3".into(),
            "right-c2".into(),
        ])],
    });

    assert!(left.validate().is_ok());
    assert!(right.validate().is_ok());
    assert!(left.is_isomorphic_to(&right).unwrap());

    let mut changed = right.clone();
    if let StereoElementV1::Extended { descriptor, .. } = &mut changed.stereo[2] {
        *descriptor = "axS".into();
    }
    assert!(!left.is_isomorphic_to(&changed).unwrap());
}

#[test]
fn extended_stereo_rejects_missing_carriers() {
    let mut graph = but_2_ene("bad-", DoubleBondRelationV1::Opposite);
    graph.stereo.push(StereoElementV1::Extended {
        id: "bad-axis".into(),
        class: ExtendedStereoClassV1::Axial,
        descriptor: "axR".into(),
        carriers: vec![StereoCarrierV1::Axis(["bad-c2".into(), "missing".into()])],
    });
    assert!(graph.validate().unwrap_err().contains("missing"));
}

#[test]
fn tetrahedral_reference_permutations_preserve_only_matching_parity() {
    let g = tetrahedral_graph("a", TetrahedralParityV1::Clockwise);
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                for l in 0..4 {
                    let order = [i, j, k, l];
                    let mut unique = order;
                    unique.sort();
                    if unique != [0, 1, 2, 3] { continue; }
                    let odd = (0..4).map(|a| (0..a).filter(|&b| order[b] > order[a]).count())
                        .sum::<usize>() % 2 != 0;
                    for reverse in [false, true] {
                        let mut h = tetrahedral_graph("b", if reverse {
                            TetrahedralParityV1::Anticlockwise
                        } else { TetrahedralParityV1::Clockwise });
                        let StereoElementV1::Tetrahedral {references, ..} = &mut h.stereo[0] else { unreachable!() };
                        *references = order.map(|n| references[n].clone());
                        assert_eq!(g.is_isomorphic_to(&h).unwrap(), odd == reverse);
                    }
                }
            }
        }
    }
}

#[test]
fn smiles_ring_digit_and_incoming_hydrogen_preserve_tetrahedral_orientation() {
    use chemsema_nomenclature::smiles::parse_smiles;
    // Daylight 3.3.3 plus component starts and a second open ring.
    for (a, b) in [
        ("C[C@H]1CCCCO1", "O1CCCC[C@@H]1C"),
        ("[C@H](F)(Cl)Br", "F[C@@H](Cl)Br"),
        ("C.[C@H](F)(Cl)Br", "C.F[C@@H](Cl)Br"),
        ("F[C@]12CCC1CO2", "F[C@@]21CCC1CO2"),
    ] {
        let g = parse_smiles(a).unwrap();
        let h = parse_smiles(b).unwrap();
        assert!(g.is_isomorphic_to(&h).unwrap(), "{a} {b}");
        let mirror = parse_smiles(&b.replace("@@", "@")).unwrap();
        assert!(!g.is_isomorphic_to(&mirror).unwrap(), "{a} {b}");
    }
}

#[test]
fn incomplete_or_excess_tetrahedral_ligands_are_never_silently_dropped() {
    for text in ["F[C@H]Cl", "[C@@H2](F)Cl", "F[P@](Cl)(Br)(I)C", "F[C@@@H](Cl)Br"] {
        assert!(chemsema_nomenclature::smiles::parse_smiles(text).is_err(), "{text}");
    }
}
