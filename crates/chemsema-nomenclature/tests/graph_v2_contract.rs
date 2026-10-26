use chemsema_nomenclature::graph::{AtomV1, BondKind, BondV1, ComponentV1, RadicalState};
use chemsema_nomenclature::graph_v2::*;
use chemsema_nomenclature::smiles::parse_smiles;

fn atom(id: &str, atomic_number: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    }
}

fn haptic(ids: [&str; 6]) -> ChemicalGraphV2 {
    let mut atoms = ids[..5].iter().map(|id| atom(id, 6)).collect::<Vec<_>>();
    atoms.push(atom(ids[5], 26));
    ChemicalGraphV2 {
        schema: CHEMICAL_GRAPH_V2_SCHEMA.into(),
        atoms,
        bonds: (0..5)
            .map(|index| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [ids[index].into(), ids[(index + 1) % 5].into()],
                kind: BondKind::Aromatic,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: ids.iter().map(|id| (*id).into()).collect(),
            count: 1,
        }],
        interactions: vec![MultiCenterInteractionV2 {
            id: "i1".into(),
            kind: InteractionKindV2::Coordination,
            centers: vec![
                InteractionCenterV2 {
                    role: InteractionRoleV2::Donor,
                    atoms: ids[..5].iter().map(|id| (*id).into()).collect(),
                },
                InteractionCenterV2 {
                    role: InteractionRoleV2::Acceptor,
                    atoms: vec![ids[5].into()],
                },
            ],
        }],
    }
}

#[test]
fn eta_five_coordination_is_graph_identity_and_id_order_independent() {
    let left = haptic(["c1", "c2", "c3", "c4", "c5", "fe"]);
    let mut right = haptic(["x5", "x4", "x3", "x2", "x1", "m"]);
    right.atoms.reverse();
    right.interactions[0].centers[0].atoms.reverse();
    left.validate().unwrap();
    right.validate().unwrap();
    assert!(left.is_isomorphic_to(&right).unwrap());
}

#[test]
fn eta_five_and_eta_three_are_not_isomorphic() {
    let left = haptic(["c1", "c2", "c3", "c4", "c5", "fe"]);
    let mut right = left.clone();
    right.interactions[0].centers[0].atoms.truncate(3);
    right.components = vec![
        ComponentV1 {
            id: "ligand".into(),
            atoms: vec![
                "c1".into(),
                "c2".into(),
                "c3".into(),
                "c4".into(),
                "c5".into(),
            ],
            count: 1,
        },
        ComponentV1 {
            id: "metal".into(),
            atoms: vec!["fe".into()],
            count: 1,
        },
    ];
    assert!(!left.is_isomorphic_to(&right).unwrap());
}

#[test]
fn interaction_atoms_cannot_be_repeated_between_centers() {
    let mut graph = haptic(["c1", "c2", "c3", "c4", "c5", "fe"]);
    graph.interactions[0].centers[1].atoms.push("c1".into());
    assert!(graph.validate().unwrap_err().contains("repeats atom"));
}

#[test]
fn interaction_bearing_v2_cannot_silently_downgrade() {
    assert!(
        haptic(["c1", "c2", "c3", "c4", "c5", "fe"])
            .try_into_v1()
            .is_err()
    );
}

#[test]
fn v2_isomorphism_preserves_pairwise_dative_direction_too() {
    let mut forward = parse_smiles("CN").unwrap();
    forward.bonds[0].kind = BondKind::Dative;
    forward.bonds[0].dative_direction = Some("a1->a2".into());
    let mut reverse = forward.clone();
    reverse.bonds[0].dative_direction = Some("a2->a1".into());
    assert!(
        !ChemicalGraphV2::from_v1(&forward)
            .is_isomorphic_to(&ChemicalGraphV2::from_v1(&reverse))
            .unwrap()
    );
}

#[test]
fn interaction_free_v2_keeps_stereo_isotope_charge_and_component_identity() {
    let left=ChemicalGraphV2::from_v1(&parse_smiles("C[C@H](O)F").unwrap());
    for smiles in ["C[C@@H](O)F","[13CH3][C@H](O)F","C[C@H]([O-])F"] {
        let right=ChemicalGraphV2::from_v1(&parse_smiles(smiles).unwrap());
        assert!(!left.is_isomorphic_to(&right).unwrap(),"{smiles}");
    }
    let mut repeated=left.clone();repeated.components[0].count=2;
    assert!(!left.is_isomorphic_to(&repeated).unwrap());
}
