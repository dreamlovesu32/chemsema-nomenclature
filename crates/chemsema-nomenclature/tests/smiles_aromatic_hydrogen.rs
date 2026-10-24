use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{NameKind, NamingLanguage, NamingOptions, structure_to_name};

// Independent literal targets: ring edges, atom identities and H counts are
// supplied here, never obtained from either parser or name generator.
fn ring(elements: &[u8], hydrogens: &[u8]) -> ChemicalGraphV1 {
    let ids: Vec<String> = (0..elements.len()).map(|i| format!("target-{i}")).collect();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: elements
            .iter()
            .enumerate()
            .map(|(i, &atomic_number)| AtomV1 {
                id: ids[i].clone(),
                atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: hydrogens[i],
            })
            .collect(),
        bonds: (0..elements.len())
            .map(|i| BondV1 {
                id: format!("edge-{i}"),
                atoms: [ids[i].clone(), ids[(i + 1) % elements.len()].clone()],
                kind: BondKind::Aromatic,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        components: vec![ComponentV1 {
            id: "whole".into(),
            atoms: ids,
            count: 1,
        }],
        assumptions: vec![],
    }
}

#[test]
fn aromatic_n_does_not_acquire_pyrrolic_hydrogen() {
    // Daylight SMILES 3.4.3: n and [nH] encode different nitrogen states.
    for (smiles, elements, hydrogens) in [
        ("n1ccccc1", vec![7, 6, 6, 6, 6, 6], vec![0, 1, 1, 1, 1, 1]),
        ("n1cnccc1", vec![7, 6, 7, 6, 6, 6], vec![0, 1, 0, 1, 1, 1]),
        ("c1ncc[nH]1", vec![6, 7, 6, 6, 7], vec![1, 0, 1, 1, 1]),
        ("[nH]1cccc1", vec![7, 6, 6, 6, 6], vec![1, 1, 1, 1, 1]),
    ] {
        let target = ring(&elements, &hydrogens);
        assert!(
            parse_smiles(smiles)
                .unwrap()
                .is_isomorphic_to(&target)
                .unwrap(),
            "{smiles}"
        );
    }
}

#[test]
fn aromatic_sulfur_uses_no_invented_hydrogen() {
    // OpenSMILES 3.1.5/3.5.2: neutral thiophene S has two neighbours, H0.
    let target = ring(&[16, 6, 6, 6, 6], &[0, 1, 1, 1, 1]);
    assert!(
        parse_smiles("s1cccc1")
            .unwrap()
            .is_isomorphic_to(&target)
            .unwrap()
    );
}

#[test]
fn explicit_hydrogen_charge_and_aliphatic_controls_are_preserved() {
    let charged = parse_smiles("[nH+]1ccccc1").unwrap();
    let n = charged.atoms.iter().find(|a| a.atomic_number == 7).unwrap();
    assert_eq!((n.implicit_hydrogens, n.formal_charge), (1, 1));
    let methyl = parse_smiles("Cn1cccc1").unwrap();
    assert_eq!(
        methyl
            .atoms
            .iter()
            .find(|a| a.atomic_number == 7)
            .unwrap()
            .implicit_hydrogens,
        0
    );
    assert_eq!(
        methyl
            .atoms
            .iter()
            .map(|a| usize::from(a.implicit_hydrogens))
            .sum::<usize>(),
        7
    );
    for (smiles, z, h) in [("N", 7, 3), ("S", 16, 2), ("O", 8, 2), ("C", 6, 4)] {
        let g = parse_smiles(smiles).unwrap();
        assert_eq!(
            (g.atoms[0].atomic_number, g.atoms[0].implicit_hydrogens),
            (z, h)
        );
    }
    assert!(
        parse_smiles("o1cccc1")
            .unwrap()
            .is_isomorphic_to(&ring(&[8, 6, 6, 6, 6], &[0, 1, 1, 1, 1]))
            .unwrap()
    );
    assert!(
        parse_smiles("c1ccccc1")
            .unwrap()
            .is_isomorphic_to(&ring(&[6; 6], &[1; 6]))
            .unwrap()
    );
}

#[test]
fn pyridine_smiles_reaches_the_existing_public_preferred_route() {
    // P-22.2.1 Table 2.2, frozen PDF p147: actual C5H5N is pyridine PIN.
    let target = ring(&[7, 6, 6, 6, 6, 6], &[0, 1, 1, 1, 1, 1]);
    let parsed = parse_smiles("n1ccccc1").unwrap();
    assert!(parsed.is_isomorphic_to(&target).unwrap());
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(
        structure_to_name(&parsed, &options).unwrap().name,
        "pyridine"
    );
    assert_eq!(
        structure_to_name(&target, &options).unwrap().name,
        "pyridine"
    );
}

#[test]
fn certified_aromatic_parent_forms_reach_the_public_pin_path() {
    // P-22.2.1 Table 2.2: actual ring structures, not source-name fixtures.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (smiles, name) in [
        ("o1cccc1", "furan"),
        ("s1cccc1", "thiophene"),
        ("[nH]1cccc1", "1H-pyrrole"),
    ] {
        assert_eq!(
            structure_to_name(&parse_smiles(smiles).unwrap(), &options)
                .unwrap()
                .name,
            name
        );
    }
}

#[test]
fn representation_certificate_preserves_state_and_rejects_nonaromatic_cycles() {
    use chemsema_nomenclature::chemistry::same_mancude_monocycle_representation as equivalent;
    let aromatic = ring(&[7, 6, 6, 6, 6, 6], &[0, 1, 1, 1, 1, 1]);
    let mut kekule = aromatic.clone();
    for (i, bond) in kekule.bonds.iter_mut().enumerate() {
        bond.kind = if i % 2 == 0 {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    assert!(equivalent(&aromatic, &kekule).unwrap());
    let mut wrong_h = kekule.clone();
    wrong_h.atoms[0].implicit_hydrogens = 1;
    assert!(!equivalent(&aromatic, &wrong_h).unwrap());
    let mut charged = kekule.clone();
    charged.atoms[0].formal_charge = 1;
    assert!(!equivalent(&aromatic, &charged).unwrap());
    let mut labelled = kekule.clone();
    labelled.atoms[1].isotope = Some(13);
    assert!(!equivalent(&aromatic, &labelled).unwrap());
    let mut broken = kekule.clone();
    broken.bonds[0].kind = BondKind::Single;
    assert!(!equivalent(&aromatic, &broken).unwrap());
    let antiaromatic = ring(&[6; 8], &[1; 8]);
    let mut alternating = antiaromatic.clone();
    for (i, bond) in alternating.bonds.iter_mut().enumerate() {
        bond.kind = if i % 2 == 0 {
            BondKind::Double
        } else {
            BondKind::Single
        };
    }
    assert!(!equivalent(&antiaromatic, &alternating).unwrap());
    let saturated = ring(&[6; 5], &[2; 5]);
    let mut single = saturated.clone();
    for bond in &mut single.bonds {
        bond.kind = BondKind::Single;
    }
    assert!(!equivalent(&saturated, &single).unwrap());
}

#[test]
fn public_parent_recognition_is_independent_of_storage_order() {
    let original = ring(&[7, 6, 6, 6, 6, 6], &[0, 1, 1, 1, 1, 1]);
    let mut scrambled = original.clone();
    let ids: std::collections::HashMap<_, _> = scrambled
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.clone(), format!("renamed-{}", i * 17 + 7)))
        .collect();
    for atom in &mut scrambled.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut scrambled.bonds {
        for atom in &mut bond.atoms {
            *atom = ids[atom].clone();
        }
    }
    for component in &mut scrambled.components {
        for atom in &mut component.atoms {
            *atom = ids[atom].clone();
        }
    }
    scrambled.atoms.sort_by_key(|a| a.id.clone());
    scrambled.bonds.reverse();
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert_eq!(
        structure_to_name(&scrambled, &options).unwrap().name,
        "pyridine"
    );
    assert!(original.is_isomorphic_to(&scrambled).unwrap());
}
