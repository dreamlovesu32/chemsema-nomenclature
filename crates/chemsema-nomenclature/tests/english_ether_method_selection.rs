//! P-51.4.1.1/P-63.2.4.1: complete-name eligibility differs from naming a skeleton.
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

// Independent atom/bond construction: neither SMILES nor the name parser supplies targets.
fn chain(elements: &[u8]) -> ChemicalGraphV1 {
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| AtomV1 {
            id: format!("target-{i}"),
            atomic_number: z,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: (if z == 6 { 4 } else { 2 })
                - u8::from(i > 0)
                - u8::from(i + 1 < elements.len()),
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: (1..atoms.len())
            .map(|i| BondV1 {
                id: format!("edge-{i}"),
                atoms: [atoms[i - 1].id.clone(), atoms[i].id.clone()],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        stereo: vec![],
        assumptions: vec![],
    }
}

#[test]
fn sub_four_ether_units_do_not_claim_replacement_pin() {
    // Frozen PDF pp. 434, 535–536: isolated ether O atoms are separate heterounits;
    // fewer than four do not make replacement the preferred complete-name method.
    for (elements, expected) in [
        (&[6, 8, 6][..], "methoxymethane"),
        (&[6, 8, 6, 6][..], "methoxyethane"),
        (&[6, 8, 6, 6, 6][..], "1-methoxypropane"),
        (&[6, 6, 8, 6, 6, 6][..], "1-ethoxypropane"),
        (&[6, 8, 6, 6, 6, 6][..], "1-methoxybutane"),
        (&[6, 8, 6, 6, 8, 6][..], "1,2-dimethoxyethane"),
    ] {
        let target = chain(elements);
        let mut reordered = target.clone();
        // A non-cycle permutation, not only reversal.
        reordered.atoms.rotate_left(2);
        reordered.bonds.reverse();
        for graph in [&target, &reordered] {
            let named = structure_to_name(
                graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
            assert_eq!(named.name, expected, "elements={elements:?}");
        }
        let oxygen=chemsema_nomenclature::english::parse_oxygen_name(expected).unwrap();
        assert!(target.is_isomorphic_to(&oxygen.graph).unwrap(),"{expected}");
        let direct = chemsema_nomenclature::english::organic_parser::parse_organic_name(expected)
            .unwrap()
            .unwrap();
        assert!(
            target.is_isomorphic_to(&direct.graph).unwrap(),
            "direct AST: {expected}"
        );
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            target.is_isomorphic_to(&parsed.graph).unwrap(),
            "{expected}"
        );
    }
}

#[test]
fn four_ether_units_still_allow_the_preferred_replacement_method() {
    let target = chain(&[6, 8, 6, 6, 8, 6, 6, 8, 6, 6, 8, 6]);
    let named = structure_to_name(
        &target,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "2,5,8,11-tetraoxadodecane");
}
