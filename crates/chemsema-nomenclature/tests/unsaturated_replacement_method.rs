//! P-31 modifiers do not waive P-51 complete-name method eligibility.
use chemsema_nomenclature::{graph::*, *};

fn chain(elements: &[u8], orders: &[BondKind]) -> ChemicalGraphV1 {
    assert_eq!(elements.len(), orders.len() + 1);
    let mut valences = vec![0u8; elements.len()];
    for (i, k) in orders.iter().enumerate() {
        let n = match k {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => panic!(),
        };
        valences[i] += n;
        valences[i + 1] += n;
    }
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, z)| AtomV1 {
            id: format!("v{i}"),
            atomic_number: *z,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: match z {
                6 => 4,
                7 => 3,
                8 | 16 => 2,
                _ => panic!(),
            } - valences[i],
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "chain".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: orders
            .iter()
            .enumerate()
            .map(|(i, k)| BondV1 {
                id: format!("bond{i}"),
                atoms: [format!("v{i}"), format!("v{}", i + 1)],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}

#[test]
fn a_terminal_nitrile_is_not_a_two_heteroatom_replacement_pin() {
    use BondKind::*;
    // Independent N≡C-CH2-S-CH2-CH=CH2 graph, not a parsed name/SMILES.
    let g = chain(
        &[7, 6, 6, 16, 6, 6, 6],
        &[Triple, Single, Single, Single, Single, Double],
    );
    for (index, mut graph) in [g.clone(), g].into_iter().enumerate() {
        if index == 1 {
            graph.atoms.rotate_left(3);
            graph.bonds.reverse();
        }
        let result = structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        );
        // P-66.5.1/.2/P-63.2.2: the subsequently migrated principal-group
        // plan now supplies the real nitrile name; the former replacement
        // false-PIN remains forbidden. Independent inverse targets are in
        // nitrile_mapped_composition.rs, not inferred by this forward check.
        let named = result.unwrap();
        assert_ne!(named.name, "4-thia-1-azahept-6-en-1-yne");
        assert_eq!(named.name, "[(prop-2-en-1-yl)sulfanyl]acetonitrile");
        let result = EnglishIupac2013GraphV2Engine.name_graph_v2(
            &ChemicalGraphV2::from_v1(&graph),
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        );
        assert_eq!(
            result.unwrap().name,
            "[(prop-2-en-1-yl)sulfanyl]acetonitrile"
        );
    }
}

#[test]
fn four_isolated_oxygen_units_keep_fixed_numbering_with_unsaturation() {
    use BondKind::*;
    // P-51.4.1/P-31.1.2.2.2: an extended independent relative of the printed
    // tetradec-13-ene example, with all four ether units and terminal C=C.
    let mut bonds = vec![Single; 15];
    bonds[14] = Double;
    let graph = chain(&[6, 8, 6, 6, 8, 6, 6, 8, 6, 6, 8, 6, 6, 6, 6, 6], &bonds);
    let named = structure_to_name(
        &graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named.name, "2,5,8,11-tetraoxahexadec-15-ene");
}
