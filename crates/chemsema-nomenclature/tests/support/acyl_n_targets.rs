//! Literal test-only atoms/H/charge/spin; independent of all naming parsers.
use chemsema_nomenclature::graph::*;

pub fn target(carbons: usize, ring: bool, extra: &[(usize, u8)]) -> ChemicalGraphV1 {
    let n = if ring { 7 } else { carbons };
    let mut elements = vec![6; n];
    elements.extend([8, 7]);
    let mut bonds = Vec::new();
    if ring {
        bonds.push((0, 1, BondKind::Single));
        for i in 1..7 {
            bonds.push((i, if i == 6 { 1 } else { i + 1 }, BondKind::Aromatic));
        }
    } else {
        for i in 1..n {
            bonds.push((i - 1, i, BondKind::Single));
        }
    }
    bonds.push((0, n, BondKind::Double));
    bonds.push((0, n + 1, BondKind::Single));
    for &(parent, z) in extra {
        bonds.push((parent, elements.len(), BondKind::Single));
        elements.push(z);
    }
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let used: u8 = bonds
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => panic!(),
                })
                .sum();
            let (q, h, r) = if i == n + 1 {
                (-1, 0, RadicalState::Doublet)
            } else {
                let cap = match z {
                    6 => 8,
                    7 => 6,
                    8 => 4,
                    _ => 2,
                };
                assert!(used <= cap && (cap - used) % 2 == 0);
                (0, (cap - used) / 2, RadicalState::None)
            };
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: q,
                implicit_hydrogens: h,
                radical: r,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "m".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: bonds
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("b{i}"),
                atoms: [format!("a{a}"), format!("a{b}")],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}
