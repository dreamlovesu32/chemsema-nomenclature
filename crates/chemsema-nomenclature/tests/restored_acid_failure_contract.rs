//! Independent real graphs: inability to name a restored parent is not invalid input.
use chemsema_nomenclature::{english::specialized::name_p67_1_2_amide_or_hydrazide, graph::*, *};

fn graph(rows: &[(u8, u8)], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let atoms = rows
        .iter()
        .enumerate()
        .map(|(i, (z, h))| AtomV1 {
            id: format!("x{i}"),
            atomic_number: *z,
            implicit_hydrogens: *h,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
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
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("e{i}"),
                atoms: [format!("x{a}"), format!("x{b}")],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}

fn pyridyl_sulfonamide() -> ChemicalGraphV1 {
    use BondKind::*;
    // C5 pyridine ring with adjacent N, an actual C-S(=O)2-NH2 attachment.
    // Formula C5H6N2O2S, all formal charges zero; no parser builds this target.
    graph(
        &[
            (6, 0),
            (7, 0),
            (6, 1),
            (6, 1),
            (6, 1),
            (6, 1),
            (16, 0),
            (8, 0),
            (8, 0),
            (7, 2),
        ],
        &[
            (0, 1, Aromatic),
            (1, 2, Aromatic),
            (2, 3, Aromatic),
            (3, 4, Aromatic),
            (4, 5, Aromatic),
            (5, 0, Aromatic),
            (0, 6, Single),
            (6, 7, Double),
            (6, 8, Double),
            (6, 9, Single),
        ],
    )
}

#[test]
fn unimplemented_restored_parent_is_not_an_invalid_molecule() {
    let g = pyridyl_sulfonamide();
    g.validate().unwrap();
    assert!(matches!(
        name_p67_1_2_amide_or_hydrazide(&g),
        Err(NamingFailure::Unsupported { .. })
    ));
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    assert!(matches!(
        structure_to_name(&g, &options),
        Err(NamingFailure::Unsupported { .. })
    ));
    let v2 = ChemicalGraphV2::from_v1(&g);
    assert!(matches!(
        EnglishIupac2013GraphV2Engine.name_graph_v2(&v2, &options),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn malformed_original_graph_still_reports_invalid_input() {
    let mut g = pyridyl_sulfonamide();
    g.bonds[0].atoms[0] = "missing".into();
    assert!(matches!(
        name_p67_1_2_amide_or_hydrazide(&g),
        Err(NamingFailure::InvalidInput { .. })
    ));
    assert!(matches!(
        structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        ),
        Err(NamingFailure::InvalidInput { .. })
    ));
}

#[test]
fn complete_phosphoric_amide_restoration_still_names_the_actual_graph() {
    use BondKind::*;
    // P-67.1.2.6.1: all three acid OH groups replaced by NH2.
    let g = graph(
        &[(15, 0), (8, 0), (7, 2), (7, 2), (7, 2)],
        &[
            (0, 1, Double),
            (0, 2, Single),
            (0, 3, Single),
            (0, 4, Single),
        ],
    );
    assert_eq!(
        name_p67_1_2_amide_or_hydrazide(&g).unwrap(),
        "phosphoric triamide"
    );
}
