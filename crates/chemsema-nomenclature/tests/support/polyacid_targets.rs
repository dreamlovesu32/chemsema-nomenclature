use chemsema_nomenclature::graph::*;
// Independent literal acid sites; hydrocarbon numbering here is test input,
// not an invocation of any naming/parent-selection/structure parser.
pub fn target(n: usize, sites: &[usize], external: bool, extra: &[(usize, u8)]) -> ChemicalGraphV1 {
    let mut elements = vec![6; n];
    let mut edges = Vec::new();
    for i in 1..n {
        edges.push((i - 1, i, BondKind::Single));
    }
    let mut oh = Vec::new();
    for &loc in sites {
        let c = if external {
            let c = elements.len();
            elements.push(6);
            edges.push((loc - 1, c, BondKind::Single));
            c
        } else {
            loc - 1
        };
        let o = elements.len();
        elements.extend([8, 8]);
        edges.push((c, o, BondKind::Double));
        edges.push((c, o + 1, BondKind::Single));
        oh.push(o + 1);
    }
    for &(loc, z) in extra {
        edges.push((loc - 1, elements.len(), BondKind::Single));
        elements.push(z);
    }
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let used: u8 = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| if *k == BondKind::Double { 2 } else { 1 })
                .sum();
            let val = match z {
                6 => 4,
                8 => 2,
                7 => 3,
                _ => 1,
            };
            assert!(used <= val);
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: 0,
                implicit_hydrogens: val - used,
                radical: RadicalState::None,
            }
        })
        .collect::<Vec<_>>();
    let g = ChemicalGraphV1 {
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
                id: format!("b{i}"),
                atoms: [format!("a{a}"), format!("a{b}")],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    };
    g.validate().unwrap();
    g
}
