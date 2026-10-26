//! Literal connectivity and valence targets, independent of name interpretation.
use chemsema_nomenclature::english::{
    organic_parser::{OrganicPrincipalGroupAtoms, parse_organic_name},
    plan::{GroupRole, ParentFamily, plan_organic_graph},
};
use chemsema_nomenclature::{graph::*, *};

fn target(
    n: usize,
    amino: &[usize],
    halo: &[(usize, u8)],
    ring: bool,
    kekule: bool,
    acid: bool,
) -> ChemicalGraphV1 {
    let mut elements = vec![6; n];
    let mut edges = (1..n)
        .map(|i| {
            (
                i - 1,
                i,
                if ring {
                    if kekule {
                        if i % 2 == 1 {
                            BondKind::Double
                        } else {
                            BondKind::Single
                        }
                    } else {
                        BondKind::Aromatic
                    }
                } else {
                    BondKind::Single
                },
            )
        })
        .collect::<Vec<_>>();
    if ring {
        edges.push((
            n - 1,
            0,
            if kekule {
                BondKind::Single
            } else {
                BondKind::Aromatic
            },
        ));
    }
    for &position in amino {
        edges.push((position - 1, elements.len(), BondKind::Single));
        elements.push(7);
    }
    for &(position, z) in halo {
        edges.push((position - 1, elements.len(), BondKind::Single));
        elements.push(z);
    }
    if acid {
        for order in [BondKind::Double, BondKind::Single] {
            edges.push((0, elements.len(), order));
            elements.push(8);
        }
    }
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let used = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => unreachable!(),
                })
                .sum::<u8>();
            let total = match z {
                6 => 8,
                7 => 6,
                8 => 4,
                _ => 2,
            };
            assert!(used <= total && (total - used) % 2 == 0);
            AtomV1 {
                id: format!("atom-{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: 0,
                implicit_hydrogens: (total - used) / 2,
                radical: RadicalState::None,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "real-molecule".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, kind))| BondV1 {
                id: format!("bond-{i}"),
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
fn input(name: &str) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    }
}
fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}
fn permute(g: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut g = g.clone();
    let map = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.clone(), format!("id-{}", (i * 37 + seed * 17) % 997)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut g.atoms {
        a.id = map[&a.id].clone();
    }
    for b in &mut g.bonds {
        b.atoms = [map[&b.atoms[0]].clone(), map[&b.atoms[1]].clone()];
    }
    for c in &mut g.components {
        c.atoms = c.atoms.iter().rev().map(|a| map[a].clone()).collect();
    }
    let count = g.atoms.len();
    g.atoms.sort_by_key(|a| a.id.clone());
    g.atoms.rotate_left(seed % count);
    g.bonds.reverse();
    g
}
fn verify(g: &ChemicalGraphV1, parsed_target: &ChemicalGraphV1, name: &str) {
    g.validate().unwrap();
    let parsed = name_to_structure(&input(name)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(
        parsed.graph.is_isomorphic_to(parsed_target).unwrap(),
        "independent graph {name}"
    );
    let v2 = ChemicalGraphV2::from_v1(g);
    assert_eq!(structure_v2_to_name(&v2, &options()).unwrap().name, name);
    for seed in 0..12 {
        let general_use = NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        };
        assert_eq!(
            structure_to_name(&permute(g, seed), &general_use)
                .unwrap()
                .name,
            name
        );
        assert_eq!(
            structure_to_name(&permute(g, seed), &options())
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .name,
            name
        );
    }
}
#[test]
fn all_primary_amino_occurrences_are_suffixes_on_the_real_chain() {
    for (n, sites, halo, name) in [
        (2, vec![1, 2], vec![], "ethane-1,2-diamine"),
        (3, vec![1, 3], vec![(2, 17)], "2-chloropropane-1,3-diamine"),
        (1, vec![1, 1], vec![], "methane-1,1-diamine"),
        (
            1,
            vec![1, 1],
            vec![(1, 17), (1, 17)],
            "1,1-dichloromethane-1,1-diamine",
        ),
        (4, vec![1, 2, 3, 4], vec![], "butane-1,2,3,4-tetramine"),
    ] {
        let g = target(n, &sites, &halo, false, false, false);
        verify(&g, &g, name);
    }
}
#[test]
fn unanchored_benzene_polyamine_uses_all_real_cycle_numberings() {
    for (sites, halo, name) in [
        (vec![1, 2], vec![], "benzene-1,2-diamine"),
        (vec![1, 3], vec![], "benzene-1,3-diamine"),
        (vec![1, 4], vec![], "benzene-1,4-diamine"),
        (vec![1, 4], vec![(2, 17)], "2-chlorobenzene-1,4-diamine"),
        (
            vec![1, 2],
            vec![(3, 17), (4, 17), (5, 17), (6, 17)],
            "3,4,5,6-tetrachlorobenzene-1,2-diamine",
        ),
        (
            vec![1, 2, 4],
            vec![(3, 35)],
            "3-bromobenzene-1,2,4-triamine",
        ),
    ] {
        let parsed_target = target(6, &sites, &halo, true, false, false);
        for kekule in [false, true] {
            // The parser emits aromatic bonds. Exact graph isomorphism retains
            // bond kinds; independently build both target representations.
            verify(
                &target(6, &sites, &halo, true, kekule, false),
                &parsed_target,
                name,
            );
        }
    }
}

#[test]
fn complete_carbon_halogenation_does_not_remove_polyamine_n_locants() {
    for (name, g) in [
        (
            "dichloromethane-1,1-diamine",
            target(1, &[1, 1], &[(1, 17), (1, 17)], false, false, false),
        ),
        (
            "tetrachlorobenzene-1,2-diamine",
            target(
                6,
                &[1, 2],
                &[(3, 17), (4, 17), (5, 17), (6, 17)],
                true,
                false,
                false,
            ),
        ),
    ] {
        let mut n_cl = g.clone();
        let nitrogen = n_cl
            .atoms
            .iter()
            .position(|a| a.atomic_number == 7)
            .unwrap();
        let n_id = n_cl.atoms[nitrogen].id.clone();
        let cl = n_cl
            .atoms
            .iter()
            .find(|a| a.atomic_number == 17)
            .unwrap()
            .id
            .clone();
        let b = n_cl
            .bonds
            .iter_mut()
            .find(|b| b.atoms.contains(&cl))
            .unwrap();
        let i = usize::from(b.atoms[0] == cl);
        let c = b.atoms[i].clone();
        b.atoms[i] = n_id;
        n_cl.atoms[nitrogen].implicit_hydrogens -= 1;
        n_cl.atoms
            .iter_mut()
            .find(|a| a.id == c)
            .unwrap()
            .implicit_hydrogens += 1;
        n_cl.validate().unwrap();
        assert!(!g.is_isomorphic_to(&n_cl).unwrap());
        assert_eq!(
            g.atoms
                .iter()
                .map(|a| a.implicit_hydrogens as usize)
                .sum::<usize>(),
            n_cl.atoms
                .iter()
                .map(|a| a.implicit_hydrogens as usize)
                .sum::<usize>()
        );
        assert!(matches!(
            parse_organic_name(name),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(name_to_structure(&input(name)).is_err());
    }
}
#[test]
fn suffix_site_maps_keep_every_nitrogen_and_do_not_override_senior_acid() {
    let g = target(4, &[1, 2, 3, 4], &[], false, false, false);
    let plan = plan_organic_graph(&g).unwrap().unwrap().structure.unwrap();
    assert_eq!(plan.graph(), &g);
    assert_eq!(
        plan.groups()
            .iter()
            .filter(|g| g.role == GroupRole::PrincipalAmine)
            .count(),
        4
    );
    assert!(
        plan.groups()
            .iter()
            .all(|g| g.role != GroupRole::AminoPrefix)
    );
    let parsed = parse_organic_name("butane-1,2,3,4-tetramine")
        .unwrap()
        .unwrap();
    let Some(OrganicPrincipalGroupAtoms::Polyamine { sites }) = parsed.principal_group else {
        panic!("missing complete suffix map")
    };
    assert_eq!(sites.len(), 4);
    assert_eq!(
        sites
            .iter()
            .map(|(_, n)| n)
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        4
    );
    let benzene = target(6, &[1, 4], &[], true, false, false);
    assert_eq!(
        plan_organic_graph(&benzene)
            .unwrap()
            .unwrap()
            .structure
            .unwrap()
            .parent_family(),
        ParentFamily::BenzeneParent
    );
    let acid = target(4, &[2, 3], &[], false, false, true);
    verify(&acid, &acid, "2,3-diaminobutanoic acid");
}
#[test]
fn inverse_rejects_impossible_count_and_valence_but_keeps_inferior_numbering_graph() {
    for bad in [
        "ethane-1-diamine",
        "ethane-0,2-diamine",
        "benzene-1,1-diamine",
        "methane-1,1,1,1,1-pentamine",
    ] {
        assert!(parse_organic_name(bad).is_err(), "{bad}");
    }
    // P-12.4/P-14.4: nonminimal written sites still determine a real
    // graph; neither a General request nor canonical PIN may qualify them.
    let name="benzene-1,5-diamine";
    let independent=target(6,&[1,5],&[],true,false,false);
    let parsed=parse_organic_name(name).unwrap().unwrap();
    assert!(parsed.graph.is_isomorphic_to(&independent).unwrap());
    let a=analyze_name(&input(name),&Default::default()).unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&independent).unwrap());
    assert_eq!(a.supplied.designation,None);assert!(a.input_requirement.is_err());
    for kind in [NameKind::Preferred,NameKind::Systematic] {
        assert!(name_to_structure(&NameInput {kind:Some(kind),..input(name)}).is_err());
    }
}
