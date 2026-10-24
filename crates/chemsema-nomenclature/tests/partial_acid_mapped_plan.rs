//! Actual atom/edge/charge/H inventories, never built by a nomenclature parser.
use chemsema_nomenclature::english::ionic_plan::{parse_ionic_name, plan_ionic_graph};
use chemsema_nomenclature::english::plan::{GroupRole, plan_organic_graph};
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn make(
    elements: Vec<u8>,
    edges: Vec<(usize, usize, BondKind)>,
    negative: usize,
    z: u8,
    q: i16,
    count: u32,
) -> ChemicalGraphV1 {
    let mut atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &element)| {
            let degree = edges
                .iter()
                .filter(|&&(a, b, _)| a == i || b == i)
                .map(|&(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => panic!("independent target scope"),
                })
                .sum::<u8>();
            let valence = match element {
                6 => 8,
                7 => 6,
                8 => 4,
                _ => 2,
            };
            let h = if i == negative {
                0
            } else {
                assert!(degree <= valence);
                (valence - degree) / 2
            };
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: element,
                isotope: None,
                formal_charge: if i == negative { -1 } else { 0 },
                radical: RadicalState::None,
                implicit_hydrogens: h,
            }
        })
        .collect::<Vec<_>>();
    let organic = atoms.iter().map(|a| a.id.clone()).collect();
    atoms.push(AtomV1 {
        id: "actual-cation".into(),
        atomic_number: z,
        isotope: None,
        formal_charge: q,
        radical: RadicalState::None,
        implicit_hydrogens: if z == 7 { 4 } else { 0 },
    });
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, kind))| BondV1 {
                id: format!("b{i}"),
                atoms: [format!("a{a}"), format!("a{b}")],
                kind,
                dative_direction: None,
            })
            .collect(),
        components: vec![
            ComponentV1 {
                id: "organic".into(),
                atoms: organic,
                count,
            },
            ComponentV1 {
                id: "counterion".into(),
                atoms: vec!["actual-cation".into()],
                count: 1,
            },
        ],
        stereo: vec![],
        assumptions: vec![],
    }
}
fn chain(
    n: usize,
    carboxy: &[usize],
    other: &[(usize, u8)],
    z: u8,
    q: i16,
    count: u32,
) -> ChemicalGraphV1 {
    let s = BondKind::Single;
    let d = BondKind::Double;
    let mut elements = vec![6; n];
    let mut edges = (1..n).map(|i| (i - 1, i, s)).collect::<Vec<_>>();
    let oxo = elements.len();
    elements.push(8);
    edges.push((0, oxo, d));
    let negative = elements.len();
    elements.push(8);
    edges.push((0, negative, s));
    for &position in carboxy {
        let carbon = elements.len();
        elements.push(6);
        edges.push((position, carbon, s));
        let oxygen = elements.len();
        elements.push(8);
        edges.push((carbon, oxygen, d));
        let hydroxy = elements.len();
        elements.push(8);
        edges.push((carbon, hydroxy, s));
    }
    for &(position, element) in other {
        edges.push((position, elements.len(), s));
        elements.push(element);
    }
    make(elements, edges, negative, z, q, count)
}
fn benzoate(free: usize, halo: Option<usize>) -> ChemicalGraphV1 {
    let s = BondKind::Single;
    let d = BondKind::Double;
    let mut elements = vec![6; 6];
    let mut edges = (0..6)
        .map(|i| (i, (i + 1) % 6, BondKind::Aromatic))
        .collect::<Vec<_>>();
    elements.extend([6, 8, 8]);
    edges.extend([(0, 6, s), (6, 7, d), (6, 8, s)]);
    elements.extend([6, 8, 8]);
    edges.extend([(free, 9, s), (9, 10, d), (9, 11, s)]);
    if let Some(position) = halo {
        elements.push(17);
        edges.push((position, 12, s));
    }
    make(elements, edges, 8, 11, 1, 1)
}
fn cases() -> Vec<(&'static str, ChemicalGraphV1)> {
    vec![
        (
            "potassium 3-carboxypropanoate",
            chain(3, &[2], &[], 19, 1, 1),
        ),
        ("ammonium 3-carboxypropanoate", chain(3, &[2], &[], 7, 1, 1)),
        (
            "potassium 6-carboxyhexanoate",
            chain(6, &[5], &[], 19, 1, 1),
        ),
        (
            "antimony tris(3-carboxypropanoate)",
            chain(3, &[2], &[], 51, 3, 3),
        ),
        (
            "calcium bis(3-carboxypropanoate)",
            chain(3, &[2], &[], 20, 2, 2),
        ),
        (
            "sodium 3-carboxy-2-hydroxypropanoate",
            chain(3, &[2], &[(1, 8)], 11, 1, 1),
        ),
        (
            "potassium 2-amino-3-carboxypropanoate",
            chain(3, &[2], &[(1, 7)], 19, 1, 1),
        ),
        (
            "sodium 3-carboxy-2-chloropropanoate",
            chain(3, &[2], &[(1, 17)], 11, 1, 1),
        ),
        ("sodium carboxyacetate", chain(2, &[1], &[], 11, 1, 1)),
        (
            "potassium 3,3-dicarboxypropanoate",
            chain(3, &[2, 2], &[], 19, 1, 1),
        ),
        ("sodium 2-carboxybenzoate", benzoate(1, None)),
        ("sodium 4-carboxy-3-chlorobenzoate", benzoate(3, Some(2))),
    ]
}
#[test]
fn free_acids_and_represented_anion_sites_compose_through_one_plan() {
    let rows = cases();
    if let Ok(path) = std::env::var("CHEMSEMA_PARTIAL_ACID_TARGET_EXPORT") {
        std::fs::write(
            path,
            serde_json::to_vec_pretty(
                &rows
                    .iter()
                    .map(|(name, graph)| serde_json::json!({"name":name,"graph":graph}))
                    .collect::<Vec<_>>(),
            )
            .unwrap(),
        )
        .unwrap();
    }
    for (name, g) in rows {
        let plan = plan_ionic_graph(&g).unwrap().unwrap();
        assert_eq!(plan.graph(), &g);
        assert!(
            plan.functional_roles()
                .iter()
                .any(|f| f.role == GroupRole::CarboxyPrefix)
        );
        for group in plan
            .functional_roles()
            .iter()
            .filter(|f| f.role == GroupRole::CarboxyPrefix)
        {
            if let chemsema_nomenclature::chemistry::FunctionalOccurrence::Carboxyl {
                carbon,
                oxo,
                hydroxy,
            } = &group.occurrence
            {
                for id in [carbon, oxo, hydroxy] {
                    assert!(g.atoms.iter().any(|a| &a.id == id && a.formal_charge == 0));
                }
            } else {
                panic!("free acid must retain its chemical group");
            }
        }
        let named = structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|d| d.source_section == "P-65.6.2.3.1")
        );
        let parsed = parse_ionic_name(name).unwrap().unwrap();
        assert!(g.is_isomorphic_to(&parsed.graph).unwrap(), "direct {name}");
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(g.is_isomorphic_to(&public.graph).unwrap(), "public {name}");
    }
}
#[test]
fn charged_suffix_mapping_and_ring_numbering_ignore_storage_and_identifiers() {
    for (name, original) in cases() {
        for shift in 0..original.atoms.len() {
            let mut g = original.clone();
            let ids = g
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("reindexed-{}", g.atoms.len() - i)))
                .collect::<std::collections::BTreeMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
                b.atoms = [ids[&b.atoms[1]].clone(), ids[&b.atoms[0]].clone()];
            }
            for c in &mut g.components {
                for id in &mut c.atoms {
                    *id = ids[id].clone();
                }
                c.atoms.reverse();
            }
            g.atoms.rotate_left(shift);
            g.atoms.swap(0, shift);
            g.bonds.reverse();
            g.components.reverse();
            assert_eq!(
                structure_to_name(
                    &g,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred
                    }
                )
                .unwrap()
                .name,
                name
            );
        }
    }
}
#[test]
fn neutral_polyacid_support_preserves_partial_ionic_reference_boundaries() {
    let salt = chain(3, &[2], &[], 19, 1, 1);
    let mut neutral = salt.clone();
    neutral.atoms.retain(|a| a.id != "actual-cation");
    neutral.components.retain(|c| c.id == "organic");
    let site = neutral
        .atoms
        .iter_mut()
        .find(|a| a.formal_charge == -1)
        .unwrap();
    site.formal_charge = 0;
    site.implicit_hydrogens = 1;
    // P-65.1.2.1: this actual neutral four-carbon diacid now has both
    // principal groups represented; the charged reference stays independent.
    let neutral_plan = plan_organic_graph(&neutral)
        .unwrap()
        .unwrap()
        .structure
        .unwrap();
    assert_eq!(neutral_plan.graph(), &neutral);
    assert_eq!(
        neutral_plan
            .groups()
            .iter()
            .filter(|g| g.role == GroupRole::PrincipalAcid)
            .count(),
        2
    );
    assert_eq!(neutral_plan.render().unwrap().name, "butanedioic acid");
    assert!(plan_ionic_graph(&salt).unwrap().is_some());
    let oxalate = chain(1, &[0], &[], 11, 1, 1);
    assert!(
        plan_ionic_graph(&oxalate).unwrap().is_none(),
        "substituted retained formic basis is not an ordinary PIN"
    );
}

#[test]
fn hydrogen_and_retained_diacid_forms_are_interpreted_independently_of_pin_selection() {
    use chemsema_nomenclature::english::general::NameDesignation;
    use chemsema_nomenclature::english::ionic_plan::analyze_ionic_name;
    for (general, kind, n, z, q, count, preferred) in [
        (
            "potassium hydrogen heptanedioate",
            NameKind::Systematic,
            6,
            19,
            1,
            1,
            "potassium 6-carboxyhexanoate",
        ),
        (
            "ammonium hydrogen butanedioate",
            NameKind::Systematic,
            3,
            7,
            1,
            1,
            "ammonium 3-carboxypropanoate",
        ),
        (
            "ammonium hydrogen succinate",
            NameKind::Retained,
            3,
            7,
            1,
            1,
            "ammonium 3-carboxypropanoate",
        ),
        (
            "sodium hydrogen malonate",
            NameKind::Retained,
            2,
            11,
            1,
            1,
            "sodium carboxyacetate",
        ),
        (
            "antimony tris(hydrogen butanedioate)",
            NameKind::Systematic,
            3,
            51,
            3,
            3,
            "antimony tris(3-carboxypropanoate)",
        ),
    ] {
        let g = chain(n, &[n - 1], &[], z, q, count);
        let analysis = analyze_ionic_name(general).unwrap().unwrap();
        assert!(
            g.is_isomorphic_to(&analysis.parsed.graph).unwrap(),
            "{general}"
        );
        assert_eq!(analysis.preferred.unwrap().name, preferred);
        assert_eq!(
            analysis.supplied_designation,
            Some(if kind == NameKind::Retained {
                NameDesignation::RetainedGeneral
            } else {
                NameDesignation::GeneralSystematic
            })
        );
        let parsed = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap();
        assert!(g.is_isomorphic_to(&parsed.graph).unwrap());
        let output = structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap();
        assert_eq!(output.name, general);
        assert_eq!(output.kind, kind);
        assert!(
            name_to_structure(&NameInput {
                name: general.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred)
            })
            .is_err()
        );
    }
    // These words do not determine one known proton site in this unmodified
    // terminal-diacid grammar. No arbitrary site may be fabricated.
    assert!(
        parse_ionic_name("sodium hydrogen 2-chlorobutanedioate")
            .unwrap()
            .is_none()
    );
    assert!(
        parse_ionic_name("sodium hydrogen chlorosuccinate")
            .unwrap()
            .is_none()
    );
}

fn expanded(g: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut result = g.clone();
    result.atoms.clear();
    result.bonds.clear();
    result.components.clear();
    assert!(g.stereo.is_empty());
    for c in &g.components {
        for copy in 0..c.count {
            let ids = c
                .atoms
                .iter()
                .map(|id| (id.clone(), format!("{}-{copy}-{id}", c.id)))
                .collect::<std::collections::BTreeMap<_, _>>();
            for a in g.atoms.iter().filter(|a| c.atoms.contains(&a.id)) {
                let mut a = a.clone();
                a.id = ids[&a.id].clone();
                result.atoms.push(a);
            }
            for b in g
                .bonds
                .iter()
                .filter(|b| b.atoms.iter().all(|id| c.atoms.contains(id)))
            {
                let mut b = b.clone();
                b.id = format!("{}-{copy}-{}", c.id, b.id);
                b.atoms = b.atoms.map(|id| ids[&id].clone());
                result.bonds.push(b);
            }
            result.components.push(ComponentV1 {
                id: format!("{}-{copy}", c.id),
                atoms: c.atoms.iter().map(|id| ids[id].clone()).collect(),
                count: 1,
            });
        }
    }
    result
}
#[test]
fn represented_partial_acid_stoichiometry_matches_explicit_components_without_ratio_reduction() {
    let compact = chain(3, &[2], &[], 51, 3, 3);
    let actual = expanded(&compact);
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        let name = structure_to_name(
            &compact,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        )
        .unwrap()
        .name;
        assert_eq!(
            structure_to_name(
                &actual,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind
                }
            )
            .unwrap()
            .name,
            name
        );
        let parsed = name_to_structure(&NameInput {
            name,
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap();
        assert!(actual.is_isomorphic_to(&expanded(&parsed.graph)).unwrap());
    }
    let mut unbalanced = chain(3, &[2], &[], 19, 1, 1);
    unbalanced.components[0].count = 2;
    assert!(plan_ionic_graph(&unbalanced).unwrap().is_none());
    assert!(
        structure_to_name(
            &unbalanced,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .is_err()
    );
}
