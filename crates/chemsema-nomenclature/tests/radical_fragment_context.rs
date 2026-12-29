//! Independent literal graph construction; no tested parser generates targets.
use NameInterpretationContext as Context;
use chemsema_nomenclature::english::carbon_radical::{CarbonYlRole, plan_carbon_yl};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{graph::*, *};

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
fn atom(z: u8, h: u8, i: usize) -> AtomV1 {
    AtomV1 {
        id: format!("a{i}"),
        atomic_number: z,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: h,
    }
}
fn target(n: usize, site: usize, halo: &[(usize, u8)], attachment: bool) -> ChemicalGraphV1 {
    let atoms = (0..n)
        .map(|i| {
            atom(
                6,
                if n == 1 {
                    4
                } else if i == 0 || i + 1 == n {
                    3
                } else {
                    2
                },
                i,
            )
        })
        .collect::<Vec<_>>();
    let mut g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: vec![],
        components: vec![],
        stereo: vec![],
        assumptions: vec![],
    };
    for i in 1..n {
        g.bonds.push(BondV1 {
            id: format!("b{i}"),
            atoms: [format!("a{}", i - 1), format!("a{i}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    for &(i, z) in halo {
        g.atoms[i].implicit_hydrogens -= 1;
        let k = g.atoms.len();
        g.atoms.push(atom(z, u8::from(z==8), k));
        g.bonds.push(BondV1 {
            id: format!("h{k}"),
            atoms: [format!("a{i}"), format!("a{k}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    g.atoms[site].implicit_hydrogens -= 1;
    if !attachment {
        g.atoms[site].radical = RadicalState::Doublet;
    }
    g.components.push(ComponentV1 {
        id: "m".into(),
        atoms: g.atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    });
    if attachment {
        g.set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: format!("a{site}"),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .unwrap();
    }
    g.validate().unwrap();
    g
}
fn assert_target(name: &str, g: &ChemicalGraphV1, context: Context) {
    let original = g.clone();
    let p = name_to_structure_with_context(&input(name), context).unwrap();
    assert!(g.is_isomorphic_to(&p.graph).unwrap(), "{name} {context:?}");
    assert_eq!(p.canonical_name, name);
    let named = structure_to_name_with_context(g, &options(), context).unwrap();
    assert_eq!(named.name, name);
    validate_decision_trace(&named.decisions).unwrap();
    validate_decision_trace(&p.decisions).unwrap();
    assert!(named.decisions.iter().any(|d| d.source_section
        == if context == Context::Molecular {
            "P-71.6"
        } else {
            "P-29.2"
        }));
    let v2 = name_to_structure_v2_with_context(&input(name), context).unwrap();
    assert!(
        g.is_isomorphic_to(&v2.graph.clone().try_into_v1().unwrap())
            .unwrap()
    );
    assert_eq!(
        structure_v2_to_name(&v2.graph, &options()).unwrap().name,
        name
    );
    assert_eq!(*g, original);
}

#[test]
fn same_word_preserves_distinct_molecular_and_attachment_graphs() {
    let r = target(1, 0, &[], false);
    let s = target(1, 0, &[], true);
    assert!(!r.is_isomorphic_to(&s).unwrap());
    assert_target("methyl", &r, Context::Molecular);
    assert_target("methyl", &s, Context::Substituent);
    assert!(matches!(
        name_to_structure_with_context(&input("methyl"), Context::Unspecified),
        Err(NamingFailure::Ambiguous { .. })
    ));
    assert!(matches!(
        name_to_structure_v2_with_context(&input("methyl"), Context::Unspecified),
        Err(NamingFailure::Ambiguous { .. })
    ));
    assert!(structure_to_name_with_context(&r, &options(), Context::Substituent).is_err());
    assert!(structure_to_name_with_context(&s, &options(), Context::Molecular).is_err());
    let old = name_to_structure(&input("methyl")).unwrap();
    assert_eq!(old.graph.atoms[0].radical, RadicalState::Doublet);
    assert_eq!(old.graph.free_valence_topology().unwrap().sites.len(), 1);
    assert!(
        old.warnings
            .iter()
            .any(|w| w.contains("Legacy interpretation"))
    );
    assert!(structure_to_name_with_context(&old.graph, &options(), Context::Molecular).is_err());
}

#[test]
fn mapped_yl_operation_composes_site_numbering_and_halo_prefixes() {
    for (name, n, site, halo) in [
        ("ethyl", 2, 0, vec![]),
        ("propyl", 3, 0, vec![]),
        ("propan-2-yl", 3, 1, vec![]),
        ("butan-2-yl", 4, 2, vec![]),
        ("chloromethyl", 1, 0, vec![(0, 17)]),
        (
            "pentafluoroethyl",
            2,
            0,
            vec![(0, 9), (0, 9), (1, 9), (1, 9), (1, 9)],
        ),
        ("2-chloroethyl", 2, 0, vec![(1, 17)]),
        ("3-chloropropyl", 3, 0, vec![(2, 17)]),
        ("1-bromopropan-2-yl", 3, 1, vec![(2, 35)]),
        ("4-chloropentan-2-yl", 5, 1, vec![(3, 17)]),
        ("1-bromo-3-fluoropropan-2-yl", 3, 1, vec![(0, 35), (2, 9)]),
    ] {
        for attachment in [false, true] {
            let g = target(n, site, &halo, attachment);
            assert_target(
                name,
                &g,
                if attachment {
                    Context::Substituent
                } else {
                    Context::Molecular
                },
            );
            let p = plan_carbon_yl(&g, false).unwrap().unwrap();
            assert_eq!(p.site(), format!("a{site}"));
            assert_eq!(p.graph(), &g);
            assert_eq!(
                p.role(),
                if attachment {
                    CarbonYlRole::Substituent
                } else {
                    CarbonYlRole::Molecular
                }
            );
            assert!(p.parent().numbering().iter().any(|a| a.atom == p.site()));
        }
    }
}

fn permutations(v: &mut [usize], i: usize, f: &mut impl FnMut(&[usize])) {
    if i == v.len() {
        f(v);
        return;
    }
    for j in i..v.len() {
        v.swap(i, j);
        permutations(v, i + 1, f);
        v.swap(i, j);
    }
}
#[test]
fn arbitrary_storage_permutations_preserve_actual_sites_and_name() {
    for attachment in [false, true] {
        let g = target(5, 1, &[(3, 17)], attachment);
        let ids = g.atoms.iter().map(|a| a.id.clone()).collect::<Vec<_>>();
        let mut order = (0..ids.len()).collect::<Vec<_>>();
        let mut count = 0;
        permutations(&mut order, 0, &mut |order| {
            let mut p = g.clone();
            p.atoms = order.iter().map(|&i| g.atoms[i].clone()).collect();
            p.bonds.reverse();
            let mapping = ids
                .iter()
                .enumerate()
                .map(|(i, id)| (id.clone(), format!("renamed{}", ids.len() - i)))
                .collect::<std::collections::BTreeMap<_, _>>();
            let mut free = p.free_valence_topology().unwrap();
            for s in &mut free.sites {
                s.atom = mapping[&s.atom].clone();
            }
            p.set_free_valence_topology(FreeValenceTopologyV1 { sites: vec![] })
                .unwrap();
            for a in &mut p.atoms {
                a.id = mapping[&a.id].clone();
            }
            for b in &mut p.bonds {
                b.atoms = [mapping[&b.atoms[1]].clone(), mapping[&b.atoms[0]].clone()];
            }
            p.components[0].atoms.reverse();
            for a in &mut p.components[0].atoms {
                *a = mapping[a].clone();
            }
            p.set_free_valence_topology(free).unwrap();
            assert_eq!(
                structure_to_name(&p, &options()).unwrap().name,
                "4-chloropentan-2-yl"
            );
            assert!(p.is_isomorphic_to(&g).unwrap());
            count += 1;
        });
        assert_eq!(count, 720);
    }
}

#[test]
fn lexical_parent_and_unlocated_suffix_do_not_guess_a_site_or_shorten_graph() {
    for context in [Context::Molecular, Context::Substituent] {
        assert!(matches!(
            name_to_structure_with_context(&input("chloroethyl"), context),
            Err(NamingFailure::Unsupported { .. })
        ));
    }
    assert!(matches!(
        name_to_structure(&input("chloroethylium")),
        Err(NamingFailure::Unsupported { .. })
    ));
    assert!(name_to_structure_with_context(&input("chloroethane"), Context::Molecular).is_ok());
    assert!(matches!(
        name_to_structure_with_context(&input("propanyl"), Context::Molecular),
        Err(NamingFailure::Ambiguous { .. })
    ));
    for (name, n, loc) in [("undecyl", 11, 0), ("tetradecyl", 14, 0), ("icosyl", 20, 0)] {
        assert_target(name, &target(n, loc, &[], false), Context::Molecular);
    }
    // P-12.1/P-71.2.1.1: the general input can express a structure without
    // satisfying a request that the input itself be the preferred spelling.
    assert!(matches!(
        name_to_structure_with_context(&input("propan-1-yl"), Context::Molecular),
        Err(NamingFailure::Unsupported { .. })
    ));
    let general = NameInput {
        kind: None,
        ..input("propan-1-yl")
    };
    let p = name_to_structure_with_context(&general, Context::Molecular).unwrap();
    assert!(p.graph.is_isomorphic_to(&target(3, 0, &[], false)).unwrap());
    assert_eq!(p.canonical_name, "propyl");
    assert!(!p.warnings.is_empty());
    let direct = chemsema_nomenclature::english::carbon_radical::parse_carbon_yl_structure(
        "propan-1-yl",
        Context::Molecular,
    )
    .unwrap()
    .unwrap();
    assert!(
        direct
            .graph
            .is_isomorphic_to(&target(3, 0, &[], false))
            .unwrap()
    );
    assert_eq!(direct.site_locant, 1);
    assert_eq!(direct.parent_ast.carbons, 3);
    let analysis = chemsema_nomenclature::english::carbon_radical::analyze_carbon_yl_name(
        "propan-1-yl",
        Context::Molecular,
    )
    .unwrap()
    .unwrap();
    assert_eq!(analysis.input_is_preferred, Some(false));
    assert_eq!(analysis.preferred.unwrap().name, "propyl");
    assert!(name_to_structure_with_context(&input("propan-4-yl"), Context::Molecular).is_err());
    // P-70.3/P-71.2.2: a bare multivalent name must not invent spin.
    assert!(matches!(
        name_to_structure_with_context(&input("methylidene"), Context::Molecular),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn actual_combined_roles_are_not_erased_and_neutral_names_keep_their_role() {
    let mut combined = target(3, 1, &[], false);
    combined.atoms[0].implicit_hydrogens -= 1;
    combined
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "a0".into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .unwrap();
    let before = combined.clone();
    assert!(structure_to_name_with_context(&combined, &options(), Context::Molecular).is_err());
    assert_eq!(combined, before);
    assert!(name_to_structure_with_context(&input("ethanol"), Context::Molecular).is_ok());
    assert!(name_to_structure_with_context(&input("ethanol"), Context::Unspecified).is_ok());
    assert!(name_to_structure_with_context(&input("ethanol"), Context::Substituent).is_err());
}

#[test]
fn hydroxy_and_halo_yl_roles_preserve_the_actual_site() {
    for (name,n,site,groups) in [
        ("hydroxymethyl",1,0,vec![(0,8)]),
        ("2-hydroxyethyl",2,0,vec![(1,8)]),
        ("1-hydroxyethyl",2,0,vec![(0,8)]),
        ("3-hydroxypropyl",3,0,vec![(2,8)]),
        ("2,3-dihydroxypropyl",3,0,vec![(1,8),(2,8)]),
        ("3-chloro-2-hydroxypropyl",3,0,vec![(1,8),(2,17)]),
        ("1-chloro-3-hydroxypropan-2-yl",3,1,vec![(0,8),(2,17)]),
        ("1,1,2,2-tetrafluoro-2-hydroxyethyl",2,0,vec![(0,9),(0,9),(1,9),(1,9),(1,8)]),
    ] {
        for context in [Context::Molecular,Context::Substituent] {
            let mut g=target(n,site,&groups,context==Context::Substituent);
            g.atoms.rotate_left(1);
            g.bonds.reverse();
            assert_target(name,&g,context);
            let p=plan_carbon_yl(&g,false).unwrap().unwrap();
            assert_eq!(p.site(),format!("a{site}"));
            assert_eq!(p.parent().groups().iter().filter(|g|g.role==english::plan::GroupRole::HydroxyPrefix).count(),groups.iter().filter(|(_,z)|*z==8).count());
        }
        assert!(matches!(name_to_structure_with_context(&input(name),Context::Unspecified),Err(NamingFailure::Ambiguous{..})));
    }
}
