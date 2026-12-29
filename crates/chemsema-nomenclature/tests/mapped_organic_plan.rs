use chemsema_nomenclature::chemistry::{FunctionalOccurrence, functional_occurrences};
use chemsema_nomenclature::english::organic_parser::{analyze_organic_name, parse_organic_name};
use chemsema_nomenclature::english::plan::{
    GroupRole, ParentFamily, SubstituentStructure, plan_organic_graph,
};
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{NameInput, NamingFailure, name_to_structure};
use chemsema_nomenclature::{NameKind, NamingLanguage, NamingOptions, structure_to_name};

fn atom(i: usize, z: u8, h: u8) -> AtomV1 {
    AtomV1 {
        id: format!("a{i}"),
        atomic_number: z,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: h,
    }
}
fn graph(atoms: Vec<AtomV1>, edges: Vec<(usize, usize, BondKind)>) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, kind))| BondV1 {
                id: format!("b{i}"),
                atoms: [atoms[a].id.clone(), atoms[b].id.clone()],
                kind,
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
// Independent chemical construction; neither naming direction nor SMILES creates targets.
fn alcohol(n: usize, oh: usize, halos: &[(usize, u8)]) -> ChemicalGraphV1 {
    let mut atoms = (0..n)
        .map(|i| {
            atom(
                i,
                6,
                if n == 1 {
                    4
                } else if i == 0 || i == n - 1 {
                    3
                } else {
                    2
                },
            )
        })
        .collect::<Vec<_>>();
    let mut edges = (1..n)
        .map(|i| (i - 1, i, BondKind::Single))
        .collect::<Vec<_>>();
    atoms[oh].implicit_hydrogens -= 1;
    edges.push((oh, atoms.len(), BondKind::Single));
    atoms.push(atom(atoms.len(), 8, 1));
    for &(c, z) in halos {
        atoms[c].implicit_hydrogens -= 1;
        edges.push((c, atoms.len(), BondKind::Single));
        atoms.push(atom(atoms.len(), z, 0));
    }
    graph(atoms, edges)
}
fn hydride(n: usize, halos: &[(usize, u8)]) -> ChemicalGraphV1 {
    let mut atoms = (0..n)
        .map(|i| {
            atom(
                i,
                6,
                if n == 1 {
                    4
                } else if i == 0 || i == n - 1 {
                    3
                } else {
                    2
                },
            )
        })
        .collect::<Vec<_>>();
    let mut edges = (1..n)
        .map(|i| (i - 1, i, BondKind::Single))
        .collect::<Vec<_>>();
    for &(c, z) in halos {
        atoms[c].implicit_hydrogens -= 1;
        edges.push((c, atoms.len(), BondKind::Single));
        atoms.push(atom(atoms.len(), z, 0));
    }
    graph(atoms, edges)
}

fn hydroxy_acid() -> ChemicalGraphV1 {
    graph(
        vec![
            atom(0, 6, 3),
            atom(1, 6, 1),
            atom(2, 6, 0),
            atom(3, 8, 1),
            atom(4, 8, 0),
            atom(5, 8, 1),
        ],
        vec![
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (1, 3, BondKind::Single),
            (2, 4, BondKind::Double),
            (2, 5, BondKind::Single),
        ],
    )
}
fn benzoic(positions: &[(usize, u8)], ester: bool, aromatic: bool) -> ChemicalGraphV1 {
    let mut atoms = (0..6)
        .map(|i| {
            atom(
                i,
                6,
                u8::from(i != 0 && !positions.iter().any(|(p, _)| *p == i)),
            )
        })
        .collect::<Vec<_>>();
    let mut edges = (0..6)
        .map(|i| {
            (
                i,
                (i + 1) % 6,
                if aromatic {
                    BondKind::Aromatic
                } else if i % 2 == 0 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
            )
        })
        .collect::<Vec<_>>();
    atoms.extend([atom(6, 6, 0), atom(7, 8, 0), atom(8, 8, u8::from(!ester))]);
    edges.extend([
        (0, 6, BondKind::Single),
        (6, 7, BondKind::Double),
        (6, 8, BondKind::Single),
    ]);
    if ester {
        atoms.extend([atom(9, 6, 2), atom(10, 6, 3)]);
        edges.extend([(8, 9, BondKind::Single), (9, 10, BondKind::Single)]);
    }
    for &(p, z) in positions {
        edges.push((p, atoms.len(), BondKind::Single));
        atoms.push(atom(atoms.len(), z, 0));
    }
    graph(atoms, edges)
}
fn named(g: &ChemicalGraphV1) -> String {
    let result = structure_to_name(
        g,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    chemsema_nomenclature::rules::validate_decision_trace(&result.decisions).unwrap();
    result.name
}
fn permuted(g: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut out = g.clone();
    let ids = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.clone(), format!("renamed-{}", (i * 7 + seed) % 113)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut out.atoms {
        a.id = ids[&a.id].clone();
    }
    for b in &mut out.bonds {
        b.atoms = [ids[&b.atoms[0]].clone(), ids[&b.atoms[1]].clone()];
        b.atoms.reverse();
    }
    for c in &mut out.components {
        c.atoms = c.atoms.iter().map(|id| ids[id].clone()).collect();
        c.atoms.reverse();
    }
    let len = out.atoms.len();
    out.atoms.rotate_left(seed % len);
    for i in 0..len {
        out.atoms.swap(i, (i * 3 + seed) % len);
    }
    out.bonds.reverse();
    out
}

#[test]
fn composition_examples_use_one_mapped_authority() {
    for (g, expected) in [
        (alcohol(2, 0, &[]), "ethanol"),
        (alcohol(2, 0, &[(1, 17)]), "2-chloroethan-1-ol"),
        (hydroxy_acid(), "2-hydroxypropanoic acid"),
        (benzoic(&[(3, 17)], false, true), "4-chlorobenzoic acid"),
        (benzoic(&[(3, 17)], true, true), "ethyl 4-chlorobenzoate"),
    ] {
        assert_eq!(named(&g), expected);
        let p = plan_organic_graph(&g).unwrap().unwrap();
        assert_eq!(p.render().unwrap(), expected);
        let mapped = p.structure.as_ref().unwrap();
        for mapping in mapped.numbering() {
            assert!(g.atoms.iter().any(|a| a.id == mapping.atom));
        }
        for s in mapped.substituents() {
            assert!(
                g.bonds
                    .iter()
                    .any(|b| b.atoms.contains(&s.parent_atom)
                        && b.atoms.contains(&s.attachment_atom))
            );
        }
        for seed in 1..=12 {
            assert_eq!(named(&permuted(&g, seed)), expected);
        }
    }
}

#[test]
fn prefix_capabilities_compose_over_chain_lengths_elements_and_positions() {
    // P-63.1.2/P-14.4: OH suffix locants outrank halo prefixes; prefix citation
    // order is the final criterion only after complete prefix-locant sets tie.
    for (g, expected) in [
        (alcohol(1, 0, &[(0, 17)]), "chloromethanol"),
        (alcohol(2, 0, &[(1, 9)]), "2-fluoroethan-1-ol"),
        (alcohol(3, 0, &[(2, 35)]), "3-bromopropan-1-ol"),
        (alcohol(4, 0, &[(2, 53)]), "3-iodobutan-1-ol"),
        (
            alcohol(3, 1, &[(0, 17), (2, 35)]),
            "1-bromo-3-chloropropan-2-ol",
        ),
        (alcohol(3, 0, &[(2, 9), (2, 9)]), "3,3-difluoropropan-1-ol"),
        (
            alcohol(2, 0, &[(0, 9), (0, 9), (1, 9), (1, 9), (1, 9)]),
            "pentafluoroethanol",
        ),
    ] {
        assert_eq!(named(&g), expected);
        assert_eq!(named(&permuted(&g, 5)), expected);
    }
}

#[test]
fn acid_hydroxy_overlap_is_one_principal_group_with_separate_hydroxy_prefix() {
    let g = hydroxy_acid();
    let facts = functional_occurrences(&g).unwrap();
    assert_eq!(
        facts
            .iter()
            .filter(|f| matches!(f, FunctionalOccurrence::Hydroxy { .. }))
            .count(),
        2
    );
    let p = plan_organic_graph(&g).unwrap().unwrap().structure.unwrap();
    assert_eq!(
        p.groups()
            .iter()
            .filter(|g| g.role == GroupRole::PrincipalAcid)
            .count(),
        1
    );
    assert_eq!(
        p.groups()
            .iter()
            .filter(|g| g.role == GroupRole::HydroxyPrefix)
            .count(),
        1
    );
    assert!(p.graph().stereo.is_empty());
}

#[test]
fn benzoic_numbering_and_ester_roles_follow_original_bonds() {
    for aromatic in [true, false] {
        for (position, locant) in [(1, 2), (2, 3), (3, 4), (4, 3), (5, 2)] {
            for ester in [false, true] {
                let g = benzoic(&[(position, 17)], ester, aromatic);
                let expected = if ester {
                    format!("ethyl {locant}-chlorobenzoate")
                } else {
                    format!("{locant}-chlorobenzoic acid")
                };
                assert_eq!(named(&g), expected);
                assert_eq!(named(&permuted(&g, 7)), expected);
                let p = plan_organic_graph(&g).unwrap().unwrap().structure.unwrap();
                assert_eq!(p.parent_family(), ParentFamily::BenzoicParent);
                if ester {
                    let alkyl = p
                        .substituents()
                        .iter()
                        .find(|s| matches!(s.structure, SubstituentStructure::Hydrocarbyl { .. }))
                        .unwrap();
                    assert_eq!(alkyl.parent_atom, "a8");
                    assert_eq!(alkyl.attachment_atom, "a9");
                }
            }
        }
    }
    assert_eq!(
        named(&benzoic(&[(1, 17), (5, 35)], true, true)),
        "ethyl 2-bromo-6-chlorobenzoate"
    );
    let fully = benzoic(&[(1, 9), (2, 9), (3, 9), (4, 9), (5, 9)], false, true);
    assert_eq!(named(&fully), "pentafluorobenzoic acid");
    let parsed = parse_organic_name("pentafluorobenzoic acid")
        .unwrap()
        .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&fully).unwrap());
}

#[test]
fn recognized_bad_valence_is_not_a_silent_route_miss() {
    let mut bad = alcohol(2, 0, &[(1, 17)]);
    bad.atoms[0].implicit_hydrogens += 1;
    assert!(matches!(
        plan_organic_graph(&bad),
        Err(chemsema_nomenclature::NamingFailure::InvalidInput { .. })
    ));
    assert!(
        structure_to_name(
            &bad,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .is_err()
    );
    let mut isotope = alcohol(2, 0, &[]);
    isotope.atoms[0].isotope = Some(13);
    assert!(plan_organic_graph(&isotope).unwrap().is_none());
    let mut tagged = alcohol(2, 0, &[(1, 17)]);
    tagged.assumptions.push(GraphAssumptionV1 {
        code: "iupac-any-fixture".into(),
        detail: Some("nonchemical source note".into()),
    });
    assert_eq!(named(&tagged), "2-chloroethan-1-ol");
    tagged.assumptions[0].code = "iupac-p8-isotope-label".into();
    assert!(matches!(
        plan_organic_graph(&tagged),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn direct_inverse_grammar_matches_independent_structures_before_pin_analysis() {
    for (name, target) in [
        ("ethanol", alcohol(2, 0, &[])),
        ("2-chloroethan-1-ol", alcohol(2, 0, &[(1, 17)])),
        ("2-chloroethanol", alcohol(2, 0, &[(1, 17)])),
        ("2-hydroxypropanoic acid", hydroxy_acid()),
        ("4-chlorobenzoic acid", benzoic(&[(3, 17)], false, true)),
        ("ethyl 4-chlorobenzoate", benzoic(&[(3, 17)], true, true)),
        ("benzenecarboxylic acid", benzoic(&[], false, true)),
    ] {
        let parsed = parse_organic_name(name).unwrap().unwrap();
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap(), "{name}");
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: None,
        })
        .unwrap();
        assert!(public.graph.is_isomorphic_to(&target).unwrap(), "{name}");
        chemsema_nomenclature::rules::validate_decision_trace(&public.decisions).unwrap();
    }
}

#[test]
fn general_spelling_is_separate_from_explicit_preferred_request() {
    // Frozen P-14.3.3 p.67 expressly gives this general/PIN pair.
    let general = analyze_organic_name("2-chloroethanol").unwrap().unwrap();
    assert!(general.parsed.ast.general_form);
    assert_eq!(general.input_is_preferred, Some(false));
    assert_eq!(general.preferred.unwrap().name, "2-chloroethan-1-ol");
    assert_eq!(
        analyze_organic_name("2-chloroethan-1-ol")
            .unwrap()
            .unwrap()
            .input_is_preferred,
        Some(true)
    );
    let request = |name: &str, kind| NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    };
    assert!(matches!(
        name_to_structure(&request("2-chloroethanol", Some(NameKind::Preferred))),
        Err(NamingFailure::Unsupported { .. })
    ));
    let parsed =
        name_to_structure(&request("2-chloroethanol", Some(NameKind::Systematic))).unwrap();
    // P-12.4: an input qualification request no longer changes the separately
    // selected canonical spelling or transfers its PIN status to the input.
    assert_eq!(parsed.canonical_name, "2-chloroethan-1-ol");
    assert_eq!(parsed.kind, NameKind::Preferred);
    let analyzed = chemsema_nomenclature::analyze_name(
        &request("2-chloroethanol", Some(NameKind::Systematic)),
        &chemsema_nomenclature::NameAnalysisOptions::default(),
    )
    .unwrap();
    assert_eq!(analyzed.supplied.name, "2-chloroethanol");
    assert_eq!(
        analyzed.supplied.designation,
        Some(chemsema_nomenclature::english::general::NameDesignation::GeneralSystematic)
    );
    assert!(analyzed.input_requirement.is_ok());
    assert!(
        parsed
            .graph
            .is_isomorphic_to(&alcohol(2, 0, &[(1, 17)]))
            .unwrap()
    );
    // P-65.1.1.1 p.569: a systematic general name and a retained PIN express
    // the same independently constructed acid, with distinct input status.
    let acid = analyze_organic_name("benzenecarboxylic acid")
        .unwrap()
        .unwrap();
    assert!(acid.parsed.ast.general_form);
    assert_eq!(acid.preferred.unwrap().name, "benzoic acid");
    assert_eq!(acid.input_is_preferred, Some(false));
    // A canonical retained result must not transfer retained identity backwards
    // to the supplied systematic general spelling.
    assert!(matches!(
        name_to_structure(&request("ethanoic acid", Some(NameKind::Retained))),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn inverse_grammar_rejects_impossible_locants_and_valence_and_exposes_unmigrated_syntax() {
    for name in [
        "9-chloroethan-1-ol",
        "propan-0-ol",
        "1,1,1,1-tetrachloroethan-1-ol",
        "2-dichloroethan-1-ol",
        "5-chlorohexane",
    ] {
        assert!(
            matches!(
                parse_organic_name(name),
                Err(NamingFailure::InvalidInput { .. })
            ),
            "{name}"
        );
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: None
            })
            .is_err()
        );
    }
    // P-12.4, P-14.4. Reversing the ring about the acid site changes
    // the written number without changing the ortho structure.
    let name = "6-chlorobenzoic acid";
    let ortho = benzoic(&[(1, 17)], false, true);
    let parsed = parse_organic_name(name).unwrap().unwrap();
    assert!(parsed.graph.is_isomorphic_to(&ortho).unwrap());
    assert!(parsed.ast.unqualified_syntax);
    let mut input = NameInput {name:name.into(), language:NamingLanguage::English, kind:None};
    assert!(name_to_structure(&input).unwrap().graph.is_isomorphic_to(&ortho).unwrap());
    assert_eq!(named(&ortho), "2-chlorobenzoic acid");
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        input.kind=Some(kind);
        assert!(name_to_structure(&input).is_err());
        let a=chemsema_nomenclature::analyze_name(&input,&Default::default()).unwrap();
        assert!(a.input_requirement.is_err());
        assert_eq!(a.supplied.designation,None);
        assert!(a.parsed.graph.is_isomorphic_to(&ortho).unwrap());
    }
    // A recognized complex family is not fabricated by the simple grammar.
    assert!(
        parse_organic_name("2,2'-(naphthalene-2,3-diyl)diacetic acid")
            .unwrap()
            .is_none()
    );
    // P-63.1.2: polyol grammar now owns this structure. Its inferior
    // prefix direction remains a spelling qualification issue, not graph loss.
    let polyol=parse_organic_name("2-chloroethane-1,2-diol").unwrap().unwrap();
    let target=chemsema_nomenclature::smiles::parse_smiles("OCC(O)Cl").unwrap();
    assert!(polyol.graph.is_isomorphic_to(&target).unwrap());assert!(polyol.ast.unqualified_syntax);
    assert!(matches!(
        parse_organic_name("chloroethanol"),
        Err(NamingFailure::Unsupported { .. })
    ));
    let a = alcohol(3, 0, &[(1, 17)]);
    let b = alcohol(3, 0, &[(2, 17)]);
    assert!(!a.is_isomorphic_to(&b).unwrap());
}

#[test]
fn caller_criteria_do_not_gain_an_unrequested_spelling_tie_break() {
    use chemsema_nomenclature::english::preferred::{
        ParentSelectionTieBreakCriterion as C, ParentSelectionTieBreakProfile,
        select_parent_by_tie_breaks,
    };
    let profile = |name: &str| ParentSelectionTieBreakProfile {
        name: name.into(),
        skeletal_atoms: 6,
        multiple_bonds: 0,
        double_bonds: 0,
        free_valences: vec![],
        multiple_bond_locants: vec![],
        double_bond_locants: vec![],
        substituents: vec![],
    };
    let candidates = [profile("z-parent"), profile("a-parent")];
    assert!(select_parent_by_tie_breaks(&candidates, &[C::GreaterSkeletalAtoms]).is_err());
    assert_eq!(
        select_parent_by_tie_breaks(
            &candidates,
            &[C::GreaterSkeletalAtoms, C::EarlierAlphanumericalName]
        )
        .unwrap()
        .name,
        "a-parent"
    );
    let mapped = plan_organic_graph(&alcohol(3, 1, &[]))
        .unwrap()
        .unwrap()
        .structure
        .unwrap();
    assert!(matches!(
        mapped.selection(),
        chemsema_nomenclature::english::plan::SelectionState::SymmetryEquivalent { candidates: 2 }
    ));
}

#[test]
fn carbon_and_halo_parent_hydrides_share_mapped_numbering_and_direct_parsing() {
    // P-61.3.1 PDF pp.500-501 explicitly prints iodomethane and
    // 1,2-dibromoethane as substitutive PINs; replacement names cannot preempt them.
    for (target, expected) in [
        (hydride(1, &[]), "methane"),
        (hydride(1, &[(0, 53)]), "iodomethane"),
        (hydride(2, &[(0, 35), (1, 35)]), "1,2-dibromoethane"),
        (hydride(2, &[(1, 17)]), "chloroethane"),
        (hydride(3, &[(1, 9)]), "2-fluoropropane"),
        (hydride(4, &[(0, 17), (3, 35)]), "1-bromo-4-chlorobutane"),
        (hydride(14, &[]), "tetradecane"),
    ] {
        assert_eq!(named(&target), expected);
        assert_eq!(named(&permuted(&target, 4)), expected);
        let parsed = parse_organic_name(expected)
            .unwrap()
            .unwrap_or_else(|| panic!("parent token not recognized: {expected}"));
        assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(
            parsed.ast.principal
                == chemsema_nomenclature::english::organic_parser::OrganicPrincipalAst::Hydride
        );
        assert_eq!(
            name_to_structure(&NameInput {
                name: expected.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred)
            })
            .unwrap()
            .canonical_name,
            expected
        );
    }
    // The legacy parent table extends far beyond this migration. Route decline
    // must happen before expensive local perception, not after scanning every
    // carbon/edge pair in an inapplicable 9999-atom graph.
    assert!(plan_organic_graph(&hydride(9999, &[])).unwrap().is_none());
}
