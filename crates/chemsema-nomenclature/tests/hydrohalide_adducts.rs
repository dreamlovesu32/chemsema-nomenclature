//! Independent charge/H/connectivity targets for P-77.1.2/.3 source forms.
use chemsema_nomenclature::{graph::*, *};

fn target(n: usize, sites: &[usize], protonated: &[usize], halogen: u8) -> ChemicalGraphV1 {
    let size = if n == 0 { 6 } else { n };
    let mut elements = vec![6; size];
    let mut edges = (1..size)
        .map(|i| {
            (
                i - 1,
                i,
                if n == 0 {
                    BondKind::Aromatic
                } else {
                    BondKind::Single
                },
            )
        })
        .collect::<Vec<_>>();
    if n == 0 {
        edges.push((size - 1, 0, BondKind::Aromatic));
    }
    for &site in sites {
        edges.push((site - 1, elements.len(), BondKind::Single));
        elements.push(7);
    }
    let organic = elements.len();
    elements.push(halogen);
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let q = if i == organic {
                -1
            } else if i >= size && protonated.contains(&(i - size)) {
                1
            } else {
                0
            };
            let used = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| if *k == BondKind::Aromatic { 3 } else { 2 })
                .sum::<u8>();
            let cap = if z == 6 {
                8
            } else if z == 7 {
                6 + 2 * q as u8
            } else {
                0
            };
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: q,
                implicit_hydrogens: (cap - used) / 2,
                radical: RadicalState::None,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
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
        components: vec![
            ComponentV1 {
                id: "base-ion".into(),
                atoms: atoms[..organic].iter().map(|a| a.id.clone()).collect(),
                count: 1,
            },
            ComponentV1 {
                id: "halide".into(),
                atoms: vec![format!("a{organic}")],
                count: protonated.len() as u32,
            },
        ],
        atoms,
        stereo: vec![],
        assumptions: vec![],
    }
}
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    }
}
fn analysis_options() -> NameAnalysisOptions {
    NameAnalysisOptions {
        context: NameInterpretationContext::Molecular,
        output_request: Some(NameKind::Preferred),
    }
}

#[test]
fn general_hydrohalide_words_interpret_independent_actual_salts_before_pin_analysis() {
    for (name, n, sites, z, pin) in [
        (
            "methanamine hydrochloride",
            1,
            vec![1],
            17,
            "methanaminium chloride",
        ),
        (
            "ethanamine hydrobromide",
            2,
            vec![1],
            35,
            "ethanaminium bromide",
        ),
        ("aniline hydroiodide", 0, vec![1], 53, "anilinium iodide"),
        (
            "ethane-1,2-diamine monohydrochloride",
            2,
            vec![1, 2],
            17,
            "2-aminoethan-1-aminium chloride",
        ),
        (
            "propane-1,3-diamine monohydrofluoride",
            3,
            vec![1, 3],
            9,
            "3-aminopropan-1-aminium fluoride",
        ),
    ] {
        let g = target(n, &sites, &[0], z);
        g.validate().unwrap();
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &analysis_options(),
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        assert!(a.input_requirement.is_ok(), "{name}: {:?}", a.supplied);
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(
            name_to_structure(&input(name, Some(NameKind::Preferred))).is_err(),
            "{name}"
        );
        let v2 = name_to_structure_v2(&input(name, Some(NameKind::Systematic))).unwrap();
        assert!(
            v2.graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                .unwrap()
        );
    }
}

#[test]
fn dihydrohalide_preserves_both_actual_positive_n_sites_and_counterion_count() {
    let name = "ethane-1,2-diamine dihydrochloride";
    let expected = target(2, &[1, 2], &[0, 1], 17);
    let a = analyze_name(
        &input(name, Some(NameKind::Systematic)),
        &analysis_options(),
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.parsed
            .graph
            .atoms
            .iter()
            .filter(|a| a.formal_charge == 1)
            .count(),
        2
    );
    assert_eq!(
        a.parsed
            .graph
            .components
            .iter()
            .find(|c| c.atoms.len() == 1)
            .unwrap()
            .count,
        2
    );
    // General acid-addition input remains General after the polycation PIN join.
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "ethane-1,2-bis(aminium) bis(chloride)"
    );
    assert!(name_to_structure(&input(name, Some(NameKind::Preferred))).is_err());
}

#[test]
fn inequivalent_protonation_sites_do_not_get_an_arbitrary_representative() {
    assert!(matches!(
        name_to_structure(&input("propane-1,2-diamine monohydrochloride", None)),
        Err(NamingFailure::Ambiguous { .. })
    ));
    assert!(matches!(
        name_to_structure(&input("methanamine dihydrochloride", None)),
        Err(NamingFailure::Unsupported { .. })
    ));
    assert!(name_to_structure(&input("ethanamide hydrochloride", None)).is_err());
}

#[test]
fn canonical_salt_cannot_qualify_an_unresolved_outer_or_invalid_base_spelling() {
    // Multi-basic default-acid stoichiometry has not been source-qualified;
    // still retain the independently interpreted one-proton structure.
    let a = analyze_name(
        &input(
            "ethane-1,2-diamine hydrochloride",
            Some(NameKind::Systematic),
        ),
        &analysis_options(),
    )
    .unwrap();
    assert!(
        a.parsed
            .graph
            .is_isomorphic_to(&target(2, &[1, 2], &[0], 17))
            .unwrap()
    );
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.general_use, None);
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "2-aminoethan-1-aminium chloride"
    );

    let mut expected = target(1, &[1], &[0], 17);
    // Two additional methyl arms on the same literal N make (CH3)3NH(+).
    expected.atoms[1].implicit_hydrogens -= 2;
    for i in 0..2 {
        let id = format!("methyl{i}");
        expected.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 3,
            radical: RadicalState::None,
        });
        expected.bonds.push(BondV1 {
            id: format!("arm{i}"),
            atoms: ["a1".into(), id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        expected.components[0].atoms.push(id);
    }
    let a = analyze_name(
        &input(
            "N,N-bis(methyl)methanamine hydrochloride",
            Some(NameKind::Systematic),
        ),
        &analysis_options(),
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.general_use, None);
}

#[test]
fn typed_acid_addition_retains_actual_sites_instead_of_only_a_source_label() {
    let parsed = english::ionic_plan::parse_ionic_name("ethane-1,2-diamine dihydrobromide")
        .unwrap()
        .unwrap();
    let ast = parsed.hydrohalide_adduct.unwrap();
    assert_eq!(ast.equivalents, 2);
    assert_eq!(ast.halide_atomic_number, 35);
    assert_eq!(ast.protonated_nitrogens.len(), 2);
    assert!(ast.source_qualified);
    for id in ast.protonated_nitrogens {
        let a = parsed.graph.atoms.iter().find(|a| a.id == id).unwrap();
        assert_eq!(
            (a.atomic_number, a.formal_charge, a.implicit_hydrogens),
            (7, 1, 3)
        );
    }
    assert!(
        parsed
            .graph
            .is_isomorphic_to(&target(2, &[1, 2], &[0, 1], 35))
            .unwrap()
    );
}
