//! P-16.9, P-62.2.4. Actual independent carbon/N connectivity.
use chemsema_nomenclature::*;
fn input(name: &str) -> NameInput {
    NameInput {
        name: name.into(),
        kind: Some(NameKind::Preferred),
        language: NamingLanguage::English,
    }
}
fn pair(sm: &str, n: &str, printed: &str) {
    let g = smiles::parse_smiles(sm).unwrap();
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let mut shuffled = g.clone();
    shuffled
        .atoms
        .sort_by_key(|a| (a.atomic_number, a.id.clone()));
    shuffled.bonds.reverse();
    for graph in [&g, &shuffled] {
        let r = structure_to_name(graph, &opts).unwrap_or_else(|e| panic!("{sm} {n} {e:?}"));
        assert_eq!(r.name, n, "{sm}");
        rules::validate_decision_trace(&r.decisions).unwrap();
    }
    for word in [n, printed] {
        let parsed = english::organic_parser::parse_organic_name(word)
            .unwrap_or_else(|e| panic!("{word}: {e:?}"))
            .expect(word);
        assert!(matches!(
            parsed.principal_group,
            Some(english::organic_parser::OrganicPrincipalGroupAtoms::Polyamine { .. })
        ));
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{word}");
        let public = name_to_structure(&input(word)).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(public.graph.is_isomorphic_to(&g).unwrap(), "{word}");
        assert_eq!(public.canonical_name, n);
    }
}
#[test]
fn indexed_ethyl() {
    pair(
        "CCNCCCNC",
        "N1-ethyl-N3-methylpropane-1,3-diamine",
        "N¹-ethyl-N³-methylpropane-1,3-diamine",
    );
}
#[test]
fn indexed_gem() {
    pair(
        "CCC(NCC)(NC)CCC",
        "N3-ethyl-N3'-methylhexane-3,3-diamine",
        "N³-ethyl-N′³-methylhexane-3,3-diamine",
    );
}
#[test]
fn indexed_tetra() {
    pair(
        "CNCCC(NCC)(NC)CCCN",
        "N3-ethyl-N1,N3'-dimethylhexane-1,3,3,6-tetramine",
        "N³-ethyl-N¹,N′³-dimethylhexane-1,3,3,6-tetramine",
    );
}
#[test]
fn indexed_carbon() {
    pair(
        "CC(C)(N)CC(NC)C",
        "N4,2-dimethylpentane-2,4-diamine",
        "N⁴,2-dimethylpentane-2,4-diamine",
    );
}
#[test]
fn indexed_missing() {
    pair(
        "CC(N)CC(NC)C",
        "N2-methylpentane-2,4-diamine",
        "N²-methylpentane-2,4-diamine",
    );
}
#[test]
fn indexed_primary() {
    pair(
        "NCC(N)CCCN",
        "pentane-1,2,5-triamine",
        "pentane-1,2,5-triamine",
    );
}
#[test]
fn indexed_tri() {
    pair(
        "NCC(NC)CCCN",
        "N2-methylpentane-1,2,5-triamine",
        "N²-methylpentane-1,2,5-triamine",
    );
}
#[test]
fn indexed_two() {
    pair(
        "CNCC(NCC)CCCN",
        "N2-ethyl-N1-methylpentane-1,2,5-triamine",
        "N²-ethyl-N¹-methylpentane-1,2,5-triamine",
    );
}
#[test]
fn indexed_aminoethyl() {
    pair(
        "CN(C)CCN(C)CCN",
        "N1-(2-aminoethyl)-N1,N2,N2-trimethylethane-1,2-diamine",
        "N¹-(2-aminoethyl)-N¹,N²,N²-trimethylethane-1,2-diamine",
    );
}
#[test]
fn indexed_gem2() {
    pair(
        "CC(N(C)C)(NCC)CC",
        "N2'-ethyl-N2,N2-dimethylbutane-2,2-diamine",
        "N′²-ethyl-N²,N²-dimethylbutane-2,2-diamine",
    );
}
#[test]
fn indexed_other() {
    pair(
        "CCNCCCNC(C)C",
        "N1-ethyl-N3-(propan-2-yl)propane-1,3-diamine",
        "N¹-ethyl-N³-(propan-2-yl)propane-1,3-diamine",
    );
}
#[test]
fn indexed_both() {
    pair(
        "CNCCCN(C)C",
        "N1,N1,N3-trimethylpropane-1,3-diamine",
        "N¹,N¹,N³-trimethylpropane-1,3-diamine",
    );
}
#[test]
fn indexed_aryl() {
    pair(
        "Nc1ccc(Nc2ccc(Nc3ccccc3)cc2)cc1",
        "N1-(4-aminophenyl)-N4-phenylbenzene-1,4-diamine",
        "N¹-(4-aminophenyl)-N⁴-phenylbenzene-1,4-diamine",
    );
}
#[test]
fn indexed_ortho() {
    pair(
        "Nc1ccc(Nc2ccccc2Nc2ccccc2)cc1",
        "N1-(4-aminophenyl)-N2-phenylbenzene-1,2-diamine",
        "N¹-(4-aminophenyl)-N²-phenylbenzene-1,2-diamine",
    );
}

#[test]
fn every_n_child_has_a_real_slot() {
    for n in [
        "N2-ethylpropane-1,3-diamine",
        "N1'-methylpropane-1,3-diamine",
        "N1,N1,N1-trimethylpropane-1,3-diamine",
        "N-methylpropane-1,3-diamine",
        "N3''-ethylhexane-3,3-diamine",
    ] {
        assert!(
            english::organic_parser::parse_organic_name(n).is_err(),
            "{n}"
        );
        assert!(name_to_structure(&input(n)).is_err(), "{n}");
    }
}
#[test]
fn lower_numbering_can_still_be_interpreted() {
    let n = "N3-ethyl-N1-methylpropane-1,3-diamine";
    let g = smiles::parse_smiles("CCNCCCNC").unwrap();
    let a = english::organic_parser::analyze_organic_name(n)
        .unwrap()
        .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert_eq!(a.input_is_preferred, Some(false));
    assert!(name_to_structure(&input(n)).is_err());
}
#[test]
fn extra_terminal_amino_group_is_not_phenyl() {
    let g = smiles::parse_smiles("Nc1ccc(Nc2ccc(Nc3ccc(N)cc3)cc2)cc1").unwrap();
    assert!(
        structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .is_err()
    );
}

#[test]
fn alternating_benzene_bonds_preserve_the_parent() {
    let g = smiles::parse_smiles("NC1=CC=C(NC2=CC=C(NC3=CC=CC=C3)C=C2)C=C1").unwrap();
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
        "N1-(4-aminophenyl)-N4-phenylbenzene-1,4-diamine"
    );
}

#[test]
fn parent_citation_order_precedes_nitrogen_index_refinement() {
    pair(
        "CCC(N)(CC)CCC(NC)(C)CC",
        "3-ethyl-N6,6-dimethyloctane-3,6-diamine",
        "3-ethyl-N⁶,6-dimethyloctane-3,6-diamine",
    );
}

#[test]
fn methylene_bridge_compares_the_suffix_count_before_multiplication() {
    // P-15.3.2.2.1 (2025-12-03), P-62.2.5.2, P-44.1.
    for (sm, pin, alternative) in [
        (
            "CCNCNCC",
            "N,N'-diethylmethanediamine",
            "N,N'-methylenediethanamine",
        ),
        (
            "CCCNCNCCC",
            "N,N'-dipropylmethanediamine",
            "N,N'-methylenedi(propan-1-amine)",
        ),
        (
            "CC(C)NCNC(C)C",
            "N,N'-di(propan-2-yl)methanediamine",
            "N,N'-methylenedi(propan-2-amine)",
        ),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let r = structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(r.name, pin);
        assert!(
            name_to_structure(&input(pin))
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap()
        );
        for source in [alternative.to_owned(), alternative.replace("'", "′")] {
            let mut req = input(&source);
            assert!(name_to_structure(&req).is_err());
            req.kind = Some(NameKind::Systematic);
            let a = analyze_name(&req, &Default::default()).unwrap();
            assert_eq!(
                a.supplied.designation,
                Some(english::general::NameDesignation::GeneralSystematic)
            );
            let p = name_to_structure(&req).unwrap();
            assert!(p.graph.is_isomorphic_to(&g).unwrap());
            assert_eq!(p.canonical_name, pin);
        }
    }
}
#[test]
fn indexed_n_bridges_are_identical_real_parents() {
    for (sm, name) in [
        (
            "CC(N)C(N)CCNCNCCC(N)C(N)C",
            "N1,N1'-methylenedi(pentane-1,3,4-triamine)",
        ),
        (
            "Nc1ccc(NCNC2=CC=C(N)C=C2)cc1",
            "N1,N1'-methylenedi(benzene-1,4-diamine)",
        ),
        (
            "Nc1cccc(NCNc2cccc(N)c2)c1",
            "N1,N1'-methylenedi(benzene-1,3-diamine)",
        ),
        (
            "NCCC(N)CNCNCC(N)CCN",
            "N1,N1'-methylenedi(butane-1,2,4-triamine)",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        for _ in 0..2 {
            let r = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{name} {e:?}"));
            assert_eq!(r.name, name);
            g.atoms.rotate_left(3);
            g.bonds.reverse();
        }
        let p = name_to_structure(&input(name)).unwrap();
        assert!(chemistry::same_benzene_core_representation(&p.graph, &g).unwrap());
    }
    for name in [
        "N2,N2'-methylenedi(benzene-1,4-diamine)",
        "N1,N4'-methylenedi(benzene-1,4-diamine)",
        "N1,N1-methylenedi(benzene-1,4-diamine)",
        "N1,N1'-diethylmethane-1,1-diamine",
    ] {
        assert!(name_to_structure(&input(name)).is_err(), "{name}");
    }
}

#[test]
fn suffix_precedes_the_ene_or_yne_in_real_parent_numbering() {
    for (sm, name) in [
        ("C=CCN", "prop-2-en-1-amine"),
        ("C#CCCN", "but-3-yn-1-amine"),
    ] {
        let graph = smiles::parse_smiles(sm).unwrap();
        let named = structure_to_name(
            &graph,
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
                .any(|d| d.source_section == "P-62.2.6"
                    && d.summary.contains("suffix positions [1]"))
        );
        assert!(
            name_to_structure(&input(name))
                .unwrap()
                .graph
                .is_isomorphic_to(&graph)
                .unwrap()
        );
    }
}
