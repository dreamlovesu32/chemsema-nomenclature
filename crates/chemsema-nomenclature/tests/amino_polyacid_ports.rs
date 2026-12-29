//! P-45.1.2 / P-65.1.2.4 and P-103.2.3, V3 pp. 408, 576, 1039.
use chemsema_nomenclature::*;
use english::general::NameDesignation as D;
use smiles::parse_smiles;
fn scope(e: &NamingFailure) -> bool {
    matches!(e,NamingFailure::Unsupported{rule_area,..} if rule_area.contains("P-100"))
}
fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}
fn input(s: &str, kind: NameKind) -> NameInput {
    NameInput {
        name: s.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    }
}
#[test]
fn equivalent_arms_and_other_n_ligands_have_distinct_roles() {
    for (sm, word, other) in [
        (
            "O=C(O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O",
            "2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetic acid",
            "N,N′-(ethane-1,2-diyl)bis[N-(carboxymethyl)glycine]",
        ),
        (
            "OCCN(CC(=O)O)CCN(CC(=O)O)CC(=O)O",
            "2,2′-({2-[(carboxymethyl)(2-hydroxyethyl)amino]ethyl}azanediyl)diacetic acid",
            "N-(carboxymethyl)-N′-(2-hydroxyethyl)-N,N′-(ethane-1,2-diyl)diglycine",
        ),
        (
            "CC(O)N(CC(=O)O)CCN(CC(=O)O)CC(=O)O",
            "2,2′-({2-[(carboxymethyl)(1-hydroxyethyl)amino]ethyl}azanediyl)diacetic acid",
            "N-(carboxymethyl)-N′-(1-hydroxyethyl)-N,N′-(ethane-1,2-diyl)diglycine",
        ),
        (
            "O=C(O)CN(CC(=O)O)CCCN(CCCO)CC(=O)O",
            "2,2′-({3-[(carboxymethyl)(3-hydroxypropyl)amino]propyl}azanediyl)diacetic acid",
            "N-(carboxymethyl)-N′-(3-hydroxypropyl)-N,N′-(propane-1,3-diyl)diglycine",
        ),
        (
            "CC(O)CN(CC(=O)O)CCCCN(CC(=O)O)CC(=O)O",
            "2,2′-({4-[(carboxymethyl)(2-hydroxypropyl)amino]butyl}azanediyl)diacetic acid",
            "N-(carboxymethyl)-N′-(2-hydroxypropyl)-N,N′-(butane-1,4-diyl)diglycine",
        ),
    ] {
        let mut graph = parse_smiles(sm).unwrap();
        graph.atoms.sort_by_key(|a| {
            a.id.bytes()
                .fold(0u32, |v, b| (v * 37 + u32::from(b)) % 101)
        });
        graph.bonds.reverse();
        let n = structure_to_name(&graph, &options(NameKind::Systematic))
            .unwrap_or_else(|e| panic!("{sm}: {e:?}"));
        assert_eq!(n.name, word);
        assert_eq!(n.kind, NameKind::Systematic);
        rules::validate_decision_trace(&n.decisions).unwrap();
        assert!(
            structure_to_name(&graph, &options(NameKind::Preferred))
                .as_ref()
                .is_err_and(scope)
        );
        for source in [word, other] {
            let parsed = name_to_structure(&input(source, NameKind::Systematic))
                .unwrap_or_else(|e| panic!("{source}: {e:?}"));
            assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
            let a = analyze_name(&input(source, NameKind::Preferred), &Default::default()).unwrap();
            assert_eq!(a.supplied.designation, Some(D::GeneralSystematic));
            assert!(a.input_requirement.as_ref().is_err_and(scope));
            assert!(a.parsed.graph.is_isomorphic_to(&graph).unwrap());
        }
    }
}
#[test]
fn retained_general_requires_four_arms_and_an_ethylene_bridge() {
    let word = "ethylenediaminetetraacetic acid";
    let target = parse_smiles("O=C(O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O").unwrap();
    let a = analyze_name(&input(word, NameKind::Retained), &Default::default()).unwrap();
    assert_eq!(a.supplied.designation, Some(D::RetainedGeneral));
    assert!(a.input_requirement.is_ok());
    assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
    assert_eq!(
        structure_to_name(&target, &options(NameKind::Retained))
            .unwrap()
            .name,
        word
    );
    for sm in [
        "O=C(O)CN(CC(=O)O)CCCN(CC(=O)O)CC(=O)O",
        "OCCN(CC(=O)O)CCN(CC(=O)O)CC(=O)O",
    ] {
        assert!(
            structure_to_name(&parse_smiles(sm).unwrap(), &options(NameKind::Retained)).is_err()
        );
    }
}
#[test]
fn invalid_n_locants_and_arm_lengths_are_not_general_sources() {
    for s in [
        "N-(carboxymethyl)-N-(2-hydroxyethyl)-N,N′-(ethane-1,2-diyl)diglycine",
        "N-(carboxymethyl)-N′-(3-hydroxyethyl)-N,N′-(ethane-1,2-diyl)diglycine",
        "2,2′-({3-[(carboxymethyl)(2-hydroxyethyl)amino]ethyl}azanediyl)diacetic acid",
        "2,2′-({2-[(carboxymethyl)(2-hydroxyethyl)amino]ethyl}azanediyl)triacetic acid",
    ] {
        assert!(
            name_to_structure(&input(s, NameKind::Systematic)).is_err(),
            "{s}"
        );
    }
}
