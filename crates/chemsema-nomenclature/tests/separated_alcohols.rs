//! P-59.2.1.3, P-15.3.2.1. Independent graph inputs.
use chemsema_nomenclature::*;
fn check(sm: &str, name: &str, count: usize) {
    let language = NamingLanguage::English;
    let base = smiles::parse_smiles(sm).unwrap();
    let mut g = base.clone();
    g.atoms.sort_by_key(|a| (a.atomic_number, a.id.clone()));
    g.bonds.reverse();
    for graph in [&base, &g] {
        let out = structure_to_name(
            graph,
            &NamingOptions {
                language,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(out.name, name, "{sm}");
        rules::validate_decision_trace(&out.decisions).unwrap();
        let p = english::plan::plan_organic_graph(graph)
            .unwrap()
            .unwrap()
            .structure
            .unwrap();
        assert_eq!(
            p.repeated_alcohol_arms()
                .map(|arms| arms.count())
                .unwrap_or(0),
            count
        );
    }
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(
        chemistry::same_benzene_core_representation(&base, &parsed.graph).unwrap(),
        "{name}"
    );
    assert_eq!(parsed.canonical_name, name);
    rules::validate_decision_trace(&parsed.decisions).unwrap();
}
#[test]
fn bridge_more() {
    check(
        "OCC(O)c1ccc(CCCO)cc1",
        "1-[4-(3-hydroxypropyl)phenyl]ethane-1,2-diol",
        0,
    );
}
#[test]
fn bridge_long() {
    check(
        "OCCCc1ccc(CCO)cc1",
        "3-[4-(2-hydroxyethyl)phenyl]propan-1-ol",
        0,
    );
}
#[test]
fn bridge_para() {
    check(
        "OCCCc1ccc(CCCO)cc1",
        "3,3′-(1,4-phenylene)di(propan-1-ol)",
        2,
    );
}
#[test]
fn bridge_ortho() {
    check("OCCc1ccccc1CCO", "2,2′-(1,2-phenylene)di(ethan-1-ol)", 2);
}
#[test]
fn bridge_meta() {
    check(
        "OCCCCc1cc(CCCCO)ccc1",
        "4,4′-(1,3-phenylene)di(butan-1-ol)",
        2,
    );
}
#[test]
fn bridge_one() {
    check("OCc1ccc(CO)cc1", "(1,4-phenylene)dimethanol", 2);
}
#[test]
fn bridge_poly() {
    check(
        "OCC(O)c1ccc(C(O)CO)cc1",
        "1,1′-(1,4-phenylene)di(ethane-1,2-diol)",
        2,
    );
}
#[test]
fn bridge_branch() {
    check(
        "CC(O)Cc1ccc(CC(O)C)cc1",
        "1,1′-(1,4-phenylene)di(propan-2-ol)",
        2,
    );
}
#[test]
fn bridge_oxypair() {
    check(
        "OCCOc1ccc(OCCO)cc1",
        "2,2′-[1,4-phenylenebis(oxy)]di(ethan-1-ol)",
        2,
    );
}
#[test]
fn bridge_oxy() {
    check("OCCOCCO", "2,2′-oxydi(ethan-1-ol)", 2);
}
#[test]
fn bridge_nh() {
    check("OCCNCCO", "2,2′-azanediyldi(ethan-1-ol)", 2);
}
#[test]
fn bridge_s() {
    check("OCCSCCO", "2,2′-sulfanediyldi(ethan-1-ol)", 2);
}
#[test]
fn bridge_cyclo() {
    check(
        "OCCC1CCC(CCO)CC1",
        "2,2′-(cyclohexane-1,4-diyl)di(ethan-1-ol)",
        2,
    );
}
#[test]
fn bridge_triple() {
    check("OCCN(CCO)CCO", "2,2′,2′′-nitrilotri(ethan-1-ol)", 3);
}
#[test]
fn bridge_different() {
    check(
        "OCCCc1ccc(C(O)CC)cc1",
        "1-[4-(3-hydroxypropyl)phenyl]propan-1-ol",
        0,
    );
}
#[test]
fn bridge_kekule() {
    check(
        "OCCCC1=CC=C(CCCO)C=C1",
        "3,3′-(1,4-phenylene)di(propan-1-ol)",
        2,
    );
}
#[test]
fn bridge_middle() {
    check(
        "CC(CO)c1ccc(C(C)CO)cc1",
        "2,2′-(1,4-phenylene)di(propan-1-ol)",
        2,
    );
}
#[test]
fn bridge_phenol() {
    check("OCc1ccc(CO)cc1O", "2,5-bis(hydroxymethyl)phenol", 0);
}

#[test]
fn source_qualification() {
    for (word, sm) in [
        (
            "3-[4-(3-hydroxypropyl)phenyl]propan-1-ol",
            "OCCCc1ccc(CCCO)cc1",
        ),
        ("2,2′-thiodi(ethan-1-ol)", "OCCSCCO"),
    ] {
        let mut input = NameInput {
            name: word.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let p = name_to_structure(&input).unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(
            p.graph
                .is_isomorphic_to(&smiles::parse_smiles(sm).unwrap())
                .unwrap()
        );
        input.kind = Some(NameKind::Preferred);
        assert!(name_to_structure(&input).is_err());
    }
}
#[test]
fn wrong_sites() {
    for name in [
        "3,3-(1,4-phenylene)di(propan-1-ol)",
        "3,3′-(1,7-phenylene)di(propan-1-ol)",
        "3,3′-(1,5-phenylene)di(propan-1-ol)",
        "0,0′-oxydi(ethan-1-ol)",
        "2,2′-oxydi(ethan-2-ol)",
        "2,2′-oxydi(ethane-2,2,2-triol)",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred)
            })
            .is_err(),
            "{name}"
        );
    }
}

#[test]
fn geminal_single_carbon_units() {
    check("OC(O)OC(O)O", "oxydimethanediol", 2);
    check(
        "OC(O)(O)c1ccc(C(O)(O)O)cc1",
        "(1,4-phenylene)dimethanetriol",
        2,
    );
}

#[test]
fn input_hydrogens_and_chemical_attributes_survive() {
    let language = NamingLanguage::English;
    let opts = NamingOptions {
        language,
        kind: NameKind::Preferred,
    };
    let mut g = smiles::parse_smiles("OCCOCCO").unwrap();
    for c in &mut g.atoms {
        if c.atomic_number == 6 {
            c.implicit_hydrogens = 1;
        }
    }
    assert!(structure_to_name(&g, &opts).is_err());
    let g = smiles::parse_smiles("O[13CH2]COCCO").unwrap();
    assert!(!structure_to_name(&g, &opts).is_ok_and(|n| n.name == "2,2′-oxydi(ethan-1-ol)"));
}
