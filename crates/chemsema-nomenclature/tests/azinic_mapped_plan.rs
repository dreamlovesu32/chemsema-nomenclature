use chemsema_nomenclature::*;
const TARGETS: &[(&str, &str, &str)] = &[
    (
        "C=[N+]([O-])O",
        "methylideneazinic acid",
        "aci-nitromethane",
    ),
    ("CC=[N+](O)[O-]", "ethylideneazinic acid", "aci-nitroethane"),
    (
        "CCCCCCCCCCCCCCCCCCCCC=[N+]([O-])O",
        "henicosylideneazinic acid",
        "aci-nitrohenicosane",
    ),
    (
        "CC(=[N+]([O-])O)C(=O)O",
        "2-[hydroxy(oxo)-λ5-azanylidene]propanoic acid",
        "2-aci-nitropropanoic acid",
    ),
    (
        "CC(=[N+](O)[O-])CC(=O)O",
        "3-[hydroxy(oxo)-λ5-azanylidene]butanoic acid",
        "3-aci-nitrobutanoic acid",
    ),
    (
        "O=C(O)C1CCC(=[N+]([O-])O)CC1",
        "4-[hydroxy(oxo)-λ5-azanylidene]cyclohexane-1-carboxylic acid",
        "4-aci-nitrocyclohexane-1-carboxylic acid",
    ),
    (
        "O=C(O)C1CC(=[N+]([O-])O)CC1",
        "3-[hydroxy(oxo)-λ5-azanylidene]cyclopentane-1-carboxylic acid",
        "3-aci-nitrocyclopentane-1-carboxylic acid",
    ),
    (
        "O=C(O)C1CCCC(=[N+](O)[O-])1",
        "2-[hydroxy(oxo)-λ5-azanylidene]cyclopentane-1-carboxylic acid",
        "2-aci-nitrocyclopentane-1-carboxylic acid",
    ),
    (
        "C[N+](C)([O-])CC#N",
        "cyano-N,N-dimethylmethanamine N-oxide",
        "(dimethylazinoyl)acetonitrile",
    ),
    (
        "CC[N+](C)([O-])CC#N",
        "cyano-N-ethyl-N-methylmethanamine N-oxide",
        "(ethyl(methyl)azinoyl)acetonitrile",
    ),
];
fn source(word: &str, kind: NameKind) -> NameInput {
    NameInput {
        name: word.into(),
        kind: Some(kind),
        language: NamingLanguage::English,
    }
}
#[test]
fn distinguish_n_oxide_and_azinic_sites_with_full_charge_h_and_bond_checks() {
    for &(sm, pin, general) in TARGETS {
        let mut target = smiles::parse_smiles(sm).unwrap();
        let mut state = 7u64;
        for i in (1..target.atoms.len()).rev() {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            target.atoms.swap(i, state as usize % (i + 1));
        }
        target.bonds.reverse();
        for b in &mut target.bonds {
            b.atoms.swap(0, 1);
        }
        for (word, kind) in [(pin, NameKind::Preferred), (general, NameKind::Systematic)] {
            let opt = NamingOptions {
                kind,
                language: NamingLanguage::English,
            };
            let named = structure_to_name(&target, &opt).unwrap_or_else(|e| panic!("{sm}: {e:?}"));
            assert_eq!(named.name, word, "{sm}");
            let input = source(word, kind);
            let parsed = name_to_structure(&input).unwrap_or_else(|e| panic!("{word}: {e:?}"));
            assert!(parsed.graph.is_isomorphic_to(&target).unwrap(), "{word}");
            let v2 = name_to_structure_v2(&input).unwrap();
            assert!(
                v2.graph
                    .is_isomorphic_to(&ChemicalGraphV2::from_v1(&target))
                    .unwrap(),
                "{word}"
            );
            assert_eq!(
                name_to_structure(&source(word, NameKind::Preferred)).is_ok(),
                word == pin,
                "{word}"
            );
        }
    }
}
#[test]
fn wrong_ring_direction_preserves_written_graph_without_pin() {
    let target = smiles::parse_smiles(TARGETS[7].0).unwrap();
    for word in [
        "5-[hydroxy(oxo)-λ5-azanylidene]cyclopentane-1-carboxylic acid",
        "02-aci-nitrocyclopentane-1-carboxylic acid",
    ] {
        let a = analyze_name(&source(word, NameKind::Preferred), &Default::default())
            .unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(a.input_requirement.is_err());
        assert_eq!(a.supplied.designation, None);
    }
}
#[test]
fn refuse_the_historical_excess_hydrogen_and_missing_charges() {
    for &(sm, _, _) in &TARGETS[0..8] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        for a in &mut g.atoms {
            a.formal_charge = 0;
        }
        assert!(english::name_p61_5_3_aci_nitro(&g).is_err());
    }
    let mut g = smiles::parse_smiles(TARGETS[5].0).unwrap();
    let n = &g.atoms.iter().find(|a| a.atomic_number == 7).unwrap().id;
    let b = g
        .bonds
        .iter()
        .find(|b| b.atoms.contains(n) && b.kind == graph::BondKind::Double)
        .unwrap();
    let c = b.atoms.iter().find(|id| *id != n).unwrap();
    g.atoms
        .iter_mut()
        .find(|a| a.id == *c)
        .unwrap()
        .implicit_hydrogens = 1;
    assert!(english::name_p61_5_3_aci_nitro(&g).is_err());
    assert!(
        structure_to_name(
            &g,
            &NamingOptions {
                kind: NameKind::Preferred,
                language: NamingLanguage::English
            }
        )
        .is_err()
    );
}
#[test]
fn source_budget_counts_the_tautomer_and_the_real_acid_atoms() {
    let root = english::fundamentals::basic_numerical_term(254).unwrap();
    let word = format!("{}ylideneazinic acid", root.strip_suffix('a').unwrap());
    assert!(matches!(
        name_to_structure(&source(&word, NameKind::Preferred)),
        Err(NamingFailure::ResourceLimit { actual: 257, .. })
    ));
}
