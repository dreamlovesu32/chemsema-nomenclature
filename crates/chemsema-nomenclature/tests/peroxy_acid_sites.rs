use chemsema_nomenclature::*;
#[test]
fn peroxide_atoms_survive_parent_and_source_operations() {
    let language = NamingLanguage::English;
    for (sm, pin) in [
        ("C(=O)OO", "methaneperoxoic acid"),
        ("CCC(=O)OO", "propaneperoxoic acid"),
        ("CCCCCC(=O)OO", "hexaneperoxoic acid"),
        ("NC(=O)C(=O)OO", "amino(oxo)ethaneperoxoic acid"),
        ("OOC(=O)C(=O)OO", "ethanediperoxoic acid"),
        ("OOC(=O)CCC(=O)OO", "butanediperoxoic acid"),
        ("C1CCCC1C(=O)OO", "cyclopentanecarboperoxoic acid"),
        ("O=C(O)c1ccccc1C(=O)OO", "2-carbonoperoxoylbenzoic acid"),
        ("O=C(O)c1ccc(C(=O)OO)cc1", "4-carbonoperoxoylbenzoic acid"),
        ("O=C(O)CCCC(=O)OO", "5-hydroperoxy-5-oxopentanoic acid"),
        (
            "O=C(O)C1CCC(C(=O)OO)CC1",
            "4-carbonoperoxoylcyclohexane-1-carboxylic acid",
        ),
        ("ClCCC(=O)OO", "3-chloropropaneperoxoic acid"),
        ("O=C(O)CCCCC(=O)OO", "6-hydroperoxy-6-oxohexanoic acid"),
        (
            "OOC(=O)c1ccc(C(=O)OO)cc1",
            "benzene-1,4-dicarboperoxoic acid",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.bonds.reverse();
        g.atoms.rotate_left(2);
        let occurrences = chemistry::functional_occurrences(&g).unwrap();
        assert_eq!(
            occurrences
                .iter()
                .filter(|f| matches!(f, chemistry::FunctionalOccurrence::Peroxycarboxyl { .. }))
                .count(),
            if sm.starts_with("OO") { 2 } else { 1 }
        );
        let n = structure_to_name(
            &g,
            &NamingOptions {
                language,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|e| panic!("{sm}: {e:?}"));
        assert_eq!(n.name, pin);
        let p = name_to_structure(&NameInput {
            name: pin.into(),
            language,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|e| panic!("{pin}: {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{pin}");
    }
}

#[test]
fn peroxide_atoms_general_and_site_qualification() {
    let language = NamingLanguage::English;
    for (sm, word, pin) in [
        (
            "O=C(O)c1ccccc1C(=O)OO",
            "monoperoxyphthalic acid",
            "2-carbonoperoxoylbenzoic acid",
        ),
        (
            "O=C(O)c1ccc(C(=O)OO)cc1",
            "monoperoxyterephthalic acid",
            "4-carbonoperoxoylbenzoic acid",
        ),
        (
            "O=C(O)CCCC(=O)OO",
            "4-carbonoperoxoylbutanoic acid",
            "5-hydroperoxy-5-oxopentanoic acid",
        ),
        (
            "O=C(O)CCCC(=O)OO",
            "4-(hydroperoxycarbonyl)butanoic acid",
            "5-hydroperoxy-5-oxopentanoic acid",
        ),
        ("CC(=O)OO", "peracetic acid", "ethaneperoxoic acid"),
        (
            "NC(=O)C(=O)OO",
            "peroxyoxamic acid",
            "amino(oxo)ethaneperoxoic acid",
        ),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let input = NameInput {
            name: word.into(),
            language,
            kind: Some(NameKind::Preferred),
        };
        let a =
            analyze_name(&input, &Default::default()).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(a.input_requirement.is_err(), "{word}");
        assert_eq!(a.supplied.general_use, Some(true), "{word}");
        assert_eq!(a.parsed.canonical_name, pin);
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    }
    for (sm, word) in [
        ("CC(=O)OOC", "ethaneperoxoic acid"),
        ("OOCC(=O)O", "ethaneperoxoic acid"),
        ("CC(=O)O[18OH]", "ethaneperoxoic acid"),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        if let Ok(n) = structure_to_name(
            &g,
            &NamingOptions {
                language,
                kind: NameKind::Preferred,
            },
        ) {
            assert_ne!(n.name, word);
        }
    }
}

#[test]
fn suffix_numbering_is_checked_after_mapping() {
    for (sm, word, pin) in [
        (
            "ClCC(=O)OO",
            "2-chloroethaneperoxoic acid",
            "chloroethaneperoxoic acid",
        ),
        (
            "OOC(=O)c1cccc(C(=O)OO)c1",
            "benzene-1,5-dicarboperoxoic acid",
            "benzene-1,3-dicarboperoxoic acid",
        ),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        for name in [word, pin] {
            let input = NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            };
            let a = analyze_name(&input, &Default::default())
                .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert_eq!(a.input_requirement.is_ok(), name == pin, "{name}");
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
            assert_eq!(a.parsed.canonical_name, pin);
        }
    }
}
