use chemsema_nomenclature::*;
const TARGETS: &[(&str, &str)] = &[
    ("O=C(O)C1C=CCCC1", "cyclohex-2-ene-1-carboxylic acid"),
    ("NC(=O)C1CC=CCC1", "cyclohex-3-ene-1-carboxamide"),
    ("N#CC1=CCCC1", "cyclopent-1-ene-1-carbonitrile"),
    (
        "O=C(O)C1C=CCC(Cl)C1",
        "5-chlorocyclohex-2-ene-1-carboxylic acid",
    ),
    (
        "O=C(O)C1C=CC(O)C=C1",
        "4-hydroxycyclohexa-2,5-diene-1-carboxylic acid",
    ),
    (
        "O=C(O)C1C=CC(C(=O)O)CC1",
        "cyclohex-2-ene-1,4-dicarboxylic acid",
    ),
    (
        "C1=CC(C=CC1O)(CC(=O)C(=O)O)C(=O)O",
        "1-(2-carboxy-2-oxoethyl)-4-hydroxycyclohexa-2,5-diene-1-carboxylic acid",
    ),
    ("COC(=O)C1C=CCCC1", "methyl cyclohex-2-ene-1-carboxylate"),
    (
        "CCOC(=O)C1C=CCC(Cl)C1",
        "ethyl 5-chlorocyclohex-2-ene-1-carboxylate",
    ),
    ("N#CC1C=CC(C#N)CC1", "cyclohex-2-ene-1,4-dicarbonitrile"),
    (
        "NC(=O)C1C=CC(C(N)=O)CC1",
        "cyclohex-2-ene-1,4-dicarboxamide",
    ),
    (
        "O=C(O)C1CC(CC)CC=C1",
        "5-ethylcyclohex-2-ene-1-carboxylic acid",
    ),
];
#[test]
fn terminal_sites_outrank_double_bonds_which_outrank_prefixes() {
    let mut failures = vec![];
    let language = NamingLanguage::English;
    for &(sm, pin) in TARGETS {
        let g = smiles::parse_smiles(sm).unwrap();
        let ast = english::organic_parser::parse_organic_name(pin)
            .unwrap_or_else(|e| panic!("{pin}: {e:?}"))
            .unwrap_or_else(|| panic!("missing {pin}"));
        assert!(
            !ast.ast.unqualified_syntax && !ast.ast.general_form,
            "{pin} {:?}",
            ast.ast
        );
        assert!(ast.graph.is_isomorphic_to(&g).unwrap());
        match structure_to_name(
            &g,
            &NamingOptions {
                kind: NameKind::Preferred,
                language,
            },
        ) {
            Ok(n)
                if n.name == pin && n.decisions.iter().any(|d| d.source_section == "P-31.1.1") => {}
            other => failures.push(format!("{pin} generation {other:?}")),
        }
        let input = NameInput {
            name: pin.into(),
            kind: Some(NameKind::Preferred),
            language,
        };
        match name_to_structure(&input) {
            Ok(r) if r.graph.is_isomorphic_to(&g).unwrap() => {}
            other => failures.push(format!("{pin} source {other:?}")),
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn conjunctive_greek_sites_count_from_the_acid() {
    for (word, sm) in [
        (
            "1-carboxy-4-hydroxy-α-oxocyclohexa-2,5-dienepropanoic acid",
            TARGETS[6].0,
        ),
        (
            "1-carboxy-4-hydroxy-α-oxocyclohexa-2,5-dienebutanoic acid",
            "O=C(O)C1(CCC(=O)C(=O)O)C=CC(O)C=C1",
        ),
        (
            "1-carboxy-4-hydroxy-β-oxocyclohexa-2,5-dienebutanoic acid",
            "O=C(O)C1(CC(=O)CC(=O)O)C=CC(O)C=C1",
        ),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let mut input = NameInput {
            name: word.into(),
            kind: Some(NameKind::Systematic),
            language: NamingLanguage::English,
        };
        let r = name_to_structure(&input).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(g.is_isomorphic_to(&r.graph).unwrap(), "{word}");
        input.kind = Some(NameKind::Preferred);
        assert!(name_to_structure(&input).is_err(), "{word}");
    }
}

#[test]
fn numbering_preserves_actual_endocyclic_bonds_under_arbitrary_storage() {
    let language = NamingLanguage::English;
    let options = NamingOptions {
        language,
        kind: NameKind::Preferred,
    };
    for &(sm, pin) in TARGETS {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let mut state = 17u64;
        for _ in 0..6 {
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, state as usize % (i + 1));
            }
            g.bonds.rotate_left(3);
            for b in &mut g.bonds {
                b.atoms.swap(0, 1);
            }
            let n = EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options)
                .unwrap_or_else(|e| panic!("{pin} {e:?}"));
            assert_eq!(n.name, pin);
        }
    }
}
#[test]
fn inferior_direction_and_spelling_do_not_lose_the_written_graph() {
    for (word, idx) in [
        ("cyclohex-5-ene-1-carboxylic acid", 0),
        ("cyclohex-02-ene-1-carboxylic acid", 0),
        ("3-chlorocyclohex-5-ene-1-carboxylic acid", 3),
        ("methyl cyclohex-5-ene-1-carboxylate", 7),
        ("cyclohex-5-ene-1,4-dicarboxamide", 10),
    ] {
        let g = smiles::parse_smiles(TARGETS[idx].0).unwrap();
        let input = NameInput {
            name: word.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        };
        let a =
            analyze_name(&input, &Default::default()).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{word}");
        assert!(a.input_requirement.is_err(), "{word}");
        assert_eq!(a.supplied.designation, None, "{word}");
    }
}

#[test]
fn a_better_closure_cannot_be_discarded_to_obtain_a_printable_pin() {
    // 1(6),2 has the lower endpoints [1,2], versus [1,5].
    for (sm, word) in [
        ("O=C(O)C1=CCCC=C1", "cyclohexa-1,5-diene-1-carboxylic acid"),
        ("N#CC1=CCCCC=C1", "cyclohepta-1,6-diene-1-carbonitrile"),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let language = NamingLanguage::English;
        let kind = NameKind::Preferred;
        assert!(structure_to_name(&g, &NamingOptions { language, kind }).is_err());
        let input = NameInput { name: word.into(), language, kind: Some(kind) };
        let a = analyze_name(&input, &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err());
        assert_eq!(a.supplied.designation, None);
    }
}
