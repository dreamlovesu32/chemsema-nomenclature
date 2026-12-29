use chemsema_nomenclature::*;

#[test]
fn equivalent_and_unequal_acid_links_select_their_actual_method() {
    let language = NamingLanguage::English;
    for (sm, pin, alt) in [
        (
            "O=C(O)C1CCC(CC2CCC(C(=O)O)CC2)CC1",
            "4,4′-methylenedi(cyclohexane-1-carboxylic acid)",
            "4-[(4-carboxycyclohexyl)methyl]cyclohexane-1-carboxylic acid",
        ),
        (
            "O=C(O)C1CCC(OC2CCC(C(=O)O)CC2)CC1",
            "4,4'-oxydi(cyclohexane-1-carboxylic acid)",
            "4-[(4-carboxycyclohexyl)oxy]cyclohexane-1-carboxylic acid",
        ),
        (
            "O=C(O)C1C(CC2CCC(C(=O)O)CC2)CCCC1",
            "2-[(4-carboxycyclohexyl)methyl]cyclohexane-1-carboxylic acid",
            "2,4′-methylenedi(cyclohexane-1-carboxylic acid)",
        ),
        (
            "O=C(O)C1C(OC2CC(C(=O)O)CC2)CCC1",
            "2-[(3-carboxycyclopentyl)oxy]cyclopentane-1-carboxylic acid",
            "2,3′-oxydi(cyclopentane-1-carboxylic acid)",
        ),
        (
            "O=C(O)C1CC(CC2CC(C(=O)O)CC2)CC1",
            "3,3′-methylenedi(cyclopentane-1-carboxylic acid)",
            "3-[(3-carboxycyclopentyl)methyl]cyclopentane-1-carboxylic acid",
        ),
        (
            "O=C(O)C1C(OC2C(C(=O)O)CC2)CC1",
            "2,2'-oxydi(cyclobutane-1-carboxylic acid)",
            "2-[(2-carboxycyclobutyl)oxy]cyclobutane-1-carboxylic acid",
        ),
    ] {
        let target = smiles::parse_smiles(sm).unwrap();
        let options = NamingOptions {
            language,
            kind: NameKind::Preferred,
        };
        for seed in 1..=6u64 {
            let mut g = target.clone();
            let mut state = seed;
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, state as usize % (i + 1));
            }
            let ids = g
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("renamed-{seed}-{}", 97 - i)))
                .collect::<std::collections::HashMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            g.bonds.reverse();
            for (i, b) in g.bonds.iter_mut().enumerate() {
                b.id = format!("edge-{seed}-{i}");
                for id in &mut b.atoms {
                    *id = ids[id].clone();
                }
                b.atoms.swap(0, 1);
            }
            for c in &mut g.components {
                c.id = format!("component-{seed}");
                for id in &mut c.atoms {
                    *id = ids[id].clone();
                }
            }
            assert_eq!(
                EnglishIupac2013GraphV2Engine
                    .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options)
                    .unwrap()
                    .name,
                pin
            );
            assert_eq!(structure_to_name(&g, &options).unwrap().name, pin);
        }
        let g = target;
        let n = structure_to_name(
            &g,
            &NamingOptions {
                language,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|e| panic!("{pin} {e:?}"));
        assert_eq!(n.name, pin);
        let section = if pin.contains("di(") {
            "P-51.3.1"
        } else {
            "P-51.3.3"
        };
        assert!(
            n.decisions.iter().any(|d| d.source_section == section),
            "{pin}"
        );
        for (word, kind) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
            let mut input = NameInput {
                name: word.into(),
                language,
                kind: Some(kind),
            };
            let p = name_to_structure(&input).unwrap_or_else(|e| panic!("{word} {e:?}"));
            assert!(g.is_isomorphic_to(&p.graph).unwrap(), "{word}");
            assert_eq!(p.canonical_name, pin);
            input.kind = Some(NameKind::Preferred);
            assert_eq!(name_to_structure(&input).is_ok(), word == pin);
        }
    }
}

#[test]
fn source_positions_keep_their_graph_without_borrowing_the_winning_direction() {
    let target = smiles::parse_smiles("OC(=O)C1C(CC2CCC(C(=O)O)CC2)CCCC1").unwrap();
    for word in [
        "4-[(2-carboxycyclohexyl)methyl]cyclohexane-1-carboxylic acid",
        "6-[(4-carboxycyclohexyl)methyl]cyclohexane-1-carboxylic acid",
        "02,4′-methylenedi(cyclohexane-1-carboxylic acid)",
    ] {
        let mut input = NameInput {
            name: word.into(),
            language: NamingLanguage::English,
            kind: None,
        };
        let p = name_to_structure(&input).unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(p.graph.is_isomorphic_to(&target).unwrap());
        input.kind = Some(NameKind::Preferred);
        assert!(name_to_structure(&input).is_err());
    }
}
