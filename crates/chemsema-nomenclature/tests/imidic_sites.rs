use chemsema_nomenclature::*;
#[test]
fn actual_imidic_sites_and_n_ligands() {
    for (sm, pin, alt) in [
        (
            "O=C(O)c1cccc(C(=N)O)c1",
            "3-(C-hydroxycarbonimidoyl)benzoic acid",
            "",
        ),
        (
            "O=C(O)C1CCC(C(=NN)O)CC1",
            "4-(C-hydroxycarbonohydrazonoyl)cyclohexane-1-carboxylic acid",
            "",
        ),
        (
            "O=C(O)CCCCC(=NO)O",
            "6-hydroxy-6-(hydroxyimino)hexanoic acid",
            "5-(C,N-dihydroxycarbonimidoyl)pentanoic acid",
        ),
        (
            "CCCCCCCCCCCCCCCC(=N)O",
            "hexadecanimidic acid",
            "palmitimidic acid",
        ),
        ("C(=N)O", "methanimidic acid", "formimidic acid"),
        ("CCCCCC(=N)O", "hexanimidic acid", ""),
        (
            "CCC(=NN)O",
            "propanehydrazonic acid",
            "propionohydrazonic acid",
        ),
        (
            "c1ccccc1C(=N)O",
            "benzenecarboximidic acid",
            "benzimidic acid",
        ),
        (
            "c1ccccc1C(=NO)O",
            "N-hydroxybenzenecarboximidic acid",
            "benzohydroximic acid",
        ),
        (
            "c1ccccc1C(=NN)O",
            "benzenecarbohydrazonic acid",
            "benzohydrazonic acid",
        ),
        ("C1CCCC1C(=NN)O", "cyclopentanecarbohydrazonic acid", ""),
        ("N=C(O)CCC(=N)O", "butanediimidic acid", "succinimidic acid"),
        (
            "NN=C(O)CCCC(=NN)O",
            "pentanedihydrazonic acid",
            "glutarohydrazonic acid",
        ),
        (
            "ON=C(O)c1ccc(C(=NO)O)cc1",
            "N1,N′4-dihydroxybenzene-1,4-dicarboximidic acid",
            "terephthalohydroximic acid",
        ),
        (
            "N=C(O)c1cccc(C(=N)O)c1",
            "benzene-1,3-dicarboximidic acid",
            "isophthalimidic acid",
        ),
        ("ClCCC(=N)O", "3-chloropropanimidic acid", ""),
        (
            "ON=C(O)CCC(=NO)O",
            "N1,N4-dihydroxybutanediimidic acid",
            "butanedihydroximic acid",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(2);
        g.bonds.reverse();
        let language = NamingLanguage::English;
        let n = structure_to_name(
            &g,
            &NamingOptions {
                language,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(n.name, pin);
        for (name, k) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
            if name.is_empty() {
                continue;
            }
            let mut input = NameInput {
                name: name.into(),
                language,
                kind: Some(k),
            };
            let a = name_to_structure_with_context(&input, NameInterpretationContext::Molecular)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert!(g.is_isomorphic_to(&a.graph).unwrap(), "{name}");
            assert_eq!(a.canonical_name, pin);
            if name == alt {
                input.kind = Some(NameKind::Preferred);
                assert!(name_to_structure(&input).is_err(), "{name}");
            }
        }
    }
}

#[test]
fn actual_imidic_open_sites_preserve_their_electronic_role() {
    use graph::*;
    let language = NamingLanguage::English;
    for (sm, pin, alt) in [
        (
            "C1(C)(C=NN)CCCC1",
            "1-methylcyclopentane-1-carbohydrazonoyl",
            "",
        ),
        ("CCCCCCCCCCCCCCCC=N", "hexadecanimidoyl", "palmitimidoyl"),
        ("C=NN", "methanehydrazonoyl", "formohydrazonoyl"),
        ("CC=NN", "ethanehydrazonoyl", "acetohydrazonoyl"),
        ("C=CC=NN", "prop-2-enehydrazonoyl", "acrylohydrazonoyl"),
        (
            "c1ccccc1C=NO",
            "N-hydroxybenzenecarboximidoyl",
            "benzenecarbohydroximoyl",
        ),
        ("C1CCCC1C=N", "cyclopentanecarboximidoyl", ""),
        (
            "c1ccccc1C=NN",
            "benzenecarbohydrazonoyl",
            "benzohydrazonoyl",
        ),
        ("CCCC=NO", "N-hydroxybutanimidoyl", "butanohydroximoyl"),
    ] {
        for context in [
            NameInterpretationContext::Substituent,
            NameInterpretationContext::Molecular,
        ] {
            let mut g = smiles::parse_smiles(sm).unwrap();
            let c = g
                .bonds
                .iter()
                .find(|b| {
                    b.kind == BondKind::Double
                        && g.atoms
                            .iter()
                            .any(|a| a.atomic_number == 7 && b.atoms.contains(&a.id))
                })
                .unwrap();
            let atom = g
                .atoms
                .iter_mut()
                .find(|a| a.atomic_number == 6 && c.atoms.contains(&a.id))
                .unwrap();
            atom.implicit_hydrogens -= 1;
            let id = atom.id.clone();
            if context == NameInterpretationContext::Molecular {
                atom.radical = RadicalState::Doublet;
            } else {
                g.set_free_valence_topology(FreeValenceTopologyV1 {
                    sites: vec![FreeValenceSiteV1 {
                        atom: id,
                        order: FreeValenceOrderV1::Single,
                    }],
                })
                .unwrap();
            }
            g.atoms.reverse();
            g.bonds.reverse();
            let n = structure_to_name_with_context(
                &g,
                &NamingOptions {
                    language,
                    kind: NameKind::Preferred,
                },
                context,
            )
            .unwrap_or_else(|e| panic!("{sm}: {e:?}"));
            assert_eq!(n.name, pin);
            for (source, k) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
                if source.is_empty() {
                    continue;
                }
                let mut input = NameInput {
                    name: source.into(),
                    language,
                    kind: Some(k),
                };
                let a = name_to_structure_with_context(&input, context)
                    .unwrap_or_else(|e| panic!("{source}: {e:?}"));
                assert!(g.is_isomorphic_to(&a.graph).unwrap(), "{source}");
                if source == alt {
                    input.kind = Some(NameKind::Preferred);
                    assert!(name_to_structure_with_context(&input, context).is_err());
                }
            }
        }
    }
}
#[test]
fn actual_imidic_wrong_sites_do_not_qualify() {
    for word in [
        "N1,N3-dihydroxybutanediimidic acid",
        "N-hydroxybutanediimidic acid",
        "N1,N4-dihydroxybenzene-1,4-dicarboximidic acid",
        "N1,N′4-dihydroxybenzene-1,3-dicarboximidic acid",
        "N-hydroxy-N-hydroxyethanimidic acid",
        "N1,N′4-dihydroxybutanediimidic acid",
        "5-(C-hydroxycarbonimidoyl)benzoic acid",
        "3-(C-hydroxycarbonimidoyl)cyclopentanecarboxylic acid",
        "hexaneimidic acid",
        "aceticimidic acid",
    ] {
        let input = NameInput {
            name: word.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        };
        assert!(
            name_to_structure_with_context(&input, NameInterpretationContext::Molecular).is_err(),
            "{word}"
        );
    }
}

#[test]
fn oxygen_ester_ports_share_imidic_suffix_and_organyl_roles() {
    let language = NamingLanguage::English;
    for (sm, pin, alias) in [
        ("CC(=N)OC", "methyl ethanimidate", "methyl acetimidate"),
        (
            "CCC(=NN)OCC",
            "ethyl propanehydrazonate",
            "ethyl propionohydrazonate",
        ),
        ("CCCC(=N)OCC", "ethyl butanimidate", "ethyl butyrimidate"),
        (
            "CCCC(=NN)OC",
            "methyl butanehydrazonate",
            "methyl butyrohydrazonate",
        ),
        (
            "N=C(OCC)c1ccccc1",
            "ethyl benzenecarboximidate",
            "ethyl benzimidate",
        ),
        ("CC(=N)OC(C)C", "propan-2-yl ethanimidate", ""),
        ("ClCCC(=N)OC", "methyl 3-chloropropanimidate", ""),
        ("CC(=NN)Oc1ccccc1", "phenyl ethanehydrazonate", ""),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(2);
        g.bonds.reverse();
        let n = structure_to_name(
            &g,
            &NamingOptions {
                language,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|e| panic!("{pin}: {e:?}"));
        assert_eq!(n.name, pin);
        assert!(
            n.decisions
                .iter()
                .any(|d| d.source_section == "P-65.6.3.3.7.1")
        );
        for word in [pin, alias].into_iter().filter(|s| !s.is_empty()) {
            let input = NameInput {
                name: word.into(),
                language,
                kind: Some(NameKind::Preferred),
            };
            let a = analyze_name(&input, &Default::default())
                .unwrap_or_else(|e| panic!("{word}: {e:?}"));
            assert_eq!(a.input_requirement.is_ok(), word == pin, "{word}");
            assert_eq!(a.supplied.general_use, Some(true), "{word}");
            assert_eq!(a.parsed.canonical_name, pin);
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{word}");
        }
    }
}
