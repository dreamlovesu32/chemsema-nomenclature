use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn graph(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
        .graph
}

#[test]
fn p661133_p661135_all_source_pins_are_publicly_bidirectional() {
    for name in [
        "10-amino-10-oxodecanoic acid",
        "3-amino-3-oxopropanoic acid",
        "N-phenylformamide",
        "N-phenylacetamide",
        "N-phenylhexanamide",
        "N-methyl-N-phenylbenzamide",
        "N,4-dimethyl-N-(3-methylphenyl)benzamide",
        "3-chloro-N-(2-chlorophenyl)naphthalene-2-sulfonamide",
        "3-chloropropanamide",
        "4-chloro-N,N-dimethylbutanamide",
        "4-(pyridin-4-yl)benzamide",
        "2-chloropyridine-3-carboxamide",
        "4-methylbenzene-1,2-dicarboxamide",
        "2-hydroxybenzamide",
        "3,5-diamino-6-chloropyrazine-2-carboxamide",
        "2,2′-[ethane-1,2-diylbis(azanediyl)]di(cyclohexane-1-carboxamide)",
    ] {
        let parsed = graph(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p661133_p661134_general_forms_share_the_pin_graph() {
    for (preferred, general) in [
        ("10-amino-10-oxodecanoic acid", "9-carbamoylnonanoic acid"),
        (
            "10-amino-10-oxodecanoic acid",
            "9-(aminocarbonyl)nonanoic acid",
        ),
        ("3-amino-3-oxopropanoic acid", "malonamic acid"),
        ("N-phenylformamide", "formanilide"),
        ("N-phenylacetamide", "acetanilide"),
        ("N-phenylhexanamide", "hexananilide"),
        ("N-methyl-N-phenylbenzamide", "N-methylbenzanilide"),
        (
            "N,4-dimethyl-N-(3-methylphenyl)benzamide",
            "N,3′,4-trimethylbenzanilide",
        ),
        (
            "3-chloro-N-(2-chlorophenyl)naphthalene-2-sulfonamide",
            "2′,3-dichloronaphthalene-2-sulfonanilide",
        ),
    ] {
        // P-12.4: a direct aromatic AST and a historical alternating
        // benzene graph retain the same complete chemical structure.
        assert!(
            chemsema_nomenclature::chemistry::same_benzene_core_representation(
                &graph(preferred, NameKind::Preferred),
                &graph(general, NameKind::Systematic)
            )
            .unwrap(),
            "{preferred} / {general}"
        );
    }
}

#[test]
fn p661135_source_rejected_shortcuts_are_not_pins() {
    for name in [
        "3-chloropropionamide",
        "4-chloro-N,N-dimethylbutyramide",
        "4-(4-pyridyl)benzamide",
        "2-chloronicotinamide",
        "salicylamide",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err()
        );
    }
}

#[test]
fn anilide_source_assigns_primed_positions_to_the_n_ring_only() {
    use chemsema_nomenclature::{chemistry, english, name_to_structure, smiles};
    for (sm, pin, general) in [
        ("O=CNc1ccccc1", "N-phenylformamide", "formanilide"),
        ("CC(=O)Nc1ccccc1", "N-phenylacetamide", "acetanilide"),
        ("CCCCCC(=O)Nc1ccccc1", "N-phenylhexanamide", "hexananilide"),
        (
            "CN(C(=O)c1ccccc1)c1ccccc1",
            "N-methyl-N-phenylbenzamide",
            "N-methylbenzanilide",
        ),
        (
            "CN(C(=O)c1ccc(C)cc1)c1cc(C)ccc1",
            "N,4-dimethyl-N-(3-methylphenyl)benzamide",
            "N,3′,4-trimethylbenzanilide",
        ),
        (
            "CCC(=O)Nc1ccc(Cl)cc1",
            "N-(4-chlorophenyl)propanamide",
            "4′-chloropropananilide",
        ),
        ("CCCC(=O)Nc1ccccc1", "N-phenylbutanamide", "butananilide"),
        ("O=C(Nc1ccccc1)c1ccccc1", "N-phenylbenzamide", "benzanilide"),
        (
            "CCN(C(C)=O)c1ccccc1",
            "N-ethyl-N-phenylacetamide",
            "N-ethylacetanilide",
        ),
        (
            "O=C(Nc1cc(Cl)ccc1)c1ccc(Cl)cc1",
            "4-chloro-N-(3-chlorophenyl)benzamide",
            "3′,4-dichlorobenzanilide",
        ),
    ] {
        let mut target = smiles::parse_smiles(sm).unwrap();
        target.atoms.rotate_left(3);
        target.bonds.reverse();
        let named = chemsema_nomenclature::structure_to_name(
            &target,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, pin);
        for (word, kind) in [(general, NameKind::Systematic), (pin, NameKind::Preferred)] {
            let mut source = NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            };
            let parsed = name_to_structure(&source).unwrap_or_else(|err| panic!("{word} {err:?}"));
            assert!(
                chemistry::same_benzene_core_representation(&parsed.graph, &target).unwrap(),
                "{word}"
            );
            assert_eq!(parsed.canonical_name, pin, "{word}");
            assert!(
                parsed
                    .decisions
                    .iter()
                    .any(|d| d.source_section == "P-66.1.1.3.4"),
                "{word}"
            );
            if word == general {
                assert!(
                    english::organic_parser::parse_organic_name(word)
                        .unwrap()
                        .unwrap()
                        .ast
                        .general_form
                );
                source.kind = Some(NameKind::Preferred);
                assert!(name_to_structure(&source).is_err());
            }
        }
    }
}

#[test]
fn differentiated_fused_parent_and_phenyl_positions() {
    use chemsema_nomenclature::{name_to_structure, smiles, structure_to_name};
    for (sm, pin, general) in [
        (
            "Clc1c(S(=O)(=O)Nc2ccccc2Cl)cc2ccccc2c1",
            "3-chloro-N-(2-chlorophenyl)naphthalene-2-sulfonamide",
            "2′,3-dichloronaphthalene-2-sulfonanilide",
        ),
        (
            "Fc1c(S(=O)(=O)Nc2ccccc2F)cc2ccccc2c1",
            "3-fluoro-N-(2-fluorophenyl)naphthalene-2-sulfonamide",
            "2′,3-difluoronaphthalene-2-sulfonanilide",
        ),
    ] {
        let mut target = smiles::parse_smiles(sm).unwrap();
        for i in [1, 5, 8] {
            target.atoms.swap(i, 2 * i + 1);
            target.bonds.rotate_left(i);
            let n = structure_to_name(
                &target,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
            assert_eq!(n.name, pin);
        }
        for (word, kind) in [(general, NameKind::Systematic), (pin, NameKind::Preferred)] {
            let mut source = NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            };
            let parsed = name_to_structure(&source).unwrap();
            assert_eq!(parsed.canonical_name, pin);
            assert_eq!(parsed.kind, NameKind::Preferred);
            if word == general {
                source.kind = Some(NameKind::Preferred);
                assert!(name_to_structure(&source).is_err());
            }
        }
    }
}
#[test]
fn anilide_source_rejects_wrong_roles_without_losing_numbered_isomers() {
    use chemsema_nomenclature::{chemistry, name_to_structure, smiles};
    for (name, sm) in [
        ("5′-chlorobenzanilide", "O=C(Nc1cc(Cl)ccc1)c1ccccc1"),
        ("3′-chlorobenzanilide", "O=C(Nc1cc(Cl)ccc1)c1ccccc1"),
        ("3-chlorobenzanilide", "O=C(Nc1ccccc1)c1cc(Cl)ccc1"),
    ] {
        let mut input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: None,
        };
        let parsed = name_to_structure(&input).unwrap();
        assert!(
            chemistry::same_benzene_core_representation(
                &parsed.graph,
                &smiles::parse_smiles(sm).unwrap()
            )
            .unwrap()
        );
        input.kind = Some(NameKind::Systematic);
        assert_eq!(name_to_structure(&input).is_ok(), !name.starts_with('5'));
    }
    for name in [
        "hexanilide",
        "1′-chlorobenzanilide",
        "7′-chloroacetanilide",
        "2′,4′-chloroacetanilide",
        "N,N-dimethylacetanilide",
        "3′,3′-dichlorobenzanilide",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic)
            })
            .is_err(),
            "{name}"
        );
    }
}

#[test]
fn mixed_halo_order_uses_the_whole_child_prefix() {
    use chemsema_nomenclature::{name_to_structure, smiles, structure_to_name};
    for (sm, pin) in [
        (
            "Fc1c(S(=O)(=O)Nc2ccccc2Cl)cc2ccccc2c1",
            "N-(2-chlorophenyl)-3-fluoronaphthalene-2-sulfonamide",
        ),
        (
            "Clc1c(S(=O)(=O)Nc2ccccc2F)cc2ccccc2c1",
            "3-chloro-N-(2-fluorophenyl)naphthalene-2-sulfonamide",
        ),
    ] {
        let target = smiles::parse_smiles(sm).unwrap();
        let options = NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        };
        assert_eq!(structure_to_name(&target, &options).unwrap().name, pin);
        let source = NameInput {
            name: pin.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        };
        assert_eq!(name_to_structure(&source).unwrap().canonical_name, pin);
    }
}

#[test]
fn amic_sources_keep_the_amide_carbon_on_the_correct_side_of_the_parent_boundary() {
    use chemsema_nomenclature::{
        chemistry, english::organic_parser, name_to_structure, smiles, structure_to_name,
    };
    let mut failures = vec![];
    for (sm, pin, source) in [
        (
            "O=C(O)c1ccc(C(=O)N(C)C)cc1",
            "4-(dimethylcarbamoyl)benzoic acid",
            "N,N-dimethylterephthalamic acid",
        ),
        (
            "O=C(O)c1ccc(C(=O)N(C)C)cc1",
            "4-(dimethylcarbamoyl)benzoic acid",
            "4-[(dimethylamino)carbonyl]benzoic acid",
        ),
        (
            "O=C(O)c1c(C(=O)N)c(Br)ccc1",
            "3-bromo-2-carbamoylbenzoic acid",
            "2-(aminocarbonyl)-3-bromobenzoic acid",
        ),
        (
            "O=C(O)c1cccc(C(=O)N)c1",
            "3-carbamoylbenzoic acid",
            "isophthalamic acid",
        ),
        (
            "O=C(O)c1ccccc1C(=O)N",
            "2-carbamoylbenzoic acid",
            "phthalamic acid",
        ),
        (
            "O=C(O)c1ccc(C(=O)Nc2ccccc2)cc1",
            "4-(phenylcarbamoyl)benzoic acid",
            "terephthalanilic acid",
        ),
        (
            "NC(=O)CC(=O)O",
            "3-amino-3-oxopropanoic acid",
            "malonamic acid",
        ),
        (
            "NC(=O)CCC(=O)O",
            "4-amino-4-oxobutanoic acid",
            "succinamic acid",
        ),
        (
            "NC(=O)CCCC(=O)O",
            "5-amino-5-oxopentanoic acid",
            "glutaramic acid",
        ),
        (
            "O=C(O)CCCC(=O)Nc1ccccc1",
            "5-anilino-5-oxopentanoic acid",
            "glutaranilic acid",
        ),
        (
            "O=C(O)CCC(=O)Nc1ccccc1",
            "4-anilino-4-oxobutanoic acid",
            "succinanilic acid",
        ),
        (
            "O=C(O)CC(=O)Nc1ccccc1",
            "3-anilino-3-oxopropanoic acid",
            "malonanilic acid",
        ),
        (
            "O=C(O)CCCC(=O)Nc1ccc(Cl)cc1",
            "5-(4-chloroanilino)-5-oxopentanoic acid",
            "4′-chloroglutaranilic acid",
        ),
        (
            "CN(C)C(=O)CCC(=O)O",
            "4-(dimethylamino)-4-oxobutanoic acid",
            "N,N-dimethylsuccinamic acid",
        ),
        (
            "O=C(O)CCCC(=O)Nc1ccccc1",
            "5-anilino-5-oxopentanoic acid",
            "N-phenylglutaramic acid",
        ),
        (
            "O=C(O)CCCC(=O)Nc1ccccc1",
            "5-anilino-5-oxopentanoic acid",
            "4-(phenylcarbamoyl)butanoic acid",
        ),
        (
            "O=C(O)CCCC(=O)Nc1ccccc1",
            "5-anilino-5-oxopentanoic acid",
            "5-oxo-5-(phenylamino)pentanoic acid",
        ),
        (
            "NC(=O)CCC(=O)O",
            "4-amino-4-oxobutanoic acid",
            "3-carbamoylpropanoic acid",
        ),
        (
            "NC(=O)CCC(=O)O",
            "4-amino-4-oxobutanoic acid",
            "3-(aminocarbonyl)propanoic acid",
        ),
        (
            "NC(=O)CC(=O)O",
            "3-amino-3-oxopropanoic acid",
            "carbamoylacetic acid",
        ),
        (
            "NC(=O)CC(=O)O",
            "3-amino-3-oxopropanoic acid",
            "(aminocarbonyl)acetic acid",
        ),
        (
            "NC(=O)CCCCCCCCC(=O)O",
            "10-amino-10-oxodecanoic acid",
            "9-carbamoylnonanoic acid",
        ),
        (
            "NC(=O)CCCCCCCCC(=O)O",
            "10-amino-10-oxodecanoic acid",
            "9-(aminocarbonyl)nonanoic acid",
        ),
    ] {
        let target = smiles::parse_smiles(sm).unwrap();
        let parsed = organic_parser::parse_organic_name(source);
        match parsed {
            Ok(Some(p))
                if p.ast.general_form
                    && !p.ast.unqualified_syntax
                    && chemistry::same_benzene_core_representation(&p.graph, &target).unwrap() => {}
            v => {
                failures.push(format!("{source} AST {v:?}"));
                continue;
            }
        }
        let mut input = NameInput {
            name: source.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        match name_to_structure(&input) {
            Ok(p)
                if p.canonical_name == pin
                    && chemistry::same_benzene_core_representation(&p.graph, &target).unwrap() => {}
            v => {
                failures.push(format!("{source} public {v:?}"));
                continue;
            }
        }
        input.kind = Some(NameKind::Preferred);
        assert!(name_to_structure(&input).is_err(), "{source}");
        let named = structure_to_name(
            &target,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, pin);
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn anilic_acid_at_the_oxalic_boundary() {
    use chemsema_nomenclature::{chemistry, name_to_structure, smiles, structure_to_name};
    let target = smiles::parse_smiles("O=C(O)C(=O)Nc1ccccc1").unwrap();
    let pin = "anilino(oxo)acetic acid";
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let named = structure_to_name(&target, &options).unwrap();
    assert_eq!(named.name, pin);
    assert!(
        named
            .decisions
            .iter()
            .any(|d| d.source_section == "P-65.1.6.2")
    );
    for (word, kind) in [
        (pin, NameKind::Preferred),
        ("oxalanilic acid", NameKind::Systematic),
        ("N-phenyloxamic acid", NameKind::Systematic),
    ] {
        let mut input = NameInput {
            name: word.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        };
        let parsed = name_to_structure(&input).unwrap_or_else(|err| panic!("{word} {err:?}"));
        assert_eq!(parsed.canonical_name, pin);
        assert!(chemistry::same_benzene_core_representation(&target, &parsed.graph).unwrap());
        if kind == NameKind::Systematic {
            input.kind = Some(NameKind::Preferred);
            assert!(name_to_structure(&input).is_err(), "{word}");
        }
    }
}

#[test]
fn amic_grammar_requires_a_retained_parent_and_valid_n_and_ring_sites() {
    use chemsema_nomenclature::name_to_structure;
    for name in [
        "oxalamic acid",
        "butanedioamic acid",
        "1′-chloroglutaranilic acid",
        "2-chloroglutaranilic acid",
        "N,N-dimethylglutaranilic acid",
        "N,N,N-trimethylsuccinamic acid",
        "5′-chloroglutaranilic acid",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic)
            })
            .is_err(),
            "{name}"
        );
    }
}

#[test]
fn nitro_phenyl_amide_keeps_both_oxygens_and_charge_roles() {
    use chemsema_nomenclature::{
        chemistry, english::organic_parser, name_to_structure, smiles, structure_to_name,
    };
    for (sm, pin, source) in [
        (
            "O=C(O)c1ccccc1C(=O)Nc1ccc([N+](=O)[O-])cc1",
            "2-[(4-nitrophenyl)carbamoyl]benzoic acid",
            "N-(4-nitrophenyl)phthalamic acid",
        ),
        (
            "O=C(O)c1ccccc1C(=O)Nc1ccc([N+](=O)[O-])cc1",
            "2-[(4-nitrophenyl)carbamoyl]benzoic acid",
            "4′-nitrophthalanilic acid",
        ),
        (
            "O=C(O)c1ccc(C(=O)Nc2cc([N+]([O-])=O)ccc2)cc1",
            "4-[(3-nitrophenyl)carbamoyl]benzoic acid",
            "3′-nitroterephthalanilic acid",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let opts = NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        };
        for seed in [1, 5, 11] {
            g.atoms.swap(seed, seed + 2);
            g.bonds.rotate_right(seed);
            let named = structure_to_name(&g, &opts).unwrap_or_else(|err| panic!("{sm} {err:?}"));
            assert_eq!(named.name, pin);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|d| d.source_section == "P-65.1.6.2")
            );
        }
        for (word, kind) in [(source, NameKind::Systematic), (pin, NameKind::Preferred)] {
            let direct = organic_parser::parse_organic_name(word)
                .unwrap_or_else(|err| panic!("{word} {err:?}"))
                .expect(word);
            assert!(chemistry::same_benzene_core_representation(&g, &direct.graph).unwrap());
            let input = NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            };
            let parsed = name_to_structure(&input).unwrap_or_else(|err| panic!("{word} {err:?}"));
            assert_eq!(parsed.canonical_name, pin);
            assert!(chemistry::same_benzene_core_representation(&g, &parsed.graph).unwrap());
        }
        let anion = g.atoms.iter_mut().find(|a| a.formal_charge == -1).unwrap();
        anion.formal_charge = 0;
        anion.implicit_hydrogens = 1;
        assert!(!structure_to_name(&g, &opts).is_ok_and(|r| r.name == pin));
    }
}

#[test]
fn aryl_amide_positions_are_bonds_not_storage_offsets() {
    use chemsema_nomenclature::{name_to_structure, smiles, structure_to_name};
    for (sm, pin, alt) in [
        (
            "n1ccc(-c2ccc(C(N)=O)cc2)cc1",
            "4-(pyridin-4-yl)benzamide",
            "4-(4-pyridyl)benzamide",
        ),
        ("n1c(Cl)c(C(N)=O)ccc1", "2-chloropyridine-3-carboxamide", ""),
        (
            "NC(=O)c1c(C(N)=O)cc(C)cc1",
            "4-methylbenzene-1,2-dicarboxamide",
            "4-methylphthalamide",
        ),
        ("NC(=O)c1ccccc1O", "2-hydroxybenzamide", ""),
        (
            "n1c(C(N)=O)c(N)nc(N)c1Cl",
            "3,5-diamino-6-chloropyrazine-2-carboxamide",
            "",
        ),
        (
            "NC(=O)c1nc(N)nc(N)c1Cl",
            "2,6-diamino-5-chloropyrimidine-4-carboxamide",
            "",
        ),
        ("NC(=O)c1ccc(Br)nn1", "6-bromopyridazine-3-carboxamide", ""),
        (
            "NC(=O)c1cccc(-c2ccccn2)c1",
            "3-(pyridin-2-yl)benzamide",
            "3-(2-pyridyl)benzamide",
        ),
        (
            "NC(=O)c1ccc(F)c(C(N)=O)c1",
            "4-fluorobenzene-1,3-dicarboxamide",
            "",
        ),
        ("NC(=O)c1ccc(Cl)cc1O", "4-chloro-2-hydroxybenzamide", ""),
    ] {
        let mut target = smiles::parse_smiles(sm).unwrap();
        target.atoms.swap(2, 6);
        target.atoms.rotate_left(4);
        target.bonds.reverse();
        let opts = NamingOptions {
            kind: NameKind::Preferred,
            language: NamingLanguage::English,
        };
        let named = structure_to_name(&target, &opts).unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(named.name, pin, "{sm}");
        assert!(
            named
                .decisions
                .iter()
                .any(|d| d.source_section.contains("P-66.1.1.3.5"))
        );
        for word in [pin, alt].into_iter().filter(|x| !x.is_empty()) {
            let mut input = NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(if word == pin {
                    NameKind::Preferred
                } else {
                    NameKind::Systematic
                }),
            };
            let got = name_to_structure(&input).unwrap_or_else(|e| panic!("{word} {e:?}"));
            assert_eq!(got.canonical_name, pin);
            assert!(target.is_isomorphic_to(&got.graph).unwrap(), "{word}");
            if word != pin {
                input.kind = Some(NameKind::Preferred);
                assert!(name_to_structure(&input).is_err(), "{word}")
            }
        }
    }
}

#[test]
fn identical_ring_ports_require_matching_distances() {
    use chemsema_nomenclature::{smiles, structure_to_name};
    let opts = NamingOptions {
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
    };
    for (sm, pin) in [
        (
            "NC(=O)C1C(NCCNC2CCCCC2C(N)=O)CCCC1",
            "2,2′-[ethane-1,2-diylbis(azanediyl)]di(cyclohexane-1-carboxamide)",
        ),
        (
            "NC(=O)C1CC(NCCCNC2CCC(C(N)=O)C2)CC1",
            "3,3′-[propane-1,3-diylbis(azanediyl)]di(cyclopentane-1-carboxamide)",
        ),
        (
            "NC(=O)C1CCC(NCCCCNC2CCC(C(N)=O)CC2)CC1",
            "4,4′-[butane-1,4-diylbis(azanediyl)]di(cyclohexane-1-carboxamide)",
        ),
    ] {
        let mut target = smiles::parse_smiles(sm).unwrap();
        target.atoms.swap(2, 6);
        target.atoms.rotate_left(4);
        target.bonds.reverse();
        let named = structure_to_name(&target, &opts).unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(named.name, pin);
        assert!(
            target
                .is_isomorphic_to(&graph(pin, NameKind::Preferred))
                .unwrap()
        );
    }
    for sm in [
        "NC(=O)C1C(NCCNC2CCCC(C(N)=O)C2)CCCC1",
        "NC(=O)C1C(NCCNC2CCCC2C(N)=O)CCCC1",
    ] {
        let target = smiles::parse_smiles(sm).unwrap();
        if let Ok(result) = structure_to_name(&target, &opts) {
            assert!(
                !result.name.contains("diylbis(azanediyl)]di(cyclo"),
                "{sm} {result:?}"
            )
        }
    }
}
