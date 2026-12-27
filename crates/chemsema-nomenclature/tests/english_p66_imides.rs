use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn parse(name: &str, kind: NameKind) -> chemsema_nomenclature::NameParseResult {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
}

#[test]
fn p662_all_displayed_pins_round_trip_through_public_apis() {
    for name in [
        "pyrrolidine-2,5-dione",
        "1H-pyrrole-2,5-dione",
        "1-bromopyrrolidine-2,5-dione",
        "hexahydro-1H-isoindole-1,3(2H)-dione",
        "2-phenyl-1H-isoindole-1,3(2H)-dione",
        "1,3-oxazetidine-2,4-dione",
        "7-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-1-carboxylic acid",
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-66.2"))
        );
    }
}

#[test]
fn p662_general_names_reconstruct_the_same_source_graphs() {
    for (general, preferred) in [
        ("succinimide", "pyrrolidine-2,5-dione"),
        ("pyrrole-2,5-dione", "1H-pyrrole-2,5-dione"),
        (
            "hexahydro-2H-isoindole-1,3-dione",
            "hexahydro-1H-isoindole-1,3(2H)-dione",
        ),
        (
            "cyclohexane-1,2-dicarboximide",
            "hexahydro-1H-isoindole-1,3(2H)-dione",
        ),
        (
            "2-phenyl-2H-isoindole-1,3-dione",
            "2-phenyl-1H-isoindole-1,3(2H)-dione",
        ),
        ("N-phenylphthalimide", "2-phenyl-1H-isoindole-1,3(2H)-dione"),
        (
            "7-phthalimido-1-naphthoic acid",
            "7-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-1-carboxylic acid",
        ),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(
            general_graph
                .is_isomorphic_to(&preferred_graph)
                .unwrap_or_else(|error| panic!("{general}: {error}"))
        );
    }
}

#[test]
fn p662_imide_prefix_is_an_open_nitrogen_valence_and_round_trips() {
    for (name, kind) in [
        ("2,5-dioxopyrrolidin-1-yl", NameKind::Preferred),
        ("succinimido", NameKind::Systematic),
    ] {
        let parsed = parse(name, kind);
        let topology = parsed.graph.free_valence_topology().unwrap();
        assert_eq!(topology.sites.len(), 1);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-66.2.2")
        );
    }
}

#[test]
fn p662_rejects_the_source_prohibited_n_succinimide_substitution_name() {
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "N-bromosuccinimide".into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_err();
        assert!(format!("{error:?}").contains("P-66.2.1"));
    }
}

#[test]
fn p662_generated_acyclic_and_cyclic_families_use_the_public_engine() {
    // P-66.2.1: acyclic imides are N-acyl primary amides. This example is
    // reviewer-created rather than copied from the displayed source set.
    let acyclic = "N-propanoylpentanamide";
    let parsed = parse(acyclic, NameKind::Preferred);
    let named = EnglishIupac2013Engine
        .name_graph(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
    assert_eq!(named.name, acyclic);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section.starts_with("P-66.2.1"))
    );

    // P-66.2.1-.2: the same pseudoketone vocabulary controls the cyclic
    // imide and its N-dehydrogenated prefix.
    for name in [
        "piperidine-2,6-dione",
        "2,6-dioxopiperidin-1-yl",
        "azonane-2,9-dione",
        "2,10-dioxoazecan-1-yl",
        "1-chloroazepane-2,7-dione",
        // P-66.2.1/P-29: reviewer-created generalizations of the source's
        // numbered ring-N substitution rule.  These exercise both an
        // aromatic and a branched acyclic P-29 substituent graph.
        "1-phenylpyrrolidine-2,5-dione",
        "1-(propan-2-yl)piperidine-2,6-dione",
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(named.name, name);
    }
}

#[test]
fn actual_cyclic_imides_choose_the_complete_direction() {
    use chemsema_nomenclature::{analyze_name, english::general::NameDesignation as D, smiles};
    for (smiles, expected) in [
        ("O=C1NC(=O)CC1", "pyrrolidine-2,5-dione"),
        ("O=C1N(c2ccccc2)C(=O)CC1", "1-phenylpyrrolidine-2,5-dione"),
        (
            "O=C1N(C(C)C)C(=O)CCC1",
            "1-(propan-2-yl)piperidine-2,6-dione",
        ),
        ("O=C1N(Br)C(=O)CC1", "1-bromopyrrolidine-2,5-dione"),
        ("O=C1NC(=O)C(C)C1", "3-methylpyrrolidine-2,5-dione"),
        (
            "O=C1N(C)C(=O)CC1Cl",
            "3-chloro-1-methylpyrrolidine-2,5-dione",
        ),
        (
            "O=C1NC(=O)C(Cl)C1Br",
            "3-bromo-4-chloropyrrolidine-2,5-dione",
        ),
        ("O=C1NC(=O)CC(O)C1", "4-hydroxypiperidine-2,6-dione"),
        ("O=C1N(CC)C(=O)CCCCC1", "1-ethylazocane-2,8-dione"),
        ("O=C1NC(=O)CCCCCCCC1", "1-azacycloundecane-2,11-dione"),
        (
            "O=C1N(F)C(=O)CCCCCCCCCC1",
            "1-fluoro-1-azacyclotridecane-2,13-dione",
        ),
    ] {
        let mut target = smiles::parse_smiles(smiles).unwrap();
        for _ in 0..2 {
            let named = EnglishIupac2013Engine
                .name_graph(
                    &target,
                    &NamingOptions {
                        kind: NameKind::Preferred,
                        language: NamingLanguage::English,
                    },
                )
                .unwrap_or_else(|e| panic!("{smiles}: {e:?}"));
            assert_eq!(named.name, expected);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|d| d.source_section.starts_with("P-66.2.1"))
            );
            target.atoms.rotate_left(2);
            target.atoms[1..].reverse();
            target.bonds.reverse();
        }
        let input = NameInput {
            name: expected.into(),
            kind: Some(NameKind::Preferred),
            language: NamingLanguage::English,
        };
        let a = analyze_name(&input, &Default::default())
            .unwrap_or_else(|e| panic!("{expected}: {e:?}"));
        assert_eq!(a.supplied.designation, Some(D::Preferred), "{expected}");
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert!(
            parse(expected, NameKind::Preferred)
                .graph
                .is_isomorphic_to(&target)
                .unwrap()
        );
    }
}

#[test]
fn imide_sources_do_not_borrow_selected_numbering() {
    use chemsema_nomenclature::{analyze_name, english::general::NameDesignation as D, smiles};
    for (name, sm, d) in [
        ("succinimide", "O=C1NC(=O)CC1", Some(D::GeneralSystematic)),
        (
            "4-bromo-3-chloropyrrolidine-2,5-dione",
            "O=C1NC(=O)C(Cl)C1Br",
            None,
        ),
        ("4-methylpyrrolidine-2,5-dione", "O=C1NC(=O)C(C)C1", None),
    ] {
        let input = NameInput {
            name: name.into(),
            kind: Some(NameKind::Preferred),
            language: NamingLanguage::English,
        };
        let a =
            analyze_name(&input, &Default::default()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(a.supplied.designation, d, "{name}");
        assert!(a.input_requirement.is_err());
        assert!(
            a.parsed
                .graph
                .is_isomorphic_to(&smiles::parse_smiles(sm).unwrap())
                .unwrap()
        );
    }
}

#[test]
fn fused_parent_has_independent_acid_and_imide_sites() {
    use chemsema_nomenclature::{analyze_name, english::general::NameDesignation as D, smiles};
    for (sm, word) in [
        (
            "O=C(O)c1ccc(N3C(=O)CCC3=O)c2ccccc12",
            "4-(2,5-dioxopyrrolidin-1-yl)naphthalene-1-carboxylic acid",
        ),
        (
            "O=C(O)c1cc(N3C(=O)CCC3=O)cc2ccccc12",
            "3-(2,5-dioxopyrrolidin-1-yl)naphthalene-1-carboxylic acid",
        ),
        (
            "O=C(O)c1cccc2cc(N3C(=O)c4ccccc4C3=O)ccc12",
            "6-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-1-carboxylic acid",
        ),
        (
            "O=C(O)c1cccc2ccc(N3C(=O)c4ccccc4C3=O)cc12",
            "7-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-1-carboxylic acid",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(4);
        g.bonds.reverse();
        let opts = NamingOptions {
            kind: NameKind::Preferred,
            language: NamingLanguage::English,
        };
        let named = EnglishIupac2013Engine
            .name_graph(&g, &opts)
            .unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert_eq!(named.name, word);
        let report = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(opts.kind),
                language: opts.language,
            },
            &Default::default(),
        )
        .unwrap();
        assert_eq!(report.supplied.designation, Some(D::Preferred));
        assert!(report.input_requirement.is_ok());
        let reconstructed = EnglishIupac2013Engine
            .name_graph(&report.parsed.graph, &opts)
            .unwrap();
        assert_eq!(reconstructed.name, word);
    }
    for (name, d) in [
        ("7-phthalimido-1-naphthoic acid", Some(D::GeneralSystematic)),
        (
            "6-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-4-carboxylic acid",
            None,
        ),
    ] {
        let report = analyze_name(
            &NameInput {
                name: name.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            },
            &Default::default(),
        )
        .unwrap();
        assert_eq!(report.supplied.designation, d);
        assert!(report.input_requirement.is_err());
        assert_eq!(
            report.parsed.canonical_name,
            "7-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)naphthalene-1-carboxylic acid"
        );
    }
}

#[test]
fn residual_ring_bond_survives_suffix_operations() {
    use chemsema_nomenclature::{analyze_name, english::general::NameDesignation as D, smiles};
    for (sm, word) in [
        ("O=C1OC(=O)C=C1", "furan-2,5-dione"),
        ("O=C1OC(=O)C=C1Br", "3-bromofuran-2,5-dione"),
        ("O=C1OC(=O)C(Cl)=C1Br", "3-bromo-4-chlorofuran-2,5-dione"),
        ("O=C1OC(=O)C(C)=C1C", "dimethylfuran-2,5-dione"),
        ("O=C1NC(=O)C=C1", "1H-pyrrole-2,5-dione"),
        ("ON1C(=O)C=CC1=O", "1-hydroxy-1H-pyrrole-2,5-dione"),
        ("NC1C(=O)NCCCC1", "3-aminoazepan-2-one"),
        ("O=C1N(C)C(=O)C=C1", "1-methyl-1H-pyrrole-2,5-dione"),
        ("O=C1NC(=O)C=C1Cl", "3-chloro-1H-pyrrole-2,5-dione"),
        (
            "O=C1N(CC)C(=O)C(Br)=C1Cl",
            "3-bromo-4-chloro-1-ethyl-1H-pyrrole-2,5-dione",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(3);
        g.bonds.reverse();
        let opts = NamingOptions {
            kind: NameKind::Preferred,
            language: NamingLanguage::English,
        };
        let named = EnglishIupac2013Engine
            .name_graph(&g, &opts)
            .unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert_eq!(named.name, word);
        let report = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(opts.kind),
                language: opts.language,
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert_eq!(report.supplied.designation, Some(D::Preferred), "{word}");
        assert!(report.parsed.graph.is_isomorphic_to(&g).unwrap(), "{word}");
        assert!(
            parse(word, NameKind::Preferred)
                .graph
                .is_isomorphic_to(&g)
                .unwrap()
        );
    }
    for (sm, word, d) in [
        (
            "O=C1NC(=O)C=C1",
            "pyrrole-2,5-dione",
            Some(D::GeneralSystematic),
        ),
        (
            "O=C1OC(=O)CC1",
            "3,4-dihydrofuran-2,5-dione",
            Some(D::GeneralSystematic),
        ),
        (
            "O=C1OC(=O)C(C)C1",
            "3-methyl-3,4-dihydrofuran-2,5-dione",
            Some(D::GeneralSystematic),
        ),
        (
            "O=C1OC(=O)C=C1",
            "maleic anhydride",
            Some(D::GeneralSystematic),
        ),
        (
            "O=C1OC(=O)C=C1Br",
            "bromomaleic anhydride",
            Some(D::GeneralSystematic),
        ),
        ("O=C1NC(=O)C=C1Cl", "4-chloro-1H-pyrrole-2,5-dione", None),
    ] {
        let report = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            },
            &Default::default(),
        )
        .unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert_eq!(report.supplied.designation, d, "{word}");
        assert!(report.input_requirement.is_err());
        assert!(
            report
                .parsed
                .graph
                .is_isomorphic_to(&smiles::parse_smiles(sm).unwrap())
                .unwrap()
        );
    }
}

#[test]
fn cyclic_acetonyl_and_acetyl_keep_distinct_roots() {
 use chemsema_nomenclature::{analyze_name,english::general::NameDesignation as D,smiles};
 for (sm,word,d,pin) in [
 ("CC(=O)CC1C(=O)NCCC1","3-acetonylpiperidin-2-one",D::GeneralSystematic,"3-(2-oxopropyl)piperidin-2-one"),
 ("CC(=O)CC1C(=O)NCCC1","3-(2-oxopropyl)piperidin-2-one",D::Preferred,"3-(2-oxopropyl)piperidin-2-one"),
 ("CC(=O)C1C(=O)NCCC1","3-acetylpiperidin-2-one",D::Preferred,"3-acetylpiperidin-2-one"),
 ("CCC(=O)CC1CC(=O)NC1","4-(2-oxobutyl)pyrrolidin-2-one",D::Preferred,"4-(2-oxobutyl)pyrrolidin-2-one"),
 ] {
 let g=smiles::parse_smiles(sm).unwrap();
 let named=EnglishIupac2013Engine.name_graph(&g,&NamingOptions{kind:NameKind::Preferred,language:NamingLanguage::English}).unwrap_or_else(|e|panic!("{word}: {e:?}"));
 assert_eq!(named.name,pin);
 let a=analyze_name(&NameInput{name:word.into(),kind:Some(NameKind::Preferred),language:NamingLanguage::English},&Default::default()).unwrap_or_else(|e|panic!("{word}: {e:?}"));
 assert_eq!(a.supplied.designation,Some(d),"{word}");
 assert_eq!(a.input_requirement.is_ok(),d==D::Preferred);
 assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{word}");
 }
}
