use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn parse(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
        .graph
}

// P-14.5 and P-65.7.6.2(1) require prefix order within the
// substituted arm. See also the published p.833 correction to the
// same 4-oxo-4-(propanoyloxy) unit. Both original p.831 spellings
// are retained with independent targets below.
const PREFERRED: &[&str] = &[
    "bis(acetyloxy)borinic acid",
    "diacetic butanedioic dianhydride",
    "acetic methanedisulfonic propanoic dianhydride",
    "butanoic butanedioic propanoic dianhydride",
    "diacetic 2-methylbutanedioic dianhydride",
    "acetic butanedioic 4-oxo-4-(propanoyloxy)butanoic dianhydride",
    "4-[4-(acetyloxy)-4-oxobutanoic] 2-methylbutanedioic 1-propanoic dianhydride",
    "acetic butanedioic [(acetyloxy)sulfonyl]methanesulfonic dianhydride",
    "3,6-diacetic 2-propanoic naphthalene-2,3,6-tricarboxylic trianhydride",
    "6-acetic 3-[4-(acetyloxy)-2-methyl-4-oxobutanoic] 2-propanoic naphthalene-2,3,6-tricarboxylic trianhydride",
    "P,P′-diacetic P,P′-dipropanoic (ethane-1,2-diyl)bis(phosphonic) tetraanhydride",
    "3,6-diacetic 2-propanoic 8-[2-(acetyloxy)-2-oxoethyl]naphthalene-2,3,6-tricarboxylic trianhydride",
    "5-(acetyloxy)-5-oxopentanoic 6-(butanoyloxy)-6-oxohexanoic 4-oxo-4-(propanoyloxy)butanoic phosphoric trianhydride",
    "diacetic butanedioic bis(thioanhydride)",
    "diacetic methanedisulfonic bis(thioanhydride)",
    "acetic 5-(acetylsulfanyl)-5-oxopentanoic anhydride",
    "3,6-diacetic 2-propanoic naphthalene-2,3,6-tricarboxylic tris(thioanhydride)",
    "acetic 3-[(acetylsulfanyl)carbonyl]naphthalene-2-carboxylic anhydride",
    "acetic 1-[3-(acetylsulfanyl)-3-oxopropyl]naphthalene-2-carboxylic anhydride",
    "acetic butanedioic ethanethioic dianhydride",
    "diacetic butanebis(thioic) dianhydride",
    "acetic 4-[(ethanethioyl)sulfanyl]-4-sulfanylidenebutanethioic anhydride",
    "acetic butanedioic 4-oxo-4-(propanoylsulfanyl)butanoic dianhydride",
];

#[test]
fn p6576_all_preferred_source_examples_are_publicly_bidirectional() {
    for name in PREFERRED {
        let graph = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, *name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.7.6"))
        );
    }
}

#[test]
fn p6576_general_alternatives_reconstruct_the_same_graphs() {
    for (preferred, general) in [
        ("bis(acetyloxy)borinic acid", "acetic boric dianhydride"),
        (
            "acetic butanedioic 4-oxo-4-(propanoyloxy)butanoic dianhydride",
            "acetic dibutanedioic propanoic trianhydride",
        ),
        (
            "4-[4-(acetyloxy)-4-oxobutanoic] 2-methylbutanedioic 1-propanoic dianhydride",
            "4-(acetic butanedioic) 2-methylbutanedioic 1-propanoic trianhydride",
        ),
        (
            "acetic butanedioic [(acetyloxy)sulfonyl]methanesulfonic dianhydride",
            "acetic butanedioic methanedisulfonic acetic trianhydride",
        ),
    ] {
        assert!(
            parse(preferred, NameKind::Preferred)
                .is_isomorphic_to(&parse(general, NameKind::Systematic))
                .unwrap()
        );
    }
}

#[test]
fn p6576_generated_linear_families_are_publicly_bidirectional() {
    for name in [
        "acetic pentanedioic hexanoic dianhydride",
        "dipropanoic hexanedioic dianhydride",
        "butanoic heptanedioic pentanoic bis(thioanhydride)",
        "dihexanoic octanedioic bis(thioanhydride)",
    ] {
        let graph = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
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
                .any(|decision| { decision.source_section.contains("P-65.7.6") })
        );
    }
}

fn input(name: &str, kind: NameKind) -> NameInput {
    NameInput {
        name: name.into(),
        kind: Some(kind),
        language: NamingLanguage::English,
    }
}

#[test]
fn independent_acid_components_retain_every_bridge_and_assignment() {
    use chemsema_nomenclature::*;
    for (smiles, name) in [
        (
            "CC(=O)OC(=O)CCC(=O)OC(=O)C",
            "diacetic butanedioic dianhydride",
        ),
        (
            "CCCC(=O)OC(=O)CCC(=O)OC(=O)CC",
            "butanoic butanedioic propanoic dianhydride",
        ),
        (
            "CC(=O)OC(=O)C(C)CC(=O)OC(=O)C",
            "diacetic 2-methylbutanedioic dianhydride",
        ),
        (
            "CC(=O)OC(=O)CCCC(=O)OC(=O)CCCCC",
            "acetic pentanedioic hexanoic dianhydride",
        ),
        (
            "CC(=O)OC(=O)CCC(=O)OC(=O)c1ccccc1",
            "acetic butanedioic benzoic dianhydride",
        ),
        (
            "ClCC(=O)OC(=O)CCC(=O)OC(=O)CC",
            "chloroacetic butanedioic propanoic dianhydride",
        ),
        (
            "CC(=O)OC(=O)C=CC(=O)OC(=O)C",
            "diacetic but-2-enedioic dianhydride",
        ),
        (
            "CC(=O)OC(=O)CCCCCCCCCCCCCCCCCCCC(=O)OC(=O)CC",
            "acetic henicosanedioic propanoic dianhydride",
        ),
        (
            "CC(=O)OC(=O)C(C)CC(=O)OC(=O)CC",
            "1-acetic 2-methylbutanedioic 4-propanoic dianhydride",
        ),
        (
            "CC(=O)OC(=O)CC(C)C(=O)OC(=O)CC",
            "4-acetic 2-methylbutanedioic 1-propanoic dianhydride",
        ),
        ("CC(=O)OC(=O)CC(=O)O", "3-(acetyloxy)-3-oxopropanoic acid"),
        (
            "CCC(=O)OC(=O)CCC(=O)O",
            "4-oxo-4-(propanoyloxy)butanoic acid",
        ),
        (
            "CC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)OC(=O)CC",
            "acetic butanedioic 4-oxo-4-(propanoyloxy)butanoic dianhydride",
        ),
        (
            "CC(=O)OC(=O)CCC(=O)OC(=O)CC(C)C(=O)OC(=O)CC",
            "4-[4-(acetyloxy)-4-oxobutanoic] 2-methylbutanedioic 1-propanoic dianhydride",
        ),
        (
            "CC(=O)SC(=O)CCC(=O)SC(=O)C",
            "diacetic butanedioic bis(thioanhydride)",
        ),
        (
            "CCCC(=O)SC(=O)CCCCCC(=O)SC(=O)CCCC",
            "butanoic heptanedioic pentanoic bis(thioanhydride)",
        ),
        (
            "CC(=O)OC(=O)C(Cl)CC(=O)OC(=O)CCC",
            "1-acetic 2-chlorobutanedioic 4-butanoic dianhydride",
        ),
        (
            "CCC(=O)OC(=O)CC(=O)OC(=O)CCC(=O)OC(=O)CCC",
            "butanoic butanedioic 3-oxo-3-(propanoyloxy)propanoic dianhydride",
        ),
    ] {
        let mut g = smiles::parse_smiles(smiles).unwrap();
        let src = input(name, NameKind::Preferred);
        let analysis = analyze_name(&src, &Default::default()).unwrap();
        assert!(analysis.input_requirement.is_ok(), "{name}");
        assert_eq!(
            analysis.supplied.designation,
            Some(english::general::NameDesignation::Preferred),
            "{name}"
        );
        let a = name_to_structure(&src).unwrap_or_else(|err| panic!("{name} {err:?}"));
        assert!(g.is_isomorphic_to(&a.graph).unwrap(), "{name}");
        assert!(
            ChemicalGraphV2::from_v1(&g)
                .is_isomorphic_to(&name_to_structure_v2(&src).unwrap().graph)
                .unwrap()
        );
        let options = NamingOptions {
            kind: NameKind::Preferred,
            language: NamingLanguage::English,
        };
        for _ in 0..2 {
            let n = structure_to_name(&g, &options).unwrap_or_else(|err| panic!("{name} {err:?}"));
            assert_eq!(n.name, name, "{smiles}");
            assert!(
                n.decisions
                    .iter()
                    .any(|d| d.source_section.contains("P-65.7.6")),
                "{name}"
            );
            g.atoms.rotate_left(5);
            g.bonds.reverse();
            for b in &mut g.bonds {
                b.atoms.swap(0, 1);
            }
        }
    }
}

#[test]
fn ordinary_sequence_and_unresolved_citation_are_independent() {
    use chemsema_nomenclature::*;
    for (smiles, name) in [
        (
            "CC(=O)OC(=O)C(C)CC(=O)OC(=O)CCC(=O)OC(=O)CC",
            "1-acetic 2-methylbutanedioic 4-(propanoic butanedioic) trianhydride",
        ),
        (
            "CC(=O)OC(=O)C(C)CC(=O)OC(=O)CCC(=O)OC(=O)CCC",
            "1-acetic 2-methylbutanedioic 4-(butanoic butanedioic) trianhydride",
        ),
        (
            "CCCCC(=O)OC(=O)C(C)CC(=O)OC(=O)CCC(=O)OC(=O)CC",
            "1-pentanoic 2-methylbutanedioic 4-(propanoic butanedioic) trianhydride",
        ),
        (
            "CC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)OC(=O)CC",
            "acetic dibutanedioic propanoic trianhydride",
        ),
        (
            "CC(=O)OC(=O)CC(=O)OC(=O)CCC(=O)OC(=O)C",
            "acetic butanedioic propanedioic acetic trianhydride",
        ),
        (
            "CC(=O)OC(=O)CCC(=O)OC(=O)CC(C)C(=O)OC(=O)CC",
            "4-(acetic butanedioic) 2-methylbutanedioic 1-propanoic trianhydride",
        ),
    ] {
        let g = smiles::parse_smiles(smiles).unwrap();
        let src = input(name, NameKind::Systematic);
        assert!(
            name_to_structure(&src)
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap()
        );
        let n = structure_to_name(
            &g,
            &NamingOptions {
                kind: NameKind::Systematic,
                language: NamingLanguage::English,
            },
        )
        .unwrap();
        assert_eq!(n.name, name);
        assert!(name_to_structure(&input(name, NameKind::Preferred)).is_err());
    }
    let reversed = input(
        "4-(propanoic butanedioic) 2-methylbutanedioic 1-pentanoic trianhydride",
        NameKind::Systematic,
    );
    let actual = analyze_name(&reversed, &Default::default()).unwrap();
    let gold = smiles::parse_smiles("CCCCC(=O)OC(=O)C(C)CC(=O)OC(=O)CCC(=O)OC(=O)CC").unwrap();
    assert!(actual.parsed.graph.is_isomorphic_to(&gold).unwrap());
    assert!(actual.input_requirement.is_err());
    assert!(name_to_structure(&reversed).is_err());
    let mut g = smiles::parse_smiles("CC(=O)OC(=O)CC(=O)OC(=O)CCC(=O)OC(=O)C").unwrap();
    for word in [
        "acetic 3-(acetyloxy)-3-oxopropanoic butanedioic dianhydride",
        "acetic butanedioic 3-(acetyloxy)-3-oxopropanoic dianhydride",
    ] {
        let src = input(word, NameKind::Preferred);
        let a = analyze_name(&src, &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(matches!(
            a.input_requirement,
            Err(NamingFailure::Unresolved { .. })
        ));
        assert!(matches!(
            name_to_structure(&src),
            Err(NamingFailure::Unresolved { .. })
        ));
        assert!(matches!(
            structure_to_name(
                &g,
                &NamingOptions {
                    kind: NameKind::Preferred,
                    language: NamingLanguage::English
                }
            ),
            Err(NamingFailure::Unresolved { .. })
        ));
        g.atoms.rotate_left(4);
        g.bonds.reverse();
    }
}

#[test]
fn written_acid_order_and_unbound_ends_do_not_gain_pin_status() {
    use chemsema_nomenclature::*;
    for (smiles, name) in [
        (
            "CC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)OC(=O)CC",
            "acetic butanedioic 4-(propanoyloxy)-4-oxobutanoic dianhydride",
        ),
        (
            "CCCC(=O)OC(=O)CCC(=O)OC(=O)CC",
            "propanoic butanedioic butanoic dianhydride",
        ),
        (
            "CC(=O)OC(=O)CCC(=O)OC(=O)C",
            "acetic butanedioic acetic dianhydride",
        ),
    ] {
        let g = smiles::parse_smiles(smiles).unwrap();
        let src = input(name, NameKind::Preferred);
        let a = analyze_name(&src, &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err());
        assert!(name_to_structure(&src).is_err());
    }
    let mut src = input(
        "acetic 2-methylbutanedioic propanoic dianhydride",
        NameKind::Preferred,
    );
    src.kind = None;
    assert!(matches!(
        name_to_structure(&src),
        Err(NamingFailure::Ambiguous { .. })
    ));
    for word in [
        "1-acetic 2-methylbutanedioic 1-propanoic dianhydride",
        "2-acetic 2-methylbutanedioic 4-propanoic dianhydride",
    ] {
        assert!(name_to_structure(&input(word, NameKind::Preferred)).is_err());
    }
}
