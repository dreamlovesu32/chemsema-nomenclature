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

#[test]
fn p6577_all_canonical_pins_are_publicly_bidirectional() {
    for name in [
        "oxolane-2,5-dione",
        "3-methyloxolane-2,5-dione",
        "furan-2,5-dione",
        "3-bromofuran-2,5-dione",
        "2-benzofuran-1,3-dione",
        "5-nitro-2-benzofuran-1,3-dione",
        "1H,3H-benzo[de][2]benzopyran-1,3-dione",
        "1,8,8-trimethyl-3-oxabicyclo[3.2.1]octane-2,4-dione",
        "1,3-dioxooctahydro-2-benzofuran-4,5-dicarboxylic acid",
        "tetrahydrocyclobuta[1,2-c:3,4-c′]difuran-1,3,4,6-tetrone",
        "hexahydrobenzo[1,2-c:3,4-c′]difuran-1,3,6,8-tetrone",
        "tetrahydro-4,8-ethanopyrano[4,3-c]pyran-1,3,5,7-tetrone",
        "hexahydro-2-benzothiophene-1,3-dione",
        "hexahydro-1H-2-benzopyran-1,3(4H)-dithione",
        "3-sulfanylidene-2-benzothiophen-1-one",
        "5,7-bis(sulfanylidene)-5,7-dihydro-1H,3H-thieno[3,4-f][2]benzofuran-1,3-dione",
        "tetrahydro-1H-cyclopenta[1,2-c:3,4-c′]dithiophene-1,3,4,6(3aH)-tetrone",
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
                .any(|decision| decision.source_section.starts_with("P-65.7.7"))
        );
    }
}

#[test]
fn p6577_source_alternatives_reconstruct_the_pin_graph() {
    for (preferred, general) in [
        ("oxolane-2,5-dione", "3,4-dihydrofuran-2,5-dione"),
        ("oxolane-2,5-dione", "butanedioic anhydride"),
        ("oxolane-2,5-dione", "succinic anhydride"),
        ("3-methyloxolane-2,5-dione", "2-methylbutanedioic anhydride"),
        ("furan-2,5-dione", "maleic anhydride"),
        ("3-bromofuran-2,5-dione", "bromomaleic anhydride"),
        ("2-benzofuran-1,3-dione", "phthalic anhydride"),
        (
            "5-nitro-2-benzofuran-1,3-dione",
            "4-nitrophthalic anhydride",
        ),
        (
            "1H,3H-benzo[de][2]benzopyran-1,3-dione",
            "naphthalene-1,8-dicarboxylic anhydride",
        ),
        (
            "1,8,8-trimethyl-3-oxabicyclo[3.2.1]octane-2,4-dione",
            "camphoric anhydride",
        ),
        (
            "tetrahydrocyclobuta[1,2-c:3,4-c′]difuran-1,3,4,6-tetrone",
            "cyclobutane-1,2,3,4-tetracarboxylic 1,2:3,4-dianhydride",
        ),
        (
            "hexahydrobenzo[1,2-c:3,4-c′]difuran-1,3,6,8-tetrone",
            "cyclohexane-1,2,3,4-tetracarboxylic 1,2:3,4-dianhydride",
        ),
        (
            "tetrahydro-4,8-ethanopyrano[4,3-c]pyran-1,3,5,7-tetrone",
            "cyclohexane-1,2,3,4-tetracarboxylic 1,3:2,4-dianhydride",
        ),
        (
            "hexahydro-2-benzothiophene-1,3-dione",
            "cyclohexane-1,2-dicarboxylic thioanhydride",
        ),
        (
            "3-sulfanylidene-2-benzothiophen-1-one",
            "3-sulfanylidenebenzo[c]thiophen-1-one",
        ),
        (
            "tetrahydro-1H-cyclopenta[1,2-c:3,4-c′]dithiophene-1,3,4,6(3aH)-tetrone",
            "cyclopentane-1,2,3,4-tetracarboxylic 1,2:3,4-bis(thioanhydride)",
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
fn p65773_second_source_pin_is_a_preferred_alias_of_the_same_graph() {
    assert!(
        parse("hexahydro-2-benzothiophene-1,3-dione", NameKind::Preferred)
            .is_isomorphic_to(&parse(
                "hexahydrobenzo[c]thiophene-1,3-dione",
                NameKind::Preferred
            ))
            .unwrap()
    );
}

#[test]
fn p65772_rejects_the_source_marked_nonpreferred_tricyclic_orientation() {
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "4,9-dioxatricyclo[4.4.2.0²,⁷]dodecane-3,5,8,10-tetrone".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}

#[test]
fn p65771_generated_saturated_rings_are_publicly_bidirectional() {
    for (preferred, general) in [
        ("oxetane-2,4-dione", "propanedioic anhydride"),
        ("oxane-2,6-dione", "pentanedioic anhydride"),
        ("oxepane-2,7-dione", "hexanedioic anhydride"),
        ("1-oxacycloundecane-2,11-dione", "decanedioic anhydride"),
    ] {
        let preferred_graph = parse(preferred, NameKind::Preferred);
        let general_graph = parse(general, NameKind::Systematic);
        assert!(preferred_graph.is_isomorphic_to(&general_graph).unwrap());

        let named = EnglishIupac2013Engine
            .name_graph(
                &preferred_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        assert_eq!(named.name, preferred);
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-65.7.7.1")
                || decision.source_section.contains("P-64.3")
        }));
    }
}

#[test]
fn real_diacid_closure_maps_both_carbonyls_and_branches() {
    use chemsema_nomenclature::*;
    let language = NamingLanguage::English;
    for (sm, pin, alt) in [
        ("O=C1CCC(=O)O1", "oxolane-2,5-dione", "butanedioic anhydride"),
        ("CC1CC(=O)OC1=O", "3-methyloxolane-2,5-dione", "2-methylbutanedioic anhydride"),
        ("CCC1CC(=O)OC1=O", "3-ethyloxolane-2,5-dione", "2-ethylbutanedioic anhydride"),
        ("BrC1CC(=O)OC1=O", "3-bromooxolane-2,5-dione", "2-bromobutanedioic anhydride"),
        ("CC1(C)CC(=O)OC1=O", "3,3-dimethyloxolane-2,5-dione", "2,2-dimethylbutanedioic anhydride"),
        ("CC1CCC(=O)OC1=O", "3-methyloxane-2,6-dione", "2-methylpentanedioic anhydride"),
        ("CC1CC(=O)OC(=O)C1", "4-methyloxane-2,6-dione", "3-methylpentanedioic anhydride"),
        ("CC1CCCC(=O)OC1=O", "3-methyloxepane-2,7-dione", "2-methylhexanedioic anhydride"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(2);
        g.bonds.reverse();
        for b in &mut g.bonds { b.atoms.swap(0,1); }
        for (word, kind) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
            let n = structure_to_name(&g, &NamingOptions { language, kind })
                .unwrap_or_else(|err| panic!("{word} {err:?}"));
            assert_eq!(n.name, word);
            let mut input = NameInput { name:word.into(), language, kind:Some(kind) };
            let read = name_to_structure_with_context(&input, NameInterpretationContext::Molecular)
                .unwrap_or_else(|err| panic!("{word} {err:?}"));
            assert!(read.graph.is_isomorphic_to(&g).unwrap(), "{word}");
            assert_eq!(read.canonical_name, pin);
            if kind == NameKind::Systematic {
                input.kind = Some(NameKind::Preferred);
                assert!(name_to_structure(&input).is_err(), "{word}");
            }
        }
    }
}
