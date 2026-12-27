use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6563341_symmetric_pair_is_publicly_bidirectional() {
    // P16.3.4(c): a numerical initial requires enclosure. Keep the
    // obsolete test spellings as independent graph and qualification controls.
    for (word,sm) in [
        ("diethyl propane-1,3-diyl dipentanedioate","CCOC(=O)CCCC(=O)OCCCOC(=O)CCCC(=O)OCC"),
        ("dipropyl butane-1,4-diyl dihexanedioate","CCCOC(=O)CCCCC(=O)OCCCCOC(=O)CCCCC(=O)OCCC"),
    ] {
        let input=NameInput{name:word.into(),language:NamingLanguage::English,kind:None};
        let parsed=EnglishIupac2013Engine.parse_name(&input).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&chemsema_nomenclature::smiles::parse_smiles(sm).unwrap()).unwrap());
        assert!(EnglishIupac2013Engine.parse_name(&NameInput{kind:Some(NameKind::Preferred),..input}).is_err());
    }
    for (name, kind) in [
        (
            "diethyl propane-1,3-diyl di(pentanedioate)",
            NameKind::Preferred,
        ),
        (
            "dipropyl butane-1,4-diyl di(hexanedioate)",
            NameKind::Preferred,
        ),
        (
            "dimethyl ethane-1,2-diyl dibutanedioate",
            NameKind::Preferred,
        ),
        (
            "ethane-1,2-diyl bis(methyl butanedioate)",
            NameKind::Systematic,
        ),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap();
        assert_eq!(named.name, name);
    }
}

#[test]
fn p6563342_unsymmetrical_source_names_are_publicly_bidirectional() {
    let examples = [
        (
            "2-(acetyloxy)ethyl methyl butanedioate",
            NameKind::Preferred,
        ),
        ("2-acetoxyethyl methyl butanedioate", NameKind::Systematic),
        (
            "2-(acetyloxy)ethyl methyl ethane-1,2-diyl dibutanedioate",
            NameKind::Preferred,
        ),
        ("bis[2-(acetyloxy)ethyl] propanedioate", NameKind::Preferred),
        (
            "propanedioylbis(oxyethane-2,1-diyl) diacetate",
            NameKind::Systematic,
        ),
        (
            "2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate",
            NameKind::Preferred,
        ),
        (
            "butanedioylbis(oxyethane-2,1-diyl) acetate propanoate",
            NameKind::Systematic,
        ),
        ("phenyl 3-(benzoyloxy)benzoate", NameKind::Preferred),
        (
            "2-[3-(formyloxy)propyl]cyclohexane-1,1-diyldi(propane-3,1-diyl) diacetate",
            NameKind::Preferred,
        ),
        (
            "3-(methoxycarbonyl)phenyl 2-methoxy-2-oxoethyl butanedioate",
            NameKind::Preferred,
        ),
        (
            "bis[3-(methoxycarbonyl)phenyl] butanedioate",
            NameKind::Preferred,
        ),
        (
            "1-{2-[2-(acetyloxy)-1-(formyloxy)ethyl]cyclohexyl}ethane-1,2-diyl 1-butanoate 2-propanoate",
            NameKind::Preferred,
        ),
        (
            "6-[4-(acetyloxy)phenyl]pyridin-3-yl acetate",
            NameKind::Preferred,
        ),
        ("2-[2-(acetyloxy)ethyl]phenyl acetate", NameKind::Preferred),
        (
            "2-{2-[(acetyloxy)methyl]phenyl}ethyl acetate",
            NameKind::Preferred,
        ),
    ];
    for (name, kind) in examples {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        // Systematic accepts a PIN. The supplied contracted form is
        // independently checked as General against a full structural target.
        let expected=match name {
            "2-acetoxyethyl methyl butanedioate"=>"2-(acetyloxy)ethyl methyl butanedioate",
            "propanedioylbis(oxyethane-2,1-diyl) diacetate"=>"bis[2-(acetyloxy)ethyl] propanedioate",
            "butanedioylbis(oxyethane-2,1-diyl) acetate propanoate"=>"2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate",
            _=>name,
        };
        assert_eq!(named.name, expected);
        if expected != name {
            let sm=match expected {
                "bis[2-(acetyloxy)ethyl] propanedioate"=>"CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C",
                "2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate"=>"CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC",
                _=>"COC(=O)CCC(=O)OCCOC(=O)C",
            };
            assert!(parsed.graph.is_isomorphic_to(&chemsema_nomenclature::smiles::parse_smiles(sm).unwrap()).unwrap());
            assert_eq!(named.kind,NameKind::Preferred);
        }
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.6.3.3.4.2"))
        );
    }
}

#[test]
fn p6563342_printed_nonpreferred_parent_choices_are_rejected_publicly() {
    for name in [
        "3-(phenoxycarbonyl)phenyl benzoate",
        "ethyl 4-[(4-methoxy-4-oxobutanoyl)oxy]phenyl propanedioate",
        "2-methoxy-2-oxoethyl 3-(methoxycarbonyl)phenyl butanedioate",
        "dimethyl 3,3′-[butanedioylbis(oxy)]dibenzoate",
        "4-[5-(acetyloxy)pyridin-2-yl]phenyl acetate",
        "2-[2-(acetyloxy)phenyl]ethyl acetate",
        "2-{2-[(acetyloxy)ethyl]phenyl}methyl acetate",
    ] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err(),
            "{name}"
        );
    }
}

#[test]
fn p6563343_skeletal_replacement_names_are_publicly_graph_backed() {
    let examples = [
        (
            "dimethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate",
            NameKind::Preferred,
        ),
        (
            "dimethyl methylenebis(carbonyloxyethane-2,1-diyl) dipropanedioate",
            NameKind::Systematic,
        ),
        (
            "dimethyl 4,9,12,17-tetraoxo-5,8,13,16-tetraoxaeicosane-1,20-dioate",
            NameKind::Preferred,
        ),
        (
            "dimethyl ethane-1,2-diylbis(carbonyloxyethane-2,1-diyl) dibutanedioate",
            NameKind::Systematic,
        ),
        (
            "dimethyl 3,10,12,19-tetraoxo-4,6,9,13,16,18-hexaoxaheneicosane-1,21-dioate",
            NameKind::Preferred,
        ),
        (
            "dimethyl 6,8-dioxo-2,5,9,12-tetraoxatridecane-1,13-diyl dipropanedioate",
            NameKind::Systematic,
        ),
        (
            "dimethyl propanedioylbis(oxyethane-2,1-diyloxymethylene) dipropanedioate",
            NameKind::Systematic,
        ),
        (
            "dimethyl 3,7,9,13,16,21-hexaoxo-4,6,10,12,17,20-hexaoxatricosane-1,23-dioate",
            NameKind::Preferred,
        ),
        (
            "2-{[(methoxycarbonyl)acetyl]oxy}ethyl 3,5,9,11-tetraoxo-2,6,8,12-tetraoxatridecan-1-yl butanedioate",
            NameKind::Systematic,
        ),
    ];
    for (name, kind) in examples {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.6.3.3.4.3")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p6563344_phane_names_are_publicly_bidirectional() {
    for name in [
        "phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1³-carboxylate",
        "dimethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
                .any(|decision| decision.source_section.starts_with("P-65.6.3.3.4.4"))
        );
    }
}
