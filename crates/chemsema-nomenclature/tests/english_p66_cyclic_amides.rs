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
fn p6615_displayed_pins_are_publicly_bidirectional() {
    for name in [
        "pyrrolidin-2-one",
        "1-azacyclotridecan-2-one",
        "3,4,5,6-tetrahydropyridin-2-ol",
        "3,4,5,6,7,8-hexahydroazocin-2-ol",
        "1λ6-naphtho[1,8-cd][1,2]thiazole-1,1(2H)-dione",
        "1λ6,2-thiazinane-1,1-dione",
        "1-hydroxy-4,5-dihydro-3H-1λ6,2-thiazol-1-one",
        "1-hydroxy-1λ6-thia-2-azacyclododec-1-en-1-one",
        "1λ4,2-thiazinan-1-one",
        "3,4,5,6-tetrahydro-1λ4,2-thiazin-1-ol",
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
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-66.1.5")),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p6615_general_methods_reconstruct_the_pin_graph() {
    for (preferred, general) in [
        ("pyrrolidin-2-one", "butano-4-lactam"),
        ("1-azacyclotridecan-2-one", "dodecano-12-lactam"),
        ("3,4,5,6-tetrahydropyridin-2-ol", "pentano-5-lactim"),
        (
            "3,4,5,6,7,8-hexahydroazocin-2-ol",
            "1,2-didehydrooctano-7-lactam",
        ),
        ("3,4,5,6,7,8-hexahydroazocin-2-ol", "heptano-7-lactim"),
        (
            "1λ6-naphtho[1,8-cd][1,2]thiazole-1,1(2H)-dione",
            "naphthalene-1,8-sultam",
        ),
        (
            "1λ6-naphtho[1,8-cd][1,2]thiazole-1,1(2H)-dione",
            "2H-naphtho[1,8-cd][1,2]thiazole 1,1-dioxide",
        ),
        ("1λ6,2-thiazinane-1,1-dione", "butane-1,4-sultam"),
        ("1λ6,2-thiazinane-1,1-dione", "1,2-thiazinane 1,1-dioxide"),
        (
            "1-hydroxy-4,5-dihydro-3H-1λ6,2-thiazol-1-one",
            "propane-1,3-sultim",
        ),
        (
            "1-hydroxy-4,5-dihydro-3H-1λ6,2-thiazol-1-one",
            "1-hydroxy-4,5-dihydro-3H-1λ4,2-thiazole 1-oxide",
        ),
        (
            "1-hydroxy-1λ6-thia-2-azacyclododec-1-en-1-one",
            "decane-1,10-sultim",
        ),
        (
            "1-hydroxy-1λ6-thia-2-azacyclododec-1-en-1-one",
            "1-hydroxy-1λ4-thia-2-azacyclododec-1-ene 1-oxide",
        ),
        ("1λ4,2-thiazinan-1-one", "1,2-thiazinane 1-oxide"),
    ] {
        assert!(
            graph(preferred, NameKind::Preferred)
                .is_isomorphic_to(&graph(general, NameKind::Systematic))
                .unwrap(),
            "{preferred} / {general}"
        );
    }
}

#[test]
fn p66151_saturated_lactams_are_generated_across_ring_sizes() {
    for (smiles, preferred, general) in [
        ("N1C(=O)C1", "aziridin-2-one", "ethano-2-lactam"),
        ("N1C(=O)CC1", "azetidin-2-one", "propano-3-lactam"),
        ("N1C(=O)CCCC1", "piperidin-2-one", "pentano-5-lactam"),
        ("N1C(=O)CCCCC1", "azepan-2-one", "hexano-6-lactam"),
        ("N1C(=O)CCCCCC1", "azocan-2-one", "heptano-7-lactam"),
        (
            "N1C(=O)CCCCCCC1",
            "1-azacyclononan-2-one",
            "octano-8-lactam",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            // P-12: a General-use request also admits the selected PIN.
            (NameKind::Systematic, preferred),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    &input,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
            assert_eq!(named.name, expected, "{smiles}");
            assert!(graph(expected, kind).is_isomorphic_to(&input).unwrap());
        }
        // Keep the independent acid-class/oxide source check: changing the
        // request contract does not discard the valid General spelling.
        assert!(graph(general,NameKind::Systematic).is_isomorphic_to(&input).unwrap());
    }
}

#[test]
fn p66151_saturated_lactim_acid_parent_names_are_generated() {
    for (smiles, general) in [
        ("N1=C(O)CCC1", "butano-4-lactim"),
        ("N1=C(O)CCCCC1", "hexano-6-lactim"),
        ("N1=C(O)CCCCCCCC1", "nonano-9-lactim"),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        assert_eq!(named.name, general, "{smiles}");
        assert!(
            graph(general, NameKind::Systematic)
                .is_isomorphic_to(&input)
                .unwrap()
        );
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.rule_id.contains("saturated-lactim"))
        );
    }
}

#[test]
fn p661521_saturated_sultams_are_generated_across_ring_sizes() {
    for (smiles, preferred, general) in [
        (
            "S1(=O)(=O)NCCC1",
            "1λ6,2-thiazolidine-1,1-dione",
            "propane-1,3-sultam",
        ),
        (
            "S1(=O)(=O)NCCCC1",
            "1λ6,2-thiazinane-1,1-dione",
            "butane-1,4-sultam",
        ),
        (
            "S1(=O)(=O)NCCCCC1",
            "1λ6,2-thiazepane-1,1-dione",
            "pentane-1,5-sultam",
        ),
        (
            "S1(=O)(=O)NCCCCCC1",
            "1λ6,2-thiazocane-1,1-dione",
            "hexane-1,6-sultam",
        ),
        (
            "S1(=O)(=O)NCCCCCCC1",
            "1λ6,2-thiazonane-1,1-dione",
            "heptane-1,7-sultam",
        ),
        (
            "S1(=O)(=O)NCCCCCCCC1",
            "1λ6,2-thiazecane-1,1-dione",
            "octane-1,8-sultam",
        ),
        (
            "S1(=O)(=O)NCCCCCCCCCCC1",
            "1λ6-thia-2-azacyclotridecane-1,1-dione",
            "undecane-1,11-sultam",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            // P-12: a General-use request also admits the selected PIN.
            (NameKind::Systematic, preferred),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    &input,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
            assert_eq!(named.name, expected, "{smiles}");
            assert!(graph(expected, kind).is_isomorphic_to(&input).unwrap());
        }
        // Keep the independent acid-class/oxide source check: changing the
        // request contract does not discard the valid General spelling.
        assert!(graph(general,NameKind::Systematic).is_isomorphic_to(&input).unwrap());
    }
}

#[test]
fn p661522_sultim_class_names_and_large_ring_pins_are_generated() {
    for (smiles, general) in [
        ("OS1(=NCCC1)=O", "propane-1,3-sultim"),
        ("OS1(=NCCCC1)=O", "butane-1,4-sultim"),
        ("OS1(=NCCCCCCCCCCC1)=O", "undecane-1,11-sultim"),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let preferred=EnglishIupac2013Engine.name_graph(&input,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap();
        assert_eq!(named.name, preferred.name, "{smiles}");
        assert!(
            graph(general, NameKind::Systematic)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }

    let smiles = "OS1(=NCCCCCCCCCCC1)=O";
    let preferred = "1-hydroxy-1λ6-thia-2-azacyclotridec-1-en-1-one";
    let input = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
    let named = EnglishIupac2013Engine
        .name_graph(
            &input,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
    assert_eq!(named.name, preferred);
    assert!(
        graph(preferred, NameKind::Preferred)
            .is_isomorphic_to(&input)
            .unwrap()
    );
}

#[test]
fn p661522_medium_sultim_pins_use_hantzsch_widman_parents() {
    for (smiles, preferred) in [
        (
            "OS1(=NCCCC1)=O",
            "1-hydroxy-3,4,5,6-tetrahydro-1λ6,2-thiazin-1-one",
        ),
        (
            "OS1(=NCCCCCCC1)=O",
            "1-hydroxy-3,4,5,6,7,8,9-heptahydro-1λ6,2-thiazonin-1-one",
        ),
        (
            "OS1(=NCCCCCCCC1)=O",
            "1-hydroxy-3,4,5,6,7,8,9,10-octahydro-1λ6,2-thiazecin-1-one",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        assert_eq!(named.name, preferred, "{smiles}");
        assert!(
            graph(preferred, NameKind::Preferred)
                .is_isomorphic_to(&input)
                .unwrap()
        );
    }
}

#[test]
fn p661523_saturated_cyclic_sulfinamides_stay_in_heterocycle_nomenclature() {
    for (smiles, preferred, general) in [
        (
            "S1(=O)NCCC1",
            "1λ4,2-thiazolidin-1-one",
            "1,2-thiazolidine 1-oxide",
        ),
        (
            "S1(=O)NCCCC1",
            "1λ4,2-thiazinan-1-one",
            "1,2-thiazinane 1-oxide",
        ),
        (
            "S1(=O)NCCCCC1",
            "1λ4,2-thiazepan-1-one",
            "1,2-thiazepane 1-oxide",
        ),
        (
            "S1(=O)NCCCCCC1",
            "1λ4,2-thiazocan-1-one",
            "1,2-thiazocane 1-oxide",
        ),
        (
            "S1(=O)NCCCCCCC1",
            "1λ4,2-thiazonan-1-one",
            "1,2-thiazonane 1-oxide",
        ),
        (
            "S1(=O)NCCCCCCCC1",
            "1λ4,2-thiazecan-1-one",
            "1,2-thiazecane 1-oxide",
        ),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            // P-12: a General-use request also admits the selected PIN.
            (NameKind::Systematic, preferred),
        ] {
            let named = EnglishIupac2013Engine
                .name_graph(
                    &input,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
            assert_eq!(named.name, expected, "{smiles}");
            assert!(!named.name.contains("sultam"));
            assert!(graph(expected, kind).is_isomorphic_to(&input).unwrap());
        }
        // Keep the independent acid-class/oxide source check: changing the
        // request contract does not discard the valid General spelling.
        assert!(graph(general,NameKind::Systematic).is_isomorphic_to(&input).unwrap());
    }
}
