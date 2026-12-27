use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p656333_all_identical_and_different_anion_names_are_public() {
    for (name, kind) in [
        ("ethane-1,2-diyl diacetate", NameKind::Preferred),
        ("propane-1,3-diyl dipropanoate", NameKind::Preferred),
        ("butane-1,4-diyl diacetate", NameKind::Preferred),
        ("pentane-1,5-diyl dibutanoate", NameKind::Preferred),
        ("propane-1,3-diyl bis(chloroacetate)", NameKind::Preferred),
        (
            "1,2-phenylenedi(propane-3,1-diyl) diacetate",
            NameKind::Preferred,
        ),
        ("methylene acetate formate", NameKind::Preferred),
        ("(formyloxy)methyl acetate", NameKind::Systematic),
        ("1,4-phenylene acetate dichloroacetate", NameKind::Preferred),
        ("4-(acetyloxy)phenyl dichloroacetate", NameKind::Systematic),
        (
            "propane-1,2,3-triyl 1,2-diacetate 3-propanoate",
            NameKind::Preferred,
        ),
        ("2,3-bis(acetyloxy)propyl propanoate", NameKind::Systematic),
        (
            "propane-1,2,3-triyl 2-acetate 1-hexadecanoate 3-[(9Z)-octadec-9-enoate]",
            NameKind::Preferred,
        ),
        (
            "2-(acetyloxy)-3-(hexadecanoyloxy)propyl (9Z)-octadec-9-enoate",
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
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let expected = match name {
            "(formyloxy)methyl acetate" => "methylene acetate formate",
            "4-(acetyloxy)phenyl dichloroacetate" => "1,4-phenylene acetate dichloroacetate",
            "2,3-bis(acetyloxy)propyl propanoate" => {
                "propane-1,2,3-triyl 1,2-diacetate 3-propanoate"
            }
            "2-(acetyloxy)-3-(hexadecanoyloxy)propyl (9Z)-octadec-9-enoate" => {
                "propane-1,2,3-triyl 2-acetate 1-hexadecanoate 3-[(9Z)-octadec-9-enoate]"
            }
            _ => name,
        };
        assert_eq!(named.name, expected);
    }
}

#[test]
fn acyclic_acid_geometry_is_bound_to_carbon_references() {
    use chemsema_nomenclature::*;
    for (letter, sm) in [
        ('Z', r"CC(=O)OCCOC(=O)/C=C\CC"),
        ('E', "CC(=O)OCCOC(=O)/C=C/CC"),
    ] {
        let word = format!("ethane-1,2-diyl acetate (2{letter})-pent-2-enoate");
        let mut gold = smiles::parse_smiles(sm).unwrap();
        gold.atoms.reverse();
        gold.bonds.reverse();
        let named = structure_to_name(
            &gold,
            &NamingOptions {
                kind: NameKind::Preferred,
                language: NamingLanguage::English,
            },
        )
        .unwrap();
        assert_eq!(named.name, word);
        assert!(named
            .decisions
            .iter()
            .any(|d| d.source_section.contains("P-93.4")));
        let parsed = name_to_structure(&NameInput {
            name: word,
            kind: Some(NameKind::Preferred),
            language: NamingLanguage::English,
        })
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
    }
}

#[test]
fn repeated_alkenes_and_unbound_descriptors_do_not_lose_geometry() {
    use chemsema_nomenclature::*;
    for word in [
        "ethane-1,2-diyl acetate (3Z)-pent-2-enoate",
        "ethane-1,2-diyl acetate (2E)-pentanoate",
        "ethane-1,2-diyl acetate (99999999E)-pent-2-enoate",
        "ethane-1,2-diyl acetate (2Z)-pent-4-enoate",
        "1,2-phenylene di(propan-3,1-yl) diacetate",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: word.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English
            })
            .is_err(),
            "{word}"
        );
    }
    let g = smiles::parse_smiles("CCC=CC(=O)OCCOC(=O)/C=C/CC").unwrap();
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
}

#[test]
fn both_written_methods_retain_the_same_long_chain_geometry() {
    use chemsema_nomenclature::*;
    let gold = smiles::parse_smiles(r"CCCCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\CCCCCCCC)OC(=O)C")
        .unwrap();
    let pin = "propane-1,2,3-triyl 2-acetate 1-hexadecanoate 3-[(9Z)-octadec-9-enoate]";
    let general = "2-(acetyloxy)-3-(hexadecanoyloxy)propyl (9Z)-octadec-9-enoate";
    for word in [pin, general] {
        let a = analyze_name(
            &NameInput {
                name: word.into(),
                kind: Some(NameKind::Systematic),
                language: NamingLanguage::English,
            },
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert_eq!(
            a.supplied.designation,
            Some(if word == pin {
                english::general::NameDesignation::Preferred
            } else {
                english::general::NameDesignation::GeneralSystematic
            })
        );
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(a.input_requirement.is_ok());
    }
    assert!(name_to_structure(&NameInput {
        name: general.into(),
        kind: Some(NameKind::Preferred),
        language: NamingLanguage::English
    })
    .is_err());
}
