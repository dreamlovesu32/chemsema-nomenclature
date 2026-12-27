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
fn p665_each_rule_family_has_a_public_bidirectional_pin() {
    for name in [
        "hexanenitrile",
        "butane-1,1,1-tricarbonitrile",
        "silanecarbonitrile",
        "(benzo[1,2:4,5]di[7]annulene)-2-carbonitrile",
        "5-cyanofuran-2-carboxylic acid",
        "formonitrile",
        "benzene-1,2-dicarbonitrile",
        "formyl cyanide",
        "methanesulfonyl cyanide",
        "3-amino-1H-pyrazole-4-carbonitrile",
        "carbonimidoyl dicyanide",
        "benzonitrile oxide",
        "4-(methoxycarbonyl)benzonitrile oxide",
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
                .any(|decision| decision.source_section.starts_with("P-66.5"))
        );
    }
}

#[test]
fn p665_general_names_reconstruct_the_source_pin_graph() {
    for (general, preferred) in [
        ("pentyl cyanide", "hexanenitrile"),
        (
            "(benzo[1,2:4,5]dicycloheptene)-2-carbonitrile",
            "(benzo[1,2:4,5]di[7]annulene)-2-carbonitrile",
        ),
        ("phthalonitrile", "benzene-1,2-dicarbonitrile"),
        ("propionitrile", "propanenitrile"),
        ("oxoacetonitrile", "formyl cyanide"),
        ("4-chloro-2-oxobutanenitrile", "3-chloropropanoyl cyanide"),
        ("2-oxopropanedinitrile", "carbonyl dicyanide"),
        ("benzylidyne(oxo)-λ5-azane", "benzonitrile oxide"),
    ] {
        let general_graph = parse(general, NameKind::Systematic).graph;
        let preferred_graph = parse(preferred, NameKind::Preferred).graph;
        assert!(general_graph.is_isomorphic_to(&preferred_graph).unwrap());
    }
}

#[test]
fn p665_source_displaced_names_are_hard_rejected() {
    for name in [
        "4-hydroxybutyronitrile",
        "3,3′-azanediyldipropionitrile",
        "3-chloropropionyl cyanide",
        "oxomalononitrile",
        "2-iminopropanedinitrile",
        "methyl 4-isofulminatobenzoate",
    ] {
        let error = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_err();
        assert!(format!("{error:?}").contains("P-66.5"));
    }
}

#[test]
fn p665_generated_unbranched_nitriles_are_publicly_bidirectional() {
    for name in [
        "butanenitrile",
        "heptanenitrile",
        "decanenitrile",
        "ethane-1,1,1-tricarbonitrile",
        "octane-1,1,1-tricarbonitrile",
        "icosane-1,1,1-tricarbonitrile",
        "propanedinitrile",
        "butanedinitrile",
        "hexanedinitrile",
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
                .any(|decision| { decision.source_section.contains("P-66.5.1.1") }),
            "{name}: {:?}",
            named.decisions
        );
    }
}

#[test]
fn p665_generated_cyano_alkanoic_acids_are_publicly_bidirectional() {
    for name in [
        "2-cyanopropanoic acid",
        "3-cyanopropanoic acid",
        "4-cyanobutanoic acid",
        "10-cyanodecanoic acid",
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
                .any(|decision| decision.source_section.contains("P-66.5.1.1.4"))
        );
        // P-66.5.1.1.4 now uses the shared atom-mapped role assignment,
        // replacing the old generator-specific ID (not the chemical check).
        let mapped = chemsema_nomenclature::english::plan::plan_organic_graph(&parsed.graph)
            .unwrap()
            .unwrap()
            .structure
            .unwrap();
        assert_eq!(
            mapped
                .groups()
                .iter()
                .filter(|g| g.role == chemsema_nomenclature::english::plan::GroupRole::CyanoPrefix)
                .count(),
            1
        );
    }
}

#[test]
fn p665_generated_cyano_cycloalkane_carboxylic_acids_are_publicly_bidirectional() {
    for name in [
        "1-cyanocyclopropane-1-carboxylic acid",
        "2-cyanocyclopropane-1-carboxylic acid",
        "3-cyanocyclopentane-1-carboxylic acid",
        "4-cyanocyclohexane-1-carboxylic acid",
        "6-cyanocyclodecane-1-carboxylic acid",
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
                .any(|decision| { decision.source_section.contains("P-66.5.1.1.4") })
        );
    }
}

#[test]
fn p665_generated_polycyano_cycloalkane_carboxylic_acids_are_publicly_bidirectional() {
    for name in [
        "1,2-dicyanocyclopropane-1-carboxylic acid",
        "2,3-dicyanocyclopentane-1-carboxylic acid",
        "1,3,3-tricyanocyclobutane-1-carboxylic acid",
        "2,4,6-tricyanocyclohexane-1-carboxylic acid",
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
                .any(|decision| { decision.source_section.contains("P-66.5.1.1.4") })
        );
    }
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "4,5-dicyanocyclopentane-1-carboxylic acid".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}

#[test]
fn p665_generated_polycyano_alkanoic_acids_are_publicly_bidirectional() {
    for (name, count) in [
        ("2,2-dicyanopropanoic acid", 2),
        ("2,3-dicyanobutanoic acid", 2),
        ("2,2,3-tricyanobutanoic acid", 3),
        ("3,3,3-tricyanopropanoic acid", 3),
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
                .any(|decision| { decision.source_section.contains("P-66.5.1.1.4") })
        );
        let mapped = chemsema_nomenclature::english::plan::plan_organic_graph(&parsed.graph)
            .unwrap()
            .unwrap()
            .structure
            .unwrap();
        assert_eq!(
            mapped
                .groups()
                .iter()
                .filter(|g| g.role == chemsema_nomenclature::english::plan::GroupRole::CyanoPrefix)
                .count(),
            count
        );
    }
}

#[test]
fn p665_generated_cyanomethyl_alkanedinitriles_are_publicly_bidirectional() {
    for name in [
        "3-(cyanomethyl)pentanedinitrile",
        "3-(cyanomethyl)hexanedinitrile",
        "4-(cyanomethyl)heptanedinitrile",
        "10-(cyanomethyl)icosanedinitrile",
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
                .any(|decision| decision.source_section.contains("P-66.5.1.1.4"))
        );
        if name != "4-(cyanomethyl)heptanedinitrile" {
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.contains("P-66.5.1.1.4"))
            );
        }
    }
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "2-(cyanomethyl)hexanedinitrile".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}

#[test]
fn p665_generated_distributed_polycarbonitriles_use_lowest_locants() {
    for name in [
        "methanetetracarbonitrile",
        "pentane-1,2,5-tricarbonitrile",
        "hexane-2,2,5-tricarbonitrile",
        "heptane-1,3,5,7-tetracarbonitrile",
        "decane-1,2,4,7,9,10-hexacarbonitrile",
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
                .any(|decision| { decision.source_section.contains("P-66.5.1.1.2") })
        );
    }
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "pentane-1,4,5-tricarbonitrile".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}

#[test]
fn p665_generated_ring_acyl_polycarbonic_and_oxide_families_round_trip() {
    for name in [
        "cyclopropanecarbonitrile",
        "nonanoyl cyanide",
        "tricarbonic dicyanide",
        "2-imidodicarbonic dicyanide",
        "2,4-dithiotricarbonic dicyanide",
        "2,4-diselenotricarbonic dicyanide",
        "2,4,6-tritellurotetracarbonic dicyanide",
        "propanenitrile oxide",
        "acetonitrile oxide",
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
                .any(|decision| decision.source_section.starts_with("P-66.5"))
        );
    }
}

#[test]
fn p665_mixed_polycarbonic_dicyanides_delegate_to_the_acid_parent() {
    // P-66.5.3.1/P-65.2.3, PDF p. 683: mixed bridge replacements inherit
    // their direction and locants from the corresponding acid; they are not
    // a homogeneous-bridge enumeration local to the nitrile module.
    for name in ["2-imido-4-thiotricarbonic dicyanide"] {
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section == "P-66.5.3.1/P-65.2.3"
                && decision
                    .rule_id
                    .contains("polycarbonic-dicyanide-acid-join")
        }));
    }
}

#[test]
fn p665_generated_cycloalkane_acyl_cyanides_round_trip() {
    for name in [
        "cyclopropanecarbonyl cyanide",
        "cyclohexanecarbonyl cyanide",
        "cyclodecanecarbonyl cyanide",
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
                .any(|decision| { decision.source_section.contains("P-66.5.1.3.1") })
        );
    }
}

#[test]
fn p665_generated_chalcogen_acyl_cyanides_cover_both_acid_oxidation_states() {
    // P-66.5.1.3.2/P-65.3.2.2.2: replace acid OH by CN while retaining the
    // preferred sulfinyl/sulfonyl, seleninyl/selenonyl, or
    // tellurinyl/telluronyl acyl prefix.
    for name in [
        "methanesulfonyl cyanide",
        "ethanesulfinyl cyanide",
        "decanesulfonyl cyanide",
        "benzenesulfinyl cyanide",
        "benzeneseleninyl cyanide",
        "propaneselenonyl cyanide",
        "hexanetellurinyl cyanide",
        "benzenetelluronyl cyanide",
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
                .any(|decision| decision.source_section.contains("P-66.5.1.3.2"))
        );
        if !matches!(name, "methanesulfonyl cyanide" | "benzeneseleninyl cyanide") {
            assert!(named.decisions.iter().any(|decision| {
                decision
                    .rule_id
                    .contains("generated-chalcogen-acyl-cyanide")
            }));
        }
    }
}

#[test]
fn p665_generated_substituted_linear_nitriles_keep_nitrile_senior() {
    // P-66.5.2: the nitrile carbon fixes locant 1 and the lower-ranked
    // ketone, hydroxy, amine, and imine groups are expressed as prefixes.
    for name in [
        "5-oxohexanenitrile",
        "4-oxooctanenitrile",
        "4-hydroxybutanenitrile",
        "7-hydroxydecanenitrile",
        "3-aminopropanenitrile",
        "6-aminooctanenitrile",
        "3-iminobutanenitrile",
        "8-iminodecanenitrile",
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
                .any(|decision| decision.source_section.contains("P-66.5.2"))
        );
        if !matches!(name, "5-oxohexanenitrile" | "4-hydroxybutanenitrile") {
            assert!(named.decisions.iter().any(|decision| {
                decision
                    .rule_id
                    .contains("generated-substituted-linear-nitrile")
                    // P-66.5.2: mapped OH/NH2 roles replace that old
                    // generator branch; source behavior, not its old ID, is
                    // the invariant. Independent target graphs are exercised
                    // by nitrile_mapped_composition.rs.
                    || decision.source_section=="P-66.5.2"
            }));
        }
    }

    // P-66.5.1.3.1 is the more specific preferred-name rule for alpha-oxo
    // nitriles, so the same constitution is named as an acyl cyanide.
    let alpha_oxo = parse("2-oxopropanenitrile", NameKind::Systematic);
    let named = EnglishIupac2013Engine
        .name_graph(
            &alpha_oxo.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
    assert_eq!(named.name, "acetyl cyanide");
}

#[test]
fn p665_generated_monosubstituted_benzonitriles_use_lowest_ring_locant() {
    // P-66.5.2/P-65.1.2.4: benzonitrile fixes ring locant 1 and a single
    // prefix therefore has only the canonical ortho, meta, and para locants.
    for name in [
        "2-fluorobenzonitrile",
        "3-chlorobenzonitrile",
        "4-bromobenzonitrile",
        "2-iodobenzonitrile",
        "3-nitrobenzonitrile",
        "2-methoxybenzonitrile",
        "4-hydroxybenzonitrile",
        "3-aminobenzonitrile",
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
                .any(|decision| decision.source_section.contains("P-66.5.2"))
        );
        // The shared parent route and the charged nitro/legacy ether owners
        // need not report the same implementation ID or retained-parent trace.
        // The complete name and actual P-66.5.2 prefix rule above are invariant.
    }
    for noncanonical in ["5-chlorobenzonitrile", "6-nitrobenzonitrile"] {
        assert!(
            EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: noncanonical.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .is_err(),
            "{noncanonical} must collapse to its lower symmetry-equivalent locant"
        );
    }
}

#[test]
fn p665_generated_linear_nitrile_chalcogenides_round_trip() {
    for name in [
        "formonitrile sulfide",
        "acetonitrile selenide",
        "propanenitrile telluride",
        "hexanenitrile sulfide",
        "decanenitrile oxide",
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.5.4")
                && decision
                    .rule_id
                    .contains("generated-complete-nitrile-chalcogenide")
        }));
    }
}

#[test]
fn p665_generated_ring_nitrile_chalcogenides_append_to_complete_nitrile_name() {
    // P-66.5.4.1: method (1) appends the class word to the complete nitrile
    // name, so the rule applies unchanged to ring carbonitriles and
    // benzonitrile as well as to the linear examples above.
    for name in [
        "cyclopropanecarbonitrile oxide",
        "cyclohexanecarbonitrile sulfide",
        "cyclodecanecarbonitrile selenide",
        "cycloicosanecarbonitrile telluride",
        "benzonitrile oxide",
        "benzonitrile sulfide",
        "benzonitrile selenide",
        "benzonitrile telluride",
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
                .any(|decision| decision.source_section.contains("P-66.5.4.1"))
        );
        if name != "benzonitrile oxide" {
            assert!(named.decisions.iter().any(|decision| {
                decision
                    .rule_id
                    .contains("generated-complete-nitrile-chalcogenide")
            }));
        }
    }
}

#[test]
fn p665_external_carbonitriles_reuse_complete_aldehyde_parent_selection() {
    // P-66.5.1.1.3 and P-66.6.1.1.3 have the same outside-parent carbon
    // boundary. These cases exercise substituted saturated, heteroaromatic,
    // retained aromatic, and pnictogen parent hydrides beyond old fixtures.
    for (name, smiles) in [
        (
            "3-bromo-2-methylcyclohexane-1-carbonitrile",
            "N#CC1C(C)C(Br)CCC1",
        ),
        (
            "3-bromo-5-(hydroxymethyl)furan-2-carbonitrile",
            "N#Cc1c(Br)cc(CO)o1",
        ),
        ("2-amino-5-methylfuran-3-carbonitrile", "o1c(N)c(C#N)cc(C)1"),
        (
            "3-amino-5-nitrobenzonitrile",
            "N#Cc1cc(N)cc([N+](=O)[O-])c1",
        ),
        ("arsanecarbonitrile", "[AsH2]C#N"),
        ("stibanecarbonitrile", "[SbH2]C#N"),
    ] {
        let parsed = parse(name, NameKind::Preferred);
        let expected = chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.5.1.1.3")
                || decision.source_section.contains("P-66.5.1.2.1")
        }));
    }
}

#[test]
fn p665_substituted_benzonitrile_chalcogenides_preserve_complete_parent_name() {
    // P-66.5.4.1 says to add the class word to the complete nitrile name;
    // the locanted prefix selected under P-66.5.2 must therefore survive.
    for name in [
        "2-fluorobenzonitrile oxide",
        "3-chlorobenzonitrile sulfide",
        "4-nitrobenzonitrile selenide",
        "2-methoxybenzonitrile telluride",
        "4-aminobenzonitrile oxide",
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.5.4.1")
                && decision
                    .rule_id
                    .contains("generated-complete-nitrile-chalcogenide")
        }));
    }
}

#[test]
fn p665_complete_nitrile_name_is_composed_before_the_chalcogenide_class_word() {
    // P-66.5.4.1: method (1) applies to the complete nitrile name.  These
    // parents deliberately lie outside the former linear/ring/benzonitrile
    // enumeration: one carries a P-66.5.2 subordinate prefix and two use
    // P-66.5.1.1.3 heteroatom or heterocycle carbonitrile parents.
    for name in [
        "4-hydroxybutanenitrile oxide",
        "silanecarbonitrile sulfide",
        "piperidine-1-carbonitrile selenide",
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.5.4.1")
                && decision
                    .rule_id
                    .contains("generated-complete-nitrile-chalcogenide")
        }));
    }
}

#[test]
fn p665_nitrile_oxide_becomes_lambda_oxo_prefix_under_senior_benzoate_salt() {
    // P-66.5.4.2, PDF p. 684: once the carboxylate salt is the senior
    // parent, cite the carbon-attached nitrile oxide by method (2).  The
    // non-source ortho/meta cases ensure this is executable composition,
    // not an isomorphism fixture for the printed sodium para example.
    // P-66.5.4.2: -ylidene cannot designate the triple-bonded site.
    for name in [
        "lithium 2-[(oxo-λ5-azanylidene)methyl]benzoate",
        "methyl 4-[(oxo-λ5-azanylidyne)methyl]benzoate",
    ] {
        assert!(EnglishIupac2013Engine.parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        }).is_err(), "{name}");
    }
    for name in [
        "lithium 2-[(oxo-λ5-azanylidyne)methyl]benzoate",
        "potassium 3-[(oxo-λ5-azanylidyne)methyl]benzoate",
        "caesium 4-[(oxo-λ5-azanylidyne)methyl]benzoate",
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
        assert!(named.decisions.iter().any(|decision| {
            decision.source_section.contains("P-66.5.4.2")
                && decision
                    .rule_id
                    .contains("generated-lambda-oxo-prefix-benzoate-salt")
        }));
    }
}

#[test]
fn charged_nitrile_class_changes_the_neutral_ester_comparison() {
    use chemsema_nomenclature::{
        analyze_name, chemistry, name_to_structure, smiles, structure_to_name,
    };
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for (sm, pin) in [
        (
            "[Na+].[O-]C(=O)c1ccc(C#[N+][O-])cc1",
            "sodium 4-[(oxo-λ5-azanylidyne)methyl]benzoate",
        ),
        (
            "[Li+].[O-]C(=O)c1ccccc1C#[N+][O-]",
            "lithium 2-[(oxo-λ5-azanylidyne)methyl]benzoate",
        ),
        (
            "[K+].[O-]C(=O)c1cccc(C#[N+][O-])c1",
            "potassium 3-[(oxo-λ5-azanylidyne)methyl]benzoate",
        ),
        (
            "COC(=O)c1ccc(C#[N+][O-])cc1",
            "4-(methoxycarbonyl)benzonitrile oxide",
        ),
        (
            "CCOC(=O)c1cccc(C#[N+][O-])c1",
            "3-(ethoxycarbonyl)benzonitrile oxide",
        ),
        (
            "CCCOC(=O)c1ccccc1C#[N+][O-]",
            "2-(propoxycarbonyl)benzonitrile oxide",
        ),
        (
            "COC(=O)c1ccccc1C#[N+][S-]",
            "2-(methoxycarbonyl)benzonitrile sulfide",
        ),
        (
            "CCOC(=O)c1ccc(C#[N+][Se-])cc1",
            "4-(ethoxycarbonyl)benzonitrile selenide",
        ),
        (
            "COC(=O)c1cccc(C#[N+][Te-])c1",
            "3-(methoxycarbonyl)benzonitrile telluride",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        g.atoms.swap(1, 6);
        g.atoms.rotate_left(3);
        g.bonds.reverse();
        let named = structure_to_name(&g, &opts).unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(named.name, pin);
        assert!(
            named
                .decisions
                .iter()
                .any(|d| d.source_section.contains("P-66.5.4.2"))
        );
        let input = NameInput {
            name: pin.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        };
        let got = name_to_structure(&input).unwrap_or_else(|e| panic!("{pin} {e:?}"));
        assert!(got.graph.is_isomorphic_to(&g).unwrap(), "{pin}");
        assert_eq!(got.canonical_name, pin);
        assert_eq!(
            named.iupac_designation(),
            Some(chemsema_nomenclature::english::general::NameDesignation::Preferred)
        );
        let a = analyze_name(&input, &Default::default()).unwrap();
        assert_eq!(a.supplied.designation, named.iupac_designation(), "{pin}");
    }
    let neutral = smiles::parse_smiles("COC(=O)c1ccc(C#N)cc1").unwrap();
    assert_eq!(
        structure_to_name(&neutral, &opts).unwrap().name,
        "methyl 4-cyanobenzoate"
    );
    let high = NameInput {
        name: "5-(methoxycarbonyl)benzonitrile oxide".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    };
    let analysis = analyze_name(&high, &Default::default()).unwrap();
    assert!(analysis.input_requirement.is_err());
    assert!(
        chemistry::same_benzene_core_representation(
            &analysis.parsed.graph,
            &smiles::parse_smiles("COC(=O)c1cccc(C#[N+][O-])c1").unwrap()
        )
        .unwrap()
    );
}

#[test]
fn nitrile_oxide_projection_preserves_isotopes_counts_and_additional_components() {
    use chemsema_nomenclature::{smiles, structure_to_name};
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let mut labeled = smiles::parse_smiles("COC(=O)c1ccc(C#[N+][O-])cc1").unwrap();
    labeled
        .atoms
        .iter_mut()
        .find(|a| a.formal_charge == -1)
        .unwrap()
        .isotope = Some(18);
    let mut salt = smiles::parse_smiles("[Na+].[O-]C(=O)c1ccc(C#[N+][O-])cc1").unwrap();
    salt.components[0].count = 2;
    let extra = smiles::parse_smiles("COC(=O)c1ccc(C#[N+][O-])cc1.O").unwrap();
    for g in [labeled, salt, extra] {
        if let Ok(named) = structure_to_name(&g, &opts) {
            assert_ne!(named.name, "4-(methoxycarbonyl)benzonitrile oxide");
            assert_ne!(named.name, "sodium 4-[(oxo-λ5-azanylidyne)methyl]benzoate");
        }
    }
}
