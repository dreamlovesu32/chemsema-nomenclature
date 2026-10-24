use std::collections::BTreeMap;

use chemsema_nomenclature::english::{
    P672DerivativeParseResult, parse_p67_2_2_functional_replacement,
    parse_p67_2_3_acid_halide_or_pseudohalide, parse_p67_2_4_amide_or_hydrazide,
    parse_p67_2_5_product, parse_p67_2_6_prefix,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions,
    name_to_structure, structure_to_name,
};

fn relabel_and_reverse(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut changed = graph.clone();
    let mapping: BTreeMap<String, String> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                format!("x{}", graph.atoms.len().saturating_sub(index)),
            )
        })
        .collect();
    changed.atoms.reverse();
    for atom in &mut changed.atoms {
        atom.id = mapping[&atom.id].clone();
    }
    changed.bonds.reverse();
    for (index, bond) in changed.bonds.iter_mut().enumerate() {
        bond.id = format!("y{}", index + 1);
        bond.atoms = [
            mapping[&bond.atoms[1]].clone(),
            mapping[&bond.atoms[0]].clone(),
        ];
    }
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
    }
    changed
}

const P6722_NAMES: &[&str] = &[
    "1,3-dithiotriphosphoric S1,S3-acid",
    "1-thiodiphosphoric S1-acid",
    "2-seleno-1,1,3-trithiodiarsonic S1,S3-acid",
    "1,3-dithiodiphosphonic O1,S3-acid",
    "1-imidohypodiarsonic acid",
    "1,3-diimidodiphosphoric acid",
    "1-thiodisulfuric S1-acid",
    "3-amido-1-selenodisulfuric Se1-acid",
    "2-thiodisulfuric acid",
    "2-(dithioperoxy)disulfuric acid",
    "2,4-diimidotrisulfuric acid",
    "N1-methyl-1-imido-2-thiodithionous S2-acid",
    "N1-methyl-1,2-diimidodithionous acid",
    "2-imido-1,1,3-trithiodisulfuric O3,S1-acid",
    "1-imido-1,3-dithiodisulfuric O1,S3-acid",
];

const P6723_NAMES: &[&str] = &[
    "2-imidodiphosphonic 1-bromide 3-chloride",
    "2-thiodiphosphoric tetrachloride",
    "diphosphoric tetraisocyanate",
    "cyanohypodiphosphorous triiodide",
    "3-amido-2-imidodiphosphonic chloride",
];

const P6724_NAMES: &[&str] = &[
    "hypodiphosphoric tetraamide",
    "hypodiphosphonic diamide",
    "diphosphoric tetraamide",
    "2,4-diimidotrisulfuric diamide",
    "diphosphonic dihydrazide",
    "2-thiodiphosphoric tetraamide",
    "triphosphonic diamide",
    "N1-methyl-1,2,3-triimidodiphosphoric tetraamide",
    "2,4-diimidotriphosphoric pentaamide",
    "2,4,6-triimidotetraphosphoric hexaamide",
    "pentaimidotriphosphoric pentaamide",
    "heptaimidotetraphosphoric hexaamide",
    "disulfuric diamide",
    "diselenic diamide",
    "3-hydrazidodiphosphonic 1-amide",
    "1,3-dihydrazidodiphosphoric 1,3-diamide",
];

const P6725_PREFERRED_NAMES: &[&str] = &[
    "disodium N-methyl-1,2-diimidodithionite",
    "tetrasodium diphosphate",
    "sodium hydrogen 2-dithioperoxydisulfate",
    "dimethyl thiohypodiphosphonite",
    "methyl hydrogen dithiohypodiphosphonite",
    "S-ethyl O-methyl thiodisulfate",
    "O1,O3-dimethyl thiodisulfate",
    "tetraacetic hypodiphosphoric tetraanhydride",
    "acetic dithionous propanoic dianhydride",
];

const P6726_PREFERRED_NAMES: &[&str] = &[
    "3-[(1,3,3-trihydroxy-1,3-dioxo-1λ5,3λ5-diphosphoxan-1-yl)oxy]propanoic acid",
    "3,5,7-trioxo-2,4,6,8-tetraoxa-3λ4,5λ4,7λ4-trithiadecan-10-oic acid",
    "3,5-bis(sulfanylidene)-2,3λ4,4,5λ4,6-pentathianonan-9-oic acid",
];

const P6726_GENERAL_CANONICAL_NAMES: &[&str] = &[
    "3-{[hydroxy(phosphonooxy)phosphoryl]oxy}propanoic acid",
    "[(5-methoxy-1,3,5-trioxo-1λ4,3λ4,5λ4-trisulfoxan-1-yl)oxy]acetic acid",
    "3-[5-methyl-2,4-bis(sulfanylidene)-2λ4,4λ4-pentasulfanyl]propanoic acid",
];

#[test]
fn all_p67_2_2_printed_structures_are_public_and_bidirectional() {
    for name in P6722_NAMES {
        let direct = parse_p67_2_2_functional_replacement(name).unwrap();
        validate_decision_trace(&direct.decisions).unwrap();
        let parsed = name_to_structure(&NameInput {
            name: (*name).into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed.graph.is_isomorphic_to(&direct.graph).unwrap(),
            "{name}"
        );
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            *name
        );
    }
}

#[test]
fn p67_2_2_single_replacements_are_compositional_beyond_printed_examples() {
    // P-67.2.2.2, PDF p. 716: S, Se, Te and NH replacements are stated as
    // operations.  These unprinted members prove that the kernel does not
    // stop at the fifteen displayed structures.
    for name in [
        "1-tellurodiphosphoric Te1-acid",
        "2-selenodiphosphoric acid",
        "1-imidodiphosphoric acid",
        "1-amidodiphosphoric acid",
    ] {
        let direct = parse_p67_2_2_functional_replacement(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p67_2_2_rejects_the_two_printed_obsolete_locant_styles() {
    for name in [
        "1,3-dithiotriphosphoric 1-S,3-S-acid",
        "1-(methylimido)-2-thiodithionous 2-S-acid",
    ] {
        assert!(matches!(
            parse_p67_2_2_functional_replacement(name),
            Err(NamingFailure::InvalidInput { .. })
        ));
    }
}

#[test]
fn all_p67_2_3_printed_structures_are_public_and_bidirectional() {
    assert_public_roundtrips(P6723_NAMES, parse_p67_2_3_acid_halide_or_pseudohalide);
}

#[test]
fn p67_2_3_complete_uniform_derivatives_cover_the_stated_class_series() {
    // P-67.2.3, PDF p. 718: all OH groups are replaced, and the class list is
    // generative across halides and the ordered pseudohalides.  Use an
    // unprinted member from each graph shape, including chalcogen analogues.
    for name in [
        "diphosphonic difluoride",
        "diphosphonic diazide",
        "diphosphonic dicyanide",
        "diphosphonic diisocyanide",
        "diphosphonic diisothiocyanate",
        "diphosphonic diisoselenocyanate",
        "diphosphonic diisotellurocyanate",
    ] {
        let direct = parse_p67_2_3_acid_halide_or_pseudohalide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn all_p67_2_4_printed_structures_are_public_and_bidirectional() {
    assert_public_roundtrips(P6724_NAMES, parse_p67_2_4_amide_or_hydrazide);
}

#[test]
fn p67_2_4_uniform_amides_and_hydrazides_are_generated_for_all_parents() {
    // P-67.2.4, PDF pp. 718-720: the class rule is complete OH replacement,
    // not membership in the displayed example list.
    for name in [
        "diboric tetraamide",
        "diboric tetrahydrazide",
        "disilicic hexaamide",
        "triphosphoric pentahydrazide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn all_p67_2_5_preferred_structures_are_public_and_bidirectional() {
    assert_public_roundtrips(P6725_PREFERRED_NAMES, parse_p67_2_5_product);
}

#[test]
fn p67_2_5_uniform_neutral_salts_and_full_esters_are_compositional() {
    // P-67.2.5.1-.2, PDF pp. 720-721: fully neutralized salts and fully
    // esterified acids use the same derived anion name and a multiplier based
    // on the number of acid sites.
    for name in [
        "disodium diphosphonate",
        "dipotassium diphosphonate",
        "dimethyl diphosphonate",
        "diethyl diphosphonate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_4_imido_amide_series_are_generated_from_polyphosphoric_graphs() {
    // P-67.2.4, PDF pp. 719-720: the printed tri-/tetraphosphoric series
    // shows both complete bridge-O -> NH replacement and complete
    // bridge-plus-oxo O -> NH replacement before the amide class name.
    for name in [
        "2-imidodiphosphoric tetraamide",
        "triimidodiphosphoric tetraamide",
        "2,4,6,8-tetraimidopentaphosphoric heptaamide",
        "nonaimidopentaphosphoric heptaamide",
        "2,4,6,8,10,12,14-heptaimidooctaphosphoric decaamide",
        "pentadecaimidooctaphosphoric decaamide",
        "2,4,6,8,10,12,14,16-octaimidononaphosphoric undecaamide",
        "heptadecaimidononaphosphoric undecaamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(direct.canonical_name, name);
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
        let named = structure_to_name(
            &public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{name} public forward: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.2.4")
        );
    }
}

#[test]
fn p67_2_5_normal_c3_to_c20_organyl_esters_use_the_salt_pattern() {
    // P-67.2.5.2, PDF p. 720: allowed organyl groups replace cations in the
    // neutral-salt pattern; residual acid hydrogen remains a separate word.
    for name in [
        "dipropyl diphosphonate",
        "butyl hydrogen diphosphonate",
        "heptaicosyl pentaphosphate",
        "icosyl hydrogen dodecaphosphonate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_4_single_chalcogen_prefixes_precede_uniform_derivative_names() {
    // P-67.2.4, PDF pp. 718-719 places functional-replacement prefixes before
    // the whole amide/hydrazide name.  The printed 2-thio tetraamide pattern
    // therefore extends across the P-67.2.2 S/Se/Te replacement vocabulary
    // without changing the complete acid-OH replacement requirement.
    for name in [
        "2-selenodiphosphoric tetraamide",
        "1-tellurodiphosphoric tetrahydrazide",
        "2-thiotriphosphoric pentaamide",
        "3-selenotriphosphoric pentahydrazide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    for reflected in [
        "3-tellurodiphosphoric tetrahydrazide",
        "4-thiotriphosphoric pentaamide",
    ] {
        assert!(parse_p67_2_4_amide_or_hydrazide(reflected).is_err());
    }
}

#[test]
fn p67_2_4_two_chalcogen_replacements_keep_locants_before_uniform_class() {
    // P-67.2.4 places the complete functional-replacement prefix before the
    // whole derivative name; two represented P=E/P-E-P replacements therefore
    // retain their ordered locant pair and the `di` multiplier.
    for name in [
        "1,3-diselenodiphosphoric tetraamide",
        "1,2-ditellurodiphosphoric tetrahydrazide",
        "2,3-dithiotriphosphoric pentaamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    assert!(parse_p67_2_4_amide_or_hydrazide(
        "3,4-dithiotriphosphoric pentaamide"
    )
    .is_err());
}

#[test]
fn p67_2_4_three_or_more_chalcogen_replacements_are_profile_directed() {
    for name in [
        "1,2,3-triselenotriphosphoric pentaamide",
        "1,3,5-tritellurotriphosphoric pentahydrazide",
        "1,2,4,5-tetrathiotriphosphoric pentaamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    assert!(parse_p67_2_4_amide_or_hydrazide(
        "3,4,5-triselenotriphosphoric pentaamide"
    )
    .is_err());
}

#[test]
fn p67_2_4_mixed_chalcogen_prefixes_are_alphabetical_and_profile_directed() {
    for name in [
        "1-seleno-2-thiodiphosphoric tetraamide",
        "1-seleno-3-thiotriphosphoric pentaamide",
        "1,3-diseleno-2-tellurotriphosphoric pentahydrazide",
        "1-seleno-2-telluro-3-thiotriphosphoric pentaamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    for rejected in [
        "2-thio-1-selenodiphosphoric tetraamide",
        "3-seleno-2-thiodiphosphoric tetraamide",
    ] {
        assert!(parse_p67_2_4_amide_or_hydrazide(rejected).is_err());
    }
}

#[test]
fn p67_2_4_complete_chalcogen_replacement_applies_locant_omission_rule() {
    for name in [
        "trithiodiphosphoric tetraamide",
        "pentaselenotriphosphoric pentahydrazide",
        "1-seleno-2-telluro-3-thiodiphosphoric tetraamide",
        "1,3-diseleno-2-telluro-4,5-dithiotriphosphoric pentaamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    assert!(parse_p67_2_4_amide_or_hydrazide(
        "1,2,3-trithiodiphosphoric tetraamide"
    )
    .is_err());
}

#[test]
fn p67_2_4_chalcogen_replacement_composes_with_mixed_amide_hydrazide() {
    for name in [
        "3-hydrazido-2-thiodiphosphoric 1,1,3-triamide",
        "5-hydrazido-1-seleno-2-thiotriphosphoric 1,1,3,5-tetraamide",
        "5,5-dihydrazido-1-seleno-2-telluro-3-thiotriphosphoric 1,1,3-triamide",
        "3-hydrazido-trithiodiphosphoric 1,1,3-triamide",
        "5-hydrazido-pentaselenotriphosphoric 1,1,3,5-tetraamide",
        "3-hydrazido-1-seleno-2-telluro-3-thiodiphosphoric 1,1,3-triamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    for rejected in [
        "2-thio-3-hydrazidodiphosphoric 1,1,3-triamide",
        "1-hydrazido-2-thiodiphosphoric 1,3,3-triamide",
        "3-hydrazido-1,2,3-trithiodiphosphoric 1,1,3-triamide",
    ] {
        assert!(parse_p67_2_4_amide_or_hydrazide(rejected).is_err());
    }
}

#[test]
fn p67_2_4_uniform_derivatives_extend_to_generated_higher_polyacids() {
    for name in [
        "pentaphosphoric heptaamide",
        "hexaphosphonic dihydrazide",
        "hexasulfuric diamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_4_mixed_amide_hydrazide_names_are_generated_from_acid_sites() {
    // P-67.2.4, PDF pp. 719-720: amide is the senior class and therefore
    // receives the lower chain locants; every remaining acid OH is expressed
    // by the hydrazido replacement prefix before the complete parent stem.
    for name in [
        "5-hydrazidotriphosphonic 1-amide",
        "3,5,5-trihydrazidotriphosphoric 1,1-diamide",
        "3,7,9,9-tetrahydrazidopentaphosphoric 1,1,5-triamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_4_rejects_numbering_that_gives_hydrazide_the_lower_locant() {
    name_to_structure(&NameInput {
        name: "1-hydrazidotriphosphonic 5-amide".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect_err("the senior amide class must receive the lower locant");
}

#[test]
fn p67_2_4_two_site_mixed_derivatives_extend_beyond_eight_centers() {
    for name in [
        "23-hydrazidododecaphosphonic 1-amide",
        "23-hydrazidododecasulfuric 1-amide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_4_long_two_site_chain_rejects_hydrazide_at_locant_one() {
    name_to_structure(&NameInput {
        name: "1-hydrazidododecaphosphonic 23-amide".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
}

#[test]
fn p67_2_4_higher_phosphoric_mixed_derivatives_use_direct_locant_profiles() {
    // P-67.2.4, PDF pp. 719-720: the amide class is senior to the
    // hydrazido prefix.  Exercise a chain beyond the former eight-center
    // enumeration boundary with both terminal and internal distributions.
    for name in [
        "23-hydrazidododecaphosphoric 1,1,3,5,7,9,11,13,15,17,19,21,23-tridecaamide",
        "21,23,23-trihydrazidododecaphosphoric 1,1,3,5,7,9,11,13,15,17,19-undecaamide",
    ] {
        let direct = parse_p67_2_4_amide_or_hydrazide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_4_higher_phosphoric_mixed_derivative_rejects_reverse_numbering() {
    name_to_structure(&NameInput {
        name: "1-hydrazidododecaphosphoric 1,3,5,7,9,11,13,15,17,19,21,23,23-tridecaamide"
            .into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect_err("the senior amide class must receive the lower locant sequence");
}

#[test]
fn p67_2_4_higher_chalcogen_mixed_derivatives_use_exact_locant_profiles() {
    // P-67.2.4, PDF pp. 718-720: functional-replacement prefixes precede
    // the whole amide name.  These higher chains exercise exact oxo/bridge
    // locants without enumerating replacement placements.
    for name in [
        "23-hydrazido-1-selenododecaphosphoric 1,1,3,5,7,9,11,13,15,17,19,21,23-tridecaamide",
        "21,23,23-trihydrazido-1-seleno-2-telluro-23-thiododecaphosphoric 1,1,3,5,7,9,11,13,15,17,19-undecaamide",
        "23-hydrazido-tricosathiododecaphosphoric 1,1,3,5,7,9,11,13,15,17,19,21,23-tridecaamide",
        "11,13-dihydrazido-1-selenododecaphosphoric 1,1,3,5,7,9,15,17,19,21,23,23-dodecaamide",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_4_higher_chalcogen_mixed_derivative_rejects_prefix_disorder() {
    for name in [
        "21,23,23-trihydrazido-23-thio-1-seleno-2-tellurododecaphosphoric 1,1,3,5,7,9,11,13,15,17,19-undecaamide",
        "11,13-dihydrazido-23-selenododecaphosphoric 1,1,3,5,7,9,15,17,19,21,23,23-dodecaamide",
    ] {
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .expect_err("prefix order and the complete locant key must be canonical");
    }
}

#[test]
fn p67_2_5_higher_partial_esters_use_exact_oxygen_locant_profiles() {
    // P-67.2.5.2, PDF pp. 720-721: partial esters cite allowed groups in
    // alphanumerical order, keep their O locants, and insert the multiplied
    // residual hydrogen word before the anion.
    for name in [
        "O1-methyl tridecahydrogen dodecaphosphate",
        "O3-ethyl O1-methyl dodecahydrogen dodecaphosphate",
        "O1,O3-diethyl O5-methyl undecahydrogen dodecaphosphate",
        "O1-decyl O3-ethyl O5-icosyl undecahydrogen dodecaphosphate",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_5_higher_partial_esters_reject_mirror_and_group_disorder() {
    for name in [
        "O21-ethyl O23-methyl dodecahydrogen dodecaphosphate",
        "O1-methyl O3-ethyl dodecahydrogen dodecaphosphate",
    ] {
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .expect_err("partial ester group order and full locant profile must be canonical");
    }
}

#[test]
fn p67_2_5_higher_full_mixed_esters_use_exact_oxygen_locant_profiles() {
    for name in [
        "O1,O1-diethyl O3,O5,O7,O9,O11,O13,O15,O17,O19,O21,O23,O23-dodecamethyl dodecaphosphate",
        "O1-decyl O1-ethyl O3,O5,O7,O9,O11,O13,O15,O17,O19,O21,O23,O23-dodecaicosyl dodecaphosphate",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_5_higher_full_mixed_esters_reject_mirror_numbering() {
    name_to_structure(&NameInput {
        name: "O23,O23-diethyl O1,O1,O3,O5,O7,O9,O11,O13,O15,O17,O19,O21-dodecamethyl dodecaphosphate"
            .into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect_err("the complete ordered group-locant tuple must use the lower direction");
}

#[test]
fn p67_2_3_uniform_derivatives_extend_to_generated_higher_polyacids() {
    for name in [
        "pentaphosphoric heptachloride",
        "hexaphosphonic diazide",
        "hexasulfuric diisocyanide",
        "tetraphosphoric hexaisotellurocyanate",
    ] {
        let direct = parse_p67_2_3_acid_halide_or_pseudohalide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_3_two_site_mixed_classes_follow_the_prescribed_priority() {
    // P-67.2.3, PDF p. 718: halides are alphabetized before the ordered
    // pseudohalide sequence, and the senior class receives the lower locant.
    for name in [
        "diphosphonic 1-bromide 3-chloride",
        "hypodiphosphonic 1-bromide 2-chloride",
        "hexaphosphonic 1-azide 11-cyanide",
        "hexasulfuric 1-bromide 11-isotellurocyanate",
    ] {
        let direct = parse_p67_2_3_acid_halide_or_pseudohalide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_3_multisite_binary_edge_distributions_are_locanted() {
    // P-67.2.3, PDF p. 718: complete replacement by unlike classes retains
    // class locants/multipliers and gives the senior class the lower sequence.
    for name in [
        "diphosphoric 1-bromide 1,3,3-trichloride",
        "diphosphoric 1,1,3-tribromide 3-chloride",
        "triphosphoric 3-azide 1,1,5,5-tetracyanide",
        "pentaphosphoric 1-isocyanide 1,3,5,7,9,9-hexaisocyanate",
    ] {
        let direct = parse_p67_2_3_acid_halide_or_pseudohalide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_3_multisite_binary_distributions_include_middle_counts() {
    for name in [
        "diphosphoric 1,1-dibromide 3,3-dichloride",
        "triphosphoric 1,1,3-tribromide 5,5-dichloride",
        "triphosphoric 1,3-diazide 1,5,5-tricyanide",
    ] {
        let parsed = parse_p67_2_3_acid_halide_or_pseudohalide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            name
        );
    }
    for name in [
        "diphosphoric 3,3-dibromide 1,1-dichloride",
        "triphosphoric 5,5-dibromide 1,1,3-trichloride",
    ] {
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_err();
    }
}

#[test]
fn p67_2_3_multisite_three_or_more_classes_are_profile_directed() {
    // P-67.2.3, PDF p. 718 requires complete OH replacement and supplies a
    // total class-seniority sequence; it does not cap the number of distinct
    // classes. Each class retains its own locants and multiplier.
    for name in [
        "diphosphoric 1-bromide 1-chloride 3,3-difluoride",
        "diphosphoric 1-bromide 1-chloride 3-fluoride 3-iodide",
        "triphosphoric 1-azide 1-cyanide 3-isocyanide 5,5-diisocyanate",
    ] {
        let direct = parse_p67_2_3_acid_halide_or_pseudohalide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    for reflected in [
        "diphosphoric 3-bromide 3-chloride 1,1-difluoride",
        "triphosphoric 5-azide 5-cyanide 3-isocyanide 1,1-diisocyanate",
    ] {
        assert!(parse_p67_2_3_acid_halide_or_pseudohalide(reflected).is_err());
    }
}

#[test]
fn p67_2_3_higher_phosphoric_mixed_profiles_are_exact_and_bidirectional() {
    for name in [
        "dodecaphosphoric 1,1,3,5,7,9,11-heptabromide 13,15,17,19,21,23,23-heptachloride",
        "dodecaphosphoric 1-bromide 1-chloride 3,5,7,9,11,13,15,17,19,21,23,23-dodecafluoride",
        "dodecaphosphoric 1,1,3,5,7,9,11,13-octaazide 15,17,19,21,23,23-hexacyanide",
    ] {
        let direct = parse_p67_2_3_acid_halide_or_pseudohalide(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&public.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    for invalid in [
        "dodecaphosphoric 13,15,17,19,21,23,23-heptabromide 1,1,3,5,7,9,11-heptachloride",
        "dodecaphosphoric 1-bromide 1-chloride 3,5,7,9,11,13,15,17,19,21,23-undecafluoride",
        "dodecaphosphoric 1-chloride 1-bromide 3,5,7,9,11,13,15,17,19,21,23,23-dodecafluoride",
    ] {
        assert!(
            parse_p67_2_3_acid_halide_or_pseudohalide(invalid).is_err(),
            "unexpectedly accepted {invalid}"
        );
    }
}

#[test]
fn p67_2_3_rejects_a_junior_mixed_class_at_the_lower_locant() {
    name_to_structure(&NameInput {
        name: "diphosphonic 1-chloride 3-bromide".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect_err("alphabetically senior bromide must receive locant 1");
}

#[test]
fn p67_2_2_single_replacements_extend_to_generated_higher_polyacids() {
    for name in [
        "1-telluropentaphosphoric Te1-acid",
        "2-selenotetraphosphoric acid",
        "1-imidohexasulfuric acid",
        "3-amidopentaphosphoric acid",
    ] {
        let direct = parse_p67_2_2_functional_replacement(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p67_2_2_homogeneous_multisite_replacements_are_compositional() {
    // P-67.2.2.1-.2, PDF pp. 716-718: multiplied replacement prefixes carry
    // chain locants, while acid-group chalcogens repeat element locants.
    for name in [
        "1,5-dithiotriphosphoric acid",
        "2,4-diimidotriphosphoric acid",
        "1,5-diselenotriphosphoric Se1,Se5-acid",
        "1,1-diamidodiphosphoric acid",
        "1,5,9-tritelluropentaphosphoric acid",
    ] {
        let direct = parse_p67_2_2_functional_replacement(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_2_multisite_replacements_reject_reversed_or_nonacid_names() {
    for name in [
        "3,5-dithiotriphosphoric acid",
        "1,1,3,5,5-pentaamidotriphosphoric acid",
    ] {
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_err();
    }
}

#[test]
fn p67_2_2_mixed_oxo_and_bridge_prefixes_are_alphabetical() {
    // P-67.2.2.1, PDF pp. 716-718: unlike replacement prefixes are cited
    // alphabetically after the principal acid function has fixed numbering.
    for name in [
        "1-imido-3-thiotriphosphoric acid",
        "2-seleno-4-tellurotriphosphoric acid",
        "1-seleno-1-thiodisulfuric acid",
        "1-imido-9-selenopentaphosphoric acid",
    ] {
        let direct = parse_p67_2_2_functional_replacement(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_2_mixed_amido_chalcogen_acid_sites_are_compositional() {
    // P-67.2.2, PDF p. 717 prints an amido/seleno acid-site mixture and
    // states that the residual acid function determines numbering before
    // the alphabetically cited functional-replacement prefixes.
    for name in [
        "1-amido-5-selenotriphosphoric Se5-acid",
        "1-amido-7-tellurotetraphosphoric Te7-acid",
        "3-amido-5-thiotetraphosphoric S5-acid",
    ] {
        let direct = parse_p67_2_2_functional_replacement(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(direct.canonical_name, name);
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
        let named = structure_to_name(
            &public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{name} public forward: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.2.2")
        );
    }
    assert!(
        parse_p67_2_2_functional_replacement(
            "5-amido-1-selenotriphosphoric Se1-acid"
        )
        .is_err()
    );
    assert!(
        name_to_structure(&NameInput {
            name: "5-amido-1-selenotriphosphoric Se1-acid".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err()
    );
}

#[test]
fn p67_2_2_mixed_acid_site_classes_support_independent_multiplicity() {
    for name in [
        "1,3-diamido-5-selenotriphosphoric Se5-acid",
        "1-amido-3,5-diselenotriphosphoric Se3,Se5-acid",
        "1,3,5,5-tetraamido-1-selenotriphosphoric Se1-acid",
        "1,3,5-triamido-1,5-diselenotriphosphoric Se1,Se5-acid",
    ] {
        assert_p67_2_2_public_roundtrip(name);
    }
    assert!(
        parse_p67_2_2_functional_replacement(
            "3,5-diamido-1-selenotriphosphoric Se1-acid"
        )
        .is_err()
    );
}

#[test]
fn p67_2_2_mixed_acid_sites_support_multiple_chalcogen_classes() {
    // P-43.1/Table 4.3 makes O > S > Se > Te the acid-suffix seniority
    // order, while P-15.5.2 cites unlike replacement prefixes alphabetically.
    // The two orders are intentionally independent.
    for name in [
        "1-amido-3-seleno-5-thiotriphosphoric S5,Se3-acid",
        "1-seleno-5-thiotriphosphoric S5,Se1-acid",
        "5,5-diseleno-3-telluro-1,1-dithiotriphosphoric S1,S1,Se5,Se5,Te3-acid",
    ] {
        assert_p67_2_2_public_roundtrip(name);
    }
    for reversed in [
        "5-amido-3-seleno-1-thiotriphosphoric S1,Se3-acid",
        "5-seleno-1-thiotriphosphoric S1,Se5-acid",
        "1,1-diseleno-3-telluro-5,5-dithiotriphosphoric S5,S5,Se1,Se1,Te3-acid",
    ] {
        assert!(parse_p67_2_2_functional_replacement(reversed).is_err());
    }
}

#[test]
fn p67_2_2_unlike_oxo_bridge_replacements_are_cross_role() {
    for name in [
        "1-imido-2-selenotriphosphoric acid",
        "2-imido-3-thiotetraphosphoric acid",
        "1-seleno-4-tellurotriphosphoric acid",
    ] {
        let direct = parse_p67_2_2_functional_replacement(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(direct.canonical_name, name);
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
        let named = structure_to_name(
            &public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{name} public forward: {error:?}"));
        assert_eq!(named.name, name);
    }
    assert!(
        parse_p67_2_2_functional_replacement("5-imido-4-selenotriphosphoric acid").is_err()
    );
}

#[test]
fn p67_2_2_cross_role_two_classes_support_independent_multiplicity() {
    for name in [
        "1,2-diimido-3-selenotriphosphoric acid",
        "1,4-diimido-2,3-diselenotriphosphoric acid",
        "1,2,4-triimido-3,5-diselenotriphosphoric acid",
        "1,2-diimido-15-selenooctaphosphoric acid",
    ] {
        assert_p67_2_2_public_roundtrip(name);
    }
    assert!(
        parse_p67_2_2_functional_replacement("4,5-diimido-3-selenotriphosphoric acid").is_err()
    );
}

#[test]
fn p67_2_2_cross_role_three_or_four_classes_are_publicly_bidirectional() {
    for name in [
        "1-imido-2-seleno-3-tellurotriphosphoric acid",
        "1,2-diimido-3-seleno-4-tellurotriphosphoric acid",
        "1-imido-2-seleno-3-telluro-4-thiotriphosphoric acid",
    ] {
        assert_p67_2_2_public_roundtrip(name);
    }
    assert!(
        parse_p67_2_2_functional_replacement(
            "5-imido-4-seleno-3-telluro-2-thiotriphosphoric acid"
        )
        .is_err()
    );
}

#[test]
fn p67_2_2_two_plus_one_unlike_prefixes_multiply_within_one_role() {
    for name in [
        "1,5-diimido-3-selenotriphosphoric acid",
        "1-imido-3,5-diselenotriphosphoric acid",
        "2-imido-4,6-dithiotetraphosphoric acid",
    ] {
        assert_p67_2_2_public_roundtrip(name);
    }
    assert!(
        parse_p67_2_2_functional_replacement(
            "5-imido-1,3-diselenotriphosphoric acid"
        )
        .is_err()
    );
    assert!(
        parse_p67_2_2_functional_replacement(
            "11-imido-1,3-diselenohexaphosphoric acid"
        )
        .is_err()
    );
}

fn assert_p67_2_2_public_roundtrip(name: &str) {
    let direct = parse_p67_2_2_functional_replacement(name)
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
    assert_eq!(direct.canonical_name, name);
    let public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
    assert_eq!(
        structure_to_name(
            &public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{name} public forward: {error:?}"))
        .name,
        name
    );
}

#[test]
fn p67_2_2_six_center_two_plus_one_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("1-imido-9,11-diselenohexaphosphoric acid");
}

#[test]
fn p67_2_2_seven_center_two_plus_one_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("2,4-diimido-12-thioheptaphosphoric acid");
}

#[test]
fn p67_2_2_eight_center_two_plus_one_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("1-telluro-13,15-dithiooctaphosphoric acid");
}

#[test]
fn p67_2_2_four_center_three_plus_one_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("1,3,5-triimido-7-selenotetraphosphoric acid");
}

#[test]
fn p67_2_2_five_center_two_plus_two_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("2,4-diimido-6,8-diselenopentaphosphoric acid");
}

#[test]
fn p67_2_2_six_center_one_plus_three_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("1-imido-7,9,11-triselenohexaphosphoric acid");
}

#[test]
fn p67_2_2_six_center_one_plus_four_bridge_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("2-imido-4,6,8,10-tetraselenohexaphosphoric acid");
}

#[test]
fn p67_2_2_seven_center_three_plus_three_bridge_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip(
        "2,4,6-triimido-8,10,12-triselenoheptaphosphoric acid",
    );
}

#[test]
fn p67_2_2_seven_center_one_plus_six_oxo_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("1-imido-3,5,7,9,11,13-hexaselenoheptaphosphoric acid");
}

#[test]
fn p67_2_2_eight_center_four_plus_four_oxo_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip(
        "1,3,5,7-tetraimido-9,11,13,15-tetraselenooctaphosphoric acid",
    );
}

#[test]
fn p67_2_2_three_center_three_class_oxo_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("1-imido-3-seleno-5-tellurotriphosphoric acid");
    assert!(
        parse_p67_2_2_functional_replacement(
            "5-imido-3-seleno-1-tellurotriphosphoric acid"
        )
        .is_err()
    );
}

#[test]
fn p67_2_2_four_center_three_class_bridge_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip("2-imido-4-seleno-6-thiotetraphosphoric acid");
}

#[test]
fn p67_2_2_six_center_three_class_multiplicity_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip(
        "1-imido-3,5-diseleno-7,9,11-tritellurohexaphosphoric acid",
    );
}

#[test]
fn p67_2_2_eight_center_three_class_full_oxo_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip(
        "1,3-diimido-5,7,9-triseleno-11,13,15-trithiooctaphosphoric acid",
    );
}

#[test]
fn p67_2_2_four_center_four_class_oxo_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip(
        "1-imido-3-seleno-5-telluro-7-thiotetraphosphoric acid",
    );
    assert!(
        parse_p67_2_2_functional_replacement(
            "7-imido-5-seleno-3-telluro-1-thiotetraphosphoric acid"
        )
        .is_err()
    );
}

#[test]
fn p67_2_2_five_center_four_class_bridge_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip(
        "2-imido-4-seleno-6-telluro-8-thiopentaphosphoric acid",
    );
}

#[test]
fn p67_2_2_six_center_four_class_multiplicity_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip(
        "1-imido-3-seleno-5,7-ditelluro-9,11-dithiohexaphosphoric acid",
    );
}

#[test]
fn p67_2_2_eight_center_four_class_full_oxo_is_publicly_bidirectional() {
    assert_p67_2_2_public_roundtrip(
        "1,3-diimido-5,7-diseleno-9,11-ditelluro-13,15-dithiooctaphosphoric acid",
    );
}

#[test]
fn p67_2_2_mixed_oxo_prefixes_reject_the_reflected_numbering() {
    name_to_structure(&NameInput {
        name: "5-imido-1-thiotriphosphoric acid".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
}

#[test]
fn p67_2_2_higher_mixed_acid_sites_are_exact_and_bidirectional() {
    let names = [
        "23-amido-17,19,21-triseleno-13,15-ditelluro-9,11-dithiododecaphosphoric S9,S11,Se17,Se19,Se21,Te13,Te15-acid",
        "13,15,17,19,21,23,23-heptaamido-3,5,7-triseleno-9,11-ditelluro-1,1-dithiododecaphosphoric S1,S1,Se3,Se5,Se7,Te9,Te11-acid",
        "19,21,23-triamidododecaphosphoric acid",
        "19,21,23-trithiododecaphosphoric S19,S21,S23-acid",
        "tetradecathiododecaphosphoric S,S,S,S,S,S,S,S,S,S,S,S,S,S-acid",
    ];
    for name in names {
        assert_p67_2_2_public_roundtrip(name);
    }

    let parsed = parse_p67_2_2_functional_replacement(names[0]).unwrap();
    assert_eq!(
        structure_to_name(
            &relabel_and_reverse(&parsed.graph),
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        names[0]
    );
    let homogeneous = parse_p67_2_2_functional_replacement(names[2]).unwrap();
    assert_eq!(
        structure_to_name(
            &relabel_and_reverse(&homogeneous.graph),
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        names[2]
    );
    let complete_homogeneous = parse_p67_2_2_functional_replacement(names[4]).unwrap();
    assert_eq!(
        structure_to_name(
            &relabel_and_reverse(&complete_homogeneous.graph),
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        names[4]
    );

    assert!(
        parse_p67_2_2_functional_replacement(
            "1-amido-3,5,7-triseleno-9,11-ditelluro-13,15-dithiododecaphosphoric S13,S15,Se3,Se5,Se7,Te9,Te11-acid"
        )
        .is_err()
    );
    assert!(
        parse_p67_2_2_functional_replacement(
            "23-amido-17,19,21-triseleno-13,15-ditelluro-9,11-dithiododecaphosphoric Se17,Se19,Se21,S9,S11,Te13,Te15-acid"
        )
        .is_err()
    );
    assert!(
        parse_p67_2_2_functional_replacement("1,3,5-triamidododecaphosphoric acid").is_err()
    );
    assert!(
        parse_p67_2_2_functional_replacement(
            "1,1,3,5,7,9,11,13,15,17,19,21,23,23-tetradecaamidododecaphosphoric acid"
        )
        .is_err()
    );
    assert!(
        parse_p67_2_2_functional_replacement(
            "1,1,3,5,7,9,11,13,15,17,19,21,23,23-tetradecathiododecaphosphoric S1,S1,S3,S5,S7,S9,S11,S13,S15,S17,S19,S21,S23,S23-acid"
        )
        .is_err()
    );
    assert!(
        parse_p67_2_2_functional_replacement(
            "tetradecathiododecaphosphoric S,S,S,S,S,S,S,S,S,S,S,S,S-acid"
        )
        .is_err()
    );
}

#[test]
fn p67_2_2_higher_mixed_oxo_and_bridge_sites_are_exact_and_bidirectional() {
    let names = [
        "1,3,5-triimido-7,9,11-triseleno-13,15-ditelluro-17,19,21,23-tetrathiododecaphosphoric acid",
        "2,4-diimido-1,3-diseleno-6,8-ditelluro-5,7-dithiododecaphosphoric acid",
        "1,2,3,4-tetraimidododecaphosphoric acid",
        "tricosathiododecaphosphoric acid",
    ];
    for name in names {
        assert_p67_2_2_public_roundtrip(name);
    }

    let parsed = parse_p67_2_2_functional_replacement(names[1]).unwrap();
    assert_eq!(
        structure_to_name(
            &relabel_and_reverse(&parsed.graph),
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        names[1]
    );

    assert!(
        parse_p67_2_2_functional_replacement(
            "19,21,23-triimido-13,15,17-triseleno-9,11-ditelluro-1,3,5,7-tetrathiododecaphosphoric acid"
        )
        .is_err()
    );
    assert!(
        parse_p67_2_2_functional_replacement(
            "1,3-diseleno-2,4-diimido-6,8-ditelluro-5,7-dithiododecaphosphoric acid"
        )
        .is_err()
    );
    assert!(
        parse_p67_2_2_functional_replacement(
            "1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23-tricosathiododecaphosphoric acid"
        )
        .is_err()
    );
}

#[test]
fn p67_2_5_acid_salts_and_partial_esters_are_compositional() {
    // P-67.2.5.1.2 and P-67.2.5.2, PDF p. 720: residual acid hydrogen is
    // cited as a separate word between the cation/organyl group and anion.
    // These cases also exercise singular and multiplied residual hydrogen.
    for name in [
        "sodium hydrogen diphosphonate",
        "methyl hydrogen diphosphonate",
        "sodium trihydrogen diphosphate",
        "trimethyl hydrogen diphosphate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_5_unambiguous_products_extend_to_generated_higher_polyacids() {
    for name in [
        "heptasodium pentaphosphate",
        "heptaethyl pentaphosphate",
        "sodium hydrogen hexaphosphonate",
        "methyl hydrogen hexasulfate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    assert!(matches!(
        parse_p67_2_5_product("sodium hexahydrogen pentaphosphate"),
        Err(NamingFailure::Unsupported { .. })
    ));
}

#[test]
fn p67_2_5_partial_higher_phosphoric_esters_carry_oxygen_locants() {
    // P-67.2.5.2, PDF pp. 720-721: partial esters retain the separate
    // multiplied hydrogen word. The printed O1,O3 ester pattern supplies the
    // acid-center locants needed to distinguish inequivalent phosphoric sites.
    for name in [
        "O1-methyl tetrahydrogen triphosphate",
        "O3-methyl tetrahydrogen triphosphate",
        "O1,O5-dimethyl trihydrogen triphosphate",
        "O1,O1-dimethyl pentahydrogen pentaphosphate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    let terminal = parse_p67_2_5_product("O1-methyl tetrahydrogen triphosphate").unwrap();
    let internal = parse_p67_2_5_product("O3-methyl tetrahydrogen triphosphate").unwrap();
    assert!(!terminal.graph.is_isomorphic_to(&internal.graph).unwrap());
}

#[test]
fn p67_2_5_partial_ester_rejects_the_reversed_terminal_locant() {
    name_to_structure(&NameInput {
        name: "O5-methyl tetrahydrogen triphosphate".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect_err("the equivalent terminal ester must receive locant 1");
}

#[test]
fn p67_2_5_locanted_partial_phosphoric_esters_cover_normal_c1_to_c20_groups() {
    // P-67.2.5.2, PDF pp. 720-721: allowed alkyl groups replace the cation
    // word in the salt pattern. The existing oxygen-locant path therefore
    // applies to every represented normal alkyl group, not just Me and Et.
    for name in [
        "O1-propyl tetrahydrogen triphosphate",
        "O3-decyl tetrahydrogen triphosphate",
        "O1,O5-diicosyl trihydrogen triphosphate",
        "O1,O1-dibutyl pentahydrogen pentaphosphate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(direct.canonical_name, name);
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
        let named = structure_to_name(
            &public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{name} public forward: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.2.5")
        );
    }
}

#[test]
fn p67_2_5_partial_esters_support_two_distinct_normal_alkyl_groups() {
    // P-67.2.5.2, PDF pp. 720-721: partial esters follow the neutral-ester
    // procedure, with the multiplied residual hydrogen word inserted between
    // the cited organic groups and the anion.
    for name in [
        "O1-ethyl O3-methyl trihydrogen triphosphate",
        "O1,O5-diethyl O3-methyl dihydrogen triphosphate",
        "O1-decyl O5-icosyl trihydrogen triphosphate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    for noncanonical in [
        "O3-methyl O1-ethyl trihydrogen triphosphate",
        "O5-ethyl O3-methyl trihydrogen triphosphate",
    ] {
        assert!(parse_p67_2_5_product(noncanonical).is_err());
    }
}

#[test]
fn p67_2_5_partial_esters_support_three_or_more_group_classes() {
    for name in [
        "O1-butyl O3-ethyl O5-methyl dihydrogen triphosphate",
        "O1-butyl O3-ethyl O5-methyl O1-propyl hydrogen triphosphate",
        "O1-decyl O3-ethyl O5-icosyl dihydrogen triphosphate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    for noncanonical in [
        "O1-ethyl O3-butyl O5-methyl dihydrogen triphosphate",
        "O5-butyl O3-ethyl O1-methyl dihydrogen triphosphate",
    ] {
        assert!(parse_p67_2_5_product(noncanonical).is_err());
    }
}

#[test]
fn p67_2_5_two_site_mixed_partners_are_alphanumerical() {
    // P-67.2.5.1.1-.2, PDF pp. 720-721: unlike cations and unlike allowed
    // organyl groups are cited in alphabetical/alphanumerical order.
    for name in [
        "potassium sodium diphosphonate",
        "O1-ethyl O3-methyl diphosphonate",
        "O1-ethyl O2-methyl hypodiphosphonate",
        "potassium sodium hexasulfate",
        "O1-ethyl O11-methyl hexaphosphonate",
        "O1-butyl O3-propyl diphosphonate",
        "O1-decyl O3-ethyl diphosphonate",
        "O1-icosyl O3-methyl diphosphonate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_5_rejects_reversed_mixed_partner_order() {
    for name in [
        "sodium potassium diphosphonate",
        "O1-methyl O3-ethyl diphosphonate",
        "O1-propyl O3-butyl diphosphonate",
    ] {
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_err();
    }
}

#[test]
fn p67_2_5_mixed_cation_multipliers_come_from_counterion_counts() {
    // P-67.2.5.1.1, PDF p. 720: different cations remain alphabetical while
    // their multiplicative prefixes report the neutral salt stoichiometry.
    for name in [
        "tripotassium trisodium disilicate",
        "dipotassium trisodium triphosphate",
        "tetrapotassium sodium triphosphate",
        "tripotassium tetrasodium pentaphosphate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_5_mixed_cations_reject_sodium_before_potassium() {
    name_to_structure(&NameInput {
        name: "trisodium dipotassium triphosphate".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
}

#[test]
fn p67_2_5_multisite_mixed_esters_keep_each_group_locant_set() {
    // P-67.2.5.2, PDF pp. 720-721: unlike organyl groups are
    // alphanumerical, with attachment-element locants retained where needed.
    for name in [
        "O1,O1-diethyl O3,O3-dimethyl diphosphate",
        "O1,O3-diethyl O1,O5,O5-trimethyl triphosphate",
        "O1,O1,O5-triethyl O3,O7,O9,O9-tetramethyl pentaphosphate",
        "O1-ethyl O1,O1,O3,O3,O3-pentamethyl disilicate",
        "O1,O1-dibutyl O3,O3-dipropyl diphosphate",
        "O1,O3-didecyl O1,O5,O5-triethyl triphosphate",
        "O1,O1,O5-triicosyl O3,O7,O9,O9-tetramethyl pentaphosphate",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_5_multisite_esters_support_three_or_more_group_classes() {
    // P-67.2.5.2, PDF pp. 720-721 requires all allowed groups in a fully
    // esterified polyacid to be cited alphanumerically; it does not limit the
    // number of distinct group classes to two.
    for name in [
        "O1-butyl O3-ethyl O1,O3-dimethyl diphosphate",
        "O1-butyl O3-ethyl O1,O5,O5-trimethyl triphosphate",
        "O1-butyl O1-ethyl O3-methyl O3-propyl diphosphate",
    ] {
        let direct =
            parse_p67_2_5_product(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
    for noncanonical in [
        "O1-ethyl O1-butyl O3,O3-dimethyl diphosphate",
        "O5-butyl O3-ethyl O1,O1,O5-trimethyl triphosphate",
    ] {
        assert!(parse_p67_2_5_product(noncanonical).is_err());
    }
}

#[test]
fn p67_2_5_multisite_mixed_esters_reject_reversed_group_locants() {
    for name in [
        "O5-ethyl O1,O1,O3,O5-tetramethyl triphosphate",
        "O1,O1-dipropyl O3,O3-dibutyl diphosphate",
    ] {
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_err();
    }
}

#[test]
fn p67_2_5_uniform_neutral_anhydrides_use_graph_linkage_counts() {
    // P-67.2.5.3, PDF p. 721: complete acid names are alphabetical and the
    // anhydride multiplier is the number of condensation linkages.
    for name in [
        "diacetic diphosphonic dianhydride",
        "diphosphonic dipropanoic dianhydride",
        "pentaacetic triphosphoric pentaanhydride",
        "heptabutanoic pentaphosphoric heptaanhydride",
        "disilicic hexaicosanoic hexaanhydride",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_5_neutral_anhydrides_reject_reversed_acid_order() {
    name_to_structure(&NameInput {
        name: "dipropanoic diphosphonic dianhydride".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
}

#[test]
fn p67_2_5_two_site_heterogeneous_anhydrides_alphabetize_all_acids() {
    // P-67.2.5.3, PDF p. 721: the complete acid names, not a privileged
    // polyacid position, determine the citation order before dianhydride.
    for name in [
        "acetic diphosphonic propanoic dianhydride",
        "butanoic diphosphonic propanoic dianhydride",
        "acetic butanoic dithionous dianhydride",
        "hexasulfuric icosanoic octadecanoic dianhydride",
    ] {
        let direct = parse_p67_2_5_product(name)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap(), "{name}");
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
            .name,
            name
        );
    }
}

#[test]
fn p67_2_5_multisite_heterogeneous_anhydrides_require_a_unique_unlocanted_graph() {
    let name = "triacetic hypodiphosphoric propanoic tetraanhydride";
    let direct = parse_p67_2_5_product(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|error| panic!("public inverse {name}: {error:?}"));
    assert!(parsed.graph.is_isomorphic_to(&direct.graph).unwrap());
    assert_eq!(
        structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("public forward {name}: {error:?}"))
        .name,
        name
    );

    // Triphosphoric acid has terminal and internal OH orbits. The source
    // supplies no site locants for this class name, so this 4+1 profile would
    // denote nonisomorphic placements and must not be assigned arbitrarily.
    assert!(parse_p67_2_5_product(
        "tetraacetic propanoic triphosphoric pentaanhydride"
    )
    .is_err());
    assert!(parse_p67_2_5_product(
        "hypodiphosphoric propanoic triacetic tetraanhydride"
    )
    .is_err());

    // A higher phosphoric chain always has distinct terminal and internal
    // acid-site orbits.  Without site locants, every heterogeneous profile
    // therefore denotes at least two nonisomorphic assignments.
    for name in [
        "tridecaacetic dodecaphosphoric propanoic tetradecaanhydride",
        "heptaacetic dodecaphosphoric heptapropanoic tetradecaanhydride",
    ] {
        assert!(parse_p67_2_5_product(name).is_err(), "{name}");
    }
}

#[test]
fn p67_2_5_heterogeneous_anhydrides_reject_parent_first_order() {
    name_to_structure(&NameInput {
        name: "diphosphonic acetic propanoic dianhydride".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
}

#[test]
fn p67_2_5_general_anhydride_synonym_has_the_same_graph() {
    let preferred = parse_p67_2_5_product("acetic dithionous propanoic dianhydride").unwrap();
    let general = parse_p67_2_5_product("acetic hypodisulfurous propanoic dianhydride").unwrap();
    assert!(preferred.graph.is_isomorphic_to(&general.graph).unwrap());
    assert_eq!(general.kind, NameKind::Systematic);
    let named = structure_to_name(
        &general.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        },
    )
    .unwrap();
    assert_eq!(named.name, "acetic hypodisulfurous propanoic dianhydride");
}

#[test]
fn p67_2_5_rejects_the_printed_disulfite_nonname() {
    assert!(matches!(
        parse_p67_2_5_product("di(propan-2-yl) disulfite"),
        Err(NamingFailure::InvalidInput { .. })
    ));
}

#[test]
fn p67_2_6_preferred_and_canonical_general_names_are_public() {
    assert_public_roundtrips(P6726_PREFERRED_NAMES, parse_p67_2_6_prefix);
    for name in P6726_GENERAL_CANONICAL_NAMES {
        let parsed = name_to_structure(&NameInput {
            name: (*name).into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, *name);
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap()
            .name,
            *name
        );
    }
}

#[test]
fn p67_2_6_method_one_aliases_canonicalize_without_changing_the_graph() {
    for (alias, canonical) in [
        (
            "{[({[(methoxysulfinyl)oxy]sulfinyl}oxy)sulfinyl]oxy}acetic acid",
            "[(5-methoxy-1,3,5-trioxo-1λ4,3λ4,5λ4-trisulfoxan-1-yl)oxy]acetic acid",
        ),
        (
            "3-[({[(methylsulfanyl)sulfinothioyl]sulfanyl}sulfinothioyl)sulfanyl]propanoic acid",
            "3-[5-methyl-2,4-bis(sulfanylidene)-2λ4,4λ4-pentasulfanyl]propanoic acid",
        ),
    ] {
        let alias_result = parse_p67_2_6_prefix(alias).unwrap();
        let canonical_result = parse_p67_2_6_prefix(canonical).unwrap();
        assert_eq!(alias_result.canonical_name, canonical);
        assert!(
            alias_result
                .graph
                .is_isomorphic_to(&canonical_result.graph)
                .unwrap()
        );
    }
}

#[test]
fn p67_2_6_diphosphoric_prefix_tracks_the_carboxylic_chain() {
    // P-67.2.6, PDF p. 721: methods (1) and (2) describe the same attached
    // polyacid graph after the carboxylic acid has become principal.
    for (preferred, general) in [
        (
            "2-[(1,3,3-trihydroxy-1,3-dioxo-1λ5,3λ5-diphosphoxan-1-yl)oxy]acetic acid",
            "2-{[hydroxy(phosphonooxy)phosphoryl]oxy}acetic acid",
        ),
        (
            "4-[(1,3,3-trihydroxy-1,3-dioxo-1λ5,3λ5-diphosphoxan-1-yl)oxy]butanoic acid",
            "4-{[hydroxy(phosphonooxy)phosphoryl]oxy}butanoic acid",
        ),
        (
            "7-[(1,3,3-trihydroxy-1,3-dioxo-1λ5,3λ5-diphosphoxan-1-yl)oxy]heptanoic acid",
            "7-{[hydroxy(phosphonooxy)phosphoryl]oxy}heptanoic acid",
        ),
        (
            "20-[(1,3,3-trihydroxy-1,3-dioxo-1λ5,3λ5-diphosphoxan-1-yl)oxy]icosanoic acid",
            "20-{[hydroxy(phosphonooxy)phosphoryl]oxy}icosanoic acid",
        ),
    ] {
        let preferred_parse = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_parse = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert!(
            preferred_parse
                .graph
                .is_isomorphic_to(&general_parse.graph)
                .unwrap()
        );
        assert_eq!(
            structure_to_name(
                &preferred_parse.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            preferred
        );
        assert_eq!(
            structure_to_name(
                &preferred_parse.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap()
            .name,
            general
        );
    }
}

#[test]
fn p67_2_6_trisulfoxan_prefix_tracks_the_carboxylic_chain_and_method() {
    // P-67.2.6, PDF p. 721: methods (1), (2), and (3) are alternative
    // descriptions of one graph after the carboxylic acid becomes principal.
    for (preferred, general, method_one) in [
        (
            "3,5,7-trioxo-2,4,6,8-tetraoxa-3位4,5位4,7位4-trithiaundecan-11-oic acid",
            "3-[(5-methoxy-1,3,5-trioxo-1位4,3位4,5位4-trisulfoxan-1-yl)oxy]propanoic acid",
            "3-{[({[(methoxysulfinyl)oxy]sulfinyl}oxy)sulfinyl]oxy}propanoic acid",
        ),
        (
            "3,5,7-trioxo-2,4,6,8-tetraoxa-3位4,5位4,7位4-trithiaoctacosan-28-oic acid",
            "20-[(5-methoxy-1,3,5-trioxo-1位4,3位4,5位4-trisulfoxan-1-yl)oxy]icosanoic acid",
            "20-{[({[(methoxysulfinyl)oxy]sulfinyl}oxy)sulfinyl]oxy}icosanoic acid",
        ),
    ] {
        let preferred_parse = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_parse = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
            .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        let method_one_parse = name_to_structure(&NameInput {
            name: method_one.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
            .unwrap_or_else(|error| panic!("{method_one}: {error:?}"));
        assert!(
            preferred_parse
                .graph
                .is_isomorphic_to(&general_parse.graph)
                .unwrap()
        );
        assert!(
            preferred_parse
                .graph
                .is_isomorphic_to(&method_one_parse.graph)
                .unwrap()
        );
        assert_eq!(method_one_parse.canonical_name, general);
        assert_eq!(
            structure_to_name(
                &preferred_parse.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            preferred
        );
        assert_eq!(
            structure_to_name(
                &preferred_parse.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap()
            .name,
            general
        );
    }
}

#[test]
fn p67_2_6_pentasulfanyl_prefix_tracks_the_carboxylic_chain_and_method() {
    for (preferred, general, method_one) in [
        (
            "3,5-bis(sulfanylidene)-2,3位4,4,5位4,6-pentathiadecan-10-oic acid",
            "4-[5-methyl-2,4-bis(sulfanylidene)-2位4,4位4-pentasulfanyl]butanoic acid",
            "4-[({[(methylsulfanyl)sulfinothioyl]sulfanyl}sulfinothioyl)sulfanyl]butanoic acid",
        ),
        (
            "3,5-bis(sulfanylidene)-2,3位4,4,5位4,6-pentathiahexacosan-26-oic acid",
            "20-[5-methyl-2,4-bis(sulfanylidene)-2位4,4位4-pentasulfanyl]icosanoic acid",
            "20-[({[(methylsulfanyl)sulfinothioyl]sulfanyl}sulfinothioyl)sulfanyl]icosanoic acid",
        ),
    ] {
        let preferred_parse = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_parse = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        let method_one_parse = name_to_structure(&NameInput {
            name: method_one.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{method_one}: {error:?}"));
        assert!(
            preferred_parse
                .graph
                .is_isomorphic_to(&general_parse.graph)
                .unwrap()
        );
        assert!(
            preferred_parse
                .graph
                .is_isomorphic_to(&method_one_parse.graph)
                .unwrap()
        );
        assert_eq!(method_one_parse.canonical_name, general);
        assert_eq!(
            structure_to_name(
                &preferred_parse.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            preferred
        );
        assert_eq!(
            structure_to_name(
                &preferred_parse.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap()
            .name,
            general
        );
    }
}

#[test]
fn p67_2_6_normal_carboxylic_tails_extend_beyond_c20_without_graph_enumeration() {
    for (preferred, general, method_one) in [
        (
            "21-[(1,3,3-trihydroxy-1,3-dioxo-1λ5,3λ5-diphosphoxan-1-yl)oxy]henicosanoic acid",
            "21-{[hydroxy(phosphonooxy)phosphoryl]oxy}henicosanoic acid",
            None,
        ),
        (
            "3,5,7-trioxo-2,4,6,8-tetraoxa-3λ4,5λ4,7λ4-trithianonacosan-29-oic acid",
            "21-[(5-methoxy-1,3,5-trioxo-1λ4,3λ4,5λ4-trisulfoxan-1-yl)oxy]henicosanoic acid",
            Some(
                "21-{[({[(methoxysulfinyl)oxy]sulfinyl}oxy)sulfinyl]oxy}henicosanoic acid",
            ),
        ),
        (
            "3,5-bis(sulfanylidene)-2,3λ4,4,5λ4,6-pentathiaheptacosan-27-oic acid",
            "21-[5-methyl-2,4-bis(sulfanylidene)-2λ4,4λ4-pentasulfanyl]henicosanoic acid",
            Some(
                "21-[({[(methylsulfanyl)sulfinothioyl]sulfanyl}sulfinothioyl)sulfanyl]henicosanoic acid",
            ),
        ),
    ] {
        let preferred_parse = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_parse = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert!(
            preferred_parse
                .graph
                .is_isomorphic_to(&general_parse.graph)
                .unwrap()
        );
        if let Some(method_one) = method_one {
            let alias = name_to_structure(&NameInput {
                name: method_one.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("{method_one}: {error:?}"));
            assert!(preferred_parse.graph.is_isomorphic_to(&alias.graph).unwrap());
            assert_eq!(alias.canonical_name, general);
        }
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&preferred_parse.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            preferred
        );
        assert_eq!(
            structure_to_name(
                &preferred_parse.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap()
            .name,
            general
        );
    }
}

fn assert_public_roundtrips(
    names: &[&str],
    parse: fn(&str) -> Result<P672DerivativeParseResult, NamingFailure>,
) {
    for name in names {
        let direct = parse(name).unwrap();
        validate_decision_trace(&direct.decisions).unwrap();
        let parsed = name_to_structure(&NameInput {
            name: (*name).into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed.graph.is_isomorphic_to(&direct.graph).unwrap(),
            "{name}"
        );
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            *name
        );
    }
}
