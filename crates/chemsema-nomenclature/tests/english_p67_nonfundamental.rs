use std::collections::BTreeMap;

use chemsema_nomenclature::english::parse_p67_3_1_nonfundamental;
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    name_to_structure, structure_to_name, ChemicalGraphV1, NameInput, NameKind, NamingFailure,
    NamingLanguage, NamingOptions,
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

const PREFERRED: &[&str] = &[
    "{[amino(hydroxy)phosphanyl]oxy}phosphonamidic acid",
    "phosphorodiamidic phosphorodiamidous anhydride",
    "(arsonosulfanyl)phosphonic acid",
    "N-(hydroxyphosphonoyl)phosphoramidic acid",
    "(dihydroxyphosphanyl)phosphinic acid",
    "methyl [(dimethoxyphosphoryl)oxy]phosphonate",
    "bis(dimethylphosphanyl)phosphinous acid",
    "1-hydroxy-1,1-diiodo-1λ4-disulfane-2-carbonitrile",
    "methyl hydrogen {[ethoxy(hydroxy)boranyl]oxy}phosphonate",
    "(acetyloxy)phosphonic acid",
    "selenic sulfuric anhydride",
    "(propanoyloxy)boronic acid",
    "{[(acetyloxy)carbonyl]oxy}formic acid",
];

const GENERAL: &[&str] = &[
    "phosphoramidic phosphoramidous monoanhydride",
    "[(diaminophosphanyl)oxy]phosphonic diamide",
    "arsoric phosphoric thiomonoanhydride",
    "(ethyl dihydrogen borate) (methyl dihydrogen phosphate) anhydride",
    "acetic phosphoric monoanhydride",
    "(selenonooxy)hydroxy-λ6-sulfanedione",
    "boric propanoic monoanhydride",
    "acetic dicarbonic monoanhydride",
];

#[test]
fn all_p67_3_1_preferred_names_are_public_and_bidirectional() {
    for name in PREFERRED {
        let direct = parse_p67_3_1_nonfundamental(name).unwrap();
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
fn printed_general_names_use_stable_graph_canonicalization() {
    for name in GENERAL {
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
    for (alias, canonical) in [("monoacetyl phosphate", "acetic phosphoric monoanhydride")] {
        let parsed = parse_p67_3_1_nonfundamental(alias).unwrap();
        assert_eq!(parsed.canonical_name, canonical);
    }
}

#[test]
fn phosphorus_oxoanhydride_profiles_apply_the_printed_class_priority() {
    for (preferred, general) in [
        (
            "{[amino(hydroxy)phosphanyl]oxy}phosphonamidic acid",
            "phosphoramidic phosphoramidous monoanhydride",
        ),
        (
            "phosphorodiamidic phosphorodiamidous anhydride",
            "[(diaminophosphanyl)oxy]phosphonic diamide",
        ),
    ] {
        let preferred_graph = parse_p67_3_1_nonfundamental(preferred).unwrap().graph;
        let general_graph = parse_p67_3_1_nonfundamental(general).unwrap().graph;
        assert!(preferred_graph.is_isomorphic_to(&general_graph).unwrap());
        assert_eq!(
            structure_to_name(
                &preferred_graph,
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
                &preferred_graph,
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

    let mut unsupported =
        parse_p67_3_1_nonfundamental("phosphorodiamidic phosphorodiamidous anhydride")
            .unwrap()
            .graph;
    let amino = unsupported
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 7)
        .unwrap();
    amino.atomic_number = 8;
    amino.implicit_hydrogens = 1;
    assert!(structure_to_name(
        &unsupported,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .is_err());
}

#[test]
fn n_bridged_phosphoramidic_acid_has_only_the_substitutive_route() {
    let name = "N-(hydroxyphosphonoyl)phosphoramidic acid";
    let parsed = parse_p67_3_1_nonfundamental(name).unwrap();
    assert_eq!(parsed.kind, NameKind::Preferred);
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
    assert!(structure_to_name(
        &parsed.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Systematic,
        },
    )
    .is_err());

    let mut oxygen_bridged = parsed.graph;
    let bridge = oxygen_bridged
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 7 && atom.implicit_hydrogens == 1)
        .unwrap();
    bridge.atomic_number = 8;
    bridge.implicit_hydrogens = 0;
    assert!(structure_to_name(
        &oxygen_bridged,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .is_err());
}

#[test]
fn acidic_anhydrides_record_the_p67_1_3_3_to_p67_3_1_delegation() {
    for name in [
        "(acetyloxy)phosphonic acid",
        "(propanoyloxy)boronic acid",
        "{[(acetyloxy)carbonyl]oxy}formic acid",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.1.3.3"),
            "{name}: {:?}",
            parsed.decisions
        );
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.3.1"),
            "{name}: {:?}",
            parsed.decisions
        );
    }
}

#[test]
fn organic_noncarbon_acidic_anhydrides_are_generated_from_connectivity() {
    // P-67.3.1, PDF pp. 722-723: the preferred substitutive name keeps the
    // residual noncarbon acid as parent; the general name alphabetizes both
    // acid names before the anhydride class.
    for (preferred, general) in [
        (
            "(butanoyloxy)phosphonic acid",
            "butanoic phosphoric monoanhydride",
        ),
        (
            "(pentanoyloxy)boronic acid",
            "boric pentanoic monoanhydride",
        ),
        (
            "(heptanoyloxy)phosphonic acid",
            "heptanoic phosphoric monoanhydride",
        ),
        (
            "(icosanoyloxy)boronic acid",
            "boric icosanoic monoanhydride",
        ),
    ] {
        let preferred_graph = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_graph = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert!(preferred_graph
            .graph
            .is_isomorphic_to(&general_graph.graph)
            .unwrap());
        assert_eq!(
            structure_to_name(
                &preferred_graph.graph,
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
                &preferred_graph.graph,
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
fn organic_dicarbonic_acidic_anhydrides_are_generated_from_connectivity() {
    for (preferred, general) in [
        (
            "{[(propanoyloxy)carbonyl]oxy}formic acid",
            "dicarbonic propanoic monoanhydride",
        ),
        (
            "{[(icosanoyloxy)carbonyl]oxy}formic acid",
            "dicarbonic icosanoic monoanhydride",
        ),
    ] {
        let preferred_graph = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_graph = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert!(preferred_graph
            .graph
            .is_isomorphic_to(&general_graph.graph)
            .unwrap());
        assert_eq!(
            structure_to_name(
                &preferred_graph.graph,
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
                &preferred_graph.graph,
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
fn borate_phosphate_acidic_anhydrides_generate_normal_alkyl_pairs() {
    for (preferred, general) in [
        (
            "propyl hydrogen {[butoxy(hydroxy)boranyl]oxy}phosphonate",
            "(butyl dihydrogen borate) (propyl dihydrogen phosphate) anhydride",
        ),
        (
            "icosyl hydrogen {[methoxy(hydroxy)boranyl]oxy}phosphonate",
            "(icosyl dihydrogen phosphate) (methyl dihydrogen borate) anhydride",
        ),
        (
            "methyl hydrogen {[icosyloxy(hydroxy)boranyl]oxy}phosphonate",
            "(icosyl dihydrogen borate) (methyl dihydrogen phosphate) anhydride",
        ),
    ] {
        let preferred_graph = parse_p67_3_1_nonfundamental(preferred)
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_graph = parse_p67_3_1_nonfundamental(general)
            .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert!(preferred_graph
            .graph
            .is_isomorphic_to(&general_graph.graph)
            .unwrap());
        for (name, kind) in [
            (preferred, NameKind::Preferred),
            (general, NameKind::Systematic),
        ] {
            let public = name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(kind),
            })
            .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
            let named = structure_to_name(
                &public.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap_or_else(|error| panic!("{name} public forward: {error:?}"));
            assert_eq!(named.name, name);
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.3.1"));
            assert!(named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-67.1.3.3"));
        }
    }
}

#[test]
fn uniform_dialkoxyphosphoryl_phosphonates_generate_normal_alkyl_chains() {
    for name in [
        "ethyl [(diethoxyphosphoryl)oxy]phosphonate",
        "butyl [(dibutoxyphosphoryl)oxy]phosphonate",
        "pentyl [(dipentyloxyphosphoryl)oxy]phosphonate",
        "icosyl [(diicosyloxyphosphoryl)oxy]phosphonate",
    ] {
        let direct =
            parse_p67_3_1_nonfundamental(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(direct.canonical_name, name);
        assert_eq!(direct.kind, NameKind::Preferred);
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
        assert!(parse_p67_3_1_nonfundamental(name)
            .is_ok_and(|parsed| parsed.graph.is_isomorphic_to(&public.graph).unwrap()));
    }
}

#[test]
fn repeated_bis_dialkylphosphanyl_phosphinous_acids_generate_normal_alkyl_pairs() {
    for name in [
        "bis(diethylphosphanyl)phosphinous acid",
        "bis(dipentylphosphanyl)phosphinous acid",
        "bis(diicosylphosphanyl)phosphinous acid",
        "bis[ethyl(methyl)phosphanyl]phosphinous acid",
        "bis[butyl(pentyl)phosphanyl]phosphinous acid",
        "bis[decyl(icosyl)phosphanyl]phosphinous acid",
        "(diethylphosphanyl)(dimethylphosphanyl)phosphinous acid",
        "(butyl(methyl)phosphanyl)(diethylphosphanyl)phosphinous acid",
        "(butyl(pentyl)phosphanyl)(decyl(icosyl)phosphanyl)phosphinous acid",
        "bis[chloro(methyl)phosphanyl]phosphinous acid",
        "bis[amino(methoxy)phosphanyl]phosphinous acid",
        "(dichlorophosphanyl)(dimethylphosphanyl)phosphinous acid",
        "(amino(ethyl)phosphanyl)(fluoro(methoxy)phosphanyl)phosphinous acid",
        "(bromo(iodo)phosphanyl)(diicosylphosphanyl)phosphinous acid",
    ] {
        let direct =
            parse_p67_3_1_nonfundamental(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(direct.canonical_name, name);
        assert_eq!(direct.kind, NameKind::Preferred);
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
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
    for unsupported in [
        "bis[methyl(ethyl)phosphanyl]phosphinous acid",
        "bis[di(propan-2-yl)phosphanyl]phosphinous acid",
        "(dimethylphosphanyl)(diethylphosphanyl)phosphinous acid",
        "(diethylphosphanyl)(butyl(methyl)phosphanyl)phosphinous acid",
        "bis[methyl(chloro)phosphanyl]phosphinous acid",
        "(dimethylphosphanyl)(dichlorophosphanyl)phosphinous acid",
    ] {
        assert!(
            parse_p67_3_1_nonfundamental(unsupported).is_err(),
            "unexpectedly accepted {unsupported}"
        );
    }
}

#[test]
fn hydroxy_dihalodisulfane_carbonitriles_derive_halogen_prefix_order() {
    for name in [
        "1,1-dibromo-1-hydroxy-1λ4-disulfane-2-carbonitrile",
        "1,1-dichloro-1-hydroxy-1λ4-disulfane-2-carbonitrile",
        "1,1-difluoro-1-hydroxy-1λ4-disulfane-2-carbonitrile",
        "1-bromo-1-hydroxy-1-iodo-1λ4-disulfane-2-carbonitrile",
        "1-chloro-1-fluoro-1-hydroxy-1λ4-disulfane-2-carbonitrile",
    ] {
        let direct =
            parse_p67_3_1_nonfundamental(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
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
    for reversed in [
        "1-hydroxy-1,1-dibromo-1λ4-disulfane-2-carbonitrile",
        "1-fluoro-1-chloro-1-hydroxy-1λ4-disulfane-2-carbonitrile",
    ] {
        assert!(
            parse_p67_3_1_nonfundamental(reversed).is_err(),
            "unexpectedly accepted {reversed}"
        );
    }
}

#[test]
fn arsonochalcogenyl_phosphonic_acids_preserve_bridge_identity_in_both_names() {
    for (preferred, general) in [
        (
            "(arsonoselanyl)phosphonic acid",
            "arsoric phosphoric selenomonoanhydride",
        ),
        (
            "(arsonotellanyl)phosphonic acid",
            "arsoric phosphoric telluromonoanhydride",
        ),
    ] {
        let preferred_graph = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_graph = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert!(preferred_graph
            .graph
            .is_isomorphic_to(&general_graph.graph)
            .unwrap());
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            (NameKind::Systematic, general),
        ] {
            assert_eq!(
                structure_to_name(
                    &preferred_graph.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap()
                .name,
                expected
            );
        }
    }
}

#[test]
fn mixed_chalcogen_oxoacid_anhydrides_use_p42_4_seniority() {
    for (preferred, general) in [
        (
            "sulfuric telluric anhydride",
            "(telluronooxy)hydroxy-λ6-sulfanedione",
        ),
        (
            "selenic telluric anhydride",
            "(telluronooxy)hydroxy-λ6-selanedione",
        ),
    ] {
        let preferred_graph = name_to_structure(&NameInput {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        let general_graph = name_to_structure(&NameInput {
            name: general.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        assert!(preferred_graph
            .graph
            .is_isomorphic_to(&general_graph.graph)
            .unwrap());
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            (NameKind::Systematic, general),
        ] {
            assert_eq!(
                structure_to_name(
                    &preferred_graph.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind
                    },
                )
                .unwrap()
                .name,
                expected
            );
        }
    }
    for rejected in [
        "telluric sulfuric anhydride",
        "(sulfonooxy)hydroxy-λ6-tellanedione",
    ] {
        assert!(parse_p67_3_1_nonfundamental(rejected).is_err());
    }
}

#[test]
fn higher_terminal_phosphanyl_phosphinous_acids_are_name_and_graph_directed() {
    for name in [
        "bis(dihenicosylphosphanyl)phosphinous acid",
        "bis[amino(henicosyl)phosphanyl]phosphinous acid",
        "(dihenicosylphosphanyl)(dimethylphosphanyl)phosphinous acid",
        "(amino(henicosyloxy)phosphanyl)(henicosyl(iodo)phosphanyl)phosphinous acid",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name} forward: {error:?}"))
            .name,
            name
        );
    }
    assert!(parse_p67_3_1_nonfundamental(
        "(dimethylphosphanyl)(dihenicosylphosphanyl)phosphinous acid"
    )
    .is_err());
    assert!(parse_p67_3_1_nonfundamental(
        "bis[henicosyl(amino)phosphanyl]phosphinous acid"
    )
    .is_err());
}

#[test]
fn diligand_phosphanyl_phosphinic_acids_use_the_graph_backed_prefix() {
    for name in [
        "(diaminophosphanyl)phosphinic acid",
        "(dimethoxyphosphanyl)phosphinic acid",
        "(diethoxyphosphanyl)phosphinic acid",
        "(diicosyloxyphosphanyl)phosphinic acid",
        "(dimethylphosphanyl)phosphinic acid",
        "(diicosylphosphanyl)phosphinic acid",
        "(dichlorophosphanyl)phosphinic acid",
        "(bromo(methyl)phosphanyl)phosphinic acid",
        "(fluoro(methoxy)phosphanyl)phosphinic acid",
        "(icosyl(iodo)phosphanyl)phosphinic acid",
    ] {
        let direct =
            parse_p67_3_1_nonfundamental(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
        assert_eq!(
            structure_to_name(
                &public.graph,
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
    assert!(parse_p67_3_1_nonfundamental("[amino(methoxy)phosphanyl]phosphinic acid").is_err());
}

#[test]
fn higher_borate_phosphate_anhydrides_are_name_and_graph_directed() {
    for (preferred, general) in [
        (
            "henicosyl hydrogen {[ethoxy(hydroxy)boranyl]oxy}phosphonate",
            "(ethyl dihydrogen borate) (henicosyl dihydrogen phosphate) anhydride",
        ),
        (
            "methyl hydrogen {[henicosyloxy(hydroxy)boranyl]oxy}phosphonate",
            "(henicosyl dihydrogen borate) (methyl dihydrogen phosphate) anhydride",
        ),
        (
            "henicosyl hydrogen {[henicosyloxy(hydroxy)boranyl]oxy}phosphonate",
            "(henicosyl dihydrogen borate) (henicosyl dihydrogen phosphate) anhydride",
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
        assert!(preferred_parse
            .graph
            .is_isomorphic_to(&general_parse.graph)
            .unwrap());
        let relabeled = relabel_and_reverse(&preferred_parse.graph);
        for (kind, expected) in [
            (NameKind::Preferred, preferred),
            (NameKind::Systematic, general),
        ] {
            assert_eq!(
                structure_to_name(
                    &relabeled,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{expected} forward: {error:?}"))
                .name,
                expected
            );
        }
    }
    assert!(parse_p67_3_1_nonfundamental(
        "heneicosyl hydrogen {[ethoxy(hydroxy)boranyl]oxy}phosphonate"
    )
    .is_err());
    assert!(parse_p67_3_1_nonfundamental(
        "(methyl dihydrogen phosphate) (henicosyl dihydrogen borate) anhydride"
    )
    .is_err());
}

#[test]
fn higher_normal_acidic_anhydrides_are_name_and_graph_directed() {
    // P-67.3.1, PDF p. 723 supplies the three connectivity templates. P-14's
    // shared numerical stems extend their normal organic-acid tail without a
    // C20 candidate-table boundary.
    for (preferred, general) in [
        (
            "(henicosanoyloxy)phosphonic acid",
            "henicosanoic phosphoric monoanhydride",
        ),
        (
            "(henicosanoyloxy)boronic acid",
            "boric henicosanoic monoanhydride",
        ),
        (
            "{[(henicosanoyloxy)carbonyl]oxy}formic acid",
            "dicarbonic henicosanoic monoanhydride",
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
        assert!(preferred_parse
            .graph
            .is_isomorphic_to(&general_parse.graph)
            .unwrap());
        let relabeled = relabel_and_reverse(&preferred_parse.graph);
        assert_eq!(
            structure_to_name(
                &relabeled,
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
                &relabeled,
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
    assert!(parse_p67_3_1_nonfundamental("(henicosanoyloxy)phosphoric acid").is_err());
    assert!(parse_p67_3_1_nonfundamental("heneicosanoic phosphoric monoanhydride").is_err());
}

#[test]
fn mixed_diligand_phosphanyl_phosphinic_acids_sort_the_supported_ligands() {
    // P-67.1.4.1.1.6, PDF p. 707 supplies the hydroxy, amino, and alkoxy
    // phosphanyl ligand vocabulary; P-14.5.1 orders unlike detachable
    // prefixes alphabetically without changing their represented attachment.
    for name in [
        "(amino(hydroxy)phosphanyl)phosphinic acid",
        "(amino(icosyloxy)phosphanyl)phosphinic acid",
        "(ethoxy(hydroxy)phosphanyl)phosphinic acid",
        "(decyloxy(methoxy)phosphanyl)phosphinic acid",
        "(amino(chloro)phosphanyl)phosphinic acid",
        "(ethyl(hydroxy)phosphanyl)phosphinic acid",
    ] {
        let direct =
            parse_p67_3_1_nonfundamental(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} public inverse: {error:?}"));
        assert!(public.graph.is_isomorphic_to(&direct.graph).unwrap());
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
    for reversed in [
        "(hydroxy(amino)phosphanyl)phosphinic acid",
        "(methoxy(ethoxy)phosphanyl)phosphinic acid",
        "(methyl(bromo)phosphanyl)phosphinic acid",
        "(methoxy(fluoro)phosphanyl)phosphinic acid",
    ] {
        assert!(parse_p67_3_1_nonfundamental(reversed).is_err());
    }
}

#[test]
fn higher_diligand_phosphanyl_phosphinic_acids_are_name_and_graph_directed() {
    for name in [
        "(dihenicosyloxyphosphanyl)phosphinic acid",
        "(dihenicosylphosphanyl)phosphinic acid",
        "(amino(henicosyloxy)phosphanyl)phosphinic acid",
        "(henicosyl(iodo)phosphanyl)phosphinic acid",
        "(henicosyl(henicosyloxy)phosphanyl)phosphinic acid",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name} forward: {error:?}"))
            .name,
            name
        );
    }
    assert!(parse_p67_3_1_nonfundamental(
        "(henicosyloxy(amino)phosphanyl)phosphinic acid"
    )
    .is_err());
    assert!(parse_p67_3_1_nonfundamental("(diheneicosylphosphanyl)phosphinic acid").is_err());
}

#[test]
fn mixed_dialkoxyphosphoryl_phosphonates_preserve_all_three_alkyl_roles() {
    for name in [
        "ethyl [(ethoxy(methoxy)phosphoryl)oxy]phosphonate",
        "methyl [(decyloxy(pentyloxy)phosphoryl)oxy]phosphonate",
        "butyl [(icosyloxy(methoxy)phosphoryl)oxy]phosphonate",
    ] {
        let direct =
            parse_p67_3_1_nonfundamental(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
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

    assert!(
        parse_p67_3_1_nonfundamental("ethyl [(methoxy(ethoxy)phosphoryl)oxy]phosphonate").is_err()
    );
    let principal_ethyl =
        parse_p67_3_1_nonfundamental("ethyl [(butoxy(methoxy)phosphoryl)oxy]phosphonate").unwrap();
    let principal_butyl =
        parse_p67_3_1_nonfundamental("butyl [(ethoxy(methoxy)phosphoryl)oxy]phosphonate").unwrap();
    assert!(!principal_ethyl
        .graph
        .is_isomorphic_to(&principal_butyl.graph)
        .unwrap());
}

#[test]
fn higher_dialkoxyphosphoryl_phosphonates_are_name_and_graph_directed() {
    for name in [
        "henicosyl [(ethoxy(methoxy)phosphoryl)oxy]phosphonate",
        "methyl [(henicosyloxy(methoxy)phosphoryl)oxy]phosphonate",
        "ethyl [(dihenicosyloxyphosphoryl)oxy]phosphonate",
        "propyl [(docosyloxy(henicosyloxy)phosphoryl)oxy]phosphonate",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(
            structure_to_name(
                &relabel_and_reverse(&parsed.graph),
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name} forward: {error:?}"))
            .name,
            name
        );
    }
    assert!(parse_p67_3_1_nonfundamental(
        "heneicosyl [(ethoxy(methoxy)phosphoryl)oxy]phosphonate"
    )
    .is_err());
    assert!(parse_p67_3_1_nonfundamental(
        "propyl [(henicosyloxy(docosyloxy)phosphoryl)oxy]phosphonate"
    )
    .is_err());
}

#[test]
fn p67_3_1_rejects_the_printed_historical_and_nonpreferred_constructions() {
    for name in [
        "trimethyl isohypophosphate",
        "1,1,3,3-tetramethyltriphosphan-2-ol",
        "diiodo(thiocyanatido)orthosulfurous acid",
        "orthosulfurodiiodidothiocyanatidous acid",
    ] {
        assert!(matches!(
            parse_p67_3_1_nonfundamental(name),
            Err(NamingFailure::InvalidInput { .. })
        ));
    }
}
