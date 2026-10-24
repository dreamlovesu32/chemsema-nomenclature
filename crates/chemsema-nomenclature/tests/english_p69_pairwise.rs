use chemsema_nomenclature::english::{P6923LigandName, p69_2_3_source_names, render_p69_2_3_name};
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p69_2_3_every_printed_name_uses_the_public_parse_and_graph_routes() {
    let source_names = p69_2_3_source_names();
    for pair in source_names.chunks_exact(2) {
        let expected_graph_name = pair[0];
        for name in pair {
            let parsed = EnglishIupac2013Engine
                .parse_name(&NameInput {
                    name: (*name).into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Systematic),
                })
                .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
            let named = EnglishIupac2013Engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Systematic,
                    },
                )
                .unwrap_or_else(|error| panic!("failed to name graph for {name}: {error:?}"));

            assert_eq!(parsed.canonical_name, *name);
            assert_eq!(named.name, expected_graph_name);
            assert_eq!(named.kind, NameKind::Systematic);
            assert!(named.decisions.iter().any(|decision| {
                decision.source_section == "P-69.2.3" && decision.rule_id == "en.iupac2013.p-69.2.3"
            }));
        }
    }
}

#[test]
fn p69_2_3_orders_by_the_unmultiplied_ligand_name() {
    let ligands = [
        P6923LigandName {
            alphabetical_key: "triethylphosphane",
            rendered: "bis(triethylphosphane)",
        },
        P6923LigandName {
            alphabetical_key: "methanido",
            rendered: "(methanido)",
        },
        P6923LigandName {
            alphabetical_key: "acetyl",
            rendered: "acetyl",
        },
    ];
    assert_eq!(
        render_p69_2_3_name(&ligands, "platinum").unwrap(),
        "acetyl(methanido)bis(triethylphosphane)platinum"
    );
}

#[test]
fn p69_2_3_generates_pairwise_alkyl_halide_complexes() {
    // P-69.2.3, PDF p. 777: sorting uses bromido/chlorido/etc. without its
    // multiplicative prefix, and all ligand names precede the metal.
    for name in [
        "dibromido(ethanido)platinum",
        "tetrafluorido(methanido)zirconium",
        "(ethanido)triiodidohafnium",
        "(butan-1-ido)chloridohydridozirconium",
        "bromidodihydrido(propan-1-ido)titanium",
        "chlorido(ethanido)gold",
        "dibromido(methanido)scandium",
        "(butan-1-ido)hydridoiodidocopernicium",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-69.2.3")
        );
    }
}

#[test]
fn p69_2_3_never_hides_metal_bound_hydrogen() {
    // P-69.2.3, PDF p. 777: metal-bound hydrogen must always be indicated by
    // `hydrido`; multiplicity is ignored when alphabetizing the ligand list.
    for name in [
        "chloridohydrido(methanido)titanium",
        "(ethanido)dihydridoiodidoplatinum",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            })
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let metal = parsed
            .graph
            .atoms
            .iter()
            .find(|atom| matches!(atom.atomic_number, 22 | 40 | 72 | 78))
            .unwrap();
        assert!(metal.implicit_hydrogens > 0, "{name}");
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap();
        assert_eq!(named.name, name);
        assert!(named.decisions.iter().any(|decision| {
            decision.rule_id == "en.iupac2013.p-69.2.3.hydrido"
                && decision.summary.contains("every represented")
        }));
    }
}

#[test]
fn p69_2_3_explicitly_records_metal_bound_hydrogen_as_hydrido() {
    let parsed = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "dihydrido(naphthalen-2-ido)rhenium".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap();
    assert!(parsed.decisions.iter().any(|decision| {
        decision.rule_id == "en.iupac2013.p-69.2.3.hydrido" && decision.summary.contains("hydrido")
    }));
}

#[test]
fn p69_2_3_rejects_preferred_name_requests() {
    let error = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "trichlorido(methanido)titanium".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_err();
    assert!(format!("{error:?}").contains("does not match requested"));
}
