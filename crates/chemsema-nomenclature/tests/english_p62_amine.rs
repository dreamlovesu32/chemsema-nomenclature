use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p62_2_1_primary_alkane_amine_slice_is_bidirectional() {
    for name in [
        "methanamine",
        "ethanamine",
        "propan-1-amine",
        "propan-2-amine",
        "2-methylpropan-1-amine",
        "cyclohexanamine",
        "2-chloroethan-1-amine",
    ] {
        assert_p62_amine_roundtrip("P-62.2.1", name);
    }
}

#[test]
fn p62_2_1_primary_amine_on_heteroatom_slice_is_bidirectional() {
    for name in ["piperidin-1-amine", "1,1,1-trimethylsilanamine"] {
        assert_p62_amine_roundtrip("P-62.2.1", name);
    }
}

#[test]
fn p62_2_1_retained_aniline_is_bidirectional() {
    for name in [
        "aniline",
        "N-methylaniline",
        "4-chloroaniline",
        "4-methylaniline",
    ] {
        assert_p62_amine_roundtrip("P-62.2.1", name);
    }
}

#[test]
fn p62_2_1_source_parent_examples_are_bidirectional() {
    for name in [
        "1-benzofuran-2-amine",
        "quinolin-4-amine",
        "1H-inden-3-amine",
        "1-thiacyclotridecan-3-amine",
        "2,6-dithia-4,8-disiladecan-10-amine",
        "2-methylcyclohexan-1-amine",
    ] {
        assert_p62_amine_roundtrip("P-62.2.1", name);
    }
}

#[test]
fn p62_2_4_primary_alkane_diamine_slice_is_bidirectional() {
    for name in [
        "ethane-1,2-diamine",
        "propane-1,3-diamine",
        "pentane-1,2,5-triamine",
    ] {
        assert_p62_amine_roundtrip("P-62.2.4", name);
    }
}

#[test]
fn p62_2_4_source_polyamine_examples_are_bidirectional() {
    for name in [
        "[1,1'-biphenyl]-4,4'-diamine",
        "3,3'-dimethyl[1,1'-biphenyl]-4,4'-diamine",
        "[1,1'-biphenyl]-3,3',4,4'-tetramine",
        "N1-ethyl-N3-methylpropane-1,3-diamine",
        "N3-ethyl-N3'-methylhexane-3,3-diamine",
        "N3-ethyl-N1,N3'-dimethylhexane-1,3,3,6-tetramine",
        "N4,2-dimethylpentane-2,4-diamine",
        "N2-methylpentane-1,2,5-triamine",
        "N2-ethyl-N1-methylpentane-1,2,5-triamine",
        "N1-(aminomethyl)ethane-1,2-diamine",
        "N1-(2-aminoethyl)-N1,N2,N2-trimethylethane-1,2-diamine",
        "N1,N1'-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)",
        "N1-{2-[(2-aminoethyl)amino]ethyl}-N2-(aminomethyl)ethane-1,2-diamine",
        "3,6,9,12-tetraazatetradecane-1,14-diamine",
        "N1,N1'-[1,4-phenylenedi(ethane-2,1-diyl)]di(propane-1,3-diamine)",
        "N1-(4-aminophenyl)-N4-phenylbenzene-1,4-diamine",
        "2-(4-aminophenyl)-2,4,6-triaza-1,7(1),3,5(1,4)-tetrabenzenaheptaphane-1^4,7^4-diamine",
    ] {
        assert_p62_amine_roundtrip("P-62.2.4", name);
    }
}

#[test]
fn p62_2_2_n_substituted_alkane_amine_slice_is_bidirectional() {
    for name in [
        "N-methylmethanamine",
        "N,N-dimethylmethanamine",
        "N-methylethanamine",
        "N-ethylethanamine",
        "N,N-diethylethanamine",
        "N-ethyl-N-propylbutan-1-amine",
    ] {
        assert_p62_amine_roundtrip("P-62.2.2", name);
    }
}

#[test]
fn p62_2_2_source_examples_are_bidirectional() {
    for name in [
        "N-phenylaniline",
        "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        "N-(2-chloroethyl)propan-1-amine",
        "N-ethyl-N-propylbutan-1-amine",
        "N-phenylpyridin-3-amine",
        "4-methyl-N,N-dipropylpent-4-en-2-yn-1-amine",
        "N,N-dimethyl-4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-amine",
        "N,N-dimethylpent-1-yn-3-amine",
        "N-ethenylbutan-1-amine",
        "N-(2,2-dimethylpropyl)-2-methyl-N-(2-methylprop-2-en-1-yl)prop-2-en-1-amine",
        "N-cyclohexylaniline",
        "N-(furan-2-yl)-1H-pyrrol-2-amine",
        "N-butylcyclopropanamine",
        "N-(5,6,7,8-tetrahydronaphthalen-2-yl)naphthalen-2-amine",
    ] {
        assert_p62_amine_roundtrip("P-62.2.2", name);
    }
}

#[test]
fn p62_amine_slice_rejects_noncanonical_or_out_of_scope_names() {
    assert!(parse_p62_amine("ethan-1-amine").is_err());
    assert!(parse_p62_amine("ethylamine").is_err());
    assert!(parse_p62_amine("methylazane").is_err());
    assert!(parse_p62_amine("(2-methylpropyl)azane").is_err());
    assert!(parse_p62_amine("(2-methylpropyl)amine").is_err());
    assert!(parse_p62_amine("(2-chloroethyl)amine").is_err());
    assert!(parse_p62_amine("methylamine").is_err());
    assert!(parse_p62_amine("dimethylamine").is_err());
    assert!(parse_p62_amine("triethylamine").is_err());
    assert!(parse_p62_amine("diphenylazane").is_err());
    assert!(parse_p62_amine("(diphenyl)amine").is_err());
    assert!(parse_p62_amine("azanediyldibenzene").is_err());
    assert!(parse_p62_amine("triethylazane").is_err());
    assert!(parse_p62_amine("(triethyl)amine").is_err());
    assert!(parse_p62_amine("bis(2-chloroethyl)azane").is_err());
    assert!(parse_p62_amine("bis(2-chloroethyl)amine").is_err());
    assert!(parse_p62_amine("2,2'-dichlorodiethylamine").is_err());
    assert!(parse_p62_amine("(2-chloroethyl)(propyl)azane").is_err());
    assert!(parse_p62_amine("(2-chloroethyl)(propyl)amine").is_err());
    assert!(parse_p62_amine("N-(2-chloroethyl)propylamine").is_err());
    assert!(parse_p62_amine("butyl(ethyl)(propyl)azane").is_err());
    assert!(parse_p62_amine("butyl(ethyl)(propyl)amine").is_err());
    assert!(parse_p62_amine("N-ethyl-N-propylbutylamine").is_err());
    assert!(parse_p62_amine("disilylazane").is_err());
    assert!(parse_p62_amine("(disilyl)amine").is_err());
    assert!(parse_p62_amine("disilazane").is_err());
    assert!(parse_p62_amine("phenyl(pyridin-3-yl)azane").is_err());
    assert!(parse_p62_amine("phenyl(pyridin-3-yl)amine").is_err());
    assert!(parse_p62_amine("N-(pyridin-3-yl)aniline").is_err());
    assert!(parse_p62_amine("N-cyclopropylbutan-1-amine").is_err());
    assert!(parse_p62_amine("5,6,7,8-tetrahydrodi(2-naphthyl)amine").is_err());
    assert!(parse_p62_amine("methyl(ethyl)azane").is_err());
    assert!(parse_p62_amine("N,N-diethylmethanamine").is_err());
    assert!(parse_p62_amine("benzenamine").is_err());
    assert!(parse_p62_amine("N-methylbenzenamine").is_err());
    assert!(parse_p62_amine("4-chlorobenzenamine").is_err());
    assert!(parse_p62_amine("4-methylbenzenamine").is_err());
    assert!(parse_p62_amine("phenylamino").is_err());
    assert!(parse_p62_amine("anilino").is_err());
    assert!(parse_p62_amine("(4-chlorophenyl)amino").is_err());
    assert!(parse_p62_amine("4-chloroanilino").is_err());
    assert!(parse_p62_amine("(4-methylphenyl)amino").is_err());
    assert!(parse_p62_amine("4-methylanilino").is_err());
    assert!(parse_p62_amine("p-toluidine").is_err());
    assert!(parse_p62_amine("p-toluidino").is_err());
    assert!(parse_p62_amine("o-anisidine").is_err());
    assert!(parse_p62_amine("2,3-xylidine").is_err());
    assert!(parse_p62_amine("benzidine").is_err());
    assert!(parse_p62_amine("benzidino").is_err());
    assert!(parse_p62_amine("(4'-amino[1,1'-biphenyl]-4-yl)amino").is_err());
    assert!(parse_p62_amine("3,3'-dimethylbenzidine").is_err());
    assert!(parse_p62_amine("[1,1'-biphenyl]-3,3',4,4'-tetraamine").is_err());
    assert!(parse_p62_amine("ethylenediamine").is_err());
    assert!(parse_p62_amine("(1-benzofuran-2-yl)azane").is_err());
    assert!(parse_p62_amine("(1-benzofuran-2-yl)amine").is_err());
    assert!(parse_p62_amine("(quinolin-4-yl)azane").is_err());
    assert!(parse_p62_amine("(quinolin-4-yl)amine").is_err());
    assert!(parse_p62_amine("4-quinolylamine").is_err());
    assert!(parse_p62_amine("(1H-inden-3-yl)azane").is_err());
    assert!(parse_p62_amine("(1H-inden-3-yl)amine").is_err());
    assert!(parse_p62_amine("2,1-ethanediamine").is_err());
}

#[test]
fn p62_primary_amine_structure_to_name_is_storage_order_invariant() {
    let graph = parse_p62_amine("propane-1,3-diamine").unwrap().graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p62_amine(&reordered).unwrap().name,
        "propane-1,3-diamine"
    );
}

#[test]
fn p62_n_substituted_amine_structure_to_name_is_storage_order_invariant() {
    for name in [
        "N-methylethanamine",
        "N-phenylaniline",
        "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        "N-silylsilanamine",
        "N-phenylpyridin-3-amine",
        "N,N-dimethylpent-1-yn-3-amine",
        "N-cyclohexylaniline",
        "[1,1'-biphenyl]-4,4'-diamine",
        "[1,1'-biphenyl]-3,3',4,4'-tetramine",
        "N1-ethyl-N3-methylpropane-1,3-diamine",
        "N-methylaniline",
        "4-chloroaniline",
        "1-benzofuran-2-amine",
        "quinolin-4-amine",
        "1-thiacyclotridecan-3-amine",
        "2,6-dithia-4,8-disiladecan-10-amine",
    ] {
        let graph = parse_p62_amine(name).unwrap_or_else(|e|panic!("{name} {e:?}")).graph;
        let reordered = reversed_storage_order(graph.clone());
        assert!(graph.is_isomorphic_to(&reordered).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }
}

#[test]
fn p62_2_1_strict_evidence_v2_exercises_public_and_domain_symbols() {
    for name in [
        "methanamine",
        "N-methylaniline",
        "4-chloroaniline",
        "4-methylaniline",
        "1-benzofuran-2-amine",
        "quinolin-4-amine",
        "1H-inden-3-amine",
        "1-thiacyclotridecan-3-amine",
        "2,6-dithia-4,8-disiladecan-10-amine",
        "2-methylcyclohexan-1-amine",
        "piperidin-1-amine",
        "1,1,1-trimethylsilanamine",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap_or_else(|e|panic!("{name} {e:?}"));
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.2.1")
        );

        let parsed_public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed_public
                .graph
                .is_isomorphic_to(&parsed_direct.graph)
                .unwrap()
        );

        let named_public = structure_to_name(
            &parsed_public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named_public.name, name);

        let reordered = reversed_storage_order(parsed_direct.graph.clone());
        assert!(reordered.is_isomorphic_to(&parsed_direct.graph).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }

    for rejected in [
        "methylazane",
        "methylamine",
        "N-methylbenzenamine",
        "4-chlorobenzenamine",
        "p-toluidine",
        "p-toluidino",
        "anilino",
        "(quinolin-4-yl)amine",
    ] {
        assert!(parse_p62_amine(rejected).is_err());
    }
}

#[test]
fn p62_2_2_strict_evidence_v2_exercises_public_and_domain_symbols() {
    for name in [
        "N-phenylaniline",
        "N,N-diethylethanamine",
        "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        "N-(2-chloroethyl)propan-1-amine",
        "N-ethyl-N-propylbutan-1-amine",
        "N-phenylpyridin-3-amine",
        "4-methyl-N,N-dipropylpent-4-en-2-yn-1-amine",
        "N,N-dimethylpent-1-yn-3-amine",
        "N-ethenylbutan-1-amine",
        "N-cyclohexylaniline",
        "N-butylcyclopropanamine",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap_or_else(|e|panic!("{name} {e:?}"));
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.2.2")
        );

        let parsed_public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed_public
                .graph
                .is_isomorphic_to(&parsed_direct.graph)
                .unwrap()
        );

        let named_public = structure_to_name(
            &parsed_public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named_public.name, name);

        let reordered = reversed_storage_order(parsed_direct.graph.clone());
        assert!(reordered.is_isomorphic_to(&parsed_direct.graph).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }

    for rejected in [
        "diphenylazane",
        "(diphenyl)amine",
        "triethylamine",
        "butyl(ethyl)(propyl)azane",
        "N-ethyl-N-propylbutylamine",
        "N-(pyridin-3-yl)aniline",
        "N-cyclopropylbutan-1-amine",
    ] {
        assert!(parse_p62_amine(rejected).is_err());
    }
}

#[test]
fn p62_2_4_strict_evidence_v2_exercises_public_and_domain_symbols() {
    for name in [
        "ethane-1,2-diamine",
        "pentane-1,2,5-triamine",
        "[1,1'-biphenyl]-4,4'-diamine",
        "3,3'-dimethyl[1,1'-biphenyl]-4,4'-diamine",
        "[1,1'-biphenyl]-3,3',4,4'-tetramine",
        "N1-ethyl-N3-methylpropane-1,3-diamine",
        "N2-methylpentane-1,2,5-triamine",
        "N2-ethyl-N1-methylpentane-1,2,5-triamine",
        "N1-(aminomethyl)ethane-1,2-diamine",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap_or_else(|e|panic!("{name} {e:?}"));
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.2.4")
        );

        let parsed_public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed_public
                .graph
                .is_isomorphic_to(&parsed_direct.graph)
                .unwrap()
        );

        let named_public = structure_to_name(
            &parsed_public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named_public.name, name);

        let reordered = reversed_storage_order(parsed_direct.graph.clone());
        assert!(reordered.is_isomorphic_to(&parsed_direct.graph).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }

    for rejected in [
        "benzidine",
        "3,3'-dimethylbenzidine",
        "ethylenediamine",
        "[1,1'-biphenyl]-3,3',4,4'-tetraamine",
    ] {
        assert!(parse_p62_amine(rejected).is_err());
    }
}

fn assert_p62_amine_roundtrip(section: &str, name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap_or_else(|e|panic!("{name} {e:?}"));
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == section)
    );
    validate_decision_trace(&named_direct.decisions).unwrap();

    let parsed_public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed_public.canonical_name, name);
    assert!(
        parsed_public
            .graph
            .is_isomorphic_to(&parsed_direct.graph)
            .unwrap()
    );

    let named_public = structure_to_name(
        &parsed_public.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named_public.name, name);
    if matches!(section, "P-62.2.1" | "P-62.2.2" | "P-62.2.4") {
        assert!(
            named_public
                .warnings
                .iter()
                .all(|warning| !warning.contains("not whole-leaf completion")
                    && !warning.contains("not whole-leaf complete"))
        );
    } else {
        assert!(
            named_public
                .warnings
                .iter()
                .any(|warning| warning.contains("not whole-leaf completion")
                    || warning.contains("not whole-leaf complete"))
        );
    }
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}

// P-62.2.2.1, V3 p.512 explicitly designates the carbon-free example as preselected.
#[test]
fn p62_2_2_silane_source_is_preselected() {
    let name = "N-silylsilanamine";
    let graph = chemsema_nomenclature::smiles::parse_smiles("[SiH3]N[SiH3]").unwrap();
    let parsed = parse_p62_amine(name).unwrap_or_else(|e| panic!("{name} {e:?}"));
    assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
    let named = name_p62_amine(&reversed_storage_order(graph.clone())).unwrap();
    assert_eq!(named.name, name);
    assert!(
        named
            .decisions
            .iter()
            .any(|d| d.source_section == "P-62.2.2")
    );
    validate_decision_trace(&named.decisions).unwrap();
    for kind in [NameKind::Systematic, NameKind::Preferred] {
        let p = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        });
        let n = structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        );
        if kind == NameKind::Preferred {
            assert!(p.is_err() && n.is_err());
        } else {
            assert!(p.unwrap().graph.is_isomorphic_to(&graph).unwrap());
            assert_eq!(n.unwrap().name, name);
        }
    }
}
