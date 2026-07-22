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
    assert_p62_amine_roundtrip("P-62.2.1", "aniline");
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
fn p62_amine_slice_rejects_noncanonical_or_out_of_scope_names() {
    assert!(parse_p62_amine("ethan-1-amine").is_err());
    assert!(parse_p62_amine("ethylamine").is_err());
    assert!(parse_p62_amine("methylazane").is_err());
    assert!(parse_p62_amine("(2-methylpropyl)azane").is_err());
    assert!(parse_p62_amine("(2-chloroethyl)amine").is_err());
    assert!(parse_p62_amine("dimethylamine").is_err());
    assert!(parse_p62_amine("triethylamine").is_err());
    assert!(parse_p62_amine("butyl(ethyl)(propyl)azane").is_err());
    assert!(parse_p62_amine("N-ethyl-N-propylbutylamine").is_err());
    assert!(parse_p62_amine("methyl(ethyl)azane").is_err());
    assert!(parse_p62_amine("N,N-diethylmethanamine").is_err());
    assert!(parse_p62_amine("benzenamine").is_err());
    assert!(parse_p62_amine("p-toluidine").is_err());
    assert!(parse_p62_amine("o-anisidine").is_err());
    assert!(parse_p62_amine("2,3-xylidine").is_err());
    assert!(parse_p62_amine("benzidine").is_err());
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
    let graph = parse_p62_amine("N-methylethanamine").unwrap().graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p62_amine(&reordered).unwrap().name,
        "N-methylethanamine"
    );
}

fn assert_p62_amine_roundtrip(section: &str, name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap();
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
    assert!(
        named_public
            .warnings
            .iter()
            .any(|warning| warning.contains("not whole-leaf completion")
                || warning.contains("not whole-leaf complete"))
    );
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
