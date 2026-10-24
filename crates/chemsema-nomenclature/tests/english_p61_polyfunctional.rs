use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

const SOURCE_NAMES: &[(&str, &str)] = &[
    ("P-61.11.1", "N′-nitro-N-nitroso-N-propylguanidine"),
    ("P-61.11.2", "1,1,1-trichloro-5,5,5-trimethylpentasilane"),
];

#[test]
fn p61_11_senior_parent_source_names_are_public_bidirectional() {
    for &(section, name) in SOURCE_NAMES {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name} parse: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == section)
        );
        validate_decision_trace(&parsed.decisions).unwrap();

        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|error| panic!("{name} name: {error:?}"));
        assert_eq!(named.name, name);
        validate_decision_trace(&named.decisions).unwrap();

        let reordered = reversed_storage_order(parsed.graph);
        assert_eq!(
            structure_to_name(
                &reordered,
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
}

#[test]
fn p61_11_source_graphs_preserve_the_drawn_compositions() {
    let guanidine = parse(SOURCE_NAMES[0].1);
    assert_eq!(element_count(&guanidine, 6), 4);
    assert_eq!(element_count(&guanidine, 7), 5);
    assert_eq!(element_count(&guanidine, 8), 3);

    let pentasilane = parse(SOURCE_NAMES[1].1);
    assert_eq!(element_count(&pentasilane, 6), 3);
    assert_eq!(element_count(&pentasilane, 14), 5);
    assert_eq!(element_count(&pentasilane, 17), 3);
}

fn parse(name: &str) -> ChemicalGraphV1 {
    name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph
}

fn element_count(graph: &ChemicalGraphV1, atomic_number: u8) -> usize {
    graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == atomic_number)
        .count()
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}
