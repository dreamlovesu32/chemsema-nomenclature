use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use chemsema_nomenclature::english::name_alkane;
use chemsema_nomenclature::{ChemicalGraphV1, NamingFailure};
use serde_json::Value;

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root")
}

fn read_cases(relative: &str) -> Vec<Value> {
    let path = workspace_root().join(relative);
    BufReader::new(File::open(path).expect("case corpus"))
        .lines()
        .filter_map(|line| {
            let line = line.expect("case line");
            (!line.trim().is_empty()).then(|| serde_json::from_str(&line).expect("case JSON"))
        })
        .collect()
}

fn graph_from_case(case: &Value) -> ChemicalGraphV1 {
    serde_json::from_value(case["structure"]["graph"].clone()).expect("ChemicalGraphV1")
}

fn expected_english_name(case: &Value) -> Option<&str> {
    case["assertions"].as_array()?.iter().find_map(|assertion| {
        (assertion["kind"] == "gold-name" && assertion["language"] == "en")
            .then(|| assertion["name"].as_str())
            .flatten()
    })
}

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
    changed.components.reverse();
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
    }
    changed
}

#[test]
fn blue_book_alkane_gold_names_are_generated() {
    let cases = read_cases("cases/normative/en/blue-book-2013-alkanes.jsonl");
    assert_eq!(cases.len(), 6);
    for case in cases {
        let expected = expected_english_name(&case).expect("English gold name");
        let graph = graph_from_case(&case);
        let result = name_alkane(&graph).unwrap_or_else(|error| {
            panic!("{} should be named, got {error:?}", case["id"]);
        });
        assert_eq!(result.name, expected, "{}", case["id"]);
        assert!(!result.decisions.is_empty());
        if case["id"] == "en.iupac2013.p14.5.2.7-2-4-dimethylpentyl-5-ethyltridecane" {
            let rule_ids: Vec<&str> = result
                .decisions
                .iter()
                .map(|decision| decision.rule_id.as_str())
                .collect();
            assert!(rule_ids.contains(&"en.iupac2013.p46.1"));
            assert!(rule_ids.contains(&"en.iupac2013.p57.1"));
            assert!(rule_ids.contains(&"en.iupac2013.p14.5.2"));
        }
    }
}

#[test]
fn generated_alkanes_are_deterministic_under_atom_and_bond_relabeling() {
    let cases = read_cases("cases/generated/alkanes-c01-c10.jsonl");
    assert_eq!(cases.len(), 150);
    let mut named = 0usize;
    let mut unsupported = 0usize;
    let mut unsupported_ids = Vec::new();
    for case in cases {
        let graph = graph_from_case(&case);
        let permuted = relabel_and_reverse(&graph);
        let original = name_alkane(&graph);
        let changed = name_alkane(&permuted);
        match (original, changed) {
            (Ok(left), Ok(right)) => {
                assert_eq!(left.name, right.name, "{}", case["id"]);
                named += 1;
            }
            (
                Err(NamingFailure::Unsupported {
                    rule_area: left, ..
                }),
                Err(NamingFailure::Unsupported {
                    rule_area: right, ..
                }),
            ) => {
                assert_eq!(left, right, "{}", case["id"]);
                unsupported += 1;
                unsupported_ids.push(case["id"].as_str().expect("case id").to_owned());
            }
            (left, right) => panic!(
                "{} changed outcome after relabeling: {left:?} vs {right:?}",
                case["id"]
            ),
        }
    }
    assert_eq!(named + unsupported, 150);
    eprintln!(
        "C1-C10 alkane coverage: {named} named, {unsupported} unsupported: {unsupported_ids:?}"
    );
    assert!(
        named >= 100,
        "initial slice should name most C1-C10 alkanes"
    );
}

#[test]
fn out_of_scope_multiple_bond_is_explicitly_unsupported() {
    let case = read_cases("cases/normative/en/blue-book-2013-alkanes.jsonl")
        .into_iter()
        .find(|case| case["id"] == "en.iupac2013.p15.1.7.1.pentane")
        .expect("pentane case");
    let mut graph = graph_from_case(&case);
    graph.bonds[0].kind = chemsema_nomenclature::graph::BondKind::Double;
    assert!(matches!(
        name_alkane(&graph),
        Err(NamingFailure::Unsupported { rule_area, .. })
            if rule_area == "P-31 unsaturated hydrocarbons"
    ));
}
