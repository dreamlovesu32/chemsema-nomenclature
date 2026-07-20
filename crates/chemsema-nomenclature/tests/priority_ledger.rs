use std::collections::BTreeSet;
use std::fs;
use std::path::PathBuf;

use serde_json::Value;

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .to_path_buf()
}

#[test]
fn blue_book_priority_ledger_has_auditable_profiles() {
    let root = workspace_root();
    let catalog: Value = serde_json::from_str(
        &fs::read_to_string(root.join("coverage/blue-book-2013-v3-sections.json")).unwrap(),
    )
    .unwrap();
    let ledger: Value = serde_json::from_str(
        &fs::read_to_string(root.join("coverage/priority/blue-book-2013-v3-priority.json"))
            .unwrap(),
    )
    .unwrap();

    assert_eq!(
        ledger["schema"],
        "chemsema-nomenclature/normative-priority-ledger/1"
    );
    assert_eq!(ledger["ruleSet"], "en-iupac-blue-book-2013-v3");
    assert!(
        ledger["completionPolicy"]
            .as_str()
            .unwrap()
            .contains("priorityProfile")
    );
    assert!(ledger["defaultPriorityPolicy"].as_array().unwrap().len() >= 5);

    let leaf_ids: BTreeSet<&str> = catalog["sections"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|section| section["leaf"].as_bool().unwrap())
        .map(|section| section["id"].as_str().unwrap())
        .collect();

    let mut ids = BTreeSet::new();
    let records = ledger["records"].as_array().unwrap();
    assert!(records.len() >= 5);

    for record in records {
        let id = record["id"].as_str().unwrap();
        assert!(ids.insert(id), "duplicate priority profile id: {id}");
        assert!(id.starts_with("priority.en.iupac2013."));
        assert_ne!(record["title"].as_str().unwrap(), "");
        assert!(
            matches!(
                record["status"].as_str().unwrap(),
                "officially-sourced-runtime-slice" | "officially-sourced-runtime-policy"
            ),
            "unexpected status for {id}"
        );

        let sections = record["sections"].as_array().unwrap();
        assert!(!sections.is_empty(), "{id} has no sections");
        for section in sections {
            let section = section.as_str().unwrap();
            assert!(
                leaf_ids.contains(section),
                "{id} references non-leaf or missing section {section}"
            );
        }

        let chain = record["priorityChain"].as_array().unwrap();
        assert!(!chain.is_empty(), "{id} has no priorityChain");
        for (index, item) in chain.iter().enumerate() {
            assert_eq!(
                item["rank"].as_u64().unwrap(),
                (index + 1) as u64,
                "{id} priority ranks must be contiguous and ordered"
            );
            assert_ne!(item["criterion"].as_str().unwrap(), "");
            assert_ne!(item["appliesTo"].as_str().unwrap(), "");
        }

        assert!(
            !record["applicability"].as_array().unwrap().is_empty(),
            "{id} must define applicability"
        );
        assert!(
            !record["sourceEvidence"].as_array().unwrap().is_empty(),
            "{id} must cite official or frozen source evidence"
        );
        assert!(
            !record["implementationRefs"].as_array().unwrap().is_empty(),
            "{id} must cite implementation refs"
        );
        assert!(
            !record["testRefs"].as_array().unwrap().is_empty(),
            "{id} must cite tests"
        );
        assert_ne!(record["runtimeBoundary"].as_str().unwrap(), "");
        assert!(
            !record["mustNotInfer"].as_array().unwrap().is_empty(),
            "{id} must state non-inference boundaries"
        );

        for source in record["sourceEvidence"].as_array().unwrap() {
            let source_type = source["type"].as_str().unwrap();
            assert!(
                matches!(
                    source_type,
                    "local-pdf" | "official-html" | "official-contents"
                ),
                "{id} has unsupported source evidence type {source_type}"
            );
            if source_type == "local-pdf" {
                let path = source["path"].as_str().unwrap();
                assert!(
                    root.join(path).exists(),
                    "{id} local source path does not exist: {path}"
                );
                assert!(
                    !source["pages"].as_array().unwrap().is_empty(),
                    "{id} local source must include page locators"
                );
            } else {
                assert!(
                    source["url"]
                        .as_str()
                        .unwrap()
                        .starts_with("https://iupac."),
                    "{id} online source must be an official IUPAC URL"
                );
            }
        }
    }
}

#[test]
fn p74_p75_p77_priority_profiles_encode_known_conflicts() {
    let root = workspace_root();
    let ledger: Value = serde_json::from_str(
        &fs::read_to_string(root.join("coverage/priority/blue-book-2013-v3-priority.json"))
            .unwrap(),
    )
    .unwrap();
    let records = ledger["records"].as_array().unwrap();

    let p74 = records
        .iter()
        .find(|record| record["id"] == "priority.en.iupac2013.p74.zwitterion.anion-before-cation")
        .unwrap();
    assert_eq!(
        p74["priorityChain"][0]["criterion"],
        "anionic-center-seniority"
    );
    assert!(
        p74["knownDivergences"]
            .as_array()
            .unwrap()
            .iter()
            .any(|item| item["authority"] == "CAS")
    );

    let p75 = records
        .iter()
        .find(|record| {
            record["id"] == "priority.en.iupac2013.p75.radical-before-anion-before-cation"
        })
        .unwrap();
    let p75_chain: Vec<_> = p75["priorityChain"]
        .as_array()
        .unwrap()
        .iter()
        .map(|item| item["criterion"].as_str().unwrap())
        .collect();
    assert_eq!(
        p75_chain,
        vec![
            "radical-center-seniority",
            "anionic-center-seniority",
            "cationic-center-seniority"
        ]
    );
    assert!(p75["applicability"].as_array().unwrap().iter().any(|item| {
        item.as_str()
            .unwrap()
            .contains("at least one radical center and at least one ionic center")
    }));

    let p77 = records
        .iter()
        .find(|record| {
            record["id"] == "priority.en.iupac2013.p77.organic-base-salts.p7712-before-p7713"
        })
        .unwrap();
    let p77_chain: Vec<_> = p77["priorityChain"]
        .as_array()
        .unwrap()
        .iter()
        .map(|item| item["criterion"].as_str().unwrap())
        .collect();
    assert_eq!(
        p77_chain,
        vec![
            "binary-cation-anion-name",
            "substitutive-monosalt-of-di-or-polyamine",
            "traditional-method-fallback"
        ]
    );
    assert!(
        p77["mustNotInfer"]
            .as_array()
            .unwrap()
            .iter()
            .any(|item| { item.as_str().unwrap().contains("traditional salt name") })
    );
}
