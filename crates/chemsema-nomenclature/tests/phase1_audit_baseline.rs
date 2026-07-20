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
fn blue_book_phase1_audit_covers_every_leaf_without_claiming_implementation() {
    let root = workspace_root();
    let catalog: Value = serde_json::from_str(
        &fs::read_to_string(root.join("coverage/blue-book-2013-v3-sections.json")).unwrap(),
    )
    .unwrap();
    let audit: Value = serde_json::from_str(
        &fs::read_to_string(root.join("coverage/blue-book-2013-v3-phase1-audit.json")).unwrap(),
    )
    .unwrap();

    let leaf_ids: BTreeSet<String> = catalog["sections"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|section| section["leaf"].as_bool().unwrap())
        .map(|section| section["id"].as_str().unwrap().to_string())
        .collect();
    assert_eq!(leaf_ids.len(), 1098);

    let mut audit_ids = BTreeSet::new();
    for record in audit["records"].as_array().unwrap() {
        let id = record["id"].as_str().unwrap();
        assert!(leaf_ids.contains(id));
        assert_eq!(record["phaseLevel"], "L1-source-located");
        assert_eq!(record["auditStatus"], "phase1-complete");
        assert_eq!(record["digestStatus"], "pending-rule-digest");
        assert_eq!(record["implementationStatus"], "not-claimed-by-phase1");
        assert_eq!(record["rereadRequiredForImplementation"], true);
        assert!(!record["sourcePdfPages"].as_array().unwrap().is_empty());
        audit_ids.insert(id.to_string());
    }
    assert_eq!(audit_ids, leaf_ids);
}
