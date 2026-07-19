use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use flate2::read::GzDecoder;
use serde::Deserialize;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

const CASE_SCHEMA: &str = "chemsema-nomenclature/test-case/1";
const GRAPH_SCHEMA: &str = "chemsema-nomenclature/chemical-graph/1";

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().skip(1).collect();
    match args.as_slice() {
        [command] if command == "validate" => validate_all_cases(),
        [command] if command == "validate-datasets" => validate_datasets(),
        [command] if command == "validate-coverage" => validate_blue_book_coverage(),
        [command, max_carbons, output] if command == "alkanes" => {
            let max_carbons: usize = max_carbons.parse()?;
            generate_alkanes(max_carbons, Path::new(output))
        }
        _ => Err("usage: chemsema-casegen validate | validate-datasets | validate-coverage | alkanes <max-carbons> <output.jsonl>".into()),
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeSectionCatalog {
    schema: String,
    source_sha256: String,
    section_count: usize,
    leaf_section_count: usize,
    leaf_counts_by_chapter: BTreeMap<String, usize>,
    appendix_leaf_count: usize,
    sections: Vec<NormativeSectionRecord>,
}

#[derive(Deserialize)]
struct NormativeSectionRecord {
    id: String,
    title: String,
    chapter: usize,
    leaf: bool,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeImplementationOverlay {
    schema: String,
    catalog: String,
    completion_policy: String,
    records: Vec<NormativeImplementationRecord>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeImplementationRecord {
    id: String,
    structure_to_name: String,
    name_to_structure: String,
    note: String,
}

#[derive(Deserialize)]
struct NormativeBatch {
    schema: String,
    id: String,
    language: String,
    document: String,
    #[serde(rename = "baselineUnmappedDenominator")]
    baseline_unmapped_denominator: usize,
    target: String,
    sections: Vec<NormativeBatchSection>,
}

#[derive(Deserialize)]
struct NormativeBatchSection {
    order: usize,
    id: String,
    workstream: String,
    #[serde(default)]
    title: String,
    #[serde(default, rename = "sourcePdfPage")]
    source_pdf_page: Option<usize>,
    #[serde(default, rename = "researchPdfPage")]
    research_pdf_page: Option<usize>,
    #[serde(default, rename = "evidenceStatus")]
    evidence_status: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeBatchAudit {
    schema: String,
    batch: String,
    source_pdf: String,
    reviewed_on: String,
    test_file: String,
    test_prefix: String,
    review_policy: String,
    groups: Vec<NormativeAuditGroup>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeAuditGroup {
    id: String,
    sections: Vec<String>,
    source_pdf_pages: [usize; 2],
    public_apis: Vec<String>,
}

fn validate_blue_book_coverage() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    if catalog.schema != "chemsema-nomenclature/normative-section-catalog/1" {
        return Err("invalid normative section catalog schema".into());
    }
    if catalog.section_count != catalog.sections.len() || catalog.section_count != 1431 {
        return Err("frozen Blue Book section count changed".into());
    }
    let mut ids = HashSet::new();
    for record in &catalog.sections {
        if record.id.is_empty() || record.title.is_empty() || !ids.insert(record.id.as_str()) {
            return Err(format!("invalid or duplicate coverage section: {}", record.id).into());
        }
        if record.chapter > 10 {
            return Err(format!("invalid coverage chapter for {}", record.id).into());
        }
    }
    let leaf_count = catalog.sections.iter().filter(|record| record.leaf).count();
    if leaf_count != catalog.leaf_section_count || leaf_count != 1098 {
        return Err("frozen Blue Book leaf denominator changed".into());
    }
    let appendix_count = catalog
        .sections
        .iter()
        .filter(|record| record.leaf && record.chapter == 0)
        .count();
    if appendix_count != catalog.appendix_leaf_count || appendix_count != 3 {
        return Err("Blue Book appendix denominator changed".into());
    }
    let expected = [106, 177, 52, 81, 79, 266, 87, 37, 83, 127];
    for (chapter, expected_count) in (1..=10).zip(expected) {
        let actual = catalog
            .sections
            .iter()
            .filter(|record| record.leaf && record.chapter == chapter)
            .count();
        if actual != expected_count
            || catalog.leaf_counts_by_chapter.get(&chapter.to_string()) != Some(&expected_count)
        {
            return Err(format!("Blue Book P-{chapter} leaf denominator changed").into());
        }
    }
    let pdf = root.join("reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf");
    if sha256_file(&pdf)? != catalog.source_sha256.to_ascii_uppercase() {
        return Err("coverage catalog source PDF hash mismatch".into());
    }
    let overlay_path = root.join("coverage/blue-book-2013-v3-implementation.json");
    let overlay: NormativeImplementationOverlay =
        serde_json::from_reader(BufReader::new(File::open(overlay_path)?))?;
    if overlay.schema != "chemsema-nomenclature/normative-implementation-overlay/1"
        || overlay.catalog != "blue-book-2013-v3-sections.json"
        || overlay.completion_policy.is_empty()
    {
        return Err("invalid normative implementation overlay metadata".into());
    }
    let leaf_ids: HashSet<&str> = catalog
        .sections
        .iter()
        .filter(|record| record.leaf)
        .map(|record| record.id.as_str())
        .collect();
    let mut reviewed_ids = HashSet::new();
    let valid_statuses = ["unsupported", "partial", "verified", "not-applicable"];
    let mut complete = 0usize;
    for record in &overlay.records {
        if !leaf_ids.contains(record.id.as_str()) || !reviewed_ids.insert(record.id.as_str()) {
            return Err(format!(
                "invalid, non-leaf, or duplicate implementation record: {}",
                record.id
            )
            .into());
        }
        if !valid_statuses.contains(&record.structure_to_name.as_str())
            || !valid_statuses.contains(&record.name_to_structure.as_str())
            || record.note.is_empty()
        {
            return Err(format!("invalid implementation status for {}", record.id).into());
        }
        let cleared = |status: &str| matches!(status, "verified" | "not-applicable");
        if cleared(&record.structure_to_name) && cleared(&record.name_to_structure) {
            complete += 1;
        }
    }
    println!(
        "validated Blue Book coverage: {} catalog sections, {} leaf denominator, {} reviewed leaves, {} bidirectionally complete ({:.3}%)",
        catalog.section_count,
        catalog.leaf_section_count,
        overlay.records.len(),
        complete,
        complete as f64 * 100.0 / catalog.leaf_section_count as f64
    );
    for chapter in 0..=10 {
        let denominator = catalog
            .sections
            .iter()
            .filter(|record| record.leaf && record.chapter == chapter)
            .count();
        let reviewed = overlay
            .records
            .iter()
            .filter(|record| {
                catalog
                    .sections
                    .iter()
                    .any(|section| section.id == record.id && section.chapter == chapter)
            })
            .count();
        let completed = overlay
            .records
            .iter()
            .filter(|record| {
                let belongs = catalog
                    .sections
                    .iter()
                    .any(|section| section.id == record.id && section.chapter == chapter);
                let cleared = |status: &str| matches!(status, "verified" | "not-applicable");
                belongs && cleared(&record.structure_to_name) && cleared(&record.name_to_structure)
            })
            .count();
        let label = if chapter == 0 {
            "appendices".to_owned()
        } else {
            format!("P-{chapter}")
        };
        println!(
            "  {label}: {completed}/{denominator} complete, {reviewed} reviewed/mapped, {} unmapped",
            denominator - reviewed
        );
    }
    validate_normative_batch(
        &root,
        &leaf_ids,
        &overlay,
        "en-003-p10-p24-foundation-100",
        993,
        100,
        "en003_",
    )?;
    validate_normative_batch(
        &root,
        &leaf_ids,
        &overlay,
        "en-004-p24-p32-advanced-150",
        893,
        150,
        "en004_",
    )?;
    validate_normative_batch(
        &root,
        &leaf_ids,
        &overlay,
        "en-005-p32-p63-preferred-200",
        743,
        200,
        "en005_",
    )?;
    validate_active_normative_batch(
        &root,
        &catalog,
        &overlay,
        "en-006-p63-p73-specialized-250",
        543,
        250,
    )?;
    Ok(())
}

fn validate_active_normative_batch(
    root: &Path,
    catalog: &NormativeSectionCatalog,
    overlay: &NormativeImplementationOverlay,
    batch_id: &str,
    baseline_unmapped_denominator: usize,
    required_sections: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let path = root.join(format!("coverage/batches/{batch_id}.json"));
    let batch: NormativeBatch = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    if batch.schema != "chemsema-nomenclature/normative-batch/1"
        || batch.id != batch_id
        || batch.language != "en"
        || batch.document != "IUPAC Blue Book 2013 V3"
        || batch.baseline_unmapped_denominator != baseline_unmapped_denominator
        || batch.target.is_empty()
        || batch.sections.len() != required_sections
    {
        return Err(format!("invalid active normative batch metadata: {batch_id}").into());
    }
    let catalog_by_id: BTreeMap<&str, &NormativeSectionRecord> = catalog
        .sections
        .iter()
        .map(|section| (section.id.as_str(), section))
        .collect();
    let overlay_by_id: BTreeMap<&str, &NormativeImplementationRecord> = overlay
        .records
        .iter()
        .map(|record| (record.id.as_str(), record))
        .collect();
    let evidence_tests = fs::read_to_string(
        root.join("crates/chemsema-nomenclature/tests/en006_section_evidence.rs"),
    )?;
    let mut ids = HashSet::new();
    let mut verified = 0usize;
    for (index, section) in batch.sections.iter().enumerate() {
        let catalog_section = catalog_by_id.get(section.id.as_str()).ok_or_else(|| {
            format!(
                "active batch section is absent from catalog: {}",
                section.id
            )
        })?;
        if section.order != index + 1
            || !catalog_section.leaf
            || !ids.insert(section.id.as_str())
            || section.workstream.is_empty()
            || section.title != catalog_section.title
        {
            return Err(format!("invalid active batch section metadata: {}", section.id).into());
        }
        match section.evidence_status.as_str() {
            "pending" => {
                if section.source_pdf_page.is_some()
                    || overlay_by_id.contains_key(section.id.as_str())
                    || !matches!(section.research_pdf_page, Some(543..=814))
                {
                    return Err(format!(
                        "pending active-batch section must have a research locator but no accepted citation or overlay record: {}",
                        section.id
                    )
                    .into());
                }
            }
            "verified" => {
                if !matches!(section.source_pdf_page, Some(543..=814)) {
                    return Err(format!(
                        "verified active-batch section lacks a valid body-page citation: {}",
                        section.id
                    )
                    .into());
                }
                if section.research_pdf_page != section.source_pdf_page {
                    return Err(format!(
                        "verified active-batch section citation differs from its reviewed locator: {}",
                        section.id
                    )
                    .into());
                }
                let test_symbol = format!(
                    "en006_{}",
                    section.id.to_ascii_lowercase().replace(['-', '.'], "_")
                );
                if !evidence_tests.contains(&format!("fn {test_symbol}()")) {
                    return Err(format!(
                        "verified active-batch section lacks its unique executable evidence test: {}",
                        section.id
                    )
                    .into());
                }
                if !ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
                    rule.source_section == section.id
                        && rule.direction == RuleDirection::Both
                        && rule.status == RuleStatus::Verified
                }) {
                    return Err(format!(
                        "verified active-batch section lacks a verified bidirectional rule record: {}",
                        section.id
                    )
                    .into());
                }
                let record = overlay_by_id.get(section.id.as_str()).ok_or_else(|| {
                    format!(
                        "verified active-batch section lacks overlay record: {}",
                        section.id
                    )
                })?;
                let cleared = |status: &str| matches!(status, "verified" | "not-applicable");
                if !cleared(&record.structure_to_name) || !cleared(&record.name_to_structure) {
                    return Err(format!(
                        "verified active-batch section is not bidirectionally complete: {}",
                        section.id
                    )
                    .into());
                }
                verified += 1;
            }
            _ => {
                return Err(format!(
                    "invalid active-batch evidence status for {}: {}",
                    section.id, section.evidence_status
                )
                .into());
            }
        }
    }
    println!(
        "active normative batch {batch_id}: {verified}/{required_sections} leaves have section-specific evidence; {} pending; {required_sections}/{required_sections} body-page research locators recorded",
        required_sections - verified
    );
    Ok(())
}

fn validate_normative_batch(
    root: &Path,
    leaf_ids: &HashSet<&str>,
    overlay: &NormativeImplementationOverlay,
    batch_id: &str,
    baseline_unmapped_denominator: usize,
    required_sections: usize,
    test_prefix: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let path = root.join(format!("coverage/batches/{batch_id}.json"));
    let batch: NormativeBatch = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    if batch.schema != "chemsema-nomenclature/normative-batch/1"
        || batch.id != batch_id
        || batch.language != "en"
        || batch.document != "IUPAC Blue Book 2013 V3"
        || batch.baseline_unmapped_denominator != baseline_unmapped_denominator
        || batch.target.is_empty()
        || batch.sections.len() != required_sections
    {
        return Err(format!("invalid normative batch metadata: {batch_id}").into());
    }
    let overlay_by_id: BTreeMap<&str, &NormativeImplementationRecord> = overlay
        .records
        .iter()
        .map(|record| (record.id.as_str(), record))
        .collect();
    let audit_path = root.join(format!("coverage/audits/{batch_id}.json"));
    let audit: NormativeBatchAudit =
        serde_json::from_reader(BufReader::new(File::open(audit_path)?))?;
    if audit.schema != "chemsema-nomenclature/normative-batch-audit/1"
        || audit.batch != batch.id
        || audit.source_pdf != "reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf"
        || audit.reviewed_on.is_empty()
        || audit.review_policy.is_empty()
        || audit.test_prefix != test_prefix
    {
        return Err("invalid active-batch audit metadata".into());
    }
    let evidence_tests = fs::read_to_string(root.join(&audit.test_file))?;
    let mut rust_sources = String::new();
    for path in [
        "crates/chemsema-nomenclature/src/english/general.rs",
        "crates/chemsema-nomenclature/src/english/parent_hydrides.rs",
        "crates/chemsema-nomenclature/src/english/retained_hydrocarbons.rs",
        "crates/chemsema-nomenclature/src/english/heteromonocycles.rs",
        "crates/chemsema-nomenclature/src/english/hantzsch_widman.rs",
        "crates/chemsema-nomenclature/src/english/large_heterocycles.rs",
        "crates/chemsema-nomenclature/src/english/polycycles.rs",
        "crates/chemsema-nomenclature/src/english/advanced.rs",
        "crates/chemsema-nomenclature/src/english/preferred.rs",
    ] {
        rust_sources.push_str(&fs::read_to_string(root.join(path))?);
    }
    let mut audited_sections = HashSet::new();
    let mut audit_group_ids = HashSet::new();
    for group in &audit.groups {
        if group.id.is_empty()
            || !audit_group_ids.insert(group.id.as_str())
            || group.sections.is_empty()
            || group.public_apis.is_empty()
            || group.source_pdf_pages[0] == 0
            || group.source_pdf_pages[0] > group.source_pdf_pages[1]
        {
            return Err(format!("invalid normative audit group: {}", group.id).into());
        }
        for section in &group.sections {
            if !audited_sections.insert(section.as_str()) {
                return Err(format!("duplicate section in normative audit: {section}").into());
            }
        }
        for api in &group.public_apis {
            let symbol = api.rsplit("::").next().unwrap_or(api);
            if symbol.is_empty() || !rust_sources.contains(symbol) {
                return Err(format!("audit API is absent from Rust sources: {api}").into());
            }
        }
    }
    let mut ids = HashSet::new();
    let mut complete = 0usize;
    for (index, section) in batch.sections.iter().enumerate() {
        if section.order != index + 1
            || section.workstream.is_empty()
            || !leaf_ids.contains(section.id.as_str())
            || !ids.insert(section.id.as_str())
        {
            return Err(format!("invalid active batch section: {}", section.id).into());
        }
        if !audited_sections.contains(section.id.as_str()) {
            return Err(
                format!("active batch section lacks audit evidence: {}", section.id).into(),
            );
        }
        let test_symbol = format!(
            "{}{}",
            audit.test_prefix,
            section.id.to_ascii_lowercase().replace(['-', '.'], "_")
        );
        if !evidence_tests.contains(&test_symbol) {
            return Err(format!(
                "active batch section lacks its unique executable evidence test: {} ({test_symbol})",
                section.id
            )
            .into());
        }
        let implementation = overlay_by_id.get(section.id.as_str()).ok_or_else(|| {
            format!(
                "active batch section has no implementation overlay: {}",
                section.id
            )
        })?;
        if !ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
            rule.source_section == section.id
                && rule.direction == RuleDirection::Both
                && rule.status == RuleStatus::Verified
        }) {
            return Err(format!(
                "active batch section lacks a verified bidirectional Rust rule record: {}",
                section.id
            )
            .into());
        }
        let cleared = |status: &str| matches!(status, "verified" | "not-applicable");
        if cleared(&implementation.structure_to_name) && cleared(&implementation.name_to_structure)
        {
            complete += 1;
        }
    }
    if audited_sections.len() != batch.sections.len() {
        return Err("active-batch audit contains sections outside the fixed batch".into());
    }
    println!(
        "normative batch {}: {required_sections}/{} previously-unmapped leaves processed ({:.3}%); {complete}/{required_sections} strictly complete",
        batch.id,
        batch.baseline_unmapped_denominator,
        100.0 * required_sections as f64 / batch.baseline_unmapped_denominator as f64
    );
    Ok(())
}

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("workspace root must exist")
}

fn validate_all_cases() -> Result<(), Box<dyn std::error::Error>> {
    let cases_root = workspace_root().join("cases");
    let mut paths = Vec::new();
    collect_jsonl(&cases_root, &mut paths)?;
    paths.sort();

    let mut ids = HashSet::new();
    let mut count = 0usize;
    for path in paths {
        let file = BufReader::new(File::open(&path)?);
        for (line_index, line) in file.lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let value: Value = serde_json::from_str(&line).map_err(|error| {
                format!(
                    "{}:{}: invalid JSON: {error}",
                    path.display(),
                    line_index + 1
                )
            })?;
            validate_case(&value)
                .map_err(|error| format!("{}:{}: {error}", path.display(), line_index + 1))?;
            let id = value["id"].as_str().expect("validated id").to_owned();
            if !ids.insert(id.clone()) {
                return Err(format!("duplicate case id: {id}").into());
            }
            count += 1;
        }
    }
    validate_case_manifest(&workspace_root())?;
    println!("validated {count} test cases with unique ids");
    Ok(())
}

#[derive(Deserialize)]
struct CaseManifest {
    schema: String,
    corpus: Vec<CaseCorpusRecord>,
    schema_file: Vec<ManifestFileRecord>,
}

#[derive(Deserialize)]
struct CaseCorpusRecord {
    id: String,
    path: String,
    records: u64,
    bytes: u64,
    sha256: String,
}

#[derive(Deserialize)]
struct ManifestFileRecord {
    id: String,
    path: String,
    bytes: u64,
    sha256: String,
}

fn validate_case_manifest(root: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let manifest_path = root.join("cases/manifest.toml");
    let manifest: CaseManifest = toml::from_str(&fs::read_to_string(&manifest_path)?)?;
    if manifest.schema != "chemsema-nomenclature/case-manifest/1" {
        return Err("invalid case manifest schema".into());
    }
    for corpus in manifest.corpus {
        let path = root.join(&corpus.path);
        verify_manifest_file(&corpus.id, &path, corpus.bytes, &corpus.sha256)?;
        let records = BufReader::new(File::open(&path)?)
            .lines()
            .try_fold(0u64, |count, line| {
                line.map(|line| count + u64::from(!line.trim().is_empty()))
            })?;
        if records != corpus.records {
            return Err(format!("{}: case record count mismatch", corpus.id).into());
        }
    }
    for schema in manifest.schema_file {
        verify_manifest_file(
            &schema.id,
            &root.join(schema.path),
            schema.bytes,
            &schema.sha256,
        )?;
    }
    Ok(())
}

fn verify_manifest_file(
    id: &str,
    path: &Path,
    expected_bytes: u64,
    expected_hash: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let metadata = fs::metadata(path)?;
    if metadata.len() != expected_bytes {
        return Err(format!("{id}: byte length mismatch").into());
    }
    let actual_hash = sha256_file(path)?;
    if actual_hash != expected_hash.to_ascii_uppercase() {
        return Err(format!("{id}: SHA-256 mismatch").into());
    }
    Ok(())
}

fn sha256_file(path: &Path) -> Result<String, Box<dyn std::error::Error>> {
    let mut reader = BufReader::new(File::open(path)?);
    let mut hasher = Sha256::new();
    std::io::copy(&mut reader, &mut hasher)?;
    Ok(format!("{:X}", hasher.finalize()))
}

fn collect_jsonl(directory: &Path, output: &mut Vec<PathBuf>) -> std::io::Result<()> {
    for entry in fs::read_dir(directory)? {
        let path = entry?.path();
        if path.is_dir() {
            collect_jsonl(&path, output)?;
        } else if path
            .extension()
            .is_some_and(|extension| extension == "jsonl")
        {
            output.push(path);
        }
    }
    Ok(())
}

fn validate_case(case: &Value) -> Result<(), String> {
    let object = case.as_object().ok_or("case must be an object")?;
    if object.get("schema").and_then(Value::as_str) != Some(CASE_SCHEMA) {
        return Err("invalid or missing case schema".into());
    }
    let id = object
        .get("id")
        .and_then(Value::as_str)
        .ok_or("missing id")?;
    if id.is_empty()
        || !id.bytes().all(|byte| {
            byte.is_ascii_lowercase() || byte.is_ascii_digit() || b"._-".contains(&byte)
        })
    {
        return Err(format!("invalid stable id: {id}"));
    }
    let origin = object
        .get("origin")
        .and_then(Value::as_object)
        .ok_or("missing origin")?;
    let origin_kind = origin
        .get("kind")
        .and_then(Value::as_str)
        .ok_or("missing origin.kind")?;
    let assertions = object
        .get("assertions")
        .and_then(Value::as_array)
        .filter(|items| !items.is_empty())
        .ok_or("assertions must be non-empty")?;
    for assertion in assertions {
        let assertion = assertion.as_object().ok_or("assertion must be an object")?;
        let kind = assertion
            .get("kind")
            .and_then(Value::as_str)
            .ok_or("missing assertion.kind")?;
        if kind == "gold-name" && !matches!(origin_kind, "normative-minimal" | "original-reviewed")
        {
            return Err("gold-name requires normative-minimal or original-reviewed origin".into());
        }
        if kind == "gold-name" {
            for field in ["language", "name", "nameKind", "ruleSet"] {
                if assertion.get(field).and_then(Value::as_str).is_none() {
                    return Err(format!("gold-name missing {field}"));
                }
            }
            if assertion
                .get("citations")
                .and_then(Value::as_array)
                .is_none_or(Vec::is_empty)
            {
                return Err("gold-name requires citations".into());
            }
        }
    }

    let graph = object
        .get("structure")
        .and_then(|value| value.get("graph"))
        .and_then(Value::as_object)
        .ok_or("missing structure.graph")?;
    validate_graph(graph)
}

fn validate_graph(graph: &serde_json::Map<String, Value>) -> Result<(), String> {
    if graph.get("schema").and_then(Value::as_str) != Some(GRAPH_SCHEMA) {
        return Err("invalid graph schema".into());
    }
    let atoms = graph
        .get("atoms")
        .and_then(Value::as_array)
        .ok_or("missing atoms")?;
    if atoms.is_empty() {
        return Err("graph must contain atoms".into());
    }
    let mut atom_ids = HashSet::new();
    for atom in atoms {
        let atom = atom.as_object().ok_or("atom must be an object")?;
        let id = atom
            .get("id")
            .and_then(Value::as_str)
            .ok_or("atom missing id")?;
        if !atom_ids.insert(id) {
            return Err(format!("duplicate atom id: {id}"));
        }
        let atomic_number = atom
            .get("atomicNumber")
            .and_then(Value::as_u64)
            .ok_or("atom missing atomicNumber")?;
        if !(1..=118).contains(&atomic_number) {
            return Err(format!("invalid atomic number: {atomic_number}"));
        }
    }
    let bonds = graph
        .get("bonds")
        .and_then(Value::as_array)
        .ok_or("missing bonds")?;
    let mut bond_ids = HashSet::new();
    let mut endpoint_pairs = HashSet::new();
    let mut bond_degree = BTreeMap::<&str, usize>::new();
    for bond in bonds {
        let bond = bond.as_object().ok_or("bond must be an object")?;
        let id = bond
            .get("id")
            .and_then(Value::as_str)
            .ok_or("bond missing id")?;
        if !bond_ids.insert(id) {
            return Err(format!("duplicate bond id: {id}"));
        }
        let endpoints = bond
            .get("atoms")
            .and_then(Value::as_array)
            .ok_or("bond missing atoms")?;
        if endpoints.len() != 2 {
            return Err(format!("bond {id} must have two endpoints"));
        }
        let left = endpoints[0]
            .as_str()
            .ok_or("bond endpoint must be a string")?;
        let right = endpoints[1]
            .as_str()
            .ok_or("bond endpoint must be a string")?;
        if left == right || !atom_ids.contains(left) || !atom_ids.contains(right) {
            return Err(format!("bond {id} has invalid endpoints"));
        }
        let pair = if left < right {
            (left, right)
        } else {
            (right, left)
        };
        if !endpoint_pairs.insert(pair) {
            return Err(format!("duplicate bond endpoints: {left}-{right}"));
        }
        *bond_degree.entry(left).or_default() += 1;
        *bond_degree.entry(right).or_default() += 1;
    }
    for atom in atoms {
        let atom = atom.as_object().expect("validated atom object");
        let id = atom["id"].as_str().expect("validated atom id");
        if atom["atomicNumber"].as_u64() == Some(6)
            && atom["formalCharge"].as_i64() == Some(0)
            && atom["radical"].as_str() == Some("none")
            && bonds
                .iter()
                .all(|bond| bond["kind"].as_str() == Some("single"))
        {
            let hydrogens = atom["implicitHydrogens"]
                .as_u64()
                .ok_or_else(|| format!("carbon atom {id} missing implicitHydrogens"))?;
            let degree = *bond_degree.get(id).unwrap_or(&0) as u64;
            if degree + hydrogens != 4 {
                return Err(format!(
                    "neutral saturated carbon {id} has valence {}",
                    degree + hydrogens
                ));
            }
        }
    }

    let components = graph
        .get("components")
        .and_then(Value::as_array)
        .ok_or("missing components")?;
    let mut component_atoms = HashSet::new();
    for component in components {
        let atoms = component
            .get("atoms")
            .and_then(Value::as_array)
            .ok_or("component missing atoms")?;
        for atom in atoms {
            let id = atom.as_str().ok_or("component atom id must be a string")?;
            if !atom_ids.contains(id) || !component_atoms.insert(id) {
                return Err(format!("invalid or repeated component atom: {id}"));
            }
        }
    }
    if component_atoms.len() != atom_ids.len() {
        return Err("components must cover every atom exactly once".into());
    }
    Ok(())
}

#[derive(Deserialize)]
struct DatasetManifest {
    schema: String,
    dataset: Vec<DatasetRecord>,
}

#[derive(Deserialize)]
struct DatasetRecord {
    id: String,
    snapshot_status: String,
    cache_path: Option<String>,
    bytes: Option<u64>,
    sha256: Option<String>,
    records: Option<u64>,
    readme_path: Option<String>,
    readme_sha256: Option<String>,
    license_file_path: Option<String>,
    license_file_sha256: Option<String>,
}

fn validate_datasets() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let manifest_path = root.join("datasets/manifest.toml");
    let manifest: DatasetManifest = toml::from_str(&fs::read_to_string(&manifest_path)?)?;
    if manifest.schema != "chemsema-nomenclature/dataset-manifest/1" {
        return Err("invalid dataset manifest schema".into());
    }
    for dataset in manifest.dataset {
        if dataset.snapshot_status != "downloaded-and-verified" {
            println!("{}: {}", dataset.id, dataset.snapshot_status);
            continue;
        }
        let relative = dataset
            .cache_path
            .as_deref()
            .ok_or_else(|| format!("{}: downloaded dataset missing cache_path", dataset.id))?;
        let path = root.join(relative);
        let metadata = fs::metadata(&path)?;
        if dataset.bytes != Some(metadata.len()) {
            return Err(format!("{}: byte length mismatch", dataset.id).into());
        }
        let expected_hash = dataset
            .sha256
            .as_deref()
            .ok_or_else(|| format!("{}: downloaded dataset missing sha256", dataset.id))?;
        let actual_hash = sha256_file(&path)?;
        if actual_hash != expected_hash.to_ascii_uppercase() {
            return Err(format!("{}: SHA-256 mismatch", dataset.id).into());
        }
        let actual_records = if path.extension().is_some_and(|extension| extension == "gz") {
            count_sdf_records_gz(&path)?
        } else {
            0
        };
        if let Some(expected_records) = dataset.records
            && actual_records != expected_records
        {
            return Err(format!("{}: SDF record count mismatch", dataset.id).into());
        }
        verify_optional_dataset_evidence(
            &root,
            &dataset.id,
            "README",
            dataset.readme_path.as_deref(),
            dataset.readme_sha256.as_deref(),
        )?;
        verify_optional_dataset_evidence(
            &root,
            &dataset.id,
            "license file",
            dataset.license_file_path.as_deref(),
            dataset.license_file_sha256.as_deref(),
        )?;
        println!(
            "{}: verified {} bytes, SHA-256 {}, {} SDF records",
            dataset.id,
            metadata.len(),
            actual_hash,
            actual_records
        );
    }
    Ok(())
}

fn verify_optional_dataset_evidence(
    root: &Path,
    dataset_id: &str,
    label: &str,
    relative_path: Option<&str>,
    expected_hash: Option<&str>,
) -> Result<(), Box<dyn std::error::Error>> {
    match (relative_path, expected_hash) {
        (Some(relative_path), Some(expected_hash)) => {
            let actual_hash = sha256_file(&root.join(relative_path))?;
            if actual_hash != expected_hash.to_ascii_uppercase() {
                return Err(format!("{dataset_id}: {label} SHA-256 mismatch").into());
            }
            Ok(())
        }
        (None, None) => Ok(()),
        _ => Err(format!("{dataset_id}: {label} path and hash must appear together").into()),
    }
}

fn count_sdf_records_gz(path: &Path) -> Result<u64, Box<dyn std::error::Error>> {
    let decoder = GzDecoder::new(File::open(path)?);
    let reader = BufReader::new(decoder);
    let mut records = 0u64;
    for line in reader.lines() {
        if line?.trim_end() == "$$$$" {
            records += 1;
        }
    }
    Ok(records)
}

#[derive(Clone)]
struct Tree {
    adjacency: Vec<Vec<usize>>,
}

impl Tree {
    fn from_rooted_encoding(encoding: &str) -> Self {
        fn parse(bytes: &[u8], cursor: &mut usize, adjacency: &mut Vec<Vec<usize>>) -> usize {
            assert_eq!(bytes[*cursor], b'(');
            *cursor += 1;
            let node = adjacency.len();
            adjacency.push(Vec::new());
            while bytes[*cursor] == b'(' {
                let child = parse(bytes, cursor, adjacency);
                adjacency[node].push(child);
                adjacency[child].push(node);
            }
            assert_eq!(bytes[*cursor], b')');
            *cursor += 1;
            node
        }

        let mut cursor = 0;
        let mut adjacency = Vec::new();
        parse(encoding.as_bytes(), &mut cursor, &mut adjacency);
        assert_eq!(cursor, encoding.len());
        Self { adjacency }
    }

    fn rooted_encoding(&self, node: usize, parent: Option<usize>) -> String {
        let mut children: Vec<String> = self.adjacency[node]
            .iter()
            .copied()
            .filter(|neighbor| Some(*neighbor) != parent)
            .map(|neighbor| self.rooted_encoding(neighbor, Some(node)))
            .collect();
        children.sort();
        format!("({})", children.concat())
    }

    fn centers(&self) -> Vec<usize> {
        if self.adjacency.len() <= 2 {
            return (0..self.adjacency.len()).collect();
        }
        let mut degree: Vec<usize> = self.adjacency.iter().map(Vec::len).collect();
        let mut leaves: Vec<usize> = degree
            .iter()
            .enumerate()
            .filter_map(|(node, degree)| (*degree <= 1).then_some(node))
            .collect();
        let mut remaining = self.adjacency.len();
        while remaining > 2 {
            remaining -= leaves.len();
            let mut next = Vec::new();
            for leaf in leaves {
                degree[leaf] = 0;
                for &neighbor in &self.adjacency[leaf] {
                    if degree[neighbor] > 0 {
                        degree[neighbor] -= 1;
                        if degree[neighbor] == 1 {
                            next.push(neighbor);
                        }
                    }
                }
            }
            leaves = next;
        }
        leaves.sort_unstable();
        leaves
    }

    fn canonical_unrooted_encoding(&self) -> String {
        let centers = self.centers();
        if centers.len() == 1 {
            return self.rooted_encoding(centers[0], None);
        }
        let mut halves = [
            self.rooted_encoding(centers[0], Some(centers[1])),
            self.rooted_encoding(centers[1], Some(centers[0])),
        ];
        halves.sort();
        format!("[{}{}]", halves[0], halves[1])
    }

    fn smiles(&self) -> String {
        fn render(tree: &Tree, node: usize, parent: Option<usize>) -> String {
            let mut children: Vec<(String, usize)> = tree.adjacency[node]
                .iter()
                .copied()
                .filter(|neighbor| Some(*neighbor) != parent)
                .map(|neighbor| (tree.rooted_encoding(neighbor, Some(node)), neighbor))
                .collect();
            children.sort_by(|left, right| left.0.cmp(&right.0));
            let mut output = String::from("C");
            for (_, child) in children {
                output.push('(');
                output.push_str(&render(tree, child, Some(node)));
                output.push(')');
            }
            output
        }
        render(self, self.centers()[0], None)
    }
}

fn rooted_node_count(encoding: &str) -> usize {
    encoding.bytes().filter(|byte| *byte == b'(').count()
}

fn rooted_degree(encoding: &str) -> usize {
    let mut depth = 0usize;
    let mut children = 0usize;
    for byte in encoding.bytes().skip(1) {
        match byte {
            b'(' => {
                if depth == 0 {
                    children += 1;
                }
                depth += 1;
            }
            b')' if depth == 0 => break,
            b')' => depth -= 1,
            _ => unreachable!(),
        }
    }
    children
}

fn generate_rooted_trees(max_nodes: usize) -> Vec<BTreeSet<String>> {
    let mut rooted = vec![BTreeSet::new(); max_nodes + 1];
    rooted[1].insert("()".to_owned());
    for nodes in 2..=max_nodes {
        let eligible: Vec<(usize, String)> = (1..nodes)
            .flat_map(|size| rooted[size].iter().cloned())
            .filter(|encoding| rooted_degree(encoding) <= 3)
            .map(|encoding| (rooted_node_count(&encoding), encoding))
            .collect();

        fn choose(
            eligible: &[(usize, String)],
            start: usize,
            remaining: usize,
            selected: &mut Vec<String>,
            output: &mut BTreeSet<String>,
        ) {
            if remaining == 0 {
                output.insert(format!("({})", selected.concat()));
                return;
            }
            if selected.len() == 4 {
                return;
            }
            for index in start..eligible.len() {
                let (size, encoding) = &eligible[index];
                if *size > remaining {
                    continue;
                }
                selected.push(encoding.clone());
                choose(eligible, index, remaining - size, selected, output);
                selected.pop();
            }
        }

        choose(&eligible, 0, nodes - 1, &mut Vec::new(), &mut rooted[nodes]);
    }
    rooted
}

fn generate_alkanes(max_carbons: usize, output: &Path) -> Result<(), Box<dyn std::error::Error>> {
    if !(1..=16).contains(&max_carbons) {
        return Err("max-carbons must be in 1..=16".into());
    }
    let rooted = generate_rooted_trees(max_carbons);
    let mut writer = BufWriter::new(File::create(output)?);
    let mut total = 0usize;
    for (carbons, encodings) in rooted.iter().enumerate().take(max_carbons + 1).skip(1) {
        let mut free = BTreeMap::<String, Tree>::new();
        for encoding in encodings {
            let tree = Tree::from_rooted_encoding(encoding);
            if tree.adjacency.iter().all(|neighbors| neighbors.len() <= 4) {
                free.entry(tree.canonical_unrooted_encoding())
                    .or_insert(tree);
            }
        }
        for (isomer_index, tree) in free.values().enumerate() {
            let case = alkane_case(carbons, isomer_index + 1, tree);
            serde_json::to_writer(&mut writer, &case)?;
            writer.write_all(b"\n")?;
            total += 1;
        }
        println!("C{carbons}: {} constitutional isomers", free.len());
    }
    writer.flush()?;
    println!(
        "wrote {total} generated alkane cases to {}",
        output.display()
    );
    Ok(())
}

fn alkane_case(carbons: usize, isomer_index: usize, tree: &Tree) -> Value {
    let atoms: Vec<Value> = tree
        .adjacency
        .iter()
        .enumerate()
        .map(|(index, neighbors)| {
            json!({
                "id": format!("a{}", index + 1),
                "atomicNumber": 6,
                "isotope": null,
                "formalCharge": 0,
                "radical": "none",
                "implicitHydrogens": 4 - neighbors.len()
            })
        })
        .collect();
    let mut edge_pairs = Vec::new();
    for (left, neighbors) in tree.adjacency.iter().enumerate() {
        for &right in neighbors {
            if left < right {
                edge_pairs.push((left, right));
            }
        }
    }
    edge_pairs.sort_unstable();
    let bonds: Vec<Value> = edge_pairs
        .iter()
        .enumerate()
        .map(|(index, (left, right))| {
            json!({
                "id": format!("b{}", index + 1),
                "atoms": [format!("a{}", left + 1), format!("a{}", right + 1)],
                "kind": "single",
                "dativeDirection": null
            })
        })
        .collect();
    let atom_ids: Vec<String> = (1..=carbons).map(|index| format!("a{index}")).collect();
    json!({
        "schema": CASE_SCHEMA,
        "id": format!("generated.alkane.c{carbons:02}.i{isomer_index:03}"),
        "origin": {
            "kind": "generated",
            "source": "chemsema-casegen alkane topology generator",
            "version": env!("CARGO_PKG_VERSION"),
            "license": "Apache-2.0",
            "note": "Unlabeled carbon tree with maximum degree four; no name oracle is asserted."
        },
        "structure": {
            "graph": {
                "schema": GRAPH_SCHEMA,
                "atoms": atoms,
                "bonds": bonds,
                "stereo": [],
                "components": [{ "id": "c1", "atoms": atom_ids, "count": 1 }],
                "assumptions": []
            },
            "representations": { "smiles": [tree.smiles()] }
        },
        "assertions": [{
            "kind": "invariant-only",
            "description": "Generated alkane topology is a coverage probe and must not depend on representation order.",
            "invariants": ["graph-valid", "atom-order-invariant", "bond-order-invariant", "equivalent-smiles-invariant", "structure-name-structure-roundtrip-when-covered"]
        }],
        "tags": ["en-first", "alkane", "acyclic", "saturated", format!("carbon-count-{carbons}")]
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn committed_case_corpora_are_valid() {
        validate_all_cases().expect("committed case corpora must validate");
    }

    #[test]
    fn frozen_blue_book_coverage_denominator_is_valid() {
        validate_blue_book_coverage().expect("Blue Book coverage catalog must validate");
    }

    #[test]
    fn alkane_counts_through_ten_match_known_constitutional_isomer_counts() {
        let expected = [0, 1, 1, 1, 2, 3, 5, 9, 18, 35, 75];
        let rooted = generate_rooted_trees(10);
        for (carbons, (encodings, expected_count)) in
            rooted.iter().zip(expected).enumerate().skip(1)
        {
            let canonical: BTreeSet<String> = encodings
                .iter()
                .map(|encoding| Tree::from_rooted_encoding(encoding).canonical_unrooted_encoding())
                .collect();
            assert_eq!(canonical.len(), expected_count, "C{carbons}");
        }
    }
}
