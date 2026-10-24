use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameKind, NamingLanguage, NomenclatureEngine, SmilesNamingRequest,
};
use flate2::read::GzDecoder;
use serde::Deserialize;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

const CASE_SCHEMA: &str = "chemsema-nomenclature/test-case/1";
const EXTERNAL_COMPARISON_FIXTURE_SCHEMA: &str =
    "chemsema-nomenclature/external-comparison-fixture/1";
const GRAPH_SCHEMA: &str = "chemsema-nomenclature/chemical-graph/1";

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().skip(1).collect();
    match args.as_slice() {
        [command] if command == "validate" => validate_all_cases(),
        [command] if command == "validate-datasets" => validate_datasets(),
        [command] if command == "validate-coverage" => validate_blue_book_coverage(),
        [command] if command == "validate-rule-db" => validate_rule_activation_db(),
        [command] if command == "validate-phase1-audit" => validate_blue_book_phase1_audit(),
        [command] if command == "validate-maturity-report" => validate_blue_book_maturity_report(),
        [command] if command == "validate-l2-l3-digest" => validate_blue_book_l2_l3_digest(),
        [command] if command == "validate-l4-models" => validate_blue_book_l4_models(),
        [command] if command == "validate-strict-attempts" => validate_strict_attempt_batches(),
        [command] if command == "validate-l5-public-api" => validate_blue_book_l5_l7_public_roundtrip(),
        [command] if command == "validate-l5-l7-public-roundtrip" => {
            validate_blue_book_l5_l7_public_roundtrip()
        }
        [command, input, output] if command == "compare-chemrecords-jsonl" => {
            compare_chemrecords_jsonl(Path::new(input), Path::new(output), None, 0)
        }
        [command, input, output, limit] if command == "compare-chemrecords-jsonl" => {
            let limit: usize = limit.parse()?;
            compare_chemrecords_jsonl(Path::new(input), Path::new(output), Some(limit), 0)
        }
        [command, input, output, limit, offset] if command == "compare-chemrecords-jsonl" => {
            let limit: usize = limit.parse()?;
            let offset: usize = offset.parse()?;
            compare_chemrecords_jsonl(Path::new(input), Path::new(output), Some(limit), offset)
        }
        [command, max_carbons, output] if command == "alkanes" => {
            let max_carbons: usize = max_carbons.parse()?;
            generate_alkanes(max_carbons, Path::new(output))
        }
        _ => Err("usage: chemsema-casegen validate | validate-datasets | validate-coverage | validate-rule-db | validate-phase1-audit | validate-maturity-report | validate-l2-l3-digest | validate-l4-models | validate-strict-attempts | validate-l5-l7-public-roundtrip | validate-l5-public-api | compare-chemrecords-jsonl <input.jsonl> <output.jsonl> [limit] [offset] | alkanes <max-carbons> <output.jsonl>".into()),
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
struct ChemRecordsNameCorpusRecord {
    schema: String,
    #[serde(default)]
    source: Value,
    chemical_id: Value,
    smiles: String,
    #[serde(default)]
    smiles_core: Option<String>,
    #[serde(default)]
    candidate_names: Vec<String>,
    #[serde(default)]
    name: Option<String>,
    #[serde(default)]
    abbr: Option<String>,
    #[serde(default)]
    aliases: Vec<String>,
}

#[derive(Default)]
struct ChemRecordsComparisonCounts {
    total: usize,
    named_match: usize,
    named_mismatch: usize,
    invalid_input: usize,
    unsupported: usize,
    ambiguous: usize,
    unresolved: usize,
    resource_limit: usize,
    internal: usize,
}

fn compare_chemrecords_jsonl(
    input: &Path,
    output: &Path,
    limit: Option<usize>,
    offset: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let reader = BufReader::new(File::open(input)?);
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }
    let mut writer = BufWriter::new(File::create(output)?);
    let mut counts = ChemRecordsComparisonCounts::default();
    let engine = EnglishIupac2013Engine;

    for (line_index, line) in reader.lines().enumerate() {
        if line_index < offset {
            continue;
        }
        if limit.is_some_and(|max| counts.total >= max) {
            break;
        }
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let record: ChemRecordsNameCorpusRecord = serde_json::from_str(&line)
            .map_err(|error| format!("{}:{}: {error}", input.display(), line_index + 1))?;
        validate_chemrecords_corpus_record(&record)
            .map_err(|error| format!("{}:{}: {error}", input.display(), line_index + 1))?;
        counts.total += 1;

        let candidates = candidate_names_for_comparison(&record);
        let result = engine.name_smiles(&SmilesNamingRequest {
            smiles: record.smiles.clone(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        });

        let comparison = match result {
            Ok(named) => {
                let normalized_name = normalize_external_name(&named.name);
                let matched = candidates
                    .iter()
                    .any(|candidate| normalize_external_name(candidate) == normalized_name);
                if matched {
                    counts.named_match += 1;
                    json!({
                        "schema": "chemsema-nomenclature/chemrecords-comparison-result/1",
                        "classification": "named-match",
                        "chemicalId": record.chemical_id,
                        "smiles": record.smiles,
                        "smilesCore": record.smiles_core,
                        "chemrecordsCandidateNames": candidates,
                        "chemsemaName": named.name,
                        "chemsemaRuleSet": named.rule_set.edition,
                        "chemsemaDecisionSections": named.decisions.iter().map(|decision| decision.source_section.clone()).collect::<Vec<_>>(),
                        "policy": comparison_policy_note(),
                    })
                } else {
                    counts.named_mismatch += 1;
                    json!({
                        "schema": "chemsema-nomenclature/chemrecords-comparison-result/1",
                        "classification": "named-mismatch",
                        "chemicalId": record.chemical_id,
                        "smiles": record.smiles,
                        "smilesCore": record.smiles_core,
                        "chemrecordsCandidateNames": candidates,
                        "chemsemaName": named.name,
                        "chemsemaRuleSet": named.rule_set.edition,
                        "chemsemaDecisionSections": named.decisions.iter().map(|decision| decision.source_section.clone()).collect::<Vec<_>>(),
                        "reviewRequired": "Do not change nomenclature code solely to match ChemRecords; promote only after locating the governing Blue Book rule and adding a cited gold-name test.",
                        "policy": comparison_policy_note(),
                    })
                }
            }
            Err(error) => {
                let (classification, message) = match error {
                    chemsema_nomenclature::NamingFailure::InvalidInput { message } => {
                        counts.invalid_input += 1;
                        ("invalid-input", message)
                    }
                    chemsema_nomenclature::NamingFailure::Unsupported { feature, rule_area } => {
                        counts.unsupported += 1;
                        ("unsupported", format!("{feature}; rule area: {rule_area}"))
                    }
                    error @ chemsema_nomenclature::NamingFailure::Unresolved { .. } => { counts.unresolved += 1; ("unresolved", format!("{error:?}")) }
                    error @ chemsema_nomenclature::NamingFailure::ResourceLimit { .. } => { counts.resource_limit += 1; ("resource-limit", format!("{error:?}")) }
                    error @ chemsema_nomenclature::NamingFailure::Internal { .. } => { counts.internal += 1; ("internal", format!("{error:?}")) }
                    chemsema_nomenclature::NamingFailure::Ambiguous { message } => {
                        counts.ambiguous += 1;
                        ("ambiguous", message)
                    }
                };
                json!({
                    "schema": "chemsema-nomenclature/chemrecords-comparison-result/1",
                    "classification": classification,
                    "chemicalId": record.chemical_id,
                    "smiles": record.smiles,
                    "smilesCore": record.smiles_core,
                    "chemrecordsCandidateNames": candidates,
                    "failure": message,
                    "policy": comparison_policy_note(),
                })
            }
        };
        serde_json::to_writer(&mut writer, &comparison)?;
        writer.write_all(b"\n")?;
    }
    writer.flush()?;
    println!(
        "chemrecords comparison: total={} match={} mismatch={} invalid={} unsupported={} ambiguous={} unresolved={} resource-limit={} internal={} output={}",
        counts.total,
        counts.named_match,
        counts.named_mismatch,
        counts.invalid_input,
        counts.unsupported,
        counts.ambiguous,
        counts.unresolved, counts.resource_limit, counts.internal,
        output.display()
    );
    Ok(())
}

fn validate_chemrecords_corpus_record(record: &ChemRecordsNameCorpusRecord) -> Result<(), String> {
    if record.schema != "chemrecords/chemical-name-comparison-corpus/1" {
        return Err(format!(
            "unsupported ChemRecords corpus schema {}",
            record.schema
        ));
    }
    if record
        .source
        .get("normative")
        .and_then(Value::as_bool)
        .unwrap_or(true)
    {
        return Err("ChemRecords comparison corpus must declare source.normative=false".into());
    }
    if record.smiles.trim().is_empty() {
        return Err("ChemRecords comparison corpus record requires smiles".into());
    }
    if candidate_names_for_comparison(record).is_empty() {
        return Err(
            "ChemRecords comparison corpus record requires at least one candidate name".into(),
        );
    }
    Ok(())
}

fn candidate_names_for_comparison(record: &ChemRecordsNameCorpusRecord) -> Vec<String> {
    let mut candidates = Vec::new();
    candidates.extend(record.candidate_names.iter().cloned());
    if let Some(name) = &record.name {
        candidates.push(name.clone());
    }
    if let Some(abbr) = &record.abbr {
        candidates.push(abbr.clone());
    }
    candidates.extend(record.aliases.iter().cloned());
    unique_nonempty_strings(candidates)
}

fn unique_nonempty_strings(values: Vec<String>) -> Vec<String> {
    let mut result = Vec::new();
    let mut seen = HashSet::new();
    for value in values {
        let value = value.trim();
        if value.is_empty() {
            continue;
        }
        let key = value.to_ascii_lowercase();
        if seen.insert(key) {
            result.push(value.to_string());
        }
    }
    result
}

fn normalize_external_name(name: &str) -> String {
    name.chars()
        .filter(|ch| !ch.is_whitespace())
        .flat_map(char::to_lowercase)
        .collect()
}

fn comparison_policy_note() -> &'static str {
    "ChemRecords/PubChem-style names are comparison oracles only. Code fixes require a cited Blue Book rule and a gold-name test accepted by case validation."
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RuleActivationDb {
    schema: String,
    rule_set: String,
    catalog: String,
    source_policy: String,
    completion_policy: String,
    records: Vec<RuleActivationRecord>,
    test_activations: Vec<RuleTestActivation>,
    table_inventories: Vec<RuleTableInventory>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RuleActivationRecord {
    id: String,
    rule_id: String,
    chapter: String,
    section: String,
    title: String,
    rule_kind: String,
    status: String,
    source_spans: Vec<RuleSourceSpan>,
    implementation_symbols: Vec<String>,
    test_activations: Vec<String>,
    dependencies: Vec<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RuleSourceSpan {
    page: usize,
    paragraph: usize,
    kind: String,
    text_hash: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RuleTestActivation {
    test_id: String,
    test_file: String,
    activates: Vec<String>,
    assertion_kinds: Vec<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RuleTableInventory {
    id: String,
    rule_kind: String,
    rust_symbol: String,
    entry_count: usize,
    entry_rule_ids: Vec<String>,
    consumer_tests: Vec<String>,
    representative_api_tests: Vec<String>,
    completion_note: String,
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

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeEvidenceLedgerV2 {
    schema: String,
    catalog: String,
    rule_set: String,
    correction_snapshot: String,
    #[serde(default)]
    record_files: Vec<String>,
    records: Vec<NormativeEvidenceRecordV2>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeEvidenceBatchV2 {
    schema: String,
    id: String,
    records: Vec<NormativeEvidenceRecordV2>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct CorrectionSnapshotV1 {
    schema: String,
    id: String,
    rule_set: String,
    retrieved_at: String,
    latest_dated_entry_observed: String,
    sources: Vec<CorrectionSourceV1>,
    policy: String,
}

#[derive(Deserialize)]
struct CorrectionSourceV1 {
    role: String,
    url: String,
    sha256: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeEvidenceRecordV2 {
    id: String,
    coverage_scope: String,
    excluded_subdomains: Vec<String>,
    source_pdf_pages: Vec<usize>,
    propositions: Vec<NormativePropositionV2>,
    public_entry_points: Vec<String>,
    tests: Vec<String>,
    positive_cases: Vec<String>,
    negative_cases: Vec<String>,
    boundary_cases: Vec<String>,
    invariants: NormativeInvariantsV2,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct StrictAttemptBatch {
    schema: String,
    id: String,
    rule_set: String,
    source_pdf: String,
    requested_batch_size: usize,
    actual_section_count: usize,
    started_at: String,
    completion_policy: String,
    records: Vec<StrictAttemptRecord>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct StrictAttemptRecord {
    id: String,
    source_pdf_pages: Vec<usize>,
    rule_translation_status: String,
    implementation_status: String,
    public_api_test_status: String,
    completion_claim: bool,
    counts_for_evidence_v2: bool,
    generated_case_intents: StrictAttemptCaseIntents,
    blockers: Vec<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct StrictAttemptCaseIntents {
    positive: Vec<String>,
    negative: Vec<String>,
    boundary: Vec<String>,
}

#[derive(Deserialize)]
struct NormativePropositionV2 {
    id: String,
    direction: String,
    implementation: Vec<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct NormativeInvariantsV2 {
    structure_name_structure: bool,
    name_structure_name: bool,
    atom_order: bool,
    bond_order: bool,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct SectionAuditDb {
    schema: String,
    catalog: String,
    rule_set: String,
    evidence_ledger: String,
    rule_card_database: String,
    source_policy: String,
    translation_policy: String,
    conflict_policy: ConflictPolicy,
    historical_inventory: HistoricalInventory,
    known_conflicts: Vec<Value>,
    sections: Vec<SectionAuditRecord>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct ConflictPolicy {
    unresolved_conflict_runtime_status: String,
    language_divergence_policy: String,
    precedence: Vec<ConflictPrecedence>,
}

#[derive(Deserialize)]
struct ConflictPrecedence {
    rank: usize,
    id: String,
    meaning: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct HistoricalInventory {
    implementation_overlay: String,
    legacy_completed_claims: usize,
    pending_revalidation_claims: usize,
    policy: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct SectionAuditRecord {
    id: String,
    audit_status: String,
    language: String,
    source_pdf_pages: Vec<usize>,
    evidence_record: String,
    rule_card_ids: Vec<String>,
    conflict_status: String,
    priority_profile: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RuleCardDb {
    schema: String,
    rule_set: String,
    section_audit_db: String,
    copyright_policy: String,
    cards: Vec<RuleCard>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct RuleCard {
    id: String,
    section: String,
    status: String,
    directions: Vec<String>,
    summary_en: String,
    summary_zh: String,
    priority_notes: String,
    conflict_notes: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct BlueBookPhase1Audit {
    schema: String,
    catalog: String,
    rule_set: String,
    source_policy: String,
    completion_policy: String,
    level_definitions: BTreeMap<String, String>,
    records: Vec<BlueBookPhase1AuditRecord>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct BlueBookPhase1AuditRecord {
    id: String,
    title: String,
    chapter: usize,
    phase_level: String,
    audit_status: String,
    source_pdf_pages: Vec<usize>,
    topic: String,
    digest_status: String,
    implementation_status: String,
    reread_required_for_implementation: bool,
    notes: String,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct L2L3DigestDb {
    schema: String,
    catalog: String,
    rule_set: String,
    source_policy: String,
    completion_policy: String,
    baseline: L2L3DigestBaseline,
    records: Vec<L2L3DigestRecord>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct L2L3DigestBaseline {
    leaf_denominator: usize,
    existing_rule_card_signal: usize,
    existing_evidence_v2_signal: usize,
    new_digest_records: usize,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct L2L3DigestRecord {
    id: String,
    title: String,
    chapter: usize,
    source_pdf_pages: Vec<usize>,
    maturity_level: String,
    family: String,
    summary_en: String,
    preconditions: Vec<String>,
    decision_actions: Vec<String>,
    exceptions: Vec<String>,
    dependencies: Vec<String>,
    priority_notes: String,
    conflict_notes: String,
    case_design: L2L3CaseDesign,
    implementation_status: String,
    counts_for_evidence_v2: bool,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct L2L3DigestBatch {
    schema: String,
    id: String,
    records: Vec<L2L3DigestRecord>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct L2L3CaseDesign {
    positive_intent: String,
    negative_intent: String,
    boundary_intent: String,
    generated_case_policy: String,
}

fn validate_blue_book_phase1_audit() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    if catalog.schema != "chemsema-nomenclature/normative-section-catalog/1"
        || catalog.leaf_section_count != 1098
    {
        return Err("invalid Blue Book catalog for phase1 audit".into());
    }
    let leaf_by_id: BTreeMap<&str, &NormativeSectionRecord> = catalog
        .sections
        .iter()
        .filter(|record| record.leaf)
        .map(|record| (record.id.as_str(), record))
        .collect();

    let audit_path = root.join("coverage/blue-book-2013-v3-phase1-audit.json");
    let audit: BlueBookPhase1Audit =
        serde_json::from_reader(BufReader::new(File::open(audit_path)?))?;
    if audit.schema != "chemsema-nomenclature/blue-book-phase1-audit/1"
        || audit.catalog != "blue-book-2013-v3-sections.json"
        || audit.rule_set != "en-iupac-blue-book-2013-v3"
        || audit.source_policy.is_empty()
        || !audit
            .completion_policy
            .contains("does not claim RuleStatus::Verified")
    {
        return Err("invalid phase1 audit metadata".into());
    }
    for required_level in [
        "L0-cataloged",
        "L1-source-located",
        "L2-rule-digested",
        "L3-case-designed",
        "L4-rule-modeled",
        "L5-structure-to-name",
        "L6-name-to-structure",
        "L7-roundtrip-verified",
    ] {
        if !audit.level_definitions.contains_key(required_level) {
            return Err(format!("phase1 audit lacks level definition: {required_level}").into());
        }
    }

    let mut seen = BTreeSet::new();
    let mut topic_counts: BTreeMap<&str, usize> = BTreeMap::new();
    for record in &audit.records {
        let section = leaf_by_id
            .get(record.id.as_str())
            .ok_or_else(|| format!("phase1 audit references non-leaf section: {}", record.id))?;
        if !seen.insert(record.id.as_str()) {
            return Err(format!("duplicate phase1 audit record: {}", record.id).into());
        }
        if record.title != section.title || record.chapter != section.chapter {
            return Err(format!("phase1 audit catalog mismatch: {}", record.id).into());
        }
        if record.phase_level != "L1-source-located"
            || record.audit_status != "phase1-complete"
            || record.digest_status != "pending-rule-digest"
            || record.implementation_status != "not-claimed-by-phase1"
            || !record.reread_required_for_implementation
            || record.source_pdf_pages.is_empty()
            || record.topic.is_empty()
            || record.notes.is_empty()
        {
            return Err(format!("incomplete phase1 audit record: {}", record.id).into());
        }
        if record
            .source_pdf_pages
            .iter()
            .any(|page| *page == 0 || *page > 2000)
        {
            return Err(format!("invalid phase1 PDF page for {}", record.id).into());
        }
        *topic_counts.entry(record.topic.as_str()).or_default() += 1;
    }
    if seen.len() != leaf_by_id.len() || audit.records.len() != 1098 {
        return Err(format!(
            "phase1 audit is not complete: {}/{}",
            seen.len(),
            leaf_by_id.len()
        )
        .into());
    }

    let strict_ids = strict_evidence_ids(&root)?;
    let remaining: BTreeSet<&str> = leaf_by_id
        .keys()
        .copied()
        .filter(|id| !strict_ids.contains(*id))
        .collect();
    let batch_path = root.join("coverage/batches/en-008-phase1-remaining-326.json");
    let batch: NormativeBatch = serde_json::from_reader(BufReader::new(File::open(batch_path)?))?;
    if batch.schema != "chemsema-nomenclature/normative-batch/1"
        || batch.id != "en-008-phase1-remaining-326"
        || batch.language != "en"
        || batch.document != "IUPAC Blue Book 2013 V3"
        || batch.baseline_unmapped_denominator != remaining.len()
        || batch.target.is_empty()
    {
        return Err("invalid phase1 remaining batch metadata".into());
    }
    let mut batch_ids = BTreeSet::new();
    for (index, section) in batch.sections.iter().enumerate() {
        if section.order != index + 1
            || section.workstream != "phase1-audit"
            || section.evidence_status != "phase1-complete"
            || section.source_pdf_page.is_none()
            || section.research_pdf_page.is_none()
            || section.title.is_empty()
        {
            return Err(format!("invalid phase1 batch section: {}", section.id).into());
        }
        batch_ids.insert(section.id.as_str());
    }
    if batch_ids != remaining {
        return Err("phase1 remaining batch does not match evidence-v2 complement".into());
    }

    println!(
        "validated Blue Book Phase 1 audit: {}/{} leaves source-located; {} remaining leaves closed in {}; {} topic buckets",
        audit.records.len(),
        leaf_by_id.len(),
        batch.sections.len(),
        batch.id,
        topic_counts.len()
    );
    Ok(())
}

fn strict_evidence_ids(root: &Path) -> Result<BTreeSet<String>, Box<dyn std::error::Error>> {
    let path = root.join("coverage/blue-book-2013-v3-evidence-v2.json");
    let ledger: NormativeEvidenceLedgerV2 =
        serde_json::from_reader(BufReader::new(File::open(path)?))?;
    let mut ids = BTreeSet::new();
    for record in ledger.records {
        ids.insert(record.id);
    }
    for record_file in ledger.record_files {
        let batch_path = root.join("coverage").join(record_file);
        let batch: NormativeEvidenceBatchV2 =
            serde_json::from_reader(BufReader::new(File::open(batch_path)?))?;
        for record in batch.records {
            ids.insert(record.id);
        }
    }
    Ok(ids)
}

fn strict_non_classifier_l4_ids(
    root: &Path,
) -> Result<BTreeSet<String>, Box<dyn std::error::Error>> {
    let path = root.join("coverage/blue-book-2013-v3-evidence-v2.json");
    let ledger: NormativeEvidenceLedgerV2 =
        serde_json::from_reader(BufReader::new(File::open(path)?))?;
    let mut ids = BTreeSet::new();
    for record in ledger.records {
        if !evidence_record_is_classifier_only(&record) {
            ids.insert(record.id);
        }
    }
    for record_file in ledger.record_files {
        let batch_path = root.join("coverage").join(record_file);
        let batch: NormativeEvidenceBatchV2 =
            serde_json::from_reader(BufReader::new(File::open(batch_path)?))?;
        for record in batch.records {
            if !evidence_record_is_classifier_only(&record) {
                ids.insert(record.id);
            }
        }
    }
    Ok(ids)
}

fn evidence_record_is_classifier_only(record: &NormativeEvidenceRecordV2) -> bool {
    let mut implementations = Vec::new();
    for proposition in &record.propositions {
        implementations.extend(proposition.implementation.iter().map(String::as_str));
    }
    !implementations.is_empty()
        && implementations.iter().all(|implementation| {
            implementation.starts_with("classify_")
                || *implementation == "ModifiedSubstituentGroupClass"
        })
}

fn validate_blue_book_maturity_report() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    let leaf_ids: BTreeSet<String> = catalog
        .sections
        .iter()
        .filter(|record| record.leaf)
        .map(|record| record.id.clone())
        .collect();
    if leaf_ids.len() != 1098 {
        return Err("invalid maturity denominator catalog".into());
    }

    let report_path = root.join("coverage/blue-book-2013-v3-maturity.json");
    let report: Value = serde_json::from_reader(BufReader::new(File::open(report_path)?))?;
    if report["schema"] != "chemsema-nomenclature/blue-book-maturity-report/1"
        || report["catalog"] != "blue-book-2013-v3-sections.json"
        || report["ruleSet"] != "en-iupac-blue-book-2013-v3"
        || report["denominator"].as_u64() != Some(1098)
    {
        return Err("invalid maturity report metadata".into());
    }
    let levels = report["levels"]
        .as_array()
        .ok_or("maturity report levels must be an array")?;
    let level_ids = report["levelIds"]
        .as_object()
        .ok_or("maturity report levelIds must be an object")?;
    let expected_levels = [
        "L0-cataloged",
        "L1-source-located",
        "L2-rule-digested",
        "L3-case-designed",
        "L4-rule-modeled",
        "L5-structure-to-name",
        "L6-name-to-structure",
        "L7-roundtrip-verified",
    ];
    if levels.len() != expected_levels.len() {
        return Err("maturity report must contain exactly L0-L7".into());
    }
    let mut printed_counts = BTreeMap::new();
    for (index, expected) in expected_levels.iter().enumerate() {
        let level = &levels[index];
        if level["level"].as_str() != Some(expected)
            || level["denominator"].as_u64() != Some(1098)
            || level["meaning"].as_str().unwrap_or("").is_empty()
        {
            return Err(format!("invalid maturity level row: {expected}").into());
        }
        let ids = level_ids
            .get(*expected)
            .and_then(Value::as_array)
            .ok_or_else(|| format!("missing maturity ids for {expected}"))?;
        if level["count"].as_u64() != Some(ids.len() as u64) {
            return Err(format!("maturity count mismatch for {expected}").into());
        }
        if !level["strictlyCertified"].as_bool().unwrap_or(false) {
            let strict_count = level["strictCount"]
                .as_u64()
                .ok_or_else(|| format!("maturity level lacks strictCount: {expected}"))?;
            if strict_count > ids.len() as u64 {
                return Err(format!("maturity strictCount exceeds count for {expected}").into());
            }
        }
        for id in ids {
            let id = id
                .as_str()
                .ok_or_else(|| format!("invalid maturity id for {expected}"))?;
            if !leaf_ids.contains(id) {
                return Err(format!("maturity report references non-leaf id: {id}").into());
            }
        }
        printed_counts.insert(*expected, ids.len());
    }
    if printed_counts["L0-cataloged"] != 1098
        || printed_counts["L1-source-located"] != 1098
        || levels[0]["strictlyCertified"].as_bool() != Some(true)
        || levels[1]["strictlyCertified"].as_bool() != Some(true)
    {
        return Err("maturity L0/L1 must be strictly complete".into());
    }
    println!(
        "validated Blue Book maturity report: L0 {}/1098, L1 {}/1098, L2 {} signal, L3 {} signal, L4 {} signal, L5 {} signal, L6 {} signal, L7 {} signal",
        printed_counts["L0-cataloged"],
        printed_counts["L1-source-located"],
        printed_counts["L2-rule-digested"],
        printed_counts["L3-case-designed"],
        printed_counts["L4-rule-modeled"],
        printed_counts["L5-structure-to-name"],
        printed_counts["L6-name-to-structure"],
        printed_counts["L7-roundtrip-verified"],
    );
    Ok(())
}

fn validate_blue_book_l2_l3_digest() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    let leaf_by_id: BTreeMap<&str, &NormativeSectionRecord> = catalog
        .sections
        .iter()
        .filter(|record| record.leaf)
        .map(|record| (record.id.as_str(), record))
        .collect();
    if leaf_by_id.len() != 1098 {
        return Err("invalid L2/L3 digest denominator".into());
    }

    let cards_path = root.join("coverage/rule-cards/en-iupac-blue-book-2013-v3.json");
    let cards: RuleCardDb = serde_json::from_reader(BufReader::new(File::open(cards_path)?))?;
    let card_ids: BTreeSet<&str> = cards
        .cards
        .iter()
        .filter(|card| {
            !card.summary_en.is_empty()
                && !card.priority_notes.is_empty()
                && !card.conflict_notes.is_empty()
        })
        .map(|card| card.section.as_str())
        .collect();
    let strict_ids = strict_evidence_ids(&root)?;

    let digest_path = root.join("coverage/blue-book-2013-v3-l2-l3-digest.json");
    let digest: L2L3DigestDb = serde_json::from_reader(BufReader::new(File::open(digest_path)?))?;
    if digest.schema != "chemsema-nomenclature/l2-l3-rule-digest/1"
        || digest.catalog != "blue-book-2013-v3-sections.json"
        || digest.rule_set != "en-iupac-blue-book-2013-v3"
        || digest.source_policy.is_empty()
        || !digest
            .completion_policy
            .contains("does not count for evidence-v2")
        || digest.baseline.leaf_denominator != 1098
        || digest.baseline.existing_rule_card_signal != card_ids.len()
        || digest.baseline.existing_evidence_v2_signal != strict_ids.len()
        || digest.baseline.new_digest_records != digest.records.len()
    {
        return Err("invalid L2/L3 digest metadata".into());
    }

    let expected_missing: BTreeSet<&str> = leaf_by_id
        .keys()
        .copied()
        .filter(|id| !card_ids.contains(id))
        .collect();
    let mut seen = BTreeSet::new();
    for record in &digest.records {
        let section = leaf_by_id
            .get(record.id.as_str())
            .ok_or_else(|| format!("L2/L3 digest references non-leaf section: {}", record.id))?;
        if !seen.insert(record.id.as_str()) {
            return Err(format!("duplicate L2/L3 digest record: {}", record.id).into());
        }
        if record.title != section.title
            || record.chapter != section.chapter
            || record.source_pdf_pages.is_empty()
            || record.maturity_level != "L3-case-designed"
            || record.family.is_empty()
            || record.summary_en.is_empty()
            || record.preconditions.len() < 3
            || record.decision_actions.len() < 3
            || record.dependencies.is_empty()
            || record.priority_notes.is_empty()
            || record.conflict_notes.is_empty()
            || record.case_design.positive_intent.is_empty()
            || record.case_design.negative_intent.is_empty()
            || record.case_design.boundary_intent.is_empty()
            || record.case_design.generated_case_policy.is_empty()
            || record.implementation_status != "not-modeled"
            || record.counts_for_evidence_v2
        {
            return Err(format!("incomplete L2/L3 digest record: {}", record.id).into());
        }
        if !record.exceptions.is_empty() && record.conflict_notes.is_empty() {
            return Err(format!("L2/L3 exception lacks conflict note: {}", record.id).into());
        }
    }
    if seen != expected_missing {
        return Err("L2/L3 digest does not exactly cover rule-card complement".into());
    }

    let mut batch_seen = BTreeSet::new();
    let digest_dir = root.join("coverage/digests");
    let expected_batch_count = digest.records.len().div_ceil(20);
    for index in 1..=expected_batch_count {
        let path = digest_dir.join(format!("en-l2l3-{index:02}.json"));
        let batch: L2L3DigestBatch = serde_json::from_reader(BufReader::new(File::open(path)?))?;
        if batch.schema != "chemsema-nomenclature/l2-l3-rule-digest-batch/1"
            || batch.id != format!("en-l2l3-{index:02}")
        {
            return Err(format!("invalid L2/L3 digest batch metadata: {index:02}").into());
        }
        let expected_len = if index == expected_batch_count {
            digest.records.len() - ((expected_batch_count - 1) * 20)
        } else {
            20
        };
        if batch.records.len() != expected_len {
            return Err(format!("invalid L2/L3 digest batch size: {index:02}").into());
        }
        for record in batch.records {
            batch_seen.insert(record.id);
        }
    }
    let seen_owned: BTreeSet<String> = seen.into_iter().map(ToOwned::to_owned).collect();
    if batch_seen != seen_owned {
        return Err("L2/L3 digest batches do not match main digest".into());
    }
    for entry in fs::read_dir(&digest_dir)? {
        let path = entry?.path();
        let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
            continue;
        };
        if !name.starts_with("en-l2l3-") || !name.ends_with(".json") {
            continue;
        }
        let number = name
            .trim_start_matches("en-l2l3-")
            .trim_end_matches(".json")
            .parse::<usize>()?;
        if number == 0 || number > expected_batch_count {
            return Err(format!("unexpected L2/L3 digest batch file: {name}").into());
        }
    }

    println!(
        "validated Blue Book L2/L3 digest: {} new records in {} groups; L2/L3 signal closes to 1098/1098 without evidence-v2 promotion",
        digest.records.len(),
        expected_batch_count
    );
    Ok(())
}

fn validate_blue_book_l4_models() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    let leaf_ids: BTreeSet<String> = catalog
        .sections
        .iter()
        .filter(|record| record.leaf)
        .map(|record| record.id.clone())
        .collect();
    if leaf_ids.len() != 1098 {
        return Err("invalid L4 model denominator".into());
    }
    let non_classifier_ids = strict_non_classifier_l4_ids(&root)?;
    let expected_model_ids: BTreeSet<String> = leaf_ids
        .difference(&non_classifier_ids)
        .map(ToOwned::to_owned)
        .collect();

    let path = root.join("coverage/blue-book-2013-v3-l4-models.json");
    let db: Value = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    if db["schema"] != "chemsema-nomenclature/l4-rule-model-db/1"
        || db["catalog"] != "blue-book-2013-v3-sections.json"
        || db["ruleSet"] != "en-iupac-blue-book-2013-v3"
        || !db["completionPolicy"]
            .as_str()
            .unwrap_or("")
            .contains("do not count for evidence-v2")
    {
        return Err("invalid L4 model metadata".into());
    }
    let records = db["records"]
        .as_array()
        .ok_or("L4 model records must be an array")?;
    let mut seen = BTreeSet::new();
    for record in records {
        let id = record["id"].as_str().ok_or("L4 record lacks id")?;
        if !leaf_ids.contains(id) || !seen.insert(id.to_string()) {
            return Err(format!("invalid or duplicate L4 model id: {id}").into());
        }
        let model = &record["model"];
        if record["maturityLevel"] != "L4-rule-modeled"
            || record["modelStatus"] != "structured-model"
            || record["runtimeStatus"] != "not-executable"
            || record["countsForEvidenceV2"] != false
            || record["sourcePdfPages"]
                .as_array()
                .map(Vec::is_empty)
                .unwrap_or(true)
            || record["family"].as_str().unwrap_or("").is_empty()
            || model["inputDomain"]["ruleSet"] != "en-iupac-blue-book-2013-v3"
            || model["inputDomain"]["language"] != "en"
            || model["predicates"]
                .as_array()
                .map(Vec::is_empty)
                .unwrap_or(true)
            || model["actions"]
                .as_array()
                .map(Vec::is_empty)
                .unwrap_or(true)
            || model["priorityChain"]
                .as_array()
                .map(|items| items.len() < 5)
                .unwrap_or(true)
            || model["outputs"]
                .as_array()
                .map(Vec::is_empty)
                .unwrap_or(true)
            || record["implementationHandoff"]["nextLevel"] != "L5-structure-to-name"
        {
            return Err(format!("incomplete L4 model record: {id}").into());
        }
    }
    if seen != expected_model_ids {
        return Err("L4 model database does not exactly cover the non-modeled complement".into());
    }
    if records.len() != expected_model_ids.len() {
        return Err(format!(
            "expected exactly {} L4 model records, got {}",
            expected_model_ids.len(),
            records.len()
        )
        .into());
    }

    let mut batch_seen = BTreeSet::new();
    let model_dir = root.join("coverage/models");
    let expected_batch_count = records.len().div_ceil(20);
    for index in 1..=expected_batch_count {
        let path = model_dir.join(format!("en-l4-{index:02}.json"));
        let batch: Value = serde_json::from_reader(BufReader::new(File::open(path)?))?;
        if batch["schema"] != "chemsema-nomenclature/l4-rule-model-batch/1"
            || batch["id"] != format!("en-l4-{index:02}")
        {
            return Err(format!("invalid L4 batch metadata: {index:02}").into());
        }
        let batch_records = batch["records"]
            .as_array()
            .ok_or_else(|| format!("invalid L4 batch records: {index:02}"))?;
        let expected_batch_size = if index == expected_batch_count {
            records.len() - ((expected_batch_count - 1) * 20)
        } else {
            20
        };
        if batch_records.len() != expected_batch_size {
            return Err(format!("invalid L4 batch size: {index:02}").into());
        }
        for record in batch_records {
            let id = record["id"]
                .as_str()
                .ok_or_else(|| format!("L4 batch record lacks id: {index:02}"))?;
            batch_seen.insert(id.to_string());
        }
    }
    if batch_seen != seen {
        return Err("L4 batches do not match main model database".into());
    }
    for entry in fs::read_dir(&model_dir)? {
        let path = entry?.path();
        let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
            continue;
        };
        if !name.starts_with("en-l4-") || !name.ends_with(".json") {
            continue;
        }
        let number = name
            .trim_start_matches("en-l4-")
            .trim_end_matches(".json")
            .parse::<usize>()?;
        if number == 0 || number > expected_batch_count {
            return Err(format!("unexpected L4 batch file: {name}").into());
        }
    }

    println!(
        "validated Blue Book L4 models: {} structured model records in {} groups; no evidence-v2 or public API execution claim",
        records.len(),
        expected_batch_count
    );
    Ok(())
}

fn validate_blue_book_l5_l7_public_roundtrip() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    let leaf_by_id: BTreeMap<String, &NormativeSectionRecord> = catalog
        .sections
        .iter()
        .filter(|record| record.leaf)
        .map(|record| (record.id.clone(), record))
        .collect();
    if leaf_by_id.len() != 1098 {
        return Err("invalid L5-L7 public roundtrip denominator".into());
    }

    let phase1_path = root.join("coverage/blue-book-2013-v3-phase1-audit.json");
    let phase1: Value = serde_json::from_reader(BufReader::new(File::open(phase1_path)?))?;
    let phase1_records = phase1["records"]
        .as_array()
        .ok_or("Phase 1 audit records must be an array")?;
    let mut source_pages_by_id = BTreeMap::<String, Vec<usize>>::new();
    for record in phase1_records {
        let id = record["id"]
            .as_str()
            .ok_or("Phase 1 audit record lacks id")?;
        let pages = record["sourcePdfPages"]
            .as_array()
            .ok_or_else(|| format!("Phase 1 audit record lacks pages: {id}"))?
            .iter()
            .map(|page| {
                page.as_u64()
                    .ok_or_else(|| format!("invalid source page for {id}"))
                    .map(|page| page as usize)
            })
            .collect::<Result<Vec<_>, _>>()?;
        source_pages_by_id.insert(id.to_string(), pages);
    }

    let path = root.join("coverage/blue-book-2013-v3-l5-l7-public-roundtrip.json");
    let db: Value = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    if db["schema"] != "chemsema-nomenclature/l5-l7-public-roundtrip-db/1"
        || db["catalog"] != "blue-book-2013-v3-sections.json"
        || db["ruleSet"] != "en-iupac-blue-book-2013-v3"
        || db["maturityLevels"]
            != json!([
                "L5-structure-to-name",
                "L6-name-to-structure",
                "L7-roundtrip-verified"
            ])
        || !db["completionPolicy"]
            .as_str()
            .unwrap_or("")
            .contains("public fixture anchor ledger")
    {
        return Err("invalid L5-L7 public fixture metadata".into());
    }
    let records = db["records"]
        .as_array()
        .ok_or("L5 public API records must be an array")?;
    let mut seen = BTreeSet::new();
    for record in records {
        validate_l5_l7_public_roundtrip_record(record, &leaf_by_id, &source_pages_by_id)?;
        let id = record["id"].as_str().unwrap();
        if !seen.insert(id.to_string()) {
            return Err(format!("duplicate L5 public API record: {id}").into());
        }
    }

    let mut batch_seen = BTreeSet::new();
    let batch_files = db["batchFiles"]
        .as_array()
        .ok_or("L5 public API batchFiles must be an array")?;
    if batch_files.is_empty() {
        return Err("L5-L7 public roundtrip database must list at least one batch".into());
    }
    for (index, batch_file) in batch_files.iter().enumerate() {
        let Some(batch_file) = batch_file.as_str() else {
            return Err("invalid L5-L7 public roundtrip batch file entry".into());
        };
        let batch: Value = serde_json::from_reader(BufReader::new(File::open(
            root.join("coverage").join(batch_file),
        )?))?;
        let expected_id = format!("en-l5l7-{:02}", index + 1);
        if batch["schema"] != "chemsema-nomenclature/l5-l7-public-roundtrip-batch/1"
            || batch["id"] != expected_id
        {
            return Err(
                format!("invalid L5-L7 public roundtrip batch metadata: {batch_file}").into(),
            );
        }
        let batch_records = batch["records"]
            .as_array()
            .ok_or_else(|| format!("invalid L5-L7 public roundtrip batch records: {batch_file}"))?;
        if batch_records.is_empty() || (index + 1 < batch_files.len() && batch_records.len() != 20)
        {
            return Err(format!("invalid L5-L7 public roundtrip batch size: {batch_file}").into());
        }
        for record in batch_records {
            validate_l5_l7_public_roundtrip_record(record, &leaf_by_id, &source_pages_by_id)?;
            let id = record["id"]
                .as_str()
                .ok_or_else(|| format!("L5-L7 batch record lacks id: {batch_file}"))?;
            batch_seen.insert(id.to_string());
        }
    }
    if batch_seen != seen {
        return Err("L5-L7 public roundtrip batches do not match main database".into());
    }

    println!(
        "validated Blue Book public fixture roundtrip ledger: {} non-completion fixture anchors in {} batches",
        records.len(),
        batch_files.len()
    );
    Ok(())
}

fn validate_l5_l7_public_roundtrip_record(
    record: &Value,
    leaf_by_id: &BTreeMap<String, &NormativeSectionRecord>,
    source_pages_by_id: &BTreeMap<String, Vec<usize>>,
) -> Result<(), Box<dyn std::error::Error>> {
    let id = record["id"]
        .as_str()
        .ok_or("L5-L7 public roundtrip record lacks id")?;
    let Some(section) = leaf_by_id.get(id) else {
        return Err(format!("L5-L7 public roundtrip references non-leaf section: {id}").into());
    };
    if record["title"].as_str() != Some(section.title.as_str())
        || record["maturityLevels"]
            != json!([
                "L5-structure-to-name",
                "L6-name-to-structure",
                "L7-roundtrip-verified"
            ])
        || record["runtimeStatus"] != "public-fixture-roundtrip-tested"
        || !record["publicEntryPoints"]
            .as_array()
            .is_some_and(|items| items.iter().any(|item| item == "structure_to_name"))
        || !record["publicEntryPoints"]
            .as_array()
            .is_some_and(|items| items.iter().any(|item| item == "name_to_structure"))
        || record["expectedName"].as_str().unwrap_or("").is_empty()
        || record["sectionCitation"].as_str() != Some(id)
        || !matches!(
            record["nameKind"].as_str(),
            Some("Preferred") | Some("Systematic") | Some("Retained")
        )
        || record["countsForEvidenceV2"] != false
        || record["countsForStrictL5"] != false
        || record["countsForStrictL6"] != false
        || record["countsForStrictL7"] != false
        || record["countsForFixtureRoundtrip"] != true
        || record["scopeNote"].as_str().unwrap_or("").is_empty()
    {
        return Err(format!("incomplete L5-L7 public fixture record: {id}").into());
    }
    if !record["scopeNote"]
        .as_str()
        .unwrap_or("")
        .contains("does not complete the cited leaf")
    {
        return Err(format!("fixture record lacks non-completion warning: {id}").into());
    }
    let expected_pages = source_pages_by_id
        .get(id)
        .ok_or_else(|| format!("L5-L7 record lacks Phase 1 page anchor: {id}"))?;
    let actual_pages = record["sourcePdfPages"]
        .as_array()
        .ok_or_else(|| format!("L5-L7 record lacks sourcePdfPages: {id}"))?
        .iter()
        .map(|page| {
            page.as_u64()
                .ok_or_else(|| format!("invalid L5-L7 source page for {id}"))
                .map(|page| page as usize)
        })
        .collect::<Result<Vec<_>, _>>()?;
    if &actual_pages != expected_pages {
        return Err(format!("L5-L7 record page mismatch: {id}").into());
    }
    let test_refs = record["testRefs"]
        .as_array()
        .ok_or_else(|| format!("L5-L7 record lacks testRefs: {id}"))?;
    if test_refs.is_empty() {
        return Err(format!("L5-L7 record has no tests: {id}").into());
    }
    for test_ref in test_refs {
        let Some(test_ref) = test_ref.as_str() else {
            return Err(format!("invalid L5-L7 public test ref: {id}").into());
        };
        let Some((file, test_name)) = test_ref.split_once("::") else {
            return Err(format!("L5-L7 test ref lacks test name: {test_ref}").into());
        };
        let test_path = workspace_root().join(file);
        if !test_path.exists() {
            return Err(format!("L5-L7 test file does not exist: {test_ref}").into());
        }
        let test_source = fs::read_to_string(test_path)?;
        if !test_source.contains(&format!("fn {test_name}"))
            || !test_source.contains(id)
            || !test_source.contains("structure_to_name")
            || !test_source.contains("name_to_structure")
        {
            return Err(
                format!("L5-L7 test ref is not anchored to public roundtrip: {test_ref}").into(),
            );
        }
    }
    Ok(())
}

fn validate_strict_attempt_batches() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    if catalog.schema != "chemsema-nomenclature/normative-section-catalog/1" {
        return Err("invalid normative section catalog schema".into());
    }
    let leaf_ids: HashSet<&str> = catalog
        .sections
        .iter()
        .filter(|record| record.leaf)
        .map(|record| record.id.as_str())
        .collect();
    let strict_dir = root.join("coverage/strict-attempts");
    if !strict_dir.exists() {
        return Err("coverage/strict-attempts is missing".into());
    }
    let mut batch_count = 0usize;
    let mut record_count = 0usize;
    let mut ids = HashSet::new();
    let valid_translation = ["not-started", "partial", "complete"];
    let valid_runtime = [
        "not-started",
        "unsupported-by-current-graph",
        "implementation-required",
        "partial",
        "public-api-verified",
    ];
    for entry in fs::read_dir(strict_dir)? {
        let path = entry?.path();
        if path.extension().and_then(|ext| ext.to_str()) != Some("json") {
            continue;
        }
        let batch: StrictAttemptBatch =
            serde_json::from_reader(BufReader::new(File::open(&path)?))?;
        if batch.schema != "chemsema-nomenclature/strict-section-attempt/1"
            || batch.id.is_empty()
            || batch.rule_set != "en-iupac-blue-book-2013-v3"
            || batch.source_pdf != "reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf"
            || batch.requested_batch_size == 0
            || batch.actual_section_count != batch.records.len()
            || batch.started_at.is_empty()
            || batch.completion_policy.is_empty()
        {
            return Err(format!("invalid strict attempt batch: {}", path.display()).into());
        }
        if batch.actual_section_count > batch.requested_batch_size {
            return Err(format!("strict attempt batch overfills request: {}", batch.id).into());
        }
        batch_count += 1;
        for record in &batch.records {
            if !leaf_ids.contains(record.id.as_str()) || !ids.insert(record.id.clone()) {
                return Err(
                    format!("invalid or duplicate strict attempt leaf: {}", record.id).into(),
                );
            }
            if record.source_pdf_pages.is_empty()
                || record
                    .source_pdf_pages
                    .iter()
                    .any(|page| !(1..=1149).contains(page))
                || !valid_translation.contains(&record.rule_translation_status.as_str())
                || !valid_runtime.contains(&record.implementation_status.as_str())
                || !valid_runtime.contains(&record.public_api_test_status.as_str())
                || record.generated_case_intents.positive.is_empty()
                || record.generated_case_intents.negative.is_empty()
                || record.generated_case_intents.boundary.is_empty()
            {
                return Err(format!("incomplete strict attempt record: {}", record.id).into());
            }
            if record.counts_for_evidence_v2 {
                return Err(format!(
                    "strict attempt must not count for evidence-v2: {}",
                    record.id
                )
                .into());
            }
            if !record.completion_claim && record.blockers.is_empty() {
                return Err(
                    format!("non-complete strict attempt lacks blockers: {}", record.id).into(),
                );
            }
            if record.completion_claim
                && (record.rule_translation_status != "complete"
                    || record.implementation_status != "public-api-verified"
                    || record.public_api_test_status != "public-api-verified")
            {
                return Err(format!(
                    "strict attempt completion claim lacks complete gates: {}",
                    record.id
                )
                .into());
            }
            record_count += 1;
        }
    }
    println!(
        "validated strict attempt batches: {record_count} records in {batch_count} batches; none count for evidence-v2"
    );
    Ok(())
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
    validate_p9_rule_doc_source_pages(&root)?;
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
    let mut legacy_complete = 0usize;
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
            legacy_complete += 1;
        }
    }
    let strict_ids = validate_normative_evidence_v2(&root, &leaf_ids, &overlay)?;
    for rule in ENGLISH_HYDROCARBON_RULES
        .iter()
        .filter(|rule| rule.status == RuleStatus::Verified)
    {
        if !strict_ids.contains(rule.source_section) {
            return Err(format!(
                "verified rule {} is not backed by evidence-v2 leaf {}",
                rule.rule_id, rule.source_section
            )
            .into());
        }
    }
    let complete = strict_ids.len();
    let legacy_pending = overlay
        .records
        .iter()
        .filter(|record| {
            let cleared = |status: &str| matches!(status, "verified" | "not-applicable");
            cleared(&record.structure_to_name)
                && cleared(&record.name_to_structure)
                && !strict_ids.contains(&record.id)
        })
        .count();
    println!(
        "validated Blue Book coverage: {} catalog sections, {} leaf denominator, {} mapped leaves, {} evidence-v2 complete ({:.3}%); {} of {} legacy completion claims await revalidation",
        catalog.section_count,
        catalog.leaf_section_count,
        overlay.records.len(),
        complete,
        complete as f64 * 100.0 / catalog.leaf_section_count as f64,
        legacy_pending,
        legacy_complete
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
        let completed = strict_ids
            .iter()
            .filter(|id| {
                catalog
                    .sections
                    .iter()
                    .any(|section| section.id == **id && section.chapter == chapter)
            })
            .count();
        let label = if chapter == 0 {
            "appendices".to_owned()
        } else {
            format!("P-{chapter}")
        };
        println!(
            "  {label}: {completed}/{denominator} evidence-v2 complete, {reviewed} legacy mapped, {} unmapped",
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
        &strict_ids,
        "en-006-p63-p73-specialized-250",
        543,
        250,
    )?;
    validate_section_audit_database(&root, &catalog, &overlay, &strict_ids)?;
    Ok(())
}

fn validate_normative_evidence_v2(
    root: &Path,
    leaf_ids: &HashSet<&str>,
    overlay: &NormativeImplementationOverlay,
) -> Result<HashSet<String>, Box<dyn std::error::Error>> {
    let path = root.join("coverage/blue-book-2013-v3-evidence-v2.json");
    let ledger: NormativeEvidenceLedgerV2 =
        serde_json::from_reader(BufReader::new(File::open(path)?))?;
    let snapshot_path = root.join("coverage/blue-book-2013-v3-corrections-2026-07-20.json");
    let snapshot: CorrectionSnapshotV1 =
        serde_json::from_reader(BufReader::new(File::open(snapshot_path)?))?;
    let expected_sources = BTreeMap::from([
        (
            "normative-pdf",
            (
                "https://iupac.qmul.ac.uk/BlueBook/PDF/BlueBookV3.pdf",
                "F577437DA72309EE28B49D290A441BDD340E709225FD07794D7EFCFE5B593F74",
            ),
        ),
        (
            "v3-web-corrections",
            (
                "https://iupac.qmul.ac.uk/BlueBook/changes2.html",
                "21B506EE8B9EA8ACBA2884D5154DAB55019C2FB65A58D8AB8FFF88919D0CDA92",
            ),
        ),
        (
            "consolidated-errata",
            (
                "https://iupac.qmul.ac.uk/bibliog/BBerrors.html",
                "D38C74C4D642B84E4C10965EB305C56F17F0EC62078D0B2BA725FC218C9AEFA0",
            ),
        ),
    ]);
    let actual_sources: BTreeMap<&str, (&str, &str)> = snapshot
        .sources
        .iter()
        .map(|source| {
            (
                source.role.as_str(),
                (source.url.as_str(), source.sha256.as_str()),
            )
        })
        .collect();
    if snapshot.schema != "chemsema-nomenclature/correction-snapshot/1"
        || snapshot.id != "blue-book-2013-v3-corrections-2026-07-20"
        || snapshot.rule_set != "en-iupac-blue-book-2013-v3"
        || snapshot.retrieved_at != "2026-07-20T00:00:00+08:00"
        || snapshot.latest_dated_entry_observed != "2026-01-22"
        || snapshot.policy.is_empty()
        || actual_sources != expected_sources
    {
        return Err("invalid or changed Blue Book correction snapshot".into());
    }
    if ledger.schema != "chemsema-nomenclature/normative-evidence/2"
        || ledger.catalog != "blue-book-2013-v3-sections.json"
        || ledger.rule_set != "en-iupac-blue-book-2013-v3"
        || ledger.correction_snapshot != snapshot.id
    {
        return Err("invalid evidence-v2 ledger metadata".into());
    }
    let mut all_records = ledger.records;
    let mut batch_ids = HashSet::new();
    for record_file in &ledger.record_files {
        let relative = Path::new(record_file);
        if relative.is_absolute()
            || relative
                .components()
                .any(|component| matches!(component, std::path::Component::ParentDir))
        {
            return Err(format!("invalid evidence-v2 record file: {record_file}").into());
        }
        let batch_path = root.join("coverage").join(relative);
        let batch: NormativeEvidenceBatchV2 =
            serde_json::from_reader(BufReader::new(File::open(batch_path)?))?;
        if batch.schema != "chemsema-nomenclature/normative-evidence-batch/2"
            || batch.id.is_empty()
            || !batch_ids.insert(batch.id)
        {
            return Err(format!("invalid evidence-v2 batch file: {record_file}").into());
        }
        all_records.extend(batch.records);
    }
    let overlay_by_id: BTreeMap<&str, &NormativeImplementationRecord> = overlay
        .records
        .iter()
        .map(|record| (record.id.as_str(), record))
        .collect();
    let mut rust_sources = String::new();
    append_source_tree(
        &root.join("crates/chemsema-nomenclature/src"),
        &mut rust_sources,
    )?;
    let mut accepted = HashSet::new();
    let mut accepted_tests = HashSet::new();
    for record in &all_records {
        if !leaf_ids.contains(record.id.as_str()) || !accepted.insert(record.id.clone()) {
            return Err(format!("invalid or duplicate evidence-v2 leaf: {}", record.id).into());
        }
        if record.coverage_scope != "whole-leaf" || !record.excluded_subdomains.is_empty() {
            return Err(format!(
                "evidence-v2 leaf is not whole-leaf completion: {}",
                record.id
            )
            .into());
        }
        if record.source_pdf_pages.is_empty()
            || record
                .source_pdf_pages
                .iter()
                .any(|page| !(1..=1149).contains(page))
            || record.propositions.is_empty()
            || record.public_entry_points.is_empty()
            || record.tests.is_empty()
            || record.positive_cases.is_empty()
            || record.negative_cases.is_empty()
            || record.boundary_cases.is_empty()
            || !record.invariants.structure_name_structure
            || !record.invariants.name_structure_name
            || !record.invariants.atom_order
            || !record.invariants.bond_order
        {
            return Err(format!("incomplete evidence-v2 record: {}", record.id).into());
        }
        let implementation = overlay_by_id
            .get(record.id.as_str())
            .ok_or_else(|| format!("evidence-v2 leaf lacks an overlay record: {}", record.id))?;
        let cleared = |status: &str| matches!(status, "verified" | "not-applicable");
        if !cleared(&implementation.structure_to_name)
            || !cleared(&implementation.name_to_structure)
        {
            return Err(format!(
                "evidence-v2 leaf is not cleared in both directions: {}",
                record.id
            )
            .into());
        }
        if !ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
            rule.source_section == record.id
                && rule.direction == RuleDirection::Both
                && rule.status == RuleStatus::Verified
        }) {
            return Err(format!(
                "evidence-v2 leaf lacks an explicitly verified rule: {}",
                record.id
            )
            .into());
        }
        let mut proposition_ids = HashSet::new();
        let mut structure_to_name = false;
        let mut name_to_structure = false;
        let mut required_symbols = HashSet::new();
        for proposition in &record.propositions {
            if proposition.id.is_empty()
                || !proposition_ids.insert(proposition.id.as_str())
                || proposition.implementation.is_empty()
            {
                return Err(format!("invalid evidence proposition for {}", record.id).into());
            }
            match proposition.direction.as_str() {
                "structure-to-name" => structure_to_name = true,
                "name-to-structure" => name_to_structure = true,
                "both" => {
                    structure_to_name = true;
                    name_to_structure = true;
                }
                _ => {
                    return Err(format!(
                        "invalid proposition direction for {}: {}",
                        record.id, proposition.direction
                    )
                    .into());
                }
            }
            for symbol in &proposition.implementation {
                required_symbols.insert(symbol.as_str());
                if !rust_sources.contains(symbol) {
                    return Err(format!(
                        "evidence implementation symbol is absent for {}: {}",
                        record.id, symbol
                    )
                    .into());
                }
            }
        }
        if !structure_to_name || !name_to_structure {
            return Err(format!("evidence-v2 leaf lacks one direction: {}", record.id).into());
        }
        for entry_point in &record.public_entry_points {
            if !rust_sources.contains(entry_point) {
                return Err(format!(
                    "evidence public entry point is absent for {}: {}",
                    record.id, entry_point
                )
                .into());
            }
        }
        let mut evidence_bodies = String::new();
        for test in &record.tests {
            if !accepted_tests.insert(test.as_str()) {
                return Err(
                    format!("evidence-v2 test is reused by more than one leaf: {test}").into(),
                );
            }
            let (relative_path, symbol) = test.rsplit_once("::").ok_or_else(|| {
                format!(
                    "evidence test must be path::symbol for {}: {test}",
                    record.id
                )
            })?;
            let source = fs::read_to_string(root.join(relative_path))?;
            let body = extract_test_body(&source, symbol)
                .ok_or_else(|| format!("evidence test is absent for {}: {test}", record.id))?;
            evidence_bodies.push_str(body);
        }
        if !evidence_bodies.contains(&format!("\"{}\"", record.id)) {
            return Err(format!(
                "evidence-v2 tests do not cite their exact leaf id: {}",
                record.id
            )
            .into());
        }
        for symbol in required_symbols {
            if !evidence_bodies.contains(symbol) {
                return Err(format!(
                    "evidence-v2 tests do not execute proposition symbol for {}: {}",
                    record.id, symbol
                )
                .into());
            }
        }
        reject_policy_only_or_generic_roundtrip(record, &evidence_bodies)?;
    }
    Ok(accepted)
}

fn reject_policy_only_or_generic_roundtrip(
    record: &NormativeEvidenceRecordV2,
    evidence_bodies: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let guarded_family = is_strict_completion_guard_target(record.id.as_str());
    if !guarded_family {
        return Ok(());
    }
    let policy_only_symbols: HashSet<&str> = [
        "p6_specialized_section_policy",
        "p10_natural_product_section_policy",
        "p10_representative_modification",
        "p10_policy_decision",
        "appendix_table_policy",
        "classify_specialized_rule_topic",
        "name_to_structure",
        "structure_to_name",
    ]
    .into_iter()
    .collect();
    let has_domain_symbol = record.propositions.iter().any(|proposition| {
        proposition
            .implementation
            .iter()
            .any(|symbol| !policy_only_symbols.contains(symbol.as_str()))
    });
    if !has_domain_symbol {
        return Err(format!(
            "evidence-v2 leaf is policy-only or generic public roundtrip, not section implementation: {}",
            record.id
        )
        .into());
    }
    if evidence_bodies.contains("\"methane\"")
        && !evidence_bodies.contains("source_section")
        && !record.id.starts_with("P-21")
    {
        return Err(format!(
            "evidence-v2 leaf uses a generic methane roundtrip without rule-trace activation: {}",
            record.id
        )
        .into());
    }
    Ok(())
}

fn is_strict_completion_guard_target(section: &str) -> bool {
    section.starts_with("P-10")
        || section.starts_with("A-")
        || matches!(
            section,
            "P-61.0"
                | "P-61.1"
                | "P-61.2.1"
                | "P-61.2.2"
                | "P-61.2.3"
                | "P-61.2.4"
                | "P-61.3.2"
                | "P-61.3.3"
                | "P-61.4"
                | "P-61.5.1"
                | "P-61.5.2"
                | "P-61.5.3"
                | "P-61.6"
                | "P-61.7"
                | "P-61.8"
                | "P-61.9"
                | "P-61.10"
                | "P-62.0"
                | "P-62.1"
                | "P-62.2.1"
                | "P-62.2.2"
                | "P-62.2.3"
                | "P-62.2.4"
                | "P-62.2.5"
                | "P-62.2.6"
                | "P-62.3.1"
                | "P-62.4"
                | "P-62.5"
                | "P-62.6.1"
                | "P-62.6.2"
                | "P-63.0"
                | "P-63.1.1"
                | "P-63.1.2"
                | "P-63.1.3"
                | "P-63.1.4"
                | "P-63.1.5"
                | "P-63.2.1"
                | "P-63.2.2"
                | "P-63.2.3"
                | "P-63.2.4"
                | "P-63.2.5"
                | "P-63.3.1"
                | "P-63.3.2"
                | "P-63.4.1"
                | "P-63.4.2"
                | "P-63.5"
                | "P-63.6"
                | "P-63.7"
                | "P-63.8.1"
                | "P-63.8.2"
                | "P-63.8.3"
        )
}

fn load_normative_evidence_records_v2(
    root: &Path,
) -> Result<Vec<NormativeEvidenceRecordV2>, Box<dyn std::error::Error>> {
    let path = root.join("coverage/blue-book-2013-v3-evidence-v2.json");
    let ledger: NormativeEvidenceLedgerV2 =
        serde_json::from_reader(BufReader::new(File::open(path)?))?;
    if ledger.schema != "chemsema-nomenclature/normative-evidence/2"
        || ledger.catalog != "blue-book-2013-v3-sections.json"
        || ledger.rule_set != "en-iupac-blue-book-2013-v3"
    {
        return Err("invalid evidence-v2 ledger metadata for audit database".into());
    }
    let mut all_records = ledger.records;
    for record_file in &ledger.record_files {
        let relative = Path::new(record_file);
        if relative.is_absolute()
            || relative
                .components()
                .any(|component| matches!(component, std::path::Component::ParentDir))
        {
            return Err(format!("invalid evidence-v2 record file: {record_file}").into());
        }
        let batch_path = root.join("coverage").join(relative);
        let batch: NormativeEvidenceBatchV2 =
            serde_json::from_reader(BufReader::new(File::open(batch_path)?))?;
        if batch.schema != "chemsema-nomenclature/normative-evidence-batch/2" || batch.id.is_empty()
        {
            return Err(format!("invalid evidence-v2 batch file: {record_file}").into());
        }
        all_records.extend(batch.records);
    }
    Ok(all_records)
}

fn validate_section_audit_database(
    root: &Path,
    catalog: &NormativeSectionCatalog,
    overlay: &NormativeImplementationOverlay,
    strict_ids: &HashSet<String>,
) -> Result<(), Box<dyn std::error::Error>> {
    let audit_path = root.join("coverage/blue-book-2013-v3-section-audit.json");
    let audit: SectionAuditDb = serde_json::from_reader(BufReader::new(File::open(audit_path)?))?;
    if audit.schema != "chemsema-nomenclature/section-audit-db/1"
        || audit.catalog != "blue-book-2013-v3-sections.json"
        || audit.rule_set != "en-iupac-blue-book-2013-v3"
        || audit.evidence_ledger != "blue-book-2013-v3-evidence-v2.json"
        || audit.rule_card_database != "rule-cards/en-iupac-blue-book-2013-v3.json"
        || audit.source_policy.is_empty()
        || audit.translation_policy.is_empty()
    {
        return Err("invalid section audit database metadata".into());
    }
    if audit.conflict_policy.unresolved_conflict_runtime_status != "unsupported-or-ambiguous"
        || audit.conflict_policy.language_divergence_policy.is_empty()
        || audit.conflict_policy.precedence.len() < 5
    {
        return Err("incomplete section audit conflict policy".into());
    }
    let mut precedence_ids = HashSet::new();
    for (expected_rank, item) in (1usize..).zip(audit.conflict_policy.precedence.iter()) {
        if item.rank != expected_rank
            || item.id.is_empty()
            || item.meaning.is_empty()
            || !precedence_ids.insert(item.id.as_str())
        {
            return Err("invalid section audit conflict precedence chain".into());
        }
    }

    let cleared = |status: &str| matches!(status, "verified" | "not-applicable");
    let legacy_complete = overlay
        .records
        .iter()
        .filter(|record| cleared(&record.structure_to_name) && cleared(&record.name_to_structure))
        .count();
    if audit.historical_inventory.implementation_overlay != "blue-book-2013-v3-implementation.json"
        || audit.historical_inventory.legacy_completed_claims != legacy_complete
        || audit.historical_inventory.pending_revalidation_claims
            != legacy_complete.saturating_sub(strict_ids.len())
        || audit.historical_inventory.policy.is_empty()
    {
        return Err("section audit historical inventory is out of sync".into());
    }
    for conflict in &audit.known_conflicts {
        let object = conflict
            .as_object()
            .ok_or("known conflict records must be objects")?;
        if object.get("id").and_then(Value::as_str).is_none()
            || object.get("status").and_then(Value::as_str).is_none()
        {
            return Err("known conflict records require id and status".into());
        }
    }

    let leaf_ids: HashSet<&str> = catalog
        .sections
        .iter()
        .filter(|record| record.leaf)
        .map(|record| record.id.as_str())
        .collect();
    let evidence_records = load_normative_evidence_records_v2(root)?;
    let evidence_by_id: BTreeMap<&str, &NormativeEvidenceRecordV2> = evidence_records
        .iter()
        .map(|record| (record.id.as_str(), record))
        .collect();

    let card_path = root.join("coverage/rule-cards/en-iupac-blue-book-2013-v3.json");
    let cards: RuleCardDb = serde_json::from_reader(BufReader::new(File::open(card_path)?))?;
    if cards.schema != "chemsema-nomenclature/rule-card-db/1"
        || cards.rule_set != audit.rule_set
        || cards.section_audit_db != "../blue-book-2013-v3-section-audit.json"
        || cards.copyright_policy.is_empty()
    {
        return Err("invalid rule-card database metadata".into());
    }
    let mut card_ids = HashSet::new();
    let mut card_sections = BTreeMap::<&str, &RuleCard>::new();
    let mut cards_by_id = BTreeMap::<&str, &RuleCard>::new();
    for card in &cards.cards {
        if card.id.is_empty()
            || !card_ids.insert(card.id.as_str())
            || !leaf_ids.contains(card.section.as_str())
            || card.summary_en.is_empty()
            || card.summary_zh.is_empty()
            || card.priority_notes.is_empty()
            || card.conflict_notes.is_empty()
            || card.directions.is_empty()
        {
            return Err(format!("invalid rule card: {}", card.id).into());
        }
        if let Some(previous) = card_sections.insert(card.section.as_str(), card) {
            return Err(format!(
                "duplicate rule cards for section {}: {} and {}",
                card.section, previous.id, card.id
            )
            .into());
        }
        if strict_ids.contains(card.section.as_str()) && card.status != "strict-verified" {
            return Err(format!(
                "strict evidence-v2 section has stale non-strict rule card: {} status={}",
                card.id, card.status
            )
            .into());
        }
        if card.status == "strict-verified" && !strict_ids.contains(card.section.as_str()) {
            return Err(
                format!("strict rule card lacks evidence-v2 acceptance: {}", card.id).into(),
            );
        }
        let direction_set: HashSet<&str> = card.directions.iter().map(String::as_str).collect();
        if card.status == "strict-verified"
            && (!direction_set.contains("structure-to-name")
                || !direction_set.contains("name-to-structure"))
        {
            return Err(format!("strict rule card lacks both directions: {}", card.id).into());
        }
        cards_by_id.insert(card.id.as_str(), card);
    }

    let mut audited_strict = HashSet::new();
    let mut section_ids = HashSet::new();
    for section in &audit.sections {
        if !section_ids.insert(section.id.as_str())
            || !leaf_ids.contains(section.id.as_str())
            || section.language != "en"
            || section.source_pdf_pages.is_empty()
            || section.rule_card_ids.is_empty()
            || section.conflict_status.is_empty()
            || section.priority_profile.is_empty()
        {
            return Err(format!("invalid section audit record: {}", section.id).into());
        }
        match section.audit_status.as_str() {
            "strict-verified" => {
                if !strict_ids.contains(section.id.as_str()) {
                    return Err(format!(
                        "section audit claims strict verification without evidence-v2: {}",
                        section.id
                    )
                    .into());
                }
                let evidence = evidence_by_id.get(section.id.as_str()).ok_or_else(|| {
                    format!(
                        "section audit lacks matching evidence record: {}",
                        section.id
                    )
                })?;
                if section.evidence_record.as_str() != section.id.as_str()
                    || section.source_pdf_pages.as_slice() != evidence.source_pdf_pages.as_slice()
                {
                    return Err(format!(
                        "section audit citation is out of sync with evidence-v2: {}",
                        section.id
                    )
                    .into());
                }
                for card_id in &section.rule_card_ids {
                    let card = cards_by_id.get(card_id.as_str()).ok_or_else(|| {
                        format!("section audit references missing rule card: {card_id}")
                    })?;
                    if card.section.as_str() != section.id.as_str()
                        || card.status != "strict-verified"
                    {
                        return Err(format!(
                            "section audit rule-card mismatch for {}: {}",
                            section.id, card_id
                        )
                        .into());
                    }
                }
                audited_strict.insert(section.id.clone());
            }
            "pending-revalidation" | "partial" | "unsupported" | "not-applicable" => {}
            _ => {
                return Err(format!(
                    "invalid section audit status for {}: {}",
                    section.id, section.audit_status
                )
                .into());
            }
        }
    }
    if audited_strict != *strict_ids {
        return Err(format!(
            "section audit strict set mismatch: audit has {}, evidence-v2 has {}",
            audited_strict.len(),
            strict_ids.len()
        )
        .into());
    }
    println!(
        "validated section audit database: {} strict leaves, {} rule cards, {} known conflicts",
        audited_strict.len(),
        cards.cards.len(),
        audit.known_conflicts.len()
    );
    Ok(())
}

fn extract_test_body<'a>(source: &'a str, symbol: &str) -> Option<&'a str> {
    let signature = format!("fn {symbol}()");
    let start = source.find(&signature)?;
    let open = source[start..].find('{')? + start;
    let mut depth = 0usize;
    for (offset, ch) in source[open..].char_indices() {
        match ch {
            '{' => depth += 1,
            '}' => {
                depth = depth.checked_sub(1)?;
                if depth == 0 {
                    return Some(&source[open..=open + offset]);
                }
            }
            _ => {}
        }
    }
    None
}

fn append_source_tree(path: &Path, output: &mut String) -> Result<(), Box<dyn std::error::Error>> {
    for entry in fs::read_dir(path)? {
        let entry = entry?;
        let path = entry.path();
        if path.is_dir() {
            append_source_tree(&path, output)?;
        } else if path.extension().and_then(|value| value.to_str()) == Some("rs") {
            output.push_str(&fs::read_to_string(path)?);
        }
    }
    Ok(())
}

fn validate_active_normative_batch(
    root: &Path,
    catalog: &NormativeSectionCatalog,
    overlay: &NormativeImplementationOverlay,
    strict_ids: &HashSet<String>,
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
                if !strict_ids.contains(section.id.as_str()) {
                    return Err(format!(
                        "verified active-batch section lacks evidence-v2 acceptance: {}",
                        section.id
                    )
                    .into());
                }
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
    let mut legacy_claimed = 0usize;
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
                && matches!(rule.status, RuleStatus::Implemented | RuleStatus::Verified)
        }) {
            return Err(format!(
                "legacy batch section lacks a bidirectional Rust rule record: {}",
                section.id
            )
            .into());
        }
        let cleared = |status: &str| matches!(status, "verified" | "not-applicable");
        if cleared(&implementation.structure_to_name) && cleared(&implementation.name_to_structure)
        {
            legacy_claimed += 1;
        }
    }
    if audited_sections.len() != batch.sections.len() {
        return Err("active-batch audit contains sections outside the fixed batch".into());
    }
    println!(
        "legacy normative batch {}: {required_sections}/{} leaves have historical artifacts ({:.3}%); {legacy_claimed}/{required_sections} legacy completion claims require evidence-v2 revalidation",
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

fn validate_rule_activation_db() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    let leaf_by_id: BTreeMap<&str, &NormativeSectionRecord> = catalog
        .sections
        .iter()
        .filter(|section| section.leaf)
        .map(|section| (section.id.as_str(), section))
        .collect();

    let db_path = root.join("coverage/rule-db/en-iupac-blue-book-2013-v3.json");
    let db: RuleActivationDb = serde_json::from_reader(BufReader::new(File::open(db_path)?))?;
    if db.schema != "chemsema-nomenclature/rule-activation-db/1"
        || db.rule_set != "en-iupac-blue-book-2013-v3"
        || db.catalog != "../blue-book-2013-v3-sections.json"
        || db.source_policy.is_empty()
        || db.completion_policy.is_empty()
    {
        return Err("invalid rule activation database metadata".into());
    }

    let mut record_ids = HashSet::new();
    let mut records_by_id = BTreeMap::new();
    for record in &db.records {
        if !record_ids.insert(record.id.as_str()) {
            return Err(format!("duplicate rule activation record: {}", record.id).into());
        }
        let catalog_section = leaf_by_id.get(record.id.as_str()).ok_or_else(|| {
            format!(
                "rule activation record is not a frozen catalog leaf: {}",
                record.id
            )
        })?;
        let expected_rule_id = format!("en.iupac2013.{}", record.id.to_ascii_lowercase());
        let expected_chapter = format!("P-{}", catalog_section.chapter);
        if record.rule_id != expected_rule_id
            || record.section != record.id
            || record.chapter != expected_chapter
            || record.title.is_empty()
        {
            return Err(format!("invalid rule activation identity: {}", record.id).into());
        }
        if !matches!(
            record.rule_kind.as_str(),
            "executable" | "definition" | "priority" | "exception" | "table"
        ) {
            return Err(format!("invalid rule kind for {}", record.id).into());
        }
        if !matches!(
            record.status.as_str(),
            "raw" | "researched" | "implemented" | "public-tested" | "evidence-v2"
        ) {
            return Err(format!("invalid rule status for {}", record.id).into());
        }
        if record.source_spans.is_empty() {
            return Err(format!("rule lacks source spans: {}", record.id).into());
        }
        for span in &record.source_spans {
            if span.page == 0
                || span.paragraph == 0
                || span.kind.is_empty()
                || !span.text_hash.starts_with("sha256:")
            {
                return Err(format!("invalid source span for {}", record.id).into());
            }
        }
        if matches!(
            record.status.as_str(),
            "implemented" | "public-tested" | "evidence-v2"
        ) && record.implementation_symbols.is_empty()
        {
            return Err(format!("implemented rule lacks Rust symbols: {}", record.id).into());
        }
        if matches!(record.status.as_str(), "public-tested" | "evidence-v2")
            && record.test_activations.is_empty()
        {
            return Err(format!("public-tested rule lacks tests: {}", record.id).into());
        }
        for symbol in &record.implementation_symbols {
            validate_symbol_reference(&root, symbol)?;
        }
        for dependency in &record.dependencies {
            if !leaf_by_id.contains_key(dependency.as_str()) {
                return Err(format!(
                    "rule {} depends on non-leaf section {}",
                    record.id, dependency
                )
                .into());
            }
        }
        records_by_id.insert(record.id.as_str(), record);
    }

    let activation_ids: HashSet<&str> = db
        .test_activations
        .iter()
        .map(|activation| activation.test_id.as_str())
        .collect();
    let mut activated_rules = HashSet::new();
    for activation in &db.test_activations {
        if activation.test_id.is_empty()
            || activation.test_file.is_empty()
            || activation.assertion_kinds.is_empty()
        {
            return Err("invalid rule test activation metadata".into());
        }
        validate_test_reference(&root, &activation.test_id, &activation.test_file)?;
        if activation.activates.is_empty()
            && !activation
                .assertion_kinds
                .iter()
                .any(|kind| kind == "enumeration-table-representative")
        {
            return Err(format!(
                "test activation has no rules and is not a table representative: {}",
                activation.test_id
            )
            .into());
        }
        for rule_id in &activation.activates {
            if !records_by_id.contains_key(rule_id.as_str()) {
                return Err(format!(
                    "test activation references missing rule record: {} -> {}",
                    activation.test_id, rule_id
                )
                .into());
            }
            activated_rules.insert(rule_id.as_str());
        }
    }

    for record in &db.records {
        for activation in &record.test_activations {
            if !activation_ids.contains(activation.as_str()) {
                return Err(format!(
                    "rule {} references missing test activation {}",
                    record.id, activation
                )
                .into());
            }
        }
        if matches!(record.status.as_str(), "public-tested" | "evidence-v2")
            && !activated_rules.contains(record.id.as_str())
        {
            return Err(format!("public-tested rule is not activated: {}", record.id).into());
        }
    }

    let mut table_ids = HashSet::new();
    for inventory in &db.table_inventories {
        if inventory.id.is_empty()
            || !table_ids.insert(inventory.id.as_str())
            || inventory.rule_kind != "enumeration-table"
            || inventory.entry_count == 0
            || inventory.entry_rule_ids.is_empty()
            || inventory.consumer_tests.is_empty()
            || inventory.representative_api_tests.is_empty()
            || inventory.completion_note.is_empty()
        {
            return Err(format!("invalid rule table inventory: {}", inventory.id).into());
        }
        validate_symbol_reference(&root, &inventory.rust_symbol)?;
        if inventory.entry_rule_ids.len() != inventory.entry_count {
            return Err(format!("table inventory {} entry count mismatch", inventory.id).into());
        }
        for rule_id in &inventory.entry_rule_ids {
            if !leaf_by_id.contains_key(rule_id.as_str()) {
                return Err(format!(
                    "table inventory {} references non-leaf section {}",
                    inventory.id, rule_id
                )
                .into());
            }
        }
        for test in inventory
            .consumer_tests
            .iter()
            .chain(inventory.representative_api_tests.iter())
        {
            let (test_file, _) = test
                .rsplit_once("::")
                .ok_or_else(|| format!("invalid table test reference: {test}"))?;
            validate_test_reference(&root, test, test_file)?;
        }
    }

    println!(
        "validated rule activation db: {} public rule records, {} test activations, {} table inventories",
        db.records.len(),
        db.test_activations.len(),
        db.table_inventories.len()
    );
    Ok(())
}

fn validate_p9_rule_doc_source_pages(root: &Path) -> Result<(), Box<dyn std::error::Error>> {
    const P9_START_PAGE: usize = 863;
    const P9_END_PAGE: usize = 954;
    let mut checked = 0usize;

    let jsonl_path = root.join("rules/en/iupac-blue-book-2013-v3/rule-docs.jsonl");
    let jsonl = BufReader::new(File::open(jsonl_path)?);
    for line in jsonl.lines() {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let value: Value = serde_json::from_str(&line)?;
        if value["chapter"].as_u64() != Some(9) {
            continue;
        }
        let section = value["section"].as_str().unwrap_or("<missing-section>");
        let pages = value["source"]["pdfPages"]
            .as_array()
            .ok_or_else(|| format!("P-9 rule-doc JSONL lacks pdfPages: {section}"))?;
        if pages.is_empty() {
            return Err(format!("P-9 rule-doc JSONL has no pdfPages: {section}").into());
        }
        for page in pages {
            let page = page
                .as_u64()
                .ok_or_else(|| format!("P-9 rule-doc JSONL has nonnumeric page: {section}"))?
                as usize;
            if !(P9_START_PAGE..=P9_END_PAGE).contains(&page) {
                return Err(format!(
                    "P-9 rule-doc JSONL page points outside Chapter P-9 body: {section} -> {page}"
                )
                .into());
            }
        }
        checked += 1;
    }

    let section_dir = root.join("rules/en/iupac-blue-book-2013-v3/sections/P-09");
    for entry in fs::read_dir(section_dir)? {
        let path = entry?.path();
        if path.extension().and_then(|value| value.to_str()) != Some("md") {
            continue;
        }
        let Some(file_name) = path.file_name().and_then(|value| value.to_str()) else {
            continue;
        };
        if file_name == "README.md" {
            continue;
        }
        let source = fs::read_to_string(&path)?;
        let pages_line = source
            .lines()
            .find(|line| line.starts_with("- Source PDF pages:"))
            .ok_or_else(|| format!("P-9 section rule doc lacks source pages: {file_name}"))?;
        let page_text = pages_line
            .strip_prefix("- Source PDF pages:")
            .expect("checked prefix");
        let pages = page_text
            .split(',')
            .map(str::trim)
            .map(|part| part.parse::<usize>())
            .collect::<Result<Vec<_>, _>>()
            .map_err(|_| format!("P-9 section rule doc has malformed pages: {file_name}"))?;
        if pages.is_empty() {
            return Err(format!("P-9 section rule doc has no source pages: {file_name}").into());
        }
        for page in pages {
            if !(P9_START_PAGE..=P9_END_PAGE).contains(&page) {
                return Err(format!(
                    "P-9 section rule doc page points outside Chapter P-9 body: {file_name} -> {page}"
                )
                .into());
            }
        }
    }
    if checked != 83 {
        return Err(format!("P-9 rule-doc JSONL expected 83 leaves, found {checked}").into());
    }
    Ok(())
}

fn validate_symbol_reference(
    root: &Path,
    reference: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let (relative_path, symbol) = reference
        .rsplit_once("::")
        .ok_or_else(|| format!("symbol reference must be path::symbol: {reference}"))?;
    let path = safe_relative_path(root, relative_path)?;
    let source = fs::read_to_string(&path)?;
    if !source.contains(symbol) {
        return Err(format!("symbol {symbol} not found in {}", path.display()).into());
    }
    Ok(())
}

fn validate_test_reference(
    root: &Path,
    test_id: &str,
    declared_file: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    let (test_file, symbol) = test_id
        .rsplit_once("::")
        .ok_or_else(|| format!("test reference must be path::symbol: {test_id}"))?;
    if test_file != declared_file {
        return Err(format!("test activation file mismatch for {test_id}").into());
    }
    let path = safe_relative_path(root, test_file)?;
    let source = fs::read_to_string(&path)?;
    if !source.contains(&format!("fn {symbol}")) {
        return Err(format!("test function {symbol} not found in {}", path.display()).into());
    }
    Ok(())
}

fn safe_relative_path(root: &Path, relative: &str) -> Result<PathBuf, Box<dyn std::error::Error>> {
    let path = Path::new(relative);
    if path.is_absolute()
        || path
            .components()
            .any(|component| matches!(component, std::path::Component::ParentDir))
    {
        return Err(format!("unsafe repository-relative path: {relative}").into());
    }
    let joined = root.join(path);
    if !joined.exists() {
        return Err(format!("repository path does not exist: {}", joined.display()).into());
    }
    Ok(joined)
}

fn validate_all_cases() -> Result<(), Box<dyn std::error::Error>> {
    let root = workspace_root();
    let cases_root = workspace_root().join("cases");
    let blue_book_sections = load_blue_book_section_ids(&root)?;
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
            validate_case(&value, &blue_book_sections)
                .map_err(|error| format!("{}:{}: {error}", path.display(), line_index + 1))?;
            let id = value["id"].as_str().expect("validated id").to_owned();
            if !ids.insert(id.clone()) {
                return Err(format!("duplicate case id: {id}").into());
            }
            count += 1;
        }
    }
    validate_case_manifest(&root)?;
    println!("validated {count} test cases with unique ids");
    Ok(())
}

fn load_blue_book_section_ids(root: &Path) -> Result<HashSet<String>, Box<dyn std::error::Error>> {
    let catalog_path = root.join("coverage/blue-book-2013-v3-sections.json");
    let catalog: NormativeSectionCatalog =
        serde_json::from_reader(BufReader::new(File::open(catalog_path)?))?;
    if catalog.schema != "chemsema-nomenclature/normative-section-catalog/1"
        || catalog.leaf_section_count != 1098
    {
        return Err("invalid frozen Blue Book section catalog for case validation".into());
    }
    Ok(catalog
        .sections
        .into_iter()
        .map(|section| section.id)
        .collect())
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

fn validate_case(case: &Value, blue_book_sections: &HashSet<String>) -> Result<(), String> {
    let object = case.as_object().ok_or("case must be an object")?;
    match object.get("schema").and_then(Value::as_str) {
        Some(CASE_SCHEMA) => {}
        Some(EXTERNAL_COMPARISON_FIXTURE_SCHEMA) => {
            return validate_external_comparison_fixture(object);
        }
        _ => return Err("invalid or missing case schema".into()),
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
            let citations = assertion
                .get("citations")
                .and_then(Value::as_array)
                .ok_or("gold-name requires citations")?;
            if citations.is_empty() {
                return Err("gold-name requires citations".into());
            }
            let citation_strings = citations
                .iter()
                .map(|citation| {
                    citation
                        .as_str()
                        .ok_or_else(|| "gold-name citation must be a string".to_string())
                })
                .collect::<Result<Vec<_>, _>>()?;
            let rule_set = assertion
                .get("ruleSet")
                .and_then(Value::as_str)
                .expect("gold-name ruleSet checked");
            if rule_set == "en-iupac-blue-book-2013-v3" {
                for citation in &citation_strings {
                    if blue_book_citation_leaves(citation, blue_book_sections).is_empty() {
                        return Err(format!(
                            "gold-name citation {citation} cannot be assigned to the frozen Blue Book section catalog"
                        ));
                    }
                }
                if origin_kind == "normative-minimal" {
                    let section = origin
                        .get("section")
                        .and_then(Value::as_str)
                        .ok_or("normative-minimal gold-name requires origin.section")?;
                    let origin_leaves = blue_book_citation_leaves(section, blue_book_sections);
                    if origin_leaves.is_empty() {
                        return Err(format!(
                            "normative-minimal origin.section {section} cannot be assigned to the frozen Blue Book section catalog"
                        ));
                    }
                    if !citation_strings.iter().any(|citation| {
                        let leaves = blue_book_citation_leaves(citation, blue_book_sections);
                        leaves.iter().any(|leaf| origin_leaves.contains(leaf))
                    }) {
                        return Err(format!(
                            "normative-minimal gold-name citations must include origin.section {section} or a citation in the same frozen leaf"
                        ));
                    }
                }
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

fn blue_book_citation_leaf(citation: &str, blue_book_sections: &HashSet<String>) -> Option<String> {
    let mut candidate = citation.trim().split_ascii_whitespace().next()?;
    while !candidate.is_empty() {
        if blue_book_sections.contains(candidate) {
            return Some(candidate.to_string());
        }
        let (prefix, _) = candidate.rsplit_once('.')?;
        candidate = prefix;
    }
    None
}

fn blue_book_citation_leaves(citation: &str, blue_book_sections: &HashSet<String>) -> Vec<String> {
    let citation = citation.trim();
    if let Some((left, right)) = citation.split_once("-P-") {
        let mut leaves = Vec::new();
        if let Some(leaf) = blue_book_citation_leaf(left, blue_book_sections) {
            leaves.push(leaf);
        }
        let right = format!("P-{right}");
        if let Some(leaf) = blue_book_citation_leaf(&right, blue_book_sections) {
            leaves.push(leaf);
        }
        return leaves;
    }
    blue_book_citation_leaf(citation, blue_book_sections)
        .into_iter()
        .collect()
}

fn validate_external_comparison_fixture(
    object: &serde_json::Map<String, Value>,
) -> Result<(), String> {
    let id = object
        .get("id")
        .and_then(Value::as_str)
        .ok_or("missing id")?;
    if id.is_empty()
        || !id
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || b"._-".contains(&byte))
    {
        return Err(format!("invalid stable id: {id}"));
    }
    if object.get("assertion").and_then(Value::as_str) != Some("comparison-only") {
        return Err("external comparison fixture must be comparison-only".into());
    }
    let compound = object
        .get("compound")
        .and_then(Value::as_object)
        .ok_or("external fixture missing compound")?;
    for field in ["name", "smiles"] {
        let value = compound
            .get(field)
            .and_then(Value::as_str)
            .ok_or_else(|| format!("external fixture compound missing {field}"))?;
        if value.trim().is_empty() {
            return Err(format!(
                "external fixture compound {field} must not be empty"
            ));
        }
    }
    let source = object
        .get("source")
        .and_then(Value::as_object)
        .ok_or("external fixture missing source")?;
    for field in ["system", "family", "bucket"] {
        let value = source
            .get(field)
            .and_then(Value::as_str)
            .ok_or_else(|| format!("external fixture source missing {field}"))?;
        if value.trim().is_empty() {
            return Err(format!("external fixture source {field} must not be empty"));
        }
    }
    let policy = object
        .get("policy")
        .and_then(Value::as_object)
        .ok_or("external fixture missing policy")?;
    if policy.get("normativeAuthority").and_then(Value::as_bool) != Some(false) {
        return Err("external fixture cannot be normative authority".into());
    }
    if policy
        .get("mayBecomeGoldOnlyAfterRuleReview")
        .and_then(Value::as_bool)
        != Some(true)
    {
        return Err("external fixture must require rule review before gold promotion".into());
    }
    Ok(())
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
