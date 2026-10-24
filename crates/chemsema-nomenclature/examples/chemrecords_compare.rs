use std::env;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;

use chemsema_nomenclature::classifier::{GraphClassificationV1, classify_graph_v1};
use chemsema_nomenclature::engine::{EnglishGraphRouteAttempt, audit_english_graph_routes};
use chemsema_nomenclature::graph::{BondKind, ChemicalGraphV1, RadicalState};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameKind, NamingFailure, NamingLanguage, NamingOptions, structure_to_name,
};
use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum WriteStatus {
    Mismatch,
    Generated,
    All,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Prefilter {
    None,
    CurrentFastSlice,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Mode {
    ParseOnly,
    CompareNames,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum KindMode {
    Specific(NameKind),
    AnyIupac,
}

#[derive(Debug, Serialize)]
struct Counts {
    total_rows: u64,
    skipped_malformed_rows: u64,
    missing_smiles_or_name: u64,
    graph_converted: u64,
    skipped_too_large_for_batch_naming: u64,
    skipped_by_prefilter: u64,
    generated: u64,
    exact_match: u64,
    normalized_match: u64,
    mismatch: u64,
    invalid_smiles_or_graph: u64,
    unsupported: u64,
    ambiguous: u64,
    unresolved: u64,
    resource_limit: u64,
    internal: u64,
    max_atoms_for_batch_naming: Option<usize>,
    prefilter: &'static str,
    mode: &'static str,
    name_kind: &'static str,
    stop_after_mismatches: Option<u64>,
    route_audit_enabled: bool,
}

impl Counts {
    fn new(
        max_atoms: Option<usize>,
        prefilter: Prefilter,
        mode: Mode,
        kind: KindMode,
        stop_after_mismatches: Option<u64>,
        route_audit_enabled: bool,
    ) -> Self {
        Self {
            total_rows: 0,
            skipped_malformed_rows: 0,
            missing_smiles_or_name: 0,
            graph_converted: 0,
            skipped_too_large_for_batch_naming: 0,
            skipped_by_prefilter: 0,
            generated: 0,
            exact_match: 0,
            normalized_match: 0,
            mismatch: 0,
            invalid_smiles_or_graph: 0,
            unsupported: 0,
            ambiguous: 0,
            unresolved: 0,
            resource_limit: 0,
            internal: 0,
            max_atoms_for_batch_naming: max_atoms,
            prefilter: match prefilter {
                Prefilter::None => "none",
                Prefilter::CurrentFastSlice => "current-fast-slice",
            },
            mode: match mode {
                Mode::ParseOnly => "parse-only",
                Mode::CompareNames => "compare-names",
            },
            name_kind: match kind {
                KindMode::Specific(NameKind::Preferred) => "preferred",
                KindMode::Specific(NameKind::Systematic) => "systematic",
                KindMode::Specific(NameKind::Retained) => "retained",
                KindMode::AnyIupac => "any-iupac",
            },
            stop_after_mismatches,
            route_audit_enabled,
        }
    }
}

#[derive(Debug, Serialize)]
struct Difference<'a> {
    id: &'a str,
    smiles: &'a str,
    pubchem_iupac: &'a str,
    chemsema_name: Option<&'a str>,
    graph_atoms: Option<usize>,
    graph_bonds: Option<usize>,
    status: &'a str,
    detail: String,
    graph_classification: Option<GraphClassificationV1>,
    route_audit: Vec<EnglishGraphRouteAttempt>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mut input: Option<PathBuf> = None;
    let mut mismatches: Option<PathBuf> = None;
    let mut limit: Option<u64> = None;
    let mut max_atoms = Some(80_usize);
    let mut write_status = WriteStatus::Mismatch;
    let mut prefilter = Prefilter::None;
    let mut mode = Mode::CompareNames;
    let mut kind = KindMode::AnyIupac;
    let mut stop_after_mismatches: Option<u64> = None;
    let mut progress_every: Option<u64> = None;
    let mut route_audit_enabled = false;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--route-audit" => route_audit_enabled = true,
            "--parse-only" => mode = Mode::ParseOnly,
            "--input" => input = args.next().map(PathBuf::from),
            "--mismatches" => mismatches = args.next().map(PathBuf::from),
            "--limit" => {
                limit = Some(
                    args.next()
                        .ok_or("--limit requires a value")?
                        .parse::<u64>()?,
                );
            }
            "--max-atoms" => {
                let value = args
                    .next()
                    .ok_or("--max-atoms requires a value")?
                    .parse::<usize>()?;
                max_atoms = (value != 0).then_some(value);
            }
            "--write-status" => {
                write_status = match args
                    .next()
                    .ok_or("--write-status requires a value")?
                    .as_str()
                {
                    "mismatch" => WriteStatus::Mismatch,
                    "generated" => WriteStatus::Generated,
                    "all" => WriteStatus::All,
                    value => return Err(format!("unknown --write-status value: {value}").into()),
                };
            }
            "--kind" => {
                kind = match args.next().ok_or("--kind requires a value")?.as_str() {
                    "preferred" => KindMode::Specific(NameKind::Preferred),
                    "systematic" => KindMode::Specific(NameKind::Systematic),
                    "retained" => KindMode::Specific(NameKind::Retained),
                    "any-iupac" => KindMode::AnyIupac,
                    value => return Err(format!("unknown --kind value: {value}").into()),
                };
            }
            "--stop-after-mismatches" => {
                stop_after_mismatches = Some(
                    args.next()
                        .ok_or("--stop-after-mismatches requires a value")?
                        .parse::<u64>()?,
                );
            }
            "--progress-every" => {
                progress_every = Some(
                    args.next()
                        .ok_or("--progress-every requires a value")?
                        .parse::<u64>()?,
                );
            }
            "--prefilter" => {
                prefilter = match args.next().ok_or("--prefilter requires a value")?.as_str() {
                    "none" => Prefilter::None,
                    "current-fast-slice" => Prefilter::CurrentFastSlice,
                    value => return Err(format!("unknown --prefilter value: {value}").into()),
                };
            }
            other => return Err(format!("unknown argument: {other}").into()),
        }
    }

    let reader: Box<dyn BufRead> = match input {
        Some(path) => Box::new(BufReader::new(File::open(path)?)),
        None => Box::new(BufReader::new(io::stdin())),
    };
    let mut difference_writer = match mismatches {
        Some(path) => Some(BufWriter::new(File::create(path)?)),
        None => None,
    };

    let mut counts = Counts::new(
        max_atoms,
        prefilter,
        mode,
        kind,
        stop_after_mismatches,
        route_audit_enabled,
    );
    let mut line = String::new();
    let mut reader = reader;
    while reader.read_line(&mut line)? != 0 {
        if let Some(limit) = limit {
            if counts.total_rows >= limit {
                break;
            }
        }
        let row = line.trim_end_matches(['\r', '\n']);
        counts.total_rows += 1;
        let fields: Vec<&str> = row.splitn(3, '\t').collect();
        if fields.len() != 3 {
            counts.skipped_malformed_rows += 1;
            line.clear();
            continue;
        }
        let id = fields[0];
        let smiles = fields[1].trim();
        let expected = fields[2].trim();
        if smiles.is_empty() || expected.is_empty() {
            counts.missing_smiles_or_name += 1;
            line.clear();
            continue;
        }
        if progress_every.is_some_and(|every| every > 0 && counts.total_rows % every == 0) {
            eprintln!("{}", serde_json::to_string(&counts)?);
        }

        let graph = match parse_smiles(smiles) {
            Ok(graph) => {
                counts.graph_converted += 1;
                graph
            }
            Err(message) => {
                counts.invalid_smiles_or_graph += 1;
                write_difference(
                    write_status,
                    "invalid-smiles-or-graph",
                    &mut difference_writer,
                    &Difference {
                        id,
                        smiles,
                        pubchem_iupac: expected,
                        chemsema_name: None,
                        graph_atoms: None,
                        graph_bonds: None,
                        status: "invalid-smiles-or-graph",
                        detail: message,
                        graph_classification: None,
                        route_audit: Vec::new(),
                    },
                )?;
                line.clear();
                continue;
            }
        };

        if max_atoms.is_some_and(|max_atoms| graph.atoms.len() > max_atoms) {
            counts.skipped_too_large_for_batch_naming += 1;
            write_difference(
                write_status,
                "too-large-for-batch-naming",
                &mut difference_writer,
                &Difference {
                    id,
                    smiles,
                    pubchem_iupac: expected,
                    chemsema_name: None,
                    graph_atoms: Some(graph.atoms.len()),
                    graph_bonds: Some(graph.bonds.len()),
                    status: "too-large-for-batch-naming",
                    detail: "graph converted, but skipped by the comparison safety limit".into(),
                    graph_classification: Some(classify_graph_v1(&graph)),
                    route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                },
            )?;
            line.clear();
            continue;
        }

        if mode == Mode::ParseOnly {
            line.clear();
            continue;
        }

        if let Some(reason) = prefilter_rejection(prefilter, &graph, expected) {
            counts.skipped_by_prefilter += 1;
            write_difference(
                write_status,
                "prefilter-skipped",
                &mut difference_writer,
                &Difference {
                    id,
                    smiles,
                    pubchem_iupac: expected,
                    chemsema_name: None,
                    graph_atoms: Some(graph.atoms.len()),
                    graph_bonds: Some(graph.bonds.len()),
                    status: "prefilter-skipped",
                    detail: reason,
                    graph_classification: Some(classify_graph_v1(&graph)),
                    route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                },
            )?;
            line.clear();
            continue;
        }

        match structure_to_name_for_kind_mode(&graph, kind) {
            Ok(result) => {
                counts.generated += 1;
                if result.name == expected {
                    counts.exact_match += 1;
                } else if normalize_name(&result.name) == normalize_name(expected) {
                    counts.normalized_match += 1;
                } else {
                    counts.mismatch += 1;
                    write_difference(
                        write_status,
                        "mismatch",
                        &mut difference_writer,
                        &Difference {
                            id,
                            smiles,
                            pubchem_iupac: expected,
                            chemsema_name: Some(&result.name),
                            graph_atoms: Some(graph.atoms.len()),
                            graph_bonds: Some(graph.bonds.len()),
                            status: "mismatch",
                            detail: format!(
                                "decisions={}",
                                result
                                    .decisions
                                    .iter()
                                    .map(|decision| decision.source_section.as_str())
                                    .collect::<Vec<_>>()
                                    .join(",")
                            ),
                            graph_classification: Some(classify_graph_v1(&graph)),
                            route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                        },
                    )?;
                }
            }
            Err(NamingFailure::InvalidInput { message }) => {
                counts.invalid_smiles_or_graph += 1;
                write_difference(
                    write_status,
                    "invalid-smiles-or-graph",
                    &mut difference_writer,
                    &Difference {
                        id,
                        smiles,
                        pubchem_iupac: expected,
                        chemsema_name: None,
                        graph_atoms: Some(graph.atoms.len()),
                        graph_bonds: Some(graph.bonds.len()),
                        status: "invalid-smiles-or-graph",
                        detail: message,
                        graph_classification: Some(classify_graph_v1(&graph)),
                        route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                    },
                )?;
            }
            Err(NamingFailure::Unsupported { feature, rule_area }) => {
                counts.unsupported += 1;
                write_difference(
                    write_status,
                    "unsupported",
                    &mut difference_writer,
                    &Difference {
                        id,
                        smiles,
                        pubchem_iupac: expected,
                        chemsema_name: None,
                        graph_atoms: Some(graph.atoms.len()),
                        graph_bonds: Some(graph.bonds.len()),
                        status: "unsupported",
                        detail: format!("{feature}; {rule_area}"),
                        graph_classification: Some(classify_graph_v1(&graph)),
                        route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                    },
                )?;
            }
            Err(error @ NamingFailure::Unresolved { .. }) => {
                counts.unresolved += 1;
                write_difference(write_status, "unresolved", &mut difference_writer, &Difference {
                    id, smiles, pubchem_iupac: expected, chemsema_name: None,
                    graph_atoms: Some(graph.atoms.len()), graph_bonds: Some(graph.bonds.len()),
                    status: "unresolved", detail: format!("{error:?}"),
                    graph_classification: Some(classify_graph_v1(&graph)),
                    route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                })?;
            }
            Err(error @ NamingFailure::ResourceLimit { .. }) => {
                counts.resource_limit += 1;
                write_difference(write_status, "resource-limit", &mut difference_writer, &Difference {
                    id, smiles, pubchem_iupac: expected, chemsema_name: None,
                    graph_atoms: Some(graph.atoms.len()), graph_bonds: Some(graph.bonds.len()),
                    status: "resource-limit", detail: format!("{error:?}"),
                    graph_classification: Some(classify_graph_v1(&graph)),
                    route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                })?;
            }
            Err(error @ NamingFailure::Internal { .. }) => {
                counts.internal += 1;
                write_difference(write_status, "internal", &mut difference_writer, &Difference {
                    id, smiles, pubchem_iupac: expected, chemsema_name: None,
                    graph_atoms: Some(graph.atoms.len()), graph_bonds: Some(graph.bonds.len()),
                    status: "internal", detail: format!("{error:?}"),
                    graph_classification: Some(classify_graph_v1(&graph)),
                    route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                })?;
            }
            Err(NamingFailure::Ambiguous { message }) => {
                counts.ambiguous += 1;
                write_difference(
                    write_status,
                    "ambiguous",
                    &mut difference_writer,
                    &Difference {
                        id,
                        smiles,
                        pubchem_iupac: expected,
                        chemsema_name: None,
                        graph_atoms: Some(graph.atoms.len()),
                        graph_bonds: Some(graph.bonds.len()),
                        status: "ambiguous",
                        detail: message,
                        graph_classification: Some(classify_graph_v1(&graph)),
                        route_audit: route_audit_for(&graph, kind, route_audit_enabled),
                    },
                )?;
            }
        }
        if stop_after_mismatches.is_some_and(|target| counts.mismatch >= target) {
            break;
        }
        line.clear();
    }
    if let Some(mut writer) = difference_writer {
        writer.flush()?;
    }
    println!("{}", serde_json::to_string_pretty(&counts)?);
    Ok(())
}

fn prefilter_rejection(
    prefilter: Prefilter,
    graph: &ChemicalGraphV1,
    expected_name: &str,
) -> Option<String> {
    match prefilter {
        Prefilter::None => None,
        Prefilter::CurrentFastSlice => current_fast_slice_rejection(graph, expected_name),
    }
}

fn structure_to_name_for_kind_mode(
    graph: &ChemicalGraphV1,
    kind: KindMode,
) -> Result<chemsema_nomenclature::NamingResult, NamingFailure> {
    match kind {
        KindMode::Specific(kind) => structure_to_name(
            graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        ),
        KindMode::AnyIupac => {
            let mut first_failure = None;
            for kind in [
                NameKind::Preferred,
                NameKind::Retained,
                NameKind::Systematic,
            ] {
                match structure_to_name(
                    graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind,
                    },
                ) {
                    Ok(result) => return Ok(result),
                    Err(error) => {
                        if first_failure.is_none() {
                            first_failure = Some(error);
                        }
                    }
                }
            }
            Err(first_failure.unwrap_or_else(|| NamingFailure::Unsupported {
                feature: "no IUPAC name kind attempted".into(),
                rule_area: "ChemRecords comparison harness".into(),
            }))
        }
    }
}

fn route_audit_for(
    graph: &ChemicalGraphV1,
    kind: KindMode,
    enabled: bool,
) -> Vec<EnglishGraphRouteAttempt> {
    if !enabled {
        return Vec::new();
    }
    let requested = match kind {
        KindMode::Specific(kind) => kind,
        KindMode::AnyIupac => NameKind::Preferred,
    };
    audit_english_graph_routes(graph, requested).attempts
}

fn current_fast_slice_rejection(graph: &ChemicalGraphV1, expected_name: &str) -> Option<String> {
    if graph.components.len() != 1 || graph.components[0].count != 1 {
        return Some("current fast comparison slice skips multi-component records".into());
    }
    if !graph.stereo.is_empty() {
        return Some("current fast comparison slice skips stereochemical records".into());
    }
    if graph.atoms.iter().any(|atom| {
        atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || !matches!(
                atom.atomic_number,
                6 | 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53
            )
    }) {
        return Some("current fast comparison slice skips charged, isotopic, radical, or unsupported-element records".into());
    }
    if graph.bonds.iter().any(|bond| {
        !matches!(
            bond.kind,
            BondKind::Single | BondKind::Double | BondKind::Triple
        )
    }) {
        return Some(
            "current fast comparison slice skips aromatic, dative, or quadruple-bond records"
                .into(),
        );
    }
    let lower = expected_name.to_ascii_lowercase();
    if lower.contains("phosphate")
        || lower.contains("sulfate")
        || lower.contains("azanium")
        || lower.contains("aminium")
        || lower.contains("oxide")
        || lower.contains("purin")
        || lower.contains("benz")
        || lower.contains("phen")
        || lower.contains("naphth")
    {
        return Some("current fast comparison slice skips name families known to route through slower or closed example paths".into());
    }
    None
}

fn normalize_name(name: &str) -> String {
    name.split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .to_ascii_lowercase()
}

fn write_difference(
    write_status: WriteStatus,
    status: &str,
    writer: &mut Option<BufWriter<File>>,
    difference: &Difference<'_>,
) -> Result<(), Box<dyn std::error::Error>> {
    let should_write = match write_status {
        WriteStatus::Mismatch => status == "mismatch",
        WriteStatus::Generated => matches!(status, "mismatch" | "invalid-smiles-or-graph"),
        WriteStatus::All => true,
    };
    if should_write {
        if let Some(writer) = writer {
            serde_json::to_writer(&mut *writer, difference)?;
            writeln!(writer)?;
        }
    }
    Ok(())
}
