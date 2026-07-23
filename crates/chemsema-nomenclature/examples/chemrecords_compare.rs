use std::env;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;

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

#[derive(Debug, Serialize)]
struct Counts {
    total_rows: u64,
    skipped_malformed_rows: u64,
    missing_smiles_or_name: u64,
    graph_converted: u64,
    skipped_too_large_for_batch_naming: u64,
    generated: u64,
    exact_match: u64,
    normalized_match: u64,
    mismatch: u64,
    invalid_smiles_or_graph: u64,
    unsupported: u64,
    ambiguous: u64,
    max_atoms_for_batch_naming: Option<usize>,
}

impl Counts {
    fn new(max_atoms: Option<usize>) -> Self {
        Self {
            total_rows: 0,
            skipped_malformed_rows: 0,
            missing_smiles_or_name: 0,
            graph_converted: 0,
            skipped_too_large_for_batch_naming: 0,
            generated: 0,
            exact_match: 0,
            normalized_match: 0,
            mismatch: 0,
            invalid_smiles_or_graph: 0,
            unsupported: 0,
            ambiguous: 0,
            max_atoms_for_batch_naming: max_atoms,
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
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mut input: Option<PathBuf> = None;
    let mut mismatches: Option<PathBuf> = None;
    let mut limit: Option<u64> = None;
    let mut max_atoms = Some(80_usize);
    let mut write_status = WriteStatus::Mismatch;
    while let Some(arg) = args.next() {
        match arg.as_str() {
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

    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
    };
    let mut counts = Counts::new(max_atoms);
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
                },
            )?;
            line.clear();
            continue;
        }

        match structure_to_name(&graph, &options) {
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
                    },
                )?;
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
                    },
                )?;
            }
        }
        line.clear();
    }
    if let Some(mut writer) = difference_writer {
        writer.flush()?;
    }
    println!("{}", serde_json::to_string_pretty(&counts)?);
    Ok(())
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
