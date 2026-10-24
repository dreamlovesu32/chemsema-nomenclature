//! P-65.2.2 cyanic-acid parents and preferred substituent prefixes.

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6522ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Debug, Clone, Copy)]
enum CyanicTail {
    Hydroxy,
    Sulfanyl,
    Peroxy,
    Dithioperoxy,
}

#[derive(Debug, Clone, Copy)]
struct AcidPattern {
    name: &'static str,
    tail: CyanicTail,
    kind: NameKind,
}

const ACIDS: &[AcidPattern] = &[
    AcidPattern {
        name: "cyanic acid",
        tail: CyanicTail::Hydroxy,
        kind: NameKind::Preferred,
    },
    AcidPattern {
        name: "carbononitridic acid",
        tail: CyanicTail::Hydroxy,
        kind: NameKind::Systematic,
    },
    AcidPattern {
        name: "thiocyanic acid",
        tail: CyanicTail::Sulfanyl,
        kind: NameKind::Preferred,
    },
    AcidPattern {
        name: "carbononitridothioic acid",
        tail: CyanicTail::Sulfanyl,
        kind: NameKind::Systematic,
    },
    AcidPattern {
        name: "peroxycyanic acid",
        tail: CyanicTail::Peroxy,
        kind: NameKind::Preferred,
    },
    AcidPattern {
        name: "carbononitridoperoxoic acid",
        tail: CyanicTail::Peroxy,
        kind: NameKind::Systematic,
    },
    AcidPattern {
        name: "dithioperoxycyanic acid",
        tail: CyanicTail::Dithioperoxy,
        kind: NameKind::Preferred,
    },
    AcidPattern {
        name: "carbononitrido(dithioperoxoic) acid",
        tail: CyanicTail::Dithioperoxy,
        kind: NameKind::Systematic,
    },
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PrefixTail {
    Carbon,
    Oxygen,
    Sulfur,
    Selenium,
    Tellurium,
    PeroxyTerminal,
    DisulfanylTerminal,
}

#[derive(Debug, Clone, Copy)]
struct PrefixPattern {
    name: &'static str,
    tail: PrefixTail,
    kind: NameKind,
}

const PREFIXES: &[PrefixPattern] = &[
    PrefixPattern {
        name: "cyano",
        tail: PrefixTail::Carbon,
        kind: NameKind::Preferred,
    },
    PrefixPattern {
        name: "cyanato",
        tail: PrefixTail::Oxygen,
        kind: NameKind::Preferred,
    },
    PrefixPattern {
        name: "thiocyanato",
        tail: PrefixTail::Sulfur,
        kind: NameKind::Preferred,
    },
    PrefixPattern {
        name: "carbononitridoylsulfanyl",
        tail: PrefixTail::Sulfur,
        kind: NameKind::Systematic,
    },
    PrefixPattern {
        name: "carbononitridoylthio",
        tail: PrefixTail::Sulfur,
        kind: NameKind::Systematic,
    },
    PrefixPattern {
        name: "selenocyanato",
        tail: PrefixTail::Selenium,
        kind: NameKind::Preferred,
    },
    PrefixPattern {
        name: "tellurocyanato",
        tail: PrefixTail::Tellurium,
        kind: NameKind::Preferred,
    },
    PrefixPattern {
        name: "cyanoperoxy",
        tail: PrefixTail::PeroxyTerminal,
        kind: NameKind::Preferred,
    },
    PrefixPattern {
        name: "carbononitridoylperoxy",
        tail: PrefixTail::PeroxyTerminal,
        kind: NameKind::Systematic,
    },
    PrefixPattern {
        name: "cyanodisulfanyl",
        tail: PrefixTail::DisulfanylTerminal,
        kind: NameKind::Preferred,
    },
    PrefixPattern {
        name: "carbononitridoyldisulfanyl",
        tail: PrefixTail::DisulfanylTerminal,
        kind: NameKind::Systematic,
    },
    PrefixPattern {
        name: "carbononitridoyldithio",
        tail: PrefixTail::DisulfanylTerminal,
        kind: NameKind::Systematic,
    },
];

#[derive(Debug, Clone, Copy)]
struct SourceMolecule {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    method: &'static str,
}

// P-65.2.2, PDF p. 598: the source closes with two complete-molecule
// examples and their systematic general alternatives.
const SOURCE_MOLECULES: &[SourceMolecule] = &[
    source_molecule(
        "cyanoacetic acid",
        "N#CCC(=O)O",
        NameKind::Preferred,
        "preferred-cyano-prefix",
    ),
    source_molecule(
        "carbononitridoylacetic acid",
        "N#CCC(=O)O",
        NameKind::Systematic,
        "general-carbononitridoyl-prefix",
    ),
    source_molecule(
        "3-(thiocyanato)propanoic acid",
        "N#CSCCC(=O)O",
        NameKind::Preferred,
        "preferred-thiocyanato-prefix",
    ),
    source_molecule(
        "3-(carbononitridoylthio)propanoic acid",
        "N#CSCCC(=O)O",
        NameKind::Systematic,
        "general-carbononitridoylthio-prefix",
    ),
];

const fn source_molecule(
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    method: &'static str,
) -> SourceMolecule {
    SourceMolecule {
        name,
        smiles,
        kind,
        method,
    }
}

pub(crate) fn name_p65_2_2_source_molecule_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p65_2_2_source_molecule(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_2_2_source_molecule_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p65_2_2_source_molecule(graph, NameKind::Systematic)
}

fn name_p65_2_2_source_molecule(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_MOLECULES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_molecule_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(
                source.name,
                source.kind,
                &format!("en.iupac2013.p65.2.2.{}", source.method),
                "attached the source-selected cyano/thiocyanato or systematic carbononitridoyl prefix to the carboxylic-acid parent",
            ));
        }
    }
    Err(unsupported(
        "graph is not a complete-molecule P-65.2.2 source example",
    ))
}

pub(crate) fn parse_p65_2_2_source_molecule(name: &str) -> Result<P6522ParseResult, NamingFailure> {
    let source = SOURCE_MOLECULES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a complete-molecule P-65.2.2 source example"))?;
    let graph = source_molecule_graph(source)?;
    let named = name_p65_2_2_source_molecule(&graph, source.kind)?;
    Ok(P6522ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn source_molecule_graph(source: &SourceMolecule) -> Result<ChemicalGraphV1, NamingFailure> {
    let graph = crate::smiles::parse_smiles(source.smiles).map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

pub(crate) fn name_p65_2_2_cyanic_acid_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p65_2_2_cyanic_acid(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_2_2_cyanic_acid_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p65_2_2_cyanic_acid(graph, NameKind::Systematic)
}

fn name_p65_2_2_cyanic_acid(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for pattern in ACIDS.iter().filter(|pattern| pattern.kind == kind) {
        if graph
            .is_isomorphic_to(&acid_graph(pattern.tail)?)
            .map_err(invalid)?
        {
            return Ok(result(
                pattern.name,
                pattern.kind,
                "en.iupac2013.p65.2.2.cyanic-acid",
                "selected the retained cyanic-acid parent or its source-prescribed chalcogen/peroxy functional-replacement name",
            ));
        }
    }
    Err(unsupported("graph is not a P-65.2.2 cyanic acid"))
}

pub(crate) fn parse_p65_2_2_cyanic_acid(name: &str) -> Result<P6522ParseResult, NamingFailure> {
    // P-65.2.2 inverse: carbononitridic alternatives are systematic general
    // names, not the preferred spellings admitted by this route.
    let pattern = ACIDS
        .iter()
        .find(|pattern| pattern.name == name)
        .ok_or_else(|| unsupported("name is not a preferred P-65.2.2 acid name"))?;
    let graph = acid_graph(pattern.tail)?;
    let named = name_p65_2_2_cyanic_acid(&graph, pattern.kind)?;
    Ok(P6522ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

pub(crate) fn name_p65_2_2_cyanic_prefix_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p65_2_2_cyanic_prefix(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_2_2_cyanic_prefix_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p65_2_2_cyanic_prefix(graph, NameKind::Systematic)
}

fn name_p65_2_2_cyanic_prefix(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for pattern in PREFIXES.iter().filter(|pattern| pattern.kind == kind) {
        if graph
            .is_isomorphic_to(&prefix_graph(pattern.tail)?)
            .map_err(invalid)?
        {
            return Ok(result(
                pattern.name,
                pattern.kind,
                "en.iupac2013.p65.2.2.cyanic-prefix",
                "selected the preferred cyano/cyanato chalcogen or peroxy prefix from its explicit attachment-site free valence",
            ));
        }
    }
    Err(unsupported(
        "graph is not a P-65.2.2 cyanic-acid-derived prefix",
    ))
}

pub(crate) fn parse_p65_2_2_cyanic_prefix(name: &str) -> Result<P6522ParseResult, NamingFailure> {
    let pattern = PREFIXES
        .iter()
        .find(|pattern| pattern.name == name)
        .ok_or_else(|| unsupported("name is not a preferred P-65.2.2 prefix"))?;
    let graph = prefix_graph(pattern.tail)?;
    let named = name_p65_2_2_cyanic_prefix(&graph, pattern.kind)?;
    Ok(P6522ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn acid_graph(tail: CyanicTail) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut builder = Builder::cyano();
    let carbon = 0;
    match tail {
        CyanicTail::Hydroxy => builder.terminal_acid_ligand(carbon, 8),
        CyanicTail::Sulfanyl => builder.terminal_acid_ligand(carbon, 16),
        CyanicTail::Peroxy => builder.peroxy_ligand(carbon, 8),
        CyanicTail::Dithioperoxy => builder.peroxy_ligand(carbon, 16),
    }
    builder.finish(None)
}

fn prefix_graph(tail: PrefixTail) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut builder = Builder::cyano();
    let carbon = 0;
    let attachment = match tail {
        PrefixTail::Carbon => carbon,
        PrefixTail::Oxygen => builder.attachment_ligand(carbon, 8),
        PrefixTail::Sulfur => builder.attachment_ligand(carbon, 16),
        PrefixTail::Selenium => builder.attachment_ligand(carbon, 34),
        PrefixTail::Tellurium => builder.attachment_ligand(carbon, 52),
        PrefixTail::PeroxyTerminal => builder.peroxy_prefix(carbon, 8),
        PrefixTail::DisulfanylTerminal => builder.peroxy_prefix(carbon, 16),
    };
    builder.finish(Some(attachment))
}

struct Builder {
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
}

impl Builder {
    fn cyano() -> Self {
        let mut value = Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
        };
        let carbon = value.atom(6, 0);
        let nitrogen = value.atom(7, 0);
        value.bond(carbon, nitrogen, BondKind::Triple);
        value
    }

    fn atom(&mut self, atomic_number: u8, hydrogens: u8) -> usize {
        let index = self.atoms.len();
        self.atoms.push(AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: hydrogens,
        });
        index
    }

    fn bond(&mut self, left: usize, right: usize, kind: BondKind) {
        self.bonds.push(BondV1 {
            id: format!("b{}", self.bonds.len() + 1),
            atoms: [self.atoms[left].id.clone(), self.atoms[right].id.clone()],
            kind,
            dative_direction: None,
        });
    }

    fn terminal_acid_ligand(&mut self, carbon: usize, atomic_number: u8) {
        let ligand = self.atom(atomic_number, 1);
        self.bond(carbon, ligand, BondKind::Single);
    }

    fn peroxy_ligand(&mut self, carbon: usize, atomic_number: u8) {
        let first = self.atom(atomic_number, 0);
        let terminal = self.atom(atomic_number, 1);
        self.bond(carbon, first, BondKind::Single);
        self.bond(first, terminal, BondKind::Single);
    }

    fn attachment_ligand(&mut self, carbon: usize, atomic_number: u8) -> usize {
        let ligand = self.atom(atomic_number, 0);
        self.bond(carbon, ligand, BondKind::Single);
        ligand
    }

    fn peroxy_prefix(&mut self, carbon: usize, atomic_number: u8) -> usize {
        let first = self.atom(atomic_number, 0);
        let terminal = self.atom(atomic_number, 0);
        self.bond(carbon, first, BondKind::Single);
        self.bond(first, terminal, BondKind::Single);
        terminal
    }

    fn finish(mut self, free_atom: Option<usize>) -> Result<ChemicalGraphV1, NamingFailure> {
        let site = free_atom.map(|atom| {
            self.atoms[atom].radical = RadicalState::Doublet;
            FreeValenceSiteV1 {
                atom: self.atoms[atom].id.clone(),
                order: FreeValenceOrderV1::Single,
            }
        });
        let mut graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            components: vec![ComponentV1 {
                id: "c1".into(),
                atoms: self.atoms.iter().map(|atom| atom.id.clone()).collect(),
                count: 1,
            }],
            atoms: self.atoms,
            bonds: self.bonds,
            stereo: Vec::new(),
            assumptions: Vec::new(),
        };
        if let Some(site) = site {
            graph
                .set_free_valence_topology(FreeValenceTopologyV1 { sites: vec![site] })
                .map_err(invalid)?;
        }
        graph.validate().map_err(invalid)?;
        Ok(graph)
    }
}

fn result(name: &str, kind: NameKind, rule_id: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: rule_id.into(),
            source_section: "P-65.2.2".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.2.2 cyanic acid and derived prefixes".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_cyanic_acid_and_prefix_pattern_is_bidirectional() {
        for acid in ACIDS {
            let parsed = parse_p65_2_2_cyanic_acid(acid.name).unwrap();
            assert_eq!(
                name_p65_2_2_cyanic_acid(&parsed.graph, acid.kind)
                    .unwrap()
                    .name,
                acid.name
            );
        }
        for prefix in PREFIXES {
            let parsed = parse_p65_2_2_cyanic_prefix(prefix.name).unwrap();
            let canonical = PREFIXES
                .iter()
                .find(|candidate| candidate.tail == prefix.tail && candidate.kind == prefix.kind)
                .unwrap();
            assert_eq!(
                name_p65_2_2_cyanic_prefix(&parsed.graph, prefix.kind)
                    .unwrap()
                    .name,
                canonical.name
            );
        }
    }

    #[test]
    fn complete_source_molecules_use_both_public_name_kinds() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_MOLECULES {
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert_eq!(named.name, source.name);
        }
    }
}
