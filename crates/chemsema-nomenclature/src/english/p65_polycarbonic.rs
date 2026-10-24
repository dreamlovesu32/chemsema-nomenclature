//! P-65.2.3 di-, tri-, and tetracarbonic acid parents and functional replacement.

use std::collections::BTreeMap;

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6523ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const RETAINED_POLYCARBONIC: &[(usize, &str)] = &[
    (2, "dicarbonic acid"),
    (3, "tricarbonic acid"),
    (4, "tetracarbonic acid"),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Replacement {
    Amido,
    Azido,
    Bromo,
    Chloro,
    Fluoro,
    Hydrazido,
    Hydrazono,
    Imido,
    Iodo,
    Isocyanato,
    Isocyano,
    Peroxy,
    Seleno,
    Telluro,
    Thio,
}

impl Replacement {
    fn prefix(self) -> &'static str {
        match self {
            Self::Amido => "amido",
            Self::Azido => "azido",
            Self::Bromo => "bromo",
            Self::Chloro => "chloro",
            Self::Fluoro => "fluoro",
            Self::Hydrazido => "hydrazido",
            Self::Hydrazono => "hydrazono",
            Self::Imido => "imido",
            Self::Iodo => "iodo",
            Self::Isocyanato => "isocyanato",
            Self::Isocyano => "isocyano",
            Self::Peroxy => "peroxy",
            Self::Seleno => "seleno",
            Self::Telluro => "telluro",
            Self::Thio => "thio",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SiteRole {
    Double,
    Bridge,
    TerminalAcid,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ReplacementSite {
    locant: usize,
    role: SiteRole,
    replacement: Replacement,
}

pub(crate) fn name_p65_2_3_polycarbonic_acid(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let (units, sites) = perceive_polycarbonic(graph)?;
    let parent = retained_parent(units)?;
    let name = replacement_name(parent, units, &sites);
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if sites.is_empty() {
                "en.iupac2013.p65.2.3.retained-polycarbonic-parent"
            } else {
                "en.iupac2013.p65.2.3.1.functional-replacement"
            }
            .into(),
            source_section: replacement_source_section(&sites).into(),
            summary: if sites.is_empty() {
                "counted the consecutively oxygen-linked carbonic-acid units and selected the retained di-, tri-, or tetracarbonic PIN"
            } else {
                "numbered the polycarbonic chain end-to-end and cited functional-replacement prefixes alphabetically with numerical locants"
            }
            .into(),
        }],
        warnings: Vec::new(),
    })
}

fn replacement_source_section(sites: &[ReplacementSite]) -> &'static str {
    if sites.is_empty() {
        return "P-65.2.3";
    }
    let has_chalcogen_nitrogen_or_peroxy = sites.iter().any(|site| {
        matches!(
            site.replacement,
            Replacement::Thio
                | Replacement::Seleno
                | Replacement::Telluro
                | Replacement::Imido
                | Replacement::Hydrazono
                | Replacement::Peroxy
        )
    });
    let has_halide_or_pseudohalide = sites.iter().any(|site| {
        matches!(
            site.replacement,
            Replacement::Fluoro
                | Replacement::Chloro
                | Replacement::Bromo
                | Replacement::Iodo
                | Replacement::Azido
                | Replacement::Isocyano
                | Replacement::Isocyanato
        )
    });
    let has_amide = sites.iter().any(|site| {
        matches!(
            site.replacement,
            Replacement::Amido | Replacement::Hydrazido
        )
    });
    match (
        has_chalcogen_nitrogen_or_peroxy,
        has_halide_or_pseudohalide,
        has_amide,
    ) {
        (true, true, false) => "P-65.2.3.1.1/P-65.2.3.1.2/P-65.2.3.1.3",
        (true, false, true) => "P-65.2.3.1.1/P-65.2.3.1.2/P-65.2.3.1.4",
        (false, true, false) => "P-65.2.3.1.1/P-65.2.3.1.3",
        (false, false, true) => "P-65.2.3.1.1/P-65.2.3.1.4",
        _ => "P-65.2.3.1.1/P-65.2.3.1.2",
    }
}

pub(crate) fn parse_p65_2_3_polycarbonic_acid(
    name: &str,
) -> Result<P6523ParseResult, NamingFailure> {
    // P-65.2.3.1.2.2-.3, PDF p. 600: these three PINs deliberately leave
    // one or more O/S positions unspecified. ChemicalGraphV1 is an exact
    // molecular graph, so silently choosing one tautomer would corrupt the
    // inverse operation. Build and validate every exact interpretation, then
    // report the source-prescribed structural ambiguity to the public parser.
    if let Some(alternatives) = unknown_chalcogen_interpretations(name)? {
        return Err(NamingFailure::Ambiguous {
            message: format!(
                "{name:?} is a P-65.2.3.1.2.2-.3 PIN with unspecified O/S location; \
                 it denotes {} exact ChemicalGraphV1 interpretations",
                alternatives.len()
            ),
        });
    }
    let (units, sites) = parse_replacement_name(name)?;
    let graph = replacement_graph(units, &sites)?;
    let named = name_p65_2_3_polycarbonic_acid(&graph)?;
    if named.name != name {
        return Err(unsupported(
            "name does not use canonical P-65.2.3 locants or prefix order",
        ));
    }
    Ok(P6523ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn unknown_chalcogen_interpretations(
    name: &str,
) -> Result<Option<Vec<P6523ParseResult>>, NamingFailure> {
    let site_sets: Vec<Vec<ReplacementSite>> = match name {
        // P-65.2.3.1.2.2, PDF p. 600: each terminal carbon contains one
        // oxygen and one sulfur, but the source explicitly says that the
        // sulfur locations are unknown.
        "1,3-dithiodicarbonic acid" => {
            let mut alternatives = Vec::new();
            for left_role in [SiteRole::Double, SiteRole::TerminalAcid] {
                for right_role in [SiteRole::Double, SiteRole::TerminalAcid] {
                    alternatives.push(vec![
                        ReplacementSite {
                            locant: 1,
                            role: left_role,
                            replacement: Replacement::Thio,
                        },
                        ReplacementSite {
                            locant: 3,
                            role: right_role,
                            replacement: Replacement::Thio,
                        },
                    ]);
                }
            }
            alternatives
        }
        // P-65.2.3.1.2.3, PDF p. 600: compound substituent-group
        // nomenclature preserves the unknown O/S position in the
        // (thiocarboxy) group while the methanethioic-acid end is fixed.
        "[(thiocarboxy)oxy]methanethioic S-acid" => [SiteRole::Double, SiteRole::TerminalAcid]
            .into_iter()
            .map(|left_role| {
                vec![
                    ReplacementSite {
                        locant: 1,
                        role: left_role,
                        replacement: Replacement::Thio,
                    },
                    ReplacementSite {
                        locant: 3,
                        role: SiteRole::TerminalAcid,
                        replacement: Replacement::Thio,
                    },
                ]
            })
            .collect(),
        "[(thiocarboxy)oxy]methanethioic O-acid" => [SiteRole::Double, SiteRole::TerminalAcid]
            .into_iter()
            .map(|left_role| {
                vec![
                    ReplacementSite {
                        locant: 1,
                        role: left_role,
                        replacement: Replacement::Thio,
                    },
                    ReplacementSite {
                        locant: 3,
                        role: SiteRole::Double,
                        replacement: Replacement::Thio,
                    },
                ]
            })
            .collect(),
        _ => return Ok(None),
    };

    let mut alternatives = Vec::with_capacity(site_sets.len());
    for sites in site_sets {
        let graph = replacement_graph(2, &sites)?;
        let exact = name_p65_2_3_polycarbonic_acid(&graph)?;
        alternatives.push(P6523ParseResult {
            graph,
            canonical_name: exact.name,
            decisions: vec![RuleDecision {
                rule_id: "en.iupac2013.p65.2.3.1.2.2-3.unknown-chalcogen-position".into(),
                source_section: "P-65.2.3.1.2.2/P-65.2.3.1.2.3".into(),
                summary: "expanded one exact O/S placement represented by the source name whose chalcogen position is explicitly unknown".into(),
            }],
        });
    }
    Ok(Some(alternatives))
}

pub(crate) fn name_p65_2_3_derived_group(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for (name, replacement) in [
        ("(carboxyoxy)carbonyl", None),
        (
            "[(dithiocarboxy)sulfanyl]carbonothioyl",
            Some(Replacement::Thio),
        ),
    ] {
        let candidate = derived_group_graph(replacement)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(NamingResult {
                name: name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![RuleDecision {
                    rule_id: "en.iupac2013.p65.2.3.1.5.derived-substituent".into(),
                    source_section: "P-65.2.3.1.5".into(),
                    summary: "removed a terminal acid ligand, retained its typed single free valence, and formed the preferred compound prefix by substitution/concatenation".into(),
                }],
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported(
        "graph is not a supported P-65.2.3.1.5 derived substituent group",
    ))
}

pub(crate) fn parse_p65_2_3_derived_group(name: &str) -> Result<P6523ParseResult, NamingFailure> {
    let replacement = match name {
        "(carboxyoxy)carbonyl" => None,
        "[(dithiocarboxy)sulfanyl]carbonothioyl" => Some(Replacement::Thio),
        "(carboxyoxy)formyl" | "[(dithiocarboxy)sulfanyl]thioformyl" => {
            return Err(unsupported(
                "P-65.2.3.1.5 explicitly rejects the formyl construction",
            ));
        }
        _ => return Err(unsupported("name is not a preferred P-65.2.3.1.5 prefix")),
    };
    let graph = derived_group_graph(replacement)?;
    let named = name_p65_2_3_derived_group(&graph)?;
    Ok(P6523ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

pub(crate) fn name_p65_2_3_derived_group_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let candidate = derived_group_graph(Some(Replacement::Thio))?;
    if !graph.is_isomorphic_to(&candidate).map_err(invalid)? {
        return Err(unsupported(
            "graph has no P-65.2.3.1.5 displayed general substituent name",
        ));
    }
    Ok(NamingResult {
        name: "[(sulfanylcarbonothioyl)sulfanyl]carbonothioyl".into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.2.3.1.5.general-derived-substituent".into(),
            source_section: "P-65.2.3.1.5".into(),
            summary: "formed the displayed general concatenated substituent name rather than the preferred dithiocarboxy construction".into(),
        }],
        warnings: Vec::new(),
    })
}

pub(crate) fn parse_p65_2_3_derived_group_systematic(
    name: &str,
) -> Result<P6523ParseResult, NamingFailure> {
    if !matches!(
        name,
        "[(sulfanylcarbonothioyl)sulfanyl]carbonothioyl"
            | "[sulfanyl(thiocarbonyl)sulfanyl](thiocarbonyl)"
    ) {
        return Err(unsupported(
            "name is not a displayed general P-65.2.3.1.5 prefix",
        ));
    }
    let graph = derived_group_graph(Some(Replacement::Thio))?;
    let named = name_p65_2_3_derived_group_systematic(&graph)?;
    Ok(P6523ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

pub(crate) fn name_p65_2_3_derived_group_compound(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let candidate = derived_group_benzoic_acid_graph()?;
    if !graph.is_isomorphic_to(&candidate).map_err(invalid)? {
        return Err(unsupported(
            "graph is not the P-65.2.3.1.5 benzoic-acid composition",
        ));
    }
    Ok(NamingResult {
        name: "2-[(carboxyoxy)carbonyl]benzoic acid".into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p65.2.3.1.5.derived-substituent-composition".into(),
                source_section: "P-65.2.3.1.5".into(),
                summary: "attached the typed (carboxyoxy)carbonyl prefix to the retained benzoic-acid parent at locant 2".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p34.1.retained-benzoic-acid-cross-dependency".into(),
                source_section: "P-34.1/P-65.1.1".into(),
                summary: "retained benzoic acid as the senior suffix parent in the cross-chapter construction".into(),
            },
        ],
        warnings: Vec::new(),
    })
}

pub(crate) fn parse_p65_2_3_derived_group_compound(
    name: &str,
) -> Result<P6523ParseResult, NamingFailure> {
    if name != "2-[(carboxyoxy)carbonyl]benzoic acid" {
        return Err(unsupported(
            "name is not the displayed P-65.2.3.1.5 complete compound",
        ));
    }
    let graph = derived_group_benzoic_acid_graph()?;
    let named = name_p65_2_3_derived_group_compound(&graph)?;
    Ok(P6523ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn derived_group_benzoic_acid_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut parent = super::parse_p34_retained_functional_parent("benzoic acid")?.graph;
    let mut prefix = derived_group_graph(None)?;
    let topology = prefix.free_valence_topology().map_err(invalid)?;
    let attachment = topology
        .sites
        .first()
        .ok_or_else(|| unsupported("(carboxyoxy)carbonyl prefix has no free valence"))?
        .atom
        .clone();
    prefix
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;

    let prefix_ids = prefix
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("p65-{}", atom.id)))
        .collect::<BTreeMap<_, _>>();
    for atom in &mut prefix.atoms {
        atom.id = prefix_ids[&atom.id].clone();
    }
    for bond in &mut prefix.bonds {
        bond.id = format!("p65-{}", bond.id);
        bond.atoms = [
            prefix_ids[&bond.atoms[0]].clone(),
            prefix_ids[&bond.atoms[1]].clone(),
        ];
    }
    let attachment = prefix_ids[&attachment].clone();
    let parent_component = parent
        .components
        .first_mut()
        .ok_or_else(|| unsupported("benzoic-acid parent has no component"))?;
    parent_component
        .atoms
        .extend(prefix.atoms.iter().map(|atom| atom.id.clone()));
    parent.atoms.extend(prefix.atoms);
    parent.bonds.extend(prefix.bonds);
    parent.bonds.push(BondV1 {
        id: "p65-benzoic-attachment".into(),
        atoms: ["c2".into(), attachment],
        kind: BondKind::Single,
        dative_direction: None,
    });
    parent.validate().map_err(invalid)?;
    Ok(parent)
}

fn derived_group_graph(
    complete_chalcogen_replacement: Option<Replacement>,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.2.3.1.5, PDF p. 601: these prefixes are not radicals. They are
    // fragments obtained by removing the terminal acid ligand and retaining
    // the resulting open single valence at the carbonyl/carbonothioyl carbon.
    let sites = if let Some(replacement) = complete_chalcogen_replacement {
        vec![
            ReplacementSite {
                locant: 1,
                role: SiteRole::Double,
                replacement,
            },
            ReplacementSite {
                locant: 1,
                role: SiteRole::TerminalAcid,
                replacement,
            },
            ReplacementSite {
                locant: 2,
                role: SiteRole::Bridge,
                replacement,
            },
            ReplacementSite {
                locant: 3,
                role: SiteRole::Double,
                replacement,
            },
            ReplacementSite {
                locant: 3,
                role: SiteRole::TerminalAcid,
                replacement,
            },
        ]
    } else {
        Vec::new()
    };
    let mut graph = replacement_graph(2, &sites)?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let carbon = indexed
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| atom.atomic_number == 6 && indexed.adjacency[*index].len() == 3)
        .map(|(index, _)| index)
        .max()
        .ok_or_else(|| unsupported("derived group lacks a terminal carbon centre"))?;
    let leaving = indexed.adjacency[carbon]
        .iter()
        .copied()
        .find(|&neighbor| {
            indexed.bond_kind(carbon, neighbor) == Some(BondKind::Single)
                && indexed.adjacency[neighbor].len() == 1
                && matches!(indexed.atoms[neighbor].atomic_number, 8 | 16 | 34 | 52)
                && indexed.atoms[neighbor].implicit_hydrogens == 1
        })
        .ok_or_else(|| unsupported("derived group lacks the removable acid ligand"))?;
    let carbon_id = indexed.atoms[carbon].id.clone();
    let leaving_id = indexed.atoms[leaving].id.clone();
    graph
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|atom| atom == &leaving_id));
    graph.atoms.retain(|atom| atom.id != leaving_id);
    for component in &mut graph.components {
        component.atoms.retain(|atom| atom != &leaving_id);
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: carbon_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn retained_parent(units: usize) -> Result<&'static str, NamingFailure> {
    RETAINED_POLYCARBONIC
        .iter()
        .find_map(|&(count, name)| (count == units).then_some(name))
        .ok_or_else(|| unsupported("higher polycarbonic homologues require skeletal replacement"))
}

fn replacement_name(parent: &str, units: usize, sites: &[ReplacementSite]) -> String {
    if sites.is_empty() {
        return parent.into();
    }
    let forward = oriented_replacement_name(parent, units, sites, false);
    let reverse = oriented_replacement_name(parent, units, sites, true);
    if replacement_locant_key(sites, units, false) <= replacement_locant_key(sites, units, true) {
        forward
    } else {
        reverse
    }
}

// P-65.2.3.1.1-.2, PDF pp. 599-600: replacement prefixes are cited
// alphabetically; repeated occurrences receive numerical locants and the
// appropriate multiplying prefix. The carbon/bridge chain is numbered
// consecutively from one carbon end to the other.
fn oriented_replacement_name(
    parent: &str,
    units: usize,
    sites: &[ReplacementSite],
    reverse: bool,
) -> String {
    let end = units * 2 - 1;
    if sites.len() == units * 2 + 1
        && sites.first().is_some_and(|first| {
            matches!(
                first.replacement,
                Replacement::Thio | Replacement::Seleno | Replacement::Telluro
            )
        })
        && sites
            .iter()
            .all(|site| site.replacement == sites[0].replacement)
    {
        return format!(
            "{}{}{}",
            multiplicative_prefix(sites.len()),
            sites[0].replacement.prefix(),
            parent
        );
    }
    // P-65.2.3.1.3, PDF p. 600: a single replacement at either of two
    // symmetry-equivalent terminal acid sites needs no numerical locant
    // (source example: chlorodicarbonic acid).
    if sites.len() == 1
        && sites[0].role == SiteRole::TerminalAcid
        && sites[0].replacement != Replacement::Peroxy
    {
        return format!("{}{}", sites[0].replacement.prefix(), parent);
    }
    let mut groups: BTreeMap<Replacement, Vec<usize>> = BTreeMap::new();
    for site in sites {
        let locant = if reverse {
            end + 1 - site.locant
        } else {
            site.locant
        };
        groups.entry(site.replacement).or_default().push(locant);
    }
    let mut words = Vec::new();
    for (replacement, mut locants) in groups {
        locants.sort_unstable();
        let multiplier = multiplicative_prefix(locants.len());
        words.push(format!(
            "{}-{}{}",
            join_locants(&locants),
            multiplier,
            replacement.prefix()
        ));
    }
    let base = format!("{}{}", words.join("-"), parent);
    let mut acid_locants = Vec::new();
    let mut needs_element_locants = false;
    for original_locant in [1, end] {
        let locant = if reverse {
            end + 1 - original_locant
        } else {
            original_locant
        };
        let double = sites
            .iter()
            .find(|site| site.locant == original_locant && site.role == SiteRole::Double)
            .map(|site| site.replacement);
        let terminal = sites
            .iter()
            .find(|site| site.locant == original_locant && site.role == SiteRole::TerminalAcid)
            .map(|site| site.replacement);
        let double_symbol = double.and_then(chalcogen_symbol).unwrap_or("O");
        let terminal_symbol = terminal.and_then(chalcogen_symbol).unwrap_or("O");
        // P-65.2.3.1.2.2, PDF p. 600: an element locant is necessary only
        // when it distinguishes which unlike chalcogen bears the acidic H.
        // Thus HS-CS-O-CS-SH is unambiguously
        // 1,1,3,3-tetrathiodicarbonic acid and must not acquire S1,S3.
        if double_symbol != terminal_symbol {
            needs_element_locants = true;
        }
        let symbol = terminal_symbol;
        acid_locants.push(format!("{symbol}{locant}"));
    }
    if needs_element_locants {
        format!(
            "{} {}-acid",
            base.strip_suffix(" acid").unwrap_or(&base),
            acid_locants.join(",")
        )
    } else {
        base
    }
}

fn is_chalcogen_replacement(replacement: Replacement) -> bool {
    matches!(
        replacement,
        Replacement::Thio | Replacement::Seleno | Replacement::Telluro
    )
}

fn chalcogen_symbol(replacement: Replacement) -> Option<&'static str> {
    match replacement {
        Replacement::Thio => Some("S"),
        Replacement::Seleno => Some("Se"),
        Replacement::Telluro => Some("Te"),
        _ => None,
    }
}

fn replacement_locant_key(sites: &[ReplacementSite], units: usize, reverse: bool) -> Vec<usize> {
    let end = units * 2 - 1;
    let mut groups: BTreeMap<Replacement, Vec<usize>> = BTreeMap::new();
    for site in sites {
        groups
            .entry(site.replacement)
            .or_default()
            .push(if reverse {
                end + 1 - site.locant
            } else {
                site.locant
            });
    }
    groups
        .values_mut()
        .flat_map(|locants| {
            locants.sort_unstable();
            locants.clone()
        })
        .collect()
}

fn multiplicative_prefix(count: usize) -> &'static str {
    match count {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        6 => "hexa",
        7 => "hepta",
        8 => "octa",
        _ => "",
    }
}

fn join_locants(locants: &[usize]) -> String {
    locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn perceive_polycarbonic(
    graph: &ChemicalGraphV1,
) -> Result<(usize, Vec<ReplacementSite>), NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number == 6 && indexed.adjacency[index].len() == 3).then_some(index)
        })
        .collect::<Vec<_>>();
    if !(2..=4).contains(&carbons.len()) {
        return Err(unsupported(
            "graph does not contain two to four polycarbonic carbon centres",
        ));
    }
    let carbon_path = carbon_path(&indexed, &carbons)?;
    let forward = perceive_oriented_sites(&indexed, &carbon_path)?;
    let mut reverse_path = carbon_path;
    reverse_path.reverse();
    let reverse = perceive_oriented_sites(&indexed, &reverse_path)?;
    let units = carbons.len();
    if replacement_locant_key(&forward, units, false)
        <= replacement_locant_key(&reverse, units, false)
    {
        Ok((units, forward))
    } else {
        Ok((units, reverse))
    }
}

fn carbon_path(indexed: &IndexedGraph, carbons: &[usize]) -> Result<Vec<usize>, NamingFailure> {
    let mut adjacency = BTreeMap::<usize, Vec<usize>>::new();
    for &left in carbons {
        for &right in carbons {
            if left >= right {
                continue;
            }
            if bridge_between(indexed, left, right).is_some() {
                adjacency.entry(left).or_default().push(right);
                adjacency.entry(right).or_default().push(left);
            }
        }
    }
    if adjacency.values().any(|neighbors| neighbors.len() > 2)
        || adjacency.values().map(Vec::len).sum::<usize>() != 2 * (carbons.len() - 1)
    {
        return Err(unsupported(
            "carbon centres do not form one unbranched polycarbonic chain",
        ));
    }
    let start = carbons
        .iter()
        .copied()
        .find(|carbon| {
            adjacency
                .get(carbon)
                .is_some_and(|neighbors| neighbors.len() == 1)
        })
        .ok_or_else(|| unsupported("polycarbonic chain has no terminal carbon"))?;
    let mut path = Vec::with_capacity(carbons.len());
    let mut previous = None;
    let mut current = start;
    loop {
        path.push(current);
        let next = adjacency
            .get(&current)
            .into_iter()
            .flatten()
            .copied()
            .find(|candidate| Some(*candidate) != previous);
        let Some(next) = next else { break };
        previous = Some(current);
        current = next;
    }
    if path.len() != carbons.len() {
        return Err(unsupported("polycarbonic carbon chain is disconnected"));
    }
    Ok(path)
}

fn bridge_between(indexed: &IndexedGraph, left: usize, right: usize) -> Option<Vec<usize>> {
    for &first in &indexed.adjacency[left] {
        if indexed.bond_kind(left, first) != Some(BondKind::Single)
            || indexed.atoms[first].atomic_number == 6
        {
            continue;
        }
        if indexed.adjacency[first].contains(&right)
            && indexed.bond_kind(first, right) == Some(BondKind::Single)
        {
            return Some(vec![first]);
        }
        for &second in &indexed.adjacency[first] {
            if second != left
                && indexed.atoms[second].atomic_number != 6
                && indexed.bond_kind(first, second) == Some(BondKind::Single)
                && indexed.adjacency[second].contains(&right)
                && indexed.bond_kind(second, right) == Some(BondKind::Single)
            {
                return Some(vec![first, second]);
            }
        }
    }
    None
}

fn perceive_oriented_sites(
    indexed: &IndexedGraph,
    path: &[usize],
) -> Result<Vec<ReplacementSite>, NamingFailure> {
    let mut sites = Vec::new();
    let mut consumed = vec![false; indexed.atoms.len()];
    for (position, &carbon) in path.iter().enumerate() {
        consumed[carbon] = true;
        if position + 1 < path.len() {
            let bridge = bridge_between(indexed, carbon, path[position + 1])
                .ok_or_else(|| unsupported("missing polycarbonic bridge"))?;
            for &atom in &bridge {
                consumed[atom] = true;
            }
            if let Some(replacement) = bridge_replacement(indexed, &bridge)? {
                sites.push(ReplacementSite {
                    locant: position * 2 + 2,
                    role: SiteRole::Bridge,
                    replacement,
                });
            }
        }
        let adjacent_path_atoms = path
            .iter()
            .copied()
            .filter(|&other| other != carbon)
            .flat_map(|other| bridge_between(indexed, carbon, other).unwrap_or_default())
            .collect::<Vec<_>>();
        let external = indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|neighbor| !adjacent_path_atoms.contains(neighbor))
            .collect::<Vec<_>>();
        let locant = position * 2 + 1;
        let mut double_count = 0;
        let mut single_count = 0;
        for ligand in external {
            match indexed.bond_kind(carbon, ligand) {
                Some(BondKind::Double) => {
                    double_count += 1;
                    consumed[ligand] = true;
                    if let Some(replacement) = double_replacement(indexed, ligand)? {
                        sites.push(ReplacementSite {
                            locant,
                            role: SiteRole::Double,
                            replacement,
                        });
                    }
                    consume_tail(indexed, ligand, &mut consumed);
                }
                Some(BondKind::Single) if position == 0 || position + 1 == path.len() => {
                    single_count += 1;
                    let (replacement, tail) = terminal_replacement(indexed, carbon, ligand)?;
                    consumed[ligand] = true;
                    for atom in tail {
                        consumed[atom] = true;
                    }
                    if let Some(replacement) = replacement {
                        sites.push(ReplacementSite {
                            locant,
                            role: SiteRole::TerminalAcid,
                            replacement,
                        });
                    }
                }
                _ => {
                    return Err(unsupported(
                        "polycarbonic centre has an unsupported ligand or bond order",
                    ));
                }
            }
        }
        let expected_singles = usize::from(position == 0 || position + 1 == path.len());
        if double_count != 1 || single_count != expected_singles {
            return Err(unsupported(
                "polycarbonic carbon does not have the required oxo/terminal-acid topology",
            ));
        }
    }
    if consumed.iter().any(|value| !value) {
        return Err(unsupported(
            "graph contains atoms outside the perceived polycarbonic functional parent",
        ));
    }
    Ok(sites)
}

fn bridge_replacement(
    indexed: &IndexedGraph,
    bridge: &[usize],
) -> Result<Option<Replacement>, NamingFailure> {
    if bridge.len() == 2
        && bridge
            .iter()
            .all(|&atom| indexed.atoms[atom].atomic_number == 8)
    {
        return Ok(Some(Replacement::Peroxy));
    }
    if bridge.len() != 1 {
        return Err(unsupported("unsupported expanded polycarbonic bridge"));
    }
    replacement_for_element(indexed.atoms[bridge[0]].atomic_number, true)
}

fn double_replacement(
    indexed: &IndexedGraph,
    ligand: usize,
) -> Result<Option<Replacement>, NamingFailure> {
    let atom = &indexed.atoms[ligand];
    match atom.atomic_number {
        8 => Ok(None),
        16 => Ok(Some(Replacement::Thio)),
        34 => Ok(Some(Replacement::Seleno)),
        52 => Ok(Some(Replacement::Telluro)),
        7 if indexed.adjacency[ligand].len() == 1 => Ok(Some(Replacement::Imido)),
        7 if indexed.adjacency[ligand].len() == 2
            && indexed.adjacency[ligand]
                .iter()
                .copied()
                .any(|neighbor| indexed.atoms[neighbor].atomic_number == 7) =>
        {
            Ok(Some(Replacement::Hydrazono))
        }
        _ => Err(unsupported(
            "unsupported double-bond functional replacement",
        )),
    }
}

fn terminal_replacement(
    indexed: &IndexedGraph,
    parent_carbon: usize,
    ligand: usize,
) -> Result<(Option<Replacement>, Vec<usize>), NamingFailure> {
    let atom = &indexed.atoms[ligand];
    let tails = indexed.adjacency[ligand]
        .iter()
        .copied()
        .filter(|&neighbor| neighbor != parent_carbon)
        .collect::<Vec<_>>();
    match atom.atomic_number {
        8 if tails.is_empty() => Ok((None, Vec::new())),
        8 if tails.len() == 1 && indexed.atoms[tails[0]].atomic_number == 8 => {
            Ok((Some(Replacement::Peroxy), tails))
        }
        16 => Ok((Some(Replacement::Thio), tails)),
        34 => Ok((Some(Replacement::Seleno), tails)),
        52 => Ok((Some(Replacement::Telluro), tails)),
        7 if tails.is_empty() => Ok((Some(Replacement::Amido), Vec::new())),
        7 if tails.len() == 1 && indexed.atoms[tails[0]].atomic_number == 7 => {
            let second = tails[0];
            let third = indexed.adjacency[second]
                .iter()
                .copied()
                .find(|&neighbor| neighbor != ligand && indexed.atoms[neighbor].atomic_number == 7);
            if let Some(third) = third {
                Ok((Some(Replacement::Azido), vec![second, third]))
            } else {
                Ok((Some(Replacement::Hydrazido), tails))
            }
        }
        7 if tails.len() == 1 && indexed.atoms[tails[0]].atomic_number == 6 => {
            let carbon = tails[0];
            if indexed.bond_kind(ligand, carbon) == Some(BondKind::Triple) {
                Ok((Some(Replacement::Isocyano), tails))
            } else if indexed.bond_kind(ligand, carbon) == Some(BondKind::Double) {
                let oxygen = indexed.adjacency[carbon]
                    .iter()
                    .copied()
                    .find(|&neighbor| {
                        neighbor != ligand
                            && indexed.atoms[neighbor].atomic_number == 8
                            && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Double)
                    })
                    .ok_or_else(|| unsupported("isocyanato tail lacks its terminal oxygen"))?;
                Ok((Some(Replacement::Isocyanato), vec![carbon, oxygen]))
            } else {
                Err(unsupported(
                    "unsupported nitrogen-carbon terminal replacement",
                ))
            }
        }
        9 => Ok((Some(Replacement::Fluoro), Vec::new())),
        17 => Ok((Some(Replacement::Chloro), Vec::new())),
        35 => Ok((Some(Replacement::Bromo), Vec::new())),
        53 => Ok((Some(Replacement::Iodo), Vec::new())),
        _ => Err(unsupported("unsupported terminal functional replacement")),
    }
}

fn replacement_for_element(
    atomic_number: u8,
    allow_imido: bool,
) -> Result<Option<Replacement>, NamingFailure> {
    match atomic_number {
        8 => Ok(None),
        16 => Ok(Some(Replacement::Thio)),
        34 => Ok(Some(Replacement::Seleno)),
        52 => Ok(Some(Replacement::Telluro)),
        7 if allow_imido => Ok(Some(Replacement::Imido)),
        _ => Err(unsupported("unsupported polycarbonic bridge element")),
    }
}

fn consume_tail(indexed: &IndexedGraph, root: usize, consumed: &mut [bool]) {
    for &neighbor in &indexed.adjacency[root] {
        if indexed.atoms[neighbor].atomic_number != 6 {
            consumed[neighbor] = true;
        }
    }
}

fn parse_replacement_name(name: &str) -> Result<(usize, Vec<ReplacementSite>), NamingFailure> {
    let (normalized_name, acid_symbols) = normalize_element_acid_locants(name)?;
    for &(units, parent) in RETAINED_POLYCARBONIC {
        let Some(prefix_part) = normalized_name.strip_suffix(parent) else {
            continue;
        };
        if prefix_part.is_empty() {
            return Ok((units, Vec::new()));
        }
        let total_sites = units * 2 + 1;
        for replacement in [Replacement::Thio, Replacement::Seleno, Replacement::Telluro] {
            if prefix_part
                == format!(
                    "{}{}",
                    multiplicative_prefix(total_sites),
                    replacement.prefix()
                )
            {
                let mut sites = Vec::with_capacity(total_sites);
                for locant in 1..=(units * 2 - 1) {
                    if locant % 2 == 0 {
                        sites.push(ReplacementSite {
                            locant,
                            role: SiteRole::Bridge,
                            replacement,
                        });
                    } else {
                        sites.push(ReplacementSite {
                            locant,
                            role: SiteRole::Double,
                            replacement,
                        });
                        if locant == 1 || locant == units * 2 - 1 {
                            sites.push(ReplacementSite {
                                locant,
                                role: SiteRole::TerminalAcid,
                                replacement,
                            });
                        }
                    }
                }
                return Ok((units, sites));
            }
        }
        for replacement in [
            Replacement::Amido,
            Replacement::Azido,
            Replacement::Bromo,
            Replacement::Chloro,
            Replacement::Fluoro,
            Replacement::Hydrazido,
            Replacement::Iodo,
            Replacement::Isocyanato,
            Replacement::Isocyano,
        ] {
            if prefix_part == replacement.prefix() {
                return Ok((
                    units,
                    vec![ReplacementSite {
                        locant: 1,
                        role: SiteRole::TerminalAcid,
                        replacement,
                    }],
                ));
            }
        }
        let tokens = prefix_part
            .trim_end_matches('-')
            .split('-')
            .collect::<Vec<_>>();
        if tokens.len() % 2 != 0 {
            return Err(unsupported(
                "malformed P-65.2.3 replacement prefix sequence",
            ));
        }
        let mut sites = Vec::new();
        for pair in tokens.chunks_exact(2) {
            let locants = pair[0]
                .split(',')
                .map(|value| {
                    value
                        .parse::<usize>()
                        .map_err(|_| unsupported("invalid functional-replacement locant"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let replacement = parse_prefixed_replacement(pair[1], locants.len())?;
            for locant in locants {
                let role = role_for_replacement(units, locant, replacement, &sites, &acid_symbols)?;
                sites.push(ReplacementSite {
                    locant,
                    role,
                    replacement,
                });
            }
        }
        return Ok((units, sites));
    }
    Err(unsupported("name is not a P-65.2.3 polycarbonic acid"))
}

fn normalize_element_acid_locants(
    name: &str,
) -> Result<(String, BTreeMap<usize, String>), NamingFailure> {
    if !name.ends_with("-acid") {
        return Ok((name.into(), BTreeMap::new()));
    }
    let split = name
        .rfind(' ')
        .ok_or_else(|| unsupported("malformed element-locanted acid name"))?;
    let locant_part = &name[split + 1..name.len() - "-acid".len()];
    let mut symbols = BTreeMap::new();
    for item in locant_part.split(',') {
        let digit = item
            .find(|character: char| character.is_ascii_digit())
            .ok_or_else(|| unsupported("element acid locant has no numerical position"))?;
        let symbol = &item[..digit];
        let locant = item[digit..]
            .parse::<usize>()
            .map_err(|_| unsupported("invalid element acid locant"))?;
        if !matches!(symbol, "O" | "S" | "Se" | "Te") {
            return Err(unsupported("unsupported element acid locant"));
        }
        symbols.insert(locant, symbol.into());
    }
    Ok((format!("{} acid", &name[..split]), symbols))
}

fn parse_prefixed_replacement(word: &str, count: usize) -> Result<Replacement, NamingFailure> {
    let bare = word
        .strip_prefix(multiplicative_prefix(count))
        .unwrap_or(word);
    [
        Replacement::Amido,
        Replacement::Azido,
        Replacement::Bromo,
        Replacement::Chloro,
        Replacement::Fluoro,
        Replacement::Hydrazido,
        Replacement::Hydrazono,
        Replacement::Imido,
        Replacement::Iodo,
        Replacement::Isocyanato,
        Replacement::Isocyano,
        Replacement::Peroxy,
        Replacement::Seleno,
        Replacement::Telluro,
        Replacement::Thio,
    ]
    .into_iter()
    .find(|replacement| replacement.prefix() == bare)
    .ok_or_else(|| unsupported("unknown P-65.2.3 replacement prefix"))
}

fn role_for_replacement(
    units: usize,
    locant: usize,
    replacement: Replacement,
    existing: &[ReplacementSite],
    acid_symbols: &BTreeMap<usize, String>,
) -> Result<SiteRole, NamingFailure> {
    let end = units * 2 - 1;
    if locant == 0 || locant > end {
        return Err(unsupported(
            "functional-replacement locant is outside the chain",
        ));
    }
    if locant % 2 == 0 {
        return Ok(SiteRole::Bridge);
    }
    let terminal = locant == 1 || locant == end;
    if matches!(
        replacement,
        Replacement::Amido
            | Replacement::Hydrazido
            | Replacement::Chloro
            | Replacement::Bromo
            | Replacement::Fluoro
            | Replacement::Iodo
            | Replacement::Azido
            | Replacement::Isocyano
            | Replacement::Isocyanato
            | Replacement::Peroxy
    ) {
        return terminal
            .then_some(SiteRole::TerminalAcid)
            .ok_or_else(|| unsupported("terminal replacement prefix has an internal locant"));
    }
    if existing
        .iter()
        .any(|site| site.locant == locant && site.replacement == replacement)
    {
        return Ok(SiteRole::TerminalAcid);
    }
    if is_chalcogen_replacement(replacement) {
        if let Some(symbol) = acid_symbols.get(&locant) {
            return Ok(
                if chalcogen_symbol(replacement).is_some_and(|value| value == symbol) {
                    SiteRole::TerminalAcid
                } else {
                    SiteRole::Double
                },
            );
        }
    }
    Ok(SiteRole::Double)
}

fn replacement_graph(
    units: usize,
    sites: &[ReplacementSite],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut builder = PolyBuilder::new();
    let carbons = (0..units).map(|_| builder.atom(6, 0)).collect::<Vec<_>>();
    for unit in 0..units {
        let locant = unit * 2 + 1;
        let double = site_at(sites, locant, SiteRole::Double);
        builder.double_ligand(carbons[unit], double)?;
        if unit == 0 || unit + 1 == units {
            let terminal = site_at(sites, locant, SiteRole::TerminalAcid);
            builder.terminal_ligand(carbons[unit], terminal)?;
        }
        if unit + 1 < units {
            let bridge = site_at(sites, locant + 1, SiteRole::Bridge);
            builder.bridge(carbons[unit], carbons[unit + 1], bridge)?;
        }
    }
    builder.finish()
}

fn site_at(sites: &[ReplacementSite], locant: usize, role: SiteRole) -> Option<Replacement> {
    sites
        .iter()
        .find_map(|site| (site.locant == locant && site.role == role).then_some(site.replacement))
}

struct PolyBuilder {
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
}

impl PolyBuilder {
    fn new() -> Self {
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
        }
    }

    fn atom(&mut self, atomic_number: u8, hydrogens: u8) -> usize {
        let index = self.atoms.len();
        self.atoms
            .push(atom(&format!("a{}", index + 1), atomic_number, hydrogens));
        index
    }

    fn connect(&mut self, left: usize, right: usize, kind: BondKind) {
        self.bonds.push(bond(
            &self.atoms[left].id,
            &self.atoms[right].id,
            kind,
            self.bonds.len(),
        ));
    }

    fn double_ligand(
        &mut self,
        carbon: usize,
        replacement: Option<Replacement>,
    ) -> Result<(), NamingFailure> {
        let (element, hydrogens) = match replacement {
            None => (8, 0),
            Some(Replacement::Thio) => (16, 0),
            Some(Replacement::Seleno) => (34, 0),
            Some(Replacement::Telluro) => (52, 0),
            Some(Replacement::Imido) => (7, 1),
            Some(Replacement::Hydrazono) => (7, 0),
            _ => {
                return Err(unsupported(
                    "replacement cannot occupy a double-ligand site",
                ));
            }
        };
        let ligand = self.atom(element, hydrogens);
        self.connect(carbon, ligand, BondKind::Double);
        if replacement == Some(Replacement::Hydrazono) {
            let terminal = self.atom(7, 2);
            self.connect(ligand, terminal, BondKind::Single);
        }
        Ok(())
    }

    fn terminal_ligand(
        &mut self,
        carbon: usize,
        replacement: Option<Replacement>,
    ) -> Result<(), NamingFailure> {
        let (element, hydrogens) = match replacement {
            None => (8, 1),
            Some(Replacement::Thio) => (16, 1),
            Some(Replacement::Seleno) => (34, 1),
            Some(Replacement::Telluro) => (52, 1),
            Some(Replacement::Amido) => (7, 2),
            Some(Replacement::Hydrazido) => (7, 1),
            Some(Replacement::Peroxy) => (8, 0),
            Some(Replacement::Fluoro) => (9, 0),
            Some(Replacement::Chloro) => (17, 0),
            Some(Replacement::Bromo) => (35, 0),
            Some(Replacement::Iodo) => (53, 0),
            Some(Replacement::Azido) => (7, 0),
            Some(Replacement::Isocyano) => (7, 0),
            Some(Replacement::Isocyanato) => (7, 0),
            _ => {
                return Err(unsupported(
                    "replacement cannot occupy a terminal acid site",
                ));
            }
        };
        let ligand = self.atom(element, hydrogens);
        self.connect(carbon, ligand, BondKind::Single);
        match replacement {
            Some(Replacement::Hydrazido) => {
                let terminal = self.atom(7, 2);
                self.connect(ligand, terminal, BondKind::Single);
            }
            Some(Replacement::Peroxy) => {
                let terminal = self.atom(8, 1);
                self.connect(ligand, terminal, BondKind::Single);
            }
            Some(Replacement::Azido) => {
                let middle = self.atom(7, 0);
                let terminal = self.atom(7, 0);
                self.connect(ligand, middle, BondKind::Double);
                self.connect(middle, terminal, BondKind::Double);
            }
            Some(Replacement::Isocyano) => {
                let terminal = self.atom(6, 0);
                self.connect(ligand, terminal, BondKind::Triple);
            }
            Some(Replacement::Isocyanato) => {
                let carbon = self.atom(6, 0);
                let oxygen = self.atom(8, 0);
                self.connect(ligand, carbon, BondKind::Double);
                self.connect(carbon, oxygen, BondKind::Double);
            }
            _ => {}
        }
        Ok(())
    }

    fn bridge(
        &mut self,
        left: usize,
        right: usize,
        replacement: Option<Replacement>,
    ) -> Result<(), NamingFailure> {
        if replacement == Some(Replacement::Peroxy) {
            let first = self.atom(8, 0);
            let second = self.atom(8, 0);
            self.connect(left, first, BondKind::Single);
            self.connect(first, second, BondKind::Single);
            self.connect(second, right, BondKind::Single);
            return Ok(());
        }
        let (element, hydrogens) = match replacement {
            None => (8, 0),
            Some(Replacement::Thio) => (16, 0),
            Some(Replacement::Seleno) => (34, 0),
            Some(Replacement::Telluro) => (52, 0),
            Some(Replacement::Imido) => (7, 1),
            _ => return Err(unsupported("replacement cannot occupy a bridge site")),
        };
        let bridge = self.atom(element, hydrogens);
        self.connect(left, bridge, BondKind::Single);
        self.connect(bridge, right, BondKind::Single);
        Ok(())
    }

    fn finish(self) -> Result<ChemicalGraphV1, NamingFailure> {
        let graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            components: vec![ComponentV1 {
                id: self.atoms[0].id.clone(),
                atoms: self.atoms.iter().map(|atom| atom.id.clone()).collect(),
                count: 1,
            }],
            atoms: self.atoms,
            bonds: self.bonds,
            stereo: Vec::new(),
            assumptions: Vec::new(),
        };
        graph.validate().map_err(invalid)?;
        Ok(graph)
    }
}

fn atom(id: &str, atomic_number: u8, hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    }
}

fn bond(left: &str, right: &str, kind: BondKind, index: usize) -> BondV1 {
    BondV1 {
        id: format!("b{}", index + 1),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.2.3 retained polycarbonic acid parents".into(),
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

    #[test]
    fn retained_polycarbonic_parents_are_bidirectional() {
        for &(_, name) in RETAINED_POLYCARBONIC {
            let parsed = parse_p65_2_3_polycarbonic_acid(name).unwrap();
            assert_eq!(
                name_p65_2_3_polycarbonic_acid(&parsed.graph).unwrap().name,
                name
            );
        }
    }

    #[test]
    fn p6523112_source_functional_replacements_are_bidirectional() {
        // P-65.2.3.1.2, PDF pp. 599-600. These exercise bridge, double,
        // terminal-peroxy, complete-chain, and element-locanted acid sites.
        for name in [
            "2-thiodicarbonic acid",
            "2-imidodicarbonic acid",
            "2-peroxydicarbonic acid",
            "1-imidodicarbonic acid",
            "1,3-diimidodicarbonic acid",
            "1,2,3,4,5-pentaimidotricarbonic acid",
            "1,2,3,4,5,6,7-heptaimidotetracarbonic acid",
            "1-peroxydicarbonic acid",
            "1,3-diperoxydicarbonic acid",
            "1,1,3,3-tetrathiodicarbonic acid",
            "pentathiodicarbonic acid",
            "1,3-dithiodicarbonic S1,S3-acid",
            "1,3-dithiodicarbonic O1,O3-acid",
        ] {
            let parsed = parse_p65_2_3_polycarbonic_acid(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p65_2_3_polycarbonic_acid(&parsed.graph).unwrap().name,
                name
            );
        }
    }

    #[test]
    fn p65231122_and_123_unknown_chalcogen_positions_are_not_fabricated() {
        // P-65.2.3.1.2.2-.3, PDF p. 600. The braces in the printed
        // structures are structural uncertainty, not decorative typography.
        for (name, exact_count) in [
            ("1,3-dithiodicarbonic acid", 4),
            ("[(thiocarboxy)oxy]methanethioic S-acid", 2),
            ("[(thiocarboxy)oxy]methanethioic O-acid", 2),
        ] {
            let alternatives = unknown_chalcogen_interpretations(name)
                .unwrap()
                .expect("source ambiguity must be recognized");
            assert_eq!(alternatives.len(), exact_count);
            for alternative in alternatives {
                assert_eq!(
                    name_p65_2_3_polycarbonic_acid(&alternative.graph)
                        .unwrap()
                        .name,
                    alternative.canonical_name
                );
            }
            assert!(matches!(
                parse_p65_2_3_polycarbonic_acid(name),
                Err(NamingFailure::Ambiguous { .. })
            ));
        }
    }

    #[test]
    fn p6523114_amido_and_hydrazido_prefixes_are_bidirectional() {
        // P-65.2.3.1.4, PDF pp. 600-601.
        for name in [
            "1-amido-2-thiodicarbonic acid",
            "1-hydrazido-2,4-diimidotricarbonic acid",
        ] {
            let parsed = parse_p65_2_3_polycarbonic_acid(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p65_2_3_polycarbonic_acid(&parsed.graph).unwrap().name,
                name
            );
        }
    }

    #[test]
    fn p6523113_halide_and_pseudohalide_replacements_are_bidirectional() {
        // P-65.2.3.1.3, PDF p. 600. The unlocanted chloro form uses the
        // symmetry of the two ends; the mixed example requires both locants.
        for name in [
            "chlorodicarbonic acid",
            "2-imido-1-isocyanatodicarbonic acid",
        ] {
            let parsed = parse_p65_2_3_polycarbonic_acid(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p65_2_3_polycarbonic_acid(&parsed.graph).unwrap().name,
                name
            );
        }
    }

    #[test]
    fn p6523115_derived_groups_retain_a_typed_free_valence() {
        for name in [
            "(carboxyoxy)carbonyl",
            "[(dithiocarboxy)sulfanyl]carbonothioyl",
        ] {
            let parsed = parse_p65_2_3_derived_group(name).unwrap();
            let topology = parsed.graph.free_valence_topology().unwrap();
            assert_eq!(topology.sites.len(), 1);
            assert_eq!(topology.sites[0].order, FreeValenceOrderV1::Single);
            assert_eq!(
                name_p65_2_3_derived_group(&parsed.graph).unwrap().name,
                name
            );
        }
        assert!(parse_p65_2_3_derived_group("(carboxyoxy)formyl").is_err());
        assert!(parse_p65_2_3_derived_group("[(dithiocarboxy)sulfanyl]thioformyl").is_err());
        for name in [
            "[(sulfanylcarbonothioyl)sulfanyl]carbonothioyl",
            "[sulfanyl(thiocarbonyl)sulfanyl](thiocarbonyl)",
        ] {
            let parsed = parse_p65_2_3_derived_group_systematic(name).unwrap();
            assert_eq!(
                name_p65_2_3_derived_group_systematic(&parsed.graph)
                    .unwrap()
                    .name,
                "[(sulfanylcarbonothioyl)sulfanyl]carbonothioyl"
            );
        }
        let compound =
            parse_p65_2_3_derived_group_compound("2-[(carboxyoxy)carbonyl]benzoic acid").unwrap();
        assert_eq!(
            name_p65_2_3_derived_group_compound(&compound.graph)
                .unwrap()
                .name,
            "2-[(carboxyoxy)carbonyl]benzoic acid"
        );
    }
}
