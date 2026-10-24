//! P-66.1.1.1-.2 primary carboxamides and chalcogen oxoacid amides.

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use crate::graph::{AtomV1, BondKind, BondV1, ChemicalGraphV1, IndexedGraph, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P66112ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    IncludedCarbon,
    Carboxamide,
    RetainedPin,
    RetainedGeneral,
    SystematicDisplacesRetained,
    ChalcogenOxoacid,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
    canonical: bool,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.1.1.1.1: suffix carbon belongs to an acyclic mono/diamide parent.
    pin("hexanamide", "CCCCCC(=O)N", Method::IncludedCarbon),
    pin("pentanediamide", "NC(=O)CCCC(=O)N", Method::IncludedCarbon),
    // P-66.1.1.1.1.2: >2 directly attached CONH2 groups use carboxamide.
    pin(
        "propane-1,2,3-tricarboxamide",
        "NC(=O)CC(C(=O)N)CC(=O)N",
        Method::Carboxamide,
    ),
    // P-66.1.1.1.1.3: ring, ring-system, and heterocycle attachments always use carboxamide.
    pin("phosphanecarboxamide", "PC(=O)N", Method::Carboxamide),
    pin("hydrazinecarboxamide", "NNC(=O)N", Method::Carboxamide),
    pin(
        "thiophene-2-carboxamide",
        "c1ccsc1C(=O)N",
        Method::Carboxamide,
    ),
    pin(
        "piperidine-1-carboxamide",
        "N1(CCCCC1)C(=O)N",
        Method::Carboxamide,
    ),
    // P-66.1.1.1.2.1-.2: closed retained PIN set.
    pin("acetamide", "CC(=O)N", Method::RetainedPin),
    pin("benzamide", "c1ccccc1C(=O)N", Method::RetainedPin),
    pin("oxamide", "NC(=O)C(=O)N", Method::RetainedPin),
    pin("cyanamide", "N#CN", Method::RetainedPin),
    pin("formamide", "C(=O)N", Method::RetainedPin),
    pin("carbonochloridic amide", "NC(=O)Cl", Method::RetainedPin),
    // P-66.1.1.1.2.3: these retained aromatic names are general only.
    pin(
        "benzene-1,2-dicarboxamide",
        "NC(=O)c1ccccc1C(=O)N",
        Method::Carboxamide,
    ),
    general(
        "phthalamide",
        "NC(=O)c1ccccc1C(=O)N",
        Method::RetainedGeneral,
    ),
    pin(
        "benzene-1,4-dicarboxamide",
        "NC(=O)c1ccc(C(=O)N)cc1",
        Method::Carboxamide,
    ),
    general(
        "terephthalamide",
        "NC(=O)c1ccc(C(=O)N)cc1",
        Method::RetainedGeneral,
    ),
    // P-66.1.1.1.2.4: systematic names are PINs; retained acid-derived forms
    // neither supply PINs nor permit N-substitution.
    pin(
        "prop-2-enamide",
        "C=CC(=O)N",
        Method::SystematicDisplacesRetained,
    ),
    general("acrylamide", "C=CC(=O)N", Method::RetainedGeneral),
    pin(
        "N-methylprop-2-enamide",
        "C=CC(=O)NC",
        Method::SystematicDisplacesRetained,
    ),
    pin(
        "2-hydroxypropanamide",
        "CC(O)C(=O)N",
        Method::SystematicDisplacesRetained,
    ),
    general("lactamide", "CC(O)C(=O)N", Method::RetainedGeneral),
    pin(
        "2-hydroxy-N-methylpropanamide",
        "CC(O)C(=O)NC",
        Method::SystematicDisplacesRetained,
    ),
    // P-66.1.1.2: suffix is selected by chalcogen and oxidation state.
    pin(
        "methanesulfonamide",
        "CS(=O)(=O)N",
        Method::ChalcogenOxoacid,
    ),
    pin(
        "butane-2-sulfinamide",
        "CC(S(=O)N)CC",
        Method::ChalcogenOxoacid,
    ),
    pin(
        "furan-2-seleninamide",
        "c1ccoc1[Se](=O)N",
        Method::ChalcogenOxoacid,
    ),
    pin(
        "pyrrolidine-1-sulfonamide",
        "N1(CCCC1)S(=O)(=O)N",
        Method::ChalcogenOxoacid,
    ),
];

const REJECTED: &[&str] = &[
    "1-chloroformamide",
    "N-methylacrylamide",
    "N-methyllactamide",
];

const fn source(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
    canonical: bool,
) -> SourceName {
    SourceName {
        name,
        kind,
        smiles,
        method,
        canonical,
    }
}

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    source(name, NameKind::Preferred, smiles, method, true)
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    source(name, NameKind::Systematic, smiles, method, true)
}

pub(crate) fn p66_1_1_1_2_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_1_1_1_2_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_1_1_2_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES
        .iter()
        .filter(|source| source.kind == kind && source.canonical)
    {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if kind == NameKind::Preferred {
        // P-66.1.1.2 + P-65.3: sulfur, selenium, and tellurium primary
        // amides use the same parent, attachment locant, and chalcogen
        // oxidation-state family as the corresponding oxoacid.  Replace
        // only the acid-bearing O-H site by NH2 and reuse that executable
        // parent-selection path instead of duplicating P-44/P-61 numbering.
        if let Some(name) = generated_primary_chalcogen_amide_name(graph)? {
            return Ok(generated_primary_chalcogen_amide_result(&name));
        }
        if let Some(name) = generated_polycarboxamide_name(graph)? {
            return Ok(generated_polycarboxamide_result(&name));
        }
        if let Some(name) = generated_saturated_monocycle_carboxamide_name(graph)? {
            return Ok(generated_saturated_monocycle_carboxamide_result(&name));
        }
        // P-66.1.1.1.1.3, PDF p. 638: when the primary-amide carbon lies
        // outside a ring, ring system, or heteroacyclic parent, the
        // complete parent selected for the corresponding external aldehyde is
        // retained and only `carbaldehyde` is changed to `carboxamide`.
        // P-66.1.1.1.2.1 separately retains benzamide as a substitutable PIN.
        if let Some(name) = generated_external_carboxamide_via_aldehyde_name(graph)? {
            return Ok(generated_external_carboxamide_via_aldehyde_result(&name));
        }
        if let Some(name) = generated_branched_primary_monoamide_name(graph)? {
            return Ok(generated_branched_primary_result(&name, false));
        }
        if let Some(name) = generated_branched_primary_diamide_name(graph)? {
            return Ok(generated_branched_primary_result(&name, true));
        }
        // P-66.1.1.1.1.1/P-66.1.1.1.2.1: generate unbranched primary
        // monoamides and diamides. Formamide, acetamide, and oxamide are the
        // retained preferred members; longer parents use systematic suffix
        // replacement with final-e elision.
        for acid_carbons in 1..ALKANE_ROOTS.len() {
            let candidate = linear_primary_monoamide_graph(acid_carbons)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                let name = linear_primary_monoamide_name(acid_carbons);
                return Ok(generated_primary_result(&name, false));
            }
        }
        for acid_carbons in 2..ALKANE_ROOTS.len() {
            let candidate = linear_primary_diamide_graph(acid_carbons)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                let name = linear_primary_diamide_name(acid_carbons);
                return Ok(generated_primary_result(&name, true));
            }
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-66.1.1.1-.2 primary amide",
    ))
}

pub(crate) fn parse_p66_1_1_1_2(
    name: &str,
    kind: NameKind,
) -> Result<P66112ParseResult, NamingFailure> {
    if p66_1_1_1_2_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly rejected in P-66.1.1.1.2"),
        });
    }
    if kind == NameKind::Preferred {
        if let Some(graph) = parse_generated_primary_chalcogen_amide(name)? {
            let canonical = name_with_kind(&graph, kind)?;
            if canonical.name != name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "chalcogen primary-amide name is not canonical; graph selects `{}`",
                        canonical.name
                    ),
                });
            }
            return Ok(P66112ParseResult {
                graph,
                canonical_name: canonical.name,
                decisions: canonical.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_polycarboxamide(name)? {
            let canonical = name_with_kind(&graph, kind)?;
            if canonical.name != name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "polycarboxamide name is not canonical; graph selects `{}`",
                        canonical.name
                    ),
                });
            }
            return Ok(P66112ParseResult {
                graph,
                canonical_name: canonical.name,
                decisions: canonical.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_saturated_monocycle_carboxamide(name)? {
            let canonical = name_with_kind(&graph, kind)?;
            if canonical.name != name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "saturated monocycle carboxamide is not canonical; graph selects `{}`",
                        canonical.name
                    ),
                });
            }
            return Ok(P66112ParseResult {
                graph,
                canonical_name: canonical.name,
                decisions: canonical.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_external_carboxamide_via_aldehyde_name(name)? {
            let canonical = name_with_kind(&graph, kind)?;
            if canonical.name != name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "external primary carboxamide name is not canonical; graph selects `{}`",
                        canonical.name
                    ),
                });
            }
            return Ok(P66112ParseResult {
                graph,
                canonical_name: canonical.name,
                decisions: canonical.decisions,
                kind,
            });
        }
        if let Some(acid_carbons) = parse_linear_primary_monoamide_name(name) {
            let graph = linear_primary_monoamide_graph(acid_carbons)?;
            let canonical_name = linear_primary_monoamide_name(acid_carbons);
            let named = generated_primary_result(&canonical_name, false);
            return Ok(P66112ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(acid_carbons) = parse_linear_primary_diamide_name(name) {
            let graph = linear_primary_diamide_graph(acid_carbons)?;
            let canonical_name = linear_primary_diamide_name(acid_carbons);
            let named = generated_primary_result(&canonical_name, true);
            return Ok(P66112ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_branched_primary_monoamide(name)? {
            let canonical = name_with_kind(&graph, kind)?;
            if canonical.name != name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "branched primary amide is not canonical; graph selects `{}`",
                        canonical.name
                    ),
                });
            }
            return Ok(P66112ParseResult {
                graph,
                canonical_name: canonical.name,
                decisions: canonical.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_branched_primary_diamide(name)? {
            let canonical = name_with_kind(&graph, kind)?;
            if canonical.name != name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "branched primary diamide is not canonical; graph selects `{}`",
                        canonical.name
                    ),
                });
            }
            return Ok(P66112ParseResult {
                graph,
                canonical_name: canonical.name,
                decisions: canonical.decisions,
                kind,
            });
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-66.1.1.1-.2 primary amide"))?;
    let graph = source_graph(source)?;
    let canonical = name_with_kind(&graph, kind)?;
    Ok(P66112ParseResult {
        graph,
        canonical_name: canonical.name,
        decisions: result(source).decisions,
        kind,
    })
}

fn external_carboxamide_name_from_aldehyde(name: &str) -> Option<String> {
    // P-66.1.1.1.2.1, PDF p. 638: benzamide is one of the four retained,
    // substitutable primary-amide PINs, so benzaldehyde does not become the
    // otherwise systematic `benzenecarboxamide`.
    if let Some(stem) = name.strip_suffix("benzaldehyde") {
        return Some(format!("{stem}benzamide"));
    }
    // P-66.1.1.1.1.3, PDF p. 638: an amide carbon outside the selected
    // ring, ring-system, or heteroacyclic parent is expressed by
    // changing the corresponding `carbaldehyde` ending to `carboxamide`.
    name.strip_suffix("carbaldehyde")
        .map(|stem| format!("{stem}carboxamide"))
}

fn aldehyde_name_from_external_carboxamide(name: &str) -> Option<String> {
    if let Some(stem) = name.strip_suffix("benzamide") {
        return Some(format!("{stem}benzaldehyde"));
    }
    name.strip_suffix("carboxamide")
        .map(|stem| format!("{stem}carbaldehyde"))
}

fn primary_amide_to_aldehyde_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let sites = (0..indexed.atoms.len())
        .filter_map(|nitrogen| {
            let atom = &indexed.atoms[nitrogen];
            if atom.atomic_number != 7
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
                || atom.implicit_hydrogens != 2
                || indexed.adjacency[nitrogen].len() != 1
            {
                return None;
            }
            let carbon = indexed.adjacency[nitrogen][0];
            if indexed.atoms[carbon].atomic_number != 6
                || indexed.atoms[carbon].formal_charge != 0
                || indexed.atoms[carbon].radical != RadicalState::None
                || indexed.atoms[carbon].implicit_hydrogens != 0
                || indexed.bond_kind(nitrogen, carbon) != Some(BondKind::Single)
            {
                return None;
            }
            let oxo_count = indexed.adjacency[carbon]
                .iter()
                .filter(|&&neighbor| {
                    indexed.atoms[neighbor].atomic_number == 8
                        && indexed.atoms[neighbor].formal_charge == 0
                        && indexed.atoms[neighbor].radical == RadicalState::None
                        && indexed.atoms[neighbor].implicit_hydrogens == 0
                        && indexed.adjacency[neighbor].len() == 1
                        && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Double)
                })
                .count();
            (oxo_count == 1).then_some((nitrogen, carbon))
        })
        .collect::<Vec<_>>();
    let [(nitrogen, carbon)] = sites.as_slice() else {
        return Ok(None);
    };

    let nitrogen_id = indexed.atoms[*nitrogen].id.clone();
    let carbon_id = indexed.atoms[*carbon].id.clone();
    let mut aldehyde = graph.clone();
    aldehyde.atoms.retain(|atom| atom.id != nitrogen_id);
    aldehyde
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|atom| atom == &nitrogen_id));
    for component in &mut aldehyde.components {
        component.atoms.retain(|atom| atom != &nitrogen_id);
    }
    aldehyde
        .atoms
        .iter_mut()
        .find(|atom| atom.id == carbon_id)
        .ok_or_else(|| invalid("P-66.1.1.1.1.3 amide carbon was lost"))?
        .implicit_hydrogens = 1;
    aldehyde.validate().map_err(invalid)?;
    Ok(Some(aldehyde))
}

fn aldehyde_to_primary_amide_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let sites = (0..indexed.atoms.len())
        .filter_map(|oxygen| {
            let atom = &indexed.atoms[oxygen];
            if atom.atomic_number != 8
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
                || atom.implicit_hydrogens != 0
                || indexed.adjacency[oxygen].len() != 1
            {
                return None;
            }
            let carbon = indexed.adjacency[oxygen][0];
            (indexed.atoms[carbon].atomic_number == 6
                && indexed.atoms[carbon].formal_charge == 0
                && indexed.atoms[carbon].radical == RadicalState::None
                && indexed.atoms[carbon].implicit_hydrogens == 1
                && indexed.bond_kind(oxygen, carbon) == Some(BondKind::Double))
            .then_some(carbon)
        })
        .collect::<Vec<_>>();
    let [carbon] = sites.as_slice() else {
        return Ok(None);
    };

    let carbon_id = indexed.atoms[*carbon].id.clone();
    let mut amide = graph.clone();
    amide
        .atoms
        .iter_mut()
        .find(|atom| atom.id == carbon_id)
        .ok_or_else(|| invalid("P-66.1.1.1.1.3 aldehyde carbon was lost"))?
        .implicit_hydrogens = 0;
    let nitrogen_id = unique_atom_id(&amide.atoms, "p66111-external-n");
    amide.atoms.push(AtomV1 {
        id: nitrogen_id.clone(),
        atomic_number: 7,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 2,
    });
    amide
        .components
        .iter_mut()
        .find(|component| component.atoms.iter().any(|atom| atom == &carbon_id))
        .ok_or_else(|| invalid("P-66.1.1.1.1.3 aldehyde component was lost"))?
        .atoms
        .push(nitrogen_id.clone());
    amide.bonds.push(BondV1 {
        id: unique_bond_id(&amide.bonds, "p66111-external-b"),
        atoms: [carbon_id, nitrogen_id],
        kind: BondKind::Single,
        dative_direction: None,
    });
    amide.validate().map_err(invalid)?;
    Ok(Some(amide))
}

fn generated_external_carboxamide_via_aldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let Some(aldehyde) = primary_amide_to_aldehyde_graph(graph)? else {
        return Ok(None);
    };
    let Ok(named) = super::p66_aldehydes::name_p66_6_preferred(&aldehyde) else {
        return Ok(None);
    };
    Ok(external_carboxamide_name_from_aldehyde(&named.name))
}

fn parse_generated_external_carboxamide_via_aldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(aldehyde_name) = aldehyde_name_from_external_carboxamide(name) else {
        return Ok(None);
    };
    let Ok(parsed) = super::p66_aldehydes::parse_p66_6(&aldehyde_name, NameKind::Preferred) else {
        return Ok(None);
    };
    let Some(graph) = aldehyde_to_primary_amide_graph(&parsed.graph)? else {
        return Ok(None);
    };
    let Some(canonical) = generated_external_carboxamide_via_aldehyde_name(&graph)? else {
        return Ok(None);
    };
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "noncanonical P-66.1.1.1.1.3 external primary carboxamide name; use {canonical}"
            ),
        });
    }
    Ok(Some(graph))
}

fn generated_external_carboxamide_via_aldehyde_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.1.1.1.3.external-via-aldehyde-parent".into(),
            source_section: "P-66.1.1.1.1.3/P-66.1.1.1.2.1/P-66.6.1".into(),
            summary: "identified the primary-amide carbon outside the selected parent, reused the corresponding aldehyde parent and numbering decision, and changed carbaldehyde to carboxamide or retained benzamide".into(),
        }],
        warnings: Vec::new(),
    }
}

fn unique_atom_id(atoms: &[AtomV1], base: &str) -> String {
    (1..)
        .map(|number| format!("{base}{number}"))
        .find(|candidate| atoms.iter().all(|atom| atom.id != *candidate))
        .expect("unbounded atom identifier sequence")
}

fn unique_bond_id(bonds: &[BondV1], base: &str) -> String {
    (1..)
        .map(|number| format!("{base}{number}"))
        .find(|candidate| bonds.iter().all(|bond| bond.id != *candidate))
        .expect("unbounded bond identifier sequence")
}

// P-66.1.1.2, PDF p. 640: recover the corresponding P-65.3 oxoacid by
// changing the unique terminal -NH2 ligand on S/Se/Te to -OH.  The acid
// engine then supplies the real parent and suffix-site numbering.
fn generated_primary_chalcogen_amide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut sites = Vec::new();
    for nitrogen in 0..indexed.atoms.len() {
        let atom = &indexed.atoms[nitrogen];
        if atom.atomic_number != 7
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || atom.implicit_hydrogens != 2
            || indexed.adjacency[nitrogen].len() != 1
        {
            continue;
        }
        let center = indexed.adjacency[nitrogen][0];
        if !matches!(indexed.atoms[center].atomic_number, 16 | 34 | 52)
            || indexed.bond_kind(nitrogen, center) != Some(BondKind::Single)
        {
            continue;
        }
        let oxo_count = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| {
                indexed.atoms[*neighbor].atomic_number == 8
                    && indexed.bond_kind(center, *neighbor) == Some(BondKind::Double)
                    && indexed.adjacency[*neighbor].len() == 1
            })
            .count();
        let carbon_parents = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 6)
            .count();
        if matches!(oxo_count, 1 | 2)
            && carbon_parents == 1
            && indexed.adjacency[center].len() == oxo_count + 2
        {
            sites.push(nitrogen);
        }
    }
    if sites.is_empty() {
        return Ok(None);
    }
    if sites.len() != 1 {
        return Err(unsupported(
            "P-66.1.1.2 graph has more than one candidate primary chalcogen-amide suffix site",
        ));
    }
    let mut acid = graph.clone();
    let ligand = &mut acid.atoms[sites[0]];
    ligand.atomic_number = 8;
    ligand.implicit_hydrogens = 1;
    let acid_name = super::p65_chalcogen_acids::name_p65_3_1_chalcogen_acid(&acid)?.name;
    Ok(Some(chalcogen_acid_name_to_amide(&acid_name)?))
}

fn chalcogen_acid_name_to_amide(name: &str) -> Result<String, NamingFailure> {
    for (acid, amide) in [
        ("sulfonic acid", "sulfonamide"),
        ("sulfinic acid", "sulfinamide"),
        ("selenonic acid", "selenonamide"),
        ("seleninic acid", "seleninamide"),
        ("telluronic acid", "telluronamide"),
        ("tellurinic acid", "tellurinamide"),
    ] {
        if let Some(parent) = name.strip_suffix(acid) {
            return Ok(format!("{parent}{amide}"));
        }
    }
    Err(unsupported(
        "corresponding P-65.3 acid has no P-66.1.1.2 preselected amide suffix",
    ))
}

fn chalcogen_amide_name_to_acid(name: &str) -> Option<String> {
    for (amide, acid) in [
        ("sulfonamide", "sulfonic acid"),
        ("sulfinamide", "sulfinic acid"),
        ("selenonamide", "selenonic acid"),
        ("seleninamide", "seleninic acid"),
        ("telluronamide", "telluronic acid"),
        ("tellurinamide", "tellurinic acid"),
    ] {
        if let Some(parent) = name.strip_suffix(amide) {
            return Some(format!("{parent}{acid}"));
        }
    }
    None
}

fn parse_generated_primary_chalcogen_amide(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(acid_name) = chalcogen_amide_name_to_acid(name) else {
        return Ok(None);
    };
    let Ok(parsed) = super::p65_chalcogen_acids::parse_p65_3_1_chalcogen_acid(&acid_name) else {
        return Ok(None);
    };
    let mut graph = parsed.graph;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let acid_ligands = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(oxygen, atom)| {
            if atom.atomic_number != 8
                || atom.implicit_hydrogens != 1
                || indexed.adjacency[oxygen].len() != 1
            {
                return None;
            }
            let center = indexed.adjacency[oxygen][0];
            (matches!(indexed.atoms[center].atomic_number, 16 | 34 | 52)
                && indexed.bond_kind(oxygen, center) == Some(BondKind::Single))
            .then_some(oxygen)
        })
        .collect::<Vec<_>>();
    if acid_ligands.len() != 1 {
        return Err(invalid(
            "P-65.3 corresponding acid lacks one unique chalcogen-bound hydroxy ligand",
        ));
    }
    let ligand = &mut graph.atoms[acid_ligands[0]];
    ligand.atomic_number = 7;
    ligand.implicit_hydrogens = 2;
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

fn generated_primary_chalcogen_amide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.1.2.generated-chalcogen-primary-amide".into(),
            source_section: "P-66.1.1.2/P-65.3/P-61.1/P-44".into(),
            summary: "selected the preselected S/Se/Te amide suffix from the chalcogen and oxo count while reusing the corresponding oxoacid parent and suffix-site numbering".into(),
        }],
        warnings: Vec::new(),
    }
}

// P-66.1.1.1.1.2 + P-44.1.1: three or more primary carboxamide groups
// directly attached to an unbranched carbon parent are all cited by the
// multiplied `carboxamide` suffix. Their attachment atoms form the principal
// suffix-site multiset used for parent direction and lowest locants.
fn generated_polycarboxamide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut groups = Vec::new();
    for (carbonyl, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let oxygen = indexed.adjacency[carbonyl]
            .iter()
            .copied()
            .find(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 8
                    && indexed.bond_kind(carbonyl, neighbor) == Some(BondKind::Double)
                    && indexed.adjacency[neighbor].len() == 1
            });
        let nitrogen = indexed.adjacency[carbonyl]
            .iter()
            .copied()
            .find(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 7
                    && indexed.bond_kind(carbonyl, neighbor) == Some(BondKind::Single)
                    && indexed.adjacency[neighbor].len() == 1
                    && indexed.atoms[neighbor].implicit_hydrogens == 2
            });
        let parent = indexed.adjacency[carbonyl]
            .iter()
            .copied()
            .find(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 6
                    && indexed.bond_kind(carbonyl, neighbor) == Some(BondKind::Single)
            });
        if let (Some(oxygen), Some(nitrogen), Some(parent)) = (oxygen, nitrogen, parent)
            && indexed.adjacency[carbonyl].len() == 3
        {
            groups.push((carbonyl, oxygen, nitrogen, parent));
        }
    }
    if groups.len() < 3 || groups.len() >= MULTIPLIERS.len() {
        return Ok(None);
    }
    let group_atoms = groups
        .iter()
        .flat_map(|(carbonyl, oxygen, nitrogen, _)| [*carbonyl, *oxygen, *nitrogen])
        .collect::<std::collections::HashSet<_>>();
    if indexed
        .atoms
        .iter()
        .enumerate()
        .any(|(index, atom)| !group_atoms.contains(&index) && atom.atomic_number != 6)
    {
        return Ok(None);
    }
    let remove_ids = group_atoms
        .iter()
        .map(|index| indexed.atoms[*index].id.clone())
        .collect::<Vec<_>>();
    let attachment_ids = groups
        .iter()
        .map(|(_, _, _, parent)| indexed.atoms[*parent].id.clone())
        .collect::<Vec<_>>();
    let mut parent = graph.clone();
    parent
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|id| remove_ids.contains(id)));
    parent.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    for component in &mut parent.components {
        component.atoms.retain(|id| !remove_ids.contains(id));
    }
    for attachment_id in &attachment_ids {
        let atom = parent
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *attachment_id)
            .ok_or_else(|| invalid("polycarboxamide attachment atom was lost from its parent"))?;
        atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_add(1);
    }
    parent.validate().map_err(invalid)?;
    let parent_indexed = IndexedGraph::from_chemical_graph(&parent).map_err(invalid)?;
    if parent.bonds.len() + 1 != parent.atoms.len()
        || parent
            .bonds
            .iter()
            .any(|bond| bond.kind != BondKind::Single)
        || parent_indexed
            .adjacency
            .iter()
            .any(|neighbors| neighbors.len() > 2)
    {
        return Ok(None);
    }
    let (parent_name, locants) =
        super::alkane::alkane_parent_with_principal_suffixes(&parent, &attachment_ids)?;
    let multiplier = MULTIPLIERS[groups.len()];
    let locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    Ok(Some(format!(
        "{parent_name}-{locants}-{multiplier}carboxamide"
    )))
}

fn parse_generated_polycarboxamide(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((count, stem)) = (3..MULTIPLIERS.len()).find_map(|count| {
        name.strip_suffix(&format!("{}carboxamide", MULTIPLIERS[count]))
            .map(|stem| (count, stem))
    }) else {
        return Ok(None);
    };
    let Some(without_dash) = stem.strip_suffix('-') else {
        return Ok(None);
    };
    let Some((parent_name, locant_text)) = without_dash.rsplit_once('-') else {
        return Ok(None);
    };
    let locants = locant_text
        .split(',')
        .map(|value| {
            value
                .parse::<usize>()
                .map_err(|_| invalid("invalid carboxamide locant"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if locants.len() != count {
        return Ok(None);
    }
    let Ok(parsed) = super::parse_hydrocarbon_name(parent_name) else {
        return Ok(None);
    };
    let mut graph = parsed.graph;
    if graph.atoms.iter().any(|atom| atom.atomic_number != 6)
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
        || graph.bonds.len() + 1 != graph.atoms.len()
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    if indexed
        .adjacency
        .iter()
        .any(|neighbors| neighbors.len() > 2)
    {
        return Ok(None);
    }
    for locant in locants {
        let parent_atom = locant.saturating_sub(1);
        if parent_atom >= graph.atoms.len() || graph.atoms[parent_atom].implicit_hydrogens == 0 {
            return Ok(None);
        }
        graph.atoms[parent_atom].implicit_hydrogens -= 1;
        let carbonyl = push_amide_atom(&mut graph, 6, 0);
        let oxygen = push_amide_atom(&mut graph, 8, 0);
        let nitrogen = push_amide_atom(&mut graph, 7, 2);
        push_amide_bond(&mut graph, parent_atom, carbonyl, BondKind::Single);
        push_amide_bond(&mut graph, carbonyl, oxygen, BondKind::Double);
        push_amide_bond(&mut graph, carbonyl, nitrogen, BondKind::Single);
    }
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

fn generated_polycarboxamide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.1.1.1.2.generated-polycarboxamide".into(),
            source_section: "P-66.1.1.1.1.2/P-44.1.1/P-61.1".into(),
            summary: "selected an unbranched parent carrying more than two primary amide-carbon attachments and cited their locants with a multiplicative carboxamide suffix".into(),
        }],
        warnings: Vec::new(),
    }
}

// P-66.1.1.1.1.3/P-14.4: an amide carbon outside a saturated carbon ring is
// expressed by `carboxamide`. For two or more groups, enumerate every ring
// origin and direction and choose the lowest suffix-locant set.
fn generated_saturated_monocycle_carboxamide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut groups = Vec::new();
    for (carbonyl, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let oxygen = indexed.adjacency[carbonyl]
            .iter()
            .copied()
            .find(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 8
                    && indexed.bond_kind(carbonyl, neighbor) == Some(BondKind::Double)
                    && indexed.adjacency[neighbor].len() == 1
            });
        let nitrogen = indexed.adjacency[carbonyl]
            .iter()
            .copied()
            .find(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 7
                    && indexed.bond_kind(carbonyl, neighbor) == Some(BondKind::Single)
                    && indexed.adjacency[neighbor].len() == 1
                    && indexed.atoms[neighbor].implicit_hydrogens == 2
            });
        let parent = indexed.adjacency[carbonyl]
            .iter()
            .copied()
            .find(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 6
                    && indexed.bond_kind(carbonyl, neighbor) == Some(BondKind::Single)
            });
        if let (Some(oxygen), Some(nitrogen), Some(parent)) = (oxygen, nitrogen, parent)
            && indexed.adjacency[carbonyl].len() == 3
        {
            groups.push((carbonyl, oxygen, nitrogen, parent));
        }
    }
    if groups.is_empty() || groups.len() >= MULTIPLIERS.len() {
        return Ok(None);
    }
    let group_atoms = groups
        .iter()
        .flat_map(|(carbonyl, oxygen, nitrogen, _)| [*carbonyl, *oxygen, *nitrogen])
        .collect::<std::collections::HashSet<_>>();
    if indexed
        .atoms
        .iter()
        .enumerate()
        .any(|(index, atom)| !group_atoms.contains(&index) && atom.atomic_number != 6)
    {
        return Ok(None);
    }
    let remove_ids = group_atoms
        .iter()
        .map(|index| indexed.atoms[*index].id.clone())
        .collect::<Vec<_>>();
    let attachment_ids = groups
        .iter()
        .map(|(_, _, _, parent)| indexed.atoms[*parent].id.clone())
        .collect::<Vec<_>>();
    let mut parent = graph.clone();
    parent
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|id| remove_ids.contains(id)));
    parent.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    for component in &mut parent.components {
        component.atoms.retain(|id| !remove_ids.contains(id));
    }
    for attachment_id in &attachment_ids {
        let atom = parent
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *attachment_id)
            .ok_or_else(|| invalid("ring carboxamide attachment atom was lost"))?;
        atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_add(1);
    }
    parent.validate().map_err(invalid)?;
    let parent_indexed = IndexedGraph::from_chemical_graph(&parent).map_err(invalid)?;
    if parent.atoms.len() < 3
        || parent.bonds.len() != parent.atoms.len()
        || parent
            .bonds
            .iter()
            .any(|bond| bond.kind != BondKind::Single)
        || parent_indexed
            .adjacency
            .iter()
            .any(|neighbors| neighbors.len() != 2)
    {
        return Ok(None);
    }
    let parent_name = super::name_hydrocarbon(&parent)?.name;
    let locants = lowest_monocycle_suffix_locants(&parent_indexed, &attachment_ids)?;
    if groups.len() == 1 {
        return Ok(Some(format!("{parent_name}carboxamide")));
    }
    let locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    Ok(Some(format!(
        "{parent_name}-{locants}-{}carboxamide",
        MULTIPLIERS[groups.len()]
    )))
}

fn lowest_monocycle_suffix_locants(
    indexed: &IndexedGraph,
    attachment_ids: &[String],
) -> Result<Vec<usize>, NamingFailure> {
    let attachments = attachment_ids
        .iter()
        .map(|id| {
            indexed
                .atoms
                .iter()
                .position(|atom| atom.id == *id)
                .ok_or_else(|| invalid("ring suffix attachment atom is absent"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut base = vec![0usize];
    let mut previous = None;
    while base.len() < indexed.atoms.len() {
        let current = *base.last().expect("cycle traversal starts at atom zero");
        let next = indexed.adjacency[current]
            .iter()
            .copied()
            .find(|neighbor| Some(*neighbor) != previous && !base.contains(neighbor))
            .or_else(|| {
                indexed.adjacency[current]
                    .iter()
                    .copied()
                    .find(|neighbor| Some(*neighbor) != previous && *neighbor == 0)
            });
        let Some(next) = next else {
            return Err(invalid("saturated monocycle traversal did not close"));
        };
        if next == 0 {
            break;
        }
        previous = Some(current);
        base.push(next);
    }
    if base.len() != indexed.atoms.len() {
        return Err(invalid("saturated monocycle traversal omitted atoms"));
    }
    let mut best: Option<Vec<usize>> = None;
    for reverse in [false, true] {
        let mut order = base.clone();
        if reverse {
            order.reverse();
        }
        for shift in 0..order.len() {
            let rotated = order[shift..]
                .iter()
                .chain(order[..shift].iter())
                .copied()
                .collect::<Vec<_>>();
            let mut locants = attachments
                .iter()
                .map(|atom| {
                    rotated
                        .iter()
                        .position(|candidate| candidate == atom)
                        .expect("attachment belongs to ring")
                        + 1
                })
                .collect::<Vec<_>>();
            locants.sort_unstable();
            if best.as_ref().is_none_or(|current| locants < *current) {
                best = Some(locants);
            }
        }
    }
    best.ok_or_else(|| invalid("no saturated monocycle numbering candidate"))
}

fn parse_generated_saturated_monocycle_carboxamide(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let parsed = (2..MULTIPLIERS.len())
        .find_map(|count| {
            let stem = name.strip_suffix(&format!("{}carboxamide", MULTIPLIERS[count]))?;
            let without_dash = stem.strip_suffix('-')?;
            let (parent_name, locant_text) = without_dash.rsplit_once('-')?;
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .ok()?;
            (locants.len() == count).then_some((parent_name, locants))
        })
        .or_else(|| {
            let parent_name = name.strip_suffix("carboxamide")?;
            (!parent_name.ends_with('-')).then_some((parent_name, vec![1usize]))
        });
    let Some((parent_name, locants)) = parsed else {
        return Ok(None);
    };
    let Ok(parsed_parent) = super::parse_hydrocarbon_name(parent_name) else {
        return Ok(None);
    };
    let mut graph = parsed_parent.graph;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    if graph.atoms.len() < 3
        || graph.bonds.len() != graph.atoms.len()
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
        || indexed
            .adjacency
            .iter()
            .any(|neighbors| neighbors.len() != 2)
    {
        return Ok(None);
    }
    for locant in locants {
        let parent_atom = locant.saturating_sub(1);
        if parent_atom >= graph.atoms.len() || graph.atoms[parent_atom].implicit_hydrogens == 0 {
            return Ok(None);
        }
        graph.atoms[parent_atom].implicit_hydrogens -= 1;
        let carbonyl = push_amide_atom(&mut graph, 6, 0);
        let oxygen = push_amide_atom(&mut graph, 8, 0);
        let nitrogen = push_amide_atom(&mut graph, 7, 2);
        push_amide_bond(&mut graph, parent_atom, carbonyl, BondKind::Single);
        push_amide_bond(&mut graph, carbonyl, oxygen, BondKind::Double);
        push_amide_bond(&mut graph, carbonyl, nitrogen, BondKind::Single);
    }
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

fn generated_saturated_monocycle_carboxamide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.1.1.1.3.saturated-monocycle".into(),
            source_section: "P-66.1.1.1.1.3/P-14.4/P-44.2".into(),
            summary: "used carboxamide for primary amide carbons outside a saturated carbon ring and selected the lowest suffix-attachment locant set over all ring origins and directions".into(),
        }],
        warnings: Vec::new(),
    }
}

// P-66.1.1.1.1.1 + P-44.1.1/P-61.1: recognize one unsubstituted primary
// amide whose carbonyl carbon belongs to a saturated acyclic carbon parent.
// The carbonyl carbon is converted back to its parent-hydride carbon only for
// chain selection; the nomenclature result remains attached to the real graph.
fn generated_branched_primary_monoamide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut sites = Vec::new();
    for (carbon, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 6 || atom.formal_charge != 0 || atom.radical != RadicalState::None
        {
            continue;
        }
        let oxygens = indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 8
                    && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Double)
                    && indexed.adjacency[neighbor].len() == 1
            })
            .collect::<Vec<_>>();
        let nitrogens = indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 7
                    && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Single)
                    && indexed.adjacency[neighbor].len() == 1
                    && indexed.atoms[neighbor].implicit_hydrogens == 2
            })
            .collect::<Vec<_>>();
        if oxygens.len() == 1 && nitrogens.len() == 1 {
            sites.push((carbon, oxygens[0], nitrogens[0]));
        }
    }
    if sites.len() != 1 {
        return Ok(None);
    }
    let (carbonyl, oxygen, nitrogen) = sites[0];
    if indexed
        .atoms
        .iter()
        .enumerate()
        .any(|(index, atom)| index != oxygen && index != nitrogen && atom.atomic_number != 6)
    {
        return Ok(None);
    }
    let carbonyl_id = indexed.atoms[carbonyl].id.clone();
    let remove_ids = [
        indexed.atoms[oxygen].id.clone(),
        indexed.atoms[nitrogen].id.clone(),
    ];
    let mut parent = graph.clone();
    parent
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|id| remove_ids.contains(id)));
    parent.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    for component in &mut parent.components {
        component.atoms.retain(|id| !remove_ids.contains(id));
    }
    let parent_indexed = IndexedGraph::from_chemical_graph(&parent).map_err(invalid)?;
    let carbonyl_parent_index = parent_indexed
        .atoms
        .iter()
        .position(|atom| atom.id == carbonyl_id)
        .ok_or_else(|| invalid("amide carbonyl carbon was lost from its parent"))?;
    let carbon_neighbors = parent_indexed.adjacency[carbonyl_parent_index].len();
    if carbon_neighbors > 1 {
        return Ok(None);
    }
    if let Some(atom) = parent.atoms.iter_mut().find(|atom| atom.id == carbonyl_id) {
        atom.implicit_hydrogens = (4usize.saturating_sub(carbon_neighbors)) as u8;
    }
    parent.validate().map_err(invalid)?;
    let (parent_name, locant) =
        super::alkane::alkane_parent_with_principal_suffix(&parent, &carbonyl_id)?;
    if locant != 1 || !parent_name.contains('-') {
        return Ok(None);
    }
    let Some(stem) = parent_name.strip_suffix('e') else {
        return Ok(None);
    };
    Ok(Some(format!("{stem}amide")))
}

// P-66.1.1.1.1.1 inverse: parse the parent in its suffix-controlled written
// direction, then replace the three terminal hydrogens at parent locant 1 by
// =O and -NH2. Full-name regeneration performs the canonicality check.
fn parse_generated_branched_primary_monoamide(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if !name.contains('-') || name.ends_with("diamide") || name.ends_with("carboxamide") {
        return Ok(None);
    }
    let Some(stem) = name.strip_suffix("amide") else {
        return Ok(None);
    };
    let parent_name = format!("{stem}e");
    let Ok(mut graph) = super::parser::parse_hydrocarbon_parent_before_suffix(&parent_name) else {
        return Ok(None);
    };
    if graph.atoms.iter().any(|atom| atom.atomic_number != 6)
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
        || graph.bonds.len() + 1 != graph.atoms.len()
    {
        return Ok(None);
    }
    let Some(carbonyl) = graph.atoms.iter().position(|atom| atom.atomic_number == 6) else {
        return Ok(None);
    };
    if graph.atoms[carbonyl].implicit_hydrogens < 3 {
        return Ok(None);
    }
    graph.atoms[carbonyl].implicit_hydrogens = 0;
    let oxygen = push_amide_atom(&mut graph, 8, 0);
    let nitrogen = push_amide_atom(&mut graph, 7, 2);
    push_amide_bond(&mut graph, carbonyl, oxygen, BondKind::Double);
    push_amide_bond(&mut graph, carbonyl, nitrogen, BondKind::Single);
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

// P-66.1.1.1.1.1 + P-44.1.1: for a primary diamide, both carbonyl
// carbons must be retained on the selected acyclic parent before chain length
// or prefix criteria are considered.
fn generated_branched_primary_diamide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut sites = Vec::new();
    for (carbon, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let oxygen = indexed.adjacency[carbon].iter().copied().find(|&neighbor| {
            indexed.atoms[neighbor].atomic_number == 8
                && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Double)
                && indexed.adjacency[neighbor].len() == 1
        });
        let nitrogen = indexed.adjacency[carbon].iter().copied().find(|&neighbor| {
            indexed.atoms[neighbor].atomic_number == 7
                && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Single)
                && indexed.adjacency[neighbor].len() == 1
                && indexed.atoms[neighbor].implicit_hydrogens == 2
        });
        if let (Some(oxygen), Some(nitrogen)) = (oxygen, nitrogen) {
            sites.push((carbon, oxygen, nitrogen));
        }
    }
    if sites.len() != 2 {
        return Ok(None);
    }
    let remove_ids = sites
        .iter()
        .flat_map(|(_, oxygen, nitrogen)| {
            [
                indexed.atoms[*oxygen].id.clone(),
                indexed.atoms[*nitrogen].id.clone(),
            ]
        })
        .collect::<Vec<_>>();
    if indexed.atoms.iter().enumerate().any(|(index, atom)| {
        atom.atomic_number != 6
            && !sites
                .iter()
                .any(|(_, oxygen, nitrogen)| index == *oxygen || index == *nitrogen)
    }) {
        return Ok(None);
    }
    let carbonyl_ids = sites
        .iter()
        .map(|(carbon, _, _)| indexed.atoms[*carbon].id.clone())
        .collect::<Vec<_>>();
    let mut parent = graph.clone();
    parent
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|id| remove_ids.contains(id)));
    parent.atoms.retain(|atom| !remove_ids.contains(&atom.id));
    for component in &mut parent.components {
        component.atoms.retain(|id| !remove_ids.contains(id));
    }
    let parent_indexed = IndexedGraph::from_chemical_graph(&parent).map_err(invalid)?;
    for carbonyl_id in &carbonyl_ids {
        let index = parent_indexed
            .atoms
            .iter()
            .position(|atom| atom.id == *carbonyl_id)
            .ok_or_else(|| invalid("diamide carbonyl carbon was lost from its parent"))?;
        let carbon_neighbors = parent_indexed.adjacency[index].len();
        if carbon_neighbors > 1 {
            return Ok(None);
        }
        if let Some(atom) = parent.atoms.iter_mut().find(|atom| atom.id == *carbonyl_id) {
            atom.implicit_hydrogens = (4usize.saturating_sub(carbon_neighbors)) as u8;
        }
    }
    parent.validate().map_err(invalid)?;
    let (parent_name, locants) =
        super::alkane::alkane_parent_with_principal_suffixes(&parent, &carbonyl_ids)?;
    if locants.first() != Some(&1) || !parent_name.contains('-') {
        return Ok(None);
    }
    // P-66.1.1.1.1.1: `di` multiplies the suffix `amide`; unlike the
    // monoamide form, the parent final e is retained before `diamide`.
    Ok(Some(format!("{parent_name}diamide")))
}

fn parse_generated_branched_primary_diamide(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if !name.contains('-') || name.ends_with("carboxamide") {
        return Ok(None);
    }
    let Some(stem) = name.strip_suffix("diamide") else {
        return Ok(None);
    };
    let parent_name = stem.to_owned();
    let Ok(ast) = super::parser::parse_hydrocarbon_ast(&parent_name) else {
        return Ok(None);
    };
    let super::parser::EnglishHydrocarbonParentAst::Acyclic { carbons } = ast.parent else {
        return Ok(None);
    };
    let Ok(mut graph) = super::parser::parse_hydrocarbon_parent_before_suffix(&parent_name) else {
        return Ok(None);
    };
    if carbons < 2 || graph.atoms.len() < carbons {
        return Ok(None);
    }
    for carbonyl in [0, carbons - 1] {
        if graph.atoms[carbonyl].atomic_number != 6 || graph.atoms[carbonyl].implicit_hydrogens < 3
        {
            return Ok(None);
        }
        graph.atoms[carbonyl].implicit_hydrogens = 0;
        let oxygen = push_amide_atom(&mut graph, 8, 0);
        let nitrogen = push_amide_atom(&mut graph, 7, 2);
        push_amide_bond(&mut graph, carbonyl, oxygen, BondKind::Double);
        push_amide_bond(&mut graph, carbonyl, nitrogen, BondKind::Single);
    }
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

fn generated_branched_primary_result(name: &str, diamide: bool) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if diamide {
                "en.iupac2013.p66.1.1.1.1.1.branched-diamide"
            } else {
                "en.iupac2013.p66.1.1.1.1.1.branched-monoamide"
            }
            .into(),
            source_section: "P-66.1.1.1.1.1/P-44.1.1/P-61.1".into(),
            summary: if diamide {
                "included both primary-amide carbonyl carbons in the selected branched acyclic parent and replaced the parent final e by diamide"
            } else {
                "included the primary-amide carbonyl carbon in the selected branched acyclic parent and replaced the parent final e by amide"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn push_amide_atom(graph: &mut ChemicalGraphV1, atomic_number: u8, hydrogens: u8) -> usize {
    let index = graph.atoms.len();
    let id = format!("p66111-a{}", index + 1);
    graph.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    });
    graph.components[0].atoms.push(id);
    index
}

fn push_amide_bond(graph: &mut ChemicalGraphV1, left: usize, right: usize, kind: BondKind) {
    graph.bonds.push(BondV1 {
        id: format!("p66111-b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[left].id.clone(), graph.atoms[right].id.clone()],
        kind,
        dative_direction: None,
    });
}

pub(crate) fn linear_primary_monoamide_name(acid_carbons: usize) -> String {
    match acid_carbons {
        1 => "formamide".into(),
        2 => "acetamide".into(),
        count => format!("{}anamide", ALKANE_ROOTS[count]),
    }
}

pub(crate) fn parse_linear_primary_monoamide_name(name: &str) -> Option<usize> {
    match name {
        "formamide" => Some(1),
        "acetamide" => Some(2),
        _ => {
            let root = name.strip_suffix("anamide")?;
            ALKANE_ROOTS
                .iter()
                .position(|candidate| *candidate == root)
                .filter(|count| *count >= 3)
        }
    }
}

fn linear_primary_diamide_name(acid_carbons: usize) -> String {
    match acid_carbons {
        2 => "oxamide".into(),
        count => format!("{}anediamide", ALKANE_ROOTS[count]),
    }
}

fn parse_linear_primary_diamide_name(name: &str) -> Option<usize> {
    if name == "oxamide" {
        return Some(2);
    }
    let root = name.strip_suffix("anediamide")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 3)
}

fn linear_primary_monoamide_graph(acid_carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{}(=O)N", "C".repeat(acid_carbons))).map_err(invalid)
}

fn linear_primary_diamide_graph(acid_carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("NC(=O){}C(=O)N", "C".repeat(acid_carbons - 2)))
        .map_err(invalid)
}

fn generated_primary_result(name: &str, diamide: bool) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if diamide {
                "en.iupac2013.p66.1.1.1.1.1.linear-diamide.generated"
            } else {
                "en.iupac2013.p66.1.1.1.1.1.linear-monoamide.generated"
            }
            .into(),
            source_section: if matches!(name, "formamide" | "acetamide" | "oxamide") {
                "P-66.1.1.1.1.1/P-66.1.1.1.2.1"
            } else {
                "P-66.1.1.1.1.1"
            }
            .into(),
            summary: if diamide {
                "included both terminal carbonyl carbons in the unbranched parent and used the multiplicative suffix diamide, with oxamide retained for the C2 member"
            } else {
                "included the terminal carbonyl carbon in the unbranched parent, elided the final e before amide, and retained formamide or acetamide where prescribed"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::IncludedCarbon => (
            "P-66.1.1.1.1.1",
            "included-carbon",
            "included the amide carbon in an acyclic parent, elided final e before amide, and used the multiplicative di prefix where required",
        ),
        Method::Carboxamide => (
            "P-66.1.1.1.1.2-.3",
            "carboxamide",
            "used carboxamide because there are more than two directly attached amide groups or because the amide carbon lies outside a ring or heterocyclic parent",
        ),
        Method::RetainedPin => (
            "P-66.1.1.1.2.1-.2",
            "retained-pin",
            "selected a member of the closed substitutable retained primary-amide PIN set",
        ),
        Method::RetainedGeneral => (
            "P-66.1.1.1.2.3-.4",
            "retained-general",
            "recognized a retained acid-derived amide name as general nomenclature while preserving the systematic preferred name",
        ),
        Method::SystematicDisplacesRetained => (
            "P-66.1.1.1.2.4",
            "systematic-displaces-retained",
            "used the systematic amide PIN because the retained acid-derived amide is general-only and cannot serve as an N-substitution parent",
        ),
        Method::ChalcogenOxoacid => (
            "P-66.1.1.2",
            "chalcogen-oxoacid",
            "selected the preselected sulfonamide, sulfinamide, seleninamide, or related suffix from the chalcogen and oxidation state",
        ),
    };
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.p66.1.1.{method}"),
        source_section: section.into(),
        summary: summary.into(),
    }];
    if source.name == "phosphanecarboxamide" {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p68.3.2.3.1".into(),
            source_section: "P-68.3.2.3.1".into(),
            summary: "used the P-68 phosphanecarboxamide suffix construction while P-66.1.1.1.1.3 determines the carboxamide characteristic-group route".into(),
        });
    }
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.1.1-.2 primary amides".into(),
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
    fn every_reviewed_source_name_has_a_valid_graph_route() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_1_1_2(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
    }

    #[test]
    fn unbranched_primary_monoamides_and_diamides_are_generated() {
        for name in [
            "propanamide",
            "butanamide",
            "decanamide",
            "propanediamide",
            "butanediamide",
            "hexanediamide",
        ] {
            let parsed = parse_p66_1_1_1_2(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p66_1_1_1_2_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
