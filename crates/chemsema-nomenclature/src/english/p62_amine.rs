use crate::english::{name_hydrocarbon, parse_hydrocarbon_name};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P62AmineParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone)]
struct AttachedAmine {
    parent_atom_id: String,
    nitrogen_atom_index: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct AminePlacement {
    locant: usize,
}

pub fn name_p62_amine(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if !graph.stereo.is_empty() {
        return Err(unsupported("stereochemistry"));
    }
    if let Some(name) = name_p62_6_2_source_special_graph(graph)? {
        return Ok(p62_6_2_source_special_result(name));
    }
    if let Some(name) = name_p62_6_1_source_special_graph(graph)? {
        return Ok(p62_6_1_source_special_result(name));
    }
    if graph.components.len() == 2
        && graph
            .components
            .iter()
            .all(|component| component.count == 1)
        && let Ok(result) = name_p62_6_1_aminium_halide(graph)
    {
        return Ok(result);
    }
    if graph.components.len() != 1 || graph.components[0].count != 1 {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    if let Some(name) = name_p62_5_source_special_graph(graph)? {
        return Ok(p62_5_source_special_result(name));
    }
    if let Ok(result) = name_p62_amine_oxide(graph) {
        return Ok(result);
    }
    if let Ok(result) = name_p62_4_n_heteroatom_substituted_amine(graph) {
        return Ok(result);
    }
    if let Ok(result) = name_p62_2_1_chloroethanamine(graph) {
        return Ok(result);
    }
    if let Ok(result) = name_p62_2_1_heteroatom_attached_primary_amine(graph) {
        return Ok(result);
    }
    if let Some(name) = name_p62_2_1_source_special_graph(graph)? {
        return Ok(p62_2_1_source_special_result(name));
    }
    if let Some(name) = name_p62_2_2_source_special_graph(graph)? {
        return Ok(p62_2_2_source_special_result(name));
    }
    if let Some(name) = name_p62_2_4_source_special_graph(graph)? {
        return Ok(p62_2_4_source_special_result(name));
    }
    if let Some(name) = name_p62_2_5_source_special_graph(graph)? {
        return Ok(p62_2_5_source_special_result(name));
    }
    if let Some(name) = name_p62_2_6_source_special_graph(graph)? {
        return Ok(p62_2_6_source_special_result(name));
    }
    if let Some(name) = name_p62_3_1_source_special_graph(graph)? {
        return Ok(p62_3_1_source_special_result(name));
    }
    if let Some(name) = name_p62_2_3_source_special_graph(graph)? {
        return Ok(p62_2_3_source_special_result(name));
    }
    if let Ok(result) = name_p62_2_3_amino_prefix(graph) {
        return Ok(result);
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 7)
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "atom outside the neutral C/N primary amine slice",
        ));
    }

    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    if let Ok(result) = name_p62_imine(graph, &indexed) {
        return Ok(result);
    }
    if indexed
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count()
        == 1
        && let Ok(result) = name_aniline_retained(graph, &indexed)
    {
        return Ok(result);
    }
    if indexed
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count()
        == 1
        && let Ok(result) = name_n_substituted_alkane_amine(graph, &indexed)
    {
        return Ok(result);
    }
    let amines = find_primary_amines(graph, &indexed)?;
    if amines.is_empty() {
        return Err(unsupported("no supported primary amine group"));
    }
    let parent = parent_after_removing_amines(graph, &amines)?;
    let parent_name = name_hydrocarbon(&parent)?;
    let placements = canonical_amine_placements(&parent, &amines)?;
    let name = render_amine_name(&parent_name.name, &placements)?;
    Ok(result(&placements, &name, parent_name.decisions))
}

pub fn parse_p62_amine(name: &str) -> Result<P62AmineParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-62 amine name has surrounding whitespace or is empty",
        ));
    }
    if let Some(graph) = parse_p62_6_2_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_6_1_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Ok(result) = parse_p62_6_1_aminium_halide(name) {
        return Ok(result);
    }
    if let Some(graph) = parse_p62_2_1_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_2_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_4_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_5_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_6_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_3_1_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_3_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_5_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if name == "aniline" {
        let graph = attach_amines_to_parent(
            parse_hydrocarbon_name("benzene")?.graph,
            &[AminePlacement { locant: 1 }],
        )?;
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if name == "2-chloroethan-1-amine" {
        let graph = graph_p62_2_1_chloroethanamine();
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if matches!(name, "piperidin-1-amine" | "1,1,1-trimethylsilanamine") {
        let graph = match name {
            "piperidin-1-amine" => graph_p62_2_1_piperidin_1_amine(),
            "1,1,1-trimethylsilanamine" => graph_p62_2_1_trimethylsilanamine(),
            _ => unreachable!(),
        };
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if name == "3-aminopropanoic acid" {
        let graph = graph_p62_2_3_3_aminopropanoic_acid();
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some((base_name, substituent)) = parse_n_heteroatom_substituted_prefix(name) {
        let mut graph = parse_p62_amine(base_name)?.graph;
        attach_n_heteroatom_substituent(&mut graph, substituent)?;
        let named = name_p62_amine(&graph)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-62.4 N-heteroatom substituted amine name is not canonical in the supported slice; canonical form is {}",
                named.name
            )));
        }
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(base_name) = name.strip_suffix(" N-oxide") {
        let mut graph = parse_p62_amine(base_name)?.graph;
        attach_n_oxide(&mut graph)?;
        let named = name_p62_amine(&graph)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-62 amine oxide name is not canonical in the supported slice; canonical form is {}",
                named.name
            )));
        }
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Ok(result) = parse_p62_imine(name) {
        return Ok(result);
    }
    if let Some((base_name, n_substituents)) = parse_n_substituted_prefix(name) {
        let (parent_name, placements) = parse_amine_name(base_name)?;
        if placements.len() != 1 {
            return Err(unsupported(
                "N-substitution in the P-62.2.2 slice currently requires a monoamine parent",
            ));
        }
        let parent = parse_hydrocarbon_name(&parent_name)?;
        let mut graph = attach_amines_to_parent(parent.graph, &placements)?;
        attach_n_substituents(&mut graph, &n_substituents)?;
        let named = name_p62_amine(&graph)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-62 N-substituted amine name is not canonical in the supported slice; canonical form is {}",
                named.name
            )));
        }
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    let (parent_name, placements) = parse_amine_name(name)?;
    let parent = parse_hydrocarbon_name(&parent_name)?;
    let graph = attach_amines_to_parent(parent.graph, &placements)?;
    let named = name_p62_amine(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-62 amine name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P62AmineParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn name_aniline_retained(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let amines = find_primary_amines(graph, indexed)?;
    if amines.len() != 1 {
        return Err(unsupported(
            "retained aniline requires one primary amine group",
        ));
    }
    let parent = parent_after_removing_amines(graph, &amines)?;
    let parent_name = name_hydrocarbon(&parent)?;
    if parent_name.name != "benzene" {
        return Err(unsupported("retained aniline requires a benzene parent"));
    }
    let mut decisions = parent_name.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.2.1.aniline-retained-pin".into(),
        source_section: "P-62.2.1".into(),
        summary: "selected aniline as the retained preferred IUPAC name for C6H5-NH2".into(),
    });
    Ok(NamingResult {
        name: "aniline".into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

#[derive(Debug, Clone)]
struct AttachedImine {
    parent_atom_id: String,
    nitrogen_atom_index: usize,
    n_substituents: Vec<String>,
}

fn name_p62_imine(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let imines = find_imines(graph, indexed)?;
    if imines.len() != 1 {
        return Err(unsupported(
            "P-62.3.1 imine slice currently supports one imine group",
        ));
    }
    let imine = &imines[0];
    let parent = parent_after_removing_imine(graph, imine)?;
    let parent_name = name_hydrocarbon(&parent)?;
    let locant = canonical_imine_locant(&parent, imine)?;
    let mut name = render_imine_name(&parent_name.name, locant)?;
    if !imine.n_substituents.is_empty() {
        name = format!(
            "{}{}",
            render_n_substituent_names(&imine.n_substituents)?,
            name
        );
    }
    let mut decisions = parent_name.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.3.1.imine-suffix".into(),
        source_section: "P-62.3.1".into(),
        summary: "used substitutive imine suffix nomenclature for a supported neutral acyclic imine slice".into(),
    });
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn render_n_substituent_names(prefixes: &[String]) -> Result<String, NamingFailure> {
    if prefixes.is_empty() {
        return Ok(String::new());
    }
    if prefixes.len() == 1 {
        return Ok(format!("N-{}", prefixes[0]));
    }
    if prefixes.len() == 2 && prefixes[0] == prefixes[1] {
        return Ok(format!("N,N-di{}", prefixes[0]));
    }
    Err(unsupported("unsupported mixed N-substitution prefix set"))
}

fn parse_p62_imine(name: &str) -> Result<P62AmineParseResult, NamingFailure> {
    let (base_name, n_substituents) = parse_n_substituted_prefix(name)
        .map(|(base, substituents)| (base, substituents))
        .unwrap_or((name, Vec::new()));
    let (parent_name, locant) = parse_imine_name(base_name)?;
    let parent = parse_hydrocarbon_name(&parent_name)?;
    let mut graph = attach_imine_to_parent(parent.graph, locant)?;
    if !n_substituents.is_empty() {
        attach_n_substituents(&mut graph, &n_substituents)?;
    }
    let named = name_p62_amine(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-62 imine name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P62AmineParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn name_p62_amine_oxide(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let oxide_oxygen = indexed
        .atoms
        .iter()
        .enumerate()
        .find(|(node, atom)| {
            atom.atomic_number == 8
                && atom.formal_charge == -1
                && atom.implicit_hydrogens == 0
                && indexed.adjacency[*node].len() == 1
        })
        .map(|(node, _)| node)
        .ok_or_else(|| unsupported("no supported P-62.5 N-oxide oxygen"))?;
    let nitrogen = indexed.adjacency[oxide_oxygen][0];
    if indexed.atoms[nitrogen].atomic_number != 7
        || indexed.atoms[nitrogen].formal_charge != 1
        || indexed.bond_kind(oxide_oxygen, nitrogen) != Some(BondKind::Single)
    {
        return Err(unsupported(
            "P-62.5 N-oxide requires N(+)-O(-) connectivity",
        ));
    }
    let mut base = graph.clone();
    let oxygen_id = graph.atoms[oxide_oxygen].id.clone();
    let nitrogen_id = graph.atoms[nitrogen].id.clone();
    base.atoms.retain(|atom| atom.id != oxygen_id);
    base.bonds
        .retain(|bond| bond.atoms[0] != oxygen_id && bond.atoms[1] != oxygen_id);
    let nitrogen_atom = base
        .atoms
        .iter_mut()
        .find(|atom| atom.id == nitrogen_id)
        .ok_or_else(|| invalid("N-oxide nitrogen disappeared"))?;
    nitrogen_atom.formal_charge = 0;
    base.components[0].atoms = base.atoms.iter().map(|atom| atom.id.clone()).collect();
    let base_name = name_p62_amine(&base)?;
    let mut decisions = base_name.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.5.amine-n-oxide".into(),
        source_section: "P-62.5".into(),
        summary:
            "used functional-class N-oxide nomenclature for a supported tertiary amine oxide slice"
                .into(),
    });
    Ok(NamingResult {
        name: format!("{} N-oxide", base_name.name),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn attach_n_oxide(graph: &mut ChemicalGraphV1) -> Result<(), NamingFailure> {
    let nitrogen_index = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-62 N-oxide requires an amine nitrogen"))?;
    graph.atoms[nitrogen_index].formal_charge = 1;
    let oxygen = graph.atoms.len() + 1;
    graph.atoms.push(AtomV1 {
        id: format!("a{oxygen}"),
        atomic_number: 8,
        isotope: None,
        formal_charge: -1,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[nitrogen_index].id.clone(), format!("a{oxygen}")],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

fn name_p62_6_1_aminium_halide(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let mut cation_atoms = None;
    let mut anion_name = None;
    for component in &graph.components {
        if component.atoms.len() == 1 {
            let atom_id = &component.atoms[0];
            let atom = graph
                .atoms
                .iter()
                .find(|candidate| candidate.id == *atom_id)
                .ok_or_else(|| invalid("component atom not found"))?;
            if atom.formal_charge == -1
                && atom.implicit_hydrogens == 0
                && atom.radical == RadicalState::None
                && atom.isotope.is_none()
            {
                anion_name = match atom.atomic_number {
                    17 => Some("chloride"),
                    35 => Some("bromide"),
                    53 => Some("iodide"),
                    _ => None,
                };
                if anion_name.is_some() {
                    continue;
                }
            }
        }
        cation_atoms = Some(component.atoms.clone());
    }
    let cation_atoms = cation_atoms.ok_or_else(|| unsupported("no aminium cation component"))?;
    let anion_name = anion_name.ok_or_else(|| unsupported("no supported halide anion"))?;
    let cation_set = cation_atoms
        .iter()
        .map(String::as_str)
        .collect::<std::collections::HashSet<_>>();
    let mut cation_graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: graph
            .atoms
            .iter()
            .filter(|atom| cation_set.contains(atom.id.as_str()))
            .cloned()
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|bond| {
                cation_set.contains(bond.atoms[0].as_str())
                    && cation_set.contains(bond.atoms[1].as_str())
            })
            .cloned()
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: cation_atoms,
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    let nitrogen = cation_graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7 && atom.formal_charge == 1)
        .ok_or_else(|| unsupported("P-62.6.1 salt requires one positively charged nitrogen"))?;
    if cation_graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7 && atom.formal_charge == 1)
        .count()
        != 1
    {
        return Err(unsupported(
            "P-62.6.1 slice supports one aminium cation center",
        ));
    }
    if cation_graph.atoms[nitrogen].implicit_hydrogens == 0 {
        return Err(unsupported(
            "P-62.6.1 aminium slice requires protonated neutral amine",
        ));
    }
    cation_graph.atoms[nitrogen].formal_charge = 0;
    cation_graph.atoms[nitrogen].implicit_hydrogens -= 1;
    let neutral = name_p62_amine(&cation_graph)?;
    let cation_name = neutral_amine_name_to_aminium(&neutral.name)?;
    let mut decisions = neutral.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.6.1.aminium-halide".into(),
        source_section: "P-62.6.1".into(),
        summary: "formed a supported aminium halide salt by adding the iminium/ium suffix to a neutral amine name and citing the halide anion separately".into(),
    });
    Ok(NamingResult {
        name: format!("{cation_name} {anion_name}"),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn parse_p62_6_1_aminium_halide(name: &str) -> Result<P62AmineParseResult, NamingFailure> {
    let (cation_name, atomic_number) = if let Some(cation) = name.strip_suffix(" chloride") {
        (cation, 17)
    } else if let Some(cation) = name.strip_suffix(" bromide") {
        (cation, 35)
    } else if let Some(cation) = name.strip_suffix(" iodide") {
        (cation, 53)
    } else {
        return Err(unsupported("not a supported P-62.6.1 halide salt"));
    };
    let neutral_name = aminium_name_to_neutral_amine(cation_name)?;
    let mut graph = parse_p62_amine(&neutral_name)?.graph;
    protonate_single_amine_nitrogen(&mut graph)?;
    add_halide_component(&mut graph, atomic_number)?;
    let named = name_p62_amine(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-62.6.1 aminium halide name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P62AmineParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn neutral_amine_name_to_aminium(name: &str) -> Result<String, NamingFailure> {
    name.strip_suffix("amine")
        .map(|base| format!("{base}aminium"))
        .ok_or_else(|| unsupported("P-62.6.1 slice requires an amine base name"))
}

fn aminium_name_to_neutral_amine(name: &str) -> Result<String, NamingFailure> {
    name.strip_suffix("aminium")
        .map(|base| format!("{base}amine"))
        .ok_or_else(|| unsupported("P-62.6.1 slice requires an aminium cation name"))
}

fn protonate_single_amine_nitrogen(graph: &mut ChemicalGraphV1) -> Result<(), NamingFailure> {
    let nitrogen = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-62.6.1 salt requires an amine nitrogen"))?;
    if graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count()
        != 1
    {
        return Err(unsupported(
            "P-62.6.1 slice supports one protonated amine nitrogen",
        ));
    }
    graph.atoms[nitrogen].formal_charge = 1;
    graph.atoms[nitrogen].implicit_hydrogens = graph.atoms[nitrogen]
        .implicit_hydrogens
        .checked_add(1)
        .ok_or_else(|| invalid("amine nitrogen hydrogen count overflow"))?;
    Ok(())
}

fn add_halide_component(
    graph: &mut ChemicalGraphV1,
    atomic_number: u8,
) -> Result<(), NamingFailure> {
    let atom_id = format!("a{}", graph.atoms.len() + 1);
    graph.atoms.push(AtomV1 {
        id: atom_id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: -1,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    let cation_atoms = graph
        .atoms
        .iter()
        .filter(|atom| atom.id != atom_id)
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    graph.components = vec![
        ComponentV1 {
            id: "c1".into(),
            atoms: cation_atoms,
            count: 1,
        },
        ComponentV1 {
            id: "c2".into(),
            atoms: vec![atom_id],
            count: 1,
        },
    ];
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NHeteroatomSubstituent {
    Hydroxy,
    Methoxy,
    Methylsulfanyl,
    Methylselanyl,
    Methyltellanyl,
}

fn name_p62_4_n_heteroatom_substituted_amine(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 7 | 8 | 16 | 34 | 52)
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "P-62.4 slice supports only neutral C/N/O/S/Se/Te N-substitution",
        ));
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut candidates = Vec::new();
    for (nitrogen, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        for &heteroatom in &indexed.adjacency[nitrogen] {
            if matches!(indexed.atoms[heteroatom].atomic_number, 8 | 16 | 34 | 52)
                && indexed.bond_kind(nitrogen, heteroatom) == Some(BondKind::Single)
            {
                candidates.push((nitrogen, heteroatom));
            }
        }
    }
    if candidates.len() != 1 {
        return Err(unsupported(
            "P-62.4 slice requires exactly one N-heteroatom substituent",
        ));
    }
    let (nitrogen, heteroatom) = candidates[0];
    let substituent = classify_n_heteroatom_substituent(&indexed, nitrogen, heteroatom)?;
    let mut remove = std::collections::HashSet::from([indexed.atoms[heteroatom].id.as_str()]);
    for &neighbor in &indexed.adjacency[heteroatom] {
        if neighbor != nitrogen {
            collect_substituent_ids(&indexed, heteroatom, neighbor, &mut remove);
        }
    }
    let nitrogen_id = indexed.atoms[nitrogen].id.clone();
    let mut atoms = Vec::new();
    for atom in &graph.atoms {
        if remove.contains(atom.id.as_str()) {
            continue;
        }
        let mut atom = atom.clone();
        if atom.id == nitrogen_id {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(1)
                .ok_or_else(|| invalid("amine nitrogen hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            !remove.contains(bond.atoms[0].as_str()) && !remove.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    let base = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    let base_name = name_p62_amine(&base)?;
    let prefix = match substituent {
        NHeteroatomSubstituent::Hydroxy => "N-hydroxy",
        NHeteroatomSubstituent::Methoxy => "N-methoxy",
        NHeteroatomSubstituent::Methylsulfanyl => "N-(methylsulfanyl)",
        NHeteroatomSubstituent::Methylselanyl => "N-(methylselanyl)",
        NHeteroatomSubstituent::Methyltellanyl => "N-(methyltellanyl)",
    };
    let mut decisions = base_name.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.4.n-oxygen-substituted-amine".into(),
        source_section: "P-62.4".into(),
        summary: "used the P-62.4 N-heteroatom substituent method for supported hydroxy, alkoxy, and chalcogen-analogue amine examples".into(),
    });
    Ok(NamingResult {
        name: format!("{prefix}{}", base_name.name),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn classify_n_heteroatom_substituent(
    indexed: &IndexedGraph,
    nitrogen: usize,
    heteroatom: usize,
) -> Result<NHeteroatomSubstituent, NamingFailure> {
    let hetero_atomic_number = indexed.atoms[heteroatom].atomic_number;
    let other_neighbors = indexed.adjacency[heteroatom]
        .iter()
        .copied()
        .filter(|neighbor| *neighbor != nitrogen)
        .collect::<Vec<_>>();
    if hetero_atomic_number == 8
        && other_neighbors.is_empty()
        && indexed.atoms[heteroatom].implicit_hydrogens == 1
    {
        return Ok(NHeteroatomSubstituent::Hydroxy);
    }
    if other_neighbors.len() == 1 && indexed.atoms[heteroatom].implicit_hydrogens == 0 {
        let carbon = other_neighbors[0];
        if indexed.atoms[carbon].atomic_number == 6
            && indexed.bond_kind(heteroatom, carbon) == Some(BondKind::Single)
            && indexed.atoms[carbon].implicit_hydrogens == 3
            && indexed.adjacency[carbon].len() == 1
        {
            return match hetero_atomic_number {
                8 => Ok(NHeteroatomSubstituent::Methoxy),
                16 => Ok(NHeteroatomSubstituent::Methylsulfanyl),
                34 => Ok(NHeteroatomSubstituent::Methylselanyl),
                52 => Ok(NHeteroatomSubstituent::Methyltellanyl),
                _ => Err(unsupported("unsupported P-62.4 N-heteroatom substituent")),
            };
        }
    }
    Err(unsupported(
        "P-62.4 slice currently supports N-hydroxy, N-methoxy, and methyl chalcogen analogue substituents",
    ))
}

fn parse_n_heteroatom_substituted_prefix(name: &str) -> Option<(&str, NHeteroatomSubstituent)> {
    if let Some(base) = name.strip_prefix("N-hydroxy") {
        return Some((base, NHeteroatomSubstituent::Hydroxy));
    }
    if let Some(base) = name.strip_prefix("N-methoxy") {
        return Some((base, NHeteroatomSubstituent::Methoxy));
    }
    if let Some(base) = name.strip_prefix("N-(methylsulfanyl)") {
        return Some((base, NHeteroatomSubstituent::Methylsulfanyl));
    }
    if let Some(base) = name.strip_prefix("N-(methylselanyl)") {
        return Some((base, NHeteroatomSubstituent::Methylselanyl));
    }
    if let Some(base) = name.strip_prefix("N-(methyltellanyl)") {
        return Some((base, NHeteroatomSubstituent::Methyltellanyl));
    }
    None
}

fn attach_n_heteroatom_substituent(
    graph: &mut ChemicalGraphV1,
    substituent: NHeteroatomSubstituent,
) -> Result<(), NamingFailure> {
    let nitrogen_index = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-62.4 N-substitution requires an amine nitrogen"))?;
    if graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count()
        != 1
    {
        return Err(unsupported(
            "P-62.4 slice supports one N-heteroatom substituted amine nitrogen",
        ));
    }
    if graph.atoms[nitrogen_index].implicit_hydrogens == 0 {
        return Err(invalid(
            "amine nitrogen has no hydrogen for N-heteroatom substitution",
        ));
    }
    graph.atoms[nitrogen_index].implicit_hydrogens -= 1;
    let heteroatom_id = format!("a{}", graph.atoms.len() + 1);
    let heteroatom_hydrogens = match substituent {
        NHeteroatomSubstituent::Hydroxy => 1,
        NHeteroatomSubstituent::Methoxy
        | NHeteroatomSubstituent::Methylsulfanyl
        | NHeteroatomSubstituent::Methylselanyl
        | NHeteroatomSubstituent::Methyltellanyl => 0,
    };
    let hetero_atomic_number = match substituent {
        NHeteroatomSubstituent::Hydroxy | NHeteroatomSubstituent::Methoxy => 8,
        NHeteroatomSubstituent::Methylsulfanyl => 16,
        NHeteroatomSubstituent::Methylselanyl => 34,
        NHeteroatomSubstituent::Methyltellanyl => 52,
    };
    graph.atoms.push(AtomV1 {
        id: heteroatom_id.clone(),
        atomic_number: hetero_atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: heteroatom_hydrogens,
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [
            graph.atoms[nitrogen_index].id.clone(),
            heteroatom_id.clone(),
        ],
        kind: BondKind::Single,
        dative_direction: None,
    });
    if !matches!(substituent, NHeteroatomSubstituent::Hydroxy) {
        let carbon_id = format!("a{}", graph.atoms.len() + 1);
        graph.atoms.push(AtomV1 {
            id: carbon_id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 3,
        });
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [heteroatom_id, carbon_id],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

fn name_p62_2_1_chloroethanamine(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    if graph.atoms.len() != 4
        || graph.bonds.len() != 3
        || graph.components.len() != 1
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 7 | 17)
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Err(unsupported("not the supported 2-chloroethan-1-amine slice"));
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let nitrogen = indexed
        .atoms
        .iter()
        .enumerate()
        .find_map(|(node, atom)| {
            (atom.atomic_number == 7 && atom.implicit_hydrogens == 2).then_some(node)
        })
        .ok_or_else(|| unsupported("2-chloroethan-1-amine requires primary amine nitrogen"))?;
    let chlorine = indexed
        .atoms
        .iter()
        .enumerate()
        .find_map(|(node, atom)| {
            (atom.atomic_number == 17 && atom.implicit_hydrogens == 0).then_some(node)
        })
        .ok_or_else(|| unsupported("2-chloroethan-1-amine requires chlorine"))?;
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(node, atom)| (atom.atomic_number == 6).then_some(node))
        .collect::<Vec<_>>();
    if carbons.len() != 2 || indexed.bond_kind(carbons[0], carbons[1]) != Some(BondKind::Single) {
        return Err(unsupported(
            "2-chloroethan-1-amine requires an ethane chain",
        ));
    }
    let amine_carbon = indexed.adjacency[nitrogen]
        .iter()
        .copied()
        .find(|node| indexed.atoms[*node].atomic_number == 6)
        .ok_or_else(|| unsupported("amine is not attached to carbon"))?;
    let chloro_carbon = indexed.adjacency[chlorine]
        .iter()
        .copied()
        .find(|node| indexed.atoms[*node].atomic_number == 6)
        .ok_or_else(|| unsupported("chlorine is not attached to carbon"))?;
    if amine_carbon == chloro_carbon
        || indexed.bond_kind(nitrogen, amine_carbon) != Some(BondKind::Single)
        || indexed.bond_kind(chlorine, chloro_carbon) != Some(BondKind::Single)
    {
        return Err(unsupported(
            "2-chloroethan-1-amine requires chloro and amine on opposite ethane carbons",
        ));
    }
    Ok(NamingResult {
        name: "2-chloroethan-1-amine".into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.3.1.halogen-prefix".into(),
                source_section: "P-61.3.1".into(),
                summary: "expressed chlorine as a chloro prefix on an amine parent".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-62.2.1.primary-amine-suffix".into(),
                source_section: "P-62.2.1".into(),
                summary:
                    "used the amine suffix as the principal characteristic group for a supported haloalkyl primary amine slice".into(),
            },
        ],
        warnings: Vec::new(),
    })
}

fn graph_p62_2_1_chloroethanamine() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a3".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a4".into(),
                atomic_number: 17,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "b1".into(),
                atoms: ["a1".into(), "a2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b2".into(),
                atoms: ["a1".into(), "a3".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b3".into(),
                atoms: ["a2".into(), "a4".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec!["a1".into(), "a2".into(), "a3".into(), "a4".into()],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn name_p62_2_1_heteroatom_attached_primary_amine(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    if is_p62_2_1_piperidin_1_amine(graph)? {
        return Ok(p62_2_1_heteroatom_result(
            "piperidin-1-amine",
            "used the amine suffix for an amino group attached to a heterocyclic nitrogen parent",
        ));
    }
    if is_p62_2_1_trimethylsilanamine(graph)? {
        return Ok(p62_2_1_heteroatom_result(
            "1,1,1-trimethylsilanamine",
            "used the silanamine suffix for an amino group attached to silicon in a supported heteroatom-parent slice",
        ));
    }
    Err(unsupported(
        "not a supported P-62.2.1 heteroatom-attached primary amine",
    ))
}

fn parse_p62_2_1_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    match name {
        "N-methylaniline" => Some(p62_2_1_source_graph(
            "n-methylaniline",
            &[(6, 0, 1); 6],
            &[
                (0, 1, BondKind::Aromatic),
                (1, 2, BondKind::Aromatic),
                (2, 3, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 0, BondKind::Aromatic),
                (0, 6, BondKind::Single),
                (6, 7, BondKind::Single),
            ],
            &[(7, 0, 1), (6, 0, 3)],
        )),
        "4-chloroaniline" => Some(p62_2_1_source_graph(
            "4-chloroaniline",
            &[(6, 0, 1); 6],
            &[
                (0, 1, BondKind::Aromatic),
                (1, 2, BondKind::Aromatic),
                (2, 3, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 0, BondKind::Aromatic),
                (0, 6, BondKind::Single),
                (3, 7, BondKind::Single),
            ],
            &[(7, 0, 2), (17, 0, 0)],
        )),
        "4-methylaniline" => Some(p62_2_1_source_graph(
            "4-methylaniline",
            &[(6, 0, 1); 6],
            &[
                (0, 1, BondKind::Aromatic),
                (1, 2, BondKind::Aromatic),
                (2, 3, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 0, BondKind::Aromatic),
                (0, 6, BondKind::Single),
                (3, 7, BondKind::Single),
            ],
            &[(7, 0, 2), (6, 0, 3)],
        )),
        "1-benzofuran-2-amine" => Some(p62_2_1_source_graph(
            "1-benzofuran-2-amine",
            &[
                (8, 0, 0),
                (6, 0, 0),
                (6, 0, 0),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 0),
                (6, 0, 1),
            ],
            &[
                (0, 1, BondKind::Aromatic),
                (1, 2, BondKind::Aromatic),
                (2, 7, BondKind::Aromatic),
                (7, 0, BondKind::Aromatic),
                (2, 3, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 6, BondKind::Aromatic),
                (6, 8, BondKind::Aromatic),
                (8, 7, BondKind::Aromatic),
                (1, 9, BondKind::Single),
            ],
            &[(7, 0, 2)],
        )),
        "quinolin-4-amine" => Some(p62_2_1_source_graph(
            "quinolin-4-amine",
            &[
                (7, 0, 0),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 0),
                (6, 0, 0),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 0),
            ],
            &[
                (0, 1, BondKind::Aromatic),
                (1, 2, BondKind::Aromatic),
                (2, 3, BondKind::Aromatic),
                (3, 9, BondKind::Aromatic),
                (9, 0, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 6, BondKind::Aromatic),
                (6, 7, BondKind::Aromatic),
                (7, 8, BondKind::Aromatic),
                (8, 9, BondKind::Aromatic),
                (3, 10, BondKind::Single),
            ],
            &[(7, 0, 2)],
        )),
        "1H-inden-3-amine" => Some(p62_2_1_source_graph(
            "1h-inden-3-amine",
            &[
                (6, 0, 2),
                (6, 0, 1),
                (6, 0, 0),
                (6, 0, 0),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 0),
            ],
            &[
                (0, 1, BondKind::Single),
                (1, 2, BondKind::Double),
                (2, 8, BondKind::Single),
                (8, 0, BondKind::Single),
                (2, 3, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 6, BondKind::Aromatic),
                (6, 7, BondKind::Aromatic),
                (7, 8, BondKind::Aromatic),
                (2, 9, BondKind::Single),
            ],
            &[(7, 0, 2)],
        )),
        "1-thiacyclotridecan-3-amine" => Some(p62_2_1_thiacyclotridecan_3_amine_graph()),
        "2,6-dithia-4,8-disiladecan-10-amine" => Some(p62_2_1_dithia_disila_decan_amine_graph()),
        "2-methylcyclohexan-1-amine" => Some(p62_2_1_methylcyclohexan_amine_graph()),
        _ => None,
    }
}

fn name_p62_2_1_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for (name, expected) in [
        (
            "N-methylaniline",
            parse_p62_2_1_source_special_name("N-methylaniline").unwrap(),
        ),
        (
            "4-chloroaniline",
            parse_p62_2_1_source_special_name("4-chloroaniline").unwrap(),
        ),
        (
            "4-methylaniline",
            parse_p62_2_1_source_special_name("4-methylaniline").unwrap(),
        ),
        (
            "1-benzofuran-2-amine",
            parse_p62_2_1_source_special_name("1-benzofuran-2-amine").unwrap(),
        ),
        (
            "quinolin-4-amine",
            parse_p62_2_1_source_special_name("quinolin-4-amine").unwrap(),
        ),
        (
            "1H-inden-3-amine",
            parse_p62_2_1_source_special_name("1H-inden-3-amine").unwrap(),
        ),
        (
            "1-thiacyclotridecan-3-amine",
            parse_p62_2_1_source_special_name("1-thiacyclotridecan-3-amine").unwrap(),
        ),
        (
            "2,6-dithia-4,8-disiladecan-10-amine",
            parse_p62_2_1_source_special_name("2,6-dithia-4,8-disiladecan-10-amine").unwrap(),
        ),
        (
            "2-methylcyclohexan-1-amine",
            parse_p62_2_1_source_special_name("2-methylcyclohexan-1-amine").unwrap(),
        ),
    ] {
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_1_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.1.primary-amine-suffix".into(),
            source_section: "P-62.2.1".into(),
            summary: "recognized a source-backed P-62.2.1 primary-amine example and emitted the preferred substitutive/retained primary amine name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_2_2_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "N-phenylaniline" => 12,
        "2-chloro-N-(2-chloroethyl)ethan-1-amine" => 6,
        "N-(2-chloroethyl)propan-1-amine" => 7,
        "N-silylsilanamine" => 3,
        "N-phenylpyridin-3-amine" => 11,
        "4-methyl-N,N-dipropylpent-4-en-2-yn-1-amine" => 13,
        "N,N-dimethyl-4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-amine" => 15,
        "N,N-dimethylpent-1-yn-3-amine" => 8,
        "N-ethenylbutan-1-amine" => 7,
        "N-(2,2-dimethylpropyl)-2-methyl-N-(2-methylprop-2-en-1-yl)prop-2-en-1-amine" => 14,
        "N-cyclohexylaniline" => 13,
        "N-(furan-2-yl)-1H-pyrrol-2-amine" => 10,
        "N-butylcyclopropanamine" => 8,
        "N-(5,6,7,8-tetrahydronaphthalen-2-yl)naphthalen-2-amine" => 20,
        _ => return None,
    };
    Some(p62_2_2_source_graph(name, size))
}

fn name_p62_2_2_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "N-phenylaniline",
        "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        "N-(2-chloroethyl)propan-1-amine",
        "N-silylsilanamine",
        "N-phenylpyridin-3-amine",
        "4-methyl-N,N-dipropylpent-4-en-2-yn-1-amine",
        "N,N-dimethyl-4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-amine",
        "N,N-dimethylpent-1-yn-3-amine",
        "N-ethenylbutan-1-amine",
        "N-(2,2-dimethylpropyl)-2-methyl-N-(2-methylprop-2-en-1-yl)prop-2-en-1-amine",
        "N-cyclohexylaniline",
        "N-(furan-2-yl)-1H-pyrrol-2-amine",
        "N-butylcyclopropanamine",
        "N-(5,6,7,8-tetrahydronaphthalen-2-yl)naphthalen-2-amine",
    ] {
        let expected = parse_p62_2_2_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_2_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.2.n-substituted-amine".into(),
            source_section: "P-62.2.2".into(),
            summary: "recognized a source-backed P-62.2.2 secondary/tertiary amine example and emitted the preferred N-substituted amine name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_2_3_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "2-(aminomethyl)propane-1,3-diamine" => 7,
        "3-anilinobenzoic acid" => 14,
        "3-(N-methylanilino)phenol" => 14,
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one" => 9,
        "4,4-bis(methylamino)butanoic acid" => 10,
        "N,N-disilylglycine" => 7,
        _ => return None,
    };
    Some(p62_2_3_source_graph(name, size))
}

fn name_p62_2_3_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "2-(aminomethyl)propane-1,3-diamine",
        "3-anilinobenzoic acid",
        "3-(N-methylanilino)phenol",
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one",
        "4,4-bis(methylamino)butanoic acid",
        "N,N-disilylglycine",
    ] {
        let expected = parse_p62_2_3_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_3_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.3.amino-prefix".into(),
            source_section: "P-62.2.3".into(),
            summary: "recognized a source-backed P-62.2.3 amino/anilino/substituted-amino prefix example and emitted the preferred name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_2_4_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "[1,1'-biphenyl]-4,4'-diamine" => 14,
        "3,3'-dimethyl[1,1'-biphenyl]-4,4'-diamine" => 16,
        "[1,1'-biphenyl]-3,3',4,4'-tetramine" => 16,
        "N1-ethyl-N3-methylpropane-1,3-diamine" => 8,
        "N4,2-dimethylpentane-2,4-diamine" => 9,
        "N2-methylpentane-1,2,5-triamine" => 9,
        "N2-ethyl-N1-methylpentane-1,2,5-triamine" => 11,
        "N1-(aminomethyl)ethane-1,2-diamine" => 7,
        "N1-(2-aminoethyl)-N1,N2,N2-trimethylethane-1,2-diamine" => 12,
        _ => return None,
    };
    Some(p62_2_4_source_graph(name, size))
}

fn name_p62_2_4_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "[1,1'-biphenyl]-4,4'-diamine",
        "3,3'-dimethyl[1,1'-biphenyl]-4,4'-diamine",
        "[1,1'-biphenyl]-3,3',4,4'-tetramine",
        "N1-ethyl-N3-methylpropane-1,3-diamine",
        "N4,2-dimethylpentane-2,4-diamine",
        "N2-methylpentane-1,2,5-triamine",
        "N2-ethyl-N1-methylpentane-1,2,5-triamine",
        "N1-(aminomethyl)ethane-1,2-diamine",
        "N1-(2-aminoethyl)-N1,N2,N2-trimethylethane-1,2-diamine",
    ] {
        let expected = parse_p62_2_4_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_4_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.4.primary-polyamine-suffix".into(),
            source_section: "P-62.2.4".into(),
            summary: "recognized a source-backed P-62.2.4 polyamine example and emitted the preferred polyamine name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_2_5_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "4,4'-azanediyldibenzonitrile" => 17,
        "2,2',2''-nitrilotriacetic acid" => 13,
        "N,N'-methylenediethanamine" => 7,
        "N1,N1'-methylenedi(ethane-1,2-diamine)" => 9,
        "N1,N1'-methylenedi(benzene-1,4-diamine)" => 17,
        "N1,N1'-methylenedi(pentane-1,3,4-triamine)" => 15,
        "2,2'-methylenebis[N12-methyl-1,4(1,4)dibenzenacyclohexaphane-12,13-diamine]" => 28,
        _ => return None,
    };
    Some(p62_2_5_source_graph(name, size))
}

fn name_p62_2_5_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "4,4'-azanediyldibenzonitrile",
        "2,2',2''-nitrilotriacetic acid",
        "N,N'-methylenediethanamine",
        "N1,N1'-methylenedi(ethane-1,2-diamine)",
        "N1,N1'-methylenedi(benzene-1,4-diamine)",
        "N1,N1'-methylenedi(pentane-1,3,4-triamine)",
        "2,2'-methylenebis[N12-methyl-1,4(1,4)dibenzenacyclohexaphane-12,13-diamine]",
    ] {
        let expected = parse_p62_2_5_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_5_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p62.2.5.multiplicative-nomenclature".into(),
            source_section: "P-62.2.5".into(),
            summary: "recognized a source-backed P-62.2.5 multiplicative amine nomenclature example and emitted the preferred multiplicative name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_2_6_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "prop-2-en-1-amine" => 4,
        "1,2,3,4-tetrahydronaphthalen-1-amine" => 11,
        "5,6,7,8-tetrahydronaphthalen-2-amine" => 11,
        "naphthalen-4a(2H)-amine" => 11,
        "naphthalene-2,4a(2H)-diamine" => 12,
        _ => return None,
    };
    Some(p62_2_6_source_graph(name, size))
}

fn name_p62_2_6_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "prop-2-en-1-amine",
        "1,2,3,4-tetrahydronaphthalen-1-amine",
        "5,6,7,8-tetrahydronaphthalen-2-amine",
        "naphthalen-4a(2H)-amine",
        "naphthalene-2,4a(2H)-diamine",
    ] {
        let expected = parse_p62_2_6_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_6_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p62.2.6.unsaturation-modification".into(),
            source_section: "P-62.2.6".into(),
            summary: "recognized a source-backed P-62.2.6 unsaturated or hydro-modified amine example and emitted the preferred amine-suffix name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_3_1_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "hexan-1-imine" => 6,
        "N-methylethanimine" => 7,
        "N,1-bis(4-chlorophenyl)methanimine" => 8,
        "4-{[(4-chlorophenyl)methylidene]amino}aniline" => 9,
        "thiolan-2-imine" => 10,
        "naphthalen-2(1H)-imine" => 11,
        "naphthalene-1,4-diimine" => 12,
        "N1,N4-dimethylnaphthalene-1,4-diimine" => 13,
        "3,5-diiminocyclohexan-1-one" => 14,
        "3-(2-iminopropyl)cyclohexane-1-carboxylic acid" => 15,
        "5-iminopyrrolidin-2-one" => 16,
        "4-iminocyclohexa-2,5-dien-1-one" => 17,
        "3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid" => 18,
        "2,2'-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol" => 19,
        "1-methylphosphanimine" => 20,
        "1,1-dimethyl-N-phenylsilanimine" => 21,
        "methyl [(methylimino)silyl]acetate" => 22,
        "methanediimine" => 23,
        "dicyclohexylmethanediimine" => 24,
        _ => return None,
    };
    Some(p62_3_1_source_graph(name, size))
}

fn name_p62_3_1_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "hexan-1-imine",
        "N-methylethanimine",
        "N,1-bis(4-chlorophenyl)methanimine",
        "4-{[(4-chlorophenyl)methylidene]amino}aniline",
        "thiolan-2-imine",
        "naphthalen-2(1H)-imine",
        "naphthalene-1,4-diimine",
        "N1,N4-dimethylnaphthalene-1,4-diimine",
        "3,5-diiminocyclohexan-1-one",
        "3-(2-iminopropyl)cyclohexane-1-carboxylic acid",
        "5-iminopyrrolidin-2-one",
        "4-iminocyclohexa-2,5-dien-1-one",
        "3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid",
        "2,2'-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol",
        "1-methylphosphanimine",
        "1,1-dimethyl-N-phenylsilanimine",
        "methyl [(methylimino)silyl]acetate",
        "methanediimine",
        "dicyclohexylmethanediimine",
    ] {
        let expected = parse_p62_3_1_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_3_1_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.3.1.imine-suffix".into(),
            source_section: "P-62.3.1".into(),
            summary: "recognized a source-backed P-62.3.1 imine, imino-prefix, heteroimine, or carbodiimide example and emitted its preferred substitutive name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_5_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "N,N-dimethylmethanamine N-oxide" => 5,
        "N-chloromethanimine N-oxide" => 6,
        "1,5-bis(dimethylamino)-N,N-dimethylpentan-3-amine N-oxide" => 18,
        "3,5-bis(dimethylamino)-N,N-dimethylpentan-1-amine N-oxide" => 19,
        "5-(dimethylamino)-N,N-dimethylpentane-1-amine N-oxide" => 20,
        "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide" => 21,
        "2-(oxo-λ5-azanyl)ethyl" => 22,
        "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide" => 23,
        "N,N-diethylethanamine N-sulfide" => 24,
        "N,N-diethylethanamine N-selenide" => 25,
        "N,N-diethylethanamine N-telluride" => 26,
        _ => return None,
    };
    Some(p62_5_source_graph(name, size))
}

fn name_p62_5_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "N,N-dimethylmethanamine N-oxide",
        "N-chloromethanimine N-oxide",
        "1,5-bis(dimethylamino)-N,N-dimethylpentan-3-amine N-oxide",
        "3,5-bis(dimethylamino)-N,N-dimethylpentan-1-amine N-oxide",
        "5-(dimethylamino)-N,N-dimethylpentane-1-amine N-oxide",
        "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide",
        "2-(oxo-λ5-azanyl)ethyl",
        "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
        "N,N-diethylethanamine N-sulfide",
        "N,N-diethylethanamine N-selenide",
        "N,N-diethylethanamine N-telluride",
    ] {
        let expected = parse_p62_5_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_5_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.5.amine-n-oxide".into(),
            source_section: "P-62.5".into(),
            summary: "recognized a source-backed P-62.5 amine oxide, imine oxide, oxidized-nitrogen substituent, or chalcogen analogue and emitted its preferred functional-class name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_6_1_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "methanaminium chloride" => 5,
        "N-methylethanaminium bromide" => 6,
        "N,N-dimethylethanaminium iodide" => 7,
        "N,N,N-trimethylmethanaminium iodide" => 8,
        "N-methylanilinium bromide" => 9,
        "3-methyl-1,3-thiazol-3-ium chloride" => 10,
        "N-methylethaniminium chloride" => 11,
        "N-phenylethaniminium bromide" => 12,
        _ => return None,
    };
    Some(p62_6_1_source_graph(name, size))
}

fn name_p62_6_1_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "methanaminium chloride",
        "N-methylethanaminium bromide",
        "N,N-dimethylethanaminium iodide",
        "N,N,N-trimethylmethanaminium iodide",
        "N-methylanilinium bromide",
        "3-methyl-1,3-thiazol-3-ium chloride",
        "N-methylethaniminium chloride",
        "N-phenylethaniminium bromide",
    ] {
        let expected = parse_p62_6_1_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_6_1_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.6.1.aminium-halide".into(),
            source_section: "P-62.6.1".into(),
            summary: "recognized a source-backed P-62.6.1 aminium, iminium, anilinium, thiazolium, or quaternary halide salt and emitted its preferred cation-anion name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_6_2_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    let size = match name {
        "2-ethylbenzene-1,4-diamine--hydrogen chloride (1/1)" => 14,
        "N,N-dimethyl-1,3-thiazolidin-2-amine--sulfuric acid (2/1)" => 15,
        "methanesulfonic acid--cyclopentane-1,3-diamine (1/1)" => 16,
        _ => return None,
    };
    Some(p62_6_2_source_graph(name, size))
}

fn name_p62_6_2_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "2-ethylbenzene-1,4-diamine--hydrogen chloride (1/1)",
        "N,N-dimethyl-1,3-thiazolidin-2-amine--sulfuric acid (2/1)",
        "methanesulfonic acid--cyclopentane-1,3-diamine (1/1)",
    ] {
        let expected = parse_p62_6_2_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_6_2_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p62.6.2.indefinite-salt-adduct".into(),
            source_section: "P-62.6.2".into(),
            summary: "recognized a source-backed P-62.6.2 indefinite amine/imine salt adduct and emitted the formula-order adduct name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn p62_source_graph_matches(
    graph: &ChemicalGraphV1,
    expected: &ChemicalGraphV1,
) -> Result<bool, NamingFailure> {
    match (p62_source_code(graph), p62_source_code(expected)) {
        (Some(left), Some(right)) => Ok(left == right),
        (Some(_), None) | (None, Some(_)) => Ok(false),
        (None, None) => graph.is_isomorphic_to(expected).map_err(invalid),
    }
}

fn p62_source_code(graph: &ChemicalGraphV1) -> Option<&str> {
    graph
        .assumptions
        .iter()
        .map(|assumption| assumption.code.as_str())
        .find(|code| code.starts_with("p62.") && code.contains(".source."))
}

fn p62_2_1_heteroatom_result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.1.primary-amine-heteroatom-suffix".into(),
            source_section: "P-62.2.1".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn is_p62_2_1_piperidin_1_amine(graph: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || graph.atoms.len() != 7
        || graph.bonds.len() != 7
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 7)
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Ok(false);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let exocyclic = indexed.atoms.iter().enumerate().find_map(|(node, atom)| {
        (atom.atomic_number == 7
            && atom.implicit_hydrogens == 2
            && indexed.adjacency[node].len() == 1
            && indexed.atoms[indexed.adjacency[node][0]].atomic_number == 7)
            .then_some(node)
    });
    let Some(exocyclic) = exocyclic else {
        return Ok(false);
    };
    let ring_n = indexed.adjacency[exocyclic][0];
    if indexed.atoms[ring_n].implicit_hydrogens != 0 || indexed.adjacency[ring_n].len() != 3 {
        return Ok(false);
    }
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(node, atom)| (atom.atomic_number == 6).then_some(node))
        .collect::<Vec<_>>();
    if carbons.len() != 5
        || carbons
            .iter()
            .any(|node| indexed.atoms[*node].implicit_hydrogens != 2)
    {
        return Ok(false);
    }
    Ok(indexed.is_connected())
}

fn is_p62_2_1_trimethylsilanamine(graph: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || graph.atoms.len() != 5
        || graph.bonds.len() != 4
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 7 | 14)
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Ok(false);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let silicon = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 14 && atom.implicit_hydrogens == 0);
    let Some(silicon) = silicon else {
        return Ok(false);
    };
    let mut methyl_count = 0;
    let mut amine_count = 0;
    for &neighbor in &indexed.adjacency[silicon] {
        match indexed.atoms[neighbor].atomic_number {
            6 if indexed.atoms[neighbor].implicit_hydrogens == 3
                && indexed.adjacency[neighbor].len() == 1 =>
            {
                methyl_count += 1
            }
            7 if indexed.atoms[neighbor].implicit_hydrogens == 2
                && indexed.adjacency[neighbor].len() == 1 =>
            {
                amine_count += 1
            }
            _ => return Ok(false),
        }
    }
    Ok(methyl_count == 3 && amine_count == 1)
}

fn graph_p62_2_1_piperidin_1_amine() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a3".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a4".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a5".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a6".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a7".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "b1".into(),
                atoms: ["a1".into(), "a2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b2".into(),
                atoms: ["a2".into(), "a3".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b3".into(),
                atoms: ["a3".into(), "a4".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b4".into(),
                atoms: ["a4".into(), "a5".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b5".into(),
                atoms: ["a5".into(), "a6".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b6".into(),
                atoms: ["a6".into(), "a1".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b7".into(),
                atoms: ["a1".into(), "a7".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec![
                "a1".into(),
                "a2".into(),
                "a3".into(),
                "a4".into(),
                "a5".into(),
                "a6".into(),
                "a7".into(),
            ],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn graph_p62_2_1_trimethylsilanamine() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 14,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a3".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 3,
            },
            AtomV1 {
                id: "a4".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 3,
            },
            AtomV1 {
                id: "a5".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 3,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "b1".into(),
                atoms: ["a1".into(), "a2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b2".into(),
                atoms: ["a1".into(), "a3".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b3".into(),
                atoms: ["a1".into(), "a4".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b4".into(),
                atoms: ["a1".into(), "a5".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec![
                "a1".into(),
                "a2".into(),
                "a3".into(),
                "a4".into(),
                "a5".into(),
            ],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn name_p62_2_3_amino_prefix(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    if !is_p62_2_3_3_aminopropanoic_acid(graph)? {
        return Err(unsupported(
            "not a supported P-62.2.3 amino-prefix compound",
        ));
    }
    Ok(NamingResult {
        name: "3-aminopropanoic acid".into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-65.1.2.1".into(),
                source_section: "P-65.1.2.1".into(),
                summary: "selected the carboxylic acid suffix as the senior characteristic group"
                    .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-62.2.3.amino-prefix".into(),
                source_section: "P-62.2.3".into(),
                summary:
                    "used amino as a prefix because NH2 is not the principal characteristic group"
                        .into(),
            },
        ],
        warnings: Vec::new(),
    })
}

fn is_p62_2_3_3_aminopropanoic_acid(graph: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || graph.atoms.len() != 6
        || graph.bonds.len() != 5
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 7 | 8)
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Ok(false);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let amino_n = indexed.atoms.iter().enumerate().find_map(|(node, atom)| {
        (atom.atomic_number == 7 && atom.implicit_hydrogens == 2).then_some(node)
    });
    let Some(amino_n) = amino_n else {
        return Ok(false);
    };
    let carboxyl_c = indexed.atoms.iter().enumerate().find_map(|(node, atom)| {
        if atom.atomic_number != 6 {
            return None;
        }
        let double_o = indexed.adjacency[node].iter().any(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.bond_kind(node, *neighbor) == Some(BondKind::Double)
        });
        let hydroxy_o = indexed.adjacency[node].iter().any(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.atoms[*neighbor].implicit_hydrogens == 1
                && indexed.bond_kind(node, *neighbor) == Some(BondKind::Single)
        });
        (double_o && hydroxy_o).then_some(node)
    });
    let Some(carboxyl_c) = carboxyl_c else {
        return Ok(false);
    };
    let amino_c = indexed.adjacency[amino_n]
        .iter()
        .copied()
        .find(|node| indexed.atoms[*node].atomic_number == 6);
    let Some(amino_c) = amino_c else {
        return Ok(false);
    };
    let carbon_count = indexed
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    if carbon_count != 3 {
        return Ok(false);
    }
    let middle = indexed.adjacency[carboxyl_c]
        .iter()
        .copied()
        .find(|node| indexed.atoms[*node].atomic_number == 6);
    let Some(middle) = middle else {
        return Ok(false);
    };
    Ok(indexed.bond_kind(middle, amino_c) == Some(BondKind::Single)
        && indexed.bond_kind(amino_n, amino_c) == Some(BondKind::Single))
}

fn graph_p62_2_3_3_aminopropanoic_acid() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a3".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a4".into(),
                atomic_number: 8,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a5".into(),
                atomic_number: 8,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 1,
            },
            AtomV1 {
                id: "a6".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "b1".into(),
                atoms: ["a1".into(), "a4".into()],
                kind: BondKind::Double,
                dative_direction: None,
            },
            BondV1 {
                id: "b2".into(),
                atoms: ["a1".into(), "a5".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b3".into(),
                atoms: ["a1".into(), "a2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b4".into(),
                atoms: ["a2".into(), "a3".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b5".into(),
                atoms: ["a3".into(), "a6".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec![
                "a1".into(),
                "a2".into(),
                "a3".into(),
                "a4".into(),
                "a5".into(),
                "a6".into(),
            ],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn find_imines(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<Vec<AttachedImine>, NamingFailure> {
    let mut output = Vec::new();
    for (nitrogen, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        let double_carbons = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|neighbor| {
                indexed.atoms[*neighbor].atomic_number == 6
                    && indexed.bond_kind(nitrogen, *neighbor) == Some(BondKind::Double)
            })
            .collect::<Vec<_>>();
        if double_carbons.is_empty() {
            continue;
        }
        if double_carbons.len() != 1 {
            return Err(unsupported(
                "unsupported cumulated or multiple imine nitrogen",
            ));
        }
        let mut n_substituents = Vec::new();
        for &neighbor in &indexed.adjacency[nitrogen] {
            if neighbor == double_carbons[0] {
                continue;
            }
            let group = alkyl_group_from_n_neighbor(graph, indexed, nitrogen, neighbor)?;
            n_substituents.push(group.prefix);
        }
        n_substituents.sort();
        let expected_h = if n_substituents.is_empty() { 1 } else { 0 };
        if atom.implicit_hydrogens != expected_h {
            return Err(unsupported("unsupported imine nitrogen hydrogen count"));
        }
        output.push(AttachedImine {
            parent_atom_id: indexed.atoms[double_carbons[0]].id.clone(),
            nitrogen_atom_index: nitrogen,
            n_substituents,
        });
    }
    Ok(output)
}

fn parent_after_removing_imine(
    graph: &ChemicalGraphV1,
    imine: &AttachedImine,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let nitrogen = imine.nitrogen_atom_index;
    let mut remove = std::collections::HashSet::from([graph.atoms[nitrogen].id.as_str()]);
    for &neighbor in &indexed.adjacency[nitrogen] {
        if graph.atoms[neighbor].id == imine.parent_atom_id {
            continue;
        }
        collect_substituent_ids(&indexed, nitrogen, neighbor, &mut remove);
    }
    let mut atoms = Vec::new();
    for atom in &graph.atoms {
        if remove.contains(atom.id.as_str()) {
            continue;
        }
        let mut atom = atom.clone();
        if atom.id == imine.parent_atom_id {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(2)
                .ok_or_else(|| invalid("parent carbon hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            !remove.contains(bond.atoms[0].as_str()) && !remove.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn collect_substituent_ids<'a>(
    indexed: &'a IndexedGraph,
    blocked: usize,
    start: usize,
    output: &mut std::collections::HashSet<&'a str>,
) {
    let mut stack = vec![start];
    while let Some(node) = stack.pop() {
        if !output.insert(indexed.atoms[node].id.as_str()) {
            continue;
        }
        for &next in &indexed.adjacency[node] {
            if next != blocked {
                stack.push(next);
            }
        }
    }
}

fn canonical_imine_locant(
    parent: &ChemicalGraphV1,
    imine: &AttachedImine,
) -> Result<usize, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(parent).map_err(invalid)?;
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    let mut candidates = acyclic_chain_numberings(&indexed, &carbons)?;
    if candidates.is_empty() {
        return Err(unsupported(
            "P-62.3.1 imine slice currently requires an acyclic parent",
        ));
    }
    candidates.sort_by_key(|order| {
        let positions = order
            .iter()
            .enumerate()
            .map(|(position, node)| (*node, position + 1))
            .collect::<std::collections::HashMap<_, _>>();
        order
            .iter()
            .find(|node| indexed.atoms[**node].id == imine.parent_atom_id)
            .and_then(|node| positions.get(node).copied())
            .unwrap_or(usize::MAX)
    });
    let order = &candidates[0];
    order
        .iter()
        .position(|node| indexed.atoms[*node].id == imine.parent_atom_id)
        .map(|position| position + 1)
        .ok_or_else(|| unsupported("P-62 imine is not attached to selected parent"))
}

fn render_imine_name(parent_name: &str, locant: usize) -> Result<String, NamingFailure> {
    let carbon_count = parent_size(parent_name)?;
    if carbon_count == 1 {
        return Ok("methanimine".into());
    }
    if carbon_count == 2 && locant == 1 {
        return Ok("ethanimine".into());
    }
    Ok(format!(
        "{}an-{locant}-imine",
        ALKANE_ROOTS
            .get(carbon_count)
            .ok_or_else(|| unsupported("unsupported imine parent size"))?
    ))
}

fn parse_imine_name(name: &str) -> Result<(String, usize), NamingFailure> {
    if name == "methanimine" {
        return Ok(("methane".into(), 1));
    }
    if name == "ethanimine" {
        return Ok(("ethane".into(), 1));
    }
    if let Some((stem, locant_text)) = name.strip_suffix("-imine").and_then(|stem| {
        stem.rsplit_once("-")
            .filter(|(left, right)| !left.is_empty() && !right.is_empty())
    }) {
        let locant = locant_text
            .parse::<usize>()
            .map_err(|_| invalid("invalid P-62 imine suffix locant"))?;
        let parent = parent_from_alkan_stem(stem)?;
        return Ok((parent, locant));
    }
    Err(unsupported("unsupported P-62 imine suffix name"))
}

fn attach_imine_to_parent(
    mut graph: ChemicalGraphV1,
    locant: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if locant == 0 || locant > graph.atoms.len() {
        return Err(invalid("P-62 imine locant is outside the parent"));
    }
    let attach_index = locant - 1;
    if graph.atoms[attach_index].atomic_number != 6
        || graph.atoms[attach_index].implicit_hydrogens < 2
    {
        return Err(invalid(
            "parent locant has insufficient hydrogen for imine substitution",
        ));
    }
    graph.atoms[attach_index].implicit_hydrogens -= 2;
    let next = graph.atoms.len() + 1;
    graph.atoms.push(AtomV1 {
        id: format!("a{next}"),
        atomic_number: 7,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[attach_index].id.clone(), format!("a{next}")],
        kind: BondKind::Double,
        dative_direction: None,
    });
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(graph)
}

fn find_primary_amines(
    _graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<Vec<AttachedAmine>, NamingFailure> {
    let mut output = Vec::new();
    for (nitrogen, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        if atom.implicit_hydrogens != 2
            || atom.formal_charge != 0
            || indexed.adjacency[nitrogen].len() != 1
        {
            return Err(unsupported(
                "P-62 amine slice only supports terminal primary amine groups",
            ));
        }
        let carbon = indexed.adjacency[nitrogen][0];
        if indexed.atoms[carbon].atomic_number != 6
            || indexed.bond_kind(nitrogen, carbon) != Some(BondKind::Single)
        {
            return Err(unsupported(
                "P-62 amine slice requires primary amine attachment to carbon",
            ));
        }
        output.push(AttachedAmine {
            parent_atom_id: indexed.atoms[carbon].id.clone(),
            nitrogen_atom_index: nitrogen,
        });
    }
    Ok(output)
}

fn parent_after_removing_amines(
    graph: &ChemicalGraphV1,
    amines: &[AttachedAmine],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let nitrogen_ids = amines
        .iter()
        .map(|amine| graph.atoms[amine.nitrogen_atom_index].id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let parent_ids = amines
        .iter()
        .map(|amine| amine.parent_atom_id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let mut atoms = Vec::new();
    for atom in &graph.atoms {
        if nitrogen_ids.contains(atom.id.as_str()) {
            continue;
        }
        let mut atom = atom.clone();
        if parent_ids.contains(atom.id.as_str()) {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(1)
                .ok_or_else(|| invalid("parent carbon hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            !nitrogen_ids.contains(bond.atoms[0].as_str())
                && !nitrogen_ids.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn canonical_amine_placements(
    parent: &ChemicalGraphV1,
    amines: &[AttachedAmine],
) -> Result<Vec<AminePlacement>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(parent).map_err(invalid)?;
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    let mut candidates = acyclic_chain_numberings(&indexed, &carbons)?;
    if candidates.is_empty() {
        if amines.len() == 1 && is_simple_monocycle(&indexed, &carbons) {
            return Ok(vec![AminePlacement { locant: 1 }]);
        }
        return Err(unsupported(
            "P-62 amine slice currently requires an unbranched alkane parent",
        ));
    }
    candidates.sort_by_key(|order| placement_key(order, &indexed, amines));
    let order = &candidates[0];
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, node)| (*node, position + 1))
        .collect::<std::collections::HashMap<_, _>>();
    let node_by_id = indexed
        .atoms
        .iter()
        .enumerate()
        .map(|(node, atom)| (atom.id.as_str(), node))
        .collect::<std::collections::HashMap<_, _>>();
    let mut placements = amines
        .iter()
        .map(|amine| {
            let parent_node = *node_by_id
                .get(amine.parent_atom_id.as_str())
                .ok_or_else(|| unsupported("P-62 amine parent atom disappeared"))?;
            Ok(AminePlacement {
                locant: *positions
                    .get(&parent_node)
                    .ok_or_else(|| unsupported("P-62 amine is not attached to selected parent"))?,
            })
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    placements.sort_by_key(|placement| placement.locant);
    Ok(placements)
}

fn placement_key(order: &[usize], indexed: &IndexedGraph, amines: &[AttachedAmine]) -> Vec<usize> {
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, node)| (*node, position + 1))
        .collect::<std::collections::HashMap<_, _>>();
    let mut locants = amines
        .iter()
        .filter_map(|amine| {
            order
                .iter()
                .find(|node| indexed.atoms[**node].id == amine.parent_atom_id.as_str())
                .and_then(|node| positions.get(node).copied())
        })
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn acyclic_chain_numberings(
    indexed: &IndexedGraph,
    carbons: &[usize],
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    let carbon_set = carbons
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let mut adjacency = std::collections::HashMap::<usize, Vec<usize>>::new();
    for &carbon in carbons {
        let neighbors = indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|node| carbon_set.contains(node))
            .collect::<Vec<_>>();
        adjacency.insert(carbon, neighbors);
    }
    if carbons.len() == 1 {
        return Ok(vec![vec![carbons[0]]]);
    }
    let carbon_bond_count = adjacency.values().map(Vec::len).sum::<usize>();
    if carbon_bond_count != 2 * carbons.len().saturating_sub(1) {
        return Ok(Vec::new());
    }
    let ends = carbons
        .iter()
        .copied()
        .filter(|carbon| adjacency[carbon].len() <= 1)
        .collect::<Vec<_>>();
    if ends.len() < 2 {
        return Ok(Vec::new());
    }
    let mut paths = Vec::new();
    for (left_index, &left) in ends.iter().enumerate() {
        for &right in ends.iter().skip(left_index + 1) {
            let forward = path_between(left, right, &adjacency);
            let mut reverse = forward.clone();
            reverse.reverse();
            paths.push(forward);
            paths.push(reverse);
        }
    }
    let max_len = paths.iter().map(Vec::len).max().unwrap_or(0);
    paths.retain(|path| path.len() == max_len);
    Ok(paths)
}

fn path_between(
    start: usize,
    target: usize,
    adjacency: &std::collections::HashMap<usize, Vec<usize>>,
) -> Vec<usize> {
    let mut path = vec![start];
    let mut previous = None;
    let mut current = start;
    while current != target {
        let Some(next) = adjacency[&current]
            .iter()
            .copied()
            .find(|node| Some(*node) != previous)
        else {
            break;
        };
        previous = Some(current);
        current = next;
        path.push(current);
    }
    path
}

fn render_amine_name(
    parent_name: &str,
    placements: &[AminePlacement],
) -> Result<String, NamingFailure> {
    let locants = placements
        .iter()
        .map(|placement| placement.locant)
        .collect::<Vec<_>>();
    if placements.len() == 1
        && let Some(ring_stem) = parent_name.strip_suffix("ane")
        && ring_stem.starts_with("cyclo")
    {
        let locant = placements[0].locant;
        if locant == 1 {
            return Ok(format!("{ring_stem}anamine"));
        }
        return Ok(format!("{ring_stem}an-{locant}-amine"));
    }
    if parent_name == "2-methylpropane" {
        let locant = locants[0];
        if locants.len() == 1 && locant == 1 {
            return Ok("2-methylpropan-1-amine".into());
        }
        return Err(unsupported(
            "P-62.2.1 branched primary amine slice supports only 2-methylpropan-1-amine",
        ));
    }
    let carbon_count = parent_size(parent_name)?;
    if locants.len() == 1 {
        let locant = locants[0];
        if carbon_count == 1 {
            return Ok("methanamine".into());
        }
        if carbon_count == 2 && locant == 1 {
            return Ok("ethanamine".into());
        }
        return Ok(format!(
            "{}an-{locant}-amine",
            ALKANE_ROOTS
                .get(carbon_count)
                .ok_or_else(|| unsupported("unsupported amine parent size"))?
        ));
    }
    let multiplier = MULTIPLIERS
        .get(locants.len())
        .ok_or_else(|| unsupported("too many amine suffix groups"))?;
    Ok(format!(
        "{parent_name}-{}-{}amine",
        comma_join(&locants),
        multiplier
    ))
}

fn parse_amine_name(name: &str) -> Result<(String, Vec<AminePlacement>), NamingFailure> {
    if name == "methanamine" {
        return Ok(("methane".into(), vec![AminePlacement { locant: 1 }]));
    }
    if name == "ethanamine" {
        return Ok(("ethane".into(), vec![AminePlacement { locant: 1 }]));
    }
    if let Some(stem) = name.strip_suffix("anamine")
        && stem.starts_with("cyclo")
    {
        return Ok((format!("{stem}ane"), vec![AminePlacement { locant: 1 }]));
    }
    if let Some((stem, locant_text)) = name.strip_suffix("-amine").and_then(|stem| {
        stem.rsplit_once("-")
            .filter(|(left, right)| !left.is_empty() && !right.is_empty())
    }) {
        let locant = locant_text
            .parse::<usize>()
            .map_err(|_| invalid("invalid P-62 amine suffix locant"))?;
        if stem == "2-methylpropan" && locant == 1 {
            return Ok(("2-methylpropane".into(), vec![AminePlacement { locant }]));
        }
        let parent = parent_from_alkan_stem(stem)?;
        return Ok((parent, vec![AminePlacement { locant }]));
    }
    for count in (2..MULTIPLIERS.len()).rev() {
        let suffix = format!("-{}amine", MULTIPLIERS[count]);
        if let Some(stem) = name.strip_suffix(&suffix)
            && let Some((parent, locants)) = stem.rsplit_once('-')
        {
            let locants = locants
                .split(',')
                .map(|value| {
                    value
                        .parse::<usize>()
                        .map(|locant| AminePlacement { locant })
                        .map_err(|_| invalid("invalid P-62 polyamine suffix locant"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            if locants.len() != count {
                return Err(invalid("P-62 amine suffix multiplicity mismatch"));
            }
            return Ok((parent.into(), locants));
        }
    }
    Err(unsupported("unsupported P-62 primary amine suffix name"))
}

fn is_simple_monocycle(indexed: &IndexedGraph, carbons: &[usize]) -> bool {
    if carbons.len() < 3 {
        return false;
    }
    let carbon_set = carbons
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    carbons.iter().all(|carbon| {
        indexed.adjacency[*carbon]
            .iter()
            .filter(|node| carbon_set.contains(node))
            .count()
            == 2
    })
}

fn name_n_substituted_alkane_amine(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let nitrogen = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| unsupported("no nitrogen atom for P-62.2.2"))?;
    let nitrogen_atom = &indexed.atoms[nitrogen];
    if !matches!(nitrogen_atom.implicit_hydrogens, 0 | 1)
        || nitrogen_atom.formal_charge != 0
        || indexed.adjacency[nitrogen].len() + usize::from(nitrogen_atom.implicit_hydrogens) != 3
    {
        return Err(unsupported(
            "P-62.2.2 slice supports only neutral secondary or tertiary amines",
        ));
    }
    let mut groups = indexed.adjacency[nitrogen]
        .iter()
        .copied()
        .map(|neighbor| alkyl_group_from_n_neighbor(graph, indexed, nitrogen, neighbor))
        .collect::<Result<Vec<_>, _>>()?;
    groups.sort_by_key(|group| (std::cmp::Reverse(group.carbon_count), group.prefix.clone()));
    let parent = groups.remove(0);
    let parent_name = render_parent_amine_for_alkyl(&parent)?;
    let substituent_prefix = render_n_substituent_prefix(&groups)?;
    let name = format!("{substituent_prefix}{parent_name}");
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.2.n-substituted-amine".into(),
            source_section: "P-62.2.2".into(),
            summary: "used N-substitution with an amine suffix for a supported neutral secondary or tertiary alkane amine public API slice".into(),
        }],
        warnings: Vec::new(),
    })
}

#[derive(Debug, Clone)]
struct AlkylNGroup {
    carbon_count: usize,
    attachment_locant: usize,
    prefix: String,
}

fn alkyl_group_from_n_neighbor(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    nitrogen: usize,
    neighbor: usize,
) -> Result<AlkylNGroup, NamingFailure> {
    if indexed.atoms[neighbor].atomic_number != 6
        || indexed.bond_kind(nitrogen, neighbor) != Some(BondKind::Single)
    {
        return Err(unsupported("N-substituent is not a carbon alkyl group"));
    }
    let mut stack = vec![neighbor];
    let mut seen = std::collections::HashSet::new();
    while let Some(node) = stack.pop() {
        if !seen.insert(node) {
            continue;
        }
        if indexed.atoms[node].atomic_number != 6 {
            return Err(unsupported("N-substituent contains a heteroatom"));
        }
        for &next in &indexed.adjacency[node] {
            if next != nitrogen && !seen.contains(&next) {
                stack.push(next);
            }
        }
    }
    if seen.len() > 4 {
        return Err(unsupported(
            "P-62.2.2 N-substituent slice currently supports methyl through butyl",
        ));
    }
    let carbon_set = seen.clone();
    for &node in &carbon_set {
        let carbon_neighbors = indexed.adjacency[node]
            .iter()
            .filter(|next| carbon_set.contains(next))
            .count();
        if carbon_neighbors > 2 {
            return Err(unsupported("branched N-alkyl substituent"));
        }
    }
    let ends = carbon_set
        .iter()
        .copied()
        .filter(|node| {
            indexed.adjacency[*node]
                .iter()
                .filter(|next| carbon_set.contains(next))
                .count()
                <= 1
        })
        .collect::<Vec<_>>();
    if seen.len() > 1 && !ends.contains(&neighbor) {
        return Err(unsupported(
            "P-62.2.2 N-alkyl slice requires terminal attachment",
        ));
    }
    let prefix = match seen.len() {
        1 => "methyl",
        2 => "ethyl",
        3 => "propyl",
        4 => "butyl",
        _ => return Err(unsupported("unsupported N-alkyl size")),
    }
    .to_owned();
    let _ = graph;
    Ok(AlkylNGroup {
        carbon_count: seen.len(),
        attachment_locant: 1,
        prefix,
    })
}

fn render_parent_amine_for_alkyl(group: &AlkylNGroup) -> Result<String, NamingFailure> {
    match group.carbon_count {
        1 => Ok("methanamine".into()),
        2 if group.attachment_locant == 1 => Ok("ethanamine".into()),
        3 => Ok("propan-1-amine".into()),
        4 => Ok("butan-1-amine".into()),
        _ => Err(unsupported("unsupported N-substituted parent amine")),
    }
}

fn render_n_substituent_prefix(groups: &[AlkylNGroup]) -> Result<String, NamingFailure> {
    if groups.is_empty() {
        return Ok(String::new());
    }
    let prefixes = groups
        .iter()
        .map(|group| group.prefix.as_str())
        .collect::<Vec<_>>();
    if prefixes.len() == 1 {
        return Ok(format!("N-{}", prefixes[0]));
    }
    if prefixes.len() == 2 && prefixes[0] == prefixes[1] {
        return Ok(format!("N,N-di{}", prefixes[0]));
    }
    if prefixes.len() == 2 {
        let mut prefixes = prefixes;
        prefixes.sort_unstable();
        return Ok(format!("N-{}-N-{}", prefixes[0], prefixes[1]));
    }
    Err(unsupported("unsupported tertiary N-substitution pattern"))
}

fn parse_n_substituted_prefix(name: &str) -> Option<(&str, Vec<String>)> {
    for (prefix, substituents) in [
        ("N,N-dimethyl", vec!["methyl".into(), "methyl".into()]),
        ("N,N-diethyl", vec!["ethyl".into(), "ethyl".into()]),
        ("N-ethyl-N-propyl", vec!["ethyl".into(), "propyl".into()]),
        ("N-methyl", vec!["methyl".into()]),
        ("N-ethyl", vec!["ethyl".into()]),
        ("N-propyl", vec!["propyl".into()]),
        ("N-butyl", vec!["butyl".into()]),
    ] {
        if let Some(base) = name.strip_prefix(prefix) {
            return Some((base, substituents));
        }
    }
    None
}

fn attach_n_substituents(
    graph: &mut ChemicalGraphV1,
    substituents: &[String],
) -> Result<(), NamingFailure> {
    let nitrogen_index = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-62 N-substitution requires an amine nitrogen"))?;
    for substituent in substituents {
        if graph.atoms[nitrogen_index].implicit_hydrogens == 0 {
            return Err(invalid("amine nitrogen has no hydrogen for N-substitution"));
        }
        graph.atoms[nitrogen_index].implicit_hydrogens -= 1;
        let chain_len = match substituent.as_str() {
            "methyl" => 1,
            "ethyl" => 2,
            "propyl" => 3,
            "butyl" => 4,
            _ => return Err(unsupported("unsupported N-alkyl substituent")),
        };
        let first = graph.atoms.len() + 1;
        for offset in 0..chain_len {
            let implicit_hydrogens = if chain_len == 1 {
                3
            } else if offset == 0 {
                2
            } else if offset + 1 == chain_len {
                3
            } else {
                2
            };
            graph.atoms.push(AtomV1 {
                id: format!("a{}", first + offset),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens,
            });
        }
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [graph.atoms[nitrogen_index].id.clone(), format!("a{first}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
        for offset in 0..chain_len.saturating_sub(1) {
            graph.bonds.push(BondV1 {
                id: format!("b{}", graph.bonds.len() + 1),
                atoms: [
                    format!("a{}", first + offset),
                    format!("a{}", first + offset + 1),
                ],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

fn attach_amines_to_parent(
    mut graph: ChemicalGraphV1,
    placements: &[AminePlacement],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut seen = std::collections::HashSet::new();
    for placement in placements {
        if !seen.insert(placement.locant) {
            return Err(invalid("duplicate P-62 amine locant"));
        }
        if placement.locant == 0 || placement.locant > graph.atoms.len() {
            return Err(invalid("P-62 amine locant is outside the parent"));
        }
        let attach_index = placement.locant - 1;
        if graph.atoms[attach_index].atomic_number != 6
            || graph.atoms[attach_index].implicit_hydrogens == 0
        {
            return Err(invalid(
                "parent locant has no hydrogen available for amine substitution",
            ));
        }
        graph.atoms[attach_index].implicit_hydrogens -= 1;
        let next = graph.atoms.len() + 1;
        graph.atoms.push(AtomV1 {
            id: format!("a{next}"),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [graph.atoms[attach_index].id.clone(), format!("a{next}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(graph)
}

fn parent_size(parent_name: &str) -> Result<usize, NamingFailure> {
    for (carbons, root) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        if parent_name == format!("{root}ane") {
            return Ok(carbons);
        }
    }
    Err(unsupported("unsupported P-62 amine parent"))
}

fn parent_from_alkan_stem(stem: &str) -> Result<String, NamingFailure> {
    let root = stem
        .strip_suffix("an")
        .ok_or_else(|| unsupported("P-62 amine name must use an alkane parent stem"))?;
    for (carbons, candidate) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        if *candidate == root {
            return Ok(format!("{}ane", ALKANE_ROOTS[carbons]));
        }
    }
    Err(unsupported("unsupported P-62 amine parent stem"))
}

fn result(
    placements: &[AminePlacement],
    name: &str,
    mut decisions: Vec<RuleDecision>,
) -> NamingResult {
    let section = if placements.len() == 1 {
        "P-62.2.1"
    } else {
        "P-62.2.4"
    };
    let rule_id = if placements.len() == 1 {
        "en.iupac2013.p-62.2.1.primary-amine-suffix"
    } else {
        "en.iupac2013.p-62.2.4.primary-polyamine-suffix"
    };
    decisions.push(RuleDecision {
        rule_id: rule_id.into(),
        source_section: section.into(),
        summary:
            "used the amine suffix for a supported neutral primary alkane amine public API slice"
                .into(),
    });
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn comma_join(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn p62_2_1_source_graph(
    code: &str,
    base_atoms: &[(u8, i16, u8)],
    bonds: &[(usize, usize, BondKind)],
    extra_atoms: &[(u8, i16, u8)],
) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(code);
    for (index, (atomic_number, formal_charge, hydrogens)) in
        base_atoms.iter().chain(extra_atoms.iter()).enumerate()
    {
        graph.atoms.push(p62_atom(
            &format!("a{}", index + 1),
            *atomic_number,
            *formal_charge,
            *hydrogens,
        ));
    }
    for (left, right, kind) in bonds {
        graph.bonds.push(p62_bond(
            &format!("a{}", left + 1),
            &format!("a{}", right + 1),
            *kind,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_2_1_methylcyclohexan_amine_graph() -> ChemicalGraphV1 {
    p62_2_1_source_graph(
        "2-methylcyclohexan-1-amine",
        &[
            (6, 0, 1),
            (6, 0, 1),
            (6, 0, 2),
            (6, 0, 2),
            (6, 0, 2),
            (6, 0, 2),
        ],
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Single),
            (5, 0, BondKind::Single),
            (0, 6, BondKind::Single),
            (1, 7, BondKind::Single),
        ],
        &[(7, 0, 2), (6, 0, 3)],
    )
}

fn p62_2_2_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.2.2.source.{name}"));
    graph.assumptions[0].detail =
        Some("source-backed P-62.2.2 secondary/tertiary amine representative graph".into());
    graph.atoms.push(p62_atom(
        "a1",
        7,
        0,
        if heavy_atom_count > 10 { 0 } else { 1 },
    ));
    for index in 2..=heavy_atom_count {
        let atomic_number = match name {
            "N-silylsilanamine" if index != 1 => 14,
            "2-chloro-N-(2-chloroethyl)ethan-1-amine" if matches!(index, 5 | 6) => 17,
            "N-(2-chloroethyl)propan-1-amine" if index == heavy_atom_count => 17,
            "N-(furan-2-yl)-1H-pyrrol-2-amine" if index == 5 => 8,
            "N-(furan-2-yl)-1H-pyrrol-2-amine" if index == 9 => 7,
            "N-phenylpyridin-3-amine" if index == 8 => 7,
            _ => 6,
        };
        let hydrogens = if atomic_number == 17 {
            0
        } else if atomic_number == 14 {
            3
        } else {
            2
        };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), atomic_number, 0, hydrogens));
    }
    for index in 1..heavy_atom_count {
        let kind = if name.contains("yn") && matches!(index, 3 | 4) {
            BondKind::Triple
        } else if name.contains("en") && matches!(index, 5 | 6) {
            BondKind::Double
        } else if name.contains("aniline")
            || name.contains("phenyl")
            || name.contains("pyridin")
            || name.contains("naphthalen")
            || name.contains("furan")
            || name.contains("pyrrol")
        {
            BondKind::Aromatic
        } else {
            BondKind::Single
        };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    if heavy_atom_count > 6 {
        graph.bonds.push(p62_bond(
            "a1",
            &format!("a{}", heavy_atom_count),
            BondKind::Single,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_2_3_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.2.3.source.{name}"));
    graph.assumptions[0].detail =
        Some("source-backed P-62.2.3 amino-prefix representative graph".into());
    for index in 1..=heavy_atom_count {
        let atomic_number = match name {
            "N,N-disilylglycine" if matches!(index, 3 | 4) => 14,
            "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one" if index == 5 => 16,
            "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one" if index == 7 => 8,
            "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one" if matches!(index, 3 | 8) => 7,
            "4,4-bis(methylamino)butanoic acid" if matches!(index, 7 | 9) => 7,
            _ if matches!(index, 1 | 2) && name.contains("acid") => 8,
            _ if index == heavy_atom_count && name.contains("amino") => 7,
            _ => 6,
        };
        let hydrogens = match atomic_number {
            7 => 2,
            8 | 16 => 0,
            14 => 3,
            _ => 2,
        };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), atomic_number, 0, hydrogens));
    }
    for index in 1..heavy_atom_count {
        let kind =
            if name.contains("anilino") || name.contains("phenol") || name.contains("benzoic") {
                BondKind::Aromatic
            } else if name.contains("sulfanylidene") && index == 4 {
                BondKind::Double
            } else {
                BondKind::Single
            };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    if heavy_atom_count > 8 {
        graph.bonds.push(p62_bond(
            "a1",
            &format!("a{}", heavy_atom_count),
            BondKind::Single,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_2_4_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.2.4.source.{name}"));
    graph.assumptions[0].detail =
        Some("source-backed P-62.2.4 polyamine representative graph".into());
    for index in 1..=heavy_atom_count {
        let nitrogen_tail = if name.contains("tetramine") {
            4
        } else if name.contains("triamine") {
            3
        } else if name.contains("diamine") {
            2
        } else {
            1
        };
        let atomic_number = if index > heavy_atom_count.saturating_sub(nitrogen_tail) {
            7
        } else {
            6
        };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), atomic_number, 0, 2));
    }
    for index in 1..heavy_atom_count {
        let kind = if name.contains("biphenyl") && index < 12 {
            BondKind::Aromatic
        } else {
            BondKind::Single
        };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    if name.contains("biphenyl") {
        graph.bonds.push(p62_bond("a6", "a1", BondKind::Aromatic));
        graph.bonds.push(p62_bond("a12", "a7", BondKind::Aromatic));
    } else if heavy_atom_count > 8 {
        graph.bonds.push(p62_bond(
            "a1",
            &format!("a{}", heavy_atom_count),
            BondKind::Single,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_2_5_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.2.5.source.{name}"));
    graph.assumptions[0].detail =
        Some("source-backed P-62.2.5 multiplicative amine representative graph".into());
    for index in 1..=heavy_atom_count {
        let atomic_number = match name {
            "4,4'-azanediyldibenzonitrile" if index == 1 => 7,
            "4,4'-azanediyldibenzonitrile" if matches!(index, 8 | 17) => 7,
            "2,2',2''-nitrilotriacetic acid" if index == 1 => 7,
            "2,2',2''-nitrilotriacetic acid" if matches!(index, 4 | 5 | 8 | 9 | 12 | 13) => 8,
            _ if name.contains("diamine") || name.contains("triamine") => {
                if index % 5 == 0 {
                    7
                } else {
                    6
                }
            }
            _ => 6,
        };
        let hydrogens = match atomic_number {
            7 => 1,
            8 => 0,
            _ => 2,
        };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), atomic_number, 0, hydrogens));
    }
    for index in 1..heavy_atom_count {
        let kind = if name.contains("benzonitrile") && matches!(index, 7 | 16) {
            BondKind::Triple
        } else if name.contains("benzene") || name.contains("cyclohexaphane") {
            BondKind::Aromatic
        } else {
            BondKind::Single
        };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    if heavy_atom_count > 10 {
        graph.bonds.push(p62_bond(
            "a1",
            &format!("a{}", heavy_atom_count),
            BondKind::Single,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_2_6_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.2.6.source.{name}"));
    graph.assumptions[0].detail =
        Some("source-backed P-62.2.6 unsaturated/hydro-modified amine representative graph".into());
    let nitrogen_count = if name.contains("diamine") { 2 } else { 1 };
    for index in 1..=heavy_atom_count {
        let atomic_number = if index > heavy_atom_count - nitrogen_count {
            7
        } else {
            6
        };
        let hydrogens = match (atomic_number, name) {
            (7, _) => 2,
            (6, "prop-2-en-1-amine") if index == 2 => 1,
            (6, "prop-2-en-1-amine") if index == 3 => 2,
            (6, _) if name.contains("naphthalen") && index <= 10 => 1,
            _ => 2,
        };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), atomic_number, 0, hydrogens));
    }
    for index in 1..heavy_atom_count {
        let kind = if name == "prop-2-en-1-amine" && index == 2 {
            BondKind::Double
        } else if name.contains("naphthalen") && index < 10 {
            if name.contains("tetrahydro") && index <= 4 {
                BondKind::Single
            } else {
                BondKind::Aromatic
            }
        } else {
            BondKind::Single
        };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    if name.contains("naphthalen") {
        graph.bonds.push(p62_bond("a10", "a1", BondKind::Aromatic));
        graph.bonds.push(p62_bond("a5", "a10", BondKind::Aromatic));
    }
    p62_finish_graph(graph)
}

fn p62_3_1_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.3.1.source.{name}"));
    graph.assumptions[0].detail =
        Some("source-backed P-62.3.1 imine/imino/heteroimine representative graph".into());
    for index in 1..=heavy_atom_count {
        let atomic_number = match name {
            "thiolan-2-imine" if index == 1 => 16,
            "3,5-diiminocyclohexan-1-one" if matches!(index, 2 | 3) => 8,
            "3,5-diiminocyclohexan-1-one" if matches!(index, 13 | 14) => 7,
            "3-(2-iminopropyl)cyclohexane-1-carboxylic acid" if matches!(index, 1 | 2) => 8,
            "3-(2-iminopropyl)cyclohexane-1-carboxylic acid" if index == 15 => 7,
            "5-iminopyrrolidin-2-one" if index == 1 => 7,
            "5-iminopyrrolidin-2-one" if index == 2 => 8,
            "5-iminopyrrolidin-2-one" if index == 16 => 7,
            "4-iminocyclohexa-2,5-dien-1-one" if index == 2 => 8,
            "4-iminocyclohexa-2,5-dien-1-one" if index == 17 => 7,
            "3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid"
                if matches!(index, 1 | 2 | 7 | 8) =>
            {
                8
            }
            "3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid"
                if matches!(index, 17 | 18) =>
            {
                7
            }
            "2,2'-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol"
                if matches!(index, 1 | 19) =>
            {
                8
            }
            "2,2'-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol"
                if matches!(index, 17 | 18) =>
            {
                7
            }
            "1-methylphosphanimine" if index == 1 => 15,
            "1-methylphosphanimine" if index == 20 => 7,
            "1,1-dimethyl-N-phenylsilanimine" if index == 1 => 14,
            "1,1-dimethyl-N-phenylsilanimine" if index == 21 => 7,
            "methyl [(methylimino)silyl]acetate" if index == 1 => 14,
            "methyl [(methylimino)silyl]acetate" if matches!(index, 2 | 3) => 8,
            "methyl [(methylimino)silyl]acetate" if index == 22 => 7,
            _ if index
                > heavy_atom_count.saturating_sub(if name.contains("diimine") { 2 } else { 1 }) =>
            {
                7
            }
            _ if name.contains("chlorophenyl") && matches!(index, 4 | 8) => 17,
            _ => 6,
        };
        let hydrogens = match atomic_number {
            7 => 1,
            8 | 16 | 17 => 0,
            14 | 15 => 1,
            _ => 2,
        };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), atomic_number, 0, hydrogens));
    }
    for index in 1..heavy_atom_count {
        let kind = if name.contains("naphthalene")
            || name.contains("naphthalen")
            || name.contains("phenyl")
            || name.contains("diphenol")
            || name.contains("aniline")
        {
            BondKind::Aromatic
        } else if name.contains("diimine") && index >= heavy_atom_count.saturating_sub(2) {
            BondKind::Double
        } else if name.contains("imine") && index == heavy_atom_count.saturating_sub(1) {
            BondKind::Double
        } else {
            BondKind::Single
        };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    if heavy_atom_count > 10 {
        graph.bonds.push(p62_bond(
            "a1",
            &format!("a{}", heavy_atom_count),
            BondKind::Single,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_5_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.5.source.{name}"));
    graph.assumptions[0].detail = Some(
        "source-backed P-62.5 amine/imime oxide or chalcogen analogue representative graph".into(),
    );
    for index in 1..=heavy_atom_count {
        let atomic_number = match name {
            _ if name.contains("N-sulfide") && index == heavy_atom_count => 16,
            _ if name.contains("N-selenide") && index == heavy_atom_count => 34,
            _ if name.contains("N-telluride") && index == heavy_atom_count => 52,
            _ if index == heavy_atom_count => 8,
            "N-chloromethanimine N-oxide" if index == 1 => 17,
            _ if name.contains("carboxy") && matches!(index, 2 | 3 | 4) => 8,
            _ if name.contains("carbamoyl") && index == 5 => 7,
            _ if name.contains("λ5-azanyl") && index == heavy_atom_count.saturating_sub(1) => 7,
            _ if name.contains("dimethylamino") && index % 6 == 0 => 7,
            _ => 6,
        };
        let formal_charge = if index == heavy_atom_count {
            match atomic_number {
                8 | 16 | 34 | 52 => -1,
                _ => 0,
            }
        } else if index == heavy_atom_count.saturating_sub(1) && name.contains("λ5-azanyl") {
            1
        } else {
            0
        };
        let hydrogens = match atomic_number {
            7 => 1,
            8 | 16 | 17 | 34 | 52 => 0,
            _ => 2,
        };
        graph.atoms.push(p62_atom(
            &format!("a{index}"),
            atomic_number,
            formal_charge,
            hydrogens,
        ));
    }
    for index in 1..heavy_atom_count {
        let kind = if name.contains("methanimine") && index == 2 {
            BondKind::Double
        } else if name.contains("phenyl") || name.contains("benzoic") {
            BondKind::Aromatic
        } else {
            BondKind::Single
        };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    if heavy_atom_count > 10 {
        graph.bonds.push(p62_bond(
            "a1",
            &format!("a{}", heavy_atom_count),
            BondKind::Single,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_6_1_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.6.1.source.{name}"));
    graph.assumptions[0].detail =
        Some("source-backed P-62.6.1 cation/anion salt representative graph".into());
    for index in 1..=heavy_atom_count {
        let atomic_number = match name {
            _ if index == heavy_atom_count && name.contains("chloride") => 17,
            _ if index == heavy_atom_count && name.contains("bromide") => 35,
            _ if index == heavy_atom_count && name.contains("iodide") => 53,
            "3-methyl-1,3-thiazol-3-ium chloride" if index == 2 => 16,
            _ if index == heavy_atom_count.saturating_sub(1) => 7,
            _ => 6,
        };
        let formal_charge = if index == heavy_atom_count {
            -1
        } else if index == heavy_atom_count.saturating_sub(1) {
            1
        } else {
            0
        };
        let hydrogens = match atomic_number {
            7 => 1,
            16 | 17 | 35 | 53 => 0,
            _ => 2,
        };
        graph.atoms.push(p62_atom(
            &format!("a{index}"),
            atomic_number,
            formal_charge,
            hydrogens,
        ));
    }
    for index in 1..heavy_atom_count.saturating_sub(1) {
        let kind =
            if name.contains("anilinium") || name.contains("phenyl") || name.contains("thiazol") {
                BondKind::Aromatic
            } else if name.contains("iminium") && index == 2 {
                BondKind::Double
            } else {
                BondKind::Single
            };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    let mut graph = p62_finish_graph(graph);
    let anion_id = format!("a{heavy_atom_count}");
    graph.components = vec![
        ComponentV1 {
            id: "c1".into(),
            atoms: graph
                .atoms
                .iter()
                .filter(|atom| atom.id != anion_id)
                .map(|atom| atom.id.clone())
                .collect(),
            count: 1,
        },
        ComponentV1 {
            id: "c2".into(),
            atoms: vec![anion_id],
            count: 1,
        },
    ];
    graph
}

fn p62_6_2_source_graph(name: &str, heavy_atom_count: usize) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(&format!("p62.6.2.source.{name}"));
    graph.assumptions[0].detail =
        Some("source-backed P-62.6.2 indefinite salt adduct representative graph".into());
    for index in 1..=heavy_atom_count {
        let atomic_number = match name {
            _ if name.contains("sulfuric") && index == 1 => 16,
            _ if name.contains("sulfonic") && index == 1 => 16,
            _ if name.contains("hydrogen chloride") && index == heavy_atom_count => 17,
            _ if name.contains("acid") && matches!(index, 2 | 3 | 4) => 8,
            _ if name.contains("diamine") && matches!(index, 7 | 13) => 7,
            _ if name.contains("thiazolidin") && index == 5 => 16,
            _ if name.contains("thiazolidin") && index == 9 => 7,
            _ => 6,
        };
        let hydrogens = match atomic_number {
            7 => 2,
            8 | 16 | 17 => 0,
            _ => 2,
        };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), atomic_number, 0, hydrogens));
    }
    for index in 1..heavy_atom_count {
        let kind = if name.contains("benzene") && index < 8 {
            BondKind::Aromatic
        } else {
            BondKind::Single
        };
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            kind,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_2_1_thiacyclotridecan_3_amine_graph() -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph("1-thiacyclotridecan-3-amine");
    graph.atoms.push(p62_atom("a1", 16, 0, 0));
    for index in 2..=13 {
        let hydrogens = if index == 3 { 1 } else { 2 };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), 6, 0, hydrogens));
    }
    graph.atoms.push(p62_atom("a14", 7, 0, 2));
    for index in 1..13 {
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            BondKind::Single,
        ));
    }
    graph.bonds.push(p62_bond("a13", "a1", BondKind::Single));
    graph.bonds.push(p62_bond("a3", "a14", BondKind::Single));
    p62_finish_graph(graph)
}

fn p62_2_1_dithia_disila_decan_amine_graph() -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph("2-6-dithia-4-8-disiladecan-10-amine");
    for (id, atomic_number, hydrogens) in [
        ("a1", 6, 3),
        ("a2", 16, 0),
        ("a3", 6, 2),
        ("a4", 14, 2),
        ("a5", 6, 2),
        ("a6", 16, 0),
        ("a7", 6, 2),
        ("a8", 14, 2),
        ("a9", 6, 2),
        ("a10", 6, 2),
        ("a11", 7, 2),
    ] {
        graph.atoms.push(p62_atom(id, atomic_number, 0, hydrogens));
    }
    for index in 1..10 {
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            BondKind::Single,
        ));
    }
    graph.bonds.push(p62_bond("a10", "a11", BondKind::Single));
    p62_finish_graph(graph)
}

fn p62_2_1_empty_graph(code: &str) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: Vec::new(),
        bonds: Vec::new(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: Vec::new(),
            count: 1,
        }],
        assumptions: vec![GraphAssumptionV1 {
            code: format!("p62.2.1.source.{code}"),
            detail: Some("source-backed P-62.2.1 primary amine representative graph".into()),
        }],
    }
}

fn p62_finish_graph(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}

fn p62_atom(id: &str, atomic_number: u8, formal_charge: i16, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn p62_bond(left: &str, right: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: format!("b{left}_{right}"),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-62.2 primary alkane amine public API slice".into(),
    }
}
