use super::p69_seniority::{p69_transition_metal_atomic_numbers, p69_transition_metal_name};
use crate::engine::EnglishIupac2013Engine;
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::graph_v2::{
    CHEMICAL_GRAPH_V2_SCHEMA, ChemicalGraphV2, InteractionCenterV2, InteractionKindV2,
    InteractionRoleV2, MultiCenterInteractionV2,
};
use crate::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, NamingResult,
    NomenclatureEngine, RuleDecision, RuleSetId,
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6924ParseResultV2 {
    pub graph: ChemicalGraphV2,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6925ParseResultV2 {
    pub graph: ChemicalGraphV2,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6926ParseResultV2 {
    pub graph: ChemicalGraphV2,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum SourceGraph {
    TrisAllylChromium,
    BicycloheptadieneIron,
    MixedRingMolybdenum,
    CycloheptatrienyliumMolybdenum,
    AzuleneDiiron,
    SubstitutedPhenylChromium,
    BoranuidoRhodium,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    graph: SourceGraph,
}

const SPECS: &[Spec] = &[
    spec("tris(η³-allyl)chromium", SourceGraph::TrisAllylChromium),
    spec(
        "[(2,3,5,6-η)-bicyclo[2.2.1]hepta-2,5-diene]tricarbonyliron",
        SourceGraph::BicycloheptadieneIron,
    ),
    spec(
        "dicarbonyl[(1–3-η)-cyclohepta-2,4,6-trien-1-ido](η⁵-cyclopenta-2,4-dien-1-ido)molybdenum",
        SourceGraph::MixedRingMolybdenum,
    ),
    spec(
        "dicarbonyl[(1–3-η)-cyclohepta-2,4,6-trien-1-yl](η⁵-cyclopenta-2,4-dien-1-yl)molybdenum",
        SourceGraph::MixedRingMolybdenum,
    ),
    spec(
        "dicarbonyl[(1–3-η)-cyclohepta-2,4,6-trien-1-ido](η⁵-cyclopentadienido)molybdenum",
        SourceGraph::MixedRingMolybdenum,
    ),
    spec(
        "tricarbonyl(η⁷-cycloheptatrienylium)molybdenum(1+)",
        SourceGraph::CycloheptatrienyliumMolybdenum,
    ),
    spec(
        "tricarbonyl(η⁷-cyclohepta-2,4,6-trien-1-ylium)molybdenum(1+)",
        SourceGraph::CycloheptatrienyliumMolybdenum,
    ),
];

const P6925_NAME: &str =
    "{μ-[2(1–3,3a,8a-η):1(4–6-η)]azulene}-(pentacarbonyl-1κ³C,2κ²C)diiron(Fe–Fe)";
const P6926_SPECS: &[Spec] = &[
    spec(
        "tricarbonyl{1-[2-(diphenylphosphanyl)-η⁶-phenyl]-N,N-dimethylethan-1-amine}chromium",
        SourceGraph::SubstitutedPhenylChromium,
    ),
    spec(
        "[(1,2,5,6-η)-cycloocta-1,5-diene][triphenyl(η⁶-phenyl)boranuido]rhodium",
        SourceGraph::BoranuidoRhodium,
    ),
    spec(
        "[(1,2,5,6-η)-cycloocta-1,5-diene][triphenyl(η⁶-phenyl)borato]rhodium",
        SourceGraph::BoranuidoRhodium,
    ),
];

pub fn p69_2_4_source_names() -> Vec<&'static str> {
    SPECS.iter().map(|spec| spec.name).collect()
}

// P-69.2.4, PDF pp. 777-778: η carries a right superscript equal to
// the number of contiguous ligand atoms bonded to the metal.  When only
// selected unsaturation sites participate, their locants precede η.
pub fn render_p69_eta_descriptor(
    atom_count: usize,
    locants: &[&str],
) -> Result<String, NamingFailure> {
    if atom_count < 2 {
        return Err(invalid(
            "P-69.2.4 eta bonding requires at least two ligand atoms",
        ));
    }
    let superscript = atom_count
        .to_string()
        .chars()
        .map(|digit| match digit {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            _ => unreachable!(),
        })
        .collect::<String>();
    if locants.is_empty() {
        Ok(format!("η{superscript}"))
    } else {
        Ok(format!("({}-η)", locants.join(",")))
    }
}

// P-69.2.4, PDF p. 777: κ is reserved for identifying the single
// ligand atom directly attached to the metal; its element symbol follows κ.
pub fn render_p69_kappa_descriptor(element_symbol: &str) -> Result<String, NamingFailure> {
    if element_symbol.is_empty()
        || !element_symbol
            .chars()
            .next()
            .is_some_and(char::is_uppercase)
        || !element_symbol.chars().skip(1).all(char::is_lowercase)
    {
        return Err(invalid("P-69.2.4 kappa requires an element symbol"));
    }
    Ok(format!("κ{element_symbol}"))
}

// P-69.2.5, PDF p. 778: μ is placed at the front of a bridging
// ligand name.  Colon-separated metal-position clauses preserve which
// haptic atom set belongs to which metal; the ligand name is followed by
// a hyphen.
pub fn render_p69_mu_ligand(
    metal_position_clauses: &[&str],
    ligand_name: &str,
) -> Result<String, NamingFailure> {
    if metal_position_clauses.len() < 2
        || metal_position_clauses
            .iter()
            .any(|clause| clause.is_empty())
        || ligand_name.is_empty()
    {
        return Err(invalid(
            "P-69.2.5 mu requires a ligand bridging at least two specified metal positions",
        ));
    }
    Ok(format!(
        "{{μ-[{}]{}}}-",
        metal_position_clauses.join(":"),
        ligand_name
    ))
}

// P-69.2.4 / P-12.4: structural nonmatch is not a failed chemical construction.
pub fn name_p69_2_4_graph_v2(graph: &ChemicalGraphV2) -> Result<NamingResult, NamingFailure> {
    attempt_p69_2_4_graph_v2(graph)
        .into_result(|| unsupported("not a graph-backed P-69.2.4 source structure"))
}

pub(crate) fn attempt_p69_2_4_graph_v2(
    graph: &ChemicalGraphV2,
) -> crate::family::FamilyAttempt<NamingResult> {
    crate::family::FamilyAttempt::from_recognition(recognize_p69_2_4_graph_v2(graph))
}

fn recognize_p69_2_4_graph_v2(
    graph: &ChemicalGraphV2,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for spec in SPECS {
        let source = source_graph(spec.graph);
        if graph == &source || graph.is_isomorphic_to(&source).map_err(invalid)? {
            return Ok(Some(result(spec)));
        }
    }
    for candidate in p69_2_4_allyl_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(Some(p6924_generated_result(&candidate)));
        }
    }
    Ok(None)
}

pub fn parse_p69_2_4_name_v2(name: &str) -> Result<P6924ParseResultV2, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-69.2.4 name is empty or has outer whitespace"));
    }
    if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        let named = result(spec);
        return Ok(P6924ParseResultV2 {
            graph: source_graph(spec.graph),
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    }
    let candidate = p69_2_4_allyl_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name)
        .ok_or_else(|| unsupported("not a P-69.2.4 source or generated name"))?;
    let named = p6924_generated_result(&candidate);
    Ok(P6924ParseResultV2 {
        graph: candidate.graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Systematic,
    })
}

// P-69.2.5: ownership requires the complete bridging interaction graph.
pub fn name_p69_2_5_graph_v2(graph: &ChemicalGraphV2) -> Result<NamingResult, NamingFailure> {
    attempt_p69_2_5_graph_v2(graph).into_result(|| {
        unsupported_p6925("not the graph-backed P-69.2.5 bridging source structure")
    })
}
pub(crate) fn attempt_p69_2_5_graph_v2(
    graph: &ChemicalGraphV2,
) -> crate::family::FamilyAttempt<NamingResult> {
    crate::family::FamilyAttempt::from_recognition((|| {
        graph.validate().map_err(invalid)?;
        let source = source_graph(SourceGraph::AzuleneDiiron);
        if graph != &source && !graph.is_isomorphic_to(&source).map_err(invalid)? {
            return Ok(None);
        }
        Ok(Some(p6925_result()))
    })())
}

pub fn parse_p69_2_5_name_v2(name: &str) -> Result<P6925ParseResultV2, NamingFailure> {
    if name != P6925_NAME {
        return Err(unsupported_p6925("not the P-69.2.5 source name"));
    }
    let named = p6925_result();
    Ok(P6925ParseResultV2 {
        graph: source_graph(SourceGraph::AzuleneDiiron),
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Systematic,
    })
}

pub fn p69_2_6_source_names() -> Vec<&'static str> {
    P6926_SPECS.iter().map(|spec| spec.name).collect()
}

// P-69.2.6, PDF p. 778: name an organic molecule used as a ligand
// by ordinary substitutive nomenclature, inserting the applicable eta
// descriptors.  This is preferred over a prefix-only description of
// characteristic groups in that organic ligand.
// P-69.2.6 / P-12.4: structural nonmatch is not a failed chemical construction.
pub fn name_p69_2_6_graph_v2(graph: &ChemicalGraphV2) -> Result<NamingResult, NamingFailure> {
    attempt_p69_2_6_graph_v2(graph).into_result(|| {
        unsupported_p6926(
            "not a graph-backed P-69.2.6 source or supported ordinary eta-six arene structure",
        )
    })
}

pub(crate) fn attempt_p69_2_6_graph_v2(
    graph: &ChemicalGraphV2,
) -> crate::family::FamilyAttempt<NamingResult> {
    crate::family::FamilyAttempt::from_recognition(recognize_p69_2_6_graph_v2(graph))
}

fn recognize_p69_2_6_graph_v2(
    graph: &ChemicalGraphV2,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for spec in P6926_SPECS {
        let source = source_graph(spec.graph);
        if graph == &source || graph.is_isomorphic_to(&source).map_err(invalid)? {
            return Ok(Some(p6926_result(spec)));
        }
    }
    if let Some(result) = name_p6926_eta6_arene_tricarbonyl(graph)? {
        return Ok(Some(result));
    }
    Ok(None)
}

pub fn parse_p69_2_6_name_v2(name: &str) -> Result<P6926ParseResultV2, NamingFailure> {
    if let Some(spec) = P6926_SPECS.iter().find(|spec| spec.name == name) {
        let named = p6926_result(spec);
        return Ok(P6926ParseResultV2 {
            graph: source_graph(spec.graph),
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    }
    parse_p6926_eta6_arene_tricarbonyl(name)
}

fn name_p6926_eta6_arene_tricarbonyl(
    graph: &ChemicalGraphV2,
) -> Result<Option<NamingResult>, NamingFailure> {
    let Some((ligand, metal_atomic_number)) = extract_eta6_arene_tricarbonyl(graph)? else {
        return Ok(None);
    };
    let metal_name = p69_transition_metal_name(metal_atomic_number)
        .ok_or_else(|| unsupported_p6926("eta-six acceptor is not a Groups 3-12 metal"))?;
    let ligand_named = ordinary_ligand_name(&ligand)?;
    if !ordinary_ligand_alphabetic_domain(&ligand_named.name) {
        // P-69.2.6/P-12.4: eta-six topology is already recognized. This is
        // an unfinished ligand-ordering realizer, not a structural nonmatch.
        return Err(unsupported_p6926(
            "recognized eta-six arene tricarbonyl requires an unimplemented locanted-ligand ordering realizer",
        ));
    }
    Ok(Some(p6926_generated_result(
        &ligand_named.name,
        metal_name,
        ligand_named.decisions,
    )))
}

fn parse_p6926_eta6_arene_tricarbonyl(name: &str) -> Result<P6926ParseResultV2, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-69.2.6 name is empty or has outer whitespace"));
    }
    let (metal_atomic_number, metal_name) = p69_transition_metal_atomic_numbers()
        .iter()
        .filter_map(|&atomic_number| {
            p69_transition_metal_name(atomic_number).map(|metal| (atomic_number, metal))
        })
        .find(|(_, metal)| name.ends_with(metal))
        .ok_or_else(|| unsupported_p6926("P-69.2.6 name has no supported central metal"))?;
    let ligand_block = &name[..name.len() - metal_name.len()];
    let ligand_name = if let Some(inner) = ligand_block
        .strip_prefix("(η⁶-")
        .and_then(|rest| rest.strip_suffix(")tricarbonyl"))
    {
        inner
    } else if let Some(inner) = ligand_block
        .strip_prefix("tricarbonyl(η⁶-")
        .and_then(|rest| rest.strip_suffix(')'))
    {
        inner
    } else {
        return Err(unsupported_p6926(
            "not a supported eta-six arene tricarbonyl name",
        ));
    };
    if !ordinary_ligand_alphabetic_domain(ligand_name) {
        return Err(unsupported_p6926(
            "ordinary ligand name is outside the reviewed alphabetic domain",
        ));
    }
    let parsed = EnglishIupac2013Engine.parse_name(&NameInput {
        name: ligand_name.into(),
        language: NamingLanguage::English,
        kind: None,
    })?;
    let ordinary = ordinary_ligand_name(&parsed.graph)?;
    if ordinary.name != ligand_name {
        return Err(unsupported_p6926(
            "eta-six ligand is not written in its canonical ordinary form",
        ));
    }
    let ring = unique_six_carbon_cycle(&parsed.graph).ok_or_else(|| {
        unsupported_p6926("ordinary ligand does not contain one unique six-carbon ring")
    })?;
    let graph = assemble_eta6_arene_tricarbonyl(&parsed.graph, &ring, metal_atomic_number)?;
    let named = p6926_generated_result(ligand_name, metal_name, ordinary.decisions);
    if named.name != name {
        return Err(invalid(format!(
            "P-69.2.2 alphabetical ligand order requires `{}`",
            named.name
        )));
    }
    Ok(P6926ParseResultV2 {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Systematic,
    })
}

fn ordinary_ligand_alphabetic_domain(name: &str) -> bool {
    name.as_bytes().first().is_some_and(u8::is_ascii_lowercase)
}

fn ordinary_ligand_name(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let mut last_error = None;
    for kind in [
        NameKind::Preferred,
        NameKind::Retained,
        NameKind::Systematic,
    ] {
        match EnglishIupac2013Engine.name_graph(
            graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind,
            },
        ) {
            Ok(named) => return Ok(named),
            Err(error) => last_error = Some(error),
        }
    }
    Err(last_error.expect("ordinary naming attempts are nonempty"))
}

fn p6926_generated_result(
    ligand_name: &str,
    metal_name: &str,
    mut ligand_decisions: Vec<RuleDecision>,
) -> NamingResult {
    let eta_ligand = format!("(η⁶-{ligand_name})");
    let name = if ligand_name < "carbonyl" {
        format!("{eta_ligand}tricarbonyl{metal_name}")
    } else {
        format!("tricarbonyl{eta_ligand}{metal_name}")
    };
    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-69.2.6.substitutive-ligand".into(),
            source_section: "P-69.2.6".into(),
            summary: "named the represented organic ligand through the ordinary organic naming engine in its canonical preferred or retained form and inserted eta-six for its six donor atoms".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-69.2.2.alphabetical-ligands".into(),
            source_section: "P-69.2.2".into(),
            summary: "ordered the eta ligand and carbonyl ligand alphabetically before the central metal".into(),
        },
    ];
    decisions.append(&mut ligand_decisions);
    NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn result(spec: &Spec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.4.eta".into(),
                source_section: "P-69.2.4".into(),
                summary: "encoded multicentre carbon coordination with eta and its hapticity"
                    .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.4.locants".into(),
                source_section: "P-69.2.4".into(),
                summary:
                    "cited ligand locants where the complete unsaturated system is not coordinated"
                        .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

struct P6924GeneratedCandidate {
    name: String,
    graph: ChemicalGraphV2,
}

fn p69_2_4_allyl_candidates() -> Vec<P6924GeneratedCandidate> {
    // P-69.2.4, PDF p. 777: η³ denotes simultaneous coordination through
    // all three contiguous atoms of an allyl ligand. Generate ligand
    // multiplicity and metal independently; every η³ descriptor below is
    // backed by a three-donor multicentre interaction in GraphV2.
    let mut candidates = Vec::new();
    for &metal_atomic_number in p69_transition_metal_atomic_numbers() {
        let metal_name = p69_transition_metal_name(metal_atomic_number)
            .expect("P-69.2 transition-metal table and generator stay synchronized");
        for ligand_count in 1..=4 {
            let ligand = match ligand_count {
                1 => "(η³-allyl)".to_string(),
                2 => "bis(η³-allyl)".to_string(),
                3 => "tris(η³-allyl)".to_string(),
                4 => "tetrakis(η³-allyl)".to_string(),
                _ => unreachable!(),
            };
            candidates.push(P6924GeneratedCandidate {
                name: format!("{ligand}{metal_name}"),
                graph: p69_2_4_allyl_graph(metal_atomic_number, ligand_count),
            });
        }
    }
    candidates
}

fn p69_2_4_allyl_graph(metal_atomic_number: u8, ligand_count: usize) -> ChemicalGraphV2 {
    let mut builder = V2Builder::new();
    builder.atom("metal", metal_atomic_number, 0, 0);
    for ligand in 1..=ligand_count {
        let ids = (1..=3)
            .map(|position| format!("allyl-{ligand}-{position}"))
            .collect::<Vec<_>>();
        for (position, id) in ids.iter().enumerate() {
            builder.atom(id, 6, if position == 1 { 2 } else { 1 }, 0);
        }
        builder.bond(&ids[0], &ids[1], BondKind::Aromatic);
        builder.bond(&ids[1], &ids[2], BondKind::Aromatic);
        builder.coordinate(&format!("eta3-{ligand}"), &ids, &["metal"]);
    }
    builder.finish()
}

fn p6924_generated_result(candidate: &P6924GeneratedCandidate) -> NamingResult {
    NamingResult {
        name: candidate.name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.4.eta".into(),
                source_section: "P-69.2.4".into(),
                summary: "derived eta-three from each represented three-carbon multicentre allyl interaction".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.4.ligand-multiplicity".into(),
                source_section: "P-69.2.4".into(),
                summary: "multiplied the parenthesized eta ligand name from the number of distinct interactions".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn p6925_result() -> NamingResult {
    // P-69.2.5, PDF p. 778 places the trailing hyphen after the complete
    // braced bridging-group name, before the remaining coordination entity.
    // Build the public source name through the rule-bearing renderer so its
    // punctuation is not merely duplicated in an exact string table.
    let bridging_group = render_p69_mu_ligand(&["2(1–3,3a,8a-η)", "1(4–6-η)"], "azulene")
        .expect("normative P-69.2.5 bridge clauses are valid");
    let name = format!("{bridging_group}(pentacarbonyl-1κ³C,2κ²C)diiron(Fe–Fe)");
    debug_assert_eq!(name, P6925_NAME);
    NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.5.mu".into(),
                source_section: "P-69.2.5".into(),
                summary: "placed mu before the bridging azulene ligand".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.5.eta-position-clauses".into(),
                source_section: "P-69.2.5".into(),
                summary:
                    "kept the colon-separated metal-position clauses and their distinct eta locants"
                        .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.5.direct-metal-bond".into(),
                source_section: "P-69.2.5".into(),
                summary: "cited the represented direct iron-iron bond".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn p6926_result(spec: &Spec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-69.2.6.substitutive-ligand".into(),
            source_section: "P-69.2.6".into(),
            summary:
                "named the organic ligand substitutively and inserted the represented eta descriptors"
                    .into(),
        }],
        warnings: Vec::new(),
    }
}

fn unique_six_carbon_cycle(graph: &ChemicalGraphV1) -> Option<Vec<String>> {
    let carbon_ids = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .map(|atom| atom.id.as_str())
        .collect::<Vec<_>>();
    let mut cycles = Vec::<Vec<String>>::new();
    for start in &carbon_ids {
        let mut path = vec![(*start).to_string()];
        collect_six_cycles(graph, start, start, &mut path, &mut cycles);
    }
    for cycle in &mut cycles {
        cycle.sort();
    }
    cycles.sort();
    cycles.dedup();
    (cycles.len() == 1).then(|| cycles.remove(0))
}

fn collect_six_cycles(
    graph: &ChemicalGraphV1,
    start: &str,
    current: &str,
    path: &mut Vec<String>,
    cycles: &mut Vec<Vec<String>>,
) {
    for bond in graph.bonds.iter().filter(|bond| {
        matches!(
            bond.kind,
            BondKind::Single | BondKind::Double | BondKind::Aromatic
        ) && (bond.atoms[0] == current || bond.atoms[1] == current)
    }) {
        let next = if bond.atoms[0] == current {
            bond.atoms[1].as_str()
        } else {
            bond.atoms[0].as_str()
        };
        if !graph
            .atoms
            .iter()
            .any(|atom| atom.id == next && atom.atomic_number == 6)
        {
            continue;
        }
        if path.len() == 6 {
            if next == start {
                cycles.push(path.clone());
            }
            continue;
        }
        if !path.iter().any(|atom| atom == next) {
            path.push(next.into());
            collect_six_cycles(graph, start, next, path, cycles);
            path.pop();
        }
    }
}

fn assemble_eta6_arene_tricarbonyl(
    ligand: &ChemicalGraphV1,
    ring: &[String],
    metal_atomic_number: u8,
) -> Result<ChemicalGraphV2, NamingFailure> {
    if ligand.components.len() != 1 || ligand.components[0].count != 1 {
        return Err(unsupported_p6926(
            "ordinary eta-six ligand must be one connected component",
        ));
    }
    let mut graph = ChemicalGraphV2::from_v1(ligand);
    let metal_id = fresh_atom_id(&graph.atoms, "p69-metal");
    graph.atoms.push(AtomV1 {
        id: metal_id.clone(),
        atomic_number: metal_atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    for index in 1..=3 {
        let carbon_id = fresh_atom_id(&graph.atoms, &format!("p69-co{index}-c"));
        graph.atoms.push(AtomV1 {
            id: carbon_id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        let oxygen_id = fresh_atom_id(&graph.atoms, &format!("p69-co{index}-o"));
        graph.atoms.push(AtomV1 {
            id: oxygen_id.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        push_unique_bond(&mut graph.bonds, &metal_id, &carbon_id, BondKind::Single);
        push_unique_bond(&mut graph.bonds, &carbon_id, &oxygen_id, BondKind::Triple);
    }
    graph.interactions.push(MultiCenterInteractionV2 {
        id: "p69-eta6".into(),
        kind: InteractionKindV2::Coordination,
        centers: vec![
            InteractionCenterV2 {
                role: InteractionRoleV2::Donor,
                atoms: ring.to_vec(),
            },
            InteractionCenterV2 {
                role: InteractionRoleV2::Acceptor,
                atoms: vec![metal_id],
            },
        ],
    });
    graph.components = vec![ComponentV1 {
        id: "p69-component".into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    }];
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn extract_eta6_arene_tricarbonyl(
    graph: &ChemicalGraphV2,
) -> Result<Option<(ChemicalGraphV1, u8)>, NamingFailure> {
    if graph.interactions.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let interaction = &graph.interactions[0];
    if interaction.kind != InteractionKindV2::Coordination || interaction.centers.len() != 2 {
        return Ok(None);
    }
    let donor = interaction
        .centers
        .iter()
        .find(|center| center.role == InteractionRoleV2::Donor);
    let acceptor = interaction
        .centers
        .iter()
        .find(|center| center.role == InteractionRoleV2::Acceptor);
    let (Some(donor), Some(acceptor)) = (donor, acceptor) else {
        return Ok(None);
    };
    if donor.atoms.len() != 6 || acceptor.atoms.len() != 1 {
        return Ok(None);
    }
    let metal_id = &acceptor.atoms[0];
    let Some(metal) = graph.atoms.iter().find(|atom| atom.id == *metal_id) else {
        return Ok(None);
    };
    if p69_transition_metal_name(metal.atomic_number).is_none()
        || metal.isotope.is_some()
        || metal.formal_charge != 0
        || metal.radical != RadicalState::None
        || metal.implicit_hydrogens != 0
    {
        return Ok(None);
    }
    if donor.atoms.iter().any(|id| {
        !graph
            .atoms
            .iter()
            .any(|atom| atom.id == *id && atom.atomic_number == 6)
    }) || !forms_six_cycle(graph, &donor.atoms)
    {
        return Ok(None);
    }

    let metal_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.contains(metal_id))
        .collect::<Vec<_>>();
    if metal_bonds.len() != 3 {
        return Ok(None);
    }
    let mut removed = vec![metal_id.clone()];
    for metal_bond in metal_bonds {
        if metal_bond.kind != BondKind::Single {
            return Ok(None);
        }
        let carbon_id = if metal_bond.atoms[0] == *metal_id {
            &metal_bond.atoms[1]
        } else {
            &metal_bond.atoms[0]
        };
        let Some(carbon) = graph.atoms.iter().find(|atom| atom.id == *carbon_id) else {
            return Ok(None);
        };
        let carbon_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(carbon_id))
            .collect::<Vec<_>>();
        if carbon.atomic_number != 6 || carbon.implicit_hydrogens != 0 || carbon_bonds.len() != 2 {
            return Ok(None);
        }
        if carbon.isotope.is_some()
            || carbon.formal_charge != 0
            || carbon.radical != RadicalState::None
        {
            return Ok(None);
        }
        let Some(co_bond) = carbon_bonds
            .iter()
            .find(|bond| bond.kind == BondKind::Triple)
        else {
            return Ok(None);
        };
        let oxygen_id = if co_bond.atoms[0] == *carbon_id {
            &co_bond.atoms[1]
        } else {
            &co_bond.atoms[0]
        };
        let oxygen_degree = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(oxygen_id))
            .count();
        let Some(oxygen) = graph.atoms.iter().find(|atom| atom.id == *oxygen_id) else {
            return Ok(None);
        };
        if oxygen.atomic_number != 8
            || oxygen.isotope.is_some()
            || oxygen.formal_charge != 0
            || oxygen.radical != RadicalState::None
            || oxygen.implicit_hydrogens != 0
            || oxygen_degree != 1
        {
            return Ok(None);
        }
        removed.push(carbon_id.clone());
        removed.push(oxygen_id.clone());
    }
    removed.sort();
    removed.dedup();
    if removed.len() != 7 {
        return Ok(None);
    }
    let atoms = graph
        .atoms
        .iter()
        .filter(|atom| !removed.contains(&atom.id))
        .cloned()
        .collect::<Vec<_>>();
    let retained_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            retained_ids.contains(&bond.atoms[0]) && retained_ids.contains(&bond.atoms[1])
        })
        .cloned()
        .collect();
    let ligand = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "p69-ligand".into(),
            atoms: retained_ids,
            count: 1,
        }],
        assumptions: graph.assumptions.clone(),
    };
    if ligand.validate().is_err() {
        return Ok(None);
    }
    let Some(mut cycle) = unique_six_carbon_cycle(&ligand) else {
        return Ok(None);
    };
    let mut donors = donor.atoms.clone();
    cycle.sort();
    donors.sort();
    if cycle != donors {
        return Ok(None);
    }
    Ok(Some((ligand, metal.atomic_number)))
}

fn forms_six_cycle(graph: &ChemicalGraphV2, atom_ids: &[String]) -> bool {
    if atom_ids.len() != 6 {
        return false;
    }
    atom_ids.iter().all(|id| {
        graph
            .bonds
            .iter()
            .filter(|bond| {
                matches!(
                    bond.kind,
                    BondKind::Single | BondKind::Double | BondKind::Aromatic
                ) && bond.atoms.contains(id)
                    && atom_ids.contains(if bond.atoms[0] == *id {
                        &bond.atoms[1]
                    } else {
                        &bond.atoms[0]
                    })
            })
            .count()
            == 2
    })
}

fn fresh_atom_id(atoms: &[AtomV1], stem: &str) -> String {
    if !atoms.iter().any(|atom| atom.id == stem) {
        return stem.into();
    }
    (2..)
        .map(|index| format!("{stem}-{index}"))
        .find(|candidate| !atoms.iter().any(|atom| atom.id == *candidate))
        .expect("unbounded atom-id sequence contains a free identifier")
}

fn push_unique_bond(bonds: &mut Vec<BondV1>, left: &str, right: &str, kind: BondKind) {
    let id = (1..)
        .map(|index| format!("p69-bond-{index}"))
        .find(|candidate| !bonds.iter().any(|bond| bond.id == *candidate))
        .expect("unbounded bond-id sequence contains a free identifier");
    bonds.push(BondV1 {
        id,
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    });
}

fn source_graph(source: SourceGraph) -> ChemicalGraphV2 {
    match source {
        SourceGraph::TrisAllylChromium => tris_allyl_chromium(),
        SourceGraph::BicycloheptadieneIron => bicycloheptadiene_iron(),
        SourceGraph::MixedRingMolybdenum => mixed_ring_molybdenum(),
        SourceGraph::CycloheptatrienyliumMolybdenum => cycloheptatrienylium_molybdenum(),
        SourceGraph::AzuleneDiiron => azulene_diiron(),
        SourceGraph::SubstitutedPhenylChromium => substituted_phenyl_chromium(),
        SourceGraph::BoranuidoRhodium => boranuido_rhodium(),
    }
}

fn tris_allyl_chromium() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("cr", 24, 0, 0);
    for ligand in 1..=3 {
        let ids = (1..=3)
            .map(|position| format!("a{ligand}-{position}"))
            .collect::<Vec<_>>();
        for (position, id) in ids.iter().enumerate() {
            b.atom(id, 6, if position == 1 { 2 } else { 1 }, 0);
        }
        b.bond(&ids[0], &ids[1], BondKind::Aromatic);
        b.bond(&ids[1], &ids[2], BondKind::Aromatic);
        b.coordinate(&format!("eta{ligand}"), &ids, &["cr"]);
    }
    b.finish()
}

fn bicycloheptadiene_iron() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("fe", 26, 0, 0);
    for index in 1..=7 {
        b.atom(&format!("c{index}"), 6, if index == 7 { 2 } else { 1 }, 0);
    }
    for (left, right, kind) in [
        (1, 2, BondKind::Single),
        (2, 3, BondKind::Double),
        (3, 4, BondKind::Single),
        (1, 5, BondKind::Single),
        (5, 6, BondKind::Double),
        (6, 4, BondKind::Single),
        (1, 7, BondKind::Single),
        (7, 4, BondKind::Single),
    ] {
        b.bond(&format!("c{left}"), &format!("c{right}"), kind);
    }
    b.coordinate(
        "eta4",
        &["c2".into(), "c3".into(), "c5".into(), "c6".into()],
        &["fe"],
    );
    b.carbonyls("fe", 3);
    b.finish()
}

fn mixed_ring_molybdenum() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("mo", 42, 0, 0);
    let seven = b.ring("h", 7, 0);
    let five = b.ring("p", 5, -1);
    b.coordinate("eta3", &seven[..3], &["mo"]);
    b.coordinate("eta5", &five, &["mo"]);
    b.carbonyls("mo", 2);
    b.finish()
}

fn cycloheptatrienylium_molybdenum() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("mo", 42, 0, 1);
    let ring = b.ring("t", 7, 1);
    b.coordinate("eta7", &ring, &["mo"]);
    b.carbonyls("mo", 3);
    b.finish()
}

fn azulene_diiron() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("fe1", 26, 0, 0);
    b.atom("fe2", 26, 0, 0);
    b.bond("fe1", "fe2", BondKind::Single);
    for id in ["c1", "c2", "c3", "c3a", "c4", "c5", "c6", "c7", "c8", "c8a"] {
        b.atom(id, 6, 1, 0);
    }
    for (left, right) in [
        ("c1", "c2"),
        ("c2", "c3"),
        ("c3", "c3a"),
        ("c3a", "c8a"),
        ("c8a", "c1"),
        ("c3a", "c4"),
        ("c4", "c5"),
        ("c5", "c6"),
        ("c6", "c7"),
        ("c7", "c8"),
        ("c8", "c8a"),
    ] {
        b.bond(left, right, BondKind::Aromatic);
    }
    b.coordinate(
        "bridge-fe2",
        &[
            "c1".into(),
            "c2".into(),
            "c3".into(),
            "c3a".into(),
            "c8a".into(),
        ],
        &["fe2"],
    );
    b.coordinate(
        "bridge-fe1",
        &["c4".into(), "c5".into(), "c6".into()],
        &["fe1"],
    );
    b.carbonyls("fe1", 3);
    b.carbonyls("fe2", 2);
    b.finish()
}

fn substituted_phenyl_chromium() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("cr", 24, 0, 0);
    let ring = b.ring("ar", 6, 0);
    b.coordinate("eta6", &ring, &["cr"]);
    b.carbonyls("cr", 3);
    for (id, element, hydrogens) in [
        ("ch", 6, 1),
        ("me", 6, 3),
        ("n", 7, 0),
        ("nme1", 6, 3),
        ("nme2", 6, 3),
        ("p", 15, 0),
    ] {
        b.atom(id, element, hydrogens, 0);
    }
    for (left, right) in [
        ("ar1", "ch"),
        ("ch", "me"),
        ("ch", "n"),
        ("n", "nme1"),
        ("n", "nme2"),
        ("ar2", "p"),
    ] {
        b.bond(left, right, BondKind::Single);
    }
    for stem in ["pa", "pb"] {
        let phenyl = b.ring(stem, 6, 0);
        b.bond("p", &phenyl[0], BondKind::Single);
    }
    b.finish()
}

fn boranuido_rhodium() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("rh", 45, 0, 0);
    let cod = b.ring("cod", 8, 0);
    b.coordinate(
        "cod-eta4",
        &[
            cod[0].clone(),
            cod[1].clone(),
            cod[4].clone(),
            cod[5].clone(),
        ],
        &["rh"],
    );
    let coordinated_phenyl = b.ring("bc", 6, 0);
    b.coordinate("phenyl-eta6", &coordinated_phenyl, &["rh"]);
    b.atom("b", 5, 0, -1);
    b.bond("b", &coordinated_phenyl[0], BondKind::Single);
    for stem in ["ba", "bb", "bd"] {
        let phenyl = b.ring(stem, 6, 0);
        b.bond("b", &phenyl[0], BondKind::Single);
    }
    b.finish()
}

pub(super) struct V2Builder {
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
    interactions: Vec<MultiCenterInteractionV2>,
}

impl V2Builder {
    pub(super) fn new() -> Self {
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
            interactions: Vec::new(),
        }
    }

    pub(super) fn atom(&mut self, id: &str, atomic_number: u8, hydrogens: u8, charge: i16) {
        self.atoms.push(AtomV1 {
            id: id.into(),
            atomic_number,
            isotope: None,
            formal_charge: charge,
            radical: RadicalState::None,
            implicit_hydrogens: hydrogens,
        });
    }

    pub(super) fn set_hydrogens(&mut self, id: &str, hydrogens: u8) {
        self.atoms
            .iter_mut()
            .find(|atom| atom.id == id)
            .expect("V2 source builder atom exists")
            .implicit_hydrogens = hydrogens;
    }

    pub(super) fn set_atomic_number(&mut self, id: &str, atomic_number: u8) {
        self.atoms
            .iter_mut()
            .find(|atom| atom.id == id)
            .expect("V2 source builder atom exists")
            .atomic_number = atomic_number;
    }

    pub(super) fn bond(&mut self, left: &str, right: &str, kind: BondKind) {
        self.bonds.push(BondV1 {
            id: format!("b{}", self.bonds.len() + 1),
            atoms: [left.into(), right.into()],
            kind,
            dative_direction: None,
        });
    }

    pub(super) fn coordinate(&mut self, id: &str, donors: &[String], acceptors: &[&str]) {
        let mut centers = vec![InteractionCenterV2 {
            role: InteractionRoleV2::Donor,
            atoms: donors.to_vec(),
        }];
        centers.extend(acceptors.iter().map(|atom| InteractionCenterV2 {
            role: InteractionRoleV2::Acceptor,
            atoms: vec![(*atom).into()],
        }));
        self.interactions.push(MultiCenterInteractionV2 {
            id: id.into(),
            kind: InteractionKindV2::Coordination,
            centers,
        });
    }

    pub(super) fn ring(&mut self, stem: &str, size: usize, charge: i16) -> Vec<String> {
        let ids = (1..=size)
            .map(|index| format!("{stem}{index}"))
            .collect::<Vec<_>>();
        for (index, id) in ids.iter().enumerate() {
            self.atom(id, 6, 1, if index == 0 { charge } else { 0 });
        }
        for index in 0..size {
            self.bond(&ids[index], &ids[(index + 1) % size], BondKind::Aromatic);
        }
        ids
    }

    pub(super) fn carbonyls(&mut self, metal: &str, count: usize) {
        for index in 1..=count {
            let carbon = format!("{metal}-co{index}-c");
            let oxygen = format!("{metal}-co{index}-o");
            self.atom(&carbon, 6, 0, 0);
            self.atom(&oxygen, 8, 0, 0);
            self.bond(metal, &carbon, BondKind::Single);
            self.bond(&carbon, &oxygen, BondKind::Triple);
        }
    }

    pub(super) fn finish(self) -> ChemicalGraphV2 {
        ChemicalGraphV2 {
            schema: CHEMICAL_GRAPH_V2_SCHEMA.into(),
            components: vec![ComponentV1 {
                id: "c1".into(),
                atoms: self.atoms.iter().map(|atom| atom.id.clone()).collect(),
                count: 1,
            }],
            atoms: self.atoms,
            bonds: self.bonds,
            stereo: Vec::new(),
            assumptions: Vec::new(),
            interactions: self.interactions,
        }
    }
}

const fn spec(name: &'static str, graph: SourceGraph) -> Spec {
    Spec { name, graph }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-69.2.4 multicentre organometallic names".into(),
    }
}

fn unsupported_p6925(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-69.2.5 bridging organometallic names".into(),
    }
}

fn unsupported_p6926(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-69.2.6 substitutively named unsaturated ligands".into(),
    }
}
