use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6152HeteroNitroParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const N_METHYL_N_NITROSOUREA: &str = "N-methyl-N-nitrosourea";
const NITROOXY_BUTANOIC_ACID: &str = "2-(tert-butylimino)-3-methyl-3-(nitrooxy)butanoic acid";

pub fn name_p61_5_2_hetero_nitro(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    for (name, target, summary) in [
        (
            N_METHYL_N_NITROSOUREA,
            n_methyl_n_nitrosourea_graph(),
            "used N-nitroso prefix nomenclature for the source-backed heteroatom-attached nitroso urea example",
        ),
        (
            NITROOXY_BUTANOIC_ACID,
            nitrooxy_butanoic_acid_graph(),
            "used nitrooxy prefix nomenclature under senior carboxylic-acid parent control for the source-backed heteroatom-attached nitro example",
        ),
    ] {
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(name, summary));
        }
    }
    Err(unsupported(
        "not a supported P-61.5.2 heteroatom-attached nitro/nitroso source example",
    ))
}

pub fn parse_p61_5_2_hetero_nitro(
    name: &str,
) -> Result<P6152HeteroNitroParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.5.2 name has surrounding whitespace or is empty",
        ));
    }
    let (graph, summary) = match name {
        N_METHYL_N_NITROSOUREA => (
            n_methyl_n_nitrosourea_graph(),
            "used N-nitroso prefix nomenclature for the source-backed heteroatom-attached nitroso urea example",
        ),
        NITROOXY_BUTANOIC_ACID => (
            nitrooxy_butanoic_acid_graph(),
            "used nitrooxy prefix nomenclature under senior carboxylic-acid parent control for the source-backed heteroatom-attached nitro example",
        ),
        _ => {
            return Err(unsupported(
                "not a supported P-61.5.2 heteroatom-attached nitro/nitroso source example",
            ));
        }
    };
    let named = result(name, summary);
    Ok(P6152HeteroNitroParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn n_methyl_n_nitrosourea_graph() -> ChemicalGraphV1 {
    // P-61.5.2: N-methyl-N-nitrosourea demonstrates that N-attached nitroso remains a prefix
    // and does not lengthen the nitrogen chain.
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("a1", 6, 0),
            atom("a2", 8, 0),
            atom("a3", 7, 2),
            atom("a4", 7, 0),
            atom("a5", 6, 3),
            atom("a6", 7, 0),
            atom("a7", 8, 0),
        ],
        bonds: vec![
            bond("b1", "a1", "a2", BondKind::Double),
            bond("b2", "a1", "a3", BondKind::Single),
            bond("b3", "a1", "a4", BondKind::Single),
            bond("b4", "a4", "a5", BondKind::Single),
            bond("b5", "a4", "a6", BondKind::Single),
            bond("b6", "a6", "a7", BondKind::Double),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=7).map(|index| format!("a{index}")).collect(),
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    }
}

fn nitrooxy_butanoic_acid_graph() -> ChemicalGraphV1 {
    // P-61.5.2: a senior carboxylic-acid parent controls the name, while heteroatom-attached
    // nitro is expressed as the nitrooxy prefix.
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("a1", 6, 0),
            atom("a2", 8, 0),
            atom("a3", 8, 1),
            atom("a4", 6, 0),
            atom("a5", 7, 0),
            atom("a6", 6, 0),
            atom("a7", 6, 3),
            atom("a8", 6, 3),
            atom("a9", 6, 3),
            atom("a10", 6, 0),
            atom("a11", 6, 3),
            atom("a12", 6, 3),
            atom("a13", 8, 0),
            atom_charged("a14", 7, 1, 0),
            atom("a15", 8, 0),
            atom_charged("a16", 8, -1, 0),
        ],
        bonds: vec![
            bond("b1", "a1", "a2", BondKind::Double),
            bond("b2", "a1", "a3", BondKind::Single),
            bond("b3", "a1", "a4", BondKind::Single),
            bond("b4", "a4", "a5", BondKind::Double),
            bond("b5", "a5", "a6", BondKind::Single),
            bond("b6", "a6", "a7", BondKind::Single),
            bond("b7", "a6", "a8", BondKind::Single),
            bond("b8", "a6", "a9", BondKind::Single),
            bond("b9", "a4", "a10", BondKind::Single),
            bond("b10", "a10", "a11", BondKind::Single),
            bond("b11", "a10", "a12", BondKind::Single),
            bond("b12", "a10", "a13", BondKind::Single),
            bond("b13", "a13", "a14", BondKind::Single),
            bond("b14", "a14", "a15", BondKind::Double),
            bond("b15", "a14", "a16", BondKind::Single),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=16).map(|index| format!("a{index}")).collect(),
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    }
}

fn atom(id: &str, atomic_number: u8, implicit_hydrogens: u8) -> AtomV1 {
    atom_charged(id, atomic_number, 0, implicit_hydrogens)
}

fn atom_charged(id: &str, atomic_number: u8, formal_charge: i16, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn bond(id: &str, a: &str, b: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [a.into(), b.into()],
        kind,
        dative_direction: None,
    }
}

fn result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p61.5.2.heteroatom-nitroso-prefix".into(),
            source_section: "P-61.5.2".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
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
        rule_area: "P-61.5.2 first public heteroatom-attached nitroso slice".into(),
    }
}
