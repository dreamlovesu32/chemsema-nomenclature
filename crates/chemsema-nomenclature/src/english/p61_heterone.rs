use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P616HeteroneParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

// P-61.6: source-cache review confirmed the lambda descriptor in λ5-phosphanedione despite
// mojibake in the extracted text.
const PHENYL_LAMBDA5_PHOSPHANEDIONE: &str = "phenyl-λ5-phosphanedione";
const ISOBUTYLAMINO_ARSANONE: &str = "[(2-methylpropyl)amino]arsanone";
const OXOPHOSPHANYL_PROPANOIC_ACID: &str = "3-(oxophosphanyl)propanoic acid";

pub fn name_p61_6_heterone(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    for (name, target, summary) in [
        (
            PHENYL_LAMBDA5_PHOSPHANEDIONE,
            phenyl_lambda5_phosphanedione_graph(),
            "used the heterone phosphanedione route and rejected obsolete phospho-style nomenclature",
        ),
        (
            ISOBUTYLAMINO_ARSANONE,
            isobutylamino_arsanone_graph(),
            "used the heterone arsanone route and rejected obsolete arsenoso-style nomenclature",
        ),
        (
            OXOPHOSPHANYL_PROPANOIC_ACID,
            oxophosphanyl_propanoic_acid_graph(),
            "used the oxophosphanyl prefix route because a senior carboxylic-acid suffix controls the parent",
        ),
    ] {
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(name, summary));
        }
    }
    Err(unsupported(
        "not a supported P-61.6 heterone source or prefix example",
    ))
}

pub fn parse_p61_6_heterone(name: &str) -> Result<P616HeteroneParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.6 name has surrounding whitespace or is empty",
        ));
    }
    let (graph, summary) = match name {
        PHENYL_LAMBDA5_PHOSPHANEDIONE => (
            phenyl_lambda5_phosphanedione_graph(),
            "used the heterone phosphanedione route and rejected obsolete phospho-style nomenclature",
        ),
        ISOBUTYLAMINO_ARSANONE => (
            isobutylamino_arsanone_graph(),
            "used the heterone arsanone route and rejected obsolete arsenoso-style nomenclature",
        ),
        OXOPHOSPHANYL_PROPANOIC_ACID => (
            oxophosphanyl_propanoic_acid_graph(),
            "used the oxophosphanyl prefix route because a senior carboxylic-acid suffix controls the parent",
        ),
        _ => {
            return Err(unsupported(
                "not a supported P-61.6 heterone source or prefix example",
            ));
        }
    };
    let named = result(name, summary);
    Ok(P616HeteroneParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn phenyl_lambda5_phosphanedione_graph() -> ChemicalGraphV1 {
    // P-61.6 source: phenyl-λ5-phosphanedione is the preferred heterone name; the source
    // explicitly rejects obsolete phosphobenzene/phospho-style wording.
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("p1", 15, 0),
            atom("o1", 8, 0),
            atom("o2", 8, 0),
            atom("c1", 6, 0),
            atom("c2", 6, 1),
            atom("c3", 6, 1),
            atom("c4", 6, 1),
            atom("c5", 6, 1),
            atom("c6", 6, 1),
        ],
        bonds: vec![
            bond("b_p_o1", "p1", "o1", BondKind::Double),
            bond("b_p_o2", "p1", "o2", BondKind::Double),
            bond("b_p_c1", "p1", "c1", BondKind::Single),
            bond("b_c1_c2", "c1", "c2", BondKind::Double),
            bond("b_c2_c3", "c2", "c3", BondKind::Single),
            bond("b_c3_c4", "c3", "c4", BondKind::Double),
            bond("b_c4_c5", "c4", "c5", BondKind::Single),
            bond("b_c5_c6", "c5", "c6", BondKind::Double),
            bond("b_c6_c1", "c6", "c1", BondKind::Single),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: ["p1", "o1", "o2", "c1", "c2", "c3", "c4", "c5", "c6"]
                .into_iter()
                .map(String::from)
                .collect(),
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    }
}

fn isobutylamino_arsanone_graph() -> ChemicalGraphV1 {
    // P-61.6 source: [(2-methylpropyl)amino]arsanone is preferred over the arsenoso-style
    // alternative.
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("as1", 33, 1),
            atom("o1", 8, 0),
            atom("n1", 7, 1),
            atom("c1", 6, 2),
            atom("c2", 6, 1),
            atom("c3", 6, 3),
            atom("c4", 6, 3),
        ],
        bonds: vec![
            bond("b_as_o", "as1", "o1", BondKind::Double),
            bond("b_as_n", "as1", "n1", BondKind::Single),
            bond("b_n_c1", "n1", "c1", BondKind::Single),
            bond("b_c1_c2", "c1", "c2", BondKind::Single),
            bond("b_c2_c3", "c2", "c3", BondKind::Single),
            bond("b_c2_c4", "c2", "c4", BondKind::Single),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: ["as1", "o1", "n1", "c1", "c2", "c3", "c4"]
                .into_iter()
                .map(String::from)
                .collect(),
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    }
}

fn oxophosphanyl_propanoic_acid_graph() -> ChemicalGraphV1 {
    // P-61.6: when a senior suffix controls the parent, the heterone group is expressed as
    // an oxophosphanyl/dioxo-lambda5-phosphanyl-type prefix.
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("c1", 6, 0),
            atom("o1", 8, 0),
            atom("o2", 8, 1),
            atom("c2", 6, 2),
            atom("c3", 6, 2),
            atom("p1", 15, 1),
            atom("o3", 8, 0),
        ],
        bonds: vec![
            bond("b_c1_o1", "c1", "o1", BondKind::Double),
            bond("b_c1_o2", "c1", "o2", BondKind::Single),
            bond("b_c1_c2", "c1", "c2", BondKind::Single),
            bond("b_c2_c3", "c2", "c3", BondKind::Single),
            bond("b_c3_p1", "c3", "p1", BondKind::Single),
            bond("b_p1_o3", "p1", "o3", BondKind::Double),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: ["c1", "o1", "o2", "c2", "c3", "p1", "o3"]
                .into_iter()
                .map(String::from)
                .collect(),
            count: 1,
        }],
        assumptions: vec![GraphAssumptionV1 {
            code: "p61.6.constructed.senior-suffix-oxophosphanyl-prefix".into(),
            detail: Some(
                "constructed representative for the P-61.6 senior-suffix prefix route".into(),
            ),
        }],
    }
}

fn atom(id: &str, atomic_number: u8, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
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
            rule_id: "en.iupac2013.p61.6.heterone".into(),
            source_section: "P-61.6".into(),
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
        rule_area: "P-61.6 first public heterone slice".into(),
    }
}
