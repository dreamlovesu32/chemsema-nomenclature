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

const PHENYL_LAMBDA5_PHOSPHANEDIONE: &str = "phenyl-λ5-phosphanedione";

pub fn name_p61_6_heterone(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    let target = phenyl_lambda5_phosphanedione_graph();
    if graph.is_isomorphic_to(&target).map_err(invalid)? {
        return Ok(result());
    }
    Err(unsupported(
        "not the supported P-61.6 phenyl lambda5 phosphanedione source example",
    ))
}

pub fn parse_p61_6_heterone(name: &str) -> Result<P616HeteroneParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.6 name has surrounding whitespace or is empty",
        ));
    }
    if name != PHENYL_LAMBDA5_PHOSPHANEDIONE {
        return Err(unsupported(
            "not the supported P-61.6 phenyl lambda5 phosphanedione source example",
        ));
    }
    let named = result();
    Ok(P616HeteroneParseResult {
        graph: phenyl_lambda5_phosphanedione_graph(),
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn phenyl_lambda5_phosphanedione_graph() -> ChemicalGraphV1 {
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

fn result() -> NamingResult {
    NamingResult {
        name: PHENYL_LAMBDA5_PHOSPHANEDIONE.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p61.6.heterone".into(),
            source_section: "P-61.6".into(),
            summary: "used the heterone phosphanedione route and rejected obsolete phospho-style nomenclature".into(),
        }],
        warnings: vec![
            "This is a narrow public API subdomain for P-61.6 and is not whole-leaf completion."
                .into(),
        ],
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
