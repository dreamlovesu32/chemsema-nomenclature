use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6153AciNitroParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const ETHYLIDENEAZINIC_ACID: &str = "ethylideneazinic acid";

pub fn name_p61_5_3_aci_nitro(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    let target = ethylideneazinic_acid_graph();
    if graph.is_isomorphic_to(&target).map_err(invalid)? {
        return Ok(result());
    }
    Err(unsupported(
        "not the supported P-61.5.3 ethylideneazinic-acid source example",
    ))
}

pub fn parse_p61_5_3_aci_nitro(name: &str) -> Result<P6153AciNitroParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.5.3 name has surrounding whitespace or is empty",
        ));
    }
    if name != ETHYLIDENEAZINIC_ACID {
        return Err(unsupported(
            "not the supported P-61.5.3 ethylideneazinic-acid source example",
        ));
    }
    let named = result();
    Ok(P6153AciNitroParseResult {
        graph: ethylideneazinic_acid_graph(),
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn ethylideneazinic_acid_graph() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("a1", 6, 3),
            atom("a2", 6, 1),
            atom("a3", 7, 0),
            atom("a4", 8, 0),
            atom("a5", 8, 1),
        ],
        bonds: vec![
            bond("b1", "a1", "a2", BondKind::Single),
            bond("b2", "a2", "a3", BondKind::Double),
            bond("b3", "a3", "a4", BondKind::Single),
            bond("b4", "a3", "a5", BondKind::Single),
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=5).map(|index| format!("a{index}")).collect(),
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
        name: ETHYLIDENEAZINIC_ACID.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p61.5.3.azinic-acid".into(),
            source_section: "P-61.5.3".into(),
            summary: "used the preselected azinic-acid derivative route instead of the general aci-nitro name".into(),
        }],
        warnings: vec![
            "This is a narrow public API subdomain for P-61.5.3 and is not whole-leaf completion."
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
        rule_area: "P-61.5.3 first public aci-nitro slice".into(),
    }
}
