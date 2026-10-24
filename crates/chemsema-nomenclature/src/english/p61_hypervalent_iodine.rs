use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6133HypervalentIodineParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

// P-61.3.3/P-68.5.1, PDF p. 774: P-61 supplies the hypervalent
// iodine parent-hydride method, while the complete compound is rendered
// with the senior hydroxy suffix as phenyl-λ3-iodanediol.
const DIHYDROXY_PHENYL_LAMBDA3_IODANE: &str = "phenyl-λ3-iodanediol";

pub fn name_p61_3_3_hypervalent_iodine(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    let target = p61_3_3_hypervalent_iodine_graph();
    if graph.is_isomorphic_to(&target).map_err(invalid)? {
        return Ok(result());
    }
    Err(unsupported(
        "not the supported P-61.3.3 lambda3-iodane representative",
    ))
}

pub fn parse_p61_3_3_hypervalent_iodine(
    name: &str,
) -> Result<P6133HypervalentIodineParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61.3.3 name has surrounding whitespace or is empty",
        ));
    }
    if name != DIHYDROXY_PHENYL_LAMBDA3_IODANE {
        return Err(unsupported(
            "not the supported P-61.3.3 lambda3-iodane representative",
        ));
    }
    let named = result();
    Ok(P6133HypervalentIodineParseResult {
        graph: p61_3_3_hypervalent_iodine_graph(),
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

pub(crate) fn p61_3_3_hypervalent_iodine_graph() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("i1", 53, 0),
            atom("o1", 8, 1),
            atom("o2", 8, 1),
            atom("c1", 6, 0),
            atom("c2", 6, 1),
            atom("c3", 6, 1),
            atom("c4", 6, 1),
            atom("c5", 6, 1),
            atom("c6", 6, 1),
        ],
        bonds: vec![
            bond("b_i_o1", "i1", "o1", BondKind::Single),
            bond("b_i_o2", "i1", "o2", BondKind::Single),
            bond("b_i_c1", "i1", "c1", BondKind::Single),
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
            atoms: ["i1", "o1", "o2", "c1", "c2", "c3", "c4", "c5", "c6"]
                .into_iter()
                .map(String::from)
                .collect(),
            count: 1,
        }],
        assumptions: vec![GraphAssumptionV1 {
            code: "P-61.3.3-lambda3-iodane-representative".into(),
            detail: Some("Constructed representative hypervalent iodine structure for the P-61.3.3 I(OH)2-type lambda3-iodane rule.".into()),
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

fn result() -> NamingResult {
    NamingResult {
        name: DIHYDROXY_PHENYL_LAMBDA3_IODANE.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.3.3.lambda3-iodane-prefix".into(),
                source_section: "P-61.3.3".into(),
                summary: "used substitutive nomenclature based on the preselected parent hydride λ3-iodane for an I(OH)2-type compound".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p21.1.2".into(),
                source_section: "P-21.1.2".into(),
                summary: "rendered the nonstandard bonding number with a lambda descriptor".into(),
            },
        ],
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
        rule_area: "P-61.3.3 first public lambda3-iodane slice".into(),
    }
}
