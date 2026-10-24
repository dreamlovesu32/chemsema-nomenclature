//! P-61.3.2 consumers of shared mapped parents and compulsory prefixes.
use crate::graph::ChemicalGraphV1;
use crate::{NamingFailure, NamingResult, RuleDecision};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6132HeteroHalogenParseResult {
    pub parent_name: String,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

pub fn name_p61_3_2_hetero_halogen(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    crate::engine::validate_public_graph_semantics(graph)?;
    // P-61.3.2.1/P-16.5.1.3.1: one mapped parent and actual carbon
    // residues replace the former scalar methyl counts and example answers.
    if let Some(plan) = super::plan::plan_homogeneous_halogen_graph(graph)? {
        return plan.structure.unwrap().render();
    }
    if let Some(plan) = super::plan::plan_mononuclear_halogen_graph(graph)? {
        return plan.structure.unwrap().render();
    }
    // P-61.3.2.3/P-67.1.4.5: complete benzene/group decomposition is
    // shared with the compulsory halogen/chalcogen prefix operation.
    if let Ok(name) = super::p67_prefixes::name_p67_1_4_5_halogen_prefix_benzene(graph) {
        return Ok(compulsory_prefix_result(&name));
    }
    Err(NamingFailure::Unsupported{feature:"outside migrated standard mononuclear/homogeneous-chain halides and halogen/chalcogen-on-benzene domains; other parent/class combinations require their own selection".into(),rule_area:"P-61.3.2".into()})
}

pub fn parse_p61_3_2_hetero_halogen(
    name: &str,
) -> Result<P6132HeteroHalogenParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(NamingFailure::InvalidInput {
            message: "empty or padded P-61.3.2 name".into(),
        });
    }
    // P-12.4/P-29.3.2: chemical interpretation precedes optional selected-
    // form analysis. No regenerated-name equality is a construction gate.
    if let Some(parsed) = super::organic_parser::parse_homogeneous_halide_name(name)? {
        let parent = super::parent_hydrides::homogeneous_acyclic_parent(
            super::parent_graph::element_from_atomic_number(parsed.ast.parent_atomic_number)
                .unwrap(),
            parsed.ast.parent_atoms,
        )
        .unwrap();
        let analysis = super::plan::plan_homogeneous_halogen_graph(&parsed.graph)?
            .and_then(|p| p.structure.unwrap().render().ok());
        return Ok(P6132HeteroHalogenParseResult {
            parent_name: parent,
            graph: parsed.graph,
            canonical_name: analysis
                .as_ref()
                .map(|n| n.name.clone())
                .unwrap_or_else(|| name.into()),
            decisions: analysis.map(|n| n.decisions).unwrap_or_default(),
        });
    }
    if let Some(parsed) = super::organic_parser::parse_mononuclear_name(name)? {
        let parent =
            super::plan::mononuclear_halogen_parent(parsed.ast.parent_atomic_number).unwrap();
        let analysis = super::plan::plan_mononuclear_halogen_graph(&parsed.graph)
            .ok()
            .flatten()
            .and_then(|p| p.structure.unwrap().render().ok());
        let (canonical_name,decisions)=match analysis {
            Some(named)=>(named.name,named.decisions),
            None=>(name.into(),vec![RuleDecision{rule_id:"en.iupac2013.p61.3.2.heteroatom-halogen-prefix".into(),source_section:"P-61.3.2".into(),summary:"interpreted parent and substituent AST into actual bonds; selected-name analysis unavailable".into()}]),
        };
        return Ok(P6132HeteroHalogenParseResult {
            parent_name: parent.name.into(),
            graph: parsed.graph,
            canonical_name,
            decisions,
        });
    }
    if let Ok(graph) = super::p67_prefixes::parse_p67_1_4_5_halogen_prefix_benzene(name) {
        let named = compulsory_prefix_result(name);
        return Ok(P6132HeteroHalogenParseResult {
            parent_name: "benzene".into(),
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    Err(NamingFailure::Unsupported{feature:name.into(),rule_area:"P-61.3.2 direct parent/group grammar outside the migrated mononuclear and homogeneous-chain domains".into()})
}

fn compulsory_prefix_result(name: &str) -> NamingResult {
    NamingResult{name:name.into(),language:crate::NamingLanguage::English,kind:crate::NameKind::Preferred,rule_set:crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions:vec![RuleDecision{rule_id:"en.iupac2013.p61.3.2.heteroatom-halogen-prefix".into(),source_section:"P-61.3.2".into(),summary:"applied the compulsory halogen/chalcogen prefix to the verified benzene attachment".into()},RuleDecision{rule_id:"en.iupac2013.p-67.1.4.5".into(),source_section:"P-67.1.4.5".into(),summary:"derived the prefix from the actual group atoms and terminal chalcogen bonds".into()}],warnings:vec![]}
}
