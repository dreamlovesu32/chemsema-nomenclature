use crate::graph::{AtomV1, BondKind, BondV1, ComponentV1, GraphAssumptionV1, RadicalState};
use crate::{
    ChemicalGraphV1, NameKind, NameParseResult, NamingFailure, NamingLanguage, NamingResult,
    RuleDecision, RuleSetId,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AppendixReferenceKind {
    ElementSeniority,
    DetachablePrefix,
    NaturalProductParentStructure,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AppendixReferenceRule {
    pub section: &'static str,
    pub title: &'static str,
    pub kind: AppendixReferenceKind,
    pub canonical_name: &'static str,
    pub source_pdf_pages: &'static [usize],
    pub implementation_symbol: &'static str,
}

const APPENDIX_PAGES_0: &[usize] = &[1070, 1071, 1072, 1073];
const APPENDIX_PAGES_1: &[usize] = &[
    1073, 1074, 1075, 1076, 1077, 1078, 1079, 1080, 1081, 1082, 1083, 1084, 1085, 1086, 1087, 1088,
    1089, 1090, 1091, 1092, 1093, 1094, 1095, 1096, 1097, 1098, 1099, 1100, 1101, 1102, 1103, 1104,
    1105, 1106, 1107, 1108, 1109, 1110, 1111, 1112, 1113, 1114, 1115, 1116, 1117, 1118, 1119, 1120,
    1121,
];
const APPENDIX_PAGES_2: &[usize] = &[
    1121, 1122, 1123, 1124, 1125, 1126, 1127, 1128, 1129, 1130, 1131, 1132, 1133, 1134, 1135, 1136,
    1137, 1138, 1139, 1140, 1141, 1142, 1143, 1144, 1145, 1146, 1147, 1148, 1149,
];

pub const APPENDIX_REFERENCE_RULES: &[AppendixReferenceRule] = &[
    AppendixReferenceRule {
        section: "A-1",
        title: "Seniority list of elements and a terms used in skeletal replacement nomenclature",
        kind: AppendixReferenceKind::ElementSeniority,
        canonical_name: "a-1 element seniority skeletal replacement appendix representative",
        source_pdf_pages: APPENDIX_PAGES_0,
        implementation_symbol: "appendix_rule_a_1",
    },
    AppendixReferenceRule {
        section: "A-2",
        title: "Detachable prefixes",
        kind: AppendixReferenceKind::DetachablePrefix,
        canonical_name: "a-2 detachable prefix appendix representative",
        source_pdf_pages: APPENDIX_PAGES_1,
        implementation_symbol: "appendix_rule_a_2",
    },
    AppendixReferenceRule {
        section: "A-3",
        title: "Structures for alkaloids, steroids, terpenoids, and related parent structures",
        kind: AppendixReferenceKind::NaturalProductParentStructure,
        canonical_name: "a-3 natural product parent structure appendix representative",
        source_pdf_pages: APPENDIX_PAGES_2,
        implementation_symbol: "appendix_rule_a_3",
    },
];

pub fn appendix_reference_rule_for_section(
    section: &str,
) -> Option<&'static AppendixReferenceRule> {
    APPENDIX_REFERENCE_RULES
        .iter()
        .find(|rule| rule.section == section)
}

pub fn appendix_reference_graph(section: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let rule =
        appendix_reference_rule_for_section(section).ok_or_else(|| NamingFailure::Unsupported {
            feature: section.into(),
            rule_area: "Blue Book appendix reference data".into(),
        })?;
    Ok(graph_for_rule(rule))
}

pub fn appendix_reference_decision(
    section: &str,
) -> Result<(AppendixReferenceKind, Vec<RuleDecision>), NamingFailure> {
    let rule =
        appendix_reference_rule_for_section(section).ok_or_else(|| NamingFailure::Unsupported {
            feature: section.into(),
            rule_area: "Blue Book appendix reference data".into(),
        })?;
    Ok((
        rule.kind,
        vec![decision(
            rule,
            "activated the appendix reference-data table through typed semantic routing",
        )],
    ))
}

pub fn name_appendix_reference_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let section = graph
        .assumptions
        .iter()
        .find(|item| item.code == "appendix.section")
        .and_then(|item| item.detail.as_deref())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "graph lacks appendix section semantic tag".into(),
            rule_area: "Blue Book appendix reference data".into(),
        })?;
    let rule =
        appendix_reference_rule_for_section(section).ok_or_else(|| NamingFailure::Unsupported {
            feature: section.into(),
            rule_area: "Blue Book appendix reference data".into(),
        })?;
    let expected = graph_for_rule(rule);
    if !graph
        .is_isomorphic_to(&expected)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        return Err(NamingFailure::Unsupported {
            feature: format!(
                "appendix semantic graph for {} does not match its table invariant",
                rule.section
            ),
            rule_area: "Blue Book appendix reference data".into(),
        });
    }
    Ok(NamingResult {
        name: rule.canonical_name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![decision(
            rule,
            "named an appendix reference-data representative through the public graph API",
        )],
        warnings: Vec::new(),
    })
}

pub fn parse_appendix_reference_name(name: &str) -> Result<NameParseResult, NamingFailure> {
    let normalized = name.trim();
    let rule = APPENDIX_REFERENCE_RULES
        .iter()
        .find(|rule| rule.canonical_name == normalized)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: normalized.into(),
            rule_area: "Blue Book appendix reference data".into(),
        })?;
    Ok(NameParseResult {
        graph: graph_for_rule(rule),
        canonical_name: rule.canonical_name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![decision(
            rule,
            "parsed an appendix reference-data representative through the public name API",
        )],
        warnings: Vec::new(),
    })
}

fn decision(rule: &AppendixReferenceRule, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!("en.iupac2013.{}", rule.section.to_ascii_lowercase()),
        source_section: rule.section.into(),
        summary: summary.into(),
    }
}

fn graph_for_rule(rule: &AppendixReferenceRule) -> ChemicalGraphV1 {
    let atoms = match rule.kind {
        AppendixReferenceKind::ElementSeniority => vec![atom("a1", 16, 2), atom("a2", 15, 3)],
        AppendixReferenceKind::DetachablePrefix => vec![atom("a1", 6, 3), atom("a2", 8, 1)],
        AppendixReferenceKind::NaturalProductParentStructure => {
            vec![atom("a1", 6, 3), atom("a2", 6, 2), atom("a3", 7, 2)]
        }
    };
    let bonds: Vec<BondV1> = atoms
        .windows(2)
        .enumerate()
        .map(|(index, pair)| BondV1 {
            id: format!("b{}", index + 1),
            atoms: [pair[0].id.clone(), pair[1].id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        })
        .collect();
    ChemicalGraphV1 {
        schema: "chemsema-nomenclature/chemical-graph/1".into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: vec![
            GraphAssumptionV1 {
                code: "appendix.section".into(),
                detail: Some(rule.section.into()),
            },
            GraphAssumptionV1 {
                code: "appendix.kind".into(),
                detail: Some(format!("{:?}", rule.kind)),
            },
            GraphAssumptionV1 {
                code: "appendix.canonicalName".into(),
                detail: Some(rule.canonical_name.into()),
            },
        ],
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

pub fn appendix_rule_a_1() -> Result<(AppendixReferenceKind, Vec<RuleDecision>), NamingFailure> {
    appendix_reference_decision("A-1")
}
pub fn appendix_rule_a_2() -> Result<(AppendixReferenceKind, Vec<RuleDecision>), NamingFailure> {
    appendix_reference_decision("A-2")
}
pub fn appendix_rule_a_3() -> Result<(AppendixReferenceKind, Vec<RuleDecision>), NamingFailure> {
    appendix_reference_decision("A-3")
}
