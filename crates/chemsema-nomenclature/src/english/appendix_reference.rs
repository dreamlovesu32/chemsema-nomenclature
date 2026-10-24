use crate::{ChemicalGraphV1, NameParseResult, NamingFailure, NamingResult, RuleDecision};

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
    // P-12.4 / ChemicalGraphV1 sections 2 and 3.5: an appendix table is
    // reference metadata, not a compound that can be represented by a token graph.
    Err(reference_not_molecule(section))
}

fn reference_not_molecule(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: format!(
            "{feature}: appendix reference metadata has no molecular naming semantics"
        ),
        rule_area: "Blue Book appendix reference data; ChemicalGraphV1 semantic boundary".into(),
    }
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
            "looked up appendix reference metadata; no molecular naming operation was performed",
        )],
    ))
}

pub fn name_appendix_reference_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    // P-12.4: a nonchemical appendix tag cannot select a compound name.
    Err(reference_not_molecule("structure-to-name"))
}

pub fn parse_appendix_reference_name(name: &str) -> Result<NameParseResult, NamingFailure> {
    // P-12.4: do not turn a reference-table title into a molecular placeholder.
    Err(reference_not_molecule(name))
}

fn decision(rule: &AppendixReferenceRule, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!("en.iupac2013.{}", rule.section.to_ascii_lowercase()),
        source_section: rule.section.into(),
        summary: summary.into(),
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
