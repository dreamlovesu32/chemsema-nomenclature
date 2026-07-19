use std::cmp::Ordering;

use crate::RuleDecision;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RuleDirection {
    StructureToName,
    NameToStructure,
    Both,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RuleStatus {
    Implemented,
    Verified,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RuleRecord {
    pub rule_id: &'static str,
    pub source_section: &'static str,
    pub direction: RuleDirection,
    pub status: RuleStatus,
}

pub const ENGLISH_HYDROCARBON_RULES: &[RuleRecord] = &[
    rule(
        "en.iupac2013.alkane.scope",
        "P-15",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.hydrocarbon.acyclic.scope",
        "P-31.1.2",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p14.5.2",
        "P-14.5.2",
        RuleDirection::StructureToName,
    ),
    rule("en.iupac2013.p15.1.7.1", "P-15.1.7.1", RuleDirection::Both),
    rule("en.iupac2013.p22.1.1", "P-22.1", RuleDirection::Both),
    rule("en.iupac2013.p23.2.2", "P-23.2.2", RuleDirection::Both),
    rule("en.iupac2013.p23.2.3", "P-23.2.3", RuleDirection::Both),
    rule("en.iupac2013.p24.2.1", "P-24.2.1", RuleDirection::Both),
    rule("en.iupac2013.p31.1.1.1", "P-31.1.1", RuleDirection::Both),
    rule("en.iupac2013.p31.1.2.2.1", "P-31.1.2", RuleDirection::Both),
    rule("en.iupac2013.p31.1.3", "P-31.1.3", RuleDirection::Both),
    rule("en.iupac2013.p31.1.4.1", "P-31.1.4", RuleDirection::Both),
    rule(
        "en.iupac2013.p32.1.1",
        "P-32.1.1",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p44.1.2.2",
        "P-44.1.2.2",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p44.3.2",
        "P-44.3.2",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p44.4.1.1",
        "P-44.4.1.1",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p44.4.1.2",
        "P-44.4.1.2",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p45.2",
        "P-45.2",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p45.2.1",
        "P-45.2.1",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p45.2.2",
        "P-45.2.2",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p45.2.3",
        "P-45.2.3",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p46.1",
        "P-46.1",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p46.1.unsaturated",
        "P-46.1",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.p57.1",
        "P-57.1",
        RuleDirection::StructureToName,
    ),
    rule(
        "en.iupac2013.parse.hydrocarbon.current-slice",
        "P-22, P-23, P-24, P-31",
        RuleDirection::NameToStructure,
    ),
    rule(
        "en.iupac2013.parent.unbranched-functional-chain",
        "P-44",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.oxygen.alcohol",
        "P-63.1.2",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.oxygen.ketone",
        "P-64.2.2",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.oxygen.aldehyde",
        "P-66.6",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.oxygen.carboxylicacid",
        "P-65.1",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.functional.seniority",
        "P-41, P-44, P-64.7.1, P-66.6.4",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.functional.prefix.oxo-hydroxy",
        "P-63.1.4, P-64.5, P-66.6.1.3",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.functional.parent-and-alkyl-prefixes",
        "P-44, P-45",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.functional.unsaturated-parent",
        "P-31, P-63.1.2, P-64.2.2, P-65.1, P-66.6",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p61.3.1.halogen-prefix",
        "P-61.3.1",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p14.3.5.halogen-locants",
        "P-14.3.5",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p61.3.4.haloform-retained",
        "P-61.3.4",
        RuleDirection::Both,
    ),
    rule("en.iupac2013.p16.0", "P-16.0", RuleDirection::Both),
    rule("en.iupac2013.p16.1", "P-16.1", RuleDirection::Both),
    rule("en.iupac2013.p16.2.1", "P-16.2.1", RuleDirection::Both),
    rule("en.iupac2013.p16.2.2", "P-16.2.2", RuleDirection::Both),
    rule("en.iupac2013.p16.2.3", "P-16.2.3", RuleDirection::Both),
    rule("en.iupac2013.p16.2.4", "P-16.2.4", RuleDirection::Both),
    rule("en.iupac2013.p16.2.5", "P-16.2.5", RuleDirection::Both),
    rule("en.iupac2013.p16.3.1", "P-16.3.1", RuleDirection::Both),
    rule("en.iupac2013.p16.3.2", "P-16.3.2", RuleDirection::Both),
    rule("en.iupac2013.p16.3.3", "P-16.3.3", RuleDirection::Both),
    rule("en.iupac2013.p16.3.4", "P-16.3.4", RuleDirection::Both),
    rule("en.iupac2013.p16.3.5", "P-16.3.5", RuleDirection::Both),
    rule("en.iupac2013.p16.3.6", "P-16.3.6", RuleDirection::Both),
    rule("en.iupac2013.p16.4.1", "P-16.4.1", RuleDirection::Both),
    rule("en.iupac2013.p16.4.2", "P-16.4.2", RuleDirection::Both),
    rule("en.iupac2013.p16.4.3", "P-16.4.3", RuleDirection::Both),
    rule("en.iupac2013.p16.5.1", "P-16.5.1", RuleDirection::Both),
    rule("en.iupac2013.p16.5.2", "P-16.5.2", RuleDirection::Both),
    rule("en.iupac2013.p16.5.3", "P-16.5.3", RuleDirection::Both),
    rule("en.iupac2013.p16.5.4", "P-16.5.4", RuleDirection::Both),
    rule("en.iupac2013.p16.6.1", "P-16.6.1", RuleDirection::Both),
    rule("en.iupac2013.p16.6.2", "P-16.6.2", RuleDirection::Both),
    rule("en.iupac2013.p16.6.3", "P-16.6.3", RuleDirection::Both),
    rule("en.iupac2013.p16.6.4", "P-16.6.4", RuleDirection::Both),
    rule("en.iupac2013.p16.7.1", "P-16.7.1", RuleDirection::Both),
    rule("en.iupac2013.p16.7.2", "P-16.7.2", RuleDirection::Both),
    rule("en.iupac2013.p16.8.1", "P-16.8.1", RuleDirection::Both),
    rule("en.iupac2013.p16.8.2", "P-16.8.2", RuleDirection::Both),
    rule("en.iupac2013.p16.9.1", "P-16.9.1", RuleDirection::Both),
    rule("en.iupac2013.p16.9.2", "P-16.9.2", RuleDirection::Both),
    rule("en.iupac2013.p16.9.3", "P-16.9.3", RuleDirection::Both),
    rule("en.iupac2013.p16.9.4", "P-16.9.4", RuleDirection::Both),
    rule("en.iupac2013.p16.9.5", "P-16.9.5", RuleDirection::Both),
    rule("en.iupac2013.p16.9.6", "P-16.9.6", RuleDirection::Both),
    rule("en.iupac2013.p14.1.1", "P-14.1.1", RuleDirection::Both),
    rule("en.iupac2013.p14.1.2", "P-14.1.2", RuleDirection::Both),
    rule("en.iupac2013.p14.1.3", "P-14.1.3", RuleDirection::Both),
    rule("en.iupac2013.p14.2.1", "P-14.2.1", RuleDirection::Both),
    rule("en.iupac2013.p14.2.2", "P-14.2.2", RuleDirection::Both),
    rule("en.iupac2013.p14.2.3", "P-14.2.3", RuleDirection::Both),
    rule("en.iupac2013.p14.3.1", "P-14.3.1", RuleDirection::Both),
    rule("en.iupac2013.p10", "P-10", RuleDirection::Both),
    rule("en.iupac2013.p11", "P-11", RuleDirection::Both),
    rule("en.iupac2013.p12.1", "P-12.1", RuleDirection::Both),
    rule("en.iupac2013.p12.2", "P-12.2", RuleDirection::Both),
    rule("en.iupac2013.p12.3", "P-12.3", RuleDirection::Both),
    rule("en.iupac2013.p12.4", "P-12.4", RuleDirection::Both),
    rule("en.iupac2013.p13.1", "P-13.1", RuleDirection::Both),
    rule("en.iupac2013.p13.2", "P-13.2", RuleDirection::Both),
    rule("en.iupac2013.p13.3.1", "P-13.3.1", RuleDirection::Both),
    rule("en.iupac2013.p13.3.2", "P-13.3.2", RuleDirection::Both),
    rule("en.iupac2013.p13.3.3", "P-13.3.3", RuleDirection::Both),
    rule("en.iupac2013.p13.4.1", "P-13.4.1", RuleDirection::Both),
    rule("en.iupac2013.p13.4.2", "P-13.4.2", RuleDirection::Both),
    rule("en.iupac2013.p13.4.3", "P-13.4.3", RuleDirection::Both),
    rule("en.iupac2013.p13.5.1", "P-13.5.1", RuleDirection::Both),
    rule("en.iupac2013.p13.5.2", "P-13.5.2", RuleDirection::Both),
    rule("en.iupac2013.p13.5.3", "P-13.5.3", RuleDirection::Both),
    rule("en.iupac2013.p13.6", "P-13.6", RuleDirection::Both),
    rule("en.iupac2013.p13.7", "P-13.7", RuleDirection::Both),
    rule("en.iupac2013.p13.8.1", "P-13.8.1", RuleDirection::Both),
    rule("en.iupac2013.p13.8.2", "P-13.8.2", RuleDirection::Both),
    rule("en.iupac2013.p14.0", "P-14.0", RuleDirection::Both),
    rule("en.iupac2013.p14.3.2", "P-14.3.2", RuleDirection::Both),
    rule("en.iupac2013.p14.3.3", "P-14.3.3", RuleDirection::Both),
    rule("en.iupac2013.p14.3.4", "P-14.3.4", RuleDirection::Both),
    rule("en.iupac2013.p14.4", "P-14.4", RuleDirection::Both),
    rule("en.iupac2013.p14.5.1", "P-14.5.1", RuleDirection::Both),
    rule("en.iupac2013.p14.5.3", "P-14.5.3", RuleDirection::Both),
    rule("en.iupac2013.p14.5.4", "P-14.5.4", RuleDirection::Both),
    rule("en.iupac2013.p14.6", "P-14.6", RuleDirection::Both),
    rule("en.iupac2013.p14.7.1", "P-14.7.1", RuleDirection::Both),
    rule("en.iupac2013.p14.7.2", "P-14.7.2", RuleDirection::Both),
    rule("en.iupac2013.p14.8.1", "P-14.8.1", RuleDirection::Both),
    rule("en.iupac2013.p14.8.2", "P-14.8.2", RuleDirection::Both),
    rule("en.iupac2013.p15.0", "P-15.0", RuleDirection::Both),
    rule("en.iupac2013.p15.1.1", "P-15.1.1", RuleDirection::Both),
    rule("en.iupac2013.p15.1.2", "P-15.1.2", RuleDirection::Both),
    rule("en.iupac2013.p15.1.3", "P-15.1.3", RuleDirection::Both),
    rule("en.iupac2013.p15.1.4", "P-15.1.4", RuleDirection::Both),
    rule("en.iupac2013.p15.1.5", "P-15.1.5", RuleDirection::Both),
    rule("en.iupac2013.p15.1.6", "P-15.1.6", RuleDirection::Both),
    rule("en.iupac2013.p15.1.8", "P-15.1.8", RuleDirection::Both),
    rule("en.iupac2013.p15.2.0", "P-15.2.0", RuleDirection::Both),
    rule("en.iupac2013.p15.2.1", "P-15.2.1", RuleDirection::Both),
    rule("en.iupac2013.p15.2.2", "P-15.2.2", RuleDirection::Both),
    rule("en.iupac2013.p15.2.3", "P-15.2.3", RuleDirection::Both),
    rule("en.iupac2013.p15.2.4", "P-15.2.4", RuleDirection::Both),
    rule("en.iupac2013.p15.3.0", "P-15.3.0", RuleDirection::Both),
    rule("en.iupac2013.p15.3.1", "P-15.3.1", RuleDirection::Both),
    rule("en.iupac2013.p15.3.2", "P-15.3.2", RuleDirection::Both),
    rule("en.iupac2013.p15.3.3", "P-15.3.3", RuleDirection::Both),
    rule("en.iupac2013.p15.3.4", "P-15.3.4", RuleDirection::Both),
    rule("en.iupac2013.p15.4.0", "P-15.4.0", RuleDirection::Both),
    rule("en.iupac2013.p15.4.1", "P-15.4.1", RuleDirection::Both),
    rule("en.iupac2013.p15.4.2", "P-15.4.2", RuleDirection::Both),
    rule("en.iupac2013.p15.4.3", "P-15.4.3", RuleDirection::Both),
    rule("en.iupac2013.p15.5.1", "P-15.5.1", RuleDirection::Both),
    rule("en.iupac2013.p15.5.2", "P-15.5.2", RuleDirection::Both),
    rule("en.iupac2013.p15.5.3", "P-15.5.3", RuleDirection::Both),
    rule("en.iupac2013.p15.6.1", "P-15.6.1", RuleDirection::Both),
    rule("en.iupac2013.p15.6.2", "P-15.6.2", RuleDirection::Both),
    rule("en.iupac2013.p15.6.3", "P-15.6.3", RuleDirection::Both),
    rule("en.iupac2013.p20", "P-20", RuleDirection::Both),
    rule("en.iupac2013.p21.1.1", "P-21.1.1", RuleDirection::Both),
    rule("en.iupac2013.p21.1.2", "P-21.1.2", RuleDirection::Both),
    rule("en.iupac2013.p21.2.1", "P-21.2.1", RuleDirection::Both),
    rule("en.iupac2013.p21.2.2", "P-21.2.2", RuleDirection::Both),
    rule("en.iupac2013.p21.2.3", "P-21.2.3", RuleDirection::Both),
    rule("en.iupac2013.p21.2.4", "P-21.2.4", RuleDirection::Both),
    rule("en.iupac2013.p22.1.3", "P-22.1.3", RuleDirection::Both),
    rule("en.iupac2013.p22.2.1", "P-22.2.1", RuleDirection::Both),
    rule("en.iupac2013.p22.2.2", "P-22.2.2", RuleDirection::Both),
    rule("en.iupac2013.p22.2.3", "P-22.2.3", RuleDirection::Both),
    rule("en.iupac2013.p22.2.4", "P-22.2.4", RuleDirection::Both),
    rule("en.iupac2013.p22.2.5", "P-22.2.5", RuleDirection::Both),
    rule("en.iupac2013.p22.2.6", "P-22.2.6", RuleDirection::Both),
    rule("en.iupac2013.p22.2.7", "P-22.2.7", RuleDirection::Both),
    rule("en.iupac2013.p23.0", "P-23.0", RuleDirection::Both),
    rule("en.iupac2013.p23.1", "P-23.1", RuleDirection::Both),
    rule("en.iupac2013.p23.2.1", "P-23.2.1", RuleDirection::Both),
    rule("en.iupac2013.p23.2.4", "P-23.2.4", RuleDirection::Both),
    rule("en.iupac2013.p23.2.5", "P-23.2.5", RuleDirection::Both),
    rule("en.iupac2013.p23.2.6.1", "P-23.2.6.1", RuleDirection::Both),
    rule("en.iupac2013.p23.2.6.2", "P-23.2.6.2", RuleDirection::Both),
    rule("en.iupac2013.p23.2.6.3", "P-23.2.6.3", RuleDirection::Both),
    rule("en.iupac2013.p23.2.6.4", "P-23.2.6.4", RuleDirection::Both),
    rule("en.iupac2013.p23.3.1", "P-23.3.1", RuleDirection::Both),
    rule("en.iupac2013.p23.3.2", "P-23.3.2", RuleDirection::Both),
    rule("en.iupac2013.p23.4", "P-23.4", RuleDirection::Both),
    rule("en.iupac2013.p23.5.1", "P-23.5.1", RuleDirection::Both),
    rule("en.iupac2013.p23.5.2", "P-23.5.2", RuleDirection::Both),
    rule("en.iupac2013.p23.5.3", "P-23.5.3", RuleDirection::Both),
    rule("en.iupac2013.p23.6.1", "P-23.6.1", RuleDirection::Both),
    rule("en.iupac2013.p23.6.2", "P-23.6.2", RuleDirection::Both),
    rule("en.iupac2013.p23.7", "P-23.7", RuleDirection::Both),
    rule("en.iupac2013.p24.0", "P-24.0", RuleDirection::Both),
    rule("en.iupac2013.p24.1", "P-24.1", RuleDirection::Both),
    rule("en.iupac2013.p24.2.0", "P-24.2.0", RuleDirection::Both),
    rule("en.iupac2013.p24.2.2", "P-24.2.2", RuleDirection::Both),
    rule("en.iupac2013.p24.2.3", "P-24.2.3", RuleDirection::Both),
    rule("en.iupac2013.p24.2.4", "P-24.2.4", RuleDirection::Both),
    rule("en.iupac2013.p24.3.1", "P-24.3.1", RuleDirection::Both),
    rule("en.iupac2013.p24.3.2", "P-24.3.2", RuleDirection::Both),
    rule("en.iupac2013.p24.3.3", "P-24.3.3", RuleDirection::Both),
    rule("en.iupac2013.p24.3.4", "P-24.3.4", RuleDirection::Both),
    rule("en.iupac2013.p24.4.1", "P-24.4.1", RuleDirection::Both),
    rule("en.iupac2013.p24.4.2", "P-24.4.2", RuleDirection::Both),
    rule("en.iupac2013.p24.4.3", "P-24.4.3", RuleDirection::Both),
    rule("en.iupac2013.p24.5.1", "P-24.5.1", RuleDirection::Both),
    rule("en.iupac2013.p24.5.2", "P-24.5.2", RuleDirection::Both),
    rule("en.iupac2013.p24.5.3", "P-24.5.3", RuleDirection::Both),
    rule("en.iupac2013.p24.5.4", "P-24.5.4", RuleDirection::Both),
    rule("en.iupac2013.p24.6.1", "P-24.6.1", RuleDirection::Both),
    rule("en.iupac2013.p24.7.1", "P-24.7.1", RuleDirection::Both),
    rule("en.iupac2013.p24.7.2", "P-24.7.2", RuleDirection::Both),
    rule("en.iupac2013.p24.7.3", "P-24.7.3", RuleDirection::Both),
    rule("en.iupac2013.p24.7.4", "P-24.7.4", RuleDirection::Both),
    rule("en.iupac2013.p24.8.1", "P-24.8.1", RuleDirection::Both),
    rule("en.iupac2013.p24.8.2", "P-24.8.2", RuleDirection::Both),
    rule("en.iupac2013.p24.8.3", "P-24.8.3", RuleDirection::Both),
    rule("en.iupac2013.p24.8.4", "P-24.8.4", RuleDirection::Both),
    rule("en.iupac2013.p24.8.5", "P-24.8.5", RuleDirection::Both),
    rule("en.iupac2013.p24.8.6", "P-24.8.6", RuleDirection::Both),
    rule("en.iupac2013.p25.0", "P-25.0", RuleDirection::Both),
    rule("en.iupac2013.p25.1.1", "P-25.1.1", RuleDirection::Both),
    rule("en.iupac2013.p25.1.2.1", "P-25.1.2.1", RuleDirection::Both),
    rule("en.iupac2013.p25.1.2.2", "P-25.1.2.2", RuleDirection::Both),
    rule("en.iupac2013.p25.1.2.3", "P-25.1.2.3", RuleDirection::Both),
    rule("en.iupac2013.p25.1.2.4", "P-25.1.2.4", RuleDirection::Both),
    rule("en.iupac2013.p25.1.2.5", "P-25.1.2.5", RuleDirection::Both),
    rule("en.iupac2013.p25.1.2.6", "P-25.1.2.6", RuleDirection::Both),
    rule("en.iupac2013.p25.1.2.7", "P-25.1.2.7", RuleDirection::Both),
    rule("en.iupac2013.p25.2.1", "P-25.2.1", RuleDirection::Both),
    rule("en.iupac2013.p25.2.2.1", "P-25.2.2.1", RuleDirection::Both),
    rule("en.iupac2013.p25.2.2.2", "P-25.2.2.2", RuleDirection::Both),
    rule("en.iupac2013.p25.2.2.3", "P-25.2.2.3", RuleDirection::Both),
    rule("en.iupac2013.p25.2.2.4", "P-25.2.2.4", RuleDirection::Both),
    rule("en.iupac2013.p25.3.1", "P-25.3.1", RuleDirection::Both),
    rule("en.iupac2013.p25.3.2", "P-25.3.2", RuleDirection::Both),
    rule("en.iupac2013.p25.3.3", "P-25.3.3", RuleDirection::Both),
    rule("en.iupac2013.p25.3.4.1", "P-25.3.4.1", RuleDirection::Both),
    rule(
        "en.iupac2013.p25.3.4.2.1",
        "P-25.3.4.2.1",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p25.3.4.2.2",
        "P-25.3.4.2.2",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p25.3.4.2.3",
        "P-25.3.4.2.3",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p25.3.4.2.4",
        "P-25.3.4.2.4",
        RuleDirection::Both,
    ),
    rule("en.iupac2013.p25.3.5", "P-25.3.5", RuleDirection::Both),
    rule("en.iupac2013.p25.3.6", "P-25.3.6", RuleDirection::Both),
    rule("en.iupac2013.p25.3.7", "P-25.3.7", RuleDirection::Both),
    rule("en.iupac2013.p25.3.8", "P-25.3.8", RuleDirection::Both),
    rule("en.iupac2013.p25.4.1", "P-25.4.1", RuleDirection::Both),
    rule("en.iupac2013.p25.4.2.1", "P-25.4.2.1", RuleDirection::Both),
    rule("en.iupac2013.p25.4.2.2", "P-25.4.2.2", RuleDirection::Both),
    rule("en.iupac2013.p25.4.2.3", "P-25.4.2.3", RuleDirection::Both),
    rule("en.iupac2013.p25.4.3", "P-25.4.3", RuleDirection::Both),
    rule("en.iupac2013.p25.4.4", "P-25.4.4", RuleDirection::Both),
    rule("en.iupac2013.p25.4.5", "P-25.4.5", RuleDirection::Both),
    rule("en.iupac2013.p25.5.1", "P-25.5.1", RuleDirection::Both),
    rule("en.iupac2013.p25.5.2", "P-25.5.2", RuleDirection::Both),
    rule("en.iupac2013.p25.5.3", "P-25.5.3", RuleDirection::Both),
    rule("en.iupac2013.p25.6", "P-25.6", RuleDirection::Both),
    rule("en.iupac2013.p25.7.1", "P-25.7.1", RuleDirection::Both),
    rule("en.iupac2013.p25.7.2", "P-25.7.2", RuleDirection::Both),
    rule("en.iupac2013.p25.8.1", "P-25.8.1", RuleDirection::Both),
    rule("en.iupac2013.p25.8.2", "P-25.8.2", RuleDirection::Both),
    rule("en.iupac2013.p26.0", "P-26.0", RuleDirection::Both),
    rule("en.iupac2013.p26.1.1", "P-26.1.1", RuleDirection::Both),
    rule("en.iupac2013.p26.1.2", "P-26.1.2", RuleDirection::Both),
    rule("en.iupac2013.p26.1.3", "P-26.1.3", RuleDirection::Both),
    rule("en.iupac2013.p26.1.4", "P-26.1.4", RuleDirection::Both),
    rule("en.iupac2013.p26.1.5", "P-26.1.5", RuleDirection::Both),
    rule("en.iupac2013.p26.1.6", "P-26.1.6", RuleDirection::Both),
    rule("en.iupac2013.p26.2.1", "P-26.2.1", RuleDirection::Both),
    rule("en.iupac2013.p26.2.2", "P-26.2.2", RuleDirection::Both),
    rule("en.iupac2013.p26.2.3", "P-26.2.3", RuleDirection::Both),
    rule("en.iupac2013.p26.3.1", "P-26.3.1", RuleDirection::Both),
    rule("en.iupac2013.p26.3.2", "P-26.3.2", RuleDirection::Both),
    rule("en.iupac2013.p26.4.1", "P-26.4.1", RuleDirection::Both),
    rule("en.iupac2013.p26.4.2", "P-26.4.2", RuleDirection::Both),
    rule("en.iupac2013.p26.4.3", "P-26.4.3", RuleDirection::Both),
    rule("en.iupac2013.p26.5.1", "P-26.5.1", RuleDirection::Both),
    rule("en.iupac2013.p26.5.2", "P-26.5.2", RuleDirection::Both),
    rule("en.iupac2013.p26.5.3", "P-26.5.3", RuleDirection::Both),
    rule("en.iupac2013.p26.5.4", "P-26.5.4", RuleDirection::Both),
    rule("en.iupac2013.p26.6", "P-26.6", RuleDirection::Both),
    rule("en.iupac2013.p27.0", "P-27.0", RuleDirection::Both),
    rule("en.iupac2013.p27.1.1", "P-27.1.1", RuleDirection::Both),
    rule("en.iupac2013.p27.1.2", "P-27.1.2", RuleDirection::Both),
    rule("en.iupac2013.p27.1.3", "P-27.1.3", RuleDirection::Both),
    rule("en.iupac2013.p27.2.1", "P-27.2.1", RuleDirection::Both),
    rule("en.iupac2013.p27.2.2", "P-27.2.2", RuleDirection::Both),
    rule("en.iupac2013.p27.2.3", "P-27.2.3", RuleDirection::Both),
    rule("en.iupac2013.p27.3", "P-27.3", RuleDirection::Both),
    rule("en.iupac2013.p27.4.0", "P-27.4.0", RuleDirection::Both),
    rule("en.iupac2013.p27.4.1", "P-27.4.1", RuleDirection::Both),
    rule("en.iupac2013.p27.4.2", "P-27.4.2", RuleDirection::Both),
    rule("en.iupac2013.p27.4.3", "P-27.4.3", RuleDirection::Both),
    rule("en.iupac2013.p27.4.4", "P-27.4.4", RuleDirection::Both),
    rule("en.iupac2013.p27.4.5", "P-27.4.5", RuleDirection::Both),
    rule("en.iupac2013.p27.5.1", "P-27.5.1", RuleDirection::Both),
    rule("en.iupac2013.p27.5.2", "P-27.5.2", RuleDirection::Both),
    rule("en.iupac2013.p27.6.1", "P-27.6.1", RuleDirection::Both),
    rule("en.iupac2013.p27.6.2", "P-27.6.2", RuleDirection::Both),
    rule("en.iupac2013.p27.6.3", "P-27.6.3", RuleDirection::Both),
    rule("en.iupac2013.p27.7", "P-27.7", RuleDirection::Both),
    rule("en.iupac2013.p28.0", "P-28.0", RuleDirection::Both),
    rule("en.iupac2013.p28.1", "P-28.1", RuleDirection::Both),
    rule("en.iupac2013.p28.2.1", "P-28.2.1", RuleDirection::Both),
    rule("en.iupac2013.p28.2.2", "P-28.2.2", RuleDirection::Both),
    rule("en.iupac2013.p28.2.3", "P-28.2.3", RuleDirection::Both),
    rule("en.iupac2013.p28.3.1", "P-28.3.1", RuleDirection::Both),
    rule("en.iupac2013.p28.3.2", "P-28.3.2", RuleDirection::Both),
    rule("en.iupac2013.p28.4.1", "P-28.4.1", RuleDirection::Both),
    rule("en.iupac2013.p28.4.2", "P-28.4.2", RuleDirection::Both),
    rule("en.iupac2013.p28.5", "P-28.5", RuleDirection::Both),
    rule("en.iupac2013.p28.6", "P-28.6", RuleDirection::Both),
    rule("en.iupac2013.p28.7", "P-28.7", RuleDirection::Both),
    rule("en.iupac2013.p29.0", "P-29.0", RuleDirection::Both),
    rule("en.iupac2013.p29.1.1", "P-29.1.1", RuleDirection::Both),
    rule("en.iupac2013.p29.1.2", "P-29.1.2", RuleDirection::Both),
    rule("en.iupac2013.p29.1.3", "P-29.1.3", RuleDirection::Both),
    rule("en.iupac2013.p29.2", "P-29.2", RuleDirection::Both),
    rule("en.iupac2013.p29.3.1", "P-29.3.1", RuleDirection::Both),
    rule("en.iupac2013.p29.3.2", "P-29.3.2", RuleDirection::Both),
    rule("en.iupac2013.p29.3.3", "P-29.3.3", RuleDirection::Both),
    rule("en.iupac2013.p29.3.4", "P-29.3.4", RuleDirection::Both),
    rule("en.iupac2013.p29.3.5", "P-29.3.5", RuleDirection::Both),
    rule("en.iupac2013.p29.3.6", "P-29.3.6", RuleDirection::Both),
    rule("en.iupac2013.p29.4.1", "P-29.4.1", RuleDirection::Both),
    rule("en.iupac2013.p29.4.2", "P-29.4.2", RuleDirection::Both),
    rule("en.iupac2013.p29.5.1", "P-29.5.1", RuleDirection::Both),
    rule("en.iupac2013.p29.5.2", "P-29.5.2", RuleDirection::Both),
    rule("en.iupac2013.p29.6.1", "P-29.6.1", RuleDirection::Both),
    rule("en.iupac2013.p29.6.2", "P-29.6.2", RuleDirection::Both),
    rule("en.iupac2013.p29.6.3", "P-29.6.3", RuleDirection::Both),
    rule("en.iupac2013.p30", "P-30", RuleDirection::Both),
    rule("en.iupac2013.p31.0", "P-31.0", RuleDirection::Both),
    rule("en.iupac2013.p31.1.5", "P-31.1.5", RuleDirection::Both),
    rule("en.iupac2013.p31.1.6", "P-31.1.6", RuleDirection::Both),
    rule("en.iupac2013.p31.1.7", "P-31.1.7", RuleDirection::Both),
    rule("en.iupac2013.p31.2.1", "P-31.2.1", RuleDirection::Both),
    rule("en.iupac2013.p31.2.2", "P-31.2.2", RuleDirection::Both),
    rule("en.iupac2013.p31.2.3.1", "P-31.2.3.1", RuleDirection::Both),
    rule("en.iupac2013.p31.2.3.2", "P-31.2.3.2", RuleDirection::Both),
    rule(
        "en.iupac2013.p31.2.3.3.1",
        "P-31.2.3.3.1",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p31.2.3.3.2",
        "P-31.2.3.3.2",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p31.2.3.3.3",
        "P-31.2.3.3.3",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p31.2.3.3.4",
        "P-31.2.3.3.4",
        RuleDirection::Both,
    ),
    rule(
        "en.iupac2013.p31.2.3.3.5",
        "P-31.2.3.3.5",
        RuleDirection::Both,
    ),
    rule("en.iupac2013.p31.2.4", "P-31.2.4", RuleDirection::Both),
    rule("en.iupac2013.p32.0", "P-32.0", RuleDirection::Both),
];

const fn rule(
    rule_id: &'static str,
    source_section: &'static str,
    direction: RuleDirection,
) -> RuleRecord {
    RuleRecord {
        rule_id,
        source_section,
        direction,
        status: RuleStatus::Verified,
    }
}

pub fn rule_record(rule_id: &str) -> Option<&'static RuleRecord> {
    ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|record| record.rule_id == rule_id)
}

pub fn validate_decision_trace(decisions: &[RuleDecision]) -> Result<(), String> {
    for decision in decisions {
        let record = rule_record(&decision.rule_id)
            .ok_or_else(|| format!("unregistered rule decision: {}", decision.rule_id))?;
        if !decision.source_section.starts_with(record.source_section)
            && !record.source_section.starts_with(&decision.source_section)
        {
            return Err(format!(
                "rule {} cites {}, catalog records {}",
                decision.rule_id, decision.source_section, record.source_section
            ));
        }
    }
    Ok(())
}

#[derive(Clone, Copy)]
pub struct DecisionCriterion<T> {
    pub rule_id: &'static str,
    pub compare: fn(&T, &T) -> Ordering,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DecisionStep {
    pub rule_id: &'static str,
    pub survivors_before: usize,
    pub survivors_after: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DecisionOutcome<'a, T> {
    pub winners: Vec<&'a T>,
    pub steps: Vec<DecisionStep>,
}

/// Apply a normative lexicographic comparison chain to a conceptually unordered candidate set.
/// Every criterion retains all candidates equivalent to the best candidate at that level.
pub fn run_decision_program<'a, T>(
    candidates: &'a [T],
    criteria: &[DecisionCriterion<T>],
) -> Result<DecisionOutcome<'a, T>, String> {
    if candidates.is_empty() {
        return Err("decision program has no candidates".into());
    }
    for criterion in criteria {
        if rule_record(criterion.rule_id).is_none() {
            return Err(format!(
                "decision criterion uses unregistered rule: {}",
                criterion.rule_id
            ));
        }
    }
    let mut survivors: Vec<&T> = candidates.iter().collect();
    let mut steps = Vec::new();
    for criterion in criteria {
        let before = survivors.len();
        let best = survivors
            .iter()
            .copied()
            .min_by(|left, right| (criterion.compare)(left, right))
            .expect("nonempty survivors");
        survivors.retain(|candidate| (criterion.compare)(candidate, best) == Ordering::Equal);
        steps.push(DecisionStep {
            rule_id: criterion.rule_id,
            survivors_before: before,
            survivors_after: survivors.len(),
        });
        if survivors.len() == 1 {
            break;
        }
    }
    Ok(DecisionOutcome {
        winners: survivors,
        steps,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Debug, Clone, PartialEq, Eq)]
    struct Candidate {
        parent_length: usize,
        locants: Vec<usize>,
    }

    fn longest(left: &Candidate, right: &Candidate) -> Ordering {
        right.parent_length.cmp(&left.parent_length)
    }

    fn lowest_locants(left: &Candidate, right: &Candidate) -> Ordering {
        left.locants.cmp(&right.locants)
    }

    #[test]
    fn decision_program_is_independent_of_candidate_iteration_order() {
        let candidates = vec![
            Candidate {
                parent_length: 5,
                locants: vec![3],
            },
            Candidate {
                parent_length: 6,
                locants: vec![4],
            },
            Candidate {
                parent_length: 6,
                locants: vec![2],
            },
        ];
        let criteria = [
            DecisionCriterion {
                rule_id: "en.iupac2013.p44.3.2",
                compare: longest,
            },
            DecisionCriterion {
                rule_id: "en.iupac2013.p45.2.2",
                compare: lowest_locants,
            },
        ];
        let forward = run_decision_program(&candidates, &criteria).expect("forward decision");
        let reversed: Vec<Candidate> = candidates.iter().cloned().rev().collect();
        let backward = run_decision_program(&reversed, &criteria).expect("reverse decision");
        assert_eq!(forward.winners, backward.winners);
        assert_eq!(forward.winners[0].locants, vec![2]);
        assert_eq!(forward.steps[0].survivors_after, 2);
    }
}
