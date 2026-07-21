//! Reusable English IUPAC rule inventory tables.
//!
//! These tables are not proof that every listed rule is fully implemented.
//! They are structured inventories that let runtime code and tests consume a
//! whole normative enumeration without creating one bespoke public API example
//! per row.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FunctionalGroupRuleEntry {
    pub rule_id: &'static str,
    pub group_key: &'static str,
    pub suffix: &'static str,
    pub prefix: &'static str,
    pub central_atomic_number: u8,
    pub representative_name: &'static str,
}

pub const FUNCTIONAL_GROUP_RULE_TABLE: &[FunctionalGroupRuleEntry] = &[
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-65.1.1",
        group_key: "carboxylic-acid",
        suffix: "carboxylic acid",
        prefix: "carboxy",
        central_atomic_number: 6,
        representative_name: "ethanoic acid",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-65.5.1",
        group_key: "sulfonic-acid",
        suffix: "sulfonic acid",
        prefix: "sulfo",
        central_atomic_number: 16,
        representative_name: "methanesulfonic acid",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-65.5.2",
        group_key: "phosphonic-acid",
        suffix: "phosphonic acid",
        prefix: "phosphono",
        central_atomic_number: 15,
        representative_name: "methylphosphonic acid",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-65.5.3",
        group_key: "sulfinic-acid",
        suffix: "sulfinic acid",
        prefix: "sulfino",
        central_atomic_number: 16,
        representative_name: "methanesulfinic acid",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-66.1.1.1",
        group_key: "carboxamide",
        suffix: "carboxamide",
        prefix: "carbamoyl",
        central_atomic_number: 6,
        representative_name: "ethanamide",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-66.1.5",
        group_key: "carboximidamide",
        suffix: "carboximidamide",
        prefix: "carboxamidine",
        central_atomic_number: 6,
        representative_name: "ethanimidamide",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-66.3.1",
        group_key: "carbonitrile",
        suffix: "carbonitrile",
        prefix: "cyano",
        central_atomic_number: 6,
        representative_name: "ethanenitrile",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-64.3.1",
        group_key: "aldehyde",
        suffix: "carbaldehyde",
        prefix: "formyl",
        central_atomic_number: 6,
        representative_name: "ethanal",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-64.2.1",
        group_key: "ketone",
        suffix: "one",
        prefix: "oxo",
        central_atomic_number: 6,
        representative_name: "butan-2-one",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-63.1.1",
        group_key: "alcohol",
        suffix: "ol",
        prefix: "hydroxy",
        central_atomic_number: 8,
        representative_name: "propan-1-ol",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-63.1.2",
        group_key: "hydroperoxide",
        suffix: "peroxol",
        prefix: "hydroperoxy",
        central_atomic_number: 8,
        representative_name: "methaneperoxol",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-62.2.1",
        group_key: "amine",
        suffix: "amine",
        prefix: "amino",
        central_atomic_number: 7,
        representative_name: "propan-2-amine",
    },
    FunctionalGroupRuleEntry {
        rule_id: "en.iupac2013.p-62.4",
        group_key: "imine",
        suffix: "imine",
        prefix: "imino",
        central_atomic_number: 7,
        representative_name: "ethanimine",
    },
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IsotopeRuleEntry {
    pub rule_id: &'static str,
    pub atomic_number: u8,
    pub symbol: &'static str,
    pub mass_numbers: &'static [u16],
    pub descriptor_example: &'static str,
}

pub const ISOTOPE_RULE_TABLE: &[IsotopeRuleEntry] = &[
    IsotopeRuleEntry {
        rule_id: "en.iupac2013.p-82.2.3",
        atomic_number: 1,
        symbol: "H",
        mass_numbers: &[1, 2, 3],
        descriptor_example: "(2-2H1)propan-1-ol",
    },
    IsotopeRuleEntry {
        rule_id: "en.iupac2013.p-82.2.1",
        atomic_number: 6,
        symbol: "C",
        mass_numbers: &[12, 13, 14],
        descriptor_example: "(2-13C)propan-1-ol",
    },
    IsotopeRuleEntry {
        rule_id: "en.iupac2013.p-82.2.1",
        atomic_number: 7,
        symbol: "N",
        mass_numbers: &[14, 15],
        descriptor_example: "(1-15N)propan-1-amine",
    },
    IsotopeRuleEntry {
        rule_id: "en.iupac2013.p-82.2.1",
        atomic_number: 8,
        symbol: "O",
        mass_numbers: &[16, 17, 18],
        descriptor_example: "(1-18O)propan-1-ol",
    },
    IsotopeRuleEntry {
        rule_id: "en.iupac2013.p-82.2.1",
        atomic_number: 16,
        symbol: "S",
        mass_numbers: &[32, 33, 34, 36],
        descriptor_example: "(1-34S)propan-1-thiol",
    },
    IsotopeRuleEntry {
        rule_id: "en.iupac2013.p-82.2.1",
        atomic_number: 17,
        symbol: "Cl",
        mass_numbers: &[35, 37],
        descriptor_example: "(1-37Cl)chloromethane",
    },
    IsotopeRuleEntry {
        rule_id: "en.iupac2013.p-82.2.1",
        atomic_number: 35,
        symbol: "Br",
        mass_numbers: &[79, 81],
        descriptor_example: "(1-81Br)bromomethane",
    },
];
