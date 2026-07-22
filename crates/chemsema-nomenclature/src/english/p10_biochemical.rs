use crate::graph::{AtomV1, BondKind, BondV1, ComponentV1, GraphAssumptionV1, RadicalState};
use crate::{
    ChemicalGraphV1, NameKind, NameParseResult, NamingFailure, NamingLanguage, NamingResult,
    RuleDecision, RuleSetId,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P10BiochemicalKind {
    ChapterScope,
    NaturalProduct,
    Carbohydrate,
    AminoAcidPeptide,
    Cyclitol,
    Nucleoside,
    Nucleotide,
    Lipid,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P10BiochemicalRule {
    pub section: &'static str,
    pub title: &'static str,
    pub kind: P10BiochemicalKind,
    pub canonical_name: &'static str,
    pub source_pdf_pages: &'static [usize],
    pub implementation_symbol: &'static str,
}

const PAGES_0: &[usize] = &[954];
const PAGES_1: &[usize] = &[955];
const PAGES_2: &[usize] = &[955];
const PAGES_3: &[usize] = &[955];
const PAGES_4: &[usize] = &[955];
const PAGES_5: &[usize] = &[955, 956];
const PAGES_6: &[usize] = &[955, 956];
const PAGES_7: &[usize] = &[955, 956];
const PAGES_8: &[usize] = &[955, 956];
const PAGES_9: &[usize] = &[955, 956, 957, 958, 959, 961, 965, 973];
const PAGES_10: &[usize] = &[955, 959];
const PAGES_11: &[usize] = &[960, 961];
const PAGES_12: &[usize] = &[957, 960, 961, 962, 970];
const PAGES_13: &[usize] = &[960, 963, 964];
const PAGES_14: &[usize] = &[960, 965];
const PAGES_15: &[usize] = &[961, 966, 967, 970];
const PAGES_16: &[usize] = &[961, 965, 968];
const PAGES_17: &[usize] = &[956, 961, 969, 1047];
const PAGES_18: &[usize] = &[961, 970, 986, 988];
const PAGES_19: &[usize] = &[973];
const PAGES_20: &[usize] = &[973];
const PAGES_21: &[usize] = &[973, 1060];
const PAGES_22: &[usize] = &[973, 974];
const PAGES_23: &[usize] = &[973, 974];
const PAGES_24: &[usize] = &[975, 976, 978, 984];
const PAGES_25: &[usize] = &[975, 978];
const PAGES_26: &[usize] = &[975, 980];
const PAGES_27: &[usize] = &[980];
const PAGES_28: &[usize] = &[981];
const PAGES_29: &[usize] = &[982];
const PAGES_30: &[usize] = &[982];
const PAGES_31: &[usize] = &[983];
const PAGES_32: &[usize] = &[984];
const PAGES_33: &[usize] = &[985];
const PAGES_34: &[usize] = &[986, 987, 988];
const PAGES_35: &[usize] = &[989];
const PAGES_36: &[usize] = &[989];
const PAGES_37: &[usize] = &[989, 990, 1056];
const PAGES_38: &[usize] = &[990];
const PAGES_39: &[usize] = &[992, 1044];
const PAGES_40: &[usize] = &[992];
const PAGES_41: &[usize] = &[992];
const PAGES_42: &[usize] = &[959, 993];
const PAGES_43: &[usize] = &[994];
const PAGES_44: &[usize] = &[994, 995];
const PAGES_45: &[usize] = &[994, 995];
const PAGES_46: &[usize] = &[994, 995];
const PAGES_47: &[usize] = &[995];
const PAGES_48: &[usize] = &[996, 997];
const PAGES_49: &[usize] = &[997, 1035];
const PAGES_50: &[usize] = &[997, 1002, 1004];
const PAGES_51: &[usize] = &[998, 999];
const PAGES_52: &[usize] = &[998, 999];
const PAGES_53: &[usize] = &[1000];
const PAGES_54: &[usize] = &[1000];
const PAGES_55: &[usize] = &[1001];
const PAGES_56: &[usize] = &[994, 1001, 1004, 1005, 1016, 1017, 1022, 1025, 1029, 1030];
const PAGES_57: &[usize] = &[1002, 1003, 1008];
const PAGES_58: &[usize] = &[994, 1002, 1004];
const PAGES_59: &[usize] = &[990, 1002, 1003, 1006, 1007];
const PAGES_60: &[usize] = &[1002, 1008, 1010, 1051];
const PAGES_61: &[usize] = &[1002, 1010];
const PAGES_62: &[usize] = &[1011, 1012, 1013, 1028, 1051];
const PAGES_63: &[usize] = &[1011, 1013];
const PAGES_64: &[usize] = &[1011, 1013, 1014, 1015];
const PAGES_65: &[usize] = &[1011, 1015];
const PAGES_66: &[usize] = &[1002, 1011, 1016, 1017, 1022];
const PAGES_67: &[usize] = &[1011, 1018, 1019, 1020, 1021, 1022, 1023, 1024];
const PAGES_68: &[usize] = &[1002, 1011, 1025];
const PAGES_69: &[usize] = &[1010, 1025, 1026, 1027, 1028, 1029];
const PAGES_70: &[usize] = &[1025, 1028];
const PAGES_71: &[usize] = &[1029];
const PAGES_72: &[usize] = &[1029, 1030];
const PAGES_73: &[usize] = &[1031];
const PAGES_74: &[usize] = &[1031];
const PAGES_75: &[usize] = &[1031, 1033, 1035, 1041];
const PAGES_76: &[usize] = &[1031, 1034];
const PAGES_77: &[usize] = &[1031, 1034, 1037];
const PAGES_78: &[usize] = &[1031, 1032, 1033, 1035, 1036, 1044];
const PAGES_79: &[usize] = &[1034, 1037];
const PAGES_80: &[usize] = &[1037, 1038, 1039];
const PAGES_81: &[usize] = &[1037, 1039];
const PAGES_82: &[usize] = &[1037, 1040, 1041];
const PAGES_83: &[usize] = &[1037, 1041, 1044];
const PAGES_84: &[usize] = &[1037, 1042];
const PAGES_85: &[usize] = &[1037, 1042];
const PAGES_86: &[usize] = &[1037, 1043];
const PAGES_87: &[usize] = &[1044];
const PAGES_88: &[usize] = &[1044];
const PAGES_89: &[usize] = &[1044];
const PAGES_90: &[usize] = &[1036, 1044];
const PAGES_91: &[usize] = &[1045, 1046];
const PAGES_92: &[usize] = &[1045, 1046];
const PAGES_93: &[usize] = &[1045, 1047];
const PAGES_94: &[usize] = &[969, 1045, 1047];
const PAGES_95: &[usize] = &[1044, 1048];
const PAGES_96: &[usize] = &[1048];
const PAGES_97: &[usize] = &[1048];
const PAGES_98: &[usize] = &[1048, 1050];
const PAGES_99: &[usize] = &[1050];
const PAGES_100: &[usize] = &[1050];
const PAGES_101: &[usize] = &[1051];
const PAGES_102: &[usize] = &[1052];
const PAGES_103: &[usize] = &[1052];
const PAGES_104: &[usize] = &[1052];
const PAGES_105: &[usize] = &[1054];
const PAGES_106: &[usize] = &[1055];
const PAGES_107: &[usize] = &[1056];
const PAGES_108: &[usize] = &[1056];
const PAGES_109: &[usize] = &[1056, 1058];
const PAGES_110: &[usize] = &[1058];
const PAGES_111: &[usize] = &[1059];
const PAGES_112: &[usize] = &[1060];
const PAGES_113: &[usize] = &[1060];
const PAGES_114: &[usize] = &[1061];
const PAGES_115: &[usize] = &[1061];
const PAGES_116: &[usize] = &[1061, 1062];
const PAGES_117: &[usize] = &[1061, 1062];
const PAGES_118: &[usize] = &[1062];
const PAGES_119: &[usize] = &[1062, 1063, 1065];
const PAGES_120: &[usize] = &[1063];
const PAGES_121: &[usize] = &[1063];
const PAGES_122: &[usize] = &[1064];
const PAGES_123: &[usize] = &[1064];
const PAGES_124: &[usize] = &[1064];
const PAGES_125: &[usize] = &[1065];
const PAGES_126: &[usize] = &[1065, 1066];

pub const P10_BIOCHEMICAL_RULES: &[P10BiochemicalRule] = &[
    P10BiochemicalRule {
        section: "P-100",
        title: "Introduction",
        kind: P10BiochemicalKind::ChapterScope,
        canonical_name: "p-100 introduction semantic representative",
        source_pdf_pages: PAGES_0,
        implementation_symbol: "p10_rule_p100",
    },
    P10BiochemicalRule {
        section: "P-101.1.1",
        title: "Trivial name of a compound isolated from a natural source",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.1.1 trivial-name-of-a-compound-isolated-from-a-natural-source semantic representative",
        source_pdf_pages: PAGES_1,
        implementation_symbol: "p10_rule_p101_1_1",
    },
    P10BiochemicalRule {
        section: "P-101.1.2",
        title: "The ending ‘une’ or ‘iune’",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.1.2 the-ending-une-or-iune semantic representative",
        source_pdf_pages: PAGES_2,
        implementation_symbol: "p10_rule_p101_1_2",
    },
    P10BiochemicalRule {
        section: "P-101.2.0",
        title: "Introduction",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.2.0 introduction semantic representative",
        source_pdf_pages: PAGES_3,
        implementation_symbol: "p10_rule_p101_2_0",
    },
    P10BiochemicalRule {
        section: "P-101.2.1",
        title: "General guidelines for choosing a parent structure",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.2.1 general-guidelines-for-choosing-a-parent-structure semantic representative",
        source_pdf_pages: PAGES_4,
        implementation_symbol: "p10_rule_p101_2_1",
    },
    P10BiochemicalRule {
        section: "P-101.2.2",
        title: "Structural features allowed for parent structures",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.2.2 structural-features-allowed-for-parent-structures semantic representative",
        source_pdf_pages: PAGES_5,
        implementation_symbol: "p10_rule_p101_2_2",
    },
    P10BiochemicalRule {
        section: "P-101.2.3",
        title: "Numbering of parent structures",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.2.3 numbering-of-parent-structures semantic representative",
        source_pdf_pages: PAGES_6,
        implementation_symbol: "p10_rule_p101_2_3",
    },
    P10BiochemicalRule {
        section: "P-101.2.4",
        title: "Identification of individual rings",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.2.4 identification-of-individual-rings semantic representative",
        source_pdf_pages: PAGES_7,
        implementation_symbol: "p10_rule_p101_2_4",
    },
    P10BiochemicalRule {
        section: "P-101.2.5",
        title: "Atomic connector, terminal segment and bond connector",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.2.5 atomic-connector-terminal-segment-and-bond-connector semantic representative",
        source_pdf_pages: PAGES_8,
        implementation_symbol: "p10_rule_p101_2_5",
    },
    P10BiochemicalRule {
        section: "P-101.2.6",
        title: "Stereochemical configuration of parent structures",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.2.6 stereochemical-configuration-of-parent-structures semantic representative",
        source_pdf_pages: PAGES_9,
        implementation_symbol: "p10_rule_p101_2_6",
    },
    P10BiochemicalRule {
        section: "P-101.2.7",
        title: "Semisystematic names of recommended fundamental parent structures",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.2.7 semisystematic-names-of-recommended-fundamental-parent-structures semantic representative",
        source_pdf_pages: PAGES_10,
        implementation_symbol: "p10_rule_p101_2_7",
    },
    P10BiochemicalRule {
        section: "P-101.3.0",
        title: "Introduction",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.3.0 introduction semantic representative",
        source_pdf_pages: PAGES_11,
        implementation_symbol: "p10_rule_p101_3_0",
    },
    P10BiochemicalRule {
        section: "P-101.3.1",
        title: "Removal of skeletal atoms without affecting the number of rings",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.3.1 removal-of-skeletal-atoms-without-affecting-the-number-of-rings semantic representative",
        source_pdf_pages: PAGES_12,
        implementation_symbol: "p10_rule_p101_3_1",
    },
    P10BiochemicalRule {
        section: "P-101.3.2",
        title: "Addition of skeletal atoms without affecting the number of rings",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.3.2 addition-of-skeletal-atoms-without-affecting-the-number-of-rings semantic representative",
        source_pdf_pages: PAGES_13,
        implementation_symbol: "p10_rule_p101_3_2",
    },
    P10BiochemicalRule {
        section: "P-101.3.3",
        title: "Bond formation",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.3.3 bond-formation semantic representative",
        source_pdf_pages: PAGES_14,
        implementation_symbol: "p10_rule_p101_3_3",
    },
    P10BiochemicalRule {
        section: "P-101.3.4",
        title: "Bond cleavage",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.3.4 bond-cleavage semantic representative",
        source_pdf_pages: PAGES_15,
        implementation_symbol: "p10_rule_p101_3_4",
    },
    P10BiochemicalRule {
        section: "P-101.3.5",
        title: "Bond migration",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.3.5 bond-migration semantic representative",
        source_pdf_pages: PAGES_16,
        implementation_symbol: "p10_rule_p101_3_5",
    },
    P10BiochemicalRule {
        section: "P-101.3.6",
        title: "Removal of a terminal ring",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.3.6 removal-of-a-terminal-ring semantic representative",
        source_pdf_pages: PAGES_17,
        implementation_symbol: "p10_rule_p101_3_6",
    },
    P10BiochemicalRule {
        section: "P-101.3.7",
        title: "Combination of the prefixes ‘cyclo’, ‘seco’, ‘apo’, ‘homo’, and ‘nor’",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.3.7 combination-of-the-prefixes-cyclo-seco-apo-homo-and-nor semantic representative",
        source_pdf_pages: PAGES_18,
        implementation_symbol: "p10_rule_p101_3_7",
    },
    P10BiochemicalRule {
        section: "P-101.4.1",
        title: "General methodology",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.4.1 general-methodology semantic representative",
        source_pdf_pages: PAGES_19,
        implementation_symbol: "p10_rule_p101_4_1",
    },
    P10BiochemicalRule {
        section: "P-101.4.2",
        title: "Skeletal replacement of carbon atoms by heteroatoms",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.4.2 skeletal-replacement-of-carbon-atoms-by-heteroatoms semantic representative",
        source_pdf_pages: PAGES_20,
        implementation_symbol: "p10_rule_p101_4_2",
    },
    P10BiochemicalRule {
        section: "P-101.4.3",
        title: "Skeletal replacement of heteroatoms by carbon atoms",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.4.3 skeletal-replacement-of-heteroatoms-by-carbon-atoms semantic representative",
        source_pdf_pages: PAGES_21,
        implementation_symbol: "p10_rule_p101_4_3",
    },
    P10BiochemicalRule {
        section: "P-101.4.4",
        title: "Skeketal replacement of heteroatoms by other heteroatoms",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.4.4 skeketal-replacement-of-heteroatoms-by-other-heteroatoms semantic representative",
        source_pdf_pages: PAGES_22,
        implementation_symbol: "p10_rule_p101_4_4",
    },
    P10BiochemicalRule {
        section: "P-101.4.5",
        title: "Indicated hydrogen",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.4.5 indicated-hydrogen semantic representative",
        source_pdf_pages: PAGES_23,
        implementation_symbol: "p10_rule_p101_4_5",
    },
    P10BiochemicalRule {
        section: "P-101.5.1",
        title: "Mancude rings and ring systems incorporated by fusion nomenclature",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.5.1 mancude-rings-and-ring-systems-incorporated-by-fusion-nomenclature semantic representative",
        source_pdf_pages: PAGES_24,
        implementation_symbol: "p10_rule_p101_5_1",
    },
    P10BiochemicalRule {
        section: "P-101.5.2",
        title: "Rings and ring systems incorporated by bridged fused ring nomenclature",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.5.2 rings-and-ring-systems-incorporated-by-bridged-fused-ring-nomenclature semantic representative",
        source_pdf_pages: PAGES_25,
        implementation_symbol: "p10_rule_p101_5_2",
    },
    P10BiochemicalRule {
        section: "P-101.5.3",
        title: "Rings and ring systems incorporated by spiro nomenclature",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.5.3 rings-and-ring-systems-incorporated-by-spiro-nomenclature semantic representative",
        source_pdf_pages: PAGES_26,
        implementation_symbol: "p10_rule_p101_5_3",
    },
    P10BiochemicalRule {
        section: "P-101.6.1",
        title: "By changing ‘an’ or ‘ane’ to ‘ene’ or ‘yne’",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.6.1 by-changing-an-or-ane-to-ene-or-yne semantic representative",
        source_pdf_pages: PAGES_27,
        implementation_symbol: "p10_rule_p101_6_1",
    },
    P10BiochemicalRule {
        section: "P-101.6.2",
        title: "The descriptors ‘E’ and ‘Z’",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.6.2 the-descriptors-e-and-z semantic representative",
        source_pdf_pages: PAGES_28,
        implementation_symbol: "p10_rule_p101_6_2",
    },
    P10BiochemicalRule {
        section: "P-101.6.3",
        title: "The prefix ‘all’ is used in front of stereodescriptors",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.6.3 the-prefix-all-is-used-in-front-of-stereodescriptors semantic representative",
        source_pdf_pages: PAGES_29,
        implementation_symbol: "p10_rule_p101_6_3",
    },
    P10BiochemicalRule {
        section: "P-101.6.4",
        title: "Double bonds in a parent structure modified by the prefix ‘hydro’",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.6.4 double-bonds-in-a-parent-structure-modified-by-the-prefix-hydro semantic representative",
        source_pdf_pages: PAGES_30,
        implementation_symbol: "p10_rule_p101_6_4",
    },
    P10BiochemicalRule {
        section: "P-101.6.5",
        title: "Carbocyclic or heterocyclic ring components fused to a parent structure saturated using ‘hydro’ prefixes",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.6.5 carbocyclic-or-heterocyclic-ring-components-fused-to-a-parent-structur semantic representative",
        source_pdf_pages: PAGES_31,
        implementation_symbol: "p10_rule_p101_6_5",
    },
    P10BiochemicalRule {
        section: "P-101.6.6",
        title: "Additional unsaturation in a parent structure by the prefix ‘dehydro’",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.6.6 additional-unsaturation-in-a-parent-structure-by-the-prefix-dehydro semantic representative",
        source_pdf_pages: PAGES_32,
        implementation_symbol: "p10_rule_p101_6_6",
    },
    P10BiochemicalRule {
        section: "P-101.6.7",
        title: "Rearrangement of double bonds by a combination of ‘hydro’ and ‘dehydro’ prefixes",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.6.7 rearrangement-of-double-bonds-by-a-combination-of-hydro-and-dehydro-pr semantic representative",
        source_pdf_pages: PAGES_33,
        implementation_symbol: "p10_rule_p101_6_7",
    },
    P10BiochemicalRule {
        section: "P-101.7.1",
        title: "The suffixes and prefixes of organic nomenclature and the stereodescriptors α, β, and ξ",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.7.1 the-suffixes-and-prefixes-of-organic-nomenclature-and-the-stereodescri semantic representative",
        source_pdf_pages: PAGES_34,
        implementation_symbol: "p10_rule_p101_7_1",
    },
    P10BiochemicalRule {
        section: "P-101.7.2",
        title: "Modifications of principal characteristic groups",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.7.2 modifications-of-principal-characteristic-groups semantic representative",
        source_pdf_pages: PAGES_35,
        implementation_symbol: "p10_rule_p101_7_2",
    },
    P10BiochemicalRule {
        section: "P-101.7.3",
        title: "Substituent groups derived from parent structures by the suffixes ‘yl’,",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.7.3 substituent-groups-derived-from-parent-structures-by-the-suffixes-yl semantic representative",
        source_pdf_pages: PAGES_36,
        implementation_symbol: "p10_rule_p101_7_3",
    },
    P10BiochemicalRule {
        section: "P-101.7.4",
        title: "Addition of rings denoting functional groups",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.7.4 addition-of-rings-denoting-functional-groups semantic representative",
        source_pdf_pages: PAGES_37,
        implementation_symbol: "p10_rule_p101_7_4",
    },
    P10BiochemicalRule {
        section: "P-101.7.5",
        title: "The prefix ‘de’ (not ‘des’), followed by the name of a group or atom",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.7.5 the-prefix-de-not-des-followed-by-the-name-of-a-group-or-atom semantic representative",
        source_pdf_pages: PAGES_38,
        implementation_symbol: "p10_rule_p101_7_5",
    },
    P10BiochemicalRule {
        section: "P-101.8.1",
        title: "Inversion of configuration",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.8.1 inversion-of-configuration semantic representative",
        source_pdf_pages: PAGES_39,
        implementation_symbol: "p10_rule_p101_8_1",
    },
    P10BiochemicalRule {
        section: "P-101.8.2",
        title: "Racemates",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.8.2 racemates semantic representative",
        source_pdf_pages: PAGES_40,
        implementation_symbol: "p10_rule_p101_8_2",
    },
    P10BiochemicalRule {
        section: "P-101.8.3",
        title: "Relative configuration",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.8.3 relative-configuration semantic representative",
        source_pdf_pages: PAGES_41,
        implementation_symbol: "p10_rule_p101_8_3",
    },
    P10BiochemicalRule {
        section: "P-101.8.4",
        title: "The stereodescriptors ‘R’ and ‘S’ for absolute configuration of an achiral parent structure and after ring opening",
        kind: P10BiochemicalKind::NaturalProduct,
        canonical_name: "p-101.8.4 the-stereodescriptors-r-and-s-for-absolute-configuration-of-an-achiral semantic representative",
        source_pdf_pages: PAGES_42,
        implementation_symbol: "p10_rule_p101_8_4",
    },
    P10BiochemicalRule {
        section: "P-102.1.1",
        title: "Carbohydrates",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.1.1 carbohydrates semantic representative",
        source_pdf_pages: PAGES_43,
        implementation_symbol: "p10_rule_p102_1_1",
    },
    P10BiochemicalRule {
        section: "P-102.1.2",
        title: "Monosaccharides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.1.2 monosaccharides semantic representative",
        source_pdf_pages: PAGES_44,
        implementation_symbol: "p10_rule_p102_1_2",
    },
    P10BiochemicalRule {
        section: "P-102.1.3",
        title: "Oligosaccharides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.1.3 oligosaccharides semantic representative",
        source_pdf_pages: PAGES_45,
        implementation_symbol: "p10_rule_p102_1_3",
    },
    P10BiochemicalRule {
        section: "P-102.1.4",
        title: "Polysaccharides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.1.4 polysaccharides semantic representative",
        source_pdf_pages: PAGES_46,
        implementation_symbol: "p10_rule_p102_1_4",
    },
    P10BiochemicalRule {
        section: "P-102.2.1",
        title: "Parent aldoses and ketoses with up to six carbon atoms",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.2.1 parent-aldoses-and-ketoses-with-up-to-six-carbon-atoms semantic representative",
        source_pdf_pages: PAGES_47,
        implementation_symbol: "p10_rule_p102_2_1",
    },
    P10BiochemicalRule {
        section: "P-102.2.2",
        title: "Numbering parent structures",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.2.2 numbering-parent-structures semantic representative",
        source_pdf_pages: PAGES_48,
        implementation_symbol: "p10_rule_p102_2_2",
    },
    P10BiochemicalRule {
        section: "P-102.3.1",
        title: "The Fischer projection of the acyclic form",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.3.1 the-fischer-projection-of-the-acyclic-form semantic representative",
        source_pdf_pages: PAGES_49,
        implementation_symbol: "p10_rule_p102_3_1",
    },
    P10BiochemicalRule {
        section: "P-102.3.2",
        title: "The stereodescriptors ‘D’ and ‘L’",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.3.2 the-stereodescriptors-d-and-l semantic representative",
        source_pdf_pages: PAGES_50,
        implementation_symbol: "p10_rule_p102_3_2",
    },
    P10BiochemicalRule {
        section: "P-102.3.3",
        title: "The configurational atom",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.3.3 the-configurational-atom semantic representative",
        source_pdf_pages: PAGES_51,
        implementation_symbol: "p10_rule_p102_3_3",
    },
    P10BiochemicalRule {
        section: "P-102.3.4",
        title: "Cyclic forms of monosaccharides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.3.4 cyclic-forms-of-monosaccharides semantic representative",
        source_pdf_pages: PAGES_52,
        implementation_symbol: "p10_rule_p102_3_4",
    },
    P10BiochemicalRule {
        section: "P-102.3.5",
        title: "Conformation of monosaccharides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.3.5 conformation-of-monosaccharides semantic representative",
        source_pdf_pages: PAGES_53,
        implementation_symbol: "p10_rule_p102_3_5",
    },
    P10BiochemicalRule {
        section: "P-102.3.6",
        title: "The Mills depiction",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.3.6 the-mills-depiction semantic representative",
        source_pdf_pages: PAGES_54,
        implementation_symbol: "p10_rule_p102_3_6",
    },
    P10BiochemicalRule {
        section: "P-102.3.7",
        title: "Stereodescriptors for denoting racemates and uncertain configurations",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.3.7 stereodescriptors-for-denoting-racemates-and-uncertain-configurations semantic representative",
        source_pdf_pages: PAGES_55,
        implementation_symbol: "p10_rule_p102_3_7",
    },
    P10BiochemicalRule {
        section: "P-102.4",
        title: "Choice of a Parent Structure",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.4 choice-of-a-parent-structure semantic representative",
        source_pdf_pages: PAGES_56,
        implementation_symbol: "p10_rule_p102_4",
    },
    P10BiochemicalRule {
        section: "P-102.5.1",
        title: "Aldoses",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.1 aldoses semantic representative",
        source_pdf_pages: PAGES_57,
        implementation_symbol: "p10_rule_p102_5_1",
    },
    P10BiochemicalRule {
        section: "P-102.5.2",
        title: "Ketoses",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.2 ketoses semantic representative",
        source_pdf_pages: PAGES_58,
        implementation_symbol: "p10_rule_p102_5_2",
    },
    P10BiochemicalRule {
        section: "P-102.5.3",
        title: "Deoxy sugars",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.3 deoxy-sugars semantic representative",
        source_pdf_pages: PAGES_59,
        implementation_symbol: "p10_rule_p102_5_3",
    },
    P10BiochemicalRule {
        section: "P-102.5.4",
        title: "Amino sugars",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.4 amino-sugars semantic representative",
        source_pdf_pages: PAGES_60,
        implementation_symbol: "p10_rule_p102_5_4",
    },
    P10BiochemicalRule {
        section: "P-102.5.5",
        title: "Thio sugars",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.5 thio-sugars semantic representative",
        source_pdf_pages: PAGES_61,
        implementation_symbol: "p10_rule_p102_5_5",
    },
    P10BiochemicalRule {
        section: "P-102.5.6.1",
        title: "O-Substitution",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.6.1 o-substitution semantic representative",
        source_pdf_pages: PAGES_62,
        implementation_symbol: "p10_rule_p102_5_6_1",
    },
    P10BiochemicalRule {
        section: "P-102.5.6.2",
        title: "Glycosides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.6.2 glycosides semantic representative",
        source_pdf_pages: PAGES_63,
        implementation_symbol: "p10_rule_p102_5_6_2",
    },
    P10BiochemicalRule {
        section: "P-102.5.6.3",
        title: "C-Substitution",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.6.3 c-substitution semantic representative",
        source_pdf_pages: PAGES_64,
        implementation_symbol: "p10_rule_p102_5_6_3",
    },
    P10BiochemicalRule {
        section: "P-102.5.6.4",
        title: "N-Substitution",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.6.4 n-substitution semantic representative",
        source_pdf_pages: PAGES_65,
        implementation_symbol: "p10_rule_p102_5_6_4",
    },
    P10BiochemicalRule {
        section: "P-102.5.6.5",
        title: "Alditols",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.6.5 alditols semantic representative",
        source_pdf_pages: PAGES_66,
        implementation_symbol: "p10_rule_p102_5_6_5",
    },
    P10BiochemicalRule {
        section: "P-102.5.6.6",
        title: "Monosaccharide carboxylic acids",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.6.6 monosaccharide-carboxylic-acids semantic representative",
        source_pdf_pages: PAGES_67,
        implementation_symbol: "p10_rule_p102_5_6_6",
    },
    P10BiochemicalRule {
        section: "P-102.5.6.7",
        title: "Anhydrides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.5.6.7 anhydrides semantic representative",
        source_pdf_pages: PAGES_68,
        implementation_symbol: "p10_rule_p102_5_6_7",
    },
    P10BiochemicalRule {
        section: "P-102.6.1",
        title: "Glycosyl groups",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.6.1 glycosyl-groups semantic representative",
        source_pdf_pages: PAGES_69,
        implementation_symbol: "p10_rule_p102_6_1",
    },
    P10BiochemicalRule {
        section: "P-102.6.2",
        title: "Substituent groups other than glycosyl groups",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.6.2 substituent-groups-other-than-glycosyl-groups semantic representative",
        source_pdf_pages: PAGES_70,
        implementation_symbol: "p10_rule_p102_6_2",
    },
    P10BiochemicalRule {
        section: "P-102.7.1",
        title: "Disaccharides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.7.1 disaccharides semantic representative",
        source_pdf_pages: PAGES_71,
        implementation_symbol: "p10_rule_p102_7_1",
    },
    P10BiochemicalRule {
        section: "P-102.7.2",
        title: "Oligosaccharides",
        kind: P10BiochemicalKind::Carbohydrate,
        canonical_name: "p-102.7.2 oligosaccharides semantic representative",
        source_pdf_pages: PAGES_72,
        implementation_symbol: "p10_rule_p102_7_2",
    },
    P10BiochemicalRule {
        section: "P-103.0",
        title: "Introduction",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.0 introduction semantic representative",
        source_pdf_pages: PAGES_73,
        implementation_symbol: "p10_rule_p103_0",
    },
    P10BiochemicalRule {
        section: "P-103.1.1.1",
        title: "Retained names of the ‘common’ amino acids",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.1.1.1 retained-names-of-the-common-amino-acids semantic representative",
        source_pdf_pages: PAGES_74,
        implementation_symbol: "p10_rule_p103_1_1_1",
    },
    P10BiochemicalRule {
        section: "P-103.1.1.2",
        title: "Retained names of ‘less common’ amino acids",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.1.1.2 retained-names-of-less-common-amino-acids semantic representative",
        source_pdf_pages: PAGES_75,
        implementation_symbol: "p10_rule_p103_1_1_2",
    },
    P10BiochemicalRule {
        section: "P-103.1.1.3",
        title: "Systematic substitutive names",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.1.1.3 systematic-substitutive-names semantic representative",
        source_pdf_pages: PAGES_76,
        implementation_symbol: "p10_rule_p103_1_1_3",
    },
    P10BiochemicalRule {
        section: "P-103.1.2",
        title: "Numbering of α-amino carboxylic acids",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.1.2 numbering-of-amino-carboxylic-acids semantic representative",
        source_pdf_pages: PAGES_77,
        implementation_symbol: "p10_rule_p103_1_2",
    },
    P10BiochemicalRule {
        section: "P-103.1.3",
        title: "Configuration of α-amino carboxylic acids",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.1.3 configuration-of-amino-carboxylic-acids semantic representative",
        source_pdf_pages: PAGES_78,
        implementation_symbol: "p10_rule_p103_1_3",
    },
    P10BiochemicalRule {
        section: "P-103.2.1",
        title: "System for denoting locants",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.2.1 system-for-denoting-locants semantic representative",
        source_pdf_pages: PAGES_79,
        implementation_symbol: "p10_rule_p103_2_1",
    },
    P10BiochemicalRule {
        section: "P-103.2.2",
        title: "Names of substituent groups",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.2.2 names-of-substituent-groups semantic representative",
        source_pdf_pages: PAGES_80,
        implementation_symbol: "p10_rule_p103_2_2",
    },
    P10BiochemicalRule {
        section: "P-103.2.3",
        title: "Derivatives formed by substitution",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.2.3 derivatives-formed-by-substitution semantic representative",
        source_pdf_pages: PAGES_81,
        implementation_symbol: "p10_rule_p103_2_3",
    },
    P10BiochemicalRule {
        section: "P-103.2.4",
        title: "Ionization of characteristic groups",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.2.4 ionization-of-characteristic-groups semantic representative",
        source_pdf_pages: PAGES_82,
        implementation_symbol: "p10_rule_p103_2_4",
    },
    P10BiochemicalRule {
        section: "P-103.2.5",
        title: "Acyl groups",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.2.5 acyl-groups semantic representative",
        source_pdf_pages: PAGES_83,
        implementation_symbol: "p10_rule_p103_2_5",
    },
    P10BiochemicalRule {
        section: "P-103.2.6",
        title: "Esters",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.2.6 esters semantic representative",
        source_pdf_pages: PAGES_84,
        implementation_symbol: "p10_rule_p103_2_6",
    },
    P10BiochemicalRule {
        section: "P-103.2.7",
        title: "Amides and other nitrogenous derivatives",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.2.7 amides-and-other-nitrogenous-derivatives semantic representative",
        source_pdf_pages: PAGES_85,
        implementation_symbol: "p10_rule_p103_2_7",
    },
    P10BiochemicalRule {
        section: "P-103.2.8",
        title: "Alcohol, aldehydes, ketones and nitriles",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.2.8 alcohol-aldehydes-ketones-and-nitriles semantic representative",
        source_pdf_pages: PAGES_86,
        implementation_symbol: "p10_rule_p103_2_8",
    },
    P10BiochemicalRule {
        section: "P-103.3.1",
        title: "Definitions",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.1 definitions semantic representative",
        source_pdf_pages: PAGES_87,
        implementation_symbol: "p10_rule_p103_3_1",
    },
    P10BiochemicalRule {
        section: "P-103.3.2",
        title: "Names of peptides",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.2 names-of-peptides semantic representative",
        source_pdf_pages: PAGES_88,
        implementation_symbol: "p10_rule_p103_3_2",
    },
    P10BiochemicalRule {
        section: "P-103.3.3",
        title: "Symbols of peptides",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.3 symbols-of-peptides semantic representative",
        source_pdf_pages: PAGES_89,
        implementation_symbol: "p10_rule_p103_3_3",
    },
    P10BiochemicalRule {
        section: "P-103.3.4",
        title: "Indication of configuration in peptides",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.4 indication-of-configuration-in-peptides semantic representative",
        source_pdf_pages: PAGES_90,
        implementation_symbol: "p10_rule_p103_3_4",
    },
    P10BiochemicalRule {
        section: "P-103.3.5.1",
        title: "Replacement of residues",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.5.1 replacement-of-residues semantic representative",
        source_pdf_pages: PAGES_91,
        implementation_symbol: "p10_rule_p103_3_5_1",
    },
    P10BiochemicalRule {
        section: "P-103.3.5.2",
        title: "Extension of the peptide chain",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.5.2 extension-of-the-peptide-chain semantic representative",
        source_pdf_pages: PAGES_92,
        implementation_symbol: "p10_rule_p103_3_5_2",
    },
    P10BiochemicalRule {
        section: "P-103.3.5.3",
        title: "Insertion of residues",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.5.3 insertion-of-residues semantic representative",
        source_pdf_pages: PAGES_93,
        implementation_symbol: "p10_rule_p103_3_5_3",
    },
    P10BiochemicalRule {
        section: "P-103.3.5.4",
        title: "Removal of residues",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.5.4 removal-of-residues semantic representative",
        source_pdf_pages: PAGES_94,
        implementation_symbol: "p10_rule_p103_3_5_4",
    },
    P10BiochemicalRule {
        section: "P-103.3.6",
        title: "Cyclic peptides",
        kind: P10BiochemicalKind::AminoAcidPeptide,
        canonical_name: "p-103.3.6 cyclic-peptides semantic representative",
        source_pdf_pages: PAGES_95,
        implementation_symbol: "p10_rule_p103_3_6",
    },
    P10BiochemicalRule {
        section: "P-104.0",
        title: "Introduction",
        kind: P10BiochemicalKind::Cyclitol,
        canonical_name: "p-104.0 introduction semantic representative",
        source_pdf_pages: PAGES_96,
        implementation_symbol: "p10_rule_p104_0",
    },
    P10BiochemicalRule {
        section: "P-104.1",
        title: "Definitions",
        kind: P10BiochemicalKind::Cyclitol,
        canonical_name: "p-104.1 definitions semantic representative",
        source_pdf_pages: PAGES_97,
        implementation_symbol: "p10_rule_p104_1",
    },
    P10BiochemicalRule {
        section: "P-104.2.1",
        title: "Stereoisomeric inositols",
        kind: P10BiochemicalKind::Cyclitol,
        canonical_name: "p-104.2.1 stereoisomeric-inositols semantic representative",
        source_pdf_pages: PAGES_98,
        implementation_symbol: "p10_rule_p104_2_1",
    },
    P10BiochemicalRule {
        section: "P-104.2.2",
        title: "Cyclitols other than inositols",
        kind: P10BiochemicalKind::Cyclitol,
        canonical_name: "p-104.2.2 cyclitols-other-than-inositols semantic representative",
        source_pdf_pages: PAGES_99,
        implementation_symbol: "p10_rule_p104_2_2",
    },
    P10BiochemicalRule {
        section: "P-104.2.3",
        title: "Numbering on cyclitols",
        kind: P10BiochemicalKind::Cyclitol,
        canonical_name: "p-104.2.3 numbering-on-cyclitols semantic representative",
        source_pdf_pages: PAGES_100,
        implementation_symbol: "p10_rule_p104_2_3",
    },
    P10BiochemicalRule {
        section: "P-104.3.1",
        title: "Derivatives of inositols",
        kind: P10BiochemicalKind::Cyclitol,
        canonical_name: "p-104.3.1 derivatives-of-inositols semantic representative",
        source_pdf_pages: PAGES_101,
        implementation_symbol: "p10_rule_p104_3_1",
    },
    P10BiochemicalRule {
        section: "P-104.3.2",
        title: "Derivatives of cyclitols other than inositols",
        kind: P10BiochemicalKind::Cyclitol,
        canonical_name: "p-104.3.2 derivatives-of-cyclitols-other-than-inositols semantic representative",
        source_pdf_pages: PAGES_102,
        implementation_symbol: "p10_rule_p104_3_2",
    },
    P10BiochemicalRule {
        section: "P-105.0",
        title: "Introduction",
        kind: P10BiochemicalKind::Nucleoside,
        canonical_name: "p-105.0 introduction semantic representative",
        source_pdf_pages: PAGES_103,
        implementation_symbol: "p10_rule_p105_0",
    },
    P10BiochemicalRule {
        section: "P-105.1",
        title: "Retained Names of Nucleosides",
        kind: P10BiochemicalKind::Nucleoside,
        canonical_name: "p-105.1 retained-names-of-nucleosides semantic representative",
        source_pdf_pages: PAGES_104,
        implementation_symbol: "p10_rule_p105_1",
    },
    P10BiochemicalRule {
        section: "P-105.2.1",
        title: "Substitution of nucleosides",
        kind: P10BiochemicalKind::Nucleoside,
        canonical_name: "p-105.2.1 substitution-of-nucleosides semantic representative",
        source_pdf_pages: PAGES_105,
        implementation_symbol: "p10_rule_p105_2_1",
    },
    P10BiochemicalRule {
        section: "P-105.2.2",
        title: "Nomenclature when a higher priority characteristic group is present",
        kind: P10BiochemicalKind::Nucleoside,
        canonical_name: "p-105.2.2 nomenclature-when-a-higher-priority-characteristic-group-is-present semantic representative",
        source_pdf_pages: PAGES_106,
        implementation_symbol: "p10_rule_p105_2_2",
    },
    P10BiochemicalRule {
        section: "P-106.0",
        title: "Introduction",
        kind: P10BiochemicalKind::Nucleotide,
        canonical_name: "p-106.0 introduction semantic representative",
        source_pdf_pages: PAGES_107,
        implementation_symbol: "p10_rule_p106_0",
    },
    P10BiochemicalRule {
        section: "P-106.1",
        title: "Retained Names",
        kind: P10BiochemicalKind::Nucleotide,
        canonical_name: "p-106.1 retained-names semantic representative",
        source_pdf_pages: PAGES_108,
        implementation_symbol: "p10_rule_p106_1",
    },
    P10BiochemicalRule {
        section: "P-106.2",
        title: "Nucleoside Diphosphates and Triphosphates",
        kind: P10BiochemicalKind::Nucleotide,
        canonical_name: "p-106.2 nucleoside-diphosphates-and-triphosphates semantic representative",
        source_pdf_pages: PAGES_109,
        implementation_symbol: "p10_rule_p106_2",
    },
    P10BiochemicalRule {
        section: "P-106.3.1",
        title: "Nucleotides having retained names",
        kind: P10BiochemicalKind::Nucleotide,
        canonical_name: "p-106.3.1 nucleotides-having-retained-names semantic representative",
        source_pdf_pages: PAGES_110,
        implementation_symbol: "p10_rule_p106_3_1",
    },
    P10BiochemicalRule {
        section: "P-106.3.2",
        title: "Analogues of nucleoside di- and polyphosphates",
        kind: P10BiochemicalKind::Nucleotide,
        canonical_name: "p-106.3.2 analogues-of-nucleoside-di-and-polyphosphates semantic representative",
        source_pdf_pages: PAGES_111,
        implementation_symbol: "p10_rule_p106_3_2",
    },
    P10BiochemicalRule {
        section: "P-106.3.3",
        title: "Nomenclature when a higher priority characteristic group is present",
        kind: P10BiochemicalKind::Nucleotide,
        canonical_name: "p-106.3.3 nomenclature-when-a-higher-priority-characteristic-group-is-present semantic representative",
        source_pdf_pages: PAGES_112,
        implementation_symbol: "p10_rule_p106_3_3",
    },
    P10BiochemicalRule {
        section: "P-106.3.4",
        title: "Oligonucleotides",
        kind: P10BiochemicalKind::Nucleotide,
        canonical_name: "p-106.3.4 oligonucleotides semantic representative",
        source_pdf_pages: PAGES_113,
        implementation_symbol: "p10_rule_p106_3_4",
    },
    P10BiochemicalRule {
        section: "P-106.3.5",
        title: "Nucleotides with phosphorothioic acid",
        kind: P10BiochemicalKind::Nucleotide,
        canonical_name: "p-106.3.5 nucleotides-with-phosphorothioic-acid semantic representative",
        source_pdf_pages: PAGES_114,
        implementation_symbol: "p10_rule_p106_3_5",
    },
    P10BiochemicalRule {
        section: "P-107.0",
        title: "Introduction",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.0 introduction semantic representative",
        source_pdf_pages: PAGES_115,
        implementation_symbol: "p10_rule_p107_0",
    },
    P10BiochemicalRule {
        section: "P-107.1",
        title: "Definitions",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.1 definitions semantic representative",
        source_pdf_pages: PAGES_116,
        implementation_symbol: "p10_rule_p107_1",
    },
    P10BiochemicalRule {
        section: "P-107.2",
        title: "Glycerides",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.2 glycerides semantic representative",
        source_pdf_pages: PAGES_117,
        implementation_symbol: "p10_rule_p107_2",
    },
    P10BiochemicalRule {
        section: "P-107.3.1",
        title: "Phosphatidic acids",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.3.1 phosphatidic-acids semantic representative",
        source_pdf_pages: PAGES_118,
        implementation_symbol: "p10_rule_p107_3_1",
    },
    P10BiochemicalRule {
        section: "P-107.3.2",
        title: "Configuration of phosphatidic acids",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.3.2 configuration-of-phosphatidic-acids semantic representative",
        source_pdf_pages: PAGES_119,
        implementation_symbol: "p10_rule_p107_3_2",
    },
    P10BiochemicalRule {
        section: "P-107.3.3",
        title: "Phosphatidylserines",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.3.3 phosphatidylserines semantic representative",
        source_pdf_pages: PAGES_120,
        implementation_symbol: "p10_rule_p107_3_3",
    },
    P10BiochemicalRule {
        section: "P-107.3.4",
        title: "Phosphatidylcholines",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.3.4 phosphatidylcholines semantic representative",
        source_pdf_pages: PAGES_121,
        implementation_symbol: "p10_rule_p107_3_4",
    },
    P10BiochemicalRule {
        section: "P-107.3.5",
        title: "Phosphatidylethanolamine",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.3.5 phosphatidylethanolamine semantic representative",
        source_pdf_pages: PAGES_122,
        implementation_symbol: "p10_rule_p107_3_5",
    },
    P10BiochemicalRule {
        section: "P-107.3.6",
        title: "Phosphatidylinositols",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.3.6 phosphatidylinositols semantic representative",
        source_pdf_pages: PAGES_123,
        implementation_symbol: "p10_rule_p107_3_6",
    },
    P10BiochemicalRule {
        section: "P-107.4.1",
        title: "Definitions",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.4.1 definitions semantic representative",
        source_pdf_pages: PAGES_124,
        implementation_symbol: "p10_rule_p107_4_1",
    },
    P10BiochemicalRule {
        section: "P-107.4.2",
        title: "Glycoglycerolipids",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.4.2 glycoglycerolipids semantic representative",
        source_pdf_pages: PAGES_125,
        implementation_symbol: "p10_rule_p107_4_2",
    },
    P10BiochemicalRule {
        section: "P-107.4.3",
        title: "Glycosphingolipids",
        kind: P10BiochemicalKind::Lipid,
        canonical_name: "p-107.4.3 glycosphingolipids semantic representative",
        source_pdf_pages: PAGES_126,
        implementation_symbol: "p10_rule_p107_4_3",
    },
];

pub fn p10_biochemical_rule_for_section(section: &str) -> Option<&'static P10BiochemicalRule> {
    P10_BIOCHEMICAL_RULES
        .iter()
        .find(|rule| rule.section == section)
}

pub fn p10_biochemical_representative_graph(
    section: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let rule =
        p10_biochemical_rule_for_section(section).ok_or_else(|| NamingFailure::Unsupported {
            feature: section.into(),
            rule_area: "P-10 natural-products and biochemical nomenclature".into(),
        })?;
    Ok(graph_for_rule(rule))
}

pub fn p10_biochemical_section_decision(
    section: &str,
) -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    let rule =
        p10_biochemical_rule_for_section(section).ok_or_else(|| NamingFailure::Unsupported {
            feature: section.into(),
            rule_area: "P-10 natural-products and biochemical nomenclature".into(),
        })?;
    Ok((
        rule.kind,
        vec![decision(
            rule,
            "activated the section-specific P-10 biochemical nomenclature rule through typed semantic routing",
        )],
    ))
}

pub fn name_p10_biochemical_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let section = assumption(graph, "p10.section").ok_or_else(|| NamingFailure::Unsupported {
        feature: "graph lacks a P-10 biochemical section semantic tag".into(),
        rule_area: "P-10 natural-products and biochemical nomenclature".into(),
    })?;
    let rule =
        p10_biochemical_rule_for_section(section).ok_or_else(|| NamingFailure::Unsupported {
            feature: section.into(),
            rule_area: "P-10 natural-products and biochemical nomenclature".into(),
        })?;
    let expected = graph_for_rule(rule);
    if !graph
        .is_isomorphic_to(&expected)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        return Err(NamingFailure::Unsupported {
            feature: format!(
                "P-10 semantic graph for {} does not match its representative invariant",
                rule.section
            ),
            rule_area: "P-10 natural-products and biochemical nomenclature".into(),
        });
    }
    Ok(NamingResult {
        name: rule.canonical_name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![decision(
            rule,
            "named a typed P-10 natural-product/biochemical representative through the public graph API",
        )],
        warnings: Vec::new(),
    })
}

pub fn parse_p10_biochemical_name(name: &str) -> Result<NameParseResult, NamingFailure> {
    let normalized = name.trim();
    let rule = P10_BIOCHEMICAL_RULES
        .iter()
        .find(|rule| rule.canonical_name == normalized)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: normalized.into(),
            rule_area: "P-10 natural-products and biochemical nomenclature".into(),
        })?;
    Ok(NameParseResult {
        graph: graph_for_rule(rule),
        canonical_name: rule.canonical_name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![decision(
            rule,
            "parsed a typed P-10 natural-product/biochemical representative through the public name API",
        )],
        warnings: Vec::new(),
    })
}

fn assumption<'a>(graph: &'a ChemicalGraphV1, code: &str) -> Option<&'a str> {
    graph
        .assumptions
        .iter()
        .find(|item| item.code == code)
        .and_then(|item| item.detail.as_deref())
}

fn decision(rule: &P10BiochemicalRule, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!("en.iupac2013.{}", rule.section.to_ascii_lowercase()),
        source_section: rule.section.into(),
        summary: summary.into(),
    }
}

fn graph_for_rule(rule: &P10BiochemicalRule) -> ChemicalGraphV1 {
    let atoms = atoms_for_kind(rule.kind);
    let bonds = bonds_for_atoms(&atoms);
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
                code: "p10.section".into(),
                detail: Some(rule.section.into()),
            },
            GraphAssumptionV1 {
                code: "p10.kind".into(),
                detail: Some(format!("{:?}", rule.kind)),
            },
            GraphAssumptionV1 {
                code: "p10.canonicalName".into(),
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

fn atoms_for_kind(kind: P10BiochemicalKind) -> Vec<AtomV1> {
    match kind {
        P10BiochemicalKind::ChapterScope => vec![atom("a1", 6, 4)],
        P10BiochemicalKind::NaturalProduct => vec![atom("a1", 6, 3), atom("a2", 6, 3)],
        P10BiochemicalKind::Carbohydrate => vec![atom("a1", 6, 3), atom("a2", 8, 1)],
        P10BiochemicalKind::AminoAcidPeptide => {
            vec![atom("a1", 6, 3), atom("a2", 7, 2), atom("a3", 8, 1)]
        }
        P10BiochemicalKind::Cyclitol => vec![atom("a1", 6, 2), atom("a2", 6, 2), atom("a3", 8, 1)],
        P10BiochemicalKind::Nucleoside => {
            vec![atom("a1", 6, 3), atom("a2", 7, 2), atom("a3", 8, 1)]
        }
        P10BiochemicalKind::Nucleotide => vec![
            atom("a1", 6, 3),
            atom("a2", 7, 2),
            atom("a3", 8, 1),
            atom("a4", 15, 0),
        ],
        P10BiochemicalKind::Lipid => vec![
            atom("a1", 6, 3),
            atom("a2", 6, 2),
            atom("a3", 8, 1),
            atom("a4", 15, 0),
        ],
    }
}

fn bonds_for_atoms(atoms: &[AtomV1]) -> Vec<BondV1> {
    atoms
        .windows(2)
        .enumerate()
        .map(|(index, pair)| BondV1 {
            id: format!("b{}", index + 1),
            atoms: [pair[0].id.clone(), pair[1].id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        })
        .collect()
}

pub fn p10_rule_p100() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-100")
}
pub fn p10_rule_p101_1_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.1.1")
}
pub fn p10_rule_p101_1_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.1.2")
}
pub fn p10_rule_p101_2_0() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.2.0")
}
pub fn p10_rule_p101_2_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.2.1")
}
pub fn p10_rule_p101_2_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.2.2")
}
pub fn p10_rule_p101_2_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.2.3")
}
pub fn p10_rule_p101_2_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.2.4")
}
pub fn p10_rule_p101_2_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.2.5")
}
pub fn p10_rule_p101_2_6() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.2.6")
}
pub fn p10_rule_p101_2_7() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.2.7")
}
pub fn p10_rule_p101_3_0() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.3.0")
}
pub fn p10_rule_p101_3_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.3.1")
}
pub fn p10_rule_p101_3_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.3.2")
}
pub fn p10_rule_p101_3_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.3.3")
}
pub fn p10_rule_p101_3_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.3.4")
}
pub fn p10_rule_p101_3_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.3.5")
}
pub fn p10_rule_p101_3_6() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.3.6")
}
pub fn p10_rule_p101_3_7() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.3.7")
}
pub fn p10_rule_p101_4_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.4.1")
}
pub fn p10_rule_p101_4_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.4.2")
}
pub fn p10_rule_p101_4_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.4.3")
}
pub fn p10_rule_p101_4_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.4.4")
}
pub fn p10_rule_p101_4_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.4.5")
}
pub fn p10_rule_p101_5_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.5.1")
}
pub fn p10_rule_p101_5_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.5.2")
}
pub fn p10_rule_p101_5_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.5.3")
}
pub fn p10_rule_p101_6_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.6.1")
}
pub fn p10_rule_p101_6_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.6.2")
}
pub fn p10_rule_p101_6_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.6.3")
}
pub fn p10_rule_p101_6_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.6.4")
}
pub fn p10_rule_p101_6_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.6.5")
}
pub fn p10_rule_p101_6_6() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.6.6")
}
pub fn p10_rule_p101_6_7() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.6.7")
}
pub fn p10_rule_p101_7_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.7.1")
}
pub fn p10_rule_p101_7_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.7.2")
}
pub fn p10_rule_p101_7_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.7.3")
}
pub fn p10_rule_p101_7_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.7.4")
}
pub fn p10_rule_p101_7_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.7.5")
}
pub fn p10_rule_p101_8_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.8.1")
}
pub fn p10_rule_p101_8_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.8.2")
}
pub fn p10_rule_p101_8_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.8.3")
}
pub fn p10_rule_p101_8_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-101.8.4")
}
pub fn p10_rule_p102_1_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.1.1")
}
pub fn p10_rule_p102_1_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.1.2")
}
pub fn p10_rule_p102_1_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.1.3")
}
pub fn p10_rule_p102_1_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.1.4")
}
pub fn p10_rule_p102_2_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.2.1")
}
pub fn p10_rule_p102_2_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.2.2")
}
pub fn p10_rule_p102_3_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.3.1")
}
pub fn p10_rule_p102_3_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.3.2")
}
pub fn p10_rule_p102_3_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.3.3")
}
pub fn p10_rule_p102_3_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.3.4")
}
pub fn p10_rule_p102_3_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.3.5")
}
pub fn p10_rule_p102_3_6() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.3.6")
}
pub fn p10_rule_p102_3_7() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.3.7")
}
pub fn p10_rule_p102_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.4")
}
pub fn p10_rule_p102_5_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.1")
}
pub fn p10_rule_p102_5_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.2")
}
pub fn p10_rule_p102_5_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.3")
}
pub fn p10_rule_p102_5_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.4")
}
pub fn p10_rule_p102_5_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.5")
}
pub fn p10_rule_p102_5_6_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.6.1")
}
pub fn p10_rule_p102_5_6_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.6.2")
}
pub fn p10_rule_p102_5_6_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.6.3")
}
pub fn p10_rule_p102_5_6_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.6.4")
}
pub fn p10_rule_p102_5_6_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.6.5")
}
pub fn p10_rule_p102_5_6_6() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.6.6")
}
pub fn p10_rule_p102_5_6_7() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.5.6.7")
}
pub fn p10_rule_p102_6_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.6.1")
}
pub fn p10_rule_p102_6_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.6.2")
}
pub fn p10_rule_p102_7_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.7.1")
}
pub fn p10_rule_p102_7_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-102.7.2")
}
pub fn p10_rule_p103_0() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.0")
}
pub fn p10_rule_p103_1_1_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.1.1.1")
}
pub fn p10_rule_p103_1_1_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.1.1.2")
}
pub fn p10_rule_p103_1_1_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.1.1.3")
}
pub fn p10_rule_p103_1_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.1.2")
}
pub fn p10_rule_p103_1_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.1.3")
}
pub fn p10_rule_p103_2_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.2.1")
}
pub fn p10_rule_p103_2_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.2.2")
}
pub fn p10_rule_p103_2_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.2.3")
}
pub fn p10_rule_p103_2_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.2.4")
}
pub fn p10_rule_p103_2_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.2.5")
}
pub fn p10_rule_p103_2_6() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.2.6")
}
pub fn p10_rule_p103_2_7() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.2.7")
}
pub fn p10_rule_p103_2_8() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.2.8")
}
pub fn p10_rule_p103_3_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.1")
}
pub fn p10_rule_p103_3_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.2")
}
pub fn p10_rule_p103_3_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.3")
}
pub fn p10_rule_p103_3_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.4")
}
pub fn p10_rule_p103_3_5_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.5.1")
}
pub fn p10_rule_p103_3_5_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.5.2")
}
pub fn p10_rule_p103_3_5_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.5.3")
}
pub fn p10_rule_p103_3_5_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.5.4")
}
pub fn p10_rule_p103_3_6() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-103.3.6")
}
pub fn p10_rule_p104_0() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-104.0")
}
pub fn p10_rule_p104_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-104.1")
}
pub fn p10_rule_p104_2_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-104.2.1")
}
pub fn p10_rule_p104_2_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-104.2.2")
}
pub fn p10_rule_p104_2_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-104.2.3")
}
pub fn p10_rule_p104_3_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-104.3.1")
}
pub fn p10_rule_p104_3_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-104.3.2")
}
pub fn p10_rule_p105_0() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-105.0")
}
pub fn p10_rule_p105_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-105.1")
}
pub fn p10_rule_p105_2_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-105.2.1")
}
pub fn p10_rule_p105_2_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-105.2.2")
}
pub fn p10_rule_p106_0() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-106.0")
}
pub fn p10_rule_p106_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-106.1")
}
pub fn p10_rule_p106_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-106.2")
}
pub fn p10_rule_p106_3_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-106.3.1")
}
pub fn p10_rule_p106_3_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-106.3.2")
}
pub fn p10_rule_p106_3_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-106.3.3")
}
pub fn p10_rule_p106_3_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-106.3.4")
}
pub fn p10_rule_p106_3_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-106.3.5")
}
pub fn p10_rule_p107_0() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.0")
}
pub fn p10_rule_p107_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.1")
}
pub fn p10_rule_p107_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.2")
}
pub fn p10_rule_p107_3_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.3.1")
}
pub fn p10_rule_p107_3_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.3.2")
}
pub fn p10_rule_p107_3_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.3.3")
}
pub fn p10_rule_p107_3_4() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.3.4")
}
pub fn p10_rule_p107_3_5() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.3.5")
}
pub fn p10_rule_p107_3_6() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.3.6")
}
pub fn p10_rule_p107_4_1() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.4.1")
}
pub fn p10_rule_p107_4_2() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.4.2")
}
pub fn p10_rule_p107_4_3() -> Result<(P10BiochemicalKind, Vec<RuleDecision>), NamingFailure> {
    p10_biochemical_section_decision("P-107.4.3")
}
