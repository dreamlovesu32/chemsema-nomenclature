use super::alkane::ALKANE_ROOTS;
use super::p67_polyacid_derivatives::GraphBuilder;
use super::hantzsch_widman::{name_hantzsch_widman_graph, parse_hantzsch_widman_name};
use super::parent_hydrides::{
    AcyclicParentFamily, name_acyclic_parent_hydride, parse_acyclic_parent_hydride,
};
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};
use std::sync::LazyLock;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6832ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    kind: NameKind,
}

struct GeneratedSpec {
    name: String,
    graph: ChemicalGraphV1,
    section: &'static str,
}

#[derive(Clone, Copy)]
struct PrefixSpec {
    name: &'static str,
    graph: PrefixGraph,
    section: &'static str,
    kind: NameKind,
}

#[derive(Clone, Copy)]
enum PrefixGraph {
    Single {
        z: u8,
        hydrogens: u8,
        orders: &'static [FreeValenceOrderV1],
    },
    Di {
        z: u8,
        hydrogens: [u8; 2],
        attach_both: bool,
    },
}

const SINGLE: &[FreeValenceOrderV1] = &[FreeValenceOrderV1::Single];
const DOUBLE: &[FreeValenceOrderV1] = &[FreeValenceOrderV1::Double];
const TRIPLE: &[FreeValenceOrderV1] = &[FreeValenceOrderV1::Triple];
const TWO_SINGLE: &[FreeValenceOrderV1] = &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Single];
const SINGLE_DOUBLE: &[FreeValenceOrderV1] =
    &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Double];
const THREE_SINGLE: &[FreeValenceOrderV1] = &[
    FreeValenceOrderV1::Single,
    FreeValenceOrderV1::Single,
    FreeValenceOrderV1::Single,
];

const PREFIXES: &[PrefixSpec] = &[
    preferred_prefix("phosphanyl", single(15, 2, SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix("phosphanylidene", single(15, 1, DOUBLE), "P-68.3.2.3.2.2"),
    preferred_prefix("phosphanediyl", single(15, 1, TWO_SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix("phosphanylidyne", single(15, 0, TRIPLE), "P-68.3.2.3.2.2"),
    preferred_prefix(
        "phosphanylylidene",
        single(15, 0, SINGLE_DOUBLE),
        "P-68.3.2.3.2.2",
    ),
    preferred_prefix(
        "phosphanetriyl",
        single(15, 0, THREE_SINGLE),
        "P-68.3.2.3.2.2",
    ),
    general_prefix("phosphino", single(15, 2, SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix(
        "arsanylylidene",
        single(33, 0, SINGLE_DOUBLE),
        "P-68.3.2.3.2.2",
    ),
    general_prefix(
        "arsinylidene",
        single(33, 0, SINGLE_DOUBLE),
        "P-68.3.2.3.2.2",
    ),
    preferred_prefix(
        "diphosphane-1,2-diyl",
        PrefixGraph::Di {
            z: 15,
            hydrogens: [1, 1],
            attach_both: true,
        },
        "P-68.3.2.3.2.2",
    ),
    preferred_prefix("arsanetriyl", single(33, 0, THREE_SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix("arsanyl", single(33, 2, SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix("arsanylidene", single(33, 1, DOUBLE), "P-68.3.2.3.2.2"),
    preferred_prefix("arsanediyl", single(33, 1, TWO_SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix("arsanylidyne", single(33, 0, TRIPLE), "P-68.3.2.3.2.2"),
    preferred_prefix("stibanyl", single(51, 2, SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix("stibanylidene", single(51, 1, DOUBLE), "P-68.3.2.3.2.2"),
    preferred_prefix("stibanediyl", single(51, 1, TWO_SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix("stibanylidyne", single(51, 0, TRIPLE), "P-68.3.2.3.2.2"),
    preferred_prefix(
        "stibanylylidene",
        single(51, 0, SINGLE_DOUBLE),
        "P-68.3.2.3.2.2",
    ),
    preferred_prefix(
        "stibanetriyl",
        single(51, 0, THREE_SINGLE),
        "P-68.3.2.3.2.2",
    ),
    general_prefix("stibino", single(51, 2, SINGLE), "P-68.3.2.3.2.2"),
    preferred_prefix(
        "distibanyl",
        PrefixGraph::Di {
            z: 51,
            hydrogens: [2, 1],
            attach_both: false,
        },
        "P-68.3.2.3.2.2",
    ),
    preferred_prefix("bismuthanyl", single(83, 2, SINGLE), "P-68.3.3"),
    general_prefix("bismuthino", single(83, 2, SINGLE), "P-68.3.3"),
    preferred_prefix("λ5-bismuthanylidene", single(83, 3, DOUBLE), "P-68.3.3"),
    preferred_prefix(
        "dibismuthane-1,2-diyl",
        PrefixGraph::Di {
            z: 83,
            hydrogens: [1, 1],
            attach_both: true,
        },
        "P-68.3.3",
    ),
];

const SPECS: &[Spec] = &[
    // P-68.3.2.2, PDF pp. 761-762: parent hydrides follow P-2 and
    // retained phosphine/arsine/stibine forms are general only.
    pin("phosphane", "[PH3]", "P-68.3.2.2"),
    general("phosphine", "[PH3]", "P-68.3.2.2"),
    pin("λ5-arsane", "[AsH5]", "P-68.3.2.2"),
    general("arsorane", "[AsH5]", "P-68.3.2.2"),
    pin("diphosphane", "[PH2][PH2]", "P-68.3.2.2"),
    general("diphosphine", "[PH2][PH2]", "P-68.3.2.2"),
    pin("pentaarsane", "[AsH2][AsH][AsH][AsH][AsH2]", "P-68.3.2.2"),
    pin("pentaphospholane", "[PH]1[PH][PH][PH][PH]1", "P-68.3.2.2"),
    general(
        "cyclopentaphosphane",
        "[PH]1[PH][PH][PH][PH]1",
        "P-68.3.2.2",
    ),
    pin(
        "1,3,5,2,4,6-triazatriphosphinine",
        "P1=NP(=NP(=N1))",
        "P-68.3.2.2",
    ),
    pin(
        "2,6-dioxa-7-aza-1-phosphabicyclo[2.2.2]octane",
        "P12OCCC1NCCO2",
        "P-68.3.2.2",
    ),
    pin("arsinoline", "[As]1=CC=CC2=CC=CC=C12", "P-68.3.2.2"),
    pin(
        "ethyl methylsilyl phosphonite",
        "CCOP(O[SiH2]C)OCC",
        "P-68.3.2.2",
    ),
    general(
        "3,5-dioxa-4-phospha-2-silaheptane",
        "CCOP(O[SiH2]C)OCC",
        "P-68.3.2.2",
    ),
    pin("1,1′-bistibinane", "[SbH]1CCCCC1[SbH]1CCCCC1", "P-68.3.2.2"),
    // P-68.3.2.3.1, PDF pp. 762-763: suffix nomenclature is preferred
    // to oxide/sulfide/selenide/telluride/imide functional-class names.
    pin("phosphanecarboxylic acid", "[PH2]C(=O)O", "P-68.3.2.3.1"),
    pin("phosphanecarboxamide", "[PH2]C(=O)N", "P-68.3.2.3.1"),
    pin("phenylphosphanone", "O=P(c1ccccc1)", "P-68.3.2.3.1"),
    pin(
        "triphenyl-λ5-phosphanone",
        "O=P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.2.3.1",
    ),
    general(
        "triphenylphosphane oxide",
        "O=P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.2.3.1",
    ),
    pin("N-methylphosphanimine", "CN=P", "P-68.3.2.3.1"),
    pin(
        "trimethyl-λ5-arsanetellone",
        "C[As](C)(C)=[Te]",
        "P-68.3.2.3.1",
    ),
    general(
        "trimethylarsane telluride",
        "C[As](C)(C)=[Te]",
        "P-68.3.2.3.1",
    ),
    pin("phenylarsanethione", "S=[As]c1ccccc1", "P-68.3.2.3.1"),
    pin(
        "As,As,As-trimethyl-λ5-arsanimine",
        "N=[As](C)(C)C",
        "P-68.3.2.3.1",
    ),
    general("trimethylarsane imide", "N=[As](C)(C)C", "P-68.3.2.3.1"),
    pin(
        "2,4,6-triethoxy-1,3,5,2λ5,4λ5,6λ5-triazatriphosphinane-2,4,6-trione",
        "O=P1(OCC)NP(=O)(OCC)NP(=O)(OCC)N1",
        "P-68.3.2.3.1",
    ),
    // P-68.3.2.3.2.1, PDF pp. 763-764: organyl groups are prefixes on
    // the P/As/Sb parent; retained -ine parents are general alternatives.
    pin(
        "triphenylphosphane",
        "P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.2.3.2.1",
    ),
    general(
        "triphenylphosphine",
        "P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.2.3.2.1",
    ),
    pin("ethylarsane", "CC[AsH2]", "P-68.3.2.3.2.1"),
    general("ethylarsine", "CC[AsH2]", "P-68.3.2.3.2.1"),
    pin(
        "pentamethoxy-λ5-phosphane",
        "P(OC)(OC)(OC)(OC)OC",
        "P-68.3.2.3.2.1",
    ),
    pin("cyclohexylphosphane", "[PH2]C1CCCCC1", "P-68.3.2.3.2.1"),
    general("cyclohexylphosphine", "[PH2]C1CCCCC1", "P-68.3.2.3.2.1"),
    pin(
        "(naphthalen-2-yl)arsane",
        "[AsH2]c1ccc2ccccc2c1",
        "P-68.3.2.3.2.1",
    ),
    general(
        "(naphthalen-2-yl)arsine",
        "[AsH2]c1ccc2ccccc2c1",
        "P-68.3.2.3.2.1",
    ),
    general("2-naphthylarsane", "[AsH2]c1ccc2ccccc2c1", "P-68.3.2.3.2.1"),
    pin(
        "(1-chloroethyl)(2-chloroethyl)arsane",
        "CC(Cl)[AsH]CCCl",
        "P-68.3.2.3.2.1",
    ),
    general(
        "(1-chloroethyl)(2-chloroethyl)arsine",
        "CC(Cl)[AsH]CCCl",
        "P-68.3.2.3.2.1",
    ),
    pin(
        "ethyl(methyl)(phenyl)phosphane",
        "CCP(C)c1ccccc1",
        "P-68.3.2.3.2.1",
    ),
    general(
        "ethyl(methyl)(phenyl)phosphine",
        "CCP(C)c1ccccc1",
        "P-68.3.2.3.2.1",
    ),
    pin(
        "(1-benzofuran-2-yl)phosphane",
        "[PH2]c1oc2ccccc2c1",
        "P-68.3.2.3.2.1",
    ),
    general(
        "(1-benzofuran-2-yl)phosphine",
        "[PH2]c1oc2ccccc2c1",
        "P-68.3.2.3.2.1",
    ),
    pin("(thiophen-2-yl)phosphane", "[PH2]c1ccsc1", "P-68.3.2.3.2.1"),
    general("(thiophen-2-yl)phosphine", "[PH2]c1ccsc1", "P-68.3.2.3.2.1"),
    pin(
        "(ethane-1,2-diyl)bis(dimethylphosphane)",
        "P(C)(C)CCP(C)C",
        "P-68.3.2.3.2.1",
    ),
    general(
        "(ethane-1,2-diyl)bis(dimethylphosphine)",
        "P(C)(C)CCP(C)C",
        "P-68.3.2.3.2.1",
    ),
    pin(
        "(butane-1,2,4-triyl)tris(phosphane)",
        "[PH2]CC([PH2])CC[PH2]",
        "P-68.3.2.3.2.1",
    ),
    general(
        "(butane-1,2,4-triyl)tris(phosphine)",
        "[PH2]CC([PH2])CC[PH2]",
        "P-68.3.2.3.2.1",
    ),
    pin(
        "(1,2-phenylene)bis(arsane)",
        "[AsH2]c1ccccc1[AsH2]",
        "P-68.3.2.3.2.1",
    ),
    general(
        "(1,2-phenylene)bis(arsine)",
        "[AsH2]c1ccccc1[AsH2]",
        "P-68.3.2.3.2.1",
    ),
    pin(
        "(dibenzo[b,d]furan-3,7-diyl)bis(phosphane)",
        "[PH2]c1ccc2oc3cc([PH2])ccc3c2c1",
        "P-68.3.2.3.2.1",
    ),
    general(
        "(dibenzofuran-3,7-diyl)bis(phosphine)",
        "[PH2]c1ccc2oc3cc([PH2])ccc3c2c1",
        "P-68.3.2.3.2.1",
    ),
    // P-68.3.2.3.2.2, PDF pp. 764-766: substituent suffixes follow
    // P-29; the preselected -anyl forms outrank traditional -ino forms.
    pin("2-phosphanylethan-1-amine", "[PH2]CCN", "P-68.3.2.3.2.2"),
    general("2-phosphinoethan-1-amine", "[PH2]CCN", "P-68.3.2.3.2.2"),
    pin(
        "(arsanylmethyl)di(phenyl)phosphane",
        "[AsH2]CP(c1ccccc1)c1ccccc1",
        "P-68.3.2.3.2.2",
    ),
    general(
        "(arsinomethyl)di(phenyl)phosphine",
        "[AsH2]CP(c1ccccc1)c1ccccc1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4-(dimethylarsanyl)quinoline",
        "C[As](C)c1ccnc2ccccc12",
        "P-68.3.2.3.2.2",
    ),
    general(
        "4-(dimethylarsino)quinoline",
        "C[As](C)c1ccnc2ccccc12",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4-[ethyl(methyl)phosphanyl]-1H-imidazole",
        "CCP(C)c1cnc[nH]1",
        "P-68.3.2.3.2.2",
    ),
    general(
        "4-[ethyl(methyl)phosphino]-1H-imidazole",
        "CCP(C)c1cnc[nH]1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4,4′-phosphanediyldibenzoic acid",
        "O=C(O)c1ccc([PH]c2ccc(C(=O)O)cc2)cc1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4,4′-diarsenediyldiphenol",
        "Oc1ccc([As]=[As]c2ccc(O)cc2)cc1",
        "P-68.3.2.3.2.2",
    ),
    pin("arsonoacetic acid", "O=[As](O)(O)CC(=O)O", "P-68.3.2.3.2.2"),
    pin(
        "3,3′,3′′,3′′′-[1,2-phenylenebis(arsanetriyl)]tetrapropanoic acid",
        "c1ccc([As](CCC(=O)O)CCC(=O)O)c([As](CCC(=O)O)CCC(=O)O)c1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4,4′-(hydroxyarsoryl)dibenzoic acid",
        "O=C(O)c1ccc([As](=O)(O)c2ccc(C(=O)O)cc2)cc1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4,4′-(methoxyphosphoryl)dibenzoic acid",
        "O=C(O)c1ccc(P(=O)(OC)c2ccc(C(=O)O)cc2)cc1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "phosphorodichloridoylacetyl chloride",
        "O=P(Cl)(Cl)CC(=O)Cl",
        "P-68.3.2.3.2.2",
    ),
    general(
        "(dichlorophosphoryl)acetyl chloride",
        "O=P(Cl)(Cl)CC(=O)Cl",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "methyl (P,P-dimethoxyphosphinimidoyl)acetate",
        "COC(=O)CP(=N)(OC)OC",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4-(dimethylphosphinothioyl)benzoic acid",
        "O=C(O)c1ccc(P(=S)(C)C)cc1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4-(methoxyphosphoronitridoyl)benzene-1-sulfonic acid",
        "O=S(=O)(O)c1ccc(P(=N)OC)cc1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "4-(tetraphenyl-λ5-phosphanyl)benzoic acid",
        "O=C(O)c1ccc([P](c2ccccc2)(c2ccccc2)(c2ccccc2)c2ccccc2)cc1",
        "P-68.3.2.3.2.2",
    ),
    general(
        "4-(tetraphenylphosphoranyl)benzoic acid",
        "O=C(O)c1ccc([P](c2ccccc2)(c2ccccc2)(c2ccccc2)c2ccccc2)cc1",
        "P-68.3.2.3.2.2",
    ),
    pin(
        "(4-stibanylphenyl)arsane",
        "[AsH2]c1ccc([SbH2])cc1",
        "P-68.3.2.3.2.2",
    ),
    general(
        "(4-stibinophenyl)arsine",
        "[AsH2]c1ccc([SbH2])cc1",
        "P-68.3.2.3.2.2",
    ),
    // P-68.3.3, PDF p. 766: bismuth uses substitutive nomenclature;
    // oxide/imide functional-class forms are general alternatives.
    pin("bismuthane", "[BiH3]", "P-68.3.3"),
    general("bismuthine", "[BiH3]", "P-68.3.3"),
    pin("λ5-bismuthane", "[BiH5]", "P-68.3.3"),
    general("bismuthorane", "[BiH5]", "P-68.3.3"),
    pin("dibismuthane", "[BiH2][BiH2]", "P-68.3.3"),
    pin("triethenylbismuthane", "C=C[Bi](C=C)C=C", "P-68.3.3"),
    general("trivinylbismuthine", "C=C[Bi](C=C)C=C", "P-68.3.3"),
    pin("trimethylbismuthane", "C[Bi](C)C", "P-68.3.3"),
    general("trimethylbismuthine", "C[Bi](C)C", "P-68.3.3"),
    pin(
        "triphenyl-λ5-bismuthanone",
        "O=[Bi](c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.3",
    ),
    general(
        "triphenylbismuthane oxide",
        "O=[Bi](c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.3",
    ),
    pin(
        "Bi,Bi,Bi-triphenyl-λ5-bismuthanimine",
        "N=[Bi](c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.3",
    ),
    general(
        "triphenylbismuthane imide",
        "N=[Bi](c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.3",
    ),
    pin(
        "bis(oxobismuthanyl) carbonate",
        "O=[Bi]OC(=O)O[Bi]=O",
        "P-68.3.3",
    ),
    general(
        "2,4-dioxa-1,5-dibismapentane-1,3,5-trione",
        "O=[Bi]OC(=O)O[Bi]=O",
        "P-68.3.3",
    ),
    // P-68.3.3, PDF p. 767: the bismuth section continues on the
    // following page with retained heterocyclic skeletons and lambda-5
    // substitutive parents.  These four examples must not be lost merely
    // because the subsection heading and simple hydrides occur on p. 766.
    pin(
        "2,7-dihydroxy-2H-1,3,2-benzodioxabismole-5-carboxylic acid",
        "O[Bi]1Oc2c(O)cc(C(=O)O)cc2O1",
        "P-68.3.3",
    ),
    pin(
        "dichlorotri(phenyl)-λ5-bismuthane",
        "[Bi](Cl)(Cl)(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.3",
    ),
    general(
        "dichlorotri(phenyl)bismuthorane",
        "[Bi](Cl)(Cl)(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-68.3.3",
    ),
    pin(
        "2,2,2-triphenyl-1,3,2λ5-dioxabismetan-4-one",
        "O=C1O[Bi](c2ccccc2)(c2ccccc2)(c2ccccc2)O1",
        "P-68.3.3",
    ),
    pin(
        "1-chloro-1,1-bis(4-methylphenyl)-3,3-bis(trifluoromethyl)-1,3-dihydro-2,1λ5-benzoxabismole",
        "[Bi]1(Cl)(c2ccc(C)cc2)(c2ccc(C)cc2)OC(C(F)(F)F)(C(F)(F)F)c2ccccc21",
        "P-68.3.3",
    ),
];

const REJECTED: &[&str] = &[
    "cyclotriphosphazene",
    // P-68.3.2.3.1, PDF p. 762, explicitly overrides the unqualified
    // parent-structure alternative printed earlier at P-64.1.2.2.
    "oxo(phenyl)phosphane",
    "oxotriphenyl-λ5-phosphane",
    "(methylimino)phosphane",
    "phenyl(sulfanylidene)arsane",
    "4,4′-arsinicodibenzoic acid",
];
const AMBIGUOUS: &[&str] = &["arsino"];

pub fn p68_3_2_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub fn p68_3_2_ambiguous_name(name: &str) -> bool {
    AMBIGUOUS.contains(&name)
}

pub fn p68_3_2_source_names(kind: NameKind) -> Vec<&'static str> {
    SPECS
        .iter()
        .filter(|spec| spec.kind == kind)
        .map(|spec| spec.name)
        .chain(
            PREFIXES
                .iter()
                .filter(|spec| spec.kind == kind)
                .map(|spec| spec.name),
        )
        .collect()
}

// P-68.3.2.3.2, PDF p. 763: suffix classes precede this heteroatom
// sequence; within prefix mode lower rank means the senior parent class.
pub fn p68_3_2_prefix_seniority(atomic_number: u8) -> Option<u8> {
    [
        7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81, 8, 16, 34, 52,
    ]
    .iter()
    .position(|candidate| *candidate == atomic_number)
    .map(|index| index as u8)
}

pub fn name_p68_3_2_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub fn name_p68_3_2_systematic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for spec in SPECS.iter().filter(|spec| spec.kind == kind) {
        let target = spec_graph(spec)?;
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(spec));
        }
    }
    for spec in PREFIXES.iter().filter(|spec| spec.kind == kind) {
        let target = prefix_graph(spec);
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(prefix_result(spec));
        }
    }
    if kind == NameKind::Preferred {
        for generated in p68_3_2_3_1_suffix_candidates()
            .iter()
            .chain(p68_3_2_3_2_1_phenyl_parent_candidates())
        {
            if graph == &generated.graph
                || graph.is_isomorphic_to(&generated.graph).map_err(invalid)?
            {
                return Ok(generated_result(&generated));
            }
        }
        if p68_3_2_2_contains_p_as_or_sb(graph)
            && let Ok(parent) = name_hantzsch_widman_graph(graph)
        {
            return Ok(p68_3_2_2_hantzsch_widman_result(&parent.name));
        }
    }
    // P-68.3.2.2, PDF pp. 761-762 refers P/As/Sb parent hydrides to the
    // P-2 rules. Reuse P-21 for homogeneous acyclic chains after the more
    // senior suffix and source-specific routes above have had precedence.
    if kind == NameKind::Preferred
        && let Ok(parent) = name_acyclic_parent_hydride(graph)
        && p68_3_2_2_is_homogeneous_pnictogen_parent(&parent)
    {
        return Ok(p68_3_2_2_generated_parent_result(
            &parent.name,
            parent.family,
        ));
    }
    Err(unsupported(
        "not a graph-backed P-68.3.2/P-68.3.3 structure",
    ))
}

pub fn parse_p68_3_2(name: &str) -> Result<P6832ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-68.3.2 name is empty or has outer whitespace"));
    }
    if name == "oxo(phenyl)phosphane" {
        return Err(invalid(
            "P-68.3.2.3.1 explicitly overrides the unqualified P-64.1.2.2 alternative `oxo(phenyl)phosphane`; use `phenylphosphanone`",
        ));
    }
    if REJECTED.contains(&name) {
        return Err(invalid(format!("P-68.3 explicitly rejects `{name}`")));
    }
    // P-68.3.2.3.2.2 prints traditional `arsino` for both arsanyl and
    // arsanetriyl topologies. Without bonding context the inverse is not
    // one graph, so the public parser preserves that ambiguity.
    if AMBIGUOUS.contains(&name) {
        return Err(NamingFailure::Ambiguous {
            message:
                "P-68.3.2.3.2.2 traditional `arsino` does not determine one free-valence topology"
                    .into(),
        });
    }
    let generated = p68_3_2_3_1_suffix_candidates()
        .iter()
        .chain(p68_3_2_3_2_1_phenyl_parent_candidates())
        .find(|candidate| candidate.name == name);
    let generated_parent = parse_acyclic_parent_hydride(name)
        .ok()
        .filter(p68_3_2_2_is_homogeneous_pnictogen_parent);
    let generated_cyclic = parse_hantzsch_widman_name(name)
        .ok()
        .filter(|parent| p68_3_2_2_contains_p_as_or_sb(&parent.graph));
    let (graph, kind) = if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        (spec_graph(spec)?, spec.kind)
    } else if let Some(spec) = PREFIXES.iter().find(|spec| spec.name == name) {
        (prefix_graph(spec), spec.kind)
    } else if let Some(generated) = generated {
        (generated.graph.clone(), NameKind::Preferred)
    } else if let Some(parent) = generated_parent {
        (parent.graph, NameKind::Preferred)
    } else if let Some(parent) = generated_cyclic {
        (parent.graph, NameKind::Preferred)
    } else {
        return Err(unsupported("not a P-68.3.2/P-68.3.3 source name"));
    };
    let named = name_by_kind(&graph, kind)?;
    Ok(P6832ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn p68_3_2_2_contains_p_as_or_sb(graph: &ChemicalGraphV1) -> bool {
    graph
        .atoms
        .iter()
        .any(|atom| matches!(atom.atomic_number, 15 | 33 | 51))
}

fn p68_3_2_2_hantzsch_widman_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-68.3.2.2".into(),
                source_section: "P-68.3.2.2".into(),
                summary: "selected the preselected cyclic phosphorus, arsenic, or antimony parent hydride".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-22.2.2".into(),
                source_section: "P-22.2.2".into(),
                summary: "constructed the three- through ten-membered pnictogen heteromonocycle by Hantzsch-Widman nomenclature".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

static P683231_SUFFIX_CANDIDATES: LazyLock<Vec<GeneratedSpec>> =
    LazyLock::new(build_p68_3_2_3_1_suffix_candidates);

fn p68_3_2_3_1_suffix_candidates() -> &'static [GeneratedSpec] {
    &P683231_SUFFIX_CANDIDATES
}

fn build_p68_3_2_3_1_suffix_candidates() -> Vec<GeneratedSpec> {
    // P-68.3.2.3.1, PDF p. 762: suffix names are preferred for =O, =S,
    // =Se, =Te, and =NH on P/As/Sb parent hydrides; P-68.3.3 adopts the same
    // suffix preference for Bi. Generate the common
    // uniform normal C1-C20 trialkyl lambda-5 topology across the complete
    // 4 x 5 element matrix. The printed methyl/phenyl groups instantiate R; they do
    // not restrict the suffix operation to one substituent.
    let mut candidates = Vec::new();
    for (center_z, locant, parent, ketone_parent, section) in [
        (15, "P", "phosphane", "phosphan", "P-68.3.2.3.1"),
        (33, "As", "arsane", "arsan", "P-68.3.2.3.1"),
        (51, "Sb", "stibane", "stiban", "P-68.3.2.3.1"),
        // P-68.3.3, PDF p. 766: bismuth compounds use substitutive
        // suffixes exactly as indicated for P/As/Sb, and those names are
        // preferred to oxide/sulfide/selenide/telluride/imide class names.
        (83, "Bi", "bismuthane", "bismuthan", "P-68.3.3"),
    ] {
        if center_z != 83 {
            // P-68.3.2.3.1, PDF p. 762, prints phenylphosphanone and
            // phenylarsanethione while defining the same suffix operation
            // for =O, =S, =Se, and =Te on P/As/Sb parent hydrides.  Generate
            // that single-phenyl parent topology across the full stated
            // 3 x 4 matrix instead of retaining two disconnected examples.
            for (suffix_z, suffix) in [(8, "one"), (16, "thione"), (34, "selone"), (52, "tellone")]
            {
                let stem = if suffix_z == 8 { ketone_parent } else { parent };
                candidates.push(GeneratedSpec {
                    name: format!("phenyl{stem}{suffix}"),
                    graph: p68_3_2_3_1_phenyl_suffix_graph(center_z, suffix_z),
                    section,
                });
            }
            // P-68.3.2.3.1, PDF p. 762, prints HP=N-Me as
            // `N-methylphosphanimine`.  The imine suffix is the preferred
            // method and the N-organyl group retains its N locant. Generate
            // normal C1-C20 N-alkyl members for each P/As/Sb parent.
            for (alkyl_length, root) in ALKANE_ROOTS.iter().enumerate().skip(1) {
                let alkyl = format!("{root}yl");
                candidates.push(GeneratedSpec {
                    name: format!("N-{alkyl}{ketone_parent}imine"),
                    graph: p68_3_2_3_1_n_alkyl_imine_graph(center_z, alkyl_length),
                    section,
                });
            }
        }
        for (alkyl_length, root) in ALKANE_ROOTS.iter().enumerate().skip(1) {
            let alkyl = format!("{root}yl");
            for (suffix_z, suffix) in [(8, "one"), (16, "thione"), (34, "selone"), (52, "tellone")]
            {
                let stem = if suffix_z == 8 { ketone_parent } else { parent };
                candidates.push(GeneratedSpec {
                    name: format!("tri{alkyl}-λ5-{stem}{suffix}"),
                    graph: p68_3_2_3_1_trialkyl_suffix_graph(center_z, suffix_z, 0, alkyl_length),
                    section,
                });
            }
            candidates.push(GeneratedSpec {
                name: format!("{locant},{locant},{locant}-tri{alkyl}-λ5-{ketone_parent}imine"),
                graph: p68_3_2_3_1_trialkyl_suffix_graph(center_z, 7, 1, alkyl_length),
                section,
            });
        }
    }
    candidates
}

static P6832321_PHENYL_PARENT_CANDIDATES: LazyLock<Vec<GeneratedSpec>> =
    LazyLock::new(build_p68_3_2_3_2_1_phenyl_parent_candidates);

fn p68_3_2_3_2_1_phenyl_parent_candidates() -> &'static [GeneratedSpec] {
    &P6832321_PHENYL_PARENT_CANDIDATES
}

fn build_p68_3_2_3_2_1_phenyl_parent_candidates() -> Vec<GeneratedSpec> {
    // P-68.3.2.3.2.1, PDF p. 763: alkyl, aryl, and other organyl groups
    // are cited as prefixes directly on phosphane, arsane, and stibane.
    // The displayed triphenylphosphane is one member of this operation;
    // generate one through three phenyl replacements for all three parents.
    let mut candidates = Vec::new();
    for (center_z, parent) in [(15, "phosphane"), (33, "arsane"), (51, "stibane")] {
        for phenyl_count in 1..=3 {
            let multiplier = match phenyl_count {
                1 => "",
                2 => "di",
                3 => "tri",
                _ => unreachable!(),
            };
            candidates.push(GeneratedSpec {
                name: format!("{multiplier}phenyl{parent}"),
                graph: p68_3_2_3_2_1_phenyl_parent_graph(center_z, phenyl_count),
                section: "P-68.3.2.3.2.1",
            });
        }
    }
    candidates
}

fn p68_3_2_3_2_1_phenyl_parent_graph(center_z: u8, phenyl_count: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(center_z, (3 - phenyl_count) as u8, 0, "center");
    for branch in 0..phenyl_count {
        let phenyl = (0..6)
            .map(|index| {
                builder.add_atom(
                    6,
                    u8::from(index != 0),
                    0,
                    &format!("phenyl-{branch}-{index}"),
                )
            })
            .collect::<Vec<_>>();
        builder.connect(&center, &phenyl[0], BondKind::Single);
        for index in 0..6 {
            builder.connect(
                &phenyl[index],
                &phenyl[(index + 1) % 6],
                if index % 2 == 0 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
            );
        }
    }
    builder.finish()
}

fn p68_3_2_3_1_trialkyl_suffix_graph(
    center_z: u8,
    suffix_z: u8,
    suffix_hydrogens: u8,
    alkyl_length: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(center_z, 0, 0, "center");
    for branch in 0..3 {
        let mut previous = center.clone();
        for position in 0..alkyl_length {
            let carbon = builder.add_atom(
                6,
                if position + 1 == alkyl_length { 3 } else { 2 },
                0,
                &format!("alkyl-{branch}-{position}"),
            );
            builder.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    let suffix = builder.add_atom(suffix_z, suffix_hydrogens, 0, "suffix");
    builder.connect(&center, &suffix, BondKind::Double);
    builder.finish()
}

fn p68_3_2_3_1_phenyl_suffix_graph(center_z: u8, suffix_z: u8) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(center_z, 0, 0, "center");
    let suffix = builder.add_atom(suffix_z, 0, 0, "suffix");
    builder.connect(&center, &suffix, BondKind::Double);
    let phenyl = (0..6)
        .map(|index| builder.add_atom(6, u8::from(index != 0), 0, &format!("phenyl-{index}")))
        .collect::<Vec<_>>();
    builder.connect(&center, &phenyl[0], BondKind::Single);
    for index in 0..6 {
        builder.connect(
            &phenyl[index],
            &phenyl[(index + 1) % 6],
            if index % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        );
    }
    builder.finish()
}

fn p68_3_2_3_1_n_alkyl_imine_graph(center_z: u8, alkyl_length: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(center_z, 1, 0, "center");
    let nitrogen = builder.add_atom(7, 0, 0, "imino-nitrogen");
    builder.connect(&center, &nitrogen, BondKind::Double);
    let mut previous = nitrogen;
    for position in 0..alkyl_length {
        let carbon = builder.add_atom(
            6,
            if position + 1 == alkyl_length { 3 } else { 2 },
            0,
            &format!("n-alkyl-{position}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
    builder.finish()
}

fn generated_result(spec: &GeneratedSpec) -> NamingResult {
    NamingResult {
        name: spec.name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
            source_section: spec.section.into(),
            summary: if spec.section == "P-68.3.2.3.2.1" {
                "cited aryl groups as prefixes on the phosphane, arsane, or stibane parent hydride"
            } else {
                "used the preferred suffix on the P, As, Sb, or Bi lambda parent rather than an oxide, sulfide, selenide, telluride, or imide class name"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn p68_3_2_2_is_homogeneous_pnictogen_parent(
    parent: &super::parent_hydrides::AcyclicParentHydrideResult,
) -> bool {
    // P-68.3.2 excludes bismuth, which is handled separately in P-68.3.3.
    // This generated branch is deliberately homogeneous: heterogeneous and
    // cyclic parents still need their respective P-21/P-22 graph algorithms.
    matches!(
        parent.family,
        AcyclicParentFamily::Mononuclear | AcyclicParentFamily::HomogeneousHeteroatom
    ) && parent
        .graph
        .atoms
        .first()
        .is_some_and(|first| matches!(first.atomic_number, 15 | 33 | 51))
        && parent
            .graph
            .atoms
            .iter()
            .all(|atom| atom.atomic_number == parent.graph.atoms[0].atomic_number)
}

fn p68_3_2_2_generated_parent_result(name: &str, family: AcyclicParentFamily) -> NamingResult {
    let p21_section = match family {
        AcyclicParentFamily::Mononuclear => "P-21.1.1",
        AcyclicParentFamily::HomogeneousHeteroatom => "P-21.2.2",
        _ => unreachable!("P-68.3.2.2 generated route is homogeneous"),
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-68.3.2.2".into(),
                source_section: "P-68.3.2.2".into(),
                summary: "selected the preselected homogeneous phosphorus, arsenic, or antimony parent-hydride family".into(),
            },
            RuleDecision {
                rule_id: format!("en.iupac2013.{}", p21_section.to_ascii_lowercase()),
                source_section: p21_section.into(),
                summary: "formed the complete mononuclear or homogeneous acyclic parent name through the P-21 algorithm".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn prefix_graph(spec: &PrefixSpec) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let (atoms, sites) = match spec.graph {
        PrefixGraph::Single {
            z,
            hydrogens,
            orders,
        } => {
            let atom = b.add_atom(z, hydrogens, 0, "e");
            (
                vec![atom.clone()],
                orders
                    .iter()
                    .map(|order| (atom.clone(), *order))
                    .collect::<Vec<_>>(),
            )
        }
        PrefixGraph::Di {
            z,
            hydrogens,
            attach_both,
        } => {
            let a = b.add_atom(z, hydrogens[0], 0, "a");
            let b_atom = b.add_atom(z, hydrogens[1], 0, "b");
            b.connect(&a, &b_atom, BondKind::Single);
            let sites = if attach_both {
                vec![
                    (a.clone(), FreeValenceOrderV1::Single),
                    (b_atom.clone(), FreeValenceOrderV1::Single),
                ]
            } else {
                vec![(b_atom.clone(), FreeValenceOrderV1::Single)]
            };
            (vec![a, b_atom], sites)
        }
    };
    let mut graph = b.finish();
    for (atom_id, _) in &sites {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *atom_id)
            .expect("pnictogen prefix atom exists");
        let total = sites
            .iter()
            .filter(|(id, _)| id == atom_id)
            .map(|(_, order)| order.bond_order())
            .sum::<u8>();
        atom.radical = match total {
            1 => RadicalState::Doublet,
            2 => RadicalState::Triplet,
            _ => RadicalState::Quartet,
        };
    }
    let _ = atoms;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: sites
                .into_iter()
                .map(|(atom, order)| FreeValenceSiteV1 { atom, order })
                .collect(),
        })
        .expect("pnictogen prefix topology is valid");
    graph
}

fn spec_graph(spec: &Spec) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(spec.smiles).map_err(|message| {
        invalid(format!(
            "{} source structure `{}` could not be represented: {message}",
            spec.section, spec.name
        ))
    })
}

fn result(spec: &Spec) -> NamingResult {
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
        source_section: spec.section.into(),
        summary: match spec.section {
            "P-68.3.2.2" => "selected the P-2 preselected phosphorus, arsenic, or antimony parent hydride",
            "P-68.3.2.3.1" => "used a suffix on the parent hydride rather than oxide/sulfide/imide functional-class wording",
            "P-68.3.2.3.2.1" => "named organyl substitution on the senior phosphane, arsane, or stibane parent",
            "P-68.3.2.3.2.2" => "used the P-29 preselected substituent prefix and the P-68.3.2.3.2 class order",
            _ => "used substitutive bismuth nomenclature and preselected bismuthane forms",
        }
        .into(),
    }];
    // P-64.1.2.2 prints phenylphosphanone as the heterone example for
    // oxygen formally double-bonded to phosphorus.  P-68 supplies the parent
    // hydride construction, so a successful shared route must preserve both
    // authorities rather than hiding the P-64 classification.
    if spec.name == "phenylphosphanone" {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p64.1.2.2".into(),
            source_section: "P-64.1.2.2".into(),
            summary: "classified the P=O structure as a P-64 heterone named by the ketone-like suffix method".into(),
        });
    }
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: spec.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn prefix_result(spec: &PrefixSpec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: spec.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
            source_section: spec.section.into(),
            summary:
                "formed the preselected P-29 pnictogen prefix with explicit free-valence topology"
                    .into(),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, section: &'static str) -> Spec {
    Spec {
        name,
        smiles,
        section,
        kind: NameKind::Preferred,
    }
}

const fn general(name: &'static str, smiles: &'static str, section: &'static str) -> Spec {
    Spec {
        name,
        smiles,
        section,
        kind: NameKind::Systematic,
    }
}

const fn single(z: u8, hydrogens: u8, orders: &'static [FreeValenceOrderV1]) -> PrefixGraph {
    PrefixGraph::Single {
        z,
        hydrogens,
        orders,
    }
}

const fn preferred_prefix(
    name: &'static str,
    graph: PrefixGraph,
    section: &'static str,
) -> PrefixSpec {
    PrefixSpec {
        name,
        graph,
        section,
        kind: NameKind::Preferred,
    }
}

const fn general_prefix(
    name: &'static str,
    graph: PrefixGraph,
    section: &'static str,
) -> PrefixSpec {
    PrefixSpec {
        name,
        graph,
        section,
        kind: NameKind::Systematic,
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
        rule_area: "P-68.3.2 phosphorus/arsenic/antimony and P-68.3.3 bismuth".into(),
    }
}
