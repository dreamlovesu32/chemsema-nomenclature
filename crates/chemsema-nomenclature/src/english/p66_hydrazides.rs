//! P-66.3 hydrazides.
//!
//! This module is split by the actual rule families in P-66.3. The first table
//! implements P-66.3.0-.1: the hydrazide definition, systematic suffixes,
//! retained acid-derived names, and their displayed preferred/general choices.

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use crate::graph::{
    AtomV1, BondKind, BondV1, ComponentV1, FreeValenceOrderV1, FreeValenceSiteV1,
    FreeValenceTopologyV1, IndexedGraph, RadicalState,
};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};
use std::collections::{HashMap, HashSet};

#[derive(Debug)]
pub(crate) struct P663ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
}

#[derive(Clone, Copy)]
struct PrefixSource {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    attachment_atomic_number: u8,
    section: &'static str,
    method: &'static str,
}

const HYDRAZIDE_PREFIXES: &[PrefixSource] = &[
    // P-66.3.2.1: removal of the acid OH gives the preferred acyl prefix;
    // carbonohydrazidoyl and concatenated hydrazinyl names are alternatives.
    prefix(
        "hydrazinecarbonyl",
        NameKind::Preferred,
        "NNC=O",
        6,
        "P-66.3.2.1",
        "hydrazide-derived-acyl-prefix",
    ),
    prefix(
        "carbonohydrazidoyl",
        NameKind::Systematic,
        "NNC=O",
        6,
        "P-66.3.2.1/P-65.2.1.4",
        "carbohydrazidoyl-prefix",
    ),
    prefix(
        "hydrazinylcarbonyl",
        NameKind::Systematic,
        "NNC=O",
        6,
        "P-66.3.2.1",
        "concatenated-hydrazinyl-prefix",
    ),
    prefix(
        "hydrazinesulfonyl",
        NameKind::Preferred,
        "NNS(=O)=O",
        16,
        "P-66.3.2.1/P-65.3.2.2.2",
        "hydrazide-derived-acyl-prefix",
    ),
    prefix(
        "hydrazinylsulfonyl",
        NameKind::Systematic,
        "NNS(=O)=O",
        16,
        "P-66.3.2.1",
        "concatenated-hydrazinyl-prefix",
    ),
    prefix(
        "hydrazinesulfinyl",
        NameKind::Preferred,
        "NNS=O",
        16,
        "P-66.3.2.1/P-65.3.2.2.2",
        "hydrazide-derived-acyl-prefix",
    ),
    prefix(
        "hydrazinylsulfinyl",
        NameKind::Systematic,
        "NNS=O",
        16,
        "P-66.3.2.1",
        "concatenated-hydrazinyl-prefix",
    ),
];

const SYSTEMATIC_AND_RETAINED_NAMES: &[SourceName] = &[
    // P-66.3.1.1: acyclic hydrazide, carbohydrazide, sulfonohydrazide,
    // and multiplicative suffixes. The N/N′ and superscript locants belong
    // to the hydrazide suffix, not to a hydrazine parent.
    pin(
        "pentanehydrazide",
        "CCCCC(=O)NN",
        "P-66.3.1.1",
        "hydrazide-suffix",
    ),
    pin(
        "butanedihydrazide",
        "NNC(=O)CCC(=O)NN",
        "P-66.3.1.1",
        "multiplicative-hydrazide-suffix",
    ),
    general(
        "succinohydrazide",
        "NNC(=O)CCC(=O)NN",
        "P-66.3.1.2.2",
        "retained-general-hydrazide",
    ),
    pin(
        "cyclohexanecarbohydrazide",
        "C1CCCCC1C(=O)NN",
        "P-66.3.1.1",
        "carbohydrazide-suffix",
    ),
    pin(
        "piperidine-1-carbohydrazide",
        "N1(CCCCC1)C(=O)NN",
        "P-66.3.1.1",
        "heteroatom-carbohydrazide-suffix",
    ),
    pin(
        "methanesulfonohydrazide",
        "CS(=O)(=O)NN",
        "P-66.3.1.1",
        "sulfonohydrazide-suffix",
    ),
    pin(
        "ethane-1,1,1-tricarbohydrazide",
        "CC(C(=O)NN)(C(=O)NN)C(=O)NN",
        "P-66.3.1.1",
        "multiplicative-carbohydrazide-suffix",
    ),
    // P-66.3.1.2.1: exactly five retained hydrazide PIN parents.
    pin(
        "cyanohydrazide",
        "N#CNN",
        "P-66.3.1.2.1",
        "retained-hydrazide-pin",
    ),
    general(
        "hydrazinecarbonitrile",
        "N#CNN",
        "P-66.3.1.2.1/P-66.5.1.1.3",
        "systematic-nitrile-alternative",
    ),
    pin(
        "formohydrazide",
        "C(=O)NN",
        "P-66.3.1.2.1",
        "retained-hydrazide-pin",
    ),
    // P-66.6.1.1.3, PDF p. 685: hydrazinecarbaldehyde is the aldehyde-route
    // general name for this graph, but P-66.3.1.2.1 selects formohydrazide
    // as the PIN because the hydrazide class is senior to aldehyde.
    general(
        "hydrazinecarbaldehyde",
        "C(=O)NN",
        "P-66.6.1.1.3/P-66.3.1.2.1/P-41",
        "aldehyde-route-general-name",
    ),
    pin(
        "acetohydrazide",
        "CC(=O)NN",
        "P-66.3.1.2.1",
        "retained-hydrazide-pin",
    ),
    pin(
        "benzohydrazide",
        "c1ccccc1C(=O)NN",
        "P-66.3.1.2.1",
        "retained-hydrazide-pin",
    ),
    pin(
        "oxalohydrazide",
        "NNC(=O)C(=O)NN",
        "P-66.3.1.2.1",
        "retained-hydrazide-pin",
    ),
    pin(
        "ethanimidohydrazide",
        "CC(=N)NN",
        "P-66.3.1.2.1",
        "functional-replacement-hydrazide",
    ),
    // P-66.3.1.2.2: retained aromatic names are general-only; the
    // corresponding systematic dicarbohydrazides are PINs.
    pin(
        "benzene-1,2-dicarbohydrazide",
        "NNC(=O)c1ccccc1C(=O)NN",
        "P-66.3.1.2.2",
        "systematic-dicarbohydrazide-pin",
    ),
    general(
        "phthalohydrazide",
        "NNC(=O)c1ccccc1C(=O)NN",
        "P-66.3.1.2.2",
        "retained-general-hydrazide",
    ),
    pin(
        "furan-2-carbohydrazide",
        "NNC(=O)c1ccco1",
        "P-66.3.1.2.2",
        "systematic-carbohydrazide-pin",
    ),
    general(
        "furohydrazide",
        "NNC(=O)c1ccco1",
        "P-66.3.1.2.2",
        "retained-general-hydrazide",
    ),
    pin(
        "benzene-1,3-dicarbohydrazide",
        "NNC(=O)c1cccc(C(=O)NN)c1",
        "P-66.3.1.2.2",
        "systematic-dicarbohydrazide-pin",
    ),
    general(
        "isophthalohydrazide",
        "NNC(=O)c1cccc(C(=O)NN)c1",
        "P-66.3.1.2.2",
        "retained-general-hydrazide",
    ),
    pin(
        "benzene-1,4-dicarbohydrazide",
        "NNC(=O)c1ccc(C(=O)NN)cc1",
        "P-66.3.1.2.2",
        "systematic-dicarbohydrazide-pin",
    ),
    general(
        "terephthalohydrazide",
        "NNC(=O)c1ccc(C(=O)NN)cc1",
        "P-66.3.1.2.2",
        "retained-general-hydrazide",
    ),
    // P-66.3.1.2.3: general retained acid name; substitution on that
    // retained hydrazide parent is not allowed.
    pin(
        "butanehydrazide",
        "CCCC(=O)NN",
        "P-66.3.1.2.3",
        "systematic-hydrazide-pin",
    ),
    general(
        "butyrohydrazide",
        "CCCC(=O)NN",
        "P-66.3.1.2.3",
        "retained-general-hydrazide",
    ),
    // P-66.3.1.2.4 delegates carbohydrate- and amino-acid hydrazides to
    // P-102 and P-103 while retaining the hydrazide suffix/locant rules.
    pin(
        "D-gluconohydrazide",
        "NNC(=O)C(O)C(O)C(O)C(O)CO",
        "P-66.3.1.2.4/P-102.5.6.6.2.1",
        "carbohydrate-acid-hydrazide",
    ),
    pin(
        "2-aminoacetohydrazide",
        "NCC(=O)NN",
        "P-66.3.1.2.4/P-103.2.7",
        "amino-acid-hydrazide",
    ),
    general(
        "glycinohydrazide",
        "NCC(=O)NN",
        "P-66.3.1.2.4/P-103.2.7",
        "retained-amino-acid-hydrazide",
    ),
    pin(
        "hydrazinesulfonic acid",
        "NNS(=O)(=O)O",
        "P-66.3.2.1",
        "hydrazide-derived-acid",
    ),
    pin(
        "hydrazinesulfinic acid",
        "NNS(=O)O",
        "P-66.3.2.1",
        "hydrazide-derived-acid",
    ),
    // P-66.3.2.1-.2: complete compounds illustrating preferred acyl
    // prefixes and the terminal-chain hydrazinyl + oxo construction.
    pin(
        "(hydrazinesulfonyl)acetic acid",
        "NNS(=O)(=O)CC(=O)O",
        "P-66.3.2.1/P-65.3.2.2.2",
        "hydrazide-derived-acyl-prefix",
    ),
    general(
        "(hydrazinylsulfonyl)acetic acid",
        "NNS(=O)(=O)CC(=O)O",
        "P-66.3.2.1",
        "concatenated-hydrazinyl-prefix",
    ),
    pin(
        "3-(hydrazinesulfinyl)naphthalene-2-carboxylic acid",
        "NNS(=O)c1c(C(=O)O)cc2ccccc12",
        "P-66.3.2.1/P-65.3.2.2.2",
        "hydrazide-derived-acyl-prefix",
    ),
    general(
        "3-(hydrazinylsulfinyl)naphthalene-2-carboxylic acid",
        "NNS(=O)c1c(C(=O)O)cc2ccccc12",
        "P-66.3.2.1",
        "concatenated-hydrazinyl-prefix",
    ),
    pin(
        "2-(hydrazinecarbonyl)benzene-1-sulfonic acid",
        "NNC(=O)c1ccccc1S(=O)(=O)O",
        "P-66.3.2.1",
        "hydrazide-derived-acyl-prefix",
    ),
    general(
        "2-carbonohydrazidoylbenzene-1-sulfonic acid",
        "NNC(=O)c1ccccc1S(=O)(=O)O",
        "P-66.3.2.1",
        "carbohydrazidoyl-prefix",
    ),
    pin(
        "3-hydrazinyl-3-oxopropanoic acid",
        "NNC(=O)CC(=O)O",
        "P-66.3.2.2",
        "terminal-chain-hydrazinyl-oxo",
    ),
    general(
        "(hydrazinecarbonyl)acetic acid",
        "NNC(=O)CC(=O)O",
        "P-66.3.2.2",
        "hydrazide-derived-acyl-prefix",
    ),
    general(
        "carbonohydrazidoylacetic acid",
        "NNC(=O)CC(=O)O",
        "P-66.3.2.2",
        "carbohydrazidoyl-prefix",
    ),
    // P-66.3.2.3: changing final hydrazide `e` to `o` is preferred when
    // a senior characteristic group is present. The numbered hydrazinyl
    // alternatives remain general.
    pin(
        "4-acetohydrazidobenzoic acid",
        "CC(=O)NNc1ccc(C(=O)O)cc1",
        "P-66.3.2.3",
        "hydrazido-prefix",
    ),
    general(
        "4-(2-acetylhydrazin-1-yl)benzoic acid",
        "CC(=O)NNc1ccc(C(=O)O)cc1",
        "P-66.3.2.3",
        "acylhydrazinyl-prefix",
    ),
    pin(
        "4-(N-ethylacetohydrazido)benzene-1-sulfonic acid",
        "CCN(Nc1ccc(S(=O)(=O)O)cc1)C(=O)C",
        "P-66.3.2.3",
        "substituted-hydrazido-prefix",
    ),
    general(
        "4-(2-acetyl-2-ethylhydrazin-1-yl)benzene-1-sulfonic acid",
        "CCN(Nc1ccc(S(=O)(=O)O)cc1)C(=O)C",
        "P-66.3.2.3",
        "acylhydrazinyl-prefix",
    ),
    pin(
        "4-(1-acetyl-2-ethylhydrazin-1-yl)benzoic acid",
        "CC(=O)N(NCC)c1ccc(C(=O)O)cc1",
        "P-66.3.2.3",
        "substituted-hydrazinyl-prefix",
    ),
    // P-66.3.3.1-.3: N/N′ locants replace the former hydrazine 1/2
    // locants; multiple suffixes add superscript parent locants.
    pin(
        "N-methylacetohydrazide",
        "CN(N)C(=O)C",
        "P-66.3.3.1",
        "n-locanted-hydrazide",
    ),
    pin(
        "2-chloro-N,N′,N′-trimethylpropanehydrazide",
        "CC(Cl)C(=O)N(C)N(C)C",
        "P-66.3.3.1",
        "n-prime-locanted-hydrazide",
    ),
    pin(
        "N′¹,N′⁴-dimethylnaphthalene-1,4-dicarbohydrazide",
        "CNNC(=O)c1ccc(C(=O)NNC)c2ccccc12",
        "P-66.3.3.2/P-16.9",
        "superscript-n-prime-locants",
    ),
    pin(
        "N′¹,N′⁴,6-trimethylnaphthalene-1,4-dicarbohydrazide",
        "CNNC(=O)c1ccc(C(=O)NNC)c2cc(C)ccc12",
        "P-66.3.3.2/P-16.9",
        "superscript-n-prime-locants",
    ),
    pin(
        "N′,N′′′-methylenediacetohydrazide",
        "C(NNC(=O)C)NNC(=O)C",
        "P-66.3.3.2/P-13.4.2",
        "multiplicative-hydrazide-name",
    ),
    pin(
        "N′-benzoylbenzohydrazide",
        "O=C(c1ccccc1)NNC(=O)c1ccccc1",
        "P-66.3.3.3",
        "senior-hydrazide-acyl-substitution",
    ),
    pin(
        "N′-acetyl-N′-ethyl-N-methylpropanehydrazide",
        "CC(=O)N(CC)N(C)C(=O)CC",
        "P-66.3.3.3",
        "senior-hydrazide-acyl-substitution",
    ),
    // P-66.3.4: chalcogen replacement belongs in the hydrazide suffix.
    pin(
        "propanethiohydrazide",
        "CCC(=S)NN",
        "P-66.3.4/P-33.2.2",
        "chalcogen-replacement-hydrazide",
    ),
    pin(
        "benzenecarbothiohydrazide",
        "c1ccccc1C(=S)NN",
        "P-66.3.4/P-33.2.2",
        "chalcogen-replacement-carbohydrazide",
    ),
    pin(
        "2-hydrazinyl-2-sulfanylideneacetohydrazide",
        "NNC(=S)C(=O)NN",
        "P-66.3.4",
        "systematic-chalcogen-hydrazide",
    ),
    // P-66.3.5.1-.2: carbonic/cyanic families use class seniority and
    // functional-class hydrazide multiplicative names.
    general(
        "carbononitridic hydrazide",
        "N#CNN",
        "P-66.3.5.1",
        "cyanic-systematic-alternative",
    ),
    pin(
        "hydrazinecarboxylic acid",
        "NNC(=O)O",
        "P-66.3.5.1",
        "carbonic-family-seniority",
    ),
    general(
        "carbonohydrazidic acid",
        "NNC(=O)O",
        "P-66.3.5.1",
        "carbonic-functional-class-alternative",
    ),
    pin(
        "hydrazinecarbohydrazide",
        "NNC(=O)NN",
        "P-66.3.5.1",
        "carbonic-family-seniority",
    ),
    general(
        "carbonic dihydrazide",
        "NNC(=O)NN",
        "P-66.3.5.1",
        "carbonic-functional-class-alternative",
    ),
    pin(
        "dicarbonic dihydrazide",
        "NNC(=O)OC(=O)NN",
        "P-66.3.5.2",
        "polycarbonic-functional-class-hydrazide",
    ),
    pin(
        "2-imidodicarbonic dihydrazide",
        "NNC(=O)NC(=O)NN",
        "P-66.3.5.2",
        "replacement-polycarbonic-hydrazide",
    ),
    general(
        "[(hydrazinecarbonyl)oxy]formohydrazide",
        "NNC(=O)OC(=O)NN",
        "P-66.3.5.2",
        "polycarbonic-substitutive-alternative",
    ),
    general(
        "[(hydrazinecarbonyl)amino]formohydrazide",
        "NNC(=O)NC(=O)NN",
        "P-66.3.5.2",
        "polycarbonic-substitutive-alternative",
    ),
    // P-66.3.5.3: hydrazido is preferred; numbered hydrazinyl forms are
    // alternatives. These entries encode all three displayed structures.
    pin(
        "3-formylhydrazidopropanoic acid",
        "O=CN(N)CCC(=O)O",
        "P-66.3.5.3",
        "hydrazido-prefix",
    ),
    general(
        "3-(2-formylhydrazin-1-yl)propanoic acid",
        "O=CN(N)CCC(=O)O",
        "P-66.3.5.3",
        "acylhydrazinyl-prefix",
    ),
    pin(
        "4-{[(hydrazinecarbonyl)oxy]formohydrazido}butanoic acid",
        "NNC(=O)OC(=O)NNCCCC(=O)O",
        "P-66.3.5.3",
        "hydrazido-prefix",
    ),
    general(
        "4-(2-{[(hydrazinecarbonyl)oxy]carbonyl}hydrazin-1-yl)butanoic acid",
        "NNC(=O)OC(=O)NNCCCC(=O)O",
        "P-66.3.5.3",
        "acylhydrazinyl-prefix",
    ),
    pin(
        "(hydrazinecarbohydrazido)acetic acid",
        "NNC(=O)NNCC(=O)O",
        "P-66.3.5.3",
        "hydrazido-prefix",
    ),
    general(
        "[2-(hydrazinecarbonyl)hydrazin-1-yl]acetic acid",
        "NNC(=O)NNCC(=O)O",
        "P-66.3.5.3",
        "acylhydrazinyl-prefix",
    ),
    general(
        "[2-(hydrazinylcarbonyl)hydrazin-1-yl]acetic acid",
        "NNC(=O)NNCC(=O)O",
        "P-66.3.5.3",
        "concatenated-hydrazinyl-prefix",
    ),
    // P-66.3.6: semioxamazone PINs are based on acetamide; naming as an
    // oxamic hydrazide derivative is a general alternative.
    pin(
        "2-(benzylidenehydrazinyl)-2-oxoacetamide",
        "c1ccccc1C=NNC(=O)C(=O)N",
        "P-66.3.6",
        "semioxamazone-acetamide-pin",
    ),
    general(
        "N′-benzylideneoxamic hydrazide",
        "c1ccccc1C=NNC(=O)C(=O)N",
        "P-66.3.6",
        "oxamic-hydrazide-alternative",
    ),
];

// These are the exact source-displaced constructions printed below examples
// in P-66.3.1.1-.2.1. They must fail before broader hydrazine parsing.
const REJECTED_NAMES: &[&str] = &[
    "pentanohydrazide",
    "(ethane-1,2-diyldicarbonyl)dihydrazine",
    "succinyldihydrazine",
    "(cyclohexanecarbonyl)hydrazine",
    "(piperidine-1-carbonyl)hydrazine",
    "(methanesulfonyl)hydrazine",
    "acetimidohydrazide",
    "1-acetyl-1-methylhydrazine",
    "1-(2-chloropropanoyl)-1,2,2-trimethylhydrazine",
    "1,2-dibenzoylhydrazine",
    "1-acetyl-1-ethyl-2-methyl-2-propanoylhydrazine",
    "(propanethioyl)hydrazine",
    "(thiopropionyl)hydrazine",
    "(benzenecarbothioyl)hydrazine",
    "(thiobenzoyl)hydrazine",
    "thioglycolic dihydrazide",
];

const fn pin(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        section,
        method,
    }
}

const fn general(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        section,
        method,
    }
}

const fn prefix(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    attachment_atomic_number: u8,
    section: &'static str,
    method: &'static str,
) -> PrefixSource {
    PrefixSource {
        name,
        kind,
        smiles,
        attachment_atomic_number,
        section,
        method,
    }
}

pub(crate) fn p66_3_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p66_3_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_3_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(source) = SYSTEMATIC_AND_RETAINED_NAMES
        .iter()
        .filter(|source| source.kind == kind)
        .find(|source| {
            graph
                .is_isomorphic_to(&source_graph(source).expect("reviewed P-66.3 source graph"))
                .unwrap_or(false)
        })
    {
        return Ok(result(source));
    }
    if let Some(source) = HYDRAZIDE_PREFIXES
        .iter()
        .filter(|source| source.kind == kind)
        .find(|source| {
            graph
                .is_isomorphic_to(&prefix_graph(source).expect("reviewed P-66.3 prefix graph"))
                .unwrap_or(false)
        })
    {
        return Ok(prefix_result(source));
    }
    // P-66.3.6/P-29: the imine-side residue in a semioxamazone is an
    // actual divalent prefix (benzylidene in the displayed example), not a
    // fixed word.  Name that detached fragment through the shared P-29
    // grammar and then apply the source-prescribed acetamide PIN or oxamic
    // hydrazide general construction.
    if matches!(kind, NameKind::Preferred | NameKind::Systematic) {
        if let Some(prefix) = generated_semioxamazone_prefix(graph)? {
            let name = semioxamazone_name(&prefix, kind);
            return Ok(generated_semioxamazone_result(&name, kind));
        }
    }
    if kind == NameKind::Preferred {
        // P-66.3.2.3: when a senior characteristic group makes the
        // hydrazide subordinate, remove H at the terminal nitrogen and
        // change the final `e` of the hydrazide name to `o`. This preferred
        // hydrazido route precedes the numbered acylhydrazinyl alternative.
        if let Some(name) = generated_linear_hydrazido_prefix_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.2.3",
                "generated-hydrazido-prefix",
                "changed the parent hydrazide ending to hydrazido and encoded attachment at the terminal nitrogen",
            ));
        }
        // P-66.3.1.1: generate the substitutive `hydrazide` suffix for
        // unbranched acyclic mono- and dihydrazides. The closed retained
        // PIN set above is considered first, so formo-, aceto-, and oxalo-
        // hydrazide retain their source-mandated priority.
        if let Some(name) = generated_linear_hydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.0/P-66.3.1.1",
                "generated-linear-hydrazide",
                "replaced the acid hydroxy group by hydrazino and used the hydrazide suffix on the unbranched parent",
            ));
        }
        // P-66.3.1.1: more than two carbonyl hydrazide groups on an
        // acyclic chain use locanted multiplicative `carbohydrazide`
        // suffixes. All characteristic carbons remain outside the alkane
        // parent and the parent direction supplies the lowest locant set.
        if let Some(name) = generated_unbranched_polycarbohydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.1.1/P-16.9",
                "generated-unbranched-polycarbohydrazide",
                "kept all carbonyl hydrazide carbons outside the unbranched alkane, selected the lowest locant sequence, and used the multiplicative carbohydrazide suffix",
            ));
        }
        // P-66.3.1.1: a carbonyl hydrazide group attached to a ring uses
        // `carbohydrazide`, because the carbonyl carbon is outside the ring
        // parent.
        if let Some(name) = generated_cycloalkane_carbohydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.1.1/P-22.1",
                "generated-ring-carbohydrazide",
                "kept the hydrazide carbon outside the cycloalkane parent and selected the carbohydrazide suffix",
            ));
        }
        // P-66.3.4/P-33.2.2: replacement of the external carbonyl oxygen
        // in a cycloalkane carbohydrazide gives the systematic
        // carbothio-/carboseleno-/carbotellurohydrazide suffix family.
        if let Some(name) = generated_cycloalkane_carbochalcogenohydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.4/P-33.2.2/P-22.1",
                "generated-ring-carbochalcogenohydrazide",
                "kept the hydrazide carbon outside the cycloalkane parent and applied the systematic carbonyl chalcogen-replacement suffix",
            ));
        }
        // P-66.3.1.1/P-65.3: replacing the hydroxy group of a sulfonic,
        // sulfinic, selenonic, seleninic, telluronic, or tellurinic acid by
        // -NH-NH2 gives the corresponding preselected hydrazide suffix.
        // Generate the unbranched alkyl series for all six suffix families;
        // this is distinct from P-66.3.4 replacement of a carbonyl oxygen.
        if let Some(name) = generated_linear_chalcogen_oxo_hydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.1.1/P-65.3",
                "generated-chalcogen-oxo-hydrazide",
                "replaced the acid hydroxy group by hydrazino and retained the preselected chalcogen oxoacid hydrazide suffix",
            ));
        }
        // P-66.3.4/P-33.2.2: chalcogen replacement is expressed inside
        // the substitutive hydrazide suffix, not by an acylhydrazine name
        // or by modifying a retained hydrazide with thio/seleno/telluro.
        if let Some(name) = generated_linear_chalcogen_hydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.4/P-33.2.2",
                "generated-chalcogen-hydrazide",
                "formed the chalcogen-replacement hydrazide suffix on the systematic parent",
            ));
        }
        // P-66.3.4/P-33.2.2, PDF p. 664: `sulfonothiohydrazide` is
        // explicitly cited as a functional-replacement suffix pattern. One
        // sulfonyl oxygen remains oxo while the other is replaced by S, Se,
        // or Te; this is distinct from a carbonyl thiohydrazide.
        if let Some(name) = generated_linear_sulfonochalcogenohydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.4/P-33.2.2",
                "generated-sulfonochalcogenohydrazide",
                "formed the sulfonothio-, sulfonoseleno-, or sulfonotellurohydrazide suffix by functional replacement of one sulfonyl oxygen",
            ));
        }
        // P-66.3.3.1, PDF pp. 663-664/P-29: alkyl, aryl, cycloalkyl, etc.
        // substituents are named as prefixes and located by N (the
        // carbonyl-adjacent atom) or N-prime (the terminal atom). Detach the
        // actual branches as typed P-29 free-valence fragments, group equal
        // prefix names for multiplicative citation, and retain the senior
        // hydrazide parent instead of treating the graph as a hydrazine.
        if let Some(name) = generated_n_organyl_hydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.3.1/P-29/P-16.9",
                "generated-n-organyl-hydrazide",
                "named each N-bound branch through P-29, distinguished N from N-prime, grouped equal prefixes, and retained the hydrazide parent",
            ));
        }
        // P-66.3.5.2: di- and polycarbonic acid parents take the
        // functional-class name `dihydrazide`. Homogeneous O->N/S/Se/Te
        // bridge replacements use the corresponding locanted replacement
        // prefix from the acid parent.
        if let Some(name) = polycarbonic_hydrazide_via_acid_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.5.2/P-65.2.3",
                "polycarbonic-dihydrazide-acid-join",
                "restored the corresponding polycarbonic acid so its parent direction and mixed replacement locants determine the dihydrazide name",
            ));
        }
        if let Some(name) = generated_polycarbonic_dihydrazide_name(graph)? {
            return Ok(generated_hydrazide_result(
                &name,
                "P-66.3.5.2/P-65.2.3.1.2",
                "generated-polycarbonic-dihydrazide",
                "counted the carbonic units, retained two terminal hydrazide groups, and cited homogeneous bridge replacements with numerical locants",
            ));
        }
    }
    Err(unsupported(
        "graph is outside the implemented P-66.3 source structures",
    ))
}

pub(crate) fn parse_p66_3(name: &str, kind: NameKind) -> Result<P663ParseResult, NamingFailure> {
    if p66_3_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.3.1"),
        });
    }
    let graph = if let Some(source) = SYSTEMATIC_AND_RETAINED_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
    {
        source_graph(source)?
    } else if let Some(source) = HYDRAZIDE_PREFIXES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
    {
        prefix_graph(source)?
    } else if let Some(graph) = parse_generated_semioxamazone_name(name, kind)? {
        graph
    } else if kind == NameKind::Preferred {
        if let Some(graph) = parse_generated_linear_hydrazido_prefix_name(name)? {
            graph
        } else if let Some(graph) = parse_generated_linear_hydrazide_name(name)? {
            graph
        } else if let Some(graph) = parse_generated_unbranched_polycarbohydrazide_name(name)? {
            graph
        } else if let Some(graph) = parse_generated_cycloalkane_carbohydrazide_name(name)? {
            graph
        } else if let Some(graph) = parse_generated_cycloalkane_carbochalcogenohydrazide_name(name)?
        {
            graph
        } else if let Some(graph) = parse_generated_linear_chalcogen_oxo_hydrazide_name(name)? {
            graph
        } else if let Some(graph) = parse_generated_linear_chalcogen_hydrazide_name(name)? {
            graph
        } else if let Some(graph) = parse_generated_linear_sulfonochalcogenohydrazide_name(name)? {
            graph
        } else if let Some(graph) = parse_generated_n_organyl_hydrazide_name(name)? {
            graph
        } else if let Some(graph) = parse_polycarbonic_dihydrazide_via_acid(name)? {
            graph
        } else if let Some(graph) = parse_generated_polycarbonic_dihydrazide_name(name)? {
            graph
        } else {
            return Err(unsupported("name is not in the implemented P-66.3 grammar"));
        }
    } else {
        return Err(unsupported("name is not in the implemented P-66.3 grammar"));
    };
    let named = name_with_kind(&graph, kind)?;
    Ok(P663ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn systematic_linear_hydrazide_name(carbon_count: usize) -> String {
    format!("{}anehydrazide", ALKANE_ROOTS[carbon_count])
}

fn preferred_linear_hydrazide_name(carbon_count: usize) -> String {
    // P-66.3.1.2.1: only these two members of the generated monoacid
    // family use retained carboxylic-acid hydrazide PINs.
    match carbon_count {
        1 => "formohydrazide".into(),
        2 => "acetohydrazide".into(),
        _ => systematic_linear_hydrazide_name(carbon_count),
    }
}

fn linear_hydrazide_graph(carbon_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{}(=O)NN", "C".repeat(carbon_count))).map_err(invalid)
}

fn linear_dihydrazide_name(carbon_count: usize) -> String {
    if carbon_count == 2 {
        // P-66.3.1.2.1: oxalohydrazide is one of the five retained PINs.
        "oxalohydrazide".into()
    } else {
        format!("{}anedihydrazide", ALKANE_ROOTS[carbon_count])
    }
}

fn linear_dihydrazide_graph(carbon_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!(
        "NNC(=O){}C(=O)NN",
        "C".repeat(carbon_count.saturating_sub(2))
    ))
    .map_err(invalid)
}

fn generated_linear_hydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_hydrazide_graph(carbon_count)?)
            .map_err(invalid)?
        {
            return Ok(Some(preferred_linear_hydrazide_name(carbon_count)));
        }
    }
    for carbon_count in 2..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_dihydrazide_graph(carbon_count)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_dihydrazide_name(carbon_count)));
        }
    }
    Ok(None)
}

fn parse_generated_linear_hydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if name == preferred_linear_hydrazide_name(carbon_count) {
            return linear_hydrazide_graph(carbon_count).map(Some);
        }
    }
    for carbon_count in 2..ALKANE_ROOTS.len() {
        if name == linear_dihydrazide_name(carbon_count) {
            return linear_dihydrazide_graph(carbon_count).map(Some);
        }
    }
    Ok(None)
}

fn unbranched_polycarbohydrazide_name(parent_carbons: usize, locants: &[usize]) -> String {
    let cited_locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{}ane-{cited_locants}-{}carbohydrazide",
        ALKANE_ROOTS[parent_carbons],
        MULTIPLIERS[locants.len()]
    )
}

fn unbranched_polycarbohydrazide_graph(
    parent_carbons: usize,
    locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(1..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || !(3..MULTIPLIERS.len()).contains(&locants.len())
        || locants
            .iter()
            .any(|locant| !(1..=parent_carbons).contains(locant))
        || locants.windows(2).any(|pair| pair[0] > pair[1])
    {
        return Err(invalid(
            "P-66.3.1.1 invalid unbranched polycarbohydrazide locants",
        ));
    }
    let mut smiles = String::new();
    for position in 1..=parent_carbons {
        smiles.push('C');
        for _ in 0..locants.iter().filter(|locant| **locant == position).count() {
            smiles.push_str("(C(=O)NN)");
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_unbranched_polycarbohydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 7 | 8)
        })
        || graph
            .bonds
            .iter()
            .any(|bond| !matches!(bond.kind, BondKind::Single | BondKind::Double))
    {
        return Ok(None);
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut adjacency = vec![Vec::<(usize, BondKind)>::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices
            .get(bond.atoms[0].as_str())
            .ok_or_else(|| invalid("P-66.3.1.1 missing bond endpoint"))?;
        let right = *indices
            .get(bond.atoms[1].as_str())
            .ok_or_else(|| invalid("P-66.3.1.1 missing bond endpoint"))?;
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }

    let mut removed = HashSet::new();
    let mut attachments = Vec::new();
    for (oxygen, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 8 {
            continue;
        }
        let [(carbonyl, BondKind::Double)] = adjacency[oxygen].as_slice() else {
            return Ok(None);
        };
        if graph.atoms[*carbonyl].atomic_number != 6 || adjacency[*carbonyl].len() != 3 {
            return Ok(None);
        }
        let Some(amino) = adjacency[*carbonyl].iter().find_map(|(neighbor, kind)| {
            (*kind == BondKind::Single && graph.atoms[*neighbor].atomic_number == 7)
                .then_some(*neighbor)
        }) else {
            return Ok(None);
        };
        let Some(parent) = adjacency[*carbonyl].iter().find_map(|(neighbor, kind)| {
            (*kind == BondKind::Single && graph.atoms[*neighbor].atomic_number == 6)
                .then_some(*neighbor)
        }) else {
            return Ok(None);
        };
        if adjacency[amino].len() != 2 || graph.atoms[amino].implicit_hydrogens != 1 {
            return Ok(None);
        }
        let Some(terminal) = adjacency[amino].iter().find_map(|(neighbor, kind)| {
            (*neighbor != *carbonyl
                && *kind == BondKind::Single
                && graph.atoms[*neighbor].atomic_number == 7)
                .then_some(*neighbor)
        }) else {
            return Ok(None);
        };
        if adjacency[terminal].len() != 1 || graph.atoms[terminal].implicit_hydrogens != 2 {
            return Ok(None);
        }
        removed.extend([oxygen, *carbonyl, amino, terminal]);
        attachments.push(parent);
    }
    if !(3..MULTIPLIERS.len()).contains(&attachments.len())
        || graph
            .atoms
            .iter()
            .enumerate()
            .any(|(index, atom)| matches!(atom.atomic_number, 7 | 8) && !removed.contains(&index))
    {
        return Ok(None);
    }

    let parent_atoms = (0..graph.atoms.len())
        .filter(|index| !removed.contains(index))
        .collect::<Vec<_>>();
    if parent_atoms.is_empty()
        || parent_atoms.len() >= ALKANE_ROOTS.len()
        || parent_atoms
            .iter()
            .any(|index| graph.atoms[*index].atomic_number != 6)
    {
        return Ok(None);
    }
    let parent_set = parent_atoms.iter().copied().collect::<HashSet<_>>();
    let parent_neighbors = |index: usize| {
        adjacency[index]
            .iter()
            .filter_map(|(neighbor, kind)| {
                (*kind == BondKind::Single && parent_set.contains(neighbor)).then_some(*neighbor)
            })
            .collect::<Vec<_>>()
    };
    let start = if parent_atoms.len() == 1 {
        parent_atoms[0]
    } else {
        let endpoints = parent_atoms
            .iter()
            .copied()
            .filter(|index| parent_neighbors(*index).len() == 1)
            .collect::<Vec<_>>();
        if endpoints.len() != 2
            || parent_atoms.iter().any(|index| {
                let degree = parent_neighbors(*index).len();
                degree == 0 || degree > 2
            })
        {
            return Ok(None);
        }
        endpoints[0]
    };
    let mut order = Vec::with_capacity(parent_atoms.len());
    let mut previous = None;
    let mut current = start;
    loop {
        order.push(current);
        let next = parent_neighbors(current)
            .into_iter()
            .find(|neighbor| Some(*neighbor) != previous);
        let Some(next) = next else { break };
        previous = Some(current);
        current = next;
        if order.contains(&current) {
            return Ok(None);
        }
    }
    if order.len() != parent_atoms.len() {
        return Ok(None);
    }
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, atom)| (*atom, position + 1))
        .collect::<HashMap<_, _>>();
    let mut forward = attachments
        .iter()
        .map(|atom| positions[atom])
        .collect::<Vec<_>>();
    forward.sort_unstable();
    let mut reverse = forward
        .iter()
        .map(|locant| parent_atoms.len() + 1 - locant)
        .collect::<Vec<_>>();
    reverse.sort_unstable();
    let locants = if reverse < forward { reverse } else { forward };
    Ok(Some(unbranched_polycarbohydrazide_name(
        parent_atoms.len(),
        &locants,
    )))
}

fn parse_generated_unbranched_polycarbohydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        let Some(rest) = name.strip_prefix(&format!("{}ane-", ALKANE_ROOTS[parent_carbons])) else {
            continue;
        };
        for count in 3..MULTIPLIERS.len() {
            let suffix = format!("-{}carbohydrazide", MULTIPLIERS[count]);
            let Some(locant_text) = rest.strip_suffix(&suffix) else {
                continue;
            };
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid("P-66.3.1.1 malformed carbohydrazide locant"))?;
            if locants.len() != count
                || name != unbranched_polycarbohydrazide_name(parent_carbons, &locants)
                || locants
                    .iter()
                    .any(|locant| !(1..=parent_carbons).contains(locant))
                || locants.windows(2).any(|pair| pair[0] > pair[1])
            {
                continue;
            }
            let mut reverse = locants
                .iter()
                .map(|locant| parent_carbons + 1 - locant)
                .collect::<Vec<_>>();
            reverse.sort_unstable();
            if reverse < locants {
                continue;
            }
            return unbranched_polycarbohydrazide_graph(parent_carbons, &locants).map(Some);
        }
    }
    Ok(None)
}

fn linear_hydrazido_prefix_name(carbon_count: usize) -> String {
    preferred_linear_hydrazide_name(carbon_count)
        .strip_suffix("hydrazide")
        .map(|stem| format!("{stem}hydrazido"))
        .expect("P-66.3 linear hydrazide name has hydrazide suffix")
}

fn linear_hydrazido_prefix_graph(carbon_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = linear_hydrazide_graph(carbon_count)?;
    let terminal = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 7 && atom.implicit_hydrogens == 2)
        .ok_or_else(|| invalid("P-66.3.2.3 hydrazide has no terminal NH2 nitrogen"))?;
    terminal.implicit_hydrogens -= 1;
    let atom = terminal.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_linear_hydrazido_prefix_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_hydrazido_prefix_graph(carbon_count)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_hydrazido_prefix_name(carbon_count)));
        }
    }
    Ok(None)
}

fn parse_generated_linear_hydrazido_prefix_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if name == linear_hydrazido_prefix_name(carbon_count) {
            return linear_hydrazido_prefix_graph(carbon_count).map(Some);
        }
    }
    Ok(None)
}

fn cycloalkane_carbohydrazide_name(ring_size: usize) -> String {
    format!("cyclo{}anecarbohydrazide", ALKANE_ROOTS[ring_size])
}

fn cycloalkane_carbohydrazide_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = format!("C1{}1C(=O)NN", "C".repeat(ring_size.saturating_sub(1)));
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_cycloalkane_carbohydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&cycloalkane_carbohydrazide_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(Some(cycloalkane_carbohydrazide_name(ring_size)));
        }
    }
    Ok(None)
}

fn parse_generated_cycloalkane_carbohydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        if name == cycloalkane_carbohydrazide_name(ring_size) {
            return cycloalkane_carbohydrazide_graph(ring_size).map(Some);
        }
    }
    Ok(None)
}

fn cycloalkane_carbochalcogenohydrazide_name(ring_size: usize, atomic_number: u8) -> String {
    format!(
        "cyclo{}anecarbo{}hydrazide",
        ALKANE_ROOTS[ring_size],
        chalcogen_hydrazide_infix(atomic_number).expect("reviewed chalcogen")
    )
}

fn cycloalkane_carbochalcogenohydrazide_graph(
    ring_size: usize,
    atomic_number: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let symbol = match atomic_number {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("P-66.3.4 unsupported replacement chalcogen")),
    };
    let smiles = format!(
        "C1{}1C(={symbol})NN",
        "C".repeat(ring_size.saturating_sub(1))
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_cycloalkane_carbochalcogenohydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        for ring_size in 3..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&cycloalkane_carbochalcogenohydrazide_graph(
                    ring_size,
                    atomic_number,
                )?)
                .map_err(invalid)?
            {
                return Ok(Some(cycloalkane_carbochalcogenohydrazide_name(
                    ring_size,
                    atomic_number,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_cycloalkane_carbochalcogenohydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        for ring_size in 3..ALKANE_ROOTS.len() {
            if name == cycloalkane_carbochalcogenohydrazide_name(ring_size, atomic_number) {
                return cycloalkane_carbochalcogenohydrazide_graph(ring_size, atomic_number)
                    .map(Some);
            }
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
struct ChalcogenOxoHydrazideFamily {
    atomic_number: u8,
    oxo_count: usize,
    suffix: &'static str,
}

// P-66.3.1.1: the table explicitly preselects the sulfur suffixes and their
// corresponding selenium and tellurium analogues.
const CHALCOGEN_OXO_HYDRAZIDE_FAMILIES: [ChalcogenOxoHydrazideFamily; 6] = [
    ChalcogenOxoHydrazideFamily {
        atomic_number: 16,
        oxo_count: 2,
        suffix: "sulfonohydrazide",
    },
    ChalcogenOxoHydrazideFamily {
        atomic_number: 16,
        oxo_count: 1,
        suffix: "sulfinohydrazide",
    },
    ChalcogenOxoHydrazideFamily {
        atomic_number: 34,
        oxo_count: 2,
        suffix: "selenonohydrazide",
    },
    ChalcogenOxoHydrazideFamily {
        atomic_number: 34,
        oxo_count: 1,
        suffix: "seleninohydrazide",
    },
    ChalcogenOxoHydrazideFamily {
        atomic_number: 52,
        oxo_count: 2,
        suffix: "telluronohydrazide",
    },
    ChalcogenOxoHydrazideFamily {
        atomic_number: 52,
        oxo_count: 1,
        suffix: "tellurinohydrazide",
    },
];

fn linear_chalcogen_oxo_hydrazide_name(
    carbon_count: usize,
    family: ChalcogenOxoHydrazideFamily,
) -> String {
    format!("{}ane{}", ALKANE_ROOTS[carbon_count], family.suffix)
}

fn linear_chalcogen_oxo_hydrazide_graph(
    carbon_count: usize,
    family: ChalcogenOxoHydrazideFamily,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let symbol = match family.atomic_number {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("P-66.3.1.1 unsupported chalcogen")),
    };
    let oxo = "(=O)".repeat(family.oxo_count);
    crate::smiles::parse_smiles(&format!("{}{symbol}{oxo}NN", "C".repeat(carbon_count)))
        .map_err(invalid)
}

fn generated_linear_chalcogen_oxo_hydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for family in CHALCOGEN_OXO_HYDRAZIDE_FAMILIES {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&linear_chalcogen_oxo_hydrazide_graph(carbon_count, family)?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_chalcogen_oxo_hydrazide_name(
                    carbon_count,
                    family,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_linear_chalcogen_oxo_hydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for family in CHALCOGEN_OXO_HYDRAZIDE_FAMILIES {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if name == linear_chalcogen_oxo_hydrazide_name(carbon_count, family) {
                return linear_chalcogen_oxo_hydrazide_graph(carbon_count, family).map(Some);
            }
        }
    }
    Ok(None)
}

fn chalcogen_hydrazide_infix(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        16 => Some("thio"),
        34 => Some("seleno"),
        52 => Some("telluro"),
        _ => None,
    }
}

fn linear_chalcogen_hydrazide_name(carbon_count: usize, atomic_number: u8) -> String {
    format!(
        "{}ane{}hydrazide",
        ALKANE_ROOTS[carbon_count],
        chalcogen_hydrazide_infix(atomic_number).expect("reviewed chalcogen")
    )
}

fn linear_chalcogen_hydrazide_graph(
    carbon_count: usize,
    atomic_number: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let symbol = match atomic_number {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("P-66.3.4 unsupported replacement chalcogen")),
    };
    crate::smiles::parse_smiles(&format!("{}(={symbol})NN", "C".repeat(carbon_count)))
        .map_err(invalid)
}

fn generated_linear_chalcogen_hydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&linear_chalcogen_hydrazide_graph(
                    carbon_count,
                    atomic_number,
                )?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_chalcogen_hydrazide_name(
                    carbon_count,
                    atomic_number,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_linear_chalcogen_hydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if name == linear_chalcogen_hydrazide_name(carbon_count, atomic_number) {
                return linear_chalcogen_hydrazide_graph(carbon_count, atomic_number).map(Some);
            }
        }
    }
    Ok(None)
}

fn sulfonochalcogenohydrazide_infix(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        16 => Some("thio"),
        34 => Some("seleno"),
        52 => Some("telluro"),
        _ => None,
    }
}

fn linear_sulfonochalcogenohydrazide_name(carbon_count: usize, atomic_number: u8) -> String {
    format!(
        "{}anesulfono{}hydrazide",
        ALKANE_ROOTS[carbon_count],
        sulfonochalcogenohydrazide_infix(atomic_number).expect("reviewed replacement chalcogen")
    )
}

fn linear_sulfonochalcogenohydrazide_graph(
    carbon_count: usize,
    atomic_number: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let replacement = match atomic_number {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => {
            return Err(invalid(
                "P-66.3.4 unsupported sulfonyl replacement chalcogen",
            ));
        }
    };
    crate::smiles::parse_smiles(&format!(
        "{}S(=O)(={replacement})NN",
        "C".repeat(carbon_count)
    ))
    .map_err(invalid)
}

fn generated_linear_sulfonochalcogenohydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&linear_sulfonochalcogenohydrazide_graph(
                    carbon_count,
                    atomic_number,
                )?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_sulfonochalcogenohydrazide_name(
                    carbon_count,
                    atomic_number,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_linear_sulfonochalcogenohydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if name == linear_sulfonochalcogenohydrazide_name(carbon_count, atomic_number) {
                return linear_sulfonochalcogenohydrazide_graph(carbon_count, atomic_number)
                    .map(Some);
            }
        }
    }
    Ok(None)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum HydrazideNLocant {
    N,
    NPrime,
}

impl HydrazideNLocant {
    fn text(self) -> &'static str {
        match self {
            Self::N => "N",
            Self::NPrime => "N′",
        }
    }
}

fn render_n_organyl_hydrazide_name(
    parent_carbons: usize,
    substituents: &[(HydrazideNLocant, String)],
) -> Result<String, NamingFailure> {
    let mut groups = std::collections::BTreeMap::<String, Vec<HydrazideNLocant>>::new();
    for (locant, prefix) in substituents {
        groups.entry(prefix.clone()).or_default().push(*locant);
    }
    let mut rendered = Vec::new();
    for (prefix, mut locants) in groups {
        locants.sort();
        let complex = prefix.contains('-') || prefix.contains('(');
        let cited_prefix = match (locants.len(), complex) {
            (1, false) => prefix,
            (1, true) => format!("({prefix})"),
            (2, false) => format!("di{prefix}"),
            (2, true) => format!("bis({prefix})"),
            (3, false) => format!("tri{prefix}"),
            (3, true) => format!("tris({prefix})"),
            _ => {
                return Err(unsupported(
                    "P-66.3.3.1 hydrazide N substitution above three sites",
                ));
            }
        };
        rendered.push(format!(
            "{}-{cited_prefix}",
            locants
                .into_iter()
                .map(HydrazideNLocant::text)
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    Ok(format!(
        "{}{}",
        rendered.join("-"),
        preferred_linear_hydrazide_name(parent_carbons)
    ))
}

fn generated_n_organyl_hydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for adjacent_n in 0..indexed.atoms.len() {
        if indexed.atoms[adjacent_n].atomic_number != 7 {
            continue;
        }
        for terminal_n in indexed.adjacency[adjacent_n].iter().copied() {
            if indexed.atoms[terminal_n].atomic_number != 7 {
                continue;
            }
            let Some(carbonyl) = indexed.adjacency[adjacent_n]
                .iter()
                .copied()
                .find(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 6
                        && indexed.adjacency[*neighbor].iter().any(|oxygen| {
                            indexed.atoms[*oxygen].atomic_number == 8
                                && indexed.bond_kind(*neighbor, *oxygen) == Some(BondKind::Double)
                        })
                })
            else {
                continue;
            };
            let adjacent_branches = indexed.adjacency[adjacent_n]
                .iter()
                .copied()
                .filter(|neighbor| *neighbor != carbonyl && *neighbor != terminal_n)
                .collect::<Vec<_>>();
            let terminal_branches = indexed.adjacency[terminal_n]
                .iter()
                .copied()
                .filter(|neighbor| *neighbor != adjacent_n)
                .collect::<Vec<_>>();
            if adjacent_branches.len() > 1
                || terminal_branches.len() > 2
                || adjacent_branches.is_empty() && terminal_branches.is_empty()
            {
                continue;
            }
            let mut substituents = Vec::new();
            let mut removed = HashSet::new();
            for (locant, center, branches) in [
                (HydrazideNLocant::N, adjacent_n, adjacent_branches),
                (HydrazideNLocant::NPrime, terminal_n, terminal_branches),
            ] {
                for branch in branches {
                    let (fragment, selected) =
                        super::p66_polyfunctional_amides::detached_n_substituent(
                            graph, &indexed, center, branch,
                        )?;
                    let prefix =
                        match super::p66_polyfunctional_amides::name_detached_prefix(&fragment) {
                            Ok(prefix) => prefix,
                            Err(_) => return Ok(None),
                        };
                    removed.extend(
                        selected
                            .into_iter()
                            .map(|index| graph.atoms[index].id.clone()),
                    );
                    substituents.push((locant, prefix));
                }
            }
            let adjacent_id = graph.atoms[adjacent_n].id.clone();
            let terminal_id = graph.atoms[terminal_n].id.clone();
            let mut core = graph.clone();
            core.atoms.retain(|atom| !removed.contains(&atom.id));
            core.bonds.retain(|bond| {
                !removed.contains(&bond.atoms[0]) && !removed.contains(&bond.atoms[1])
            });
            core.stereo.clear();
            core.components = vec![ComponentV1 {
                id: "p6633-n-substituted-core".into(),
                atoms: core.atoms.iter().map(|atom| atom.id.clone()).collect(),
                count: 1,
            }];
            for (id, count) in [
                (
                    adjacent_id,
                    substituents
                        .iter()
                        .filter(|(locant, _)| *locant == HydrazideNLocant::N)
                        .count(),
                ),
                (
                    terminal_id,
                    substituents
                        .iter()
                        .filter(|(locant, _)| *locant == HydrazideNLocant::NPrime)
                        .count(),
                ),
            ] {
                let atom = core
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == id)
                    .ok_or_else(|| {
                        invalid("P-66.3.3.1 hydrazide nitrogen was removed with its substituent")
                    })?;
                atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_add(count as u8);
            }
            core.validate().map_err(invalid)?;
            for parent_carbons in 1..ALKANE_ROOTS.len() {
                if core
                    .is_isomorphic_to(&linear_hydrazide_graph(parent_carbons)?)
                    .map_err(invalid)?
                {
                    return render_n_organyl_hydrazide_name(parent_carbons, &substituents)
                        .map(Some);
                }
            }
        }
    }
    Ok(None)
}

fn split_n_substituent_groups(value: &str) -> Vec<&str> {
    let mut starts = vec![0usize];
    for (index, _) in value.match_indices("-N") {
        starts.push(index + 1);
    }
    starts.sort_unstable();
    starts.dedup();
    starts
        .iter()
        .enumerate()
        .map(|(ordinal, start)| {
            let end = starts
                .get(ordinal + 1)
                .map(|next| next - 1)
                .unwrap_or(value.len());
            &value[*start..end]
        })
        .collect()
}

fn attach_prefix_to_hydrazide_n(
    graph: &mut ChemicalGraphV1,
    mut prefix: ChemicalGraphV1,
    locant: HydrazideNLocant,
    ordinal: usize,
) -> Result<(), NamingFailure> {
    let topology = prefix.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(invalid(
            "P-66.3.3.1 N substituent requires one single free valence",
        ));
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let adjacent_n = (0..indexed.atoms.len())
        .find(|nitrogen| {
            indexed.atoms[*nitrogen].atomic_number == 7
                && indexed.adjacency[*nitrogen].iter().any(|carbon| {
                    indexed.atoms[*carbon].atomic_number == 6
                        && indexed.adjacency[*carbon].iter().any(|oxygen| {
                            indexed.atoms[*oxygen].atomic_number == 8
                                && indexed.bond_kind(*carbon, *oxygen) == Some(BondKind::Double)
                        })
                })
        })
        .ok_or_else(|| invalid("P-66.3.3.1 carbonyl-adjacent nitrogen is absent"))?;
    let terminal_n = indexed.adjacency[adjacent_n]
        .iter()
        .copied()
        .find(|neighbor| indexed.atoms[*neighbor].atomic_number == 7)
        .ok_or_else(|| invalid("P-66.3.3.1 terminal nitrogen is absent"))?;
    let target = match locant {
        HydrazideNLocant::N => adjacent_n,
        HydrazideNLocant::NPrime => terminal_n,
    };
    graph.atoms[target].implicit_hydrogens = graph.atoms[target]
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-66.3.3.1 selected nitrogen has no replaceable hydrogen"))?;
    let target_id = graph.atoms[target].id.clone();
    let proximal = topology.sites[0].atom.clone();
    prefix
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    prefix
        .atoms
        .iter_mut()
        .find(|atom| atom.id == proximal)
        .ok_or_else(|| invalid("P-66.3.3.1 prefix attachment atom is absent"))?
        .radical = RadicalState::None;
    let tag = format!("p6633-n{ordinal}");
    let ids = prefix
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("{tag}-{}", atom.id)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for atom in &mut prefix.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut prefix.bonds {
        bond.id = format!("{tag}-{}", bond.id);
        bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
    }
    let proximal = ids[&proximal].clone();
    graph.components[0]
        .atoms
        .extend(prefix.atoms.iter().map(|atom| atom.id.clone()));
    graph.atoms.extend(prefix.atoms);
    graph.bonds.extend(prefix.bonds);
    graph.bonds.push(BondV1 {
        id: format!("{tag}-attachment"),
        atoms: [target_id, proximal],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)
}

fn parse_generated_n_organyl_hydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        let parent = preferred_linear_hydrazide_name(parent_carbons);
        let Some(prefix_part) = name.strip_suffix(&parent) else {
            continue;
        };
        if prefix_part.is_empty() || !prefix_part.starts_with('N') {
            continue;
        }
        let mut attachments = Vec::new();
        let mut valid = true;
        for group in split_n_substituent_groups(prefix_part) {
            let Some((locants, rendered_prefix)) = group.split_once('-') else {
                valid = false;
                break;
            };
            let locants = locants
                .split(',')
                .map(|locant| match locant {
                    "N" => Some(HydrazideNLocant::N),
                    "N′" => Some(HydrazideNLocant::NPrime),
                    _ => None,
                })
                .collect::<Option<Vec<_>>>();
            let Some(locants) = locants else {
                valid = false;
                break;
            };
            let prefix_name = match locants.len() {
                1 => rendered_prefix
                    .strip_prefix('(')
                    .and_then(|value| value.strip_suffix(')'))
                    .unwrap_or(rendered_prefix),
                2 => rendered_prefix
                    .strip_prefix("bis(")
                    .and_then(|value| value.strip_suffix(')'))
                    .or_else(|| rendered_prefix.strip_prefix("di"))
                    .unwrap_or(""),
                3 => rendered_prefix
                    .strip_prefix("tris(")
                    .and_then(|value| value.strip_suffix(')'))
                    .or_else(|| rendered_prefix.strip_prefix("tri"))
                    .unwrap_or(""),
                _ => "",
            };
            if prefix_name.is_empty() {
                valid = false;
                break;
            }
            let prefix = match super::p66_polyfunctional_amides::parse_detached_prefix(prefix_name)
            {
                Ok(prefix) => prefix,
                Err(_) => {
                    valid = false;
                    break;
                }
            };
            for locant in locants {
                attachments.push((locant, prefix.clone()));
            }
        }
        if !valid || attachments.is_empty() {
            continue;
        }
        let mut graph = linear_hydrazide_graph(parent_carbons)?;
        for (ordinal, (locant, prefix)) in attachments.into_iter().enumerate() {
            attach_prefix_to_hydrazide_n(&mut graph, prefix, locant, ordinal + 1)?;
        }
        return Ok(Some(graph));
    }
    Ok(None)
}

fn semioxamazone_name(prefix: &str, kind: NameKind) -> String {
    // P-66.3.6: the acetamide construction is the PIN; derivation from
    // oxamic hydrazide is an allowed general name for the same structure.
    match kind {
        NameKind::Preferred => format!("2-({prefix}hydrazinyl)-2-oxoacetamide"),
        NameKind::Systematic => format!("N′-{prefix}oxamic hydrazide"),
        NameKind::Retained => unreachable!("P-66.3.6 defines no retained-name route"),
    }
}

fn generated_semioxamazone_prefix(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut matches = Vec::<(usize, usize, HashSet<usize>)>::new();
    for imine_n in 0..indexed.atoms.len() {
        let atom = &indexed.atoms[imine_n];
        if atom.atomic_number != 7
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || atom.implicit_hydrogens != 0
            || indexed.adjacency[imine_n].len() != 2
        {
            continue;
        }
        let Some(imine_c) = indexed.adjacency[imine_n].iter().copied().find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 6
                && indexed.bond_kind(imine_n, *neighbor) == Some(BondKind::Double)
        }) else {
            continue;
        };
        let Some(hydrazinyl_n) = indexed.adjacency[imine_n].iter().copied().find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 7
                && indexed.bond_kind(imine_n, *neighbor) == Some(BondKind::Single)
        }) else {
            continue;
        };
        if indexed.atoms[hydrazinyl_n].formal_charge != 0
            || indexed.atoms[hydrazinyl_n].radical != RadicalState::None
            || indexed.atoms[hydrazinyl_n].implicit_hydrogens != 1
            || indexed.adjacency[hydrazinyl_n].len() != 2
        {
            continue;
        }
        let Some(first_carbonyl) = indexed.adjacency[hydrazinyl_n]
            .iter()
            .copied()
            .find(|neighbor| *neighbor != imine_n)
        else {
            continue;
        };
        if indexed.atoms[first_carbonyl].atomic_number != 6
            || indexed.bond_kind(hydrazinyl_n, first_carbonyl) != Some(BondKind::Single)
            || indexed.adjacency[first_carbonyl].len() != 3
        {
            continue;
        }
        let Some(first_oxygen) =
            indexed.adjacency[first_carbonyl]
                .iter()
                .copied()
                .find(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 8
                        && indexed.adjacency[*neighbor].len() == 1
                        && indexed.bond_kind(first_carbonyl, *neighbor) == Some(BondKind::Double)
                })
        else {
            continue;
        };
        let Some(second_carbonyl) =
            indexed.adjacency[first_carbonyl]
                .iter()
                .copied()
                .find(|neighbor| {
                    *neighbor != hydrazinyl_n
                        && *neighbor != first_oxygen
                        && indexed.atoms[*neighbor].atomic_number == 6
                        && indexed.bond_kind(first_carbonyl, *neighbor) == Some(BondKind::Single)
                })
        else {
            continue;
        };
        if indexed.adjacency[second_carbonyl].len() != 3 {
            continue;
        }
        let Some(second_oxygen) =
            indexed.adjacency[second_carbonyl]
                .iter()
                .copied()
                .find(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 8
                        && indexed.adjacency[*neighbor].len() == 1
                        && indexed.bond_kind(second_carbonyl, *neighbor) == Some(BondKind::Double)
                })
        else {
            continue;
        };
        let Some(amide_n) = indexed.adjacency[second_carbonyl]
            .iter()
            .copied()
            .find(|neighbor| {
                *neighbor != first_carbonyl
                    && *neighbor != second_oxygen
                    && indexed.atoms[*neighbor].atomic_number == 7
                    && indexed.atoms[*neighbor].formal_charge == 0
                    && indexed.atoms[*neighbor].radical == RadicalState::None
                    && indexed.atoms[*neighbor].implicit_hydrogens == 2
                    && indexed.adjacency[*neighbor].len() == 1
                    && indexed.bond_kind(second_carbonyl, *neighbor) == Some(BondKind::Single)
            })
        else {
            continue;
        };

        let core = HashSet::from([
            imine_n,
            hydrazinyl_n,
            first_carbonyl,
            first_oxygen,
            second_carbonyl,
            second_oxygen,
            amide_n,
        ]);
        let mut selected = HashSet::from([imine_c]);
        let mut pending = vec![imine_c];
        let mut crossed_core = false;
        while let Some(current) = pending.pop() {
            for neighbor in indexed.adjacency[current].iter().copied() {
                if current == imine_c && neighbor == imine_n {
                    continue;
                }
                if core.contains(&neighbor) {
                    crossed_core = true;
                    continue;
                }
                if selected.insert(neighbor) {
                    pending.push(neighbor);
                }
            }
        }
        if crossed_core || selected.len() + core.len() != indexed.atoms.len() {
            continue;
        }
        matches.push((imine_n, imine_c, selected));
    }
    if matches.len() != 1 {
        return Ok(None);
    }
    let (_, imine_c, selected) = matches.pop().expect("one semioxamazone match");
    let selected_ids = selected
        .iter()
        .map(|index| graph.atoms[*index].id.clone())
        .collect::<HashSet<_>>();
    let mut fragment = ChemicalGraphV1 {
        schema: graph.schema.clone(),
        atoms: graph
            .atoms
            .iter()
            .filter(|atom| selected_ids.contains(&atom.id))
            .cloned()
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|bond| {
                selected_ids.contains(&bond.atoms[0]) && selected_ids.contains(&bond.atoms[1])
            })
            .cloned()
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "p6636-ylidene-fragment".into(),
            atoms: selected_ids.iter().cloned().collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    let attachment = graph.atoms[imine_c].id.clone();
    fragment
        .atoms
        .iter_mut()
        .find(|atom| atom.id == attachment)
        .ok_or_else(|| invalid("P-66.3.6 imine carbon is absent from its detached prefix"))?
        .radical = RadicalState::Triplet;
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: attachment,
                order: FreeValenceOrderV1::Double,
            }],
        })
        .map_err(invalid)?;
    fragment.validate().map_err(invalid)?;
    match super::p66_polyfunctional_amides::name_detached_prefix(&fragment) {
        Ok(prefix) => Ok(Some(prefix)),
        Err(_) => Ok(None),
    }
}

fn attach_semioxamazone_prefix(
    mut prefix: ChemicalGraphV1,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let topology = prefix.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Double {
        return Err(invalid(
            "P-66.3.6 semioxamazone residue requires one double free valence",
        ));
    }
    if !prefix.stereo.is_empty() {
        return Err(unsupported(
            "P-66.3.6 stereodescribed semioxamazone residue",
        ));
    }
    let proximal = topology.sites[0].atom.clone();
    prefix
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    prefix
        .atoms
        .iter_mut()
        .find(|atom| atom.id == proximal)
        .ok_or_else(|| invalid("P-66.3.6 parsed ylidene attachment atom is absent"))?
        .radical = RadicalState::None;

    let mut graph = crate::smiles::parse_smiles("NNC(=O)C(=O)N").map_err(invalid)?;
    let core = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let imine_n = (0..core.atoms.len())
        .find(|index| {
            core.atoms[*index].atomic_number == 7
                && core.adjacency[*index].len() == 1
                && core.atoms[core.adjacency[*index][0]].atomic_number == 7
        })
        .ok_or_else(|| invalid("P-66.3.6 semioxamazone imine nitrogen is absent"))?;
    graph.atoms[imine_n].implicit_hydrogens = 0;
    let imine_n_id = graph.atoms[imine_n].id.clone();

    let ids = prefix
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("p6636-prefix-{}", atom.id)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for atom in &mut prefix.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut prefix.bonds {
        bond.id = format!("p6636-prefix-{}", bond.id);
        bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
    }
    let proximal = ids[&proximal].clone();
    graph.components[0]
        .atoms
        .extend(prefix.atoms.iter().map(|atom| atom.id.clone()));
    graph.atoms.extend(prefix.atoms);
    graph.bonds.extend(prefix.bonds);
    graph.bonds.push(BondV1 {
        id: "p6636-imine-bond".into(),
        atoms: [proximal, imine_n_id],
        kind: BondKind::Double,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn parse_generated_semioxamazone_name(
    name: &str,
    kind: NameKind,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let prefix = match kind {
        NameKind::Preferred => name
            .strip_prefix("2-(")
            .and_then(|value| value.strip_suffix("hydrazinyl)-2-oxoacetamide")),
        NameKind::Systematic => name
            .strip_prefix("N′-")
            .and_then(|value| value.strip_suffix("oxamic hydrazide")),
        NameKind::Retained => None,
    };
    let Some(prefix) = prefix.filter(|value| !value.is_empty()) else {
        return Ok(None);
    };
    // P-66.3.6/P-29: only a real parsed double-valence prefix may occupy
    // the R= position; arbitrary text before `hydrazinyl` is not accepted.
    let Ok(prefix) = super::p66_polyfunctional_amides::parse_detached_prefix(prefix) else {
        return Ok(None);
    };
    attach_semioxamazone_prefix(prefix).map(Some)
}

fn generated_semioxamazone_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p66.3.semioxamazone-parent".into(),
                source_section: "P-66.3.6".into(),
                summary: match kind {
                    NameKind::Preferred => "selected the source-prescribed acetamide construction for the semioxamazone PIN",
                    NameKind::Systematic => "formed the allowed general name as an oxamic hydrazide derivative",
                    NameKind::Retained => unreachable!("P-66.3.6 defines no retained-name route"),
                }
                .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p66.3.semioxamazone-ylidene-prefix".into(),
                source_section: "P-66.3.6/P-29".into(),
                summary: "detached the imine-side residue with one typed double free valence and named it through the executable P-29 prefix grammar".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn polycarbonic_parent_name(count: usize) -> Result<String, NamingFailure> {
    let multiplier = MULTIPLIERS
        .get(count)
        .copied()
        .filter(|value| !value.is_empty())
        .ok_or_else(|| unsupported("P-66.3.5.2 polycarbonic chain length above 20"))?;
    Ok(format!("{multiplier}carbonic dihydrazide"))
}

// P-66.3.5.2/P-65.2.3: restore both terminal hydrazide groups to acid
// hydroxyls, delegate parent direction and mixed functional-replacement
// locants to the real polycarbonic-acid engine, and then form the functional
// class name. This join covers mixed bridge/oxo replacements for the
// di-, tri-, and tetracarbonic parents understood by P-65.2.3.
fn polycarbonic_hydrazide_via_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let Some(acid) = hydrazide_to_polycarbonic_acid(graph)? else {
        return Ok(None);
    };
    let Ok(named) = super::p65_polycarbonic::name_p65_2_3_polycarbonic_acid(&acid) else {
        return Ok(None);
    };
    let Some(stem) = named.name.strip_suffix(" acid") else {
        return Ok(None);
    };
    Ok(Some(format!("{stem} dihydrazide")))
}

fn hydrazide_to_polycarbonic_acid(
    graph: &ChemicalGraphV1,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut ends = Vec::<(String, String)>::new();
    for (inner, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 7 || atom.formal_charge != 0 || indexed.adjacency[inner].len() != 2
        {
            continue;
        }
        let carbonyl = indexed.adjacency[inner].iter().copied().find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 6
                && indexed.bond_kind(inner, *neighbor) == Some(BondKind::Single)
                && indexed.adjacency[*neighbor].iter().any(|oxygen| {
                    indexed.atoms[*oxygen].atomic_number == 8
                        && indexed.bond_kind(*neighbor, *oxygen) == Some(BondKind::Double)
                })
        });
        let terminal = indexed.adjacency[inner].iter().copied().find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 7
                && indexed.atoms[*neighbor].implicit_hydrogens == 2
                && indexed.adjacency[*neighbor].len() == 1
                && indexed.bond_kind(inner, *neighbor) == Some(BondKind::Single)
        });
        if carbonyl.is_some()
            && let Some(terminal) = terminal
        {
            ends.push((
                indexed.atoms[inner].id.clone(),
                indexed.atoms[terminal].id.clone(),
            ));
        }
    }
    if ends.len() != 2 {
        return Ok(None);
    }
    let mut acid = graph.clone();
    for (inner, terminal) in &ends {
        let atom = acid
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *inner)
            .ok_or_else(|| invalid("polycarbonic hydrazide inner nitrogen disappeared"))?;
        atom.atomic_number = 8;
        atom.implicit_hydrogens = 1;
        acid.bonds
            .retain(|bond| !bond.atoms.iter().any(|atom| atom == terminal));
        acid.atoms.retain(|atom| atom.id != *terminal);
        acid.components[0].atoms.retain(|atom| atom != terminal);
    }
    acid.validate().map_err(invalid)?;
    Ok(Some(acid))
}

fn polycarbonic_acid_to_dihydrazide(
    mut acid: ChemicalGraphV1,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(&acid).map_err(invalid)?;
    let hydroxyls = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number == 8
                && atom.implicit_hydrogens == 1
                && indexed.adjacency[index].len() == 1
                && indexed.bond_kind(index, indexed.adjacency[index][0]) == Some(BondKind::Single))
            .then(|| atom.id.clone())
        })
        .collect::<Vec<_>>();
    if hydroxyls.len() != 2 {
        return Err(unsupported(
            "P-65.2.3 acid does not expose two terminal hydroxy sites for dihydrazide formation",
        ));
    }
    for (serial, inner_id) in hydroxyls.iter().enumerate() {
        let inner = acid
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *inner_id)
            .ok_or_else(|| invalid("polycarbonic acid hydroxy atom disappeared"))?;
        inner.atomic_number = 7;
        inner.implicit_hydrogens = 1;
        let outer_id = format!("p6635-terminal-n-{}", serial + 1);
        acid.atoms.push(AtomV1 {
            id: outer_id.clone(),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
        acid.bonds.push(BondV1 {
            id: format!("p6635-terminal-bond-{}", serial + 1),
            atoms: [inner_id.clone(), outer_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        acid.components[0].atoms.push(outer_id);
    }
    acid.validate().map_err(invalid)?;
    Ok(acid)
}

fn parse_polycarbonic_dihydrazide_via_acid(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(stem) = name.strip_suffix(" dihydrazide") else {
        return Ok(None);
    };
    let acid_name = format!("{stem} acid");
    let Ok(parsed) = super::p65_polycarbonic::parse_p65_2_3_polycarbonic_acid(&acid_name) else {
        return Ok(None);
    };
    polycarbonic_acid_to_dihydrazide(parsed.graph).map(Some)
}

fn polycarbonic_bridge_symbol(atomic_number: u8) -> Result<&'static str, NamingFailure> {
    match atomic_number {
        7 => Ok("N"),
        8 => Ok("O"),
        16 => Ok("S"),
        34 => Ok("[Se]"),
        52 => Ok("[Te]"),
        _ => Err(invalid("unsupported P-66.3.5.2 bridge element")),
    }
}

fn polycarbonic_replacement_prefix(atomic_number: u8) -> Result<&'static str, NamingFailure> {
    match atomic_number {
        7 => Ok("imido"),
        16 => Ok("thio"),
        34 => Ok("seleno"),
        52 => Ok("telluro"),
        _ => Err(invalid("unsupported P-66.3.5.2 replacement prefix")),
    }
}

fn polycarbonic_dihydrazide_name(
    count: usize,
    bridge_atomic_number: u8,
) -> Result<String, NamingFailure> {
    let parent = polycarbonic_parent_name(count)?;
    if bridge_atomic_number == 8 {
        return Ok(parent);
    }
    let locants = (1..count)
        .map(|index| (2 * index).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let replacement = polycarbonic_replacement_prefix(bridge_atomic_number)?;
    let prefix = if count == 2 {
        replacement.to_owned()
    } else {
        format!("{}{replacement}", MULTIPLIERS[count - 1])
    };
    Ok(format!("{locants}-{prefix}{parent}"))
}

fn polycarbonic_dihydrazide_graph(
    count: usize,
    bridge_atomic_number: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(2..=20).contains(&count) {
        return Err(invalid(
            "P-66.3.5.2 polycarbonic hydrazide generator supports 2-20 units",
        ));
    }
    let bridge = polycarbonic_bridge_symbol(bridge_atomic_number)?;
    let mut smiles = String::from("NNC(=O)");
    for _ in 1..count {
        smiles.push_str(bridge);
        smiles.push_str("C(=O)");
    }
    smiles.push_str("NN");
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_polycarbonic_dihydrazide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for count in 2..=20 {
        for bridge_atomic_number in [8, 7, 16, 34, 52] {
            if graph
                .is_isomorphic_to(&polycarbonic_dihydrazide_graph(
                    count,
                    bridge_atomic_number,
                )?)
                .map_err(invalid)?
            {
                return polycarbonic_dihydrazide_name(count, bridge_atomic_number).map(Some);
            }
        }
    }
    Ok(None)
}

fn parse_generated_polycarbonic_dihydrazide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for count in 2..=20 {
        for bridge_atomic_number in [8, 7, 16, 34, 52] {
            if name == polycarbonic_dihydrazide_name(count, bridge_atomic_number)? {
                return polycarbonic_dihydrazide_graph(count, bridge_atomic_number).map(Some);
            }
        }
    }
    Ok(None)
}

fn generated_hydrazide_result(
    name: &str,
    section: &str,
    method: &str,
    summary: &str,
) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.3.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

// P-66.3.2.1: these are substituent groups, so their attachment is encoded
// as one open single valence on the carbonyl carbon or chalcogen center.
fn prefix_graph(source: &PrefixSource) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles(source.smiles).map_err(invalid)?;
    let attachment = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == source.attachment_atomic_number)
        .ok_or_else(|| invalid(format!("{} has no attachment atom", source.name)))?;
    attachment.implicit_hydrogens = attachment.implicit_hydrogens.saturating_sub(1);
    let atom = attachment.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.3.{}", source.method),
            source_section: source.section.into(),
            summary: match source.method {
                "hydrazide-suffix" => {
                    "used hydrazide, not the obsolete oxyhydrazide suffix or an acylhydrazine name"
                }
                "carbohydrazide-suffix"
                | "heteroatom-carbohydrazide-suffix"
                | "multiplicative-carbohydrazide-suffix" => {
                    "used carbohydrazide for a ring/heteroatom attachment or multiplicative suffix context"
                }
                "retained-hydrazide-pin" => {
                    "selected one of the five substitutable retained hydrazide PIN parents"
                }
                "retained-general-hydrazide" => {
                    "recognized a retained hydrazide name admitted only in general nomenclature"
                }
                "functional-replacement-hydrazide" => {
                    "formed the imidic analogue systematically by functional replacement"
                }
                "systematic-dicarbohydrazide-pin" => {
                    "selected the systematic dicarbohydrazide over the retained general name"
                }
                "carbohydrate-acid-hydrazide" | "amino-acid-hydrazide" => {
                    "applied the P-66.3 hydrazide suffix through the cited specialized acid-parent rules"
                }
                _ => "applied the source-selected P-66.3 systematic or retained hydrazide route",
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn prefix_result(source: &PrefixSource) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.3.2.{}", source.method),
            source_section: source.section.into(),
            summary: "represented the hydrazide-derived substituent as a named open-valence prefix"
                .into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.3 hydrazides".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p663_0_1_source_names_reconstruct_reviewed_graphs() {
        for source in SYSTEMATIC_AND_RETAINED_NAMES {
            let parsed = parse_p66_3(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
        }
        for source in HYDRAZIDE_PREFIXES {
            let parsed = parse_p66_3(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                parsed
                    .graph
                    .free_valence_topology()
                    .expect("prefix topology")
                    .sites
                    .len(),
                1
            );
        }
    }
}
