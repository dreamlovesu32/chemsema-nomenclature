use super::fundamentals::{basic_numerical_term, parse_basic_numerical_term};
use super::hantzsch_widman::{name_hantzsch_widman_graph, parse_hantzsch_widman_name};
use super::alkane::ALKANE_ROOTS;
use super::p65_acyl_classes::{linear_monoacyl_name, parse_linear_monoacyl_name};
use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};
use std::collections::HashSet;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P684ParseResult {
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P684Scope {
    P63OneOrTwoContiguous,
    HomogeneousChain,
    HeterogeneousChain,
    NonstandardBondingNumber,
    OutsideGroup16,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P684Suffix {
    Hydroxy,
    Hydroperoxy,
}

#[derive(Clone, Copy)]
struct PrefixSpec {
    name: &'static str,
    atomic_number: u8,
    length: u8,
    section: &'static str,
    kind: NameKind,
}

struct P6841GeneratedPrefix {
    preferred_name: String,
    general_name: String,
    graph: ChemicalGraphV1,
}

#[derive(Clone, Copy)]
enum P68413Terminal {
    Hydrogen,
    Alkyl(usize),
    Acyl(usize),
}

#[derive(Clone, Copy)]
enum P68411Terminal {
    Hydrogen,
    Alkyl(usize),
    Phenyl,
}

struct P68413GeneratedSpec {
    preferred_name: String,
    general_name: Option<String>,
    graph: ChemicalGraphV1,
}

const PREFIXES: &[PrefixSpec] = &[
    // P-68.4.1.2, PDF p. 768: preserve the complete homogeneous
    // chalcogen chain and expose one single free valence at each end.
    preferred_prefix("trioxidanediyl", 8, 3),
    general_prefix("trioxy", 8, 3),
    preferred_prefix("trisulfanediyl", 16, 3),
    general_prefix("trithio", 16, 3),
    preferred_prefix("tetraselanediyl", 34, 4),
    general_prefix("tetraseleno", 34, 4),
];

const SPECS: &[Spec] = &[
    // P-68.4.1.1, PDF pp. 767-768: three or more identical contiguous
    // chalcogens are parent hydrides; one/two-atom P-63 chains remain outside.
    general("dimethyl trioxide", "COOOC", "P-68.4.1.1"),
    general("dimethyl trisulfide", "CSSSC", "P-68.4.1.1"),
    general(
        "methyl phenyl triselenide",
        "C[Se][Se][Se]c1ccccc1",
        "P-68.4.1.1",
    ),
    general(
        "diphenyl triselenide",
        "c1ccccc1[Se][Se][Se]c1ccccc1",
        "P-68.4.1.1",
    ),
    pin(
        "tritellanedisulfonic acid",
        "OS(=O)(=O)[Te][Te][Te]S(=O)(=O)O",
        "P-68.4.1.1",
    ),
    general(
        "tritelluropentathionic acid",
        "OS(=O)(=O)[Te][Te][Te]S(=O)(=O)O",
        "P-68.4.1.1",
    ),
    pin(
        "trisulfanedisulfonic acid",
        "OS(=O)(=O)SSSS(=O)(=O)O",
        "P-68.4.1.1",
    ),
    general("pentathionic acid", "OS(=O)(=O)SSSS(=O)(=O)O", "P-68.4.1.1"),
    pin(
        "methyltriselane-OS-thioperoxol",
        "C[Se][Se][Se]OS",
        "P-68.4.1.1",
    ),
    general(
        "O-(methyltriselanyl) thiohydroperoxide",
        "C[Se][Se][Se]OS",
        "P-68.4.1.1",
    ),
    pin(
        "tritellane(diselenoperoxol)",
        "[Se][Te][Te][Te][Se]",
        "P-68.4.1.1",
    ),
    general(
        "tritelluryl diselenohydroperoxide",
        "[Se][Te][Te][Te][Se]",
        "P-68.4.1.1",
    ),
    pin("phenyltrisulfanol", "OSSSc1ccccc1", "P-68.4.1.1"),
    pin(
        "methyltetratellanethiol",
        "C[Te][Te][Te][Te]S",
        "P-68.4.1.1",
    ),
    // P-68.4.1.2-.3, PDF pp. 768-769: multiplicative central groups
    // preserve the homogeneous chain; acyl termination uses pseudoketones.
    pin("1,1′-methylenebis(trisulfane)", "SSSCSSS", "P-68.4.1.2"),
    pin(
        "4,4′-triselanediyldibenzoic acid",
        "O=C(O)c1ccc([Se][Se][Se]c2ccc(C(=O)O)cc2)cc1",
        "P-68.4.1.2",
    ),
    general(
        "4,4′-triselenodibenzoic acid",
        "O=C(O)c1ccc([Se][Se][Se]c2ccc(C(=O)O)cc2)cc1",
        "P-68.4.1.2",
    ),
    // P-68.4.2.1, PDF p. 769: alternating heterogeneous chains of
    // [ab]n type are parent hydrides under P-21.2.3.1.
    pin("dithioxane", "SOS", "P-68.4.2.1"),
    pin("methyldithioxane", "CSOS", "P-68.4.2.1"),
    pin("dimethyldithioxane", "CSOSC", "P-68.4.2.1"),
    pin("methyl(phenyl)dithioxane", "CSOSc1ccccc1", "P-68.4.2.1"),
    pin("dithioxanol", "SOSO", "P-68.4.2.1"),
    general("(sulfanyloxy)sulfanol", "SOSO", "P-68.4.2.1"),
    pin("dithioxanediol", "OSOSO", "P-68.4.2.1"),
    // P-68.4.2.2-.3, PDF pp. 769-770: do not break a run of two or
    // three identical atoms; choose OH over OOH when suffixes compete.
    pin("sulfanol", "SO", "P-68.4.2.2"),
    pin("methyldioxidanethiol", "COOS", "P-68.4.2.2"),
    pin("methyltrioxidanethiol", "COOOS", "P-68.4.2.2"),
    pin("methyloxidane-SO-thioperoxol", "COSO", "P-68.4.2.2"),
    pin("methyldisulfanol", "CSSO", "P-68.4.2.2"),
    pin("methyltrisulfaneselenol", "CSSS[Se]", "P-68.4.2.2"),
    pin("methyldioxidanedithioperoxol", "COOSS", "P-68.4.2.2"),
    pin("methoxysulfanediselenoperoxol", "COS[Se][Se]", "P-68.4.2.2"),
    pin("methyldisulfaneperoxol", "CSSOO", "P-68.4.2.2"),
    pin("[(methylsulfanyl)oxy]sulfanol", "CSOSO", "P-68.4.2.2"),
    pin(
        "4,4′-diselenoxanediyldiphenol",
        "Oc1ccc([Se]O[Se]c2ccc(O)cc2)cc1",
        "P-68.4.2.2",
    ),
    pin("tellanediselenol", "[Se][Te][Se]", "P-68.4.2.3"),
    pin("(hydroperoxy)sulfanol", "OOSO", "P-68.4.2.3"),
    pin("disulfaneperoxol", "SSOO", "P-68.4.2.3"),
    // P-68.4.2.4, PDF pp. 770-771: organic-ended heterogeneous chains
    // use the preferred organic parent unless pseudoketone rules intervene.
    pin("[(methoxysulfanyl)oxy]methane", "COSOC", "P-68.4.2.4"),
    general("(methyl-OSO-thiotrioxy)methane", "COSOC", "P-68.4.2.4"),
    general("dimethoxysulfane", "COSOC", "P-68.4.2.4"),
    pin("[(methylperoxy)sulfanyl]methane", "COOSC", "P-68.4.2.4"),
    general("(methyl-OOS-thiotrioxy)methane", "COOSC", "P-68.4.2.4"),
    // P-68.4.2.4, PDF p. 770: the group attached through oxygen is
    // CH3-S-S-, hence `methyldisulfanyl`; `methylsulfanyl` would lose one
    // sulfur and collide with the different P-63 thioperoxide example.
    pin("[(methyldisulfanyl)oxy]ethane", "CSSOCC", "P-68.4.2.4"),
    general("[methyl(dithioperoxy)oxy]ethane", "CSSOCC", "P-68.4.2.4"),
    general("(methyl-SSO-dithiotrioxy)ethane", "CSSOCC", "P-68.4.2.4"),
    pin(
        "1,1′-[sulfanediylbis(oxy)]dibenzene",
        "c1ccccc1OSOc1ccccc1",
        "P-68.4.2.4",
    ),
    general(
        "OSO-thiotrioxydibenzene",
        "c1ccccc1OSOc1ccccc1",
        "P-68.4.2.4",
    ),
    pin(
        "[(methoxysulfanyl)selanyl]benzene",
        "COS[Se]c1ccccc1",
        "P-68.4.2.4",
    ),
    general(
        "methyl-OSSe-selenothiotrioxybenzene",
        "COS[Se]c1ccccc1",
        "P-68.4.2.4",
    ),
    pin(
        "1-{[(methylsulfanyl)oxy]selanyl}propan-1-one",
        "CSO[Se]C(=O)CC",
        "P-68.4.2.4",
    ),
    pin(
        "1-[(acetylsulfanyl)peroxy]propan-1-one",
        "CCC(=O)OOSC(=O)C",
        "P-68.4.2.4",
    ),
    pin(
        "1,1′-[disulfanediylbis(oxy)]di(propan-1-one)",
        "CCC(=O)OSSOC(=O)CC",
        "P-68.4.2.4",
    ),
    general(
        "1,1′-[dithioperoxybis(oxy)]di(propan-1-one)",
        "CCC(=O)OSSOC(=O)CC",
        "P-68.4.2.4",
    ),
    pin(
        "3,6-dioxa-5-thia-4-selenanonan-7-one",
        "CCO[Se]SOC(=O)CC",
        "P-68.4.2.4",
    ),
    pin(
        "1-{[(methylsulfanyl)oxy]selanyl}propane-1-selone",
        "CCC(=[Se])[Se]OSC",
        "P-68.4.2.4",
    ),
    pin(
        "1-[(methylsulfanyl)peroxy]propan-1-one",
        "CCC(=O)OOSC",
        "P-68.4.2.4",
    ),
    // P-68.4.3.1-.8, PDF pp. 771-773: nonstandard bonding numbers use
    // λ parent hydrides; class-name derivatives are general-only.
    pin(
        "dimethyl(methylidene)-λ4-sulfane",
        "C=[S](C)C",
        "P-68.4.3.1",
    ),
    pin("tetramethoxy-λ4-sulfane", "[S](OC)(OC)(OC)OC", "P-68.4.3.1"),
    general(
        "[(trimethoxy-λ4-sulfanyl)oxy]methane",
        "[S](OC)(OC)(OC)OC",
        "P-68.4.3.1",
    ),
    pin("λ4-thiane", "[SH2]1CCCCC1", "P-68.4.3.1"),
    pin("1H-1λ4,3λ4-dithiepine", "[SH2]1C=CC=[SH]C=C1", "P-68.4.3.1"),
    pin(
        "1,2-dimethyl-1λ4,2λ4-disulfane-1,2-dione",
        "C[S](=O)[S](=O)C",
        "P-68.4.3.2",
    ),
    general("dimethyl disulfoxide", "C[S](=O)[S](=O)C", "P-68.4.3.2"),
    pin(
        "1-ethyl-2-methyl-1λ6,2λ6-disulfane-1,1,2,2-tetrone",
        "CC[S](=O)(=O)[S](=O)(=O)C",
        "P-68.4.3.2",
    ),
    general(
        "ethyl methyl disulfone",
        "CC[S](=O)(=O)[S](=O)(=O)C",
        "P-68.4.3.2",
    ),
    pin(
        "1-phenyl-2-(quinolin-7-yl)-1λ6,2λ6-diselane-1,1,2,2-tetrone",
        "O=[Se](=O)(c1ccccc1)[Se](=O)(=O)c1ccc2ncccc2c1",
        "P-68.4.3.2",
    ),
    general(
        "phenyl quinolin-7-yl diselenone",
        "O=[Se](=O)(c1ccccc1)[Se](=O)(=O)c1ccc2ncccc2c1",
        "P-68.4.3.2",
    ),
    pin(
        "diethyl-1λ6,2λ4-diselane-1,1,2-trione",
        "CC[Se](=O)(=O)[Se](=O)CC",
        "P-68.4.3.2",
    ),
    general(
        "[(ethaneseleninyl)selenonyl]ethane",
        "CC[Se](=O)(=O)[Se](=O)CC",
        "P-68.4.3.2",
    ),
    general(
        "[(ethylseleninyl)selenonyl]ethane",
        "CC[Se](=O)(=O)[Se](=O)CC",
        "P-68.4.3.2",
    ),
    pin(
        "S,S-diethyl-N-phenyl-λ4-sulfanimine",
        "CC[S](CC)=Nc1ccccc1",
        "P-68.4.3.3",
    ),
    general(
        "S,S-diethyl-N-phenylsulfimide",
        "CC[S](CC)=Nc1ccccc1",
        "P-68.4.3.3",
    ),
    pin(
        "N-(diphenyl-λ4-sulfanylidene)benzenesulfonamide",
        "O=S(=O)(N=[S](c1ccccc1)c1ccccc1)c1ccccc1",
        "P-68.4.3.3",
    ),
    general(
        "S,S-diphenyl-N-(benzenesulfonyl)sulfimide",
        "O=S(=O)(N=[S](c1ccccc1)c1ccccc1)c1ccccc1",
        "P-68.4.3.3",
    ),
    pin(
        "N-[dimethyl(oxo)-λ6-sulfanylidene]benzenesulfonamide",
        "O=S(=O)(N=[S](=O)(C)C)c1ccccc1",
        "P-68.4.3.4",
    ),
    general(
        "(benzenesulfonylimino)dimethyl-λ6-sulfanone",
        "O=S(=O)(N=[S](=O)(C)C)c1ccccc1",
        "P-68.4.3.4",
    ),
    general(
        "S,S-dimethyl-N-phenylsulfoximide",
        "C[S](C)(=O)=Nc1ccccc1",
        "P-68.4.3.6",
    ),
    pin(
        "ethyl(methyl)-λ4-sulfanediimine",
        "CN=[S]=NCC",
        "P-68.4.3.7",
    ),
    general("ethylmethylsulfur diimide", "CN=[S]=NCC", "P-68.4.3.7"),
    pin(
        "dimethyl(phenyl)-λ6-sulfanetriimine",
        "CN=[S](=Nc1ccccc1)=NC",
        "P-68.4.3.8",
    ),
    general(
        "dimethyl(phenyl)sulfur triimide",
        "CN=[S](=Nc1ccccc1)=NC",
        "P-68.4.3.8",
    ),
];

const REJECTED: &[&str] = &[
    "1-trioxidan-1-ylpropan-1-one",
    "1-hydroxytrioxypropan-1-one",
    "triselanediyldibenzene",
    "Se-methyldiselanyl propaneselenoate",
    "methylsulfane-OS-thioperoxol",
    "hydroxysulfane-OS-thioperoxol",
    "oxybis(sulfanol)",
    "oxidanethiol",
    "(methylsulfanyl)oxidane-SO-thioperoxol",
    "dioxidane-SO-peroxol",
    "oxidane(dithioperoxol)",
    "methyl(methylsulfanyl)dioxidane",
    "ethoxy(methyl)disulfane",
    "N-sulfinylaniline",
    "N-sulfonylmethanamine",
    "diphenyl sulfonediimine",
];

const P68413_SOURCE_NAMES: &[(&str, NameKind)] = &[
    ("1-trioxidanylpropan-1-one", NameKind::Preferred),
    ("1-hydrotrioxypropan-1-one", NameKind::Systematic),
    (
        "1,1′-trisulfanediyldi(propan-1-one)",
        NameKind::Preferred,
    ),
    ("1,1′-trithiodi(propan-1-one)", NameKind::Systematic),
    ("1-(methyltriselanyl)propan-1-one", NameKind::Preferred),
    ("1-(methyltriseleno)propan-1-one", NameKind::Systematic),
    (
        "1-(acetylpentasulfanyl)propan-1-one",
        NameKind::Preferred,
    ),
];

const P68411_SOURCE_NAMES: &[&str] = &[
    "trioxidane",
    "methyltrisulfane",
    "dimethyltrioxidane",
    "dimethyltrisulfane",
    "methyl(phenyl)triselane",
    "diphenyltriselane",
];

const P68434_SOURCE_NAMES: &[&str] = &[
    "(phenylimino)-λ4-sulfanone",
    "(methylimino)-λ6-sulfanedione",
];

const P68435_SOURCE_NAMES: &[&str] = &["diphenyl-λ6-sulfanediimine"];

const P68436_SOURCE_NAMES: &[&str] = &["dimethyl(phenylimino)-λ6-sulfanone"];

pub fn p68_4_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub fn p68_4_source_names(kind: NameKind) -> Vec<&'static str> {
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
        .chain(
            P68413_SOURCE_NAMES
                .iter()
                .filter(|(_, source_kind)| *source_kind == kind)
                .map(|(name, _)| *name),
        )
        .chain(
            P68411_SOURCE_NAMES
                .iter()
                .copied()
                .filter(|_| kind == NameKind::Preferred),
        )
        .chain(
            P68434_SOURCE_NAMES
                .iter()
                .copied()
                .filter(|_| kind == NameKind::Preferred),
        )
        .chain(
            P68435_SOURCE_NAMES
                .iter()
                .copied()
                .filter(|_| kind == NameKind::Preferred),
        )
        .chain(
            P68436_SOURCE_NAMES
                .iter()
                .copied()
                .filter(|_| kind == NameKind::Preferred),
        )
        .collect()
}

// P-68.4.0, PDF p. 767: a run of one or two chalcogens normally routes
// through P-63, whereas a run of at least three routes through P-68.4 and
// is split by whether all atoms in the run are identical.
pub fn p68_4_scope(graph: &ChemicalGraphV1) -> Result<P684Scope, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if p68_4_3_1_contains_nonstandard_s_se_or_te(graph) {
        return Ok(P684Scope::NonstandardBondingNumber);
    }
    for generated in p68_4_3_generated_candidates() {
        if graph == &generated.graph || graph.is_isomorphic_to(&generated.graph).map_err(invalid)? {
            return Ok(P684Scope::NonstandardBondingNumber);
        }
    }
    for spec in SPECS
        .iter()
        .filter(|spec| spec.section.starts_with("P-68.4.3"))
    {
        let target = spec_graph(spec)?;
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(P684Scope::NonstandardBondingNumber);
        }
    }

    let mut seen = std::collections::HashSet::new();
    let mut longest = Vec::new();
    for atom in graph
        .atoms
        .iter()
        .filter(|atom| is_chalcogen(atom.atomic_number))
    {
        if seen.contains(&atom.id) {
            continue;
        }
        let mut stack = vec![atom.id.clone()];
        let mut component = Vec::new();
        while let Some(id) = stack.pop() {
            if !seen.insert(id.clone()) {
                continue;
            }
            let z = graph
                .atoms
                .iter()
                .find(|candidate| candidate.id == id)
                .map(|candidate| candidate.atomic_number)
                .expect("validated graph bond atom exists");
            component.push(z);
            for bond in &graph.bonds {
                if bond.atoms[0] == id || bond.atoms[1] == id {
                    let other = if bond.atoms[0] == id {
                        &bond.atoms[1]
                    } else {
                        &bond.atoms[0]
                    };
                    if graph.atoms.iter().any(|candidate| {
                        candidate.id == *other && is_chalcogen(candidate.atomic_number)
                    }) {
                        stack.push(other.clone());
                    }
                }
            }
        }
        if component.len() > longest.len() {
            longest = component;
        }
    }
    Ok(match longest.len() {
        0 => P684Scope::OutsideGroup16,
        1 | 2 => P684Scope::P63OneOrTwoContiguous,
        _ if longest.iter().all(|z| *z == longest[0]) => P684Scope::HomogeneousChain,
        _ => P684Scope::HeterogeneousChain,
    })
}

// P-68.4.2.2, PDF p. 769: when both endings are available, -OH is
// senior to -OOH. Lower rank is the earlier suffix choice.
pub fn p68_4_suffix_seniority(suffix: P684Suffix) -> u8 {
    match suffix {
        P684Suffix::Hydroxy => 0,
        P684Suffix::Hydroperoxy => 1,
    }
}

pub fn name_p68_4_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub fn name_p68_4_systematic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let scope = p68_4_scope(graph)?;
    if let Some(generated) = p68_4_1_3_from_graph(graph)? {
        let name = if kind == NameKind::Preferred {
            Some(generated.preferred_name.as_str())
        } else {
            generated.general_name.as_deref()
        };
        if let Some(name) = name {
            return Ok(p68_4_1_3_generated_result(name, kind));
        }
    }
    if kind == NameKind::Preferred {
        if let Some(name) = homogeneous_parent_name(graph)? {
            return Ok(homogeneous_parent_result(&name, scope));
        }
        if let Some(generated) = p68_4_3_3_from_graph(graph)? {
            return Ok(p68_4_3_generated_result(&generated));
        }
        if let Some(generated) = p68_4_3_4_from_graph(graph)? {
            return Ok(p68_4_3_generated_result(&generated));
        }
        if let Some(generated) = p68_4_3_5_from_graph(graph)? {
            return Ok(p68_4_3_generated_result(&generated));
        }
        if let Some(generated) = p68_4_3_6_from_graph(graph)? {
            return Ok(p68_4_3_generated_result(&generated));
        }
        if let Some(generated) = p68_4_3_7_from_graph(graph)? {
            return Ok(p68_4_3_generated_result(&generated));
        }
        if let Some(generated) = p68_4_3_8_from_graph(graph)? {
            return Ok(p68_4_3_generated_result(&generated));
        }
        if let Some(generated) = p68_4_3_2_oxide_from_graph(graph)? {
            return Ok(p68_4_3_generated_result(&generated));
        }
        for generated in p68_4_3_generated_candidates() {
            if graph == &generated.graph
                || graph.is_isomorphic_to(&generated.graph).map_err(invalid)?
            {
                return Ok(p68_4_3_generated_result(&generated));
            }
        }
    }
    for spec in SPECS.iter().filter(|spec| spec.kind == kind) {
        let target = spec_graph(spec)?;
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(spec, scope));
        }
    }
    if let Some(prefix) = p68_4_1_2_prefix_from_graph(graph)? {
        let name = if kind == NameKind::Preferred {
            &prefix.preferred_name
        } else {
            &prefix.general_name
        };
        return Ok(p68_4_1_2_generated_prefix_result(name, kind));
    }
    for spec in PREFIXES.iter().filter(|spec| spec.kind == kind) {
        let target = prefix_graph(spec);
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(prefix_result(spec));
        }
    }
    if kind == NameKind::Preferred
        && p68_4_3_1_contains_nonstandard_s_se_or_te(graph)
        && let Ok(parent) = name_hantzsch_widman_graph(graph)
    {
        return Ok(p68_4_3_1_hantzsch_widman_result(&parent.name));
    }
    Err(unsupported("not a graph-backed P-68.4 chalcogen structure"))
}

pub fn parse_p68_4(name: &str) -> Result<P684ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-68.4 name is empty or has outer whitespace"));
    }
    if REJECTED.contains(&name) {
        return Err(invalid(format!("P-68.4 explicitly rejects `{name}`")));
    }
    let generated = p68_4_3_generated_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name);
    let generated_acyl = parse_p68_4_1_3_name(name);
    let generated_imide = parse_p68_4_3_3_name(name);
    let generated_oxo_imide = parse_p68_4_3_4_name(name);
    let generated_center_diimide = parse_p68_4_3_5_name(name);
    let generated_sulfoximide = parse_p68_4_3_6_name(name);
    let generated_diimide = parse_p68_4_3_7_name(name);
    let generated_triimide = parse_p68_4_3_8_name(name);
    let generated_oxide = parse_p68_4_3_2_oxide_name(name);
    let generated_cyclic = parse_hantzsch_widman_name(name)
        .ok()
        .filter(|parent| p68_4_3_1_contains_nonstandard_s_se_or_te(&parent.graph));
    let generated_prefix = parse_p68_4_1_2_prefix_name(name);
    let (graph, kind) = if let Some((generated, kind)) = generated_acyl {
        (generated.graph, kind)
    } else if let Some(generated) = generated_imide {
        (generated.graph, NameKind::Preferred)
    } else if let Some(generated) = generated_oxo_imide {
        (generated.graph, NameKind::Preferred)
    } else if let Some(generated) = generated_center_diimide {
        (generated.graph, NameKind::Preferred)
    } else if let Some(generated) = generated_sulfoximide {
        (generated.graph, NameKind::Preferred)
    } else if let Some(generated) = generated_diimide {
        (generated.graph, NameKind::Preferred)
    } else if let Some(generated) = generated_triimide {
        (generated.graph, NameKind::Preferred)
    } else if let Some(graph) = parse_homogeneous_parent_name(name) {
        (graph, NameKind::Preferred)
    } else if let Some(generated) = generated_oxide {
        (generated.graph, NameKind::Preferred)
    } else if let Some(generated) = generated {
        (generated.graph, NameKind::Preferred)
    } else if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        (spec_graph(spec)?, spec.kind)
    } else if let Some((prefix, kind)) = generated_prefix {
        (prefix.graph, kind)
    } else if let Some(spec) = PREFIXES.iter().find(|spec| spec.name == name) {
        (prefix_graph(spec), spec.kind)
    } else if let Some(parent) = generated_cyclic {
        (parent.graph, NameKind::Preferred)
    } else {
        return Err(unsupported("not a P-68.4 source name"));
    };
    let named = name_by_kind(&graph, kind)?;
    Ok(P684ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn p68_4_3_1_contains_nonstandard_s_se_or_te(graph: &ChemicalGraphV1) -> bool {
    graph.atoms.iter().any(|atom| {
        if !matches!(atom.atomic_number, 16 | 34 | 52) {
            return false;
        }
        let bond_order_sum = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .map(|bond| match bond.kind {
                BondKind::Single | BondKind::Aromatic | BondKind::Dative => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Quadruple => 4,
            })
            .sum::<u8>();
        atom.implicit_hydrogens + bond_order_sum > 2
    })
}

fn p68_4_3_1_hantzsch_widman_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-68.4.0".into(),
                source_section: "P-68.4.0".into(),
                summary: "routed the graph through the nonstandard-bonding-number Group 16 branch".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-68.4.3.1".into(),
                source_section: "P-68.4.3.1".into(),
                summary: "used lambda-convention parent-hydride nomenclature for the cyclic sulfane, selane, or tellane".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-22.2.2".into(),
                source_section: "P-22.2.2".into(),
                summary: "constructed the three- through ten-membered monocycle by Hantzsch-Widman nomenclature".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

struct P6843GeneratedSpec {
    name: String,
    graph: ChemicalGraphV1,
    section: &'static str,
}

fn p68_4_3_generated_candidates() -> Vec<P6843GeneratedSpec> {
    p68_4_3_1_nonstandard_parent_candidates()
}

fn p68_4_3_3_spec(
    atomic_number: u8,
    center_alkyl_length: usize,
    nitrogen_substituent: P68433NitrogenSubstituent,
) -> Option<P6843GeneratedSpec> {
    let (locant, stem) = match atomic_number {
        16 => ("S", "sulfan"),
        34 => ("Se", "selan"),
        52 => ("Te", "tellan"),
        _ => return None,
    };
    let center_alkyl = p68_4_1_3_alkyl_name(center_alkyl_length)?;
    let nitrogen_name = match nitrogen_substituent {
        P68433NitrogenSubstituent::Alkyl(length) => p68_4_1_3_alkyl_name(length)?,
        P68433NitrogenSubstituent::Phenyl => "phenyl".into(),
    };
    Some(P6843GeneratedSpec {
        name: format!(
            "{locant},{locant}-di{center_alkyl}-N-{nitrogen_name}-λ4-{stem}imine"
        ),
        graph: p68_4_3_3_substituted_imide_graph(
            atomic_number,
            center_alkyl_length,
            nitrogen_substituent,
        ),
        section: "P-68.4.3.3",
    })
}

fn parse_p68_4_3_3_name(name: &str) -> Option<P6843GeneratedSpec> {
    for (atomic_number, locant, stem) in [
        (16, "S", "sulfan"),
        (34, "Se", "selan"),
        (52, "Te", "tellan"),
    ] {
        let suffix = format!("-λ4-{stem}imine");
        let prefix = format!("{locant},{locant}-di");
        let Some(body) = name
            .strip_suffix(&suffix)
            .and_then(|value| value.strip_prefix(&prefix))
        else {
            continue;
        };
        let Some((center_group, nitrogen_group)) = body.split_once("-N-") else {
            continue;
        };
        let center_alkyl_length = p68_4_1_3_parse_alkyl_name(center_group)?;
        let nitrogen_substituent = if nitrogen_group == "phenyl" {
            P68433NitrogenSubstituent::Phenyl
        } else {
            P68433NitrogenSubstituent::Alkyl(
                p68_4_1_3_parse_alkyl_name(nitrogen_group)?,
            )
        };
        let candidate = p68_4_3_3_spec(
            atomic_number,
            center_alkyl_length,
            nitrogen_substituent,
        )?;
        if candidate.name == name {
            return Some(candidate);
        }
    }
    None
}

fn p68_4_3_3_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6843GeneratedSpec>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        let centers = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == atomic_number)
            .collect::<Vec<_>>();
        if centers.len() != 1 {
            continue;
        }
        let center = centers[0];
        let nitrogen_bonds = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == BondKind::Double
                    && (bond.atoms[0] == center.id || bond.atoms[1] == center.id)
            })
            .filter_map(|bond| {
                let other = if bond.atoms[0] == center.id {
                    bond.atoms[1].as_str()
                } else {
                    bond.atoms[0].as_str()
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == other && atom.atomic_number == 7)
            })
            .collect::<Vec<_>>();
        if nitrogen_bonds.len() != 1 {
            continue;
        }
        let nitrogen = nitrogen_bonds[0];
        let center_carbons = p68_4_3_3_attached_carbons(graph, &center.id, &nitrogen.id);
        if center_carbons.len() != 2 {
            continue;
        }
        let center_lengths = center_carbons
            .iter()
            .map(|carbon| p68_4_1_3_carbon_component_size(graph, carbon, &center.id))
            .collect::<Vec<_>>();
        if center_lengths[0] != center_lengths[1]
            || !(1..=20).contains(&center_lengths[0])
        {
            continue;
        }
        let nitrogen_carbons = p68_4_3_3_attached_carbons(graph, &nitrogen.id, &center.id);
        if nitrogen_carbons.len() != 1 {
            continue;
        }
        let Some(nitrogen_substituent) = p68_4_3_3_nitrogen_substituent(
            graph,
            nitrogen_carbons[0],
            &nitrogen.id,
        ) else {
            continue;
        };
        let Some(candidate) = p68_4_3_3_spec(
            atomic_number,
            center_lengths[0],
            nitrogen_substituent,
        ) else {
            continue;
        };
        if graph == &candidate.graph
            || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p68_4_3_3_attached_carbons<'a>(
    graph: &'a ChemicalGraphV1,
    center: &str,
    blocked: &str,
) -> Vec<&'a str> {
    graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let other = if bond.atoms[0] == center {
                bond.atoms[1].as_str()
            } else if bond.atoms[1] == center {
                bond.atoms[0].as_str()
            } else {
                return None;
            };
            if other == blocked || bond.kind != BondKind::Single {
                return None;
            }
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == other && atom.atomic_number == 6)
                .then_some(other)
        })
        .collect()
}

fn p68_4_3_3_nitrogen_substituent(
    graph: &ChemicalGraphV1,
    carbon: &str,
    nitrogen: &str,
) -> Option<P68433NitrogenSubstituent> {
    let ids = p68_4_1_1_carbon_component(graph, carbon, nitrogen);
    let edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            ids.contains(bond.atoms[0].as_str()) && ids.contains(bond.atoms[1].as_str())
        })
        .count();
    if ids.len() == 6 && edges == 6 {
        Some(P68433NitrogenSubstituent::Phenyl)
    } else if (1..=20).contains(&ids.len()) {
        Some(P68433NitrogenSubstituent::Alkyl(ids.len()))
    } else {
        None
    }
}

#[derive(Clone, Copy)]
enum P68433NitrogenSubstituent {
    Alkyl(usize),
    Phenyl,
}

#[derive(Clone, Copy)]
enum P68438Profile {
    Trialkyl(usize),
    DialkylPhenyl(usize),
}

fn p68_4_3_3_substituted_imide_graph(
    atomic_number: u8,
    center_alkyl_length: usize,
    nitrogen_substituent: P68433NitrogenSubstituent,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    p68_4_add_alkyl(&mut builder, &center, center_alkyl_length, "center-alkyl-1");
    p68_4_add_alkyl(&mut builder, &center, center_alkyl_length, "center-alkyl-2");
    let nitrogen = builder.add_atom(7, 0, 0, "imino-nitrogen");
    builder.connect(&center, &nitrogen, BondKind::Double);
    if let P68433NitrogenSubstituent::Alkyl(length) = nitrogen_substituent {
        p68_4_add_alkyl(&mut builder, &nitrogen, length, "nitrogen-alkyl");
        return builder.finish();
    }
    let phenyl = (0..6)
        .map(|index| builder.add_atom(6, u8::from(index != 0), 0, &format!("phenyl-{index}")))
        .collect::<Vec<_>>();
    builder.connect(&nitrogen, &phenyl[0], BondKind::Single);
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

fn p68_4_3_2_oxide_spec(
    atomic_number: u8,
    oxo_counts: &[usize],
    left_length: usize,
    right_length: usize,
) -> Option<P6843GeneratedSpec> {
    // P-68.4.3.2, PDF pp. 771-772: method (1) names both the uniform
    // R-[EO]n-R'/R-[EO2]n-R' classes and mixed sulfoxide-sulfones. Numbering
    // follows P-14.4: suffix locants are minimized before detachable-prefix
    // locants. The printed mixed Se example establishes the [2, 1] direction.
    if oxo_counts.len() < 2
        || oxo_counts.iter().any(|count| !matches!(count, 1 | 2))
        || !(1..=20).contains(&left_length)
        || !(1..=20).contains(&right_length)
    {
        return None;
    }
    let stem = match atomic_number {
        16 => "sulfane",
        34 => "selane",
        52 => "tellane",
        _ => return None,
    };
    let (oxo_counts, left_length, right_length) =
        p68_4_3_2_canonical_orientation(oxo_counts, left_length, right_length);
    let chain_length = oxo_counts.len();
    let substituents =
        p68_4_3_2_substituents(&oxo_counts, left_length, right_length)?;
    let lambda = oxo_counts
        .iter()
        .enumerate()
        .map(|(index, count)| format!("{}λ{}", index + 1, if *count == 1 { 4 } else { 6 }))
        .collect::<Vec<_>>()
        .join(",");
    let oxo_locants = p68_4_3_2_oxo_locants(&oxo_counts)
        .into_iter()
        .map(|locant| locant.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let total_oxo = oxo_counts.iter().sum::<usize>();
    let oxo_multiplier = basic_numerical_term(total_oxo).ok()?;
    let oxo_suffix = format!("{}one", oxo_multiplier.trim_end_matches('a'));
    let parent_multiplier = basic_numerical_term(chain_length).ok()?;
    Some(P6843GeneratedSpec {
        name: format!(
            "{substituents}-{lambda}-{parent_multiplier}{stem}-{oxo_locants}-{oxo_suffix}"
        ),
        graph: p68_4_3_2_oxide_graph(
            atomic_number,
            &oxo_counts,
            left_length,
            right_length,
        ),
        section: "P-68.4.3.2",
    })
}

fn p68_4_3_2_canonical_orientation(
    oxo_counts: &[usize],
    left_length: usize,
    right_length: usize,
) -> (Vec<usize>, usize, usize) {
    let forward_locants = p68_4_3_2_oxo_locants(oxo_counts);
    let reversed = oxo_counts.iter().rev().copied().collect::<Vec<_>>();
    let reverse_locants = p68_4_3_2_oxo_locants(&reversed);
    let reverse = reverse_locants < forward_locants
        || (reverse_locants == forward_locants
            && p68_4_1_3_alkyl_name(right_length) < p68_4_1_3_alkyl_name(left_length));
    if reverse {
        (reversed, right_length, left_length)
    } else {
        (oxo_counts.to_vec(), left_length, right_length)
    }
}

fn p68_4_3_2_oxo_locants(oxo_counts: &[usize]) -> Vec<usize> {
    oxo_counts
        .iter()
        .enumerate()
        .flat_map(|(index, count)| std::iter::repeat_n(index + 1, *count))
        .collect()
}

fn p68_4_3_2_substituents(
    oxo_counts: &[usize],
    left_length: usize,
    right_length: usize,
) -> Option<String> {
    let chain_length = oxo_counts.len();
    if chain_length < 2
        || !(1..=20).contains(&left_length)
        || !(1..=20).contains(&right_length)
    {
        return None;
    }
    let left_name = p68_4_1_3_alkyl_name(left_length)?;
    let right_name = p68_4_1_3_alkyl_name(right_length)?;
    if left_name == right_name && oxo_counts == [2, 1] {
        // Exact locant omission in the printed mixed Se example on p. 772.
        Some(format!("di{left_name}"))
    } else if left_name == right_name {
        Some(format!("1,{chain_length}-di{left_name}"))
    } else {
        Some(format!("1-{left_name}-{chain_length}-{right_name}"))
    }
}

fn parse_p68_4_3_2_oxide_name(name: &str) -> Option<P6843GeneratedSpec> {
    for (atomic_number, stem) in [(16, "sulfane"), (34, "selane"), (52, "tellane")] {
        let Some(stem_index) = name.find(stem) else {
            continue;
        };
        let before_stem = &name[..stem_index];
        let after_stem = &name[stem_index + stem.len()..];
        let Some((front, parent_multiplier)) = before_stem.rsplit_once('-') else {
            continue;
        };
        let Ok(chain_length) = parse_basic_numerical_term(parent_multiplier) else {
            continue;
        };
        if chain_length < 2 {
            continue;
        }
        let Some((substituents, lambda)) = front.rsplit_once('-') else {
            continue;
        };
        let Some(oxo_counts) = p68_4_3_2_parse_lambda_profile(lambda, chain_length) else {
            continue;
        };
        let Some(after_stem) = after_stem.strip_prefix('-') else {
            continue;
        };
        let Some((oxo_locants, oxo_suffix)) = after_stem.split_once('-') else {
            continue;
        };
        let expected_oxo_locants = p68_4_3_2_oxo_locants(&oxo_counts)
            .into_iter()
            .map(|locant| locant.to_string())
            .collect::<Vec<_>>()
            .join(",");
        if oxo_locants != expected_oxo_locants {
            continue;
        }
        let total_oxo = oxo_counts.iter().sum::<usize>();
        let oxo_multiplier = basic_numerical_term(total_oxo).ok()?;
        if oxo_suffix != format!("{}one", oxo_multiplier.trim_end_matches('a')) {
            continue;
        }
        let Some((left_length, right_length)) =
            p68_4_3_2_parse_substituents(substituents, &oxo_counts)
        else {
            continue;
        };
        let candidate = p68_4_3_2_oxide_spec(
            atomic_number,
            &oxo_counts,
            left_length,
            right_length,
        )?;
        if candidate.name == name {
            return Some(candidate);
        }
    }
    None
}

fn p68_4_3_2_parse_substituents(
    substituents: &str,
    oxo_counts: &[usize],
) -> Option<(usize, usize)> {
    let chain_length = oxo_counts.len();
    if oxo_counts == [2, 1]
        && let Some(group) = substituents.strip_prefix("di")
        && let Some(carbons) = p68_4_1_3_parse_alkyl_name(group)
    {
        return Some((carbons, carbons));
    }
    let identical_prefix = format!("1,{chain_length}-di");
    if let Some(group) = substituents.strip_prefix(&identical_prefix)
        && let Some(carbons) = p68_4_1_3_parse_alkyl_name(group)
    {
        return Some((carbons, carbons));
    }
    let middle = format!("-{chain_length}-");
    let pair = substituents.strip_prefix("1-")?;
    let (left, right) = pair.split_once(&middle)?;
    Some((
        p68_4_1_3_parse_alkyl_name(left)?,
        p68_4_1_3_parse_alkyl_name(right)?,
    ))
}

fn p68_4_3_2_parse_lambda_profile(lambda: &str, chain_length: usize) -> Option<Vec<usize>> {
    let entries = lambda.split(',').collect::<Vec<_>>();
    if entries.len() != chain_length {
        return None;
    }
    entries
        .iter()
        .enumerate()
        .map(|(index, entry)| {
            if *entry == format!("{}λ4", index + 1) {
                Some(1)
            } else if *entry == format!("{}λ6", index + 1) {
                Some(2)
            } else {
                None
            }
        })
        .collect()
}

fn p68_4_3_2_oxide_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6843GeneratedSpec>, NamingFailure> {
    let mut center_atomic_numbers = graph
        .atoms
        .iter()
        .filter_map(|atom| matches!(atom.atomic_number, 16 | 34 | 52).then_some(atom.atomic_number))
        .collect::<Vec<_>>();
    center_atomic_numbers.sort_unstable();
    center_atomic_numbers.dedup();
    if center_atomic_numbers.len() != 1 {
        return Ok(None);
    }
    let atomic_number = center_atomic_numbers[0];
    let center_ids = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == atomic_number)
        .map(|atom| atom.id.as_str())
        .collect::<HashSet<_>>();
    if center_ids.len() < 2 {
        return Ok(None);
    }
    let center_neighbors = |id: &str| {
        graph
            .bonds
            .iter()
            .filter_map(|bond| {
                let other = if bond.atoms[0] == id {
                    bond.atoms[1].as_str()
                } else if bond.atoms[1] == id {
                    bond.atoms[0].as_str()
                } else {
                    return None;
                };
                (bond.kind == BondKind::Single && center_ids.contains(other)).then_some(other)
            })
            .collect::<Vec<_>>()
    };
    let ends = center_ids
        .iter()
        .copied()
        .filter(|id| center_neighbors(id).len() == 1)
        .collect::<Vec<_>>();
    if ends.len() != 2
        || center_ids.iter().any(|id| {
            let degree = center_neighbors(id).len();
            degree == 0 || degree > 2
        })
    {
        return Ok(None);
    }
    let mut ordered = Vec::with_capacity(center_ids.len());
    let mut previous: Option<&str> = None;
    let mut current = ends[0];
    loop {
        ordered.push(current);
        let next = center_neighbors(current)
            .into_iter()
            .find(|neighbor| Some(*neighbor) != previous);
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    if ordered.len() != center_ids.len() {
        return Ok(None);
    }
    let oxo_counts = ordered
        .iter()
        .map(|center| {
            graph
                .bonds
                .iter()
                .filter(|bond| {
                    bond.kind == BondKind::Double
                        && (bond.atoms[0] == **center || bond.atoms[1] == **center)
                        && graph.atoms.iter().any(|atom| {
                            atom.atomic_number == 8
                                && (atom.id == bond.atoms[0] || atom.id == bond.atoms[1])
                        })
                })
                .count()
        })
        .collect::<Vec<_>>();
    if oxo_counts.iter().any(|count| !matches!(count, 1 | 2)) {
        return Ok(None);
    }
    let Some(left_length) = p68_4_3_2_terminal_alkyl_size(graph, ordered[0], &center_ids) else {
        return Ok(None);
    };
    let Some(right_length) = p68_4_3_2_terminal_alkyl_size(
        graph,
        *ordered.last().expect("chain has at least two centers"),
        &center_ids,
    ) else {
        return Ok(None);
    };
    let Some(candidate) = p68_4_3_2_oxide_spec(
        atomic_number,
        &oxo_counts,
        left_length,
        right_length,
    ) else {
        return Ok(None);
    };
    if graph == &candidate.graph
        || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
    {
        return Ok(Some(candidate));
    }
    Ok(None)
}

fn p68_4_3_2_terminal_alkyl_size(
    graph: &ChemicalGraphV1,
    center: &str,
    center_ids: &HashSet<&str>,
) -> Option<usize> {
    let carbon = graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let other = if bond.atoms[0] == center {
                bond.atoms[1].as_str()
            } else if bond.atoms[1] == center {
                bond.atoms[0].as_str()
            } else {
                return None;
            };
            if bond.kind != BondKind::Single || center_ids.contains(other) {
                return None;
            }
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == other && atom.atomic_number == 6)
                .then_some(other)
        })
        .collect::<Vec<_>>();
    if carbon.len() != 1 {
        return None;
    }
    let size = p68_4_1_3_carbon_component_size(graph, carbon[0], center);
    (1..=20).contains(&size).then_some(size)
}

fn p68_4_3_2_oxide_graph(
    atomic_number: u8,
    oxo_counts: &[usize],
    left_length: usize,
    right_length: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let centers = (0..oxo_counts.len())
        .map(|index| builder.add_atom(atomic_number, 0, 0, &format!("center-{index}")))
        .collect::<Vec<_>>();
    for pair in centers.windows(2) {
        builder.connect(&pair[0], &pair[1], BondKind::Single);
    }
    for (center_index, (center, oxo_count)) in centers.iter().zip(oxo_counts.iter()).enumerate() {
        for oxo_index in 0..*oxo_count {
            let oxygen = builder.add_atom(8, 0, 0, &format!("oxo-{center_index}-{oxo_index}"));
            builder.connect(center, &oxygen, BondKind::Double);
        }
    }
    p68_4_add_alkyl(&mut builder, &centers[0], left_length, "left");
    p68_4_add_alkyl(
        &mut builder,
        centers.last().expect("chain has at least two centers"),
        right_length,
        "right",
    );
    builder.finish()
}

fn p68_4_add_alkyl(builder: &mut GraphBuilder, center: &str, length: usize, stem: &str) {
    let mut previous = center.to_string();
    for index in 0..length {
        let carbon = builder.add_atom(
            6,
            if index + 1 == length { 3 } else { 2 },
            0,
            &format!("{stem}-{index}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
}

fn p68_4_add_phenyl(builder: &mut GraphBuilder, center: &str, stem: &str) {
    let phenyl = (0..6)
        .map(|index| builder.add_atom(6, u8::from(index != 0), 0, &format!("{stem}-{index}")))
        .collect::<Vec<_>>();
    builder.connect(center, &phenyl[0], BondKind::Single);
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

fn p68_4_3_1_nonstandard_parent_candidates() -> Vec<P6843GeneratedSpec> {
    // P-68.4.3.1, PDF p. 771 names nonstandard-bonding-number sulfanes,
    // selanes, and tellanes from their lambda parent hydrides. The displayed
    // sulfur examples define constructions that apply to all three elements.
    let mut candidates = Vec::new();
    for (atomic_number, stem) in [(16, "sulfane"), (34, "selane"), (52, "tellane")] {
        candidates.push(P6843GeneratedSpec {
            name: format!("dimethyl(methylidene)-λ4-{stem}"),
            graph: p68_4_3_1_methylidene_graph(atomic_number),
            section: "P-68.4.3.1",
        });
        candidates.push(P6843GeneratedSpec {
            name: format!("tetramethoxy-λ4-{stem}"),
            graph: p68_4_3_1_tetramethoxy_graph(atomic_number),
            section: "P-68.4.3.1",
        });
    }
    candidates
}

fn p68_4_3_1_methylidene_graph(atomic_number: u8) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    let methylidene = builder.add_atom(6, 2, 0, "methylidene");
    builder.connect(&center, &methylidene, BondKind::Double);
    for index in 0..2 {
        let methyl = builder.add_atom(6, 3, 0, &format!("methyl-{index}"));
        builder.connect(&center, &methyl, BondKind::Single);
    }
    builder.finish()
}

fn p68_4_3_1_tetramethoxy_graph(atomic_number: u8) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    for index in 0..4 {
        let oxygen = builder.add_atom(8, 0, 0, &format!("oxygen-{index}"));
        let methyl = builder.add_atom(6, 3, 0, &format!("methyl-{index}"));
        builder.connect(&center, &oxygen, BondKind::Single);
        builder.connect(&oxygen, &methyl, BondKind::Single);
    }
    builder.finish()
}

fn p68_4_3_center_graph(
    atomic_number: u8,
    oxo_count: usize,
    center_alkyl_count: usize,
    center_alkyl_length: usize,
    imino_count: usize,
    imino_alkyl_length: Option<usize>,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    for index in 0..oxo_count {
        let oxygen = builder.add_atom(8, 0, 0, &format!("oxo-{index}"));
        builder.connect(&center, &oxygen, BondKind::Double);
    }
    for index in 0..center_alkyl_count {
        p68_4_add_alkyl(
            &mut builder,
            &center,
            center_alkyl_length,
            &format!("center-alkyl-{index}"),
        );
    }
    for index in 0..imino_count {
        let nitrogen = builder.add_atom(
            7,
            u8::from(imino_alkyl_length.is_none()),
            0,
            &format!("imino-{index}"),
        );
        builder.connect(&center, &nitrogen, BondKind::Double);
        if let Some(length) = imino_alkyl_length {
            p68_4_add_alkyl(
                &mut builder,
                &nitrogen,
                length,
                &format!("imino-alkyl-{index}"),
            );
        }
    }
    builder.finish()
}

fn p68_4_3_4_spec(
    atomic_number: u8,
    oxo_count: usize,
    substituent: P68433NitrogenSubstituent,
) -> Option<P6843GeneratedSpec> {
    let (stem, ketone_stem) = match atomic_number {
        16 => ("sulfane", "sulfan"),
        34 => ("selane", "selan"),
        52 => ("tellane", "tellan"),
        _ => return None,
    };
    let (group, graph) = match substituent {
        P68433NitrogenSubstituent::Alkyl(length) => {
            let group = p68_4_1_3_alkyl_name(length)?;
            (
                group,
                p68_4_3_center_graph(atomic_number, oxo_count, 0, 1, 1, Some(length)),
            )
        }
        P68433NitrogenSubstituent::Phenyl => (
            "phenyl".into(),
            p68_4_3_4_phenylimino_graph(atomic_number, oxo_count),
        ),
    };
    let parent = match oxo_count {
        1 => format!("λ4-{ketone_stem}one"),
        2 => format!("λ6-{stem}dione"),
        _ => return None,
    };
    Some(P6843GeneratedSpec {
        name: format!("({group}imino)-{parent}"),
        graph,
        section: "P-68.4.3.4",
    })
}

fn parse_p68_4_3_4_name(name: &str) -> Option<P6843GeneratedSpec> {
    for (atomic_number, oxo_count, suffix) in [
        (16, 1, "imino)-λ4-sulfanone"),
        (16, 2, "imino)-λ6-sulfanedione"),
        (34, 1, "imino)-λ4-selanone"),
        (34, 2, "imino)-λ6-selanedione"),
        (52, 1, "imino)-λ4-tellanone"),
        (52, 2, "imino)-λ6-tellanedione"),
    ] {
        let Some(group) = name.strip_prefix('(').and_then(|value| value.strip_suffix(suffix))
        else {
            continue;
        };
        let substituent = if group == "phenyl" {
            P68433NitrogenSubstituent::Phenyl
        } else {
            P68433NitrogenSubstituent::Alkyl(p68_4_1_3_parse_alkyl_name(group)?)
        };
        let candidate = p68_4_3_4_spec(atomic_number, oxo_count, substituent)?;
        if candidate.name == name {
            return Some(candidate);
        }
    }
    None
}

fn p68_4_3_4_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6843GeneratedSpec>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        let centers = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == atomic_number)
            .collect::<Vec<_>>();
        if centers.len() != 1 {
            continue;
        }
        let center = centers[0];
        let double_bonded = |neighbor_atomic_number| {
            graph
                .bonds
                .iter()
                .filter(|bond| {
                    bond.kind == BondKind::Double
                        && (bond.atoms[0] == center.id || bond.atoms[1] == center.id)
                })
                .filter_map(|bond| {
                    let other = if bond.atoms[0] == center.id {
                        bond.atoms[1].as_str()
                    } else {
                        bond.atoms[0].as_str()
                    };
                    graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == other && atom.atomic_number == neighbor_atomic_number)
                })
                .collect::<Vec<_>>()
        };
        let oxygens = double_bonded(8);
        let nitrogens = double_bonded(7);
        if !(1..=2).contains(&oxygens.len()) || nitrogens.len() != 1 {
            continue;
        }
        let nitrogen = nitrogens[0];
        let carbons = p68_4_3_3_attached_carbons(graph, &nitrogen.id, &center.id);
        if carbons.len() != 1 {
            continue;
        }
        let Some(substituent) =
            p68_4_3_3_nitrogen_substituent(graph, carbons[0], &nitrogen.id)
        else {
            continue;
        };
        let Some(candidate) = p68_4_3_4_spec(atomic_number, oxygens.len(), substituent) else {
            continue;
        };
        if graph == &candidate.graph
            || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p68_4_3_5_substituent_name(substituent: P68433NitrogenSubstituent) -> Option<String> {
    match substituent {
        P68433NitrogenSubstituent::Alkyl(length) => p68_4_1_3_alkyl_name(length),
        P68433NitrogenSubstituent::Phenyl => Some("phenyl".into()),
    }
}

fn p68_4_3_5_parse_substituent(name: &str) -> Option<P68433NitrogenSubstituent> {
    if name == "phenyl" {
        Some(P68433NitrogenSubstituent::Phenyl)
    } else {
        Some(P68433NitrogenSubstituent::Alkyl(
            p68_4_1_3_parse_alkyl_name(name)?,
        ))
    }
}

fn p68_4_3_5_spec(
    atomic_number: u8,
    first: P68433NitrogenSubstituent,
    second: P68433NitrogenSubstituent,
) -> Option<P6843GeneratedSpec> {
    let stem = match atomic_number {
        16 => "sulfane",
        34 => "selane",
        52 => "tellane",
        _ => return None,
    };
    let mut groups = [
        (p68_4_3_5_substituent_name(first)?, first),
        (p68_4_3_5_substituent_name(second)?, second),
    ];
    groups.sort_by(|left, right| left.0.cmp(&right.0));
    let substituents = if groups[0].0 == groups[1].0 {
        format!("di{}", groups[0].0)
    } else {
        format!("{}({})", groups[0].0, groups[1].0)
    };
    Some(P6843GeneratedSpec {
        name: format!("{substituents}-λ6-{stem}diimine"),
        graph: p68_4_3_5_disubstituted_diimine_graph(
            atomic_number,
            groups[0].1,
            groups[1].1,
        ),
        section: "P-68.4.3.5",
    })
}

fn parse_p68_4_3_5_name(name: &str) -> Option<P6843GeneratedSpec> {
    for (atomic_number, stem) in [(16, "sulfane"), (34, "selane"), (52, "tellane")] {
        let suffix = format!("-λ6-{stem}diimine");
        let Some(substituents) = name.strip_suffix(&suffix) else {
            continue;
        };
        let pair = if let Some(group) = substituents.strip_prefix("di") {
            let group = p68_4_3_5_parse_substituent(group)?;
            Some((group, group))
        } else if let Some((first, second)) = substituents.split_once('(') {
            Some((
                p68_4_3_5_parse_substituent(first)?,
                p68_4_3_5_parse_substituent(second.strip_suffix(')')?)?,
            ))
        } else {
            None
        };
        let Some((first, second)) = pair else {
            continue;
        };
        let candidate = p68_4_3_5_spec(atomic_number, first, second)?;
        if candidate.name == name {
            return Some(candidate);
        }
    }
    None
}

fn p68_4_3_5_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6843GeneratedSpec>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        let centers = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == atomic_number)
            .collect::<Vec<_>>();
        if centers.len() != 1 {
            continue;
        }
        let center = centers[0];
        let nitrogens = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == BondKind::Double
                    && (bond.atoms[0] == center.id || bond.atoms[1] == center.id)
            })
            .filter_map(|bond| {
                let other = if bond.atoms[0] == center.id {
                    bond.atoms[1].as_str()
                } else {
                    bond.atoms[0].as_str()
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == other && atom.atomic_number == 7)
            })
            .collect::<Vec<_>>();
        if nitrogens.len() != 2 {
            continue;
        }
        let carbons = p68_4_3_3_attached_carbons(graph, &center.id, "");
        if carbons.len() != 2 {
            continue;
        }
        let substituents = carbons
            .iter()
            .map(|carbon| p68_4_3_3_nitrogen_substituent(graph, carbon, &center.id))
            .collect::<Option<Vec<_>>>();
        let Some(substituents) = substituents else {
            continue;
        };
        let Some(candidate) = p68_4_3_5_spec(atomic_number, substituents[0], substituents[1]) else {
            continue;
        };
        if graph == &candidate.graph
            || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p68_4_3_5_disubstituted_diimine_graph(
    atomic_number: u8,
    first: P68433NitrogenSubstituent,
    second: P68433NitrogenSubstituent,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    for (index, substituent) in [first, second].into_iter().enumerate() {
        match substituent {
            P68433NitrogenSubstituent::Alkyl(length) => p68_4_add_alkyl(
                &mut builder,
                &center,
                length,
                &format!("center-alkyl-{index}"),
            ),
            P68433NitrogenSubstituent::Phenyl => {
                p68_4_add_phenyl(&mut builder, &center, &format!("center-phenyl-{index}"));
            }
        }
    }
    for index in 0..2 {
        let nitrogen = builder.add_atom(7, 1, 0, &format!("imino-{index}"));
        builder.connect(&center, &nitrogen, BondKind::Double);
    }
    builder.finish()
}

fn p68_4_3_6_spec(
    atomic_number: u8,
    center_alkyl_length: usize,
    nitrogen_substituent: P68433NitrogenSubstituent,
) -> Option<P6843GeneratedSpec> {
    let ketone_stem = match atomic_number {
        16 => "sulfan",
        34 => "selan",
        52 => "tellan",
        _ => return None,
    };
    let center_group = p68_4_1_3_alkyl_name(center_alkyl_length)?;
    let nitrogen_group = p68_4_3_5_substituent_name(nitrogen_substituent)?;
    let imino_prefix = format!("{nitrogen_group}imino");
    // P-14.5/P-14.5.1: detachable prefixes are cited alphanumerically and
    // the multiplicative `di` does not affect the comparison.
    let substituents = if center_group <= imino_prefix {
        format!("di{center_group}({imino_prefix})")
    } else {
        format!("({imino_prefix})di{center_group}")
    };
    let graph = match nitrogen_substituent {
        P68433NitrogenSubstituent::Alkyl(length) => p68_4_3_center_graph(
            atomic_number,
            1,
            2,
            center_alkyl_length,
            1,
            Some(length),
        ),
        P68433NitrogenSubstituent::Phenyl => {
            p68_4_3_6_alkyl_phenyl_graph(atomic_number, center_alkyl_length)
        }
    };
    Some(P6843GeneratedSpec {
        name: format!("{substituents}-λ6-{ketone_stem}one"),
        graph,
        section: "P-68.4.3.6",
    })
}

fn parse_p68_4_3_6_name(name: &str) -> Option<P6843GeneratedSpec> {
    for (atomic_number, ketone_stem) in [(16, "sulfan"), (34, "selan"), (52, "tellan")] {
        let suffix = format!("-λ6-{ketone_stem}one");
        let Some(body) = name.strip_suffix(&suffix) else {
            continue;
        };
        let groups = if let Some(body) = body.strip_prefix("di") {
            body.split_once('(').and_then(|(center, imino)| {
                Some((center, imino.strip_suffix(")")?.strip_suffix("imino")?))
            })
        } else if let Some(body) = body.strip_prefix('(') {
            body.split_once(")di").and_then(|(imino, center)| {
                Some((center, imino.strip_suffix("imino")?))
            })
        } else {
            None
        };
        let Some((center_group, nitrogen_group)) = groups else {
            continue;
        };
        let center_alkyl_length = p68_4_1_3_parse_alkyl_name(center_group)?;
        let nitrogen_substituent = p68_4_3_5_parse_substituent(nitrogen_group)?;
        let candidate =
            p68_4_3_6_spec(atomic_number, center_alkyl_length, nitrogen_substituent)?;
        if candidate.name == name {
            return Some(candidate);
        }
    }
    None
}

fn p68_4_3_6_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6843GeneratedSpec>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        let centers = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == atomic_number)
            .collect::<Vec<_>>();
        if centers.len() != 1 {
            continue;
        }
        let center = centers[0];
        let double_bonded = |neighbor_atomic_number| {
            graph
                .bonds
                .iter()
                .filter(|bond| {
                    bond.kind == BondKind::Double
                        && (bond.atoms[0] == center.id || bond.atoms[1] == center.id)
                })
                .filter_map(|bond| {
                    let other = if bond.atoms[0] == center.id {
                        bond.atoms[1].as_str()
                    } else {
                        bond.atoms[0].as_str()
                    };
                    graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == other && atom.atomic_number == neighbor_atomic_number)
                })
                .collect::<Vec<_>>()
        };
        let oxygens = double_bonded(8);
        let nitrogens = double_bonded(7);
        if oxygens.len() != 1 || nitrogens.len() != 1 {
            continue;
        }
        let center_carbons = p68_4_3_3_attached_carbons(graph, &center.id, "");
        if center_carbons.len() != 2 {
            continue;
        }
        let center_lengths = center_carbons
            .iter()
            .filter_map(|carbon| {
                match p68_4_3_3_nitrogen_substituent(graph, carbon, &center.id)? {
                    P68433NitrogenSubstituent::Alkyl(length) => Some(length),
                    P68433NitrogenSubstituent::Phenyl => None,
                }
            })
            .collect::<Vec<_>>();
        if center_lengths.len() != 2 || center_lengths[0] != center_lengths[1] {
            continue;
        }
        let nitrogen = nitrogens[0];
        let nitrogen_carbons =
            p68_4_3_3_attached_carbons(graph, &nitrogen.id, &center.id);
        if nitrogen_carbons.len() != 1 {
            continue;
        }
        let Some(nitrogen_substituent) = p68_4_3_3_nitrogen_substituent(
            graph,
            nitrogen_carbons[0],
            &nitrogen.id,
        ) else {
            continue;
        };
        let Some(candidate) =
            p68_4_3_6_spec(atomic_number, center_lengths[0], nitrogen_substituent)
        else {
            continue;
        };
        if graph == &candidate.graph
            || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p68_4_3_7_spec(
    atomic_number: u8,
    first_length: usize,
    second_length: usize,
) -> Option<P6843GeneratedSpec> {
    let stem = match atomic_number {
        16 => "sulfane",
        34 => "selane",
        52 => "tellane",
        _ => return None,
    };
    let mut groups = [
        (p68_4_1_3_alkyl_name(first_length)?, first_length),
        (p68_4_1_3_alkyl_name(second_length)?, second_length),
    ];
    groups.sort_by(|left, right| left.0.cmp(&right.0));
    let substituents = if groups[0].0 == groups[1].0 {
        format!("di{}", groups[0].0)
    } else {
        format!("{}({})", groups[0].0, groups[1].0)
    };
    Some(P6843GeneratedSpec {
        name: format!("{substituents}-λ4-{stem}diimine"),
        graph: p68_4_3_7_disubstituted_diimine_graph(
            atomic_number,
            groups[0].1,
            groups[1].1,
        ),
        section: "P-68.4.3.7",
    })
}

fn parse_p68_4_3_7_name(name: &str) -> Option<P6843GeneratedSpec> {
    for (atomic_number, stem) in [(16, "sulfane"), (34, "selane"), (52, "tellane")] {
        let suffix = format!("-λ4-{stem}diimine");
        let Some(substituents) = name.strip_suffix(&suffix) else {
            continue;
        };
        let lengths = if let Some(group) = substituents.strip_prefix("di") {
            let length = p68_4_1_3_parse_alkyl_name(group)?;
            Some((length, length))
        } else if let Some((first, second)) = substituents.split_once('(') {
            let second = second.strip_suffix(')')?;
            Some((
                p68_4_1_3_parse_alkyl_name(first)?,
                p68_4_1_3_parse_alkyl_name(second)?,
            ))
        } else {
            None
        };
        let Some((first, second)) = lengths else {
            continue;
        };
        let candidate = p68_4_3_7_spec(atomic_number, first, second)?;
        if candidate.name == name {
            return Some(candidate);
        }
    }
    None
}

fn p68_4_3_7_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6843GeneratedSpec>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        let centers = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == atomic_number)
            .collect::<Vec<_>>();
        if centers.len() != 1 {
            continue;
        }
        let center = centers[0];
        let nitrogens = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == BondKind::Double
                    && (bond.atoms[0] == center.id || bond.atoms[1] == center.id)
            })
            .filter_map(|bond| {
                let other = if bond.atoms[0] == center.id {
                    bond.atoms[1].as_str()
                } else {
                    bond.atoms[0].as_str()
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == other && atom.atomic_number == 7)
            })
            .collect::<Vec<_>>();
        if nitrogens.len() != 2 {
            continue;
        }
        let lengths = nitrogens
            .iter()
            .map(|nitrogen| {
                let carbons = p68_4_3_3_attached_carbons(graph, &nitrogen.id, &center.id);
                if carbons.len() != 1 {
                    return None;
                }
                let length = p68_4_1_3_carbon_component_size(
                    graph,
                    carbons[0],
                    &nitrogen.id,
                );
                (1..=20).contains(&length).then_some(length)
            })
            .collect::<Option<Vec<_>>>();
        let Some(lengths) = lengths else {
            continue;
        };
        let Some(candidate) = p68_4_3_7_spec(atomic_number, lengths[0], lengths[1]) else {
            continue;
        };
        if graph == &candidate.graph
            || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p68_4_3_7_disubstituted_diimine_graph(
    atomic_number: u8,
    first_alkyl_length: usize,
    second_alkyl_length: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    for (index, alkyl_length) in [first_alkyl_length, second_alkyl_length]
        .into_iter()
        .enumerate()
    {
        let nitrogen = builder.add_atom(7, 0, 0, &format!("imino-{index}"));
        builder.connect(&center, &nitrogen, BondKind::Double);
        p68_4_add_alkyl(
            &mut builder,
            &nitrogen,
            alkyl_length,
            &format!("imino-alkyl-{index}"),
        );
    }
    builder.finish()
}

fn p68_4_3_8_spec(
    atomic_number: u8,
    profile: P68438Profile,
) -> Option<P6843GeneratedSpec> {
    let stem = match atomic_number {
        16 => "sulfane",
        34 => "selane",
        52 => "tellane",
        _ => return None,
    };
    let (substituents, graph) = match profile {
        P68438Profile::Trialkyl(length) => {
            let alkyl = p68_4_1_3_alkyl_name(length)?;
            (
                format!("tri{alkyl}"),
                p68_4_3_center_graph(atomic_number, 0, 0, 1, 3, Some(length)),
            )
        }
        P68438Profile::DialkylPhenyl(length) => {
            let alkyl = p68_4_1_3_alkyl_name(length)?;
            (
                format!("di{alkyl}(phenyl)"),
                p68_4_3_8_alkyl_phenyl_triimine_graph(atomic_number, length),
            )
        }
    };
    Some(P6843GeneratedSpec {
        name: format!("{substituents}-λ6-{stem}triimine"),
        graph,
        section: "P-68.4.3.8",
    })
}

fn parse_p68_4_3_8_name(name: &str) -> Option<P6843GeneratedSpec> {
    for (atomic_number, stem) in [(16, "sulfane"), (34, "selane"), (52, "tellane")] {
        let suffix = format!("-λ6-{stem}triimine");
        let Some(substituents) = name.strip_suffix(&suffix) else {
            continue;
        };
        let profile = if let Some(group) = substituents
            .strip_prefix("di")
            .and_then(|value| value.strip_suffix("(phenyl)"))
        {
            P68438Profile::DialkylPhenyl(p68_4_1_3_parse_alkyl_name(group)?)
        } else if let Some(group) = substituents.strip_prefix("tri") {
            P68438Profile::Trialkyl(p68_4_1_3_parse_alkyl_name(group)?)
        } else {
            continue;
        };
        let candidate = p68_4_3_8_spec(atomic_number, profile)?;
        if candidate.name == name {
            return Some(candidate);
        }
    }
    None
}

fn p68_4_3_8_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6843GeneratedSpec>, NamingFailure> {
    for atomic_number in [16, 34, 52] {
        let centers = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == atomic_number)
            .collect::<Vec<_>>();
        if centers.len() != 1 {
            continue;
        }
        let center = centers[0];
        let nitrogens = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == BondKind::Double
                    && (bond.atoms[0] == center.id || bond.atoms[1] == center.id)
            })
            .filter_map(|bond| {
                let other = if bond.atoms[0] == center.id {
                    bond.atoms[1].as_str()
                } else {
                    bond.atoms[0].as_str()
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == other && atom.atomic_number == 7)
            })
            .collect::<Vec<_>>();
        if nitrogens.len() != 3 {
            continue;
        }
        let substituents = nitrogens
            .iter()
            .map(|nitrogen| {
                let carbons = p68_4_3_3_attached_carbons(graph, &nitrogen.id, &center.id);
                if carbons.len() != 1 {
                    return None;
                }
                p68_4_3_3_nitrogen_substituent(graph, carbons[0], &nitrogen.id)
            })
            .collect::<Option<Vec<_>>>();
        let Some(substituents) = substituents else {
            continue;
        };
        let alkyl_lengths = substituents
            .iter()
            .filter_map(|substituent| match substituent {
                P68433NitrogenSubstituent::Alkyl(length) => Some(*length),
                P68433NitrogenSubstituent::Phenyl => None,
            })
            .collect::<Vec<_>>();
        let phenyl_count = substituents
            .iter()
            .filter(|substituent| matches!(substituent, P68433NitrogenSubstituent::Phenyl))
            .count();
        let profile = if phenyl_count == 0
            && alkyl_lengths.len() == 3
            && alkyl_lengths.iter().all(|length| *length == alkyl_lengths[0])
        {
            Some(P68438Profile::Trialkyl(alkyl_lengths[0]))
        } else if phenyl_count == 1
            && alkyl_lengths.len() == 2
            && alkyl_lengths[0] == alkyl_lengths[1]
        {
            Some(P68438Profile::DialkylPhenyl(alkyl_lengths[0]))
        } else {
            None
        };
        let Some(profile) = profile else {
            continue;
        };
        let Some(candidate) = p68_4_3_8_spec(atomic_number, profile) else {
            continue;
        };
        if graph == &candidate.graph
            || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p68_4_3_8_alkyl_phenyl_triimine_graph(
    atomic_number: u8,
    alkyl_length: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    for index in 0..2 {
        let nitrogen = builder.add_atom(7, 0, 0, &format!("alkylimino-{index}"));
        builder.connect(&center, &nitrogen, BondKind::Double);
        p68_4_add_alkyl(
            &mut builder,
            &nitrogen,
            alkyl_length,
            &format!("imino-alkyl-{index}"),
        );
    }
    let nitrogen = builder.add_atom(7, 0, 0, "phenylimino");
    builder.connect(&center, &nitrogen, BondKind::Double);
    let phenyl = (0..6)
        .map(|index| builder.add_atom(6, u8::from(index != 0), 0, &format!("imino-phenyl-{index}")))
        .collect::<Vec<_>>();
    builder.connect(&nitrogen, &phenyl[0], BondKind::Single);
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

fn p68_4_3_4_phenylimino_graph(atomic_number: u8, oxo_count: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    for index in 0..oxo_count {
        let oxygen = builder.add_atom(8, 0, 0, &format!("oxo-{index}"));
        builder.connect(&center, &oxygen, BondKind::Double);
    }
    let nitrogen = builder.add_atom(7, 0, 0, "imino");
    builder.connect(&center, &nitrogen, BondKind::Double);
    p68_4_add_phenyl(&mut builder, &nitrogen, "imino-phenyl");
    builder.finish()
}

fn p68_4_3_6_alkyl_phenyl_graph(atomic_number: u8, center_alkyl_length: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(atomic_number, 0, 0, "center");
    for index in 0..2 {
        p68_4_add_alkyl(
            &mut builder,
            &center,
            center_alkyl_length,
            &format!("center-alkyl-{index}"),
        );
    }
    let oxygen = builder.add_atom(8, 0, 0, "oxo");
    builder.connect(&center, &oxygen, BondKind::Double);
    let nitrogen = builder.add_atom(7, 0, 0, "imino");
    builder.connect(&center, &nitrogen, BondKind::Double);
    p68_4_add_phenyl(&mut builder, &nitrogen, "imino-phenyl");
    builder.finish()
}

fn p68_4_3_generated_result(spec: &P6843GeneratedSpec) -> NamingResult {
    NamingResult {
        name: spec.name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-68.4.0".into(),
                source_section: "P-68.4.0".into(),
                summary: "routed the graph through the nonstandard-bonding-number Group 16 branch".into(),
            },
            RuleDecision {
                rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
                source_section: spec.section.into(),
                summary: if spec.section == "P-68.4.3.1" {
                    "formed the preferred substitutive name from the nonstandard-bonding-number S, Se, or Te lambda parent hydride"
                } else {
                    "formed the preferred substitutive name from the S, Se, or Te parent hydride and its actual oxo/imino bonding number"
                }
                .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

/// P-68.4.1.1, PDF pp. 767-768: a run of at least three identical
/// chalcogens is one parent hydride.  The rule is parameterized by element,
/// chain length and terminal substitution; it is not the list of printed
/// trioxidane/trisulfane/triselane examples.
fn homogeneous_parent_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    for atomic_number in [8, 16, 34, 52] {
        let Some(ordered) = p68_4_1_3_ordered_chain(graph, atomic_number) else {
            continue;
        };
        let chain_ids = ordered.iter().copied().collect::<HashSet<_>>();
        let Some(left) = p68_4_1_1_terminal(graph, ordered[0], &chain_ids) else {
            continue;
        };
        let Some(right) = p68_4_1_1_terminal(
            graph,
            *ordered.last().expect("chain has at least three centers"),
            &chain_ids,
        ) else {
            continue;
        };
        let Some((name, candidate)) = homogeneous_parent_spec(
            atomic_number,
            ordered.len(),
            left,
            right,
        ) else {
            continue;
        };
        if graph == &candidate || graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn parse_homogeneous_parent_name(name: &str) -> Option<ChemicalGraphV1> {
    for (atomic_number, stem) in [
        (8, "oxidane"),
        (16, "sulfane"),
        (34, "selane"),
        (52, "tellane"),
    ] {
        let Some(before_stem) = name.strip_suffix(stem) else {
            continue;
        };
        for split in before_stem
            .char_indices()
            .map(|(index, _)| index)
            .chain([before_stem.len()])
        {
            let terminal_prefix = &before_stem[..split];
            let multiplier = &before_stem[split..];
            let Ok(length) = parse_basic_numerical_term(multiplier) else {
                continue;
            };
            if length < 3 {
                continue;
            }
            let Some((left, right)) = p68_4_1_1_parse_terminal_prefix(terminal_prefix) else {
                continue;
            };
            let Some((canonical, graph)) =
                homogeneous_parent_spec(atomic_number, length, left, right)
            else {
                continue;
            };
            if canonical == name {
                return Some(graph);
            }
        }
    }
    None
}

fn homogeneous_parent_spec(
    atomic_number: u8,
    length: usize,
    left: P68411Terminal,
    right: P68411Terminal,
) -> Option<(String, ChemicalGraphV1)> {
    if length < 3 {
        return None;
    }
    let multiplier = basic_numerical_term(length).ok()?;
    let stem = match atomic_number {
        8 => "oxidane",
        16 => "sulfane",
        34 => "selane",
        52 => "tellane",
        _ => return None,
    };
    let mut terminals = [left, right];
    terminals.sort_by_key(|terminal| p68_4_1_1_terminal_name(*terminal));
    let terminal_prefix = match terminals {
        [P68411Terminal::Hydrogen, P68411Terminal::Hydrogen] => String::new(),
        [P68411Terminal::Hydrogen, terminal] => p68_4_1_1_terminal_name(terminal)?,
        [left, right]
            if p68_4_1_1_terminal_name(left)? == p68_4_1_1_terminal_name(right)? =>
        {
            format!("di{}", p68_4_1_1_terminal_name(left)?)
        }
        [left, right] => format!(
            "{}({})",
            p68_4_1_1_terminal_name(left)?,
            p68_4_1_1_terminal_name(right)?
        ),
    };
    let graph = homogeneous_parent_graph(atomic_number, length, terminals[0], terminals[1]);
    Some((format!("{terminal_prefix}{multiplier}{stem}"), graph))
}

fn homogeneous_parent_graph(
    atomic_number: u8,
    length: usize,
    left: P68411Terminal,
    right: P68411Terminal,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let mut chain = Vec::with_capacity(length);
    for index in 0..length {
        let substituted = (index == 0 && !matches!(left, P68411Terminal::Hydrogen))
            || (index + 1 == length && !matches!(right, P68411Terminal::Hydrogen));
        let terminal = index == 0 || index + 1 == length;
        chain.push(builder.add_atom(
            atomic_number,
            u8::from(terminal && !substituted),
            0,
            &format!("chalcogen-{index}"),
        ));
    }
    for pair in chain.windows(2) {
        builder.connect(&pair[0], &pair[1], BondKind::Single);
    }
    p68_4_1_1_add_terminal(&mut builder, &chain[0], left, "left");
    p68_4_1_1_add_terminal(
        &mut builder,
        chain.last().expect("homogeneous chain is nonempty"),
        right,
        "right",
    );
    builder.finish()
}

fn p68_4_1_1_terminal_name(terminal: P68411Terminal) -> Option<String> {
    match terminal {
        P68411Terminal::Hydrogen => Some(String::new()),
        P68411Terminal::Alkyl(carbons) => p68_4_1_3_alkyl_name(carbons),
        P68411Terminal::Phenyl => Some("phenyl".into()),
    }
}

fn p68_4_1_1_parse_terminal_name(name: &str) -> Option<P68411Terminal> {
    if name == "phenyl" {
        Some(P68411Terminal::Phenyl)
    } else {
        p68_4_1_3_parse_alkyl_name(name).map(P68411Terminal::Alkyl)
    }
}

fn p68_4_1_1_parse_terminal_prefix(
    prefix: &str,
) -> Option<(P68411Terminal, P68411Terminal)> {
    if prefix.is_empty() {
        return Some((P68411Terminal::Hydrogen, P68411Terminal::Hydrogen));
    }
    if let Some(group) = prefix.strip_prefix("di")
        && let Some(terminal) = p68_4_1_1_parse_terminal_name(group)
    {
        return Some((terminal, terminal));
    }
    if let Some((left, right)) = prefix.split_once('(')
        && let Some(right) = right.strip_suffix(')')
    {
        return Some((
            p68_4_1_1_parse_terminal_name(left)?,
            p68_4_1_1_parse_terminal_name(right)?,
        ));
    }
    Some((
        P68411Terminal::Hydrogen,
        p68_4_1_1_parse_terminal_name(prefix)?,
    ))
}

fn p68_4_1_1_add_terminal(
    builder: &mut GraphBuilder,
    center: &str,
    terminal: P68411Terminal,
    stem: &str,
) {
    match terminal {
        P68411Terminal::Hydrogen => {}
        P68411Terminal::Alkyl(carbons) => p68_4_add_alkyl(builder, center, carbons, stem),
        P68411Terminal::Phenyl => p68_4_add_phenyl(builder, center, stem),
    }
}

fn p68_4_1_1_terminal(
    graph: &ChemicalGraphV1,
    center: &str,
    chain_ids: &HashSet<&str>,
) -> Option<P68411Terminal> {
    let atom = graph.atoms.iter().find(|atom| atom.id == center)?;
    let outside = graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let other = if bond.atoms[0] == center {
                bond.atoms[1].as_str()
            } else if bond.atoms[1] == center {
                bond.atoms[0].as_str()
            } else {
                return None;
            };
            (!chain_ids.contains(other)).then_some((other, bond.kind))
        })
        .collect::<Vec<_>>();
    if outside.is_empty() && atom.implicit_hydrogens == 1 {
        return Some(P68411Terminal::Hydrogen);
    }
    if outside.len() != 1 || outside[0].1 != BondKind::Single {
        return None;
    }
    let carbon = graph.atoms.iter().find(|candidate| candidate.id == outside[0].0)?;
    if carbon.atomic_number != 6 {
        return None;
    }
    let carbon_ids = p68_4_1_1_carbon_component(graph, &carbon.id, center);
    let carbon_edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            carbon_ids.contains(bond.atoms[0].as_str())
                && carbon_ids.contains(bond.atoms[1].as_str())
        })
        .count();
    if carbon_ids.len() == 6 && carbon_edges == 6 {
        Some(P68411Terminal::Phenyl)
    } else if (1..=20).contains(&carbon_ids.len()) {
        Some(P68411Terminal::Alkyl(carbon_ids.len()))
    } else {
        None
    }
}

fn p68_4_1_1_carbon_component<'a>(
    graph: &'a ChemicalGraphV1,
    start: &'a str,
    blocked: &str,
) -> HashSet<&'a str> {
    let mut seen = HashSet::new();
    let mut stack = vec![start];
    while let Some(id) = stack.pop() {
        if id == blocked || !seen.insert(id) {
            continue;
        }
        for bond in &graph.bonds {
            let other = if bond.atoms[0] == id {
                bond.atoms[1].as_str()
            } else if bond.atoms[1] == id {
                bond.atoms[0].as_str()
            } else {
                continue;
            };
            if graph
                .atoms
                .iter()
                .any(|atom| atom.id == other && atom.atomic_number == 6)
            {
                stack.push(other);
            }
        }
    }
    seen
}

fn homogeneous_parent_result(name: &str, scope: P684Scope) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-68.4.0".into(),
                source_section: "P-68.4.0".into(),
                summary: format!("routed the graph through the {scope:?} Group 16 branch"),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-68.4.1.1".into(),
                source_section: "P-68.4.1.1".into(),
                summary: "formed one homogeneous chalcogen parent hydride from the complete contiguous chain".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn p68_4_1_2_prefix_spec(atomic_number: u8, length: usize) -> Option<P6841GeneratedPrefix> {
    if length < 3 {
        return None;
    }
    let (parent_stem, replacement_stem) = match atomic_number {
        8 => ("oxidane", "oxy"),
        16 => ("sulfane", "thio"),
        34 => ("selane", "seleno"),
        52 => ("tellane", "telluro"),
        _ => return None,
    };
    let multiplier = basic_numerical_term(length).ok()?;
    Some(P6841GeneratedPrefix {
        preferred_name: format!("{multiplier}{parent_stem}diyl"),
        general_name: format!("{multiplier}{replacement_stem}"),
        graph: homogeneous_divalent_prefix_graph(atomic_number, length),
    })
}

fn parse_p68_4_1_2_prefix_name(
    name: &str,
) -> Option<(P6841GeneratedPrefix, NameKind)> {
    for (atomic_number, preferred_ending, general_ending) in [
        (8, "oxidanediyl", "oxy"),
        (16, "sulfanediyl", "thio"),
        (34, "selanediyl", "seleno"),
        (52, "tellanediyl", "telluro"),
    ] {
        for (ending, kind) in [
            (preferred_ending, NameKind::Preferred),
            (general_ending, NameKind::Systematic),
        ] {
            let Some(multiplier) = name.strip_suffix(ending) else {
                continue;
            };
            let Ok(length) = parse_basic_numerical_term(multiplier) else {
                continue;
            };
            if length < 3 {
                continue;
            }
            let prefix = p68_4_1_2_prefix_spec(atomic_number, length)?;
            let canonical = if kind == NameKind::Preferred {
                &prefix.preferred_name
            } else {
                &prefix.general_name
            };
            if canonical == name {
                return Some((prefix, kind));
            }
        }
    }
    None
}

fn p68_4_1_2_prefix_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6841GeneratedPrefix>, NamingFailure> {
    let Some(first) = graph.atoms.first() else {
        return Ok(None);
    };
    if !matches!(first.atomic_number, 8 | 16 | 34 | 52)
        || graph
            .atoms
            .iter()
            .any(|atom| atom.atomic_number != first.atomic_number)
    {
        return Ok(None);
    }
    let Some(prefix) = p68_4_1_2_prefix_spec(first.atomic_number, graph.atoms.len()) else {
        return Ok(None);
    };
    if graph == &prefix.graph || graph.is_isomorphic_to(&prefix.graph).map_err(invalid)? {
        return Ok(Some(prefix));
    }
    Ok(None)
}

fn p68_4_1_2_generated_prefix_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-68.4.1.2".into(),
            source_section: "P-68.4.1.2".into(),
            summary: "retained the complete homogeneous chalcogen chain as a divalent prefix with one represented single free valence at each end".into(),
        }],
        warnings: Vec::new(),
    }
}

fn p68_4_1_3_spec(
    atomic_number: u8,
    chain_length: usize,
    parent_carbons: usize,
    terminal: P68413Terminal,
) -> Option<P68413GeneratedSpec> {
    if chain_length < 3 || !(2..=20).contains(&parent_carbons) {
        return None;
    }
    let (parent_stem, replacement_stem) = match atomic_number {
        8 => ("oxidane", "oxy"),
        16 => ("sulfane", "thio"),
        34 => ("selane", "seleno"),
        52 => ("tellane", "telluro"),
        _ => return None,
    };
    let multiplier = basic_numerical_term(chain_length).ok()?;
    let monovalent = format!(
        "{multiplier}{}yl",
        parent_stem.strip_suffix('e').expect("parent hydride ends in e")
    );
    let divalent = format!("{multiplier}{parent_stem}diyl");
    let general_chain = format!("{multiplier}{replacement_stem}");
    let mut parent_carbons = parent_carbons;
    let mut terminal = terminal;
    if let P68413Terminal::Acyl(other_carbons) = terminal
        && other_carbons > parent_carbons
    {
        let subordinate_carbons = parent_carbons;
        parent_carbons = other_carbons;
        terminal = P68413Terminal::Acyl(subordinate_carbons);
    }
    let parent_name = p68_4_1_3_ketone_component_name(parent_carbons)?;
    let (preferred_name, general_name) = match terminal {
        P68413Terminal::Hydrogen => (
            format!("1-{monovalent}{parent_name}"),
            Some(format!("1-hydro{general_chain}{parent_name}")),
        ),
        P68413Terminal::Alkyl(carbons) => {
            let alkyl = p68_4_1_3_alkyl_name(carbons)?;
            (
                format!("1-({alkyl}{monovalent}){parent_name}"),
                Some(format!("1-({alkyl}{general_chain}){parent_name}")),
            )
        }
        P68413Terminal::Acyl(other_carbons) if other_carbons == parent_carbons => (
            format!("1,1′-{divalent}di({parent_name})"),
            Some(format!("1,1′-{general_chain}di({parent_name})")),
        ),
        P68413Terminal::Acyl(other_carbons) => (
            format!(
                "1-({}{monovalent}){parent_name}",
                linear_monoacyl_name(other_carbons).ok()?
            ),
            None,
        ),
    };
    Some(P68413GeneratedSpec {
        preferred_name,
        general_name,
        graph: p68_4_1_3_graph(
            atomic_number,
            chain_length,
            parent_carbons,
            terminal,
        ),
    })
}

fn p68_4_1_3_ketone_component_name(carbons: usize) -> Option<String> {
    (2..=20)
        .contains(&carbons)
        .then(|| format!("{}an-1-one", ALKANE_ROOTS[carbons]))
}

fn p68_4_1_3_alkyl_name(carbons: usize) -> Option<String> {
    (1..=20)
        .contains(&carbons)
        .then(|| format!("{}yl", ALKANE_ROOTS[carbons]))
}

fn p68_4_1_3_parse_alkyl_name(name: &str) -> Option<usize> {
    (1..=20).find(|carbons| p68_4_1_3_alkyl_name(*carbons).as_deref() == Some(name))
}

fn p68_4_1_3_graph(
    atomic_number: u8,
    chain_length: usize,
    parent_carbons: usize,
    terminal: P68413Terminal,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let centers = (0..chain_length)
        .map(|index| {
            builder.add_atom(
                atomic_number,
                u8::from(index + 1 == chain_length && matches!(terminal, P68413Terminal::Hydrogen)),
                0,
                &format!("center-{index}"),
            )
        })
        .collect::<Vec<_>>();
    for pair in centers.windows(2) {
        builder.connect(&pair[0], &pair[1], BondKind::Single);
    }
    p68_4_1_3_add_acyl_component(&mut builder, &centers[0], parent_carbons, "parent");
    match terminal {
        P68413Terminal::Hydrogen => {}
        P68413Terminal::Alkyl(carbons) => {
            p68_4_add_alkyl(
                &mut builder,
                centers.last().expect("chain has at least three centers"),
                carbons,
                "terminal-alkyl",
            );
        }
        P68413Terminal::Acyl(carbons) => {
            p68_4_1_3_add_acyl_component(
                &mut builder,
                centers.last().expect("chain has at least three centers"),
                carbons,
                "terminal-acyl",
            );
        }
    }
    builder.finish()
}

fn p68_4_1_3_add_acyl_component(
    builder: &mut GraphBuilder,
    center: &str,
    carbons: usize,
    stem: &str,
) {
    let carbonyl = builder.add_atom(6, 0, 0, &format!("{stem}-carbonyl"));
    let oxygen = builder.add_atom(8, 0, 0, &format!("{stem}-oxygen"));
    builder.connect(center, &carbonyl, BondKind::Single);
    builder.connect(&carbonyl, &oxygen, BondKind::Double);
    let mut previous = carbonyl;
    for index in 1..carbons {
        let carbon = builder.add_atom(
            6,
            if index + 1 == carbons { 3 } else { 2 },
            0,
            &format!("{stem}-carbon-{index}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
}

fn parse_p68_4_1_3_name(name: &str) -> Option<(P68413GeneratedSpec, NameKind)> {
    for parent_carbons in 2..=20 {
        let parent_name = p68_4_1_3_ketone_component_name(parent_carbons)?;
        for (atomic_number, parent_stem, replacement_stem) in [
            (8, "oxidane", "oxy"),
            (16, "sulfane", "thio"),
            (34, "selane", "seleno"),
            (52, "tellane", "telluro"),
        ] {
            for (kind, fixed_ending) in [
                (
                    NameKind::Preferred,
                    format!(
                        "{}yl",
                        parent_stem.strip_suffix('e').expect("parent hydride ends in e")
                    ),
                ),
                (NameKind::Systematic, replacement_stem.into()),
            ] {
                if let Some(before_parent) = name.strip_suffix(&parent_name) {
                    let hydrogen_head = if kind == NameKind::Preferred {
                        before_parent.strip_prefix("1-")
                    } else {
                        before_parent.strip_prefix("1-hydro")
                    };
                    if let Some(multiplier) = hydrogen_head.and_then(|head| head.strip_suffix(&fixed_ending))
                        && let Ok(chain_length) = parse_basic_numerical_term(multiplier)
                    {
                        let candidate = p68_4_1_3_spec(
                            atomic_number,
                            chain_length,
                            parent_carbons,
                            P68413Terminal::Hydrogen,
                        )?;
                        if p68_4_1_3_name_for_kind(&candidate, kind) == Some(name) {
                            return Some((candidate, kind));
                        }
                    }

                    if let Some(content) = before_parent
                        .strip_prefix("1-(")
                        .and_then(|value| value.strip_suffix(')'))
                        .and_then(|value| value.strip_suffix(&fixed_ending))
                    {
                        for split in content.char_indices().map(|(index, _)| index).chain([content.len()]) {
                            let terminal_name = &content[..split];
                            let multiplier = &content[split..];
                            let Ok(chain_length) = parse_basic_numerical_term(multiplier) else {
                                continue;
                            };
                            let terminal = if let Some(carbons) = p68_4_1_3_parse_alkyl_name(terminal_name) {
                                Some(P68413Terminal::Alkyl(carbons))
                            } else if kind == NameKind::Preferred {
                                parse_linear_monoacyl_name(terminal_name)
                                    .filter(|carbons| (2..=20).contains(carbons))
                                    .map(P68413Terminal::Acyl)
                            } else {
                                None
                            };
                            let Some(terminal) = terminal else {
                                continue;
                            };
                            let candidate = p68_4_1_3_spec(
                                atomic_number,
                                chain_length,
                                parent_carbons,
                                terminal,
                            )?;
                            if p68_4_1_3_name_for_kind(&candidate, kind) == Some(name) {
                                return Some((candidate, kind));
                            }
                        }
                    }
                }

                let symmetric_tail = format!("di({parent_name})");
                if let Some(multiplier) = name
                    .strip_prefix("1,1′-")
                    .and_then(|value| value.strip_suffix(&symmetric_tail))
                    .and_then(|value| {
                        let ending = if kind == NameKind::Preferred {
                            format!("{parent_stem}diyl")
                        } else {
                            replacement_stem.into()
                        };
                        value.strip_suffix(&ending)
                    })
                    && let Ok(chain_length) = parse_basic_numerical_term(multiplier)
                {
                    let candidate = p68_4_1_3_spec(
                        atomic_number,
                        chain_length,
                        parent_carbons,
                        P68413Terminal::Acyl(parent_carbons),
                    )?;
                    if p68_4_1_3_name_for_kind(&candidate, kind) == Some(name) {
                        return Some((candidate, kind));
                    }
                }
            }
        }
    }
    None
}

fn p68_4_1_3_name_for_kind(spec: &P68413GeneratedSpec, kind: NameKind) -> Option<&str> {
    if kind == NameKind::Preferred {
        Some(spec.preferred_name.as_str())
    } else {
        spec.general_name.as_deref()
    }
}

fn p68_4_1_3_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P68413GeneratedSpec>, NamingFailure> {
    for atomic_number in [8, 16, 34, 52] {
        let Some(ordered) = p68_4_1_3_ordered_chain(graph, atomic_number) else {
            continue;
        };
        let chain_ids = ordered.iter().copied().collect::<HashSet<_>>();
        let Some(left) = p68_4_1_3_terminal(graph, ordered[0], &chain_ids) else {
            continue;
        };
        let Some(right) = p68_4_1_3_terminal(
            graph,
            *ordered.last().expect("chain has at least three centers"),
            &chain_ids,
        ) else {
            continue;
        };
        let (parent_carbons, terminal) = match (left, right) {
            (P68413Terminal::Acyl(parent), P68413Terminal::Hydrogen) => {
                (parent, P68413Terminal::Hydrogen)
            }
            (P68413Terminal::Hydrogen, P68413Terminal::Acyl(parent)) => {
                (parent, P68413Terminal::Hydrogen)
            }
            (P68413Terminal::Acyl(parent), P68413Terminal::Alkyl(alkyl))
            | (P68413Terminal::Alkyl(alkyl), P68413Terminal::Acyl(parent)) => {
                (parent, P68413Terminal::Alkyl(alkyl))
            }
            (P68413Terminal::Acyl(left), P68413Terminal::Acyl(right)) => {
                (left.max(right), P68413Terminal::Acyl(left.min(right)))
            }
            _ => continue,
        };
        let Some(candidate) = p68_4_1_3_spec(
            atomic_number,
            ordered.len(),
            parent_carbons,
            terminal,
        ) else {
            continue;
        };
        if graph == &candidate.graph
            || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p68_4_1_3_ordered_chain<'a>(
    graph: &'a ChemicalGraphV1,
    atomic_number: u8,
) -> Option<Vec<&'a str>> {
    let ids = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == atomic_number)
        .map(|atom| atom.id.as_str())
        .collect::<HashSet<_>>();
    let neighbors = |id: &str| {
        graph
            .bonds
            .iter()
            .filter_map(|bond| {
                let other = if bond.atoms[0] == id {
                    bond.atoms[1].as_str()
                } else if bond.atoms[1] == id {
                    bond.atoms[0].as_str()
                } else {
                    return None;
                };
                (bond.kind == BondKind::Single && ids.contains(other)).then_some(other)
            })
            .collect::<Vec<_>>()
    };
    let ends = ids
        .iter()
        .copied()
        .filter(|id| neighbors(id).len() == 1)
        .collect::<Vec<_>>();
    for start in ends {
        let mut ordered = Vec::new();
        let mut previous = None;
        let mut current = start;
        loop {
            ordered.push(current);
            let next = neighbors(current)
                .into_iter()
                .find(|neighbor| Some(*neighbor) != previous);
            let Some(next) = next else {
                break;
            };
            previous = Some(current);
            current = next;
        }
        if ordered.len() >= 3 {
            return Some(ordered);
        }
    }
    None
}

fn p68_4_1_3_terminal(
    graph: &ChemicalGraphV1,
    center: &str,
    chain_ids: &HashSet<&str>,
) -> Option<P68413Terminal> {
    let atom = graph.atoms.iter().find(|atom| atom.id == center)?;
    let outside = graph
        .bonds
        .iter()
        .filter_map(|bond| {
            let other = if bond.atoms[0] == center {
                bond.atoms[1].as_str()
            } else if bond.atoms[1] == center {
                bond.atoms[0].as_str()
            } else {
                return None;
            };
            (!chain_ids.contains(other)).then_some((other, bond.kind))
        })
        .collect::<Vec<_>>();
    if outside.is_empty() && atom.implicit_hydrogens == 1 {
        return Some(P68413Terminal::Hydrogen);
    }
    if outside.len() != 1 || outside[0].1 != BondKind::Single {
        return None;
    }
    let carbon = graph.atoms.iter().find(|atom| atom.id == outside[0].0)?;
    if carbon.atomic_number != 6 {
        return None;
    }
    let is_acyl = graph.bonds.iter().any(|bond| {
        bond.kind == BondKind::Double
            && (bond.atoms[0] == carbon.id || bond.atoms[1] == carbon.id)
            && graph.atoms.iter().any(|candidate| {
                candidate.atomic_number == 8
                    && (candidate.id == bond.atoms[0] || candidate.id == bond.atoms[1])
            })
    });
    let carbons = p68_4_1_3_carbon_component_size(graph, &carbon.id, center);
    if is_acyl {
        Some(P68413Terminal::Acyl(carbons))
    } else {
        Some(P68413Terminal::Alkyl(carbons))
    }
}

fn p68_4_1_3_carbon_component_size(
    graph: &ChemicalGraphV1,
    start: &str,
    blocked: &str,
) -> usize {
    let mut seen = HashSet::new();
    let mut stack = vec![start];
    while let Some(id) = stack.pop() {
        if id == blocked || !seen.insert(id) {
            continue;
        }
        for bond in &graph.bonds {
            let other = if bond.atoms[0] == id {
                bond.atoms[1].as_str()
            } else if bond.atoms[1] == id {
                bond.atoms[0].as_str()
            } else {
                continue;
            };
            if graph
                .atoms
                .iter()
                .any(|atom| atom.id == other && atom.atomic_number == 6)
            {
                stack.push(other);
            }
        }
    }
    seen.len()
}

fn p68_4_1_3_generated_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-68.4.1.3".into(),
                source_section: "P-68.4.1.3".into(),
                summary: "named the acyl-terminated homogeneous chalcogen chain as a pseudoketone using the preferred carbonyl component".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-64.3.2".into(),
                source_section: "P-64.3.2".into(),
                summary: "used the acyclic pseudoketone suffix route in preference to an acyl-prefix description".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn prefix_graph(spec: &PrefixSpec) -> ChemicalGraphV1 {
    homogeneous_divalent_prefix_graph(spec.atomic_number, usize::from(spec.length))
}

fn homogeneous_divalent_prefix_graph(atomic_number: u8, length: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let mut atoms = Vec::new();
    for index in 0..length {
        atoms.push(builder.add_atom(atomic_number, 0, 0, &format!("chalcogen-{index}")));
    }
    for pair in atoms.windows(2) {
        builder.connect(&pair[0], &pair[1], BondKind::Single);
    }
    let mut graph = builder.finish();
    for atom_id in [&atoms[0], atoms.last().expect("prefix contains atoms")] {
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *atom_id)
            .expect("prefix terminal atom exists")
            .radical = RadicalState::Doublet;
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![
                FreeValenceSiteV1 {
                    atom: atoms[0].clone(),
                    order: FreeValenceOrderV1::Single,
                },
                FreeValenceSiteV1 {
                    atom: atoms.last().expect("prefix contains atoms").clone(),
                    order: FreeValenceOrderV1::Single,
                },
            ],
        })
        .expect("P-68.4.1.2 prefix topology is valid");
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

fn result(spec: &Spec, scope: P684Scope) -> NamingResult {
    let mut decisions = Vec::new();
    // P-68.4.0 is an actual dispatch decision consumed by the public result,
    // not a detached chapter classifier.
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-68.4.0".into(),
        source_section: "P-68.4.0".into(),
        summary: format!("routed the graph through the {scope:?} Group 16 branch"),
    });
    if spec.section == "P-68.4.2.2" {
        debug_assert!(
            p68_4_suffix_seniority(P684Suffix::Hydroxy)
                < p68_4_suffix_seniority(P684Suffix::Hydroperoxy)
        );
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-68.4.2.2.suffix-seniority".into(),
            source_section: "P-68.4.2.2".into(),
            summary: "ranked the hydroxy suffix before the hydroperoxy suffix".into(),
        });
    }
    decisions.push(RuleDecision {
        rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
        source_section: spec.section.into(),
        summary: match spec.section {
            "P-68.4.1.1" => "selected a parent hydride for a homogeneous chain of at least three contiguous chalcogens",
            "P-68.4.1.2" => "used multiplicative nomenclature without fragmenting the homogeneous central chain",
            "P-68.4.1.3" => "used the preferred carbonyl component to form a chalcogen-chain pseudoketone",
            "P-68.4.2.1" => "selected the alternating heterogeneous chalcogen parent hydride",
            "P-68.4.2.2" => "selected the mononuclear parent/suffix route while preserving consecutive identical atoms",
            "P-68.4.2.3" => "used a hydrogen-terminated mono-, di-, or polynuclear parent hydride",
            "P-68.4.2.4" => "selected the preferred organic end group or pseudoketone route for a heterogeneous chain",
            "P-68.4.3.1" => "used lambda-convention parent-hydride nomenclature for a nonstandard bonding number",
            "P-68.4.3.2" => "preferred substitutive disulfane/diselane ketone nomenclature over the class name",
            "P-68.4.3.3" => "preferred a sulfanimine parent-hydride name over sulfimide class nomenclature",
            "P-68.4.3.4" => "named sulfinylamine or sulfonylamine connectivity from the lambda parent hydride",
            "P-68.4.3.5" => "used lambda-sulfanediimine rather than the nonrecommended sulfonediimine class name",
            "P-68.4.3.6" => "used a lambda-sulfanone imine name while retaining sulfoximide only generally",
            "P-68.4.3.7" => "used lambda-sulfanediimine for the sulfur-diimide connectivity",
            _ => "used lambda-sulfanetriimine for the sulfur-triimide connectivity",
        }
        .into(),
    });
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
            rule_id: "en.iupac2013.p-68.4.1.2".into(),
            source_section: spec.section.into(),
            summary:
                "formed the complete homogeneous central chalcogen prefix with two terminal free valences"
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

const fn preferred_prefix(name: &'static str, atomic_number: u8, length: u8) -> PrefixSpec {
    PrefixSpec {
        name,
        atomic_number,
        length,
        section: "P-68.4.1.2",
        kind: NameKind::Preferred,
    }
}

const fn general_prefix(name: &'static str, atomic_number: u8, length: u8) -> PrefixSpec {
    PrefixSpec {
        name,
        atomic_number,
        length,
        section: "P-68.4.1.2",
        kind: NameKind::Systematic,
    }
}

fn is_chalcogen(atomic_number: u8) -> bool {
    matches!(atomic_number, 8 | 16 | 34 | 52)
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-68.4 Group 16 chalcogen compounds".into(),
    }
}
