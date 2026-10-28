//! P-66.6 aldehydes, acetals, ketals, and chalcogen analogues.

use std::collections::{HashMap, HashSet};

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use crate::graph::{
    AtomV1, BondKind, BondV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    IndexedGraph, RadicalState,
};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P666ParseResult {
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
enum AldehydeChalcogen {
    Sulfur,
    Selenium,
    Tellurium,
}

const ALDEHYDE_CHALCOGENS: [AldehydeChalcogen; 3] = [
    AldehydeChalcogen::Sulfur,
    AldehydeChalcogen::Selenium,
    AldehydeChalcogen::Tellurium,
];

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.6.1.1: suffix and heteroatom/ring carbaldehyde routes.
    pin("pentanal", "CCCCC=O", "P-66.6.1.1.1", "al-suffix"),
    pin("pentanedial", "O=CCCCC=O", "P-66.6.1.1.1", "dial-suffix"),
    pin(
        "butane-1,2,4-tricarbaldehyde",
        // P-66.6.1.1.2, PDF p. 684: four parent-chain carbons carry
        // external CHO groups at 1, 2, and 4. The earlier record omitted
        // one methylene and therefore encoded a propane parent.
        "O=CCC(C=O)CCC=O",
        "P-66.6.1.1.2",
        "multiplicative-carbaldehyde",
    ),
    pin(
        "cyclohexanecarbaldehyde",
        "C1CCCCC1C=O",
        "P-66.6.1.1.3",
        "ring-carbaldehyde",
    ),
    pin(
        "pyridine-2,6-dicarbaldehyde",
        "O=Cc1cccc(C=O)n1",
        "P-66.6.1.1.3",
        "ring-dicarbaldehyde",
    ),
    pin(
        "phosphanecarbaldehyde",
        "[PH2]C=O",
        "P-66.6.1.1.3",
        "heteroatom-carbaldehyde",
    ),
    pin(
        "1,4,4-trimethyltetraaz-2-ene-1-carbaldehyde",
        "O=CN(C)N=NN(C)C",
        "P-66.6.1.1.3",
        "heteroatom-carbaldehyde",
    ),
    // P-66.6.1.2 retained names.
    pin(
        "formaldehyde",
        "C=O",
        "P-66.6.1.2.1",
        "retained-aldehyde-pin",
    ),
    general(
        "methanal",
        "C=O",
        "P-66.6.1.2.1",
        "systematic-aldehyde-general",
    ),
    pin(
        "acetaldehyde",
        "CC=O",
        "P-66.6.1.2.1",
        "retained-aldehyde-pin",
    ),
    general(
        "ethanal",
        "CC=O",
        "P-66.6.1.2.1",
        "systematic-aldehyde-general",
    ),
    pin(
        "benzaldehyde",
        "c1ccccc1C=O",
        "P-66.6.1.2.1",
        "retained-aldehyde-pin",
    ),
    general(
        "benzenecarbaldehyde",
        "c1ccccc1C=O",
        "P-66.6.1.2.1",
        "systematic-aldehyde-general",
    ),
    pin(
        "furan-2-carbaldehyde",
        "O=Cc1ccco1",
        "P-66.6.1.2.2",
        "systematic-carbaldehyde-pin",
    ),
    general(
        "furaldehyde",
        "O=Cc1ccco1",
        "P-66.6.1.2.2",
        "retained-general-aldehyde",
    ),
    pin(
        "benzene-1,2-dicarbaldehyde",
        "O=Cc1ccccc1C=O",
        "P-66.6.1.2.2",
        "systematic-dicarbaldehyde-pin",
    ),
    general(
        "phthalaldehyde",
        "O=Cc1ccccc1C=O",
        "P-66.6.1.2.2",
        "retained-general-aldehyde",
    ),
    pin(
        "benzene-1,3-dicarbaldehyde",
        "O=Cc1cccc(C=O)c1",
        "P-66.6.1.2.2",
        "systematic-dicarbaldehyde-pin",
    ),
    general(
        "isophthalaldehyde",
        "O=Cc1cccc(C=O)c1",
        "P-66.6.1.2.2",
        "retained-general-aldehyde",
    ),
    pin(
        "benzene-1,4-dicarbaldehyde",
        "O=Cc1ccc(C=O)cc1",
        "P-66.6.1.2.2",
        "systematic-dicarbaldehyde-pin",
    ),
    general(
        "terephthalaldehyde",
        "O=Cc1ccc(C=O)cc1",
        "P-66.6.1.2.2",
        "retained-general-aldehyde",
    ),
    pin(
        "propanal",
        "CCC=O",
        // P-66.6.1.2.3 explicitly selects the systematic P-66.6.1.1 name
        // over retained propionaldehyde for preferred nomenclature.
        "P-66.6.1.1.1/P-66.6.1.2.3",
        "systematic-aldehyde-pin",
    ),
    general(
        "propionaldehyde",
        "CCC=O",
        "P-66.6.1.2.3",
        "retained-general-aldehyde",
    ),
    pin(
        "butanedial",
        "O=CCCC=O",
        // P-66.6.1.2.3 explicitly selects the systematic P-66.6.1.1 name
        // over retained succinaldehyde for preferred nomenclature.
        "P-66.6.1.1.1/P-66.6.1.2.3",
        "systematic-dialdehyde-pin",
    ),
    general(
        "succinaldehyde",
        "O=CCCC=O",
        "P-66.6.1.2.3",
        "retained-general-aldehyde",
    ),
    // P-66.6.1.3 oxo/formyl prefixes.
    pin(
        "4-oxobutanoic acid",
        "O=CCCC(=O)O",
        "P-66.6.1.3",
        "terminal-oxo-prefix",
    ),
    general(
        "3-formylpropanoic acid",
        "O=CCCC(=O)O",
        "P-66.6.1.3",
        "formyl-general",
    ),
    pin(
        "4-formylcyclohexane-1-carboxylic acid",
        "O=C(O)C1CCC(C=O)CC1",
        "P-66.6.1.3",
        "formyl-prefix",
    ),
    pin(
        "2-(7-oxoheptyl)cyclopentane-1-carbaldehyde",
        // P-66.6.1.3, PDF p. 686: the ring is attached to carbon 7 of a
        // seven-carbon aldehyde chain, while the adjacent ring carbon bears
        // a second external CHO group. The previous record encoded a ketone
        // directly attached to the ring and added an eighth side-chain carbon.
        "O=CCCCCCCC1CCCC1C=O",
        "P-66.6.1.3/P-44.1.2.2",
        "ring-parent-preferred",
    ),
    general(
        "7-(2-formylcyclopentyl)heptanal",
        "O=CCCCCCCC1CCCC1C=O",
        "P-66.6.1.3",
        "chain-parent-general",
    ),
    // P-66.6.2 higher-class polycarbonic products.
    pin(
        "formic anhydride",
        "O=COC=O",
        "P-66.6.2/P-41",
        "anhydride-seniority",
    ),
    pin(
        "carbonic diformic dianhydride",
        "O=COC(=O)OC=O",
        "P-66.6.2/P-41",
        "polycarbonic-anhydride-seniority",
    ),
    general(
        "bis(oxomethyl) carbonate",
        "O=COC(=O)OC=O",
        "P-66.6.2/P-15.3.2.1",
        "multiplicative-formaldehyde-general",
    ),
    // P-66.6.3 Table 6.4 and displayed chalcogen aldehydes.
    pin("ethanethial", "CC=S", "P-66.6.3/Table 6.4", "thial-suffix"),
    general(
        "thioacetaldehyde",
        "CC=S",
        "P-66.6.3",
        "retained-chalcogen-general",
    ),
    pin(
        "benzenecarbothialdehyde",
        "c1ccccc1C=S",
        "P-66.6.3/Table 6.4",
        "carbothialdehyde-suffix",
    ),
    general(
        "thiobenzaldehyde",
        "c1ccccc1C=S",
        "P-66.6.3",
        "retained-chalcogen-general",
    ),
    pin(
        "hexaneselenal",
        "CCCCCC=[Se]",
        "P-66.6.3/Table 6.4",
        "selenal-suffix",
    ),
    pin(
        "pentanedithial",
        "S=CCCCC=S",
        "P-66.6.3/Table 6.4",
        "dithial-suffix",
    ),
    pin(
        "4-(methanethioyl)benzoic acid",
        "S=Cc1ccc(C(=O)O)cc1",
        "P-66.6.3/Table 6.4",
        "methanethioyl-prefix",
    ),
    general(
        "4-(thioformyl)benzoic acid",
        "S=Cc1ccc(C(=O)O)cc1",
        "P-66.6.3/Table 6.4",
        "thioformyl-general",
    ),
    pin(
        "4-(methaneselenoyl)cyclohexane-1-carboxylic acid",
        "[Se]=CC1CCC(C(=O)O)CC1",
        "P-66.6.3/Table 6.4",
        "methaneselenoyl-prefix",
    ),
    pin(
        "4-sulfanylidenecyclohexane-1-carboselenaldehyde",
        "[Se]=CC1CCC(=S)CC1",
        "P-66.6.3/Table 6.4",
        "mixed-chalcogen-aldehyde",
    ),
    // P-66.6.4 polyfunctional aldehydes.
    pin(
        "3-oxobutanal",
        "CC(=O)CC=O",
        "P-66.6.4/P-41",
        "polyfunctional-aldehyde",
    ),
    pin(
        "2-methylidenehexanal",
        "CCCCC(=C)C=O",
        "P-66.6.4/P-44.3",
        "longest-aldehyde-chain",
    ),
    pin(
        "2-hydroxybenzaldehyde",
        "Oc1ccccc1C=O",
        "P-66.6.4",
        "polyfunctional-aldehyde",
    ),
    pin(
        "5-(hydroxymethyl)furan-2-carbaldehyde",
        "O=Cc1ccc(o1)CO",
        "P-66.6.4",
        "polyfunctional-carbaldehyde",
    ),
    general(
        "5-(hydroxymethyl)-2-furaldehyde",
        "O=Cc1ccc(o1)CO",
        "P-66.6.4",
        "retained-general-aldehyde",
    ),
    pin(
        "phenoxyacetaldehyde",
        "O=CCOc1ccccc1",
        "P-66.6.4",
        "polyfunctional-aldehyde",
    ),
    pin(
        "3-fluoro-2-methylbenzaldehyde",
        "O=Cc1c(C)c(F)ccc1",
        "P-66.6.4",
        "substituted-retained-aldehyde",
    ),
    // P-66.6.5.1 acyclic and cyclic acetals/ketals.
    pin(
        "1,1-diethoxypropane",
        "CCC(OCC)OCC",
        "P-66.6.5.1.1",
        "substitutive-acetal-pin",
    ),
    general(
        "propanal diethyl acetal",
        "CCC(OCC)OCC",
        "P-66.6.5.1.1",
        "functional-class-acetal-general",
    ),
    pin(
        "1-ethoxy-1-methoxycyclohexane",
        "C1(CCCCC1)(OC)OCC",
        "P-66.6.5.1.1",
        "substitutive-ketal-pin",
    ),
    general(
        "cyclohexanone ethyl methyl ketal",
        "C1(CCCCC1)(OC)OCC",
        "P-66.6.5.1.1",
        "functional-class-ketal-general",
    ),
    pin(
        "1,1-diethoxy-4,4-dimethoxycyclohexane",
        "C1(OCC)(OCC)CCC(OC)(OC)CC1",
        "P-66.6.5.1.1",
        "substitutive-diketal-pin",
    ),
    general(
        "cyclohexane-1,4-dione 1,1-diethyl 4,4-dimethyl diketal",
        "C1(OCC)(OCC)CCC(OC)(OC)CC1",
        "P-66.6.5.1.1",
        "functional-class-diketal-general",
    ),
    pin(
        "1-ethoxy-1,4,4-trimethoxycyclohexane",
        "C1(OCC)(OC)CCC(OC)(OC)CC1",
        "P-66.6.5.1.1",
        "substitutive-diketal-pin",
    ),
    general(
        "cyclohexane-1,4-dione 1-ethyl 1,4,4-trimethyl diketal",
        "C1(OCC)(OC)CCC(OC)(OC)CC1",
        "P-66.6.5.1.1",
        "functional-class-diketal-general",
    ),
    pin(
        "2-ethyl-1,3-dioxolane",
        "CCC1OCCO1",
        "P-66.6.5.1.2",
        "cyclic-acetal-heterocycle-pin",
    ),
    general(
        "propanal ethylene acetal",
        "CCC1OCCO1",
        "P-66.6.5.1.2",
        "functional-class-acetal-general",
    ),
    pin(
        "1,4-dioxaspiro[4.5]decane",
        "C1CCC2(CC1)OCCO2",
        "P-66.6.5.1.2/P-24",
        "cyclic-ketal-spiro-pin",
    ),
    general(
        "cyclohexanone ethylene ketal",
        "C1CCC2(CC1)OCCO2",
        "P-66.6.5.1.2",
        "functional-class-ketal-general",
    ),
    pin(
        "[2-(1,3-dioxolan-2-yl)ethyl]tri(methyl)silane",
        "C[Si](C)(C)CCC1OCCO1",
        "P-66.6.5.1.2",
        "cyclic-acetal-heterocycle-pin",
    ),
    general(
        "3-(trimethylsilyl)propanal ethylene ketal",
        "C[Si](C)(C)CCC1OCCO1",
        "P-66.6.5.1.2",
        "functional-class-cyclic-ketal-general",
    ),
    // P-66.6.5.2 hemiacetals/hemiketals.
    pin(
        "1-ethoxybutan-1-ol",
        "CCCC(O)OCC",
        "P-66.6.5.2",
        "substitutive-hemiacetal-pin",
    ),
    general(
        "butanal ethyl hemiacetal",
        "CCCC(O)OCC",
        "P-66.6.5.2",
        "functional-class-hemiacetal-general",
    ),
    pin(
        "1-methoxycyclohexan-1-ol",
        "C1(CCCCC1)(O)OC",
        "P-66.6.5.2",
        "substitutive-hemiketal-pin",
    ),
    general(
        "cyclohexanone methyl hemiketal",
        "C1(CCCCC1)(O)OC",
        "P-66.6.5.2",
        "functional-class-hemiketal-general",
    ),
    // P-66.6.5.3-.4 chalcogen acetals and hemiacetals.
    pin(
        "1,1-bis(methylsulfanyl)pentane",
        "CCCCC(SC)SC",
        "P-66.6.5.3",
        "substitutive-dithioacetal-pin",
    ),
    general(
        "pentanal dimethyl dithioacetal",
        "CCCCC(SC)SC",
        "P-66.6.5.3",
        "functional-class-dithioacetal-general",
    ),
    pin(
        "1-(ethylsulfanyl)-1-methoxypropane",
        "CCC(SCC)OC",
        "P-66.6.5.3",
        "substitutive-monothioacetal-pin",
    ),
    general(
        "propanal S-ethyl O-methyl monothioacetal",
        "CCC(SCC)OC",
        "P-66.6.5.3",
        "functional-class-monothioacetal-general",
    ),
    pin(
        "1-ethoxy-1-(ethylsulfanyl)cyclopentane",
        "C1(CCCC1)(OCC)SCC",
        "P-66.6.5.3",
        "substitutive-monothioketal-pin",
    ),
    general(
        "cyclopentanone diethyl monothioketal",
        "C1(CCCC1)(OCC)SCC",
        "P-66.6.5.3",
        "functional-class-monothioketal-general",
    ),
    pin(
        "2-methyl-1,3-oxathiolane",
        "CC1OCCS1",
        "P-66.6.5.3",
        "cyclic-monothioacetal-pin",
    ),
    general(
        "acetaldehyde ethylene monothioacetal",
        "CC1OCCS1",
        "P-66.6.5.3",
        "functional-class-cyclic-monothioacetal-general",
    ),
    pin(
        "1-(ethylselanyl)-1-(methylsulfanyl)cyclohexane",
        "C1(CCCCC1)([Se]CC)SC",
        "P-66.6.5.3",
        "mixed-chalcogen-ketal-pin",
    ),
    general(
        "cyclohexanone Se-ethyl S-methyl selenothioketal",
        "C1(CCCCC1)([Se]CC)SC",
        "P-66.6.5.3",
        "functional-class-selenothioketal-general",
    ),
    pin(
        "1-oxa-4-selenaspiro[4.4]nonane",
        "C1CCC2(C1)OCC[Se]2",
        "P-66.6.5.3/P-24",
        "cyclic-selenoketal-spiro-pin",
    ),
    general(
        "cyclopentanone ethylene monoselenoketal",
        "C1CCC2(C1)OCC[Se]2",
        "P-66.6.5.3",
        "functional-class-cyclic-monoselenoketal-general",
    ),
    pin(
        "1-(ethylsulfanyl)propane-1-thiol",
        "CCC(S)SCC",
        "P-66.6.5.4",
        "substitutive-dithiohemiacetal-pin",
    ),
    general(
        "propanal ethyl dithiohemiacetal",
        "CCC(S)SCC",
        "P-66.6.5.4",
        "functional-class-dithiohemiacetal-general",
    ),
    pin(
        "1-ethoxypropane-1-thiol",
        "CCC(S)OCC",
        "P-66.6.5.4",
        "substitutive-monothiohemiacetal-pin",
    ),
    general(
        "propanal O-ethyl monothiohemiacetal",
        "CCC(S)OCC",
        "P-66.6.5.4",
        "functional-class-monothiohemiacetal-general",
    ),
    pin(
        "1-(ethylsulfanyl)cyclopentane-1-selenol",
        "C1(CCCC1)([SeH])SCC",
        "P-66.6.5.4",
        "mixed-chalcogen-hemiketal-pin",
    ),
    general(
        "cyclopentanone S-ethyl selenothiohemiketal",
        "C1(CCCC1)([SeH])SCC",
        "P-66.6.5.4",
        "functional-class-selenothiohemiketal-general",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "3-oxobutyraldehyde",
    "2-butylprop-2-enal",
    "salicylaldehyde",
    "5-(hydroxymethyl)furfural",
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

pub(crate) fn p66_6_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}
pub(crate) fn name_p66_6_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}
pub(crate) fn name_p66_6_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-44/P-66.6.1: the migrated ordinary carbon-ring preferred domain
    // uses the same mapped parent/children as the public engine, before legacy
    // source rows and standalone complete-name generators. Other methods stay owned here.
    if kind == NameKind::Preferred && super::plan::ordinary_carbon_ring_domain(graph) {
        let facts = crate::chemistry::functional_occurrences(graph).map_err(invalid)?;
        if super::plan::principal_functional_class(graph, &facts) == Some("aldehydes") {
            if let Some(plan) = super::plan::plan_organic_graph(graph)?.and_then(|p| p.structure) {
                if matches!(
                    plan.parent_family(),
                    super::plan::ParentFamily::SaturatedCarbonRing
                        | super::plan::ParentFamily::BenzeneParent
                ) {
                    return plan.render();
                }
            }
        }
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if kind == NameKind::Systematic {
        // P-66.6.2/P-15.3.2.1: the same polycarbonic aldehyde-derived
        // anhydride graph may receive a multiplicative formaldehyde name.
        if let Some((name, units)) = generated_polycarbonic_formaldehyde_name(graph)? {
            return Ok(generated_polycarbonic_aldehyde_result(
                &name,
                units,
                NameKind::Systematic,
            ));
        }
    }
    if kind == NameKind::Preferred {
        // P-66.6.2/P-41/P-65.2.3: anhydride is senior to aldehyde and
        // ester. Count the carbonic/polycarbonic units between the two
        // terminal formic residues and name the higher compound class.
        if let Some((name, units)) = generated_polycarbonic_diformic_anhydride_name(graph)? {
            return Ok(generated_polycarbonic_aldehyde_result(
                &name,
                units,
                NameKind::Preferred,
            ));
        }
        // P-66.6.1.3/P-65.1.2.3: carboxylic acid is senior to aldehyde. If
        // both carbon atoms belong to the same unbranched parent, the
        // terminal CHO carbon is cited as a terminal oxo prefix on the acid.
        if let Some(name) = generated_terminal_oxo_alkanoic_acid_name(graph)? {
            return Ok(generated_terminal_oxo_acid_result(&name));
        }
        // P-66.6.1.3: if the aldehyde carbon cannot belong to the senior
        // cycloalkanecarboxylic-acid parent, cite CHO as `formyl` on the ring
        // and number from the ring carbon bearing the carboxylic acid group.
        if let Some(name) = generated_formyl_cycloalkane_carboxylic_acid_name(graph)? {
            return Ok(generated_formyl_ring_acid_result(&name));
        }
        // P-66.6.4/P-14/P-65.1.2.4: benzaldehyde remains the retained PIN
        // parent and its ring substituents are numbered and cited as
        // detachable prefixes.  The structural composer handles arbitrary
        // mixtures of the simple prefix classes implemented below.
        if let Some(name) = generated_substituted_benzaldehyde_name(graph)? {
            return Ok(generated_substituted_benzaldehyde_result(&name));
        }
        // P-66.6.4/P-22/P-65.1.2.4: the printed hydroxymethylfuran
        // carbaldehyde is an application of the same aldehyde-over-hydroxy
        // priority to a numbered heteroaromatic parent.  Derive the furan
        // orientation and every subordinate prefix from the graph.
        if let Some(name) = generated_substituted_furan_carbaldehyde_name(graph)? {
            return Ok(generated_substituted_furan_carbaldehyde_result(&name));
        }
        // P-66.6.1.1.3/P-21/P-68.3: CHO attached to a pnictogen parent
        // hydride keeps its carbon outside that parent and takes the
        // carbaldehyde suffix.  The printed phosphane case represents the
        // complete P/As/Sb/Bi vertical parent-hydride family.
        if let Some(name) = generated_pnictogen_carbaldehyde_name(graph)? {
            return Ok(generated_pnictogen_carbaldehyde_result(&name));
        }
        // P-66.6.4/P-29: an ether attached to an alkanal parent is cited
        // as an organyloxy prefix.  Detach and name the complete organyl
        // fragment through P-29 instead of limiting the rule to the printed
        // phenoxyacetaldehyde structure.
        if let Some(name) = generated_organyloxy_alkanal_name(graph)? {
            return Ok(generated_organyloxy_alkanal_result(&name));
        }
        // P-66.6.4/P-44.3: retain the longest carbon chain containing the
        // aldehyde carbon and cite a shorter terminal =CH2 branch as
        // methylidene.  The equality case is deliberately left to the
        // unsaturated-parent comparator rather than forced through this path.
        if let Some(name) = generated_methylidene_alkanal_name(graph)? {
            return Ok(generated_methylidene_alkanal_result(&name));
        }
        // P-66.6.3/Table 6.4/P-41: when a senior parent forces an
        // external H-C(=S/Se/Te)- group into prefix position, first select
        // and number the corresponding oxygen aldehyde parent, then replace
        // its `formyl` prefix by the preferred methanechalcogenoyl prefix.
        // Delegating the oxygen graph preserves every executable senior
        // parent instead of enumerating the two structures printed here.
        if let Some((name, chalcogen)) = generated_subordinate_chalcogen_aldehyde_name(graph)? {
            return Ok(generated_subordinate_chalcogen_aldehyde_result(
                &name, chalcogen,
            ));
        }
        // P-66.6.3/Table 6.4/P-66.6.4: an included-carbon =S/=Se/=Te
        // group subordinate to the aldehyde is cited as sulfanylidene,
        // selanylidene, or tellanylidene.  Normalize only that internal
        // group to =O so the complete aldehyde path retains parent choice,
        // numbering, and any chalcogen aldehyde suffix.
        if let Some((name, chalcogen)) = generated_subordinate_chalcogenylidene_name(graph)? {
            return Ok(generated_subordinate_chalcogenylidene_result(
                &name, chalcogen,
            ));
        }
        // P-66.6.3/Table 6.4: the preferred included-carbon prefixes are
        // the chalcogenylidene groups (=S/=Se/=Te), whereas an external
        // H-C(=X)- group uses the corresponding methanechalcogenoyl prefix.
        if let Some(name) = generated_chalcogen_aldehyde_prefix_name(graph)? {
            return Ok(generated_chalcogen_aldehyde_prefix_result(&name));
        }
        // P-66.6.5.1.2: a five-membered cyclic acetal is named as a
        // 1,3-dioxolane heterocycle. Generate the 2-(linear alkyl)
        // homologous family represented by the displayed 2-ethyl example.
        if let Some(name) = generated_2_alkyl_1_3_dioxolane_name(graph)? {
            return Ok(generated_cyclic_acetal_result(&name));
        }
        // P-66.6.5.3: the sulfur analogue shown by the source replaces one
        // ring oxygen of the cyclic acetal by sulfur and is named as the
        // 1,3-oxathiolane parent hydride. Generate its 2-(linear alkyl) family.
        if let Some(name) = generated_2_alkyl_1_3_oxathiolane_name(graph)? {
            return Ok(generated_cyclic_monothioacetal_result(&name));
        }
        // P-66.6.5.1.2/P-24 and P-66.6.5.3: an ethylene ketal of a simple
        // cycloalkanone is a spiro parent. Generate the directly evidenced
        // five-membered O,O and O,S/Se/Te heterocycle families.
        if let Some((name, pair)) = generated_cyclic_spiroketal_name(graph)? {
            return Ok(generated_cyclic_spiroketal_result(&name, pair));
        }
        // P-66.6.1.1.2: with more than two -CHO groups on an unbranched
        // alkane, the aldehyde carbons remain outside the parent and the
        // locanted multiplicative `carbaldehyde` suffix is used. Generate
        // every valence-valid distribution of 3-20 external aldehyde
        // carbons on an unbranched C1-C20 alkane parent.
        if let Some(name) = generated_unbranched_polycarbaldehyde_name(graph)? {
            return Ok(generated_polycarbaldehyde_result(&name));
        }
        // P-66.6.4/P-65.1.2.3: an aldehyde is senior to ketones in the same
        // unbranched parent, so every additional internal carbonyl is cited
        // by a locanted multiplicative `oxo` prefix on the alkanal parent.
        if let Some((parent_carbons, oxo_locants)) = classify_linear_polyoxo_aldehyde(graph) {
            let name = linear_polyoxo_aldehyde_name(parent_carbons, &oxo_locants);
            return Ok(generated_polyoxo_aldehyde_result(&name));
        }
        // P-66.6.4/P-63.1.2: an aldehyde is senior to hydroxy groups in the
        // selected unbranched chain, so all nonaldehydic OH groups are cited
        // by sorted locanted multiplicative `hydroxy` prefixes.
        if let Some((parent_carbons, hydroxy_locants)) = classify_linear_polyhydroxy_aldehyde(graph)
        {
            let name = linear_polyhydroxy_aldehyde_name(parent_carbons, &hydroxy_locants);
            return Ok(generated_polyhydroxy_aldehyde_result(&name));
        }
        // P-66.6.4/P-62.2: an aldehyde is senior to amine groups in the
        // selected unbranched chain, so primary NH2 groups are expressed
        // by sorted locanted amino/diamino/etc. prefixes.
        if let Some((parent_carbons, amino_locants)) = classify_linear_polyamino_aldehyde(graph) {
            let name = linear_polyamino_aldehyde_name(parent_carbons, &amino_locants);
            return Ok(generated_polyamino_aldehyde_result(&name));
        }
        // P-66.6.4/P-62.3: an aldehyde is senior to imine groups in the
        // selected unbranched chain, so internal C=NH units are expressed
        // by sorted locanted imino/diimino/etc. prefixes.
        if let Some((parent_carbons, imino_locants)) = classify_linear_polyimino_aldehyde(graph) {
            let name = linear_polyimino_aldehyde_name(parent_carbons, &imino_locants);
            return Ok(generated_polyimino_aldehyde_result(&name));
        }
        // P-66.6.4/P-65.1.2.3/P-63.1.2: when ketone carbonyls and hydroxy
        // groups coexist with a senior aldehyde, keep the same alkanal
        // parent and assemble both locanted prefix classes alphabetically.
        if let Some((parent_carbons, oxo_locants, hydroxy_locants)) =
            classify_linear_oxo_hydroxy_aldehyde(graph)
        {
            let name =
                linear_oxo_hydroxy_aldehyde_name(parent_carbons, &oxo_locants, &hydroxy_locants);
            return Ok(generated_oxo_hydroxy_aldehyde_result(&name));
        }
        // P-66.6.4: compose every implemented subordinate group class on
        // one alkanal parent. Complete amino, hydroxy, imino, and oxo prefix
        // components are cited alphabetically after their own locant rules.
        if let Some((parent_carbons, features)) = classify_linear_multifunctional_aldehyde(graph) {
            let name = linear_multifunctional_aldehyde_name(parent_carbons, &features);
            return Ok(generated_multifunctional_aldehyde_result(&name));
        }
        // P-66.6.1.1.1: the carbon of each terminal -CHO group belongs to
        // the unbranched alkane parent. Monoaldehydes use `al`; dialdehydes
        // use `dial`. P-66.6.1.2.1 retains formaldehyde and acetaldehyde as
        // the preferred names of the C1 and C2 monoaldehydes.
        for carbons in 1..ALKANE_ROOTS.len() {
            let candidate = linear_monoaldehyde_graph(carbons)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                let name = linear_monoaldehyde_name(carbons);
                return Ok(generated_aldehyde_result(&name, false));
            }
        }
        for carbons in 2..ALKANE_ROOTS.len() {
            let candidate = linear_dialdehyde_graph(carbons)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                let name = linear_dialdehyde_name(carbons);
                return Ok(generated_aldehyde_result(&name, true));
            }
        }
        // P-66.6.1.1.3: an aldehyde carbon attached to a ring is outside
        // the ring parent and therefore takes the `carbaldehyde` suffix.
        if let Some(name) = generated_cycloalkane_carbaldehyde_name(graph)? {
            return Ok(generated_ring_carbaldehyde_result(&name));
        }
        // P-66.6.3/Table 6.4: when the aldehydic carbon remains outside
        // a ring parent, oxygen replacement changes `carbaldehyde` to
        // carbothialdehyde/carboselenaldehyde/carbotelluraldehyde.
        if let Some((name, chalcogen)) = generated_cycloalkane_carbachalcogenaldehyde_name(graph)? {
            return Ok(generated_ring_carbachalcogenaldehyde_result(
                &name, chalcogen,
            ));
        }
        if let Some((name, chalcogen)) = generated_benzene_carbachalcogenaldehyde_name(graph)? {
            return Ok(generated_benzene_carbachalcogenaldehyde_result(
                &name, chalcogen,
            ));
        }
        // P-66.6.3/Table 6.4/P-66.6.4: oxygen replacement changes the
        // aldehyde suffix but does not discard the complete parent name or
        // its subordinate prefixes. Restore C=O, delegate that complete
        // aldehyde to the ordinary P-66.6 path, then replace only the final
        // `al`/`carbaldehyde` suffix.
        if let Some((name, chalcogen)) = generated_complete_chalcogen_aldehyde_name(graph)? {
            return Ok(generated_complete_chalcogen_aldehyde_result(
                &name, chalcogen,
            ));
        }
        // P-66.6.3/Table 6.4: replace aldehydic oxygen by S, Se, or Te
        // and use the systematic thial, selenal, or tellanal suffix. The
        // source expressly excludes retained aldehyde stems for these
        // chalcogen analogues.
        for chalcogen in ALDEHYDE_CHALCOGENS {
            for carbons in 1..ALKANE_ROOTS.len() {
                let candidate = linear_chalcogen_aldehyde_graph(carbons, chalcogen, false)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    let name = linear_chalcogen_aldehyde_name(carbons, chalcogen, false);
                    return Ok(generated_chalcogen_aldehyde_result(&name, chalcogen, false));
                }
            }
            for carbons in 2..ALKANE_ROOTS.len() {
                let candidate = linear_chalcogen_aldehyde_graph(carbons, chalcogen, true)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    let name = linear_chalcogen_aldehyde_name(carbons, chalcogen, true);
                    return Ok(generated_chalcogen_aldehyde_result(&name, chalcogen, true));
                }
            }
        }
        // P-66.6.5.1.1 method (1): recognize an acyclic terminal acetal
        // from its topology and name its two O/S/Se/Te-bound organyl groups
        // through P-29 as substituent prefixes on the saturated parent.
        if let Some(name) = generated_p29_acyclic_acetal_name(graph)? {
            return Ok(generated_acetal_result(&name));
        }
        // P-66.6.5.3: sulfur, selenium, tellurium, and mixed chalcogen
        // analogues use the same substitutive construction, replacing an
        // alkoxy term by alkylsulfanyl/selanyl/tellanyl as appropriate.
        if let Some((parent_carbons, first, second)) =
            classify_linear_acyclic_chalcogen_acetal(graph)
        {
            let name = linear_acyclic_chalcogen_acetal_name(parent_carbons, first, second);
            return Ok(generated_chalcogen_acetal_result(&name));
        }
        // P-66.6.5.1.1: the displayed cyclohexane-1,4-dione diketals have
        // two ring ketal centres. Merge identical alkoxy prefixes across
        // both centres and choose the orientation giving the cited prefix
        // the lower locants at the first point of difference.
        if let Some((first_center, second_center)) = classify_cyclohexane_1_4_diketal(graph) {
            let name = cyclohexane_1_4_diketal_name(first_center, second_center);
            return Ok(generated_cyclohexane_diketal_result(&name));
        }
        if let Some(name) = generated_p29_cycloalkane_acetal_name(graph)? {
            return Ok(generated_ring_p29_acetal_result(&name));
        }
        // P-66.6.5.1.1/P-66.6.5.3: for a ketal centre that is part of a
        // simple cycloalkane, retain the ring as parent, assign locant 1 to
        // the ketal carbon, and cite both O/S/Se/Te substituent prefixes.
        if let Some((ring_size, first, second)) = classify_cycloalkane_chalcogen_ketal(graph) {
            let name = cycloalkane_chalcogen_ketal_name(ring_size, first, second);
            return Ok(generated_ring_chalcogen_ketal_result(&name, first, second));
        }
        if let Some(name) = generated_p29_internal_acetal_name(graph)? {
            return Ok(generated_internal_p29_acetal_result(&name));
        }
        // P-66.6.5.1.1/P-66.6.5.3: ketals have two carbon branches at
        // the acetal carbon. Join both linear branches through that carbon
        // to obtain the parent chain, then choose the lower locant and cite
        // the two O/S/Se/Te substituent prefixes at that position.
        if let Some((parent_carbons, locant, first, second)) =
            classify_linear_internal_chalcogen_ketal(graph)
        {
            let name = linear_internal_chalcogen_ketal_name(parent_carbons, locant, first, second);
            return Ok(generated_internal_chalcogen_ketal_result(
                &name, first, second,
            ));
        }
        if let Some(name) = generated_p29_internal_hemiacetal_name(graph)? {
            return Ok(generated_internal_p29_hemiacetal_result(&name));
        }
        // P-66.6.5.2/P-66.6.5.4: an internal hemiketal joins the two
        // carbon branches through the functional centre. The branch that
        // retains hydrogen supplies the chalcogenol suffix at the computed
        // locant; the substituted branch supplies the detachable prefix.
        if let Some((parent_carbons, locant, hydroxy_chalcogen, substituent)) =
            classify_linear_internal_chalcogen_hemiketal(graph)
        {
            let name = linear_internal_chalcogen_hemiketal_name(
                parent_carbons,
                locant,
                hydroxy_chalcogen,
                substituent,
            );
            return Ok(generated_internal_chalcogen_hemiketal_result(
                &name,
                hydroxy_chalcogen,
                substituent,
            ));
        }
        if let Some(name) = generated_p29_cycloalkane_hemiacetal_name(graph)? {
            return Ok(generated_cycloalkane_p29_hemiacetal_result(&name));
        }
        // P-66.6.5.2/P-66.6.5.4: a simple cycloalkanone hemiketal keeps the
        // ring parent. Its hydrogen-bearing heteroatom supplies the suffix
        // at C-1 and the substituted heteroatom supplies the prefix at C-1.
        if let Some((ring_size, hydroxy_chalcogen, substituent)) =
            classify_cycloalkane_chalcogen_hemiketal(graph)
        {
            let name =
                cycloalkane_chalcogen_hemiketal_name(ring_size, hydroxy_chalcogen, substituent);
            return Ok(generated_ring_chalcogen_hemiketal_result(
                &name,
                hydroxy_chalcogen,
                substituent,
            ));
        }
        if let Some(name) = generated_p29_terminal_hemiacetal_name(graph)? {
            return Ok(generated_terminal_p29_hemiacetal_result(&name));
        }
        // P-66.6.5.4: in a chalcogen hemiacetal one of the two heteroatom
        // branches retains hydrogen and therefore supplies the senior
        // -ol/-thiol/-selenol/-tellurol suffix; the other is expressed as an
        // alkoxy, alkylsulfanyl, alkylselanyl, or alkyltellanyl prefix.
        if let Some((parent_carbons, hydroxy_chalcogen, substituent)) =
            classify_linear_acyclic_chalcogen_hemiacetal(graph)
        {
            let name = linear_acyclic_chalcogen_hemiacetal_name(
                parent_carbons,
                hydroxy_chalcogen,
                substituent,
            );
            return Ok(generated_chalcogen_hemiacetal_result(&name));
        }
        // P-66.6.5.2: a terminal hemiacetal has one hydroxy oxygen and one
        // O-alkyl group at C-1. Its PIN is the substitutive alkoxy derivative
        // of the corresponding alkan-1-ol.
        if let Some((parent_carbons, alkyl_carbons)) = classify_linear_acyclic_hemiacetal(graph) {
            let name = linear_acyclic_hemiacetal_name(parent_carbons, alkyl_carbons);
            return Ok(generated_hemiacetal_result(&name));
        }
    }
    Err(unsupported(
        "graph is outside the implemented P-66.6 source structures",
    ))
}

// P-66.6.3/Table6.4/P-66.6.4: interpreted oxide AST/site bindings
// are structural references only. Actual source atoms are replaced before
// optional preferred analysis, without generator acceptance of the input.
pub(crate) fn parse_mapped_ring_chalcogen_source(
    input: &crate::NameInput,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<crate::NameParseResult>, NamingFailure> {
    let Some((oxygen_name, chalcogen)) = oxygen_name_from_complete_chalcogen_name(&input.name)
    else {
        return Ok(None);
    };
    let Some(parsed) = super::organic_parser::parse_organic_name(&oxygen_name)? else {
        return Ok(None);
    };
    if !matches!(
        parsed.ast.principal,
        super::organic_parser::OrganicPrincipalAst::ExternalAldehyde { .. }
    ) || !super::plan::ordinary_carbon_ring_domain(&parsed.graph)
    {
        return Ok(None);
    }
    let Some(super::organic_parser::OrganicPrincipalGroupAtoms::Carbonyl { sites }) =
        &parsed.principal_group
    else {
        return Ok(None);
    };
    let facts = crate::chemistry::functional_occurrences(&parsed.graph).map_err(invalid)?;
    if super::plan::principal_functional_class(&parsed.graph, &facts) != Some("aldehydes")
        || facts
            .iter()
            .filter(|f| {
                matches!(f, crate::chemistry::FunctionalOccurrence::Carbonyl { .. })
                    && super::plan::classical_carbonyl_class(&parsed.graph, f) == Some("aldehydes")
            })
            .count()
            != sites.len()
    {
        return Ok(None);
    }
    let qualified = !parsed.ast.unqualified_syntax;
    let general = parsed.ast.general_form;
    let mut graph = parsed.graph.clone();
    for (_, oxygen) in sites {
        let atom = graph.atoms.iter_mut().find(|a| &a.id == oxygen).unwrap();
        if atom.atomic_number != 8 {
            return Err(invalid("mapped aldehyde reference site is not oxygen"));
        }
        atom.atomic_number = chalcogen_atomic_number(chalcogen);
    }
    graph.validate().map_err(invalid)?;
    let selected = name_p66_6_preferred(&graph);
    let designation = if !qualified {
        None
    } else if general {
        Some(super::general::NameDesignation::GeneralSystematic)
    } else if selected.as_ref().is_ok_and(|n| n.name == input.name) {
        Some(super::general::NameDesignation::Preferred)
    } else {
        None
    };
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(false),
        &selected,
        "P-66.6.3/Table6.4/P-14.3.3",
    );
    // P-12.4: valid source use survives unavailable PIN selection. This
    // property comes from grammar and the actual uniform replacement scope.
    if qualified {
        proof.supplied.general_use = Some(true);
    }
    let requirement = proof.supplied.check(input.kind);
    *evidence = Some(proof);
    requirement?;
    let (canonical_name, mut decisions, kind, mut warnings) = match selected {
        Ok(n) => (n.name, n.decisions, n.kind, n.warnings),
        Err(reason) => (
            input.name.clone(),
            vec![],
            NameKind::Systematic,
            vec![format!(
                "actual chalcogen aldehyde interpreted; preferred output unavailable: {reason:?}"
            )],
        ),
    };
    let mut trace=super::plan::decision("P-66.6.3","constructed actual uniform S/Se/Te external aldehyde sites from independent mapped source bindings before preferred analysis");
    trace.source_section = "P-66.6.3/Table 6.4".into();
    decisions.push(trace);
    if general {
        warnings.push("the supplied omitted-locant source is General; selected output qualification is separate".into());
    }
    Ok(Some(crate::NameParseResult {
        graph,
        canonical_name,
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings,
    }))
}

pub(crate) fn parse_p66_6(name: &str, kind: NameKind) -> Result<P666ParseResult, NamingFailure> {
    // P-66.6.3/P-14.3.3: this ordinary ring source has construction-
    // carried properties; a general oxide spelling cannot become a PIN merely
    // because a legacy replacement path requested Preferred during parsing.
    let mut source_evidence = None;
    if let Some(parsed) = parse_mapped_ring_chalcogen_source(
        &crate::NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        },
        &mut source_evidence,
    )? {
        return Ok(P666ParseResult {
            graph: parsed.graph,
            canonical_name: parsed.canonical_name,
            decisions: parsed.decisions,
            kind: parsed.kind,
        });
    }
    // P-66.6.1/P-12: actual external-aldehyde AST is shared with the
    // public interpreter. Optional PIN selection never supplies its graph.
    if matches!(kind, NameKind::Preferred | NameKind::Systematic)
        && (name.ends_with("carbaldehyde")
            || name.ends_with("benzaldehyde")
            || name.ends_with("phthalaldehyde"))
    {
        if let Some(parsed) = super::organic_parser::parse_organic_name(name)? {
            if matches!(
                parsed.ast.principal,
                super::organic_parser::OrganicPrincipalAst::ExternalAldehyde { .. }
            ) {
                let source = super::organic_parser::carbonyl_name_designation(name).flatten();
                let analysis = super::organic_parser::analyze_parsed_organic_name(name, parsed);
                if kind == NameKind::Preferred && analysis.input_is_preferred != Some(true)
                    || kind == NameKind::Systematic && source.is_none()
                {
                    return Err(unsupported(
                        "external aldehyde source does not satisfy requested qualification",
                    ));
                }
                let (canonical_name, decisions) = match analysis.preferred {
                    Ok(n) => (
                        if kind == NameKind::Systematic && analysis.parsed.ast.general_form {
                            name.into()
                        } else {
                            n.name
                        },
                        n.decisions,
                    ),
                    Err(_) => (name.into(), vec![]),
                };
                return Ok(P666ParseResult {
                    graph: analysis.parsed.graph,
                    canonical_name,
                    decisions,
                    kind,
                });
            }
        }
    }
    if p66_6_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.6"),
        });
    }
    if let Some((graph, units)) = parse_generated_polycarbonic_aldehyde_name(name, kind)? {
        let canonical_name = if kind == NameKind::Preferred {
            polycarbonic_diformic_anhydride_name(units)?
        } else {
            polycarbonic_formaldehyde_name(units)?
        };
        let named = generated_polycarbonic_aldehyde_result(&canonical_name, units, kind);
        return Ok(P666ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred {
        if let Some(graph) = parse_generated_terminal_oxo_alkanoic_acid_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_formyl_cycloalkane_carboxylic_acid_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_substituted_benzaldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_substituted_furan_carbaldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_pnictogen_carbaldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_organyloxy_alkanal_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_methylidene_alkanal_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_subordinate_chalcogen_aldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_subordinate_chalcogenylidene_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_chalcogen_aldehyde_prefix_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_2_alkyl_1_3_dioxolane_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_2_alkyl_1_3_oxathiolane_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_cyclic_spiroketal_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_unbranched_polycarbaldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, oxo_locants)) = parse_linear_polyoxo_aldehyde_name(name) {
            let graph = linear_polyoxo_aldehyde_graph(parent_carbons, &oxo_locants)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, hydroxy_locants)) =
            parse_linear_polyhydroxy_aldehyde_name(name)
        {
            let graph = linear_polyhydroxy_aldehyde_graph(parent_carbons, &hydroxy_locants)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, amino_locants)) = parse_linear_polyamino_aldehyde_name(name) {
            let graph = linear_polyamino_aldehyde_graph(parent_carbons, &amino_locants)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, imino_locants)) = parse_linear_polyimino_aldehyde_name(name) {
            let graph = linear_polyimino_aldehyde_graph(parent_carbons, &imino_locants)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, oxo_locants, hydroxy_locants)) =
            parse_linear_oxo_hydroxy_aldehyde_name(name)
        {
            let graph =
                linear_oxo_hydroxy_aldehyde_graph(parent_carbons, &oxo_locants, &hydroxy_locants)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, features)) = parse_linear_multifunctional_aldehyde_name(name) {
            let graph = linear_multifunctional_aldehyde_graph(parent_carbons, &features)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(carbons) = parse_linear_monoaldehyde_name(name) {
            let graph = linear_monoaldehyde_graph(carbons)?;
            let canonical_name = linear_monoaldehyde_name(carbons);
            let named = generated_aldehyde_result(&canonical_name, false);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(carbons) = parse_linear_dialdehyde_name(name) {
            let graph = linear_dialdehyde_graph(carbons)?;
            let canonical_name = linear_dialdehyde_name(carbons);
            let named = generated_aldehyde_result(&canonical_name, true);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((carbons, chalcogen, dialdehyde)) = parse_linear_chalcogen_aldehyde_name(name) {
            let graph = linear_chalcogen_aldehyde_graph(carbons, chalcogen, dialdehyde)?;
            let canonical_name = linear_chalcogen_aldehyde_name(carbons, chalcogen, dialdehyde);
            let named = generated_chalcogen_aldehyde_result(&canonical_name, chalcogen, dialdehyde);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_cycloalkane_carbaldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_cycloalkane_carbachalcogenaldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_benzene_carbachalcogenaldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_complete_chalcogen_aldehyde_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_p29_acyclic_acetal_name(name)? {
            let canonical_name = generated_p29_acyclic_acetal_name(&graph)?
                .ok_or_else(|| invalid("P-66.6.5 parsed acetal graph was not nameable"))?;
            let named = generated_acetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, first, second)) =
            parse_linear_acyclic_chalcogen_acetal_name(name)
        {
            let graph = linear_acyclic_chalcogen_acetal_graph(parent_carbons, first, second)?;
            let canonical_name =
                linear_acyclic_chalcogen_acetal_name(parent_carbons, first, second);
            let named = generated_chalcogen_acetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((first_center, second_center)) = parse_cyclohexane_1_4_diketal_name(name) {
            let graph = cyclohexane_1_4_diketal_graph(first_center, second_center)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_p29_cycloalkane_acetal_name(name)? {
            let canonical_name = generated_p29_cycloalkane_acetal_name(&graph)?
                .ok_or_else(|| invalid("P-66.6.5 parsed ring acetal graph was not nameable"))?;
            let named = generated_ring_p29_acetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((ring_size, first, second)) = parse_cycloalkane_chalcogen_ketal_name(name) {
            let graph = cycloalkane_chalcogen_ketal_graph(ring_size, first, second)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_p29_internal_acetal_name(name)? {
            let canonical_name = generated_p29_internal_acetal_name(&graph)?
                .ok_or_else(|| invalid("P-66.6.5 parsed internal acetal was not nameable"))?;
            let named = generated_internal_p29_acetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, locant, first, second)) =
            parse_linear_internal_chalcogen_ketal_name(name)
        {
            let graph =
                linear_internal_chalcogen_ketal_graph(parent_carbons, locant, first, second)?;
            let canonical_name =
                linear_internal_chalcogen_ketal_name(parent_carbons, locant, first, second);
            let named = generated_internal_chalcogen_ketal_result(&canonical_name, first, second);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_p29_internal_hemiacetal_name(name)? {
            let canonical_name = generated_p29_internal_hemiacetal_name(&graph)?
                .ok_or_else(|| invalid("P-66.6.5 parsed internal hemiketal was not nameable"))?;
            let named = generated_internal_p29_hemiacetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, locant, hydroxy_chalcogen, substituent)) =
            parse_linear_internal_chalcogen_hemiketal_name(name)
        {
            let graph = linear_internal_chalcogen_hemiketal_graph(
                parent_carbons,
                locant,
                hydroxy_chalcogen,
                substituent,
            )?;
            let canonical_name = linear_internal_chalcogen_hemiketal_name(
                parent_carbons,
                locant,
                hydroxy_chalcogen,
                substituent,
            );
            let named = generated_internal_chalcogen_hemiketal_result(
                &canonical_name,
                hydroxy_chalcogen,
                substituent,
            );
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_p29_cycloalkane_hemiacetal_name(name)? {
            let canonical_name = generated_p29_cycloalkane_hemiacetal_name(&graph)?
                .ok_or_else(|| invalid("P-66.6.5 parsed cyclic hemiketal was not nameable"))?;
            let named = generated_cycloalkane_p29_hemiacetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((ring_size, hydroxy_chalcogen, substituent)) =
            parse_cycloalkane_chalcogen_hemiketal_name(name)
        {
            let graph =
                cycloalkane_chalcogen_hemiketal_graph(ring_size, hydroxy_chalcogen, substituent)?;
            let named = name_with_kind(&graph, kind)?;
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_p29_terminal_hemiacetal_name(name)? {
            let canonical_name = generated_p29_terminal_hemiacetal_name(&graph)?
                .ok_or_else(|| invalid("P-66.6.5 parsed terminal hemiacetal was not nameable"))?;
            let named = generated_terminal_p29_hemiacetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, hydroxy_chalcogen, substituent)) =
            parse_linear_acyclic_chalcogen_hemiacetal_name(name)
        {
            let graph = linear_acyclic_chalcogen_hemiacetal_graph(
                parent_carbons,
                hydroxy_chalcogen,
                substituent,
            )?;
            let canonical_name = linear_acyclic_chalcogen_hemiacetal_name(
                parent_carbons,
                hydroxy_chalcogen,
                substituent,
            );
            let named = generated_chalcogen_hemiacetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((parent_carbons, alkyl_carbons)) = parse_linear_acyclic_hemiacetal_name(name) {
            let graph = linear_acyclic_hemiacetal_graph(parent_carbons, alkyl_carbons)?;
            let canonical_name = linear_acyclic_hemiacetal_name(parent_carbons, alkyl_carbons);
            let named = generated_hemiacetal_result(&canonical_name);
            return Ok(P666ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not in the implemented P-66.6 grammar"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P666ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn polycarbonic_parent_stem(units: usize) -> Option<&'static str> {
    match units {
        1 => Some("carbonic"),
        2 => Some("dicarbonic"),
        3 => Some("tricarbonic"),
        4 => Some("tetracarbonic"),
        _ => None,
    }
}

fn polycarbonic_diformic_anhydride_name(units: usize) -> Result<String, NamingFailure> {
    let parent = polycarbonic_parent_stem(units)
        .ok_or_else(|| unsupported("P-66.6.2 retained polycarbonic parent above four units"))?;
    Ok(format!("{parent} diformic dianhydride"))
}

fn polycarbonic_formaldehyde_name(units: usize) -> Result<String, NamingFailure> {
    let parent = polycarbonic_parent_stem(units)
        .ok_or_else(|| unsupported("P-66.6.2 retained polycarbonate parent above four units"))?;
    Ok(format!(
        "bis(oxomethyl) {}ate",
        parent
            .strip_suffix("ic")
            .expect("polycarbonic stem ends in ic")
    ))
}

fn polycarbonic_diformic_anhydride_graph(units: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.2/P-65.2.3: two terminal formyl carbons are linked through
    // the two acid OH sites of a retained carbonic/polycarbonic chain.
    if !(1..=4).contains(&units) {
        return Err(invalid("P-66.6.2 polycarbonic-unit count"));
    }
    let mut smiles = String::from("O=CO");
    for _ in 0..units {
        smiles.push_str("C(=O)O");
    }
    smiles.push_str("C=O");
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_polycarbonic_diformic_anhydride_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, usize)>, NamingFailure> {
    for units in 1..=4 {
        if graph
            .is_isomorphic_to(&polycarbonic_diformic_anhydride_graph(units)?)
            .map_err(invalid)?
        {
            return Ok(Some((polycarbonic_diformic_anhydride_name(units)?, units)));
        }
    }
    Ok(None)
}

fn generated_polycarbonic_formaldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, usize)>, NamingFailure> {
    for units in 1..=4 {
        if graph
            .is_isomorphic_to(&polycarbonic_diformic_anhydride_graph(units)?)
            .map_err(invalid)?
        {
            return Ok(Some((polycarbonic_formaldehyde_name(units)?, units)));
        }
    }
    Ok(None)
}

fn parse_generated_polycarbonic_aldehyde_name(
    name: &str,
    kind: NameKind,
) -> Result<Option<(ChemicalGraphV1, usize)>, NamingFailure> {
    for units in 1..=4 {
        let canonical = if kind == NameKind::Preferred {
            polycarbonic_diformic_anhydride_name(units)?
        } else {
            polycarbonic_formaldehyde_name(units)?
        };
        if name == canonical {
            return polycarbonic_diformic_anhydride_graph(units).map(|graph| Some((graph, units)));
        }
    }
    Ok(None)
}

fn generated_polycarbonic_aldehyde_result(
    name: &str,
    units: usize,
    kind: NameKind,
) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if kind == NameKind::Preferred {
                "en.iupac2013.p66.6.2.polycarbonic-diformic-dianhydride.generated"
            } else {
                "en.iupac2013.p66.6.2.multiplicative-formaldehyde.generated"
            }
            .into(),
            source_section: if kind == NameKind::Preferred {
                "P-66.6.2/P-41/P-65.2.3"
            } else {
                "P-66.6.2/P-15.3.2.1/P-65.2.3"
            }
            .into(),
            summary: if kind == NameKind::Preferred {
                format!("counted {units} retained carbonic/polycarbonic units between two terminal formic residues and selected the senior dianhydride class")
            } else {
                format!("counted {units} retained carbonic/polycarbonic units and applied the permitted multiplicative bis(oxomethyl) formaldehyde construction")
            },
        }],
        warnings: Vec::new(),
    }
}

fn terminal_oxo_alkanoic_acid_name(parent_carbons: usize) -> String {
    // P-66.6.1.3/P-65.1.2.3: number from the carboxylic acid carbon and
    // express the terminal aldehyde at the opposite end as an oxo prefix.
    format!(
        "{parent_carbons}-oxo{}anoic acid",
        ALKANE_ROOTS[parent_carbons]
    )
}

fn terminal_oxo_alkanoic_acid_graph(
    parent_carbons: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.1.3: both the COOH and CHO carbons belong to one C3-C20
    // unbranched parent chain; carboxylic acid supplies the suffix.
    if !(3..ALKANE_ROOTS.len()).contains(&parent_carbons) {
        return Err(invalid("P-66.6.1.3 terminal oxo acid chain length"));
    }
    crate::smiles::parse_smiles(&format!("O=C(O){}C=O", "C".repeat(parent_carbons - 2)))
        .map_err(invalid)
}

fn generated_terminal_oxo_alkanoic_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.1.3/P-65.1.2.3: recognize the directly generalized chain
    // topology and do not substitute the nonpreferred formyl-shorter-parent route.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&terminal_oxo_alkanoic_acid_graph(parent_carbons)?)
            .map_err(invalid)?
        {
            return Ok(Some(terminal_oxo_alkanoic_acid_name(parent_carbons)));
        }
    }
    Ok(None)
}

fn parse_generated_terminal_oxo_alkanoic_acid_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-66.6.1.3: accept only the preferred same-chain terminal oxo form.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        if name == terminal_oxo_alkanoic_acid_name(parent_carbons) {
            return terminal_oxo_alkanoic_acid_graph(parent_carbons).map(Some);
        }
    }
    Ok(None)
}

fn generated_terminal_oxo_acid_result(name: &str) -> NamingResult {
    // P-66.6.1.3/P-65.1.2.3: carboxylic acid controls the suffix and
    // numbering; the included terminal aldehyde becomes the oxo prefix.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.1.3.terminal-oxo-alkanoic-acid.generated".into(),
            source_section: "P-66.6.1.3/P-65.1.2.3".into(),
            summary: "selected the carboxylic acid suffix and its carbon as position 1, retained the terminal aldehyde carbon in the same parent chain, and cited it by a terminal oxo prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn formyl_cycloalkane_carboxylic_acid_name(ring_size: usize, formyl_locant: usize) -> String {
    // P-66.6.1.3: the ring carbon attached to COOH is position 1 and the
    // off-parent CHO group is cited by the preferred prefix `formyl`.
    format!(
        "{formyl_locant}-formylcyclo{}ane-1-carboxylic acid",
        ALKANE_ROOTS[ring_size]
    )
}

fn formyl_cycloalkane_carboxylic_acid_graph(
    ring_size: usize,
    formyl_locant: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.1.3: construct a simple carbon ring bearing COOH at position 1
    // and an external H-C(=O) group at its lowest equivalent ring locant.
    if !(3..ALKANE_ROOTS.len()).contains(&ring_size)
        || !(2..=(ring_size / 2 + 1)).contains(&formyl_locant)
    {
        return Err(invalid("P-66.6.1.3 formyl ring acid locant"));
    }
    let mut smiles = String::from("C1(C(=O)O)");
    for position in 2..=ring_size {
        if position == formyl_locant {
            smiles.push_str("C(C=O)");
        } else {
            smiles.push('C');
        }
    }
    smiles.push('1');
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_formyl_cycloalkane_carboxylic_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.1.3/P-44: recognize simple C3-C20 ring parents and select the
    // shortest ring direction from carboxy-bearing carbon 1 to the formyl site.
    for ring_size in 3..ALKANE_ROOTS.len() {
        for formyl_locant in 2..=ring_size / 2 + 1 {
            if graph
                .is_isomorphic_to(&formyl_cycloalkane_carboxylic_acid_graph(
                    ring_size,
                    formyl_locant,
                )?)
                .map_err(invalid)?
            {
                return Ok(Some(formyl_cycloalkane_carboxylic_acid_name(
                    ring_size,
                    formyl_locant,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_formyl_cycloalkane_carboxylic_acid_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-66.6.1.3: accept only the canonical lowest-locant simple-ring family.
    for ring_size in 3..ALKANE_ROOTS.len() {
        for formyl_locant in 2..=ring_size / 2 + 1 {
            if name == formyl_cycloalkane_carboxylic_acid_name(ring_size, formyl_locant) {
                return formyl_cycloalkane_carboxylic_acid_graph(ring_size, formyl_locant)
                    .map(Some);
            }
        }
    }
    Ok(None)
}

fn generated_formyl_ring_acid_result(name: &str) -> NamingResult {
    // P-66.6.1.3/P-44: the cycloalkanecarboxylic acid is the senior parent;
    // the external aldehyde is therefore the preferred formyl prefix.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.1.3.formyl-cycloalkane-carboxylic-acid.generated".into(),
            source_section: "P-66.6.1.3/P-44".into(),
            summary: "selected the cycloalkanecarboxylic acid parent, numbered its attachment carbon as 1, chose the shortest ring direction, and cited the external aldehyde as formyl".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_polyoxo_aldehyde_name(parent_carbons: usize, oxo_locants: &[usize]) -> String {
    // P-66.6.4/P-65.1.2.3: aldehyde supplies the `anal` suffix and every
    // internal ketone carbonyl is expressed by a locanted oxo prefix.
    let locants = oxo_locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let multiplier = if oxo_locants.len() == 1 {
        ""
    } else {
        MULTIPLIERS[oxo_locants.len()]
    };
    format!(
        "{locants}-{multiplier}oxo{}anal",
        ALKANE_ROOTS[parent_carbons]
    )
}

fn linear_polyoxo_aldehyde_graph(
    parent_carbons: usize,
    oxo_locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.4: construct one terminal aldehyde at parent position 1 and
    // one or more internal ketone carbonyls at the stated positions.
    if !(3..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || oxo_locants.is_empty()
        || oxo_locants.len() >= MULTIPLIERS.len()
        || oxo_locants.windows(2).any(|pair| pair[0] >= pair[1])
        || oxo_locants
            .iter()
            .any(|locant| !(2..parent_carbons).contains(locant))
    {
        return Err(invalid("P-66.6.4 linear polyoxo aldehyde locants"));
    }
    let mut smiles = String::from("O=C");
    for position in 2..=parent_carbons {
        if oxo_locants.contains(&position) {
            smiles.push_str("C(=O)");
        } else {
            smiles.push('C');
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_polyoxo_aldehyde_name(name: &str) -> Option<(usize, Vec<usize>)> {
    // P-66.6.4/P-65.1.2.3: parse the canonical locant list and verify its
    // multiplicative prefix rather than accepting an unlocanted oxo form.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        let parent = format!("{}anal", ALKANE_ROOTS[parent_carbons]);
        let Some(prefix) = name
            .strip_suffix(&parent)
            .and_then(|prefix| prefix.strip_suffix("oxo"))
        else {
            continue;
        };
        for count in 1..parent_carbons - 1 {
            let locant_text = if count == 1 {
                prefix.strip_suffix('-')
            } else {
                prefix
                    .strip_suffix(MULTIPLIERS[count])
                    .and_then(|prefix| prefix.strip_suffix('-'))
            };
            let Some(locant_text) = locant_text else {
                continue;
            };
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .ok()?;
            if locants.len() == count
                && locants.windows(2).all(|pair| pair[0] < pair[1])
                && locants
                    .iter()
                    .all(|locant| (2..parent_carbons).contains(locant))
                && name == linear_polyoxo_aldehyde_name(parent_carbons, &locants)
            {
                return Some((parent_carbons, locants));
            }
        }
    }
    None
}

fn classify_linear_polyoxo_aldehyde(graph: &ChemicalGraphV1) -> Option<(usize, Vec<usize>)> {
    // P-66.6.4: recognize an unbranched carbon chain with one terminal
    // aldehydic C=O and at least one additional internal ketonic C=O.
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 8)
        })
    {
        return None;
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut carbon_neighbors = vec![Vec::new(); graph.atoms.len()];
    let mut carbonyl_oxygen = vec![None; graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        match (
            graph.atoms[left].atomic_number,
            graph.atoms[right].atomic_number,
            bond.kind,
        ) {
            (6, 6, BondKind::Single) => {
                carbon_neighbors[left].push(right);
                carbon_neighbors[right].push(left);
            }
            (6, 8, BondKind::Double) if carbonyl_oxygen[left].is_none() => {
                carbonyl_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Double) if carbonyl_oxygen[right].is_none() => {
                carbonyl_oxygen[right] = Some(left);
            }
            _ => return None,
        }
    }
    let aldehyde_carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && carbonyl_oxygen[*index].is_some()
                && carbon_neighbors[*index].len() == 1
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    if aldehyde_carbons.len() != 1 {
        return None;
    }
    let mut previous = None;
    let mut current = aldehyde_carbons[0];
    let mut chain = Vec::new();
    loop {
        chain.push(current);
        let next = carbon_neighbors[current]
            .iter()
            .copied()
            .filter(|neighbor| Some(*neighbor) != previous)
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [only] => {
                previous = Some(current);
                current = *only;
            }
            _ => return None,
        }
    }
    let carbon_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    if chain.len() != carbon_count || !(3..ALKANE_ROOTS.len()).contains(&chain.len()) {
        return None;
    }
    let mut oxo_locants = Vec::new();
    let mut covered = chain.iter().copied().collect::<HashSet<_>>();
    for (offset, carbon) in chain.iter().copied().enumerate() {
        if let Some(oxygen) = carbonyl_oxygen[carbon] {
            covered.insert(oxygen);
            let locant = offset + 1;
            if locant > 1 {
                if locant == chain.len() || graph.atoms[carbon].implicit_hydrogens != 0 {
                    return None;
                }
                oxo_locants.push(locant);
            }
        }
    }
    if oxo_locants.is_empty() || covered.len() != graph.atoms.len() {
        return None;
    }
    Some((chain.len(), oxo_locants))
}

fn generated_polyoxo_aldehyde_result(name: &str) -> NamingResult {
    // P-66.6.4/P-65.1.2.3: the aldehyde remains the principal suffix and
    // all ketones on the selected chain are subordinate oxo prefixes.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.linear-polyoxo-aldehyde.generated".into(),
            source_section: "P-66.6.4/P-65.1.2.3".into(),
            summary: "selected the terminal aldehyde as the principal suffix and expressed every additional internal ketone carbonyl by a locanted multiplicative oxo prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_polyhydroxy_aldehyde_name(parent_carbons: usize, hydroxy_locants: &[usize]) -> String {
    // P-66.6.4/P-63.1.2: retain the aldehyde `anal` suffix and render every
    // other OH group with one sorted locant list and a hydroxy multiplier.
    let locants = hydroxy_locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let multiplier = if hydroxy_locants.len() == 1 {
        ""
    } else {
        MULTIPLIERS[hydroxy_locants.len()]
    };
    format!(
        "{locants}-{multiplier}hydroxy{}anal",
        ALKANE_ROOTS[parent_carbons]
    )
}

fn linear_polyhydroxy_aldehyde_graph(
    parent_carbons: usize,
    hydroxy_locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.4: construct one terminal aldehyde at position 1 and one or
    // more single-bonded hydroxy groups at the remaining parent positions.
    if !(2..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || hydroxy_locants.is_empty()
        || hydroxy_locants.len() >= MULTIPLIERS.len()
        || hydroxy_locants.windows(2).any(|pair| pair[0] >= pair[1])
        || hydroxy_locants
            .iter()
            .any(|locant| !(2..=parent_carbons).contains(locant))
    {
        return Err(invalid("P-66.6.4 linear polyhydroxy aldehyde locants"));
    }
    let mut smiles = String::from("O=C");
    for position in 2..=parent_carbons {
        if hydroxy_locants.contains(&position) {
            smiles.push_str("C(O)");
        } else {
            smiles.push('C');
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_polyhydroxy_aldehyde_name(name: &str) -> Option<(usize, Vec<usize>)> {
    // P-66.6.4/P-63.1.2: require explicit locants and the multiplier that
    // agrees with the number of hydroxy positions.
    for parent_carbons in 2..ALKANE_ROOTS.len() {
        let parent = format!("{}anal", ALKANE_ROOTS[parent_carbons]);
        let Some(prefix) = name
            .strip_suffix(&parent)
            .and_then(|prefix| prefix.strip_suffix("hydroxy"))
        else {
            continue;
        };
        for count in 1..parent_carbons {
            let locant_text = if count == 1 {
                prefix.strip_suffix('-')
            } else {
                prefix
                    .strip_suffix(MULTIPLIERS[count])
                    .and_then(|prefix| prefix.strip_suffix('-'))
            };
            let Some(locant_text) = locant_text else {
                continue;
            };
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .ok()?;
            if locants.len() == count
                && locants.windows(2).all(|pair| pair[0] < pair[1])
                && locants
                    .iter()
                    .all(|locant| (2..=parent_carbons).contains(locant))
                && name == linear_polyhydroxy_aldehyde_name(parent_carbons, &locants)
            {
                return Some((parent_carbons, locants));
            }
        }
    }
    None
}

fn classify_linear_polyhydroxy_aldehyde(graph: &ChemicalGraphV1) -> Option<(usize, Vec<usize>)> {
    // P-66.6.4: recognize an unbranched carbon chain with one terminal
    // aldehyde and at least one nonaldehydic, hydrogen-bearing oxygen branch.
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 8)
        })
    {
        return None;
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut carbon_neighbors = vec![Vec::new(); graph.atoms.len()];
    let mut carbonyl_oxygen = vec![None; graph.atoms.len()];
    let mut hydroxy_oxygen = vec![None; graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        match (
            graph.atoms[left].atomic_number,
            graph.atoms[right].atomic_number,
            bond.kind,
        ) {
            (6, 6, BondKind::Single) => {
                carbon_neighbors[left].push(right);
                carbon_neighbors[right].push(left);
            }
            (6, 8, BondKind::Double) if carbonyl_oxygen[left].is_none() => {
                carbonyl_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Double) if carbonyl_oxygen[right].is_none() => {
                carbonyl_oxygen[right] = Some(left);
            }
            (6, 8, BondKind::Single)
                if hydroxy_oxygen[left].is_none() && graph.atoms[right].implicit_hydrogens == 1 =>
            {
                hydroxy_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Single)
                if hydroxy_oxygen[right].is_none() && graph.atoms[left].implicit_hydrogens == 1 =>
            {
                hydroxy_oxygen[right] = Some(left);
            }
            _ => return None,
        }
    }
    let aldehyde_carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && carbonyl_oxygen[*index].is_some()
                && carbon_neighbors[*index].len() == 1
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    if aldehyde_carbons.len() != 1 {
        return None;
    }
    let mut previous = None;
    let mut current = aldehyde_carbons[0];
    let mut chain = Vec::new();
    loop {
        chain.push(current);
        let next = carbon_neighbors[current]
            .iter()
            .copied()
            .filter(|neighbor| Some(*neighbor) != previous)
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [only] => {
                previous = Some(current);
                current = *only;
            }
            _ => return None,
        }
    }
    let carbon_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    if chain.len() != carbon_count || !(2..ALKANE_ROOTS.len()).contains(&chain.len()) {
        return None;
    }
    let mut hydroxy_locants = Vec::new();
    let mut covered = chain.iter().copied().collect::<HashSet<_>>();
    for (offset, carbon) in chain.iter().copied().enumerate() {
        if offset > 0 && carbonyl_oxygen[carbon].is_some() {
            return None;
        }
        if let Some(oxygen) = carbonyl_oxygen[carbon] {
            covered.insert(oxygen);
        }
        if let Some(oxygen) = hydroxy_oxygen[carbon] {
            if offset == 0 {
                return None;
            }
            covered.insert(oxygen);
            hydroxy_locants.push(offset + 1);
        }
    }
    if hydroxy_locants.is_empty() || covered.len() != graph.atoms.len() {
        return None;
    }
    Some((chain.len(), hydroxy_locants))
}

fn generated_polyhydroxy_aldehyde_result(name: &str) -> NamingResult {
    // P-66.6.4/P-63.1.2: aldehyde supplies the principal suffix while all
    // hydroxy groups on the selected chain are subordinate prefixes.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.linear-polyhydroxy-aldehyde.generated".into(),
            source_section: "P-66.6.4/P-63.1.2".into(),
            summary: "selected the terminal aldehyde as the principal suffix and expressed every remaining hydroxy group by a sorted locanted multiplicative prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_polyamino_aldehyde_name(parent_carbons: usize, amino_locants: &[usize]) -> String {
    // P-66.6.4/P-62.2: retain the aldehyde suffix and cite every primary
    // amino group with its sorted locant set and simple multiplicative prefix.
    format!(
        "{}{}anal",
        locanted_multiplicative_prefix(amino_locants, "amino"),
        ALKANE_ROOTS[parent_carbons]
    )
}

fn linear_polyamino_aldehyde_graph(
    parent_carbons: usize,
    amino_locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.4: construct one terminal aldehyde and one or more
    // hydrogen-bearing primary amino substituents on its unbranched chain.
    if !(2..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || amino_locants.is_empty()
        || amino_locants.windows(2).any(|pair| pair[0] >= pair[1])
        || amino_locants
            .iter()
            .any(|locant| !(2..=parent_carbons).contains(locant))
    {
        return Err(invalid("P-66.6.4 linear polyamino aldehyde locants"));
    }
    let mut smiles = String::from("O=C");
    for position in 2..=parent_carbons {
        if amino_locants.contains(&position) {
            smiles.push_str("C(N)");
        } else {
            smiles.push('C');
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_polyamino_aldehyde_name(name: &str) -> Option<(usize, Vec<usize>)> {
    // P-66.6.4/P-62.2: accept only a locanted amino prefix whose multiplier
    // agrees with the number of primary amino positions.
    for parent_carbons in 2..ALKANE_ROOTS.len() {
        let parent = format!("{}anal", ALKANE_ROOTS[parent_carbons]);
        let Some(component) = name.strip_suffix(&parent) else {
            continue;
        };
        let amino_locants =
            parse_locanted_multiplicative_prefix(component, "amino", parent_carbons)?;
        if name == linear_polyamino_aldehyde_name(parent_carbons, &amino_locants) {
            return Some((parent_carbons, amino_locants));
        }
    }
    None
}

fn classify_linear_polyamino_aldehyde(graph: &ChemicalGraphV1) -> Option<(usize, Vec<usize>)> {
    // P-66.6.4: recognize one unbranched alkanal chain with at least one
    // neutral, singly carbon-bound NH2 group and no competing functionality.
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 7 | 8)
        })
    {
        return None;
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut carbon_neighbors = vec![Vec::new(); graph.atoms.len()];
    let mut carbonyl_oxygen = vec![None; graph.atoms.len()];
    let mut amino_nitrogen = vec![None; graph.atoms.len()];
    let mut atom_degrees = vec![0usize; graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        atom_degrees[left] += 1;
        atom_degrees[right] += 1;
        match (
            graph.atoms[left].atomic_number,
            graph.atoms[right].atomic_number,
            bond.kind,
        ) {
            (6, 6, BondKind::Single) => {
                carbon_neighbors[left].push(right);
                carbon_neighbors[right].push(left);
            }
            (6, 8, BondKind::Double) if carbonyl_oxygen[left].is_none() => {
                carbonyl_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Double) if carbonyl_oxygen[right].is_none() => {
                carbonyl_oxygen[right] = Some(left);
            }
            (6, 7, BondKind::Single)
                if amino_nitrogen[left].is_none() && graph.atoms[right].implicit_hydrogens == 2 =>
            {
                amino_nitrogen[left] = Some(right);
            }
            (7, 6, BondKind::Single)
                if amino_nitrogen[right].is_none() && graph.atoms[left].implicit_hydrogens == 2 =>
            {
                amino_nitrogen[right] = Some(left);
            }
            _ => return None,
        }
    }
    let aldehyde_carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && carbonyl_oxygen[*index].is_some()
                && carbon_neighbors[*index].len() == 1
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    if aldehyde_carbons.len() != 1 {
        return None;
    }
    let mut previous = None;
    let mut current = aldehyde_carbons[0];
    let mut chain = Vec::new();
    loop {
        chain.push(current);
        let next = carbon_neighbors[current]
            .iter()
            .copied()
            .filter(|neighbor| Some(*neighbor) != previous)
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [only] => {
                previous = Some(current);
                current = *only;
            }
            _ => return None,
        }
    }
    let carbon_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    if chain.len() != carbon_count || !(2..ALKANE_ROOTS.len()).contains(&chain.len()) {
        return None;
    }
    let mut amino_locants = Vec::new();
    let mut covered = chain.iter().copied().collect::<HashSet<_>>();
    for (offset, carbon) in chain.iter().copied().enumerate() {
        if offset > 0 && carbonyl_oxygen[carbon].is_some() {
            return None;
        }
        if let Some(oxygen) = carbonyl_oxygen[carbon] {
            covered.insert(oxygen);
        }
        if let Some(nitrogen) = amino_nitrogen[carbon] {
            if offset == 0 || atom_degrees[nitrogen] != 1 {
                return None;
            }
            covered.insert(nitrogen);
            amino_locants.push(offset + 1);
        }
    }
    if amino_locants.is_empty() || covered.len() != graph.atoms.len() {
        return None;
    }
    Some((chain.len(), amino_locants))
}

fn generated_polyamino_aldehyde_result(name: &str) -> NamingResult {
    // P-66.6.4/P-62.2: aldehyde supplies the principal suffix and primary
    // amino groups on the selected chain are subordinate prefixes.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.linear-polyamino-aldehyde.generated".into(),
            source_section: "P-66.6.4/P-62.2".into(),
            summary: "selected the terminal aldehyde as the principal suffix and expressed every neutral primary amino group by a sorted locanted multiplicative prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_polyimino_aldehyde_name(parent_carbons: usize, imino_locants: &[usize]) -> String {
    // P-66.6.4/P-62.3: retain the aldehyde suffix and cite every internal
    // C=NH group with its sorted locant set and simple multiplicative prefix.
    format!(
        "{}{}anal",
        locanted_multiplicative_prefix(imino_locants, "imino"),
        ALKANE_ROOTS[parent_carbons]
    )
}

fn linear_polyimino_aldehyde_graph(
    parent_carbons: usize,
    imino_locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.4/P-62.3: construct one terminal aldehyde and one or more
    // internal, hydrogen-bearing imine nitrogen double bonds.
    if !(3..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || imino_locants.is_empty()
        || imino_locants.windows(2).any(|pair| pair[0] >= pair[1])
        || imino_locants
            .iter()
            .any(|locant| !(2..parent_carbons).contains(locant))
    {
        return Err(invalid("P-66.6.4 linear polyimino aldehyde locants"));
    }
    let mut smiles = String::from("O=C");
    for position in 2..=parent_carbons {
        if imino_locants.contains(&position) {
            smiles.push_str("C(=N)");
        } else {
            smiles.push('C');
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_polyimino_aldehyde_name(name: &str) -> Option<(usize, Vec<usize>)> {
    // P-66.6.4/P-62.3: accept only a locanted imino prefix whose multiplier
    // agrees with the number of internal C=NH positions.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        let parent = format!("{}anal", ALKANE_ROOTS[parent_carbons]);
        let Some(component) = name.strip_suffix(&parent) else {
            continue;
        };
        let imino_locants =
            parse_locanted_multiplicative_prefix(component, "imino", parent_carbons - 1)?;
        if name == linear_polyimino_aldehyde_name(parent_carbons, &imino_locants) {
            return Some((parent_carbons, imino_locants));
        }
    }
    None
}

fn classify_linear_polyimino_aldehyde(graph: &ChemicalGraphV1) -> Option<(usize, Vec<usize>)> {
    // P-66.6.4/P-62.3: recognize one unbranched alkanal chain with at least
    // one neutral, hydrogen-bearing internal C=NH unit.
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 7 | 8)
        })
    {
        return None;
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut carbon_neighbors = vec![Vec::new(); graph.atoms.len()];
    let mut carbonyl_oxygen = vec![None; graph.atoms.len()];
    let mut imino_nitrogen = vec![None; graph.atoms.len()];
    let mut atom_degrees = vec![0usize; graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        atom_degrees[left] += 1;
        atom_degrees[right] += 1;
        match (
            graph.atoms[left].atomic_number,
            graph.atoms[right].atomic_number,
            bond.kind,
        ) {
            (6, 6, BondKind::Single) => {
                carbon_neighbors[left].push(right);
                carbon_neighbors[right].push(left);
            }
            (6, 8, BondKind::Double) if carbonyl_oxygen[left].is_none() => {
                carbonyl_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Double) if carbonyl_oxygen[right].is_none() => {
                carbonyl_oxygen[right] = Some(left);
            }
            (6, 7, BondKind::Double)
                if imino_nitrogen[left].is_none() && graph.atoms[right].implicit_hydrogens == 1 =>
            {
                imino_nitrogen[left] = Some(right);
            }
            (7, 6, BondKind::Double)
                if imino_nitrogen[right].is_none() && graph.atoms[left].implicit_hydrogens == 1 =>
            {
                imino_nitrogen[right] = Some(left);
            }
            _ => return None,
        }
    }
    let aldehyde_carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && carbonyl_oxygen[*index].is_some()
                && carbon_neighbors[*index].len() == 1
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    if aldehyde_carbons.len() != 1 {
        return None;
    }
    let mut previous = None;
    let mut current = aldehyde_carbons[0];
    let mut chain = Vec::new();
    loop {
        chain.push(current);
        let next = carbon_neighbors[current]
            .iter()
            .copied()
            .filter(|neighbor| Some(*neighbor) != previous)
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [only] => {
                previous = Some(current);
                current = *only;
            }
            _ => return None,
        }
    }
    let carbon_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    if chain.len() != carbon_count || !(3..ALKANE_ROOTS.len()).contains(&chain.len()) {
        return None;
    }
    let mut imino_locants = Vec::new();
    let mut covered = chain.iter().copied().collect::<HashSet<_>>();
    for (offset, carbon) in chain.iter().copied().enumerate() {
        let locant = offset + 1;
        if locant > 1 && carbonyl_oxygen[carbon].is_some() {
            return None;
        }
        if let Some(oxygen) = carbonyl_oxygen[carbon] {
            covered.insert(oxygen);
        }
        if let Some(nitrogen) = imino_nitrogen[carbon] {
            if locant == 1 || locant == chain.len() || atom_degrees[nitrogen] != 1 {
                return None;
            }
            covered.insert(nitrogen);
            imino_locants.push(locant);
        }
    }
    if imino_locants.is_empty() || covered.len() != graph.atoms.len() {
        return None;
    }
    Some((chain.len(), imino_locants))
}

fn generated_polyimino_aldehyde_result(name: &str) -> NamingResult {
    // P-66.6.4/P-62.3: aldehyde supplies the principal suffix and internal
    // C=NH groups on the selected chain are subordinate imino prefixes.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.linear-polyimino-aldehyde.generated".into(),
            source_section: "P-66.6.4/P-62.3".into(),
            summary: "selected the terminal aldehyde as the principal suffix and expressed every neutral hydrogen-bearing internal imine group by a sorted locanted multiplicative imino prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn locanted_multiplicative_prefix(locants: &[usize], term: &str) -> String {
    let locants_text = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let multiplier = if locants.len() == 1 {
        ""
    } else {
        MULTIPLIERS[locants.len()]
    };
    format!("{locants_text}-{multiplier}{term}")
}

fn parse_locanted_multiplicative_prefix(
    component: &str,
    term: &str,
    maximum_locant: usize,
) -> Option<Vec<usize>> {
    // P-14.4/P-16.3: a locanted repeated prefix must carry the multiplier
    // matching its sorted, nonduplicated locant count.
    for count in 1..=maximum_locant {
        let suffix = format!(
            "-{}{}",
            if count == 1 { "" } else { MULTIPLIERS[count] },
            term
        );
        let Some(locant_text) = component.strip_suffix(&suffix) else {
            continue;
        };
        let locants = locant_text
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        if locants.len() == count
            && locants.windows(2).all(|pair| pair[0] < pair[1])
            && locants
                .iter()
                .all(|locant| (2..=maximum_locant).contains(locant))
        {
            return Some(locants);
        }
    }
    None
}

fn linear_oxo_hydroxy_aldehyde_name(
    parent_carbons: usize,
    oxo_locants: &[usize],
    hydroxy_locants: &[usize],
) -> String {
    // P-66.6.4/P-16.3: hydroxy is cited before oxo alphabetically; each
    // prefix class retains its own locant set and multiplicative prefix.
    format!(
        "{}-{}{}anal",
        locanted_multiplicative_prefix(hydroxy_locants, "hydroxy"),
        locanted_multiplicative_prefix(oxo_locants, "oxo"),
        ALKANE_ROOTS[parent_carbons]
    )
}

fn linear_oxo_hydroxy_aldehyde_graph(
    parent_carbons: usize,
    oxo_locants: &[usize],
    hydroxy_locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.4: construct one terminal aldehyde plus disjoint internal
    // ketone and nonaldehydic hydroxy positions on one unbranched chain.
    if !(3..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || oxo_locants.is_empty()
        || hydroxy_locants.is_empty()
        || oxo_locants.windows(2).any(|pair| pair[0] >= pair[1])
        || hydroxy_locants.windows(2).any(|pair| pair[0] >= pair[1])
        || oxo_locants
            .iter()
            .any(|locant| !(2..parent_carbons).contains(locant))
        || hydroxy_locants
            .iter()
            .any(|locant| !(2..=parent_carbons).contains(locant))
        || oxo_locants
            .iter()
            .any(|locant| hydroxy_locants.contains(locant))
    {
        return Err(invalid("P-66.6.4 oxo-hydroxy aldehyde locants"));
    }
    let mut smiles = String::from("O=C");
    for position in 2..=parent_carbons {
        if oxo_locants.contains(&position) {
            smiles.push_str("C(=O)");
        } else if hydroxy_locants.contains(&position) {
            smiles.push_str("C(O)");
        } else {
            smiles.push('C');
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_oxo_hydroxy_aldehyde_name(name: &str) -> Option<(usize, Vec<usize>, Vec<usize>)> {
    // P-66.6.4/P-16.3: require the canonical hydroxy-before-oxo order and
    // validate both independent multiplicative locant components.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        let parent = format!("{}anal", ALKANE_ROOTS[parent_carbons]);
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        let marker = "hydroxy-";
        let Some(boundary) = prefix.find(marker) else {
            continue;
        };
        let hydroxy_end = boundary + "hydroxy".len();
        let hydroxy_component = &prefix[..hydroxy_end];
        let oxo_component = &prefix[hydroxy_end + 1..];
        let hydroxy_locants =
            parse_locanted_multiplicative_prefix(hydroxy_component, "hydroxy", parent_carbons)?;
        let oxo_locants =
            parse_locanted_multiplicative_prefix(oxo_component, "oxo", parent_carbons - 1)?;
        if oxo_locants
            .iter()
            .any(|locant| hydroxy_locants.contains(locant))
        {
            continue;
        }
        if name == linear_oxo_hydroxy_aldehyde_name(parent_carbons, &oxo_locants, &hydroxy_locants)
        {
            return Some((parent_carbons, oxo_locants, hydroxy_locants));
        }
    }
    None
}

fn classify_linear_oxo_hydroxy_aldehyde(
    graph: &ChemicalGraphV1,
) -> Option<(usize, Vec<usize>, Vec<usize>)> {
    // P-66.6.4: recognize a single unbranched chain carrying one terminal
    // aldehyde, at least one internal ketone, and at least one other OH group.
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 8)
        })
    {
        return None;
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut carbon_neighbors = vec![Vec::new(); graph.atoms.len()];
    let mut carbonyl_oxygen = vec![None; graph.atoms.len()];
    let mut hydroxy_oxygen = vec![None; graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        match (
            graph.atoms[left].atomic_number,
            graph.atoms[right].atomic_number,
            bond.kind,
        ) {
            (6, 6, BondKind::Single) => {
                carbon_neighbors[left].push(right);
                carbon_neighbors[right].push(left);
            }
            (6, 8, BondKind::Double) if carbonyl_oxygen[left].is_none() => {
                carbonyl_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Double) if carbonyl_oxygen[right].is_none() => {
                carbonyl_oxygen[right] = Some(left);
            }
            (6, 8, BondKind::Single)
                if hydroxy_oxygen[left].is_none() && graph.atoms[right].implicit_hydrogens == 1 =>
            {
                hydroxy_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Single)
                if hydroxy_oxygen[right].is_none() && graph.atoms[left].implicit_hydrogens == 1 =>
            {
                hydroxy_oxygen[right] = Some(left);
            }
            _ => return None,
        }
    }
    let aldehyde_carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && carbonyl_oxygen[*index].is_some()
                && carbon_neighbors[*index].len() == 1
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    if aldehyde_carbons.len() != 1 {
        return None;
    }
    let mut previous = None;
    let mut current = aldehyde_carbons[0];
    let mut chain = Vec::new();
    loop {
        chain.push(current);
        let next = carbon_neighbors[current]
            .iter()
            .copied()
            .filter(|neighbor| Some(*neighbor) != previous)
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [only] => {
                previous = Some(current);
                current = *only;
            }
            _ => return None,
        }
    }
    let carbon_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    if chain.len() != carbon_count || !(3..ALKANE_ROOTS.len()).contains(&chain.len()) {
        return None;
    }
    let mut oxo_locants = Vec::new();
    let mut hydroxy_locants = Vec::new();
    let mut covered = chain.iter().copied().collect::<HashSet<_>>();
    for (offset, carbon) in chain.iter().copied().enumerate() {
        let locant = offset + 1;
        if let Some(oxygen) = carbonyl_oxygen[carbon] {
            covered.insert(oxygen);
            if locant > 1 {
                if locant == chain.len() || graph.atoms[carbon].implicit_hydrogens != 0 {
                    return None;
                }
                oxo_locants.push(locant);
            }
        }
        if let Some(oxygen) = hydroxy_oxygen[carbon] {
            if locant == 1 || carbonyl_oxygen[carbon].is_some() {
                return None;
            }
            covered.insert(oxygen);
            hydroxy_locants.push(locant);
        }
    }
    if oxo_locants.is_empty() || hydroxy_locants.is_empty() || covered.len() != graph.atoms.len() {
        return None;
    }
    Some((chain.len(), oxo_locants, hydroxy_locants))
}

fn generated_oxo_hydroxy_aldehyde_result(name: &str) -> NamingResult {
    // P-66.6.4/P-65.1.2.3/P-63.1.2: aldehyde stays the suffix and the two
    // subordinate characteristic-group prefix classes are composed together.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.linear-oxo-hydroxy-aldehyde.generated".into(),
            source_section: "P-66.6.4/P-65.1.2.3/P-63.1.2".into(),
            summary: "selected the terminal aldehyde suffix, rendered ketones as locanted oxo prefixes and OH groups as locanted hydroxy prefixes, and assembled the two prefix classes alphabetically".into(),
        }],
        warnings: Vec::new(),
    }
}

#[derive(Default)]
struct LinearAldehydeFeatures {
    amino: Vec<usize>,
    hydroxy: Vec<usize>,
    imino: Vec<usize>,
    oxo: Vec<usize>,
}

impl LinearAldehydeFeatures {
    fn populated_classes(&self) -> usize {
        [&self.amino, &self.hydroxy, &self.imino, &self.oxo]
            .into_iter()
            .filter(|locants| !locants.is_empty())
            .count()
    }
}

fn linear_multifunctional_aldehyde_name(
    parent_carbons: usize,
    features: &LinearAldehydeFeatures,
) -> String {
    // P-66.6.4/P-16.3: cite complete subordinate prefix components in the
    // alphabetical order amino, hydroxy, imino, oxo; multipliers do not alter
    // the alphabetization of their underlying characteristic-group terms.
    let mut components = Vec::new();
    for (locants, term) in [
        (&features.amino, "amino"),
        (&features.hydroxy, "hydroxy"),
        (&features.imino, "imino"),
        (&features.oxo, "oxo"),
    ] {
        if !locants.is_empty() {
            components.push(locanted_multiplicative_prefix(locants, term));
        }
    }
    format!(
        "{}{}anal",
        if components.is_empty() {
            String::new()
        } else {
            format!("{}", components.join("-"))
        },
        ALKANE_ROOTS[parent_carbons]
    )
}

fn validate_linear_multifunctional_features(
    parent_carbons: usize,
    features: &LinearAldehydeFeatures,
) -> bool {
    // P-66.6.4: every locant set is sorted and belongs to the selected
    // chain; double-bonded imino/oxo positions must be internal and mutually
    // exclusive, while graph valence decides any further co-location.
    if !(3..ALKANE_ROOTS.len()).contains(&parent_carbons) || features.populated_classes() < 2 {
        return false;
    }
    for locants in [
        &features.amino,
        &features.hydroxy,
        &features.imino,
        &features.oxo,
    ] {
        if locants.windows(2).any(|pair| pair[0] >= pair[1])
            || locants
                .iter()
                .any(|locant| !(2..=parent_carbons).contains(locant))
        {
            return false;
        }
    }
    if features
        .imino
        .iter()
        .chain(features.oxo.iter())
        .any(|locant| *locant == parent_carbons)
        || features
            .imino
            .iter()
            .any(|locant| features.oxo.contains(locant))
    {
        return false;
    }
    true
}

fn linear_multifunctional_aldehyde_graph(
    parent_carbons: usize,
    features: &LinearAldehydeFeatures,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.4: construct the shared unbranched alkanal graph after all four
    // subordinate characteristic-group locant sets have been validated.
    if !validate_linear_multifunctional_features(parent_carbons, features) {
        return Err(invalid("P-66.6.4 multifunctional aldehyde locants"));
    }
    let mut smiles = String::from("O=C");
    for position in 2..=parent_carbons {
        smiles.push('C');
        if features.oxo.contains(&position) {
            smiles.push_str("(=O)");
        }
        if features.imino.contains(&position) {
            smiles.push_str("(=N)");
        }
        if features.amino.contains(&position) {
            smiles.push_str("(N)");
        }
        if features.hydroxy.contains(&position) {
            smiles.push_str("(O)");
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_multifunctional_aldehyde_name(
    name: &str,
) -> Option<(usize, LinearAldehydeFeatures)> {
    // P-66.6.4/P-16.3: consume canonical characteristic-group prefix
    // components in alphabetical order and validate every multiplier/locant set.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        let parent = format!("{}anal", ALKANE_ROOTS[parent_carbons]);
        let Some(mut remainder) = name.strip_suffix(&parent) else {
            continue;
        };
        let mut features = LinearAldehydeFeatures::default();
        for term in ["amino", "hydroxy", "imino", "oxo"] {
            let marker = format!("{term}-");
            let (component, next_remainder) = if let Some(boundary) = remainder.find(&marker) {
                let term_end = boundary + term.len();
                (&remainder[..term_end], &remainder[term_end + 1..])
            } else if remainder.ends_with(term) {
                (remainder, "")
            } else {
                continue;
            };
            let maximum = if matches!(term, "imino" | "oxo") {
                parent_carbons - 1
            } else {
                parent_carbons
            };
            let locants = parse_locanted_multiplicative_prefix(component, term, maximum)?;
            match term {
                "amino" => features.amino = locants,
                "hydroxy" => features.hydroxy = locants,
                "imino" => features.imino = locants,
                "oxo" => features.oxo = locants,
                _ => unreachable!(),
            }
            remainder = next_remainder;
        }
        if remainder.is_empty()
            && validate_linear_multifunctional_features(parent_carbons, &features)
            && name == linear_multifunctional_aldehyde_name(parent_carbons, &features)
        {
            return Some((parent_carbons, features));
        }
    }
    None
}

fn classify_linear_multifunctional_aldehyde(
    graph: &ChemicalGraphV1,
) -> Option<(usize, LinearAldehydeFeatures)> {
    // P-66.6.4: recognize one unbranched alkanal chain and classify all
    // attached neutral NH2, OH, =NH, and =O groups in a single topology pass.
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 7 | 8)
        })
    {
        return None;
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut carbon_neighbors = vec![Vec::new(); graph.atoms.len()];
    let mut carbonyl_oxygen = vec![None; graph.atoms.len()];
    let mut hydroxy_oxygen = vec![None; graph.atoms.len()];
    let mut amino_nitrogen = vec![None; graph.atoms.len()];
    let mut imino_nitrogen = vec![None; graph.atoms.len()];
    let mut atom_degrees = vec![0usize; graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        atom_degrees[left] += 1;
        atom_degrees[right] += 1;
        match (
            graph.atoms[left].atomic_number,
            graph.atoms[right].atomic_number,
            bond.kind,
        ) {
            (6, 6, BondKind::Single) => {
                carbon_neighbors[left].push(right);
                carbon_neighbors[right].push(left);
            }
            (6, 8, BondKind::Double) if carbonyl_oxygen[left].is_none() => {
                carbonyl_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Double) if carbonyl_oxygen[right].is_none() => {
                carbonyl_oxygen[right] = Some(left);
            }
            (6, 8, BondKind::Single)
                if hydroxy_oxygen[left].is_none() && graph.atoms[right].implicit_hydrogens == 1 =>
            {
                hydroxy_oxygen[left] = Some(right);
            }
            (8, 6, BondKind::Single)
                if hydroxy_oxygen[right].is_none() && graph.atoms[left].implicit_hydrogens == 1 =>
            {
                hydroxy_oxygen[right] = Some(left);
            }
            (6, 7, BondKind::Single)
                if amino_nitrogen[left].is_none() && graph.atoms[right].implicit_hydrogens == 2 =>
            {
                amino_nitrogen[left] = Some(right);
            }
            (7, 6, BondKind::Single)
                if amino_nitrogen[right].is_none() && graph.atoms[left].implicit_hydrogens == 2 =>
            {
                amino_nitrogen[right] = Some(left);
            }
            (6, 7, BondKind::Double)
                if imino_nitrogen[left].is_none() && graph.atoms[right].implicit_hydrogens == 1 =>
            {
                imino_nitrogen[left] = Some(right);
            }
            (7, 6, BondKind::Double)
                if imino_nitrogen[right].is_none() && graph.atoms[left].implicit_hydrogens == 1 =>
            {
                imino_nitrogen[right] = Some(left);
            }
            _ => return None,
        }
    }
    let aldehyde_carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 1
                && carbonyl_oxygen[*index].is_some()
                && carbon_neighbors[*index].len() == 1
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    if aldehyde_carbons.len() != 1 {
        return None;
    }
    let mut previous = None;
    let mut current = aldehyde_carbons[0];
    let mut chain = Vec::new();
    loop {
        chain.push(current);
        let next = carbon_neighbors[current]
            .iter()
            .copied()
            .filter(|neighbor| Some(*neighbor) != previous)
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [only] => {
                previous = Some(current);
                current = *only;
            }
            _ => return None,
        }
    }
    let carbon_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    if chain.len() != carbon_count || !(3..ALKANE_ROOTS.len()).contains(&chain.len()) {
        return None;
    }
    let mut features = LinearAldehydeFeatures::default();
    let mut covered = chain.iter().copied().collect::<HashSet<_>>();
    for (offset, carbon) in chain.iter().copied().enumerate() {
        let locant = offset + 1;
        if let Some(oxygen) = carbonyl_oxygen[carbon] {
            covered.insert(oxygen);
            if locant > 1 {
                if locant == chain.len() || graph.atoms[carbon].implicit_hydrogens != 0 {
                    return None;
                }
                features.oxo.push(locant);
            }
        }
        if let Some(oxygen) = hydroxy_oxygen[carbon] {
            if locant == 1 {
                return None;
            }
            covered.insert(oxygen);
            features.hydroxy.push(locant);
        }
        if let Some(nitrogen) = amino_nitrogen[carbon] {
            if locant == 1 || atom_degrees[nitrogen] != 1 {
                return None;
            }
            covered.insert(nitrogen);
            features.amino.push(locant);
        }
        if let Some(nitrogen) = imino_nitrogen[carbon] {
            if locant == 1 || locant == chain.len() || atom_degrees[nitrogen] != 1 {
                return None;
            }
            covered.insert(nitrogen);
            features.imino.push(locant);
        }
    }
    if covered.len() != graph.atoms.len()
        || !validate_linear_multifunctional_features(chain.len(), &features)
    {
        return None;
    }
    Some((chain.len(), features))
}

fn generated_multifunctional_aldehyde_result(name: &str) -> NamingResult {
    // P-66.6.4/P-16.3: the aldehyde remains the principal suffix and every
    // implemented subordinate characteristic group participates in one name.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.linear-multifunctional-aldehyde.generated".into(),
            source_section: "P-66.6.4/P-62.2/P-62.3/P-63.1.2/P-65.1.2.3/P-16.3".into(),
            summary: "selected the alkanal parent, classified all amino, hydroxy, imino, and oxo positions, applied each multiplicative locant set, and cited the complete prefix classes alphabetically".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_monoaldehyde_name(carbons: usize) -> String {
    match carbons {
        1 => "formaldehyde".into(),
        2 => "acetaldehyde".into(),
        count => format!("{}anal", ALKANE_ROOTS[count]),
    }
}

fn unbranched_polycarbaldehyde_name(parent_carbons: usize, locants: &[usize]) -> String {
    let cited_locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{}ane-{cited_locants}-{}carbaldehyde",
        ALKANE_ROOTS[parent_carbons],
        MULTIPLIERS[locants.len()]
    )
}

fn unbranched_polycarbaldehyde_graph(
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
            "P-66.6.1.1.2 invalid unbranched polycarbaldehyde locants",
        ));
    }
    let mut smiles = String::new();
    for position in 1..=parent_carbons {
        smiles.push('C');
        for _ in 0..locants.iter().filter(|locant| **locant == position).count() {
            smiles.push_str("(C=O)");
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_unbranched_polycarbaldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 8)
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
            .ok_or_else(|| invalid("P-66.6.1.1.2 missing bond endpoint"))?;
        let right = *indices
            .get(bond.atoms[1].as_str())
            .ok_or_else(|| invalid("P-66.6.1.1.2 missing bond endpoint"))?;
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }

    let mut removed = HashSet::new();
    let mut aldehyde_attachments = Vec::new();
    for (oxygen, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 8 {
            continue;
        }
        let [(aldehyde_carbon, BondKind::Double)] = adjacency[oxygen].as_slice() else {
            return Ok(None);
        };
        if graph.atoms[*aldehyde_carbon].atomic_number != 6
            || graph.atoms[*aldehyde_carbon].implicit_hydrogens != 1
            || adjacency[*aldehyde_carbon].len() != 2
        {
            return Ok(None);
        }
        let Some((parent, BondKind::Single)) = adjacency[*aldehyde_carbon]
            .iter()
            .copied()
            .find(|(neighbor, _)| *neighbor != oxygen)
        else {
            return Ok(None);
        };
        if graph.atoms[parent].atomic_number != 6 {
            return Ok(None);
        }
        removed.insert(oxygen);
        removed.insert(*aldehyde_carbon);
        aldehyde_attachments.push(parent);
    }
    if !(3..MULTIPLIERS.len()).contains(&aldehyde_attachments.len()) {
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
    let mut forward = aldehyde_attachments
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
    Ok(Some(unbranched_polycarbaldehyde_name(
        parent_atoms.len(),
        &locants,
    )))
}

fn parse_generated_unbranched_polycarbaldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        let Some(rest) = name.strip_prefix(&format!("{}ane-", ALKANE_ROOTS[parent_carbons])) else {
            continue;
        };
        for count in 3..MULTIPLIERS.len() {
            let suffix = format!("-{}carbaldehyde", MULTIPLIERS[count]);
            let Some(locant_text) = rest.strip_suffix(&suffix) else {
                continue;
            };
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid("P-66.6.1.1.2 malformed carbaldehyde locant"))?;
            if locants.len() != count
                || name != unbranched_polycarbaldehyde_name(parent_carbons, &locants)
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
            return unbranched_polycarbaldehyde_graph(parent_carbons, &locants).map(Some);
        }
    }
    Ok(None)
}

fn parse_linear_monoaldehyde_name(name: &str) -> Option<usize> {
    match name {
        "formaldehyde" => Some(1),
        "acetaldehyde" => Some(2),
        _ => {
            let root = name.strip_suffix("anal")?;
            ALKANE_ROOTS
                .iter()
                .position(|candidate| *candidate == root)
                .filter(|count| *count >= 3)
        }
    }
}

fn linear_dialdehyde_name(carbons: usize) -> String {
    format!("{}anedial", ALKANE_ROOTS[carbons])
}

fn parse_linear_dialdehyde_name(name: &str) -> Option<usize> {
    let root = name.strip_suffix("anedial")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 2)
}

fn linear_monoaldehyde_graph(carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{}=O", "C".repeat(carbons))).map_err(invalid)
}

fn linear_dialdehyde_graph(carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("O=C{}C=O", "C".repeat(carbons - 2))).map_err(invalid)
}

fn generated_aldehyde_result(name: &str, dialdehyde: bool) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if dialdehyde {
                "en.iupac2013.p66.6.1.1.1.linear-dialdehyde.generated"
            } else {
                "en.iupac2013.p66.6.1.1.1.linear-monoaldehyde.generated"
            }
            .into(),
            source_section: if matches!(name, "formaldehyde" | "acetaldehyde") {
                "P-66.6.1.1.1/P-66.6.1.2.1"
            } else {
                "P-66.6.1.1.1"
            }
            .into(),
            summary: if dialdehyde {
                "included both terminal aldehyde carbons in the unbranched parent and selected the dial suffix"
            } else {
                "included the terminal aldehyde carbon in the unbranched parent and selected the al suffix, retaining formaldehyde or acetaldehyde where prescribed"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn generated_polycarbaldehyde_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.1.1.2.unbranched-polycarbaldehyde.generated".into(),
            source_section: "P-66.6.1.1.2".into(),
            summary: "kept all aldehyde carbons outside the unbranched alkane parent, selected the lowest locant sequence, and used the locanted multiplicative carbaldehyde suffix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn cycloalkane_carbaldehyde_name(ring_size: usize) -> String {
    format!("cyclo{}anecarbaldehyde", ALKANE_ROOTS[ring_size])
}

fn substituted_cycloalkane_carbaldehyde_graph(
    ring_size: usize,
    placements: &[(usize, SimpleBenzaldehydePrefix)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(3..ALKANE_ROOTS.len()).contains(&ring_size) {
        return Err(invalid("P-66.6.1.1.3 cycloalkane ring size"));
    }
    let mut by_locant = HashMap::new();
    for (locant, prefix) in placements {
        if !(1..=ring_size).contains(locant) || by_locant.insert(*locant, *prefix).is_some() {
            return Err(invalid("P-66.6.4 cycloalkane prefix locants"));
        }
    }
    let mut smiles = String::from("C1(C=O)");
    if let Some(prefix) = by_locant.get(&1) {
        smiles.push('(');
        smiles.push_str(prefix.smiles());
        smiles.push(')');
    }
    for locant in 2..=ring_size {
        smiles.push('C');
        if let Some(prefix) = by_locant.get(&locant) {
            smiles.push('(');
            smiles.push_str(prefix.smiles());
            smiles.push(')');
        }
    }
    smiles.push('1');
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn render_substituted_cycloalkane_carbaldehyde_name(
    ring_size: usize,
    placements: &[(usize, SimpleBenzaldehydePrefix)],
) -> Option<String> {
    let mut terms = Vec::new();
    for prefix in SimpleBenzaldehydePrefix::ALL {
        let mut locants = placements
            .iter()
            .filter_map(|(locant, candidate)| (*candidate == prefix).then_some(*locant))
            .collect::<Vec<_>>();
        if locants.is_empty() {
            continue;
        }
        locants.sort_unstable();
        terms.push(render_simple_aldehyde_prefix(&locants, prefix)?);
    }
    Some(format!(
        "{}{}",
        terms.join("-"),
        cycloalkane_carbaldehyde_name(ring_size)
    ))
}

fn simple_saturated_carbon_ring(indexed: &IndexedGraph) -> Option<HashSet<usize>> {
    // P-66.6.1.1.3: peel acyclic carbon branches from the carbon skeleton;
    // a supported simple cycloalkane leaves one connected all-single-bond
    // cycle in which every retained carbon has exactly two ring neighbors.
    let mut core = (0..indexed.atoms.len())
        .filter(|atom| indexed.atoms[*atom].atomic_number == 6)
        .collect::<HashSet<_>>();
    loop {
        let remove = core
            .iter()
            .copied()
            .filter(|atom| {
                indexed.adjacency[*atom]
                    .iter()
                    .filter(|neighbor| {
                        core.contains(neighbor)
                            && indexed.bond_kind(*atom, **neighbor) == Some(BondKind::Single)
                    })
                    .count()
                    < 2
            })
            .collect::<Vec<_>>();
        if remove.is_empty() {
            break;
        }
        for atom in remove {
            core.remove(&atom);
        }
    }
    if !(3..ALKANE_ROOTS.len()).contains(&core.len())
        || core.iter().any(|atom| {
            indexed.adjacency[*atom]
                .iter()
                .filter(|neighbor| core.contains(neighbor))
                .count()
                != 2
                || indexed.adjacency[*atom].iter().any(|neighbor| {
                    core.contains(neighbor)
                        && indexed.bond_kind(*atom, *neighbor) != Some(BondKind::Single)
                })
        })
    {
        return None;
    }
    let start = *core.iter().next()?;
    let mut reached = HashSet::from([start]);
    let mut stack = vec![start];
    while let Some(atom) = stack.pop() {
        for neighbor in &indexed.adjacency[atom] {
            if core.contains(neighbor) && reached.insert(*neighbor) {
                stack.push(*neighbor);
            }
        }
    }
    (reached == core).then_some(core)
}

fn generated_cycloalkane_carbaldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.1.1.3/P-66.6.4: keep CHO outside the simple ring, fix its
    // attachment carbon as locant 1, and compare both ring directions for
    // the complete subordinate-prefix locant sequence.
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let Some(ring) = simple_saturated_carbon_ring(&indexed) else {
        return Ok(None);
    };
    let mut aldehyde_ring = None;
    let mut aldehyde_atoms = Vec::new();
    let mut raw_prefixes = HashMap::new();
    let mut consumed = ring.clone();
    for ring_atom in &ring {
        for external in indexed.adjacency[*ring_atom]
            .iter()
            .copied()
            .filter(|neighbor| !ring.contains(neighbor))
        {
            let carbon = &indexed.atoms[external];
            let oxygen = indexed.adjacency[external]
                .iter()
                .copied()
                .find(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 8
                        && indexed.bond_kind(external, *neighbor) == Some(BondKind::Double)
                });
            if carbon.atomic_number == 6
                && carbon.implicit_hydrogens == 1
                && indexed.bond_kind(*ring_atom, external) == Some(BondKind::Single)
                && oxygen.is_some()
            {
                if aldehyde_ring.replace(*ring_atom).is_some() {
                    return Ok(None);
                }
                aldehyde_atoms = vec![external, oxygen.unwrap()];
                continue;
            }
            let Some((prefix, atoms)) =
                simple_benzaldehyde_prefix_fragment(&indexed, *ring_atom, external)
            else {
                return Ok(None);
            };
            if raw_prefixes.insert(*ring_atom, prefix).is_some() {
                return Ok(None);
            }
            consumed.extend(atoms);
        }
    }
    let Some(start) = aldehyde_ring else {
        return Ok(None);
    };
    consumed.extend(aldehyde_atoms);
    if consumed.len() != indexed.atoms.len() {
        return Ok(None);
    }
    let neighbors = indexed.adjacency[start]
        .iter()
        .copied()
        .filter(|neighbor| ring.contains(neighbor))
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for first in neighbors {
        let mut order = vec![start, first];
        while order.len() < ring.len() {
            let previous = order[order.len() - 2];
            let current = order[order.len() - 1];
            let Some(next) = indexed.adjacency[current].iter().copied().find(|neighbor| {
                ring.contains(neighbor) && *neighbor != previous && !order.contains(neighbor)
            }) else {
                break;
            };
            order.push(next);
        }
        if order.len() != ring.len() {
            continue;
        }
        let placements = order
            .iter()
            .enumerate()
            .filter_map(|(offset, atom)| {
                raw_prefixes
                    .get(atom)
                    .copied()
                    .map(|prefix| (offset + 1, prefix))
            })
            .collect::<Vec<_>>();
        if let Some(name) =
            render_substituted_cycloalkane_carbaldehyde_name(ring.len(), &placements)
        {
            candidates.push((substituted_benzaldehyde_numbering_key(&placements), name));
        }
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    Ok(candidates.first().map(|candidate| candidate.1.clone()))
}

fn parse_generated_cycloalkane_carbaldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        let parent = cycloalkane_carbaldehyde_name(ring_size);
        let Some(prefix_text) = name.strip_suffix(&parent) else {
            continue;
        };
        let mut placements = Vec::new();
        if !prefix_text.is_empty() {
            let parts = prefix_text
                .trim_end_matches('-')
                .split('-')
                .collect::<Vec<_>>();
            if parts.len() < 2 || parts.len() % 2 != 0 {
                return Ok(None);
            }
            for pair in parts.chunks_exact(2) {
                let Some(locants) = pair[0]
                    .split(',')
                    .map(str::parse::<usize>)
                    .collect::<Result<Vec<_>, _>>()
                    .ok()
                else {
                    return Ok(None);
                };
                let Some(prefix) = parse_simple_aldehyde_prefix(&locants, pair[1]) else {
                    return Ok(None);
                };
                if locants
                    .iter()
                    .any(|locant| !(1..=ring_size).contains(locant))
                {
                    return Ok(None);
                }
                placements.extend(locants.into_iter().map(|locant| (locant, prefix)));
            }
        }
        if render_substituted_cycloalkane_carbaldehyde_name(ring_size, &placements).as_deref()
            != Some(name)
        {
            return Ok(None);
        }
        let graph = substituted_cycloalkane_carbaldehyde_graph(ring_size, &placements)?;
        let Some(canonical) = generated_cycloalkane_carbaldehyde_name(&graph)? else {
            return Ok(None);
        };
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "noncanonical P-66.6 substituted cycloalkane carbaldehyde; use {canonical}"
                ),
            });
        }
        return Ok(Some(graph));
    }
    Ok(None)
}

fn generated_ring_carbaldehyde_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.1.1.3.cycloalkane-carbaldehyde.generated".into(),
            source_section: "P-66.6.1.1.3/P-22.1".into(),
            summary: "kept the aldehyde carbon outside the cycloalkane parent, fixed its ring attachment at locant 1, compared both ring directions, and cited every lower-ranked group as a prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

const PNICTOGEN_CARBALDEHYDE_PARENTS: [(u8, &str, &str); 4] = [
    (15, "phosphane", "[PH2]"),
    (33, "arsane", "[AsH2]"),
    (51, "stibane", "[SbH2]"),
    (83, "bismuthane", "[BiH2]"),
];

fn pnictogen_carbaldehyde_graph(smiles_atom: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{smiles_atom}C=O")).map_err(invalid)
}

fn generated_pnictogen_carbaldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for (_, parent, smiles_atom) in PNICTOGEN_CARBALDEHYDE_PARENTS {
        if graph
            .is_isomorphic_to(&pnictogen_carbaldehyde_graph(smiles_atom)?)
            .map_err(invalid)?
        {
            return Ok(Some(format!("{parent}carbaldehyde")));
        }
    }
    Ok(None)
}

fn parse_generated_pnictogen_carbaldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for (_, parent, smiles_atom) in PNICTOGEN_CARBALDEHYDE_PARENTS {
        if name == format!("{parent}carbaldehyde") {
            return pnictogen_carbaldehyde_graph(smiles_atom).map(Some);
        }
    }
    Ok(None)
}

fn generated_pnictogen_carbaldehyde_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.1.1.3.pnictogen-parent-carbaldehyde.generated".into(),
            source_section: "P-66.6.1.1.3/P-21/P-68.3".into(),
            summary: "kept the aldehyde carbon outside the P/As/Sb/Bi mononuclear parent hydride and appended the carbaldehyde suffix to the element-specific parent name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn cycloalkane_carbachalcogenaldehyde_name(
    ring_size: usize,
    chalcogen: AldehydeChalcogen,
) -> String {
    let suffix = match chalcogen {
        AldehydeChalcogen::Sulfur => "carbothialdehyde",
        AldehydeChalcogen::Selenium => "carboselenaldehyde",
        AldehydeChalcogen::Tellurium => "carbotelluraldehyde",
    };
    format!("cyclo{}ane{suffix}", ALKANE_ROOTS[ring_size])
}

fn cycloalkane_carbachalcogenaldehyde_graph(
    ring_size: usize,
    chalcogen: AldehydeChalcogen,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let atom = match chalcogen {
        AldehydeChalcogen::Sulfur => "S",
        AldehydeChalcogen::Selenium => "[Se]",
        AldehydeChalcogen::Tellurium => "[Te]",
    };
    crate::smiles::parse_smiles(&format!(
        "C1{}1C={atom}",
        "C".repeat(ring_size.saturating_sub(1))
    ))
    .map_err(invalid)
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum SimpleBenzaldehydePrefix {
    Amino,
    Bromo,
    Chloro,
    Fluoro,
    Hydroxy,
    Hydroxymethyl,
    Iodo,
    Methyl,
    Nitro,
}

impl SimpleBenzaldehydePrefix {
    const ALL: [Self; 9] = [
        Self::Amino,
        Self::Bromo,
        Self::Chloro,
        Self::Fluoro,
        Self::Hydroxy,
        Self::Hydroxymethyl,
        Self::Iodo,
        Self::Methyl,
        Self::Nitro,
    ];

    fn name(self) -> &'static str {
        match self {
            Self::Amino => "amino",
            Self::Bromo => "bromo",
            Self::Chloro => "chloro",
            Self::Fluoro => "fluoro",
            Self::Hydroxy => "hydroxy",
            Self::Hydroxymethyl => "hydroxymethyl",
            Self::Iodo => "iodo",
            Self::Methyl => "methyl",
            Self::Nitro => "nitro",
        }
    }

    fn smiles(self) -> &'static str {
        match self {
            Self::Amino => "N",
            Self::Bromo => "Br",
            Self::Chloro => "Cl",
            Self::Fluoro => "F",
            Self::Hydroxy => "O",
            Self::Hydroxymethyl => "CO",
            Self::Iodo => "I",
            Self::Methyl => "C",
            Self::Nitro => "[N+](=O)[O-]",
        }
    }
}

fn simple_benzaldehyde_prefix_fragment(
    indexed: &IndexedGraph,
    ring_atom: usize,
    attachment: usize,
) -> Option<(SimpleBenzaldehydePrefix, Vec<usize>)> {
    let atom = &indexed.atoms[attachment];
    if indexed.bond_kind(ring_atom, attachment) != Some(BondKind::Single) {
        return None;
    }
    let one_atom = |prefix| Some((prefix, vec![attachment]));
    match atom.atomic_number {
        9 if indexed.adjacency[attachment].len() == 1 => one_atom(SimpleBenzaldehydePrefix::Fluoro),
        17 if indexed.adjacency[attachment].len() == 1 => {
            one_atom(SimpleBenzaldehydePrefix::Chloro)
        }
        35 if indexed.adjacency[attachment].len() == 1 => one_atom(SimpleBenzaldehydePrefix::Bromo),
        53 if indexed.adjacency[attachment].len() == 1 => one_atom(SimpleBenzaldehydePrefix::Iodo),
        8 if atom.implicit_hydrogens == 1 && indexed.adjacency[attachment].len() == 1 => {
            one_atom(SimpleBenzaldehydePrefix::Hydroxy)
        }
        7 if atom.formal_charge == 0
            && atom.implicit_hydrogens == 2
            && indexed.adjacency[attachment].len() == 1 =>
        {
            one_atom(SimpleBenzaldehydePrefix::Amino)
        }
        6 if atom.implicit_hydrogens == 3 && indexed.adjacency[attachment].len() == 1 => {
            one_atom(SimpleBenzaldehydePrefix::Methyl)
        }
        6 if atom.implicit_hydrogens == 2 && indexed.adjacency[attachment].len() == 2 => {
            let oxygen = indexed.adjacency[attachment]
                .iter()
                .copied()
                .find(|neighbor| *neighbor != ring_atom)?;
            (indexed.atoms[oxygen].atomic_number == 8
                && indexed.atoms[oxygen].implicit_hydrogens == 1
                && indexed.adjacency[oxygen].len() == 1
                && indexed.bond_kind(attachment, oxygen) == Some(BondKind::Single))
            .then(|| {
                (
                    SimpleBenzaldehydePrefix::Hydroxymethyl,
                    vec![attachment, oxygen],
                )
            })
        }
        7 if atom.formal_charge == 1 && indexed.adjacency[attachment].len() == 3 => {
            let oxygens = indexed.adjacency[attachment]
                .iter()
                .copied()
                .filter(|neighbor| *neighbor != ring_atom)
                .collect::<Vec<_>>();
            if oxygens.len() == 2
                && oxygens.iter().all(|oxygen| {
                    indexed.atoms[*oxygen].atomic_number == 8
                        && indexed.adjacency[*oxygen].len() == 1
                })
                && oxygens.iter().any(|oxygen| {
                    indexed.atoms[*oxygen].formal_charge == -1
                        && indexed.bond_kind(attachment, *oxygen) == Some(BondKind::Single)
                })
                && oxygens.iter().any(|oxygen| {
                    indexed.atoms[*oxygen].formal_charge == 0
                        && indexed.bond_kind(attachment, *oxygen) == Some(BondKind::Double)
                })
            {
                Some((
                    SimpleBenzaldehydePrefix::Nitro,
                    vec![attachment, oxygens[0], oxygens[1]],
                ))
            } else {
                None
            }
        }
        _ => None,
    }
}

fn substituted_benzaldehyde_numbering_key(
    placements: &[(usize, SimpleBenzaldehydePrefix)],
) -> (Vec<usize>, Vec<Vec<usize>>) {
    let mut locants = placements.iter().map(|item| item.0).collect::<Vec<_>>();
    locants.sort_unstable();
    let alphabetical = SimpleBenzaldehydePrefix::ALL
        .iter()
        .map(|prefix| {
            let mut values = placements
                .iter()
                .filter_map(|(locant, candidate)| (*candidate == *prefix).then_some(*locant))
                .collect::<Vec<_>>();
            values.sort_unstable();
            values
        })
        .collect();
    (locants, alphabetical)
}

fn render_substituted_benzaldehyde_name(
    placements: &[(usize, SimpleBenzaldehydePrefix)],
) -> Option<String> {
    let mut terms = Vec::new();
    for prefix in SimpleBenzaldehydePrefix::ALL {
        let mut locants = placements
            .iter()
            .filter_map(|(locant, candidate)| (*candidate == prefix).then_some(*locant))
            .collect::<Vec<_>>();
        if locants.is_empty() {
            continue;
        }
        locants.sort_unstable();
        terms.push(render_simple_aldehyde_prefix(&locants, prefix)?);
    }
    (!terms.is_empty()).then(|| format!("{}benzaldehyde", terms.join("-")))
}

fn render_simple_aldehyde_prefix(
    locants: &[usize],
    prefix: SimpleBenzaldehydePrefix,
) -> Option<String> {
    let cited_locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    if prefix == SimpleBenzaldehydePrefix::Hydroxymethyl {
        let multiplier = match locants.len() {
            1 => "",
            2 => "bis",
            3 => "tris",
            4 => "tetrakis",
            5 => "pentakis",
            _ => return None,
        };
        return Some(format!("{cited_locants}-{}({})", multiplier, prefix.name()));
    }
    let multiplier = match locants.len() {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        _ => return None,
    };
    Some(format!("{cited_locants}-{multiplier}{}", prefix.name()))
}

fn parse_simple_aldehyde_prefix(locants: &[usize], term: &str) -> Option<SimpleBenzaldehydePrefix> {
    SimpleBenzaldehydePrefix::ALL
        .iter()
        .copied()
        .find(|prefix| {
            if *prefix == SimpleBenzaldehydePrefix::Hydroxymethyl {
                let multiplier = match locants.len() {
                    1 => "",
                    2 => "bis",
                    3 => "tris",
                    4 => "tetrakis",
                    5 => "pentakis",
                    _ => return false,
                };
                return term == format!("{multiplier}({})", prefix.name());
            }
            let multiplier = match locants.len() {
                1 => "",
                2 => "di",
                3 => "tri",
                4 => "tetra",
                5 => "penta",
                _ => return false,
            };
            term == format!("{multiplier}{}", prefix.name())
        })
}

fn generated_substituted_benzaldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let ring = (0..indexed.atoms.len())
        .filter(|atom| {
            indexed.atoms[*atom].atomic_number == 6
                && indexed.adjacency[*atom]
                    .iter()
                    .filter(|neighbor| {
                        indexed.bond_kind(*atom, **neighbor) == Some(BondKind::Aromatic)
                    })
                    .count()
                    == 2
        })
        .collect::<Vec<_>>();
    if ring.len() != 6 {
        return Ok(None);
    }
    let ring_set = ring.iter().copied().collect::<HashSet<_>>();
    let mut aldehyde_ring = None;
    let mut aldehyde_atoms = Vec::new();
    let mut raw_prefixes = HashMap::new();
    let mut consumed = ring_set.clone();
    for ring_atom in &ring {
        for external in indexed.adjacency[*ring_atom]
            .iter()
            .copied()
            .filter(|neighbor| !ring_set.contains(neighbor))
        {
            let carbon = &indexed.atoms[external];
            let oxygen = indexed.adjacency[external]
                .iter()
                .copied()
                .find(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 8
                        && indexed.bond_kind(external, *neighbor) == Some(BondKind::Double)
                });
            if carbon.atomic_number == 6
                && carbon.implicit_hydrogens == 1
                && indexed.bond_kind(*ring_atom, external) == Some(BondKind::Single)
                && oxygen.is_some()
            {
                if aldehyde_ring.replace(*ring_atom).is_some() {
                    return Ok(None);
                }
                aldehyde_atoms = vec![external, oxygen.unwrap()];
                continue;
            }
            let Some((prefix, atoms)) =
                simple_benzaldehyde_prefix_fragment(&indexed, *ring_atom, external)
            else {
                return Ok(None);
            };
            if raw_prefixes.insert(*ring_atom, prefix).is_some() {
                return Ok(None);
            }
            consumed.extend(atoms);
        }
    }
    let Some(start) = aldehyde_ring else {
        return Ok(None);
    };
    consumed.extend(aldehyde_atoms);
    if consumed.len() != indexed.atoms.len() || raw_prefixes.is_empty() {
        return Ok(None);
    }
    let neighbors = indexed.adjacency[start]
        .iter()
        .copied()
        .filter(|neighbor| ring_set.contains(neighbor))
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for first in neighbors {
        let mut order = vec![start, first];
        while order.len() < 6 {
            let previous = order[order.len() - 2];
            let current = order[order.len() - 1];
            let Some(next) = indexed.adjacency[current].iter().copied().find(|neighbor| {
                ring_set.contains(neighbor) && *neighbor != previous && !order.contains(neighbor)
            }) else {
                break;
            };
            order.push(next);
        }
        if order.len() != 6 {
            continue;
        }
        let placements = order
            .iter()
            .enumerate()
            .filter_map(|(offset, atom)| {
                raw_prefixes
                    .get(atom)
                    .copied()
                    .map(|prefix| (offset + 1, prefix))
            })
            .collect::<Vec<_>>();
        if let Some(name) = render_substituted_benzaldehyde_name(&placements) {
            candidates.push((substituted_benzaldehyde_numbering_key(&placements), name));
        }
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    Ok(candidates.first().map(|candidate| candidate.1.clone()))
}

fn parse_generated_substituted_benzaldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(prefix_text) = name.strip_suffix("benzaldehyde") else {
        return Ok(None);
    };
    let parts = prefix_text
        .trim_end_matches('-')
        .split('-')
        .collect::<Vec<_>>();
    if parts.len() < 2 || parts.len() % 2 != 0 {
        return Ok(None);
    }
    let mut placements = Vec::new();
    for pair in parts.chunks_exact(2) {
        let locants = pair[0]
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .ok();
        let Some(locants) = locants else {
            return Ok(None);
        };
        let prefix = parse_simple_aldehyde_prefix(&locants, pair[1]);
        let Some(prefix) = prefix else {
            return Ok(None);
        };
        if locants.iter().any(|locant| !(2..=6).contains(locant)) {
            return Ok(None);
        }
        placements.extend(locants.into_iter().map(|locant| (locant, prefix)));
    }
    if render_substituted_benzaldehyde_name(&placements).as_deref() != Some(name) {
        return Ok(None);
    }
    let mut by_locant = HashMap::new();
    for (locant, prefix) in placements {
        if by_locant.insert(locant, prefix).is_some() {
            return Ok(None);
        }
    }
    let mut smiles = String::from("O=Cc1");
    for locant in 2..=6 {
        smiles.push('c');
        if let Some(prefix) = by_locant.get(&locant) {
            smiles.push('(');
            smiles.push_str(prefix.smiles());
            smiles.push(')');
        }
    }
    smiles.push('1');
    let graph = crate::smiles::parse_smiles(&smiles).map_err(invalid)?;
    let Some(canonical) = generated_substituted_benzaldehyde_name(&graph)? else {
        return Ok(None);
    };
    (canonical == name)
        .then_some(graph)
        .map(Some)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: format!("noncanonical P-66.6.4 substituted benzaldehyde; use {canonical}"),
        })
}

fn generated_substituted_benzaldehyde_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.substituted-benzaldehyde.generated".into(),
            source_section: "P-66.6.4/P-14/P-65.1.2.4".into(),
            summary: "retained benzaldehyde as the preferred parent, compared both ring directions by lowest locants and alphabetical tie-breaking, and cited all lower-ranked groups as prefixes".into(),
        }],
        warnings: Vec::new(),
    }
}

fn render_substituted_furan_carbaldehyde_name(
    aldehyde_locant: usize,
    placements: &[(usize, SimpleBenzaldehydePrefix)],
) -> Option<String> {
    let mut terms = Vec::new();
    for prefix in SimpleBenzaldehydePrefix::ALL {
        let mut locants = placements
            .iter()
            .filter_map(|(locant, candidate)| (*candidate == prefix).then_some(*locant))
            .collect::<Vec<_>>();
        if locants.is_empty() {
            continue;
        }
        locants.sort_unstable();
        terms.push(render_simple_aldehyde_prefix(&locants, prefix)?);
    }
    Some(format!(
        "{}furan-{aldehyde_locant}-carbaldehyde",
        terms.join("-")
    ))
}

fn generated_substituted_furan_carbaldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.4/P-22/P-65.1.2.4: furan keeps heteroatom locant 1; choose
    // the direction giving the principal carbaldehyde suffix the lower
    // locant, then compare the complete subordinate-prefix locant sets.
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let ring = (0..indexed.atoms.len())
        .filter(|atom| {
            matches!(indexed.atoms[*atom].atomic_number, 6 | 8)
                && indexed.adjacency[*atom]
                    .iter()
                    .filter(|neighbor| {
                        indexed.bond_kind(*atom, **neighbor) == Some(BondKind::Aromatic)
                    })
                    .count()
                    == 2
        })
        .collect::<Vec<_>>();
    if ring.len() != 5
        || ring
            .iter()
            .filter(|atom| indexed.atoms[**atom].atomic_number == 8)
            .count()
            != 1
        || ring
            .iter()
            .filter(|atom| indexed.atoms[**atom].atomic_number == 6)
            .count()
            != 4
    {
        return Ok(None);
    }
    let ring_set = ring.iter().copied().collect::<HashSet<_>>();
    let oxygen = *ring
        .iter()
        .find(|atom| indexed.atoms[**atom].atomic_number == 8)
        .expect("validated furan oxygen");
    if indexed.adjacency[oxygen]
        .iter()
        .any(|neighbor| !ring_set.contains(neighbor))
    {
        return Ok(None);
    }
    let mut aldehyde_ring = None;
    let mut aldehyde_atoms = Vec::new();
    let mut raw_prefixes = HashMap::new();
    let mut consumed = ring_set.clone();
    for ring_atom in ring
        .iter()
        .copied()
        .filter(|atom| indexed.atoms[*atom].atomic_number == 6)
    {
        for external in indexed.adjacency[ring_atom]
            .iter()
            .copied()
            .filter(|neighbor| !ring_set.contains(neighbor))
        {
            let carbon = &indexed.atoms[external];
            let oxygen_neighbor = indexed.adjacency[external]
                .iter()
                .copied()
                .find(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 8
                        && indexed.bond_kind(external, *neighbor) == Some(BondKind::Double)
                });
            if carbon.atomic_number == 6
                && carbon.implicit_hydrogens == 1
                && indexed.bond_kind(ring_atom, external) == Some(BondKind::Single)
                && oxygen_neighbor.is_some()
            {
                if aldehyde_ring.replace(ring_atom).is_some() {
                    return Ok(None);
                }
                aldehyde_atoms = vec![external, oxygen_neighbor.unwrap()];
                continue;
            }
            let Some((prefix, atoms)) =
                simple_benzaldehyde_prefix_fragment(&indexed, ring_atom, external)
            else {
                return Ok(None);
            };
            if raw_prefixes.insert(ring_atom, prefix).is_some() {
                return Ok(None);
            }
            consumed.extend(atoms);
        }
    }
    let Some(aldehyde_ring) = aldehyde_ring else {
        return Ok(None);
    };
    consumed.extend(aldehyde_atoms);
    if consumed.len() != indexed.atoms.len() {
        return Ok(None);
    }
    let first_atoms = indexed.adjacency[oxygen]
        .iter()
        .copied()
        .filter(|neighbor| ring_set.contains(neighbor))
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for first in first_atoms {
        let mut order = vec![oxygen, first];
        while order.len() < 5 {
            let previous = order[order.len() - 2];
            let current = order[order.len() - 1];
            let Some(next) = indexed.adjacency[current].iter().copied().find(|neighbor| {
                ring_set.contains(neighbor) && *neighbor != previous && !order.contains(neighbor)
            }) else {
                break;
            };
            order.push(next);
        }
        if order.len() != 5 {
            continue;
        }
        let Some(aldehyde_locant) = order
            .iter()
            .position(|atom| *atom == aldehyde_ring)
            .map(|offset| offset + 1)
        else {
            continue;
        };
        let placements = order
            .iter()
            .enumerate()
            .filter_map(|(offset, atom)| {
                raw_prefixes
                    .get(atom)
                    .copied()
                    .map(|prefix| (offset + 1, prefix))
            })
            .collect::<Vec<_>>();
        if let Some(name) = render_substituted_furan_carbaldehyde_name(aldehyde_locant, &placements)
        {
            let prefix_key = substituted_benzaldehyde_numbering_key(&placements);
            candidates.push(((aldehyde_locant, prefix_key), name));
        }
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    Ok(candidates.first().map(|candidate| candidate.1.clone()))
}

fn parse_generated_substituted_furan_carbaldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for aldehyde_locant in 2..=3 {
        let parent = format!("furan-{aldehyde_locant}-carbaldehyde");
        let Some(prefix_text) = name.strip_suffix(&parent) else {
            continue;
        };
        let mut placements = Vec::new();
        if !prefix_text.is_empty() {
            let parts = prefix_text
                .trim_end_matches('-')
                .split('-')
                .collect::<Vec<_>>();
            if parts.len() < 2 || parts.len() % 2 != 0 {
                return Ok(None);
            }
            for pair in parts.chunks_exact(2) {
                let Some(locants) = pair[0]
                    .split(',')
                    .map(str::parse::<usize>)
                    .collect::<Result<Vec<_>, _>>()
                    .ok()
                else {
                    return Ok(None);
                };
                let Some(prefix) = parse_simple_aldehyde_prefix(&locants, pair[1]) else {
                    return Ok(None);
                };
                if locants
                    .iter()
                    .any(|locant| !(2..=5).contains(locant) || *locant == aldehyde_locant)
                {
                    return Ok(None);
                }
                placements.extend(locants.into_iter().map(|locant| (locant, prefix)));
            }
        }
        if render_substituted_furan_carbaldehyde_name(aldehyde_locant, &placements).as_deref()
            != Some(name)
        {
            return Ok(None);
        }
        let mut by_locant = HashMap::new();
        for (locant, prefix) in &placements {
            if by_locant.insert(*locant, *prefix).is_some() {
                return Ok(None);
            }
        }
        let mut smiles = String::from("o1");
        for locant in 2..=5 {
            smiles.push('c');
            if locant == aldehyde_locant {
                smiles.push_str("(C=O)");
            }
            if let Some(prefix) = by_locant.get(&locant) {
                smiles.push('(');
                smiles.push_str(prefix.smiles());
                smiles.push(')');
            }
        }
        smiles.push('1');
        let graph = crate::smiles::parse_smiles(&smiles).map_err(invalid)?;
        let Some(canonical) = generated_substituted_furan_carbaldehyde_name(&graph)? else {
            return Ok(None);
        };
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "noncanonical P-66.6.4 substituted furan carbaldehyde; use {canonical}"
                ),
            });
        }
        return Ok(Some(graph));
    }
    Ok(None)
}

fn generated_substituted_furan_carbaldehyde_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.substituted-furan-carbaldehyde.generated".into(),
            source_section: "P-66.6.4/P-22/P-65.1.2.4".into(),
            summary: "retained the numbered furan parent, gave the principal carbaldehyde group the lowest locant, and cited every lower-ranked ring group as a structurally derived prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_alkanal_carbon_path(indexed: &IndexedGraph) -> Option<(Vec<usize>, usize)> {
    let aldehydes = (0..indexed.atoms.len())
        .filter_map(|oxygen| {
            let atom = &indexed.atoms[oxygen];
            if atom.atomic_number != 8
                || atom.formal_charge != 0
                || atom.implicit_hydrogens != 0
                || indexed.adjacency[oxygen].len() != 1
            {
                return None;
            }
            let carbon = indexed.adjacency[oxygen][0];
            (indexed.atoms[carbon].atomic_number == 6
                && indexed.atoms[carbon].implicit_hydrogens == 1
                && indexed.bond_kind(oxygen, carbon) == Some(BondKind::Double))
            .then_some((carbon, oxygen))
        })
        .collect::<Vec<_>>();
    if aldehydes.len() != 1 {
        return None;
    }
    let (start, oxygen) = aldehydes[0];
    let mut path = vec![start];
    let mut previous = None;
    loop {
        let current = *path.last()?;
        let next = indexed.adjacency[current]
            .iter()
            .copied()
            .filter(|neighbor| {
                Some(*neighbor) != previous
                    && *neighbor != oxygen
                    && indexed.atoms[*neighbor].atomic_number == 6
                    && indexed.bond_kind(current, *neighbor) == Some(BondKind::Single)
            })
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [only] if !path.contains(only) => {
                previous = Some(current);
                path.push(*only);
            }
            _ => return None,
        }
    }
    Some((path, oxygen))
}

fn render_organyloxy_alkanal_name(parent_carbons: usize, locant: usize, term: &str) -> String {
    let cited = if term.contains('-') || term.contains('(') {
        format!("({term})")
    } else {
        term.into()
    };
    // P-66.6.1.2/P-66.6.4: acetaldehyde is a retained preferred parent
    // that permits the displayed substitution; its alpha position needs no
    // numeric locant. Longer parents use the systematic alkanal suffix.
    if parent_carbons == 2 && locant == 2 {
        format!("{cited}acetaldehyde")
    } else {
        format!("{locant}-{cited}{}anal", ALKANE_ROOTS[parent_carbons])
    }
}

fn generated_organyloxy_alkanal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let Some((path, aldehyde_oxygen)) = linear_alkanal_carbon_path(&indexed) else {
        return Ok(None);
    };
    if !(2..ALKANE_ROOTS.len()).contains(&path.len()) {
        return Ok(None);
    }
    let path_set = path.iter().copied().collect::<HashSet<_>>();
    let mut matches = Vec::new();
    for (offset, carbon) in path.iter().copied().enumerate().skip(1) {
        for oxygen in indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|neighbor| {
                !path_set.contains(neighbor)
                    && *neighbor != aldehyde_oxygen
                    && indexed.atoms[*neighbor].atomic_number == 8
                    && indexed.bond_kind(carbon, *neighbor) == Some(BondKind::Single)
            })
        {
            if indexed.atoms[oxygen].implicit_hydrogens != 0 || indexed.adjacency[oxygen].len() != 2
            {
                continue;
            }
            let branch = indexed.adjacency[oxygen]
                .iter()
                .copied()
                .find(|neighbor| *neighbor != carbon)
                .expect("ether oxygen has an organyl neighbor");
            let (fragment, selected) = super::p66_polyfunctional_amides::detached_n_substituent(
                graph, &indexed, oxygen, branch,
            )?;
            let prefix = match super::p66_polyfunctional_amides::name_detached_prefix(&fragment) {
                Ok(prefix) => prefix,
                Err(_)
                    if fragment
                        .is_isomorphic_to(&parse_p29_organyl_prefix_for_ether("phenyl")?)
                        .map_err(invalid)? =>
                {
                    "phenyl".into()
                }
                Err(_) => continue,
            };
            let term = p29_alkyl_prefix_to_alkoxy(&prefix)?;
            let mut covered = path_set.clone();
            covered.insert(aldehyde_oxygen);
            covered.insert(oxygen);
            covered.extend(selected);
            if covered.len() == indexed.atoms.len() {
                matches.push(render_organyloxy_alkanal_name(
                    path.len(),
                    offset + 1,
                    &term,
                ));
            }
        }
    }
    matches.sort();
    matches.dedup();
    Ok((matches.len() == 1).then(|| matches.remove(0)))
}

fn parse_organyloxy_alkanal_parts(name: &str) -> Option<(usize, usize, String)> {
    if let Some(prefix) = name.strip_suffix("acetaldehyde") {
        let term = prefix
            .strip_prefix('(')
            .and_then(|value| value.strip_suffix(')'))
            .unwrap_or(prefix);
        return (!term.is_empty()).then(|| (2, 2, term.into()));
    }
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        let suffix = format!("{}anal", ALKANE_ROOTS[parent_carbons]);
        let Some(prefix) = name.strip_suffix(&suffix) else {
            continue;
        };
        let (locant, term) = prefix.split_once('-')?;
        let locant = locant.parse::<usize>().ok()?;
        let term = term
            .strip_prefix('(')
            .and_then(|value| value.strip_suffix(')'))
            .unwrap_or(term);
        if (2..=parent_carbons).contains(&locant) && !term.is_empty() {
            return Some((parent_carbons, locant, term.into()));
        }
    }
    None
}

fn parse_generated_organyloxy_alkanal_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((parent_carbons, locant, term)) = parse_organyloxy_alkanal_parts(name) else {
        return Ok(None);
    };
    let Some(prefix) = acetal_alkoxy_to_p29_prefix(&term) else {
        return Ok(None);
    };
    let Ok(fragment) = parse_p29_organyl_prefix_for_ether(&prefix) else {
        return Ok(None);
    };
    let mut graph = crate::smiles::parse_smiles(&format!("{}C=O", "C".repeat(parent_carbons - 1)))
        .map_err(invalid)?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let Some((path, _)) = linear_alkanal_carbon_path(&indexed) else {
        return Err(invalid("P-66.6.4 generated alkanal lacks its carbon path"));
    };
    let carbon_id = indexed.atoms[path[locant - 1]].id.clone();
    let mut oxygen_id = "p6664-organyloxy-o".to_string();
    while graph.atoms.iter().any(|atom| atom.id == oxygen_id) {
        oxygen_id.push('x');
    }
    let mut bond_id = "p6664-organyloxy-bond".to_string();
    while graph.bonds.iter().any(|bond| bond.id == bond_id) {
        bond_id.push('x');
    }
    graph.atoms.push(AtomV1 {
        id: oxygen_id.clone(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    let parent_carbon = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == carbon_id)
        .ok_or_else(|| invalid("P-66.6.4 organyloxy locant carbon disappeared"))?;
    parent_carbon.implicit_hydrogens = parent_carbon
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-66.6.4 organyloxy locant has no replaceable hydrogen"))?;
    graph.bonds.push(BondV1 {
        id: bond_id,
        atoms: [carbon_id, oxygen_id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.components[0].atoms.push(oxygen_id.clone());
    attach_p29_single_valence_fragment(&mut graph, &oxygen_id, fragment, 1)?;
    let Some(canonical) = generated_organyloxy_alkanal_name(&graph)? else {
        return Ok(None);
    };
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-66.6.4 organyloxy alkanal; use {canonical}"),
        });
    }
    Ok(Some(graph))
}

fn parse_p29_organyl_prefix_for_ether(prefix: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if prefix != "phenyl" {
        return super::p66_polyfunctional_amides::parse_detached_prefix(prefix);
    }
    // P-29/P-66.6.4: retain the aromatic representation used by GraphV1
    // for phenyl rather than returning the Kekule compatibility form of the
    // older detached-prefix parser.  This keeps name-to-graph identical to
    // an aromatic-SMILES graph at the public API boundary.
    let mut graph = crate::smiles::parse_smiles("c1ccccc1").map_err(invalid)?;
    let atom = graph
        .atoms
        .first_mut()
        .ok_or_else(|| invalid("P-29 phenyl fragment has no attachment atom"))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-29 phenyl attachment atom has no hydrogen"))?;
    atom.radical = RadicalState::Doublet;
    let atom = atom.id.clone();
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

fn generated_organyloxy_alkanal_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.p29-organyloxy-alkanal.generated".into(),
            source_section: "P-66.6.4/P-29/P-66.6.1.2".into(),
            summary: "selected the aldehyde carbon chain, named the complete oxygen-bound organyl fragment through P-29, and cited it as an organyloxy prefix on the retained acetaldehyde or systematic alkanal parent".into(),
        }],
        warnings: Vec::new(),
    }
}

fn generated_methylidene_alkanal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if graph.components.len() != 1
        || !graph.stereo.is_empty()
        || graph
            .atoms
            .iter()
            .any(|a| !matches!(a.atomic_number, 6 | 8))
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let Some((path, aldehyde_oxygen)) = linear_alkanal_carbon_path(&indexed) else {
        return Ok(None);
    };
    if !(4..ALKANE_ROOTS.len()).contains(&path.len()) {
        return Ok(None);
    }
    let path_set = path.iter().copied().collect::<HashSet<_>>();
    let mut matches = Vec::new();
    for (offset, center) in path.iter().copied().enumerate().skip(1) {
        let exocyclic = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| {
                !path_set.contains(neighbor)
                    && *neighbor != aldehyde_oxygen
                    && indexed.atoms[*neighbor].atomic_number == 6
                    && indexed.atoms[*neighbor].implicit_hydrogens == 2
                    && indexed.adjacency[*neighbor].len() == 1
                    && indexed.bond_kind(center, *neighbor) == Some(BondKind::Double)
            })
            .collect::<Vec<_>>();
        if exocyclic.len() != 1 || offset + 2 >= path.len() {
            continue;
        }
        let mut covered = path_set.clone();
        covered.insert(aldehyde_oxygen);
        covered.insert(exocyclic[0]);
        if covered.len() == indexed.atoms.len() {
            matches.push(format!(
                "{}-methylidene{}anal",
                offset + 1,
                ALKANE_ROOTS[path.len()]
            ));
        }
    }
    matches.sort();
    matches.dedup();
    Ok((matches.len() == 1).then(|| matches.remove(0)))
}

fn parse_generated_methylidene_alkanal_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 4..ALKANE_ROOTS.len() {
        let suffix = format!("-methylidene{}anal", ALKANE_ROOTS[parent_carbons]);
        let Some(locant) = name
            .strip_suffix(&suffix)
            .and_then(|v| v.parse::<usize>().ok())
        else {
            continue;
        };
        if !(2..=parent_carbons - 2).contains(&locant) {
            return Ok(None);
        }
        let mut graph =
            crate::smiles::parse_smiles(&format!("{}C=O", "C".repeat(parent_carbons - 1)))
                .map_err(invalid)?;
        let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
        let Some((path, _)) = linear_alkanal_carbon_path(&indexed) else {
            return Err(invalid(
                "P-66.6.4 methylidene alkanal lacks its parent path",
            ));
        };
        let center_id = indexed.atoms[path[locant - 1]].id.clone();
        let center = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == center_id)
            .ok_or_else(|| invalid("P-66.6.4 methylidene locant disappeared"))?;
        center.implicit_hydrogens = center.implicit_hydrogens.checked_sub(2).ok_or_else(|| {
            invalid("P-66.6.4 methylidene locant lacks two replaceable hydrogens")
        })?;
        let atom_id = format!("p6664-methylidene-c-{locant}");
        graph.atoms.push(AtomV1 {
            id: atom_id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
        graph.bonds.push(BondV1 {
            id: format!("p6664-methylidene-b-{locant}"),
            atoms: [center_id, atom_id.clone()],
            kind: BondKind::Double,
            dative_direction: None,
        });
        graph.components[0].atoms.push(atom_id);
        graph.validate().map_err(invalid)?;
        if generated_methylidene_alkanal_name(&graph)?.as_deref() == Some(name) {
            return Ok(Some(graph));
        }
    }
    Ok(None)
}

fn generated_methylidene_alkanal_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.4.p44-longest-chain-methylidene.generated".into(),
            source_section: "P-66.6.4/P-44.3".into(),
            summary: "selected the longer aldehyde-bearing carbon path and cited the shorter terminal double-bond branch as a locanted methylidene prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn generated_cycloalkane_carbachalcogenaldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, AldehydeChalcogen)>, NamingFailure> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        for ring_size in 3..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&cycloalkane_carbachalcogenaldehyde_graph(
                    ring_size, chalcogen,
                )?)
                .map_err(invalid)?
            {
                return Ok(Some((
                    cycloalkane_carbachalcogenaldehyde_name(ring_size, chalcogen),
                    chalcogen,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_cycloalkane_carbachalcogenaldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        for ring_size in 3..ALKANE_ROOTS.len() {
            if name == cycloalkane_carbachalcogenaldehyde_name(ring_size, chalcogen) {
                return cycloalkane_carbachalcogenaldehyde_graph(ring_size, chalcogen).map(Some);
            }
        }
    }
    Ok(None)
}

fn generated_ring_carbachalcogenaldehyde_result(
    name: &str,
    chalcogen: AldehydeChalcogen,
) -> NamingResult {
    let element = match chalcogen {
        AldehydeChalcogen::Sulfur => "sulfur",
        AldehydeChalcogen::Selenium => "selenium",
        AldehydeChalcogen::Tellurium => "tellurium",
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.6.3.cycloalkane-carba-{element}-aldehyde.generated"),
            source_section: "P-66.6.3/Table 6.4/P-22.1".into(),
            summary: format!(
                "kept the aldehydic carbon outside the cycloalkane parent, replaced oxygen by {element}, and selected the corresponding carbachalcogenaldehyde suffix"
            ),
        }],
        warnings: Vec::new(),
    }
}

fn benzene_carbachalcogenaldehyde_name(chalcogen: AldehydeChalcogen) -> &'static str {
    match chalcogen {
        AldehydeChalcogen::Sulfur => "benzenecarbothialdehyde",
        AldehydeChalcogen::Selenium => "benzenecarboselenaldehyde",
        AldehydeChalcogen::Tellurium => "benzenecarbotelluraldehyde",
    }
}

fn benzene_carbachalcogenaldehyde_graph(
    chalcogen: AldehydeChalcogen,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let atom = match chalcogen {
        AldehydeChalcogen::Sulfur => "S",
        AldehydeChalcogen::Selenium => "[Se]",
        AldehydeChalcogen::Tellurium => "[Te]",
    };
    // P-66.6.3/Table6.4 and Daylight SMILES3.4.2: canonical
    // parsing uses aromatic benzene; the matcher retains valid Kekule inputs.
    crate::smiles::parse_smiles(&format!("c1ccccc1C={atom}")).map_err(invalid)
}

fn generated_benzene_carbachalcogenaldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, AldehydeChalcogen)>, NamingFailure> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        if crate::chemistry::same_benzene_core_representation(
            graph,
            &benzene_carbachalcogenaldehyde_graph(chalcogen)?,
        )
        .map_err(invalid)?
        {
            return Ok(Some((
                benzene_carbachalcogenaldehyde_name(chalcogen).into(),
                chalcogen,
            )));
        }
    }
    Ok(None)
}

fn parse_generated_benzene_carbachalcogenaldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        if name == benzene_carbachalcogenaldehyde_name(chalcogen) {
            return benzene_carbachalcogenaldehyde_graph(chalcogen).map(Some);
        }
    }
    Ok(None)
}

fn generated_benzene_carbachalcogenaldehyde_result(
    name: &str,
    chalcogen: AldehydeChalcogen,
) -> NamingResult {
    let element = match chalcogen {
        AldehydeChalcogen::Sulfur => "sulfur",
        AldehydeChalcogen::Selenium => "selenium",
        AldehydeChalcogen::Tellurium => "tellurium",
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.6.3.benzene-carba-{element}-aldehyde.generated"),
            source_section: "P-66.6.3/Table 6.4/P-22.2".into(),
            summary: format!(
                "kept the aldehydic carbon outside the benzene parent, replaced oxygen by {element}, and selected the corresponding carbachalcogenaldehyde suffix"
            ),
        }],
        warnings: Vec::new(),
    }
}

fn chalcogen_atomic_number(chalcogen: AldehydeChalcogen) -> u8 {
    match chalcogen {
        AldehydeChalcogen::Sulfur => 16,
        AldehydeChalcogen::Selenium => 34,
        AldehydeChalcogen::Tellurium => 52,
    }
}

fn complete_chalcogen_suffix(oxygen_name: &str, chalcogen: AldehydeChalcogen) -> Option<String> {
    // P-66.6.3/Table 6.4: included-carbon names replace the terminal `al`
    // by `ethial`, `eselenal`, or `etellanal`; an external aldehydic carbon
    // replaces the whole `carbaldehyde` suffix.
    // P-66.6.3 explicitly disallows retained aldehyde stems for these
    // analogues.  Thus a (possibly substituted) retained `benzaldehyde`
    // parent becomes a systematic `benzenecarbo...aldehyde` name rather
    // than a fictitious thiobenzaldehyde-style PIN.
    if let Some(stem) = oxygen_name.strip_suffix("benzaldehyde") {
        let suffix = match chalcogen {
            AldehydeChalcogen::Sulfur => "benzenecarbothialdehyde",
            AldehydeChalcogen::Selenium => "benzenecarboselenaldehyde",
            AldehydeChalcogen::Tellurium => "benzenecarbotelluraldehyde",
        };
        return Some(format!("{stem}{suffix}"));
    }
    if let Some(stem) = oxygen_name.strip_suffix("carbaldehyde") {
        let suffix = match chalcogen {
            AldehydeChalcogen::Sulfur => "carbothialdehyde",
            AldehydeChalcogen::Selenium => "carboselenaldehyde",
            AldehydeChalcogen::Tellurium => "carbotelluraldehyde",
        };
        return Some(format!("{stem}{suffix}"));
    }
    let stem = oxygen_name.strip_suffix("al")?;
    if stem.ends_with("di") {
        return None;
    }
    let suffix = match chalcogen {
        AldehydeChalcogen::Sulfur => "ethial",
        AldehydeChalcogen::Selenium => "eselenal",
        AldehydeChalcogen::Tellurium => "etellanal",
    };
    Some(format!("{stem}{suffix}"))
}

fn oxygen_name_from_complete_chalcogen_name(name: &str) -> Option<(String, AldehydeChalcogen)> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        let benzene_suffix = match chalcogen {
            AldehydeChalcogen::Sulfur => "benzenecarbothialdehyde",
            AldehydeChalcogen::Selenium => "benzenecarboselenaldehyde",
            AldehydeChalcogen::Tellurium => "benzenecarbotelluraldehyde",
        };
        if let Some(stem) = name.strip_suffix(benzene_suffix) {
            return Some((format!("{stem}benzaldehyde"), chalcogen));
        }
        let (suffix, oxygen_suffix) = match chalcogen {
            AldehydeChalcogen::Sulfur => ("carbothialdehyde", "carbaldehyde"),
            AldehydeChalcogen::Selenium => ("carboselenaldehyde", "carbaldehyde"),
            AldehydeChalcogen::Tellurium => ("carbotelluraldehyde", "carbaldehyde"),
        };
        if let Some(stem) = name.strip_suffix(suffix) {
            return Some((format!("{stem}{oxygen_suffix}"), chalcogen));
        }
        let suffix = match chalcogen {
            AldehydeChalcogen::Sulfur => "ethial",
            AldehydeChalcogen::Selenium => "eselenal",
            AldehydeChalcogen::Tellurium => "etellanal",
        };
        if let Some(stem) = name.strip_suffix(suffix) {
            return Some((format!("{stem}al"), chalcogen));
        }
    }
    None
}

fn generated_complete_chalcogen_aldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, AldehydeChalcogen)>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut matches = Vec::new();
    for chalcogen in ALDEHYDE_CHALCOGENS {
        let atomic_number = chalcogen_atomic_number(chalcogen);
        let atoms = (0..indexed.atoms.len())
            .filter(|atom| {
                if indexed.atoms[*atom].atomic_number != atomic_number
                    || indexed.atoms[*atom].formal_charge != 0
                    || indexed.atoms[*atom].radical != RadicalState::None
                    || indexed.atoms[*atom].implicit_hydrogens != 0
                    || indexed.adjacency[*atom].len() != 1
                {
                    return false;
                }
                let carbon = indexed.adjacency[*atom][0];
                indexed.atoms[carbon].atomic_number == 6
                    && indexed.atoms[carbon].formal_charge == 0
                    && indexed.atoms[carbon].implicit_hydrogens == 1
                    && indexed.bond_kind(*atom, carbon) == Some(BondKind::Double)
            })
            .collect::<Vec<_>>();
        if atoms.is_empty() {
            continue;
        }
        let mut aldehyde = graph.clone();
        for atom in &atoms {
            aldehyde.atoms[*atom].atomic_number = 8;
        }
        aldehyde.validate().map_err(invalid)?;
        let Ok(base) = name_with_kind(&aldehyde, NameKind::Preferred) else {
            continue;
        };
        if atoms.len() > 1 && !multiplicative_carbaldehyde_suffix_matches(&base.name, atoms.len()) {
            continue;
        }
        let Some(name) = complete_chalcogen_suffix(&base.name, chalcogen) else {
            continue;
        };
        matches.push((name, chalcogen));
    }
    matches.sort_by(|left, right| left.0.cmp(&right.0));
    matches.dedup_by(|left, right| left.0 == right.0);
    Ok((matches.len() == 1).then(|| matches.remove(0)))
}

fn multiplicative_carbaldehyde_suffix_matches(name: &str, count: usize) -> bool {
    (2..MULTIPLIERS.len()).contains(&count)
        && name.ends_with(&format!("{}carbaldehyde", MULTIPLIERS[count]))
}

fn parse_generated_complete_chalcogen_aldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((oxygen_name, chalcogen)) = oxygen_name_from_complete_chalcogen_name(name) else {
        return Ok(None);
    };
    let Ok(parsed) = parse_p66_6(&oxygen_name, NameKind::Preferred) else {
        return Ok(None);
    };
    let indexed = IndexedGraph::from_chemical_graph(&parsed.graph).map_err(invalid)?;
    let oxygens = (0..indexed.atoms.len())
        .filter(|oxygen| {
            indexed.atoms[*oxygen].atomic_number == 8
                && indexed.atoms[*oxygen].formal_charge == 0
                && indexed.atoms[*oxygen].radical == RadicalState::None
                && indexed.atoms[*oxygen].implicit_hydrogens == 0
                && indexed.adjacency[*oxygen].len() == 1
                && indexed.atoms[indexed.adjacency[*oxygen][0]].atomic_number == 6
                && indexed.atoms[indexed.adjacency[*oxygen][0]].implicit_hydrogens == 1
                && indexed.bond_kind(*oxygen, indexed.adjacency[*oxygen][0])
                    == Some(BondKind::Double)
        })
        .collect::<Vec<_>>();
    if oxygens.is_empty()
        || (oxygens.len() > 1
            && !multiplicative_carbaldehyde_suffix_matches(&oxygen_name, oxygens.len()))
    {
        return Ok(None);
    }
    let mut graph = parsed.graph;
    for oxygen in oxygens {
        graph.atoms[oxygen].atomic_number = chalcogen_atomic_number(chalcogen);
    }
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

fn generated_subordinate_chalcogen_aldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, AldehydeChalcogen)>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut matches = Vec::new();
    for chalcogen in ALDEHYDE_CHALCOGENS {
        for atom in 0..indexed.atoms.len() {
            let candidate = &indexed.atoms[atom];
            if candidate.atomic_number != chalcogen_atomic_number(chalcogen)
                || candidate.formal_charge != 0
                || candidate.radical != RadicalState::None
                || candidate.implicit_hydrogens != 0
                || indexed.adjacency[atom].len() != 1
            {
                continue;
            }
            let carbon = indexed.adjacency[atom][0];
            if indexed.atoms[carbon].atomic_number != 6
                || indexed.atoms[carbon].formal_charge != 0
                || indexed.atoms[carbon].implicit_hydrogens != 1
                || indexed.bond_kind(atom, carbon) != Some(BondKind::Double)
            {
                continue;
            }
            let mut oxygen_parent = graph.clone();
            oxygen_parent.atoms[atom].atomic_number = 8;
            oxygen_parent.validate().map_err(invalid)?;
            let Ok(base) = name_with_kind(&oxygen_parent, NameKind::Preferred) else {
                continue;
            };
            // P-66.6.3 applies this transformation only when the aldehyde
            // carbon is outside the senior parent and therefore appears as
            // `formyl`.  A suffix aldehyde belongs to the complete-name path.
            if base.name.match_indices("formyl").count() != 1 {
                continue;
            }
            let prefix = chalcogen_aldehyde_prefix_name(chalcogen, true);
            matches.push((
                base.name.replacen("formyl", &format!("({prefix})"), 1),
                chalcogen,
            ));
        }
    }
    matches.sort_by(|left, right| left.0.cmp(&right.0));
    matches.dedup_by(|left, right| left.0 == right.0);
    Ok((matches.len() == 1).then(|| matches.remove(0)))
}

fn parse_generated_subordinate_chalcogen_aldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        let prefix = chalcogen_aldehyde_prefix_name(chalcogen, true);
        let marker = format!("({prefix})");
        if name.match_indices(&marker).count() != 1 {
            continue;
        }
        let oxygen_name = name.replacen(&marker, "formyl", 1);
        let Ok(parsed) = parse_p66_6(&oxygen_name, NameKind::Preferred) else {
            continue;
        };
        let indexed = IndexedGraph::from_chemical_graph(&parsed.graph).map_err(invalid)?;
        let oxygens = (0..indexed.atoms.len())
            .filter(|oxygen| {
                indexed.atoms[*oxygen].atomic_number == 8
                    && indexed.atoms[*oxygen].formal_charge == 0
                    && indexed.atoms[*oxygen].radical == RadicalState::None
                    && indexed.atoms[*oxygen].implicit_hydrogens == 0
                    && indexed.adjacency[*oxygen].len() == 1
                    && indexed.atoms[indexed.adjacency[*oxygen][0]].atomic_number == 6
                    && indexed.atoms[indexed.adjacency[*oxygen][0]].implicit_hydrogens == 1
                    && indexed.bond_kind(*oxygen, indexed.adjacency[*oxygen][0])
                        == Some(BondKind::Double)
            })
            .collect::<Vec<_>>();
        if oxygens.len() != 1 {
            continue;
        }
        let mut graph = parsed.graph;
        graph.atoms[oxygens[0]].atomic_number = chalcogen_atomic_number(chalcogen);
        graph.validate().map_err(invalid)?;
        return Ok(Some(graph));
    }
    Ok(None)
}

fn generated_subordinate_chalcogen_aldehyde_result(
    name: &str,
    chalcogen: AldehydeChalcogen,
) -> NamingResult {
    let prefix = chalcogen_aldehyde_prefix_name(chalcogen, true);
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.3.subordinate-methanechalcogenoyl.generated".into(),
            source_section: "P-66.6.3/Table 6.4/P-41".into(),
            summary: format!(
                "selected and numbered the senior oxygen-aldehyde parent, then replaced its formyl prefix by preferred {prefix}"
            ),
        }],
        warnings: Vec::new(),
    }
}

fn generated_subordinate_chalcogenylidene_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, AldehydeChalcogen)>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut matches = Vec::new();
    for chalcogen in ALDEHYDE_CHALCOGENS {
        for atom in 0..indexed.atoms.len() {
            let candidate = &indexed.atoms[atom];
            if candidate.atomic_number != chalcogen_atomic_number(chalcogen)
                || candidate.formal_charge != 0
                || candidate.radical != RadicalState::None
                || candidate.implicit_hydrogens != 0
                || indexed.adjacency[atom].len() != 1
            {
                continue;
            }
            let carbon = indexed.adjacency[atom][0];
            // The Table 6.4 `chalcogenylidene` prefixes replace a carbonyl
            // oxygen already included in the parent.  Exclude H-C(=X)-,
            // which belongs to the methanechalcogenoyl/aldehyde routes.
            if indexed.atoms[carbon].atomic_number != 6
                || indexed.atoms[carbon].formal_charge != 0
                || indexed.atoms[carbon].implicit_hydrogens != 0
                || indexed.bond_kind(atom, carbon) != Some(BondKind::Double)
            {
                continue;
            }
            let mut oxygen_parent = graph.clone();
            oxygen_parent.atoms[atom].atomic_number = 8;
            oxygen_parent.validate().map_err(invalid)?;
            let Ok(base) = name_with_kind(&oxygen_parent, NameKind::Preferred) else {
                continue;
            };
            if base.name.match_indices("oxo").count() != 1 {
                continue;
            }
            let prefix = chalcogen_aldehyde_prefix_name(chalcogen, false);
            matches.push((base.name.replacen("oxo", prefix, 1), chalcogen));
        }
    }
    matches.sort_by(|left, right| left.0.cmp(&right.0));
    matches.dedup_by(|left, right| left.0 == right.0);
    Ok((matches.len() == 1).then(|| matches.remove(0)))
}

fn parse_generated_subordinate_chalcogenylidene_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        let prefix = chalcogen_aldehyde_prefix_name(chalcogen, false);
        if name.match_indices(prefix).count() != 1 {
            continue;
        }
        let oxygen_name = name.replacen(prefix, "oxo", 1);
        let Ok(parsed) = parse_p66_6(&oxygen_name, NameKind::Preferred) else {
            continue;
        };
        let indexed = IndexedGraph::from_chemical_graph(&parsed.graph).map_err(invalid)?;
        let oxygens = (0..indexed.atoms.len())
            .filter(|oxygen| {
                indexed.atoms[*oxygen].atomic_number == 8
                    && indexed.atoms[*oxygen].formal_charge == 0
                    && indexed.atoms[*oxygen].radical == RadicalState::None
                    && indexed.atoms[*oxygen].implicit_hydrogens == 0
                    && indexed.adjacency[*oxygen].len() == 1
                    && indexed.atoms[indexed.adjacency[*oxygen][0]].atomic_number == 6
                    && indexed.atoms[indexed.adjacency[*oxygen][0]].implicit_hydrogens == 0
                    && indexed.bond_kind(*oxygen, indexed.adjacency[*oxygen][0])
                        == Some(BondKind::Double)
            })
            .collect::<Vec<_>>();
        if oxygens.len() != 1 {
            continue;
        }
        let mut graph = parsed.graph;
        graph.atoms[oxygens[0]].atomic_number = chalcogen_atomic_number(chalcogen);
        graph.validate().map_err(invalid)?;
        return Ok(Some(graph));
    }
    Ok(None)
}

fn generated_subordinate_chalcogenylidene_result(
    name: &str,
    chalcogen: AldehydeChalcogen,
) -> NamingResult {
    let prefix = chalcogen_aldehyde_prefix_name(chalcogen, false);
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.3.subordinate-chalcogenylidene.generated".into(),
            source_section: "P-66.6.3/Table 6.4/P-66.6.4".into(),
            summary: format!(
                "selected and numbered the complete oxygen aldehyde parent, then replaced its internal oxo prefix by preferred {prefix}"
            ),
        }],
        warnings: Vec::new(),
    }
}

fn generated_complete_chalcogen_aldehyde_result(
    name: &str,
    chalcogen: AldehydeChalcogen,
) -> NamingResult {
    let element = match chalcogen {
        AldehydeChalcogen::Sulfur => "sulfur",
        AldehydeChalcogen::Selenium => "selenium",
        AldehydeChalcogen::Tellurium => "tellurium",
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.6.3.complete-{element}-aldehyde.generated"),
            source_section: "P-66.6.3/Table 6.4/P-66.6.4".into(),
            summary: format!(
                "restored the oxygen aldehyde to select and name its complete parent, retained every subordinate prefix, then replaced aldehydic oxygen by {element} and changed only the suffix"
            ),
        }],
        warnings: Vec::new(),
    }
}

fn linear_chalcogen_aldehyde_name(
    carbons: usize,
    chalcogen: AldehydeChalcogen,
    dialdehyde: bool,
) -> String {
    let ending = match (chalcogen, dialdehyde) {
        (AldehydeChalcogen::Sulfur, false) => "thial",
        (AldehydeChalcogen::Selenium, false) => "selenal",
        (AldehydeChalcogen::Tellurium, false) => "tellanal",
        (AldehydeChalcogen::Sulfur, true) => "dithial",
        (AldehydeChalcogen::Selenium, true) => "diselenal",
        (AldehydeChalcogen::Tellurium, true) => "ditellanal",
    };
    format!("{}ane{ending}", ALKANE_ROOTS[carbons])
}

fn chalcogen_aldehyde_prefix_name(
    chalcogen: AldehydeChalcogen,
    external_carbon: bool,
) -> &'static str {
    match (chalcogen, external_carbon) {
        (AldehydeChalcogen::Sulfur, false) => "sulfanylidene",
        (AldehydeChalcogen::Selenium, false) => "selanylidene",
        (AldehydeChalcogen::Tellurium, false) => "tellanylidene",
        (AldehydeChalcogen::Sulfur, true) => "methanethioyl",
        (AldehydeChalcogen::Selenium, true) => "methaneselenoyl",
        (AldehydeChalcogen::Tellurium, true) => "methanetelluroyl",
    }
}

fn chalcogen_aldehyde_prefix_graph(
    chalcogen: AldehydeChalcogen,
    external_carbon: bool,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if external_carbon {
        let mut graph = linear_chalcogen_aldehyde_graph(1, chalcogen, false)?;
        let carbon = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.atomic_number == 6)
            .ok_or_else(|| invalid("P-66.6.3 methanechalcogenoyl prefix has no carbon"))?;
        carbon.implicit_hydrogens = carbon
            .implicit_hydrogens
            .checked_sub(1)
            .ok_or_else(|| invalid("P-66.6.3 prefix carbon has no removable hydrogen"))?;
        // GraphV1 preserves the legacy open-shell marker alongside the
        // typed free-valence topology for compatibility with P-29/P-65.
        carbon.radical = RadicalState::Doublet;
        let atom = carbon.id.clone();
        graph
            .set_free_valence_topology(FreeValenceTopologyV1 {
                sites: vec![FreeValenceSiteV1 {
                    atom,
                    order: FreeValenceOrderV1::Single,
                }],
            })
            .map_err(invalid)?;
        graph.validate().map_err(invalid)?;
        return Ok(graph);
    }

    let symbol = match chalcogen {
        // P-66.6.3/Table6.4 and P-29.3.1: start from the real
        // hydride, then remove two H to create the typed divalent group.
        AldehydeChalcogen::Sulfur => "[SH2]",
        AldehydeChalcogen::Selenium => "[SeH2]",
        AldehydeChalcogen::Tellurium => "[TeH2]",
    };
    let mut graph = crate::smiles::parse_smiles(symbol).map_err(invalid)?;
    let atom = graph
        .atoms
        .first_mut()
        .ok_or_else(|| invalid("P-66.6.3 chalcogenylidene prefix has no atom"))?;
    atom.implicit_hydrogens = 0;
    // P-29.3.1 represents one double free valence with the corresponding
    // triplet compatibility marker; keep the P-66 table graph identical.
    atom.radical = RadicalState::Triplet;
    let atom = atom.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom,
                order: FreeValenceOrderV1::Double,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_chalcogen_aldehyde_prefix_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        for external_carbon in [false, true] {
            if graph
                .is_isomorphic_to(&chalcogen_aldehyde_prefix_graph(
                    chalcogen,
                    external_carbon,
                )?)
                .map_err(invalid)?
            {
                return Ok(Some(
                    chalcogen_aldehyde_prefix_name(chalcogen, external_carbon).into(),
                ));
            }
        }
    }
    Ok(None)
}

fn parse_generated_chalcogen_aldehyde_prefix_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        for external_carbon in [false, true] {
            if name == chalcogen_aldehyde_prefix_name(chalcogen, external_carbon) {
                return chalcogen_aldehyde_prefix_graph(chalcogen, external_carbon).map(Some);
            }
        }
    }
    Ok(None)
}

fn generated_chalcogen_aldehyde_prefix_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.3.table-6.4.preferred-prefix.generated".into(),
            source_section: "P-66.6.3/Table 6.4".into(),
            summary: "selected the preferred chalcogenylidene or methanechalcogenoyl prefix and encoded its typed open valence".into(),
        }],
        warnings: Vec::new(),
    }
}

const CYCLIC_ACETAL_PAIRS: [(u8, u8); 10] = [
    (8, 8),
    (8, 16),
    (8, 34),
    (8, 52),
    (16, 16),
    (16, 34),
    (16, 52),
    (34, 34),
    (34, 52),
    (52, 52),
];

fn cyclic_acetal_parent(pair: (u8, u8)) -> Result<(String, &'static str), NamingFailure> {
    let name = match pair {
        (8, 8) => "1,3-dioxolane",
        (8, 16) => "1,3-oxathiolane",
        (8, 34) => "1,3-oxaselenolane",
        (8, 52) => "1,3-oxatellurolane",
        (16, 16) => "1,3-dithiolane",
        (16, 34) => "1,3-thiaselenolane",
        (16, 52) => "1,3-thiatellurolane",
        (34, 34) => "1,3-diselenolane",
        (34, 52) => "1,3-selenatellurolane",
        (52, 52) => "1,3-ditellurolane",
        _ => return Err(invalid("P-66.6.5.3 cyclic acetal chalcogen pair")),
    };
    Ok((
        format!(
            "{}1C{}CC1",
            acetal_chalcogen_symbol(pair.0),
            acetal_chalcogen_symbol(pair.1)
        ),
        name,
    ))
}

fn render_2_organyl_cyclic_acetal(prefix: &str, pair: (u8, u8)) -> Result<String, NamingFailure> {
    let cited = if prefix.contains('-') || prefix.contains('(') {
        format!("({prefix})")
    } else {
        prefix.into()
    };
    Ok(format!("2-{cited}-{}", cyclic_acetal_parent(pair)?.1))
}

fn generated_2_organyl_cyclic_acetal_name(
    graph: &ChemicalGraphV1,
    pair: (u8, u8),
) -> Result<Option<String>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let expected_heteroatoms = vec![pair.0, pair.1];
    let base = crate::smiles::parse_smiles(&cyclic_acetal_parent(pair)?.0).map_err(invalid)?;
    let mut matches = Vec::new();
    for center in 0..indexed.atoms.len() {
        if indexed.atoms[center].atomic_number != 6 || indexed.atoms[center].implicit_hydrogens != 1
        {
            continue;
        }
        let mut heteroatoms = indexed.adjacency[center]
            .iter()
            .map(|neighbor| indexed.atoms[*neighbor].atomic_number)
            .filter(|atomic_number| ACETAL_HETEROATOMS.contains(atomic_number))
            .collect::<Vec<_>>();
        heteroatoms.sort_unstable();
        if heteroatoms != expected_heteroatoms {
            continue;
        }
        for branch in indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 6)
        {
            let (fragment, selected) = super::p66_polyfunctional_amides::detached_n_substituent(
                graph, &indexed, center, branch,
            )?;
            let mut residue = graph.clone();
            let removed = selected
                .iter()
                .map(|index| indexed.atoms[*index].id.clone())
                .collect::<HashSet<_>>();
            residue.atoms.retain(|atom| !removed.contains(&atom.id));
            residue.bonds.retain(|bond| {
                !removed.contains(&bond.atoms[0]) && !removed.contains(&bond.atoms[1])
            });
            for component in &mut residue.components {
                component.atoms.retain(|atom| !removed.contains(atom));
            }
            let center_id = &indexed.atoms[center].id;
            let Some(center_atom) = residue.atoms.iter_mut().find(|atom| atom.id == *center_id)
            else {
                continue;
            };
            center_atom.implicit_hydrogens += 1;
            residue.validate().map_err(invalid)?;
            if !residue.is_isomorphic_to(&base).map_err(invalid)? {
                continue;
            }
            let prefix = match super::p66_polyfunctional_amides::name_detached_prefix(&fragment) {
                Ok(prefix) => prefix,
                Err(_)
                    if fragment
                        .is_isomorphic_to(&parse_p29_organyl_prefix_for_ether("phenyl")?)
                        .map_err(invalid)? =>
                {
                    "phenyl".into()
                }
                Err(_) => continue,
            };
            matches.push(render_2_organyl_cyclic_acetal(&prefix, pair)?);
        }
    }
    matches.sort();
    matches.dedup();
    Ok((matches.len() == 1).then(|| matches.remove(0)))
}

fn parse_2_organyl_cyclic_acetal_name(
    name: &str,
    pair: (u8, u8),
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let parent = cyclic_acetal_parent(pair)?;
    let suffix = format!("-{}", parent.1);
    let Some(prefix) = name
        .strip_prefix("2-")
        .and_then(|value| value.strip_suffix(&suffix))
    else {
        return Ok(None);
    };
    let prefix = prefix
        .strip_prefix('(')
        .and_then(|value| value.strip_suffix(')'))
        .unwrap_or(prefix);
    let Ok(fragment) = parse_p29_organyl_prefix_for_ether(prefix) else {
        return Ok(None);
    };
    let mut graph = crate::smiles::parse_smiles(&parent.0).map_err(invalid)?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let expected_heteroatoms = vec![pair.0, pair.1];
    let centers = (0..indexed.atoms.len())
        .filter(|center| {
            if indexed.atoms[*center].atomic_number != 6
                || indexed.atoms[*center].implicit_hydrogens != 2
            {
                return false;
            }
            let mut heteroatoms = indexed.adjacency[*center]
                .iter()
                .map(|neighbor| indexed.atoms[*neighbor].atomic_number)
                .filter(|atomic_number| ACETAL_HETEROATOMS.contains(atomic_number))
                .collect::<Vec<_>>();
            heteroatoms.sort_unstable();
            heteroatoms == expected_heteroatoms
        })
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Ok(None);
    }
    let center_id = indexed.atoms[centers[0]].id.clone();
    attach_p29_single_valence_fragment(&mut graph, &center_id, fragment, 1)?;
    if generated_2_organyl_cyclic_acetal_name(&graph, pair)?.as_deref() != Some(name) {
        return Ok(None);
    }
    Ok(Some(graph))
}

fn generated_2_alkyl_1_3_dioxolane_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    generated_2_organyl_cyclic_acetal_name(graph, (8, 8))
}

fn parse_generated_2_alkyl_1_3_dioxolane_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    parse_2_organyl_cyclic_acetal_name(name, (8, 8))
}

fn generated_cyclic_acetal_result(name: &str) -> NamingResult {
    // P-66.6.5.1.2: cyclic acetals used as the principal characteristic
    // group are expressed by heterocycle nomenclature and are PINs here.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.5.1.2.2-alkyl-1,3-dioxolane.generated".into(),
            source_section: "P-66.6.5.1.2/P-22.2/P-29".into(),
            summary: "recognized the five-membered cyclic acetal as a 1,3-dioxolane heterocycle, detached and named its complete P-29 organyl fragment, and cited that substituent at position 2".into(),
        }],
        warnings: Vec::new(),
    }
}

fn generated_2_alkyl_1_3_oxathiolane_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for pair in CYCLIC_ACETAL_PAIRS
        .into_iter()
        .filter(|pair| *pair != (8, 8))
    {
        if let Some(name) = generated_2_organyl_cyclic_acetal_name(graph, pair)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn parse_generated_2_alkyl_1_3_oxathiolane_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for pair in CYCLIC_ACETAL_PAIRS
        .into_iter()
        .filter(|pair| *pair != (8, 8))
    {
        if let Some(graph) = parse_2_organyl_cyclic_acetal_name(name, pair)? {
            return Ok(Some(graph));
        }
    }
    Ok(None)
}

fn generated_cyclic_monothioacetal_result(name: &str) -> NamingResult {
    // P-66.6.5.3: a cyclic sulfur analogue used as the principal function
    // is expressed by heterocycle nomenclature and is a PIN here.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.5.3.2-alkyl-1,3-oxathiolane.generated".into(),
            source_section: "P-66.6.5.3/P-22.2/P-29".into(),
            summary: "recognized the five-membered cyclic monothioacetal as a 1,3-oxathiolane heterocycle, detached and named its complete P-29 organyl fragment, and cited that substituent at position 2".into(),
        }],
        warnings: Vec::new(),
    }
}

fn spiro_chalcogen_prefix(pair: (u8, u8), locants: (usize, usize)) -> String {
    let stem = |atomic_number| match atomic_number {
        8 => "oxa",
        16 => "thia",
        34 => "selena",
        52 => "tellura",
        _ => unreachable!("validated P-66.6.5 spiro chalcogen"),
    };
    if pair.0 == pair.1 {
        format!("{},{}-di{}", locants.0, locants.1, stem(pair.0))
    } else {
        format!(
            "{}-{}-{}-{}",
            locants.0,
            stem(pair.0),
            locants.1,
            stem(pair.1)
        )
    }
}

fn cyclic_spiroketal_name(
    carbon_contribution: usize,
    hetero_contribution: usize,
    pair: (u8, u8),
) -> Result<String, NamingFailure> {
    let total_atoms = carbon_contribution + hetero_contribution + 1;
    if total_atoms >= ALKANE_ROOTS.len() {
        return Err(unsupported(
            "P-24 spiro parent exceeds the current alkane-root vocabulary",
        ));
    }
    // P-24.1.2: number the smaller ring first.  When both contributions
    // are equal, the heteroatom locants decide in favor of the ketal ring,
    // as in the printed 1-oxa-4-selenaspiro[4.4]nonane example.
    let hetero_locants = if hetero_contribution <= carbon_contribution {
        (1, hetero_contribution)
    } else {
        (
            carbon_contribution + 1,
            carbon_contribution + hetero_contribution,
        )
    };
    Ok(format!(
        "{}spiro[{}.{}]{}ane",
        spiro_chalcogen_prefix(pair, hetero_locants),
        carbon_contribution.min(hetero_contribution),
        carbon_contribution.max(hetero_contribution),
        ALKANE_ROOTS[total_atoms]
    ))
}

fn cyclic_spiroketal_graph(
    carbon_contribution: usize,
    hetero_contribution: usize,
    pair: (u8, u8),
) -> Result<ChemicalGraphV1, NamingFailure> {
    if carbon_contribution < 2
        || hetero_contribution < 4
        || !CYCLIC_ACETAL_PAIRS.contains(&pair)
        || carbon_contribution + hetero_contribution + 1 >= ALKANE_ROOTS.len()
    {
        return Err(invalid("P-66.6.5 cyclic spiroketal family"));
    }
    let smiles = format!(
        "C12({}1){}{}{}2",
        "C".repeat(carbon_contribution),
        acetal_chalcogen_symbol(pair.0),
        "C".repeat(hetero_contribution - 2),
        acetal_chalcogen_symbol(pair.1),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn classify_cyclic_spiroketal(
    graph: &ChemicalGraphV1,
) -> Result<Option<(usize, usize, (u8, u8))>, NamingFailure> {
    // P-66.6.5.1.2/P-24: a simple cyclic ketal has exactly one carbon spiro
    // atom.  Removing it leaves two unbranched ring paths: an all-carbon path
    // and a path whose endpoints are O/S/Se/Te and whose interior is carbon.
    // Derive that topology first, then perform one exact isomorphism check;
    // this avoids testing the graph against every representable spiro parent.
    if graph.components.len() != 1
        || !graph.stereo.is_empty()
        || graph.atoms.len() >= ALKANE_ROOTS.len()
        || graph
            .atoms
            .iter()
            .any(|atom| !matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52))
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let candidates = (0..indexed.atoms.len())
        .filter(|center| {
            indexed.atoms[*center].atomic_number == 6
                && indexed.adjacency[*center].len() == 4
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| indexed.atoms[**neighbor].atomic_number == 6)
                    .count()
                    == 2
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        ACETAL_HETEROATOMS.contains(&indexed.atoms[**neighbor].atomic_number)
                    })
                    .count()
                    == 2
        })
        .collect::<Vec<_>>();
    if candidates.len() != 1 {
        return Ok(None);
    }
    let center = candidates[0];
    let mut unseen = (0..indexed.atoms.len())
        .filter(|atom| *atom != center)
        .collect::<HashSet<_>>();
    let mut paths = Vec::new();
    while let Some(start) = unseen.iter().next().copied() {
        let mut stack = vec![start];
        let mut path = Vec::new();
        unseen.remove(&start);
        while let Some(atom) = stack.pop() {
            path.push(atom);
            for neighbor in &indexed.adjacency[atom] {
                if *neighbor != center && unseen.remove(neighbor) {
                    stack.push(*neighbor);
                }
            }
        }
        paths.push(path);
    }
    if paths.len() != 2 {
        return Ok(None);
    }
    let mut carbon_contribution = None;
    let mut hetero = None;
    for path in paths {
        let internal_edges = path
            .iter()
            .map(|atom| {
                indexed.adjacency[*atom]
                    .iter()
                    .filter(|neighbor| **neighbor != center && path.contains(neighbor))
                    .count()
            })
            .sum::<usize>()
            / 2;
        let center_neighbors = path
            .iter()
            .copied()
            .filter(|atom| indexed.adjacency[*atom].contains(&center))
            .collect::<Vec<_>>();
        if internal_edges + 1 != path.len() || center_neighbors.len() != 2 {
            return Ok(None);
        }
        if path
            .iter()
            .all(|atom| indexed.atoms[*atom].atomic_number == 6)
        {
            carbon_contribution = Some(path.len());
            continue;
        }
        if path.len() < 4
            || !center_neighbors
                .iter()
                .all(|atom| ACETAL_HETEROATOMS.contains(&indexed.atoms[*atom].atomic_number))
            || path.iter().any(|atom| {
                !center_neighbors.contains(atom) && indexed.atoms[*atom].atomic_number != 6
            })
        {
            return Ok(None);
        }
        let mut pair = (
            indexed.atoms[center_neighbors[0]].atomic_number,
            indexed.atoms[center_neighbors[1]].atomic_number,
        );
        if pair.0 > pair.1 {
            pair = (pair.1, pair.0);
        }
        hetero = Some((path.len(), pair));
    }
    let (Some(carbon_contribution), Some((hetero_contribution, pair))) =
        (carbon_contribution, hetero)
    else {
        return Ok(None);
    };
    let candidate = cyclic_spiroketal_graph(carbon_contribution, hetero_contribution, pair)?;
    graph
        .is_isomorphic_to(&candidate)
        .map_err(invalid)
        .map(|matches| matches.then_some((carbon_contribution, hetero_contribution, pair)))
}

fn generated_cyclic_spiroketal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, (u8, u8))>, NamingFailure> {
    // P-66.6.5.1.2/P-24/P-66.6.5.3: cyclic ketals are spiro parents.  Cover
    // every simple carbon ring and O/S/Se/Te ketal ring representable by the
    // current C20 parent-root vocabulary, rather than only ethylene ketals.
    let Some((carbon_contribution, hetero_contribution, pair)) = classify_cyclic_spiroketal(graph)?
    else {
        return Ok(None);
    };
    Ok(Some((
        cyclic_spiroketal_name(carbon_contribution, hetero_contribution, pair)?,
        pair,
    )))
}

fn parse_generated_cyclic_spiroketal_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for carbon_contribution in 2..ALKANE_ROOTS.len() {
        for hetero_contribution in 4..ALKANE_ROOTS.len() {
            if carbon_contribution + hetero_contribution + 1 >= ALKANE_ROOTS.len() {
                continue;
            }
            for pair in CYCLIC_ACETAL_PAIRS {
                if name == cyclic_spiroketal_name(carbon_contribution, hetero_contribution, pair)? {
                    return cyclic_spiroketal_graph(carbon_contribution, hetero_contribution, pair)
                        .map(Some);
                }
            }
        }
    }
    Ok(None)
}

fn generated_cyclic_spiroketal_result(name: &str, pair: (u8, u8)) -> NamingResult {
    // P-66.6.5.1.2/P-24/P-66.6.5.3: cyclic ketals are named as spiro parent
    // hydrides; all O/S/Se/Te replacement analogues follow the same construction.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if pair == (8, 8) {
                "en.iupac2013.p66.6.5.1.2.cyclic-spiroketal.generated"
            } else {
                "en.iupac2013.p66.6.5.3.cyclic-chalcogen-spiroketal.generated"
            }
            .into(),
            source_section: if pair == (8, 8) {
                "P-66.6.5.1.2/P-24"
            } else {
                "P-66.6.5.3/P-24"
            }
            .into(),
            summary: "recognized the two simple rings sharing the ketal carbon, ordered their P-24 spiro descriptors, numbered the smaller ring first, and applied the O/S/Se/Te replacement-prefix locants".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_linear_chalcogen_aldehyde_name(name: &str) -> Option<(usize, AldehydeChalcogen, bool)> {
    for chalcogen in ALDEHYDE_CHALCOGENS {
        for carbons in 1..ALKANE_ROOTS.len() {
            if name == linear_chalcogen_aldehyde_name(carbons, chalcogen, false) {
                return Some((carbons, chalcogen, false));
            }
        }
        for carbons in 2..ALKANE_ROOTS.len() {
            if name == linear_chalcogen_aldehyde_name(carbons, chalcogen, true) {
                return Some((carbons, chalcogen, true));
            }
        }
    }
    None
}

fn linear_chalcogen_aldehyde_graph(
    carbons: usize,
    chalcogen: AldehydeChalcogen,
    dialdehyde: bool,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let atom = match chalcogen {
        AldehydeChalcogen::Sulfur => "S",
        AldehydeChalcogen::Selenium => "[Se]",
        AldehydeChalcogen::Tellurium => "[Te]",
    };
    let smiles = if dialdehyde {
        format!("{atom}=C{}C={atom}", "C".repeat(carbons - 2))
    } else {
        format!("{}={atom}", "C".repeat(carbons))
    };
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_chalcogen_aldehyde_result(
    name: &str,
    chalcogen: AldehydeChalcogen,
    dialdehyde: bool,
) -> NamingResult {
    let element = match chalcogen {
        AldehydeChalcogen::Sulfur => "sulfur",
        AldehydeChalcogen::Selenium => "selenium",
        AldehydeChalcogen::Tellurium => "tellurium",
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.p66.6.3.linear-{}{}.generated",
                element,
                if dialdehyde {
                    "-dialdehyde"
                } else {
                    "-aldehyde"
                }
            ),
            source_section: "P-66.6.3/Table 6.4".into(),
            summary: format!(
                "replaced {} aldehydic oxygen{} by {element} and selected the systematic Table 6.4 suffix",
                if dialdehyde { "both" } else { "the" },
                if dialdehyde { " atoms" } else { "" }
            ),
        }],
        warnings: Vec::new(),
    }
}

fn alkoxy_name(carbons: usize) -> String {
    // P-29 retained contractions apply through butoxy; longer unbranched
    // groups keep the yloxy ending (for example, pentyloxy and decyloxy).
    match carbons {
        1..=4 => format!("{}oxy", ALKANE_ROOTS[carbons]),
        _ => format!("{}yloxy", ALKANE_ROOTS[carbons]),
    }
}

fn p29_alkyl_prefix_to_alkoxy(prefix: &str) -> Result<String, NamingFailure> {
    for (carbons, root) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        if prefix == format!("{root}yl") {
            return Ok(alkoxy_name(carbons));
        }
    }
    if prefix == "phenyl" {
        return Ok("phenoxy".into());
    }
    if prefix.starts_with("cyclo") {
        return Ok(format!("{prefix}oxy"));
    }
    if prefix
        .rsplit_once('-')
        .is_some_and(|(_, ending)| ending == "yl")
    {
        return Ok(format!("{prefix}oxy"));
    }
    prefix
        .strip_suffix("yl")
        .map(|stem| format!("{stem}oxy"))
        .ok_or_else(|| unsupported("P-66.6.5 O-acetal branch is not a monovalent alkyl prefix"))
}

fn p29_alkyl_prefix_to_chalcogen_term(
    prefix: &str,
    atomic_number: u8,
) -> Result<String, NamingFailure> {
    // P-66.6.5.1.1/P-66.6.5.3/P-29: cite one named organyl fragment
    // through the element-specific heteroatom prefix. Oxygen alone uses the
    // retained methoxy through butoxy contractions.
    if atomic_number == 8 {
        return p29_alkyl_prefix_to_alkoxy(prefix);
    }
    let ending = match atomic_number {
        16 => "sulfanyl",
        34 => "selanyl",
        52 => "tellanyl",
        _ => return Err(invalid("P-66.6.5 acetal chalcogen")),
    };
    Ok(format!("{prefix}{ending}"))
}

fn acetal_alkoxy_to_p29_prefix(alkoxy: &str) -> Option<String> {
    if let Some(prefix) = alkoxy.strip_suffix("yloxy") {
        return Some(format!("{prefix}yl"));
    }
    let stem = alkoxy.strip_suffix("oxy")?;
    for root in ALKANE_ROOTS.iter().skip(1) {
        if stem == *root {
            return Some(format!("{root}yl"));
        }
    }
    Some(format!("{stem}yl"))
}

fn acetal_chalcogen_term_to_p29_prefix(term: &str) -> Option<(u8, String)> {
    for (atomic_number, ending) in [(16, "sulfanyl"), (34, "selanyl"), (52, "tellanyl")] {
        if let Some(prefix) = term.strip_suffix(ending) {
            return prefix
                .ends_with("yl")
                .then(|| (atomic_number, prefix.into()));
        }
    }
    acetal_alkoxy_to_p29_prefix(term).map(|prefix| (8, prefix))
}

#[derive(Clone, PartialEq, Eq)]
struct P29AcetalTerm {
    atomic_number: u8,
    text: String,
}

fn indexed_subgraph_bonds_are_single(indexed: &IndexedGraph, atoms: &HashSet<usize>) -> bool {
    atoms.iter().copied().all(|left| {
        indexed.adjacency[left]
            .iter()
            .copied()
            .filter(|right| atoms.contains(right) && left < *right)
            .all(|right| indexed.bond_kind(left, right) == Some(BondKind::Single))
    })
}

fn render_p29_acyclic_acetal_name(parent_carbons: usize, terms: [P29AcetalTerm; 2]) -> String {
    let parent = format!("{}ane", ALKANE_ROOTS[parent_carbons]);
    render_p29_acetal_terms(&parent, terms)
}

fn render_p29_acetal_terms(parent: &str, terms: [P29AcetalTerm; 2]) -> String {
    render_p29_locanted_acetal_terms(parent, 1, terms)
}

fn render_p29_locanted_acetal_terms(
    parent: &str,
    locant: usize,
    mut terms: [P29AcetalTerm; 2],
) -> String {
    terms.sort_by_key(|term| {
        term.text
            .trim_start_matches(|character: char| {
                character.is_ascii_digit() || character == ',' || character == '-'
            })
            .to_string()
    });
    if terms[0] == terms[1] {
        if terms[0].atomic_number != 8 || terms[0].text.contains('-') || terms[0].text.contains('(')
        {
            return format!("{locant},{locant}-bis({}){parent}", terms[0].text);
        }
        return format!("{locant},{locant}-di{}{parent}", terms[0].text);
    }
    let cite = |term: &P29AcetalTerm| {
        if term.atomic_number != 8 || term.text.contains('-') || term.text.contains('(') {
            format!("({})", term.text)
        } else {
            term.text.clone()
        }
    };
    format!(
        "{locant}-{}-{locant}-{}{parent}",
        cite(&terms[0]),
        cite(&terms[1])
    )
}

fn generated_p29_acyclic_acetal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.5.1.1/P-29: this compositor is specifically the saturated
    // acyclic O,O-acetal route.  Reject other P-66 families before invoking
    // the substantially more expensive detached-fragment namer at each
    // possible centre.
    if graph
        .atoms
        .iter()
        .any(|atom| !matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52))
        || graph
            .atoms
            .iter()
            .filter(|atom| ACETAL_HETEROATOMS.contains(&atom.atomic_number))
            .count()
            != 2
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for center in 0..indexed.atoms.len() {
        if indexed.atoms[center].atomic_number != 6 {
            continue;
        }
        let heteroatoms = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| {
                ACETAL_HETEROATOMS.contains(&indexed.atoms[*neighbor].atomic_number)
                    && indexed.bond_kind(center, *neighbor) == Some(BondKind::Single)
            })
            .collect::<Vec<_>>();
        let carbon_neighbors = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if heteroatoms.len() != 2 || carbon_neighbors.len() > 1 {
            continue;
        }
        let mut covered = HashSet::from([center]);
        let parent_carbons = match terminal_parent_chain_length(
            graph,
            &indexed.adjacency,
            center,
            &carbon_neighbors,
            &mut covered,
        ) {
            Some(carbons) if (2..ALKANE_ROOTS.len()).contains(&carbons) => carbons,
            _ => continue,
        };
        if !indexed_subgraph_bonds_are_single(&indexed, &covered) {
            continue;
        }
        let mut terms = Vec::new();
        let mut valid = true;
        for heteroatom in heteroatoms {
            if indexed.atoms[heteroatom].implicit_hydrogens != 0
                || indexed.adjacency[heteroatom].len() != 2
            {
                valid = false;
                break;
            }
            let branch = indexed.adjacency[heteroatom]
                .iter()
                .copied()
                .find(|neighbor| *neighbor != center)
                .expect("acetal heteroatom has an organyl neighbor");
            let (fragment, selected) = super::p66_polyfunctional_amides::detached_n_substituent(
                graph, &indexed, heteroatom, branch,
            )?;
            let alkyl = match super::p66_polyfunctional_amides::name_detached_prefix(&fragment) {
                Ok(name) => name,
                Err(_) => {
                    valid = false;
                    break;
                }
            };
            covered.insert(heteroatom);
            covered.extend(selected);
            terms.push(P29AcetalTerm {
                atomic_number: indexed.atoms[heteroatom].atomic_number,
                text: p29_alkyl_prefix_to_chalcogen_term(
                    &alkyl,
                    indexed.atoms[heteroatom].atomic_number,
                )?,
            });
        }
        if valid && covered.len() == graph.atoms.len() && terms.len() == 2 {
            return Ok(Some(render_p29_acyclic_acetal_name(
                parent_carbons,
                [terms.remove(0), terms.remove(0)],
            )));
        }
    }
    Ok(None)
}

fn split_acetal_alkoxy_terms(prefix: &str) -> Option<[&str; 2]> {
    split_locanted_acetal_terms(prefix, 1)
}

fn split_locanted_acetal_terms(prefix: &str, locant: usize) -> Option<[&str; 2]> {
    let doubled = format!("{locant},{locant}-bis(");
    if let Some(term) = prefix
        .strip_prefix(&doubled)
        .and_then(|value| value.strip_suffix(')'))
    {
        return Some([term, term]);
    }
    if let Some(term) = prefix.strip_prefix(&format!("{locant},{locant}-di")) {
        return Some([term, term]);
    }
    let rest = prefix.strip_prefix(&format!("{locant}-"))?;
    let separator = format!("-{locant}-");
    let (first, rest) = if let Some(after_open) = rest.strip_prefix('(') {
        let close = after_open.find(')')?;
        (&after_open[..close], &after_open[close + 1..])
    } else {
        let split = rest.find(&separator)?;
        (&rest[..split], &rest[split..])
    };
    let second = rest
        .strip_prefix(&separator)?
        .strip_prefix('(')
        .and_then(|value| value.strip_suffix(')'))
        .unwrap_or_else(|| rest.strip_prefix(&separator).expect("prefix checked"));
    Some([first, second])
}

fn attach_p29_single_valence_fragment(
    graph: &mut ChemicalGraphV1,
    target_atom_id: &str,
    mut alkyl: ChemicalGraphV1,
    ordinal: usize,
) -> Result<(), NamingFailure> {
    let topology = alkyl.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(invalid(
            "P-29 heteroatom-bound organyl branch requires one single free valence",
        ));
    }
    let target = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == target_atom_id)
        .ok_or_else(|| invalid("P-29 fragment attachment target is absent"))?;
    target.implicit_hydrogens = target
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-29 fragment attachment target has no replaceable hydrogen"))?;
    let proximal = topology.sites[0].atom.clone();
    alkyl
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    alkyl
        .atoms
        .iter_mut()
        .find(|atom| atom.id == proximal)
        .ok_or_else(|| invalid("P-29 organyl attachment atom is absent"))?
        .radical = RadicalState::None;
    let tag = format!("p6665-o{ordinal}");
    let ids = alkyl
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("{tag}-{}", atom.id)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for atom in &mut alkyl.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut alkyl.bonds {
        bond.id = format!("{tag}-{}", bond.id);
        bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
    }
    let proximal = ids[&proximal].clone();
    graph.components[0]
        .atoms
        .extend(alkyl.atoms.iter().map(|atom| atom.id.clone()));
    graph.atoms.extend(alkyl.atoms);
    graph.bonds.extend(alkyl.bonds);
    graph.bonds.push(BondV1 {
        id: format!("{tag}-attachment"),
        atoms: [target_atom_id.into(), proximal],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)
}

fn parse_p29_acyclic_acetal_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 2..ALKANE_ROOTS.len() {
        let parent = format!("{}ane", ALKANE_ROOTS[parent_carbons]);
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        let Some(terms) = split_acetal_alkoxy_terms(prefix) else {
            continue;
        };
        let mut fragments = Vec::new();
        for term in terms {
            let Some((atomic_number, alkyl_name)) = acetal_chalcogen_term_to_p29_prefix(term)
            else {
                fragments.clear();
                break;
            };
            let Ok(fragment) = super::p66_polyfunctional_amides::parse_detached_prefix(&alkyl_name)
            else {
                fragments.clear();
                break;
            };
            fragments.push((atomic_number, fragment));
        }
        if fragments.len() != 2 {
            continue;
        }
        let mut graph = crate::smiles::parse_smiles(&format!(
            "{}({}){}",
            "C".repeat(parent_carbons),
            hydroxy_chalcogen_smiles(fragments[0].0),
            hydroxy_chalcogen_smiles(fragments[1].0),
        ))
        .map_err(invalid)?;
        let heteroatom_ids = graph
            .atoms
            .iter()
            .filter(|atom| {
                ACETAL_HETEROATOMS.contains(&atom.atomic_number) && atom.implicit_hydrogens == 1
            })
            .map(|atom| atom.id.clone())
            .collect::<Vec<_>>();
        if heteroatom_ids.len() != 2 {
            return Err(invalid(
                "P-66.6.5 acetal constructor lacks two hydrogen-bearing chalcogens",
            ));
        }
        for (ordinal, (heteroatom, (_, fragment))) in
            heteroatom_ids.iter().zip(fragments.into_iter()).enumerate()
        {
            attach_p29_single_valence_fragment(&mut graph, heteroatom, fragment, ordinal + 1)?;
        }
        return Ok(Some(graph));
    }
    Ok(None)
}

fn p29_acetal_term_at_heteroatom(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    center: usize,
    heteroatom: usize,
) -> Result<Option<(P29AcetalTerm, Vec<usize>)>, NamingFailure> {
    if indexed.atoms[heteroatom].implicit_hydrogens != 0 || indexed.adjacency[heteroatom].len() != 2
    {
        return Ok(None);
    }
    let branch = indexed.adjacency[heteroatom]
        .iter()
        .copied()
        .find(|neighbor| *neighbor != center)
        .expect("substituted acetal heteroatom has an organyl neighbor");
    let (fragment, selected) = super::p66_polyfunctional_amides::detached_n_substituent(
        graph, indexed, heteroatom, branch,
    )?;
    let Ok(name) = super::p66_polyfunctional_amides::name_detached_prefix(&fragment) else {
        return Ok(None);
    };
    Ok(Some((
        P29AcetalTerm {
            atomic_number: indexed.atoms[heteroatom].atomic_number,
            text: p29_alkyl_prefix_to_chalcogen_term(
                &name,
                indexed.atoms[heteroatom].atomic_number,
            )?,
        },
        selected,
    )))
}

fn generated_p29_cycloalkane_acetal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.5.1.1/P-66.6.5.3/P-29: a simple cycloalkane ketal keeps the
    // carbon ring as parent, while each O/S/Se/Te-bound organyl residue is a
    // separately nameable P-29 fragment.
    if graph
        .atoms
        .iter()
        .any(|atom| !matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52))
        || graph
            .atoms
            .iter()
            .filter(|atom| ACETAL_HETEROATOMS.contains(&atom.atomic_number))
            .count()
            != 2
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for center in 0..indexed.atoms.len() {
        if indexed.atoms[center].atomic_number != 6 {
            continue;
        }
        let heteroatoms = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&indexed.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        if heteroatoms.len() != 2 {
            continue;
        }
        let Some(ring) = simple_carbon_ring_from_center(graph, &indexed.adjacency, center) else {
            continue;
        };
        let mut covered = ring.iter().copied().collect::<HashSet<_>>();
        if !indexed_subgraph_bonds_are_single(&indexed, &covered) {
            continue;
        }
        let mut terms = Vec::new();
        for heteroatom in heteroatoms {
            let Some((term, selected)) =
                p29_acetal_term_at_heteroatom(graph, &indexed, center, heteroatom)?
            else {
                terms.clear();
                break;
            };
            covered.insert(heteroatom);
            covered.extend(selected);
            terms.push(term);
        }
        if terms.len() == 2 && covered.len() == graph.atoms.len() {
            return Ok(Some(render_p29_acetal_terms(
                &cycloalkane_parent_name(ring.len()),
                [terms.remove(0), terms.remove(0)],
            )));
        }
    }
    Ok(None)
}

fn parse_p29_cycloalkane_acetal_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        let parent = cycloalkane_parent_name(ring_size);
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        let Some(terms) = split_acetal_alkoxy_terms(prefix) else {
            continue;
        };
        let mut fragments = Vec::new();
        for term in terms {
            let Some((atomic_number, alkyl_name)) = acetal_chalcogen_term_to_p29_prefix(term)
            else {
                fragments.clear();
                break;
            };
            let Ok(fragment) = super::p66_polyfunctional_amides::parse_detached_prefix(&alkyl_name)
            else {
                fragments.clear();
                break;
            };
            fragments.push((atomic_number, fragment));
        }
        if fragments.len() != 2 {
            continue;
        }
        let mut graph = crate::smiles::parse_smiles(&format!(
            "C1({})({}){}1",
            hydroxy_chalcogen_smiles(fragments[0].0),
            hydroxy_chalcogen_smiles(fragments[1].0),
            "C".repeat(ring_size - 1),
        ))
        .map_err(invalid)?;
        let mut heteroatom_ids = graph
            .atoms
            .iter()
            .filter(|atom| {
                ACETAL_HETEROATOMS.contains(&atom.atomic_number) && atom.implicit_hydrogens == 1
            })
            .map(|atom| (atom.atomic_number, atom.id.clone()))
            .collect::<Vec<_>>();
        for (ordinal, (atomic_number, fragment)) in fragments.into_iter().enumerate() {
            let Some(index) = heteroatom_ids
                .iter()
                .position(|(candidate, _)| *candidate == atomic_number)
            else {
                return Err(invalid("P-66.6.5 cyclic acetal chalcogen mismatch"));
            };
            let (_, heteroatom_id) = heteroatom_ids.remove(index);
            attach_p29_single_valence_fragment(&mut graph, &heteroatom_id, fragment, ordinal + 1)?;
        }
        return Ok(Some(graph));
    }
    Ok(None)
}

fn generated_ring_p29_acetal_result(name: &str) -> NamingResult {
    let mut result = generated_acetal_result(name);
    result.decisions[0].rule_id = "en.iupac2013.p66.6.5.p29-cycloalkane-acetal.generated".into();
    result.decisions[0].source_section = "P-66.6.5.1.1/P-66.6.5.3/P-29".into();
    result.decisions[0].summary = "recognized a simple cycloalkane ketal centre, named both heteroatom-bound organyl fragments through P-29, and cited them at ring locant 1".into();
    result
}

fn generated_p29_internal_acetal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.5.1.1/P-66.6.5.3/P-29: join the two carbon paths through an
    // internal ketal centre, then name both heteroatom-bound branches with
    // the shared P-29 prefix engine.
    if graph
        .atoms
        .iter()
        .any(|atom| !matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52))
        || graph
            .atoms
            .iter()
            .filter(|atom| ACETAL_HETEROATOMS.contains(&atom.atomic_number))
            .count()
            != 2
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for center in 0..indexed.atoms.len() {
        if indexed.atoms[center].atomic_number != 6 {
            continue;
        }
        let heteroatoms = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&indexed.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        let carbon_neighbors = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if heteroatoms.len() != 2 || carbon_neighbors.len() != 2 {
            continue;
        }
        let mut covered = HashSet::from([center]);
        let mut parent_sides = Vec::new();
        for carbon in carbon_neighbors {
            let Some(chain) = linear_carbon_branch(graph, &indexed.adjacency, carbon, center)
            else {
                parent_sides.clear();
                break;
            };
            covered.extend(chain.iter().copied());
            parent_sides.push(chain.len());
        }
        if parent_sides.len() != 2 {
            continue;
        }
        let parent_carbons = parent_sides[0] + parent_sides[1] + 1;
        if parent_carbons >= ALKANE_ROOTS.len() {
            continue;
        }
        let locant = parent_sides[0].min(parent_sides[1]) + 1;
        if !indexed_subgraph_bonds_are_single(&indexed, &covered) {
            continue;
        }
        let mut terms = Vec::new();
        for heteroatom in heteroatoms {
            let Some((term, selected)) =
                p29_acetal_term_at_heteroatom(graph, &indexed, center, heteroatom)?
            else {
                terms.clear();
                break;
            };
            covered.insert(heteroatom);
            covered.extend(selected);
            terms.push(term);
        }
        if terms.len() == 2 && covered.len() == graph.atoms.len() {
            return Ok(Some(render_p29_locanted_acetal_terms(
                &format!("{}ane", ALKANE_ROOTS[parent_carbons]),
                locant,
                [terms.remove(0), terms.remove(0)],
            )));
        }
    }
    Ok(None)
}

fn parse_p29_internal_acetal_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        let parent = format!("{}ane", ALKANE_ROOTS[parent_carbons]);
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        for locant in 2..=(parent_carbons + 1) / 2 {
            let Some(terms) = split_locanted_acetal_terms(prefix, locant) else {
                continue;
            };
            let mut fragments = Vec::new();
            for term in terms {
                let Some((atomic_number, alkyl_name)) = acetal_chalcogen_term_to_p29_prefix(term)
                else {
                    fragments.clear();
                    break;
                };
                let Ok(fragment) =
                    super::p66_polyfunctional_amides::parse_detached_prefix(&alkyl_name)
                else {
                    fragments.clear();
                    break;
                };
                fragments.push((atomic_number, fragment));
            }
            if fragments.len() != 2 {
                continue;
            }
            let mut graph = crate::smiles::parse_smiles(&format!(
                "{}({})({}){}",
                "C".repeat(locant),
                hydroxy_chalcogen_smiles(fragments[0].0),
                hydroxy_chalcogen_smiles(fragments[1].0),
                "C".repeat(parent_carbons - locant),
            ))
            .map_err(invalid)?;
            let mut heteroatom_ids = graph
                .atoms
                .iter()
                .filter(|atom| {
                    ACETAL_HETEROATOMS.contains(&atom.atomic_number) && atom.implicit_hydrogens == 1
                })
                .map(|atom| (atom.atomic_number, atom.id.clone()))
                .collect::<Vec<_>>();
            for (ordinal, (atomic_number, fragment)) in fragments.into_iter().enumerate() {
                let Some(index) = heteroatom_ids
                    .iter()
                    .position(|(candidate, _)| *candidate == atomic_number)
                else {
                    return Err(invalid("P-66.6.5 internal acetal chalcogen mismatch"));
                };
                let (_, heteroatom_id) = heteroatom_ids.remove(index);
                attach_p29_single_valence_fragment(
                    &mut graph,
                    &heteroatom_id,
                    fragment,
                    ordinal + 1,
                )?;
            }
            return Ok(Some(graph));
        }
    }
    Ok(None)
}

fn generated_internal_p29_acetal_result(name: &str) -> NamingResult {
    let mut result = generated_acetal_result(name);
    result.decisions[0].rule_id =
        "en.iupac2013.p66.6.5.p29-linear-internal-acetal.generated".into();
    result.decisions[0].source_section = "P-66.6.5.1.1/P-66.6.5.3/P-29".into();
    result.decisions[0].summary = "joined both carbon paths through the internal ketal centre, chose its lower locant, and named both heteroatom-bound organyl fragments through P-29".into();
    result
}

fn render_p29_single_acetal_term(term: &P29AcetalTerm) -> String {
    if term.atomic_number != 8 || term.text.contains('-') || term.text.contains('(') {
        format!("({})", term.text)
    } else {
        term.text.clone()
    }
}

fn generated_p29_terminal_hemiacetal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.5.2/P-66.6.5.4/P-29: the hydrogen-bearing chalcogen supplies
    // the senior suffix, while the other heteroatom-bound organyl fragment
    // is named independently through P-29.
    if graph
        .atoms
        .iter()
        .any(|atom| !matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52))
        || graph
            .atoms
            .iter()
            .filter(|atom| ACETAL_HETEROATOMS.contains(&atom.atomic_number))
            .count()
            != 2
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for center in 0..indexed.atoms.len() {
        if indexed.atoms[center].atomic_number != 6 {
            continue;
        }
        let heteroatoms = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&indexed.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        let carbon_neighbors = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if heteroatoms.len() != 2 || carbon_neighbors.len() > 1 {
            continue;
        }
        let Some(hydrogen_bearing) = heteroatoms.iter().copied().find(|heteroatom| {
            indexed.adjacency[*heteroatom].len() == 1
                && indexed.atoms[*heteroatom].implicit_hydrogens == 1
        }) else {
            continue;
        };
        let Some(substituted) = heteroatoms.iter().copied().find(|heteroatom| {
            indexed.adjacency[*heteroatom].len() == 2
                && indexed.atoms[*heteroatom].implicit_hydrogens == 0
        }) else {
            continue;
        };
        let mut covered = HashSet::from([center, hydrogen_bearing, substituted]);
        let Some(parent_carbons) = terminal_parent_chain_length(
            graph,
            &indexed.adjacency,
            center,
            &carbon_neighbors,
            &mut covered,
        ) else {
            continue;
        };
        if !(2..ALKANE_ROOTS.len()).contains(&parent_carbons) {
            continue;
        }
        if !indexed_subgraph_bonds_are_single(&indexed, &covered) {
            continue;
        }
        let Some((term, selected)) =
            p29_acetal_term_at_heteroatom(graph, &indexed, center, substituted)?
        else {
            continue;
        };
        covered.extend(selected);
        if covered.len() == graph.atoms.len() {
            return Ok(Some(format!(
                "1-{}{}",
                render_p29_single_acetal_term(&term),
                chalcogenol_parent_name(
                    parent_carbons,
                    indexed.atoms[hydrogen_bearing].atomic_number
                )
            )));
        }
    }
    Ok(None)
}

fn parse_p29_terminal_hemiacetal_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 2..ALKANE_ROOTS.len() {
        for hydroxy_chalcogen in ACETAL_HETEROATOMS {
            let parent = chalcogenol_parent_name(parent_carbons, hydroxy_chalcogen);
            let Some(term) = name
                .strip_suffix(&parent)
                .and_then(|prefix| prefix.strip_prefix("1-"))
            else {
                continue;
            };
            let term = term
                .strip_prefix('(')
                .and_then(|value| value.strip_suffix(')'))
                .unwrap_or(term);
            let Some((substituent_chalcogen, alkyl_name)) =
                acetal_chalcogen_term_to_p29_prefix(term)
            else {
                continue;
            };
            let Ok(fragment) = super::p66_polyfunctional_amides::parse_detached_prefix(&alkyl_name)
            else {
                continue;
            };
            let mut graph = crate::smiles::parse_smiles(&format!(
                "{}({}){}",
                "C".repeat(parent_carbons),
                hydroxy_chalcogen_smiles(hydroxy_chalcogen),
                hydroxy_chalcogen_smiles(substituent_chalcogen),
            ))
            .map_err(invalid)?;
            let heteroatom_id = graph
                .atoms
                .iter()
                .find(|atom| {
                    atom.atomic_number == substituent_chalcogen && atom.implicit_hydrogens == 1
                })
                .map(|atom| atom.id.clone())
                .ok_or_else(|| invalid("P-66.6.5 hemiacetal substituent chalcogen is absent"))?;
            attach_p29_single_valence_fragment(&mut graph, &heteroatom_id, fragment, 1)?;
            return Ok(Some(graph));
        }
    }
    Ok(None)
}

fn generated_terminal_p29_hemiacetal_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.5.p29-terminal-hemiacetal.generated".into(),
            source_section: "P-66.6.5.2/P-66.6.5.4/P-29".into(),
            summary: "selected the hydrogen-bearing O/S/Se/Te suffix at the terminal hemiacetal centre and named the other heteroatom-bound organyl fragment through P-29".into(),
        }],
        warnings: Vec::new(),
    }
}

fn p29_hemiacetal_term_before_parent<'a>(
    name: &'a str,
    parent: &str,
    locant: usize,
) -> Option<&'a str> {
    let term = name
        .strip_suffix(parent)?
        .strip_prefix(&format!("{locant}-"))?;
    Some(
        term.strip_prefix('(')
            .and_then(|value| value.strip_suffix(')'))
            .unwrap_or(term),
    )
}

fn generated_p29_internal_hemiacetal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.5.2/P-66.6.5.4/P-29: internal hemiketals use both carbon
    // paths to select the parent and suffix locant, without restricting the
    // other chalcogen-bound organyl group to an unbranched chain.
    if graph
        .atoms
        .iter()
        .any(|atom| !matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52))
        || graph
            .atoms
            .iter()
            .filter(|atom| ACETAL_HETEROATOMS.contains(&atom.atomic_number))
            .count()
            != 2
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for center in 0..indexed.atoms.len() {
        if indexed.atoms[center].atomic_number != 6 {
            continue;
        }
        let heteroatoms = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&indexed.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        let carbon_neighbors = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if heteroatoms.len() != 2 || carbon_neighbors.len() != 2 {
            continue;
        }
        let Some(hydrogen_bearing) = heteroatoms.iter().copied().find(|heteroatom| {
            indexed.adjacency[*heteroatom].len() == 1
                && indexed.atoms[*heteroatom].implicit_hydrogens == 1
        }) else {
            continue;
        };
        let Some(substituted) = heteroatoms.iter().copied().find(|heteroatom| {
            indexed.adjacency[*heteroatom].len() == 2
                && indexed.atoms[*heteroatom].implicit_hydrogens == 0
        }) else {
            continue;
        };
        let mut covered = HashSet::from([center, hydrogen_bearing, substituted]);
        let mut sides = Vec::new();
        for carbon in carbon_neighbors {
            let Some(chain) = linear_carbon_branch(graph, &indexed.adjacency, carbon, center)
            else {
                sides.clear();
                break;
            };
            covered.extend(chain.iter().copied());
            sides.push(chain.len());
        }
        if sides.len() != 2 {
            continue;
        }
        let parent_carbons = sides[0] + sides[1] + 1;
        if parent_carbons >= ALKANE_ROOTS.len() {
            continue;
        }
        let locant = sides[0].min(sides[1]) + 1;
        if !indexed_subgraph_bonds_are_single(&indexed, &covered) {
            continue;
        }
        let Some((term, selected)) =
            p29_acetal_term_at_heteroatom(graph, &indexed, center, substituted)?
        else {
            continue;
        };
        covered.extend(selected);
        if covered.len() == graph.atoms.len() {
            return Ok(Some(format!(
                "{locant}-{}{}",
                render_p29_single_acetal_term(&term),
                chalcogenol_parent_name_at(
                    parent_carbons,
                    locant,
                    indexed.atoms[hydrogen_bearing].atomic_number,
                )
            )));
        }
    }
    Ok(None)
}

fn parse_p29_internal_hemiacetal_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        for locant in 2..=(parent_carbons + 1) / 2 {
            for hydroxy_chalcogen in ACETAL_HETEROATOMS {
                let parent = chalcogenol_parent_name_at(parent_carbons, locant, hydroxy_chalcogen);
                let Some(term) = p29_hemiacetal_term_before_parent(name, &parent, locant) else {
                    continue;
                };
                let Some((substituent_chalcogen, alkyl_name)) =
                    acetal_chalcogen_term_to_p29_prefix(term)
                else {
                    continue;
                };
                let Ok(fragment) =
                    super::p66_polyfunctional_amides::parse_detached_prefix(&alkyl_name)
                else {
                    continue;
                };
                let mut graph = crate::smiles::parse_smiles(&format!(
                    "{}({})({}){}",
                    "C".repeat(locant),
                    hydroxy_chalcogen_smiles(hydroxy_chalcogen),
                    hydroxy_chalcogen_smiles(substituent_chalcogen),
                    "C".repeat(parent_carbons - locant),
                ))
                .map_err(invalid)?;
                let heteroatom_id = graph
                    .atoms
                    .iter()
                    .find(|atom| {
                        atom.atomic_number == substituent_chalcogen && atom.implicit_hydrogens == 1
                    })
                    .map(|atom| atom.id.clone())
                    .ok_or_else(|| invalid("P-66.6.5 internal hemiketal chalcogen is absent"))?;
                attach_p29_single_valence_fragment(&mut graph, &heteroatom_id, fragment, 1)?;
                return Ok(Some(graph));
            }
        }
    }
    Ok(None)
}

fn generated_internal_p29_hemiacetal_result(name: &str) -> NamingResult {
    let mut result = generated_terminal_p29_hemiacetal_result(name);
    result.decisions[0].rule_id =
        "en.iupac2013.p66.6.5.p29-linear-internal-hemiketal.generated".into();
    result.decisions[0].summary = "joined both carbon paths through the internal hemiketal centre, chose the lower suffix locant, and named the substituted chalcogen-bound organyl fragment through P-29".into();
    result
}

fn generated_p29_cycloalkane_hemiacetal_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.6.5.2/P-66.6.5.4/P-29: retain a simple carbon ring as the
    // hemiketal parent and name the substituted heteroatom branch through
    // P-29, independently of the chalcogenol suffix element.
    if graph
        .atoms
        .iter()
        .any(|atom| !matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52))
        || graph
            .atoms
            .iter()
            .filter(|atom| ACETAL_HETEROATOMS.contains(&atom.atomic_number))
            .count()
            != 2
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for center in 0..indexed.atoms.len() {
        if indexed.atoms[center].atomic_number != 6 {
            continue;
        }
        let heteroatoms = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&indexed.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        if heteroatoms.len() != 2 {
            continue;
        }
        let Some(hydrogen_bearing) = heteroatoms.iter().copied().find(|heteroatom| {
            indexed.adjacency[*heteroatom].len() == 1
                && indexed.atoms[*heteroatom].implicit_hydrogens == 1
        }) else {
            continue;
        };
        let Some(substituted) = heteroatoms.iter().copied().find(|heteroatom| {
            indexed.adjacency[*heteroatom].len() == 2
                && indexed.atoms[*heteroatom].implicit_hydrogens == 0
        }) else {
            continue;
        };
        let Some(ring) = simple_carbon_ring_from_center(graph, &indexed.adjacency, center) else {
            continue;
        };
        let mut covered = ring.iter().copied().collect::<HashSet<_>>();
        covered.extend([hydrogen_bearing, substituted]);
        if !indexed_subgraph_bonds_are_single(&indexed, &covered) {
            continue;
        }
        let Some((term, selected)) =
            p29_acetal_term_at_heteroatom(graph, &indexed, center, substituted)?
        else {
            continue;
        };
        covered.extend(selected);
        if covered.len() == graph.atoms.len() {
            return Ok(Some(format!(
                "1-{}{}",
                render_p29_single_acetal_term(&term),
                cycloalkane_chalcogenol_parent_name(
                    ring.len(),
                    indexed.atoms[hydrogen_bearing].atomic_number,
                )
            )));
        }
    }
    Ok(None)
}

fn parse_p29_cycloalkane_hemiacetal_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        for hydroxy_chalcogen in ACETAL_HETEROATOMS {
            let parent = cycloalkane_chalcogenol_parent_name(ring_size, hydroxy_chalcogen);
            let Some(term) = p29_hemiacetal_term_before_parent(name, &parent, 1) else {
                continue;
            };
            let Some((substituent_chalcogen, alkyl_name)) =
                acetal_chalcogen_term_to_p29_prefix(term)
            else {
                continue;
            };
            let Ok(fragment) = super::p66_polyfunctional_amides::parse_detached_prefix(&alkyl_name)
            else {
                continue;
            };
            let mut graph = crate::smiles::parse_smiles(&format!(
                "C1({})({}){}1",
                hydroxy_chalcogen_smiles(hydroxy_chalcogen),
                hydroxy_chalcogen_smiles(substituent_chalcogen),
                "C".repeat(ring_size - 1),
            ))
            .map_err(invalid)?;
            let heteroatom_id = graph
                .atoms
                .iter()
                .find(|atom| {
                    atom.atomic_number == substituent_chalcogen && atom.implicit_hydrogens == 1
                })
                .map(|atom| atom.id.clone())
                .ok_or_else(|| invalid("P-66.6.5 cyclic hemiketal chalcogen is absent"))?;
            attach_p29_single_valence_fragment(&mut graph, &heteroatom_id, fragment, 1)?;
            return Ok(Some(graph));
        }
    }
    Ok(None)
}

fn generated_cycloalkane_p29_hemiacetal_result(name: &str) -> NamingResult {
    let mut result = generated_terminal_p29_hemiacetal_result(name);
    result.decisions[0].rule_id = "en.iupac2013.p66.6.5.p29-cycloalkane-hemiketal.generated".into();
    result.decisions[0].summary = "retained the simple cycloalkane as hemiketal parent, assigned suffix locant 1, and named the substituted chalcogen-bound organyl fragment through P-29".into();
    result
}

fn simple_carbon_oxygen_adjacency(graph: &ChemicalGraphV1) -> Option<Vec<Vec<usize>>> {
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 8)
        })
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
    {
        return None;
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    Some(adjacency)
}

fn terminal_parent_chain_length(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<usize>],
    center: usize,
    carbon_neighbors: &[usize],
    covered: &mut HashSet<usize>,
) -> Option<usize> {
    if let Some(first_parent) = carbon_neighbors.first() {
        let chain = linear_carbon_branch(graph, adjacency, *first_parent, center)?;
        covered.extend(chain.iter().copied());
        Some(chain.len() + 1)
    } else {
        Some(1)
    }
}

fn linear_carbon_branch(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<usize>],
    start: usize,
    blocked: usize,
) -> Option<Vec<usize>> {
    let mut branch = Vec::new();
    let mut previous = blocked;
    let mut current = start;
    loop {
        if graph.atoms[current].atomic_number != 6 || branch.contains(&current) {
            return None;
        }
        branch.push(current);
        let next: Vec<_> = adjacency[current]
            .iter()
            .copied()
            .filter(|neighbor| *neighbor != previous)
            .collect();
        match next.as_slice() {
            [] => return Some(branch),
            [only] if graph.atoms[*only].atomic_number == 6 => {
                previous = current;
                current = *only;
            }
            _ => return None,
        }
    }
}

fn generated_acetal_result(name: &str) -> NamingResult {
    let chalcogen_analogue = ["sulfanyl", "selanyl", "tellanyl"]
        .iter()
        .any(|term| name.contains(term));
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if chalcogen_analogue {
                "en.iupac2013.p66.6.5.3.p29-acyclic-chalcogen-acetal.generated"
            } else {
                "en.iupac2013.p66.6.5.1.1.p29-acyclic-acetal.generated"
            }
            .into(),
            source_section: if chalcogen_analogue {
                "P-66.6.5.3/P-29"
            } else {
                "P-66.6.5.1.1/P-29"
            }
            .into(),
            summary: "recognized a terminal acetal carbon, named both heteroatom-bound organyl fragments through P-29, and selected the preferred alphabetized or multiplicative substitutive name".into(),
        }],
        warnings: Vec::new(),
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct AcetalChalcogenSubstituent {
    atomic_number: u8,
    alkyl_carbons: usize,
}

const ACETAL_HETEROATOMS: [u8; 4] = [8, 16, 34, 52];

fn acetal_chalcogen_term(substituent: AcetalChalcogenSubstituent) -> String {
    match substituent.atomic_number {
        8 => alkoxy_name(substituent.alkyl_carbons),
        16 => format!("{}ylsulfanyl", ALKANE_ROOTS[substituent.alkyl_carbons]),
        34 => format!("{}ylselanyl", ALKANE_ROOTS[substituent.alkyl_carbons]),
        52 => format!("{}yltellanyl", ALKANE_ROOTS[substituent.alkyl_carbons]),
        _ => unreachable!("P-66.6.5.3 O/S/Se/Te substituent"),
    }
}

fn render_acetal_chalcogen_term(substituent: AcetalChalcogenSubstituent) -> String {
    let term = acetal_chalcogen_term(substituent);
    if substituent.atomic_number == 8 {
        term
    } else {
        format!("({term})")
    }
}

fn linear_acyclic_chalcogen_acetal_name(
    parent_carbons: usize,
    first: AcetalChalcogenSubstituent,
    second: AcetalChalcogenSubstituent,
) -> String {
    let parent = format!("{}ane", ALKANE_ROOTS[parent_carbons]);
    if first == second {
        let term = acetal_chalcogen_term(first);
        return if first.atomic_number == 8 {
            format!("1,1-di{term}{parent}")
        } else {
            format!("1,1-bis({term}){parent}")
        };
    }
    let mut substituents = [first, second];
    substituents.sort_by_key(|substituent| acetal_chalcogen_term(*substituent));
    format!(
        "1-{}-1-{}{parent}",
        render_acetal_chalcogen_term(substituents[0]),
        render_acetal_chalcogen_term(substituents[1])
    )
}

fn acetal_chalcogen_symbol(atomic_number: u8) -> &'static str {
    match atomic_number {
        8 => "O",
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => unreachable!("P-66.6.5.3 O/S/Se/Te substituent"),
    }
}

fn linear_acyclic_chalcogen_acetal_graph(
    parent_carbons: usize,
    first: AcetalChalcogenSubstituent,
    second: AcetalChalcogenSubstituent,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = format!(
        "{}({}{}){}{}",
        "C".repeat(parent_carbons),
        acetal_chalcogen_symbol(first.atomic_number),
        "C".repeat(first.alkyl_carbons),
        acetal_chalcogen_symbol(second.atomic_number),
        "C".repeat(second.alkyl_carbons),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_acyclic_chalcogen_acetal_name(
    name: &str,
) -> Option<(
    usize,
    AcetalChalcogenSubstituent,
    AcetalChalcogenSubstituent,
)> {
    for parent_carbons in 2..ALKANE_ROOTS.len() {
        let parent = format!("{}ane", ALKANE_ROOTS[parent_carbons]);
        if !name.ends_with(&parent) {
            continue;
        }
        for first_atomic_number in ACETAL_HETEROATOMS {
            for first_alkyl in 1..ALKANE_ROOTS.len() {
                let first = AcetalChalcogenSubstituent {
                    atomic_number: first_atomic_number,
                    alkyl_carbons: first_alkyl,
                };
                for second_atomic_number in ACETAL_HETEROATOMS {
                    for second_alkyl in 1..ALKANE_ROOTS.len() {
                        let second = AcetalChalcogenSubstituent {
                            atomic_number: second_atomic_number,
                            alkyl_carbons: second_alkyl,
                        };
                        if first.atomic_number == 8 && second.atomic_number == 8 {
                            continue;
                        }
                        if name
                            == linear_acyclic_chalcogen_acetal_name(parent_carbons, first, second)
                        {
                            return Some((parent_carbons, first, second));
                        }
                    }
                }
            }
        }
    }
    None
}

fn classify_linear_acyclic_chalcogen_acetal(
    graph: &ChemicalGraphV1,
) -> Option<(
    usize,
    AcetalChalcogenSubstituent,
    AcetalChalcogenSubstituent,
)> {
    let adjacency = simple_carbon_chalcogen_adjacency(graph)?;
    for (center, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let hetero_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&graph.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        let carbon_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| graph.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if hetero_neighbors.len() != 2
            || carbon_neighbors.len() > 1
            || hetero_neighbors
                .iter()
                .all(|neighbor| graph.atoms[*neighbor].atomic_number == 8)
        {
            continue;
        }
        let mut covered = HashSet::from([center]);
        let parent_carbons = terminal_parent_chain_length(
            graph,
            &adjacency,
            center,
            &carbon_neighbors,
            &mut covered,
        )?;
        if parent_carbons < 2 || parent_carbons >= ALKANE_ROOTS.len() {
            continue;
        }
        let mut substituents = Vec::new();
        for hetero in hetero_neighbors {
            if adjacency[hetero].len() != 2 || graph.atoms[hetero].implicit_hydrogens != 0 {
                substituents.clear();
                break;
            }
            let alkyl_start = adjacency[hetero]
                .iter()
                .copied()
                .find(|neighbor| *neighbor != center)?;
            let chain = linear_carbon_branch(graph, &adjacency, alkyl_start, hetero)?;
            if chain.is_empty() || chain.len() >= ALKANE_ROOTS.len() {
                substituents.clear();
                break;
            }
            covered.insert(hetero);
            covered.extend(chain.iter().copied());
            substituents.push(AcetalChalcogenSubstituent {
                atomic_number: graph.atoms[hetero].atomic_number,
                alkyl_carbons: chain.len(),
            });
        }
        if substituents.len() == 2 && covered.len() == graph.atoms.len() {
            return Some((parent_carbons, substituents[0], substituents[1]));
        }
    }
    None
}

fn simple_carbon_chalcogen_adjacency(graph: &ChemicalGraphV1) -> Option<Vec<Vec<usize>>> {
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52)
        })
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
    {
        return None;
    }
    let indices: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    Some(adjacency)
}

fn generated_chalcogen_acetal_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.5.3.linear-acyclic-chalcogen-acetal.generated".into(),
            source_section: "P-66.6.5.3".into(),
            summary: "recognized a terminal O/S/Se/Te acetal center and selected the preferred substitutive alkoxy or alkylchalcogenyl name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn render_cyclohexane_1_4_diketal_orientation(
    first_center: [usize; 2],
    second_center: [usize; 2],
) -> String {
    // P-66.6.5.1.1: combine identical simple alkoxy prefixes from both
    // ketal centres and attach their complete locant set to di/tri/tetra.
    let mut entries = vec![
        (1usize, first_center[0]),
        (1usize, first_center[1]),
        (4usize, second_center[0]),
        (4usize, second_center[1]),
    ];
    entries.sort_by(|left, right| {
        alkoxy_name(left.1)
            .cmp(&alkoxy_name(right.1))
            .then_with(|| left.0.cmp(&right.0))
    });
    let mut terms = Vec::new();
    let mut cursor = 0;
    while cursor < entries.len() {
        let alkyl_carbons = entries[cursor].1;
        let mut locants = Vec::new();
        while cursor < entries.len() && entries[cursor].1 == alkyl_carbons {
            locants.push(entries[cursor].0.to_string());
            cursor += 1;
        }
        terms.push(format!(
            "{}-{}{}",
            locants.join(","),
            MULTIPLIERS[locants.len()],
            alkoxy_name(alkyl_carbons)
        ));
    }
    format!("{}cyclohexane", terms.join("-"))
}

fn cyclohexane_1_4_diketal_name(first_center: [usize; 2], second_center: [usize; 2]) -> String {
    // P-66.6.5.1.1: the opposite ketal centres admit two numbering
    // orientations. Compare the fully assembled prefix-locant sequences so
    // the alphabetically first cited prefix receives the lower locants.
    let forward = render_cyclohexane_1_4_diketal_orientation(first_center, second_center);
    let reverse = render_cyclohexane_1_4_diketal_orientation(second_center, first_center);
    forward.min(reverse)
}

fn cyclohexane_1_4_diketal_graph(
    first_center: [usize; 2],
    second_center: [usize; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.5.1.1: construct the displayed cyclohexane 1,4-diketal
    // topology with two linear O-alkyl branches at each ketal centre.
    if first_center
        .iter()
        .chain(second_center.iter())
        .any(|alkyl| *alkyl == 0 || *alkyl >= ALKANE_ROOTS.len())
    {
        return Err(invalid("P-66.6.5.1.1 cyclohexane diketal substituent"));
    }
    let smiles = format!(
        "C1(O{})(O{})CCC(O{})(O{})CC1",
        "C".repeat(first_center[0]),
        "C".repeat(first_center[1]),
        "C".repeat(second_center[0]),
        "C".repeat(second_center[1]),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_cyclohexane_1_4_diketal_name(name: &str) -> Option<([usize; 2], [usize; 2])> {
    // P-66.6.5.1.1: accept the canonical opposite-centre cyclohexane
    // diketals with four linear C1-C20 O-alkyl substituents.
    if !name.ends_with("cyclohexane") {
        return None;
    }
    for first_a in 1..ALKANE_ROOTS.len() {
        for first_b in first_a..ALKANE_ROOTS.len() {
            let first_center = [first_a, first_b];
            for second_a in 1..ALKANE_ROOTS.len() {
                for second_b in second_a..ALKANE_ROOTS.len() {
                    let second_center = [second_a, second_b];
                    if name == cyclohexane_1_4_diketal_name(first_center, second_center) {
                        return Some((first_center, second_center));
                    }
                }
            }
        }
    }
    None
}

fn carbon_ring_distance(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<usize>],
    ring: &HashSet<usize>,
    start: usize,
    target: usize,
) -> Option<usize> {
    // P-66.6.5.1.1: verify that the two displayed cyclohexane ketal centres
    // occupy opposite ring positions rather than assuming atom identifier order.
    let mut distances = HashMap::from([(start, 0usize)]);
    let mut pending = vec![start];
    while let Some(current) = pending.pop() {
        let distance = distances[&current];
        if current == target {
            return Some(distance);
        }
        for neighbor in adjacency[current]
            .iter()
            .copied()
            .filter(|neighbor| ring.contains(neighbor) && graph.atoms[*neighbor].atomic_number == 6)
        {
            if let std::collections::hash_map::Entry::Vacant(entry) = distances.entry(neighbor) {
                entry.insert(distance + 1);
                pending.push(neighbor);
            }
        }
    }
    None
}

fn oxygen_alkyl_pair_at_ring_center(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<usize>],
    center: usize,
    covered: &mut HashSet<usize>,
) -> Option<[usize; 2]> {
    // P-66.6.5.1.1: each ketal centre in this family bears two fully
    // substituted oxygen atoms, each followed by one unbranched alkyl chain.
    let oxygen_neighbors = adjacency[center]
        .iter()
        .copied()
        .filter(|neighbor| graph.atoms[*neighbor].atomic_number == 8)
        .collect::<Vec<_>>();
    if oxygen_neighbors.len() != 2 {
        return None;
    }
    let mut alkyl_lengths = Vec::new();
    for oxygen in oxygen_neighbors {
        if adjacency[oxygen].len() != 2 || graph.atoms[oxygen].implicit_hydrogens != 0 {
            return None;
        }
        let alkyl_start = adjacency[oxygen]
            .iter()
            .copied()
            .find(|neighbor| *neighbor != center)?;
        let chain = linear_carbon_branch(graph, adjacency, alkyl_start, oxygen)?;
        if chain.is_empty() || chain.len() >= ALKANE_ROOTS.len() {
            return None;
        }
        covered.insert(oxygen);
        covered.extend(chain.iter().copied());
        alkyl_lengths.push(chain.len());
    }
    alkyl_lengths.sort_unstable();
    Some([alkyl_lengths[0], alkyl_lengths[1]])
}

fn classify_cyclohexane_1_4_diketal(graph: &ChemicalGraphV1) -> Option<([usize; 2], [usize; 2])> {
    // P-66.6.5.1.1: recognize exactly a simple six-carbon ring with two
    // opposite carbons each bearing two O-alkyl substituents.
    let adjacency = simple_carbon_chalcogen_adjacency(graph)?;
    let first_candidate = graph.atoms.iter().enumerate().find_map(|(index, atom)| {
        (atom.atomic_number == 6
            && adjacency[index]
                .iter()
                .filter(|neighbor| graph.atoms[**neighbor].atomic_number == 8)
                .count()
                == 2)
            .then_some(index)
    })?;
    let ring_vec = simple_carbon_ring_from_center(graph, &adjacency, first_candidate)?;
    if ring_vec.len() != 6 {
        return None;
    }
    let ring = ring_vec.iter().copied().collect::<HashSet<_>>();
    let centers = ring
        .iter()
        .copied()
        .filter(|center| {
            adjacency[*center]
                .iter()
                .filter(|neighbor| graph.atoms[**neighbor].atomic_number == 8)
                .count()
                == 2
        })
        .collect::<Vec<_>>();
    if centers.len() != 2
        || carbon_ring_distance(graph, &adjacency, &ring, centers[0], centers[1]) != Some(3)
    {
        return None;
    }
    let mut covered = ring;
    let first_center =
        oxygen_alkyl_pair_at_ring_center(graph, &adjacency, centers[0], &mut covered)?;
    let second_center =
        oxygen_alkyl_pair_at_ring_center(graph, &adjacency, centers[1], &mut covered)?;
    (covered.len() == graph.atoms.len()).then_some((first_center, second_center))
}

fn generated_cyclohexane_diketal_result(name: &str) -> NamingResult {
    // P-66.6.5.1.1: substitutive alkoxy naming is the preferred method for
    // the two displayed cyclohexane-1,4-dione diketal patterns.
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.5.1.1.cyclohexane-1,4-diketal.generated".into(),
            source_section: "P-66.6.5.1.1".into(),
            summary: "recognized two opposite ketal centres in the cyclohexane parent, merged identical alkoxy terms across both centres, and selected the lower locants for the first cited prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn cycloalkane_parent_name(ring_size: usize) -> String {
    // P-66.6.5.1.1/P-66.6.5.2: the carbon framework of the simple cyclic
    // ketal or hemiketal remains the cycloalkane parent.
    format!("cyclo{}ane", ALKANE_ROOTS[ring_size])
}

fn cycloalkane_chalcogen_ketal_name(
    ring_size: usize,
    first: AcetalChalcogenSubstituent,
    second: AcetalChalcogenSubstituent,
) -> String {
    // P-66.6.5.1.1/P-66.6.5.3: both ketal substituents are cited at C-1;
    // identical complex chalcogen prefixes use `bis`, otherwise alphabetize.
    let parent = cycloalkane_parent_name(ring_size);
    if first == second {
        let term = acetal_chalcogen_term(first);
        return if first.atomic_number == 8 {
            format!("1,1-di{term}{parent}")
        } else {
            format!("1,1-bis({term}){parent}")
        };
    }
    let mut substituents = [first, second];
    substituents.sort_by_key(|substituent| acetal_chalcogen_term(*substituent));
    format!(
        "1-{}-1-{}{parent}",
        render_acetal_chalcogen_term(substituents[0]),
        render_acetal_chalcogen_term(substituents[1])
    )
}

fn cycloalkane_chalcogen_ketal_graph(
    ring_size: usize,
    first: AcetalChalcogenSubstituent,
    second: AcetalChalcogenSubstituent,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.5.1.1/P-66.6.5.3: build the simple carbon ring with both
    // O/S/Se/Te organyl branches attached to the same ring carbon.
    if !(3..ALKANE_ROOTS.len()).contains(&ring_size) {
        return Err(invalid("P-66.6.5 cyclic ketal ring size"));
    }
    let smiles = format!(
        "C1({}{})({}{}){}1",
        acetal_chalcogen_symbol(first.atomic_number),
        "C".repeat(first.alkyl_carbons),
        acetal_chalcogen_symbol(second.atomic_number),
        "C".repeat(second.alkyl_carbons),
        "C".repeat(ring_size - 1),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_cycloalkane_chalcogen_ketal_name(
    name: &str,
) -> Option<(
    usize,
    AcetalChalcogenSubstituent,
    AcetalChalcogenSubstituent,
)> {
    // P-66.6.5.1.1/P-66.6.5.3: parse only canonical names generated for
    // simple C3-C20 rings and linear C1-C20 organyl substituents.
    for ring_size in 3..ALKANE_ROOTS.len() {
        if !name.ends_with(&cycloalkane_parent_name(ring_size)) {
            continue;
        }
        for first_atomic_number in ACETAL_HETEROATOMS {
            for first_alkyl in 1..ALKANE_ROOTS.len() {
                let first = AcetalChalcogenSubstituent {
                    atomic_number: first_atomic_number,
                    alkyl_carbons: first_alkyl,
                };
                for second_atomic_number in ACETAL_HETEROATOMS {
                    for second_alkyl in 1..ALKANE_ROOTS.len() {
                        let second = AcetalChalcogenSubstituent {
                            atomic_number: second_atomic_number,
                            alkyl_carbons: second_alkyl,
                        };
                        if name == cycloalkane_chalcogen_ketal_name(ring_size, first, second) {
                            return Some((ring_size, first, second));
                        }
                    }
                }
            }
        }
    }
    None
}

fn simple_carbon_ring_from_center(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<usize>],
    center: usize,
) -> Option<Vec<usize>> {
    // P-66.6.5.1.1-.4: distinguish a simple cycloalkane parent from the
    // already implemented acyclic chain parents and from spiro/fused systems.
    let mut ring = HashSet::from([center]);
    let mut pending = vec![center];
    while let Some(current) = pending.pop() {
        for neighbor in adjacency[current]
            .iter()
            .copied()
            .filter(|neighbor| graph.atoms[*neighbor].atomic_number == 6)
        {
            if ring.insert(neighbor) {
                pending.push(neighbor);
            }
        }
    }
    if ring.len() < 3 || ring.len() >= ALKANE_ROOTS.len() {
        return None;
    }
    if ring.iter().any(|carbon| {
        adjacency[*carbon]
            .iter()
            .filter(|neighbor| graph.atoms[**neighbor].atomic_number == 6)
            .count()
            != 2
    }) {
        return None;
    }
    let mut ring = ring.into_iter().collect::<Vec<_>>();
    ring.sort_unstable();
    Some(ring)
}

fn classify_cycloalkane_chalcogen_ketal(
    graph: &ChemicalGraphV1,
) -> Option<(
    usize,
    AcetalChalcogenSubstituent,
    AcetalChalcogenSubstituent,
)> {
    // P-66.6.5.1.1/P-66.6.5.3: recognize a simple cycloalkane carbon
    // bearing two fully substituted O/S/Se/Te branches.
    let adjacency = simple_carbon_chalcogen_adjacency(graph)?;
    for (center, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let hetero_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&graph.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        if hetero_neighbors.len() != 2 {
            continue;
        }
        let ring = simple_carbon_ring_from_center(graph, &adjacency, center)?;
        let mut covered = ring.iter().copied().collect::<HashSet<_>>();
        let mut substituents = Vec::new();
        for hetero in hetero_neighbors {
            if adjacency[hetero].len() != 2 || graph.atoms[hetero].implicit_hydrogens != 0 {
                substituents.clear();
                break;
            }
            let alkyl_start = adjacency[hetero]
                .iter()
                .copied()
                .find(|neighbor| *neighbor != center)?;
            let chain = linear_carbon_branch(graph, &adjacency, alkyl_start, hetero)?;
            if chain.is_empty() || chain.len() >= ALKANE_ROOTS.len() {
                substituents.clear();
                break;
            }
            covered.insert(hetero);
            covered.extend(chain.iter().copied());
            substituents.push(AcetalChalcogenSubstituent {
                atomic_number: graph.atoms[hetero].atomic_number,
                alkyl_carbons: chain.len(),
            });
        }
        if substituents.len() == 2 && covered.len() == graph.atoms.len() {
            return Some((ring.len(), substituents[0], substituents[1]));
        }
    }
    None
}

fn generated_ring_chalcogen_ketal_result(
    name: &str,
    first: AcetalChalcogenSubstituent,
    second: AcetalChalcogenSubstituent,
) -> NamingResult {
    // P-66.6.5.1.1/P-66.6.5.3: record whether the generated ring ketal is
    // the oxygen parent case or a sulfur/selenium/tellurium analogue.
    let oxygen_only = first.atomic_number == 8 && second.atomic_number == 8;
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if oxygen_only {
                "en.iupac2013.p66.6.5.1.1.cycloalkane-ketal.generated"
            } else {
                "en.iupac2013.p66.6.5.3.cycloalkane-chalcogen-ketal.generated"
            }
            .into(),
            source_section: if oxygen_only {
                "P-66.6.5.1.1"
            } else {
                "P-66.6.5.3"
            }
            .into(),
            summary: "retained the simple cycloalkane parent, assigned the ketal centre locant 1, and cited both O/S/Se/Te organyl substituents".into(),
        }],
        warnings: Vec::new(),
    }
}

fn cycloalkane_chalcogenol_parent_name(ring_size: usize, atomic_number: u8) -> String {
    // P-66.6.5.2/P-66.6.5.4: the hydrogen-bearing heteroatom is expressed
    // as the senior suffix on carbon 1 of the cycloalkane parent.
    match atomic_number {
        8 => format!("cyclo{}an-1-ol", ALKANE_ROOTS[ring_size]),
        16 => format!("cyclo{}ane-1-thiol", ALKANE_ROOTS[ring_size]),
        34 => format!("cyclo{}ane-1-selenol", ALKANE_ROOTS[ring_size]),
        52 => format!("cyclo{}ane-1-tellurol", ALKANE_ROOTS[ring_size]),
        _ => unreachable!("P-66.6.5 cyclic O/S/Se/Te suffix"),
    }
}

fn cycloalkane_chalcogen_hemiketal_name(
    ring_size: usize,
    hydroxy_chalcogen: u8,
    substituent: AcetalChalcogenSubstituent,
) -> String {
    // P-66.6.5.2/P-66.6.5.4: cite the substituted heteroatom as a C-1
    // prefix before the C-1 chalcogenol suffix parent.
    format!(
        "1-{}{}",
        render_acetal_chalcogen_term(substituent),
        cycloalkane_chalcogenol_parent_name(ring_size, hydroxy_chalcogen)
    )
}

fn cycloalkane_chalcogen_hemiketal_graph(
    ring_size: usize,
    hydroxy_chalcogen: u8,
    substituent: AcetalChalcogenSubstituent,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.6.5.2/P-66.6.5.4: build a simple carbon ring whose C-1 bears
    // one hydrogen-bearing and one organyl-substituted O/S/Se/Te branch.
    if !(3..ALKANE_ROOTS.len()).contains(&ring_size) {
        return Err(invalid("P-66.6.5 cyclic hemiketal ring size"));
    }
    let smiles = format!(
        "C1({})({}{}){}1",
        hydroxy_chalcogen_smiles(hydroxy_chalcogen),
        acetal_chalcogen_symbol(substituent.atomic_number),
        "C".repeat(substituent.alkyl_carbons),
        "C".repeat(ring_size - 1),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_cycloalkane_chalcogen_hemiketal_name(
    name: &str,
) -> Option<(usize, u8, AcetalChalcogenSubstituent)> {
    // P-66.6.5.2/P-66.6.5.4: accept the canonical C3-C20 simple-ring
    // family with one linear C1-C20 organyl substituent.
    for ring_size in 3..ALKANE_ROOTS.len() {
        for hydroxy_chalcogen in ACETAL_HETEROATOMS {
            let parent = cycloalkane_chalcogenol_parent_name(ring_size, hydroxy_chalcogen);
            if !name.ends_with(&parent) {
                continue;
            }
            for substituent_chalcogen in ACETAL_HETEROATOMS {
                for alkyl_carbons in 1..ALKANE_ROOTS.len() {
                    let substituent = AcetalChalcogenSubstituent {
                        atomic_number: substituent_chalcogen,
                        alkyl_carbons,
                    };
                    if name
                        == cycloalkane_chalcogen_hemiketal_name(
                            ring_size,
                            hydroxy_chalcogen,
                            substituent,
                        )
                    {
                        return Some((ring_size, hydroxy_chalcogen, substituent));
                    }
                }
            }
        }
    }
    None
}

fn classify_cycloalkane_chalcogen_hemiketal(
    graph: &ChemicalGraphV1,
) -> Option<(usize, u8, AcetalChalcogenSubstituent)> {
    // P-66.6.5.2/P-66.6.5.4: recognize a simple cycloalkane carbon with
    // one hydrogen-bearing and one fully substituted O/S/Se/Te neighbor.
    let adjacency = simple_carbon_chalcogen_adjacency(graph)?;
    for (center, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let hetero_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&graph.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        if hetero_neighbors.len() != 2 {
            continue;
        }
        let hydrogen_bearing = hetero_neighbors.iter().copied().find(|hetero| {
            adjacency[*hetero].len() == 1 && graph.atoms[*hetero].implicit_hydrogens == 1
        });
        let substituted = hetero_neighbors.iter().copied().find(|hetero| {
            adjacency[*hetero].len() == 2 && graph.atoms[*hetero].implicit_hydrogens == 0
        });
        let (Some(hydrogen_bearing), Some(substituted)) = (hydrogen_bearing, substituted) else {
            continue;
        };
        let ring = simple_carbon_ring_from_center(graph, &adjacency, center)?;
        let alkyl_start = adjacency[substituted]
            .iter()
            .copied()
            .find(|neighbor| *neighbor != center)?;
        let chain = linear_carbon_branch(graph, &adjacency, alkyl_start, substituted)?;
        if chain.is_empty() || chain.len() >= ALKANE_ROOTS.len() {
            continue;
        }
        let mut covered = ring.iter().copied().collect::<HashSet<_>>();
        covered.insert(hydrogen_bearing);
        covered.insert(substituted);
        covered.extend(chain.iter().copied());
        if covered.len() == graph.atoms.len() {
            return Some((
                ring.len(),
                graph.atoms[hydrogen_bearing].atomic_number,
                AcetalChalcogenSubstituent {
                    atomic_number: graph.atoms[substituted].atomic_number,
                    alkyl_carbons: chain.len(),
                },
            ));
        }
    }
    None
}

fn generated_ring_chalcogen_hemiketal_result(
    name: &str,
    hydroxy_chalcogen: u8,
    substituent: AcetalChalcogenSubstituent,
) -> NamingResult {
    // P-66.6.5.2/P-66.6.5.4: record whether the generated cyclic
    // hemiketal is oxygen-only or a chalcogen replacement analogue.
    let oxygen_only = hydroxy_chalcogen == 8 && substituent.atomic_number == 8;
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if oxygen_only {
                "en.iupac2013.p66.6.5.2.cycloalkane-hemiketal.generated"
            } else {
                "en.iupac2013.p66.6.5.4.cycloalkane-chalcogen-hemiketal.generated"
            }
            .into(),
            source_section: if oxygen_only {
                "P-66.6.5.2"
            } else {
                "P-66.6.5.4"
            }
            .into(),
            summary: "retained the simple cycloalkane parent, assigned the hemiketal centre locant 1, selected the hydrogen-bearing O/S/Se/Te suffix, and cited the other organyl substituent".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_internal_chalcogen_ketal_name(
    parent_carbons: usize,
    locant: usize,
    first: AcetalChalcogenSubstituent,
    second: AcetalChalcogenSubstituent,
) -> String {
    let parent = format!("{}ane", ALKANE_ROOTS[parent_carbons]);
    if first == second {
        let term = acetal_chalcogen_term(first);
        return if first.atomic_number == 8 {
            format!("{locant},{locant}-di{term}{parent}")
        } else {
            format!("{locant},{locant}-bis({term}){parent}")
        };
    }
    let mut substituents = [first, second];
    substituents.sort_by_key(|substituent| acetal_chalcogen_term(*substituent));
    format!(
        "{locant}-{}-{locant}-{}{parent}",
        render_acetal_chalcogen_term(substituents[0]),
        render_acetal_chalcogen_term(substituents[1])
    )
}

fn linear_internal_chalcogen_ketal_graph(
    parent_carbons: usize,
    locant: usize,
    first: AcetalChalcogenSubstituent,
    second: AcetalChalcogenSubstituent,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if parent_carbons < 3 || locant < 2 || locant > (parent_carbons + 1) / 2 {
        return Err(invalid("P-66.6.5 internal ketal parent or locant"));
    }
    let smiles = format!(
        "{}({}{})({}{}){}",
        "C".repeat(locant),
        acetal_chalcogen_symbol(first.atomic_number),
        "C".repeat(first.alkyl_carbons),
        acetal_chalcogen_symbol(second.atomic_number),
        "C".repeat(second.alkyl_carbons),
        "C".repeat(parent_carbons - locant),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_internal_chalcogen_ketal_name(
    name: &str,
) -> Option<(
    usize,
    usize,
    AcetalChalcogenSubstituent,
    AcetalChalcogenSubstituent,
)> {
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        let parent = format!("{}ane", ALKANE_ROOTS[parent_carbons]);
        if !name.ends_with(&parent) {
            continue;
        }
        for locant in 2..=(parent_carbons + 1) / 2 {
            for first_atomic_number in ACETAL_HETEROATOMS {
                for first_alkyl in 1..ALKANE_ROOTS.len() {
                    let first = AcetalChalcogenSubstituent {
                        atomic_number: first_atomic_number,
                        alkyl_carbons: first_alkyl,
                    };
                    for second_atomic_number in ACETAL_HETEROATOMS {
                        for second_alkyl in 1..ALKANE_ROOTS.len() {
                            let second = AcetalChalcogenSubstituent {
                                atomic_number: second_atomic_number,
                                alkyl_carbons: second_alkyl,
                            };
                            if name
                                == linear_internal_chalcogen_ketal_name(
                                    parent_carbons,
                                    locant,
                                    first,
                                    second,
                                )
                            {
                                return Some((parent_carbons, locant, first, second));
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

fn classify_linear_internal_chalcogen_ketal(
    graph: &ChemicalGraphV1,
) -> Option<(
    usize,
    usize,
    AcetalChalcogenSubstituent,
    AcetalChalcogenSubstituent,
)> {
    let adjacency = simple_carbon_chalcogen_adjacency(graph)?;
    for (center, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let hetero_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&graph.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        let carbon_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| graph.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if hetero_neighbors.len() != 2 || carbon_neighbors.len() != 2 {
            continue;
        }

        let mut covered = HashSet::from([center]);
        let mut parent_sides = Vec::new();
        for carbon in carbon_neighbors {
            let chain = linear_carbon_branch(graph, &adjacency, carbon, center)?;
            covered.extend(chain.iter().copied());
            parent_sides.push(chain.len());
        }
        if parent_sides.len() != 2 {
            continue;
        }
        let parent_carbons = parent_sides[0] + parent_sides[1] + 1;
        let locant = parent_sides[0].min(parent_sides[1]) + 1;
        if parent_carbons >= ALKANE_ROOTS.len() {
            continue;
        }

        let mut substituents = Vec::new();
        for hetero in hetero_neighbors {
            if adjacency[hetero].len() != 2 || graph.atoms[hetero].implicit_hydrogens != 0 {
                substituents.clear();
                break;
            }
            let alkyl_start = adjacency[hetero]
                .iter()
                .copied()
                .find(|neighbor| *neighbor != center)?;
            let chain = linear_carbon_branch(graph, &adjacency, alkyl_start, hetero)?;
            if chain.is_empty() || chain.len() >= ALKANE_ROOTS.len() {
                substituents.clear();
                break;
            }
            covered.insert(hetero);
            covered.extend(chain.iter().copied());
            substituents.push(AcetalChalcogenSubstituent {
                atomic_number: graph.atoms[hetero].atomic_number,
                alkyl_carbons: chain.len(),
            });
        }
        if substituents.len() == 2 && covered.len() == graph.atoms.len() {
            return Some((parent_carbons, locant, substituents[0], substituents[1]));
        }
    }
    None
}

fn generated_internal_chalcogen_ketal_result(
    name: &str,
    first: AcetalChalcogenSubstituent,
    second: AcetalChalcogenSubstituent,
) -> NamingResult {
    let oxygen_only = first.atomic_number == 8 && second.atomic_number == 8;
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if oxygen_only {
                "en.iupac2013.p66.6.5.1.1.linear-internal-ketal.generated"
            } else {
                "en.iupac2013.p66.6.5.3.linear-internal-chalcogen-ketal.generated"
            }
            .into(),
            source_section: if oxygen_only {
                "P-66.6.5.1.1"
            } else {
                "P-66.6.5.3"
            }
            .into(),
            summary: "joined the two carbon branches through the internal ketal center, selected the lower parent locant, and cited both O/S/Se/Te substituent prefixes".into(),
        }],
        warnings: Vec::new(),
    }
}

fn chalcogenol_parent_name_at(parent_carbons: usize, locant: usize, atomic_number: u8) -> String {
    match atomic_number {
        8 => format!("{}an-{locant}-ol", ALKANE_ROOTS[parent_carbons]),
        16 => format!("{}ane-{locant}-thiol", ALKANE_ROOTS[parent_carbons]),
        34 => format!("{}ane-{locant}-selenol", ALKANE_ROOTS[parent_carbons]),
        52 => format!("{}ane-{locant}-tellurol", ALKANE_ROOTS[parent_carbons]),
        _ => unreachable!("P-66.6.5 O/S/Se/Te suffix"),
    }
}

fn linear_internal_chalcogen_hemiketal_name(
    parent_carbons: usize,
    locant: usize,
    hydroxy_chalcogen: u8,
    substituent: AcetalChalcogenSubstituent,
) -> String {
    format!(
        "{locant}-{}{}",
        render_acetal_chalcogen_term(substituent),
        chalcogenol_parent_name_at(parent_carbons, locant, hydroxy_chalcogen)
    )
}

fn linear_internal_chalcogen_hemiketal_graph(
    parent_carbons: usize,
    locant: usize,
    hydroxy_chalcogen: u8,
    substituent: AcetalChalcogenSubstituent,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if parent_carbons < 3 || locant < 2 || locant > (parent_carbons + 1) / 2 {
        return Err(invalid("P-66.6.5 internal hemiketal parent or locant"));
    }
    let smiles = format!(
        "{}({})({}{}){}",
        "C".repeat(locant),
        hydroxy_chalcogen_smiles(hydroxy_chalcogen),
        acetal_chalcogen_symbol(substituent.atomic_number),
        "C".repeat(substituent.alkyl_carbons),
        "C".repeat(parent_carbons - locant),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_internal_chalcogen_hemiketal_name(
    name: &str,
) -> Option<(usize, usize, u8, AcetalChalcogenSubstituent)> {
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        for locant in 2..=(parent_carbons + 1) / 2 {
            for hydroxy_chalcogen in ACETAL_HETEROATOMS {
                let parent = chalcogenol_parent_name_at(parent_carbons, locant, hydroxy_chalcogen);
                if !name.ends_with(&parent) {
                    continue;
                }
                for substituent_chalcogen in ACETAL_HETEROATOMS {
                    for alkyl_carbons in 1..ALKANE_ROOTS.len() {
                        let substituent = AcetalChalcogenSubstituent {
                            atomic_number: substituent_chalcogen,
                            alkyl_carbons,
                        };
                        if name
                            == linear_internal_chalcogen_hemiketal_name(
                                parent_carbons,
                                locant,
                                hydroxy_chalcogen,
                                substituent,
                            )
                        {
                            return Some((parent_carbons, locant, hydroxy_chalcogen, substituent));
                        }
                    }
                }
            }
        }
    }
    None
}

fn classify_linear_internal_chalcogen_hemiketal(
    graph: &ChemicalGraphV1,
) -> Option<(usize, usize, u8, AcetalChalcogenSubstituent)> {
    let adjacency = simple_carbon_chalcogen_adjacency(graph)?;
    for (center, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let hetero_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&graph.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        let carbon_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| graph.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if hetero_neighbors.len() != 2 || carbon_neighbors.len() != 2 {
            continue;
        }
        let hydrogen_bearing = hetero_neighbors.iter().copied().find(|hetero| {
            adjacency[*hetero].len() == 1 && graph.atoms[*hetero].implicit_hydrogens == 1
        });
        let substituted = hetero_neighbors.iter().copied().find(|hetero| {
            adjacency[*hetero].len() == 2 && graph.atoms[*hetero].implicit_hydrogens == 0
        });
        let (Some(hydrogen_bearing), Some(substituted)) = (hydrogen_bearing, substituted) else {
            continue;
        };

        let mut covered = HashSet::from([center, hydrogen_bearing, substituted]);
        let mut parent_sides = Vec::new();
        for carbon in carbon_neighbors {
            let chain = linear_carbon_branch(graph, &adjacency, carbon, center)?;
            covered.extend(chain.iter().copied());
            parent_sides.push(chain.len());
        }
        if parent_sides.len() != 2 {
            continue;
        }
        let parent_carbons = parent_sides[0] + parent_sides[1] + 1;
        let locant = parent_sides[0].min(parent_sides[1]) + 1;
        if parent_carbons >= ALKANE_ROOTS.len() {
            continue;
        }

        let alkyl_start = adjacency[substituted]
            .iter()
            .copied()
            .find(|neighbor| *neighbor != center)?;
        let alkyl_chain = linear_carbon_branch(graph, &adjacency, alkyl_start, substituted)?;
        if alkyl_chain.is_empty() || alkyl_chain.len() >= ALKANE_ROOTS.len() {
            continue;
        }
        covered.extend(alkyl_chain.iter().copied());
        if covered.len() == graph.atoms.len() {
            return Some((
                parent_carbons,
                locant,
                graph.atoms[hydrogen_bearing].atomic_number,
                AcetalChalcogenSubstituent {
                    atomic_number: graph.atoms[substituted].atomic_number,
                    alkyl_carbons: alkyl_chain.len(),
                },
            ));
        }
    }
    None
}

fn generated_internal_chalcogen_hemiketal_result(
    name: &str,
    hydroxy_chalcogen: u8,
    substituent: AcetalChalcogenSubstituent,
) -> NamingResult {
    let oxygen_only = hydroxy_chalcogen == 8 && substituent.atomic_number == 8;
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if oxygen_only {
                "en.iupac2013.p66.6.5.2.linear-internal-hemiketal.generated"
            } else {
                "en.iupac2013.p66.6.5.4.linear-internal-chalcogen-hemiketal.generated"
            }
            .into(),
            source_section: if oxygen_only {
                "P-66.6.5.2"
            } else {
                "P-66.6.5.4"
            }
            .into(),
            summary: "joined the two carbon branches through the internal hemiketal center, selected the lower suffix locant, and assigned the hydrogen-bearing and substituted chalcogen branches".into(),
        }],
        warnings: Vec::new(),
    }
}

fn chalcogenol_parent_name(parent_carbons: usize, atomic_number: u8) -> String {
    chalcogenol_parent_name_at(parent_carbons, 1, atomic_number)
}

fn linear_acyclic_chalcogen_hemiacetal_name(
    parent_carbons: usize,
    hydroxy_chalcogen: u8,
    substituent: AcetalChalcogenSubstituent,
) -> String {
    format!(
        "1-{}{}",
        render_acetal_chalcogen_term(substituent),
        chalcogenol_parent_name(parent_carbons, hydroxy_chalcogen)
    )
}

fn hydroxy_chalcogen_smiles(atomic_number: u8) -> &'static str {
    match atomic_number {
        8 => "O",
        16 => "[SH]",
        34 => "[SeH]",
        52 => "[TeH]",
        _ => unreachable!("P-66.6.5.4 O/S/Se/Te hydrogen-bearing branch"),
    }
}

fn linear_acyclic_chalcogen_hemiacetal_graph(
    parent_carbons: usize,
    hydroxy_chalcogen: u8,
    substituent: AcetalChalcogenSubstituent,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = format!(
        "{}({}){}{}",
        "C".repeat(parent_carbons),
        hydroxy_chalcogen_smiles(hydroxy_chalcogen),
        acetal_chalcogen_symbol(substituent.atomic_number),
        "C".repeat(substituent.alkyl_carbons),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn parse_linear_acyclic_chalcogen_hemiacetal_name(
    name: &str,
) -> Option<(usize, u8, AcetalChalcogenSubstituent)> {
    for parent_carbons in 2..ALKANE_ROOTS.len() {
        for hydroxy_chalcogen in ACETAL_HETEROATOMS {
            for substituent_chalcogen in ACETAL_HETEROATOMS {
                for alkyl_carbons in 1..ALKANE_ROOTS.len() {
                    let substituent = AcetalChalcogenSubstituent {
                        atomic_number: substituent_chalcogen,
                        alkyl_carbons,
                    };
                    if hydroxy_chalcogen == 8 && substituent_chalcogen == 8 {
                        continue;
                    }
                    if name
                        == linear_acyclic_chalcogen_hemiacetal_name(
                            parent_carbons,
                            hydroxy_chalcogen,
                            substituent,
                        )
                    {
                        return Some((parent_carbons, hydroxy_chalcogen, substituent));
                    }
                }
            }
        }
    }
    None
}

fn classify_linear_acyclic_chalcogen_hemiacetal(
    graph: &ChemicalGraphV1,
) -> Option<(usize, u8, AcetalChalcogenSubstituent)> {
    let adjacency = simple_carbon_chalcogen_adjacency(graph)?;
    for (center, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let hetero_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| ACETAL_HETEROATOMS.contains(&graph.atoms[*neighbor].atomic_number))
            .collect::<Vec<_>>();
        let carbon_neighbors = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| graph.atoms[*neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if hetero_neighbors.len() != 2
            || carbon_neighbors.len() > 1
            || hetero_neighbors
                .iter()
                .all(|neighbor| graph.atoms[*neighbor].atomic_number == 8)
        {
            continue;
        }
        let hydrogen_bearing = hetero_neighbors.iter().copied().find(|hetero| {
            adjacency[*hetero].len() == 1 && graph.atoms[*hetero].implicit_hydrogens == 1
        });
        let substituted = hetero_neighbors.iter().copied().find(|hetero| {
            adjacency[*hetero].len() == 2 && graph.atoms[*hetero].implicit_hydrogens == 0
        });
        let (Some(hydrogen_bearing), Some(substituted)) = (hydrogen_bearing, substituted) else {
            continue;
        };

        let mut covered = HashSet::from([center, hydrogen_bearing, substituted]);
        let parent_carbons = terminal_parent_chain_length(
            graph,
            &adjacency,
            center,
            &carbon_neighbors,
            &mut covered,
        )?;
        if parent_carbons < 2 || parent_carbons >= ALKANE_ROOTS.len() {
            continue;
        }
        let alkyl_start = adjacency[substituted]
            .iter()
            .copied()
            .find(|neighbor| *neighbor != center)?;
        let alkyl_chain = linear_carbon_branch(graph, &adjacency, alkyl_start, substituted)?;
        if alkyl_chain.is_empty() || alkyl_chain.len() >= ALKANE_ROOTS.len() {
            continue;
        }
        covered.extend(alkyl_chain.iter().copied());
        if covered.len() == graph.atoms.len() {
            return Some((
                parent_carbons,
                graph.atoms[hydrogen_bearing].atomic_number,
                AcetalChalcogenSubstituent {
                    atomic_number: graph.atoms[substituted].atomic_number,
                    alkyl_carbons: alkyl_chain.len(),
                },
            ));
        }
    }
    None
}

fn generated_chalcogen_hemiacetal_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.5.4.linear-acyclic-chalcogen-hemiacetal.generated"
                .into(),
            source_section: "P-66.6.5.4".into(),
            summary: "recognized a terminal O/S/Se/Te hemiacetal center and selected the hydrogen-bearing chalcogenol suffix plus the other alkoxy or alkylchalcogenyl prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn linear_acyclic_hemiacetal_name(parent_carbons: usize, alkyl_carbons: usize) -> String {
    format!(
        "1-{}{}an-1-ol",
        alkoxy_name(alkyl_carbons),
        ALKANE_ROOTS[parent_carbons]
    )
}

fn parse_linear_acyclic_hemiacetal_name(name: &str) -> Option<(usize, usize)> {
    for parent_carbons in 2..ALKANE_ROOTS.len() {
        for alkyl_carbons in 1..ALKANE_ROOTS.len() {
            if name == linear_acyclic_hemiacetal_name(parent_carbons, alkyl_carbons) {
                return Some((parent_carbons, alkyl_carbons));
            }
        }
    }
    None
}

fn linear_acyclic_hemiacetal_graph(
    parent_carbons: usize,
    alkyl_carbons: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!(
        "{}(O)O{}",
        "C".repeat(parent_carbons),
        "C".repeat(alkyl_carbons)
    ))
    .map_err(invalid)
}

fn classify_linear_acyclic_hemiacetal(graph: &ChemicalGraphV1) -> Option<(usize, usize)> {
    let adjacency = simple_carbon_oxygen_adjacency(graph)?;
    for (center, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let oxygen_neighbors: Vec<_> = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| graph.atoms[*neighbor].atomic_number == 8)
            .collect();
        let carbon_neighbors: Vec<_> = adjacency[center]
            .iter()
            .copied()
            .filter(|neighbor| graph.atoms[*neighbor].atomic_number == 6)
            .collect();
        if oxygen_neighbors.len() != 2 || carbon_neighbors.len() > 1 {
            continue;
        }
        let hydroxy = oxygen_neighbors.iter().copied().find(|oxygen| {
            adjacency[*oxygen].len() == 1 && graph.atoms[*oxygen].implicit_hydrogens == 1
        });
        let ether = oxygen_neighbors.iter().copied().find(|oxygen| {
            adjacency[*oxygen].len() == 2 && graph.atoms[*oxygen].implicit_hydrogens == 0
        });
        let (Some(hydroxy), Some(ether)) = (hydroxy, ether) else {
            continue;
        };

        let mut covered = HashSet::from([center, hydroxy, ether]);
        let parent_carbons = terminal_parent_chain_length(
            graph,
            &adjacency,
            center,
            &carbon_neighbors,
            &mut covered,
        )?;
        if parent_carbons < 2 || parent_carbons >= ALKANE_ROOTS.len() {
            continue;
        }
        let alkyl_start = adjacency[ether]
            .iter()
            .copied()
            .find(|neighbor| *neighbor != center)?;
        let alkyl_chain = linear_carbon_branch(graph, &adjacency, alkyl_start, ether)?;
        if alkyl_chain.is_empty() || alkyl_chain.len() >= ALKANE_ROOTS.len() {
            continue;
        }
        covered.extend(alkyl_chain.iter().copied());
        if covered.len() == graph.atoms.len() {
            return Some((parent_carbons, alkyl_chain.len()));
        }
    }
    None
}

fn generated_hemiacetal_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.6.5.2.linear-acyclic-hemiacetal.generated".into(),
            source_section: "P-66.6.5.2".into(),
            summary: "recognized a terminal carbon bearing hydroxy and one linear O-alkyl group and selected the preferred alkoxy alkan-1-ol name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}
fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(), language: NamingLanguage::English, kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.6.{}", source.method),
            source_section: source.section.into(),
            summary: "applied the source-selected aldehyde, acetal, ketal, or chalcogen-analogue construction".into(),
        }],
        warnings: Vec::new(),
    }
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.6 aldehydes".into(),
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
    fn every_p666_source_name_reconstructs_its_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_6(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            let target = source_graph(source).unwrap();
            let same = parsed.graph.is_isomorphic_to(&target).unwrap();
            if !same {
                eprintln!(
                    "current_graph={}",
                    serde_json::to_string(&parsed.graph).unwrap()
                );
                eprintln!("target_graph={}", serde_json::to_string(&target).unwrap());
            }
            assert!(same, "source structure mismatch: {}", source.name);
        }
    }

    #[test]
    fn unbranched_mono_and_dialdehydes_are_generated() {
        for name in [
            "butanal",
            "heptanal",
            "decanal",
            "ethanedial",
            "propanedial",
            "butanedial",
            "hexanedial",
        ] {
            let parsed = parse_p66_6(name, NameKind::Preferred)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p66_6_preferred(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                    .name,
                name
            );
        }
    }

    #[test]
    fn unbranched_chalcogen_aldehydes_are_generated() {
        for name in [
            "methanethial",
            "butanethial",
            "hexaneselenal",
            "decanetellanal",
            "ethanedithial",
            "pentanedithial",
            "butanediselenal",
            "hexaneditellanal",
        ] {
            let parsed = parse_p66_6(name, NameKind::Preferred)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p66_6_preferred(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                    .name,
                name
            );
        }
    }

    #[test]
    fn linear_acyclic_acetals_are_generated_from_topology() {
        for name in [
            "1,1-dimethoxyethane",
            "1-ethoxy-1-methoxypropane",
            "1,1-diethoxypropane",
            "1-butoxy-1-propoxyhexane",
            "1,1-didecyloxydecane",
        ] {
            let parsed = parse_p66_6(name, NameKind::Preferred)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p66_6_preferred(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                    .name,
                name
            );
        }
    }

    #[test]
    fn linear_acyclic_hemiacetals_are_generated_from_topology() {
        for name in [
            "1-methoxyethan-1-ol",
            "1-ethoxybutan-1-ol",
            "1-pentyloxyhexan-1-ol",
            "1-decyloxydecan-1-ol",
        ] {
            let parsed = parse_p66_6(name, NameKind::Preferred)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p66_6_preferred(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                    .name,
                name
            );
        }
    }
    // P-66.6.1/P-44/P-14.3.3: independent source structures exercise
    // the P66 consumer directly, so the public early route cannot mask a
    // remaining whole-example/generator path in this migrated parent family.
    #[test]
    fn mapped_ring_consumers_and_unmigrated_scope_are_explicit() {
        for (name, smiles) in [
            ("benzaldehyde", "O=Cc1ccccc1"),
            ("cyclohexane-1,1-dicarbaldehyde", "O=CC1(C=O)CCCCC1"),
            ("3-chlorocyclopentane-1-carbaldehyde", "O=CC1CC(Cl)CC1"),
        ] {
            let g = crate::smiles::parse_smiles(smiles).unwrap();
            let named = name_p66_6_preferred(&g).unwrap();
            assert_eq!(named.name, name);
            assert!(named
                .decisions
                .iter()
                .any(|d| d.source_section == "P-44.1.2.2"));
            let parsed = parse_p66_6(name, NameKind::Preferred).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
        }
        for (name, smiles) in [
            ("pentanal", "CCCCC=O"),
            ("furan-2-carbaldehyde", "O=Cc1ccco1"),
            ("pyridine-2,6-dicarbaldehyde", "O=Cc1cccc(C=O)n1"),
            ("phosphanecarbaldehyde", "[PH2]C=O"),
        ] {
            let g = crate::smiles::parse_smiles(smiles).unwrap();
            assert!(!super::super::plan::ordinary_carbon_ring_domain(&g));
            assert_eq!(name_p66_6_preferred(&g).unwrap().name, name);
            assert!(parse_p66_6(name, NameKind::Preferred)
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap());
        }
        let general = "3-chlorocyclopentanecarbaldehyde";
        let target = crate::smiles::parse_smiles("O=CC1CC(Cl)CC1").unwrap();
        assert!(parse_p66_6(general, NameKind::Systematic)
            .unwrap()
            .graph
            .is_isomorphic_to(&target)
            .unwrap());
        assert!(matches!(
            parse_p66_6(general, NameKind::Preferred),
            Err(NamingFailure::Unsupported { .. })
        ));
    }
}
