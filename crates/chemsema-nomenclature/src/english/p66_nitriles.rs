//! P-66.5 nitriles, cyanides, and nitrile oxides.

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use crate::graph::{AtomV1, BondKind, BondV1, IndexedGraph, RadicalState};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};
use std::collections::{HashMap, HashSet};

#[derive(Debug)]
pub(crate) struct P665ParseResult {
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

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.5.1.1.1-.4: substitutive nitrile/carbonitrile and cyano prefix.
    general(
        "pentyl cyanide",
        "CCCCCC#N",
        "P-66.5.1.1.1",
        "cyanide-general",
    ),
    pin(
        "pentanedinitrile",
        "N#CCCCC#N",
        "P-66.5.1.1.1",
        "dinitrile-suffix",
    ),
    general(
        "propane-1,3-diyl dicyanide",
        "N#CCCCC#N",
        "P-66.5.1.1.1",
        "cyanide-general",
    ),
    pin(
        "butane-1,1,1-tricarbonitrile",
        "CCCC(C#N)(C#N)C#N",
        "P-66.5.1.1.2",
        "multiplicative-carbonitrile",
    ),
    pin(
        "silanecarbonitrile",
        "[SiH3]C#N",
        "P-66.5.1.1.3",
        "heteroatom-carbonitrile",
    ),
    general(
        "silyl cyanide",
        "[SiH3]C#N",
        "P-66.5.1.1.3",
        "cyanide-general",
    ),
    pin(
        "cyclohexanecarbonitrile",
        "C1CCCCC1C#N",
        "P-66.5.1.1.3",
        "ring-carbonitrile",
    ),
    general(
        "cyclohexyl cyanide",
        "C1CCCCC1C#N",
        "P-66.5.1.1.3",
        "cyanide-general",
    ),
    pin(
        "piperidine-1-carbonitrile",
        "N1(CCCCC1)C#N",
        "P-66.5.1.1.3",
        "heteroatom-carbonitrile",
    ),
    // P-66.5.1.1.3: the suffix is also used on a fused ring system.  The
    // bracketed annulene parent is the preferred parent-hydride spelling;
    // the cycloheptene construction is retained only as a general name.
    pin(
        "(benzo[1,2:4,5]di[7]annulene)-2-carbonitrile",
        "N#CC1=CC=C2C=C3C=CC=CC=C3C=C2C=C1",
        "P-66.5.1.1.3",
        "fused-ring-system-carbonitrile",
    ),
    general(
        "(benzo[1,2:4,5]dicycloheptene)-2-carbonitrile",
        "N#CC1=CC=C2C=C3C=CC=CC=C3C=C2C=C1",
        "P-66.5.1.1.3",
        "fused-ring-system-carbonitrile-general",
    ),
    pin(
        "5-cyanofuran-2-carboxylic acid",
        "N#Cc1ccc(o1)C(=O)O",
        "P-66.5.1.1.4",
        "cyano-prefix-senior-suffix",
    ),
    general(
        "5-cyano-2-furoic acid",
        "N#Cc1ccc(o1)C(=O)O",
        "P-66.5.1.1.4",
        "retained-acid-general",
    ),
    pin(
        "4-(cyanomethyl)heptanedinitrile",
        // P-66.5.1.1.4, PDF p. 680: the numbered parent contains seven
        // carbons (CN-CH2-CH2-CH(-CH2CN)-CH2-CH2-CN). The earlier source
        // record omitted parent carbon 3 and encoded a hexanedinitrile.
        "N#CCCC(CC#N)CCC#N",
        "P-66.5.1.1.4",
        "excess-cyano-prefix",
    ),
    // P-66.5.1.2: retained nitrile PINs and general-only retained names.
    pin(
        "formonitrile",
        "C#N",
        "P-66.5.1.2.1",
        "retained-nitrile-pin",
    ),
    general(
        "methanenitrile",
        "C#N",
        "P-66.5.1.2.1",
        "systematic-nitrile-general",
    ),
    general("hydrogen cyanide", "C#N", "P-66.5.1.2.1", "cyanide-general"),
    pin(
        "acetonitrile",
        "CC#N",
        "P-66.5.1.2.1",
        "retained-nitrile-pin",
    ),
    general(
        "ethanenitrile",
        "CC#N",
        "P-66.5.1.2.1",
        "systematic-nitrile-general",
    ),
    pin(
        "benzonitrile",
        "c1ccccc1C#N",
        "P-66.5.1.2.1",
        "retained-nitrile-pin",
    ),
    general(
        "benzenecarbonitrile",
        "c1ccccc1C#N",
        "P-66.5.1.2.1",
        "systematic-nitrile-general",
    ),
    pin(
        "oxalonitrile",
        "N#CC#N",
        "P-66.5.1.2.1",
        "retained-nitrile-pin",
    ),
    general(
        "ethanedinitrile",
        "N#CC#N",
        "P-66.5.1.2.1",
        "systematic-nitrile-general",
    ),
    pin(
        "furan-2-carbonitrile",
        "N#Cc1ccco1",
        "P-66.5.1.2.2",
        "systematic-carbonitrile-pin",
    ),
    general(
        "furanonitrile",
        "N#Cc1ccco1",
        "P-66.5.1.2.2",
        "retained-general-nitrile",
    ),
    pin(
        "benzene-1,2-dicarbonitrile",
        "N#Cc1ccccc1C#N",
        "P-66.5.1.2.2",
        "systematic-dicarbonitrile-pin",
    ),
    general(
        "phthalonitrile",
        "N#Cc1ccccc1C#N",
        "P-66.5.1.2.2",
        "retained-general-nitrile",
    ),
    pin(
        "benzene-1,3-dicarbonitrile",
        "N#Cc1cccc(C#N)c1",
        "P-66.5.1.2.2",
        "systematic-dicarbonitrile-pin",
    ),
    general(
        "isophthalonitrile",
        "N#Cc1cccc(C#N)c1",
        "P-66.5.1.2.2",
        "retained-general-nitrile",
    ),
    pin(
        "benzene-1,4-dicarbonitrile",
        "N#Cc1ccc(C#N)cc1",
        "P-66.5.1.2.2",
        "systematic-dicarbonitrile-pin",
    ),
    general(
        "terephthalonitrile",
        "N#Cc1ccc(C#N)cc1",
        "P-66.5.1.2.2",
        "retained-general-nitrile",
    ),
    pin(
        "propanenitrile",
        "CCC#N",
        // P-66.5.1.2.3 explicitly sends the preferred name back to the
        // systematic rule in P-66.5.1.1; the retained propiononitrile form is
        // general nomenclature only.
        "P-66.5.1.1.1/P-66.5.1.2.3",
        "systematic-nitrile-pin",
    ),
    general(
        "propionitrile",
        "CCC#N",
        "P-66.5.1.2.3",
        "retained-general-nitrile",
    ),
    pin(
        "butanedinitrile",
        "N#CCCC#N",
        // P-66.5.1.2.3 explicitly selects this systematic P-66.5.1.1 name
        // over retained succinonitrile for preferred nomenclature.
        "P-66.5.1.1.1/P-66.5.1.2.3",
        "systematic-dinitrile-pin",
    ),
    general(
        "succinonitrile",
        "N#CCCC#N",
        "P-66.5.1.2.3",
        "retained-general-nitrile",
    ),
    pin(
        "aminoacetonitrile",
        "NCC#N",
        "P-66.5.1.2.4/P-103.2.8",
        "amino-acid-nitrile",
    ),
    general(
        "glycinonitrile",
        "NCC#N",
        "P-66.5.1.2.4/P-103.2.8",
        "retained-amino-acid-nitrile",
    ),
    // P-66.5.1.3: functional-class cyanides when class seniority requires.
    pin(
        "formyl cyanide",
        "O=CC#N",
        "P-66.5.1.3.1/P-41",
        "acyl-cyanide-pin",
    ),
    general(
        "oxoacetonitrile",
        "O=CC#N",
        "P-66.5.1.3.1",
        "oxo-nitrile-general",
    ),
    pin(
        "acetyl cyanide",
        "CC(=O)C#N",
        "P-66.5.1.3.1/P-41",
        "acyl-cyanide-pin",
    ),
    general(
        "2-oxopropanenitrile",
        "CC(=O)C#N",
        "P-66.5.1.3.1",
        "oxo-nitrile-general",
    ),
    pin(
        "heptanoyl cyanide",
        "CCCCCCC(=O)C#N",
        "P-66.5.1.3.1/P-41",
        "acyl-cyanide-pin",
    ),
    general(
        "2-oxooctanenitrile",
        "CCCCCCC(=O)C#N",
        "P-66.5.1.3.1",
        "oxo-nitrile-general",
    ),
    pin(
        "oxalyl dicyanide",
        "N#CC(=O)C(=O)C#N",
        "P-66.5.1.3.1/P-41",
        "acyl-cyanide-pin",
    ),
    general(
        "2,3-dioxobutanedinitrile",
        "N#CC(=O)C(=O)C#N",
        "P-66.5.1.3.1",
        "oxo-nitrile-general",
    ),
    pin(
        "methanesulfonyl cyanide",
        "CS(=O)(=O)C#N",
        "P-66.5.1.3.2",
        "chalcogen-acid-cyanide",
    ),
    pin(
        "benzeneseleninyl cyanide",
        "c1ccccc1[Se](=O)C#N",
        "P-66.5.1.3.2",
        "chalcogen-acid-cyanide",
    ),
    // P-66.5.2 substituted nitriles and class seniority.
    pin(
        "5-oxohexanenitrile",
        "CC(=O)CCCC#N",
        "P-66.5.2/P-41",
        "substituted-nitrile-pin",
    ),
    pin(
        "4-hydroxybutanenitrile",
        "OCCCC#N",
        "P-66.5.2/P-41",
        "substituted-nitrile-pin",
    ),
    pin(
        "3-amino-1H-pyrazole-4-carbonitrile",
        "Nc1n[nH]cc1C#N",
        "P-66.5.2/P-41",
        "substituted-ring-carbonitrile",
    ),
    pin(
        "(3-bromophenyl)acetonitrile",
        "N#CCc1cccc(Br)c1",
        "P-66.5.2",
        "substituted-nitrile-pin",
    ),
    pin(
        "3,5-bis(2-aminoethyl)benzonitrile",
        "NCCc1cc(C#N)cc(CCN)c1",
        "P-66.5.2/P-41",
        "substituted-ring-carbonitrile",
    ),
    pin(
        "3,3′-azanediyldipropanenitrile",
        "N(CCC#N)CCC#N",
        "P-66.5.2",
        "multiplicative-nitrile-pin",
    ),
    pin(
        "2-chloro-6-nitrobenzonitrile",
        "N#Cc1c(Cl)cccc1[N+](=O)[O-]",
        "P-66.5.2",
        "substituted-ring-carbonitrile",
    ),
    pin(
        "2-methoxybenzonitrile",
        "COc1ccccc1C#N",
        "P-66.5.2",
        "substituted-ring-carbonitrile",
    ),
    pin(
        "3-chloropropanoyl cyanide",
        "ClCCC(=O)C#N",
        "P-66.5.2/P-66.5.1.3.1",
        "substituted-acyl-cyanide",
    ),
    general(
        "4-chloro-2-oxobutanenitrile",
        "ClCCC(=O)C#N",
        "P-66.5.2",
        "oxo-nitrile-general",
    ),
    // P-66.5.3 carbonic and polycarbonic cyanides.
    pin(
        "carbonyl dicyanide",
        "N#CC(=O)C#N",
        "P-66.5.3.1",
        "carbonic-cyanide",
    ),
    general(
        "2-oxopropanedinitrile",
        "N#CC(=O)C#N",
        "P-66.5.3.1",
        "oxo-nitrile-general",
    ),
    pin(
        "carbonimidoyl dicyanide",
        "N#CC(=N)C#N",
        "P-66.5.3.1",
        "carbonic-cyanide",
    ),
    pin(
        "carbonohydrazonoyl dicyanide",
        "N#CC(=NN)C#N",
        "P-66.5.3.1",
        "carbonic-cyanide",
    ),
    pin(
        "carbamoyl cyanide",
        "NC(=O)C#N",
        "P-66.5.3.1",
        "carbonic-cyanide",
    ),
    pin(
        "dicarbonic dicyanide",
        "N#CC(=O)OC(=O)C#N",
        "P-66.5.3.1/P-65.5.3.2",
        "polycarbonic-cyanide",
    ),
    // P-66.5.4 nitrile oxides: oxide naming is preferred.
    pin(
        "benzonitrile oxide",
        "c1ccccc1C#[N+][O-]",
        "P-66.5.4.1/P-74.2.2.2.1.2",
        "nitrile-oxide-pin",
    ),
    general(
        "benzylidyne(oxo)-λ5-azane",
        "c1ccccc1C#[N+][O-]",
        "P-66.5.4.1/P-14.1",
        "lambda-oxo-general",
    ),
    general(
        "(benzylidyneazaniumyl)oxidanide",
        "c1ccccc1C#[N+][O-]",
        "P-66.5.4.1/P-74",
        "zwitterion-general",
    ),
    pin(
        "formonitrile oxide",
        "C#[N+][O-]",
        "P-66.5.4.1/P-74.2.2.2.1.2",
        "nitrile-oxide-pin",
    ),
    general(
        "methylidyne(oxo)-λ5-azane",
        "C#[N+][O-]",
        "P-66.5.4.1/P-14.1",
        "lambda-oxo-general",
    ),
    general(
        "(methylidyneazaniumyl)oxidanide",
        "C#[N+][O-]",
        "P-66.5.4.1/P-74",
        "zwitterion-general",
    ),
    pin(
        "4-(methoxycarbonyl)benzonitrile oxide",
        "COC(=O)c1ccc(C#[N+][O-])cc1",
        "P-66.5.4.2",
        "nitrile-oxide-whole-name",
    ),
    pin(
        "sodium 4-[(oxo-λ5-azanylidene)methyl]benzoate",
        "[Na+].[O-]C(=O)c1ccc(C#[N+][O-])cc1",
        "P-66.5.4.2",
        "lambda-oxo-prefix-pin",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "4-hydroxybutyronitrile",
    "3,3′-azanediyldipropionitrile",
    "3-chloropropionyl cyanide",
    "oxomalononitrile",
    "2-iminopropanedinitrile",
    "2-hydrazonopropanedinitrile",
    "methyl 4-[(oxo-λ5-azanylidine)methyl]benzoate",
    "methyl 4-isofulminatobenzoate",
    "sodium 4-isofulminatobenzoate",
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

pub(crate) fn p66_5_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p66_5_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_5_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-66.5.1/.2: the same mapped principal-group plan owns migrated
    // mononitriles in both public dispatch and this legacy family wrapper.
    // Non-migrated ring/multiple/class methods continue below.
    if kind==NameKind::Preferred {
        if let Some(plan)=super::plan::plan_organic_graph(graph)?.and_then(|p|p.structure) {
            if plan.groups().iter().any(|g|matches!(g.role,super::plan::GroupRole::PrincipalNitrile|super::plan::GroupRole::CyanoPrefix)) {
                return plan.render();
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
    if kind == NameKind::Preferred {
        // P-66.5.1.1.4/P-65.1.2.3: carboxylic acid is senior to nitrile.
        // Keep the acid parent and cite an external C#N group by the
        // preferred prefix `cyano`, including at the chain end.
        if let Some(name) = generated_cyano_alkanoic_acid_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.1.4/P-65.1.2.3",
                "generated-cyano-alkanoic-acid",
                "selected the carboxylic acid parent and cited the external nitrile carbon by a locanted cyano prefix",
            ));
        }
        // P-66.5.1.1.4: when several nitrile groups are subordinate to the
        // senior acid parent, cite every external nitrile carbon through one
        // locanted multiplicative cyano prefix, including repeated locants.
        if let Some(name) = generated_polycyano_alkanoic_acid_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.1.4/P-65.1.2.3",
                "generated-polycyano-alkanoic-acid",
                "selected the carboxylic acid parent and cited all external nitrile carbons by a locanted multiplicative cyano prefix",
            ));
        }
        // P-66.5.1.1.4/P-65.1.2.3: on a simple cycloalkanecarboxylic-acid
        // parent, number the acid-bearing ring carbon as 1 and cite an
        // external nitrile carbon by the preferred cyano prefix.
        if let Some(name) = generated_cyano_cycloalkane_carboxylic_acid_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.1.4/P-65.1.2.3",
                "generated-cyano-cycloalkane-carboxylic-acid",
                "selected the cycloalkanecarboxylic acid parent, numbered its attachment carbon as 1, chose the shorter ring direction, and cited the external nitrile as cyano",
            ));
        }
        // P-66.5.1.1.4/P-44: multiple nitrile groups subordinate to a
        // cycloalkanecarboxylic acid share a multiplicative cyano prefix.
        // Compare both directions from fixed acid-bearing ring locant 1.
        if let Some(name) = generated_polycyano_cycloalkane_carboxylic_acid_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.1.4/P-44/P-65.1.2.3",
                "generated-polycyano-cycloalkane-carboxylic-acid",
                "selected the cycloalkanecarboxylic acid parent, fixed its attachment carbon as 1, compared both ring directions, and cited all external nitrile groups by a locanted multiplicative cyano prefix",
            ));
        }
        // P-66.5.1.1.2: when more than two terminal cyano groups are
        // attached to an unbranched alkane, none of their carbons enters
        // the parent; use locanted multiplicative `carbonitrile` suffixes.
        // Generate every constitution with 3-20 external cyano groups on
        // an unbranched C1-C20 parent, subject to ordinary carbon valence.
        if let Some(name) = generated_unbranched_polycarbonitrile_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.1.2",
                "generated-unbranched-polycarbonitrile",
                "kept all cyano carbons outside the unbranched alkane, selected the lowest locant sequence, and used the locanted multiplicative carbonitrile suffix",
            ));
        }
        // P-66.5.1.1.4/P-44: only after P-66.5.1.1.2 has failed to find an
        // unbranched alkane carrying all three cyano groups may two nitrile
        // carbons define a dinitrile parent and the branched third arm be
        // cited as cyanomethyl.
        if let Some(name) = generated_cyanomethyl_alkanedinitrile_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.1.4/P-44",
                "generated-cyanomethyl-alkanedinitrile",
                "found no unbranched parent hydride carrying all three cyano groups, then selected the longest chain joining two nitrile carbons, assigned the lower substituent locant, and cited the branched third arm as cyanomethyl",
            ));
        }
        // P-66.5.1.1.1/P-66.5.1.2.1: the nitrile carbon belongs to an
        // eligible unbranched parent. Generate mono- and dinitriles, selecting
        // the finite retained preferred names for the C1/C2 boundary members.
        for carbons in 2..ALKANE_ROOTS.len() {
            let candidate = linear_dinitrile_graph(carbons)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                let name = linear_dinitrile_name(carbons);
                return Ok(generated_nitrile_result(&name, true));
            }
        }
        // P-66.5.1.1.3: a nitrile carbon outside a ring parent is cited by
        // the `carbonitrile` suffix.
        if let Some(name) = generated_cycloalkane_carbonitrile_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.1.3",
                "generated-ring-carbonitrile",
                "kept the nitrile carbon outside the cycloalkane parent and selected carbonitrile",
            ));
        }
        // P-66.5.1.3.1/P-41: alpha-oxo nitriles may be named as acyl
        // cyanides; their class seniority makes this the PIN route.
        // P-65.5.2.1 supplies the acyl + separate cyanide class construction.
        if let Some(name) = generated_linear_acyl_cyanide_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.3.1/P-65.5.2.1/P-41",
                "generated-acyl-cyanide",
                "recognized the alpha-oxo nitrile as the corresponding acyl cyanide",
            ));
        }
        if let Some(name) = generated_cycloalkane_acyl_cyanide_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.3.1/P-65.1.7.1/P-65.5.2.1/P-41",
                "generated-cycloalkane-acyl-cyanide",
                "recognized the ring-derived alpha-oxo nitrile and selected the corresponding cycloalkanecarbonyl cyanide functional-class name",
            ));
        }
        // P-66.5.1.3.2/P-65.3.2.2.2: formal replacement of the hydroxy
        // group of sulfinic/sulfonic, seleninic/selenonic, or
        // tellurinic/telluronic acids by cyano gives a functional-class
        // cyanide.  The acyl prefix keeps the preferred parent-hydride form.
        if let Some(name) = generated_chalcogen_acyl_cyanide_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.3.2/P-65.3.2.2.2",
                "generated-chalcogen-acyl-cyanide",
                "recognized formal hydroxy-to-cyano replacement on a sulfur, selenium, or tellurium acid and retained the corresponding preferred acyl prefix",
            ));
        }
        // P-66.5.2/P-41: nitrile is senior to ketone, hydroxy, amine, and
        // imine characteristic groups.  Keep the nitrile carbon at locant 1
        // of the parent chain and cite the subordinate group as oxo,
        // hydroxy, amino, or imino.  This route follows the acyl-cyanide
        // checks above because P-66.5.1.3.1 specifically makes an alpha-oxo
        // nitrile an acyl cyanide PIN.
        if let Some(name) = generated_substituted_linear_nitrile_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.2/P-41/P-65.1.2.3",
                "generated-substituted-linear-nitrile",
                "kept nitrile as the senior suffix, numbered its carbon as locant 1, and cited the subordinate ketone, hydroxy, amine, or imine group by prefix",
            ));
        }
        // P-66.5.2/P-65.1.2.4: benzonitrile retains the nitrile-bearing
        // ring carbon as locant 1.  A single lower-ranked substituent takes
        // the lowest symmetry-equivalent ring locant and is cited by prefix.
        if let Some(name) = generated_monosubstituted_benzonitrile_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.2/P-65.1.2.4",
                "generated-monosubstituted-benzonitrile",
                "kept benzonitrile as the parent, fixed the nitrile-bearing carbon as locant 1, and assigned the single prefix the lowest symmetry-equivalent locant",
            ));
        }
        // P-66.5.1.1.3/P-66.6.1.1.3: carbonitrile and carbaldehyde use
        // the same parent whenever the characteristic carbon lies outside
        // that parent. Specialized simple-ring and monosubstituted-benzene
        // routes above retain their established decisions; this compositor
        // covers the broader executable aldehyde-parent space.
        if let Some(name) = generated_external_carbonitrile_via_aldehyde_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.1.1.3/P-66.6.1.1.3/P-66.6.4",
                "generated-external-carbonitrile-via-aldehyde",
                "mapped the external nitrile carbon to the corresponding aldehyde, reused its complete parent and numbering decision, and replaced only carbaldehyde/benzaldehyde by carbonitrile/benzonitrile",
            ));
        }
        // P-66.5.3.1: cyanides of di- and polycarbonic acids use
        // functional-class nomenclature with two terminal cyano groups.
        if let Some(name) = polycarbonic_dicyanide_via_acid_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.3.1/P-65.2.3",
                "polycarbonic-dicyanide-acid-join",
                "restored the corresponding polycarbonic acid so its parent direction and mixed replacement locants determine the dicyanide name",
            ));
        }
        if let Some(name) = generated_polycarbonic_dicyanide_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.3.1/P-65.5.3.2",
                "generated-polycarbonic-dicyanide",
                "counted the oxygen-linked carbonic units and selected the polycarbonic dicyanide functional-class name",
            ));
        }
        // P-66.5.4.2/P-41/P-65.6.2: method (1) names a nitrile oxide as
        // a complete class name only while that group supplies the parent.
        // A carboxylate salt is senior, so the same C#N(+)-O(-) group is
        // cited from its carbon attachment as the compound prefix
        // `[(oxo-λ5-azanylidene)methyl]`.  This branch performs that
        // senior-parent decision on the actual ionic graph; it is not a
        // spelling alias for the source example.
        if let Some(name) = generated_nitrile_oxide_benzoate_salt_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.4.2/P-41/P-65.6.2",
                "generated-lambda-oxo-prefix-benzoate-salt",
                "kept the senior benzoate salt parent and cited the carbon-attached nitrile oxide by the compound lambda/oxo prefix",
            ));
        }
        // P-66.5.4.1/P-74.2.2.2.1.2: method (1), which supplies the PIN,
        // appends the class word to the complete nitrile name.  Remove the
        // terminal chalcogen only long enough to run the existing P-66.5
        // parent/prefix decision path; this preserves every already
        // executable complete mononitrile name instead of enumerating
        // separate linear, cyclic, and substituted tables here.
        if let Some(name) = generated_complete_nitrile_chalcogenide_name(graph)? {
            return Ok(generated_special_nitrile_result(
                &name,
                "P-66.5.4.1/P-74.2.2.2.1.2",
                "generated-complete-nitrile-chalcogenide",
                "formed the preferred name by appending oxide, sulfide, selenide, or telluride to the complete executable mononitrile name",
            ));
        }
    }
    Err(unsupported(
        "graph is outside the implemented P-66.5 source structures",
    ))
}

pub(crate) fn parse_p66_5(name: &str, kind: NameKind) -> Result<P665ParseResult, NamingFailure> {
    // P-102.3.2/.3/P-102.5.6.6.2.1: a configured carbohydrate nitrile
    // must not be interpreted by a stereo-free retained-answer structure.
    if name.ends_with("ononitrile") && (name.starts_with("D-") || name.starts_with("L-")) {
        return Err(NamingFailure::Unsupported {feature:"configured carbohydrate nitrile requires typed D/L parent reconstruction".into(),rule_area:"P-102.3/P-102.5.6.6.2.1".into()});
    }
    if p66_5_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.5"),
        });
    }
    if kind == NameKind::Preferred {
        if let Some(graph) = parse_generated_cyano_alkanoic_acid_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P665ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_polycyano_alkanoic_acid_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P665ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_cyano_cycloalkane_carboxylic_acid_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P665ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_polycyano_cycloalkane_carboxylic_acid_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P665ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(graph) = parse_generated_cyanomethyl_alkanedinitrile_name(name)? {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P665ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(carbons) = parse_linear_mononitrile_name(name) {
            let graph = linear_mononitrile_graph(carbons)?;
            let canonical_name = linear_mononitrile_name(carbons);
            let named = generated_nitrile_result(&canonical_name, false);
            return Ok(P665ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some(carbons) = parse_linear_dinitrile_name(name) {
            let graph = linear_dinitrile_graph(carbons)?;
            let canonical_name = linear_dinitrile_name(carbons);
            let named = generated_nitrile_result(&canonical_name, true);
            return Ok(P665ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        let generated = parse_generated_unbranched_polycarbonitrile_name(name)?
            .or(parse_generated_external_carbonitrile_via_aldehyde_name(name)?)
            .or(parse_generated_cycloalkane_carbonitrile_name(name)?)
            .or(parse_generated_linear_acyl_cyanide_name(name)?)
            .or(parse_generated_cycloalkane_acyl_cyanide_name(name)?)
            .or(parse_generated_chalcogen_acyl_cyanide_name(name)?)
            .or(parse_generated_substituted_linear_nitrile_name(name)?)
            .or(parse_generated_monosubstituted_benzonitrile_name(name)?)
            .or(parse_polycarbonic_dicyanide_via_acid(name)?)
            .or(parse_generated_polycarbonic_dicyanide_name(name)?)
            .or(parse_generated_nitrile_oxide_benzoate_salt_name(name)?)
            .or(parse_generated_complete_nitrile_chalcogenide_name(name)?);
        if let Some(graph) = generated {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P665ParseResult {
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
        .ok_or_else(|| unsupported("name is not in the implemented P-66.5 grammar"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P665ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn cyano_alkanoic_acid_name(parent_carbons: usize, cyano_locant: usize) -> String {
    // P-66.5.1.1.4/P-65.1.2.3: number from the carboxylic acid carbon and
    // cite the external nitrile carbon as a locanted cyano prefix.
    format!(
        "{cyano_locant}-cyano{}anoic acid",
        ALKANE_ROOTS[parent_carbons]
    )
}

fn cyano_alkanoic_acid_graph(
    parent_carbons: usize,
    cyano_locant: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.5.1.1.4: construct a C3-C20 unbranched alkanoic-acid parent
    // bearing one external C#N group at any nonacid parent position.
    if !(3..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || !(2..=parent_carbons).contains(&cyano_locant)
    {
        return Err(invalid("P-66.5.1.1.4 cyano acid locant"));
    }
    let mut smiles = String::from("O=C(O)");
    for position in 2..=parent_carbons {
        if position == cyano_locant {
            smiles.push_str("C(C#N)");
        } else {
            smiles.push('C');
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_cyano_alkanoic_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.5.1.1.4: recognize the simple monocyano C3-C20 alkanoic-acid
    // family; the nitrile carbon never enters the senior acid parent.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        for cyano_locant in 2..=parent_carbons {
            if graph
                .is_isomorphic_to(&cyano_alkanoic_acid_graph(parent_carbons, cyano_locant)?)
                .map_err(invalid)?
            {
                return Ok(Some(cyano_alkanoic_acid_name(parent_carbons, cyano_locant)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_cyano_alkanoic_acid_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-66.5.1.1.4: accept only canonical locanted cyano names for the
    // bounded simple alkanoic-acid family.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        for cyano_locant in 2..=parent_carbons {
            if name == cyano_alkanoic_acid_name(parent_carbons, cyano_locant) {
                return cyano_alkanoic_acid_graph(parent_carbons, cyano_locant).map(Some);
            }
        }
    }
    Ok(None)
}

fn cyano_cycloalkane_carboxylic_acid_name(ring_size: usize, cyano_locant: usize) -> String {
    // P-66.5.1.1.4/P-65.1.2.3: the ring carbon attached to COOH is position
    // 1 and the external nitrile carbon is cited as `cyano`.
    format!(
        "{cyano_locant}-cyanocyclo{}ane-1-carboxylic acid",
        ALKANE_ROOTS[ring_size]
    )
}

fn cyano_cycloalkane_carboxylic_acid_graph(
    ring_size: usize,
    cyano_locant: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.5.1.1.4: construct a simple C3-C20 carbon ring bearing COOH at
    // position 1 and one external C#N branch at its lowest equivalent locant.
    if !(3..ALKANE_ROOTS.len()).contains(&ring_size)
        || !(1..=(ring_size / 2 + 1)).contains(&cyano_locant)
    {
        return Err(invalid("P-66.5.1.1.4 cyano ring acid locant"));
    }
    let mut smiles = String::from("C1(C(=O)O)");
    if cyano_locant == 1 {
        smiles.push_str("(C#N)");
    }
    for position in 2..=ring_size {
        if position == cyano_locant {
            smiles.push_str("C(C#N)");
        } else {
            smiles.push('C');
        }
    }
    smiles.push('1');
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_cyano_cycloalkane_carboxylic_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.5.1.1.4/P-44: compare the two ring directions from acid-bearing
    // carbon 1 and generate the lower symmetry-equivalent cyano locant.
    for ring_size in 3..ALKANE_ROOTS.len() {
        for cyano_locant in 1..=ring_size / 2 + 1 {
            if graph
                .is_isomorphic_to(&cyano_cycloalkane_carboxylic_acid_graph(
                    ring_size,
                    cyano_locant,
                )?)
                .map_err(invalid)?
            {
                return Ok(Some(cyano_cycloalkane_carboxylic_acid_name(
                    ring_size,
                    cyano_locant,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_cyano_cycloalkane_carboxylic_acid_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-66.5.1.1.4/P-44: accept only the canonical lower-locant simple-ring
    // name that graph-to-name can reproduce.
    for ring_size in 3..ALKANE_ROOTS.len() {
        for cyano_locant in 1..=ring_size / 2 + 1 {
            if name == cyano_cycloalkane_carboxylic_acid_name(ring_size, cyano_locant) {
                return cyano_cycloalkane_carboxylic_acid_graph(ring_size, cyano_locant).map(Some);
            }
        }
    }
    Ok(None)
}

fn polycyano_cycloalkane_carboxylic_acid_name(ring_size: usize, locants: &[usize]) -> String {
    // P-66.5.1.1.4: all subordinate nitrile groups on the selected ring
    // share one sorted, possibly repeated locant list and multiplier.
    let locants_text = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{locants_text}-{}cyanocyclo{}ane-1-carboxylic acid",
        MULTIPLIERS[locants.len()],
        ALKANE_ROOTS[ring_size]
    )
}

fn polycyano_cycloalkane_carboxylic_acid_graph(
    ring_size: usize,
    locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.5.1.1.4: construct the ring acid and attach each external C#N
    // branch at its locant; ChemicalGraphV1 validation enforces local valence.
    if !(3..ALKANE_ROOTS.len()).contains(&ring_size)
        || !(2..MULTIPLIERS.len()).contains(&locants.len())
        || locants
            .iter()
            .any(|locant| !(1..=ring_size).contains(locant))
        || locants.windows(2).any(|pair| pair[0] > pair[1])
    {
        return Err(invalid("P-66.5.1.1.4 polycyano ring acid locants"));
    }
    let mut smiles = String::from("C1(C(=O)O)");
    for _ in 0..locants.iter().filter(|locant| **locant == 1).count() {
        smiles.push_str("(C#N)");
    }
    for position in 2..=ring_size {
        smiles.push('C');
        for _ in 0..locants.iter().filter(|locant| **locant == position).count() {
            smiles.push_str("(C#N)");
        }
    }
    smiles.push('1');
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn ordered_simple_carbon_ring(
    adjacency: &[Vec<(usize, BondKind)>],
    ring: &HashSet<usize>,
    start: usize,
    first: usize,
) -> Option<Vec<usize>> {
    // P-44/P-66.5.1.1.4: enumerate one of the two ring directions from
    // fixed locant 1 without relying on atom identifier order.
    let mut order = vec![start];
    let mut previous = start;
    let mut current = first;
    while current != start {
        if order.contains(&current) || !ring.contains(&current) {
            return None;
        }
        order.push(current);
        let next = adjacency[current]
            .iter()
            .filter_map(|(neighbor, kind)| {
                (*kind == BondKind::Single && ring.contains(neighbor) && *neighbor != previous)
                    .then_some(*neighbor)
            })
            .collect::<Vec<_>>();
        let [next] = next.as_slice() else {
            return None;
        };
        previous = current;
        current = *next;
    }
    (order.len() == ring.len()).then_some(order)
}

fn generated_polycyano_cycloalkane_carboxylic_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.5.1.1.4/P-44: remove all C#N branches, verify one simple carbon
    // ring plus one COOH group, and compare locant sequences in both directions.
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 7 | 8)
        })
        || graph.bonds.iter().any(|bond| {
            !matches!(
                bond.kind,
                BondKind::Single | BondKind::Double | BondKind::Triple
            )
        })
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
            .ok_or_else(|| invalid("P-66.5.1.1.4 missing ring-acid endpoint"))?;
        let right = *indices
            .get(bond.atoms[1].as_str())
            .ok_or_else(|| invalid("P-66.5.1.1.4 missing ring-acid endpoint"))?;
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }
    let mut removed = HashSet::new();
    let mut attachments = Vec::new();
    for (nitrogen, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        let [(nitrile_carbon, BondKind::Triple)] = adjacency[nitrogen].as_slice() else {
            return Ok(None);
        };
        if graph.atoms[*nitrile_carbon].atomic_number != 6 || adjacency[*nitrile_carbon].len() != 2
        {
            return Ok(None);
        }
        let Some((parent, BondKind::Single)) = adjacency[*nitrile_carbon]
            .iter()
            .copied()
            .find(|(neighbor, _)| *neighbor != nitrogen)
        else {
            return Ok(None);
        };
        removed.insert(nitrogen);
        removed.insert(*nitrile_carbon);
        attachments.push(parent);
    }
    if !(2..MULTIPLIERS.len()).contains(&attachments.len()) {
        return Ok(None);
    }
    let remaining_carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| atom.atomic_number == 6 && !removed.contains(index))
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    let acid_carbons = remaining_carbons
        .iter()
        .copied()
        .filter(|carbon| {
            adjacency[*carbon]
                .iter()
                .filter(|(neighbor, kind)| {
                    *kind == BondKind::Double && graph.atoms[*neighbor].atomic_number == 8
                })
                .count()
                == 1
                && adjacency[*carbon]
                    .iter()
                    .filter(|(neighbor, kind)| {
                        *kind == BondKind::Single
                            && graph.atoms[*neighbor].atomic_number == 8
                            && graph.atoms[*neighbor].implicit_hydrogens == 1
                    })
                    .count()
                    == 1
        })
        .collect::<Vec<_>>();
    if acid_carbons.len() != 1 {
        return Ok(None);
    }
    let acid_carbon = acid_carbons[0];
    let ring_start = adjacency[acid_carbon]
        .iter()
        .filter_map(|(neighbor, kind)| {
            (*kind == BondKind::Single && graph.atoms[*neighbor].atomic_number == 6)
                .then_some(*neighbor)
        })
        .collect::<Vec<_>>();
    let [ring_start] = ring_start.as_slice() else {
        return Ok(None);
    };
    let ring = remaining_carbons
        .iter()
        .copied()
        .filter(|carbon| *carbon != acid_carbon)
        .collect::<HashSet<_>>();
    if !(3..ALKANE_ROOTS.len()).contains(&ring.len()) || !ring.contains(ring_start) {
        return Ok(None);
    }
    if ring.iter().any(|carbon| {
        adjacency[*carbon]
            .iter()
            .filter(|(neighbor, kind)| *kind == BondKind::Single && ring.contains(neighbor))
            .count()
            != 2
    }) {
        return Ok(None);
    }
    let directions = adjacency[*ring_start]
        .iter()
        .filter_map(|(neighbor, kind)| {
            (*kind == BondKind::Single && ring.contains(neighbor)).then_some(*neighbor)
        })
        .collect::<Vec<_>>();
    let [first, second] = directions.as_slice() else {
        return Ok(None);
    };
    let forward_order = ordered_simple_carbon_ring(&adjacency, &ring, *ring_start, *first)
        .ok_or_else(|| invalid("P-66.5.1.1.4 invalid forward ring order"))?;
    let reverse_order = ordered_simple_carbon_ring(&adjacency, &ring, *ring_start, *second)
        .ok_or_else(|| invalid("P-66.5.1.1.4 invalid reverse ring order"))?;
    let locants_for = |order: &[usize]| -> Option<Vec<usize>> {
        let positions = order
            .iter()
            .enumerate()
            .map(|(offset, atom)| (*atom, offset + 1))
            .collect::<HashMap<_, _>>();
        let mut locants = attachments
            .iter()
            .map(|atom| positions.get(atom).copied())
            .collect::<Option<Vec<_>>>()?;
        locants.sort_unstable();
        Some(locants)
    };
    let forward = locants_for(&forward_order)
        .ok_or_else(|| invalid("P-66.5.1.1.4 cyano attachment outside selected ring"))?;
    let reverse = locants_for(&reverse_order)
        .ok_or_else(|| invalid("P-66.5.1.1.4 cyano attachment outside selected ring"))?;
    let locants = if reverse < forward { reverse } else { forward };
    let candidate = polycyano_cycloalkane_carboxylic_acid_graph(ring.len(), &locants)?;
    if !graph.is_isomorphic_to(&candidate).map_err(invalid)? {
        return Ok(None);
    }
    Ok(Some(polycyano_cycloalkane_carboxylic_acid_name(
        ring.len(),
        &locants,
    )))
}

fn parse_generated_polycyano_cycloalkane_carboxylic_acid_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-66.5.1.1.4/P-44: validate multiplier, sorted repeated locants, and
    // canonical choice between the two directions fixed at ring locant 1.
    for ring_size in 3..ALKANE_ROOTS.len() {
        let parent = format!("cyclo{}ane-1-carboxylic acid", ALKANE_ROOTS[ring_size]);
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        for count in 2..MULTIPLIERS.len() {
            let suffix = format!("-{}cyano", MULTIPLIERS[count]);
            let Some(locant_text) = prefix.strip_suffix(&suffix) else {
                continue;
            };
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid("P-66.5.1.1.4 malformed ring cyano locant"))?;
            if locants.len() != count
                || locants.windows(2).any(|pair| pair[0] > pair[1])
                || locants
                    .iter()
                    .any(|locant| !(1..=ring_size).contains(locant))
            {
                continue;
            }
            let mut reversed = locants
                .iter()
                .map(|locant| {
                    if *locant == 1 {
                        1
                    } else {
                        ring_size + 2 - locant
                    }
                })
                .collect::<Vec<_>>();
            reversed.sort_unstable();
            if reversed < locants
                || name != polycyano_cycloalkane_carboxylic_acid_name(ring_size, &locants)
            {
                continue;
            }
            return polycyano_cycloalkane_carboxylic_acid_graph(ring_size, &locants).map(Some);
        }
    }
    Ok(None)
}

fn polycyano_alkanoic_acid_name(parent_carbons: usize, locants: &[usize]) -> String {
    // P-66.5.1.1.4: all subordinate nitrile groups share one sorted locant
    // list and the simple multiplicative cyano prefix.
    let count = locants.len();
    let locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{locants}-{}cyano{}anoic acid",
        MULTIPLIERS[count], ALKANE_ROOTS[parent_carbons]
    )
}

fn polycyano_alkanoic_acid_graph(
    parent_carbons: usize,
    locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.5.1.1.4: construct the senior unbranched acid parent and attach
    // every external C#N branch at its stated (possibly repeated) locant.
    if !(3..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || !(2..MULTIPLIERS.len()).contains(&locants.len())
        || locants
            .iter()
            .any(|locant| !(2..=parent_carbons).contains(locant))
        || locants.windows(2).any(|pair| pair[0] > pair[1])
    {
        return Err(invalid("P-66.5.1.1.4 polycyano acid locants"));
    }
    let mut smiles = String::from("O=C(O)");
    for position in 2..=parent_carbons {
        smiles.push('C');
        for _ in 0..locants.iter().filter(|locant| **locant == position).count() {
            smiles.push_str("(C#N)");
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_polycyano_alkanoic_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.5.1.1.4: remove every terminal C#N branch, verify that the
    // remainder is one unbranched alkanoic acid, then read locants from COOH.
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 7 | 8)
        })
        || graph.bonds.iter().any(|bond| {
            !matches!(
                bond.kind,
                BondKind::Single | BondKind::Double | BondKind::Triple
            )
        })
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
            .ok_or_else(|| invalid("P-66.5.1.1.4 missing bond endpoint"))?;
        let right = *indices
            .get(bond.atoms[1].as_str())
            .ok_or_else(|| invalid("P-66.5.1.1.4 missing bond endpoint"))?;
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }
    let mut removed = HashSet::new();
    let mut attachments = Vec::new();
    for (nitrogen, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        let [(nitrile_carbon, BondKind::Triple)] = adjacency[nitrogen].as_slice() else {
            return Ok(None);
        };
        if graph.atoms[*nitrile_carbon].atomic_number != 6 || adjacency[*nitrile_carbon].len() != 2
        {
            return Ok(None);
        }
        let Some((parent, BondKind::Single)) = adjacency[*nitrile_carbon]
            .iter()
            .copied()
            .find(|(neighbor, _)| *neighbor != nitrogen)
        else {
            return Ok(None);
        };
        if graph.atoms[parent].atomic_number != 6 {
            return Ok(None);
        }
        removed.insert(nitrogen);
        removed.insert(*nitrile_carbon);
        attachments.push(parent);
    }
    if !(2..MULTIPLIERS.len()).contains(&attachments.len()) {
        return Ok(None);
    }
    let parent_carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(index, atom)| atom.atomic_number == 6 && !removed.contains(index))
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    if !(3..ALKANE_ROOTS.len()).contains(&parent_carbons.len()) {
        return Ok(None);
    }
    let parent_set = parent_carbons.iter().copied().collect::<HashSet<_>>();
    let carbon_neighbors = |index: usize| {
        adjacency[index]
            .iter()
            .filter_map(|(neighbor, kind)| {
                (*kind == BondKind::Single && parent_set.contains(neighbor)).then_some(*neighbor)
            })
            .collect::<Vec<_>>()
    };
    let acid_carbons = parent_carbons
        .iter()
        .copied()
        .filter(|carbon| {
            let double_oxygen = adjacency[*carbon]
                .iter()
                .filter(|(neighbor, kind)| {
                    *kind == BondKind::Double && graph.atoms[*neighbor].atomic_number == 8
                })
                .count();
            let hydroxy_oxygen = adjacency[*carbon]
                .iter()
                .filter(|(neighbor, kind)| {
                    *kind == BondKind::Single
                        && graph.atoms[*neighbor].atomic_number == 8
                        && graph.atoms[*neighbor].implicit_hydrogens == 1
                })
                .count();
            double_oxygen == 1 && hydroxy_oxygen == 1 && carbon_neighbors(*carbon).len() == 1
        })
        .collect::<Vec<_>>();
    if acid_carbons.len() != 1 {
        return Ok(None);
    }
    let mut order = Vec::with_capacity(parent_carbons.len());
    let mut previous = None;
    let mut current = acid_carbons[0];
    loop {
        order.push(current);
        let next = carbon_neighbors(current)
            .into_iter()
            .filter(|neighbor| Some(*neighbor) != previous)
            .collect::<Vec<_>>();
        match next.as_slice() {
            [] => break,
            [only] => {
                previous = Some(current);
                current = *only;
            }
            _ => return Ok(None),
        }
    }
    if order.len() != parent_carbons.len() {
        return Ok(None);
    }
    let positions = order
        .iter()
        .enumerate()
        .map(|(offset, atom)| (*atom, offset + 1))
        .collect::<HashMap<_, _>>();
    let Some(mut locants) = attachments
        .iter()
        .map(|atom| positions.get(atom).copied())
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    locants.sort_unstable();
    if locants.iter().any(|locant| *locant == 1) {
        return Ok(None);
    }
    let candidate = polycyano_alkanoic_acid_graph(parent_carbons.len(), &locants)?;
    if !graph.is_isomorphic_to(&candidate).map_err(invalid)? {
        return Ok(None);
    }
    Ok(Some(polycyano_alkanoic_acid_name(
        parent_carbons.len(),
        &locants,
    )))
}

fn parse_generated_polycyano_alkanoic_acid_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-66.5.1.1.4: parse the multiplier and sorted possibly repeated locant
    // list, then let graph valence reject over-substituted parent positions.
    for parent_carbons in 3..ALKANE_ROOTS.len() {
        let parent = format!("{}anoic acid", ALKANE_ROOTS[parent_carbons]);
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        for count in 2..MULTIPLIERS.len() {
            let suffix = format!("-{}cyano", MULTIPLIERS[count]);
            let Some(locant_text) = prefix.strip_suffix(&suffix) else {
                continue;
            };
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid("P-66.5.1.1.4 malformed cyano locant"))?;
            if locants.len() != count
                || locants.windows(2).any(|pair| pair[0] > pair[1])
                || locants
                    .iter()
                    .any(|locant| !(2..=parent_carbons).contains(locant))
                || name != polycyano_alkanoic_acid_name(parent_carbons, &locants)
            {
                continue;
            }
            return polycyano_alkanoic_acid_graph(parent_carbons, &locants).map(Some);
        }
    }
    Ok(None)
}

fn cyanomethyl_alkanedinitrile_name(parent_carbons: usize, substituent_locant: usize) -> String {
    // P-66.5.1.1.4/P-44: two nitrile carbons terminate the selected parent
    // chain; the third arm is the compound prefix `cyanomethyl`.
    format!(
        "{substituent_locant}-(cyanomethyl){}anedinitrile",
        ALKANE_ROOTS[parent_carbons]
    )
}

fn cyanomethyl_alkanedinitrile_graph(
    parent_carbons: usize,
    substituent_locant: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.5.1.1.4: construct a C5-C20 alpha,omega-dinitrile chain and
    // attach one -CH2-C#N arm at the lowest symmetry-equivalent internal locant.
    if !(5..ALKANE_ROOTS.len()).contains(&parent_carbons)
        || !(3..=(parent_carbons + 1) / 2).contains(&substituent_locant)
    {
        return Err(invalid(
            "P-66.5.1.1.4 cyanomethyl dinitrile parent or locant",
        ));
    }
    let mut smiles = String::from("N#C");
    for position in 2..parent_carbons {
        smiles.push('C');
        if position == substituent_locant {
            smiles.push_str("(CC#N)");
        }
    }
    smiles.push_str("C#N");
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_cyanomethyl_alkanedinitrile_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.5.1.1.4/P-44: the cyanomethyl attachment must be internal to the
    // hydrocarbon remainder. At positions 2/(n-1) it merely extends an
    // unbranched alkane and P-66.5.1.1.2 instead requires tricarbonitrile.
    for parent_carbons in 5..ALKANE_ROOTS.len() {
        for substituent_locant in 3..=(parent_carbons + 1) / 2 {
            if graph
                .is_isomorphic_to(&cyanomethyl_alkanedinitrile_graph(
                    parent_carbons,
                    substituent_locant,
                )?)
                .map_err(invalid)?
            {
                return Ok(Some(cyanomethyl_alkanedinitrile_name(
                    parent_carbons,
                    substituent_locant,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_cyanomethyl_alkanedinitrile_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-66.5.1.1.4/P-44: accept only the canonical lower-locant member of
    // each symmetry-equivalent cyanomethyl dinitrile pair.
    for parent_carbons in 5..ALKANE_ROOTS.len() {
        for substituent_locant in 3..=(parent_carbons + 1) / 2 {
            if name == cyanomethyl_alkanedinitrile_name(parent_carbons, substituent_locant) {
                return cyanomethyl_alkanedinitrile_graph(parent_carbons, substituent_locant)
                    .map(Some);
            }
        }
    }
    Ok(None)
}

pub(super) fn linear_mononitrile_name(carbons: usize) -> String {
    match carbons {
        1 => "formonitrile".into(),
        2 => "acetonitrile".into(),
        count => format!("{}anenitrile", ALKANE_ROOTS[count]),
    }
}

fn unbranched_polycarbonitrile_name(parent_carbons: usize, locants: &[usize]) -> String {
    let cited_locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{}ane-{cited_locants}-{}carbonitrile",
        ALKANE_ROOTS[parent_carbons],
        MULTIPLIERS[locants.len()]
    )
}

fn unbranched_polycarbonitrile_graph(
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
            "P-66.5.1.1.2 invalid unbranched polycarbonitrile locants",
        ));
    }
    let mut smiles = String::new();
    for position in 1..=parent_carbons {
        smiles.push('C');
        for _ in 0..locants.iter().filter(|locant| **locant == position).count() {
            smiles.push_str("(C#N)");
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_unbranched_polycarbonitrile_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.atomic_number, 6 | 7)
        })
        || graph
            .bonds
            .iter()
            .any(|bond| !matches!(bond.kind, BondKind::Single | BondKind::Triple))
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
            .ok_or_else(|| invalid("P-66.5.1.1.2 missing bond endpoint"))?;
        let right = *indices
            .get(bond.atoms[1].as_str())
            .ok_or_else(|| invalid("P-66.5.1.1.2 missing bond endpoint"))?;
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }

    let mut removed = HashSet::new();
    let mut nitrile_attachments = Vec::new();
    for (nitrogen, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        let [(nitrile_carbon, BondKind::Triple)] = adjacency[nitrogen].as_slice() else {
            return Ok(None);
        };
        if graph.atoms[*nitrile_carbon].atomic_number != 6 || adjacency[*nitrile_carbon].len() != 2
        {
            return Ok(None);
        }
        let Some((parent, BondKind::Single)) = adjacency[*nitrile_carbon]
            .iter()
            .copied()
            .find(|(neighbor, _)| *neighbor != nitrogen)
        else {
            return Ok(None);
        };
        if graph.atoms[parent].atomic_number != 6 {
            return Ok(None);
        }
        removed.insert(nitrogen);
        removed.insert(*nitrile_carbon);
        nitrile_attachments.push(parent);
    }
    if !(3..MULTIPLIERS.len()).contains(&nitrile_attachments.len()) {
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
    let mut forward = nitrile_attachments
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
    Ok(Some(unbranched_polycarbonitrile_name(
        parent_atoms.len(),
        &locants,
    )))
}

fn parse_generated_unbranched_polycarbonitrile_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        let Some(rest) = name.strip_prefix(&format!("{}ane-", ALKANE_ROOTS[parent_carbons])) else {
            continue;
        };
        for count in 3..MULTIPLIERS.len() {
            let suffix = format!("-{}carbonitrile", MULTIPLIERS[count]);
            let Some(locant_text) = rest.strip_suffix(&suffix) else {
                continue;
            };
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid("P-66.5.1.1.2 malformed carbonitrile locant"))?;
            if locants.len() != count
                || name != unbranched_polycarbonitrile_name(parent_carbons, &locants)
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
            return unbranched_polycarbonitrile_graph(parent_carbons, &locants).map(Some);
        }
    }
    Ok(None)
}

fn parse_linear_mononitrile_name(name: &str) -> Option<usize> {
    match name {
        "formonitrile" => Some(1),
        "acetonitrile" => Some(2),
        _ => {
            let root = name.strip_suffix("anenitrile")?;
            ALKANE_ROOTS
                .iter()
                .position(|candidate| *candidate == root)
                .filter(|count| *count >= 3)
        }
    }
}

fn linear_dinitrile_name(carbons: usize) -> String {
    match carbons {
        2 => "oxalonitrile".into(),
        count => format!("{}anedinitrile", ALKANE_ROOTS[count]),
    }
}

fn parse_linear_dinitrile_name(name: &str) -> Option<usize> {
    if name == "oxalonitrile" {
        return Some(2);
    }
    let root = name.strip_suffix("anedinitrile")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 3)
}

fn linear_mononitrile_graph(carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{}#N", "C".repeat(carbons))).map_err(invalid)
}

fn linear_dinitrile_graph(carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("N#C{}C#N", "C".repeat(carbons - 2))).map_err(invalid)
}

fn generated_nitrile_result(name: &str, dinitrile: bool) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if dinitrile {
                "en.iupac2013.p66.5.1.1.1.linear-dinitrile.generated"
            } else {
                "en.iupac2013.p66.5.1.1.1.linear-mononitrile.generated"
            }
            .into(),
            source_section: if matches!(name, "formonitrile" | "acetonitrile" | "oxalonitrile") {
                "P-66.5.1.1.1/P-66.5.1.2.1"
            } else {
                "P-66.5.1.1.1"
            }
            .into(),
            summary: if dinitrile {
                "included both terminal nitrile carbons in the unbranched parent and selected dinitrile, retaining oxalonitrile for the C2 member"
            } else {
                "included the terminal nitrile carbon in the unbranched parent and selected the nitrile suffix, retaining formonitrile or acetonitrile where prescribed"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn external_carbonitrile_name_from_aldehyde(name: &str) -> Option<String> {
    if let Some(stem) = name.strip_suffix("benzaldehyde") {
        return Some(format!("{stem}benzonitrile"));
    }
    name.strip_suffix("carbaldehyde")
        .map(|stem| format!("{stem}carbonitrile"))
}

fn aldehyde_name_from_external_carbonitrile(name: &str) -> Option<String> {
    if let Some(stem) = name.strip_suffix("benzonitrile") {
        return Some(format!("{stem}benzaldehyde"));
    }
    name.strip_suffix("carbonitrile")
        .map(|stem| format!("{stem}carbaldehyde"))
}

fn nitrile_to_aldehyde_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let sites = (0..indexed.atoms.len())
        .filter_map(|nitrogen| {
            let atom = &indexed.atoms[nitrogen];
            if atom.atomic_number != 7
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
                || indexed.adjacency[nitrogen].len() != 1
            {
                return None;
            }
            let carbon = indexed.adjacency[nitrogen][0];
            (indexed.atoms[carbon].atomic_number == 6
                && indexed.atoms[carbon].formal_charge == 0
                && indexed.atoms[carbon].radical == RadicalState::None
                && indexed.atoms[carbon].implicit_hydrogens == 0
                && indexed.bond_kind(nitrogen, carbon) == Some(BondKind::Triple))
                .then_some((nitrogen, carbon))
        })
        .collect::<Vec<_>>();
    let [(nitrogen, carbon)] = sites.as_slice() else {
        return Ok(None);
    };
    let mut aldehyde = graph.clone();
    aldehyde.atoms[*nitrogen].atomic_number = 8;
    aldehyde.atoms[*carbon].implicit_hydrogens = 1;
    let nitrogen_id = aldehyde.atoms[*nitrogen].id.clone();
    let carbon_id = aldehyde.atoms[*carbon].id.clone();
    let bond = aldehyde
        .bonds
        .iter_mut()
        .find(|bond| {
            bond.atoms.iter().any(|atom| atom == &nitrogen_id)
                && bond.atoms.iter().any(|atom| atom == &carbon_id)
        })
        .ok_or_else(|| invalid("P-66.5.1.1.3 nitrile bond is missing"))?;
    bond.kind = BondKind::Double;
    aldehyde.validate().map_err(invalid)?;
    Ok(Some(aldehyde))
}

fn aldehyde_to_nitrile_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let sites = (0..indexed.atoms.len())
        .filter_map(|oxygen| {
            let atom = &indexed.atoms[oxygen];
            if atom.atomic_number != 8
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
                || atom.implicit_hydrogens != 0
                || indexed.adjacency[oxygen].len() != 1
            {
                return None;
            }
            let carbon = indexed.adjacency[oxygen][0];
            (indexed.atoms[carbon].atomic_number == 6
                && indexed.atoms[carbon].formal_charge == 0
                && indexed.atoms[carbon].radical == RadicalState::None
                && indexed.atoms[carbon].implicit_hydrogens == 1
                && indexed.bond_kind(oxygen, carbon) == Some(BondKind::Double))
                .then_some((oxygen, carbon))
        })
        .collect::<Vec<_>>();
    let [(oxygen, carbon)] = sites.as_slice() else {
        return Ok(None);
    };
    let mut nitrile = graph.clone();
    nitrile.atoms[*oxygen].atomic_number = 7;
    nitrile.atoms[*carbon].implicit_hydrogens = 0;
    let oxygen_id = nitrile.atoms[*oxygen].id.clone();
    let carbon_id = nitrile.atoms[*carbon].id.clone();
    let bond = nitrile
        .bonds
        .iter_mut()
        .find(|bond| {
            bond.atoms.iter().any(|atom| atom == &oxygen_id)
                && bond.atoms.iter().any(|atom| atom == &carbon_id)
        })
        .ok_or_else(|| invalid("P-66.6.1.1.3 aldehyde bond is missing"))?;
    bond.kind = BondKind::Triple;
    nitrile.validate().map_err(invalid)?;
    Ok(Some(nitrile))
}

fn generated_external_carbonitrile_via_aldehyde_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let Some(aldehyde) = nitrile_to_aldehyde_graph(graph)? else {
        return Ok(None);
    };
    let Ok(named) = super::p66_aldehydes::name_p66_6_preferred(&aldehyde) else {
        return Ok(None);
    };
    Ok(external_carbonitrile_name_from_aldehyde(&named.name))
}

fn parse_generated_external_carbonitrile_via_aldehyde_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(aldehyde_name) = aldehyde_name_from_external_carbonitrile(name) else {
        return Ok(None);
    };
    let Ok(parsed) = super::p66_aldehydes::parse_p66_6(&aldehyde_name, NameKind::Preferred) else {
        return Ok(None);
    };
    let Some(graph) = aldehyde_to_nitrile_graph(&parsed.graph)? else {
        return Ok(None);
    };
    let Some(canonical) = generated_external_carbonitrile_via_aldehyde_name(&graph)? else {
        return Ok(None);
    };
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "noncanonical P-66.5.1.1.3 external carbonitrile name; use {canonical}"
            ),
        });
    }
    Ok(Some(graph))
}

fn cycloalkane_carbonitrile_name(ring_size: usize) -> String {
    format!("cyclo{}anecarbonitrile", ALKANE_ROOTS[ring_size])
}

fn cycloalkane_carbonitrile_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!(
        "C1{}1C#N",
        "C".repeat(ring_size.saturating_sub(1))
    ))
    .map_err(invalid)
}

fn generated_cycloalkane_carbonitrile_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&cycloalkane_carbonitrile_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(Some(cycloalkane_carbonitrile_name(ring_size)));
        }
    }
    Ok(None)
}

fn parse_generated_cycloalkane_carbonitrile_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        if name == cycloalkane_carbonitrile_name(ring_size) {
            return cycloalkane_carbonitrile_graph(ring_size).map(Some);
        }
    }
    Ok(None)
}

fn linear_acyl_cyanide_name(acyl_carbons: usize) -> String {
    let acyl = match acyl_carbons {
        1 => "formyl".into(),
        2 => "acetyl".into(),
        _ => format!("{}anoyl", ALKANE_ROOTS[acyl_carbons]),
    };
    format!("{acyl} cyanide")
}

fn linear_acyl_cyanide_graph(acyl_carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{}(=O)C#N", "C".repeat(acyl_carbons))).map_err(invalid)
}

fn generated_linear_acyl_cyanide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for acyl_carbons in 1..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_acyl_cyanide_graph(acyl_carbons)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_acyl_cyanide_name(acyl_carbons)));
        }
    }
    Ok(None)
}

fn parse_generated_linear_acyl_cyanide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for acyl_carbons in 1..ALKANE_ROOTS.len() {
        if name == linear_acyl_cyanide_name(acyl_carbons) {
            return linear_acyl_cyanide_graph(acyl_carbons).map(Some);
        }
    }
    Ok(None)
}

fn cycloalkane_acyl_cyanide_name(ring_size: usize) -> String {
    format!("cyclo{}anecarbonyl cyanide", ALKANE_ROOTS[ring_size])
}

fn cycloalkane_acyl_cyanide_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!(
        "C1{}1C(=O)C#N",
        "C".repeat(ring_size.saturating_sub(1))
    ))
    .map_err(invalid)
}

fn generated_cycloalkane_acyl_cyanide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&cycloalkane_acyl_cyanide_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(Some(cycloalkane_acyl_cyanide_name(ring_size)));
        }
    }
    Ok(None)
}

fn parse_generated_cycloalkane_acyl_cyanide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for ring_size in 3..ALKANE_ROOTS.len() {
        if name == cycloalkane_acyl_cyanide_name(ring_size) {
            return cycloalkane_acyl_cyanide_graph(ring_size).map(Some);
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
struct ChalcogenAcylCyanideClass {
    atomic_number: u8,
    oxo_count: usize,
    suffix: &'static str,
}

const CHALCOGEN_ACYL_CYANIDE_CLASSES: [ChalcogenAcylCyanideClass; 6] = [
    ChalcogenAcylCyanideClass {
        atomic_number: 16,
        oxo_count: 1,
        suffix: "sulfinyl",
    },
    ChalcogenAcylCyanideClass {
        atomic_number: 16,
        oxo_count: 2,
        suffix: "sulfonyl",
    },
    ChalcogenAcylCyanideClass {
        atomic_number: 34,
        oxo_count: 1,
        suffix: "seleninyl",
    },
    ChalcogenAcylCyanideClass {
        atomic_number: 34,
        oxo_count: 2,
        suffix: "selenonyl",
    },
    ChalcogenAcylCyanideClass {
        atomic_number: 52,
        oxo_count: 1,
        suffix: "tellurinyl",
    },
    ChalcogenAcylCyanideClass {
        atomic_number: 52,
        oxo_count: 2,
        suffix: "telluronyl",
    },
];

fn chalcogen_acyl_cyanide_name(carbons: Option<usize>, class: ChalcogenAcylCyanideClass) -> String {
    let parent = match carbons {
        Some(count) => format!("{}ane", ALKANE_ROOTS[count]),
        None => "benzene".into(),
    };
    format!("{parent}{} cyanide", class.suffix)
}

fn chalcogen_acyl_cyanide_graph(
    carbons: Option<usize>,
    class: ChalcogenAcylCyanideClass,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let element = match class.atomic_number {
        16 => "S",
        34 => "Se",
        52 => "Te",
        _ => return Err(invalid("P-66.5.1.3.2 requires S, Se, or Te")),
    };
    let parent = match carbons {
        Some(count) => "C".repeat(count),
        None => "c1ccccc1".into(),
    };
    let oxo = match class.oxo_count {
        1 => "(=O)",
        2 => "(=O)(=O)",
        _ => return Err(invalid("P-66.5.1.3.2 requires one or two oxo groups")),
    };
    crate::smiles::parse_smiles(&format!("{parent}[{element}]{oxo}C#N")).map_err(invalid)
}

fn generated_chalcogen_acyl_cyanide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for class in CHALCOGEN_ACYL_CYANIDE_CLASSES {
        if graph
            .is_isomorphic_to(&chalcogen_acyl_cyanide_graph(None, class)?)
            .map_err(invalid)?
        {
            return Ok(Some(chalcogen_acyl_cyanide_name(None, class)));
        }
        for carbons in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&chalcogen_acyl_cyanide_graph(Some(carbons), class)?)
                .map_err(invalid)?
            {
                return Ok(Some(chalcogen_acyl_cyanide_name(Some(carbons), class)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_chalcogen_acyl_cyanide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for class in CHALCOGEN_ACYL_CYANIDE_CLASSES {
        if name == chalcogen_acyl_cyanide_name(None, class) {
            return chalcogen_acyl_cyanide_graph(None, class).map(Some);
        }
        for carbons in 1..ALKANE_ROOTS.len() {
            if name == chalcogen_acyl_cyanide_name(Some(carbons), class) {
                return chalcogen_acyl_cyanide_graph(Some(carbons), class).map(Some);
            }
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
enum SubordinateNitrileGroup {
    Oxo,
    Hydroxy,
    Amino,
    Imino,
}

impl SubordinateNitrileGroup {
    const ALL: [Self; 4] = [Self::Oxo, Self::Hydroxy, Self::Amino, Self::Imino];

    fn prefix(self) -> &'static str {
        match self {
            Self::Oxo => "oxo",
            Self::Hydroxy => "hydroxy",
            Self::Amino => "amino",
            Self::Imino => "imino",
        }
    }

    fn smiles_branch(self) -> &'static str {
        match self {
            Self::Oxo => "(=O)",
            Self::Hydroxy => "(O)",
            Self::Amino => "(N)",
            Self::Imino => "(=N)",
        }
    }

    fn valid_locant(self, locant: usize, carbons: usize) -> bool {
        match self {
            // P-66.5.1.3.1 takes the locant-2 alpha-oxo case into the acyl
            // cyanide family; a terminal carbonyl would be an aldehyde, not
            // the ketone class subordinated by P-66.5.2.
            Self::Oxo => locant > 2 && locant < carbons,
            // An internal =NH or terminal -CH=NH is an imine cited by imino.
            Self::Imino => locant > 1,
            Self::Hydroxy | Self::Amino => locant > 1,
        }
    }
}

fn substituted_linear_nitrile_name(
    carbons: usize,
    locant: usize,
    group: SubordinateNitrileGroup,
) -> String {
    format!(
        "{locant}-{}{}anenitrile",
        group.prefix(),
        ALKANE_ROOTS[carbons]
    )
}

fn substituted_linear_nitrile_graph(
    carbons: usize,
    locant: usize,
    group: SubordinateNitrileGroup,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut smiles = String::from("N#C");
    for current in 2..=carbons {
        smiles.push('C');
        if current == locant {
            smiles.push_str(group.smiles_branch());
        }
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_substituted_linear_nitrile_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let atom_index: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let carbons: Vec<usize> = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect();
    if !(2..ALKANE_ROOTS.len()).contains(&carbons.len()) {
        return Ok(None);
    }
    // One nitrile nitrogen and one subordinate O/N atom are the only
    // noncarbon atoms admitted by this mono-substituted family.
    if graph.atoms.len() != carbons.len() + 2 {
        return Ok(None);
    }

    let mut nitrile_carbon = None;
    let mut nitrile_nitrogen = None;
    for bond in &graph.bonds {
        if bond.kind != BondKind::Triple {
            continue;
        }
        let Some(&left) = atom_index.get(bond.atoms[0].as_str()) else {
            return Ok(None);
        };
        let Some(&right) = atom_index.get(bond.atoms[1].as_str()) else {
            return Ok(None);
        };
        match (
            graph.atoms[left].atomic_number,
            graph.atoms[right].atomic_number,
        ) {
            (6, 7) if nitrile_carbon.is_none() => {
                nitrile_carbon = Some(left);
                nitrile_nitrogen = Some(right);
            }
            (7, 6) if nitrile_carbon.is_none() => {
                nitrile_carbon = Some(right);
                nitrile_nitrogen = Some(left);
            }
            _ => return Ok(None),
        }
    }
    let (Some(nitrile_carbon), Some(nitrile_nitrogen)) = (nitrile_carbon, nitrile_nitrogen) else {
        return Ok(None);
    };

    let carbon_set: HashSet<usize> = carbons.iter().copied().collect();
    let mut carbon_adjacency = vec![Vec::new(); graph.atoms.len()];
    let mut subordinate = None;
    for bond in &graph.bonds {
        let left = atom_index[bond.atoms[0].as_str()];
        let right = atom_index[bond.atoms[1].as_str()];
        if (left == nitrile_carbon && right == nitrile_nitrogen)
            || (right == nitrile_carbon && left == nitrile_nitrogen)
        {
            continue;
        }
        if carbon_set.contains(&left) && carbon_set.contains(&right) {
            if bond.kind != BondKind::Single {
                return Ok(None);
            }
            carbon_adjacency[left].push(right);
            carbon_adjacency[right].push(left);
            continue;
        }

        let (carbon, hetero) = if carbon_set.contains(&left) {
            (left, right)
        } else if carbon_set.contains(&right) {
            (right, left)
        } else {
            return Ok(None);
        };
        if subordinate.is_some() || hetero == nitrile_nitrogen {
            return Ok(None);
        }
        let group = match (graph.atoms[hetero].atomic_number, bond.kind) {
            (8, BondKind::Double) => SubordinateNitrileGroup::Oxo,
            (8, BondKind::Single) => SubordinateNitrileGroup::Hydroxy,
            (7, BondKind::Single) => SubordinateNitrileGroup::Amino,
            (7, BondKind::Double) => SubordinateNitrileGroup::Imino,
            _ => return Ok(None),
        };
        subordinate = Some((carbon, group));
    }
    let Some((subordinate_carbon, group)) = subordinate else {
        return Ok(None);
    };

    // P-66.5.2/P-65.1.2.3: the nitrile carbon is locant 1. Requiring one
    // path containing every carbon prevents a branched graph from silently
    // receiving the displayed unbranched parent name.
    let mut path = Vec::with_capacity(carbons.len());
    let mut previous = None;
    let mut current = nitrile_carbon;
    loop {
        path.push(current);
        let next: Vec<usize> = carbon_adjacency[current]
            .iter()
            .copied()
            .filter(|candidate| Some(*candidate) != previous)
            .collect();
        if next.is_empty() {
            break;
        }
        if next.len() != 1 {
            return Ok(None);
        }
        previous = Some(current);
        current = next[0];
        if path.contains(&current) {
            return Ok(None);
        }
    }
    if path.len() != carbons.len() {
        return Ok(None);
    }
    let Some(position) = path.iter().position(|atom| *atom == subordinate_carbon) else {
        return Ok(None);
    };
    let locant = position + 1;
    if !group.valid_locant(locant, carbons.len()) {
        return Ok(None);
    }
    Ok(Some(substituted_linear_nitrile_name(
        carbons.len(),
        locant,
        group,
    )))
}

fn parse_generated_substituted_linear_nitrile_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for group in SubordinateNitrileGroup::ALL {
        for carbons in 2..ALKANE_ROOTS.len() {
            for locant in 2..=carbons {
                if group.valid_locant(locant, carbons)
                    && name == substituted_linear_nitrile_name(carbons, locant, group)
                {
                    return substituted_linear_nitrile_graph(carbons, locant, group).map(Some);
                }
            }
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
enum BenzonitrilePrefix {
    Fluoro,
    Chloro,
    Bromo,
    Iodo,
    Nitro,
    Methoxy,
    Hydroxy,
    Amino,
}

impl BenzonitrilePrefix {
    const ALL: [Self; 8] = [
        Self::Fluoro,
        Self::Chloro,
        Self::Bromo,
        Self::Iodo,
        Self::Nitro,
        Self::Methoxy,
        Self::Hydroxy,
        Self::Amino,
    ];

    fn name(self) -> &'static str {
        match self {
            Self::Fluoro => "fluoro",
            Self::Chloro => "chloro",
            Self::Bromo => "bromo",
            Self::Iodo => "iodo",
            Self::Nitro => "nitro",
            Self::Methoxy => "methoxy",
            Self::Hydroxy => "hydroxy",
            Self::Amino => "amino",
        }
    }

    fn smiles(self) -> &'static str {
        match self {
            Self::Fluoro => "F",
            Self::Chloro => "Cl",
            Self::Bromo => "Br",
            Self::Iodo => "I",
            Self::Nitro => "[N+](=O)[O-]",
            Self::Methoxy => "OC",
            Self::Hydroxy => "O",
            Self::Amino => "N",
        }
    }
}

fn monosubstituted_benzonitrile_name(locant: usize, prefix: BenzonitrilePrefix) -> String {
    format!("{locant}-{}benzonitrile", prefix.name())
}

fn monosubstituted_benzonitrile_graph(
    locant: usize,
    prefix: BenzonitrilePrefix,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut smiles = String::from("N#Cc1");
    for current in 2..=6 {
        smiles.push('c');
        if current == locant {
            smiles.push('(');
            smiles.push_str(prefix.smiles());
            smiles.push(')');
        }
    }
    smiles.push('1');
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_monosubstituted_benzonitrile_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.5.2/P-65.1.2.4: positions 5 and 6 are symmetry-equivalent to 3
    // and 2, respectively, after the benzonitrile carbon has been fixed as 1.
    for prefix in BenzonitrilePrefix::ALL {
        for locant in 2..=4 {
            if graph
                .is_isomorphic_to(&monosubstituted_benzonitrile_graph(locant, prefix)?)
                .map_err(invalid)?
            {
                return Ok(Some(monosubstituted_benzonitrile_name(locant, prefix)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_monosubstituted_benzonitrile_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for prefix in BenzonitrilePrefix::ALL {
        for locant in 2..=4 {
            if name == monosubstituted_benzonitrile_name(locant, prefix) {
                return monosubstituted_benzonitrile_graph(locant, prefix).map(Some);
            }
        }
    }
    Ok(None)
}

fn polycarbonic_dicyanide_replacement_prefix(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        7 => Some("imido"),
        16 => Some("thio"),
        34 => Some("seleno"),
        52 => Some("telluro"),
        _ => None,
    }
}

fn polycarbonic_dicyanide_name(
    units: usize,
    bridge_atomic_number: u8,
) -> Result<String, NamingFailure> {
    let parent = format!("{}carbonic dicyanide", MULTIPLIERS[units]);
    if bridge_atomic_number == 8 {
        return Ok(parent);
    }
    let locants = (1..units)
        .map(|index| (2 * index).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let replacement = polycarbonic_dicyanide_replacement_prefix(bridge_atomic_number)
        .ok_or_else(|| invalid("P-66.5.3 unsupported polycarbonic bridge replacement"))?;
    let prefix = if units == 2 {
        replacement.to_string()
    } else {
        format!("{}{replacement}", MULTIPLIERS[units - 1])
    };
    Ok(format!("{locants}-{prefix}{parent}"))
}

fn polycarbonic_dicyanide_bridge_symbol(atomic_number: u8) -> Result<&'static str, NamingFailure> {
    match atomic_number {
        7 => Ok("N"),
        8 => Ok("O"),
        16 => Ok("S"),
        34 => Ok("[Se]"),
        52 => Ok("[Te]"),
        _ => Err(invalid("P-66.5.3 unsupported bridge element")),
    }
}

fn polycarbonic_dicyanide_graph(
    units: usize,
    bridge_atomic_number: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let bridge = polycarbonic_dicyanide_bridge_symbol(bridge_atomic_number)?;
    let mut smiles = String::from("N#CC(=O)");
    for _ in 1..units {
        smiles.push_str(bridge);
        smiles.push_str("C(=O)");
    }
    smiles.push_str("C#N");
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_polycarbonic_dicyanide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for units in 2..ALKANE_ROOTS.len() {
        for bridge_atomic_number in [8, 7, 16, 34, 52] {
            if graph
                .is_isomorphic_to(&polycarbonic_dicyanide_graph(units, bridge_atomic_number)?)
                .map_err(invalid)?
            {
                return polycarbonic_dicyanide_name(units, bridge_atomic_number).map(Some);
            }
        }
    }
    Ok(None)
}

// P-66.5.3.1/P-65.2.3, PDF p. 683: the dicyanide retains the name of
// the corresponding di- or polycarbonic acid. Restore both terminal acid
// hydroxyls, let the P-65 kernel select direction and mixed replacement
// locants, then change only the functional-class ending.
fn polycarbonic_dicyanide_via_acid_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let Some(acid) = dicyanide_to_polycarbonic_acid(graph)? else {
        return Ok(None);
    };
    let Ok(named) = super::p65_polycarbonic::name_p65_2_3_polycarbonic_acid(&acid) else {
        return Ok(None);
    };
    let Some(stem) = named.name.strip_suffix(" acid") else {
        return Ok(None);
    };
    Ok(Some(format!("{stem} dicyanide")))
}

fn dicyanide_to_polycarbonic_acid(
    graph: &ChemicalGraphV1,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let ends = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(nitrogen, atom)| {
            if atom.atomic_number != 7 || indexed.adjacency[nitrogen].len() != 1 {
                return None;
            }
            let carbon = indexed.adjacency[nitrogen][0];
            (indexed.atoms[carbon].atomic_number == 6
                && indexed.bond_kind(nitrogen, carbon) == Some(BondKind::Triple)
                && indexed.adjacency[carbon].len() == 2)
                .then(|| (indexed.atoms[carbon].id.clone(), atom.id.clone()))
        })
        .collect::<Vec<_>>();
    if ends.len() != 2 {
        return Ok(None);
    }
    let mut acid = graph.clone();
    for (cyanide_carbon, nitrogen) in &ends {
        let oxygen = acid
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *cyanide_carbon)
            .ok_or_else(|| invalid("P-66.5.3 cyanide carbon disappeared"))?;
        oxygen.atomic_number = 8;
        oxygen.formal_charge = 0;
        oxygen.radical = RadicalState::None;
        oxygen.implicit_hydrogens = 1;
        acid.bonds
            .retain(|bond| !bond.atoms.iter().any(|atom| atom == nitrogen));
        acid.atoms.retain(|atom| atom.id != *nitrogen);
        acid.components[0].atoms.retain(|atom| atom != nitrogen);
    }
    acid.validate().map_err(invalid)?;
    Ok(Some(acid))
}

fn polycarbonic_acid_to_dicyanide(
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
            "P-65.2.3 acid does not expose two terminal hydroxy sites for dicyanide formation",
        ));
    }
    for (serial, carbon_id) in hydroxyls.iter().enumerate() {
        let carbon = acid
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *carbon_id)
            .ok_or_else(|| invalid("P-66.5.3 acid hydroxy atom disappeared"))?;
        carbon.atomic_number = 6;
        carbon.formal_charge = 0;
        carbon.radical = RadicalState::None;
        carbon.implicit_hydrogens = 0;
        let nitrogen_id = format!("p6653-terminal-n-{}", serial + 1);
        acid.atoms.push(AtomV1 {
            id: nitrogen_id.clone(),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        acid.bonds.push(BondV1 {
            id: format!("p6653-terminal-bond-{}", serial + 1),
            atoms: [carbon_id.clone(), nitrogen_id.clone()],
            kind: BondKind::Triple,
            dative_direction: None,
        });
        acid.components[0].atoms.push(nitrogen_id);
    }
    acid.validate().map_err(invalid)?;
    Ok(acid)
}

fn parse_polycarbonic_dicyanide_via_acid(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(stem) = name.strip_suffix(" dicyanide") else {
        return Ok(None);
    };
    let acid_name = format!("{stem} acid");
    let Ok(parsed) = super::p65_polycarbonic::parse_p65_2_3_polycarbonic_acid(&acid_name) else {
        return Ok(None);
    };
    polycarbonic_acid_to_dicyanide(parsed.graph).map(Some)
}

fn parse_generated_polycarbonic_dicyanide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for units in 2..ALKANE_ROOTS.len() {
        for bridge_atomic_number in [8, 7, 16, 34, 52] {
            if name == polycarbonic_dicyanide_name(units, bridge_atomic_number)? {
                return polycarbonic_dicyanide_graph(units, bridge_atomic_number).map(Some);
            }
        }
    }
    Ok(None)
}

const NITRILE_CHALCOGENIDES: [(u8, &str); 4] = [
    (8, "oxide"),
    (16, "sulfide"),
    (34, "selenide"),
    (52, "telluride"),
];

const P6654_MONOVALENT_CATIONS: [(&str, &str); 5] = [
    ("lithium", "[Li+]"),
    ("sodium", "[Na+]"),
    ("potassium", "[K+]"),
    ("rubidium", "[Rb+]"),
    ("caesium", "[Cs+]"),
];

fn nitrile_oxide_benzoate_salt_name(cation: &str, locant: usize) -> String {
    format!("{cation} {locant}-[(oxo-λ5-azanylidene)methyl]benzoate")
}

fn nitrile_oxide_benzoate_salt_graph(
    cation_smiles: &str,
    locant: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.5.4.2, PDF p. 684: the prefix carbon is attached directly to
    // the benzoate ring.  Fix the carboxylate-bearing carbon as locant 1;
    // benzene symmetry reduces the remaining single-substituent positions
    // to ortho (2), meta (3), and para (4).
    let anion = match locant {
        2 => "[O-]C(=O)c1c(C#[N+][O-])cccc1",
        3 => "[O-]C(=O)c1cc(C#[N+][O-])ccc1",
        4 => "[O-]C(=O)c1ccc(C#[N+][O-])cc1",
        _ => return Err(invalid("P-66.5.4.2 benzoate locant must be 2, 3, or 4")),
    };
    crate::smiles::parse_smiles(&format!("{anion}.{cation_smiles}")).map_err(invalid)
}

fn generated_nitrile_oxide_benzoate_salt_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for (cation, cation_smiles) in P6654_MONOVALENT_CATIONS {
        for locant in 2..=4 {
            let candidate = nitrile_oxide_benzoate_salt_graph(cation_smiles, locant)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                return Ok(Some(nitrile_oxide_benzoate_salt_name(cation, locant)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_nitrile_oxide_benzoate_salt_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for (cation, cation_smiles) in P6654_MONOVALENT_CATIONS {
        let Some(rest) = name.strip_prefix(&format!("{cation} ")) else {
            continue;
        };
        for locant in 2..=4 {
            let expected = nitrile_oxide_benzoate_salt_name(cation, locant);
            if name == expected
                && rest == format!("{locant}-[(oxo-λ5-azanylidene)methyl]benzoate")
            {
                return nitrile_oxide_benzoate_salt_graph(cation_smiles, locant).map(Some);
            }
        }
    }
    Ok(None)
}

fn neutral_nitrile_nitrogens(indexed: &IndexedGraph) -> Vec<usize> {
    // P-66.5.1/P-66.5.4.1: a neutral nitrile nitrogen is terminal and
    // triply bonded to carbon.  Keeping this predicate structural prevents
    // a different charged N-X group from entering the nitrile-oxide route.
    indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.atomic_number == 7
                && atom.formal_charge == 0
                && atom.radical == RadicalState::None
                && atom.implicit_hydrogens == 0
                && indexed.adjacency[index].len() == 1
                && indexed.atoms[indexed.adjacency[index][0]].atomic_number == 6
                && indexed.bond_kind(index, indexed.adjacency[index][0]) == Some(BondKind::Triple))
            .then_some(index)
        })
        .collect()
}

fn split_complete_nitrile_chalcogenide(
    graph: &ChemicalGraphV1,
) -> Result<Option<(ChemicalGraphV1, &'static str)>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut matches = Vec::new();
    for (nitrogen, atom) in indexed.atoms.iter().enumerate() {
        // P-66.5.4.1/P-74.2.2.2.1.2: the executable representation is the
        // zwitterionic R-C#[N+]-[X-] graph, even though method (1) realizes
        // the preferred functional-class name rather than a zwitterion name.
        if atom.atomic_number != 7
            || atom.formal_charge != 1
            || atom.radical != RadicalState::None
            || atom.implicit_hydrogens != 0
            || indexed.adjacency[nitrogen].len() != 2
        {
            continue;
        }
        let carbon = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .find(|neighbor| {
                indexed.atoms[*neighbor].atomic_number == 6
                    && indexed.bond_kind(nitrogen, *neighbor) == Some(BondKind::Triple)
            });
        let chalcogen = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .find(|neighbor| {
                let candidate = &indexed.atoms[*neighbor];
                NITRILE_CHALCOGENIDES
                    .iter()
                    .any(|(atomic_number, _)| *atomic_number == candidate.atomic_number)
                    && candidate.formal_charge == -1
                    && candidate.radical == RadicalState::None
                    && candidate.implicit_hydrogens == 0
                    && indexed.adjacency[*neighbor].len() == 1
                    && indexed.bond_kind(nitrogen, *neighbor) == Some(BondKind::Single)
            });
        if carbon.is_some() {
            if let Some(chalcogen) = chalcogen {
                matches.push((nitrogen, chalcogen));
            }
        }
    }
    if matches.len() != 1 {
        return Ok(None);
    }
    let (nitrogen, chalcogen) = matches[0];
    let chalcogen_atomic_number = indexed.atoms[chalcogen].atomic_number;
    let class_word = NITRILE_CHALCOGENIDES
        .iter()
        .find_map(|(atomic_number, class_word)| {
            (*atomic_number == chalcogen_atomic_number).then_some(*class_word)
        })
        .ok_or_else(|| invalid("P-66.5.4 unsupported nitrile chalcogen analogue"))?;
    let nitrogen_id = indexed.atoms[nitrogen].id.clone();
    let chalcogen_id = indexed.atoms[chalcogen].id.clone();
    let mut nitrile = graph.clone();
    nitrile.atoms.retain(|atom| atom.id != chalcogen_id);
    nitrile
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|id| id == &chalcogen_id));
    for component in &mut nitrile.components {
        component.atoms.retain(|id| id != &chalcogen_id);
    }
    let nitrogen = nitrile
        .atoms
        .iter_mut()
        .find(|atom| atom.id == nitrogen_id)
        .ok_or_else(|| invalid("P-66.5.4 nitrile nitrogen disappeared during normalization"))?;
    nitrogen.formal_charge = 0;
    nitrile.validate().map_err(invalid)?;

    // P-66.5.4.1 supplies an unlocanted class word for one R-C#N-X group.
    // A base with several nitrile nitrogens needs additional locant and
    // multiplicative grammar not stated by this paragraph, so it remains an
    // explicit unsupported boundary instead of receiving an ambiguous name.
    let base = IndexedGraph::from_chemical_graph(&nitrile).map_err(invalid)?;
    if neutral_nitrile_nitrogens(&base).len() != 1 {
        return Ok(None);
    }
    Ok(Some((nitrile, class_word)))
}

fn generated_complete_nitrile_chalcogenide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let Some((nitrile, class_word)) = split_complete_nitrile_chalcogenide(graph)? else {
        return Ok(None);
    };
    // P-66.5.4.1: append the class word after, rather than inside, the
    // complete preferred nitrile name produced by the ordinary P-66.5 path.
    let base = name_with_kind(&nitrile, NameKind::Preferred)?;
    Ok(Some(format!("{} {class_word}", base.name)))
}

fn unused_graph_id(graph: &ChemicalGraphV1, prefix: &str, atom: bool) -> String {
    for serial in 1usize.. {
        let candidate = format!("{prefix}-{serial}");
        let occupied = if atom {
            graph.atoms.iter().any(|item| item.id == candidate)
        } else {
            graph.bonds.iter().any(|item| item.id == candidate)
        };
        if !occupied {
            return candidate;
        }
    }
    unreachable!("the finite graph cannot exhaust usize identifiers")
}

fn attach_nitrile_chalcogenide(
    mut graph: ChemicalGraphV1,
    atomic_number: u8,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if !NITRILE_CHALCOGENIDES
        .iter()
        .any(|(candidate, _)| *candidate == atomic_number)
    {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let nitrogens = neutral_nitrile_nitrogens(&indexed);
    if nitrogens.len() != 1 {
        return Ok(None);
    }
    let nitrogen_id = indexed.atoms[nitrogens[0]].id.clone();
    let chalcogen_id = unused_graph_id(&graph, "p6654-chalcogen", true);
    let bond_id = unused_graph_id(&graph, "p6654-n-x", false);
    let component = graph
        .components
        .iter_mut()
        .find(|component| component.atoms.iter().any(|id| id == &nitrogen_id))
        .ok_or_else(|| invalid("P-66.5.4 nitrile nitrogen has no graph component"))?;
    component.atoms.push(chalcogen_id.clone());
    let nitrogen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == nitrogen_id)
        .ok_or_else(|| invalid("P-66.5.4 nitrile nitrogen is missing"))?;
    // P-66.5.4.1/P-74.2.2.2.1.2: parsing the class word restores the
    // charge-separated N-X connectivity represented by GraphV1.
    nitrogen.formal_charge = 1;
    graph.atoms.push(AtomV1 {
        id: chalcogen_id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: -1,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.bonds.push(BondV1 {
        id: bond_id,
        atoms: [nitrogen_id, chalcogen_id],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

fn parse_generated_complete_nitrile_chalcogenide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for (atomic_number, class_word) in NITRILE_CHALCOGENIDES {
        let suffix = format!(" {class_word}");
        let Some(nitrile_name) = name.strip_suffix(&suffix) else {
            continue;
        };
        // P-66.5.4.1: the text before the class word must itself parse as a
        // complete preferred nitrile name; accepting an arbitrary stem here
        // would bypass the P-66.5 parent and prefix grammar.
        let Ok(parsed) = parse_p66_5(nitrile_name, NameKind::Preferred) else {
            continue;
        };
        if let Some(graph) = attach_nitrile_chalcogenide(parsed.graph, atomic_number)? {
            return Ok(Some(graph));
        }
    }
    Ok(None)
}

fn generated_special_nitrile_result(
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
            rule_id: format!("en.iupac2013.p66.5.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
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
            rule_id: format!("en.iupac2013.p66.5.{}", source.method),
            source_section: source.section.into(),
            summary: "applied the source-selected nitrile, cyanide, cyano-prefix, or nitrile-oxide construction".into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.5 nitriles".into(),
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
    fn every_p665_source_name_reconstructs_its_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_5(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap(),
                "source structure differs from direct parser: {}",source.name
            );
        }
    }

    #[test]
    fn unbranched_mono_and_dinitriles_are_generated() {
        for name in [
            "butanenitrile",
            "heptanenitrile",
            "decanenitrile",
            "propanedinitrile",
            "butanedinitrile",
            "hexanedinitrile",
        ] {
            let parsed = parse_p66_5(name, NameKind::Preferred).unwrap();
            assert_eq!(name_p66_5_preferred(&parsed.graph).unwrap().name, name);
        }
    }
}
