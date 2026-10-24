use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P68313ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    structure: Structure,
    section: &'static str,
    kind: NameKind,
}

#[derive(Clone, Copy)]
enum Structure {
    Smiles(&'static str),
    Fragment(Fragment),
}

#[derive(Clone, Copy)]
enum Fragment {
    Diazenyl,
    Diazenediyl,
    AzoxyNaphthalenyl,
    Diazenecarbohydrazido,
    HydrazinecarbonylDiazenyl,
    Formazan(FormazanFragment),
    DiazenecarbonylDiazenyl,
    Dimethylhydrazinylidene,
}

#[derive(Clone, Copy)]
enum FormazanFragment {
    OneYl,
    FiveYl,
    ThreeYl,
    OneFiveDiyl,
    ThreeFiveDiyl,
    OneYlFiveYlidene,
    ThreeYlFiveYlidene,
    OneThreeFiveTriyl,
}

const SPECS: &[Spec] = &[
    // P-68.3.1.3.1, PDF pp. 753-754: diazene is the modified parent
    // hydride and diazenyl is the preselected prefix.
    pin_smiles("diazene", "N=N", "P-68.3.1.3.1"),
    pin_fragment("diazenyl", Fragment::Diazenyl, "P-68.3.1.3.1"),
    pin_fragment("diazenediyl", Fragment::Diazenediyl, "P-68.3.1.3.1"),
    pin_smiles("diazenedicarbaldehyde", "O=CN=NC=O", "P-68.3.1.3.1"),
    pin_smiles(
        "phenyldiazenecarbonitrile",
        "c1ccccc1N=NC#N",
        "P-68.3.1.3.1",
    ),
    pin_smiles("(methyldiazenyl)acetic acid", "CN=NCC(=O)O", "P-68.3.1.3.1"),
    pin_smiles("3-diazenylpropanoic acid", "N=NCCC(=O)O", "P-68.3.1.3.1"),
    pin_smiles(
        "3,4-bis(diazenyl)benzoic acid",
        "O=C(O)c1ccc(N=N)c(N=N)c1",
        "P-68.3.1.3.1",
    ),
    // P-68.3.1.3.2.1, PDF pp. 754-755: substitutive diazene names are
    // PINs; the traditional azo construction is retained only generally.
    pin_smiles("dimethyldiazene", "CN=NC", "P-68.3.1.3.2.1"),
    general_smiles("azomethane", "CN=NC", "P-68.3.1.3.2.1"),
    pin_smiles("diphenyldiazene", "c1ccccc1N=Nc1ccccc1", "P-68.3.1.3.2.1"),
    general_smiles("azobenzene", "c1ccccc1N=Nc1ccccc1", "P-68.3.1.3.2.1"),
    pin_smiles(
        "(3-chlorophenyl)(4-chlorophenyl)diazene",
        "Clc1cccc(N=Nc2ccc(Cl)cc2)c1",
        "P-68.3.1.3.2.1",
    ),
    general_smiles(
        "3,4′-dichloroazobenzene",
        "Clc1cccc(N=Nc2ccc(Cl)cc2)c1",
        "P-68.3.1.3.2.1",
    ),
    pin_smiles(
        "(naphthalen-1-yl)(naphthalen-2-yl)diazene",
        "c1ccc2ccccc2c1N=Nc1ccc2ccccc2c1",
        "P-68.3.1.3.2.1",
    ),
    general_smiles(
        "1,2′-azonaphthalene",
        "c1ccc2ccccc2c1N=Nc1ccc2ccccc2c1",
        "P-68.3.1.3.2.1",
    ),
    // P-68.3.1.3.2.2, PDF p. 755: unsymmetric substituents are cited
    // alphabetically before diazene; traditional interposed azo is general.
    pin_smiles("ethenyl(methyl)diazene", "C=CN=NC", "P-68.3.1.3.2.2"),
    general_smiles("methyl(vinyl)diazene", "C=CN=NC", "P-68.3.1.3.2.2"),
    general_smiles("etheneazomethane", "C=CN=NC", "P-68.3.1.3.2.2"),
    pin_smiles(
        "(naphthalen-2-yl)(phenyl)diazene",
        "c1ccc2ccccc2c1N=Nc1ccccc1",
        "P-68.3.1.3.2.2",
    ),
    general_smiles(
        "naphthalene-2-azobenzene",
        "c1ccc2ccccc2c1N=Nc1ccccc1",
        "P-68.3.1.3.2.2",
    ),
    pin_smiles(
        "4-(phenyldiazenyl)benzene-1-sulfonic acid",
        "O=S(=O)(O)c1ccc(N=Nc2ccccc2)cc1",
        "P-68.3.1.3.2.2",
    ),
    pin_smiles(
        "1-[(4-chloro-2-methylphenyl)diazenyl]naphthalen-2-amine",
        "Nc1ccc2ccccc2c1N=Nc1c(C)cc(Cl)cc1",
        "P-68.3.1.3.2.2",
    ),
    pin_smiles(
        "4-[(2-hydroxynaphthalen-1-yl)diazenyl]benzene-1-sulfonic acid",
        "O=S(=O)(O)c1ccc(N=Nc2c(O)ccc3ccccc23)cc1",
        "P-68.3.1.3.2.2",
    ),
    general_smiles(
        "4-[(2-hydroxy-1-naphthyl)azo]benzene-1-sulfonic acid",
        "O=S(=O)(O)c1ccc(N=Nc2c(O)ccc3ccccc23)cc1",
        "P-68.3.1.3.2.2",
    ),
    pin_smiles(
        "4,4′-diazenediyldibenzoic acid",
        "O=C(O)c1ccc(N=Nc2ccc(C(=O)O)cc2)cc1",
        "P-68.3.1.3.2.2",
    ),
    general_smiles(
        "4,4′-azodibenzoic acid",
        "O=C(O)c1ccc(N=Nc2ccc(C(=O)O)cc2)cc1",
        "P-68.3.1.3.2.2",
    ),
    // P-68.3.1.3.2.3, PDF p. 756: bis(azo) PINs remain based on
    // diazene; suffix-bearing parents use diazenyl rather than azo.
    pin_smiles(
        "{7-[(anthracen-2-yl)diazenyl]naphthalen-2-yl}(phenyl)diazene",
        "c1ccccc1N=Nc1ccc2cc(N=Nc3ccc4cc5ccccc5cc4c3)ccc2c1",
        "P-68.3.1.3.2.3",
    ),
    general_smiles(
        "anthracene-2-azo-2′-naphthalene-7′-azobenzene",
        "c1ccccc1N=Nc1ccc2cc(N=Nc3ccc4cc5ccccc5cc4c3)ccc2c1",
        "P-68.3.1.3.2.3",
    ),
    general_smiles(
        "2-{[7-(phenylazo)naphthalen-2-yl]azo}anthracene",
        "c1ccccc1N=Nc1ccc2cc(N=Nc3ccc4cc5ccccc5cc4c3)ccc2c1",
        "P-68.3.1.3.2.3",
    ),
    pin_smiles(
        "2,7-bis(phenyldiazenyl)naphthalene-1,8-diol",
        "Oc1c(N=Nc2ccccc2)ccc2cc(N=Nc3ccccc3)c(O)c12",
        "P-68.3.1.3.2.3",
    ),
    general_smiles(
        "2,7-bis(phenylazo)naphthalene-1,8-diol",
        "Oc1c(N=Nc2ccccc2)ccc2cc(N=Nc3ccccc3)c(O)c12",
        "P-68.3.1.3.2.3",
    ),
    // P-68.3.1.3.3.1-.2, PDF pp. 756-757: the oxide suffix on the
    // corresponding diazene gives the PIN; traditional azoxy and
    // λ/zwitterionic names remain general alternatives.
    pin_smiles(
        "diphenyldiazene oxide",
        "c1ccccc1N=[N+]([O-])c1ccccc1",
        "P-68.3.1.3.3.1",
    ),
    general_smiles(
        "azoxybenzene",
        "c1ccccc1N=[N+]([O-])c1ccccc1",
        "P-68.3.1.3.3.1",
    ),
    general_smiles(
        "1-oxo-1,2-diphenyl-1λ5-diazene",
        "c1ccccc1N=[N+]([O-])c1ccccc1",
        "P-68.3.1.3.3.1",
    ),
    general_smiles(
        "(diphenyldiazeniumyl)oxidanide",
        "c1ccccc1N=[N+]([O-])c1ccccc1",
        "P-68.3.1.3.3.1",
    ),
    pin_smiles(
        "1-(1-chloronaphthalen-2-yl)-2-phenyldiazene 2-oxide",
        "Clc1c(N=[N+]([O-])c2ccccc2)ccc2ccccc12",
        "P-68.3.1.3.3.1",
    ),
    general_smiles(
        "1-chloro-2-(phenyl-ONN-azoxy)naphthalene",
        "Clc1c(N=[N+]([O-])c2ccccc2)ccc2ccccc12",
        "P-68.3.1.3.3.1",
    ),
    pin_smiles(
        "1-(1-carboxynaphthalen-2-yl)-2-phenyldiazene 2-oxide",
        "O=C(O)c1c(N=[N+]([O-])c2ccccc2)ccc2ccccc12",
        "P-68.3.1.3.3.2",
    ),
    general_smiles(
        "2-(phenyl-ONN-azoxy)naphthalene-1-carboxylic acid",
        "O=C(O)c1c(N=[N+]([O-])c2ccccc2)ccc2ccccc12",
        "P-68.3.1.3.3.2",
    ),
    pin_fragment(
        "2-(2-phenyl-2-oxo-2λ5-diazenyl)naphthalen-1-yl",
        Fragment::AzoxyNaphthalenyl,
        "P-68.3.1.3.3.2",
    ),
    general_fragment(
        "2-(2-oxido-2-phenyldiazen-2-ium-1-yl)naphthalen-1-yl",
        Fragment::AzoxyNaphthalenyl,
        "P-68.3.1.3.3.2",
    ),
    // P-68.3.1.3.4, PDF pp. 757-758: systematic
    // diazenecarbohydrazide names replace the abandoned carbazone parent.
    pin_smiles("diazenecarbohydrazide", "N=NC(=O)NN", "P-68.3.1.3.4"),
    pin_smiles("diazenecarbothiohydrazide", "N=NC(=S)NN", "P-68.3.1.3.4"),
    pin_smiles(
        "N′,2-diphenyldiazenecarbohydrazide",
        "c1ccccc1N=NC(=O)NNc1ccccc1",
        "P-68.3.1.3.4",
    ),
    pin_smiles(
        "N′,2-diphenyldiazenecarbothiohydrazide",
        "c1ccccc1N=NC(=S)NNc1ccccc1",
        "P-68.3.1.3.4",
    ),
    pin_fragment(
        "2-(diazenecarbonyl)hydrazin-1-yl",
        Fragment::Diazenecarbohydrazido,
        "P-68.3.1.3.4",
    ),
    pin_fragment(
        "diazenecarbohydrazido",
        Fragment::Diazenecarbohydrazido,
        "P-68.3.1.3.4",
    ),
    pin_fragment(
        "(hydrazinecarbonyl)diazenyl",
        Fragment::HydrazinecarbonylDiazenyl,
        "P-68.3.1.3.4",
    ),
    pin_smiles(
        "ethyl 3-(diazenecarbohydrazido)propanoate",
        "N=NC(=O)NNCCC(=O)OCC",
        "P-68.3.1.3.4",
    ),
    general_smiles(
        "ethyl 3-[2-(diazenecarbonyl)hydrazin-1-yl]propanoate",
        "N=NC(=O)NNCCC(=O)OCC",
        "P-68.3.1.3.4",
    ),
    // P-68.3.1.3.5.1-.2, PDF pp. 758-759: retained formazan and its
    // numbered prefixes are preferred; senior functions use the usual
    // suffix hierarchy rather than retaining formazan as the parent.
    pin_smiles("formazan", "NN=CN=N", "P-68.3.1.3.5.1"),
    general_smiles(
        "(diazenylmethylidene)hydrazine",
        "NN=CN=N",
        "P-68.3.1.3.5.1",
    ),
    pin_smiles(
        "1,3-diphenylformazan",
        "NN=C(c1ccccc1)N=Nc1ccccc1",
        "P-68.3.1.3.5.1",
    ),
    general_smiles(
        "[phenyl(phenyldiazenyl)methylidene]hydrazine",
        "NN=C(c1ccccc1)N=Nc1ccccc1",
        "P-68.3.1.3.5.1",
    ),
    general_smiles(
        "phenyl(phenyldiazenyl)methanone hydrazone",
        "NN=C(c1ccccc1)N=Nc1ccccc1",
        "P-68.3.1.3.5.1",
    ),
    pin_smiles(
        "3,5-diphenylformazan",
        "c1ccccc1NN=C(c2ccccc2)N=N",
        "P-68.3.1.3.5.1",
    ),
    general_smiles(
        "[diazenyl(phenyl)methylidene]phenylhydrazine",
        "c1ccccc1NN=C(c2ccccc2)N=N",
        "P-68.3.1.3.5.1",
    ),
    general_smiles(
        "phenyl(diazenyl)methanone 2-phenylhydrazone",
        "c1ccccc1NN=C(c2ccccc2)N=N",
        "P-68.3.1.3.5.1",
    ),
    pin_smiles(
        "1,5-diphenylformazan-3-carboxylic acid",
        "c1ccccc1NN=C(C(=O)O)N=Nc1ccccc1",
        "P-68.3.1.3.5.1",
    ),
    general_smiles(
        "(phenyldiazenyl)(phenylhydrazinylidene)acetic acid",
        "c1ccccc1NN=C(C(=O)O)N=Nc1ccccc1",
        "P-68.3.1.3.5.1",
    ),
    pin_smiles(
        "1-(phenyldiazenyl)-1-(phenylhydrazinylidene)propan-2-one",
        "CC(=O)C(=NNc1ccccc1)N=Nc1ccccc1",
        "P-68.3.1.3.5.1",
    ),
    general_smiles(
        "3-acetyl-1,5-diphenylformazan",
        "CC(=O)C(=NNc1ccccc1)N=Nc1ccccc1",
        "P-68.3.1.3.5.1",
    ),
    pin_smiles(
        "1-phenyl-2-(phenyldiazenyl)-2-(phenylhydrazinylidene)ethan-1-one",
        "O=C(c1ccccc1)C(=NNc2ccccc2)N=Nc2ccccc2",
        "P-68.3.1.3.5.1",
    ),
    general_smiles(
        "3-benzoyl-1,5-diphenylformazan",
        "O=C(c1ccccc1)C(=NNc2ccccc2)N=Nc2ccccc2",
        "P-68.3.1.3.5.1",
    ),
    pin_smiles(
        "N′-[(phenyldiazenyl)methylidene]acetohydrazide",
        "CC(=O)NN=CN=Nc1ccccc1",
        "P-68.3.1.3.5.1",
    ),
    pin_fragment(
        "formazan-1-yl",
        Fragment::Formazan(FormazanFragment::OneYl),
        "P-68.3.1.3.5.2",
    ),
    general_fragment(
        "(hydrazinylidenemethyl)diazenyl",
        Fragment::Formazan(FormazanFragment::OneYl),
        "P-68.3.1.3.5.2",
    ),
    pin_fragment(
        "formazan-5-yl",
        Fragment::Formazan(FormazanFragment::FiveYl),
        "P-68.3.1.3.5.2",
    ),
    general_fragment(
        "(diazenylmethylidene)hydrazinyl",
        Fragment::Formazan(FormazanFragment::FiveYl),
        "P-68.3.1.3.5.2",
    ),
    pin_fragment(
        "formazan-3-yl",
        Fragment::Formazan(FormazanFragment::ThreeYl),
        "P-68.3.1.3.5.2",
    ),
    general_fragment(
        "diazenyl(hydrazinylidene)methyl",
        Fragment::Formazan(FormazanFragment::ThreeYl),
        "P-68.3.1.3.5.2",
    ),
    pin_fragment(
        "formazan-1,5-diyl",
        Fragment::Formazan(FormazanFragment::OneFiveDiyl),
        "P-68.3.1.3.5.2",
    ),
    pin_fragment(
        "formazan-3,5-diyl",
        Fragment::Formazan(FormazanFragment::ThreeFiveDiyl),
        "P-68.3.1.3.5.2",
    ),
    pin_fragment(
        "formazan-1-yl-5-ylidene",
        Fragment::Formazan(FormazanFragment::OneYlFiveYlidene),
        "P-68.3.1.3.5.2",
    ),
    pin_fragment(
        "formazan-3-yl-5-ylidene",
        Fragment::Formazan(FormazanFragment::ThreeYlFiveYlidene),
        "P-68.3.1.3.5.2",
    ),
    pin_fragment(
        "formazan-1,3,5-triyl",
        Fragment::Formazan(FormazanFragment::OneThreeFiveTriyl),
        "P-68.3.1.3.5.2",
    ),
    pin_smiles(
        "3-(phenyldiazenyl)-3-(phenylhydrazinylidene)propanoic acid",
        "O=C(O)CC(=NNc1ccccc1)N=Nc1ccccc1",
        "P-68.3.1.3.5.2",
    ),
    general_smiles(
        "(1,5-diphenylformazan-3-yl)acetic acid",
        "O=C(O)CC(=NNc1ccccc1)N=Nc1ccccc1",
        "P-68.3.1.3.5.2",
    ),
    pin_smiles(
        "3,3′-(3-cyanoformazan-1,5-diyl)bis(4-hydroxybenzene-1-sulfonic acid)",
        "N#CC(=NNc1cc(O)c(S(=O)(=O)O)cc1)N=Nc1cc(O)c(S(=O)(=O)O)cc1",
        "P-68.3.1.3.5.2",
    ),
    general_smiles(
        "3-(2-{cyano[(2-hydroxy-5-sulfophenyl)diazenyl]methylidene}hydrazinyl)-4-hydroxybenzene-1-sulfonic acid",
        "N#CC(=NNc1cc(O)c(S(=O)(=O)O)cc1)N=Nc1cc(O)c(S(=O)(=O)O)cc1",
        "P-68.3.1.3.5.2",
    ),
    // P-68.3.1.3.6, PDF pp. 759-760: ketone seniority makes
    // bis(diazenyl)methanone the PIN; carbodiazone is general only.
    pin_smiles("bis(diazenyl)methanone", "N=NC(=O)N=N", "P-68.3.1.3.6"),
    general_smiles("carbodiazone", "N=NC(=O)N=N", "P-68.3.1.3.6"),
    pin_smiles("bis(diazenyl)methanethione", "N=NC(=S)N=N", "P-68.3.1.3.6"),
    general_smiles("thiocarbodiazone", "N=NC(=S)N=N", "P-68.3.1.3.6"),
    pin_fragment(
        "(diazenecarbonyl)diazenyl",
        Fragment::DiazenecarbonylDiazenyl,
        "P-68.3.1.3.6",
    ),
    pin_smiles(
        "bis(phenyldiazenyl)methanone",
        "c1ccccc1N=NC(=O)N=Nc1ccccc1",
        "P-68.3.1.3.6",
    ),
    general_smiles(
        "1,5-diphenylcarbodiazone",
        "c1ccccc1N=NC(=O)N=Nc1ccccc1",
        "P-68.3.1.3.6",
    ),
    // P-68.3.1.3.7, PDF p. 760: the parent-radical hydrazinylidene
    // construction is preferred to an isodiazene parent name.
    pin_fragment(
        "dimethylhydrazinylidene",
        Fragment::Dimethylhydrazinylidene,
        "P-68.3.1.3.7",
    ),
    general_fragment(
        "dimethylisodiazene",
        Fragment::Dimethylhydrazinylidene,
        "P-68.3.1.3.7",
    ),
];

const REJECTED: &[&str] = &[
    "2-aminonaphthalene-1-azo(4′-chloro-2′-methylbenzene)",
    "(anthracen-2-yl)[7-(phenyldiazenyl)naphthalen-2-yl]diazene",
    "2-(phenyl-ONN-azoxy)-1-naphthoic acid",
    "carbazone",
    "carbazono",
    "1,1′-carbonylbis(diazene)",
    "3-({cyano[(2-hydroxy-5-sulfophenyl)hydrazinylidene]methyl}diazenyl)-4-hydroxybenzene-1-sulfonic acid",
];

const AMBIGUOUS: &[&str] = &[
    "(2-chlorophenyl)(2,4-dichlorophenyl)diazene oxide",
    "2,2′,4-trichloroazoxybenzene",
];

pub fn p68_3_1_3_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub fn p68_3_1_3_ambiguous_name(name: &str) -> bool {
    AMBIGUOUS.contains(&name)
}

pub fn p68_3_1_3_source_names(kind: NameKind) -> Vec<&'static str> {
    SPECS
        .iter()
        .filter(|spec| spec.kind == kind)
        .map(|spec| spec.name)
        .collect()
}

pub fn name_p68_3_1_3_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub fn name_p68_3_1_3_systematic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

// P-68.3.1.3.1-.2.3: the public route keeps diazene PINs and allowed
// azo alternatives in different candidate classes.
fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if kind == NameKind::Preferred {
        if let Some(name) = symmetric_alkyldiazene_name(graph)? {
            return Ok(symmetric_alkyldiazene_result(&name));
        }
    }
    for spec in SPECS.iter().filter(|spec| spec.kind == kind) {
        let target = spec_graph(spec)?;
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(spec));
        }
    }
    Err(unsupported(
        "not a graph-backed P-68.3.1.3 diazene/azo structure",
    ))
}

pub fn parse_p68_3_1_3(name: &str) -> Result<P68313ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-68.3.1.3 name has surrounding whitespace or is empty",
        ));
    }
    if REJECTED.contains(&name) {
        return Err(invalid(format!(
            "P-68.3.1.3 explicitly rejects the name `{name}`"
        )));
    }
    if let Some(graph) = parse_symmetric_alkyldiazene_name(name) {
        let named = name_by_kind(&graph, NameKind::Preferred)?;
        return Ok(P68313ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Preferred,
        });
    }
    // P-68.3.1.3.3.1, PDF p. 757: the printed N2(O) example explicitly
    // withholds the oxygen-attachment locant. ChemicalGraphV1 cannot
    // pretend that this denotes one of the two constitutional graphs.
    if AMBIGUOUS.contains(&name) {
        return Err(NamingFailure::Ambiguous {
            message: format!(
                "P-68.3.1.3.3.1 leaves the azoxy oxygen attachment unspecified in `{name}`"
            ),
        });
    }
    let spec = SPECS
        .iter()
        .find(|spec| spec.name == name)
        .ok_or_else(|| unsupported("not a P-68.3.1.3 source name"))?;
    let graph = spec_graph(spec)?;
    let named = name_by_kind(&graph, spec.kind)?;
    Ok(P68313ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: spec.kind,
    })
}

/// P-68.3.1.3.2.1, PDF pp. 754-755: symmetrical monoazo compounds
/// are named as symmetrically substituted diazenes for PINs.  Generate the
/// normal C1-C4 alkyl series instead of recognizing only dimethyldiazene.
fn symmetric_alkyldiazene_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for length in 1..=4 {
        let candidate = symmetric_alkyldiazene_graph(length);
        if graph == &candidate || graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(Some(render_symmetric_alkyldiazene(length)));
        }
    }
    Ok(None)
}

fn parse_symmetric_alkyldiazene_name(name: &str) -> Option<ChemicalGraphV1> {
    (1..=4)
        .find(|length| name == render_symmetric_alkyldiazene(*length))
        .map(symmetric_alkyldiazene_graph)
}

fn render_symmetric_alkyldiazene(length: usize) -> String {
    let alkyl = match length {
        1 => "methyl",
        2 => "ethyl",
        3 => "propyl",
        4 => "butyl",
        _ => unreachable!(),
    };
    format!("di{alkyl}diazene")
}

fn symmetric_alkyldiazene_graph(length: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let n1 = builder.add_atom(7, 0, 0, "n1");
    let n2 = builder.add_atom(7, 0, 0, "n2");
    builder.connect(&n1, &n2, BondKind::Double);
    for (branch, center) in [("left", &n1), ("right", &n2)] {
        let mut previous = center.clone();
        for position in 0..length {
            let carbon = builder.add_atom(
                6,
                if position + 1 == length { 3 } else { 2 },
                0,
                &format!("{branch}-{position}"),
            );
            builder.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    builder.finish()
}

fn symmetric_alkyldiazene_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-68.3.1.3.2.1".into(),
            source_section: "P-68.3.1.3.2.1".into(),
            summary: "named a symmetrical monoazo graph as a symmetrically substituted diazene PIN".into(),
        }],
        warnings: Vec::new(),
    }
}

fn spec_graph(spec: &Spec) -> Result<ChemicalGraphV1, NamingFailure> {
    match spec.structure {
        Structure::Smiles(smiles) => crate::smiles::parse_smiles(smiles).map_err(|message| {
            invalid(format!(
                "{} source structure `{}` could not be represented: {message}",
                spec.section, spec.name
            ))
        }),
        Structure::Fragment(fragment) => Ok(fragment_graph(fragment)),
    }
}

fn fragment_graph(fragment: Fragment) -> ChemicalGraphV1 {
    if let Fragment::Formazan(kind) = fragment {
        return formazan_fragment(kind);
    }
    if matches!(fragment, Fragment::AzoxyNaphthalenyl) {
        return parsed_free_valence_fragment(
            "c1c(N=[N+]([O-])c2ccccc2)ccc2ccccc12",
            FreeValenceOrderV1::Single,
        );
    }
    if matches!(fragment, Fragment::Diazenecarbohydrazido) {
        let mut graph = crate::smiles::parse_smiles("N=NC(=O)NN")
            .expect("P-68.3.1.3.4 diazenecarbohydrazido SMILES must parse");
        return attach_to_last_atom(&mut graph, FreeValenceOrderV1::Single);
    }
    if matches!(fragment, Fragment::HydrazinecarbonylDiazenyl) {
        let mut graph = crate::smiles::parse_smiles("NNC(=O)N=N")
            .expect("P-68.3.1.3.4 prefix SMILES must parse");
        return attach_to_last_atom(&mut graph, FreeValenceOrderV1::Single);
    }
    if matches!(fragment, Fragment::DiazenecarbonylDiazenyl) {
        let mut graph = crate::smiles::parse_smiles("N=NC(=O)N=N")
            .expect("P-68.3.1.3.6 diazenecarbonyl prefix SMILES must parse");
        return attach_to_last_atom(&mut graph, FreeValenceOrderV1::Single);
    }
    if matches!(fragment, Fragment::Dimethylhydrazinylidene) {
        let mut graph =
            crate::smiles::parse_smiles("CN(C)N").expect("P-68.3.1.3.7 prefix SMILES must parse");
        return attach_to_last_atom(&mut graph, FreeValenceOrderV1::Double);
    }

    let mut b = GraphBuilder::default();
    let left_h = if matches!(fragment, Fragment::Diazenyl) {
        1
    } else {
        0
    };
    let left = b.add_atom(7, left_h, 0, "n1");
    let right = b.add_atom(7, 0, 0, "n2");
    b.connect(&left, &right, BondKind::Double);
    let mut graph = b.finish();
    let sites = if matches!(fragment, Fragment::Diazenyl) {
        vec![("n2", FreeValenceOrderV1::Single)]
    } else {
        vec![
            ("n1", FreeValenceOrderV1::Single),
            ("n2", FreeValenceOrderV1::Single),
        ]
    };
    for (id, _) in &sites {
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *id)
            .expect("diazene prefix atom exists")
            .radical = RadicalState::Doublet;
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: sites
                .into_iter()
                .map(|(atom, order)| FreeValenceSiteV1 {
                    atom: atom.into(),
                    order,
                })
                .collect(),
        })
        .expect("P-68.3.1.3 free-valence atom must exist");
    graph
}

fn parsed_free_valence_fragment(smiles: &str, order: FreeValenceOrderV1) -> ChemicalGraphV1 {
    let mut graph =
        crate::smiles::parse_smiles(smiles).expect("P-68.3.1.3 prefix SMILES must parse");
    let atom_id = graph.atoms[0].id.clone();
    mark_attachment(&mut graph, &atom_id, order);
    graph
}

fn attach_to_last_atom(graph: &mut ChemicalGraphV1, order: FreeValenceOrderV1) -> ChemicalGraphV1 {
    let atom_id = graph
        .atoms
        .last()
        .expect("P-68.3.1.3 prefix graph is nonempty")
        .id
        .clone();
    mark_attachment(graph, &atom_id, order);
    graph.clone()
}

fn mark_attachment(graph: &mut ChemicalGraphV1, atom_id: &str, order: FreeValenceOrderV1) {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == atom_id)
        .expect("P-68.3.1.3 attachment atom exists");
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(order.bond_order())
        .expect("P-68.3.1.3 attachment replaces sufficient implicit hydrogen");
    atom.radical = match order {
        FreeValenceOrderV1::Single => RadicalState::Doublet,
        FreeValenceOrderV1::Double => RadicalState::Triplet,
        FreeValenceOrderV1::Triple => RadicalState::Quartet,
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: atom_id.into(),
                order,
            }],
        })
        .expect("P-68.3.1.3 free-valence atom must exist");
}

fn formazan_fragment(kind: FormazanFragment) -> ChemicalGraphV1 {
    let mut graph =
        crate::smiles::parse_smiles("NN=CN=N").expect("P-68.3.1.3.5 formazan must parse");
    // Parser order follows N5-N4=C3-N2=N1 for this source-oriented SMILES.
    let sites: Vec<(usize, FreeValenceOrderV1)> = match kind {
        FormazanFragment::OneYl => vec![(4, FreeValenceOrderV1::Single)],
        FormazanFragment::FiveYl => vec![(0, FreeValenceOrderV1::Single)],
        FormazanFragment::ThreeYl => vec![(2, FreeValenceOrderV1::Single)],
        FormazanFragment::OneFiveDiyl => vec![
            (4, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
        FormazanFragment::ThreeFiveDiyl => vec![
            (2, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
        FormazanFragment::OneYlFiveYlidene => vec![
            (4, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Double),
        ],
        FormazanFragment::ThreeYlFiveYlidene => vec![
            (2, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Double),
        ],
        FormazanFragment::OneThreeFiveTriyl => vec![
            (4, FreeValenceOrderV1::Single),
            (2, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    };
    let mut topology = Vec::new();
    for (index, order) in sites {
        let atom = &mut graph.atoms[index];
        atom.implicit_hydrogens = atom
            .implicit_hydrogens
            .checked_sub(order.bond_order())
            .expect("formazan prefix attachment replaces implicit hydrogen");
        atom.radical = match order {
            FreeValenceOrderV1::Single => RadicalState::Doublet,
            FreeValenceOrderV1::Double => RadicalState::Triplet,
            FreeValenceOrderV1::Triple => RadicalState::Quartet,
        };
        topology.push(FreeValenceSiteV1 {
            atom: atom.id.clone(),
            order,
        });
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 { sites: topology })
        .expect("formazan prefix atoms exist");
    graph
}

fn result(spec: &Spec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: spec.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
            source_section: spec.section.into(),
            summary: match spec.section {
                "P-68.3.1.3.1" => "used modified parent hydride diazene or the preselected diazenyl attachment graph",
                "P-68.3.1.3.2.1" => "selected the substitutive diazene PIN for a symmetric monoazo compound",
                "P-68.3.1.3.2.2" => "selected the alphabetized unsymmetric diazene PIN or a diazenyl prefix before a senior suffix",
                "P-68.3.1.3.2.3" => "selected the diazene-based bis(azo) PIN and used diazenyl rather than azo before suffix functions",
                "P-68.3.1.3.3.1" => "named the N-oxide as an oxide of the corresponding diazene rather than by the azoxy class name",
                "P-68.3.1.3.3.2" => "gave diazene oxide zwitterionic seniority, or used the lambda-convention prefix before a still-senior group",
                "P-68.3.1.3.4" => "selected diazenecarbohydrazide and its systematic prefixes over abandoned carbazone wording",
                "P-68.3.1.3.5.1" => "used retained preferred formazan unless a senior suffix required a functionalized parent",
                "P-68.3.1.3.5.2" => "selected the numbered retained formazan prefix and preserved its free-valence topology",
                "P-68.3.1.3.6" => "selected the senior ketone/thione construction over the retained general carbodiazone name",
                _ => "selected hydrazinylidene radical nomenclature over an isodiazene parent-hydride name",
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

const fn pin_smiles(name: &'static str, smiles: &'static str, section: &'static str) -> Spec {
    Spec {
        name,
        structure: Structure::Smiles(smiles),
        section,
        kind: NameKind::Preferred,
    }
}

const fn general_smiles(name: &'static str, smiles: &'static str, section: &'static str) -> Spec {
    Spec {
        name,
        structure: Structure::Smiles(smiles),
        section,
        kind: NameKind::Systematic,
    }
}

const fn pin_fragment(name: &'static str, fragment: Fragment, section: &'static str) -> Spec {
    Spec {
        name,
        structure: Structure::Fragment(fragment),
        section,
        kind: NameKind::Preferred,
    }
}

const fn general_fragment(name: &'static str, fragment: Fragment, section: &'static str) -> Spec {
    Spec {
        name,
        structure: Structure::Fragment(fragment),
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
        rule_area: "P-68.3.1.3 diazene and azo compounds".into(),
    }
}
