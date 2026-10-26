//! P-66.1.1.4.1-.2 carbamoyl/oxamoyl and chalcogen-oxoacid amide prefixes.

use crate::graph::{
    ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6611412ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    ChainAminoOxo,
    Carbamoyl,
    Aminocarbonyl,
    Oxamoyl,
    AminoOxalyl,
    Sulfamoyl,
    AminoSulfonyl,
    AminoSulfinyl,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "5-(2-amino-2-oxoethyl)furan-2-carboxylic acid",
        "NC(=O)CC1=CC=C(O1)C(=O)O",
        Method::ChainAminoOxo,
    ),
    general(
        "5-(carbamoylmethyl)furan-2-carboxylic acid",
        "NC(=O)CC1=CC=C(O1)C(=O)O",
        Method::Carbamoyl,
    ),
    general(
        "5-[(aminocarbonyl)methyl]furan-2-carboxylic acid",
        "NC(=O)CC1=CC=C(O1)C(=O)O",
        Method::Aminocarbonyl,
    ),
    pin(
        "3-carbamoylnaphthalene-2-carboxylic acid",
        "NC(=O)C1=C(C(=O)O)C=C2C=CC=CC2=C1",
        Method::Carbamoyl,
    ),
    general(
        "3-carbamoyl-2-naphthoic acid",
        "NC(=O)C1=C(C(=O)O)C=C2C=CC=CC2=C1",
        Method::Carbamoyl,
    ),
    general(
        "3-(aminocarbonyl)naphthalene-2-carboxylic acid",
        "NC(=O)C1=C(C(=O)O)C=C2C=CC=CC2=C1",
        Method::Aminocarbonyl,
    ),
    general(
        "3-(aminocarbonyl)-2-naphthoic acid",
        "NC(=O)C1=C(C(=O)O)C=C2C=CC=CC2=C1",
        Method::Aminocarbonyl,
    ),
    general(
        "phthalamic acid",
        "NC(=O)C1=C(C(=O)O)C=CC=C1",
        Method::Aminocarbonyl,
    ),
    pin(
        "6-carbamoylnaphthalene-2-sulfonic acid",
        "NC(=O)C1=CC2=C(C=C1)C=C(S(=O)(=O)O)C=C2",
        Method::Carbamoyl,
    ),
    general(
        "6-(aminocarbonyl)naphthalene-2-sulfonic acid",
        "NC(=O)C1=CC2=C(C=C1)C=C(S(=O)(=O)O)C=C2",
        Method::Aminocarbonyl,
    ),
    general(
        "5-methyl-2-[(N-methylanilino)carbonyl]benzoic acid",
        "CC1=CC=C(C(=O)O)C(C(=O)N(C)C2=CC=CC=C2)=C1",
        Method::Aminocarbonyl,
    ),
    general(
        "5-methyl-2-{[methyl(phenyl)amino]carbonyl}benzoic acid",
        "CC1=CC=C(C(=O)O)C(C(=O)N(C)C2=CC=CC=C2)=C1",
        Method::Aminocarbonyl,
    ),
    // P-66.1.1.4.1.2: oxamide-derived prefix choices.
    pin(
        "4-amino-3,4-dioxobutanoic acid",
        "NC(=O)C(=O)CC(=O)O",
        Method::ChainAminoOxo,
    ),
    general("oxamoylacetic acid", "NC(=O)C(=O)CC(=O)O", Method::Oxamoyl),
    general(
        "(aminooxalyl)acetic acid",
        "NC(=O)C(=O)CC(=O)O",
        Method::AminoOxalyl,
    ),
    pin(
        "2-oxamoylpyridine-3-carboxylic acid",
        "NC(=O)C(=O)C1=NC=CC=C1C(=O)O",
        Method::Oxamoyl,
    ),
    general(
        "2-(aminooxalyl)pyridine-3-carboxylic acid",
        "NC(=O)C(=O)C1=NC=CC=C1C(=O)O",
        Method::AminoOxalyl,
    ),
    // P-66.1.1.4.2: sulfamoyl is preferred only for sulfonamides;
    // related lower oxidation states use amino...chalcogenyl prefixes.
    pin(
        "2-(dimethylsulfamoyl)benzene-1-sulfonic acid",
        "CN(C)S(=O)(=O)C1=C(S(=O)(=O)O)C=CC=C1",
        Method::Sulfamoyl,
    ),
    general(
        "2-[(dimethylamino)sulfonyl]benzene-1-sulfonic acid",
        "CN(C)S(=O)(=O)C1=C(S(=O)(=O)O)C=CC=C1",
        Method::AminoSulfonyl,
    ),
    pin(
        "methyl 3-(phenylsulfamoyl)propanoate",
        "COC(=O)CCS(=O)(=O)NC1=CC=CC=C1",
        Method::Sulfamoyl,
    ),
    general(
        "methyl 3-[(phenylamino)sulfonyl]propanoate",
        "COC(=O)CCS(=O)(=O)NC1=CC=CC=C1",
        Method::AminoSulfonyl,
    ),
    general(
        "methyl 3-(anilinosulfonyl)propanoate",
        "COC(=O)CCS(=O)(=O)NC1=CC=CC=C1",
        Method::AminoSulfonyl,
    ),
    pin(
        "6-[(methylamino)sulfinyl]naphthalene-2-carboxylic acid",
        "CNS(=O)C1=CC2=C(C=C1)C=C(C(=O)O)C=C2",
        Method::AminoSulfinyl,
    ),
    general(
        "6-[(methylamino)sulfinyl]-2-naphthoic acid",
        "CNS(=O)C1=CC2=C(C=C1)C=C(C(=O)O)C=C2",
        Method::AminoSulfinyl,
    ),
];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn name_p66_1_1_4_1_2_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_1_4_1_2_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-66.1.1.4.1-.2: these acyl prefixes are molecular fragments, not
    // complete molecules.  The attachment point is therefore part of the
    // graph contract and must be recognized before the closed source examples.
    if !graph
        .free_valence_topology()
        .map_err(invalid)?
        .sites
        .is_empty()
        && let Some(prefix) = generated_acyl_prefix(graph)?
    {
        return Ok(generated_acyl_prefix_result(prefix, kind));
    }
    // P-66.1.1.4.1.1/P-12: migrated closed amides use the same
    // mapped operation as the public engine, including modified N children.
    // A Preferred result also satisfies a general systematic request.
    if let Some(mut named)=mapped_carbamoyl_result(graph)? {
        if matches!(kind,NameKind::Preferred|NameKind::Systematic) {named.kind=kind;return Ok(named);}
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-66.1.1.4.1-.2 example",
    ))
}

pub(crate) fn parse_p66_1_1_4_1_2(
    name: &str,
    kind: NameKind,
) -> Result<P6611412ParseResult, NamingFailure> {
    // P-12/P-66.1.1.4.1.1: direct source AST constructs the graph;
    // source-map qualification follows separately, with no regeneration gate.
    if let Some(designation)=super::organic_parser::carbamoyl_name_designation(name) {
        if !designation.is_some_and(|d|d.satisfies(kind)) {return Err(unsupported("supplied amide prefix has no verified requested designation"));}
        if let Some(parsed)=super::organic_parser::parse_organic_name(name)? {
            if let Some(named)=mapped_carbamoyl_result(&parsed.graph)? {
                return Ok(P6611412ParseResult {graph:parsed.graph,canonical_name:name.into(),decisions:named.decisions,kind});
            }
        }
    }
    if let Some(prefix) = generated_acyl_prefix_from_name(name, kind) {
        let graph = generated_acyl_prefix_graph(prefix)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6611412ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-66.1.1.4.1-.2 example"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6611412ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

// P-66.1.1.4.1.1: this compatibility owner delegates only when the
// common plan actually implements the subordinate amide operation.
fn mapped_carbamoyl_result(graph:&ChemicalGraphV1)->Result<Option<NamingResult>,NamingFailure> {
    let Some(plan)=super::plan::plan_organic_graph(graph)?.and_then(|p|p.structure) else{return Ok(None);};
    let named=plan.render()?;
    Ok(named.decisions.iter().any(|d|d.source_section=="P-66.1.1.4.1.1").then_some(named))
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum GeneratedAcylPrefix {
    Carbamoyl,
    Oxamoyl,
    Sulfamoyl,
    Aminosulfinyl,
    Aminoselenonyl,
    Aminoseleninyl,
    Aminotelluronyl,
    Aminotellurinyl,
}

const GENERATED_ACYL_PREFIXES: &[GeneratedAcylPrefix] = &[
    GeneratedAcylPrefix::Carbamoyl,
    GeneratedAcylPrefix::Oxamoyl,
    GeneratedAcylPrefix::Sulfamoyl,
    GeneratedAcylPrefix::Aminosulfinyl,
    GeneratedAcylPrefix::Aminoselenonyl,
    GeneratedAcylPrefix::Aminoseleninyl,
    GeneratedAcylPrefix::Aminotelluronyl,
    GeneratedAcylPrefix::Aminotellurinyl,
];

fn generated_acyl_prefix_names(prefix: GeneratedAcylPrefix) -> (&'static str, &'static str) {
    // P-66.1.1.4.1: methods (2) and (3) give the preferred acyl prefix and
    // its general amino-carbonyl/oxalyl alternative.
    // P-66.1.1.4.2: only sulfonamide has a retained acyl prefix; the lower
    // sulfur oxidation state and all Se/Te analogues use amino...yl in PINs.
    match prefix {
        GeneratedAcylPrefix::Carbamoyl => ("carbamoyl", "aminocarbonyl"),
        GeneratedAcylPrefix::Oxamoyl => ("oxamoyl", "aminooxalyl"),
        GeneratedAcylPrefix::Sulfamoyl => ("sulfamoyl", "aminosulfonyl"),
        GeneratedAcylPrefix::Aminosulfinyl => ("aminosulfinyl", "aminosulfinyl"),
        GeneratedAcylPrefix::Aminoselenonyl => ("aminoselenonyl", "aminoselenonyl"),
        GeneratedAcylPrefix::Aminoseleninyl => ("aminoseleninyl", "aminoseleninyl"),
        GeneratedAcylPrefix::Aminotelluronyl => ("aminotelluronyl", "aminotelluronyl"),
        GeneratedAcylPrefix::Aminotellurinyl => ("aminotellurinyl", "aminotellurinyl"),
    }
}

fn open_fragment_atom(
    mut graph: ChemicalGraphV1,
    atomic_number: u8,
    reduce_hydrogen: bool,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| {
            atom.atomic_number == atomic_number && (!reduce_hydrogen || atom.implicit_hydrogens > 0)
        })
        .ok_or_else(|| invalid("P-66.1.1.4 acyl prefix has no attachment atom"))?;
    if reduce_hydrogen {
        atom.implicit_hydrogens -= 1;
    }
    // P-34.2's existing carbon-acyl inventory still carries a legacy
    // doublet marker in addition to the typed free-valence site. Match that
    // public graph for carbamoyl/oxamoyl; P-65.3.2 chalcogen acyl graphs use
    // only the typed site and must not become nonisomorphic aliases.
    if atomic_number == 6 {
        atom.radical = RadicalState::Doublet;
    }
    let atom_id = atom.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: atom_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_acyl_prefix_graph(
    prefix: GeneratedAcylPrefix,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let (smiles, attachment_atomic_number, reduce_hydrogen) = match prefix {
        GeneratedAcylPrefix::Carbamoyl => ("NC=O", 6, true),
        GeneratedAcylPrefix::Oxamoyl => ("NC(=O)C=O", 6, true),
        GeneratedAcylPrefix::Sulfamoyl => ("NS(=O)=O", 16, false),
        GeneratedAcylPrefix::Aminosulfinyl => ("NS=O", 16, false),
        GeneratedAcylPrefix::Aminoselenonyl => ("N[Se](=O)=O", 34, false),
        GeneratedAcylPrefix::Aminoseleninyl => ("N[Se]=O", 34, false),
        GeneratedAcylPrefix::Aminotelluronyl => ("N[Te](=O)=O", 52, false),
        GeneratedAcylPrefix::Aminotellurinyl => ("N[Te]=O", 52, false),
    };
    open_fragment_atom(
        crate::smiles::parse_smiles(smiles).map_err(invalid)?,
        attachment_atomic_number,
        reduce_hydrogen,
    )
}

fn generated_acyl_prefix(
    graph: &ChemicalGraphV1,
) -> Result<Option<GeneratedAcylPrefix>, NamingFailure> {
    for &prefix in GENERATED_ACYL_PREFIXES {
        if graph
            .is_isomorphic_to(&generated_acyl_prefix_graph(prefix)?)
            .map_err(invalid)?
        {
            return Ok(Some(prefix));
        }
    }
    Ok(None)
}

fn generated_acyl_prefix_from_name(name: &str, kind: NameKind) -> Option<GeneratedAcylPrefix> {
    GENERATED_ACYL_PREFIXES.iter().copied().find(|&prefix| {
        let names = generated_acyl_prefix_names(prefix);
        name == match kind {
            NameKind::Preferred => names.0,
            NameKind::Systematic => names.1,
            _ => return false,
        }
    })
}

fn generated_acyl_prefix_result(prefix: GeneratedAcylPrefix, kind: NameKind) -> NamingResult {
    let names = generated_acyl_prefix_names(prefix);
    let name = match kind {
        NameKind::Preferred => names.0,
        NameKind::Systematic => names.1,
        _ => unreachable!("generated P-66.1.1.4 prefix category"),
    };
    let section = if matches!(
        prefix,
        GeneratedAcylPrefix::Carbamoyl | GeneratedAcylPrefix::Oxamoyl
    ) {
        "P-66.1.1.4.1"
    } else {
        "P-66.1.1.4.2"
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.1.4.generated.{name}"),
            source_section: section.into(),
            summary: "constructed the reviewed amide-derived acyl prefix with an explicit attachment valence".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::ChainAminoOxo => (
            "P-66.1.1.4.1.1-.2",
            "chain-amino-oxo",
            "preferred separate amino and oxo prefixes when the amide carbon is a terminal atom of a selected carbon chain",
        ),
        Method::Carbamoyl => (
            "P-66.1.1.4.1.1",
            "carbamoyl",
            "used carbamoyl for a ring, ring system, heterochain, or nonterminal carbon attachment",
        ),
        Method::Aminocarbonyl => (
            "P-66.1.1.4.1.1",
            "aminocarbonyl",
            "recognized aminocarbonyl as a general alternative to the preferred amino-oxo or carbamoyl route",
        ),
        Method::Oxamoyl => (
            "P-66.1.1.4.1.2",
            "oxamoyl",
            "used the oxamoyl acyl-group prefix where the oxamide-derived carbon cannot enter the selected chain",
        ),
        Method::AminoOxalyl => (
            "P-66.1.1.4.1.2",
            "aminooxalyl",
            "recognized aminooxalyl as a general alternative to oxamoyl or separate amino and oxo prefixes",
        ),
        Method::Sulfamoyl => (
            "P-66.1.1.4.2/P-65.3.2.3",
            "sulfamoyl",
            "selected the acyl prefix sulfamoyl for a sulfonamide group subordinate to a senior suffix",
        ),
        Method::AminoSulfonyl => (
            "P-66.1.1.4.2",
            "amino-sulfonyl",
            "recognized the amino...sulfonyl construction as the general alternative",
        ),
        Method::AminoSulfinyl => (
            "P-66.1.1.4.2",
            "amino-sulfinyl",
            "used amino...sulfinyl because lower-oxidation-state chalcogen amides have no sulfamoyl-type preferred acyl prefix",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.1.4.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.1.4.1-.2 amide prefixes".into(),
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
    fn every_source_name_has_a_valid_graph_route() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_1_4_1_2(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
    }
}
