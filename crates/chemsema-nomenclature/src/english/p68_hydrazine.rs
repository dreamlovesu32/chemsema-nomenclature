use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P68312ParseResult {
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
    Hydrazinyl,
    Hydrazinylidene,
    Hydrazinediylidene,
    Hydrazine12Diyl,
    Semicarbazido,
    Carbamoylhydrazinyl,
    AminocarbonylHydrazinyl,
    Carbamoylhydrazinylidene,
    Semicarbazono,
    CarbamothioylHydrazinylidene,
    Thiosemicarbazono,
    Hydrazinecarbohydrazido,
    HydrazinecarbonylHydrazinylidene,
}

const SPECS: &[Spec] = &[
    // P-68.3.1.2.1, PDF pp. 749-750: hydrazine is retained and
    // preselected, is preferred to diazane, and uses numerical N locants.
    pin_smiles("hydrazine", "NN", "P-68.3.1.2.1"),
    general_smiles("diazane", "NN", "P-68.3.1.2.1"),
    pin_fragment("hydrazinyl", Fragment::Hydrazinyl, "P-68.3.1.2.1"),
    pin_fragment("hydrazinylidene", Fragment::Hydrazinylidene, "P-68.3.1.2.1"),
    pin_fragment(
        "hydrazinediylidene",
        Fragment::Hydrazinediylidene,
        "P-68.3.1.2.1",
    ),
    pin_fragment(
        "hydrazine-1,2-diyl",
        Fragment::Hydrazine12Diyl,
        "P-68.3.1.2.1",
    ),
    pin_smiles("1,1-dimethylhydrazine", "CN(C)N", "P-68.3.1.2.1"),
    pin_smiles("phenylhydrazine", "NNc1ccccc1", "P-68.3.1.2.1"),
    pin_smiles("1-hydrazinylmethanamine", "NN(CN)", "P-68.3.1.2.1"),
    pin_smiles("hydrazinecarboxylic acid", "NNC(=O)O", "P-68.3.1.2.1"),
    general_smiles("tetrafluorohydrazine", "FN(F)N(F)F", "P-68.3.1.2.1"),
    pin_smiles("hydrazinylacetonitrile", "NNCC#N", "P-68.3.1.2.1"),
    pin_smiles(
        "3,3′-(hydrazine-1,2-diyl)dipropanamide",
        "NC(=O)CCNNCCC(=O)N",
        "P-68.3.1.2.1",
    ),
    // P-68.3.1.2.2, PDF p. 750: substitutive ylidene derivatives of
    // hydrazine are PINs; aldehyde/ketone + hydrazone remains general.
    pin_smiles("propylidenehydrazine", "CCC=NN", "P-68.3.1.2.2"),
    general_smiles("propanal hydrazone", "CCC=NN", "P-68.3.1.2.2"),
    pin_smiles(
        "1,1-dimethyl-2-(propan-2-ylidene)hydrazine",
        "CN(C)N=C(C)C",
        "P-68.3.1.2.2",
    ),
    general_smiles(
        "1,1-dimethyl-2-(1-methylethylidene)hydrazine",
        "CN(C)N=C(C)C",
        "P-68.3.1.2.2",
    ),
    general_smiles("acetone dimethylhydrazone", "CN(C)N=C(C)C", "P-68.3.1.2.2"),
    pin_smiles(
        "1,1′-ethanediylidenebis(2-phenylhydrazine)",
        "c1ccccc1NN=CC=NNc1ccccc1",
        "P-68.3.1.2.2",
    ),
    general_smiles(
        "ethane-1,2-dione bis(phenylhydrazone)",
        "c1ccccc1NN=CC=NNc1ccccc1",
        "P-68.3.1.2.2",
    ),
    pin_smiles(
        "2-[(propan-2-ylidene)hydrazinyl]benzoic acid",
        "O=C(O)c1ccccc1NN=C(C)C",
        "P-68.3.1.2.2",
    ),
    general_smiles(
        "2-[(1-methylethylidene)hydrazinyl]benzoic acid",
        "O=C(O)c1ccccc1NN=C(C)C",
        "P-68.3.1.2.2",
    ),
    pin_smiles(
        "4-(phenylhydrazinylidene)cyclohexane-1-carboxylic acid",
        "O=C(O)C1CCC(=NNc2ccccc2)CC1",
        "P-68.3.1.2.2",
    ),
    // P-68.3.1.2.3.1-.3, PDF pp. 750-751: symmetric and
    // unsymmetric azines remain hydrazine ylidene derivatives for PINs.
    pin_smiles(
        "di(propan-2-ylidene)hydrazine",
        "CC(=NN=C(C)C)C",
        "P-68.3.1.2.3.1",
    ),
    general_smiles(
        "bis(1-methylethylidene)hydrazine",
        "CC(=NN=C(C)C)C",
        "P-68.3.1.2.3.1",
    ),
    general_smiles("acetone azine", "CC(=NN=C(C)C)C", "P-68.3.1.2.3.1"),
    pin_smiles(
        "(butan-2-ylidene)(cyclohexylidene)hydrazine",
        "CCC(=NN=C1CCCCC1)C",
        "P-68.3.1.2.3.2",
    ),
    general_smiles(
        "cyclohexylidene(1-methylpropylidene)hydrazine",
        "CCC(=NN=C1CCCCC1)C",
        "P-68.3.1.2.3.2",
    ),
    general_smiles(
        "cyclohexanone butan-2-ylidenehydrazone",
        "CCC(=NN=C1CCCCC1)C",
        "P-68.3.1.2.3.2",
    ),
    pin_smiles(
        "4-[(propan-2-ylidene)hydrazinylidene]cyclohexane-1-carboxylic acid",
        "O=C(O)C1CCC(=NN=C(C)C)CC1",
        "P-68.3.1.2.3.3",
    ),
    general_smiles(
        "4-[(1-methylethylidene)hydrazinylidene]cyclohexane-1-carboxylic acid",
        "O=C(O)C1CCC(=NN=C(C)C)CC1",
        "P-68.3.1.2.3.3",
    ),
    pin_smiles(
        "4,4′-hydrazinediylidenedi(cyclohexane-1-carboxylic acid)",
        "O=C(O)C1CCC(=NN=C2CCC(C(=O)O)CC2)CC1",
        "P-68.3.1.2.3.3",
    ),
    // P-68.3.1.2.4, PDF pp. 751-752: hydrazinecarboxamide is the PIN;
    // semicarbazide and its special numbering are general nomenclature.
    pin_smiles("hydrazinecarboxamide", "NNC(=O)N", "P-68.3.1.2.4"),
    general_smiles("semicarbazide", "NNC(=O)N", "P-68.3.1.2.4"),
    pin_smiles(
        "N-phenylhydrazinecarboxamide",
        "NNC(=O)Nc1ccccc1",
        "P-68.3.1.2.4",
    ),
    general_smiles("4-phenylsemicarbazide", "NNC(=O)Nc1ccccc1", "P-68.3.1.2.4"),
    pin_smiles(
        "N,1-dimethylhydrazine-1-carboxamide",
        "NN(C)C(=O)NC",
        "P-68.3.1.2.4",
    ),
    general_smiles("2,4-dimethylsemicarbazide", "NN(C)C(=O)NC", "P-68.3.1.2.4"),
    pin_fragment(
        "2-carbamoylhydrazin-1-yl",
        Fragment::Carbamoylhydrazinyl,
        "P-68.3.1.2.4",
    ),
    general_fragment("semicarbazido", Fragment::Semicarbazido, "P-68.3.1.2.4"),
    general_fragment(
        "2-(aminocarbonyl)hydrazin-1-yl",
        Fragment::AminocarbonylHydrazinyl,
        "P-68.3.1.2.4",
    ),
    pin_smiles(
        "3-(2-carbamoylhydrazin-1-yl)propanoic acid",
        "NC(=O)NNCCC(=O)O",
        "P-68.3.1.2.4",
    ),
    pin_smiles("hydrazinecarboselenoamide", "NNC(=[Se])N", "P-68.3.1.2.4"),
    general_smiles("selenosemicarbazide", "NNC(=[Se])N", "P-68.3.1.2.4"),
    // P-68.3.1.2.5, PDF pp. 752-753: hydrazinecarboxamide gives PINs;
    // semicarbazone class names and traditional prefixes remain general.
    pin_smiles(
        "2-(hexan-3-ylidene)-N,N-diphenylhydrazine-1-carboxamide",
        "CCC(=NNC(=O)N(c1ccccc1)c1ccccc1)CCC",
        "P-68.3.1.2.5",
    ),
    general_smiles(
        "2-(1-ethylbutylidene)-N,N-diphenylhydrazine-1-carboxamide",
        "CCC(=NNC(=O)N(c1ccccc1)c1ccccc1)CCC",
        "P-68.3.1.2.5",
    ),
    general_smiles(
        "hexan-3-one 4,4-diphenylsemicarbazone",
        "CCC(=NNC(=O)N(c1ccccc1)c1ccccc1)CCC",
        "P-68.3.1.2.5",
    ),
    pin_fragment(
        "carbamoylhydrazinylidene",
        Fragment::Carbamoylhydrazinylidene,
        "P-68.3.1.2.5",
    ),
    general_fragment("semicarbazono", Fragment::Semicarbazono, "P-68.3.1.2.5"),
    pin_smiles(
        "4-[(dimethylcarbamoyl)hydrazinylidene]heptanoic acid",
        "O=C(O)CCC(=NNC(=O)N(C)C)CCC",
        "P-68.3.1.2.5",
    ),
    general_smiles(
        "4-(4,4-dimethylsemicarbazono)heptanoic acid",
        "O=C(O)CCC(=NNC(=O)N(C)C)CCC",
        "P-68.3.1.2.5",
    ),
    pin_smiles("hydrazinecarbothioamide", "NNC(=S)N", "P-68.3.1.2.5"),
    general_smiles("thiosemicarbazide", "NNC(=S)N", "P-68.3.1.2.5"),
    pin_fragment(
        "carbamothioylhydrazinylidene",
        Fragment::CarbamothioylHydrazinylidene,
        "P-68.3.1.2.5",
    ),
    general_fragment(
        "thiosemicarbazono",
        Fragment::Thiosemicarbazono,
        "P-68.3.1.2.5",
    ),
    pin_smiles(
        "N,N-diphenyl-2-(1-phenylbutylidene)hydrazine-1-carbothioamide",
        "CCCC(=NNC(=S)N(c1ccccc1)c1ccccc1)c1ccccc1",
        "P-68.3.1.2.5",
    ),
    general_smiles(
        "1-phenylbutan-1-one 4,4-diphenylthiosemicarbazone",
        "CCCC(=NNC(=S)N(c1ccccc1)c1ccccc1)c1ccccc1",
        "P-68.3.1.2.5",
    ),
    pin_smiles(
        "4-[(dimethylcarbamoselenoyl)hydrazinylidene]heptanedioic acid",
        "O=C(O)CCC(=NNC(=[Se])N(C)C)CCC(=O)O",
        "P-68.3.1.2.5",
    ),
    general_smiles(
        "4-[4,4-dimethyl(selenosemicarbazono)]heptanedioic acid",
        "O=C(O)CCC(=NNC(=[Se])N(C)C)CCC(=O)O",
        "P-68.3.1.2.5",
    ),
    // P-68.3.1.2.6, PDF p. 753: hydrazinecarbohydrazide is the PIN;
    // carbonic dihydrazide is general and uses its own N-prime numbering.
    pin_smiles("hydrazinecarbohydrazide", "NNC(=O)NN", "P-68.3.1.2.6"),
    general_smiles("carbonic dihydrazide", "NNC(=O)NN", "P-68.3.1.2.6"),
    pin_smiles(
        "N′-benzylidene-2-ethylidene-1-methylhydrazine-1-carbohydrazide",
        "c1ccccc1C=NNC(=O)N(C)N=CC",
        "P-68.3.1.2.6",
    ),
    general_smiles(
        "N′′′-benzylidene-N′′-ethylidene-N-methylcarbonic dihydrazide",
        "c1ccccc1C=NNC(=O)N(C)N=CC",
        "P-68.3.1.2.6",
    ),
    pin_fragment(
        "hydrazinecarbohydrazido",
        Fragment::Hydrazinecarbohydrazido,
        "P-68.3.1.2.6",
    ),
    pin_fragment(
        "(hydrazinecarbonyl)hydrazinylidene",
        Fragment::HydrazinecarbonylHydrazinylidene,
        "P-68.3.1.2.6",
    ),
    pin_smiles(
        "3-(hydrazinecarbohydrazido)propanoic acid",
        "NNC(=O)NNCCC(=O)O",
        "P-68.3.1.2.6",
    ),
    general_smiles(
        "3-[2-(hydrazinecarbonyl)hydrazin-1-yl]propanoic acid",
        "NNC(=O)NNCCC(=O)O",
        "P-68.3.1.2.6",
    ),
];

const REJECTED: &[&str] = &[
    "hydrazino",
    "hydrazono",
    "azino",
    "hydrazo",
    "carbazic acid",
    "3,3′-hydrazodipropanamide",
    "carbonohydrazide",
    "carbohydrazide",
    "carbazide",
    "N′-benzylidene-N′′′-ethylidene-N′′-methylcarbonic dihydrazide",
];

pub fn p68_3_1_2_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub fn p68_3_1_2_source_names(kind: NameKind) -> Vec<&'static str> {
    SPECS
        .iter()
        .filter(|spec| spec.kind == kind)
        .map(|spec| spec.name)
        .collect()
}

pub fn name_p68_3_1_2_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub fn name_p68_3_1_2_systematic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

// P-68.3.1.2.1-.6: category selection is part of the rule.  PIN routes
// are searched separately from allowed general systematic/class names.
fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if kind == NameKind::Preferred {
        if let Some(name) = methylhydrazine_name(graph)? {
            return Ok(methylhydrazine_result(&name));
        }
    }
    for spec in SPECS.iter().filter(|spec| spec.kind == kind) {
        let target = spec_graph(spec)?;
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(spec));
        }
    }
    Err(unsupported(
        "not a graph-backed P-68.3.1.2 hydrazine-family structure",
    ))
}

pub fn parse_p68_3_1_2(name: &str) -> Result<P68312ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-68.3.1.2 name has surrounding whitespace or is empty",
        ));
    }
    // P-68.3.1.2.1 and .6 explicitly mark these historical forms as not
    // recommended; accepting them would erase a source-stated boundary.
    if REJECTED.contains(&name) {
        return Err(invalid(format!(
            "P-68.3.1.2 explicitly rejects the name `{name}`"
        )));
    }
    if let Some(graph) = parse_methylhydrazine_name(name) {
        let named = name_by_kind(&graph, NameKind::Preferred)?;
        return Ok(P68312ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Preferred,
        });
    }
    let spec = SPECS
        .iter()
        .find(|spec| spec.name == name)
        .ok_or_else(|| unsupported("not a P-68.3.1.2 source name"))?;
    let graph = spec_graph(spec)?;
    let named = name_by_kind(&graph, spec.kind)?;
    Ok(P68312ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: spec.kind,
    })
}

/// P-68.3.1.2.1, PDF pp. 749-750: hydrazine substitution uses numerical
/// locants 1 and 2, not N/N-prime.  All possible methyl substitutions of
/// H2N-NH2 form a complete finite domain and are generated here.
fn methylhydrazine_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    for left in 0..=2 {
        for right in 0..=left {
            if left + right == 0 {
                continue;
            }
            let candidate = methylhydrazine_graph(left, right);
            if graph == &candidate || graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                return Ok(Some(render_methylhydrazine_name(left, right)));
            }
        }
    }
    Ok(None)
}

fn parse_methylhydrazine_name(name: &str) -> Option<ChemicalGraphV1> {
    for left in 0..=2 {
        for right in 0..=left {
            if left + right > 0 && name == render_methylhydrazine_name(left, right) {
                return Some(methylhydrazine_graph(left, right));
            }
        }
    }
    None
}

fn render_methylhydrazine_name(left: usize, right: usize) -> String {
    let total = left + right;
    if total == 1 {
        return "methylhydrazine".into();
    }
    let locants = std::iter::repeat_n("1", left)
        .chain(std::iter::repeat_n("2", right))
        .collect::<Vec<_>>()
        .join(",");
    let multiplier = match total {
        2 => "di",
        3 => "tri",
        4 => "tetra",
        _ => unreachable!(),
    };
    format!("{locants}-{multiplier}methylhydrazine")
}

fn methylhydrazine_graph(left: usize, right: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let n1 = builder.add_atom(7, (2 - left) as u8, 0, "n1");
    let n2 = builder.add_atom(7, (2 - right) as u8, 0, "n2");
    builder.connect(&n1, &n2, BondKind::Single);
    for (center, count, stem) in [(&n1, left, "left"), (&n2, right, "right")] {
        for index in 0..count {
            let methyl = builder.add_atom(6, 3, 0, &format!("{stem}-{index}"));
            builder.connect(center, &methyl, BondKind::Single);
        }
    }
    builder.finish()
}

fn methylhydrazine_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-68.3.1.2.1".into(),
            source_section: "P-68.3.1.2.1".into(),
            summary: "numbered methyl substitution on retained hydrazine with numerical locants 1 and 2".into(),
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
    match fragment {
        // P-68.3.1.2.1: the four prefixes differ by the number and order
        // of attachment valences, not merely by spelling.
        Fragment::Hydrazinyl => hydrazine_fragment(2, 1, vec![("n2", FreeValenceOrderV1::Single)]),
        Fragment::Hydrazinylidene => {
            hydrazine_fragment(2, 0, vec![("n2", FreeValenceOrderV1::Double)])
        }
        Fragment::Hydrazinediylidene => hydrazine_fragment(
            0,
            0,
            vec![
                ("n1", FreeValenceOrderV1::Double),
                ("n2", FreeValenceOrderV1::Double),
            ],
        ),
        Fragment::Hydrazine12Diyl => hydrazine_fragment(
            1,
            1,
            vec![
                ("n1", FreeValenceOrderV1::Single),
                ("n2", FreeValenceOrderV1::Single),
            ],
        ),
        // P-68.3.1.2.4-.6: equivalent traditional and systematic prefix
        // spellings intentionally resolve to the same attachment graph.
        Fragment::Semicarbazido
        | Fragment::Carbamoylhydrazinyl
        | Fragment::AminocarbonylHydrazinyl => semicarbazide_fragment(false, 8),
        Fragment::Carbamoylhydrazinylidene | Fragment::Semicarbazono => {
            semicarbazide_fragment(true, 8)
        }
        Fragment::CarbamothioylHydrazinylidene | Fragment::Thiosemicarbazono => {
            semicarbazide_fragment(true, 16)
        }
        Fragment::Hydrazinecarbohydrazido => carbohydrazide_fragment(false),
        Fragment::HydrazinecarbonylHydrazinylidene => carbohydrazide_fragment(true),
    }
}

fn hydrazine_fragment(
    n1_h: u8,
    n2_h: u8,
    sites: Vec<(&str, FreeValenceOrderV1)>,
) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let n1 = b.add_atom(7, n1_h, 0, "n1");
    let n2 = b.add_atom(7, n2_h, 0, "n2");
    b.connect(&n1, &n2, BondKind::Single);
    let mut graph = b.finish();
    mark_fragment_radicals(&mut graph, &sites);
    set_free_valences(&mut graph, sites);
    graph
}

fn semicarbazide_fragment(double_attachment: bool, chalcogen: u8) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let terminal = b.add_atom(7, if double_attachment { 0 } else { 1 }, 0, "n1");
    let bridge = b.add_atom(7, 1, 0, "n2");
    let carbon = b.add_atom(6, 0, 0, "c");
    let oxo = b.add_atom(chalcogen, 0, 0, "x");
    let amide = b.add_atom(7, 2, 0, "amide");
    b.connect(&terminal, &bridge, BondKind::Single);
    b.connect(&bridge, &carbon, BondKind::Single);
    b.connect(&carbon, &oxo, BondKind::Double);
    b.connect(&carbon, &amide, BondKind::Single);
    let mut graph = b.finish();
    let order = if double_attachment {
        FreeValenceOrderV1::Double
    } else {
        FreeValenceOrderV1::Single
    };
    let sites = vec![("n1", order)];
    mark_fragment_radicals(&mut graph, &sites);
    set_free_valences(&mut graph, sites);
    graph
}

fn carbohydrazide_fragment(double_attachment: bool) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let n1 = b.add_atom(7, 2, 0, "n1");
    let n2 = b.add_atom(7, 1, 0, "n2");
    let carbon = b.add_atom(6, 0, 0, "c");
    let oxygen = b.add_atom(8, 0, 0, "o");
    let n3 = b.add_atom(7, 1, 0, "n3");
    let n4 = b.add_atom(7, if double_attachment { 0 } else { 1 }, 0, "n4");
    b.connect(&n1, &n2, BondKind::Single);
    b.connect(&n2, &carbon, BondKind::Single);
    b.connect(&carbon, &oxygen, BondKind::Double);
    b.connect(&carbon, &n3, BondKind::Single);
    b.connect(&n3, &n4, BondKind::Single);
    let mut graph = b.finish();
    let order = if double_attachment {
        FreeValenceOrderV1::Double
    } else {
        FreeValenceOrderV1::Single
    };
    let sites = vec![("n4", order)];
    mark_fragment_radicals(&mut graph, &sites);
    set_free_valences(&mut graph, sites);
    graph
}

fn mark_fragment_radicals(graph: &mut ChemicalGraphV1, sites: &[(&str, FreeValenceOrderV1)]) {
    for (atom_id, order) in sites {
        if let Some(atom) = graph.atoms.iter_mut().find(|atom| atom.id == *atom_id) {
            atom.radical = match order {
                FreeValenceOrderV1::Single => RadicalState::Doublet,
                FreeValenceOrderV1::Double => RadicalState::Triplet,
                FreeValenceOrderV1::Triple => RadicalState::Quartet,
            };
        }
    }
}

fn set_free_valences(graph: &mut ChemicalGraphV1, sites: Vec<(&str, FreeValenceOrderV1)>) {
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
        .expect("P-68.3.1.2 free-valence atom must exist");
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
                "P-68.3.1.2.1" => "selected retained preselected hydrazine, numerical N locants, or the attachment-order-specific hydrazine prefix",
                "P-68.3.1.2.2" => "selected a substitutive hydrazine ylidene PIN rather than a functional-class hydrazone name",
                "P-68.3.1.2.3.1" => "named the symmetric azine as a di(ylidene) derivative of hydrazine",
                "P-68.3.1.2.3.2" => "named the unsymmetric azine as an unsymmetric ylidene derivative of hydrazine",
                "P-68.3.1.2.3.3" => "used hydrazinylidene or hydrazinediylidene before a senior suffix function",
                "P-68.3.1.2.4" => "selected hydrazinecarboxamide or its connectivity-specific prefix over semicarbazide wording for the PIN",
                "P-68.3.1.2.5" => "selected a hydrazinecarboxamide ylidene name or preferred compound prefix over semicarbazone wording",
                _ => "selected hydrazinecarbohydrazide and its special locant or prefix route over discouraged carbonohydrazide forms",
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
        rule_area: "P-68.3.1.2 hydrazines, hydrazones, azines, and semicarbazides".into(),
    }
}
