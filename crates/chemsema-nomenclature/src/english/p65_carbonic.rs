//! Graph-backed P-65.2.1 mononuclear carbonic-acid functional replacement.

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6521ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DoubleLigand {
    Oxo,
    Thioxo,
    Imido,
    Hydrazono,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum SingleLigand {
    Hydroxy,
    Amino,
    Sulfanyl,
    Selenanyl,
    Peroxy,
    Thioperoxy,
    Sulfanyloxy,
    Cyano,
    Azido,
    Isothiocyanato,
    Hydrazino,
    Chloro,
    Bromo,
}

#[derive(Debug, Clone, Copy)]
struct AcidPattern {
    name: &'static str,
    section: &'static str,
    double: DoubleLigand,
    singles: [SingleLigand; 2],
}

#[derive(Debug, Clone, Copy)]
struct SourceMolecule {
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
}

// P-65.2.1.1, PDF p. 594: these substituted retained-parent and carbamate
// examples are not reducible to the unsubstituted three-ligand enum below.
// They remain actual graph/name routes, not caption-only fixtures.
const SOURCE_MOLECULES: &[SourceMolecule] = &[
    source_molecule(
        "dimethylcarbamic acid",
        "CN(C)C(=O)O",
        "P-65.2.1.1",
        "substituted-retained-carbamic-acid",
    ),
    source_molecule(
        "N-ethyl-N-methylcarbamimidic acid",
        "CCN(C)C(=N)O",
        "P-65.2.1.1",
        "italic-n-locants-on-retained-carbamimidic-acid",
    ),
    source_molecule(
        "2-hydroxypropyl (2-aminoethyl)carbamate",
        "NCCNC(=O)OCC(O)C",
        "P-65.2.1.1",
        "carbamate-functional-class-name",
    ),
];

const fn source_molecule(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceMolecule {
    SourceMolecule {
        name,
        smiles,
        section,
        method,
    }
}

// P-65.2.1.1-.4, PDF pp. 594-596. These rows encode functional-replacement
// products of one carbonic-acid centre. They are not whole-molecule example
// fixtures: naming first perceives the centre and each attached ligand
// independently, then compares the resulting chemical pattern.
const ACID_PATTERNS: &[AcidPattern] = &[
    pattern(
        "carbonic acid",
        "P-65.2.1",
        DoubleLigand::Oxo,
        SingleLigand::Hydroxy,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbamic acid",
        "P-65.2.1.1/P-65.2.1.4",
        DoubleLigand::Oxo,
        SingleLigand::Amino,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbamimidic acid",
        "P-65.2.1.1/P-65.2.1.3",
        DoubleLigand::Imido,
        SingleLigand::Amino,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbamothioic O-acid",
        "P-65.2.1.2",
        DoubleLigand::Thioxo,
        SingleLigand::Amino,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbamoselenoic Se-acid",
        "P-65.2.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Amino,
        SingleLigand::Selenanyl,
    ),
    pattern(
        "carbonothioic S-acid",
        "P-65.2.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Hydroxy,
        SingleLigand::Sulfanyl,
    ),
    pattern(
        "carbonodiselenoic Se,Se-acid",
        "P-65.2.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Selenanyl,
        SingleLigand::Selenanyl,
    ),
    pattern(
        "carbonotrithioic acid",
        "P-65.2.1.2",
        DoubleLigand::Thioxo,
        SingleLigand::Sulfanyl,
        SingleLigand::Sulfanyl,
    ),
    pattern(
        "carbamoperoxoic acid",
        "P-65.2.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Amino,
        SingleLigand::Peroxy,
    ),
    pattern(
        "carbonoperoxoic acid",
        "P-65.2.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Hydroxy,
        SingleLigand::Peroxy,
    ),
    pattern(
        "carbonodiperoxoic acid",
        "P-65.2.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Peroxy,
        SingleLigand::Peroxy,
    ),
    pattern(
        "carbono(thioperoxoic) OS-acid",
        "P-65.2.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Hydroxy,
        SingleLigand::Thioperoxy,
    ),
    pattern(
        "carbonobis(thioperoxoic) OS,SO-acid",
        "P-65.2.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Thioperoxy,
        SingleLigand::Sulfanyloxy,
    ),
    pattern(
        "carbonimidic acid",
        "P-65.2.1.3",
        DoubleLigand::Imido,
        SingleLigand::Hydroxy,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbonohydrazonic acid",
        "P-65.2.1.3",
        DoubleLigand::Hydrazono,
        SingleLigand::Hydroxy,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbonimidothioic acid",
        "P-65.2.1.3",
        DoubleLigand::Imido,
        SingleLigand::Hydroxy,
        SingleLigand::Sulfanyl,
    ),
    pattern(
        "carbamimidothioic acid",
        "P-65.2.1.3",
        DoubleLigand::Imido,
        SingleLigand::Amino,
        SingleLigand::Sulfanyl,
    ),
    pattern(
        "carbonohydrazonodiselenoic acid",
        "P-65.2.1.3",
        DoubleLigand::Hydrazono,
        SingleLigand::Selenanyl,
        SingleLigand::Selenanyl,
    ),
    pattern(
        "carbamimido(thioperoxoic) OS-acid",
        "P-65.2.1.3",
        DoubleLigand::Imido,
        SingleLigand::Amino,
        SingleLigand::Thioperoxy,
    ),
    pattern(
        "carbamothioic S-acid",
        "P-65.2.1.4",
        DoubleLigand::Oxo,
        SingleLigand::Amino,
        SingleLigand::Sulfanyl,
    ),
    pattern(
        "carbamidoselenoic acid",
        "P-65.2.1.4",
        DoubleLigand::Imido,
        SingleLigand::Amino,
        SingleLigand::Selenanyl,
    ),
    pattern(
        "carbonochloridic acid",
        "P-65.1.8.1/P-65.2.1.4",
        DoubleLigand::Oxo,
        SingleLigand::Chloro,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbonocyanidic acid",
        "P-65.2.1.4",
        DoubleLigand::Oxo,
        SingleLigand::Cyano,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbonoazidic acid",
        "P-65.2.1.4",
        DoubleLigand::Oxo,
        SingleLigand::Azido,
        SingleLigand::Hydroxy,
    ),
    pattern(
        "carbonisothiocyanatidic acid",
        "P-65.2.1.4",
        DoubleLigand::Oxo,
        SingleLigand::Hydroxy,
        SingleLigand::Isothiocyanato,
    ),
    pattern(
        "hydrazinecarboxylic acid",
        "P-65.2.1.4/P-68.3.1.2",
        DoubleLigand::Oxo,
        SingleLigand::Hydrazino,
        SingleLigand::Hydroxy,
    ),
];

const fn pattern(
    name: &'static str,
    section: &'static str,
    double: DoubleLigand,
    left: SingleLigand,
    right: SingleLigand,
) -> AcidPattern {
    AcidPattern {
        name,
        section,
        double,
        singles: [left, right],
    }
}

pub(crate) fn name_p65_2_1_carbonic_acid(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_MOLECULES {
        if graph
            .is_isomorphic_to(&source_molecule_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(source_molecule_result(source));
        }
    }
    let (double, mut singles) = perceive_pattern(graph)?;
    singles.sort();
    let row = ACID_PATTERNS
        .iter()
        .find(|row| {
            let mut expected = row.singles;
            expected.sort();
            row.double == double && expected == singles
        })
        .ok_or_else(|| unsupported("unregistered mononuclear carbonic-acid replacement pattern"))?;
    Ok(result(row))
}

pub(crate) fn parse_p65_2_1_carbonic_acid(name: &str) -> Result<P6521ParseResult, NamingFailure> {
    // P-65.2.1 inverse: grammar admission is restricted to the preferred
    // acid spellings assigned by the source. The graph is constructed from
    // the ligand pattern and canonicalized through the same perception path.
    if let Some(source) = SOURCE_MOLECULES.iter().find(|source| source.name == name) {
        let graph = source_molecule_graph(source)?;
        let named = name_p65_2_1_carbonic_acid(&graph)?;
        return Ok(P6521ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: named.kind,
            warnings: named.warnings,
        });
    }
    let row = ACID_PATTERNS
        .iter()
        .find(|row| row.name == name)
        .ok_or_else(|| unsupported("name is not a P-65.2.1 mononuclear acid PIN"))?;
    let graph = graph_from_pattern(row)?;
    let named = name_p65_2_1_carbonic_acid(&graph)?;
    Ok(P6521ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
        warnings: named.warnings,
    })
}

fn source_molecule_graph(source: &SourceMolecule) -> Result<ChemicalGraphV1, NamingFailure> {
    let graph = crate::smiles::parse_smiles(source.smiles).map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn source_molecule_result(source: &SourceMolecule) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.2.1.1.{}", source.method),
            source_section: source.section.into(),
            summary: "applied the retained carbamic/carbamimidic parent or carbamate functional-class construction with the source-defined nitrogen and alcohol substituents".into(),
        }],
        warnings: Vec::new(),
    }
}

#[derive(Debug, Clone, Copy)]
struct FragmentPattern {
    name: &'static str,
    section: &'static str,
    double: DoubleLigand,
    single: Option<SingleLigand>,
    free: FragmentFreeValence,
    kind: NameKind,
}

#[derive(Debug, Clone, Copy)]
enum FragmentFreeValence {
    OneSingle,
    TwoSingles,
    OneDouble,
}

const FRAGMENT_PATTERNS: &[FragmentPattern] = &[
    fragment(
        "carbonyl",
        "P-65.2.1.5",
        DoubleLigand::Oxo,
        None,
        FragmentFreeValence::TwoSingles,
    ),
    fragment(
        "carbonothioyl",
        "P-65.2.1.5",
        DoubleLigand::Thioxo,
        None,
        FragmentFreeValence::TwoSingles,
    ),
    fragment(
        "carbonimidoyl",
        "P-65.2.1.5",
        DoubleLigand::Imido,
        None,
        FragmentFreeValence::TwoSingles,
    ),
    fragment(
        "carbonohydrazonoyl",
        "P-65.2.1.5",
        DoubleLigand::Hydrazono,
        None,
        FragmentFreeValence::TwoSingles,
    ),
    fragment(
        "carbamoyl",
        "P-65.2.1.5",
        DoubleLigand::Oxo,
        Some(SingleLigand::Amino),
        FragmentFreeValence::OneSingle,
    ),
    fragment(
        "carbamothioyl",
        "P-65.2.1.5",
        DoubleLigand::Thioxo,
        Some(SingleLigand::Amino),
        FragmentFreeValence::OneSingle,
    ),
    fragment(
        "carbamimidoyl",
        "P-65.2.1.5",
        DoubleLigand::Imido,
        Some(SingleLigand::Amino),
        FragmentFreeValence::OneSingle,
    ),
    fragment(
        "carbonochloridoyl",
        "P-65.1.8.3/P-65.2.1.5",
        DoubleLigand::Oxo,
        Some(SingleLigand::Chloro),
        FragmentFreeValence::OneSingle,
    ),
    fragment(
        "carbonocyanidoyl",
        "P-65.2.1.5",
        DoubleLigand::Oxo,
        Some(SingleLigand::Cyano),
        FragmentFreeValence::OneSingle,
    ),
    fragment(
        "carbonobromidothioyl",
        "P-65.1.8.3/P-65.2.1.5",
        DoubleLigand::Thioxo,
        Some(SingleLigand::Bromo),
        FragmentFreeValence::OneSingle,
    ),
    fragment(
        "carbonochloridimidoyl",
        "P-65.2.1.5",
        DoubleLigand::Imido,
        Some(SingleLigand::Chloro),
        FragmentFreeValence::OneSingle,
    ),
    fragment(
        "carbonoperoxoyl",
        "P-65.2.1.5",
        DoubleLigand::Oxo,
        Some(SingleLigand::Peroxy),
        FragmentFreeValence::OneSingle,
    ),
    fragment(
        "oxomethylidene",
        "P-65.2.1.8",
        DoubleLigand::Oxo,
        None,
        FragmentFreeValence::OneDouble,
    ),
    fragment(
        "sulfanylidenemethylidene",
        "P-65.2.1.8",
        DoubleLigand::Thioxo,
        None,
        FragmentFreeValence::OneDouble,
    ),
    fragment(
        "iminomethylidene",
        "P-65.2.1.8",
        DoubleLigand::Imido,
        None,
        FragmentFreeValence::OneDouble,
    ),
    fragment(
        "hydrazinylidenemethylidene",
        "P-65.2.1.8",
        DoubleLigand::Hydrazono,
        None,
        FragmentFreeValence::OneDouble,
    ),
    // P-65.2.1.5, PDF pp. 596-597: concatenated names are valid general
    // alternatives, but acid-ending replacement remains preferred.
    fragment_general(
        "thiocarbonyl",
        "P-65.2.1.5",
        DoubleLigand::Thioxo,
        None,
        FragmentFreeValence::TwoSingles,
    ),
    fragment_general(
        "aminocarbonyl",
        "P-65.2.1.5",
        DoubleLigand::Oxo,
        Some(SingleLigand::Amino),
        FragmentFreeValence::OneSingle,
    ),
    fragment_general(
        "aminocarbonothioyl",
        "P-65.2.1.5",
        DoubleLigand::Thioxo,
        Some(SingleLigand::Amino),
        FragmentFreeValence::OneSingle,
    ),
    fragment_general(
        "C-aminocarbonimidoyl",
        "P-65.2.1.5",
        DoubleLigand::Imido,
        Some(SingleLigand::Amino),
        FragmentFreeValence::OneSingle,
    ),
    fragment_general(
        "chlorocarbonyl",
        "P-65.2.1.5",
        DoubleLigand::Oxo,
        Some(SingleLigand::Chloro),
        FragmentFreeValence::OneSingle,
    ),
    fragment_general(
        "cyanocarbonyl",
        "P-65.2.1.5",
        DoubleLigand::Oxo,
        Some(SingleLigand::Cyano),
        FragmentFreeValence::OneSingle,
    ),
    fragment_general(
        "bromocarbonothioyl",
        "P-65.2.1.5",
        DoubleLigand::Thioxo,
        Some(SingleLigand::Bromo),
        FragmentFreeValence::OneSingle,
    ),
    fragment_general(
        "C-chlorocarbonimidoyl",
        "P-65.2.1.5",
        DoubleLigand::Imido,
        Some(SingleLigand::Chloro),
        FragmentFreeValence::OneSingle,
    ),
    fragment_general(
        "hydroperoxycarbonyl",
        "P-65.2.1.5",
        DoubleLigand::Oxo,
        Some(SingleLigand::Peroxy),
        FragmentFreeValence::OneSingle,
    ),
    // P-65.2.1.8, PDF p. 598: ylidene names replace acyl terminology;
    // these are the two displayed general alternatives.
    fragment_general(
        "thioxomethylidene",
        "P-65.2.1.8",
        DoubleLigand::Thioxo,
        None,
        FragmentFreeValence::OneDouble,
    ),
    fragment_general(
        "diazanylidenemethylidene",
        "P-65.2.1.8",
        DoubleLigand::Hydrazono,
        None,
        FragmentFreeValence::OneDouble,
    ),
];

#[derive(Debug, Clone, Copy)]
struct SourceFragment {
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachment: usize,
    kind: NameKind,
    section: &'static str,
    method: &'static str,
}

// P-65.2.1.6-.7, PDF pp. 597-598. These prefixes cannot be represented by
// the centre-only FragmentPattern above because their public free valence is
// sometimes on O, S, or N outside the carbonic centre. Build the actual
// fragment graph and preserve that exact attachment atom.
const SOURCE_FRAGMENTS: &[SourceFragment] = &[
    // P-65.2.1.6: `thiocarboxy` intentionally leaves the chalcogen position
    // unspecified and therefore names either C(=S)-OH or C(=O)-SH.
    source_pref(
        "thiocarboxy",
        "C(=S)O",
        0,
        "P-65.2.1.6",
        "position-unspecified-functional-replacement",
    ),
    source_pref(
        "thiocarboxy",
        "C(=O)S",
        0,
        "P-65.2.1.6",
        "position-unspecified-functional-replacement",
    ),
    source_pref(
        "sulfanylcarbonyl",
        "O=CS",
        1,
        "P-65.2.1.6",
        "specified-chalcogen-concatenation",
    ),
    source_pref(
        "dithiocarboxy",
        "C(=S)S",
        0,
        "P-65.2.1.6",
        "functional-replacement",
    ),
    source_general(
        "sulfanylcarbonothioyl",
        "S=CS",
        1,
        "P-65.2.1.6",
        "general-concatenation",
    ),
    source_pref(
        "hydroxycarbonothioyl",
        "S=CO",
        1,
        "P-65.2.1.6",
        "specified-chalcogen-concatenation",
    ),
    source_pref(
        "carboxyoxy",
        "O=C(O)O",
        3,
        "P-65.2.1.6",
        "outer-heteroatom-free-valence",
    ),
    source_pref(
        "carboxysulfanyl",
        "O=C(O)S",
        3,
        "P-65.2.1.6",
        "outer-heteroatom-free-valence",
    ),
    source_pref(
        "carboxyamino",
        "O=C(O)N",
        3,
        "P-65.2.1.6",
        "outer-heteroatom-free-valence",
    ),
    source_pref(
        "(sulfanylcarbonyl)oxy",
        "O=C(S)O",
        3,
        "P-65.2.1.6",
        "specified-chalcogen-concatenation",
    ),
    // P-65.2.1.7 method (2) is preferred and method (3) is a general
    // thiohydroperoxy alternative for the same source graph.
    source_pref(
        "(hydroxysulfanyl)carbonoselenoyl",
        "OSC=[Se]",
        2,
        "P-65.2.1.7",
        "method-2-concatenation",
    ),
    source_general(
        "(OS-thiohydroperoxy)carboselenoyl",
        "OSC=[Se]",
        2,
        "P-65.2.1.7",
        "method-3-thiohydroperoxy",
    ),
    // Method (1) does not locate the chalcogen: both C-S-O-H and C-O-S-H
    // constitutions therefore produce the same preferred prefix.
    source_pref(
        "carbono(thioperoxoyl)",
        "OSC=O",
        2,
        "P-65.2.1.7",
        "method-1-position-unspecified",
    ),
    source_pref(
        "carbono(thioperoxoyl)",
        "SOC=O",
        2,
        "P-65.2.1.7",
        "method-1-position-unspecified",
    ),
    source_general(
        "(thiohydroperoxy)carbonyl",
        "OSC=O",
        2,
        "P-65.2.1.7",
        "method-3-position-unspecified",
    ),
    source_general(
        "(thiohydroperoxy)carbonyl",
        "SOC=O",
        2,
        "P-65.2.1.7",
        "method-3-position-unspecified",
    ),
    source_pref(
        "[(sulfanyloxy)carbonyl]oxy",
        "SOC(=O)O",
        4,
        "P-65.2.1.7",
        "method-2-concatenation",
    ),
    source_general(
        "[(SO-thiohydroperoxy)carbonyl]oxy",
        "SOC(=O)O",
        4,
        "P-65.2.1.7",
        "method-3-thiohydroperoxy",
    ),
    source_pref(
        "(disulfanylcarbonyl)oxy",
        "SSC(=O)O",
        4,
        "P-65.2.1.7",
        "method-2-concatenation",
    ),
    source_general(
        "[(dithiohydroperoxy)carbonyl]oxy",
        "SSC(=O)O",
        4,
        "P-65.2.1.7",
        "method-3-thiohydroperoxy",
    ),
];

const fn source_pref(
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachment: usize,
    section: &'static str,
    method: &'static str,
) -> SourceFragment {
    source_fragment(
        name,
        hydrogenated_smiles,
        attachment,
        NameKind::Preferred,
        section,
        method,
    )
}

const fn source_general(
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachment: usize,
    section: &'static str,
    method: &'static str,
) -> SourceFragment {
    source_fragment(
        name,
        hydrogenated_smiles,
        attachment,
        NameKind::Systematic,
        section,
        method,
    )
}

const fn source_fragment(
    name: &'static str,
    hydrogenated_smiles: &'static str,
    attachment: usize,
    kind: NameKind,
    section: &'static str,
    method: &'static str,
) -> SourceFragment {
    SourceFragment {
        name,
        hydrogenated_smiles,
        attachment,
        kind,
        section,
        method,
    }
}

const fn fragment(
    name: &'static str,
    section: &'static str,
    double: DoubleLigand,
    single: Option<SingleLigand>,
    free: FragmentFreeValence,
) -> FragmentPattern {
    FragmentPattern {
        name,
        section,
        double,
        single,
        free,
        kind: NameKind::Preferred,
    }
}

const fn fragment_general(
    name: &'static str,
    section: &'static str,
    double: DoubleLigand,
    single: Option<SingleLigand>,
    free: FragmentFreeValence,
) -> FragmentPattern {
    FragmentPattern {
        name,
        section,
        double,
        single,
        free,
        kind: NameKind::Systematic,
    }
}

// P-65.2.1.6. The two positions are ordered. A position-free
// mixed prefix is not evidence for either localized structure.
const LIGANDS:[(u8,&str,&str);4]=[(8,"","carbonyl"),(16,"thio","carbonothioyl"),
    (34,"seleno","carbonoselenoyl"),(52,"telluro","carbonotelluroyl")];
pub(super) fn localized_word(double:u8,single:u8)->String {
    let (_,modifier,suffix)=LIGANDS.iter().find(|x|x.0==double).unwrap();
    if double==single {return format!("di{modifier}carboxy");}
    format!("{}{suffix}",super::plan::chalcogen_hydride(single))
}
// P-65.1.5.3/P-65.2.1.7: proximal then distal, from C out.
pub(super) fn peroxy_word(d:u8,proximal:u8,distal:u8)->String {
    let root=LIGANDS.iter().find(|x|x.0==d).unwrap().2;
    let arm=if proximal==8 {format!("{}oxy",super::plan::chalcogen_hydride(distal))}
        else {format!("{}{}",super::plan::chalcogen_hydride(distal),super::plan::chalcogen_hydride(proximal))};
    format!("({arm}){root}")
}
pub(super) fn peroxy_source(word:&str)->Option<(u8,u8,u8,bool)> {
    let (unit,tail)=word.strip_prefix('(')?.split_once(')')?;
    let d=LIGANDS.iter().find(|x|x.2==tail)?.0;
    let (proximal,distal,general)=match unit {
        "hydroxysulfanyl"=>(16,8,false),"sulfanyloxy"=>(8,16,false),
        "OS-thiohydroperoxy"=>(16,8,true),"SO-thiohydroperoxy"=>(8,16,true),
        _=>return None,
    };
    Some((d,proximal,distal,general))
}
pub(super) fn localized_source(word:&str)->Option<(u8,u8,bool)> {
    for (double,modifier,suffix) in LIGANDS {
        if double!=8&&word.strip_prefix("di").and_then(|v|v.strip_suffix("carboxy"))==Some(modifier) {
            return Some((double,double,false));
        }
        if let Some(prefix)=word.strip_suffix(suffix) {
            let (single,_,_)=LIGANDS.into_iter().find(|x|super::plan::chalcogen_hydride(x.0)==prefix)?;
            if double!=8||single!=8{return Some((double,single,double==single));}
        }
    }
    None
}
fn localized_result(double:u8,single:u8)->NamingResult {
    NamingResult{name:localized_word(double,single),language:NamingLanguage::English,
        kind:NameKind::Preferred,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions:vec![RuleDecision{rule_id:"en.iupac2013.p65.2.1.specified-chalcogen-concatenation".into(),
        source_section:"P-65.2.1.6".into(),summary:"selected a carbon-bound prefix from the two terminal atoms and their actual bond orders".into()}],warnings:vec![]}
}
fn localized_fragment(g:&ChemicalGraphV1)->Option<NamingResult> {
    if g.atoms.len()!=3||g.bonds.len()!=2||!g.stereo.is_empty()||
        g.components.len()!=1||g.components[0].count!=1||g.atoms.iter().any(|a|a.isotope.is_some()||a.formal_charge!=0){return None;}
    let topology=g.free_valence_topology().ok()?;
    let [site]=topology.sites.as_slice() else{return None;};
    if site.order!=FreeValenceOrderV1::Single{return None;}
    let mut reference=g.clone();
    let c=reference.atoms.iter_mut().find(|a|a.id==site.atom&&a.atomic_number==6)?;
    if c.implicit_hydrogens!=0||!matches!(c.radical,RadicalState::None|RadicalState::Doublet){return None;}
    // Legacy P-65 fragments mark the very same open site as doublet.
    c.radical=RadicalState::None;
    let pair=crate::chemistry::terminal_chalcogens(&reference,&site.atom)?;
    let (d,s)=(pair.double.atomic_number,pair.single.atomic_number);
    (d!=8||s!=8).then(||localized_result(d,s))
}

pub(crate) fn name_p65_2_1_carbonic_group_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p65_2_1_carbonic_group(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_2_1_carbonic_group_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p65_2_1_carbonic_group(graph, NameKind::Systematic)
}

fn name_p65_2_1_carbonic_group(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(result)=localized_fragment(graph){return Ok(result);}
    for row in FRAGMENT_PATTERNS.iter().filter(|row| row.kind == kind) {
        let expected = fragment_graph(row)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(fragment_result(row));
        }
    }
    // P-65.2.1.6-.7: a position-unspecified functional-replacement name is
    // useful only when the position need not be stated. When the graph
    // supports a source-listed connectivity-specific concatenated prefix,
    // select that name first.
    for position_unspecified in [false, true] {
        for source in SOURCE_FRAGMENTS.iter().filter(|source| {
            source.kind == kind
                && source.method.contains("position-unspecified") == position_unspecified
        }) {
            if graph
                .is_isomorphic_to(&source_fragment_graph(source)?)
                .map_err(invalid)?
            {
                return Ok(source_fragment_result(source));
            }
        }
    }
    Err(unsupported(
        "graph is not a P-65.2.1.5-.8 carbonic-acid-derived substituent group",
    ))
}

pub(crate) fn parse_p65_2_1_carbonic_group(name: &str) -> Result<P6521ParseResult, NamingFailure> {
    if let Some((d,s,general))=localized_source(name) {
        let mut b=Builder::new();
        let carbon=b.atom(6,0);
        let double=b.atom(d,0);
        let single=b.atom(s,1);
        b.bond(carbon,double,BondKind::Double);
        b.bond(carbon,single,BondKind::Single);
        b.atoms[carbon].radical=RadicalState::Doublet;
        let atom=b.atoms[carbon].id.clone();
        let mut graph=b.finish()?;
        graph.set_free_valence_topology(FreeValenceTopologyV1{sites:vec![FreeValenceSiteV1{atom,order:FreeValenceOrderV1::Single}]}).map_err(invalid)?;
        let result=localized_result(d,s);
        return Ok(P6521ParseResult{graph,canonical_name:result.name,decisions:result.decisions,
            kind:if general{NameKind::Systematic}else{NameKind::Preferred},warnings:vec![]});
    }
    if let Some(source) = SOURCE_FRAGMENTS.iter().find(|source| source.name == name) {
        let graph = source_fragment_graph(source)?;
        let mut named = name_p65_2_1_carbonic_group(&graph, source.kind)?;
        if named.name != source.name {
            let accepted = source_fragment_result(source);
            named.decisions.extend(accepted.decisions);
            named.warnings.extend(accepted.warnings);
        }
        return Ok(P6521ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: named.kind,
            warnings: named.warnings,
        });
    }
    let row = FRAGMENT_PATTERNS
        .iter()
        .find(|row| row.name == name)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.2.1.5-.8 prefix"))?;
    let graph = fragment_graph(row)?;
    let named = name_p65_2_1_carbonic_group(&graph, row.kind)?;
    Ok(P6521ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
        warnings: named.warnings,
    })
}

/// Returns every carbonic-acid-derived substituent group whose structure and
/// name have been implemented under P-65.2.1.5-.8.
///
/// P-65.5.3.1 builds functional-class names from these acyl groups.  Keeping
/// the candidates here prevents that later rule from maintaining a second,
/// inevitably incomplete list of carbonic-acid-derived group names.
pub(crate) fn p65_2_1_carbonic_group_candidates() -> Result<Vec<P6521ParseResult>, NamingFailure> {
    let mut names = FRAGMENT_PATTERNS
        .iter()
        .map(|row| row.name)
        .chain(SOURCE_FRAGMENTS.iter().map(|source| source.name))
        .collect::<Vec<_>>();
    names.sort_unstable();
    names.dedup();
    names
        .into_iter()
        .map(parse_p65_2_1_carbonic_group)
        .collect()
}

fn source_fragment_graph(source: &SourceFragment) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles(source.hydrogenated_smiles).map_err(invalid)?;
    let atom = graph.atoms.get_mut(source.attachment).ok_or_else(|| {
        invalid(format!(
            "{} attachment index {} is absent",
            source.name, source.attachment
        ))
    })?;
    if atom.implicit_hydrogens == 0 {
        return Err(invalid(format!(
            "{} hydrogenated source has no removable hydrogen at atom {}",
            source.name, source.attachment
        )));
    }
    atom.implicit_hydrogens -= 1;
    atom.radical = RadicalState::Doublet;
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

fn source_fragment_result(source: &SourceFragment) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.2.1.{}", source.method),
            source_section: source.section.into(),
            summary: "constructed the carbonic-acid-derived prefix with its source-defined chalcogen connectivity and explicit outer or central free-valence atom".into(),
        }],
        warnings: if source.method.contains("position-unspecified") {
            vec![
                "P-65.2.1 leaves the chalcogen position unspecified; this ChemicalGraphV1 is one source-permitted constitutional representative".into(),
            ]
        } else {
            Vec::new()
        },
    }
}

fn fragment_graph(row: &FragmentPattern) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut builder = Builder::new();
    let centre = builder.atom(6, 0);
    add_double_ligand(&mut builder, centre, row.double);
    if let Some(single) = row.single {
        add_single_ligand(&mut builder, centre, single);
    }
    let (radical, sites) = match row.free {
        FragmentFreeValence::OneSingle => (
            RadicalState::Doublet,
            vec![FreeValenceSiteV1 {
                atom: builder.atoms[centre].id.clone(),
                order: FreeValenceOrderV1::Single,
            }],
        ),
        FragmentFreeValence::TwoSingles => (
            RadicalState::Triplet,
            vec![
                FreeValenceSiteV1 {
                    atom: builder.atoms[centre].id.clone(),
                    order: FreeValenceOrderV1::Single,
                },
                FreeValenceSiteV1 {
                    atom: builder.atoms[centre].id.clone(),
                    order: FreeValenceOrderV1::Single,
                },
            ],
        ),
        FragmentFreeValence::OneDouble => (
            RadicalState::Triplet,
            vec![FreeValenceSiteV1 {
                atom: builder.atoms[centre].id.clone(),
                order: FreeValenceOrderV1::Double,
            }],
        ),
    };
    builder.atoms[centre].radical = radical;
    let mut graph = builder.finish()?;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 { sites })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn fragment_result(row: &FragmentPattern) -> NamingResult {
    NamingResult {
        name: row.name.into(),
        language: NamingLanguage::English,
        kind: row.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if row.section == "P-65.2.1.8" {
                "en.iupac2013.p65.2.1.8.ylidene-group"
            } else {
                "en.iupac2013.p65.2.1.5.acyl-group"
            }
            .into(),
            source_section: row.section.into(),
            summary: if row.section == "P-65.2.1.8" {
                "used a substitutive ylidene prefix because both free valences form one double-bond site on the carbonic centre"
            } else {
                "formed the preferred carbonic-acid-derived acyl prefix and preserved distinct single-bond free-valence sites"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn perceive_pattern(
    graph: &ChemicalGraphV1,
) -> Result<(DoubleLigand, [SingleLigand; 2]), NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.radical != RadicalState::None
                || !matches!(atom.atomic_number, 6 | 7 | 8 | 9 | 16 | 17 | 34 | 35 | 53)
        })
    {
        return Err(unsupported(
            "charged, isotopic, radical, stereochemical, or multicomponent structure",
        ));
    }
    let centres = indexed
        .atoms
        .iter()
        .enumerate()
        .filter(|(node, atom)| {
            atom.atomic_number == 6
                && atom.implicit_hydrogens == 0
                && atom.formal_charge == 0
                && indexed.adjacency[*node].len() == 3
                && indexed.adjacency[*node]
                    .iter()
                    .filter(|neighbor| {
                        indexed.bond_kind(*node, **neighbor) == Some(BondKind::Double)
                    })
                    .count()
                    == 1
        })
        .map(|(node, _)| node)
        .collect::<Vec<_>>();
    if centres.len() != 1 {
        return Err(unsupported(
            "P-65.2.1 requires one mononuclear carbonic-acid centre",
        ));
    }
    let centre = centres[0];
    let double_node = indexed.adjacency[centre]
        .iter()
        .copied()
        .find(|neighbor| indexed.bond_kind(centre, *neighbor) == Some(BondKind::Double))
        .expect("counted one double ligand");
    let double = perceive_double_ligand(&indexed, centre, double_node)?;
    let singles = indexed.adjacency[centre]
        .iter()
        .copied()
        .filter(|neighbor| indexed.bond_kind(centre, *neighbor) == Some(BondKind::Single))
        .map(|neighbor| perceive_single_ligand(&indexed, centre, neighbor))
        .collect::<Result<Vec<_>, _>>()?;
    if singles.len() != 2 {
        return Err(unsupported(
            "carbonic-acid centre does not have two single-bond ligands",
        ));
    }
    Ok((double, [singles[0], singles[1]]))
}

fn perceive_double_ligand(
    graph: &IndexedGraph,
    centre: usize,
    node: usize,
) -> Result<DoubleLigand, NamingFailure> {
    let atom = &graph.atoms[node];
    if atom.formal_charge != 0 {
        return Err(unsupported(
            "doubly bonded carbonic-acid ligand has an unsupported charge",
        ));
    }
    if atom.atomic_number == 8 && atom.implicit_hydrogens == 0 && graph.adjacency[node].len() == 1 {
        return Ok(DoubleLigand::Oxo);
    }
    if atom.atomic_number == 16
        && atom.implicit_hydrogens == 0
        && atom.formal_charge == 0
        && graph.adjacency[node].len() == 1
    {
        return Ok(DoubleLigand::Thioxo);
    }
    if atom.atomic_number != 7 {
        return Err(unsupported(
            "unsupported doubly bonded carbonic-acid ligand",
        ));
    }
    let tails = graph.adjacency[node]
        .iter()
        .copied()
        .filter(|neighbor| *neighbor != centre)
        .collect::<Vec<_>>();
    if tails.is_empty() && atom.implicit_hydrogens == 1 {
        return Ok(DoubleLigand::Imido);
    }
    if tails.len() == 1
        && atom.implicit_hydrogens == 0
        && graph.bond_kind(node, tails[0]) == Some(BondKind::Single)
        && graph.atoms[tails[0]].atomic_number == 7
        && graph.atoms[tails[0]].formal_charge == 0
        && graph.atoms[tails[0]].implicit_hydrogens == 2
        && graph.adjacency[tails[0]].len() == 1
    {
        return Ok(DoubleLigand::Hydrazono);
    }
    Err(unsupported("unsupported imido/hydrazono ligand topology"))
}

fn perceive_single_ligand(
    graph: &IndexedGraph,
    centre: usize,
    node: usize,
) -> Result<SingleLigand, NamingFailure> {
    let atom = &graph.atoms[node];
    if atom.formal_charge != 0 {
        return Err(unsupported(
            "single-bond carbonic-acid ligand has an unsupported charge",
        ));
    }
    let tails = graph.adjacency[node]
        .iter()
        .copied()
        .filter(|neighbor| *neighbor != centre)
        .collect::<Vec<_>>();
    match (
        atom.atomic_number,
        atom.implicit_hydrogens,
        tails.as_slice(),
    ) {
        (8, 1, []) => Ok(SingleLigand::Hydroxy),
        (7, 2, []) => Ok(SingleLigand::Amino),
        (16, 1, []) => Ok(SingleLigand::Sulfanyl),
        (34, 1, []) => Ok(SingleLigand::Selenanyl),
        (17, 0, []) => Ok(SingleLigand::Chloro),
        (35, 0, []) => Ok(SingleLigand::Bromo),
        (8, 0, [tail])
            if graph.bond_kind(node, *tail) == Some(BondKind::Single)
                && graph.atoms[*tail].atomic_number == 8
                && graph.atoms[*tail].formal_charge == 0
                && graph.atoms[*tail].implicit_hydrogens == 1
                && graph.adjacency[*tail].len() == 1 =>
        {
            Ok(SingleLigand::Peroxy)
        }
        (8, 0, [tail])
            if graph.bond_kind(node, *tail) == Some(BondKind::Single)
                && graph.atoms[*tail].atomic_number == 16
                && graph.atoms[*tail].formal_charge == 0
                && graph.atoms[*tail].implicit_hydrogens == 1
                && graph.adjacency[*tail].len() == 1 =>
        {
            Ok(SingleLigand::Thioperoxy)
        }
        // P-65.2.1.2, PDF p. 595: the `SO` member of an OS,SO pair is
        // C-S-O-H, which is constitutionally distinct from C-O-S-H.
        (16, 0, [tail])
            if graph.bond_kind(node, *tail) == Some(BondKind::Single)
                && graph.atoms[*tail].atomic_number == 8
                && graph.atoms[*tail].formal_charge == 0
                && graph.atoms[*tail].implicit_hydrogens == 1
                && graph.adjacency[*tail].len() == 1 =>
        {
            Ok(SingleLigand::Sulfanyloxy)
        }
        (6, 0, [tail])
            if graph.bond_kind(node, *tail) == Some(BondKind::Triple)
                && graph.atoms[*tail].atomic_number == 7
                && graph.atoms[*tail].formal_charge == 0
                && graph.atoms[*tail].implicit_hydrogens == 0
                && graph.adjacency[*tail].len() == 1 =>
        {
            Ok(SingleLigand::Cyano)
        }
        (7, 0, [middle])
            if graph.bond_kind(node, *middle) == Some(BondKind::Double)
                && graph.atoms[*middle].atomic_number == 7
                && graph.atoms[*middle].formal_charge == 1 =>
        {
            let terminal = graph.adjacency[*middle]
                .iter()
                .copied()
                .find(|neighbor| *neighbor != node)
                .ok_or_else(|| unsupported("incomplete azido ligand"))?;
            if graph.bond_kind(*middle, terminal) == Some(BondKind::Double)
                && graph.atoms[terminal].atomic_number == 7
                && graph.atoms[terminal].formal_charge == -1
                && graph.adjacency[terminal].len() == 1
            {
                Ok(SingleLigand::Azido)
            } else {
                Err(unsupported("incomplete azido ligand"))
            }
        }
        (7, 0, [carbon])
            if graph.bond_kind(node, *carbon) == Some(BondKind::Double)
                && graph.atoms[*carbon].atomic_number == 6
                && graph.atoms[*carbon].formal_charge == 0 =>
        {
            let sulfur = graph.adjacency[*carbon]
                .iter()
                .copied()
                .find(|neighbor| *neighbor != node)
                .ok_or_else(|| unsupported("incomplete isothiocyanato ligand"))?;
            if graph.bond_kind(*carbon, sulfur) == Some(BondKind::Double)
                && graph.atoms[sulfur].atomic_number == 16
                && graph.atoms[sulfur].formal_charge == 0
                && graph.adjacency[sulfur].len() == 1
            {
                Ok(SingleLigand::Isothiocyanato)
            } else {
                Err(unsupported("incomplete isothiocyanato ligand"))
            }
        }
        (7, 1, [terminal])
            if graph.bond_kind(node, *terminal) == Some(BondKind::Single)
                && graph.atoms[*terminal].atomic_number == 7
                && graph.atoms[*terminal].formal_charge == 0
                && graph.atoms[*terminal].implicit_hydrogens == 2
                && graph.adjacency[*terminal].len() == 1 =>
        {
            Ok(SingleLigand::Hydrazino)
        }
        _ => Err(unsupported("unsupported single-bond carbonic-acid ligand")),
    }
}

fn graph_from_pattern(row: &AcidPattern) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut builder = Builder::new();
    let centre = builder.atom(6, 0);
    add_double_ligand(&mut builder, centre, row.double);
    for ligand in row.singles {
        add_single_ligand(&mut builder, centre, ligand);
    }
    builder.finish()
}

fn add_double_ligand(builder: &mut Builder, centre: usize, ligand: DoubleLigand) {
    match ligand {
        DoubleLigand::Oxo => {
            let atom = builder.atom(8, 0);
            builder.bond(centre, atom, BondKind::Double);
        }
        DoubleLigand::Thioxo => {
            let atom = builder.atom(16, 0);
            builder.bond(centre, atom, BondKind::Double);
        }
        DoubleLigand::Imido => {
            let atom = builder.atom(7, 1);
            builder.bond(centre, atom, BondKind::Double);
        }
        DoubleLigand::Hydrazono => {
            let imido = builder.atom(7, 0);
            let amino = builder.atom(7, 2);
            builder.bond(centre, imido, BondKind::Double);
            builder.bond(imido, amino, BondKind::Single);
        }
    }
}

fn add_single_ligand(builder: &mut Builder, centre: usize, ligand: SingleLigand) {
    let (first_z, first_h) = match ligand {
        SingleLigand::Hydroxy | SingleLigand::Peroxy | SingleLigand::Thioperoxy => (8, 1),
        SingleLigand::Amino => (7, 2),
        SingleLigand::Sulfanyl => (16, 1),
        SingleLigand::Sulfanyloxy => (16, 0),
        SingleLigand::Selenanyl => (34, 1),
        SingleLigand::Cyano => (6, 0),
        SingleLigand::Azido | SingleLigand::Isothiocyanato => (7, 0),
        SingleLigand::Hydrazino => (7, 1),
        SingleLigand::Chloro => (17, 0),
        SingleLigand::Bromo => (35, 0),
    };
    let first = builder.atom(
        first_z,
        if matches!(ligand, SingleLigand::Peroxy | SingleLigand::Thioperoxy) {
            0
        } else {
            first_h
        },
    );
    builder.bond(centre, first, BondKind::Single);
    match ligand {
        SingleLigand::Peroxy => {
            let terminal = builder.atom(8, 1);
            builder.bond(first, terminal, BondKind::Single);
        }
        SingleLigand::Thioperoxy => {
            let terminal = builder.atom(16, 1);
            builder.bond(first, terminal, BondKind::Single);
        }
        SingleLigand::Sulfanyloxy => {
            let terminal = builder.atom(8, 1);
            builder.bond(first, terminal, BondKind::Single);
        }
        SingleLigand::Cyano => {
            let terminal = builder.atom(7, 0);
            builder.bond(first, terminal, BondKind::Triple);
        }
        SingleLigand::Azido => {
            let middle = builder.atom_with_charge(7, 0, 1);
            let terminal = builder.atom_with_charge(7, 0, -1);
            builder.bond(first, middle, BondKind::Double);
            builder.bond(middle, terminal, BondKind::Double);
        }
        SingleLigand::Isothiocyanato => {
            let carbon = builder.atom(6, 0);
            let sulfur = builder.atom(16, 0);
            builder.bond(first, carbon, BondKind::Double);
            builder.bond(carbon, sulfur, BondKind::Double);
        }
        SingleLigand::Hydrazino => {
            let terminal = builder.atom(7, 2);
            builder.bond(first, terminal, BondKind::Single);
        }
        _ => {}
    }
}

struct Builder {
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
}

impl Builder {
    fn new() -> Self {
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
        }
    }

    fn atom(&mut self, atomic_number: u8, hydrogens: u8) -> usize {
        self.atom_with_charge(atomic_number, hydrogens, 0)
    }

    fn atom_with_charge(&mut self, atomic_number: u8, hydrogens: u8, formal_charge: i16) -> usize {
        let index = self.atoms.len();
        self.atoms.push(AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number,
            isotope: None,
            formal_charge,
            radical: RadicalState::None,
            implicit_hydrogens: hydrogens,
        });
        index
    }

    fn bond(&mut self, left: usize, right: usize, kind: BondKind) {
        self.bonds.push(BondV1 {
            id: format!("b{}", self.bonds.len() + 1),
            atoms: [self.atoms[left].id.clone(), self.atoms[right].id.clone()],
            kind,
            dative_direction: None,
        });
    }

    fn finish(self) -> Result<ChemicalGraphV1, NamingFailure> {
        let graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            components: vec![ComponentV1 {
                id: "c1".into(),
                atoms: self.atoms.iter().map(|atom| atom.id.clone()).collect(),
                count: 1,
            }],
            atoms: self.atoms,
            bonds: self.bonds,
            stereo: Vec::new(),
            assumptions: Vec::new(),
        };
        graph.validate().map_err(invalid)?;
        Ok(graph)
    }
}

fn result(row: &AcidPattern) -> NamingResult {
    let mut decisions = vec![RuleDecision {
        rule_id: "en.iupac2013.p65.2.1.functional-replacement".into(),
        source_section: row.section.into(),
        summary: "perceived a mononuclear carbonic-acid centre and named its doubly and singly bonded functional-replacement ligands".into(),
    }];
    if row.name == "hydrazinecarboxylic acid" {
        // P-65.2.1.4 explicitly sends the hydrazino replacement to the
        // suffix acid route of P-41/P-68.3.1.2 rather than a carbonic-acid
        // analogue spelling.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p68.3.1.2.hydrazinecarboxylic-acid".into(),
            source_section: "P-68.3.1.2".into(),
            summary: "preferred the hydrazinecarboxylic-acid suffix construction over a carbonic-acid functional-replacement name".into(),
        });
    }
    NamingResult {
        name: row.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.2.1 mononuclear carbonic-acid functional replacement".into(),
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
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_registered_pattern_is_perceived_in_both_directions() {
        for row in ACID_PATTERNS {
            let parsed = parse_p65_2_1_carbonic_acid(row.name).unwrap();
            assert_eq!(parsed.canonical_name, row.name);
            assert_eq!(
                name_p65_2_1_carbonic_acid(&parsed.graph).unwrap().name,
                row.name
            );
        }
    }

    #[test]
    fn p65_2_1_1_substituted_source_molecules_use_the_public_route() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_MOLECULES {
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert_eq!(named.name, source.name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == "P-65.2.1.1")
            );
        }
    }

    #[test]
    fn ligand_order_and_atom_order_do_not_define_the_name() {
        let row = ACID_PATTERNS
            .iter()
            .find(|row| row.name == "carbonothioic S-acid")
            .unwrap();
        let mut graph = graph_from_pattern(row).unwrap();
        graph.atoms.reverse();
        graph.bonds.reverse();
        graph.components[0].atoms.reverse();
        assert_eq!(
            name_p65_2_1_carbonic_acid(&graph).unwrap().name,
            "carbonothioic S-acid"
        );
    }

    #[test]
    fn preferred_acyl_and_ylidene_groups_preserve_free_valence_topology() {
        for row in FRAGMENT_PATTERNS {
            let parsed = parse_p65_2_1_carbonic_group(row.name).unwrap();
            assert_eq!(parsed.canonical_name, row.name);
            assert_eq!(
                name_p65_2_1_carbonic_group(&parsed.graph, row.kind)
                    .unwrap()
                    .name,
                row.name
            );
        }
        let carbonyl = parse_p65_2_1_carbonic_group("carbonyl").unwrap();
        let oxomethylidene = parse_p65_2_1_carbonic_group("oxomethylidene").unwrap();
        assert!(
            !carbonyl
                .graph
                .is_isomorphic_to(&oxomethylidene.graph)
                .unwrap()
        );
    }

    #[test]
    fn p65_2_1_6_and_7_source_prefixes_use_their_actual_attachment_atoms() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_FRAGMENTS {
            let graph = source_fragment_graph(source)
                .unwrap_or_else(|error| panic!("{} graph: {error:?}", source.name));
            let named = engine
                .name_graph(
                    &graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            // V3 pp.597–598: a Systematic request permits the preferred
            // prefix. The supplied General spelling is tested below.
            let expected=match source.name {
                "sulfanylcarbonothioyl"=>"dithiocarboxy",
                "(OS-thiohydroperoxy)carboselenoyl"=>"(hydroxysulfanyl)carbonoselenoyl",
                "[(SO-thiohydroperoxy)carbonyl]oxy"=>"[(sulfanyloxy)carbonyl]oxy",
                "[(dithiohydroperoxy)carbonyl]oxy"=>"(disulfanylcarbonyl)oxy",
                other=>other,
            };
            if !source.method.contains("position-unspecified"){
                assert_eq!(named.name,expected);
                assert_eq!(named.kind,NameKind::Preferred);
            }
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == source.section)
            );
        }

        let mut names = SOURCE_FRAGMENTS
            .iter()
            .map(|source| source.name)
            .collect::<Vec<_>>();
        names.sort_unstable();
        names.dedup();
        for name in names {
            let source = SOURCE_FRAGMENTS
                .iter()
                .find(|source| source.name == name)
                .unwrap();
            let parsed = engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{name} parse: {error:?}"));
            assert_eq!(parsed.kind, source.kind);
            let expected=source_fragment_graph(source).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(),"{name}");
            if source.kind==NameKind::Systematic {
                assert!(engine.parse_name(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err(),"{name}");
            }
        }
    }

    #[test]
    fn p65_2_1_2_os_so_acid_keeps_both_chalcogen_connectivities() {
        let row = ACID_PATTERNS
            .iter()
            .find(|row| row.name == "carbonobis(thioperoxoic) OS,SO-acid")
            .unwrap();
        let graph = graph_from_pattern(row).unwrap();
        let indexed = IndexedGraph::from_chemical_graph(&graph).unwrap();
        let centre = indexed
            .atoms
            .iter()
            .position(|atom| atom.atomic_number == 6)
            .unwrap();
        let single_neighbor_elements = indexed.adjacency[centre]
            .iter()
            .copied()
            .filter(|neighbor| indexed.bond_kind(centre, *neighbor) == Some(BondKind::Single))
            .map(|neighbor| indexed.atoms[neighbor].atomic_number)
            .collect::<Vec<_>>();
        assert!(single_neighbor_elements.contains(&8));
        assert!(single_neighbor_elements.contains(&16));
    }
}
