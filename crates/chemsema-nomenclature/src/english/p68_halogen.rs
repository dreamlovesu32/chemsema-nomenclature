use super::p67_polyacid_derivatives::GraphBuilder;
use super::p67_prefixes::{name_p67_1_4_acid_prefix, parse_p67_1_4_acid_prefix};
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P685ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    graph: GraphSpec,
    section: &'static str,
    kind: NameKind,
}

#[derive(Clone, Copy)]
enum GraphSpec {
    Smiles(&'static str),
    Acid { z: u8, oxo: u8 },
    OxoPrefix { z: u8, oxo: u8 },
    IodanylPrefix(IodanylPrefix),
    P61HypervalentIodine,
}

#[derive(Clone, Copy)]
enum IodanylPrefix {
    BisAcetyloxy,
    Dihydroxy,
}

const SPECS: &[Spec] = &[
    // P-68.5.0, PDF pp. 773-774: halogens appear as substitutive
    // prefixes, functional-class names, or functional-replacement
    // components according to the owning earlier sections.
    pin("chloromethane", smiles("CCl"), "P-68.5.0"),
    general("methyl chloride", smiles("CCl"), "P-68.5.0"),
    pin("chlorosylbenzene", smiles("O=[Cl]c1ccccc1"), "P-68.5.0"),
    pin("propanoyl bromide", smiles("CCC(=O)Br"), "P-68.5.0"),
    general("propionyl bromide", smiles("CCC(=O)Br"), "P-68.5.0"),
    pin(
        "ethanesulfonyl chloride",
        smiles("CCS(=O)(=O)Cl"),
        "P-68.5.0",
    ),
    pin(
        "phenylphosphonic dichloride",
        smiles("O=P(Cl)(Cl)c1ccccc1"),
        "P-68.5.0",
    ),
    pin("dichloro(methyl)borane", smiles("CB(Cl)Cl"), "P-68.5.0"),
    pin(
        "ethyl methylphosphonochloridothioite",
        smiles("CP(Cl)SCC"),
        "P-68.5.0",
    ),
    // P-68.5.1, PDF p. 774: cyclic and acyclic halogen parent
    // hydrides with nonstandard bonding numbers require λ descriptors.
    pin(
        "phenyl-λ3-iodanediol",
        GraphSpec::P61HypervalentIodine,
        "P-68.5.1",
    ),
    pin(
        "dichloro(methyl)-λ3-iodane",
        smiles("C[I](Cl)Cl"),
        "P-68.5.1",
    ),
    pin(
        "bis(acetyloxy)-λ3-iodanyl",
        GraphSpec::IodanylPrefix(IodanylPrefix::BisAcetyloxy),
        "P-68.5.1",
    ),
    pin(
        "dihydroxy-λ3-iodanyl",
        GraphSpec::IodanylPrefix(IodanylPrefix::Dihydroxy),
        "P-68.5.1",
    ),
    pin(
        "1-methoxy-1λ3,2-benziodoxol-3(1H)-one",
        smiles("CO[I]1OC(=O)c2ccccc21"),
        "P-68.5.1",
    ),
    pin("1H-1λ3-chlorole", smiles("[ClH]1C=CC=C1"), "P-68.5.1"),
    pin("1λ3-bromirane", smiles("[BrH]1CC1"), "P-68.5.1"),
    pin("1H-1λ3-benziodole", smiles("[IH]1C=Cc2ccccc21"), "P-68.5.1"),
    // P-68.5.2, PDF p. 774 refers halogen acids back to P-67.1.1. The
    // specific closed table there governs this general cross-reference:
    // fluoric and fluorous acid occur only as derivative parents in
    // P-67.1.2.2, so they must not become selectable complete acids here.
    acid("hypofluorous acid", 9, 0),
    acid("perfluoric acid", 9, 3),
    acid("hypochlorous acid", 17, 0),
    acid("chlorous acid", 17, 1),
    acid("chloric acid", 17, 2),
    acid("perchloric acid", 17, 3),
    acid("hypobromous acid", 35, 0),
    acid("bromous acid", 35, 1),
    acid("bromic acid", 35, 2),
    acid("perbromic acid", 35, 3),
    acid("hypoiodous acid", 53, 0),
    acid("iodous acid", 53, 1),
    acid("iodic acid", 53, 2),
    acid("periodic acid", 53, 3),
    pin("methyl chlorite", smiles("CO[Cl]=O"), "P-68.5.2"),
    pin(
        "benzoic hypochlorous anhydride",
        smiles("O=C(OCl)c1ccccc1"),
        "P-68.5.2",
    ),
    prefix("chlorosyl", 17, 1),
    prefix("bromyl", 35, 2),
    prefix("periodyl", 53, 3),
    // P-68.5.3, PDF pp. 774-775: P-41 class seniority makes the
    // halogen-acid amide the PIN over an N-halo amine description.
    pin("methylbromic amide", smiles("CN[Br](=O)=O"), "P-68.5.3"),
    general("N-bromylmethanamine", smiles("CN[Br](=O)=O"), "P-68.5.3"),
    pin("ethylhypochlorous amide", smiles("CCNCl"), "P-68.5.3"),
    general("N-chloroethanamine", smiles("CCNCl"), "P-68.5.3"),
];

const REJECTED: &[&str] = &[
    "diacetoxyiodo",
    "ethyl methanephosphonochloridothioite",
    // P-67.1.2.2 derivative-only parents, not free P-68.5.2 acids.
    "fluoric acid",
    "fluorous acid",
];

pub fn p68_5_source_names(kind: NameKind) -> Vec<&'static str> {
    SPECS
        .iter()
        .filter(|spec| spec.kind == kind)
        .map(|spec| spec.name)
        .collect()
}

pub fn p68_5_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub fn name_p68_5_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub fn name_p68_5_systematic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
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
    if kind == NameKind::Preferred {
        // P-68.5.2, PDF p. 774, does not define a second vocabulary for
        // substituent groups of halogen acids.  It explicitly sends this
        // operation to P-67.1.4.5.  Run that compositional rule here after
        // verifying that the free-valence centre is a halogen; this covers
        // the complete F/Cl/Br/I and O/S/Se/Te matrix supported by P-67,
        // rather than treating the three printed examples as a closed list.
        if is_halogen_acid_prefix_graph(graph) {
            if let Ok(name) = name_p67_1_4_acid_prefix(graph) {
                return Ok(p6852_prefix_result(name));
            }
        }
        for candidate in p68_5_3_halogen_amide_candidates() {
            if graph == &candidate.graph
                || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
            {
                return Ok(p6853_generated_result(&candidate));
            }
        }
    }
    Err(unsupported("not a graph-backed P-68.5 halogen structure"))
}

pub fn parse_p68_5(name: &str) -> Result<P685ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-68.5 name is empty or has outer whitespace"));
    }
    if REJECTED.contains(&name) {
        return Err(invalid(format!("P-68.5 explicitly rejects `{name}`")));
    }
    if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        let graph = spec_graph(spec)?;
        let named = name_by_kind(&graph, spec.kind)?;
        return Ok(P685ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: spec.kind,
        });
    }
    // P-68.5.2 -> P-67.1.4.5: the inverse must use the same earlier-section
    // parser as graph-to-name.  Filtering the reconstructed graph prevents
    // unrelated P-67 acid-derived prefixes from leaking into P-68.5.
    if let Ok(graph) = parse_p67_1_4_acid_prefix(name) {
        if is_halogen_acid_prefix_graph(&graph) {
            let named = p6852_prefix_result(name_p67_1_4_acid_prefix(&graph)?);
            return Ok(P685ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind: NameKind::Preferred,
            });
        }
    }
    let candidate = p68_5_3_halogen_amide_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name)
        .ok_or_else(|| unsupported("not a P-68.5 source or generated name"))?;
    let named = p6853_generated_result(&candidate);
    Ok(P685ParseResult {
        graph: candidate.graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Preferred,
    })
}

fn is_halogen_acid_prefix_graph(graph: &ChemicalGraphV1) -> bool {
    let Ok(topology) = graph.free_valence_topology() else {
        return false;
    };
    topology.sites.len() == 1
        && topology.sites[0].order == FreeValenceOrderV1::Single
        && graph.atoms.iter().any(|atom| {
            atom.id == topology.sites[0].atom && matches!(atom.atomic_number, 9 | 17 | 35 | 53)
        })
}

fn p6852_prefix_result(name: String) -> NamingResult {
    NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-68.5.2".into(),
                source_section: "P-68.5.2".into(),
                summary: "recognized a substituent group derived from a halogen acid and followed the compulsory earlier-section route".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-67.1.4.5".into(),
                source_section: "P-67.1.4.5".into(),
                summary: "composed the halogen-acid prefix from its halogen centre, oxidation level, and chalcogen replacement pattern".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

struct P6853GeneratedAmide {
    name: String,
    graph: ChemicalGraphV1,
}

fn p68_5_3_halogen_amide_candidates() -> Vec<P6853GeneratedAmide> {
    // P-68.5.3, PDF pp. 774-775: P-41 seniority makes the halogen-acid amide
    // the PIN rather than an N-haloamine name. Generate every halogen-acid
    // parent admitted by P-67.1.1 with normal C1-C4 N-alkyl groups.
    const ALKYL: &[(&str, u8)] = &[("methyl", 1), ("ethyl", 2), ("propyl", 3), ("butyl", 4)];
    const ACIDS: &[(u8, usize, &str)] = &[
        // Fluorine has only these retained terminal members; `fluorous` and
        // `fluoric` are derivative-only stems and are not invented here.
        (9, 0, "hypofluorous"),
        (9, 3, "perfluoric"),
        (17, 0, "hypochlorous"),
        (17, 1, "chlorous"),
        (17, 2, "chloric"),
        (17, 3, "perchloric"),
        (35, 0, "hypobromous"),
        (35, 1, "bromous"),
        (35, 2, "bromic"),
        (35, 3, "perbromic"),
        (53, 0, "hypoiodous"),
        (53, 1, "iodous"),
        (53, 2, "iodic"),
        (53, 3, "periodic"),
    ];
    let mut candidates = Vec::new();
    for &(alkyl_name, carbons) in ALKYL {
        for &(halogen_atomic_number, oxo_count, acid_stem) in ACIDS {
            candidates.push(P6853GeneratedAmide {
                name: format!("{alkyl_name}{acid_stem} amide"),
                graph: p68_5_3_halogen_amide_graph(halogen_atomic_number, oxo_count, carbons),
            });
        }
    }
    candidates
}

fn p68_5_3_halogen_amide_graph(
    halogen_atomic_number: u8,
    oxo_count: usize,
    carbons: u8,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let halogen = builder.add_atom(halogen_atomic_number, 0, 0, "halogen");
    for index in 0..oxo_count {
        let oxygen = builder.add_atom(8, 0, 0, &format!("oxo-{index}"));
        builder.connect(&halogen, &oxygen, BondKind::Double);
    }
    let nitrogen = builder.add_atom(7, 1, 0, "amide-nitrogen");
    builder.connect(&halogen, &nitrogen, BondKind::Single);
    let mut previous = nitrogen;
    for index in 0..carbons {
        let carbon = builder.add_atom(
            6,
            if index + 1 == carbons { 3 } else { 2 },
            0,
            &format!("carbon-{index}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
    builder.finish()
}

fn p6853_generated_result(candidate: &P6853GeneratedAmide) -> NamingResult {
    NamingResult {
        name: candidate.name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-68.5.3".into(),
                source_section: "P-68.5.3".into(),
                summary: "identified the halogen oxoacid oxidation level and selected its N-alkyl amide as the preferred class name".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-68.5.3.cross-reference".into(),
                source_section: "P-41/P-62.4".into(),
                summary: "applied characteristic-class seniority over the alternative N-haloamine construction".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn spec_graph(spec: &Spec) -> Result<ChemicalGraphV1, NamingFailure> {
    match spec.graph {
        GraphSpec::Smiles(value) => crate::smiles::parse_smiles(value).map_err(|message| {
            invalid(format!(
                "{} source structure `{}` could not be represented: {message}",
                spec.section, spec.name
            ))
        }),
        GraphSpec::Acid { z, oxo } => Ok(acid_graph(z, oxo)),
        GraphSpec::OxoPrefix { z, oxo } => Ok(oxo_prefix_graph(z, oxo)),
        GraphSpec::IodanylPrefix(kind) => Ok(iodanyl_prefix_graph(kind)),
        GraphSpec::P61HypervalentIodine => {
            Ok(super::p61_hypervalent_iodine::p61_3_3_hypervalent_iodine_graph())
        }
    }
}

fn acid_graph(z: u8, oxo: u8) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(z, 0, 0, "halogen");
    let hydroxy = builder.add_atom(8, 1, 0, "hydroxy");
    builder.connect(&center, &hydroxy, BondKind::Single);
    for index in 0..oxo {
        let oxygen = builder.add_atom(8, 0, 0, &format!("oxo-{index}"));
        builder.connect(&center, &oxygen, BondKind::Double);
    }
    builder.finish()
}

fn oxo_prefix_graph(z: u8, oxo: u8) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(z, 0, 0, "halogen");
    for index in 0..oxo {
        let oxygen = builder.add_atom(8, 0, 0, &format!("oxo-{index}"));
        builder.connect(&center, &oxygen, BondKind::Double);
    }
    let mut graph = builder.finish();
    set_single_free_valence(&mut graph, &center);
    graph
}

fn iodanyl_prefix_graph(kind: IodanylPrefix) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let iodine = builder.add_atom(53, 0, 0, "iodine");
    for index in 0..2 {
        let oxygen = builder.add_atom(
            8,
            if matches!(kind, IodanylPrefix::Dihydroxy) {
                1
            } else {
                0
            },
            0,
            &format!("oxygen-{index}"),
        );
        builder.connect(&iodine, &oxygen, BondKind::Single);
        if matches!(kind, IodanylPrefix::BisAcetyloxy) {
            let carbonyl = builder.add_atom(6, 0, 0, &format!("carbonyl-{index}"));
            let oxo = builder.add_atom(8, 0, 0, &format!("carbonyl-oxo-{index}"));
            let methyl = builder.add_atom(6, 3, 0, &format!("methyl-{index}"));
            builder.connect(&oxygen, &carbonyl, BondKind::Single);
            builder.connect(&carbonyl, &oxo, BondKind::Double);
            builder.connect(&carbonyl, &methyl, BondKind::Single);
        }
    }
    let mut graph = builder.finish();
    set_single_free_valence(&mut graph, &iodine);
    graph
}

fn set_single_free_valence(graph: &mut ChemicalGraphV1, atom_id: &str) {
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == atom_id)
        .expect("halogen prefix atom exists")
        .radical = RadicalState::Doublet;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: atom_id.into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .expect("P-68.5 prefix topology is valid");
}

fn result(spec: &Spec) -> NamingResult {
    let (summary, cross_section) = match spec.section {
        "P-68.5.0" => (
            "selected the substitutive, functional-class, or functional-replacement halogen route",
            "P-61.3/P-15.2/P-65.2.1.5",
        ),
        "P-68.5.1" => (
            "used a cyclic or acyclic halogen parent hydride with an explicit lambda descriptor",
            "P-21.1.2",
        ),
        "P-68.5.2" => (
            "used the referred halogen-acid, ester, anhydride, or compulsory-prefix route",
            "P-67.1.1/P-67.1.3/P-67.1.4.5",
        ),
        _ => (
            "applied characteristic-class seniority to prefer the halogen-acid amide name",
            "P-41/P-62.4",
        ),
    };
    let mut decisions = vec![
        RuleDecision {
            rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
            source_section: spec.section.into(),
            summary: summary.into(),
        },
        RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}.cross-reference",
                spec.section.to_ascii_lowercase()
            ),
            source_section: cross_section.into(),
            summary: "executed the earlier-section rule referred to by P-68.5".into(),
        },
    ];
    if spec.name == "phenylphosphonic dichloride" {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.2.5".into(),
            source_section: "P-67.1.2.5".into(),
            summary: "restored the noncarbon oxoacid parent and replaced every hydroxy group by the acid-halide class".into(),
        });
    }
    if spec.section == "P-68.5.2" {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.4.5".into(),
            source_section: "P-67.1.4.5".into(),
            summary: "used the compulsory halogen-oxoacid prefix defined by the earlier P-67 route"
                .into(),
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

const fn smiles(value: &'static str) -> GraphSpec {
    GraphSpec::Smiles(value)
}

const fn pin(name: &'static str, graph: GraphSpec, section: &'static str) -> Spec {
    Spec {
        name,
        graph,
        section,
        kind: NameKind::Preferred,
    }
}

const fn general(name: &'static str, graph: GraphSpec, section: &'static str) -> Spec {
    Spec {
        name,
        graph,
        section,
        kind: NameKind::Systematic,
    }
}

const fn acid(name: &'static str, z: u8, oxo: u8) -> Spec {
    pin(name, GraphSpec::Acid { z, oxo }, "P-68.5.2")
}

const fn prefix(name: &'static str, z: u8, oxo: u8) -> Spec {
    pin(name, GraphSpec::OxoPrefix { z, oxo }, "P-68.5.2")
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-68.5 Group 17 compounds".into(),
    }
}
