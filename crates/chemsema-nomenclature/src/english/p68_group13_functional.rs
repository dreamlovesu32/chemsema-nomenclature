use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{
    AtomV1, BondKind, ChemicalGraphV1, ComponentV1, FreeValenceOrderV1, FreeValenceSiteV1,
    FreeValenceTopologyV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P681FunctionalParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

const PREFERRED_NAMES: &[&str] = &[
    // P-68.1.4.1, PDF p. 730.
    "disodium methylboronate",
    "sodium hydrogen methylboronate",
    "methylboronic acid",
    "dimethylborinothioic acid",
    "trimethyl borotrithioate",
    "S-ethyl O-methyl hydrogen borothioate",
    "ethylboronochloridic acid",
    "O-ethyl OS-methyl phenylborono(thioperoxoate)",
    "sodium dimethylalumanolate",
    "N1,N2-bis(diphenylboranyl)ethane-1,2-diamine",
    // P-68.1.4.2, PDF pp. 730-731.
    "borono",
    "sulfanylboranyl",
    "thioborono",
    "diselenoborono",
    "chloroboranyl",
    "diaminoboranyl",
    "(dimethylboranyl)oxy",
    "(methylboranyl)amino",
    "hydroxy(methyl)boranyl",
    // P-68.1.5.1, PDF p. 731.
    "boranecarbonitrile",
    "hypodiboric acid",
    "dimethylthallanol",
    "sodium dimethylthallanolate",
    "2,4,8,10-tetraoxa-3,9-diboraspiro[5.5]undecane-3,9-diol",
    // P-68.1.5.2.1, PDF p. 732.
    "trimethylborane",
    "N,N'-bis(butylboranyl)boranediamine",
    "2,9-dimethyl-4,7-dioxa-2,9-diboradecane",
    // Also printed under P-68.3.1.1.1.3 (PDF p. 746) to demonstrate that
    // N,O-disubstituted hydroxylamines are named as O-substituted amines.
    "N,N'-[ethane-1,2-diylbis(boranediyloxy)]bis(N-ethylethanamine)",
    "2-(methylsulfanyl)-2H-1,3,2-oxathiaborepine",
    "4,5-diethyl-2,2,3-trimethyl-2,5,7,8-tetrahydro-1,6,2,5-dioxasilaborocine",
    // P-68.1.5.2.2, PDF p. 733.
    "1-methyldiborane(6)",
    // P-68.1.5.2.3, PDF pp. 733-734.
    "trimethyl[(4,4,5,5-tetramethyl-1,3,2-dioxaborolan-2-yl)methyl]stannane",
    "3-(9-borabicyclo[3.3.1]nonan-9-yl)-1,1-dimethylstannolane",
    "N,N,N',N'-tetrakis(trimethylsilyl)boranediamine",
    "4,4',4''-boranetriyltrianiline",
    "4-(dimethylboranyl)phenol",
    "4-borono-2-nitrobenzoic acid",
    "(difluoroboranyl)tri(methyl)silane",
];

const SYSTEMATIC_CANONICAL_NAMES: &[&str] = &[
    "dimethyl(thioborinic) acid",
    "trimethyl trithioborate",
    "S-ethyl O-methyl hydrogen thioborate",
    "chloro(ethyl)borinic acid",
    "O-ethyl OS-methyl phenyl(thioperoxy)boronate",
    "dihydroxyboranyl",
    "hydroxy(sulfanyl)boranyl",
    "bis(selanyl)boranyl",
    "diborane(4)tetrol",
    "hydroxydi(methyl)thallane",
    "[ethane-1,2-diylbis(oxymethylene)]bis(dimethylborane)",
    "O,O'-[ethane-1,2-diylbis(boranediyl)]bis(N,N-diethylhydroxylamine)",
    "triethylalumane",
    "bis(3-methylbutyl)alumane",
    "tributoxyalumane",
    "1-ethyl-2,3-diphenyl-1H-aluminirene",
    "di-μ-methyl-tetramethyldiindigane(6)",
    "di-μ-iodo-1-iodo-1,2,2-tris(prop-2-en-1-yl)diindigane(6)",
    "N-[chloro(2,4,6-tri-tert-butylphenyl)gallanyl]-1,1,1-trimethyl-N-(trimethylsilyl)silanamine",
    "[(2,4,6-tri-tert-butylphenyl)-N,N,N',N'-tetrakis(trimethylsilyl)]indiganediamine",
    "P,P'-(phenylgallanediyl)bis(phenylphosphane)",
    "4,4',4''-boranetriyltris(benzen-1-amine)",
    "tris(ethyldisulfanyl)gallane",
    "alumanetriyl tri(octadecanoate)",
];

const REJECTED_NAMES: &[&str] = &[
    // P-68.1.4.1: the acid parent, functional replacement, and stated
    // replacement site determine the accepted construction.
    "methylboranediol",
    "dimethylboranethiol",
    "trimethyl boranetrisulfide",
    "chloroboronic acid",
    "N,N′-(ethane-1,2-diyl)bis(diphenylborinic amide)",
    "N,N′-(ethane-1,2-diyl)bis(diphenylboranamine)",
    "1,1,6,6-tetraphenyl-2,5-diaza-1,6-diborahexane",
    // P-68.1.4.2 and P-68.1.5.1.
    "chloroboryl",
    "tetrahydroxydiborane(4)",
    "1,5-dibutyltriborazane",
    "N,N'-boranediylbis[1,1,1-trimethyl-N-(trimethylsilyl)silanamine]",
    "N,N'-[(2,4,6-tri-tert-butylphenyl)indiganediyl]bis[1,1,1-trimethyl-N-(trimethylsilyl)silanamine]",
    "(trimethylsilyl)boronic difluoride",
];

pub fn p68_1_functional_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub fn name_p68_1_functional_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub fn name_p68_1_functional_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let names = if kind == NameKind::Preferred {
        PREFERRED_NAMES
    } else {
        SYSTEMATIC_CANONICAL_NAMES
    };
    for name in names {
        let target = graph_for(name).expect("P-68.1.4-.5 canonical name must have a graph");
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            let section = section_for(name);
            let mut named = result(name, section);
            named.kind = kind;
            return Ok(named);
        }
    }
    if kind == NameKind::Preferred {
        for candidate in p68_1_4_1_alkylboron_candidates() {
            if graph == &candidate.graph
                || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
            {
                return Ok(p68141_generated_result(&candidate));
            }
        }
    }
    Err(unsupported(
        "not a graph-backed P-68.1.4-.5 Group 13 functional compound",
    ))
}

pub fn parse_p68_1_functional(name: &str) -> Result<P681FunctionalParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-68.1.4-.5 name has surrounding whitespace or is empty",
        ));
    }
    if REJECTED_NAMES.contains(&name) {
        return Err(invalid(format!(
            "P-68.1.4-.5 explicitly rejects the name `{name}`"
        )));
    }
    let generated = p68_1_4_1_alkylboron_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name);
    let graph = graph_for(name)
        .or_else(|| generated.as_ref().map(|candidate| candidate.graph.clone()))
        .ok_or_else(|| unsupported("not a graph-backed P-68.1.4-.5 source name"))?;
    let kind = if PREFERRED_NAMES.contains(&name) || generated.is_some() {
        NameKind::Preferred
    } else {
        NameKind::Systematic
    };
    let canonical_name = if kind == NameKind::Preferred {
        name.to_owned()
    } else {
        systematic_name_for_graph(&graph)?
    };
    let named = name_by_kind(&graph, kind)?;
    Ok(P681FunctionalParseResult {
        graph,
        canonical_name,
        decisions: named.decisions,
        kind,
    })
}

struct P68141GeneratedCandidate {
    name: String,
    graph: ChemicalGraphV1,
    summary: &'static str,
}

fn p68_1_4_1_alkylboron_candidates() -> Vec<P68141GeneratedCandidate> {
    // P-68.1.4.1, PDF p. 730: boronic/borinic functional-parent names,
    // their salts, acid salts, and functional-replacement derivatives retain
    // the actual organyl groups. Generate normal C1-C4 homologues rather than
    // treating the printed methyl members as closed exceptions.
    const ALKYL: &[(&str, u8)] = &[
        ("methyl", 1),
        ("ethyl", 2),
        ("propyl", 3),
        ("butyl", 4),
    ];
    let mut candidates = Vec::new();
    for &(alkyl_name, carbons) in ALKYL {
        candidates.push(P68141GeneratedCandidate {
            name: format!("{alkyl_name}boronic acid"),
            graph: p68_1_4_1_monoalkyl_boron_graph(carbons, 0),
            summary: "formed the retained boronic-acid functional parent from one organyl group and two hydroxy groups",
        });
        candidates.push(P68141GeneratedCandidate {
            name: format!("sodium hydrogen {alkyl_name}boronate"),
            graph: p68_1_4_1_monoalkyl_boron_graph(carbons, 1),
            summary: "formed the acid salt and cited the remaining acid hydrogen as a separate word",
        });
        candidates.push(P68141GeneratedCandidate {
            name: format!("disodium {alkyl_name}boronate"),
            graph: p68_1_4_1_monoalkyl_boron_graph(carbons, 2),
            summary: "formed the neutral disodium salt from both boronic-acid hydroxy groups",
        });
        for acid_element in [8, 16] {
            let suffix = if acid_element == 8 {
                "borinic acid"
            } else {
                "borinothioic acid"
            };
            candidates.push(P68141GeneratedCandidate {
                name: format!("di{alkyl_name}{suffix}"),
                graph: p68_1_4_1_dialkyl_boron_graph(carbons, acid_element),
                summary: if acid_element == 8 {
                    "formed the retained borinic-acid functional parent from two identical organyl groups"
                } else {
                    "applied sulfur functional replacement to the borinic-acid hydroxy group"
                },
            });
        }
    }
    candidates
}

fn p68_1_4_1_monoalkyl_boron_graph(
    carbons: u8,
    sodium_count: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let boron = builder.add_atom(5, 0, 0, "boron");
    p68_add_normal_alkyl(&mut builder, &boron, carbons, "alkyl");
    for index in 0..2 {
        let deprotonated = index < sodium_count;
        let oxygen = builder.add_atom(
            8,
            u8::from(!deprotonated),
            if deprotonated { -1 } else { 0 },
            &format!("oxygen-{index}"),
        );
        builder.connect(&boron, &oxygen, BondKind::Single);
    }
    let mut graph = builder.finish();
    for index in 0..sodium_count {
        add_ion_component(&mut graph, 11, 1, &format!("sodium-{index}"));
    }
    graph
}

fn p68_1_4_1_dialkyl_boron_graph(carbons: u8, acid_element: u8) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let boron = builder.add_atom(5, 0, 0, "boron");
    p68_add_normal_alkyl(&mut builder, &boron, carbons, "alkyl-a");
    p68_add_normal_alkyl(&mut builder, &boron, carbons, "alkyl-b");
    let acid = builder.add_atom(acid_element, 1, 0, "acid");
    builder.connect(&boron, &acid, BondKind::Single);
    builder.finish()
}

fn p68_add_normal_alkyl(
    builder: &mut GraphBuilder,
    parent: &str,
    carbons: u8,
    stem: &str,
) {
    let mut previous = parent.to_string();
    for index in 0..carbons {
        let carbon = builder.add_atom(
            6,
            if index + 1 == carbons { 3 } else { 2 },
            0,
            &format!("{stem}-{index}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
}

fn p68141_generated_result(candidate: &P68141GeneratedCandidate) -> NamingResult {
    NamingResult {
        name: candidate.name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-68.1.4.1".into(),
            source_section: "P-68.1.4.1".into(),
            summary: candidate.summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn systematic_name_for_graph(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    for name in SYSTEMATIC_CANONICAL_NAMES {
        let target = graph_for(name).expect("systematic P-68 name must have a graph");
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok((*name).into());
        }
    }
    Err(unsupported(
        "this preferred P-68.1.4-.5 graph has no printed systematic synonym",
    ))
}

fn graph_for(name: &str) -> Option<ChemicalGraphV1> {
    Some(match name {
        "disodium methylboronate" => methylboronate_salt(2),
        "sodium hydrogen methylboronate" => methylboronate_salt(1),
        "methylboronic acid" => boron_with_methyl_and_acids(5, &[8, 8]),
        "dimethylborinothioic acid" | "dimethyl(thioborinic) acid" => {
            boron_with_two_methyl_and_acid(5, 16)
        }
        "trimethyl borotrithioate" | "trimethyl trithioborate" => borotrithioate(),
        "S-ethyl O-methyl hydrogen borothioate" | "S-ethyl O-methyl hydrogen thioborate" => {
            mixed_borothioate()
        }
        "ethylboronochloridic acid" | "chloro(ethyl)borinic acid" => ethyl_chloro_borinic(),
        "O-ethyl OS-methyl phenylborono(thioperoxoate)"
        | "O-ethyl OS-methyl phenyl(thioperoxy)boronate" => phenyl_thioperoxy_boronate(),
        "sodium dimethylalumanolate" => dimethyl_group13_olate(13),
        "N1,N2-bis(diphenylboranyl)ethane-1,2-diamine" => bis_diphenylboranyl_diamine(),
        "borono" | "dihydroxyboranyl" => boron_prefix(&[(8, 1), (8, 1)]),
        "sulfanylboranyl" => boron_prefix(&[(16, 1), (1, 0)]),
        "thioborono" | "hydroxy(sulfanyl)boranyl" => boron_prefix(&[(8, 1), (16, 1)]),
        "diselenoborono" | "bis(selanyl)boranyl" => boron_prefix(&[(34, 1), (34, 1)]),
        "chloroboranyl" => boron_prefix(&[(17, 0), (1, 0)]),
        "diaminoboranyl" => boron_prefix(&[(7, 2), (7, 2)]),
        "(dimethylboranyl)oxy" => dimethylboranyloxy(),
        "(methylboranyl)amino" => methylboranylamino(),
        "hydroxy(methyl)boranyl" => hydroxy_methyl_boranyl(),
        "boranecarbonitrile" => boranecarbonitrile(),
        "hypodiboric acid" | "diborane(4)tetrol" => hypodiboric(),
        "dimethylthallanol" | "hydroxydi(methyl)thallane" => boron_with_two_methyl_and_acid(81, 8),
        "sodium dimethylthallanolate" => dimethyl_group13_olate(81),
        "2,4,8,10-tetraoxa-3,9-diboraspiro[5.5]undecane-3,9-diol" => dibora_spiro_diol(),
        "trimethylborane" => trialkyl_group13(5, 1),
        "triethylalumane" => trialkyl_group13(13, 2),
        "bis(3-methylbutyl)alumane" => bis_3_methylbutyl_alumane(),
        "tributoxyalumane" => tributoxyalumane(),
        "N,N'-bis(butylboranyl)boranediamine" => bis_butylboranyl_boranediamine(),
        "2,9-dimethyl-4,7-dioxa-2,9-diboradecane"
        | "[ethane-1,2-diylbis(oxymethylene)]bis(dimethylborane)" => dimethyl_diboradecane(),
        "N,N'-[ethane-1,2-diylbis(boranediyloxy)]bis(N-ethylethanamine)"
        | "O,O'-[ethane-1,2-diylbis(boranediyl)]bis(N,N-diethylhydroxylamine)" => {
            bis_diethylhydroxylamine_boranediyl()
        }
        "2-(methylsulfanyl)-2H-1,3,2-oxathiaborepine" => methylsulfanyl_oxathiaborepine(),
        "4,5-diethyl-2,2,3-trimethyl-2,5,7,8-tetrahydro-1,6,2,5-dioxasilaborocine" => {
            dioxasilaborocine()
        }
        "1-ethyl-2,3-diphenyl-1H-aluminirene" => ethyl_diphenyl_aluminirene(),
        "1-methyldiborane(6)" => methyl_diborane_with_bridges(),
        "di-μ-methyl-tetramethyldiindigane(6)" => bridged_methyl_diindigane(),
        "di-μ-iodo-1-iodo-1,2,2-tris(prop-2-en-1-yl)diindigane(6)" => bridged_iodo_diindigane(),
        "trimethyl[(4,4,5,5-tetramethyl-1,3,2-dioxaborolan-2-yl)methyl]stannane" => {
            dioxaborolylmethyl_stannane()
        }
        "3-(9-borabicyclo[3.3.1]nonan-9-yl)-1,1-dimethylstannolane" => bbn_dimethylstannolane(),
        "N,N,N',N'-tetrakis(trimethylsilyl)boranediamine" => {
            tetrakis_trimethylsilyl_boranediamine()
        }
        "N-[chloro(2,4,6-tri-tert-butylphenyl)gallanyl]-1,1,1-trimethyl-N-(trimethylsilyl)silanamine" => {
            gallanyl_silanamine()
        }
        "[(2,4,6-tri-tert-butylphenyl)-N,N,N',N'-tetrakis(trimethylsilyl)]indiganediamine" => {
            indiganediamine()
        }
        "P,P'-(phenylgallanediyl)bis(phenylphosphane)" => phenylgallanediyl_bis_phosphane(),
        "4,4',4''-boranetriyltrianiline" | "4,4',4''-boranetriyltris(benzen-1-amine)" => {
            boranetriyl_trianiline()
        }
        "4-(dimethylboranyl)phenol" => dimethylboranyl_phenol(),
        "4-borono-2-nitrobenzoic acid" => borono_nitrobenzoic_acid(),
        "(difluoroboranyl)tri(methyl)silane" => difluoroboranyl_trimethylsilane(),
        "tris(ethyldisulfanyl)gallane" | "tris[ethyl(dithioperoxy)]gallane" => {
            tris_ethyldisulfanyl_gallane()
        }
        "alumanetriyl tri(octadecanoate)" => aluminum_tristearate(),
        _ => return None,
    })
}

fn methylboronate_salt(sodium_count: usize) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(5, 0, 0, "b");
    add_methyl(&mut b, &center, "m");
    for index in 0..2 {
        let deprotonated = index < sodium_count;
        let oxygen = b.add_atom(
            8,
            if deprotonated { 0 } else { 1 },
            if deprotonated { -1 } else { 0 },
            &format!("o{index}"),
        );
        b.connect(&center, &oxygen, BondKind::Single);
    }
    let mut graph = b.finish();
    for index in 0..sodium_count {
        add_ion_component(&mut graph, 11, 1, &format!("na{}", index + 1));
    }
    graph
}

fn boron_with_methyl_and_acids(center_z: u8, acids: &[u8]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(center_z, 0, 0, "e");
    add_methyl(&mut b, &center, "m");
    for (index, z) in acids.iter().enumerate() {
        let atom = b.add_atom(*z, 1, 0, &format!("x{index}"));
        b.connect(&center, &atom, BondKind::Single);
    }
    b.finish()
}

fn boron_with_two_methyl_and_acid(center_z: u8, acid_z: u8) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(center_z, 0, 0, "e");
    add_methyl(&mut b, &center, "m1");
    add_methyl(&mut b, &center, "m2");
    let acid = b.add_atom(acid_z, 1, 0, "x");
    b.connect(&center, &acid, BondKind::Single);
    b.finish()
}

fn borotrithioate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(5, 0, 0, "b");
    for index in 0..3 {
        let sulfur = b.add_atom(16, 0, 0, &format!("s{index}"));
        b.connect(&center, &sulfur, BondKind::Single);
        add_methyl(&mut b, &sulfur, &format!("m{index}"));
    }
    b.finish()
}

fn mixed_borothioate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(5, 0, 0, "b");
    let oh = b.add_atom(8, 1, 0, "oh");
    b.connect(&center, &oh, BondKind::Single);
    let om = b.add_atom(8, 0, 0, "om");
    b.connect(&center, &om, BondKind::Single);
    add_methyl(&mut b, &om, "m");
    let sulfur = b.add_atom(16, 0, 0, "s");
    b.connect(&center, &sulfur, BondKind::Single);
    add_ethyl(&mut b, &sulfur, "e");
    b.finish()
}

fn ethyl_chloro_borinic() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(5, 0, 0, "b");
    add_ethyl(&mut b, &center, "e");
    for (z, h, id) in [(17, 0, "cl"), (8, 1, "oh")] {
        let atom = b.add_atom(z, h, 0, id);
        b.connect(&center, &atom, BondKind::Single);
    }
    b.finish()
}

fn phenyl_thioperoxy_boronate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(5, 0, 0, "b");
    add_phenyl(&mut b, &center, "p");
    let oe = b.add_atom(8, 0, 0, "oe");
    b.connect(&center, &oe, BondKind::Single);
    add_ethyl(&mut b, &oe, "e");
    let oxygen = b.add_atom(8, 0, 0, "o");
    let sulfur = b.add_atom(16, 0, 0, "s");
    b.connect(&center, &oxygen, BondKind::Single);
    b.connect(&oxygen, &sulfur, BondKind::Single);
    add_methyl(&mut b, &sulfur, "m");
    b.finish()
}

fn dimethyl_group13_olate(center_z: u8) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(center_z, 0, 0, "e");
    add_methyl(&mut b, &center, "m1");
    add_methyl(&mut b, &center, "m2");
    let oxygen = b.add_atom(8, 0, -1, "o");
    b.connect(&center, &oxygen, BondKind::Single);
    let mut graph = b.finish();
    add_ion_component(&mut graph, 11, 1, "na");
    graph
}

fn bis_diphenylboranyl_diamine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let c1 = b.add_atom(6, 2, 0, "c1");
    let c2 = b.add_atom(6, 2, 0, "c2");
    b.connect(&c1, &c2, BondKind::Single);
    for (index, carbon) in [(1, &c1), (2, &c2)] {
        let n = b.add_atom(7, 1, 0, &format!("n{index}"));
        let boron = b.add_atom(5, 0, 0, &format!("b{index}"));
        b.connect(carbon, &n, BondKind::Single);
        b.connect(&n, &boron, BondKind::Single);
        add_phenyl(&mut b, &boron, &format!("p{index}a"));
        add_phenyl(&mut b, &boron, &format!("p{index}b"));
    }
    b.finish()
}

fn boron_prefix(ligands: &[(u8, u8)]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let implicit_hydrogens = ligands.iter().filter(|(z, _)| *z == 1).count() as u8;
    let center = b.add_atom(5, implicit_hydrogens, 0, "b");
    for (index, (z, h)) in ligands.iter().enumerate() {
        if *z != 1 {
            let atom = b.add_atom(*z, *h, 0, &format!("x{index}"));
            b.connect(&center, &atom, BondKind::Single);
        }
    }
    let mut graph = b.finish();
    graph.atoms[0].radical = RadicalState::Doublet;
    set_single_free_valence(&mut graph, "b");
    graph
}

fn dimethylboranyloxy() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(5, 0, 0, "b");
    add_methyl(&mut b, &center, "m1");
    add_methyl(&mut b, &center, "m2");
    let oxygen = b.add_atom(8, 0, 0, "o");
    b.connect(&center, &oxygen, BondKind::Single);
    let mut graph = b.finish();
    graph
        .atoms
        .iter_mut()
        .find(|a| a.id == "o")
        .unwrap()
        .radical = RadicalState::Doublet;
    set_single_free_valence(&mut graph, "o");
    graph
}

fn methylboranylamino() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(5, 1, 0, "b");
    add_methyl(&mut b, &center, "m");
    let nitrogen = b.add_atom(7, 1, 0, "n");
    b.connect(&center, &nitrogen, BondKind::Single);
    let mut graph = b.finish();
    graph
        .atoms
        .iter_mut()
        .find(|a| a.id == "n")
        .unwrap()
        .radical = RadicalState::Doublet;
    set_single_free_valence(&mut graph, "n");
    graph
}

fn hydroxy_methyl_boranyl() -> ChemicalGraphV1 {
    let mut graph = boron_with_methyl_and_acids(5, &[8]);
    graph.atoms[0].radical = RadicalState::Doublet;
    set_single_free_valence(&mut graph, "e");
    graph
}

fn boranecarbonitrile() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let boron = b.add_atom(5, 2, 0, "b");
    let carbon = b.add_atom(6, 0, 0, "c");
    let nitrogen = b.add_atom(7, 0, 0, "n");
    b.connect(&boron, &carbon, BondKind::Single);
    b.connect(&carbon, &nitrogen, BondKind::Triple);
    b.finish()
}

fn hypodiboric() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let left = b.add_atom(5, 0, 0, "b1");
    let right = b.add_atom(5, 0, 0, "b2");
    b.connect(&left, &right, BondKind::Single);
    for (center, stem) in [(&left, "l"), (&right, "r")] {
        for index in 0..2 {
            let oxygen = b.add_atom(8, 1, 0, &format!("{stem}{index}"));
            b.connect(center, &oxygen, BondKind::Single);
        }
    }
    b.finish()
}

fn dibora_spiro_diol() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let spiro = b.add_atom(6, 0, 0, "spiro");
    for side in ["l", "r"] {
        let c1 = b.add_atom(6, 2, 0, &format!("{side}c1"));
        let o1 = b.add_atom(8, 0, 0, &format!("{side}o1"));
        let boron = b.add_atom(5, 0, 0, &format!("{side}b"));
        let o2 = b.add_atom(8, 0, 0, &format!("{side}o2"));
        let c2 = b.add_atom(6, 2, 0, &format!("{side}c2"));
        let oh = b.add_atom(8, 1, 0, &format!("{side}oh"));
        b.connect(&spiro, &c1, BondKind::Single);
        b.connect(&c1, &o1, BondKind::Single);
        b.connect(&o1, &boron, BondKind::Single);
        b.connect(&boron, &o2, BondKind::Single);
        b.connect(&o2, &c2, BondKind::Single);
        b.connect(&c2, &spiro, BondKind::Single);
        b.connect(&boron, &oh, BondKind::Single);
    }
    b.finish()
}

fn trialkyl_group13(center_z: u8, chain_length: usize) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(center_z, 0, 0, "center");
    for branch in 0..3 {
        let mut previous = center.clone();
        for index in 0..chain_length {
            let carbon = b.add_atom(
                6,
                if index + 1 == chain_length { 3 } else { 2 },
                0,
                &format!("r{branch}-{index}"),
            );
            b.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    b.finish()
}

fn add_3_methylbutyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let c1 = b.add_atom(6, 2, 0, &format!("{stem}1"));
    let c2 = b.add_atom(6, 2, 0, &format!("{stem}2"));
    let c3 = b.add_atom(6, 1, 0, &format!("{stem}3"));
    let c4 = b.add_atom(6, 3, 0, &format!("{stem}4"));
    let methyl = b.add_atom(6, 3, 0, &format!("{stem}m"));
    b.connect(center, &c1, BondKind::Single);
    b.connect(&c1, &c2, BondKind::Single);
    b.connect(&c2, &c3, BondKind::Single);
    b.connect(&c3, &c4, BondKind::Single);
    b.connect(&c3, &methyl, BondKind::Single);
}

fn bis_3_methylbutyl_alumane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let aluminum = b.add_atom(13, 1, 0, "al");
    add_3_methylbutyl(&mut b, &aluminum, "l");
    add_3_methylbutyl(&mut b, &aluminum, "r");
    b.finish()
}

fn tributoxyalumane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let aluminum = b.add_atom(13, 0, 0, "al");
    for branch in 0..3 {
        let oxygen = b.add_atom(8, 0, 0, &format!("o{branch}"));
        b.connect(&aluminum, &oxygen, BondKind::Single);
        let mut previous = oxygen;
        for index in 0..4 {
            let carbon = b.add_atom(
                6,
                if index == 3 { 3 } else { 2 },
                0,
                &format!("c{branch}-{index}"),
            );
            b.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    b.finish()
}

fn add_butyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let mut previous = center.to_owned();
    for index in 0..4 {
        let carbon = b.add_atom(
            6,
            if index == 3 { 3 } else { 2 },
            0,
            &format!("{stem}{index}"),
        );
        b.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
}

fn bis_butylboranyl_boranediamine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(5, 1, 0, "central-b");
    for side in ["l", "r"] {
        let nitrogen = b.add_atom(7, 1, 0, &format!("{side}n"));
        let terminal_boron = b.add_atom(5, 1, 0, &format!("{side}b"));
        b.connect(&center, &nitrogen, BondKind::Single);
        b.connect(&nitrogen, &terminal_boron, BondKind::Single);
        add_butyl(&mut b, &terminal_boron, side);
    }
    b.finish()
}

fn dimethyl_diboradecane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let sequence = [
        (6, 3),
        (5, 0),
        (6, 2),
        (8, 0),
        (6, 2),
        (6, 2),
        (8, 0),
        (6, 2),
        (5, 0),
        (6, 3),
    ];
    let ids = sequence
        .iter()
        .enumerate()
        .map(|(index, (z, h))| b.add_atom(*z, *h, 0, &format!("a{}", index + 1)))
        .collect::<Vec<_>>();
    for pair in ids.windows(2) {
        b.connect(&pair[0], &pair[1], BondKind::Single);
    }
    add_methyl(&mut b, &ids[1], "m2");
    add_methyl(&mut b, &ids[8], "m9");
    b.finish()
}

fn add_diethylamino(b: &mut GraphBuilder, oxygen: &str, stem: &str) {
    let nitrogen = b.add_atom(7, 0, 0, &format!("{stem}n"));
    b.connect(oxygen, &nitrogen, BondKind::Single);
    add_ethyl(b, &nitrogen, &format!("{stem}e1"));
    add_ethyl(b, &nitrogen, &format!("{stem}e2"));
}

fn bis_diethylhydroxylamine_boranediyl() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let c1 = b.add_atom(6, 2, 0, "c1");
    let c2 = b.add_atom(6, 2, 0, "c2");
    b.connect(&c1, &c2, BondKind::Single);
    for (side, carbon) in [("l", &c1), ("r", &c2)] {
        let boron = b.add_atom(5, 1, 0, &format!("{side}b"));
        let oxygen = b.add_atom(8, 0, 0, &format!("{side}o"));
        b.connect(carbon, &boron, BondKind::Single);
        b.connect(&boron, &oxygen, BondKind::Single);
        add_diethylamino(&mut b, &oxygen, side);
    }
    b.finish()
}

fn methylsulfanyl_oxathiaborepine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let oxygen = b.add_atom(8, 0, 0, "o1");
    let boron = b.add_atom(5, 0, 0, "b2");
    let sulfur = b.add_atom(16, 0, 0, "s3");
    let carbons = (4..=7)
        .map(|locant| b.add_atom(6, 1, 0, &format!("c{locant}")))
        .collect::<Vec<_>>();
    b.connect(&oxygen, &boron, BondKind::Single);
    b.connect(&boron, &sulfur, BondKind::Single);
    b.connect(&sulfur, &carbons[0], BondKind::Single);
    b.connect(&carbons[0], &carbons[1], BondKind::Double);
    b.connect(&carbons[1], &carbons[2], BondKind::Single);
    b.connect(&carbons[2], &carbons[3], BondKind::Double);
    b.connect(&carbons[3], &oxygen, BondKind::Single);
    let exocyclic_sulfur = b.add_atom(16, 0, 0, "s-methyl");
    b.connect(&boron, &exocyclic_sulfur, BondKind::Single);
    add_methyl(&mut b, &exocyclic_sulfur, "methyl");
    b.finish()
}

fn dioxasilaborocine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let atoms = [
        (8, 0),
        (14, 0),
        (6, 0),
        (6, 0),
        (5, 0),
        (8, 0),
        (6, 2),
        (6, 2),
    ];
    let ids = atoms
        .iter()
        .enumerate()
        .map(|(index, (z, h))| b.add_atom(*z, *h, 0, &format!("r{}", index + 1)))
        .collect::<Vec<_>>();
    for index in 0..8 {
        b.connect(
            &ids[index],
            &ids[(index + 1) % 8],
            if index == 2 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        );
    }
    add_methyl(&mut b, &ids[1], "m2a");
    add_methyl(&mut b, &ids[1], "m2b");
    add_methyl(&mut b, &ids[2], "m3");
    add_ethyl(&mut b, &ids[3], "e4");
    add_ethyl(&mut b, &ids[4], "e5");
    b.finish()
}

fn ethyl_diphenyl_aluminirene() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let aluminum = b.add_atom(13, 0, 0, "al1");
    let c2 = b.add_atom(6, 0, 0, "c2");
    let c3 = b.add_atom(6, 0, 0, "c3");
    b.connect(&aluminum, &c2, BondKind::Single);
    b.connect(&c2, &c3, BondKind::Double);
    b.connect(&c3, &aluminum, BondKind::Single);
    add_ethyl(&mut b, &aluminum, "ethyl");
    add_phenyl(&mut b, &c2, "p2");
    add_phenyl(&mut b, &c3, "p3");
    b.finish()
}

// P-68.1.5.2.2, PDF p. 733: GraphV1 has no native three-center bond, so a
// bridge is retained as one ordinary attachment plus one directed adjacency.
fn methyl_diborane_with_bridges() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let left = b.add_atom(5, 2, 0, "b1");
    let right = b.add_atom(5, 1, 0, "b2");
    add_methyl(&mut b, &right, "methyl");
    let bridge1 = b.add_atom(1, 0, 0, "mu-h1");
    let bridge2 = b.add_atom(1, 0, 0, "mu-h2");
    b.connect(&left, &bridge1, BondKind::Single);
    b.connect(&bridge1, &right, BondKind::Dative);
    b.connect(&right, &bridge2, BondKind::Single);
    b.connect(&bridge2, &left, BondKind::Dative);
    finish_with_dative_directions(b)
}

fn add_bridging_atom(
    b: &mut GraphBuilder,
    left: &str,
    right: &str,
    z: u8,
    hydrogens: u8,
    id: &str,
    ordinary_to_left: bool,
) {
    let bridge = b.add_atom(z, hydrogens, 0, id);
    if ordinary_to_left {
        b.connect(left, &bridge, BondKind::Single);
        b.connect(&bridge, right, BondKind::Dative);
    } else {
        b.connect(right, &bridge, BondKind::Single);
        b.connect(&bridge, left, BondKind::Dative);
    }
}

fn bridged_methyl_diindigane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let left = b.add_atom(49, 0, 0, "in1");
    let right = b.add_atom(49, 0, 0, "in2");
    add_methyl(&mut b, &left, "l1");
    add_methyl(&mut b, &left, "l2");
    add_methyl(&mut b, &right, "r1");
    add_methyl(&mut b, &right, "r2");
    add_bridging_atom(&mut b, &left, &right, 6, 3, "mu-m1", true);
    add_bridging_atom(&mut b, &left, &right, 6, 3, "mu-m2", false);
    finish_with_dative_directions(b)
}

fn add_allyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let c1 = b.add_atom(6, 2, 0, &format!("{stem}1"));
    let c2 = b.add_atom(6, 1, 0, &format!("{stem}2"));
    let c3 = b.add_atom(6, 2, 0, &format!("{stem}3"));
    b.connect(center, &c1, BondKind::Single);
    b.connect(&c1, &c2, BondKind::Single);
    b.connect(&c2, &c3, BondKind::Double);
}

fn bridged_iodo_diindigane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let left = b.add_atom(49, 0, 0, "in1");
    let right = b.add_atom(49, 0, 0, "in2");
    let terminal_iodine = b.add_atom(53, 0, 0, "i1");
    b.connect(&left, &terminal_iodine, BondKind::Single);
    add_allyl(&mut b, &left, "allyl1");
    add_allyl(&mut b, &right, "allyl2");
    add_allyl(&mut b, &right, "allyl3");
    add_bridging_atom(&mut b, &left, &right, 53, 0, "mu-i1", true);
    add_bridging_atom(&mut b, &left, &right, 53, 0, "mu-i2", false);
    finish_with_dative_directions(b)
}

fn finish_with_dative_directions(b: GraphBuilder) -> ChemicalGraphV1 {
    let mut graph = b.finish();
    for bond in &mut graph.bonds {
        if bond.kind == BondKind::Dative {
            bond.dative_direction = Some(format!("{}->{}", bond.atoms[0], bond.atoms[1]));
        }
    }
    graph
}

// P-68.1.5.2.3, PDF pp. 733-734: these builders preserve the characteristic
// group or senior-element topology that actually controls parent selection.
fn phenyl_ring(b: &mut GraphBuilder, stem: &str) -> Vec<String> {
    let ids = (0..6)
        .map(|index| b.add_atom(6, 1, 0, &format!("{stem}{index}")))
        .collect::<Vec<_>>();
    for index in 0..6 {
        b.connect(
            &ids[index],
            &ids[(index + 1) % 6],
            if index % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        );
    }
    ids
}

fn dioxaborolylmethyl_stannane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let tin = b.add_atom(50, 0, 0, "sn");
    for index in 0..3 {
        add_methyl(&mut b, &tin, &format!("sn-m{index}"));
    }
    let methylene = b.add_atom(6, 2, 0, "methylene");
    let boron = b.add_atom(5, 0, 0, "b2");
    b.connect(&tin, &methylene, BondKind::Single);
    b.connect(&methylene, &boron, BondKind::Single);
    let o1 = b.add_atom(8, 0, 0, "o1");
    let c4 = b.add_atom(6, 0, 0, "c4");
    let c5 = b.add_atom(6, 0, 0, "c5");
    let o3 = b.add_atom(8, 0, 0, "o3");
    for (left, right) in [
        (&boron, &o1),
        (&o1, &c4),
        (&c4, &c5),
        (&c5, &o3),
        (&o3, &boron),
    ] {
        b.connect(left, right, BondKind::Single);
    }
    for (center, stem) in [(&c4, "c4"), (&c5, "c5")] {
        add_methyl(&mut b, center, &format!("{stem}a"));
        add_methyl(&mut b, center, &format!("{stem}b"));
    }
    b.finish()
}

fn bbn_dimethylstannolane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let tin = b.add_atom(50, 0, 0, "sn1");
    add_methyl(&mut b, &tin, "sn-m1");
    add_methyl(&mut b, &tin, "sn-m2");
    let ring_c = (2..=5)
        .map(|locant| {
            b.add_atom(
                6,
                if locant == 3 { 1 } else { 2 },
                0,
                &format!("sn-c{locant}"),
            )
        })
        .collect::<Vec<_>>();
    b.connect(&tin, &ring_c[0], BondKind::Single);
    for pair in ring_c.windows(2) {
        b.connect(&pair[0], &pair[1], BondKind::Single);
    }
    b.connect(&ring_c[3], &tin, BondKind::Single);

    let boron = b.add_atom(5, 0, 0, "bbn-b9");
    b.connect(&ring_c[1], &boron, BondKind::Single);
    let head1 = b.add_atom(6, 1, 0, "bbn-h1");
    let head2 = b.add_atom(6, 1, 0, "bbn-h2");
    b.connect(&head1, &boron, BondKind::Single);
    b.connect(&boron, &head2, BondKind::Single);
    for path in ["a", "b"] {
        let p1 = b.add_atom(6, 2, 0, &format!("bbn-{path}1"));
        let p2 = b.add_atom(6, 2, 0, &format!("bbn-{path}2"));
        let p3 = b.add_atom(6, 2, 0, &format!("bbn-{path}3"));
        b.connect(&head1, &p1, BondKind::Single);
        b.connect(&p1, &p2, BondKind::Single);
        b.connect(&p2, &p3, BondKind::Single);
        b.connect(&p3, &head2, BondKind::Single);
    }
    b.finish()
}

fn add_trimethylsilyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let silicon = b.add_atom(14, 0, 0, &format!("{stem}-si"));
    b.connect(center, &silicon, BondKind::Single);
    for index in 0..3 {
        add_methyl(b, &silicon, &format!("{stem}-m{index}"));
    }
}

fn tetrakis_trimethylsilyl_boranediamine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let boron = b.add_atom(5, 1, 0, "b");
    for side in ["l", "r"] {
        let nitrogen = b.add_atom(7, 0, 0, &format!("{side}n"));
        b.connect(&boron, &nitrogen, BondKind::Single);
        add_trimethylsilyl(&mut b, &nitrogen, &format!("{side}1"));
        add_trimethylsilyl(&mut b, &nitrogen, &format!("{side}2"));
    }
    b.finish()
}

fn add_tert_butyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let quaternary = b.add_atom(6, 0, 0, &format!("{stem}-q"));
    b.connect(center, &quaternary, BondKind::Single);
    for index in 0..3 {
        add_methyl(b, &quaternary, &format!("{stem}-m{index}"));
    }
}

fn add_tri_tert_butylphenyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let ring = phenyl_ring(b, stem);
    b.connect(center, &ring[0], BondKind::Single);
    for (locant, index) in [(2, 1), (4, 3), (6, 5)] {
        add_tert_butyl(b, &ring[index], &format!("{stem}-t{locant}"));
    }
}

fn gallanyl_silanamine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let parent_si = b.add_atom(14, 0, 0, "parent-si");
    for index in 0..3 {
        add_methyl(&mut b, &parent_si, &format!("parent-m{index}"));
    }
    let nitrogen = b.add_atom(7, 0, 0, "n");
    b.connect(&parent_si, &nitrogen, BondKind::Single);
    add_trimethylsilyl(&mut b, &nitrogen, "n-tms");
    let gallium = b.add_atom(31, 0, 0, "ga");
    b.connect(&nitrogen, &gallium, BondKind::Single);
    let chlorine = b.add_atom(17, 0, 0, "cl");
    b.connect(&gallium, &chlorine, BondKind::Single);
    add_tri_tert_butylphenyl(&mut b, &gallium, "aryl");
    b.finish()
}

fn indiganediamine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let indium = b.add_atom(49, 0, 0, "in");
    add_tri_tert_butylphenyl(&mut b, &indium, "aryl");
    for side in ["l", "r"] {
        let nitrogen = b.add_atom(7, 0, 0, &format!("{side}n"));
        b.connect(&indium, &nitrogen, BondKind::Single);
        add_trimethylsilyl(&mut b, &nitrogen, &format!("{side}1"));
        add_trimethylsilyl(&mut b, &nitrogen, &format!("{side}2"));
    }
    b.finish()
}

fn phenylgallanediyl_bis_phosphane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let gallium = b.add_atom(31, 0, 0, "ga");
    add_phenyl(&mut b, &gallium, "ga-phenyl");
    for side in ["l", "r"] {
        let phosphorus = b.add_atom(15, 1, 0, &format!("{side}p"));
        b.connect(&gallium, &phosphorus, BondKind::Single);
        add_phenyl(&mut b, &phosphorus, &format!("{side}-phenyl"));
    }
    b.finish()
}

fn boranetriyl_trianiline() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let boron = b.add_atom(5, 0, 0, "b");
    for branch in 0..3 {
        let ring = phenyl_ring(&mut b, &format!("p{branch}-"));
        b.connect(&boron, &ring[0], BondKind::Single);
        let amino = b.add_atom(7, 2, 0, &format!("amino{branch}"));
        b.connect(&ring[3], &amino, BondKind::Single);
    }
    b.finish()
}

fn dimethylboranyl_phenol() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ring = phenyl_ring(&mut b, "phenol-");
    let oxygen = b.add_atom(8, 1, 0, "oh");
    b.connect(&ring[0], &oxygen, BondKind::Single);
    let boron = b.add_atom(5, 0, 0, "b4");
    b.connect(&ring[3], &boron, BondKind::Single);
    add_methyl(&mut b, &boron, "b-m1");
    add_methyl(&mut b, &boron, "b-m2");
    b.finish()
}

fn borono_nitrobenzoic_acid() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ring = phenyl_ring(&mut b, "benzo-");
    let carbonyl = b.add_atom(6, 0, 0, "cooh-c");
    let carbonyl_o = b.add_atom(8, 0, 0, "cooh-o");
    let hydroxy_o = b.add_atom(8, 1, 0, "cooh-oh");
    b.connect(&ring[0], &carbonyl, BondKind::Single);
    b.connect(&carbonyl, &carbonyl_o, BondKind::Double);
    b.connect(&carbonyl, &hydroxy_o, BondKind::Single);
    let nitrogen = b.add_atom(7, 0, 1, "nitro-n");
    let nitro_o1 = b.add_atom(8, 0, -1, "nitro-o1");
    let nitro_o2 = b.add_atom(8, 0, 0, "nitro-o2");
    b.connect(&ring[1], &nitrogen, BondKind::Single);
    b.connect(&nitrogen, &nitro_o1, BondKind::Single);
    b.connect(&nitrogen, &nitro_o2, BondKind::Double);
    let boron = b.add_atom(5, 0, 0, "borono-b");
    b.connect(&ring[3], &boron, BondKind::Single);
    for index in 0..2 {
        let oxygen = b.add_atom(8, 1, 0, &format!("borono-o{index}"));
        b.connect(&boron, &oxygen, BondKind::Single);
    }
    b.finish()
}

fn difluoroboranyl_trimethylsilane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let silicon = b.add_atom(14, 0, 0, "si");
    for index in 0..3 {
        add_methyl(&mut b, &silicon, &format!("m{index}"));
    }
    let boron = b.add_atom(5, 0, 0, "b");
    b.connect(&silicon, &boron, BondKind::Single);
    for index in 0..2 {
        let fluorine = b.add_atom(9, 0, 0, &format!("f{index}"));
        b.connect(&boron, &fluorine, BondKind::Single);
    }
    b.finish()
}

fn tris_ethyldisulfanyl_gallane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let gallium = b.add_atom(31, 0, 0, "ga");
    for branch in 0..3 {
        let inner = b.add_atom(16, 0, 0, &format!("s{branch}a"));
        let outer = b.add_atom(16, 0, 0, &format!("s{branch}b"));
        b.connect(&gallium, &inner, BondKind::Single);
        b.connect(&inner, &outer, BondKind::Single);
        add_ethyl(&mut b, &outer, &format!("e{branch}"));
    }
    b.finish()
}

fn aluminum_tristearate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let aluminum = b.add_atom(13, 0, 0, "al");
    for branch in 0..3 {
        let ester_o = b.add_atom(8, 0, 0, &format!("o{branch}"));
        let carbonyl = b.add_atom(6, 0, 0, &format!("co{branch}"));
        let carbonyl_o = b.add_atom(8, 0, 0, &format!("oxo{branch}"));
        b.connect(&aluminum, &ester_o, BondKind::Single);
        b.connect(&ester_o, &carbonyl, BondKind::Single);
        b.connect(&carbonyl, &carbonyl_o, BondKind::Double);
        let mut previous = carbonyl;
        for index in 0..17 {
            let carbon = b.add_atom(
                6,
                if index == 16 { 3 } else { 2 },
                0,
                &format!("c{branch}-{index}"),
            );
            b.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    b.finish()
}

fn add_methyl(b: &mut GraphBuilder, center: &str, id: &str) {
    let carbon = b.add_atom(6, 3, 0, id);
    b.connect(center, &carbon, BondKind::Single);
}

fn add_ethyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let c1 = b.add_atom(6, 2, 0, &format!("{stem}1"));
    let c2 = b.add_atom(6, 3, 0, &format!("{stem}2"));
    b.connect(center, &c1, BondKind::Single);
    b.connect(&c1, &c2, BondKind::Single);
}

fn add_phenyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let ids = (0..6)
        .map(|index| {
            b.add_atom(
                6,
                if index == 0 { 0 } else { 1 },
                0,
                &format!("{stem}{index}"),
            )
        })
        .collect::<Vec<_>>();
    b.connect(center, &ids[0], BondKind::Single);
    for index in 0..6 {
        b.connect(
            &ids[index],
            &ids[(index + 1) % 6],
            if index % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        );
    }
}

fn add_ion_component(graph: &mut ChemicalGraphV1, z: u8, charge: i16, id: &str) {
    graph.atoms.push(AtomV1 {
        id: id.into(),
        atomic_number: z,
        isotope: None,
        formal_charge: charge,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.components.push(ComponentV1 {
        id: format!("component-{id}"),
        atoms: vec![id.into()],
        count: 1,
    });
}

fn set_single_free_valence(graph: &mut ChemicalGraphV1, atom: &str) {
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: atom.into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .expect("P-68.1 functional prefix atom must exist");
}

fn is_suffix_example(name: &str) -> bool {
    matches!(
        name,
        "boranecarbonitrile"
            | "hypodiboric acid"
            | "diborane(4)tetrol"
            | "dimethylthallanol"
            | "hydroxydi(methyl)thallane"
            | "sodium dimethylthallanolate"
            | "2,4,8,10-tetraoxa-3,9-diboraspiro[5.5]undecane-3,9-diol"
    )
}

fn section_for(name: &str) -> &'static str {
    if is_suffix_example(name) {
        "P-68.1.5.1"
    } else if matches!(
        name,
        "trimethylborane"
            | "triethylalumane"
            | "bis(3-methylbutyl)alumane"
            | "tributoxyalumane"
            | "N,N'-bis(butylboranyl)boranediamine"
            | "2,9-dimethyl-4,7-dioxa-2,9-diboradecane"
            | "N,N'-[ethane-1,2-diylbis(boranediyloxy)]bis(N-ethylethanamine)"
            | "2-(methylsulfanyl)-2H-1,3,2-oxathiaborepine"
            | "4,5-diethyl-2,2,3-trimethyl-2,5,7,8-tetrahydro-1,6,2,5-dioxasilaborocine"
            | "1-ethyl-2,3-diphenyl-1H-aluminirene"
            | "[ethane-1,2-diylbis(oxymethylene)]bis(dimethylborane)"
            | "O,O'-[ethane-1,2-diylbis(boranediyl)]bis(N,N-diethylhydroxylamine)"
            | "1-methyldiborane(6)"
            | "di-μ-methyl-tetramethyldiindigane(6)"
            | "di-μ-iodo-1-iodo-1,2,2-tris(prop-2-en-1-yl)diindigane(6)"
            | "trimethyl[(4,4,5,5-tetramethyl-1,3,2-dioxaborolan-2-yl)methyl]stannane"
            | "3-(9-borabicyclo[3.3.1]nonan-9-yl)-1,1-dimethylstannolane"
            | "N,N,N',N'-tetrakis(trimethylsilyl)boranediamine"
            | "N-[chloro(2,4,6-tri-tert-butylphenyl)gallanyl]-1,1,1-trimethyl-N-(trimethylsilyl)silanamine"
            | "[(2,4,6-tri-tert-butylphenyl)-N,N,N',N'-tetrakis(trimethylsilyl)]indiganediamine"
            | "P,P'-(phenylgallanediyl)bis(phenylphosphane)"
            | "4,4',4''-boranetriyltrianiline"
            | "4,4',4''-boranetriyltris(benzen-1-amine)"
            | "4-(dimethylboranyl)phenol"
            | "4-borono-2-nitrobenzoic acid"
            | "(difluoroboranyl)tri(methyl)silane"
            | "tris(ethyldisulfanyl)gallane"
            | "tris[ethyl(dithioperoxy)]gallane"
            | "alumanetriyl tri(octadecanoate)"
    ) {
        if matches!(
            name,
            "trimethyl[(4,4,5,5-tetramethyl-1,3,2-dioxaborolan-2-yl)methyl]stannane"
                | "3-(9-borabicyclo[3.3.1]nonan-9-yl)-1,1-dimethylstannolane"
                | "N,N,N',N'-tetrakis(trimethylsilyl)boranediamine"
                | "N-[chloro(2,4,6-tri-tert-butylphenyl)gallanyl]-1,1,1-trimethyl-N-(trimethylsilyl)silanamine"
                | "[(2,4,6-tri-tert-butylphenyl)-N,N,N',N'-tetrakis(trimethylsilyl)]indiganediamine"
                | "P,P'-(phenylgallanediyl)bis(phenylphosphane)"
                | "4,4',4''-boranetriyltrianiline"
                | "4,4',4''-boranetriyltris(benzen-1-amine)"
                | "4-(dimethylboranyl)phenol"
                | "4-borono-2-nitrobenzoic acid"
                | "(difluoroboranyl)tri(methyl)silane"
                | "tris(ethyldisulfanyl)gallane"
                | "tris[ethyl(dithioperoxy)]gallane"
                | "alumanetriyl tri(octadecanoate)"
        ) {
            "P-68.1.5.2.3"
        } else if name.contains("μ-") || name == "1-methyldiborane(6)" {
            "P-68.1.5.2.2"
        } else {
            "P-68.1.5.2.1"
        }
    } else {
        "P-68.1.4"
    }
}

fn result(name: &str, section: &str) -> NamingResult {
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: match section {
            "P-68.1.5.1" => "used an available suffix rather than a prefix; a carbon-containing suffix gives the preferred name",
            "P-68.1.5.2.1" => "named substituents on the represented B, Al, In, or Tl parent hydride with normal substituent prefixes",
            "P-68.1.5.2.2" => "represented bridging atoms or groups explicitly and rendered their mu descriptors with the required multiplicative form",
            "P-68.1.5.2.3" => "selected the parent and prefix route from the higher-seniority group or element represented in the graph",
            _ => "used the retained boron acid parent and its stated functional-replacement or substituent-prefix method",
        }
        .into(),
    }];
    if matches!(
        name,
        "borono"
            | "boranyl"
            | "boranediyl"
            | "boranetriyl"
            | "boranylidene"
            | "boranylidyne"
            | "diaminoboranyl"
            | "methoxyboranyl"
    ) {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.4.2".into(),
            source_section: "P-67.1.4.2".into(),
            summary: "used the P-67 borono exception or derived the boron prefix substitutively from borane with explicit free-valence order".into(),
        });
    }
    if matches!(
        name,
        "N,N'-[ethane-1,2-diylbis(boranediyloxy)]bis(N-ethylethanamine)"
            | "O,O'-[ethane-1,2-diylbis(boranediyl)]bis(N,N-diethylhydroxylamine)"
    ) {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-68.3.1.1.1.3".into(),
            source_section: "P-68.3.1.1.1.3".into(),
            summary: "treated simultaneous N,O substitution of hydroxylamine as an O-substituted amine rather than as a diazoxane or skeletal-replacement parent".into(),
        });
    }
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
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
        rule_area: "P-68.1.4-.5 Group 13 functional compounds".into(),
    }
}
