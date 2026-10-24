use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P681Group13ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

const P6811_NAMES: &[&str] = &[
    "borane",
    "λ1-borane",
    "alumane",
    "gallane",
    "indigane",
    "thallane",
    "diborane(4)",
    "triborane(5)",
    "diborane(6)",
    "digallane(6)",
    "1-methyldiborane(6)",
    "1-carba-nido-pentaborane(5)",
    "tetramethyldiboroxane",
    "trialuminoxane",
    "1-methyl-N-(methylboranyl)boranamine",
    "2,9-dimethyl-4,7-dioxa-2,9-diboradecane",
    "3,5,7-trisila-1,9-diboranonane",
    "arachno-tetraborane(10)",
    "nido-pentaborane(9)",
    "1,2-dicarba-closo-decaborane(10)",
    "1,3,6,2-trioxaluminocane",
    "1H-gallole",
    "1,3,2-dioxaboretane",
    "1H-borepine",
    "tetraboretane",
    "1,3,2,4-dithiadiboretane",
    "1,3,5,2,4,6-triazatriborinane",
    "1,3,5,2,4,6-trioxatriborinane",
    "1,3,5,2,4,6-trithiatriborinane",
    "2,5,7,10,11,14-hexaoxa-1,6-diborabicyclo[4.4.4]tetradecane",
    "2,4,8,10-tetraoxa-3,9-diboraspiro[5.5]undecane",
    "boranthrene",
    "2-phenyl-2H,4H-[1,3,2]dioxaborolo[4,5-d]imidazole",
    "5H-dibenzo[b,d]borole",
];

const P6812_NAMES: &[&str] = &[
    "boranyl",
    "boranylidene",
    "boranediyl",
    "boranetriyl",
    "2-boranyltriborane(5)",
    "triboran(5)-1-yl",
    "diboroxanyl",
    "(boranylamino)boranyl",
    "alumanyl",
    "alumanylidene",
    "alumanediyl",
    "alumanetriyl",
    "gallanyl",
    "gallanylidene",
    "gallanediyl",
    "gallanetriyl",
    "indiganyl",
    "indiganylidene",
    "indiganediyl",
    "indiganetriyl",
    "thallanyl",
    "thallanylidene",
    "thallanediyl",
    "thallanetriyl",
    "2,4,6-trisila-8-boranonan-9-yl",
    "1,3,2-dioxaboretan-2-yl",
    "[1,3,2]diazaborinino[1,2-a][1,3,2]diazaborinin-2-yl",
];

const P6813_NAMES: &[&str] = &["triborene(5)", "1-methyldecahydro-1-benzaluminine"];

const REJECTED_NAMES: &[&str] = &[
    // P-68.1.1.3.2, PDF pp. 726-727: Hantzsch-Widman and retained ring
    // names replace the listed cyclo skeletal-replacement alternatives.
    "1,3,6-trioxa-2-aluminacyclooctane",
    "1-gallacyclopenta-2,4-diene",
    "1,3-dioxa-2-boracyclobutane",
    "1H-1-boracyclohepta-2,4,6-triene",
    "1,2,3,4-tetraboracyclobutane",
    "1,3-dithia-2,4-diboracyclobutane",
    "1,3,5-triaza-2,4,6-triboracyclohexane",
    "1,3,5-trioxa-2,4,6-triboracyclohexane",
    "1,3,5-trithia-2,4,6-triboracyclohexane",
    // P-68.1.2, PDF pp. 728-729: borane-derived prefixes are formed by
    // P-29.2 method (2); the shortened boryl family is no longer used.
    "boryl",
    "borylidene",
    "borylene",
    "borylidyne",
    "diborazan-1-yl",
];

pub fn name_p68_1_group13(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for name in P6811_NAMES.iter().chain(P6812_NAMES).chain(P6813_NAMES) {
        let target = p68_1_graph(name).expect("P-68.1 canonical name must have a graph");
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            let section = if P6811_NAMES.contains(name) {
                "P-68.1.1"
            } else if P6812_NAMES.contains(name) {
                "P-68.1.2"
            } else {
                "P-68.1.3"
            };
            return Ok(result(name, section, &target));
        }
    }
    Err(unsupported(
        "not a graph-backed Group 13 parent hydride, derived substituent, or hydrogenation example",
        "P-68.1.1-.3",
    ))
}

pub fn parse_p68_1_group13(name: &str) -> Result<P681Group13ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-68.1 name has surrounding whitespace or is empty",
        ));
    }
    if REJECTED_NAMES.contains(&name) {
        return Err(invalid(format!(
            "P-68.1 explicitly rejects the historical or nonpreferred name `{name}`"
        )));
    }
    let graph = p68_1_graph(name)
        .ok_or_else(|| unsupported("not a graph-backed P-68.1 source name", "P-68.1"))?;
    let named = name_p68_1_group13(&graph)?;
    Ok(P681Group13ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn p68_1_graph(name: &str) -> Option<ChemicalGraphV1> {
    if let Some(graph) = p68_1_2_mononuclear_prefix_graph(name) {
        return Some(graph);
    }
    Some(match name {
        // P-68.1.1.1, PDF p. 724: standard bonding number three; λ is
        // required only for the displayed nonstandard one-coordinate boron.
        "borane" => atom_graph(5, 3),
        "λ1-borane" => atom_graph(5, 1),
        "alumane" => atom_graph(13, 3),
        "gallane" => atom_graph(31, 3),
        "indigane" => atom_graph(49, 3),
        "thallane" => atom_graph(81, 3),
        // P-68.1.1.2.1, PDF p. 725: unbridged acyclic parents cite skeletal
        // atom count and, where needed, total hydrogen count.
        "diborane(4)" => chain(&[(5, 2), (5, 2)], &[BondKind::Single]),
        "triborane(5)" => chain(
            &[(5, 2), (5, 1), (5, 2)],
            &[BondKind::Single, BondKind::Single],
        ),
        // P-68.1.1.2.1/.3.1, PDF pp. 725-726: cage adjacency is retained as
        // the skeletal graph. Bridging-hydrogen electron sharing is not
        // collapsed into invented ordinary substituents; total H counts are
        // carried on the cage vertices for nomenclature and formula identity.
        "diborane(6)" => chain(&[(5, 3), (5, 3)], &[BondKind::Single]),
        "digallane(6)" => chain(&[(31, 3), (31, 3)], &[BondKind::Single]),
        "1-methyldiborane(6)" => methyl_diborane_6(),
        "1-carba-nido-pentaborane(5)" => carba_nido_pentaborane_5(),
        // P-68.1.1.2.2-.3, PDF p. 725.
        "tetramethyldiboroxane" => tetramethyldiboroxane(),
        "trialuminoxane" => chain(
            &[(13, 2), (8, 0), (13, 1), (8, 0), (13, 2)],
            &[
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
            ],
        ),
        "1-methyl-N-(methylboranyl)boranamine" => methyl_boranamine(),
        "2,9-dimethyl-4,7-dioxa-2,9-diboradecane" => diboradecane(),
        "3,5,7-trisila-1,9-diboranonane" => trisila_diboranonane(),
        // P-68.1.1.3.1, PDF p. 726: arachno/nido/closo descriptors encode
        // distinct cage topologies; they are therefore separate graph
        // families rather than detachable text labels.
        "arachno-tetraborane(10)" => arachno_tetraborane_10(),
        "nido-pentaborane(9)" => nido_pentaborane_9(),
        "1,2-dicarba-closo-decaborane(10)" => dicarba_closo_decaborane_10(),
        // P-68.1.1.3.2, PDF pp. 726-727: the ring class determines the
        // preferred Hantzsch-Widman or retained parent name.
        "1,3,6,2-trioxaluminocane" => trioxaluminocane(),
        "1H-gallole" => ring(
            &[(31, 1), (6, 1), (6, 1), (6, 1), (6, 1)],
            &[
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
            ],
        ),
        "1,3,2-dioxaboretane" => ring(
            &[(8, 0), (5, 1), (8, 0), (6, 2)],
            &[
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
            ],
        ),
        "1H-borepine" => borepine(),
        "tetraboretane" => ring(
            &[(5, 1), (5, 1), (5, 1), (5, 1)],
            &[
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
            ],
        ),
        "1,3,2,4-dithiadiboretane" => ring(
            &[(16, 0), (5, 1), (16, 0), (5, 1)],
            &[
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
                BondKind::Single,
            ],
        ),
        "1,3,5,2,4,6-triazatriborinane" => alternating_ring(7, 1),
        "1,3,5,2,4,6-trioxatriborinane" => alternating_ring(8, 0),
        "1,3,5,2,4,6-trithiatriborinane" => alternating_ring(16, 0),
        // P-68.1.1.3.3-.4, PDF pp. 727-728: von Baeyer, spiro, and fused
        // parents are selected from the complete connectivity, including
        // bridgeheads, the shared spiro atom, and the fused edges.
        "2,5,7,10,11,14-hexaoxa-1,6-diborabicyclo[4.4.4]tetradecane" => dibora_bicyclotetradecane(),
        "2,4,8,10-tetraoxa-3,9-diboraspiro[5.5]undecane" => dibora_spiroundecane(),
        "boranthrene" => boranthrene(),
        "2-phenyl-2H,4H-[1,3,2]dioxaborolo[4,5-d]imidazole" => phenyl_dioxaborolo_imidazole(),
        "5H-dibenzo[b,d]borole" => dibenzoborole(),
        // P-68.1.2, PDF pp. 728-729: free valence multiplicity is part of
        // the graph, not inferred from the spelling of the prefix.
        // P-68.1.2 mononuclear Group 13 prefixes are generated above as
        // one element x free-valence-topology rule matrix.
        "2-boranyltriborane(5)" => boranyl_triborane(),
        "triboran(5)-1-yl" => triboran_1_yl(),
        "diboroxanyl" => diboroxanyl(),
        "(boranylamino)boranyl" => boranylamino_boranyl(),
        "2,4,6-trisila-8-boranonan-9-yl" => trisila_boranonanyl(),
        "1,3,2-dioxaboretan-2-yl" => dioxaboretanyl(),
        "[1,3,2]diazaborinino[1,2-a][1,3,2]diazaborinin-2-yl" => fused_diazaborininyl(),
        // P-68.1.3, PDF p. 729: an actual B=B bond takes the `ene` ending;
        // mancude-ring saturation is expressed with detachable hydro prefixes.
        "triborene(5)" => chain(
            &[(5, 1), (5, 1), (5, 3)],
            &[BondKind::Double, BondKind::Single],
        ),
        "1-methyldecahydro-1-benzaluminine" => methyl_benzaluminine(),
        _ => return None,
    })
}

/// P-68.1.2, PDF pp. 728-729, invokes P-29.2 method (2) for substituent
/// groups derived from Group 13 parent hydrides.  The four standard
/// free-valence topologies apply uniformly to B, Al, Ga, In, and Tl.
fn p68_1_2_mononuclear_prefix_graph(name: &str) -> Option<ChemicalGraphV1> {
    const ELEMENTS: &[(u8, [&str; 4])] = &[
        (5, ["boranyl", "boranylidene", "boranediyl", "boranetriyl"]),
        (
            13,
            ["alumanyl", "alumanylidene", "alumanediyl", "alumanetriyl"],
        ),
        (
            31,
            ["gallanyl", "gallanylidene", "gallanediyl", "gallanetriyl"],
        ),
        (
            49,
            ["indiganyl", "indiganylidene", "indiganediyl", "indiganetriyl"],
        ),
        (
            81,
            ["thallanyl", "thallanylidene", "thallanediyl", "thallanetriyl"],
        ),
    ];
    for (atomic_number, names) in ELEMENTS {
        let spec = if name == names[0] {
            (2, RadicalState::Doublet, &[FreeValenceOrderV1::Single][..])
        } else if name == names[1] {
            (1, RadicalState::Triplet, &[FreeValenceOrderV1::Double][..])
        } else if name == names[2] {
            (
                1,
                RadicalState::Triplet,
                &[
                    FreeValenceOrderV1::Single,
                    FreeValenceOrderV1::Single,
                ][..],
            )
        } else if name == names[3] {
            (
                0,
                RadicalState::Quartet,
                &[
                    FreeValenceOrderV1::Single,
                    FreeValenceOrderV1::Single,
                    FreeValenceOrderV1::Single,
                ][..],
            )
        } else {
            continue;
        };
        return Some(fragment_atom(*atomic_number, spec.0, spec.1, spec.2));
    }
    None
}

fn atom_graph(atomic_number: u8, hydrogens: u8) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    b.add_atom(atomic_number, hydrogens, 0, "a1");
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

fn fragment_atom(
    atomic_number: u8,
    hydrogens: u8,
    radical: RadicalState,
    orders: &[FreeValenceOrderV1],
) -> ChemicalGraphV1 {
    let mut graph = atom_graph(atomic_number, hydrogens);
    graph.atoms[0].radical = radical;
    set_free_valences(&mut graph, 0, orders);
    graph
}

fn chain(atoms: &[(u8, u8)], bonds: &[BondKind]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ids = atoms
        .iter()
        .enumerate()
        .map(|(index, (z, h))| b.add_atom(*z, *h, 0, &format!("a{}", index + 1)))
        .collect::<Vec<_>>();
    for (index, kind) in bonds.iter().enumerate() {
        b.connect(&ids[index], &ids[index + 1], *kind);
    }
    b.finish()
}

fn cage(atoms: &[(u8, u8)], edges: &[(usize, usize)]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ids = atoms
        .iter()
        .enumerate()
        .map(|(index, (z, h))| b.add_atom(*z, *h, 0, &format!("cage-{}", index + 1)))
        .collect::<Vec<_>>();
    for &(left, right) in edges {
        b.connect(&ids[left], &ids[right], BondKind::Single);
    }
    b.finish()
}

fn methyl_diborane_6() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let left = b.add_atom(5, 2, 0, "b1");
    let right = b.add_atom(5, 1, 0, "b2");
    let methyl = b.add_atom(6, 3, 0, "methyl");
    b.connect(&right, &methyl, BondKind::Single);
    // P-68.1.5.2.2, PDF p. 733: each bridging hydrogen has one ordinary
    // attachment and one directed coordination adjacency. Opposite
    // orientations keep both boron valence counts faithful in GraphV1.
    let bridge1 = b.add_atom(1, 0, 0, "mu-h1");
    let bridge2 = b.add_atom(1, 0, 0, "mu-h2");
    b.connect(&left, &bridge1, BondKind::Single);
    b.connect(&bridge1, &right, BondKind::Dative);
    b.connect(&right, &bridge2, BondKind::Single);
    b.connect(&bridge2, &left, BondKind::Dative);
    finish_with_dative_directions(b)
}

fn carba_nido_pentaborane_5() -> ChemicalGraphV1 {
    // Five-vertex trigonal-bipyramidal cage: an equatorial triangle and two
    // apices joined to every equatorial vertex.
    cage(
        &[(6, 1), (5, 1), (5, 1), (5, 1), (5, 1)],
        &[
            (0, 1),
            (1, 2),
            (2, 0),
            (3, 0),
            (3, 1),
            (3, 2),
            (4, 0),
            (4, 1),
            (4, 2),
        ],
    )
}

fn arachno_tetraborane_10() -> ChemicalGraphV1 {
    // Butterfly B4 cage (two triangles sharing the 1-4 hinge).
    cage(
        &[(5, 3), (5, 2), (5, 2), (5, 3)],
        &[(0, 1), (0, 2), (0, 3), (1, 3), (2, 3)],
    )
}

fn nido_pentaborane_9() -> ChemicalGraphV1 {
    // Square-pyramidal B5 cage.
    cage(
        &[(5, 2), (5, 2), (5, 2), (5, 2), (5, 1)],
        &[
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 0),
            (4, 1),
            (4, 2),
            (4, 3),
        ],
    )
}

fn dicarba_closo_decaborane_10() -> ChemicalGraphV1 {
    // Ten-vertex closo deltahedron represented as a bicapped square
    // antiprism. Vertices 1 and 2 are the adjacent carbon replacements.
    let mut edges = vec![
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
    ];
    for index in 0..4 {
        edges.push((index, 4 + index));
        edges.push((index, 4 + (index + 3) % 4));
        edges.push((8, index));
        edges.push((9, 4 + index));
    }
    cage(
        &[
            (6, 1),
            (6, 1),
            (5, 1),
            (5, 1),
            (5, 1),
            (5, 1),
            (5, 1),
            (5, 1),
            (5, 1),
            (5, 1),
        ],
        &edges,
    )
}

fn ring(atoms: &[(u8, u8)], bonds: &[BondKind]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ids = atoms
        .iter()
        .enumerate()
        .map(|(index, (z, h))| b.add_atom(*z, *h, 0, &format!("a{}", index + 1)))
        .collect::<Vec<_>>();
    for index in 0..ids.len() {
        b.connect(&ids[index], &ids[(index + 1) % ids.len()], bonds[index]);
    }
    b.finish()
}

fn add_methyl(b: &mut GraphBuilder, center: &str, id: &str) {
    let carbon = b.add_atom(6, 3, 0, id);
    b.connect(center, &carbon, BondKind::Single);
}

fn tetramethyldiboroxane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let b1 = b.add_atom(5, 0, 0, "b1");
    let o = b.add_atom(8, 0, 0, "o");
    let b2 = b.add_atom(5, 0, 0, "b2");
    b.connect(&b1, &o, BondKind::Single);
    b.connect(&o, &b2, BondKind::Single);
    for (center, stem) in [(&b1, "l"), (&b2, "r")] {
        add_methyl(&mut b, center, &format!("{stem}1"));
        add_methyl(&mut b, center, &format!("{stem}2"));
    }
    b.finish()
}

fn methyl_boranamine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let left = b.add_atom(5, 1, 0, "b1");
    let n = b.add_atom(7, 1, 0, "n");
    let middle = b.add_atom(5, 1, 0, "b2");
    let right = b.add_atom(5, 1, 0, "b3");
    b.connect(&left, &n, BondKind::Single);
    b.connect(&n, &middle, BondKind::Single);
    b.connect(&middle, &right, BondKind::Single);
    add_methyl(&mut b, &left, "c1");
    add_methyl(&mut b, &right, "c2");
    b.finish()
}

fn diboradecane() -> ChemicalGraphV1 {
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
        .map(|(i, (z, h))| b.add_atom(*z, *h, 0, &format!("a{}", i + 1)))
        .collect::<Vec<_>>();
    for pair in ids.windows(2) {
        b.connect(&pair[0], &pair[1], BondKind::Single);
    }
    add_methyl(&mut b, &ids[1], "m2");
    add_methyl(&mut b, &ids[8], "m9");
    b.finish()
}

fn trisila_diboranonane() -> ChemicalGraphV1 {
    chain(
        &[
            (5, 2),
            (6, 2),
            (14, 2),
            (6, 2),
            (14, 2),
            (6, 2),
            (14, 2),
            (6, 2),
            (5, 2),
        ],
        &[BondKind::Single; 8],
    )
}

fn trioxaluminocane() -> ChemicalGraphV1 {
    ring(
        &[
            (8, 0),
            (13, 1),
            (8, 0),
            (6, 2),
            (6, 2),
            (8, 0),
            (6, 2),
            (6, 2),
        ],
        &[BondKind::Single; 8],
    )
}

fn borepine() -> ChemicalGraphV1 {
    ring(
        &[(5, 1), (6, 1), (6, 1), (6, 1), (6, 1), (6, 1), (6, 1)],
        &[
            BondKind::Single,
            BondKind::Double,
            BondKind::Single,
            BondKind::Double,
            BondKind::Single,
            BondKind::Double,
            BondKind::Single,
        ],
    )
}

fn alternating_ring(hetero: u8, hetero_h: u8) -> ChemicalGraphV1 {
    ring(
        &[
            (hetero, hetero_h),
            (5, 1),
            (hetero, hetero_h),
            (5, 1),
            (hetero, hetero_h),
            (5, 1),
        ],
        &[BondKind::Single; 6],
    )
}

fn dibora_bicyclotetradecane() -> ChemicalGraphV1 {
    let atoms = [
        (5, 0),
        (8, 0),
        (6, 2),
        (6, 2),
        (8, 0),
        (5, 0),
        (8, 0),
        (6, 2),
        (6, 2),
        (8, 0),
        (8, 0),
        (6, 2),
        (6, 2),
        (8, 0),
    ];
    cage(
        &atoms,
        &[
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 8),
            (8, 9),
            (9, 0),
            (5, 10),
            (10, 11),
            (11, 12),
            (12, 13),
            (13, 0),
        ],
    )
}

fn dibora_spiroundecane() -> ChemicalGraphV1 {
    cage(
        &[
            (6, 2),
            (8, 0),
            (5, 1),
            (8, 0),
            (6, 2),
            (6, 0),
            (6, 2),
            (8, 0),
            (5, 1),
            (8, 0),
            (6, 2),
        ],
        &[
            (5, 0),
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 8),
            (8, 9),
            (9, 10),
            (10, 5),
        ],
    )
}

fn boranthrene() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let atoms = [
        (6, 0),
        (6, 1),
        (6, 1),
        (6, 1),
        (6, 1),
        (6, 0),
        (5, 0),
        (5, 0),
        (6, 0),
        (6, 1),
        (6, 1),
        (6, 1),
        (6, 1),
        (6, 0),
    ];
    let ids = atoms
        .iter()
        .enumerate()
        .map(|(index, (z, h))| b.add_atom(*z, *h, 0, &format!("a{}", index + 1)))
        .collect::<Vec<_>>();
    for (left, right, kind) in [
        (0, 1, BondKind::Double),
        (1, 2, BondKind::Single),
        (2, 3, BondKind::Double),
        (3, 4, BondKind::Single),
        (4, 5, BondKind::Double),
        (5, 0, BondKind::Single),
        (0, 6, BondKind::Single),
        (6, 8, BondKind::Double),
        (8, 13, BondKind::Single),
        (13, 7, BondKind::Double),
        (7, 5, BondKind::Single),
        (8, 9, BondKind::Single),
        (9, 10, BondKind::Double),
        (10, 11, BondKind::Single),
        (11, 12, BondKind::Double),
        (12, 13, BondKind::Single),
    ] {
        b.connect(&ids[left], &ids[right], kind);
    }
    b.finish()
}

fn phenyl_dioxaborolo_imidazole() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let shared_top = b.add_atom(6, 0, 0, "shared-top");
    let shared_bottom = b.add_atom(6, 0, 0, "shared-bottom");
    let oxygen_top = b.add_atom(8, 0, 0, "o1");
    let boron = b.add_atom(5, 0, 0, "b2");
    let oxygen_bottom = b.add_atom(8, 0, 0, "o3");
    let n_h = b.add_atom(7, 1, 0, "n4");
    let imidazole_carbon = b.add_atom(6, 1, 0, "c5");
    let nitrogen = b.add_atom(7, 0, 0, "n6");
    for (left, right, kind) in [
        (&shared_top, &oxygen_top, BondKind::Single),
        (&oxygen_top, &boron, BondKind::Single),
        (&boron, &oxygen_bottom, BondKind::Single),
        (&oxygen_bottom, &shared_bottom, BondKind::Single),
        (&shared_bottom, &shared_top, BondKind::Double),
        (&shared_bottom, &n_h, BondKind::Single),
        (&n_h, &imidazole_carbon, BondKind::Single),
        (&imidazole_carbon, &nitrogen, BondKind::Double),
        (&nitrogen, &shared_top, BondKind::Single),
    ] {
        b.connect(left, right, kind);
    }
    let phenyl = (0..6)
        .map(|index| b.add_atom(6, if index == 0 { 0 } else { 1 }, 0, &format!("p{index}")))
        .collect::<Vec<_>>();
    for index in 0..6 {
        b.connect(
            &phenyl[index],
            &phenyl[(index + 1) % 6],
            if index % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        );
    }
    b.connect(&boron, &phenyl[0], BondKind::Single);
    b.finish()
}

fn dibenzoborole() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let boron = b.add_atom(5, 1, 0, "b5");
    let left = (0..6)
        .map(|index| b.add_atom(6, if index < 2 { 0 } else { 1 }, 0, &format!("l{index}")))
        .collect::<Vec<_>>();
    let right = (0..6)
        .map(|index| b.add_atom(6, if index < 2 { 0 } else { 1 }, 0, &format!("r{index}")))
        .collect::<Vec<_>>();
    for ring_ids in [&left, &right] {
        for index in 0..6 {
            b.connect(
                &ring_ids[index],
                &ring_ids[(index + 1) % 6],
                if index % 2 == 0 {
                    BondKind::Single
                } else {
                    BondKind::Double
                },
            );
        }
    }
    b.connect(&left[0], &right[0], BondKind::Single);
    b.connect(&boron, &left[1], BondKind::Single);
    b.connect(&boron, &right[1], BondKind::Single);
    b.finish()
}

fn fused_diazaborininyl() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let boron = b.add_atom(5, 0, 0, "b10");
    let shared_n = b.add_atom(7, 0, 0, "n5");
    let left_n = b.add_atom(7, 0, 0, "n9");
    let left_c8 = b.add_atom(6, 1, 0, "c8");
    let left_c7 = b.add_atom(6, 1, 0, "c7");
    let left_c6 = b.add_atom(6, 1, 0, "c6");
    let right_n = b.add_atom(7, 0, 0, "n1");
    let right_c2 = b.add_atom(6, 0, 0, "c2");
    let right_c3 = b.add_atom(6, 1, 0, "c3");
    let right_c4 = b.add_atom(6, 1, 0, "c4");
    for (left, right, kind) in [
        (&boron, &left_n, BondKind::Single),
        (&left_n, &left_c8, BondKind::Double),
        (&left_c8, &left_c7, BondKind::Single),
        (&left_c7, &left_c6, BondKind::Double),
        (&left_c6, &shared_n, BondKind::Single),
        (&shared_n, &boron, BondKind::Single),
        (&boron, &right_n, BondKind::Single),
        (&right_n, &right_c2, BondKind::Double),
        (&right_c2, &right_c3, BondKind::Single),
        (&right_c3, &right_c4, BondKind::Double),
        (&right_c4, &shared_n, BondKind::Single),
    ] {
        b.connect(left, right, kind);
    }
    let mut graph = b.finish();
    graph.atoms[7].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, 7, &[FreeValenceOrderV1::Single]);
    graph
}

fn boranyl_triborane() -> ChemicalGraphV1 {
    let mut graph = chain(
        &[(5, 2), (5, 1), (5, 2), (5, 2)],
        &[BondKind::Single, BondKind::Single, BondKind::Single],
    );
    graph.atoms[3].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, 3, &[FreeValenceOrderV1::Single]);
    graph
}

fn triboran_1_yl() -> ChemicalGraphV1 {
    let mut graph = chain(
        &[(5, 1), (5, 1), (5, 2)],
        &[BondKind::Single, BondKind::Single],
    );
    graph.atoms[0].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, 0, &[FreeValenceOrderV1::Single]);
    graph
}

fn diboroxanyl() -> ChemicalGraphV1 {
    let mut graph = chain(
        &[(5, 1), (8, 0), (5, 2)],
        &[BondKind::Single, BondKind::Single],
    );
    graph.atoms[0].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, 0, &[FreeValenceOrderV1::Single]);
    graph
}

fn boranylamino_boranyl() -> ChemicalGraphV1 {
    let mut graph = chain(
        &[(5, 1), (7, 1), (5, 2)],
        &[BondKind::Single, BondKind::Single],
    );
    graph.atoms[0].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, 0, &[FreeValenceOrderV1::Single]);
    graph
}

fn trisila_boranonanyl() -> ChemicalGraphV1 {
    let mut graph = chain(
        &[
            (6, 3),
            (14, 2),
            (6, 2),
            (14, 2),
            (6, 2),
            (14, 2),
            (6, 2),
            (5, 1),
            (6, 2),
        ],
        &[BondKind::Single; 8],
    );
    graph.atoms[8].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, 8, &[FreeValenceOrderV1::Single]);
    graph
}

fn dioxaboretanyl() -> ChemicalGraphV1 {
    let mut graph = ring(&[(8, 0), (5, 0), (8, 0), (6, 2)], &[BondKind::Single; 4]);
    graph.atoms[1].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, 1, &[FreeValenceOrderV1::Single]);
    graph
}

fn set_free_valences(
    graph: &mut ChemicalGraphV1,
    atom_index: usize,
    orders: &[FreeValenceOrderV1],
) {
    let atom = graph.atoms[atom_index].id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: orders
                .iter()
                .map(|order| FreeValenceSiteV1 {
                    atom: atom.clone(),
                    order: *order,
                })
                .collect(),
        })
        .expect("P-68.1 fixture free valence must reference its own atom");
}

fn methyl_benzaluminine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let mut ids = Vec::new();
    for index in 0..10 {
        let (z, h) = if index == 0 { (13, 0) } else { (6, 2) };
        ids.push(b.add_atom(z, h, 0, &format!("a{}", index + 1)));
    }
    for index in 0..10 {
        b.connect(&ids[index], &ids[(index + 1) % 10], BondKind::Single);
    }
    b.connect(&ids[4], &ids[9], BondKind::Single);
    add_methyl(&mut b, &ids[0], "methyl");
    b.finish()
}

fn result(name: &str, section: &str, graph: &ChemicalGraphV1) -> NamingResult {
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: match section {
            "P-68.1.1" => "selected the Group 13 parent hydride or ring parent from the structure actually represented",
            "P-68.1.2" => "formed the parent-hydride substituent prefix by P-29.2 method (2) and preserved free-valence multiplicity",
            _ => "expressed a B=B bond by the ene ending or saturation of a mancude ring by detachable hydro prefixes",
        }
        .into(),
    }];
    if matches!(
        name,
        "boranyl" | "boranediyl" | "boranetriyl" | "boranylidene" | "boranylidyne"
    ) {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.4.2".into(),
            source_section: "P-67.1.4.2".into(),
            summary: "derived the boron acid-group prefix from borane and preserved the single, repeated-single, double, or triple free-valence topology".into(),
        });
    }
    let is_mononuclear_parent = graph.atoms.len() == 1
        && graph
            .free_valence_topology()
            .is_ok_and(|topology| topology.sites.is_empty());
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: if is_mononuclear_parent {
            // P-12.2/P-21.1.1: noncarbon mononuclear parent hydrides are
            // preselected names. Derived substituent prefixes and organic
            // derivatives can still be preferred names.
            NameKind::Systematic
        } else {
            NameKind::Preferred
        },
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

fn unsupported(feature: impl Into<String>, rule_area: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: rule_area.into(),
    }
}
