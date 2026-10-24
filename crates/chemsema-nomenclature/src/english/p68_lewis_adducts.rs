use super::alkane::ALKANE_ROOTS;
use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{AtomV1, BondKind, ChemicalGraphV1, ComponentV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6816LewisRepresentation {
    UndefinedAssociation,
    Dative,
    Covalent,
    Zwitterionic,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6816AdductParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

const INTERMOLECULAR_NAMES: &[&str] = &[
    "trifluoroborane—water (1/2)",
    "N,N-dimethylmethanamine—trichloroborane (1/1)",
    "(ethylsulfanyl)ethane—methylborane (1/1)",
    "ethane-1,2-diamine—borane (1/2)",
    "ethane-1,2-diamine—bis(borane)",
    "ethanamine(N—B2)(N—B4)pentaborane(9) (2/1)",
    "N,N-dimethylmethanamine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)",
    "O-methylhydroxylamine(N—B)borane (1/1)",
    "N,N-dimethylphosphoramidous difluoride(P—B)tetraborane(8) (1/1)",
    "N-phenylurea(N′—B)borane (1/1)",
    "2,2′-bipyridine(N1,N1′—B)-10H-phenoxaborin-10-ylium perchlorate",
    "N,N,N′,N′-tetramethylguanidine(N′′—Ga)gallane (1/1)",
];

const INTRAMOLECULAR_NAMES: &[&str] = &[
    "(N—B)-2-aminoethyl dimethylborinate",
    "(O—B)-2-nitrophenyl borodichloridate",
    "(N—B)-1-aza-5-borabicyclo[3.3.3]undecane",
    "(O—B)-N-[(difluoroboranyl)oxy]-N-nitrosomethanamine",
    "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid",
    "[2(O—B)]bis[(4-oxopent-2-en-2-yl)oxy]boranylium chloride",
    "2,4-di-tert-butyl-6-[({2-[({(N—Ga)-3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)amino]ethyl}imino)methyl]phenol",
    "N1,N2-bis({3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)-2(N—Ga)-ethane-1,2-diamine",
];

const PRINTED_ALIASES: &[(&str, &str)] = &[
    (
        "boron trifluoride—bis(water)",
        "trifluoroborane—water (1/2)",
    ),
    ("trifluoridoboron dihydrate", "trifluoroborane—water (1/2)"),
    (
        "trichlorido(N,N-dimethylmethanamine-κN)boron",
        "N,N-dimethylmethanamine—trichloroborane (1/1)",
    ),
    (
        "[(ethylsulfanyl-κS)ethane]dihydridomethanidoboron",
        "(ethylsulfanyl)ethane—methylborane (1/1)",
    ),
    (
        "2,4-bis(ethanamine-κN)-2,3:2,5:3,4:4,5-tetra-μH-nido-pentaborane(9)",
        "ethanamine(N—B2)(N—B4)pentaborane(9) (2/1)",
    ),
    (
        "μ-(ethane-1,2-diamine-1κN1,2κN2)-bis(trihydridoboron)",
        "ethane-1,2-diamine—borane (1/2)",
    ),
    (
        "(trimethyl)amine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)",
        "N,N-dimethylmethanamine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)",
    ),
    (
        "(N,N-dimethylmethanamine)decahydrido[(methylsulfanyl)methane]dodecaboron",
        "N,N-dimethylmethanamine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)",
    ),
    (
        "trihydrido(O-methylhydroxylamine-κN)boron",
        "O-methylhydroxylamine(N—B)borane (1/1)",
    ),
    (
        "(N,N-dimethylphosphoramidous difluoride-κP)octahydridotetraboron",
        "N,N-dimethylphosphoramidous difluoride(P—B)tetraborane(8) (1/1)",
    ),
    (
        "trihydrido(N-phenylurea-κN′)boron",
        "N-phenylurea(N′—B)borane (1/1)",
    ),
    (
        "(2,2′-bipyridine-κ2N1,N1′)[2,2′-oxybis(benzen-1-ido-κC1)]boron(1+) perchlorate",
        "2,2′-bipyridine(N1,N1′—B)-10H-phenoxaborin-10-ylium perchlorate",
    ),
    (
        "trihydrido[N,N,N′,N′-tetramethylguanidine-κN′′]gallium",
        "N,N,N′,N′-tetramethylguanidine(N′′—Ga)gallane (1/1)",
    ),
    (
        "(2-amino-κN-ethan-1-olato-κO)dimethanidoboron",
        "(N—B)-2-aminoethyl dimethylborinate",
    ),
    (
        "(O—B)dichloro(2-nitrophenoxy)borane",
        "(O—B)-2-nitrophenyl borodichloridate",
    ),
    (
        "dichlorido(2-nitro-κO-phenolato-κO)boron",
        "(O—B)-2-nitrophenyl borodichloridate",
    ),
    (
        "[3,3′,3′′-nitrilo-κN-tris(propan-1-yl-κC1)]boron",
        "(N—B)-1-aza-5-borabicyclo[3.3.3]undecane",
    ),
    (
        "[3,3′,3′′-nitrilo-κN-tris(propan-1-ido-κC1)]boron",
        "(N—B)-1-aza-5-borabicyclo[3.3.3]undecane",
    ),
    (
        "difluorido(N-nitroso-κO-N-oxido-κO-methanamine)boron",
        "(O—B)-N-[(difluoroboranyl)oxy]-N-nitrosomethanamine",
    ),
    (
        "(N3—B)[2-(1H-benzimidazol-2-yl)phenyl]boronic acid",
        "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid",
    ),
    (
        "[2-(1H-1,3-benzimidazol-2-yl-κN3)benzen-1-ido-κC1]dihydroxidoboron",
        "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid",
    ),
    (
        "[2-(1H-benzimidazol-2-yl-κN3)benzen-1-ido-κC1]dihydroxidoboron",
        "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid",
    ),
    (
        "bis(4-oxo-κO-pent-2-en-2-olato-κO)boron(1+) chloride",
        "[2(O—B)]bis[(4-oxopent-2-en-2-yl)oxy]boranylium chloride",
    ),
    (
        "[2,4-di-tert-butyl-6-{[{2-{[(3,5-di-tert-butyl-2-hydroxyphenyl)methylidene]amino}ethyl}imino-κN]methyl}phenolato-κO]diethanidogallium",
        "2,4-di-tert-butyl-6-[({2-[({(N—Ga)-3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)amino]ethyl}imino)methyl]phenol",
    ),
    (
        "(μ-{2,2′-[ethane-1,2-diylbis(azanylylidene-1κN1:2κN2-methanylylidene)]bis(4,6-di-tert-butylphenolato-1κO:2κO′)})bis[di(ethanido-1κ2C1,2κ2C1)gallium]",
        "N1,N2-bis({3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)-2(N—Ga)-ethane-1,2-diamine",
    ),
];

const REJECTED_NAMES: &[&str] = &["(N3—B)-2-(dihydroxyboranyl)phenylbenzimidazole"];

pub fn p68_1_6_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub fn p68_1_6_lewis_representation(
    graph: &ChemicalGraphV1,
    donor: &str,
    acceptor: &str,
) -> Result<P6816LewisRepresentation, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let donor_atom = graph
        .atoms
        .iter()
        .find(|atom| atom.id == donor)
        .ok_or_else(|| invalid(format!("missing donor atom `{donor}`")))?;
    let acceptor_atom = graph
        .atoms
        .iter()
        .find(|atom| atom.id == acceptor)
        .ok_or_else(|| invalid(format!("missing acceptor atom `{acceptor}`")))?;
    let bond = graph.bonds.iter().find(|bond| {
        (bond.atoms[0] == donor && bond.atoms[1] == acceptor)
            || (bond.atoms[0] == acceptor && bond.atoms[1] == donor)
    });
    match bond {
        None if graph.components.len() > 1 => Ok(P6816LewisRepresentation::UndefinedAssociation),
        None => Err(invalid(
            "donor and acceptor are in one component but have no drawn connection",
        )),
        Some(bond) if bond.kind == BondKind::Dative => {
            let expected = format!("{donor}->{acceptor}");
            if bond.dative_direction.as_deref() != Some(expected.as_str()) {
                return Err(invalid(
                    "P-68.1.6 requires the dative arrow to run donor-to-acceptor",
                ));
            }
            Ok(P6816LewisRepresentation::Dative)
        }
        Some(bond)
            if bond.kind == BondKind::Single
                && donor_atom.formal_charge > 0
                && acceptor_atom.formal_charge < 0 =>
        {
            Ok(P6816LewisRepresentation::Zwitterionic)
        }
        Some(bond) if bond.kind == BondKind::Single => Ok(P6816LewisRepresentation::Covalent),
        Some(_) => Err(invalid(
            "P-68.1.6 Lewis attachment is not drawn as a dative or single bond",
        )),
    }
}

pub fn name_p68_1_6_adduct(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for name in INTERMOLECULAR_NAMES.iter().chain(INTRAMOLECULAR_NAMES) {
        let target = graph_for(name).expect("P-68.1.6 canonical name must have a graph");
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(
                name,
                if INTERMOLECULAR_NAMES.contains(name) {
                    "P-68.1.6.2"
                } else {
                    "P-68.1.6.3"
                },
            ));
        }
    }
    for candidate in p68_1_6_generated_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(result(&candidate.name, "P-68.1.6.2"));
        }
    }
    Err(unsupported("not a graph-backed P-68.1.6 Lewis adduct"))
}

pub fn parse_p68_1_6_adduct(name: &str) -> Result<P6816AdductParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-68.1.6 name has surrounding whitespace or is empty",
        ));
    }
    if REJECTED_NAMES.contains(&name) {
        return Err(invalid(format!(
            "P-68.1.6 explicitly rejects the name `{name}`"
        )));
    }
    let generated = p68_1_6_generated_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name);
    let graph = graph_for(name)
        .or_else(|| generated.map(|candidate| candidate.graph))
        .ok_or_else(|| unsupported("not a graph-backed P-68.1.6 source name"))?;
    let named = name_p68_1_6_adduct(&graph)?;
    Ok(P6816AdductParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Systematic,
    })
}

struct P6816GeneratedAdduct {
    name: String,
    graph: ChemicalGraphV1,
}

fn p68_1_6_generated_candidates() -> Vec<P6816GeneratedAdduct> {
    p68_1_6_trialkylamine_trihaloborane_candidates()
        .into_iter()
        .chain(p68_1_6_trihaloborane_water_candidates())
        .chain(p68_1_6_alkanediamine_bis_borane_candidates())
        .collect()
}

fn p68_1_6_alkanediamine_bis_borane_candidates() -> Vec<P6816GeneratedAdduct> {
    // P-68.1.6.2, PDF p. 736: one diamine component donates through both
    // terminal nitrogens to two borane components. Preserve both prescribed
    // multiplicity spellings, with the terminal ratio form as the stable
    // canonical output, while deriving the donor locants from chain length.
    let mut candidates = Vec::new();
    for carbons in 3..ALKANE_ROOTS.len() {
        let diamine = format!(
            "{}ane-1,{carbons}-diamine",
            ALKANE_ROOTS[carbons]
        );
        let graph = p68_1_6_alkanediamine_bis_borane_graph(carbons as u8);
        candidates.push(P6816GeneratedAdduct {
            name: format!("{diamine}—borane (1/2)"),
            graph: graph.clone(),
        });
        candidates.push(P6816GeneratedAdduct {
            name: format!("{diamine}—bis(borane)"),
            graph,
        });
    }
    candidates
}

fn p68_1_6_alkanediamine_bis_borane_graph(carbons: u8) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let chain = (0..carbons)
        .map(|index| builder.add_atom(6, 2, 0, &format!("diamine-c{}", index + 1)))
        .collect::<Vec<_>>();
    for pair in chain.windows(2) {
        builder.connect(&pair[0], &pair[1], BondKind::Single);
    }
    let mut pairs = Vec::new();
    for (index, carbon) in [chain.first(), chain.last()].into_iter().flatten().enumerate() {
        let nitrogen = builder.add_atom(7, 2, 0, &format!("diamine-n{}", index + 1));
        let boron = builder.add_atom(5, 3, 0, &format!("borane-b{}", index + 1));
        builder.connect(carbon, &nitrogen, BondKind::Single);
        builder.connect(&nitrogen, &boron, BondKind::Dative);
        pairs.push((nitrogen, boron));
    }
    let mut graph = builder.finish();
    let pair_refs = pairs
        .iter()
        .map(|(donor, acceptor)| (donor.as_str(), acceptor.as_str()))
        .collect::<Vec<_>>();
    set_all_dative_directions(&mut graph, &pair_refs);
    graph
}

fn p68_1_6_trihaloborane_water_candidates() -> Vec<P6816GeneratedAdduct> {
    // P-68.1.6.1-.2, PDF pp. 735-736: undefined associations are distinct
    // components, component ratios are written after the name, and water is
    // the ordering exception cited last. Generate the 1/n hydrate family for
    // all four trihaloboranes without inventing a donor-acceptor bond.
    let mut candidates = Vec::new();
    for (halogen_atomic_number, acid_name) in [
        (9, "trifluoroborane"),
        (17, "trichloroborane"),
        (35, "tribromoborane"),
        (53, "triiodoborane"),
    ] {
        for water_count in 1..=4 {
            candidates.push(P6816GeneratedAdduct {
                name: format!("{acid_name}—water (1/{water_count})"),
                graph: p68_1_6_trihaloborane_water_graph(
                    halogen_atomic_number,
                    water_count,
                ),
            });
        }
    }
    candidates
}

fn p68_1_6_trihaloborane_water_graph(
    halogen_atomic_number: u8,
    water_count: u32,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let boron = builder.add_atom(5, 0, 0, "b");
    for index in 0..3 {
        let halogen = builder.add_atom(
            halogen_atomic_number,
            0,
            0,
            &format!("halogen-{index}"),
        );
        builder.connect(&boron, &halogen, BondKind::Single);
    }
    let mut graph = builder.finish();
    graph.atoms.push(AtomV1 {
        id: "water-o".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 2,
    });
    graph.components.push(ComponentV1 {
        id: "water".into(),
        atoms: vec!["water-o".into()],
        count: water_count,
    });
    graph
}

fn p68_1_6_trialkylamine_trihaloborane_candidates() -> Vec<P6816GeneratedAdduct> {
    // P-68.1.6.1-.2, PDF pp. 735-736: a defined intermolecular Lewis
    // adduct cites the neutral base before the acid, joins their names with
    // an em dash, and appends the component ratio. Generate common tertiary
    // amine/trihaloborane adducts with an explicit N->B dative direction.
    let mut candidates = Vec::new();
    for (amine_name, carbons) in [
        ("N,N-dimethylmethanamine", 1),
        ("N,N-diethylethanamine", 2),
        ("N,N-dipropylpropan-1-amine", 3),
        ("N,N-dibutylbutan-1-amine", 4),
    ] {
        for (halogen_atomic_number, acid_name) in [
            (9, "trifluoroborane"),
            (17, "trichloroborane"),
            (35, "tribromoborane"),
            (53, "triiodoborane"),
        ] {
            candidates.push(P6816GeneratedAdduct {
                name: format!("{amine_name}—{acid_name} (1/1)"),
                graph: p68_1_6_trialkylamine_trihaloborane_graph(
                    carbons,
                    halogen_atomic_number,
                ),
            });
        }
    }
    candidates
}

fn p68_1_6_trialkylamine_trihaloborane_graph(
    alkyl_carbons: u8,
    halogen_atomic_number: u8,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let donor = builder.add_atom(7, 0, 0, "donor");
    for branch in 0..3 {
        let mut previous = donor.clone();
        for index in 0..alkyl_carbons {
            let carbon = builder.add_atom(
                6,
                if index + 1 == alkyl_carbons { 3 } else { 2 },
                0,
                &format!("alkyl-{branch}-{index}"),
            );
            builder.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    let acceptor = builder.add_atom(5, 0, 0, "acceptor");
    for index in 0..3 {
        let halogen = builder.add_atom(
            halogen_atomic_number,
            0,
            0,
            &format!("halogen-{index}"),
        );
        builder.connect(&acceptor, &halogen, BondKind::Single);
    }
    connect_dative(builder, &donor, &acceptor)
}

fn graph_for(name: &str) -> Option<ChemicalGraphV1> {
    if let Some((_, canonical)) = PRINTED_ALIASES.iter().find(|(alias, _)| *alias == name) {
        return graph_for(canonical);
    }
    Some(match name {
        // P-68.1.6.2, PDF p. 736: undefined association is represented by
        // distinct components and the 1/2 ratio, with water last.
        "trifluoroborane—water (1/2)" => trifluoroborane_water(),
        "N,N-dimethylmethanamine—trichloroborane (1/1)" => trimethylamine_bcl3(),
        "(ethylsulfanyl)ethane—methylborane (1/1)" => diethylsulfide_methylborane(),
        "ethane-1,2-diamine—borane (1/2)" | "ethane-1,2-diamine—bis(borane)" => {
            ethylenediamine_bis_borane()
        }
        "ethanamine(N—B2)(N—B4)pentaborane(9) (2/1)" => ethanamine_pentaborane(),
        "N,N-dimethylmethanamine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)" => {
            trimethylamine_dimethylsulfide_dodecaborane()
        }
        "O-methylhydroxylamine(N—B)borane (1/1)" => o_methylhydroxylamine_borane(),
        "N,N-dimethylphosphoramidous difluoride(P—B)tetraborane(8) (1/1)" => {
            phosphoramidous_tetraborane()
        }
        "N-phenylurea(N′—B)borane (1/1)" => phenylurea_borane(),
        "2,2′-bipyridine(N1,N1′—B)-10H-phenoxaborin-10-ylium perchlorate" => {
            bipyridine_phenoxaborin_perchlorate()
        }
        "N,N,N′,N′-tetramethylguanidine(N′′—Ga)gallane (1/1)" => {
            tetramethylguanidine_gallane()
        }
        // P-68.1.6.3, PDF pp. 737-738: donor-acceptor symbols precede the
        // appropriate portion of one molecular name; no component ratio.
        "(N—B)-2-aminoethyl dimethylborinate" => aminoethyl_dimethylborinate(),
        "(O—B)-2-nitrophenyl borodichloridate" => nitrophenyl_borodichloridate(),
        "(N—B)-1-aza-5-borabicyclo[3.3.3]undecane" => aza_borabicycloundecane(),
        "(O—B)-N-[(difluoroboranyl)oxy]-N-nitrosomethanamine" => nitroso_difluoroboranyl(),
        "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid" => benzimidazolyl_boronic_acid(),
        "[2(O—B)]bis[(4-oxopent-2-en-2-yl)oxy]boranylium chloride" => {
            bis_oxopentenyl_boranylium_chloride()
        }
        "2,4-di-tert-butyl-6-[({2-[({(N—Ga)-3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)amino]ethyl}imino)methyl]phenol" => {
            gallium_salen(false)
        }
        "N1,N2-bis({3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)-2(N—Ga)-ethane-1,2-diamine" => {
            gallium_salen(true)
        }
        _ => return None,
    })
}

fn trifluoroborane_water() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let boron = b.add_atom(5, 0, 0, "b");
    for index in 0..3 {
        let fluorine = b.add_atom(9, 0, 0, &format!("f{index}"));
        b.connect(&boron, &fluorine, BondKind::Single);
    }
    let mut graph = b.finish();
    graph.atoms.push(AtomV1 {
        id: "water-o".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 2,
    });
    graph.components.push(ComponentV1 {
        id: "water".into(),
        atoms: vec!["water-o".into()],
        count: 2,
    });
    graph
}

fn trimethylamine_bcl3() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let donor = b.add_atom(7, 0, 0, "n");
    for index in 0..3 {
        add_methyl(&mut b, &donor, &format!("nm{index}"));
    }
    let acceptor = b.add_atom(5, 0, 0, "b");
    for index in 0..3 {
        let chlorine = b.add_atom(17, 0, 0, &format!("cl{index}"));
        b.connect(&acceptor, &chlorine, BondKind::Single);
    }
    connect_dative(b, &donor, &acceptor)
}

fn diethylsulfide_methylborane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let donor = b.add_atom(16, 0, 0, "s");
    add_ethyl(&mut b, &donor, "se1");
    add_ethyl(&mut b, &donor, "se2");
    let acceptor = b.add_atom(5, 2, 0, "b");
    add_methyl(&mut b, &acceptor, "bm");
    connect_dative(b, &donor, &acceptor)
}

fn ethylenediamine_bis_borane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let c1 = b.add_atom(6, 2, 0, "c1");
    let c2 = b.add_atom(6, 2, 0, "c2");
    b.connect(&c1, &c2, BondKind::Single);
    for (index, carbon) in [(1, &c1), (2, &c2)] {
        let nitrogen = b.add_atom(7, 2, 0, &format!("n{index}"));
        let boron = b.add_atom(5, 3, 0, &format!("b{index}"));
        b.connect(carbon, &nitrogen, BondKind::Single);
        b.connect(&nitrogen, &boron, BondKind::Dative);
    }
    let mut graph = b.finish();
    set_all_dative_directions(&mut graph, &[("n1", "b1"), ("n2", "b2")]);
    graph
}

fn o_methylhydroxylamine_borane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let oxygen = b.add_atom(8, 0, 0, "o");
    add_methyl(&mut b, &oxygen, "m");
    let donor = b.add_atom(7, 2, 0, "n");
    b.connect(&oxygen, &donor, BondKind::Single);
    let acceptor = b.add_atom(5, 3, 0, "b");
    connect_dative(b, &donor, &acceptor)
}

fn phenylurea_borane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let phenyl_n = b.add_atom(7, 1, 0, "n");
    add_phenyl(&mut b, &phenyl_n, "p");
    let carbonyl = b.add_atom(6, 0, 0, "co");
    let oxygen = b.add_atom(8, 0, 0, "o");
    let donor = b.add_atom(7, 2, 0, "np");
    b.connect(&phenyl_n, &carbonyl, BondKind::Single);
    b.connect(&carbonyl, &oxygen, BondKind::Double);
    b.connect(&carbonyl, &donor, BondKind::Single);
    let acceptor = b.add_atom(5, 3, 0, "b");
    connect_dative(b, &donor, &acceptor)
}

fn tetramethylguanidine_gallane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let carbon = b.add_atom(6, 0, 0, "c");
    for index in 0..2 {
        let n = b.add_atom(7, 0, 0, &format!("n{index}"));
        b.connect(&carbon, &n, BondKind::Single);
        add_methyl(&mut b, &n, &format!("n{index}m1"));
        add_methyl(&mut b, &n, &format!("n{index}m2"));
    }
    let donor = b.add_atom(7, 1, 0, "nd");
    b.connect(&carbon, &donor, BondKind::Double);
    let acceptor = b.add_atom(31, 3, 0, "ga");
    connect_dative(b, &donor, &acceptor)
}

fn aminoethyl_dimethylborinate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let oxygen = b.add_atom(8, 0, 0, "o");
    let c1 = b.add_atom(6, 2, 0, "c1");
    let c2 = b.add_atom(6, 2, 0, "c2");
    let donor = b.add_atom(7, 2, 0, "n");
    let acceptor = b.add_atom(5, 0, 0, "b");
    b.connect(&oxygen, &c1, BondKind::Single);
    b.connect(&c1, &c2, BondKind::Single);
    b.connect(&c2, &donor, BondKind::Single);
    b.connect(&oxygen, &acceptor, BondKind::Single);
    add_methyl(&mut b, &acceptor, "m1");
    add_methyl(&mut b, &acceptor, "m2");
    connect_dative(b, &donor, &acceptor)
}

fn nitrophenyl_borodichloridate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ring = add_phenyl_ring(&mut b, "p", &[0, 1]);
    let phenoxy = b.add_atom(8, 0, 0, "phenoxy");
    let acceptor = b.add_atom(5, 0, 0, "b");
    b.connect(&ring[0], &phenoxy, BondKind::Single);
    b.connect(&phenoxy, &acceptor, BondKind::Single);
    for index in 0..2 {
        let chlorine = b.add_atom(17, 0, 0, &format!("cl{index}"));
        b.connect(&acceptor, &chlorine, BondKind::Single);
    }
    let nitrogen = b.add_atom(7, 0, 0, "nitro-n");
    let donor = b.add_atom(8, 0, 0, "nitro-o");
    let oxo = b.add_atom(8, 0, 0, "nitro-oxo");
    b.connect(&ring[1], &nitrogen, BondKind::Single);
    b.connect(&nitrogen, &donor, BondKind::Single);
    b.connect(&nitrogen, &oxo, BondKind::Double);
    connect_dative(b, &donor, &acceptor)
}

fn aza_borabicycloundecane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let donor = b.add_atom(7, 0, 0, "n");
    let acceptor = b.add_atom(5, 0, 0, "b");
    for branch in 0..3 {
        let c1 = b.add_atom(6, 2, 0, &format!("c{branch}a"));
        let c2 = b.add_atom(6, 2, 0, &format!("c{branch}b"));
        let c3 = b.add_atom(6, 2, 0, &format!("c{branch}c"));
        b.connect(&donor, &c1, BondKind::Single);
        b.connect(&c1, &c2, BondKind::Single);
        b.connect(&c2, &c3, BondKind::Single);
        b.connect(&c3, &acceptor, BondKind::Single);
    }
    connect_dative(b, &donor, &acceptor)
}

fn nitroso_difluoroboranyl() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let methyl_n = b.add_atom(7, 0, 0, "n");
    add_methyl(&mut b, &methyl_n, "m");
    let nitroso_n = b.add_atom(7, 0, 0, "nn");
    let donor = b.add_atom(8, 0, 0, "no");
    b.connect(&methyl_n, &nitroso_n, BondKind::Single);
    b.connect(&nitroso_n, &donor, BondKind::Double);
    let bridge_o = b.add_atom(8, 0, 0, "bo");
    let acceptor = b.add_atom(5, 0, 0, "b");
    b.connect(&methyl_n, &bridge_o, BondKind::Single);
    b.connect(&bridge_o, &acceptor, BondKind::Single);
    for index in 0..2 {
        let fluorine = b.add_atom(9, 0, 0, &format!("f{index}"));
        b.connect(&acceptor, &fluorine, BondKind::Single);
    }
    connect_dative(b, &donor, &acceptor)
}

fn benzimidazolyl_boronic_acid() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let phenyl = add_phenyl_ring(&mut b, "p", &[0, 1]);
    let acceptor = b.add_atom(5, 0, 0, "b");
    b.connect(&phenyl[0], &acceptor, BondKind::Single);
    for index in 0..2 {
        let oxygen = b.add_atom(8, 1, 0, &format!("oh{index}"));
        b.connect(&acceptor, &oxygen, BondKind::Single);
    }
    let c2 = b.add_atom(6, 0, 0, "imid-c");
    b.connect(&phenyl[1], &c2, BondKind::Single);
    let donor = b.add_atom(7, 0, 0, "n3");
    let nh = b.add_atom(7, 1, 0, "n1");
    b.connect(&c2, &donor, BondKind::Double);
    b.connect(&c2, &nh, BondKind::Single);
    let fused1 = b.add_atom(6, 0, 0, "f1");
    let fused2 = b.add_atom(6, 0, 0, "f2");
    b.connect(&donor, &fused1, BondKind::Single);
    b.connect(&fused1, &fused2, BondKind::Double);
    b.connect(&fused2, &nh, BondKind::Single);
    connect_dative(b, &donor, &acceptor)
}

// P-68.1.6.2, PDF pp. 736-737: donor/acceptor locants and component
// proportions are derived from the drawn association, not from an assumed
// electronic configuration.
fn ethanamine_pentaborane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let borons = (0..5)
        .map(|index| {
            b.add_atom(
                5,
                if index == 4 { 1 } else { 2 },
                0,
                &format!("b{}", index + 1),
            )
        })
        .collect::<Vec<_>>();
    for (left, right) in [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 0),
        (4, 1),
        (4, 2),
        (4, 3),
    ] {
        b.connect(&borons[left], &borons[right], BondKind::Single);
    }
    for (index, boron_index) in [(0, 1), (1, 3)] {
        let nitrogen = b.add_atom(7, 2, 0, &format!("n{index}"));
        add_ethyl(&mut b, &nitrogen, &format!("ethyl{index}"));
        b.connect(&nitrogen, &borons[boron_index], BondKind::Dative);
    }
    let mut graph = b.finish();
    set_all_dative_directions(&mut graph, &[("n0", "b2"), ("n1", "b4")]);
    graph
}

fn trimethylamine_dimethylsulfide_dodecaborane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let nitrogen = b.add_atom(7, 0, 0, "amine-n");
    for index in 0..3 {
        add_methyl(&mut b, &nitrogen, &format!("amine-m{index}"));
    }
    let sulfur = b.add_atom(16, 0, 0, "sulfide-s");
    add_methyl(&mut b, &sulfur, "sulfide-m1");
    add_methyl(&mut b, &sulfur, "sulfide-m2");
    let borons = (0..12)
        .map(|index| {
            b.add_atom(
                5,
                if index < 2 { 0 } else { 1 },
                0,
                &format!("cage-b{index}"),
            )
        })
        .collect::<Vec<_>>();
    for index in 0..5 {
        b.connect(&borons[0], &borons[1 + index], BondKind::Single);
        b.connect(&borons[11], &borons[6 + index], BondKind::Single);
        b.connect(
            &borons[1 + index],
            &borons[1 + (index + 1) % 5],
            BondKind::Single,
        );
        b.connect(
            &borons[6 + index],
            &borons[6 + (index + 1) % 5],
            BondKind::Single,
        );
        b.connect(&borons[1 + index], &borons[6 + index], BondKind::Single);
        b.connect(
            &borons[1 + index],
            &borons[6 + (index + 4) % 5],
            BondKind::Single,
        );
    }
    let mut graph = b.finish();
    graph.components = vec![
        ComponentV1 {
            id: "amine".into(),
            atoms: graph
                .atoms
                .iter()
                .filter(|atom| atom.id.starts_with("amine-"))
                .map(|atom| atom.id.clone())
                .collect(),
            count: 1,
        },
        ComponentV1 {
            id: "sulfide".into(),
            atoms: graph
                .atoms
                .iter()
                .filter(|atom| atom.id.starts_with("sulfide-"))
                .map(|atom| atom.id.clone())
                .collect(),
            count: 1,
        },
        ComponentV1 {
            id: "dodecaborane".into(),
            atoms: borons,
            count: 1,
        },
    ];
    graph
}

fn phosphoramidous_tetraborane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let nitrogen = b.add_atom(7, 0, 0, "n");
    add_methyl(&mut b, &nitrogen, "n-m1");
    add_methyl(&mut b, &nitrogen, "n-m2");
    let phosphorus = b.add_atom(15, 0, 0, "p");
    b.connect(&nitrogen, &phosphorus, BondKind::Single);
    for index in 0..2 {
        let fluorine = b.add_atom(9, 0, 0, &format!("f{index}"));
        b.connect(&phosphorus, &fluorine, BondKind::Single);
    }
    let borons = (0..4)
        .map(|index| b.add_atom(5, 2, 0, &format!("b{index}")))
        .collect::<Vec<_>>();
    for (left, right) in [(0, 1), (0, 2), (0, 3), (1, 3), (2, 3)] {
        b.connect(&borons[left], &borons[right], BondKind::Single);
    }
    b.connect(&phosphorus, &borons[0], BondKind::Dative);
    let mut graph = b.finish();
    set_all_dative_directions(&mut graph, &[("p", "b0")]);
    graph
}

fn bipyridine_phenoxaborin_perchlorate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let boron = b.add_atom(5, 0, 1, "b10");
    let oxygen = b.add_atom(8, 0, 0, "o5");
    let left = add_phenyl_ring(&mut b, "phenox-l", &[0, 1]);
    let right = add_phenyl_ring(&mut b, "phenox-r", &[0, 1]);
    b.connect(&left[0], &oxygen, BondKind::Single);
    b.connect(&oxygen, &right[0], BondKind::Single);
    b.connect(&left[1], &boron, BondKind::Single);
    b.connect(&right[1], &boron, BondKind::Single);

    let mut donors = Vec::new();
    let mut attachment_carbons = Vec::new();
    for side in ["a", "b"] {
        let donor = b.add_atom(7, 0, 0, &format!("bpy-{side}-n"));
        donors.push(donor.clone());
        let carbons = (0..5)
            .map(|index| b.add_atom(6, 1, 0, &format!("bpy-{side}-c{index}")))
            .collect::<Vec<_>>();
        b.connect(&donor, &carbons[0], BondKind::Double);
        b.connect(&carbons[0], &carbons[1], BondKind::Single);
        b.connect(&carbons[1], &carbons[2], BondKind::Double);
        b.connect(&carbons[2], &carbons[3], BondKind::Single);
        b.connect(&carbons[3], &carbons[4], BondKind::Double);
        b.connect(&carbons[4], &donor, BondKind::Single);
        attachment_carbons.push(carbons[0].clone());
        b.connect(&donor, &boron, BondKind::Dative);
    }
    b.connect(
        &attachment_carbons[0],
        &attachment_carbons[1],
        BondKind::Single,
    );
    let mut graph = b.finish();
    set_all_dative_directions(&mut graph, &[("bpy-a-n", "b10"), ("bpy-b-n", "b10")]);
    let chlorine = "perchlorate-cl";
    graph.atoms.push(AtomV1 {
        id: chlorine.into(),
        atomic_number: 17,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    let mut perchlorate_atoms = vec![chlorine.into()];
    for index in 0..4 {
        let id = format!("perchlorate-o{index}");
        graph.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: if index == 0 { -1 } else { 0 },
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        graph.bonds.push(crate::graph::BondV1 {
            id: format!("perchlorate-b{index}"),
            atoms: [chlorine.into(), id.clone()],
            kind: if index == 0 {
                BondKind::Single
            } else {
                BondKind::Double
            },
            dative_direction: None,
        });
        perchlorate_atoms.push(id);
    }
    let cation_atoms = graph.components[0].atoms.clone();
    graph.components = vec![
        ComponentV1 {
            id: "adduct-cation".into(),
            atoms: cation_atoms,
            count: 1,
        },
        ComponentV1 {
            id: "perchlorate".into(),
            atoms: perchlorate_atoms,
            count: 1,
        },
    ];
    graph
}

// P-68.1.6.3, PDF p. 738: two carbonyl oxygens coordinate to the same
// boranylium center; chloride remains a separate counterion component.
fn bis_oxopentenyl_boranylium_chloride() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let boron = b.add_atom(5, 0, 1, "b");
    for branch in 0..2 {
        let bound_o = b.add_atom(8, 0, 0, &format!("o{branch}-bound"));
        let c2 = b.add_atom(6, 0, 0, &format!("c{branch}-2"));
        let c3 = b.add_atom(6, 1, 0, &format!("c{branch}-3"));
        let c4 = b.add_atom(6, 0, 0, &format!("c{branch}-4"));
        let carbonyl_o = b.add_atom(8, 0, 0, &format!("o{branch}-carbonyl"));
        b.connect(&boron, &bound_o, BondKind::Single);
        b.connect(&bound_o, &c2, BondKind::Single);
        b.connect(&c2, &c3, BondKind::Double);
        b.connect(&c3, &c4, BondKind::Single);
        b.connect(&c4, &carbonyl_o, BondKind::Double);
        add_methyl(&mut b, &c2, &format!("m{branch}-2"));
        add_methyl(&mut b, &c4, &format!("m{branch}-5"));
        b.connect(&carbonyl_o, &boron, BondKind::Dative);
    }
    let mut graph = b.finish();
    set_all_dative_directions(&mut graph, &[("o0-carbonyl", "b"), ("o1-carbonyl", "b")]);
    graph.atoms.push(AtomV1 {
        id: "chloride".into(),
        atomic_number: 17,
        isotope: None,
        formal_charge: -1,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.components.push(ComponentV1 {
        id: "chloride-component".into(),
        atoms: vec!["chloride".into()],
        count: 1,
    });
    graph
}

fn add_tert_butyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let quaternary = b.add_atom(6, 0, 0, &format!("{stem}-q"));
    b.connect(center, &quaternary, BondKind::Single);
    for index in 0..3 {
        add_methyl(b, &quaternary, &format!("{stem}-m{index}"));
    }
}

fn add_salicylaldimine_half(b: &mut GraphBuilder, side: &str) -> (String, String, String) {
    let ring = add_phenyl_ring(b, &format!("{side}-aryl"), &[0, 2, 4, 5]);
    let oxygen = b.add_atom(8, 0, 0, &format!("{side}-o"));
    b.connect(&ring[0], &oxygen, BondKind::Single);
    add_tert_butyl(b, &ring[2], &format!("{side}-t3"));
    add_tert_butyl(b, &ring[4], &format!("{side}-t5"));
    let imine_carbon = b.add_atom(6, 1, 0, &format!("{side}-imine-c"));
    let nitrogen = b.add_atom(7, 0, 0, &format!("{side}-n"));
    b.connect(&ring[5], &imine_carbon, BondKind::Single);
    b.connect(&imine_carbon, &nitrogen, BondKind::Double);
    (oxygen, nitrogen, ring[0].clone())
}

// P-68.1.6.3, PDF p. 738: the two printed gallium structures differ by
// whether only one or both salicylaldimine halves close N->Ga/O-Ga chelates.
fn gallium_salen(dinuclear: bool) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let (left_o, left_n, _) = add_salicylaldimine_half(&mut b, "l");
    let (right_o, right_n, _) = add_salicylaldimine_half(&mut b, "r");
    let c1 = b.add_atom(6, 2, 0, "bridge-c1");
    let c2 = b.add_atom(6, 2, 0, "bridge-c2");
    b.connect(&left_n, &c1, BondKind::Single);
    b.connect(&c1, &c2, BondKind::Single);
    b.connect(&c2, &right_n, BondKind::Single);

    let left_ga = b.add_atom(31, 0, 0, "ga1");
    b.connect(&left_o, &left_ga, BondKind::Single);
    b.connect(&left_n, &left_ga, BondKind::Dative);
    add_ethyl(&mut b, &left_ga, "ga1-e1");
    add_ethyl(&mut b, &left_ga, "ga1-e2");

    let mut pairs = vec![("l-n", "ga1")];
    if dinuclear {
        let right_ga = b.add_atom(31, 0, 0, "ga2");
        b.connect(&right_o, &right_ga, BondKind::Single);
        b.connect(&right_n, &right_ga, BondKind::Dative);
        add_ethyl(&mut b, &right_ga, "ga2-e1");
        add_ethyl(&mut b, &right_ga, "ga2-e2");
        pairs.push(("r-n", "ga2"));
    }
    let mut graph = b.finish();
    if !dinuclear {
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == right_o)
            .expect("right phenol oxygen")
            .implicit_hydrogens = 1;
    }
    set_all_dative_directions(&mut graph, &pairs);
    graph
}

fn connect_dative(mut b: GraphBuilder, donor: &str, acceptor: &str) -> ChemicalGraphV1 {
    b.connect(donor, acceptor, BondKind::Dative);
    let mut graph = b.finish();
    set_all_dative_directions(&mut graph, &[(donor, acceptor)]);
    graph
}

fn set_all_dative_directions(graph: &mut ChemicalGraphV1, pairs: &[(&str, &str)]) {
    for (donor, acceptor) in pairs {
        let bond = graph
            .bonds
            .iter_mut()
            .find(|bond| {
                bond.kind == BondKind::Dative
                    && bond.atoms.iter().any(|atom| atom == donor)
                    && bond.atoms.iter().any(|atom| atom == acceptor)
            })
            .expect("P-68.1.6 dative fixture bond must exist");
        bond.dative_direction = Some(format!("{donor}->{acceptor}"));
    }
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
    let ring = add_phenyl_ring(b, stem, &[0]);
    b.connect(center, &ring[0], BondKind::Single);
}

fn add_phenyl_ring(b: &mut GraphBuilder, stem: &str, substituted: &[usize]) -> Vec<String> {
    let ids = (0..6)
        .map(|index| {
            b.add_atom(
                6,
                if substituted.contains(&index) { 0 } else { 1 },
                0,
                &format!("{stem}{index}"),
            )
        })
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

fn result(name: &str, section: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        // P-68.1.6.2 explicitly states that these organic adduct names are
        // not PINs; the public API therefore reports them as systematic.
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: if section == "P-68.1.6.2" {
                "cited neutral base before acid, preserved the drawn donor-to-acceptor attachment, and expressed component proportions"
            } else {
                "placed the donor-acceptor atomic-symbol pair before the intramolecular adduct name without a component ratio"
            }
            .into(),
        }],
        warnings: vec!["P-68.1.6.2 states that organic Lewis-adduct names are not preferred IUPAC names; coordination PINs are outside this book".into()],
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
        rule_area: "P-68.1.6 Lewis adducts".into(),
    }
}
