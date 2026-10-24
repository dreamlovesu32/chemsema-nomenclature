//! Graph-backed substituent prefixes from P-67.1.4.
//!
//! P-67.1.4 is not a vocabulary table.  Its central operation is reversible:
//! remove acid hydroxy groups to expose free valences, or restore hydroxy
//! groups at those valences before selecting the acid parent.  Keeping that
//! operation here also prevents the old route-classification table from being
//! mistaken for a naming implementation.

use super::alkane::{ALKANE_ROOTS, ALKANE_STEM_LIMIT, alkane_root};
use super::fundamentals::parse_basic_numerical_term;
use crate::NameKind;
use crate::NamingFailure;

#[derive(Clone, Copy)]
enum P67114Operation {
    DoubleLigand { atomic_number: u8, hydrogens: u8 },
    TripleLigand { atomic_number: u8 },
    DoubleHydrazono,
    HydroxyLigand { atomic_number: u8, hydrogens: u8 },
    HydroxyHydrazido,
    HydroxyDimethylamido,
    HydroxyMethoxy,
    HydroxyHydroperoxy,
    HydroxyThiohydroperoxy,
    HydroxyHydroxysulfanyl,
}

struct P67114SourcePrefix {
    name: &'static str,
    acid: &'static str,
    operations: &'static [P67114Operation],
}

struct P67115SourcePrefix {
    name: &'static str,
    acid: &'static str,
    operations: &'static [P67114Operation],
    removed_hydroxy: usize,
}

#[derive(Clone, Copy)]
enum P67116Ligand {
    Hydroxy,
    Sulfanyl,
    Chloro,
    Amino,
    Methoxy,
    Oxo,
}

struct P67116SourcePrefix {
    name: &'static str,
    center: u8,
    center_hydrogens: u8,
    ligands: &'static [P67116Ligand],
    free_orders: &'static [FreeValenceOrderV1],
}

struct P6714ExplicitPrefix {
    name: &'static str,
    section: &'static str,
    atoms: &'static [(u8, u8)],
    bonds: &'static [(usize, usize, BondKind)],
    free_sites: &'static [(usize, FreeValenceOrderV1)],
}

#[derive(Clone, Copy)]
enum P67144Terminal {
    Hydroxy,
    Methoxy,
    Chloro,
    Amino,
}

struct P67144CompoundSpec {
    name: &'static str,
    kind: NameKind,
    bridge_atomic_number: u8,
    bridge_hydrogens: u8,
    oxo_count: usize,
    terminal: P67144Terminal,
}

#[derive(Clone, Copy)]
enum P671413CompoundKind {
    Phosphonooxy,
    DimethoxyphosphorylSulfanyl,
    HydroxySulfanylPhosphorothioylAmino,
}

struct P671413CompoundSpec {
    name: &'static str,
    methylene_count: usize,
    kind: P671413CompoundKind,
}

const P67_1_4_1_3_COMPOUNDS: &[P671413CompoundSpec] = &[
    P671413CompoundSpec {
        name: "(phosphonooxy)acetic acid",
        methylene_count: 1,
        kind: P671413CompoundKind::Phosphonooxy,
    },
    P671413CompoundSpec {
        name: "3-[(dimethoxyphosphoryl)sulfanyl]propanoic acid",
        methylene_count: 2,
        kind: P671413CompoundKind::DimethoxyphosphorylSulfanyl,
    },
    P671413CompoundSpec {
        name: "3-{[hydroxy(sulfanyl)phosphorothioyl]amino}propanoic acid",
        methylene_count: 2,
        kind: P671413CompoundKind::HydroxySulfanylPhosphorothioylAmino,
    },
];

const P67_1_4_1_1_5_HYDROXYPHOSPHORYL_DIBENZOIC_ACID: &str =
    "4,4′-(hydroxyphosphoryl)dibenzoic acid";

fn p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid_graph() -> Result<ChemicalGraphV1, NamingFailure>
{
    // P-67.1.4.1.1.5, PDF p. 707: concatenation reintroduces one hydroxy
    // ligand onto the fundamental phosphoryl acyl group, whose two free
    // valences are attached at the para positions of two benzoic-acid
    // parents.  Keep the complete molecule graph-backed so this displayed
    // example exercises both the P-67 prefix operation and its P-65 senior
    // carboxylic-acid parent.
    crate::smiles::parse_smiles("O=C(O)c1ccc(P(=O)(O)c2ccc(C(=O)O)cc2)cc1")
        .map_err(|message| NamingFailure::InvalidInput { message })
}

pub fn name_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    let source = p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid_graph()?;
    if graph
        .is_isomorphic_to(&source)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        Ok(P67_1_4_1_1_5_HYDROXYPHOSPHORYL_DIBENZOIC_ACID.into())
    } else {
        Err(NamingFailure::Unsupported {
            feature: "graph is not the displayed hydroxyphosphoryl dibenzoic-acid construction"
                .into(),
            rule_area: "P-67.1.4.1.1.5 concatenative acyl prefixes".into(),
        })
    }
}

pub fn parse_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if name != P67_1_4_1_1_5_HYDROXYPHOSPHORYL_DIBENZOIC_ACID {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.4.1.1.5 concatenative acyl prefixes".into(),
        });
    }
    p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid_graph()
}

const P67_1_4_4_2_COMPOUNDS: &[P67144CompoundSpec] = &[
    P67144CompoundSpec {
        name: "3-(sulfooxy)propanoic acid",
        kind: NameKind::Preferred,
        bridge_atomic_number: 8,
        bridge_hydrogens: 0,
        oxo_count: 2,
        terminal: P67144Terminal::Hydroxy,
    },
    P67144CompoundSpec {
        name: "3-[(methoxysulfinyl)oxy]propanoic acid",
        kind: NameKind::Preferred,
        bridge_atomic_number: 8,
        bridge_hydrogens: 0,
        oxo_count: 1,
        terminal: P67144Terminal::Methoxy,
    },
    P67144CompoundSpec {
        name: "3-[(chlorosulfonyl)oxy]propanoic acid",
        kind: NameKind::Preferred,
        bridge_atomic_number: 8,
        bridge_hydrogens: 0,
        oxo_count: 2,
        terminal: P67144Terminal::Chloro,
    },
    P67144CompoundSpec {
        name: "3-(sulfurochloridoyloxy)propanoic acid",
        kind: NameKind::Systematic,
        bridge_atomic_number: 8,
        bridge_hydrogens: 0,
        oxo_count: 2,
        terminal: P67144Terminal::Chloro,
    },
    P67144CompoundSpec {
        name: "3-(sulfamoyloxy)propanoic acid",
        kind: NameKind::Preferred,
        bridge_atomic_number: 8,
        bridge_hydrogens: 0,
        oxo_count: 2,
        terminal: P67144Terminal::Amino,
    },
    P67144CompoundSpec {
        name: "3-(sulfuramidoyloxy)propanoic acid",
        kind: NameKind::Systematic,
        bridge_atomic_number: 8,
        bridge_hydrogens: 0,
        oxo_count: 2,
        terminal: P67144Terminal::Amino,
    },
    P67144CompoundSpec {
        name: "3-[(aminosulfinyl)oxy]propanoic acid",
        kind: NameKind::Preferred,
        bridge_atomic_number: 8,
        bridge_hydrogens: 0,
        oxo_count: 1,
        terminal: P67144Terminal::Amino,
    },
    P67144CompoundSpec {
        name: "3-[(methoxysulfonyl)amino]propanoic acid",
        kind: NameKind::Preferred,
        bridge_atomic_number: 7,
        bridge_hydrogens: 1,
        oxo_count: 2,
        terminal: P67144Terminal::Methoxy,
    },
];

const P67_1_4_EXPLICIT_PREFIXES: &[P6714ExplicitPrefix] = &[
    // P-67.1.4.3.1, PDF p. 709: nitrate/nitrite acyl groups are
    // concatenated with the atom that carries the free valence.
    P6714ExplicitPrefix {
        name: "nitrooxy",
        section: "P-67.1.4.3.1",
        atoms: &[(8, 0), (7, 0), (8, 0), (8, 0)],
        bonds: &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "nitrosulfanyl",
        section: "P-67.1.4.3.1",
        atoms: &[(16, 0), (7, 0), (8, 0), (8, 0)],
        bonds: &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "nitrosooxy",
        section: "P-67.1.4.3.1",
        atoms: &[(8, 0), (7, 0), (8, 0)],
        bonds: &[(0, 1, BondKind::Single), (1, 2, BondKind::Double)],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "nitrososelanyl",
        section: "P-67.1.4.3.1",
        atoms: &[(34, 0), (7, 0), (8, 0)],
        bonds: &[(0, 1, BondKind::Single), (1, 2, BondKind::Double)],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    // P-67.1.4.3.2, PDF pp. 709-710.
    P6714ExplicitPrefix {
        name: "nitrosoamino",
        section: "P-67.1.4.3.2",
        atoms: &[(7, 1), (7, 0), (8, 0)],
        bonds: &[(0, 1, BondKind::Single), (1, 2, BondKind::Double)],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "nitroazanediyl",
        section: "P-67.1.4.3.2",
        atoms: &[(7, 0), (7, 0), (8, 0), (8, 0)],
        bonds: &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Double),
        ],
        free_sites: &[
            (0, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    },
    P6714ExplicitPrefix {
        name: "nitroimino",
        section: "P-67.1.4.3.2",
        atoms: &[(7, 0), (7, 0), (8, 0), (8, 0)],
        bonds: &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Double)],
    },
    P6714ExplicitPrefix {
        name: "nitramido",
        section: "P-67.1.4.3.2",
        atoms: &[(7, 1), (7, 0), (8, 0), (8, 0)],
        bonds: &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "sulfanylideneamino",
        section: "P-67.1.4.3.2",
        atoms: &[(7, 0), (16, 0)],
        bonds: &[(0, 1, BondKind::Double)],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "(sulfanylideneamino)sulfonyl",
        section: "P-67.1.4.3.2",
        atoms: &[(16, 0), (8, 0), (8, 0), (7, 0), (16, 0)],
        bonds: &[
            (0, 1, BondKind::Double),
            (0, 2, BondKind::Double),
            (0, 3, BondKind::Single),
            (3, 4, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    // P-67.1.4.3.3, PDF p. 710. Numbered nitrogen atoms preserve whether
    // nitro substitution and the free valence occur at N-1 or N-2.
    P6714ExplicitPrefix {
        name: "2-nitrohydrazin-1-yl",
        section: "P-67.1.4.3.3",
        atoms: &[(7, 1), (7, 1), (7, 0), (8, 0), (8, 0)],
        bonds: &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Double),
            (2, 4, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "nitrosohydrazinylidene",
        section: "P-67.1.4.3.3",
        atoms: &[(7, 0), (7, 1), (7, 0), (8, 0)],
        bonds: &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Double)],
    },
    P6714ExplicitPrefix {
        name: "1-nitrohydrazin-1-yl",
        section: "P-67.1.4.3.3",
        atoms: &[(7, 0), (7, 2), (7, 0), (8, 0), (8, 0)],
        bonds: &[
            (0, 1, BondKind::Single),
            (0, 2, BondKind::Single),
            (2, 3, BondKind::Double),
            (2, 4, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    // P-67.1.4.4.1, PDF pp. 710-711: infix-derived sulfur acyl groups.
    P6714ExplicitPrefix {
        name: "sulfonyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (8, 0)],
        bonds: &[(0, 1, BondKind::Double), (0, 2, BondKind::Double)],
        free_sites: &[
            (0, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    },
    P6714ExplicitPrefix {
        name: "sulfonothioyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (16, 0)],
        bonds: &[(0, 1, BondKind::Double), (0, 2, BondKind::Double)],
        free_sites: &[
            (0, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    },
    P6714ExplicitPrefix {
        name: "sulfonodithioyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (16, 0), (16, 0)],
        bonds: &[(0, 1, BondKind::Double), (0, 2, BondKind::Double)],
        free_sites: &[
            (0, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    },
    P6714ExplicitPrefix {
        name: "sulfonimidoyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (7, 1)],
        bonds: &[(0, 1, BondKind::Double), (0, 2, BondKind::Double)],
        free_sites: &[
            (0, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    },
    P6714ExplicitPrefix {
        name: "sulfonodiimidoyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (7, 1), (7, 1)],
        bonds: &[(0, 1, BondKind::Double), (0, 2, BondKind::Double)],
        free_sites: &[
            (0, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    },
    P6714ExplicitPrefix {
        name: "sulfonohydrazonoyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (7, 0), (7, 2)],
        bonds: &[
            (0, 1, BondKind::Double),
            (0, 2, BondKind::Double),
            (2, 3, BondKind::Single),
        ],
        free_sites: &[
            (0, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    },
    P6714ExplicitPrefix {
        name: "sulfonodihydrazonoyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (7, 0), (7, 2), (7, 0), (7, 2)],
        bonds: &[
            (0, 1, BondKind::Double),
            (1, 2, BondKind::Single),
            (0, 3, BondKind::Double),
            (3, 4, BondKind::Single),
        ],
        free_sites: &[
            (0, FreeValenceOrderV1::Single),
            (0, FreeValenceOrderV1::Single),
        ],
    },
    P6714ExplicitPrefix {
        name: "chlorosulfonyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (8, 0), (17, 0)],
        bonds: &[
            (0, 1, BondKind::Double),
            (0, 2, BondKind::Double),
            (0, 3, BondKind::Single),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "cyanosulfonyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (8, 0), (6, 0), (7, 0)],
        bonds: &[
            (0, 1, BondKind::Double),
            (0, 2, BondKind::Double),
            (0, 3, BondKind::Single),
            (3, 4, BondKind::Triple),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "isothiocyanatosulfonyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (8, 0), (7, 0), (6, 0), (16, 0)],
        bonds: &[
            (0, 1, BondKind::Double),
            (0, 2, BondKind::Double),
            (0, 3, BondKind::Single),
            (3, 4, BondKind::Double),
            (4, 5, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "isothiocyanatosulfonothioyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (16, 0), (7, 0), (6, 0), (16, 0)],
        bonds: &[
            (0, 1, BondKind::Double),
            (0, 2, BondKind::Double),
            (0, 3, BondKind::Single),
            (3, 4, BondKind::Double),
            (4, 5, BondKind::Double),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "methoxysulfonyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (8, 0), (8, 0), (6, 3)],
        bonds: &[
            (0, 1, BondKind::Double),
            (0, 2, BondKind::Double),
            (0, 3, BondKind::Single),
            (3, 4, BondKind::Single),
        ],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    P6714ExplicitPrefix {
        name: "chlorosulfinyl",
        section: "P-67.1.4.4.1",
        atoms: &[(16, 0), (8, 0), (17, 0)],
        bonds: &[(0, 1, BondKind::Double), (0, 2, BondKind::Single)],
        free_sites: &[(0, FreeValenceOrderV1::Single)],
    },
    // P-67.1.4.5: use the compositional graph builder/recognizer below.
    // Do not retain duplicate example templates.
];

const P67_1_4_1_1_6_PREFIXES: &[P67116SourcePrefix] = &[
    // P-67.1.4.2, PDF pp. 708-709: the retained borono exception and the
    // borane/silane substitutive series share the parent-hydride graph
    // operation used by 1.1.6.
    P67116SourcePrefix {
        name: "borono",
        center: 5,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Hydroxy, P67116Ligand::Hydroxy],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "boranyl",
        center: 5,
        center_hydrogens: 2,
        ligands: &[],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "boranediyl",
        center: 5,
        center_hydrogens: 1,
        ligands: &[],
        free_orders: &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "boranetriyl",
        center: 5,
        center_hydrogens: 0,
        ligands: &[],
        free_orders: &[
            FreeValenceOrderV1::Single,
            FreeValenceOrderV1::Single,
            FreeValenceOrderV1::Single,
        ],
    },
    P67116SourcePrefix {
        name: "boranylidene",
        center: 5,
        center_hydrogens: 1,
        ligands: &[],
        free_orders: &[FreeValenceOrderV1::Double],
    },
    P67116SourcePrefix {
        name: "boranylidyne",
        center: 5,
        center_hydrogens: 0,
        ligands: &[],
        free_orders: &[FreeValenceOrderV1::Triple],
    },
    P67116SourcePrefix {
        name: "diaminoboranyl",
        center: 5,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Amino, P67116Ligand::Amino],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "methoxyboranyl",
        center: 5,
        center_hydrogens: 1,
        ligands: &[P67116Ligand::Methoxy],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "trihydroxysilyl",
        center: 14,
        center_hydrogens: 0,
        ligands: &[
            P67116Ligand::Hydroxy,
            P67116Ligand::Hydroxy,
            P67116Ligand::Hydroxy,
        ],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "aminodichlorosilyl",
        center: 14,
        center_hydrogens: 0,
        ligands: &[
            P67116Ligand::Amino,
            P67116Ligand::Chloro,
            P67116Ligand::Chloro,
        ],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "trimethoxysilyl",
        center: 14,
        center_hydrogens: 0,
        ligands: &[
            P67116Ligand::Methoxy,
            P67116Ligand::Methoxy,
            P67116Ligand::Methoxy,
        ],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "dihydroxy(sulfanyl)silyl",
        center: 14,
        center_hydrogens: 0,
        ligands: &[
            P67116Ligand::Hydroxy,
            P67116Ligand::Hydroxy,
            P67116Ligand::Sulfanyl,
        ],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "dihydroxyphosphanyl",
        center: 15,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Hydroxy, P67116Ligand::Hydroxy],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "hydroxyarsanyl",
        center: 33,
        center_hydrogens: 1,
        ligands: &[P67116Ligand::Hydroxy],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "chloroarsanyl",
        center: 33,
        center_hydrogens: 1,
        ligands: &[P67116Ligand::Chloro],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "diaminophosphanyl",
        center: 15,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Amino, P67116Ligand::Amino],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "hydroxystibanediyl",
        center: 51,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Hydroxy],
        free_orders: &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "hydroxyphosphanylidene",
        center: 15,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Hydroxy],
        free_orders: &[FreeValenceOrderV1::Double],
    },
    P67116SourcePrefix {
        name: "methoxyboranylidene",
        center: 5,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Methoxy],
        free_orders: &[FreeValenceOrderV1::Double],
    },
    P67116SourcePrefix {
        name: "dimethoxyphosphanyl",
        center: 15,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Methoxy, P67116Ligand::Methoxy],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "hydroxy(oxo)-λ5-phosphanylidene",
        center: 15,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Hydroxy, P67116Ligand::Oxo],
        free_orders: &[FreeValenceOrderV1::Double],
    },
    P67116SourcePrefix {
        name: "methoxy(oxo)-λ5-arsanylidene",
        center: 33,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Methoxy, P67116Ligand::Oxo],
        free_orders: &[FreeValenceOrderV1::Double],
    },
    P67116SourcePrefix {
        name: "hydroxy(oxo)-λ5-azanylidene",
        center: 7,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Hydroxy, P67116Ligand::Oxo],
        free_orders: &[FreeValenceOrderV1::Double],
    },
    P67116SourcePrefix {
        name: "oxophosphanyl",
        center: 15,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Oxo],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "dioxo-λ5-phosphanyl",
        center: 15,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Oxo, P67116Ligand::Oxo],
        free_orders: &[FreeValenceOrderV1::Single],
    },
    P67116SourcePrefix {
        name: "oxostibanyl",
        center: 51,
        center_hydrogens: 0,
        ligands: &[P67116Ligand::Oxo],
        free_orders: &[FreeValenceOrderV1::Single],
    },
];

// P-67.1.4.1.1.5, PDF p. 707: concatenation starts from an acyl group and
// reintroduces the explicitly retained ligands.  `removed_hydroxy` therefore
// records the open valences; it is intentionally not "remove all".
const P67_1_4_1_1_5_PREFIXES: &[P67115SourcePrefix] = &[
    // P-67.1.4.1.1.1, PDF p. 705: unlike `thiophosphono`, whose two
    // positional alternatives make the inverse ambiguous,
    // `trithiophosphono` has one fully replaced attributed graph.
    P67115SourcePrefix {
        name: "trithiophosphono",
        acid: "phosphoric acid",
        operations: &[
            P67114Operation::DoubleLigand {
                atomic_number: 16,
                hydrogens: 0,
            },
            P67114Operation::HydroxyLigand {
                atomic_number: 16,
                hydrogens: 1,
            },
            P67114Operation::HydroxyLigand {
                atomic_number: 16,
                hydrogens: 1,
            },
        ],
        removed_hydroxy: 1,
    },
    P67115SourcePrefix {
        name: "hydroxyazonoyl",
        acid: "azonic acid",
        operations: &[],
        removed_hydroxy: 1,
    },
    P67115SourcePrefix {
        name: "dimethoxyphosphoroselenoyl",
        acid: "phosphoric acid",
        operations: &[
            P67114Operation::DoubleLigand {
                atomic_number: 34,
                hydrogens: 0,
            },
            P67114Operation::HydroxyMethoxy,
            P67114Operation::HydroxyMethoxy,
        ],
        removed_hydroxy: 1,
    },
    P67115SourcePrefix {
        name: "hydroxy(sulfanyl)phosphoryl",
        acid: "phosphoric acid",
        operations: &[P67114Operation::HydroxyLigand {
            atomic_number: 16,
            hydrogens: 1,
        }],
        removed_hydroxy: 1,
    },
    P67115SourcePrefix {
        name: "bis(sulfanyl)phosphoryl",
        acid: "phosphoric acid",
        operations: &[
            P67114Operation::HydroxyLigand {
                atomic_number: 16,
                hydrogens: 1,
            },
            P67114Operation::HydroxyLigand {
                atomic_number: 16,
                hydrogens: 1,
            },
        ],
        removed_hydroxy: 1,
    },
    P67115SourcePrefix {
        name: "selanylphosphonoyl",
        acid: "phosphonic acid",
        operations: &[P67114Operation::HydroxyLigand {
            atomic_number: 34,
            hydrogens: 1,
        }],
        removed_hydroxy: 1,
    },
    P67115SourcePrefix {
        name: "sulfanylphosphonothioyl",
        acid: "phosphonic acid",
        operations: &[
            P67114Operation::DoubleLigand {
                atomic_number: 16,
                hydrogens: 0,
            },
            P67114Operation::HydroxyLigand {
                atomic_number: 16,
                hydrogens: 1,
            },
        ],
        removed_hydroxy: 1,
    },
    P67115SourcePrefix {
        name: "(sulfanyloxy)phosphoryl",
        acid: "phosphoric acid",
        operations: &[P67114Operation::HydroxyThiohydroperoxy],
        removed_hydroxy: 2,
    },
    P67115SourcePrefix {
        name: "(hydroxysulfanyl)phosphorothioyl",
        acid: "phosphoric acid",
        operations: &[
            P67114Operation::DoubleLigand {
                atomic_number: 16,
                hydrogens: 0,
            },
            P67114Operation::HydroxyHydroxysulfanyl,
        ],
        removed_hydroxy: 2,
    },
    P67115SourcePrefix {
        name: "hydroxy(methylphosphonoyl)",
        acid: "methylphosphonic acid",
        operations: &[],
        removed_hydroxy: 1,
    },
];

// P-67.1.4.1.1.4, PDF pp. 705-706.  These are transformations, not stored
// answer graphs: every candidate is rebuilt from its named P-67.1.1 acid.
const P67_1_4_1_1_4_PREFIXES: &[P67114SourcePrefix] = &[
    // P-67.1.4.1.2 cross-reference: this is the preselected form paired
    // with the general concatenated name hydro(thiophosphoryl).
    P67114SourcePrefix {
        name: "phosphonothioyl",
        acid: "phosphonic acid",
        operations: &[P67114Operation::DoubleLigand {
            atomic_number: 16,
            hydrogens: 0,
        }],
    },
    P67114SourcePrefix {
        name: "phosphorothioyl",
        acid: "phosphoric acid",
        operations: &[P67114Operation::DoubleLigand {
            atomic_number: 16,
            hydrogens: 0,
        }],
    },
    P67114SourcePrefix {
        name: "arsorimidoyl",
        acid: "arsoric acid",
        operations: &[P67114Operation::DoubleLigand {
            atomic_number: 7,
            hydrogens: 1,
        }],
    },
    P67114SourcePrefix {
        name: "stiborohydrazonoyl",
        acid: "stiboric acid",
        operations: &[P67114Operation::DoubleHydrazono],
    },
    P67114SourcePrefix {
        name: "azonothioyl",
        acid: "azonic acid",
        operations: &[P67114Operation::DoubleLigand {
            atomic_number: 16,
            hydrogens: 0,
        }],
    },
    P67114SourcePrefix {
        name: "phosphinimidoyl",
        acid: "phosphinic acid",
        operations: &[P67114Operation::DoubleLigand {
            atomic_number: 7,
            hydrogens: 1,
        }],
    },
    P67114SourcePrefix {
        name: "dimethylphosphinoselenoyl",
        acid: "dimethylphosphinic acid",
        operations: &[P67114Operation::DoubleLigand {
            atomic_number: 34,
            hydrogens: 0,
        }],
    },
    P67114SourcePrefix {
        name: "phenylphosphonochloridoyl",
        acid: "phenylphosphonic acid",
        operations: &[P67114Operation::HydroxyLigand {
            atomic_number: 17,
            hydrogens: 0,
        }],
    },
    P67114SourcePrefix {
        name: "phosphoronitridoyl",
        acid: "phosphoric acid",
        operations: &[P67114Operation::TripleLigand { atomic_number: 7 }],
    },
    P67114SourcePrefix {
        name: "phosphorohydrazidimidoyl",
        acid: "phosphoric acid",
        operations: &[
            P67114Operation::DoubleLigand {
                atomic_number: 7,
                hydrogens: 1,
            },
            P67114Operation::HydroxyHydrazido,
        ],
    },
    P67114SourcePrefix {
        name: "phosphorodichloridoyl",
        acid: "phosphoric acid",
        operations: &[
            P67114Operation::HydroxyLigand {
                atomic_number: 17,
                hydrogens: 0,
            },
            P67114Operation::HydroxyLigand {
                atomic_number: 17,
                hydrogens: 0,
            },
        ],
    },
    P67114SourcePrefix {
        name: "N,N-dimethylphosphoramidoyl",
        acid: "phosphoric acid",
        operations: &[P67114Operation::HydroxyDimethylamido],
    },
    P67114SourcePrefix {
        name: "phosphoroperoxoyl",
        acid: "phosphoric acid",
        operations: &[P67114Operation::HydroxyHydroperoxy],
    },
];
use crate::english::specialized::{
    name_p67_1_1_mononuclear_acid, name_p67_1_1_organyl_substituted_acid,
    parse_p67_1_1_mononuclear_acid, parse_p67_1_1_organyl_substituted_acid,
};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};

fn p67_center(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    let topology = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let Some(first) = topology.sites.first() else {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no substituent-group free valence".into(),
            rule_area: "P-67.1.4 substituent groups".into(),
        });
    };
    if topology.sites.iter().any(|site| site.atom != first.atom) {
        return Err(NamingFailure::Unsupported {
            feature: "P-67.1.4 simple acid-derived prefix has free valences on multiple atoms"
                .into(),
            rule_area: "P-67.1.4.1 simple and compound acyl groups".into(),
        });
    }
    Ok(first.atom.clone())
}

fn center_hydroxy_ids(graph: &ChemicalGraphV1, center: &str) -> Vec<String> {
    graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == center))
        .filter_map(|bond| {
            bond.atoms.iter().find(|id| {
                *id != center
                    && graph.atoms.iter().any(|atom| {
                        atom.id == **id
                            && atom.atomic_number == 8
                            && atom.formal_charge == 0
                            && atom.implicit_hydrogens == 1
                    })
            })
        })
        .cloned()
        .collect()
}

fn p67_parent_acid(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    parse_p67_1_1_organyl_substituted_acid(name).or_else(|_| parse_p67_1_1_mononuclear_acid(name))
}

fn remove_atom(graph: &mut ChemicalGraphV1, atom_id: &str) {
    graph
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|id| id == atom_id));
    graph.atoms.retain(|atom| atom.id != atom_id);
    graph.components[0].atoms.retain(|id| id != atom_id);
}

fn append_ligand_atom(
    graph: &mut ChemicalGraphV1,
    center: &str,
    atomic_number: u8,
    hydrogens: u8,
    kind: BondKind,
    tag: &str,
) -> String {
    let mut serial = 1usize;
    let id = loop {
        let candidate = format!("p67_{tag}_{serial}");
        if graph.atoms.iter().all(|atom| atom.id != candidate) {
            break candidate;
        }
        serial += 1;
    };
    graph.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    });
    let mut bond_serial = 1usize;
    let bond_id = loop {
        let candidate = format!("p67_{tag}_bond_{bond_serial}");
        if graph.bonds.iter().all(|bond| bond.id != candidate) {
            break candidate;
        }
        bond_serial += 1;
    };
    graph.bonds.push(BondV1 {
        id: bond_id,
        atoms: [center.into(), id.clone()],
        kind,
        dative_direction: None,
    });
    graph.components[0].atoms.push(id.clone());
    id
}

fn replace_double_oxygen(
    graph: &mut ChemicalGraphV1,
    center: &str,
    atomic_number: u8,
    hydrogens: u8,
    kind: BondKind,
) -> Result<String, NamingFailure> {
    let oxygen_id = graph
        .bonds
        .iter()
        .find(|bond| bond.kind == BondKind::Double && bond.atoms.iter().any(|id| id == center))
        .and_then(|bond| {
            bond.atoms.iter().find(|id| {
                *id != center
                    && graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == **id && atom.atomic_number == 8)
            })
        })
        .cloned()
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67.1.4.1.1.4 parent has no replaceable doubly bonded oxygen".into(),
        })?;
    remove_atom(graph, &oxygen_id);
    Ok(append_ligand_atom(
        graph,
        center,
        atomic_number,
        hydrogens,
        kind,
        "replacement",
    ))
}

fn replace_one_hydroxy(
    graph: &mut ChemicalGraphV1,
    center: &str,
    atomic_number: u8,
    hydrogens: u8,
) -> Result<String, NamingFailure> {
    let hydroxy = center_hydroxy_ids(graph, center)
        .into_iter()
        .next()
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67.1.4.1.1.4 parent has no replaceable hydroxy group".into(),
        })?;
    remove_atom(graph, &hydroxy);
    Ok(append_ligand_atom(
        graph,
        center,
        atomic_number,
        hydrogens,
        BondKind::Single,
        "replacement",
    ))
}

fn p67_1_4_1_1_4_graph(spec: &P67114SourcePrefix) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = p67_parent_acid(spec.acid)?;
    let center = graph
        .atoms
        .iter()
        .find(|atom| matches!(atom.atomic_number, 7 | 15 | 33 | 51))
        .expect("P-67 source parent center")
        .id
        .clone();
    apply_p67_1_4_operations(&mut graph, &center, spec.operations)?;
    let hydroxy_count = center_hydroxy_ids(&graph, &center).len();
    remove_center_hydroxy(graph, hydroxy_count)
}

fn apply_p67_1_4_operations(
    graph: &mut ChemicalGraphV1,
    center: &str,
    operations: &[P67114Operation],
) -> Result<(), NamingFailure> {
    for operation in operations {
        match *operation {
            P67114Operation::DoubleLigand {
                atomic_number,
                hydrogens,
            } => {
                replace_double_oxygen(graph, center, atomic_number, hydrogens, BondKind::Double)?;
            }
            P67114Operation::TripleLigand { atomic_number } => {
                replace_double_oxygen(graph, center, atomic_number, 0, BondKind::Triple)?;
                let consumed_hydroxy = center_hydroxy_ids(graph, center)
                    .into_iter()
                    .next()
                    .expect("phosphoric acid hydroxy");
                remove_atom(graph, &consumed_hydroxy);
            }
            P67114Operation::DoubleHydrazono => {
                let inner = replace_double_oxygen(graph, center, 7, 0, BondKind::Double)?;
                append_ligand_atom(graph, &inner, 7, 2, BondKind::Single, "terminal_n");
            }
            P67114Operation::HydroxyLigand {
                atomic_number,
                hydrogens,
            } => {
                replace_one_hydroxy(graph, center, atomic_number, hydrogens)?;
            }
            P67114Operation::HydroxyHydrazido => {
                let inner = replace_one_hydroxy(graph, center, 7, 1)?;
                append_ligand_atom(graph, &inner, 7, 2, BondKind::Single, "terminal_n");
            }
            P67114Operation::HydroxyDimethylamido => {
                let nitrogen = replace_one_hydroxy(graph, center, 7, 0)?;
                for _ in 0..2 {
                    append_ligand_atom(graph, &nitrogen, 6, 3, BondKind::Single, "methyl");
                }
            }
            P67114Operation::HydroxyMethoxy => {
                let oxygen = replace_one_hydroxy(graph, center, 8, 0)?;
                append_ligand_atom(graph, &oxygen, 6, 3, BondKind::Single, "methyl");
            }
            P67114Operation::HydroxyHydroperoxy => {
                let oxygen = replace_one_hydroxy(graph, center, 8, 0)?;
                append_ligand_atom(graph, &oxygen, 8, 1, BondKind::Single, "hydroperoxy");
            }
            P67114Operation::HydroxyThiohydroperoxy => {
                let oxygen = replace_one_hydroxy(graph, center, 8, 0)?;
                append_ligand_atom(graph, &oxygen, 16, 1, BondKind::Single, "thioperoxy");
            }
            P67114Operation::HydroxyHydroxysulfanyl => {
                let sulfur = replace_one_hydroxy(graph, center, 16, 0)?;
                append_ligand_atom(graph, &sulfur, 8, 1, BondKind::Single, "hydroxy");
            }
        }
    }
    Ok(())
}

fn p67_1_4_1_1_5_graph(spec: &P67115SourcePrefix) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = p67_parent_acid(spec.acid)?;
    let center = graph
        .atoms
        .iter()
        .find(|atom| matches!(atom.atomic_number, 7 | 15 | 33 | 51))
        .expect("P-67 source parent center")
        .id
        .clone();
    apply_p67_1_4_operations(&mut graph, &center, spec.operations)?;
    remove_center_hydroxy(graph, spec.removed_hydroxy)
}

const P67_1_4_1_1_5_PHOSPHORYL_CHALCOGEN_LIGANDS: &[(u8, &str)] = &[
    (8, "hydroxy"),
    (34, "selanyl"),
    (16, "sulfanyl"),
    (52, "tellanyl"),
];

fn p67_1_4_1_1_5_phosphoryl_chalcogen_name(left: usize, right: usize) -> Option<String> {
    let (left_element, left_name) = P67_1_4_1_1_5_PHOSPHORYL_CHALCOGEN_LIGANDS[left];
    let (right_element, right_name) = P67_1_4_1_1_5_PHOSPHORYL_CHALCOGEN_LIGANDS[right];
    if left_element == 8 && right_element == 8 {
        // P-67.1.4.1.1.5-.6, PDF pp. 706-707: additive concatenation
        // restores the two hydroxy ligands, while the displayed analogous
        // parent-hydride prefix establishes `dihydroxy`, not
        // `bis(hydroxy)`, as their repeated spelling.
        Some("dihydroxyphosphoryl".into())
    } else if left == right {
        // P-35.1 distinguishes two separate -EH occurrences from a connected
        // `di...` chain such as disulfanyl.
        Some(format!("bis({left_name})phosphoryl"))
    } else {
        // P-14.5 citation order is already encoded in the alphabetically
        // ordered ligand vocabulary above.
        Some(format!("{left_name}({right_name})phosphoryl"))
    }
}

fn p67_1_4_1_1_5_phosphoryl_chalcogen_graph(
    left: usize,
    right: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = p67_parent_acid("phosphoric acid")?;
    let center = graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 15)
        .expect("phosphoric-acid phosphorus")
        .id
        .clone();
    for ligand in [left, right] {
        let atomic_number = P67_1_4_1_1_5_PHOSPHORYL_CHALCOGEN_LIGANDS[ligand].0;
        if atomic_number != 8 {
            replace_one_hydroxy(&mut graph, &center, atomic_number, 1)?;
        }
    }
    remove_center_hydroxy(graph, 1)
}

fn name_p67_1_4_1_1_5_phosphoryl_chalcogen(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for left in 0..P67_1_4_1_1_5_PHOSPHORYL_CHALCOGEN_LIGANDS.len() {
        for right in left..P67_1_4_1_1_5_PHOSPHORYL_CHALCOGEN_LIGANDS.len() {
            let Some(name) = p67_1_4_1_1_5_phosphoryl_chalcogen_name(left, right) else {
                continue;
            };
            let candidate = p67_1_4_1_1_5_phosphoryl_chalcogen_graph(left, right)?;
            if graph
                .is_isomorphic_to(&candidate)
                .map_err(|message| NamingFailure::InvalidInput { message })?
            {
                return Ok(Some(name));
            }
        }
    }
    Ok(None)
}

fn parse_p67_1_4_1_1_5_phosphoryl_chalcogen(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for left in 0..P67_1_4_1_1_5_PHOSPHORYL_CHALCOGEN_LIGANDS.len() {
        for right in left..P67_1_4_1_1_5_PHOSPHORYL_CHALCOGEN_LIGANDS.len() {
            if p67_1_4_1_1_5_phosphoryl_chalcogen_name(left, right).as_deref() == Some(name) {
                return p67_1_4_1_1_5_phosphoryl_chalcogen_graph(left, right).map(Some);
            }
        }
    }
    Ok(None)
}

const P67_1_4_1_1_5_NORMAL_ORGANYL_BASES: &[(u8, &str, u8, &str)] = &[
    (15, "phosphoric acid", 8, "phosphoryl"),
    (15, "phosphoric acid", 34, "phosphoroselenoyl"),
    (33, "arsoric acid", 8, "arsoryl"),
    (51, "stiboric acid", 8, "stiboryl"),
];

fn p67_1_4_1_1_5_normal_alkoxy_name(carbons: usize) -> Option<String> {
    // P-67.1.4.1.1.5 + P-14.2.1: concatenation accepts a normal -OR
    // ligand throughout the implemented basic-numerical-term domain; C20 is
    // not a source boundary.
    let root = alkane_root(carbons)?;
    Some(if carbons <= 4 {
        format!("{root}oxy")
    } else {
        format!("{root}yloxy")
    })
}

fn p67_1_4_1_1_5_normal_organyl_ligand_name(
    carbons: usize,
    ligand_atomic_number: u8,
) -> Option<String> {
    match ligand_atomic_number {
        // P-29.3.2.1: a terminal normal hydrocarbon substituent uses the
        // traditional unlocanted alkyl form.
        6 => Some(format!("{}yl", alkane_root(carbons)?)),
        8 => p67_1_4_1_1_5_normal_alkoxy_name(carbons),
        // P-67.1.4.1.1.5 explicitly includes -SR among the groups restored
        // by additive concatenation.
        16 => Some(format!("{}ylsulfanyl", alkane_root(carbons)?)),
        _ => None,
    }
}

fn parse_p67_1_4_1_1_5_normal_organyl_ligand_name(
    name: &str,
    ligand_atomic_number: u8,
) -> Option<usize> {
    // P-67.1.4.1.1.5 + P-14.2.1: retain the special C1-C4 alkoxy
    // morphology, then recover higher normal roots directly from the basic
    // numerical term instead of enumerating carbon-chain pairs.
    if let Some(carbons) = (1..ALKANE_ROOTS.len()).find(|carbons| {
        p67_1_4_1_1_5_normal_organyl_ligand_name(*carbons, ligand_atomic_number).as_deref()
            == Some(name)
    }) {
        return Some(carbons);
    }
    let root = match ligand_atomic_number {
        6 => name.strip_suffix("yl")?,
        8 => name.strip_suffix("yloxy")?,
        16 => name.strip_suffix("ylsulfanyl")?,
        _ => return None,
    };
    let carbons = parse_basic_numerical_term(&format!("{root}a")).ok()?;
    ((21..=ALKANE_STEM_LIMIT).contains(&carbons) && alkane_root(carbons).as_deref() == Some(root))
        .then_some(carbons)
}

fn parse_p67_1_4_1_1_5_normal_organyl_pair_words(
    words: &str,
    ligand_atomic_number: u8,
) -> Option<(usize, usize)> {
    // P-67.1.4.1.1.5; P-14.5; P-35.1: identical simple alkoxy groups use
    // `di`, identical compound alkylsulfanyl groups use `bis(...)`, and
    // unlike rendered ligand words are cited alphabetically.
    if ligand_atomic_number == 8 {
        if let Some(ligand) = words.strip_prefix("di")
            && let Some(carbons) = parse_p67_1_4_1_1_5_normal_organyl_ligand_name(ligand, 8)
        {
            return Some((carbons, carbons));
        }
    } else if let Some(ligand) = words
        .strip_prefix("bis(")
        .and_then(|ligand| ligand.strip_suffix(')'))
        && let Some(carbons) = parse_p67_1_4_1_1_5_normal_organyl_ligand_name(ligand, 16)
    {
        return Some((carbons, carbons));
    }
    let (first, second) = words.split_once('(')?;
    let second = second.strip_suffix(')')?;
    if first >= second {
        return None;
    }
    Some((
        parse_p67_1_4_1_1_5_normal_organyl_ligand_name(first, ligand_atomic_number)?,
        parse_p67_1_4_1_1_5_normal_organyl_ligand_name(second, ligand_atomic_number)?,
    ))
}

fn p67_1_4_1_1_5_normal_organyl_pair_name(
    left_carbons: usize,
    right_carbons: usize,
    ligand_atomic_number: u8,
    base: usize,
) -> Option<String> {
    let mut ligands = [
        p67_1_4_1_1_5_normal_organyl_ligand_name(left_carbons, ligand_atomic_number)?,
        p67_1_4_1_1_5_normal_organyl_ligand_name(right_carbons, ligand_atomic_number)?,
    ];
    ligands.sort();
    let ligand_words = if ligands[0] == ligands[1] && ligand_atomic_number == 8 {
        format!("di{}", ligands[0])
    } else if ligands[0] == ligands[1] {
        format!("bis({})", ligands[0])
    } else {
        format!("{}({})", ligands[0], ligands[1])
    };
    Some(format!(
        "{ligand_words}{}",
        P67_1_4_1_1_5_NORMAL_ORGANYL_BASES.get(base)?.3
    ))
}

fn append_normal_alkyl_chain(
    graph: &mut ChemicalGraphV1,
    attachment: &str,
    carbons: usize,
) -> Result<(), NamingFailure> {
    // P-67.1.4.1.1.5 + P-14.2.1: the graph builder follows the same normal
    // carbon-count domain as the canonical ligand word.
    if !(1..=ALKANE_STEM_LIMIT).contains(&carbons) {
        return Err(NamingFailure::Unsupported {
            feature: format!("normal organyl ligand chain length {carbons}"),
            rule_area: "P-67.1.4.1.1.5 concatenative acyl prefixes".into(),
        });
    }
    let mut previous = attachment.to_string();
    for position in 0..carbons {
        let hydrogens = if carbons == 1 || position + 1 == carbons {
            3
        } else {
            2
        };
        previous = append_ligand_atom(
            graph,
            &previous,
            6,
            hydrogens,
            BondKind::Single,
            "normal_organyl_ligand_c",
        );
    }
    Ok(())
}

fn p67_1_4_1_1_5_normal_organyl_pair_graph(
    left_carbons: usize,
    right_carbons: usize,
    ligand_atomic_number: u8,
    base: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let (center_atomic_number, parent_acid, double_ligand, _) = P67_1_4_1_1_5_NORMAL_ORGANYL_BASES
        .get(base)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: format!("normal organyl acyl base {base}"),
            rule_area: "P-67.1.4.1.1.5 concatenative acyl prefixes".into(),
        })?;
    let mut graph = p67_parent_acid(parent_acid)?;
    let center = graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == *center_atomic_number)
        .expect("P-67 basic-acyl parent center")
        .id
        .clone();
    if *double_ligand != 8 {
        replace_double_oxygen(&mut graph, &center, *double_ligand, 0, BondKind::Double)?;
    }
    for carbons in [left_carbons, right_carbons] {
        let ligand = replace_one_hydroxy(&mut graph, &center, ligand_atomic_number, 0)?;
        append_normal_alkyl_chain(&mut graph, &ligand, carbons)?;
    }
    remove_center_hydroxy(graph, 1)
}

fn normal_alkyl_chain_from_ligand(
    graph: &ChemicalGraphV1,
    ligand: &str,
    center: &str,
) -> Option<Vec<String>> {
    let ligand_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == ligand))
        .collect::<Vec<_>>();
    if ligand_bonds.len() != 2
        || ligand_bonds
            .iter()
            .any(|bond| bond.kind != BondKind::Single)
    {
        return None;
    }
    let mut previous = ligand.to_string();
    let mut current = ligand_bonds
        .iter()
        .flat_map(|bond| bond.atoms.iter())
        .find(|id| *id != ligand && *id != center)?
        .clone();
    let mut chain = Vec::new();
    loop {
        if chain.iter().any(|id| id == &current) {
            return None;
        }
        let atom = graph.atoms.iter().find(|atom| atom.id == current)?;
        if atom.atomic_number != 6 || atom.formal_charge != 0 {
            return None;
        }
        chain.push(current.clone());
        let outgoing = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &current))
            .filter_map(|bond| {
                let neighbor = bond.atoms.iter().find(|id| *id != &current)?;
                (neighbor != &previous).then_some((bond, neighbor.clone()))
            })
            .collect::<Vec<_>>();
        if outgoing.len() > 1
            || outgoing
                .iter()
                .any(|(bond, _)| bond.kind != BondKind::Single)
        {
            return None;
        }
        let terminal = outgoing.is_empty();
        let expected_hydrogens = if terminal { 3 } else { 2 };
        if atom.implicit_hydrogens != expected_hydrogens {
            return None;
        }
        let Some((_, next)) = outgoing.into_iter().next() else {
            break;
        };
        previous = current;
        current = next;
    }
    // P-67.1.4.1.1.5 + P-14.2.1: derive the normal-chain length from the
    // graph through the implemented numerical-term limit.
    (chain.len() <= ALKANE_STEM_LIMIT).then_some(chain)
}

fn normal_alkyl_chain_from_center(
    graph: &ChemicalGraphV1,
    ligand: &str,
    center: &str,
) -> Option<Vec<String>> {
    let mut previous = center.to_string();
    let mut current = ligand.to_string();
    let mut chain = Vec::new();
    loop {
        if chain.iter().any(|id| id == &current) {
            return None;
        }
        let atom = graph.atoms.iter().find(|atom| atom.id == current)?;
        if atom.atomic_number != 6 || atom.formal_charge != 0 {
            return None;
        }
        chain.push(current.clone());
        let outgoing = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &current))
            .filter_map(|bond| {
                let neighbor = bond.atoms.iter().find(|id| *id != &current)?;
                (neighbor != &previous).then_some((bond, neighbor.clone()))
            })
            .collect::<Vec<_>>();
        if outgoing.len() > 1
            || outgoing
                .iter()
                .any(|(bond, _)| bond.kind != BondKind::Single)
        {
            return None;
        }
        let terminal = outgoing.is_empty();
        if atom.implicit_hydrogens != if terminal { 3 } else { 2 } {
            return None;
        }
        let Some((_, next)) = outgoing.into_iter().next() else {
            break;
        };
        previous = current;
        current = next;
    }
    (chain.len() <= ALKANE_STEM_LIMIT).then_some(chain)
}

fn propan_2_yl_from_center(
    graph: &ChemicalGraphV1,
    ligand: &str,
    center: &str,
) -> Option<Vec<String>> {
    // P-29.2 method (2) and P-29.3.2.2: the directly attached middle
    // carbon of propane gives the simple substituent prefix `propan-2-yl`.
    let carbon = graph.atoms.iter().find(|atom| atom.id == ligand)?;
    if carbon.atomic_number != 6 || carbon.formal_charge != 0 || carbon.implicit_hydrogens != 1 {
        return None;
    }
    let mut methyls = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == ligand))
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != ligand && *id != center))
        .filter(|id| {
            graph.atoms.iter().any(|atom| {
                atom.id == **id
                    && atom.atomic_number == 6
                    && atom.formal_charge == 0
                    && atom.implicit_hydrogens == 3
            }) && graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.iter().any(|candidate| candidate == *id))
                .count()
                == 1
        })
        .cloned()
        .collect::<Vec<_>>();
    methyls.sort();
    methyls.dedup();
    (methyls.len() == 2).then(|| {
        let mut atoms = vec![ligand.to_string()];
        atoms.extend(methyls);
        atoms
    })
}

fn cyclohexyl_from_center(
    graph: &ChemicalGraphV1,
    ligand: &str,
    center: &str,
) -> Option<Vec<String>> {
    // P-29.2 method (1) prints cyclohexyl as the monovalent substituent
    // obtained from the saturated six-membered carbon ring.
    let mut ring = vec![ligand.to_string()];
    let mut index = 0usize;
    while index < ring.len() {
        let current = ring[index].clone();
        for neighbor in graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == &current)
            })
            .flat_map(|bond| bond.atoms.iter())
            .filter(|id| **id != current && **id != center)
        {
            let atom = graph.atoms.iter().find(|atom| atom.id == *neighbor)?;
            if atom.atomic_number != 6 || atom.formal_charge != 0 {
                return None;
            }
            if !ring.contains(neighbor) {
                ring.push(neighbor.clone());
            }
        }
        index += 1;
    }
    if ring.len() != 6 {
        return None;
    }
    let internal_bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.iter().all(|id| ring.contains(id))
        })
        .count();
    if internal_bonds != 6 {
        return None;
    }
    for id in &ring {
        let atom = graph.atoms.iter().find(|atom| atom.id == *id)?;
        let internal_degree = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == BondKind::Single
                    && bond.atoms.iter().any(|candidate| candidate == id)
                    && bond.atoms.iter().all(|candidate| ring.contains(candidate))
            })
            .count();
        let expected_hydrogens = if id == ligand { 1 } else { 2 };
        if internal_degree != 2 || atom.implicit_hydrogens != expected_hydrogens {
            return None;
        }
    }
    Some(ring)
}

fn pyridin_2_yl_from_center(
    graph: &ChemicalGraphV1,
    ligand: &str,
    center: &str,
) -> Option<Vec<String>> {
    // P-29.3.4.1 prints pyridin-2-yl as the mancude six-membered ring with
    // the free valence at a carbon adjacent to ring nitrogen.
    let mut ring = vec![ligand.to_string()];
    let mut index = 0usize;
    while index < ring.len() {
        let current = ring[index].clone();
        for neighbor in graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &current))
            .flat_map(|bond| bond.atoms.iter())
            .filter(|id| **id != current && **id != center)
        {
            if !ring.contains(neighbor) {
                ring.push(neighbor.clone());
            }
        }
        index += 1;
    }
    if ring.len() != 6 {
        return None;
    }
    let ring_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().all(|id| ring.contains(id)))
        .collect::<Vec<_>>();
    if ring_bonds.len() != 6
        || ring_bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .count()
            != 3
        || ring_bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single)
            .count()
            != 3
    {
        return None;
    }
    let nitrogens = ring
        .iter()
        .filter(|id| {
            graph.atoms.iter().any(|atom| {
                atom.id.as_str() == id.as_str()
                    && atom.atomic_number == 7
                    && atom.formal_charge == 0
                    && atom.implicit_hydrogens == 0
            })
        })
        .cloned()
        .collect::<Vec<_>>();
    if nitrogens.len() != 1 {
        return None;
    }
    let nitrogen = &nitrogens[0];
    for id in &ring {
        let atom = graph.atoms.iter().find(|atom| atom.id == *id)?;
        let incident = ring_bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|candidate| candidate == id))
            .collect::<Vec<_>>();
        if incident.len() != 2
            || incident
                .iter()
                .filter(|bond| bond.kind == BondKind::Single)
                .count()
                != 1
            || incident
                .iter()
                .filter(|bond| bond.kind == BondKind::Double)
                .count()
                != 1
        {
            return None;
        }
        if id == ligand {
            if atom.atomic_number != 6
                || atom.formal_charge != 0
                || atom.implicit_hydrogens != 0
                || !incident.iter().any(|bond| {
                    bond.kind == BondKind::Double
                        && bond.atoms.iter().any(|candidate| candidate == nitrogen)
                })
            {
                return None;
            }
        } else if id != nitrogen
            && (atom.atomic_number != 6 || atom.formal_charge != 0 || atom.implicit_hydrogens != 1)
        {
            return None;
        }
    }
    Some(ring)
}

fn naphthalen_2_yl_from_center(
    graph: &ChemicalGraphV1,
    ligand: &str,
    center: &str,
) -> Option<Vec<String>> {
    // P-29.3.4.1 prints naphthalen-2-yl as the ten-carbon fused mancude
    // system with the free valence at a beta carbon, not next to a fusion
    // atom. Keep this bounded to that exact Kekule graph.
    let mut ring = vec![ligand.to_string()];
    let mut index = 0usize;
    while index < ring.len() {
        let current = ring[index].clone();
        for neighbor in graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &current))
            .flat_map(|bond| bond.atoms.iter())
            .filter(|id| **id != current && **id != center)
        {
            if !ring.contains(neighbor) {
                ring.push(neighbor.clone());
            }
        }
        index += 1;
    }
    if ring.len() != 10 {
        return None;
    }
    let ring_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().all(|id| ring.contains(id)))
        .collect::<Vec<_>>();
    if ring_bonds.len() != 11
        || ring_bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .count()
            != 5
        || ring_bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single)
            .count()
            != 6
    {
        return None;
    }
    let mut fusion_atoms = Vec::new();
    for id in &ring {
        let atom = graph.atoms.iter().find(|atom| atom.id == *id)?;
        if atom.atomic_number != 6 || atom.formal_charge != 0 {
            return None;
        }
        let incident = ring_bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|candidate| candidate == id))
            .collect::<Vec<_>>();
        if !matches!(incident.len(), 2 | 3)
            || incident
                .iter()
                .filter(|bond| bond.kind == BondKind::Double)
                .count()
                != 1
        {
            return None;
        }
        if incident.len() == 3 {
            fusion_atoms.push(id.clone());
        }
        let expected_hydrogens = if id == ligand || incident.len() == 3 {
            0
        } else {
            1
        };
        if atom.implicit_hydrogens != expected_hydrogens {
            return None;
        }
    }
    if fusion_atoms.len() != 2 {
        return None;
    }
    let fusion_bonds = ring_bonds
        .iter()
        .filter(|bond| bond.atoms.iter().all(|id| fusion_atoms.contains(id)))
        .collect::<Vec<_>>();
    let ligand_touches_fusion = ring_bonds.iter().any(|bond| {
        bond.atoms.iter().any(|id| id == ligand)
            && bond.atoms.iter().any(|id| fusion_atoms.contains(id))
    });
    if fusion_bonds.len() != 1 || fusion_bonds[0].kind != BondKind::Double || ligand_touches_fusion
    {
        return None;
    }
    Some(ring)
}

fn pyridin_1_4h_yl_from_center(
    graph: &ChemicalGraphV1,
    ligand: &str,
    center: &str,
) -> Option<Vec<String>> {
    // P-29.3.4.1 prints pyridin-1(4H)-yl with attachment at N-1 and added
    // indicated hydrogen at C-4: N-C2=C3-C4H2-C5=C6-N.
    let nitrogen = graph.atoms.iter().find(|atom| atom.id == ligand)?;
    if nitrogen.atomic_number != 7
        || nitrogen.formal_charge != 0
        || nitrogen.implicit_hydrogens != 0
    {
        return None;
    }
    let mut ring = vec![ligand.to_string()];
    let mut index = 0usize;
    while index < ring.len() {
        let current = ring[index].clone();
        for neighbor in graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|id| id == &current))
            .flat_map(|bond| bond.atoms.iter())
            .filter(|id| **id != current && **id != center)
        {
            if !ring.contains(neighbor) {
                ring.push(neighbor.clone());
            }
        }
        index += 1;
    }
    if ring.len() != 6 {
        return None;
    }
    let ring_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().all(|id| ring.contains(id)))
        .collect::<Vec<_>>();
    if ring_bonds.len() != 6
        || ring_bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .count()
            != 2
        || ring_bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single)
            .count()
            != 4
    {
        return None;
    }
    let mut added_hydrogen_carbons = 0usize;
    for id in &ring {
        let atom = graph.atoms.iter().find(|atom| atom.id == *id)?;
        let incident = ring_bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|candidate| candidate == id))
            .collect::<Vec<_>>();
        if incident.len() != 2 {
            return None;
        }
        let double_count = incident
            .iter()
            .filter(|bond| bond.kind == BondKind::Double)
            .count();
        if id == ligand {
            if double_count != 0 {
                return None;
            }
        } else if atom.atomic_number != 6 || atom.formal_charge != 0 {
            return None;
        } else if atom.implicit_hydrogens == 2 {
            if double_count != 0 {
                return None;
            }
            added_hydrogen_carbons += 1;
        } else if atom.implicit_hydrogens != 1 || double_count != 1 {
            return None;
        }
    }
    (added_hydrogen_carbons == 1).then_some(ring)
}

const P67_PROPAN_2_YL_PROFILE: usize = 0;
const P67_CYCLOHEXYL_PROFILE: usize = usize::MAX;
const P67_PYRIDIN_2_YL_PROFILE: usize = usize::MAX - 1;
const P67_NAPHTHALEN_2_YL_PROFILE: usize = usize::MAX - 2;
const P67_PYRIDIN_1_4H_YL_PROFILE: usize = usize::MAX - 3;

fn name_p67_1_4_1_1_5_normal_organyl_pair_for_ligand(
    graph: &ChemicalGraphV1,
    ligand_atomic_number: u8,
) -> Result<Option<String>, NamingFailure> {
    let topology = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Ok(None);
    }
    let center = &topology.sites[0].atom;
    let Some(center_atom) = graph.atoms.iter().find(|atom| atom.id == *center) else {
        return Ok(None);
    };
    let center_atomic_number = center_atom.atomic_number;
    let center_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == center))
        .collect::<Vec<_>>();
    if center_bonds.len() != 3 {
        return Ok(None);
    }
    let double_ligands = center_bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double)
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != center).cloned())
        .collect::<Vec<_>>();
    let organyl_ligands = center_bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single)
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != center).cloned())
        .filter(|id| {
            graph.atoms.iter().any(|atom| {
                atom.id.as_str() == id.as_str()
                    && atom.atomic_number == ligand_atomic_number
                    && atom.implicit_hydrogens == 0
            })
        })
        .collect::<Vec<_>>();
    if double_ligands.len() != 1 || organyl_ligands.len() != 2 {
        return Ok(None);
    }
    let double_atomic_number = graph
        .atoms
        .iter()
        .find(|atom| atom.id.as_str() == double_ligands[0].as_str())
        .map(|atom| atom.atomic_number);
    let Some(base) = P67_1_4_1_1_5_NORMAL_ORGANYL_BASES.iter().position(
        |(center_number, _, double_number, _)| {
            *center_number == center_atomic_number && Some(*double_number) == double_atomic_number
        },
    ) else {
        return Ok(None);
    };
    let Some(left) = normal_alkyl_chain_from_ligand(graph, &organyl_ligands[0], center) else {
        return Ok(None);
    };
    let Some(right) = normal_alkyl_chain_from_ligand(graph, &organyl_ligands[1], center) else {
        return Ok(None);
    };
    let left_carbons = left.len();
    let right_carbons = right.len();
    let consumed = std::iter::once(center.clone())
        .chain(std::iter::once(double_ligands[0].clone()))
        .chain(organyl_ligands)
        .chain(left)
        .chain(right)
        .collect::<std::collections::HashSet<_>>();
    if consumed.len() != graph.atoms.len() {
        return Ok(None);
    }
    Ok(p67_1_4_1_1_5_normal_organyl_pair_name(
        left_carbons,
        right_carbons,
        ligand_atomic_number,
        base,
    ))
}

fn name_p67_1_4_1_1_5_normal_organyl_pair(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for ligand_atomic_number in [8, 16] {
        if let Some(name) =
            name_p67_1_4_1_1_5_normal_organyl_pair_for_ligand(graph, ligand_atomic_number)?
        {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn parse_p67_1_4_1_1_5_normal_organyl_pair(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-67.1.4.1.1.5 + P-14.2.1: parse the two rendered ligand words and
    // construct one graph. Extending the old nested C1-C20 enumeration to
    // the P-14 domain would create an artificial quadratic rule boundary.
    for (base, (_, _, _, base_name)) in P67_1_4_1_1_5_NORMAL_ORGANYL_BASES.iter().enumerate() {
        let Some(words) = name.strip_suffix(base_name) else {
            continue;
        };
        for ligand_atomic_number in [8, 16] {
            let Some((left_carbons, right_carbons)) =
                parse_p67_1_4_1_1_5_normal_organyl_pair_words(words, ligand_atomic_number)
            else {
                continue;
            };
            if p67_1_4_1_1_5_normal_organyl_pair_name(
                left_carbons,
                right_carbons,
                ligand_atomic_number,
                base,
            )
            .as_deref()
                == Some(name)
            {
                return p67_1_4_1_1_5_normal_organyl_pair_graph(
                    left_carbons,
                    right_carbons,
                    ligand_atomic_number,
                    base,
                )
                .map(Some);
            }
        }
    }
    Ok(None)
}

fn p67_1_4_1_1_6_graph(spec: &P67116SourcePrefix) -> Result<ChemicalGraphV1, NamingFailure> {
    let center_id = "p67_parent_hydride_center".to_string();
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "prefix".into(),
            atoms: vec![center_id.clone()],
            count: 1,
        }],
        atoms: vec![AtomV1 {
            id: center_id.clone(),
            atomic_number: spec.center,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: spec.center_hydrogens,
        }],
        bonds: Vec::new(),
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    for ligand in spec.ligands {
        match ligand {
            P67116Ligand::Hydroxy => {
                append_ligand_atom(&mut graph, &center_id, 8, 1, BondKind::Single, "hydroxy");
            }
            P67116Ligand::Sulfanyl => {
                append_ligand_atom(&mut graph, &center_id, 16, 1, BondKind::Single, "sulfanyl");
            }
            P67116Ligand::Chloro => {
                append_ligand_atom(&mut graph, &center_id, 17, 0, BondKind::Single, "chloro");
            }
            P67116Ligand::Amino => {
                append_ligand_atom(&mut graph, &center_id, 7, 2, BondKind::Single, "amino");
            }
            P67116Ligand::Methoxy => {
                let oxygen =
                    append_ligand_atom(&mut graph, &center_id, 8, 0, BondKind::Single, "methoxy_o");
                append_ligand_atom(&mut graph, &oxygen, 6, 3, BondKind::Single, "methoxy_c");
            }
            P67116Ligand::Oxo => {
                append_ligand_atom(&mut graph, &center_id, 8, 0, BondKind::Double, "oxo");
            }
        }
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: spec
                .free_orders
                .iter()
                .map(|order| FreeValenceSiteV1 {
                    atom: center_id.clone(),
                    order: *order,
                })
                .collect(),
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn p67_simple_multiplier(count: usize) -> &'static str {
    match count {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        _ => unreachable!("P-67.1.4.2 mononuclear ligand count exceeds four"),
    }
}

fn p67_parent_hydride_suffix(
    center: u8,
    free_orders: &[FreeValenceOrderV1],
) -> Option<&'static str> {
    let all_single = free_orders
        .iter()
        .all(|order| *order == FreeValenceOrderV1::Single);
    match (center, free_orders) {
        (5, [FreeValenceOrderV1::Double]) => Some("boranylidene"),
        (5, [FreeValenceOrderV1::Triple]) => Some("boranylidyne"),
        (14, [FreeValenceOrderV1::Double]) => Some("silanylidene"),
        (14, [FreeValenceOrderV1::Triple]) => Some("silanylidyne"),
        (5, orders) if all_single && orders.len() == 1 => Some("boranyl"),
        (5, orders) if all_single && orders.len() == 2 => Some("boranediyl"),
        (5, orders) if all_single && orders.len() == 3 => Some("boranetriyl"),
        (14, orders) if all_single && orders.len() == 1 => Some("silyl"),
        (14, orders) if all_single && orders.len() == 2 => Some("silanediyl"),
        (14, orders) if all_single && orders.len() == 3 => Some("silanetriyl"),
        (14, orders) if all_single && orders.len() == 4 => Some("silanetetrayl"),
        (7, [FreeValenceOrderV1::Double]) => Some("azanylidene"),
        (15, [FreeValenceOrderV1::Double]) => Some("phosphanylidene"),
        (33, [FreeValenceOrderV1::Double]) => Some("arsanylidene"),
        (51, [FreeValenceOrderV1::Double]) => Some("stibanylidene"),
        (7, [FreeValenceOrderV1::Triple]) => Some("azanylidyne"),
        (15, [FreeValenceOrderV1::Triple]) => Some("phosphanylidyne"),
        (33, [FreeValenceOrderV1::Triple]) => Some("arsanylidyne"),
        (51, [FreeValenceOrderV1::Triple]) => Some("stibanylidyne"),
        (7, orders) if all_single && orders.len() == 1 => Some("azanyl"),
        (15, orders) if all_single && orders.len() == 1 => Some("phosphanyl"),
        (33, orders) if all_single && orders.len() == 1 => Some("arsanyl"),
        (51, orders) if all_single && orders.len() == 1 => Some("stibanyl"),
        (7, orders) if all_single && orders.len() == 2 => Some("azanediyl"),
        (15, orders) if all_single && orders.len() == 2 => Some("phosphanediyl"),
        (33, orders) if all_single && orders.len() == 2 => Some("arsanediyl"),
        (51, orders) if all_single && orders.len() == 2 => Some("stibanediyl"),
        (7, orders) if all_single && orders.len() == 3 => Some("azanetriyl"),
        (15, orders) if all_single && orders.len() == 3 => Some("phosphanetriyl"),
        (33, orders) if all_single && orders.len() == 3 => Some("arsanetriyl"),
        (51, orders) if all_single && orders.len() == 3 => Some("stibanetriyl"),
        _ => None,
    }
}

// P-67.1.4.2, PDF pp. 708-709: boron- and silicon-acid groups are not
// acid-acyl vocabulary entries. They are substitutively named borane/silane
// groups. The printed ligand set includes amino, chloro, hydroxy, methoxy,
// and sulfanyl; P-29.1.2/P-29.3.2 establish normal alkyl substitution, and
// the directly linked P-68 `difluoroboranyl` example establishes the complete
// F/Cl/Br/I set. These
// ligands and oxo compose around the free-valence suffix; `borono` remains the
// one retained preselected exception.
fn name_p67_parent_hydride_prefix(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    let topology = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let center_id = topology
        .sites
        .first()
        .map(|site| site.atom.as_str())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "borane/silane prefix has no free valence".into(),
            rule_area: "P-67.1.4.2".into(),
        })?;
    if topology.sites.iter().any(|site| site.atom != center_id) {
        return Err(NamingFailure::Unsupported {
            feature: "borane/silane prefix free valences occur on different atoms".into(),
            rule_area: "P-67.1.4.2".into(),
        });
    }
    let center = graph
        .atoms
        .iter()
        .find(|atom| atom.id == center_id)
        .expect("validated free-valence topology");
    if !matches!(center.atomic_number, 5 | 7 | 14 | 15 | 33 | 51) {
        return Err(NamingFailure::Unsupported {
            feature: "free-valence center is not B, N, Si, P, As, or Sb".into(),
            rule_area: "P-67.1.4.1.1.6/P-67.1.4.2".into(),
        });
    }
    let free_orders = topology
        .sites
        .iter()
        .map(|site| site.order)
        .collect::<Vec<_>>();
    let suffix =
        p67_parent_hydride_suffix(center.atomic_number, &free_orders).ok_or_else(|| {
            NamingFailure::Unsupported {
                feature: "unsupported mixed borane/silane free-valence topology".into(),
                rule_area: "P-67.1.4.2/P-29".into(),
            }
        })?;

    // amino, bromo, chloro, fluoro, hydroxy, iodo, methoxy, oxo,
    // selanyl, sulfanyl, tellanyl, methyl (normal-alkyl placeholder),
    // hydroperoxy, methylperoxy (normal-alkylperoxy placeholder), disulfanyl,
    // sulfanyloxy, hydroxyselanyl, selanylsulfanyl, sulfanylselanyl,
    // selanyloxy, tellanyloxy, hydroxytellanyl, sulfanyltellanyl,
    // tellanylsulfanyl, hydroxysulfanyl, diselanyl, ditellanyl,
    // selanyltellanyl, tellanylselanyl
    let mut counts = [0usize; 29];
    let mut alkoxy_carbons = Vec::new();
    // Reserved values are bounded P-29 printed cyclic/branched profiles;
    // positive nonreserved values remain normal-chain carbon counts.
    let mut alkyl_carbons = Vec::new();
    let mut alkylperoxy_carbons = Vec::new();
    let mut consumed = std::collections::HashSet::from([center.id.clone()]);
    for bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &center.id))
    {
        let ligand_id = bond.atoms.iter().find(|id| *id != &center.id).unwrap();
        let ligand = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *ligand_id)
            .unwrap();
        consumed.insert(ligand.id.clone());
        let kind = match (ligand.atomic_number, ligand.implicit_hydrogens, bond.kind) {
            (7, 2, BondKind::Single) => 0,
            (7, 0, BondKind::Single) => {
                let atoms = pyridin_1_4h_yl_from_center(graph, &ligand.id, &center.id)
                    .ok_or_else(|| NamingFailure::Unsupported {
                        feature: "zero-hydrogen N-bound ligand is not the reviewed pyridin-1(4H)-yl graph".into(),
                        rule_area: "P-67.1.4.2/P-29.3.4.1".into(),
                    })?;
                if !matches!(center.atomic_number, 5 | 14) {
                    return Err(NamingFailure::Unsupported {
                        feature: "pyridin-1(4H)-yl ligand has only been source-reviewed in the P-67.1.4.2 borane/silane route".into(),
                        rule_area: "P-67.1.4.2/P-29.3.4.1".into(),
                    });
                }
                consumed.extend(atoms);
                alkyl_carbons.push(P67_PYRIDIN_1_4H_YL_PROFILE);
                11
            }
            (35, 0, BondKind::Single) => 1,
            (17, 0, BondKind::Single) => 2,
            (9, 0, BondKind::Single) => 3,
            (8, 1, BondKind::Single) => 4,
            (53, 0, BondKind::Single) => 5,
            (8, 0, BondKind::Double) => 7,
            (34, 1, BondKind::Single) => 8,
            (34, 0, BondKind::Single) => {
                if ligand.formal_charge != 0 {
                    return Err(NamingFailure::Unsupported {
                        feature: "charged selenium ligand is not a reviewed neutral chalcogen pair"
                            .into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-35.3.1".into(),
                    });
                }
                let distal_bonds = graph
                    .bonds
                    .iter()
                    .filter(|candidate| {
                        candidate.kind == BondKind::Single
                            && candidate.atoms.iter().any(|id| id == &ligand.id)
                    })
                    .collect::<Vec<_>>();
                if distal_bonds.len() != 2 {
                    return Err(NamingFailure::Unsupported {
                        feature: "zero-hydrogen selenium ligand is not terminal -Se-OH or -Se-SH"
                            .into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-35.3.1".into(),
                    });
                }
                let distal_id = distal_bonds
                    .iter()
                    .flat_map(|candidate| candidate.atoms.iter())
                    .find(|id| *id != &ligand.id && *id != &center.id)
                    .expect("two-bond selenium ligand has a distal atom");
                let distal = graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *distal_id)
                    .expect("validated graph distal selenium-pair atom");
                if !matches!(distal.atomic_number, 8 | 16 | 34 | 52)
                    || distal.formal_charge != 0
                    || distal.implicit_hydrogens != 1
                    || graph
                        .bonds
                        .iter()
                        .filter(|candidate| candidate.atoms.iter().any(|id| id == &distal.id))
                        .count()
                        != 1
                {
                    return Err(NamingFailure::Unsupported {
                        feature: "zero-hydrogen selenium ligand is not terminal -Se-OH, -Se-SH, -Se-SeH, or -Se-TeH"
                            .into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-35.3.1".into(),
                    });
                }
                consumed.insert(distal.id.clone());
                match distal.atomic_number {
                    8 => 16,
                    16 => 18,
                    34 => 25,
                    52 => 28,
                    _ => unreachable!(),
                }
            }
            (16, 1, BondKind::Single) => 9,
            (52, 1, BondKind::Single) => 10,
            (52, 0, BondKind::Single) => {
                if ligand.formal_charge != 0 {
                    return Err(NamingFailure::Unsupported {
                        feature:
                            "charged tellurium ligand is not a reviewed neutral chalcogen pair"
                                .into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-57.4".into(),
                    });
                }
                let distal_bonds = graph
                    .bonds
                    .iter()
                    .filter(|candidate| {
                        candidate.kind == BondKind::Single
                            && candidate.atoms.iter().any(|id| id == &ligand.id)
                    })
                    .collect::<Vec<_>>();
                if distal_bonds.len() != 2 {
                    return Err(NamingFailure::Unsupported {
                        feature: "zero-hydrogen tellurium ligand is not terminal -Te-OH".into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-57.4".into(),
                    });
                }
                let distal_id = distal_bonds
                    .iter()
                    .flat_map(|candidate| candidate.atoms.iter())
                    .find(|id| *id != &ligand.id && *id != &center.id)
                    .expect("two-bond tellurium ligand has a distal atom");
                let distal = graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *distal_id)
                    .expect("validated graph distal tellurium-pair atom");
                if !matches!(distal.atomic_number, 8 | 16 | 34 | 52)
                    || distal.formal_charge != 0
                    || distal.implicit_hydrogens != 1
                    || graph
                        .bonds
                        .iter()
                        .filter(|candidate| candidate.atoms.iter().any(|id| id == &distal.id))
                        .count()
                        != 1
                {
                    return Err(NamingFailure::Unsupported {
                        feature: "zero-hydrogen tellurium ligand is not terminal -Te-OH, -Te-SH, -Te-SeH, or -Te-TeH"
                            .into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-57.4".into(),
                    });
                }
                consumed.insert(distal.id.clone());
                match distal.atomic_number {
                    8 => 21,
                    16 => 22,
                    34 => 27,
                    52 => 26,
                    _ => unreachable!(),
                }
            }
            (16, 0, BondKind::Single) => {
                if ligand.formal_charge != 0 {
                    return Err(NamingFailure::Unsupported {
                        feature: "charged sulfur ligand is not a reviewed neutral chalcogen pair"
                            .into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-35.3.1".into(),
                    });
                }
                let distal_bonds = graph
                    .bonds
                    .iter()
                    .filter(|candidate| {
                        candidate.kind == BondKind::Single
                            && candidate.atoms.iter().any(|id| id == &ligand.id)
                    })
                    .collect::<Vec<_>>();
                if distal_bonds.len() != 2 {
                    return Err(NamingFailure::Unsupported {
                        feature: "zero-hydrogen sulfur ligand is not terminal -S-SH or -S-SeH"
                            .into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-35.3.1".into(),
                    });
                }
                let distal_id = distal_bonds
                    .iter()
                    .flat_map(|candidate| candidate.atoms.iter())
                    .find(|id| *id != &ligand.id && *id != &center.id)
                    .expect("two-bond sulfur ligand has a distal atom");
                let distal = graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *distal_id)
                    .expect("validated graph distal disulfanyl atom");
                if !matches!(distal.atomic_number, 8 | 16 | 34 | 52)
                    || distal.formal_charge != 0
                    || distal.implicit_hydrogens != 1
                    || graph
                        .bonds
                        .iter()
                        .filter(|candidate| candidate.atoms.iter().any(|id| id == &distal.id))
                        .count()
                        != 1
                {
                    return Err(NamingFailure::Unsupported {
                        feature: "zero-hydrogen sulfur ligand is not terminal -S-OH, -S-SH, -S-SeH, or -S-TeH"
                            .into(),
                        rule_area: "P-67.1.4.2/P-63.4.2.2/P-35.3.1".into(),
                    });
                }
                consumed.insert(distal.id.clone());
                match distal.atomic_number {
                    8 => 24,
                    16 => 14,
                    34 => 17,
                    52 => 23,
                    _ => unreachable!(),
                }
            }
            (8, 0, BondKind::Single) => {
                if let Some(chain) = normal_alkyl_chain_from_ligand(graph, &ligand.id, &center.id) {
                    consumed.extend(chain.iter().cloned());
                    alkoxy_carbons.push(chain.len());
                    6
                } else {
                    let distal_bonds = graph
                        .bonds
                        .iter()
                        .filter(|candidate| {
                            candidate.kind == BondKind::Single
                                && candidate.atoms.iter().any(|id| id == &ligand.id)
                        })
                        .collect::<Vec<_>>();
                    if distal_bonds.len() != 2 {
                        return Err(NamingFailure::Unsupported {
                            feature: "single-bonded O ligand is not hydroxy, normal alkoxy, hydroperoxy, or normal alkylperoxy"
                                .into(),
                            rule_area: "P-67.1.4.2 substitutive ligand composition".into(),
                        });
                    }
                    let distal_id = distal_bonds
                        .iter()
                        .flat_map(|candidate| candidate.atoms.iter())
                        .find(|id| *id != &ligand.id && *id != &center.id)
                        .expect("two-bond oxygen ligand has a distal atom");
                    let distal = graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == *distal_id)
                        .expect("validated graph distal peroxide atom");
                    if matches!(distal.atomic_number, 16 | 34 | 52)
                        && ligand.formal_charge == 0
                        && distal.formal_charge == 0
                        && distal.implicit_hydrogens == 1
                        && graph
                            .bonds
                            .iter()
                            .filter(|candidate| candidate.atoms.iter().any(|id| id == &distal.id))
                            .count()
                            == 1
                    {
                        consumed.insert(distal.id.clone());
                        match distal.atomic_number {
                            16 => 15,
                            34 => 19,
                            52 => 20,
                            _ => unreachable!(),
                        }
                    } else if distal.atomic_number != 8 || distal.formal_charge != 0 {
                        return Err(NamingFailure::Unsupported {
                            feature: "single-bonded O ligand is not terminal -O-SH, -O-SeH, -O-TeH, or a reviewed oxygen ligand"
                                .into(),
                            rule_area: "P-67.1.4.2/P-63.3.1/P-63.4.1/P-63.4.2.2".into(),
                        });
                    } else if distal.implicit_hydrogens == 1
                        && graph
                            .bonds
                            .iter()
                            .filter(|candidate| candidate.atoms.iter().any(|id| id == &distal.id))
                            .count()
                            == 1
                    {
                        consumed.insert(distal.id.clone());
                        12
                    } else if distal.implicit_hydrogens == 0 {
                        consumed.insert(distal.id.clone());
                        let carbon_id = graph
                            .bonds
                            .iter()
                            .filter(|candidate| {
                                candidate.kind == BondKind::Single
                                    && candidate.atoms.iter().any(|id| id == &distal.id)
                            })
                            .flat_map(|candidate| candidate.atoms.iter())
                            .find(|id| **id != distal.id && **id != ligand.id)
                            .ok_or_else(|| NamingFailure::Unsupported {
                                feature: "peroxy ligand has no organyl attachment".into(),
                                rule_area: "P-67.1.4.2/P-63.3.1/P-63.4.1".into(),
                            })?;
                        if let Some(atoms) = propan_2_yl_from_center(graph, carbon_id, &distal.id) {
                            consumed.extend(atoms);
                            alkylperoxy_carbons.push(P67_PROPAN_2_YL_PROFILE);
                        } else {
                            let chain = normal_alkyl_chain_from_ligand(
                                graph,
                                &distal.id,
                                &ligand.id,
                            )
                            .ok_or_else(|| NamingFailure::Unsupported {
                                feature: "peroxy ligand is not terminal hydroperoxy, a supported P-14 normal alkylperoxy, or propan-2-ylperoxy"
                                    .into(),
                                rule_area: "P-67.1.4.2/P-63.3.1/P-63.4.1/P-29.3.2.2".into(),
                            })?;
                            consumed.extend(chain.iter().cloned());
                            alkylperoxy_carbons.push(chain.len());
                        }
                        13
                    } else {
                        return Err(NamingFailure::Unsupported {
                            feature: "peroxy ligand has unsupported oxygen hydrogen count".into(),
                            rule_area: "P-67.1.4.2/P-63.3.1/P-63.4.1".into(),
                        });
                    }
                }
            }
            (6, _, BondKind::Single) => {
                if let Some(atoms) = propan_2_yl_from_center(graph, &ligand.id, &center.id) {
                    if !matches!(center.atomic_number, 5 | 14) {
                        return Err(NamingFailure::Unsupported {
                            feature: "propan-2-yl ligand has only been source-reviewed in the P-67.1.4.2 borane/silane route".into(),
                            rule_area: "P-67.1.4.2/P-29.3.2.2".into(),
                        });
                    }
                    consumed.extend(atoms);
                    alkyl_carbons.push(P67_PROPAN_2_YL_PROFILE);
                } else if let Some(atoms) = cyclohexyl_from_center(graph, &ligand.id, &center.id) {
                    if !matches!(center.atomic_number, 5 | 14) {
                        return Err(NamingFailure::Unsupported {
                            feature: "cyclohexyl ligand has only been source-reviewed in the P-67.1.4.2 borane/silane route".into(),
                            rule_area: "P-67.1.4.2/P-29.2".into(),
                        });
                    }
                    consumed.extend(atoms);
                    alkyl_carbons.push(P67_CYCLOHEXYL_PROFILE);
                } else if let Some(atoms) = pyridin_2_yl_from_center(graph, &ligand.id, &center.id)
                {
                    if !matches!(center.atomic_number, 5 | 14) {
                        return Err(NamingFailure::Unsupported {
                            feature: "pyridin-2-yl ligand has only been source-reviewed in the P-67.1.4.2 borane/silane route".into(),
                            rule_area: "P-67.1.4.2/P-29.3.4.1".into(),
                        });
                    }
                    consumed.extend(atoms);
                    alkyl_carbons.push(P67_PYRIDIN_2_YL_PROFILE);
                } else if let Some(atoms) =
                    naphthalen_2_yl_from_center(graph, &ligand.id, &center.id)
                {
                    if !matches!(center.atomic_number, 5 | 14) {
                        return Err(NamingFailure::Unsupported {
                            feature: "naphthalen-2-yl ligand has only been source-reviewed in the P-67.1.4.2 borane/silane route".into(),
                            rule_area: "P-67.1.4.2/P-29.3.4.1".into(),
                        });
                    }
                    consumed.extend(atoms);
                    alkyl_carbons.push(P67_NAPHTHALEN_2_YL_PROFILE);
                } else {
                    let chain = normal_alkyl_chain_from_center(graph, &ligand.id, &center.id)
                        .ok_or_else(|| NamingFailure::Unsupported {
                            feature: "C-bound ligand is not a supported P-29 normal alkyl or reviewed exact organyl"
                                .into(),
                            rule_area: "P-67.1.4.2 substitutive ligand composition".into(),
                        })?;
                    consumed.extend(chain.iter().cloned());
                    alkyl_carbons.push(chain.len());
                }
                11
            }
            _ => {
                return Err(NamingFailure::Unsupported {
                    feature: "borane/silane ligand is outside the reviewed P-67.1.4.2 set".into(),
                    rule_area: "P-67.1.4.2 substitutive ligand composition".into(),
                });
            }
        };
        counts[kind] += 1;
    }
    if consumed.len() != graph.atoms.len() {
        return Err(NamingFailure::Unsupported {
            feature: "borane/silane ligand has an unconsumed substituent branch".into(),
            rule_area: "P-67.1.4.2 substitutive ligand composition".into(),
        });
    }
    alkoxy_carbons.sort_unstable();
    alkyl_carbons.sort_unstable();
    alkylperoxy_carbons.sort_unstable();
    let bounded_non_normal_count = alkyl_carbons
        .iter()
        .filter(|carbons| {
            matches!(
                **carbons,
                P67_PROPAN_2_YL_PROFILE
                    | P67_CYCLOHEXYL_PROFILE
                    | P67_PYRIDIN_2_YL_PROFILE
                    | P67_NAPHTHALEN_2_YL_PROFILE
                    | P67_PYRIDIN_1_4H_YL_PROFILE
            )
        })
        .count();
    if bounded_non_normal_count > 1
        || (bounded_non_normal_count == 1
            && (alkyl_carbons.len() != 1
                || counts
                    .iter()
                    .enumerate()
                    .any(|(index, count)| index != 11 && *count > 0)))
    {
        return Err(NamingFailure::Unsupported {
            feature: "mixed or repeated cyclic/branched organyl ligands are outside the directly reviewed boundary".into(),
            rule_area: "P-67.1.4.2/P-29.2/P-29.3.2.2".into(),
        });
    }
    let bounded_non_normal_peroxy_count = alkylperoxy_carbons
        .iter()
        .filter(|carbons| **carbons == P67_PROPAN_2_YL_PROFILE)
        .count();
    if bounded_non_normal_peroxy_count > 1
        || (bounded_non_normal_peroxy_count == 1
            && (alkylperoxy_carbons.len() != 1
                || counts
                    .iter()
                    .enumerate()
                    .any(|(index, count)| index != 13 && *count > 0)))
    {
        return Err(NamingFailure::Unsupported {
            feature: "mixed or repeated propan-2-ylperoxy ligands are outside the directly reviewed boundary".into(),
            rule_area: "P-67.1.4.2/P-63.3.1/P-29.3.2.2".into(),
        });
    }

    if center.atomic_number != 5
        && center.atomic_number != 14
        && (counts[12] > 0
            || counts[13] > 0
            || counts[14] > 0
            || counts[15] > 0
            || counts[16] > 0
            || counts[17] > 0
            || counts[18] > 0
            || counts[19] > 0
            || counts[20] > 0
            || counts[21] > 0
            || counts[22] > 0
            || counts[23] > 0
            || counts[24] > 0
            || counts[25] > 0
            || counts[26] > 0
            || counts[27] > 0
            || counts[28] > 0)
    {
        return Err(NamingFailure::Unsupported {
            feature: "extended chalcogen ligand composition has only been source-reviewed for the P-67.1.4.2 borane/silane route"
                .into(),
            rule_area: "P-67.1.4.2/P-63.3.1/P-63.4.1/P-63.4.2.2".into(),
        });
    }

    let free_weight: usize = free_orders
        .iter()
        .map(|order| match order {
            FreeValenceOrderV1::Single => 1,
            FreeValenceOrderV1::Double => 2,
            FreeValenceOrderV1::Triple => 3,
        })
        .sum();
    let ligand_weight =
        counts[..7].iter().sum::<usize>() + 2 * counts[7] + counts[8..].iter().sum::<usize>();
    let bonding_number = free_weight + ligand_weight + usize::from(center.implicit_hydrogens);
    let allowed = match center.atomic_number {
        5 => bonding_number == 3,
        14 => bonding_number == 4,
        7 | 15 | 33 | 51 => matches!(bonding_number, 3 | 5),
        _ => false,
    };
    if !allowed {
        return Err(NamingFailure::Unsupported {
            feature: "borane/silane prefix does not preserve the parent-hydride valence".into(),
            rule_area: "P-67.1.4.2/P-29".into(),
        });
    }
    if center.atomic_number == 5
        && counts
            == [
                0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                0,
            ]
        && free_orders == [FreeValenceOrderV1::Single]
        && center.implicit_hydrogens == 0
    {
        return Ok("borono".into());
    }

    // P-67.1.4.2 + P-14.5.1: each distinct normal alkyl or alkoxy is a simple
    // detachable prefix of the parent hydride. Establish alphabetical order
    // on the unmultiplied words, then insert a multiplier only for repeats.
    let mut alkoxy_units = Vec::<(String, usize)>::new();
    for carbons in alkoxy_carbons {
        let word =
            p67_1_4_1_1_5_normal_alkoxy_name(carbons).expect("validated normal alkoxy length");
        if let Some((_, count)) = alkoxy_units.iter_mut().find(|(unit, _)| unit == &word) {
            *count += 1;
        } else {
            alkoxy_units.push((word, 1));
        }
    }
    let mut alkyl_units = Vec::<(String, usize)>::new();
    for carbons in alkyl_carbons {
        let word = if carbons == P67_PROPAN_2_YL_PROFILE {
            "propan-2-yl".to_string()
        } else if carbons == P67_CYCLOHEXYL_PROFILE {
            "cyclohexyl".to_string()
        } else if carbons == P67_PYRIDIN_2_YL_PROFILE {
            "pyridin-2-yl".to_string()
        } else if carbons == P67_NAPHTHALEN_2_YL_PROFILE {
            "naphthalen-2-yl".to_string()
        } else if carbons == P67_PYRIDIN_1_4H_YL_PROFILE {
            "pyridin-1(4H)-yl".to_string()
        } else {
            p67_1_4_1_1_5_normal_organyl_ligand_name(carbons, 6)
                .expect("validated normal alkyl length")
        };
        if let Some((_, count)) = alkyl_units.iter_mut().find(|(unit, _)| unit == &word) {
            *count += 1;
        } else {
            alkyl_units.push((word, 1));
        }
    }
    let mut alkylperoxy_units = Vec::<(String, usize)>::new();
    for carbons in alkylperoxy_carbons {
        let word = if carbons == P67_PROPAN_2_YL_PROFILE {
            "propan-2-ylperoxy".to_string()
        } else {
            format!(
                "{}peroxy",
                p67_1_4_1_1_5_normal_organyl_ligand_name(carbons, 6)
                    .expect("validated normal alkylperoxy length")
            )
        };
        if let Some((_, count)) = alkylperoxy_units.iter_mut().find(|(unit, _)| unit == &word) {
            *count += 1;
        } else {
            alkylperoxy_units.push((word, 1));
        }
    }
    let distinct = counts
        .iter()
        .enumerate()
        .filter(|(index, count)| !matches!(*index, 6 | 11 | 13) && **count > 0)
        .count()
        + alkoxy_units.len()
        + alkyl_units.len()
        + alkylperoxy_units.len();
    let mut name = String::new();
    let mut units = vec![
        ("amino".to_string(), 0usize, counts[0]),
        ("bromo".to_string(), 1, counts[1]),
        ("chloro".to_string(), 2, counts[2]),
        ("fluoro".to_string(), 3, counts[3]),
        ("hydroxy".to_string(), 4, counts[4]),
        ("iodo".to_string(), 5, counts[5]),
        ("oxo".to_string(), 7, counts[7]),
        ("selanyl".to_string(), 8, counts[8]),
        ("sulfanyl".to_string(), 9, counts[9]),
        ("tellanyl".to_string(), 10, counts[10]),
        ("hydroperoxy".to_string(), 12, counts[12]),
        ("disulfanyl".to_string(), 14, counts[14]),
        ("sulfanyloxy".to_string(), 15, counts[15]),
        ("hydroxyselanyl".to_string(), 16, counts[16]),
        ("selanylsulfanyl".to_string(), 17, counts[17]),
        ("sulfanylselanyl".to_string(), 18, counts[18]),
        ("selanyloxy".to_string(), 19, counts[19]),
        ("tellanyloxy".to_string(), 20, counts[20]),
        ("hydroxytellanyl".to_string(), 21, counts[21]),
        ("sulfanyltellanyl".to_string(), 22, counts[22]),
        ("tellanylsulfanyl".to_string(), 23, counts[23]),
        ("hydroxysulfanyl".to_string(), 24, counts[24]),
        ("diselanyl".to_string(), 25, counts[25]),
        ("ditellanyl".to_string(), 26, counts[26]),
        ("selanyltellanyl".to_string(), 27, counts[27]),
        ("tellanylselanyl".to_string(), 28, counts[28]),
    ];
    units.extend(
        alkoxy_units
            .into_iter()
            .map(|(unit, count)| (unit, 6, count)),
    );
    units.extend(
        alkyl_units
            .into_iter()
            .map(|(unit, count)| (unit, 11, count)),
    );
    units.extend(
        alkylperoxy_units
            .into_iter()
            .map(|(unit, count)| (unit, 13, count)),
    );
    units.sort_by(|left, right| left.0.cmp(&right.0));
    for (unit, index, count) in units {
        if count == 0 {
            continue;
        }
        if matches!(index, 12 | 13 | 15..=24 | 27 | 28) {
            // P-63.3.1/P-63.4.1 form alkylperoxy/hydroperoxy by
            // concatenation, while P-63.4.2.2/P-35.3.1 form sulfanyloxy and
            // hydroxyselanyl, selanylsulfanyl, sulfanylselanyl, and
            // selanyloxy, tellanyloxy, hydroxytellanyl, sulfanyltellanyl, and
            // tellanylsulfanyl, hydroxysulfanyl, selanyltellanyl, and
            // tellanylselanyl by
            // substitution into a simple prefix. They are
            // compound prefixes and P-16.5.1.1 requires enclosing marks in
            // PINs; repeats therefore use derived multipliers.
            if count == 1 {
                name.push('(');
                name.push_str(&unit);
                name.push(')');
            } else {
                name.push_str(match count {
                    2 => "bis",
                    3 => "tris",
                    4 => "tetrakis",
                    _ => unreachable!(),
                });
                name.push('(');
                name.push_str(&unit);
                name.push(')');
            }
        } else if index == 7 && bonding_number == 5 && distinct > 1 {
            name.push('(');
            name.push_str(p67_simple_multiplier(count));
            name.push_str(&unit);
            name.push(')');
        } else if matches!(index, 8..=10 | 14 | 25 | 26) && (distinct > 1 || count > 1) {
            if count == 1 {
                name.push('(');
                name.push_str(&unit);
                name.push(')');
            } else {
                name.push_str(match count {
                    2 => "bis",
                    3 => "tris",
                    4 => "tetrakis",
                    _ => unreachable!(),
                });
                name.push('(');
                name.push_str(&unit);
                name.push(')');
            }
        } else {
            name.push_str(p67_simple_multiplier(count));
            name.push_str(&unit);
        }
    }
    if bonding_number == 5 && matches!(center.atomic_number, 7 | 15 | 33 | 51) {
        name.push_str("-λ5-");
    }
    name.push_str(suffix);
    Ok(name)
}

fn p67_parent_hydride_graph_from_composition(
    center: u8,
    center_hydrogens: u8,
    counts: [usize; 29],
    free_orders: &[FreeValenceOrderV1],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let center_id = "p67_parent_hydride_center".to_string();
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "prefix".into(),
            atoms: vec![center_id.clone()],
            count: 1,
        }],
        atoms: vec![AtomV1 {
            id: center_id.clone(),
            atomic_number: center,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: center_hydrogens,
        }],
        bonds: Vec::new(),
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    for _ in 0..counts[0] {
        append_ligand_atom(&mut graph, &center_id, 7, 2, BondKind::Single, "amino");
    }
    for _ in 0..counts[1] {
        append_ligand_atom(&mut graph, &center_id, 35, 0, BondKind::Single, "bromo");
    }
    for _ in 0..counts[2] {
        append_ligand_atom(&mut graph, &center_id, 17, 0, BondKind::Single, "chloro");
    }
    for _ in 0..counts[3] {
        append_ligand_atom(&mut graph, &center_id, 9, 0, BondKind::Single, "fluoro");
    }
    for _ in 0..counts[4] {
        append_ligand_atom(&mut graph, &center_id, 8, 1, BondKind::Single, "hydroxy");
    }
    for _ in 0..counts[5] {
        append_ligand_atom(&mut graph, &center_id, 53, 0, BondKind::Single, "iodo");
    }
    for _ in 0..counts[6] {
        let oxygen =
            append_ligand_atom(&mut graph, &center_id, 8, 0, BondKind::Single, "methoxy_o");
        append_ligand_atom(&mut graph, &oxygen, 6, 3, BondKind::Single, "methoxy_c");
    }
    for _ in 0..counts[7] {
        append_ligand_atom(&mut graph, &center_id, 8, 0, BondKind::Double, "oxo");
    }
    for _ in 0..counts[8] {
        append_ligand_atom(&mut graph, &center_id, 34, 1, BondKind::Single, "selanyl");
    }
    for _ in 0..counts[9] {
        append_ligand_atom(&mut graph, &center_id, 16, 1, BondKind::Single, "sulfanyl");
    }
    for _ in 0..counts[10] {
        append_ligand_atom(&mut graph, &center_id, 52, 1, BondKind::Single, "tellanyl");
    }
    for _ in 0..counts[11] {
        append_ligand_atom(&mut graph, &center_id, 6, 3, BondKind::Single, "methyl");
    }
    for _ in 0..counts[12] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            8,
            0,
            BondKind::Single,
            "hydroperoxy_o",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            8,
            1,
            BondKind::Single,
            "hydroperoxy_oh",
        );
    }
    for _ in 0..counts[13] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            8,
            0,
            BondKind::Single,
            "methylperoxy_proximal_o",
        );
        let distal = append_ligand_atom(
            &mut graph,
            &proximal,
            8,
            0,
            BondKind::Single,
            "methylperoxy_distal_o",
        );
        append_ligand_atom(
            &mut graph,
            &distal,
            6,
            3,
            BondKind::Single,
            "methylperoxy_c",
        );
    }
    for _ in 0..counts[14] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            16,
            0,
            BondKind::Single,
            "disulfanyl_s",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            16,
            1,
            BondKind::Single,
            "disulfanyl_sh",
        );
    }
    for _ in 0..counts[15] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            8,
            0,
            BondKind::Single,
            "sulfanyloxy_o",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            16,
            1,
            BondKind::Single,
            "sulfanyloxy_sh",
        );
    }
    for _ in 0..counts[16] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            34,
            0,
            BondKind::Single,
            "hydroxyselanyl_se",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            8,
            1,
            BondKind::Single,
            "hydroxyselanyl_oh",
        );
    }
    for _ in 0..counts[17] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            16,
            0,
            BondKind::Single,
            "selanylsulfanyl_s",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            34,
            1,
            BondKind::Single,
            "selanylsulfanyl_seh",
        );
    }
    for _ in 0..counts[18] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            34,
            0,
            BondKind::Single,
            "sulfanylselanyl_se",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            16,
            1,
            BondKind::Single,
            "sulfanylselanyl_sh",
        );
    }
    for _ in 0..counts[19] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            8,
            0,
            BondKind::Single,
            "selanyloxy_o",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            34,
            1,
            BondKind::Single,
            "selanyloxy_seh",
        );
    }
    for _ in 0..counts[20] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            8,
            0,
            BondKind::Single,
            "tellanyloxy_o",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            52,
            1,
            BondKind::Single,
            "tellanyloxy_teh",
        );
    }
    for _ in 0..counts[21] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            52,
            0,
            BondKind::Single,
            "hydroxytellanyl_te",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            8,
            1,
            BondKind::Single,
            "hydroxytellanyl_oh",
        );
    }
    for _ in 0..counts[22] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            52,
            0,
            BondKind::Single,
            "sulfanyltellanyl_te",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            16,
            1,
            BondKind::Single,
            "sulfanyltellanyl_sh",
        );
    }
    for _ in 0..counts[23] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            16,
            0,
            BondKind::Single,
            "tellanylsulfanyl_s",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            52,
            1,
            BondKind::Single,
            "tellanylsulfanyl_teh",
        );
    }
    for _ in 0..counts[24] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            16,
            0,
            BondKind::Single,
            "hydroxysulfanyl_s",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            8,
            1,
            BondKind::Single,
            "hydroxysulfanyl_oh",
        );
    }
    for _ in 0..counts[25] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            34,
            0,
            BondKind::Single,
            "diselanyl_se",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            34,
            1,
            BondKind::Single,
            "diselanyl_seh",
        );
    }
    for _ in 0..counts[26] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            52,
            0,
            BondKind::Single,
            "ditellanyl_te",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            52,
            1,
            BondKind::Single,
            "ditellanyl_teh",
        );
    }
    for _ in 0..counts[27] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            52,
            0,
            BondKind::Single,
            "selanyltellanyl_te",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            34,
            1,
            BondKind::Single,
            "selanyltellanyl_seh",
        );
    }
    for _ in 0..counts[28] {
        let proximal = append_ligand_atom(
            &mut graph,
            &center_id,
            34,
            0,
            BondKind::Single,
            "tellanylselanyl_se",
        );
        append_ligand_atom(
            &mut graph,
            &proximal,
            52,
            1,
            BondKind::Single,
            "tellanylselanyl_teh",
        );
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: free_orders
                .iter()
                .map(|order| FreeValenceSiteV1 {
                    atom: center_id.clone(),
                    order: *order,
                })
                .collect(),
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn p67_parent_hydride_ligand_compositions(
    index: usize,
    remaining_weight: usize,
    allowed: &[bool; 29],
    current: &mut [usize; 29],
    output: &mut Vec<[usize; 29]>,
) {
    if index == current.len() {
        output.push(*current);
        return;
    }
    let weight = if index == 7 { 2 } else { 1 };
    let maximum = if allowed[index] {
        remaining_weight / weight
    } else {
        0
    };
    for count in 0..=maximum {
        current[index] = count;
        p67_parent_hydride_ligand_compositions(
            index + 1,
            remaining_weight - count * weight,
            allowed,
            current,
            output,
        );
    }
    current[index] = 0;
}

fn p67_expand_parent_hydride_methoxy_profile(
    graph: &mut ChemicalGraphV1,
    carbons: &[usize],
) -> Result<(), NamingFailure> {
    if carbons
        .iter()
        .any(|carbons| !(1..=ALKANE_STEM_LIMIT).contains(carbons))
    {
        return Err(NamingFailure::Unsupported {
            feature: format!("normal alkoxy chain-length profile {carbons:?}"),
            rule_area: "P-67.1.4.2 mixed normal alkoxy inverse".into(),
        });
    }
    let center_id = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?
        .sites
        .first()
        .expect("parent-hydride prefix free valence")
        .atom
        .clone();
    let mut oxygen_ids = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
        .filter_map(|bond| {
            let id = bond.atoms.iter().find(|id| **id != center_id)?;
            let is_neutral_oxygen = graph.atoms.iter().any(|atom| {
                atom.id == *id && atom.atomic_number == 8 && atom.implicit_hydrogens == 0
            });
            let has_placeholder_methyl = graph.bonds.iter().any(|candidate| {
                candidate.kind == BondKind::Single
                    && candidate.atoms.iter().any(|atom_id| atom_id == id)
                    && candidate.atoms.iter().any(|atom_id| {
                        atom_id != id
                            && atom_id != &center_id
                            && graph.atoms.iter().any(|atom| {
                                atom.id == *atom_id
                                    && atom.atomic_number == 6
                                    && atom.implicit_hydrogens == 3
                            })
                    })
            });
            (is_neutral_oxygen && has_placeholder_methyl).then_some(id.clone())
        })
        .collect::<Vec<_>>();
    oxygen_ids.sort();
    if oxygen_ids.len() != carbons.len() {
        return Err(NamingFailure::InvalidInput {
            message: "placeholder methoxy count does not match alkoxy profile".into(),
        });
    }
    let mut carbons = carbons.to_vec();
    carbons.sort_unstable();
    for (oxygen_id, carbons) in oxygen_ids.into_iter().zip(carbons) {
        let carbon_id = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&oxygen_id))
            .find_map(|bond| {
                let id = bond
                    .atoms
                    .iter()
                    .find(|id| **id != oxygen_id && **id != center_id)?;
                graph
                    .atoms
                    .iter()
                    .any(|atom| {
                        atom.id == *id && atom.atomic_number == 6 && atom.implicit_hydrogens == 3
                    })
                    .then_some(id.clone())
            })
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: "placeholder methoxy ligand lacks O-CH3".into(),
            })?;
        if carbons == 1 {
            continue;
        }
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == carbon_id)
            .expect("placeholder methyl carbon")
            .implicit_hydrogens = 2;
        append_normal_alkyl_chain(graph, &carbon_id, carbons - 1)?;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

fn p67_expand_parent_hydride_methyl_profile(
    graph: &mut ChemicalGraphV1,
    carbons: &[usize],
) -> Result<(), NamingFailure> {
    if carbons.iter().any(|carbons| {
        !matches!(
            *carbons,
            P67_PROPAN_2_YL_PROFILE
                | P67_CYCLOHEXYL_PROFILE
                | P67_PYRIDIN_2_YL_PROFILE
                | P67_NAPHTHALEN_2_YL_PROFILE
                | P67_PYRIDIN_1_4H_YL_PROFILE
        ) && !(1..=ALKANE_STEM_LIMIT).contains(carbons)
    }) {
        return Err(NamingFailure::Unsupported {
            feature: format!("normal alkyl chain-length profile {carbons:?}"),
            rule_area: "P-67.1.4.2 mixed normal alkyl inverse".into(),
        });
    }
    let center_id = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?
        .sites
        .first()
        .expect("parent-hydride prefix free valence")
        .atom
        .clone();
    let mut carbon_ids = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
        .filter_map(|bond| {
            let id = bond.atoms.iter().find(|id| **id != center_id)?;
            graph
                .atoms
                .iter()
                .any(|atom| {
                    atom.id == *id && atom.atomic_number == 6 && atom.implicit_hydrogens == 3
                })
                .then_some(id.clone())
        })
        .collect::<Vec<_>>();
    carbon_ids.sort();
    if carbon_ids.len() != carbons.len() {
        return Err(NamingFailure::InvalidInput {
            message: "placeholder methyl count does not match alkyl profile".into(),
        });
    }
    let mut carbons = carbons.to_vec();
    carbons.sort_unstable();
    for (carbon_id, carbons) in carbon_ids.into_iter().zip(carbons) {
        if carbons == P67_PROPAN_2_YL_PROFILE {
            graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == carbon_id)
                .expect("placeholder propan-2-yl carbon")
                .implicit_hydrogens = 1;
            append_ligand_atom(
                graph,
                &carbon_id,
                6,
                3,
                BondKind::Single,
                "propan_2_yl_methyl",
            );
            append_ligand_atom(
                graph,
                &carbon_id,
                6,
                3,
                BondKind::Single,
                "propan_2_yl_methyl",
            );
            continue;
        }
        if carbons == P67_CYCLOHEXYL_PROFILE {
            graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == carbon_id)
                .expect("placeholder cyclohexyl attachment carbon")
                .implicit_hydrogens = 1;
            let first =
                append_ligand_atom(graph, &carbon_id, 6, 2, BondKind::Single, "cyclohexyl_c");
            let mut previous = first;
            for _ in 0..4 {
                previous =
                    append_ligand_atom(graph, &previous, 6, 2, BondKind::Single, "cyclohexyl_c");
            }
            let mut serial = 1usize;
            let bond_id = loop {
                let candidate = format!("p67_cyclohexyl_ring_bond_{serial}");
                if graph.bonds.iter().all(|bond| bond.id != candidate) {
                    break candidate;
                }
                serial += 1;
            };
            graph.bonds.push(BondV1 {
                id: bond_id,
                atoms: [previous, carbon_id],
                kind: BondKind::Single,
                dative_direction: None,
            });
            continue;
        }
        if carbons == P67_PYRIDIN_2_YL_PROFILE {
            graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == carbon_id)
                .expect("placeholder pyridin-2-yl attachment carbon")
                .implicit_hydrogens = 0;
            let c3 =
                append_ligand_atom(graph, &carbon_id, 6, 1, BondKind::Single, "pyridin_2_yl_c");
            let c4 = append_ligand_atom(graph, &c3, 6, 1, BondKind::Double, "pyridin_2_yl_c");
            let c5 = append_ligand_atom(graph, &c4, 6, 1, BondKind::Single, "pyridin_2_yl_c");
            let c6 = append_ligand_atom(graph, &c5, 6, 1, BondKind::Double, "pyridin_2_yl_c");
            let nitrogen = append_ligand_atom(graph, &c6, 7, 0, BondKind::Single, "pyridin_2_yl_n");
            let mut serial = 1usize;
            let bond_id = loop {
                let candidate = format!("p67_pyridin_2_yl_ring_bond_{serial}");
                if graph.bonds.iter().all(|bond| bond.id != candidate) {
                    break candidate;
                }
                serial += 1;
            };
            graph.bonds.push(BondV1 {
                id: bond_id,
                atoms: [nitrogen, carbon_id],
                kind: BondKind::Double,
                dative_direction: None,
            });
            continue;
        }
        if carbons == P67_NAPHTHALEN_2_YL_PROFILE {
            graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == carbon_id)
                .expect("placeholder naphthalen-2-yl attachment carbon")
                .implicit_hydrogens = 0;
            let c1 = append_ligand_atom(
                graph,
                &carbon_id,
                6,
                1,
                BondKind::Double,
                "naphthalen_2_yl_c",
            );
            let c3 = append_ligand_atom(
                graph,
                &carbon_id,
                6,
                1,
                BondKind::Single,
                "naphthalen_2_yl_c",
            );
            let c4 = append_ligand_atom(graph, &c3, 6, 1, BondKind::Double, "naphthalen_2_yl_c");
            let fusion_4a = append_ligand_atom(
                graph,
                &c4,
                6,
                0,
                BondKind::Single,
                "naphthalen_2_yl_fusion_c",
            );
            let fusion_8a = append_ligand_atom(
                graph,
                &fusion_4a,
                6,
                0,
                BondKind::Double,
                "naphthalen_2_yl_fusion_c",
            );
            let c8 = append_ligand_atom(
                graph,
                &fusion_8a,
                6,
                1,
                BondKind::Single,
                "naphthalen_2_yl_c",
            );
            let c7 = append_ligand_atom(graph, &c8, 6, 1, BondKind::Double, "naphthalen_2_yl_c");
            let c6 = append_ligand_atom(graph, &c7, 6, 1, BondKind::Single, "naphthalen_2_yl_c");
            let c5 = append_ligand_atom(graph, &c6, 6, 1, BondKind::Double, "naphthalen_2_yl_c");
            for (left, right, kind) in [
                (&fusion_8a, &c1, BondKind::Single),
                (&c5, &fusion_4a, BondKind::Single),
            ] {
                let mut serial = 1usize;
                let bond_id = loop {
                    let candidate = format!("p67_naphthalen_2_yl_ring_bond_{serial}");
                    if graph.bonds.iter().all(|bond| bond.id != candidate) {
                        break candidate;
                    }
                    serial += 1;
                };
                graph.bonds.push(BondV1 {
                    id: bond_id,
                    atoms: [left.clone(), right.clone()],
                    kind,
                    dative_direction: None,
                });
            }
            continue;
        }
        if carbons == P67_PYRIDIN_1_4H_YL_PROFILE {
            let nitrogen = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == carbon_id)
                .expect("placeholder pyridin-1(4H)-yl attachment atom");
            nitrogen.atomic_number = 7;
            nitrogen.implicit_hydrogens = 0;
            let c2 = append_ligand_atom(
                graph,
                &carbon_id,
                6,
                1,
                BondKind::Single,
                "pyridin_1_4h_yl_c",
            );
            let c3 = append_ligand_atom(graph, &c2, 6, 1, BondKind::Double, "pyridin_1_4h_yl_c");
            let c4 = append_ligand_atom(
                graph,
                &c3,
                6,
                2,
                BondKind::Single,
                "pyridin_1_4h_yl_added_h_c",
            );
            let c5 = append_ligand_atom(graph, &c4, 6, 1, BondKind::Single, "pyridin_1_4h_yl_c");
            let c6 = append_ligand_atom(graph, &c5, 6, 1, BondKind::Double, "pyridin_1_4h_yl_c");
            let mut serial = 1usize;
            let bond_id = loop {
                let candidate = format!("p67_pyridin_1_4h_yl_ring_bond_{serial}");
                if graph.bonds.iter().all(|bond| bond.id != candidate) {
                    break candidate;
                }
                serial += 1;
            };
            graph.bonds.push(BondV1 {
                id: bond_id,
                atoms: [c6, carbon_id],
                kind: BondKind::Single,
                dative_direction: None,
            });
            continue;
        }
        if carbons == 1 {
            continue;
        }
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == carbon_id)
            .expect("placeholder methyl carbon")
            .implicit_hydrogens = 2;
        append_normal_alkyl_chain(graph, &carbon_id, carbons - 1)?;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

fn p67_expand_parent_hydride_methylperoxy_profile(
    graph: &mut ChemicalGraphV1,
    carbons: &[usize],
) -> Result<(), NamingFailure> {
    if carbons.iter().any(|carbons| {
        *carbons != P67_PROPAN_2_YL_PROFILE && !(1..=ALKANE_STEM_LIMIT).contains(carbons)
    }) {
        return Err(NamingFailure::Unsupported {
            feature: format!("normal alkylperoxy chain-length profile {carbons:?}"),
            rule_area: "P-67.1.4.2/P-63.3.1 normal alkylperoxy inverse".into(),
        });
    }
    let center_id = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?
        .sites
        .first()
        .expect("parent-hydride prefix free valence")
        .atom
        .clone();
    let mut carbon_ids = Vec::new();
    for proximal_bond in graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&center_id))
    {
        let proximal_id = proximal_bond
            .atoms
            .iter()
            .find(|id| **id != center_id)
            .expect("center bond has ligand");
        let Some(proximal) = graph.atoms.iter().find(|atom| atom.id == *proximal_id) else {
            continue;
        };
        if proximal.atomic_number != 8 || proximal.implicit_hydrogens != 0 {
            continue;
        }
        let Some(distal_id) = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == proximal_id)
            })
            .flat_map(|bond| bond.atoms.iter())
            .find(|id| **id != *proximal_id && **id != center_id)
        else {
            continue;
        };
        let Some(distal) = graph.atoms.iter().find(|atom| atom.id == *distal_id) else {
            continue;
        };
        if distal.atomic_number != 8 || distal.implicit_hydrogens != 0 {
            continue;
        }
        let Some(carbon_id) = graph
            .bonds
            .iter()
            .filter(|bond| {
                bond.kind == BondKind::Single && bond.atoms.iter().any(|id| id == distal_id)
            })
            .flat_map(|bond| bond.atoms.iter())
            .find(|id| **id != *distal_id && **id != *proximal_id)
        else {
            continue;
        };
        if graph.atoms.iter().any(|atom| {
            atom.id == *carbon_id && atom.atomic_number == 6 && atom.implicit_hydrogens == 3
        }) {
            carbon_ids.push(carbon_id.clone());
        }
    }
    carbon_ids.sort();
    carbon_ids.dedup();
    if carbon_ids.len() != carbons.len() {
        return Err(NamingFailure::InvalidInput {
            message: "placeholder methylperoxy count does not match alkylperoxy profile".into(),
        });
    }
    let mut carbons = carbons.to_vec();
    carbons.sort_unstable();
    for (carbon_id, carbons) in carbon_ids.into_iter().zip(carbons) {
        if carbons == P67_PROPAN_2_YL_PROFILE {
            graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == carbon_id)
                .expect("placeholder propan-2-ylperoxy carbon")
                .implicit_hydrogens = 1;
            append_ligand_atom(
                graph,
                &carbon_id,
                6,
                3,
                BondKind::Single,
                "propan_2_ylperoxy_methyl",
            );
            append_ligand_atom(
                graph,
                &carbon_id,
                6,
                3,
                BondKind::Single,
                "propan_2_ylperoxy_methyl",
            );
            continue;
        }
        if carbons == 1 {
            continue;
        }
        graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == carbon_id)
            .expect("placeholder methylperoxy carbon")
            .implicit_hydrogens = 2;
        append_normal_alkyl_chain(graph, &carbon_id, carbons - 1)?;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum P67ParentHydrideOrganylKind {
    Alkyl,
    Alkoxy,
    Alkylperoxy,
}

fn p67_parent_hydride_normal_organyls_in_name(
    name: &str,
) -> Vec<(P67ParentHydrideOrganylKind, usize, &str)> {
    // Recover only maximal normal-alkyl/alkoxy words actually present in the
    // input. `henicosyloxy` contains `henicosyl`, so containment must be
    // resolved across both attachment classes before profiles are inferred.
    let mut candidates = [
        (
            "propan-2-ylperoxy",
            P67ParentHydrideOrganylKind::Alkylperoxy,
            P67_PROPAN_2_YL_PROFILE,
        ),
        (
            "propan-2-yl",
            P67ParentHydrideOrganylKind::Alkyl,
            P67_PROPAN_2_YL_PROFILE,
        ),
        (
            "cyclohexyl",
            P67ParentHydrideOrganylKind::Alkyl,
            P67_CYCLOHEXYL_PROFILE,
        ),
        (
            "pyridin-2-yl",
            P67ParentHydrideOrganylKind::Alkyl,
            P67_PYRIDIN_2_YL_PROFILE,
        ),
        (
            "naphthalen-2-yl",
            P67ParentHydrideOrganylKind::Alkyl,
            P67_NAPHTHALEN_2_YL_PROFILE,
        ),
        (
            "pyridin-1(4H)-yl",
            P67ParentHydrideOrganylKind::Alkyl,
            P67_PYRIDIN_1_4H_YL_PROFILE,
        ),
    ]
    .into_iter()
    .flat_map(|(word, kind, profile)| {
        name.match_indices(word)
            .map(move |(start, matched)| (start, start + matched.len(), kind, profile, matched))
    })
    .collect::<Vec<_>>();
    let boundaries = name
        .char_indices()
        .map(|(index, _)| index)
        .chain(std::iter::once(name.len()))
        .collect::<Vec<_>>();
    for (start_position, start) in boundaries.iter().enumerate() {
        for end in boundaries.iter().skip(start_position + 1) {
            let candidate = &name[*start..*end];
            // Reviewed non-normal profiles are recovered by exact whole-word
            // matches above. Supported normal alkyl, alkoxy, and alkylperoxy
            // words contain no locant hyphens, so do not repeatedly send a
            // special word's many partial spans through the numerical parser.
            if candidate.contains('-') {
                continue;
            }
            for kind in [
                P67ParentHydrideOrganylKind::Alkyl,
                P67ParentHydrideOrganylKind::Alkoxy,
                P67ParentHydrideOrganylKind::Alkylperoxy,
            ] {
                let carbons = match kind {
                    P67ParentHydrideOrganylKind::Alkyl => {
                        parse_p67_1_4_1_1_5_normal_organyl_ligand_name(candidate, 6)
                    }
                    P67ParentHydrideOrganylKind::Alkoxy => {
                        parse_p67_1_4_1_1_5_normal_organyl_ligand_name(candidate, 8)
                    }
                    P67ParentHydrideOrganylKind::Alkylperoxy => candidate
                        .strip_suffix("peroxy")
                        .and_then(|alkyl| parse_p67_1_4_1_1_5_normal_organyl_ligand_name(alkyl, 6)),
                };
                if let Some(carbons) = carbons {
                    candidates.push((*start, *end, kind, carbons, candidate));
                }
            }
        }
    }
    candidates
        .iter()
        .filter(|(start, end, _, _, _)| {
            !candidates.iter().any(|(other_start, other_end, _, _, _)| {
                other_start <= start && end <= other_end && (other_start < start || end < other_end)
            })
        })
        .map(|(_, _, kind, carbons, word)| (*kind, *carbons, *word))
        .fold(Vec::new(), |mut unique, candidate| {
            if !unique.contains(&candidate) {
                unique.push(candidate);
            }
            unique
        })
}

fn p67_parent_hydride_organyl_profiles(
    organyls: &[(usize, &str)],
    total: usize,
) -> Vec<Vec<usize>> {
    fn visit(
        organyls: &[(usize, &str)],
        index: usize,
        remaining: usize,
        current: &mut Vec<usize>,
        output: &mut Vec<Vec<usize>>,
    ) {
        if index == organyls.len() {
            if remaining == 0 {
                output.push(current.clone());
            }
            return;
        }
        let types_left = organyls.len() - index - 1;
        for count in 1..=remaining.saturating_sub(types_left) {
            current.extend(std::iter::repeat_n(organyls[index].0, count));
            visit(organyls, index + 1, remaining - count, current, output);
            current.truncate(current.len() - count);
        }
    }

    if organyls.is_empty() {
        return (total == 0).then_some(Vec::new()).into_iter().collect();
    }
    if organyls.len() > total {
        return Vec::new();
    }
    let mut output = Vec::new();
    visit(organyls, 0, total, &mut Vec::new(), &mut output);
    output
}

fn parse_p67_parent_hydride_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let organyls = p67_parent_hydride_normal_organyls_in_name(name);
    let alkoxys = organyls
        .iter()
        .filter(|(kind, _, _)| *kind == P67ParentHydrideOrganylKind::Alkoxy)
        .map(|(_, carbons, word)| (*carbons, *word))
        .collect::<Vec<_>>();
    let alkyls = organyls
        .iter()
        .filter(|(kind, _, _)| *kind == P67ParentHydrideOrganylKind::Alkyl)
        .map(|(_, carbons, word)| (*carbons, *word))
        .collect::<Vec<_>>();
    let alkylperoxys = organyls
        .iter()
        .filter(|(kind, _, _)| *kind == P67ParentHydrideOrganylKind::Alkylperoxy)
        .map(|(_, carbons, word)| (*carbons, *word))
        .collect::<Vec<_>>();
    // Compound chalcogen-prefix words contain simple-prefix spellings that
    // are structural components, not additional ligands. Remove the complete
    // reviewed words before deciding whether an independently cited hydroxy,
    // sulfanyl, or selanyl ligand is available to the bounded composition
    // search. Forward canonicalization remains the final acceptance gate.
    let simple_ligand_text = [
        "disulfanyl",
        "sulfanyloxy",
        "hydroxyselanyl",
        "selanylsulfanyl",
        "sulfanylselanyl",
        "selanyloxy",
        "tellanyloxy",
        "hydroxytellanyl",
        "sulfanyltellanyl",
        "tellanylsulfanyl",
        "hydroxysulfanyl",
        "diselanyl",
        "ditellanyl",
        "selanyltellanyl",
        "tellanylselanyl",
    ]
    .into_iter()
    .fold(name.to_string(), |text, compound| {
        text.replace(compound, "")
    });
    let mut allowed_ligands = [
        name.contains("amino"),
        name.contains("bromo"),
        name.contains("chloro"),
        name.contains("fluoro"),
        simple_ligand_text.contains("hydroxy"),
        name.contains("iodo"),
        !alkoxys.is_empty(),
        name.contains("oxo"),
        simple_ligand_text.contains("selanyl"),
        simple_ligand_text.contains("sulfanyl"),
        name.contains("tellanyl"),
        !alkyls.is_empty(),
        name.contains("hydroperoxy"),
        !alkylperoxys.is_empty(),
        name.contains("disulfanyl"),
        name.contains("sulfanyloxy"),
        name.contains("hydroxyselanyl"),
        name.contains("selanylsulfanyl"),
        name.contains("sulfanylselanyl"),
        name.contains("selanyloxy"),
        name.contains("tellanyloxy"),
        name.contains("hydroxytellanyl"),
        name.contains("sulfanyltellanyl"),
        name.contains("tellanylsulfanyl"),
        name.contains("hydroxysulfanyl"),
        name.contains("diselanyl"),
        name.contains("ditellanyl"),
        name.contains("selanyltellanyl"),
        name.contains("tellanylselanyl"),
    ];
    if name == "borono" {
        // The retained contraction intentionally contains no `hydroxy` word.
        allowed_ligands[4] = true;
    }
    for (center, allowed_valences) in [
        (5u8, vec![3usize]),
        (14u8, vec![4usize]),
        (7u8, vec![3usize, 5usize]),
        (15u8, vec![3usize, 5usize]),
        (33u8, vec![3usize, 5usize]),
        (51u8, vec![3usize, 5usize]),
    ] {
        if !matches!(center, 5 | 14) {
            allowed_ligands[12] = false;
            allowed_ligands[13] = false;
            allowed_ligands[14] = false;
            allowed_ligands[15] = false;
            allowed_ligands[16] = false;
            allowed_ligands[17] = false;
            allowed_ligands[18] = false;
            allowed_ligands[19] = false;
            allowed_ligands[20] = false;
            allowed_ligands[21] = false;
            allowed_ligands[22] = false;
            allowed_ligands[23] = false;
            allowed_ligands[24] = false;
            allowed_ligands[25] = false;
            allowed_ligands[26] = false;
            allowed_ligands[27] = false;
            allowed_ligands[28] = false;
        } else {
            allowed_ligands[12] = name.contains("hydroperoxy");
            allowed_ligands[13] = !alkylperoxys.is_empty();
            allowed_ligands[14] = name.contains("disulfanyl");
            allowed_ligands[15] = name.contains("sulfanyloxy");
            allowed_ligands[16] = name.contains("hydroxyselanyl");
            allowed_ligands[17] = name.contains("selanylsulfanyl");
            allowed_ligands[18] = name.contains("sulfanylselanyl");
            allowed_ligands[19] = name.contains("selanyloxy");
            allowed_ligands[20] = name.contains("tellanyloxy");
            allowed_ligands[21] = name.contains("hydroxytellanyl");
            allowed_ligands[22] = name.contains("sulfanyltellanyl");
            allowed_ligands[23] = name.contains("tellanylsulfanyl");
            allowed_ligands[24] = name.contains("hydroxysulfanyl");
            allowed_ligands[25] = name.contains("diselanyl");
            allowed_ligands[26] = name.contains("ditellanyl");
            allowed_ligands[27] = name.contains("selanyltellanyl");
            allowed_ligands[28] = name.contains("tellanylselanyl");
        }
        let free_patterns = [
            vec![FreeValenceOrderV1::Single],
            vec![FreeValenceOrderV1::Single, FreeValenceOrderV1::Single],
            vec![
                FreeValenceOrderV1::Single,
                FreeValenceOrderV1::Single,
                FreeValenceOrderV1::Single,
            ],
            vec![
                FreeValenceOrderV1::Single,
                FreeValenceOrderV1::Single,
                FreeValenceOrderV1::Single,
                FreeValenceOrderV1::Single,
            ],
            vec![FreeValenceOrderV1::Double],
            vec![FreeValenceOrderV1::Triple],
        ];
        for free_orders in free_patterns {
            if p67_parent_hydride_suffix(center, &free_orders).is_none() {
                continue;
            }
            let free_weight: usize = free_orders
                .iter()
                .map(|order| usize::from(order.bond_order()))
                .sum();
            for standard_valence in allowed_valences.iter().copied() {
                if free_weight > standard_valence {
                    continue;
                }
                let capacity = standard_valence - free_weight;
                let mut compositions = Vec::new();
                p67_parent_hydride_ligand_compositions(
                    0,
                    capacity,
                    &allowed_ligands,
                    &mut [0usize; 29],
                    &mut compositions,
                );
                for counts in compositions {
                    let ligand_weight = counts[..7].iter().sum::<usize>()
                        + 2 * counts[7]
                        + counts[8..].iter().sum::<usize>();
                    let graph = p67_parent_hydride_graph_from_composition(
                        center,
                        (capacity - ligand_weight) as u8,
                        counts,
                        &free_orders,
                    )?;
                    if !organyls.is_empty() {
                        let alkoxy_profiles =
                            p67_parent_hydride_organyl_profiles(&alkoxys, counts[6]);
                        let alkyl_profiles =
                            p67_parent_hydride_organyl_profiles(&alkyls, counts[11]);
                        let alkylperoxy_profiles =
                            p67_parent_hydride_organyl_profiles(&alkylperoxys, counts[13]);
                        for alkoxy_profile in &alkoxy_profiles {
                            for alkyl_profile in &alkyl_profiles {
                                for alkylperoxy_profile in &alkylperoxy_profiles {
                                    let mut expanded = graph.clone();
                                    p67_expand_parent_hydride_methoxy_profile(
                                        &mut expanded,
                                        alkoxy_profile,
                                    )?;
                                    p67_expand_parent_hydride_methyl_profile(
                                        &mut expanded,
                                        alkyl_profile,
                                    )?;
                                    p67_expand_parent_hydride_methylperoxy_profile(
                                        &mut expanded,
                                        alkylperoxy_profile,
                                    )?;
                                    if name_p67_parent_hydride_prefix(&expanded)
                                        .is_ok_and(|candidate| candidate == name)
                                    {
                                        return Ok(expanded);
                                    }
                                }
                            }
                        }
                        continue;
                    }
                    if matches!(
                        name_p67_parent_hydride_prefix(&graph),
                        Ok(candidate) if candidate == name
                    ) {
                        return Ok(graph);
                    }
                }
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.4.1.1.6/P-67.1.4.2 parent-hydride prefix inverse".into(),
    })
}

fn p67_1_4_explicit_graph(spec: &P6714ExplicitPrefix) -> Result<ChemicalGraphV1, NamingFailure> {
    let atoms = spec
        .atoms
        .iter()
        .enumerate()
        .map(|(index, (atomic_number, hydrogens))| AtomV1 {
            id: format!("p67_explicit_{}", index + 1),
            atomic_number: *atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: *hydrogens,
        })
        .collect::<Vec<_>>();
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "prefix".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: spec
            .bonds
            .iter()
            .enumerate()
            .map(|(index, (left, right, kind))| BondV1 {
                id: format!("p67_explicit_bond_{}", index + 1),
                atoms: [
                    format!("p67_explicit_{}", left + 1),
                    format!("p67_explicit_{}", right + 1),
                ],
                kind: *kind,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: spec
                .free_sites
                .iter()
                .map(|(atom, order)| FreeValenceSiteV1 {
                    atom: format!("p67_explicit_{}", atom + 1),
                    order: *order,
                })
                .collect(),
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn p67_1_4_3_1_carrier_name(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        8 => Some("oxy"),
        16 => Some("sulfanyl"),
        34 => Some("selanyl"),
        52 => Some("tellanyl"),
        _ => None,
    }
}

// P-67.1.4.3.1, PDF p. 709: `nitro` or `nitroso` is concatenated with
// `oxy`, or substituted into sulfanyl/selanyl/tellanyl. This is the complete
// 2 x 4 carrier operation, even though only four combinations are printed.
fn name_p67_1_4_3_1_ester_prefix(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    let topology = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(NamingFailure::Unsupported {
            feature: "nitric/nitrous ester prefix requires one single free valence".into(),
            rule_area: "P-67.1.4.3.1".into(),
        });
    }
    let carrier = graph
        .atoms
        .iter()
        .find(|atom| atom.id == topology.sites[0].atom)
        .expect("validated topology");
    let carrier_name = p67_1_4_3_1_carrier_name(carrier.atomic_number).ok_or_else(|| {
        NamingFailure::Unsupported {
            feature: "free-valence carrier is not O, S, Se, or Te".into(),
            rule_area: "P-67.1.4.3.1".into(),
        }
    })?;
    let carrier_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &carrier.id))
        .collect::<Vec<_>>();
    if carrier_bonds.len() != 1 || carrier_bonds[0].kind != BondKind::Single {
        return Err(NamingFailure::Unsupported {
            feature: "carrier is not singly bonded to one nitric/nitrous nitrogen".into(),
            rule_area: "P-67.1.4.3.1".into(),
        });
    }
    let nitrogen_id = carrier_bonds[0]
        .atoms
        .iter()
        .find(|id| *id != &carrier.id)
        .unwrap();
    let nitrogen = graph
        .atoms
        .iter()
        .find(|atom| atom.id == *nitrogen_id)
        .unwrap();
    if nitrogen.atomic_number != 7 {
        return Err(NamingFailure::Unsupported {
            feature: "carrier is not bonded to nitrogen".into(),
            rule_area: "P-67.1.4.3.1".into(),
        });
    }
    let oxo_count = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Double && bond.atoms.iter().any(|id| id == nitrogen_id)
        })
        .filter(|bond| {
            bond.atoms
                .iter()
                .find(|id| *id != nitrogen_id)
                .and_then(|id| graph.atoms.iter().find(|atom| atom.id == *id))
                .is_some_and(|atom| atom.atomic_number == 8)
        })
        .count();
    if graph.atoms.len() != oxo_count + 2 || !matches!(oxo_count, 1 | 2) {
        return Err(NamingFailure::Unsupported {
            feature: "nitric/nitrous ester prefix has extra branches or wrong oxo count".into(),
            rule_area: "P-67.1.4.3.1".into(),
        });
    }
    Ok(format!(
        "{}{}",
        if oxo_count == 2 { "nitro" } else { "nitroso" },
        carrier_name
    ))
}

fn p67_1_4_3_1_ester_prefix_graph(
    carrier_atomic_number: u8,
    oxo_count: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let carrier_id = "p67_nitrate_carrier".to_string();
    let nitrogen_id = "p67_nitrate_nitrogen".to_string();
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "prefix".into(),
            atoms: vec![carrier_id.clone(), nitrogen_id.clone()],
            count: 1,
        }],
        atoms: vec![
            AtomV1 {
                id: carrier_id.clone(),
                atomic_number: carrier_atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: nitrogen_id.clone(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
        ],
        bonds: vec![BondV1 {
            id: "p67_nitrate_carrier_bond".into(),
            atoms: [carrier_id.clone(), nitrogen_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    for _ in 0..oxo_count {
        append_ligand_atom(
            &mut graph,
            &nitrogen_id,
            8,
            0,
            BondKind::Double,
            "nitrate_oxo",
        );
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: carrier_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn parse_p67_1_4_3_1_ester_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    for (carrier, carrier_name) in [
        (8, "oxy"),
        (16, "sulfanyl"),
        (34, "selanyl"),
        (52, "tellanyl"),
    ] {
        for (acyl, oxo_count) in [("nitro", 2), ("nitroso", 1)] {
            if name == format!("{acyl}{carrier_name}") {
                return p67_1_4_3_1_ester_prefix_graph(carrier, oxo_count);
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.4.3.1 inverse".into(),
    })
}

#[derive(Clone, Copy)]
enum P671432NitrogenCarrier {
    Amino,
    Azanediyl,
    Imino,
}

fn p67_1_4_3_2_nitrogen_prefix_name(
    oxo_count: usize,
    carrier: P671432NitrogenCarrier,
) -> &'static str {
    match (oxo_count, carrier) {
        // P-67.1.4.3.2 retains the amide-derived contraction for O2N-NH-.
        (2, P671432NitrogenCarrier::Amino) => "nitramido",
        (1, P671432NitrogenCarrier::Amino) => "nitrosoamino",
        (2, P671432NitrogenCarrier::Azanediyl) => "nitroazanediyl",
        (1, P671432NitrogenCarrier::Azanediyl) => "nitrosoazanediyl",
        (2, P671432NitrogenCarrier::Imino) => "nitroimino",
        (1, P671432NitrogenCarrier::Imino) => "nitrosoimino",
        _ => unreachable!("nitric/nitrous nitrogen prefix oxo count"),
    }
}

fn p67_1_4_3_2_nitrogen_prefix_graph(
    oxo_count: usize,
    carrier: P671432NitrogenCarrier,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let carrier_id = "p67_nitrogen_carrier".to_string();
    let acyl_id = "p67_nitro_acyl".to_string();
    let (carrier_hydrogens, free_orders): (u8, &[FreeValenceOrderV1]) = match carrier {
        P671432NitrogenCarrier::Amino => (1, &[FreeValenceOrderV1::Single]),
        P671432NitrogenCarrier::Azanediyl => {
            (0, &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Single])
        }
        P671432NitrogenCarrier::Imino => (0, &[FreeValenceOrderV1::Double]),
    };
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "prefix".into(),
            atoms: vec![carrier_id.clone(), acyl_id.clone()],
            count: 1,
        }],
        atoms: vec![
            AtomV1 {
                id: carrier_id.clone(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: carrier_hydrogens,
            },
            AtomV1 {
                id: acyl_id.clone(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
        ],
        bonds: vec![BondV1 {
            id: "p67_nitrogen_acyl_bond".into(),
            atoms: [carrier_id.clone(), acyl_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    for _ in 0..oxo_count {
        append_ligand_atom(&mut graph, &acyl_id, 8, 0, BondKind::Double, "nitro_oxo");
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: free_orders
                .iter()
                .map(|order| FreeValenceSiteV1 {
                    atom: carrier_id.clone(),
                    order: *order,
                })
                .collect(),
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn name_p67_1_4_3_2_nitrogen_prefix(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    for oxo_count in [2, 1] {
        for carrier in [
            P671432NitrogenCarrier::Amino,
            P671432NitrogenCarrier::Azanediyl,
            P671432NitrogenCarrier::Imino,
        ] {
            let candidate = p67_1_4_3_2_nitrogen_prefix_graph(oxo_count, carrier)?;
            if graph
                .is_isomorphic_to(&candidate)
                .map_err(|message| NamingFailure::InvalidInput { message })?
            {
                return Ok(p67_1_4_3_2_nitrogen_prefix_name(oxo_count, carrier).into());
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not nitro/nitroso substituted amino, azanediyl, or imino".into(),
        rule_area: "P-67.1.4.3.2".into(),
    })
}

fn parse_p67_1_4_3_2_nitrogen_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    for oxo_count in [2, 1] {
        for carrier in [
            P671432NitrogenCarrier::Amino,
            P671432NitrogenCarrier::Azanediyl,
            P671432NitrogenCarrier::Imino,
        ] {
            if name == p67_1_4_3_2_nitrogen_prefix_name(oxo_count, carrier) {
                return p67_1_4_3_2_nitrogen_prefix_graph(oxo_count, carrier);
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.4.3.2 inverse".into(),
    })
}

fn p67_1_4_3_3_hydrazide_prefix_name(
    oxo_count: usize,
    free_order: FreeValenceOrderV1,
    acyl_position: usize,
) -> String {
    let acyl = if oxo_count == 2 { "nitro" } else { "nitroso" };
    match free_order {
        FreeValenceOrderV1::Single => format!("{acyl_position}-{acyl}hydrazin-1-yl"),
        // With the double free valence fixed at N-1, the source omits both
        // locants for the N-2-substituted hydrazinylidene construction.
        FreeValenceOrderV1::Double => format!("{acyl}hydrazinylidene"),
        FreeValenceOrderV1::Triple => unreachable!("hydrazide prefix free valence"),
    }
}

fn p67_1_4_3_3_hydrazide_prefix_graph(
    oxo_count: usize,
    free_order: FreeValenceOrderV1,
    acyl_position: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !matches!(oxo_count, 1 | 2)
        || !matches!(
            free_order,
            FreeValenceOrderV1::Single | FreeValenceOrderV1::Double
        )
        || !matches!(acyl_position, 1 | 2)
        || (free_order == FreeValenceOrderV1::Double && acyl_position != 2)
    {
        return Err(NamingFailure::InvalidInput {
            message:
                "P-67.1.4.3.3 hydrazide prefix has an unsupported position/free-valence combination"
                    .into(),
        });
    }
    let n1_id = "p67_hydrazide_n1".to_string();
    let n2_id = "p67_hydrazide_n2".to_string();
    let acyl_id = "p67_hydrazide_acyl".to_string();
    let n1_hydrogens = match (free_order, acyl_position) {
        (FreeValenceOrderV1::Single, 2) => 1,
        (FreeValenceOrderV1::Single | FreeValenceOrderV1::Double, 1 | 2) => 0,
        _ => unreachable!("validated hydrazide combination"),
    };
    let n2_hydrogens = if acyl_position == 2 { 1 } else { 2 };
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "prefix".into(),
            atoms: vec![n1_id.clone(), n2_id.clone(), acyl_id.clone()],
            count: 1,
        }],
        atoms: vec![
            AtomV1 {
                id: n1_id.clone(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: n1_hydrogens,
            },
            AtomV1 {
                id: n2_id.clone(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: n2_hydrogens,
            },
            AtomV1 {
                id: acyl_id.clone(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "p67_hydrazide_n_bond".into(),
                atoms: [n1_id.clone(), n2_id.clone()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "p67_hydrazide_acyl_bond".into(),
                atoms: [
                    if acyl_position == 1 {
                        n1_id.clone()
                    } else {
                        n2_id.clone()
                    },
                    acyl_id.clone(),
                ],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    for _ in 0..oxo_count {
        append_ligand_atom(
            &mut graph,
            &acyl_id,
            8,
            0,
            BondKind::Double,
            "hydrazide_oxo",
        );
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: n1_id,
                order: free_order,
            }],
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

fn p67_1_4_3_3_hydrazide_combinations() -> impl Iterator<Item = (usize, FreeValenceOrderV1, usize)>
{
    [2, 1].into_iter().flat_map(|oxo_count| {
        [
            (oxo_count, FreeValenceOrderV1::Single, 1),
            (oxo_count, FreeValenceOrderV1::Single, 2),
            (oxo_count, FreeValenceOrderV1::Double, 2),
        ]
    })
}

fn name_p67_1_4_3_3_hydrazide_prefix(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    for (oxo_count, free_order, acyl_position) in p67_1_4_3_3_hydrazide_combinations() {
        let candidate = p67_1_4_3_3_hydrazide_prefix_graph(oxo_count, free_order, acyl_position)?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(p67_1_4_3_3_hydrazide_prefix_name(
                oxo_count,
                free_order,
                acyl_position,
            ));
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a P-67.1.4.3.3 nitro/nitroso hydrazide prefix".into(),
        rule_area: "P-67.1.4.3.3".into(),
    })
}

fn parse_p67_1_4_3_3_hydrazide_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    for (oxo_count, free_order, acyl_position) in p67_1_4_3_3_hydrazide_combinations() {
        if name == p67_1_4_3_3_hydrazide_prefix_name(oxo_count, free_order, acyl_position) {
            return p67_1_4_3_3_hydrazide_prefix_graph(oxo_count, free_order, acyl_position);
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.4.3.3 inverse".into(),
    })
}

fn p67_halogen_stem(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        9 => Some("fluor"),
        17 => Some("chlor"),
        35 => Some("brom"),
        53 => Some("iod"),
        _ => None,
    }
}

fn p67_1_4_5_halogen_prefix_graph(
    atomic_number: u8,
    ligands: &[u8],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let center_id = "p67_halogen_center".to_string();
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "prefix".into(),
            atoms: vec![center_id.clone()],
            count: 1,
        }],
        atoms: vec![AtomV1 {
            id: center_id.clone(),
            atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        }],
        bonds: Vec::new(),
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    for &ligand in ligands {
        append_ligand_atom(
            &mut graph,
            &center_id,
            ligand,
            0,
            // P-67.1.4.5/Table 5.1, P-14.1.2: neutral terminal chalcogen
            // bonding number two. The dash in OX- is the free valence on X,
            // not a prescription for an underbonded neutral oxygen atom.
            BondKind::Double,
            "halogen_oxo",
        );
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: center_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

// P-67.1.4.5 and its explicit Table 5.1 cross-reference (PDF pp. 480 and
// 712): the compulsory halogen-oxoacid prefixes include chalcogen analogues.
// Table 5.1 gives thiochlorosyl, selenochloryl, and dithiochloryl as examples;
// therefore this is a composition rule over O/S/Se/Te ligands, not a closed
// four-name vocabulary.
fn p67_1_4_5_chalcogen_modifier(sulfur: usize, selenium: usize, tellurium: usize) -> String {
    fn append_part(output: &mut String, count: usize, unit: &str) {
        if count == 0 {
            return;
        }
        if count > 1 {
            output.push_str(match count {
                2 => "di",
                3 => "tri",
                _ => unreachable!("a halogen oxoacid prefix has at most three ligands"),
            });
        }
        output.push_str(unit);
    }

    let mut output = String::new();
    // P-67.1.2.3.5: citation is alphabetical by the replacement word,
    // ignoring its numerical term; the seniority list is not spelling order.
    append_part(&mut output, selenium, "seleno");
    append_part(&mut output, tellurium, "telluro");
    append_part(&mut output, sulfur, "thio");
    output
}

fn p67_1_4_5_composed_name(stem: &str, ligands: &[u8]) -> Option<String> {
    if !(1..=3).contains(&ligands.len())
        || ligands
            .iter()
            .any(|ligand| !matches!(ligand, 8 | 16 | 34 | 52))
    {
        return None;
    }
    let modifier = p67_1_4_5_chalcogen_modifier(
        ligands.iter().filter(|&&ligand| ligand == 16).count(),
        ligands.iter().filter(|&&ligand| ligand == 34).count(),
        ligands.iter().filter(|&&ligand| ligand == 52).count(),
    );
    let base = match ligands.len() {
        1 => format!("{stem}osyl"),
        2 => format!("{stem}yl"),
        3 => format!("per{stem}yl"),
        _ => unreachable!(),
    };
    Some(format!("{modifier}{base}"))
}

fn name_p67_1_4_5_halogen_prefix(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    // P-67.1.4.5/P-14.1.2: this neutral covalent prefix domain must account
    // for every atom and component. Isotopic/stereochemical composition needs
    // its own descriptor handling; it must not be silently discarded here.
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| {
            atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
                || atom.implicit_hydrogens != 0
        })
    {
        return Err(NamingFailure::Unsupported {
            feature: "halogen oxoacid prefix requires a complete neutral unmodified group".into(),
            rule_area: "P-67.1.4.5/P-14.1.2/P-8/P-9".into(),
        });
    }
    let topology = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(NamingFailure::Unsupported {
            feature: "halogen oxoacid prefix requires one single free valence".into(),
            rule_area: "P-67.1.4.5".into(),
        });
    }
    let center = graph
        .atoms
        .iter()
        .find(|atom| atom.id == topology.sites[0].atom)
        .expect("validated topology");
    let stem =
        p67_halogen_stem(center.atomic_number).ok_or_else(|| NamingFailure::Unsupported {
            feature: "free-valence atom is not F, Cl, Br, or I".into(),
            rule_area: "P-67.1.4.5".into(),
        })?;
    let ligand_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &center.id))
        .map(|bond| {
            let id = bond.atoms.iter().find(|id| *id != &center.id).unwrap();
            (
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *id)
                    .unwrap()
                    .atomic_number,
                bond.kind,
            )
        })
        .collect::<Vec<_>>();
    // P-67.1.4.5/P-14.1.2: all terminal neutral chalcogens are doubly
    // bonded. Complete atom/bond accounting excludes hidden substituents.
    if !(1..=3).contains(&ligand_bonds.len())
        || graph.atoms.len() != ligand_bonds.len() + 1
        || graph.bonds.len() != ligand_bonds.len()
        || ligand_bonds
            .iter()
            .any(|(_, kind)| *kind != BondKind::Double)
    {
        return Err(NamingFailure::Unsupported {
            feature: "graph is not a P-67.1.4.5 halogen oxoacid prefix".into(),
            rule_area: "P-67.1.4.5".into(),
        });
    }
    let ligands = ligand_bonds
        .iter()
        .map(|(atomic_number, _)| *atomic_number)
        .collect::<Vec<_>>();
    p67_1_4_5_composed_name(stem, &ligands).ok_or_else(|| NamingFailure::Unsupported {
        feature: "halogen oxoacid ligand is not O, S, Se, or Te".into(),
        rule_area: "P-67.1.4.5/Table 5.1 chalcogen analogues".into(),
    })
}

// P-67.1.4.5/Table 5.1: a reusable word operation for a qualified
// halogen center and its actual chalcogen ligand composition.
pub(crate) fn halogen_chalcogen_prefix_name(halogen: u8, ligands: &[u8]) -> Option<String> {
    p67_1_4_5_composed_name(p67_halogen_stem(halogen)?, ligands)
}

// P-67.1.4.5/Table 5.1: direct prefix grammar. Parse internal replacement
// counts independently of any outer multiplier and of graph-to-name success.
pub(crate) fn parse_halogen_chalcogen_token(text: &str) -> Option<(usize, u8, Vec<u8>)> {
    let mut rest = text;
    let mut replacements = Vec::new();
    // P-67.1.2.3.5: parse the same alphabetical order, not element seniority.
    for (element, unit) in [(34, "seleno"), (52, "telluro"), (16, "thio")] {
        for (count, multiplier) in [(3, "tri"), (2, "di"), (1, "")] {
            if let Some(tail) = rest
                .strip_prefix(multiplier)
                .and_then(|s| s.strip_prefix(unit))
            {
                replacements.extend(std::iter::repeat_n(element, count));
                rest = tail;
                break;
            }
        }
    }
    for (halogen, stem) in [(9, "fluor"), (17, "chlor"), (35, "brom"), (53, "iod")] {
        for (total, base) in [
            (3, format!("per{stem}yl")),
            (1, format!("{stem}osyl")),
            (2, format!("{stem}yl")),
        ] {
            if let Some(tail) = rest.strip_prefix(&base) {
                if replacements.len() > total {
                    return None;
                }
                let mut ligands = vec![8; total - replacements.len()];
                ligands.extend(replacements);
                return Some((text.len() - tail.len(), halogen, ligands));
            }
        }
    }
    None
}

fn parse_p67_1_4_5_halogen_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if let Some((length, halogen, ligands)) = parse_halogen_chalcogen_token(name) {
        if length == name.len() {
            return p67_1_4_5_halogen_prefix_graph(halogen, &ligands);
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.4.5 inverse".into(),
    })
}

const P67_1_4_5_BROMOSYLBENZENE: &str = "bromosylbenzene";

fn p67_1_4_5_halogen_prefix_benzene_graph(
    atomic_number: u8,
    ligands: &[u8],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-67.1.4.5, PDF p. 712: the displayed complete-molecule example is
    // C6H5-BrO.  The dash shown after OBr in the prefix diagram is the free
    // valence on Br, so attachment to benzene gives C(aryl)-Br=O, not an
    // aryl-O-Br ether. The neutral terminal O has bonding number two
    // (P-14.1.2). Consume the single free valence at aromatic C-1.
    let mut graph = p67_1_4_5_halogen_prefix_graph(atomic_number, ligands)?;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut ring_atoms = (1..=6)
        .map(|position| AtomV1 {
            id: format!("p67_halogen_prefix_benzene_c{position}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if position == 1 { 0 } else { 1 },
        })
        .collect::<Vec<_>>();
    graph.atoms.append(&mut ring_atoms);
    graph.bonds.extend((1..=6).map(|position| BondV1 {
        id: format!("p67_halogen_prefix_benzene_ring_bond_{position}"),
        atoms: [
            format!("p67_halogen_prefix_benzene_c{position}"),
            format!("p67_halogen_prefix_benzene_c{}", position % 6 + 1),
        ],
        kind: BondKind::Aromatic,
        dative_direction: None,
    }));
    graph.bonds.push(BondV1 {
        id: "p67_halogen_prefix_benzene_c_center".into(),
        atoms: [
            "p67_halogen_prefix_benzene_c1".into(),
            "p67_halogen_center".into(),
        ],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.components[0].id = "compound".into();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

// P-22.1.2/P-61.3.2.3/P-67.1.4.5: identify the real parent/group
// attachment, then consume the existing prefix operation. No molecular
// template or enumerated candidate determines the answer.
pub fn name_p67_1_4_5_halogen_prefix_benzene(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    crate::engine::validate_public_graph_semantics(graph)?;
    let outside = || NamingFailure::Unsupported {
        feature: "graph is not a complete benzene bearing one halogen-acid prefix".into(),
        rule_area: "P-22.1.2/P-61.3.2.3/P-67.1.4.5".into(),
    };
    // P-12.4/P-8/P-9: the complete molecule must keep all chemical fields.
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || !graph
            .free_valence_topology()
            .map_err(|message| NamingFailure::InvalidInput { message })?
            .sites
            .is_empty()
        || graph
            .atoms
            .iter()
            .any(|a| a.isotope.is_some() || a.formal_charge != 0 || a.radical != RadicalState::None)
    {
        return Err(outside());
    }
    let facts = crate::chemistry::functional_occurrences(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let occurrences = facts
        .iter()
        .filter_map(|fact| match fact {
            crate::chemistry::FunctionalOccurrence::HalogenChalcogen {
                carbon,
                halogen,
                ligands,
            } => Some((carbon, halogen, ligands)),
            _ => None,
        })
        .collect::<Vec<_>>();
    let [(attachment, center, ligands)] = occurrences.as_slice() else {
        return Err(outside());
    };
    let ring = graph
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    if super::plan::benzene_cycle(graph, &ring, attachment).is_none()
        || graph.atoms.len() != 7 + ligands.len()
        || graph.bonds.len() != 7 + ligands.len()
        || graph
            .atoms
            .iter()
            .filter(|a| ring.contains(&a.id))
            .any(|a| a.implicit_hydrogens != u8::from(a.id != **attachment))
    {
        return Err(outside());
    }
    // P-67.1.4.5: expose the actual X attachment, preserving all original
    // group atoms, bonds and attributes for the shared prefix recognizer.
    let mut prefix = graph.clone();
    prefix.atoms.retain(|a| !ring.contains(&a.id));
    prefix
        .bonds
        .retain(|b| b.atoms.iter().all(|a| !ring.contains(a)));
    prefix.components[0].atoms = prefix.atoms.iter().map(|a| a.id.clone()).collect();
    prefix
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: (*center).clone(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(format!(
        "{}benzene",
        name_p67_1_4_5_halogen_prefix(&prefix)?
    ))
}

pub fn parse_p67_1_4_5_halogen_prefix_benzene(
    name: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let prefix_name = name
        .strip_suffix("benzene")
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.4.5 halogen-acid prefix benzene inverse".into(),
        })?;
    let prefix = parse_p67_1_4_5_halogen_prefix(prefix_name)?;
    let center = prefix
        .atoms
        .iter()
        .find(|atom| p67_halogen_stem(atom.atomic_number).is_some())
        .expect("validated halogen prefix center");
    let ligands = prefix
        .bonds
        .iter()
        .filter(|bond| bond.atoms.iter().any(|id| id == &center.id))
        .map(|bond| {
            let ligand_id = bond.atoms.iter().find(|id| *id != &center.id).unwrap();
            prefix
                .atoms
                .iter()
                .find(|atom| atom.id == *ligand_id)
                .unwrap()
                .atomic_number
        })
        .collect::<Vec<_>>();
    let graph = p67_1_4_5_halogen_prefix_benzene_graph(center.atomic_number, &ligands)?;
    // P-67.1.4.5: grammar already identifies the prefix and attachment;
    // preferred-name regeneration is not required to construct this graph.
    Ok(graph)
}

pub fn name_p67_1_4_5_bromosylbenzene(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-67.1.4.5: compatibility helper restricts the shared operation's name;
    // it has no separate structure template or recognition path.
    let name = name_p67_1_4_5_halogen_prefix_benzene(graph)?;
    if name == P67_1_4_5_BROMOSYLBENZENE {
        return Ok(name);
    }
    Err(NamingFailure::Unsupported {
        feature: name,
        rule_area: "P-67.1.4.5 bromosylbenzene".into(),
    })
}

pub fn parse_p67_1_4_5_bromosylbenzene(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-67.1.4.5: same grammar and actual prefix/parent construction.
    if name != P67_1_4_5_BROMOSYLBENZENE {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.4.5 bromosylbenzene inverse".into(),
        });
    }
    parse_p67_1_4_5_halogen_prefix_benzene(name)
}

fn p67_1_4_4_2_compound_name(
    spec: &P67144CompoundSpec,
    carbon_count: usize,
) -> Result<String, NamingFailure> {
    let middle = spec
        .name
        .strip_prefix("3-")
        .and_then(|name| name.strip_suffix("propanoic acid"))
        .expect("P-67.1.4.4.2 source names share the propanoic template");
    let root = alkane_root(carbon_count).ok_or_else(|| NamingFailure::Unsupported {
        feature: format!("normal C{carbon_count} alkanoic parent"),
        rule_area: "P-67.1.4.4.2 compound-prefix parent".into(),
    })?;
    Ok(format!("{carbon_count}-{middle}{root}anoic acid"))
}

fn p67_1_4_4_2_compound_middle(spec: &P67144CompoundSpec) -> &'static str {
    spec.name
        .strip_prefix("3-")
        .and_then(|name| name.strip_suffix("propanoic acid"))
        .expect("P-67.1.4.4.2 source names share the propanoic template")
}

fn p67_1_4_4_2_compound_graph(
    spec: &P67144CompoundSpec,
    carbon_count: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(2..=ALKANE_STEM_LIMIT).contains(&carbon_count) {
        return Err(NamingFailure::Unsupported {
            feature: format!("normal C{carbon_count} alkanoic parent"),
            rule_area: "P-67.1.4.4.2 P-14 alkane-stem implementation bound".into(),
        });
    }
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "compound".into(),
            atoms: vec!["carboxyl".into()],
            count: 1,
        }],
        atoms: vec![AtomV1 {
            id: "carboxyl".into(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        }],
        bonds: Vec::new(),
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    append_ligand_atom(&mut graph, "carboxyl", 8, 0, BondKind::Double, "carbonyl_o");
    append_ligand_atom(&mut graph, "carboxyl", 8, 1, BondKind::Single, "acid_oh");
    let mut terminal_carbon = "carboxyl".to_string();
    for locant in 2..=carbon_count {
        terminal_carbon = append_ligand_atom(
            &mut graph,
            &terminal_carbon,
            6,
            2,
            BondKind::Single,
            &format!("c{locant}"),
        );
    }
    let bridge = append_ligand_atom(
        &mut graph,
        &terminal_carbon,
        spec.bridge_atomic_number,
        spec.bridge_hydrogens,
        BondKind::Single,
        "bridge",
    );
    let sulfur = append_ligand_atom(
        &mut graph,
        &bridge,
        16,
        0,
        BondKind::Single,
        "sulfur_center",
    );
    for _ in 0..spec.oxo_count {
        append_ligand_atom(&mut graph, &sulfur, 8, 0, BondKind::Double, "sulfur_oxo");
    }
    match spec.terminal {
        P67144Terminal::Hydroxy => {
            append_ligand_atom(&mut graph, &sulfur, 8, 1, BondKind::Single, "terminal_oh");
        }
        P67144Terminal::Methoxy => {
            let oxygen =
                append_ligand_atom(&mut graph, &sulfur, 8, 0, BondKind::Single, "terminal_ome");
            append_ligand_atom(
                &mut graph,
                &oxygen,
                6,
                3,
                BondKind::Single,
                "terminal_methyl",
            );
        }
        P67144Terminal::Chloro => {
            append_ligand_atom(&mut graph, &sulfur, 17, 0, BondKind::Single, "terminal_cl");
        }
        P67144Terminal::Amino => {
            append_ligand_atom(&mut graph, &sulfur, 7, 2, BondKind::Single, "terminal_nh2");
        }
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

pub fn name_p67_1_4_4_2_compound(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<String, NamingFailure> {
    for spec in P67_1_4_4_2_COMPOUNDS
        .iter()
        .filter(|spec| spec.kind == kind)
    {
        let nonparent_carbons = usize::from(matches!(spec.terminal, P67144Terminal::Methoxy));
        let Some(carbon_count) = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 6)
            .count()
            .checked_sub(nonparent_carbons)
        else {
            continue;
        };
        if !(2..=ALKANE_STEM_LIMIT).contains(&carbon_count) {
            continue;
        }
        if graph
            .is_isomorphic_to(&p67_1_4_4_2_compound_graph(spec, carbon_count)?)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return p67_1_4_4_2_compound_name(spec, carbon_count);
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a displayed P-67.1.4.4.2 compound-prefix construction".into(),
        rule_area: "P-67.1.4.4.2".into(),
    })
}

pub fn parse_p67_1_4_4_2_compound(
    name: &str,
) -> Result<(ChemicalGraphV1, NameKind), NamingFailure> {
    let Some((locant, rest)) = name.split_once('-') else {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.4.4.2 inverse".into(),
        });
    };
    let carbon_count = locant
        .parse::<usize>()
        .map_err(|_| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.4.4.2 inverse terminal locant".into(),
        })?;
    if !(2..=ALKANE_STEM_LIMIT).contains(&carbon_count) {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.4.4.2 P-14 alkane-stem implementation bound".into(),
        });
    }
    for spec in P67_1_4_4_2_COMPOUNDS {
        let middle = p67_1_4_4_2_compound_middle(spec);
        let Some(root) = rest
            .strip_prefix(middle)
            .and_then(|tail| tail.strip_suffix("anoic acid"))
        else {
            continue;
        };
        if alkane_root(carbon_count).as_deref() == Some(root) {
            return Ok((p67_1_4_4_2_compound_graph(spec, carbon_count)?, spec.kind));
        }
    }
    Err(NamingFailure::Unsupported {
        feature: name.into(),
        rule_area: "P-67.1.4.4.2 inverse".into(),
    })
}

fn p67_1_4_1_3_compound_graph(
    spec: &P671413CompoundSpec,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "compound".into(),
            atoms: vec!["carboxyl".into()],
            count: 1,
        }],
        atoms: vec![AtomV1 {
            id: "carboxyl".into(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        }],
        bonds: Vec::new(),
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    append_ligand_atom(&mut graph, "carboxyl", 8, 0, BondKind::Double, "carbonyl_o");
    append_ligand_atom(&mut graph, "carboxyl", 8, 1, BondKind::Single, "acid_oh");
    let mut attachment = "carboxyl".to_string();
    for _ in 0..spec.methylene_count {
        attachment =
            append_ligand_atom(&mut graph, &attachment, 6, 2, BondKind::Single, "methylene");
    }
    let (bridge_z, bridge_h) = match spec.kind {
        P671413CompoundKind::Phosphonooxy => (8, 0),
        P671413CompoundKind::DimethoxyphosphorylSulfanyl => (16, 0),
        P671413CompoundKind::HydroxySulfanylPhosphorothioylAmino => (7, 1),
    };
    let bridge = append_ligand_atom(
        &mut graph,
        &attachment,
        bridge_z,
        bridge_h,
        BondKind::Single,
        "bridge",
    );
    let phosphorus = append_ligand_atom(&mut graph, &bridge, 15, 0, BondKind::Single, "phosphorus");
    match spec.kind {
        P671413CompoundKind::Phosphonooxy => {
            append_ligand_atom(&mut graph, &phosphorus, 8, 0, BondKind::Double, "oxo");
            for _ in 0..2 {
                append_ligand_atom(&mut graph, &phosphorus, 8, 1, BondKind::Single, "hydroxy");
            }
        }
        P671413CompoundKind::DimethoxyphosphorylSulfanyl => {
            append_ligand_atom(&mut graph, &phosphorus, 8, 0, BondKind::Double, "oxo");
            for _ in 0..2 {
                let oxygen = append_ligand_atom(
                    &mut graph,
                    &phosphorus,
                    8,
                    0,
                    BondKind::Single,
                    "methoxy_o",
                );
                append_ligand_atom(&mut graph, &oxygen, 6, 3, BondKind::Single, "methoxy_c");
            }
        }
        P671413CompoundKind::HydroxySulfanylPhosphorothioylAmino => {
            append_ligand_atom(&mut graph, &phosphorus, 16, 0, BondKind::Double, "thioxo");
            append_ligand_atom(&mut graph, &phosphorus, 8, 1, BondKind::Single, "hydroxy");
            append_ligand_atom(&mut graph, &phosphorus, 16, 1, BondKind::Single, "sulfanyl");
        }
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(graph)
}

pub fn name_p67_1_4_1_3_compound(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    for spec in P67_1_4_1_3_COMPOUNDS {
        if graph
            .is_isomorphic_to(&p67_1_4_1_3_compound_graph(spec)?)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(spec.name.into());
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a displayed P-67.1.4.1.3 compound prefix".into(),
        rule_area: "P-67.1.4.1.3".into(),
    })
}

pub fn parse_p67_1_4_1_3_compound(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let spec = P67_1_4_1_3_COMPOUNDS
        .iter()
        .find(|spec| spec.name == name)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.4.1.3 inverse".into(),
        })?;
    p67_1_4_1_3_compound_graph(spec)
}

fn restore_hydroxy_at_free_valences(
    graph: &ChemicalGraphV1,
) -> Result<(ChemicalGraphV1, String, usize), NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let topology = graph
        .free_valence_topology()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let center = p67_center(graph)?;
    if topology
        .sites
        .iter()
        .any(|site| site.order != FreeValenceOrderV1::Single)
    {
        return Err(NamingFailure::Unsupported {
            feature: "acid-hydroxy restoration requires single free valences".into(),
            rule_area: "P-67.1.4.1.1 acid-derived acyl prefixes".into(),
        });
    }
    let existing_hydroxy = center_hydroxy_ids(graph, &center).len();
    let mut acid = graph.clone();
    acid.set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for atom in &mut acid.atoms {
        atom.radical = RadicalState::None;
    }
    for index in 0..topology.sites.len() {
        let oxygen_id = format!("p67_restored_hydroxy_{}", index + 1);
        acid.atoms.push(AtomV1 {
            id: oxygen_id.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        });
        acid.bonds.push(BondV1 {
            id: format!("p67_restored_hydroxy_bond_{}", index + 1),
            atoms: [center.clone(), oxygen_id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        acid.components[0].atoms.push(oxygen_id);
    }
    acid.validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok((acid, center, existing_hydroxy))
}

fn acid_to_fundamental_acyl(acid_name: &str) -> Result<String, NamingFailure> {
    // P-67.1.4.1.1.2, PDF p. 705: four compulsory exceptions precede the
    // general replacement of final `ic acid` by `oyl`.
    match acid_name {
        "nitroric acid" => Ok("nitroryl".into()),
        "phosphoric acid" => Ok("phosphoryl".into()),
        "arsoric acid" => Ok("arsoryl".into()),
        "stiboric acid" => Ok("stiboryl".into()),
        _ => acid_name
            .strip_suffix("ic acid")
            // Functional-replacement infixes already end in `o`
            // (phosphorothio-ic -> phosphorothio-yl); ordinary parent stems
            // do not (phosphon-ic -> phosphon-oyl).
            .map(|stem| {
                if stem.ends_with('o') {
                    format!("{stem}yl")
                } else {
                    format!("{stem}oyl")
                }
            })
            .ok_or_else(|| NamingFailure::Unsupported {
                feature: format!(
                    "acid `{acid_name}` does not have the P-67.1.4.1.1.2 acyl-forming ending"
                ),
                rule_area: "P-67.1.4.1.1.2 fundamental acyl groups".into(),
            }),
    }
}

fn fundamental_acyl_to_acid(prefix: &str) -> Result<String, NamingFailure> {
    match prefix {
        "nitroryl" => Ok("nitroric acid".into()),
        "phosphoryl" => Ok("phosphoric acid".into()),
        "arsoryl" => Ok("arsoric acid".into()),
        "stiboryl" => Ok("stiboric acid".into()),
        _ => {
            let functional_replacement = [
                "thioyl",
                "selenoyl",
                "telluroyl",
                "imidoyl",
                "hydrazonoyl",
                "nitridoyl",
                "chloridoyl",
                "bromidoyl",
                "fluoridoyl",
                "iodidoyl",
                "peroxoyl",
            ]
            .iter()
            .any(|ending| prefix.ends_with(ending));
            (if functional_replacement {
                prefix
                    .strip_suffix("yl")
                    .map(|stem| format!("{stem}ic acid"))
            } else {
                prefix
                    .strip_suffix("oyl")
                    .map(|stem| format!("{stem}ic acid"))
            })
            .ok_or_else(|| NamingFailure::Unsupported {
                feature: prefix.into(),
                rule_area: "P-67.1.4.1.1.2 fundamental acyl prefix inverse".into(),
            })
        }
    }
}

fn p67_1_4_1_1_retained_acidic_prefix(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let (acid, _, existing_hydroxy) = match restore_hydroxy_at_free_valences(graph) {
        Ok(restored) => restored,
        Err(_) => return Ok(None),
    };
    if existing_hydroxy != 2 {
        return Ok(None);
    }
    let acid_name = match name_p67_1_1_organyl_substituted_acid(&acid)
        .or_else(|_| name_p67_1_1_mononuclear_acid(&acid))
    {
        Ok(name) => name,
        Err(_) => return Ok(None),
    };
    Ok(match acid_name.as_str() {
        "nitroric acid" => Some("azono".into()),
        "phosphoric acid" => Some("phosphono".into()),
        "arsoric acid" => Some("arsono".into()),
        "stiboric acid" => Some("stibono".into()),
        _ => None,
    })
}

/// P-67.1.4.1.1.1-.5, PDF pp. 704-707: name an acid-derived prefix from
/// its molecular graph and explicit free-valence topology.
pub fn name_p67_1_4_acid_prefix(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-12.4/P-8/P-9/P-69.3: incomplete chemical composition must not
    // receive a finite unmodified name through this exported helper.
    crate::engine::validate_public_graph_semantics(graph)?;
    if let Ok(name) = name_p67_1_4_5_halogen_prefix(graph) {
        return Ok(name);
    }
    if let Ok(name) = name_p67_1_4_3_1_ester_prefix(graph) {
        return Ok(name);
    }
    if let Ok(name) = name_p67_1_4_3_2_nitrogen_prefix(graph) {
        return Ok(name);
    }
    if let Ok(name) = name_p67_1_4_3_3_hydrazide_prefix(graph) {
        return Ok(name);
    }
    if let Ok(name) = name_p67_parent_hydride_prefix(graph) {
        let center_id = p67_center(graph)?;
        let center = graph
            .atoms
            .iter()
            .find(|atom| atom.id == center_id)
            .expect("validated free-valence center");
        // P-67.1.4.2 makes the borane/silane route compulsory. Group-15
        // parent-hydride prefixes are method 6 and must wait until the five
        // acid-derived methods above them have failed.
        if matches!(center.atomic_number, 5 | 14) {
            return Ok(name);
        }
    }
    // P-67.1.4.1.1.1/.5, PDF pp. 704-707: the retained monovalent acidic
    // prefixes are the first applicable method. Concatenation is explicitly
    // not recommended to regenerate them, so -P(O)(OH)2 is `phosphono`, not
    // `dihydroxyphosphoryl`.
    if let Some(name) = p67_1_4_1_1_retained_acidic_prefix(graph)? {
        return Ok(name);
    }
    for spec in P67_1_4_EXPLICIT_PREFIXES {
        let candidate = p67_1_4_explicit_graph(spec)?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(spec.name.into());
        }
    }
    for spec in P67_1_4_1_1_6_PREFIXES {
        let candidate = p67_1_4_1_1_6_graph(spec)?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(spec.name.into());
        }
    }
    if let Some(name) = name_p67_1_4_1_1_5_phosphoryl_chalcogen(graph)? {
        return Ok(name);
    }
    if let Some(name) = name_p67_1_4_1_1_5_normal_organyl_pair(graph)? {
        return Ok(name);
    }
    for spec in P67_1_4_1_1_5_PREFIXES {
        let candidate = p67_1_4_1_1_5_graph(spec)?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(spec.name.into());
        }
    }
    // P-67.1.4.1.1.4: functional replacement is performed on the acid
    // before the remaining hydroxy groups are removed.  Rebuild those
    // operations from the source parent and compare attributed graphs.
    for spec in P67_1_4_1_1_4_PREFIXES {
        let candidate = p67_1_4_1_1_4_graph(spec)?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(spec.name.into());
        }
    }
    let (acid, _, existing_hydroxy) = match restore_hydroxy_at_free_valences(graph) {
        Ok(restored) => restored,
        Err(_) => return name_p67_parent_hydride_prefix(graph),
    };
    let acid_name = match name_p67_1_1_organyl_substituted_acid(&acid)
        .or_else(|_| name_p67_1_1_mononuclear_acid(&acid))
    {
        Ok(name) => name,
        Err(_) => return name_p67_parent_hydride_prefix(graph),
    };

    // P-67.1.4.1.1.1, PDF pp. 704-705: these monovalent acidic groups are
    // retained; unlike fundamental acyl groups, hydroxy groups remain.
    if existing_hydroxy > 0 {
        return match acid_name.as_str() {
            "nitroric acid" if existing_hydroxy == 2 => Ok("azono".into()),
            "phosphoric acid" if existing_hydroxy == 2 => Ok("phosphono".into()),
            "arsoric acid" if existing_hydroxy == 2 => Ok("arsono".into()),
            "stiboric acid" if existing_hydroxy == 2 => Ok("stibono".into()),
            _ => name_p67_parent_hydride_prefix(graph),
        };
    }
    acid_to_fundamental_acyl(&acid_name).or_else(|_| name_p67_parent_hydride_prefix(graph))
}

fn remove_center_hydroxy(
    mut acid: ChemicalGraphV1,
    remove_count: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let center = acid
        .atoms
        .iter()
        .find(|atom| matches!(atom.atomic_number, 7 | 15 | 33 | 51))
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "P-67.1.4 acid graph has no N/P/As/Sb center".into(),
        })?
        .id
        .clone();
    let hydroxy_ids = center_hydroxy_ids(&acid, &center);
    if hydroxy_ids.len() < remove_count {
        return Err(NamingFailure::InvalidInput {
            message: "P-67.1.4 prefix operation removes more hydroxy groups than are present"
                .into(),
        });
    }
    let removed = hydroxy_ids
        .into_iter()
        .take(remove_count)
        .collect::<std::collections::HashSet<_>>();
    acid.bonds
        .retain(|bond| !bond.atoms.iter().any(|id| removed.contains(id)));
    acid.atoms.retain(|atom| !removed.contains(&atom.id));
    acid.components[0].atoms.retain(|id| !removed.contains(id));
    acid.set_free_valence_topology(FreeValenceTopologyV1 {
        sites: (0..remove_count)
            .map(|_| FreeValenceSiteV1 {
                atom: center.clone(),
                order: FreeValenceOrderV1::Single,
            })
            .collect(),
    })
    .map_err(|message| NamingFailure::InvalidInput { message })?;
    acid.validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(acid)
}

/// Inverse of [`name_p67_1_4_acid_prefix`].  The inverse performs the same
/// removal operation on a real P-67.1.1 acid graph; it does not deserialize a
/// stored answer graph.
pub fn parse_p67_1_4_acid_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if name == "dihydroxyboranyl" {
        // P-67.1.4.2, PDF pp. 708-709: -B(OH)2 has the retained
        // preselected prefix `borono`; the systematic-looking alternative
        // must not enter the preferred-name inverse.
        return Err(NamingFailure::InvalidInput {
            message: "P-67.1.4.2 retains `borono` as the preselected prefix for -B(OH)2, not `dihydroxyboranyl`".into(),
        });
    }
    if name == "dihydroxyphosphoryl" {
        // P-67.1.4.1.1.1/.5, PDF pp. 704-707: this concatenative spelling
        // would recreate the retained method-1 graph named `phosphono`.
        return Err(NamingFailure::InvalidInput {
            message: "P-67.1.4 retains `phosphono` for -P(O)(OH)2; method 1.1.5 must not regenerate it as `dihydroxyphosphoryl`".into(),
        });
    }
    if let Ok(graph) = parse_p67_1_4_5_halogen_prefix(name) {
        return Ok(graph);
    }
    if let Ok(graph) = parse_p67_1_4_3_1_ester_prefix(name) {
        return Ok(graph);
    }
    if let Ok(graph) = parse_p67_1_4_3_2_nitrogen_prefix(name) {
        return Ok(graph);
    }
    if let Ok(graph) = parse_p67_1_4_3_3_hydrazide_prefix(name) {
        return Ok(graph);
    }
    if let Ok(graph) = parse_p67_parent_hydride_prefix(name) {
        return Ok(graph);
    }
    if let Some(spec) = P67_1_4_EXPLICIT_PREFIXES
        .iter()
        .find(|spec| spec.name == name)
    {
        return p67_1_4_explicit_graph(spec);
    }
    if name == "thiophosphono" {
        // P-67.1.4.1.1.1, PDF p. 705: the retained preselected name covers
        // both P(O)(OH)(SH)- and P(S)(OH)2-. A concrete GraphV1 cannot erase
        // that positional distinction, so the inverse must expose ambiguity.
        return Err(NamingFailure::Ambiguous {
            message: "thiophosphono denotes either the O,S- or the S,O,O-chalcogen placement"
                .into(),
        });
    }
    if name == "phosphoro(thioperoxoyl)" {
        // P-67.1.4.1.1.4-.5, PDF pp. 706-707: this name covers the
        // position-unspecified O-SH/S-OH alternatives.  A concrete GraphV1
        // necessarily selects one connectivity, whose preselected specific
        // name is then (sulfanyloxy)phosphoryl or the corresponding
        // hydroxysulfanyl construction.  Do not invent one graph for the
        // position-unspecified source name.
        return Err(NamingFailure::Ambiguous {
            message: "phosphoro(thioperoxoyl) leaves the O-SH versus S-OH connectivity unspecified"
                .into(),
        });
    }
    if let Some(spec) = P67_1_4_1_1_6_PREFIXES.iter().find(|spec| spec.name == name) {
        return p67_1_4_1_1_6_graph(spec);
    }
    if let Some(graph) = parse_p67_1_4_1_1_5_phosphoryl_chalcogen(name)? {
        return Ok(graph);
    }
    if let Some(graph) = parse_p67_1_4_1_1_5_normal_organyl_pair(name)? {
        return Ok(graph);
    }
    if let Some(spec) = P67_1_4_1_1_5_PREFIXES.iter().find(|spec| spec.name == name) {
        let graph = p67_1_4_1_1_5_graph(spec)?;
        if name_p67_1_4_acid_prefix(&graph)? != name {
            return Err(NamingFailure::InvalidInput {
                message: "P-67.1.4.1.1.5 concatenative inverse is not canonical".into(),
            });
        }
        return Ok(graph);
    }
    if let Some(spec) = P67_1_4_1_1_4_PREFIXES.iter().find(|spec| spec.name == name) {
        let graph = p67_1_4_1_1_4_graph(spec)?;
        let canonical = name_p67_1_4_acid_prefix(&graph)?;
        if canonical != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-67.1.4.1.1.4 inverse reconstructed `{canonical}` instead of `{name}`"
                ),
            });
        }
        return Ok(graph);
    }
    let (acid_name, retained) = match name {
        "azono" => ("nitroric acid".into(), true),
        "phosphono" => ("phosphoric acid".into(), true),
        "arsono" => ("arsoric acid".into(), true),
        "stibono" => ("stiboric acid".into(), true),
        _ => (fundamental_acyl_to_acid(name)?, false),
    };
    let acid = parse_p67_1_1_organyl_substituted_acid(&acid_name)
        .or_else(|_| parse_p67_1_1_mononuclear_acid(&acid_name))?;
    let center =
        acid.atoms
            .iter()
            .find(|atom| matches!(atom.atomic_number, 7 | 15 | 33 | 51))
            .ok_or_else(|| NamingFailure::Unsupported {
                feature: name.into(),
                rule_area:
                    "P-67.1.4.2 prohibits applying the acid-acyl `oyl` route to boron or silicon"
                        .into(),
            })?
            .id
            .clone();
    let hydroxy_count = center_hydroxy_ids(&acid, &center).len();
    let graph = remove_center_hydroxy(acid, if retained { 1 } else { hydroxy_count })?;
    let canonical = name_p67_1_4_acid_prefix(&graph)?;
    if canonical != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-67.1.4 inverse reconstructed `{canonical}` instead of `{name}`"),
        });
    }
    Ok(graph)
}

/// P-67.1.4.1.2, PDF p. 708: `hydro` concatenation is admitted only in
/// general nomenclature.  The preferred graph remains phosphonoyl or
/// phosphonothioyl.
pub fn name_p67_1_4_general_hydro_prefix(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    match name_p67_1_4_acid_prefix(graph)?.as_str() {
        "phosphonoyl" => Ok("hydrophosphoryl".into()),
        "phosphonothioyl" => Ok("hydro(thiophosphoryl)".into()),
        _ => Err(NamingFailure::Unsupported {
            feature: "graph is not a P-67.1.4.1.2 displayed hydro-concatenated prefix".into(),
            rule_area: "P-67.1.4.1.2 general nomenclature".into(),
        }),
    }
}

pub fn parse_p67_1_4_general_hydro_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let preferred = match name {
        "hydrophosphoryl" => "phosphonoyl",
        "hydro(thiophosphoryl)" => "phosphonothioyl",
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: name.into(),
                rule_area: "P-67.1.4.1.2 general nomenclature inverse".into(),
            });
        }
    };
    parse_p67_1_4_acid_prefix(preferred)
}

pub fn p67_1_4_prefix_source_section(name: &str) -> &'static str {
    if parse_p67_1_4_5_halogen_prefix(name).is_ok() {
        return "P-67.1.4.5";
    }
    if parse_p67_1_4_3_1_ester_prefix(name).is_ok() {
        return "P-67.1.4.3.1";
    }
    if parse_p67_1_4_3_2_nitrogen_prefix(name).is_ok() {
        return "P-67.1.4.3.2";
    }
    if parse_p67_1_4_3_3_hydrazide_prefix(name).is_ok() {
        return "P-67.1.4.3.3";
    }
    if let Ok(graph) = parse_p67_parent_hydride_prefix(name) {
        let topology = graph
            .free_valence_topology()
            .expect("generated parent-hydride prefix topology");
        let center = graph
            .atoms
            .iter()
            .find(|atom| atom.id == topology.sites[0].atom)
            .expect("generated parent-hydride center");
        return if matches!(center.atomic_number, 5 | 14) {
            "P-67.1.4.2"
        } else {
            "P-67.1.4.1.1"
        };
    }
    if let Some(spec) = P67_1_4_EXPLICIT_PREFIXES
        .iter()
        .find(|spec| spec.name == name)
    {
        return spec.section;
    }
    "P-67.1.4.1.1"
}

#[cfg(test)]
mod tests {
    use super::{
        acid_to_fundamental_acyl, fundamental_acyl_to_acid, name_p67_parent_hydride_prefix,
        parse_p67_parent_hydride_prefix,
    };

    #[test]
    fn normal_alkylperoxy_parent_hydride_prefix_round_trips() {
        for name in [
            "(hydroperoxy)boranyl",
            "bis(hydroperoxy)boranyl",
            "(methylperoxy)boranyl",
            "bis(methylperoxy)boranyl",
            "(ethylperoxy)boranyl",
            "amino(methylperoxy)silyl",
            "(hydroperoxy)methoxysilyl",
        ] {
            let graph = parse_p67_parent_hydride_prefix(name).unwrap();
            assert_eq!(name_p67_parent_hydride_prefix(&graph).unwrap(), name);
        }
    }

    #[test]
    fn same_chalcogen_terminal_hydride_prefixes_round_trip() {
        for name in [
            "disulfanylboranyl",
            "bis(disulfanyl)boranyl",
            "(disulfanyl)hydroxysilyl",
            "(disulfanyl)(hydroperoxy)silyl",
            "diselanylboranyl",
            "bis(diselanyl)boranyl",
            "(diselanyl)hydroxysilyl",
            "(diselanyl)(hydroperoxy)silyl",
            "ditellanylboranyl",
            "bis(ditellanyl)boranyl",
            "(ditellanyl)hydroxysilyl",
            "(ditellanyl)(hydroperoxy)silyl",
        ] {
            let graph = parse_p67_parent_hydride_prefix(name).unwrap();
            assert_eq!(name_p67_parent_hydride_prefix(&graph).unwrap(), name);
        }
    }

    #[test]
    fn printed_chalcogen_compound_prefixes_round_trip_with_attachment_direction() {
        for name in [
            "(sulfanyloxy)boranyl",
            "bis(sulfanyloxy)boranyl",
            "(hydroxyselanyl)boranyl",
            "bis(hydroxyselanyl)boranyl",
            "(hydroxyselanyl)(sulfanyloxy)silyl",
            "(selanylsulfanyl)boranyl",
            "bis(selanylsulfanyl)boranyl",
            "hydroxy(selanylsulfanyl)silyl",
            "(hydroxyselanyl)(selanylsulfanyl)silyl",
            "(sulfanylselanyl)boranyl",
            "bis(sulfanylselanyl)boranyl",
            "(selanylsulfanyl)(sulfanylselanyl)silyl",
            "(selanyloxy)boranyl",
            "bis(selanyloxy)boranyl",
            "(selanyloxy)(sulfanyloxy)silyl",
            "(tellanyloxy)boranyl",
            "bis(tellanyloxy)boranyl",
            "(selanyloxy)(tellanyloxy)silyl",
            "(hydroxytellanyl)boranyl",
            "bis(hydroxytellanyl)boranyl",
            "(hydroxyselanyl)(hydroxytellanyl)silyl",
            "(sulfanyltellanyl)boranyl",
            "bis(sulfanyltellanyl)boranyl",
            "(sulfanylselanyl)(sulfanyltellanyl)silyl",
            "(tellanylsulfanyl)boranyl",
            "bis(tellanylsulfanyl)boranyl",
            "(selanylsulfanyl)(tellanylsulfanyl)silyl",
            "(hydroxysulfanyl)boranyl",
            "bis(hydroxysulfanyl)boranyl",
            "(hydroxyselanyl)(hydroxysulfanyl)silyl",
            "(selanyltellanyl)boranyl",
            "bis(selanyltellanyl)boranyl",
            "(selanyltellanyl)(sulfanyltellanyl)silyl",
            "(tellanylselanyl)boranyl",
            "bis(tellanylselanyl)boranyl",
            "(selanyltellanyl)(tellanylselanyl)silyl",
        ] {
            let graph = parse_p67_parent_hydride_prefix(name).unwrap();
            assert_eq!(name_p67_parent_hydride_prefix(&graph).unwrap(), name);
        }
    }

    #[test]
    fn functional_replacement_acyl_ending_does_not_duplicate_o() {
        // P-67.1.4.1.1.4, PDF p. 706: the replacement infix already ends
        // in o; phosphorothioic therefore gives phosphorothioyl.
        assert_eq!(
            acid_to_fundamental_acyl("phosphorothioic acid").unwrap(),
            "phosphorothioyl"
        );
        assert_eq!(
            fundamental_acyl_to_acid("phosphorothioyl").unwrap(),
            "phosphorothioic acid"
        );
        assert_eq!(fundamental_acyl_to_acid("azonoyl").unwrap(), "azonic acid");
    }
}
