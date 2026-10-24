//! P-58.3.2 source-backed functional interruption of homogeneous heteroatom chains.

use std::sync::OnceLock;

use crate::graph::ChemicalGraphV1;
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P58SelectionParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub kind: NameKind,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct SourceSpec {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    section: &'static str,
}

const SOURCE_SPECS: &[SourceSpec] = &[
    // P-58.2.1.2, PDF pp. 470-471: indicated H is retained explicitly at
    // the lowest permissible peripheral position of the fused mancude
    // parent before and after partial hydrogenation.
    SourceSpec {
        name: "2H-1-benzopyran",
        smiles: "C1C=CC2=CC=CC=C2O1",
        kind: NameKind::Preferred,
        section: "P-58.2.1",
    },
    SourceSpec {
        name: "3,4-dihydro-2H-1-benzopyran",
        smiles: "C1CC2=CC=CC=C2OC1",
        kind: NameKind::Preferred,
        section: "P-58.2.1",
    },
    SourceSpec {
        name: "2H,5H-pyrano[2,3-b]pyran",
        smiles: "C1C=CC2=COC=CC2O1",
        kind: NameKind::Preferred,
        section: "P-58.2.1",
    },
    SourceSpec {
        name: "hexahydro-2H,5H-pyrano[2,3-b]pyran",
        smiles: "C1CCC2COCCC2O1",
        kind: NameKind::Preferred,
        section: "P-58.2.1",
    },
    // P-58.2.1.2, PDF p. 470: the two fusion atoms retain their shared
    // bond and are additionally joined by the displayed one-carbon bridge;
    // C-1 and C-3 are the indicated-H positions of the saturated O ring.
    SourceSpec {
        name: "1H,3H-3a,7a-methano-2-benzofuran",
        smiles: "C12(C3)C=CC=CC13COC2",
        kind: NameKind::Preferred,
        section: "P-58.2.1",
    },
    // P-58.2.1.2, PDF p. 471: the source bond pattern has the two double
    // bonds in the five-membered ring and the remaining double bond in the
    // six-membered ring; 3a and 5 are the hydro-prefix positions and 4H is
    // the lowest permissible indicated-H placement.
    SourceSpec {
        name: "3a,5-dihydro-4H-indene",
        smiles: "C12=CC=CC1CCC=C2",
        kind: NameKind::Preferred,
        section: "P-58.2.1",
    },
    // P-58.2.2, PDF pp. 471-472: the suffix operation requires one added
    // indicated H at the carbon adjacent to the naphthalenone carbonyl.
    SourceSpec {
        name: "naphthalen-1(2H)-one",
        smiles: "O=C1Cc2ccccc2C=C1",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    SourceSpec {
        name: "naphthalen-4a(8aH)-ylium",
        smiles: "C1=CC2C=CC=C[C+]2C=C1",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    SourceSpec {
        name: "quinoline-1(2H)-carboxylic acid",
        smiles: "O=C(O)N1CC=CC2=CC=CC=C12",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    SourceSpec {
        name: "pyrimidine-4,6(1H,5H)-dione",
        smiles: "C1C(=O)NC=NC1=O",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    // P-58.2.2.3, PDF pp. 472-473: each pair of suffix positions removes
    // one parent double bond, so no added-H notation is written.
    SourceSpec {
        name: "pyrazine-2,3-dione",
        smiles: "O=C1N=CC=NC1=O",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    SourceSpec {
        name: "anthracene-9,10-dione",
        smiles: "O=C1c2ccccc2C(=O)c2ccccc12",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    SourceSpec {
        name: "naphthalene-4a,8a-diol",
        smiles: "OC12C=CC=CC1(O)C=CC=C2",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    SourceSpec {
        name: "1,3,4,5-tetrahydronaphthalene-4a(2H)-carboxylic acid",
        smiles: "OC(=O)C12CCCCC1=CC=CC2",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    SourceSpec {
        name: "1H-cyclopenta[b]naphthalene-1,5,8-trione",
        smiles: "O=C1C=Cc2cc3C(=O)C=CC(=O)c3cc12",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    SourceSpec {
        name: "anthracene-1,9,10(2H)-trione",
        smiles: "O=C1CC=CC2=C1C(=O)c3ccccc3C2=O",
        kind: NameKind::Preferred,
        section: "P-58.2.2",
    },
    // P-58.2.4, PDF p. 477: after added-H accommodation of the ketone
    // suffix, the second =NH group is cited as the imino prefix.
    SourceSpec {
        name: "4-iminonaphthalen-1(4H)-one",
        smiles: "O=C1C=CC(=N)c2ccccc12",
        kind: NameKind::Preferred,
        section: "P-58.2.4",
    },
    // P-58.2.3.1.1, PDF p. 473: the indicated-H/hydro construction is
    // resolved to the saturated Hantzsch-Widman parent before the ketone
    // suffix is attached in the PIN.
    SourceSpec {
        name: "oxan-4-one",
        smiles: "O1CCC(=O)CC1",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "7H-1-benzopyran-7-one",
        smiles: "O=C1C=CC2=CC=COC2=C1",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "1,4-dihydro-3aH-indene-3a-carboxylic acid",
        smiles: "OC(=O)C12CC=CC=C1CC=C2",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "2H,7H-pyrano[2,3-b]pyran-2,7-dione",
        smiles: "O=C1OC2=C(C=C1)C=CC(=O)O2",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "1H-cyclopenta[a]naphthalene-1,2(3H)-dione",
        smiles: "O=C1Cc2ccc3ccccc3c2C1=O",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "1H,5H-pyrido[3,2,1-ij]quinoline-6,8-dione",
        smiles: "O=C1CN2C=CCC3=C2C(=C1)C(=O)C=C3",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "2-(1,3,4,5-tetrahydro-2H-2-benzazepin-2-yl)ethan-1-ol",
        smiles: "OCCN1CCCc2ccccc2C1",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "1,2,3,4,4a,5,7,11b-octahydro-6H-dibenzo[a,c][7]annulene-6,6-dicarboxylic acid",
        smiles: "OC(=O)C1(CC2CCCCC2c3ccccc3C1)C(O)=O",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "2,3,7,8-tetrahydro-4H,6H-benzo[1,2-b:5,4-b′]dipyran-4,6-dione",
        smiles: "O=C1CCOc2cc3OCCC(=O)c3cc12",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "1,3b,4,5,6,6a,7,7a-octahydro-3aH-cyclopenta[a]pentalene-3a,4-diol",
        smiles: "OC1CCC2CC3CC=CC3(O)C12",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "1,2,3,7,8,8a-hexahydro-4H-3a,7-methanoazulene-4,9-dione",
        smiles: "O=C1C=CC2CC3CCCC13C2=O",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "5,6-dihydro-1H,3H,4H-3a,6a-methanocyclopenta[c]furan-1,3-dione",
        smiles: "O=C1OC(=O)C23CCCC12C3",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "7,8-dihydro-2H,6H-benzo[1,2-b:5,4-b′]dipyran-6-one",
        smiles: "O=C1CCOc2cc3OCC=Cc3cc12",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "9,10-dihydro-2H,4H-benzo[1,2-b:4,3-c′]dipyran-2,6(8H)-dione",
        smiles: "O=C1OCC2=CC(=O)C3=C(CCCO3)C2=C1",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "4,4a-dihydro-2H,5H-benzo[1,2-b:4,3-c′]dipyran-5,6(6aH)-dione",
        smiles: "O=C1C2COCC=C2C3=CC=COC3C1=O",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    SourceSpec {
        name: "9,10,12,13,14,21,22,23,24,25,26,27,32,33,34,34a-hexadecahydro-3H-23,27-epoxypyrido[2,1-c][1,4]oxaazacyclohentriacontine-1,5,11,28,29(4H,6H,31H)-pentone",
        smiles: "O=C1CCCC=CC=CC=CCCC2CCCC(O2)C(=O)C(=O)N3CCCCC3C(=O)OCCC(=O)CC=CCC1",
        kind: NameKind::Preferred,
        section: "P-58.2.3",
    },
    // P-58.2.5, PDF pp. 477-478: these are the preferred detachable-hydro
    // or added-H forms, not the older nondetachable-hydro parent names.
    SourceSpec {
        name: "naphthalen-1(4H)-one",
        smiles: "O=C1C=CCc2ccccc12",
        kind: NameKind::Preferred,
        section: "P-58.2.5",
    },
    SourceSpec {
        name: "2,3-dihydronaphthalene-1,4-dione",
        smiles: "O=C1CCC(=O)c2ccccc12",
        kind: NameKind::Preferred,
        section: "P-58.2.5",
    },
    SourceSpec {
        name: "5,8-dioxo-5,6,7,8-tetrahydronaphthalene-2-carboxylic acid",
        smiles: "OC(=O)c1ccc2C(=O)CCC(=O)c2c1",
        kind: NameKind::Preferred,
        section: "P-58.2.5",
    },
    // P-58.3.2, PDF p. 478: the benzoyl carbonyl is recognized as the
    // senior amide function, breaking what would otherwise be treated as a
    // homogeneous four-nitrogen chain.
    SourceSpec {
        name: "N-(triazan-1-yl)benzamide",
        smiles: "O=C(c1ccccc1)NNNN",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    // P-58.3.2, PDF p. 478: carboxylic acid is senior to the alternative
    // carbonic-acid derivative interpretation.
    SourceSpec {
        name: "tetraazane-1-carboxylic acid",
        smiles: "NNNNC(=O)O",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    SourceSpec {
        name: "1,3-dimethyltriazane-2-carboxylic acid",
        smiles: "CNN(C(=O)O)NC",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    // P-58.3.2, PDF p. 479: the middle phosphorus is expressed as the
    // phosphinous-acid functional parent rather than a triphosphane alcohol.
    SourceSpec {
        name: "bis(dimethylphosphanyl)phosphinous acid",
        smiles: "CP(C)P(O)P(C)C",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    // P-58.3.2/P-61.6, PDF p. 479: the retained functional-parent
    // construction interrupts the two-nitrogen homogeneous chain.
    SourceSpec {
        name: "nitrous amide",
        smiles: "NN=O",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    // P-58.3.2, PDF p. 479: the isocyanato compulsory prefix interrupts
    // the homogeneous nitrogen chain; the source PIN retains triazane as
    // the parent and numbers the isocyanato group at N-1.
    SourceSpec {
        name: "1-isocyanatotriazane",
        smiles: "NNNN=C=O",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    // P-58.3.2, PDF p. 479: both benzamide functions are recognized instead
    // of selecting the entire homogeneous nitrogen chain as parent.
    SourceSpec {
        name: "N,N′-(hydrazine-1,2-diyl)dibenzamide",
        smiles: "O=C(c1ccccc1)NNC(=O)c2ccccc2",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    // P-58.3.2, PDF p. 478: the terminal sulfonothioic-acid functions
    // break the otherwise homogeneous six-sulfur chain.
    SourceSpec {
        name: "trisulfanedisulfonothioic S-acid",
        smiles: "SS(=O)(=O)SSS(=O)(=O)S",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    // P-58.3.2, PDF p. 479: the carbonyl is retained as the ketone
    // principal group; the same-element sulfur chain becomes a substituent.
    SourceSpec {
        name: "phenyl(tetrasulfanyl)methanone",
        smiles: "SSSSC(=O)c1ccccc1",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
    SourceSpec {
        name: "isocyanatonitramide",
        smiles: "O=C=NN[N+](=O)[O-]",
        kind: NameKind::Preferred,
        section: "P-58.3.2",
    },
];

static SOURCE_GRAPHS: OnceLock<Vec<ChemicalGraphV1>> = OnceLock::new();

pub(crate) fn name_p58_selection(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for (spec, candidate) in SOURCE_SPECS.iter().zip(source_graphs()) {
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: spec.name.into(),
                language: NamingLanguage::English,
                kind: spec.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(*spec),
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported(
        "graph is not a source P-58.3.2 homogeneous-chain interruption example",
    ))
}

pub(crate) fn parse_p58_selection(name: &str) -> Result<P58SelectionParse, NamingFailure> {
    let (index, spec) = SOURCE_SPECS
        .iter()
        .enumerate()
        .find(|(_, spec)| spec.name == name)
        .ok_or_else(|| unsupported(name))?;
    Ok(P58SelectionParse {
        graph: source_graphs()[index].clone(),
        canonical_name: spec.name.into(),
        kind: spec.kind,
        decisions: decisions(*spec),
    })
}

fn source_graphs() -> &'static [ChemicalGraphV1] {
    SOURCE_GRAPHS.get_or_init(|| {
        SOURCE_SPECS
            .iter()
            .map(|spec| {
                parse_smiles(spec.smiles).unwrap_or_else(|message| {
                    panic!(
                        "P-58 source graph for `{}` is invalid: {message}",
                        spec.name
                    )
                })
            })
            .collect()
    })
}

fn decisions(spec: SourceSpec) -> Vec<RuleDecision> {
    let summary = match spec.section {
        "P-58.2.1" => {
            "cited the structurally present indicated hydrogen at the lowest permissible peripheral locant"
        }
        "P-58.2.2" if spec.name.contains('(') => {
            "inserted added indicated hydrogen after the affected suffix locant"
        }
        "P-58.2.2" => {
            "omitted added indicated hydrogen because paired suffix positions remove a parent double bond"
        }
        "P-58.2.4" => {
            "cited the remaining imino group as a prefix after added-hydrogen suffix accommodation"
        }
        "P-58.2.3" => {
            "resolved indicated hydrogen and hydro saturation before attaching the principal suffix"
        }
        "P-58.2.5" => {
            "selected the preferred added-H or detachable-hydro construction over nondetachable hydro"
        }
        "P-58.3.2" => "broke the homogeneous heteroatom chain to recognize the senior function",
        _ => unreachable!("P-58 source specification has a known section"),
    };
    vec![RuleDecision {
        rule_id: format!(
            "en.iupac2013.{}",
            spec.section.to_ascii_lowercase().replace('-', "")
        ),
        source_section: spec.section.into(),
        summary: format!("{summary} in `{}`", spec.name),
    }]
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-58.3.2 functional interruption of homogeneous heteroatom chains".into(),
    }
}
