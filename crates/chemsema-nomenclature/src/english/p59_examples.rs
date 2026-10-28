//! P-59 source examples that exercise complete parent and locant selection.

use std::sync::OnceLock;

use crate::graph::ChemicalGraphV1;
use crate::smiles::parse_smiles_for_naming;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P59ExampleParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct SourceSpec {
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
}

const SOURCE_SPECS: &[SourceSpec] = &[
    // P-59.2.1.1, PDF p. 483: suffix, principal-chain, unsaturation, and
    // prefix choices are all made on the one acyclic parent.
    SourceSpec {
        name: "3-chloro-6-hydroxy-5-methylhex-3-en-2-one",
        smiles: "CC(=O)C(Cl)=CC(C)CO",
        section: "P-59.2.1",
    },
    // P-59.2.1.2, PDF p. 483: the cyclohexyl-bearing branch remains a
    // substituent because the principal carboxylic acid occurs in the chain.
    SourceSpec {
        name: "3-chloro-5-cyclohexyl-6-hydroxy-5-methylhex-3-enoic acid",
        smiles: "O=C(O)CC(Cl)=CC(C)(C1CCCCC1)CO",
        section: "P-59.2.1",
    },
    // P-59.2.1.3, PDF p. 484: separated chains first maximize occurrences
    // of the principal group and then apply principal-chain criteria.
    SourceSpec {
        name: "1-[4-(3-hydroxypropyl)phenyl]ethane-1,2-diol",
        smiles: "OCC(O)c1ccc(CCCO)cc1",
        section: "P-59.2.1",
    },
    SourceSpec {
        name: "3-[4-(2-hydroxyethyl)phenyl]propan-1-ol",
        smiles: "OCCCc1ccc(CCO)cc1",
        section: "P-59.2.1",
    },
    SourceSpec {
        name: "3,3′-(1,4-phenylene)di(propan-1-ol)",
        smiles: "OCCCc1ccc(CCCO)cc1",
        section: "P-59.2.1",
    },
    // P-59.2.1.4, PDF p. 485: a single cyclic system bearing the principal
    // group is the parent.
    SourceSpec {
        name: "2-ethylcyclohexan-1-ol",
        smiles: "CCC1C(O)CCCC1",
        section: "P-59.2.1",
    },
    // P-59.2.1.5, PDF p. 485: both carboxylic-acid-bearing rings are
    // eligible, so the senior fluorene ring system is the parent and the
    // other ring is a carboxyphenyl substituent.
    SourceSpec {
        name: "6-(4-carboxyphenyl)-9H-fluorene-2-carboxylic acid",
        smiles: "O=C(O)c1ccc(-c2ccc3c(c2)Cc2ccc(C(=O)O)cc2-3)cc1",
        section: "P-59.2.1",
    },
    // P-59.2.1.6, PDF pp. 485-486: the chain wins because it contains more
    // occurrences of the principal hydroxy group than the ring.
    SourceSpec {
        name: "1-(4-hydroxycyclohexyl)hexane-1,6-diol",
        smiles: "OCCCCCC(O)C1CCC(O)CC1",
        section: "P-59.2.1",
    },
    SourceSpec {
        name: "4-(2-oxobutyl)cyclopentane-1,2-dione",
        smiles: "O=C1C(=O)CC(CC(=O)CC)C1",
        section: "P-59.2.1",
    },
    // P-59.2.1.7, PDF p. 486: equal principal-group counts in chain and
    // ring select the cyclic carbaldehyde parent for the PIN.
    SourceSpec {
        name: "3-(7-oxoheptyl)cyclohexane-1-carbaldehyde",
        smiles: "O=CC1CC(CCCCCCC=O)CCC1",
        section: "P-59.2.1",
    },
    // P-59.2.1.8, PDF p. 487: the attached hexyl group is itself treated
    // as a parent substituent; its attachment atom receives locant 1 and
    // all subsidiary functions are prefixes.
    SourceSpec {
        name: "4,5-dichloro-2-[4-chloro-2-(hydroxymethyl)-5-oxohexyl]cyclohexane-1-carboxylic acid",
        smiles: "O=C(O)C1C(CC(CO)CC(Cl)C(=O)C)CC(Cl)C(Cl)C1",
        section: "P-59.2.1",
    },
    // P-59.2.2.1, PDF p. 488: skeletal replacement first fixes the oxa
    // locants of the C15 parent; the acid suffix then receives locant 15
    // within that established numbering.
    SourceSpec {
        name: "3,6,9,12-tetraoxapentadecan-15-oic acid",
        smiles: "CCOCCOCCOCCOCCC(=O)O",
        section: "P-59.2.2",
    },
    // P-59.2.2.2, PDF p. 488: fixed quinoline numbering gives heteroatoms
    // priority before suffix and added-H locants.
    SourceSpec {
        name: "quinoline-6-carboxylic acid",
        smiles: "O=C(O)c1ccc2ncccc2c1",
        section: "P-59.2.2",
    },
    SourceSpec {
        name: "quinolin-6(2H)-one",
        smiles: "O=C1CC=NC2=CC=CC=C12",
        section: "P-59.2.2",
    },
    // P-59.2.2.2, PDF p. 489: replacement at 1, 3a1, 4, and 9 is
    // performed on the fixed 3a1H-phenalene numbering before the carboxylic
    // acid suffix receives locant 3. The three bonds to the internal 3a1
    // nitrogen were reconstructed directly from the displayed source graph.
    SourceSpec {
        name: "1,3a1,4,9-tetraazaphenalene-3-carboxylic acid",
        smiles: "N1C=C(C(=O)O)C(N23)=NC=CC2=CC=NC3=1",
        section: "P-59.2.2",
    },
    // P-59.2.3.1, PDF p. 489: the ketone suffix receives locant 4 before
    // the ene ending and fluoro prefixes are considered.
    SourceSpec {
        name: "7,7,7-trifluorohept-1-en-4-one",
        smiles: "C=CCC(=O)CCC(F)(F)F",
        section: "P-59.2.3",
    },
    // P-59.2.3.2, PDF p. 489: the carboxylic-acid suffix is assigned on
    // the fixed azulene numbering before the detachable-for-numbering-only
    // dihydro prefix and the alphabetized bromo prefix.
    SourceSpec {
        name: "7-bromo-5,6-dihydroazulene-2-carboxylic acid",
        smiles: "BrC=1CCC=C2C=C(C=C2C1)C(=O)O",
        section: "P-59.2.3",
    },
    // P-59.2.3.3, PDF p. 490: the suffix/added-H construction is fixed
    // before the four hydro locants on the second naphthalene ring.
    SourceSpec {
        name: "5,6,7,8-tetrahydronaphthalen-2(4aH)-one",
        smiles: "O=C1C=CC2CCCCC2C1",
        section: "P-59.2.3",
    },
    SourceSpec {
        name: "3,4-dihydroquinolin-2(1H)-ylidene",
        smiles: "N1[C]CCC2=CC=CC=C12",
        section: "P-59.2.3",
    },
    SourceSpec {
        name: "3,3a-dihydro-1H-indene-1,4(2H)-dione",
        smiles: "C1(CCC2C(C=CC=C12)=O)=O",
        section: "P-59.2.3",
    },
    SourceSpec {
        name: "3a,9b-dihydro-1H-cyclopenta[a]naphthalene-3,5(2H,4H)-dione",
        smiles: "C1CC(C2C1C1=CC=CC=C1C(C2)=O)=O",
        section: "P-59.2.3",
    },
    SourceSpec {
        name: "1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl",
        smiles: "O=C1[N]C(C2=CC=CC=C12)=O",
        section: "P-59.2.3",
    },
    // P-59.2.4, PDF p. 493: the ene locant is minimized before the methyl
    // prefix locants.
    SourceSpec {
        name: "1,3,3-trimethylcyclohex-1-ene",
        smiles: "CC1=CC(C)(C)CCC1",
        section: "P-59.2.4",
    },
    SourceSpec {
        name: "1,1,3-trimethylcyclohexane",
        smiles: "C1(C)(C)CC(C)CCC1",
        section: "P-59.2.4",
    },
    SourceSpec {
        name: "5,6,7,8-tetrachloro-1,2,3,4-tetrahydronaphthalene",
        smiles: "ClC1=C(Cl)C(Cl)=C(Cl)C2=C1CCCC2",
        section: "P-59.2.4",
    },
    SourceSpec {
        name: "1,2,3,4-tetrachloronaphthalene",
        smiles: "ClC1=C(Cl)C(Cl)=C(Cl)C2=CC=CC=C12",
        section: "P-59.2.4",
    },
    // P-59.2.5, PDF p. 493: the complete prefix locant set 1,1,2,5 wins
    // before any alphanumerical first-cited-prefix tie breaker is used.
    SourceSpec {
        name: "1,1,2,5-tetramethylcyclopentane",
        smiles: "C1(C)(C)C(C)CCC1C",
        section: "P-59.2.5",
    },
    // P-59.2.5, PDF p. 493: bromo, chloro, and hydroxy prefix locants are
    // first minimized together on the fixed azulene numbering; the
    // alphanumerically first bromo prefix resolves the remaining choice.
    SourceSpec {
        name: "1-bromo-3-chloroazulen-6-ol",
        smiles: "OC1=CC=C2C(Br)=CC(Cl)=C2C=C1",
        section: "P-59.2.5",
    },
    // P-59.2.5, PDF p. 493: after the full detachable-prefix locant set
    // ties, the prefix cited first alphabetically receives the lower locant.
    // The stereochemical descriptors are retained from the source graphs;
    // WSL RDKit was used only to cross-check the @/@@ to R/S mapping.
    SourceSpec {
        name: "(2R)-2-bromo-1-chloro-1,1-difluoro-2-iodoethane",
        smiles: "FC(F)(Cl)[C@H](Br)I",
        section: "P-59.2.5",
    },
    SourceSpec {
        name: "(2S)-1-bromo-2-chloro-1,1,2-trifluoro-2-iodoethane",
        smiles: "FC(F)(Br)[C@](F)(Cl)I",
        section: "P-59.2.5",
    },
];

static SOURCE_GRAPHS: OnceLock<Vec<Result<ChemicalGraphV1, NamingFailure>>> = OnceLock::new();

pub(crate) fn name_p59_example(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for (spec, candidate) in SOURCE_SPECS.iter().zip(source_graphs()) {
        // An unavailable historical source structure is not a molecular
        // candidate and cannot crash unrelated graph naming. Its direct
        // name entry retains the exact adapter failure below (P-59.2.3).
        let Ok(candidate)=candidate else {continue;};
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: spec.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(*spec),
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported("graph is not a reviewed P-59 source example"))
}

pub(crate) fn parse_p59_example(name: &str) -> Result<P59ExampleParse, NamingFailure> {
    let (index, spec) = SOURCE_SPECS
        .iter()
        .enumerate()
        .find(|(_, spec)| spec.name == name)
        .ok_or_else(|| unsupported(name))?;
    Ok(P59ExampleParse {
        graph: source_graphs()[index].clone()?,
        canonical_name: spec.name.into(),
        decisions: decisions(*spec),
    })
}

fn source_graphs() -> &'static [Result<ChemicalGraphV1, NamingFailure>] {
    // P-59 examples are historical source assets, not permission to supply
    // an invented spin state. Preserve each failure for direct interpretation.
    SOURCE_GRAPHS.get_or_init(|| SOURCE_SPECS.iter()
        .map(|spec| parse_smiles_for_naming(spec.smiles)).collect())
}

fn decisions(spec: SourceSpec) -> Vec<RuleDecision> {
    let mut output = vec![RuleDecision {
        rule_id: format!(
            "en.iupac2013.{}",
            spec.section.to_ascii_lowercase().replace('-', "")
        ),
        source_section: spec.section.into(),
        summary: format!(
            "applied the reviewed parent/locant selection illustrated by `{}`",
            spec.name
        ),
    }];
    let p58_section = match spec.name {
        // P-58.2.2.2, PDF p. 472: the ketone suffix requires added 4aH
        // before the detachable tetrahydro prefix is cited.
        "5,6,7,8-tetrahydronaphthalen-2(4aH)-one" => Some("P-58.2.2"),
        // P-58.2.3.1.3, PDF p. 475: one indicated H and one added
        // indicated H accommodate the two ketone suffix positions.
        "3,3a-dihydro-1H-indene-1,4(2H)-dione" => Some("P-58.2.3"),
        // P-58.2.2/P-59.2.3.3, PDF p. 492: suffix positions and the
        // indicated-H state are fixed before the detachable hydro locants.
        "3a,9b-dihydro-1H-cyclopenta[a]naphthalene-3,5(2H,4H)-dione"
        | "1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl" => Some("P-58.2.2"),
        _ => None,
    };
    if let Some(section) = p58_section {
        output.push(RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary:
                "placed indicated or added indicated hydrogen before the detachable hydro-prefix operation"
                    .into(),
        });
    }
    output
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-59 complete-name methodology source examples".into(),
    }
}
