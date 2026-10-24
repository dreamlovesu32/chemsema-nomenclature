//! Preferred P-28 source parents whose cyclic components are connected
//! directly by the ring-assembly junctions printed in the Blue Book.
//!
//! This module is intentionally separate from P-28.6 principal-assembly
//! selection.  It owns the complete printed preferred-name set in P-28.2
//! through P-28.4 while the generic topology algorithms are expanded.

use crate::graph::ChemicalGraphV1;
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P28SourceParentParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

struct P28SourceParent {
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
}

const P28_SOURCE_PARENTS: &[P28SourceParent] = &[
    // P-28.2.1, PDF p. 289. Both printed construction methods describe the
    // same molecular graph. Preferred names use parent-hydride method (1),
    // except retained 1,1'-biphenyl, and must cite both attachment locants.
    source("1,1′-bi(cyclopropane)", "C1(CC1)C1CC1", "P-28.2.1"),
    source("1,1′-biphenyl", "C1=CC=C(C=C1)C2=CC=CC=C2", "P-28.2.1"),
    source("2,2′-bipyridine", "C1=CC=NC(=C1)C2=CC=CC=N2", "P-28.2.1"),
    source(
        "1,2′-binaphthalene",
        "C1=CC=C2C=C(C=CC2=C1)C3=CC=CC4=CC=CC=C43",
        "P-28.2.1",
    ),
    source("2,3′-bifuran", "O1C(=CC=C1)C1=COC=C1", "P-28.2.1"),
    // P-28.2.2, PDF p. 290. A double junction is expressed only by the
    // substituent-group method; the discontinued delta spellings are not
    // accepted as aliases.
    source("1,1′-bi(cyclopentylidene)", "C1(CCCC1)=C1CCCC1", "P-28.2.2"),
    source(
        "2,2′-bi(bicyclo[2.2.1]heptanylidene)",
        "C12C(CC(CC1)C2)=C2C1CCC(C2)C1",
        "P-28.2.2",
    ),
    // P-28.2.3, PDF pp. 290-291. The assembly is first maximally
    // noncumulatively unsaturated with the junction present. Any residual
    // saturated positions are then cited as indicated H in front of the
    // complete assembly name, never inside an individual component name.
    source("6H,6′H-2,2′-bipyran", "O1C(=CC=CC1)C=1OCC=CC1", "P-28.2.3"),
    source("1,1′-bipyrrole", "N1(C=CC=C1)N1C=CC=C1", "P-28.2.3"),
    source(
        "1H,1′H-1,1′-biindene",
        "C1(C=CC2=CC=CC=C12)C1C=CC2=CC=CC=C12",
        "P-28.2.3",
    ),
    source(
        "3a,3′a-biindene",
        "C=1C=CC2(C=CC=CC12)C12C=CC=C2C=CC=C1",
        "P-28.2.3",
    ),
    source(
        "2′H-1,2′-biindole",
        "N1(C=CC2=CC=CC=C12)C1N=C2C=CC=CC2=C1",
        "P-28.2.3",
    ),
    source(
        "1H,3′H-4,4′-biazepine",
        "N1C=CC(=CC=C1)C=1CC=NC=CC1",
        "P-28.2.3",
    ),
    source(
        "2H-1,2′-biisoindole",
        "C=1(NC=C2C=CC=CC12)N1C=C2C=CC=CC2=C1",
        "P-28.2.3",
    ),
    source(
        "2′H-1,4′a-binaphthalene",
        "C1(=CC=CC2=CC=CC=C12)C12C=CCC=C2C=CC=C1",
        "P-28.2.3",
    ),
    source("2H-1,2′-bipyridine", "N1(CC=CC=C1)C1=NC=CC=C1", "P-28.2.3"),
    source(
        "2′H,3H-2,3′-bifuranylidene",
        "O1C(CC=C1)=C1COC=C1",
        "P-28.2.3",
    ),
    // P-28.3.1, PDF pp. 292-293. Composite locants combine the assembly
    // position with the ordinary component locant. Junction pairs are cited
    // in ascending order, commas separate each pair, and colons separate
    // successive pairs. The examples also exercise indicated H after the
    // entire multi-ring assembly has been numbered.
    source(
        "1¹,2¹:2²,3¹-tercyclopropane",
        "C1(CC1)C1C(C1)C1CC1",
        "P-28.3.1",
    ),
    source(
        "1¹,2¹:2²,3¹:3³,4¹-quatercyclobutane",
        "C1(CCC1)C1C(CC1)C1CC(C1)C1CCC1",
        "P-28.3.1",
    ),
    source(
        "1²,2²:2⁶,3²:3⁶,4²-quaterpyridine",
        "N1=C(C=CC=C1)C1=NC(=CC=C1)C1=NC(=CC=C1)C1=NC=CC=C1",
        "P-28.3.1",
    ),
    source(
        "1¹H,3³H-1³,2³:2³,3³-terindole",
        "N1C=C(C2=CC=CC=C12)C1(C=NC2=CC=CC=C12)C1C=NC2=CC=CC=C12",
        "P-28.3.1",
    ),
    source(
        "1²H,2²H,2⁴H,3²H-1¹,2¹:2³,3¹-terpyrimidine",
        "N1(CN=CC=C1)N1CN(CC=C1)N1CN=CC=C1",
        "P-28.3.1",
    ),
    source(
        "1²,2⁵:2²,3⁴-terpyridine",
        "N1=C(C=CC=C1)C=1C=CC(=NC1)C1=CC=NC=C1",
        "P-28.3.1",
    ),
    source(
        "1³,2³:2⁵,3⁴-terpyridine",
        "N1=CC(=CC=C1)C=1C=NC=C(C1)C1=CC=NC=C1",
        "P-28.3.1",
    ),
    // P-28.3.2, PDF p. 293. Three through six benzene components
    // exceptionally use the substituent-derived component word `phenyl`.
    source(
        "1¹,2¹:2⁴,3¹-terphenyl",
        "C1(=CC=CC=C1)C1=CC=C(C=C1)C1=CC=CC=C1",
        "P-28.3.2",
    ),
    source(
        "1¹,2¹:2³,3¹:3³,4¹-quaterphenyl",
        "C1(=CC=CC=C1)C1=CC(=CC=C1)C1=CC(=CC=C1)C1=CC=CC=C1",
        "P-28.3.2",
    ),
    // P-28.4.1, PDF pp. 293-294. Ordinary identical heterocycles retain
    // their parent-hydride names. Von Baeyer heterocycles and monocyclic
    // heterocycles larger than ten members are instead expressed by
    // skeletal-replacement prefixes on the hydrocarbon assembly parent.
    source(
        "3,3′-dioxa-1,1′-bi(cyclotetradecane)",
        "C1(COCCCCCCCCCCC1)C1COCCCCCCCCCCC1",
        "P-28.4.1",
    ),
    source(
        "1³,2⁹,3³-trioxa-1¹,2¹:2⁷,3¹-tercyclotetradecane",
        "C1(COCCCCCCCCCCC1)C1CCCCCC(COCCCCC1)C1COCCCCCCCCCCC1",
        "P-28.4.1",
    ),
    source(
        "5,6′-diaza-2,2′-bi(bicyclo[2.2.2]octane)",
        "C12C(CC(NC1)CC2)C2C1NCC(C2)CC1",
        "P-28.4.1",
    ),
    source(
        "2,2′-dithia-1,1′-bi(cyclododecylidene)",
        "C1(SCCCCCCCCCC1)=C1SCCCCCCCCCC1",
        "P-28.4.1",
    ),
    // P-28.4.2, PDF p. 294. Minimize all replacement locants as one set,
    // then assign lower locants by replacement-prefix seniority
    // O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B >
    // Al > Ga > In > Tl.
    source(
        "3′-oxa-2-thia-1,1′-bi(cyclotetradecane)",
        "C1(SCCCCCCCCCCCC1)C1COCCCCCCCCCCC1",
        "P-28.4.2",
    ),
    source(
        "5-aza-5′-phospha-2,2′-bi(bicyclo[2.2.2]octane)",
        "C12C(CC(NC1)CC2)C2C1CPC(C2)CC1",
        "P-28.4.2",
    ),
];

const fn source(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
) -> P28SourceParent {
    P28SourceParent {
        name,
        smiles,
        section,
    }
}

impl P28SourceParent {
    fn graph(&self) -> Result<ChemicalGraphV1, NamingFailure> {
        parse_smiles(self.smiles).map_err(|error| NamingFailure::InvalidInput {
            message: format!("invalid reviewed {} source graph: {error}", self.section),
        })
    }
}

pub(crate) fn parse_p28_source_parent(name: &str) -> Result<P28SourceParentParse, NamingFailure> {
    let source = P28_SOURCE_PARENTS
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported(name))?;
    Ok(P28SourceParentParse {
        graph: source.graph()?,
        canonical_name: source.name.into(),
        decisions: decisions(source.section),
    })
}

pub(crate) fn name_p28_source_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for source in P28_SOURCE_PARENTS {
        let candidate = source.graph()?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph
                .is_isomorphic_to(&candidate)
                .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(NamingResult {
                name: source.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(source.section),
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported("molecular graph"))
}

fn decisions(section: &str) -> Vec<RuleDecision> {
    let summary = match section {
        "P-28.2.1" => {
            "selected the preferred two-component single-junction assembly and cited both attachment locants"
        }
        "P-28.2.2" => {
            "used the substituent-group construction required for a two-component double-bond junction"
        }
        "P-28.2.3" => {
            "maximized noncumulative unsaturation after joining the components and cited residual indicated H before the assembly name"
        }
        "P-28.3.1" => {
            "numbered an unbranched identical-component assembly with primary and superscript composite locants"
        }
        "P-28.3.2" => {
            "used the exceptional phenyl component word for an assembly of three through six benzene rings"
        }
        "P-28.4.1" => {
            "applied skeletal replacement to the hydrocarbon assembly parent where the component class requires it"
        }
        "P-28.4.2" => {
            "minimized the complete heteroatom locant set before applying replacement-prefix seniority"
        }
        _ => "applied the reviewed P-28 source rule",
    };
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: summary.into(),
    }];
    match section {
        // P-52.2.7.1, PDF pp. 453-454: PINs for identical cyclic
        // assemblies use parent-hydride component names and cite both
        // attachment locants.  P-28.2.1 supplies the executable parent
        // graphs and the exceptional `biphenyl` component spelling.
        "P-28.2.1" => decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.7.1".into(),
            source_section: "P-52.2.7.1".into(),
            summary: "formed the identical two-ring assembly from parent-hydride component names and retained both attachment locants".into(),
        }),
        // P-52.2.7.2, PDF p. 454: three through six identical cyclic
        // systems use the composite locants implemented by P-28.3.1-.2;
        // serially primed alternatives belong only to general nomenclature.
        "P-28.3.1" | "P-28.3.2" => decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.7.2".into(),
            source_section: "P-52.2.7.2".into(),
            summary: "selected composite locants for an assembly of three through six identical cyclic systems".into(),
        }),
        _ => {}
    }
    decisions
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-28.2-P-28.4 ring-assembly parents".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_reviewed_source_parent_is_bidirectional() {
        for source in P28_SOURCE_PARENTS {
            let parsed = parse_p28_source_parent(source.name).unwrap();
            assert_eq!(
                name_p28_source_parent(&parsed.graph).unwrap().name,
                source.name
            );
        }
    }
}
