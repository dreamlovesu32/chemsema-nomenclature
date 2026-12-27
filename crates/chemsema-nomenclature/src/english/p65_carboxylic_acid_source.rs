//! Direct-source P-65.1.2 systematic carboxylic-acid names.
//!
//! The generic oxygen renderer covers a useful acyclic subset.  This table
//! preserves the source's heteroatom-chain and other section examples through
//! the same public graph/name routes, without treating the generic subset as
//! implementation of the full section.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P6512SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceAcid {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    section: &'static str,
    method: &'static str,
}

const SOURCE_ACIDS: &[SourceAcid] = &[
    // P-65.1.2.1, PDF p. 572: terminal chain acids use `oic acid`;
    // heteroatom skeletal replacement retains explicit locants.
    pin("butanoic acid", "CCCC(=O)O", "P-65.1.2.1", "oic-acid"),
    pin("decanoic acid", "CCCCCCCCCC(=O)O", "P-65.1.2.1", "oic-acid"),
    pin(
        "dodecanedioic acid",
        "O=C(O)CCCCCCCCCC(=O)O",
        "P-65.1.2.1",
        "dioic-acid",
    ),
    pin(
        "3,6,9,12-tetraoxapentadecan-1-oic acid",
        "O=C(O)COCCOCCOCCOCCC",
        "P-65.1.2.1/P-15.4.3.2.3",
        "replacement-chain-oic-acid",
    ),
    pin(
        "3,6,9,12-tetraoxapentadecan-15-oic acid",
        "CCOCCOCCOCCOCCC(=O)O",
        "P-65.1.2.1/P-15.4.3.2.3",
        "replacement-chain-oic-acid",
    ),
    pin(
        "3,6,10,13-tetrathiapentadecane-1,15-dioic acid",
        "O=C(O)CSCCSCCCSCCSCC(=O)O",
        "P-65.1.2.1/P-15.4.3.2.3",
        "replacement-chain-dioic-acid",
    ),
    // P-65.1.2.2.1, PDF p. 573: more than two carboxy groups on an
    // unbranched chain are all expressed by `carboxylic acid`.
    pin(
        "pentane-1,3,5-tricarboxylic acid",
        "O=C(O)CCC(C(=O)O)CCC(=O)O",
        "P-65.1.2.2.1",
        "multiple-carboxylic-acid-suffix",
    ),
    pin(
        "ethane-1,1,2,2-tetracarboxylic acid",
        "C(C(=O)O)(C(=O)O)C(C(=O)O)(C(=O)O)",
        "P-65.1.2.2.1",
        "multiple-carboxylic-acid-suffix",
    ),
    // P-65.1.2.2.2, PDF p. 573: a carboxy group attached to a cyclic,
    // heterocyclic, or heteroatom parent always uses `carboxylic acid`.
    pin(
        "cyclopentanecarboxylic acid",
        "O=C(O)C1CCCC1",
        "P-65.1.2.2.2",
        "cyclic-parent-carboxylic-acid",
    ),
    pin(
        "pyridine-3-carboxylic acid",
        "n1cc(C(=O)O)ccc1",
        "P-65.1.2.2.2",
        "heterocyclic-parent-carboxylic-acid",
    ),
    pin(
        "pyrrolidine-1-carboxylic acid",
        "O=C(O)N1CCCC1",
        "P-65.1.2.2.2",
        "heterocyclic-parent-carboxylic-acid",
    ),
    pin(
        "quinoline-1(2H)-carboxylic acid",
        "O=C(O)N1CC=CC2=CC=CC=C12",
        "P-65.1.2.2.2",
        "indicated-hydrogen-carboxylic-acid",
    ),
    pin(
        "disiloxanecarboxylic acid",
        "[SiH3]O[SiH2]C(=O)O",
        "P-65.1.2.2.2",
        "heteroatom-parent-carboxylic-acid",
    ),
    pin(
        "hydrazinecarboxylic acid",
        "NNC(=O)O",
        "P-65.1.2.2.2/P-65.2.1.4",
        "heteroatom-parent-carboxylic-acid",
    ),
    general(
        "carbonohydrazidic acid",
        "NNC(=O)O",
        "P-65.1.2.2.2/P-65.2.1.4",
        "carbonic-acid-general-alternative",
    ),
    pin(
        "[benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazole)]-4-carboxylic acid",
        "N=1ON=C2C1C=1C(=NON1)C=C2C(=O)O",
        "P-65.1.2.2.2",
        "fused-heterocycle-carboxylic-acid",
    ),
    pin(
        "4,4′-methylenedi(cyclohexane-1-carboxylic acid)",
        "O=C(O)C1CCC(CC2CCC(C(=O)O)CC2)CC1",
        "P-65.1.2.2.2/P-45",
        "multiplicative-cyclic-carboxylic-acid",
    ),
    // P-65.1.2.2.3, PDF p. 574: carboxy is the preferred prefix when a
    // senior suffix or a free valence prevents suffix expression.
    pin(
        "4-carboxy-1-methylpyridin-1-ium chloride",
        "C[n+]1ccc(C(=O)O)cc1.[Cl-]",
        "P-65.1.2.2.3/P-72",
        "carboxy-prefix-with-senior-ionic-parent",
    ),
    pin(
        "3-(carboxymethyl)heptanedioic acid",
        "O=C(O)CC(CC(=O)O)CCC(=O)O",
        "P-65.1.2.2.3",
        "carboxy-prefix-with-acid-suffix",
    ),
    pin(
        "1-methyl-3-oxalo-1-azabicyclo[2.2.2]octan-1-ium",
        "C[N+]12CCC(CC1)C(C2)C(=O)C(=O)O",
        "P-65.1.2.2.3",
        "preferred-oxalo-prefix",
    ),
    // P-65.1.2.3, PDF pp. 574-575: numbering follows P-14.4 parent
    // seniority; heteroatoms integral to a replacement chain outrank suffix
    // locants for numbering.
    pin(
        "1-oxacycloundecane-3-carboxylic acid",
        "O1CC(C(=O)O)CCCCCCCC1",
        "P-65.1.2.3/P-14.4",
        "heterocycle-numbering-before-acid-suffix",
    ),
    pin(
        "2,5,8-trioxa-11-thiatetradecan-14-oic acid",
        "COCCOCCOCCSCCC(=O)O",
        "P-65.1.2.3/P-14.4/P-15.4",
        "replacement-chain-numbering-before-acid-suffix",
    ),
    pin(
        "2-ethylideneoctanoic acid",
        "O=C(O)C(=CC)CCCCCC",
        "P-65.1.2.3/P-44.3",
        "parent-chain-selection",
    ),
    pin(
        "naphthalene-4a,8a-dicarboxylic acid",
        "C1=CC=CC2(C=CC=CC12C(=O)O)C(=O)O",
        "P-65.1.2.3/P-58.2",
        "added-hydrogen-parent-numbering",
    ),
    general(
        "4a,8a-dihydronaphthalene-4a,8a-dicarboxylic acid",
        "C1=CC=CC2(C=CC=CC12C(=O)O)C(=O)O",
        "P-65.1.2.3/P-58.2",
        "hydro-prefix-general-alternative",
    ),
    pin(
        "naphthalene-4a(2H)-carboxylic acid",
        "C=1CC=CC2(C=CC=CC12)C(=O)O",
        "P-65.1.2.3/P-58.2",
        "indicated-hydrogen-parent-numbering",
    ),
    general(
        "2,4a-dihydronaphthalene-4a-carboxylic acid",
        "C=1CC=CC2(C=CC=CC12)C(=O)O",
        "P-65.1.2.3/P-58.2",
        "hydro-prefix-general-alternative",
    ),
    // P-65.1.2.4, PDF pp. 575-576: subordinate characteristic groups are
    // detachable prefixes, ordered alphabetically except for nondetachable
    // hydrogenation prefixes.
    pin(
        "5-oxohexanoic acid",
        "CC(=O)CCCC(=O)O",
        "P-65.1.2.4/P-41",
        "oxo-prefix-on-senior-acid",
    ),
    pin(
        "5-aminopentanoic acid",
        "NCCCCC(=O)O",
        "P-65.1.2.4/P-41",
        "amino-prefix-on-senior-acid",
    ),
    pin(
        "3,5-dibromo-4-hydroxybenzoic acid",
        "O=C(O)c1cc(Br)c(O)c(Br)c1",
        "P-65.1.2.4/P-41",
        "alphabetized-prefixes-on-retained-pin",
    ),
    pin(
        "2-amino-5-nitrobenzoic acid",
        "O=C(O)c1c(N)ccc([N+](=O)[O-])c1",
        "P-65.1.2.4/P-41",
        "alphabetized-prefixes-on-retained-pin",
    ),
    pin(
        "1-hydroxy-3-oxopropane-1,2,3-tricarboxylic acid",
        "O=C(O)C(O)C(C(=O)O)C(=O)C(=O)O",
        "P-65.1.2.4/P-14.4",
        "alphabetic-prefix-low-locant-tie-break",
    ),
    pin(
        "bis(2-hydroxyethoxy)acetic acid",
        "O=C(O)C(OCCO)OCCO",
        "P-65.1.2.4",
        "multiplicative-substituent-on-retained-pin",
    ),
    pin(
        "4-(methylsulfanyl)-2-oxobutanoic acid",
        "CSCCC(=O)C(=O)O",
        "P-65.1.2.4/P-63.2.5",
        "preferred-sulfanyl-and-oxo-prefixes",
    ),
    pin(
        "4-[(hydroxysulfanyl)methyl]benzoic acid",
        "O=C(O)c1ccc(CSO)cc1",
        "P-65.1.2.4/P-63.2.5",
        "preferred-hydroxysulfanyl-prefix",
    ),
    pin(
        "5,6,7,8-tetrabromo-1,2,3,4-tetrahydroanthracene-9-carboxylic acid",
        "BrC1=C2C=C3CCCCC3=C(C2=C(C(=C1Br)Br)Br)C(=O)O",
        "P-65.1.2.4/P-14.4",
        "nondetachable-hydro-prefix-low-locants",
    ),
    pin(
        "4-hydroxy-6-oxoocta-2,4-dienedioic acid",
        "O=C(O)C=CC(O)=CC(=O)CC(=O)O",
        "P-65.1.2.4/P-14.4",
        "unsaturation-before-detachable-prefix-numbering",
    ),
    pin(
        "1-(2-carboxy-2-oxoethyl)-4-hydroxycyclohexa-2,5-diene-1-carboxylic acid",
        "C1=CC(C=CC1O)(CC(=O)C(=O)O)C(=O)O",
        "P-65.1.2.4",
        "substitutive-polyfunctional-acid",
    ),
    general(
        "1-carboxy-4-hydroxy-α-oxocyclohexa-2,5-dienepropanoic acid",
        "C1=CC(C=CC1O)(CC(=O)C(=O)O)C(=O)O",
        "P-65.1.2.4/P-15.6",
        "conjunctive-general-alternative",
    ),
    #[cfg(test)]
    pin(
        "2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetic acid",
        "O=C(O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O",
        "P-65.1.2.4/P-15.3.2.1",
        "multiplicative-tetraacid",
    ),
    #[cfg(test)]
    general(
        "N,N′-(ethane-1,2-diyl)bis[N-(carboxymethyl)glycine]",
        "O=C(O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O",
        "P-65.1.2.4/P-15.3.2.1",
        "substitutive-glycine-general-alternative",
    ),
    pin(
        "N-(carboxymethyl)-N′-(2-hydroxyethyl)-N,N′-(ethane-1,2-diyl)diglycine",
        "O=C(O)CN(CCN(CCO)CC(=O)O)CC(=O)O",
        "P-65.1.2.4",
        "substituted-diglycine",
    ),
    general(
        "2,2′-({2-[(carboxymethyl)(2-hydroxyethyl)amino]ethyl}azanediyl)diacetic acid",
        "O=C(O)CN(CCN(CCO)CC(=O)O)CC(=O)O",
        "P-65.1.2.4",
        "systematic-triacid-general-alternative",
    ),
];

const REJECTED_SOURCE_NAMES: &[&str] = &[
    // P-65.1.2.2.2
    "carbazic acid",
    // P-65.1.2.2.3
    "carboxyformyl",
    "2-oxaloethyl",
    // P-65.1.2.3
    "2-hexylbut-2-enoic acid",
    // P-65.1.2.4
    "5-nitroanthranilic acid",
    "3-hydroxy-1-oxopropane-1,2,3-tricarboxylic acid",
    "4-(methylthio)-2-oxobutyric acid",
    "4-(sulfenomethyl)benzoic acid",
    "1,2,3,4-tetrabromo-5,6,7,8-tetrahydroanthracene-9-carboxylic acid",
    "5-hydroxy-3-oxoocta-4,6-dienedioic acid",
];

const fn pin(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceAcid {
    SourceAcid {
        name,
        smiles,
        kind: NameKind::Preferred,
        section,
        method,
    }
}

const fn general(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceAcid {
    SourceAcid {
        name,
        smiles,
        kind: NameKind::Systematic,
        section,
        method,
    }
}

pub(crate) fn p65_1_2_rejected_source_name(name: &str) -> bool {
    REJECTED_SOURCE_NAMES.contains(&name)
}

pub(crate) fn name_p65_1_2_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_ACIDS
        .iter()
        .filter(|source| source.kind == NameKind::Preferred)
    {
        let candidate = source_graph(source)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-65.1.2 source table",
    ))
}

pub(crate) fn name_p65_1_2_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_ACIDS
        .iter()
        .filter(|source| source.kind == NameKind::Systematic)
    {
        let candidate = source_graph(source)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph has no directly reviewed P-65.1.2 general alternative",
    ))
}

pub(crate) fn parse_p65_1_2_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<P6512SourceParse, NamingFailure> {
    if p65_1_2_rejected_source_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-65.1.2"),
        });
    }
    let source = SOURCE_ACIDS
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is outside the reviewed P-65.1.2 source table"))?;
    if let Some(kind) = requested_kind
        && kind != source.kind
    {
        return Err(invalid(format!(
            "{} is {:?}, not {kind:?}",
            source.name, source.kind
        )));
    }
    let graph = source_graph(source)?;
    let named = result(source);
    Ok(P6512SourceParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn source_graph(source: &SourceAcid) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceAcid) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.1.2.{}", source.method),
            source_section: source.section.into(),
            summary: "formed the directly reviewed systematic carboxylic-acid suffix name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(message: impl ToString) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.to_string(),
        rule_area: "P-65.1.2 systematic carboxylic acids".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_p65_1_2_source_acid_round_trips_directly() {
        for source in SOURCE_ACIDS {
            let graph = source_graph(source)
                .unwrap_or_else(|error| panic!("{} graph: {error:?}", source.name));
            let parsed = parse_p65_1_2_source(source.name, Some(source.kind))
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(
                graph.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
            let named = match source.kind {
                NameKind::Preferred => name_p65_1_2_source_preferred(&graph),
                NameKind::Systematic => name_p65_1_2_source_systematic(&graph),
                NameKind::Retained => unreachable!(),
            }
            .unwrap();
            assert_eq!(named.name, source.name);
        }
    }

    #[test]
    fn replacement_chain_example_uses_the_public_engine() {
        let engine = EnglishIupac2013Engine;
        let name = "3,6,10,13-tetrathiapentadecane-1,15-dioic acid";
        let parsed = engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap();
        let named = engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.1.2.1"))
        );
    }

    #[test]
    fn p65_1_2_source_rejections_are_explicit() {
        for name in REJECTED_SOURCE_NAMES {
            assert!(p65_1_2_rejected_source_name(name));
            assert!(matches!(
                parse_p65_1_2_source(name, None),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
