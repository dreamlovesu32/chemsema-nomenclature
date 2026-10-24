//! Directly reviewed P-61.3.1 standard-valence halogen source examples.
//!
//! The generic haloalkane renderer remains useful for open-ended simple
//! chains.  This module supplies the source structures that require another
//! parent system (multiplicative, ring/chain, skeletal replacement, or
//! fullerene nomenclature) and preserves the displayed general alternatives.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: &'static str,
}

const FULLERENE_CF3: &str = "1-(trifluoromethyl)-1,9-dihydro(C60-Ih)[5,6]fullerene";
const FULLERENE_F4: &str = "1,9,52,60-tetrafluoro-1,9,52,60-tetrahydro(C60-Ih)[5,6]fullerene";
const FULLERENE_F4_GENERAL: &str = "(C60-Ih)[5,6]fullerene-1,9,52,60-tetrayl tetrafluoride";

const SOURCE_NAMES: &[SourceName] = &[
    // P-61.3.1, PDF pp. 500-501: substitutive nomenclature supplies the
    // PIN; the retained-parent and functional-class spellings are general.
    pin("iodomethane", "CI", "simple-haloalkane-pin"),
    general("methyl iodide", "CI", "functional-class-general"),
    pin("(bromomethyl)benzene", "BrCc1ccccc1", "benzene-parent-pin"),
    general("α-bromotoluene", "BrCc1ccccc1", "retained-parent-general"),
    general("benzyl bromide", "BrCc1ccccc1", "functional-class-general"),
    pin(
        "2-chloro-2-methylpropane",
        "CC(C)(C)Cl",
        "branched-haloalkane-pin",
    ),
    general(
        "tert-butyl chloride",
        "CC(C)(C)Cl",
        "functional-class-general",
    ),
    pin("1,2-dibromoethane", "BrCCBr", "dihaloalkane-pin"),
    general("ethylene dibromide", "BrCCBr", "functional-class-general"),
    // P-61.3.1, PDF p. 501: ring parent and multiplicative constructions.
    pin(
        "1,4-bis(2-chloropropan-2-yl)benzene",
        "ClC(C)(C)c1ccc(C(C)(C)Cl)cc1",
        "ring-parent-substitutive",
    ),
    general(
        "1,4-bis(1-chloro-1-methylethyl)benzene",
        "ClC(C)(C)c1ccc(C(C)(C)Cl)cc1",
        "general-substituent-prefix",
    ),
    pin(
        "1,1′-(1,2-dibromoethane-1,2-diyl)dibenzene",
        "BrC(c1ccccc1)C(Br)c1ccccc1",
        "multiplicative-pin",
    ),
    general(
        "1,2-dibromo-1,2-diphenylethane",
        "BrC(c1ccccc1)C(Br)c1ccccc1",
        "substitutive-general",
    ),
    pin(
        "1,1,1,2,2,3,3,4,4,5,5,6,6,7,8,8,9,9,10,10,11,11,12,12,12-pentacosafluoro-7-(1,1,1,3,3,3-hexafluoro-2-methylpropan-2-yl)dodecane",
        "C(F)(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(C(C)(C(F)(F)F)C(F)(F)F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
        "complex-perfluoro-pin",
    ),
    general(
        "1,1,1,2,2,3,3,4,4,5,5,6,6,7,8,8,9,9,10,10,11,11,12,12,12-pentacosafluoro-7-[2,2,2-trifluoro-1-methyl-1-(trifluoromethyl)ethyl]dodecane",
        "C(F)(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(C(C)(C(F)(F)F)C(F)(F)F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
        "complex-perfluoro-general",
    ),
    pin(
        "4a,8a-dichloro-4a,8a-dihydronaphthalene",
        "ClC12C=CC=CC2(C=CC=C1)Cl",
        "added-hydrogen-fused-parent",
    ),
    pin(
        "1-chloro-4-(chloromethyl)benzene",
        "ClCc1ccc(Cl)cc1",
        "benzene-parent-pin",
    ),
    general(
        "α,4-dichlorotoluene",
        "ClCc1ccc(Cl)cc1",
        "retained-parent-general",
    ),
    pin(
        "1,2-bis(bromomethyl)benzene",
        "BrCc1ccccc1CBr",
        "benzene-parent-pin",
    ),
    general(
        "α-bromo-2-(bromomethyl)toluene",
        "BrCc1ccccc1CBr",
        "retained-parent-general",
    ),
    pin("2-chlorohexane", "CCCCC(Cl)C", "haloalkane-pin"),
    general(
        "hexan-2-yl chloride",
        "CCCCC(Cl)C",
        "functional-class-general",
    ),
    general(
        "1-methylpentyl chloride",
        "CCCCC(Cl)C",
        "functional-class-general",
    ),
    // P-61.3.1, PDF p. 502: senior-parent, heterocycle, fullerene, and
    // skeletal-replacement examples.
    pin(
        "tetrafluorourea",
        "FN(C(N(F)F)=O)F",
        "senior-functional-parent",
    ),
    general(
        "tetrafluorocarbonic diamide",
        "FN(C(N(F)F)=O)F",
        "general-functional-parent",
    ),
    pin(
        "(5-bromopent-2-en-2-yl)cyclopropane",
        "BrCCC=C(C)C1CC1",
        "ring-over-chain-pin",
    ),
    general(
        "(4-bromo-1-methylbut-1-en-1-yl)cyclopropane",
        "BrCCC=C(C)C1CC1",
        "general-substituent-prefix",
    ),
    general(
        "5-bromo-2-cyclopropylpent-2-ene",
        "BrCCC=C(C)C1CC1",
        "general-chain-parent",
    ),
    pin(
        "3-fluoro-1-oxacyclotetradecane",
        "FC1COCCCCCCCCCCC1",
        "heterocycle-prefix-pin",
    ),
    general(
        "1-oxacyclotetradecan-3-yl fluoride",
        "FC1COCCCCCCCCCCC1",
        "functional-class-general",
    ),
    pin(
        "6-bromo-2-(bromomethyl)hept-1-ene",
        "BrC(CCCC(=C)CBr)C",
        "unsaturated-chain-pin",
    ),
    general(
        "2-methylideneheptane-1,6-diyl dibromide",
        "BrC(CCCC(=C)CBr)C",
        "functional-class-general",
    ),
    pin(FULLERENE_CF3, "", "fullerene-hydro-substitution"),
    pin(FULLERENE_F4, "", "fullerene-hydro-substitution"),
    general(
        FULLERENE_F4_GENERAL,
        "",
        "fullerene-functional-class-general",
    ),
    pin(
        "10-chloro-2,4,6,8-tetrasiladecane",
        "ClCC[SiH2]C[SiH2]C[SiH2]C[SiH2]C",
        "skeletal-replacement-pin",
    ),
    general(
        "2,4,6,8-tetrasiladecan-10-yl chloride",
        "ClCC[SiH2]C[SiH2]C[SiH2]C[SiH2]C",
        "functional-class-general",
    ),
    pin("5-iodopent-1-ene", "C=CCCCI", "haloalkene-pin"),
    general(
        "pent-4-en-1-yl iodide",
        "C=CCCCI",
        "functional-class-general",
    ),
    pin("1-bromohex-3-ene", "BrCCC=CCC", "haloalkene-pin"),
    general(
        "hex-3-en-1-yl bromide",
        "BrCCC=CCC",
        "functional-class-general",
    ),
    // P-61.3.1, PDF p. 503: the fused parent is numbered before applying
    // the four bromo prefixes; the additive tetrayl name is general only.
    pin(
        "5,6,7,8-tetrabromo-1,2,3,4-tetrahydronaphthalene",
        "BrC1=C2CCCCC2=C(C(=C1Br)Br)Br",
        "hydro-prefix-before-halo-pin",
    ),
    general(
        "5,6,7,8-tetrahydronaphthalene-1,2,3,4-tetrayl tetrabromide",
        "BrC1=C2CCCCC2=C(C(=C1Br)Br)Br",
        "functional-class-general",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    // P-61.3.1, PDF pp. 500-503: these are explicitly excluded rather than
    // merely lower-ranked general alternatives.
    "stilbene dibromide",
    "α,α′-dibromo-o-xylene",
];

const fn pin(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn p61_3_1_rejected_source_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p61_3_1_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p61_3_1_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed complex P-61.3.1 examples",
    ))
}

pub(crate) fn parse_p61_3_1_source(
    name: &str,
    kind: NameKind,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p61_3_1_rejected_source_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-61.3.1 explicitly rejects `{name}`"),
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a directly reviewed complex P-61.3.1 example"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok((graph, named))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    match source.name {
        FULLERENE_CF3 => fullerene_cf3_graph(),
        FULLERENE_F4 | FULLERENE_F4_GENERAL => fullerene_f4_graph(),
        _ => crate::smiles::parse_smiles(source.smiles).map_err(invalid),
    }
}

fn fullerene_cf3_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    use crate::graph::{AtomV1, BondKind, BondV1, RadicalState};

    let mut graph =
        super::p27_fullerenes::parse_p27_fullerene_parent("(C60-Ih)[5,6]fullerene")?.graph;
    saturate_fullerene_bond(&mut graph, "a1", "a9")?;
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a9")
        .ok_or_else(|| invalid("C60 graph lost locant 9"))?
        .implicit_hydrogens = 1;

    graph.atoms.push(AtomV1 {
        id: "p61-cf3-c".into(),
        atomic_number: 6,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    for index in 1..=3 {
        graph.atoms.push(AtomV1 {
            id: format!("p61-cf3-f{index}"),
            atomic_number: 9,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
    }
    graph.bonds.push(BondV1 {
        id: "p61-cage-cf3".into(),
        atoms: ["a1".into(), "p61-cf3-c".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    for index in 1..=3 {
        graph.bonds.push(BondV1 {
            id: format!("p61-cf3-b{index}"),
            atoms: ["p61-cf3-c".into(), format!("p61-cf3-f{index}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    extend_component(
        &mut graph,
        &["p61-cf3-c", "p61-cf3-f1", "p61-cf3-f2", "p61-cf3-f3"],
    )?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn fullerene_f4_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    use crate::graph::{AtomV1, BondKind, BondV1, RadicalState};

    let mut graph =
        super::p27_fullerenes::parse_p27_fullerene_parent("(C60-Ih)[5,6]fullerene")?.graph;
    saturate_fullerene_bond(&mut graph, "a1", "a9")?;
    saturate_fullerene_bond(&mut graph, "a52", "a60")?;
    let mut added = Vec::new();
    for locant in [1, 9, 52, 60] {
        let fluorine = format!("p61-f{locant}");
        graph.atoms.push(AtomV1 {
            id: fluorine.clone(),
            atomic_number: 9,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        graph.bonds.push(BondV1 {
            id: format!("p61-cage-f{locant}"),
            atoms: [format!("a{locant}"), fluorine.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        added.push(fluorine);
    }
    let added_refs = added.iter().map(String::as_str).collect::<Vec<_>>();
    extend_component(&mut graph, &added_refs)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn saturate_fullerene_bond(
    graph: &mut ChemicalGraphV1,
    left: &str,
    right: &str,
) -> Result<(), NamingFailure> {
    use crate::graph::BondKind;

    let bond = graph
        .bonds
        .iter_mut()
        .find(|bond| {
            (bond.atoms[0] == left && bond.atoms[1] == right)
                || (bond.atoms[0] == right && bond.atoms[1] == left)
        })
        .ok_or_else(|| invalid(format!("C60 graph lost bond {left}-{right}")))?;
    bond.kind = BondKind::Single;
    Ok(())
}

fn extend_component(
    graph: &mut ChemicalGraphV1,
    added_atoms: &[&str],
) -> Result<(), NamingFailure> {
    let component = graph
        .components
        .iter_mut()
        .find(|component| component.atoms.iter().any(|atom| atom == "a1"))
        .ok_or_else(|| invalid("C60 graph lost its cage component"))?;
    component
        .atoms
        .extend(added_atoms.iter().map(|atom| (*atom).to_owned()));
    Ok(())
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p61.3.1.halogen-prefix".into(),
            source_section: "P-61.3.1".into(),
            summary: format!(
                "applied the directly reviewed standard-valence halogen construction `{}`",
                source.method
            ),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(feature: impl ToString) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.to_string(),
        rule_area: "P-61.3.1 standard-valence halogen compounds".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_source_name_reconstructs_its_graph() {
        for source in SOURCE_NAMES {
            let expected = source_graph(source)
                .unwrap_or_else(|error| panic!("{} graph: {error:?}", source.name));
            let (actual, named) = parse_p61_3_1_source(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(
                expected.is_isomorphic_to(&actual).unwrap(),
                "{}",
                source.name
            );
            assert_eq!(named.kind, source.kind);
            assert_eq!(named.decisions[0].source_section, "P-61.3.1");
            validate_decision_trace(&named.decisions)
                .unwrap_or_else(|error| panic!("{} decision trace: {error}", source.name));
        }
    }

    #[test]
    fn every_source_name_uses_the_public_bidirectional_engine() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let expected = source_graph(source)
                .unwrap_or_else(|error| panic!("{} graph: {error:?}", source.name));
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} public parse: {error:?}", source.name));
            assert!(
                expected.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
            assert!(
                parsed
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == "P-61.3.1"),
                "{}",
                source.name
            );
            validate_decision_trace(&parsed.decisions)
                .unwrap_or_else(|error| panic!("{} public decisions: {error}", source.name));
            if source.kind == NameKind::Preferred {
                let named = engine
                    .name_graph(
                        &expected,
                        &NamingOptions {
                            language: NamingLanguage::English,
                            kind: NameKind::Preferred,
                        },
                    )
                    .unwrap_or_else(|error| panic!("{} public name: {error:?}", source.name));
                assert_eq!(named.name, source.name);
            }
        }
    }

    #[test]
    fn complex_source_graphs_preserve_the_drawn_composition() {
        let perfluoro = source_graph(
            SOURCE_NAMES
                .iter()
                .find(|source| source.method == "complex-perfluoro-pin")
                .unwrap(),
        )
        .unwrap();
        assert_eq!(
            perfluoro
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count(),
            16
        );
        assert_eq!(
            perfluoro
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 9)
                .count(),
            31
        );

        let cf3 = fullerene_cf3_graph().unwrap();
        assert_eq!(
            cf3.atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count(),
            61
        );
        assert_eq!(
            cf3.atoms
                .iter()
                .filter(|atom| atom.atomic_number == 9)
                .count(),
            3
        );

        let f4 = fullerene_f4_graph().unwrap();
        assert_eq!(
            f4.atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count(),
            60
        );
        assert_eq!(
            f4.atoms
                .iter()
                .filter(|atom| atom.atomic_number == 9)
                .count(),
            4
        );
    }
}
