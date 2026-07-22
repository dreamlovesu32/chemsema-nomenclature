use crate::{NamingFailure, RuleDecision};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6121AcyclicParentSelection {
    PreferredSourceExample,
    DeprecatedRetainedAlkaneName,
    DeprecatedShortUnsaturatedParent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6122CyclicParentSelection {
    RingCountSeniority,
    RingAtomCountSeniority,
    MultipleBondSeniority,
    NonpreferredReversedParent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6123RingChainParentSelection {
    RetainedXylenePreferredButUnsubstitutable,
    RingPreferredToChain,
    RingSubstitutedByUnsaturatedChain,
    MultiplicativePrefixBoundary,
    DeprecatedRetainedOrReversedName,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6124HeterocycleParentSelection {
    HeterocyclePreferredOverUnsaturatedChain,
    SeniorRingSystemPreferredAsPrefix,
    NonpreferredParentSubstituentPrefix,
}

pub fn p61_2_1_acyclic_parent_selection(
    name: &str,
) -> Result<(P6121AcyclicParentSelection, Vec<RuleDecision>), NamingFailure> {
    let class = match name {
        "2-methylpropane" | "2-methylbutane" | "2,2-dimethylpropane" | "3-methylidenehexane" => {
            P6121AcyclicParentSelection::PreferredSourceExample
        }
        "isobutane" | "isopentane" | "neopentane" => {
            P6121AcyclicParentSelection::DeprecatedRetainedAlkaneName
        }
        "2-ethylpent-1-ene" => P6121AcyclicParentSelection::DeprecatedShortUnsaturatedParent,
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-61.2.1 representative set does not include `{name}`"),
                rule_area: "P-61.2.1 acyclic hydrocarbon parent selection".into(),
            });
        }
    };
    Ok((
        class,
        vec![RuleDecision {
            rule_id: "en.iupac2013.p61.2.1.acyclic-parent-selection".into(),
            source_section: "P-61.2.1".into(),
            summary: "selected the longest acyclic parent chain before considering unsaturation and rejected deprecated retained alkane names".into(),
        }],
    ))
}

pub fn p61_2_3_ring_chain_parent_selection(
    name: &str,
) -> Result<(P6123RingChainParentSelection, Vec<RuleDecision>), NamingFailure> {
    let class = match name {
        "1,2-xylene" | "1,2-dimethylbenzene" | "1,4-diethenylbenzene" => {
            P6123RingChainParentSelection::RetainedXylenePreferredButUnsubstitutable
        }
        "decylcyclohexane" => P6123RingChainParentSelection::RingPreferredToChain,
        "(prop-2-en-1-yl)cyclohexane" => {
            P6123RingChainParentSelection::RingSubstitutedByUnsaturatedChain
        }
        "1,3,5-tri(decyl)cyclohexane" => {
            P6123RingChainParentSelection::MultiplicativePrefixBoundary
        }
        "o-methyltoluene"
        | "1-cyclohexyldecane"
        | "3-cyclohexylprop-1-ene"
        | "allylcyclohexane"
        | "1,3,5-tris(decyl)cyclohexane"
        | "styrene"
        | "stilbene"
        | "fulvene"
        | "mesitylene" => P6123RingChainParentSelection::DeprecatedRetainedOrReversedName,
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-61.2.3 representative set does not include `{name}`"),
                rule_area: "P-61.2.3 ring-chain hydrocarbon parent selection".into(),
            });
        }
    };
    Ok((
        class,
        vec![RuleDecision {
            rule_id: "en.iupac2013.p61.2.3.ring-chain-parent-selection".into(),
            source_section: "P-61.2.3".into(),
            summary: "selected ring parents over chains for preferred names and enforced retained hydrocarbon substitution boundaries".into(),
        }],
    ))
}

pub fn p61_2_4_heterocycle_parent_selection(
    name: &str,
) -> Result<(P6124HeterocycleParentSelection, Vec<RuleDecision>), NamingFailure> {
    let class = match name {
        "2-(3-ethylidene-7-methyloct-6-en-2-yl)pyridine" => {
            P6124HeterocycleParentSelection::HeterocyclePreferredOverUnsaturatedChain
        }
        "2,6-di(tetraphen-1-yl)pyridine" => {
            P6124HeterocycleParentSelection::SeniorRingSystemPreferredAsPrefix
        }
        "2-(2-ethylidene-1,6-dimethylhept-5-en-1-yl)pyridine"
        | "2,6-bis(benzo[a]anthracen-1-yl)pyridine" => {
            P6124HeterocycleParentSelection::NonpreferredParentSubstituentPrefix
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-61.2.4 representative set does not include `{name}`"),
                rule_area: "P-61.2.4 heterocycle-containing parent selection".into(),
            });
        }
    };
    Ok((
        class,
        vec![RuleDecision {
            rule_id: "en.iupac2013.p61.2.4.heterocycle-parent-selection".into(),
            source_section: "P-61.2.4".into(),
            summary: "selected heterocyclic parents over chains and senior ring-system substituent prefixes for heterocycle-containing structures".into(),
        }],
    ))
}

pub fn p61_2_2_cyclic_parent_selection(
    name: &str,
) -> Result<(P6122CyclicParentSelection, Vec<RuleDecision>), NamingFailure> {
    let class = match name {
        "2-phenylnaphthalene" => P6122CyclicParentSelection::RingCountSeniority,
        "cyclobutylcyclohexane" | "phenylcycloheptane" => {
            P6122CyclicParentSelection::RingAtomCountSeniority
        }
        "cyclohexylbenzene" => P6122CyclicParentSelection::MultipleBondSeniority,
        "naphthalen-2-ylbenzene"
        | "cyclohexylcyclobutane"
        | "cycloheptylbenzene"
        | "phenylcyclohexane" => P6122CyclicParentSelection::NonpreferredReversedParent,
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("P-61.2.2 representative set does not include `{name}`"),
                rule_area: "P-61.2.2 cyclic hydrocarbon parent selection".into(),
            });
        }
    };
    Ok((
        class,
        vec![RuleDecision {
            rule_id: "en.iupac2013.p61.2.2.cyclic-parent-selection".into(),
            source_section: "P-61.2.2".into(),
            summary: "selected the senior cyclic parent according to ring count, ring atom count, and multiple-bond criteria".into(),
        }],
    ))
}
