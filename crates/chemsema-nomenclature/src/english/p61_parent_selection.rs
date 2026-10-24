use crate::{NamingFailure, RuleDecision};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6121AcyclicParentSelection {
    PreferredSourceExample,
    DeprecatedRetainedAlkaneName,
    DeprecatedShortUnsaturatedParent,
    RetainedIsopreneNoSubstitution,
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
    RetainedTolueneNoPreferredSubstitution,
    RetainedMesityleneGeneralOnlyNoSubstitution,
    RetainedStyreneStilbeneGeneralOnlyRingSubstitution,
    RetainedFulveneGeneralOnlyNoSubstitution,
    RingPreferredToChain,
    RingSubstitutedByUnsaturatedChain,
    MultiplicativePrefixBoundary,
    LongerChainPreferredInComplexSubstituent,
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
    // P-61.2.1: acyclic substituted hydrocarbon parent selection uses P-44 principal-chain
    // criteria, with chain length now senior to unsaturation; retained older alkane names are
    // deprecated, while isoprene is retained but not substitutable.
    let class = match name {
        // P-61.2.1 source PIN examples.
        "2-methylpropane" | "2-methylbutane" | "2,2-dimethylpropane" | "3-methylidenehexane" => {
            P6121AcyclicParentSelection::PreferredSourceExample
        }
        // P-61.2.1 no-longer-recommended retained alkane names.
        "isobutane" | "isopentane" | "neopentane" => {
            P6121AcyclicParentSelection::DeprecatedRetainedAlkaneName
        }
        // P-61.2.1 longer parent chain supersedes the shorter unsaturated parent.
        "2-ethylpent-1-ene" => P6121AcyclicParentSelection::DeprecatedShortUnsaturatedParent,
        // P-61.2.1/P-31.1.2.1 retained isoprene cannot be further substituted.
        "isoprene" => P6121AcyclicParentSelection::RetainedIsopreneNoSubstitution,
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
    // P-61.2.3: for preferred names, cyclic hydrocarbon parents are substituted by chains; the
    // retained hydrocarbon examples have separate preferred/general/substitution boundaries.
    let class = match name {
        // P-61.2.3 xylene is a PIN but cannot be substituted as a retained parent name.
        "1,2-xylene" | "1,2-dimethylbenzene" | "1,4-diethenylbenzene" => {
            P6123RingChainParentSelection::RetainedXylenePreferredButUnsubstitutable
        }
        // P-61.2.3/P-22.1.3 toluene is retained but not further substituted for PINs.
        "toluene" | "o-methyltoluene" => {
            P6123RingChainParentSelection::RetainedTolueneNoPreferredSubstitution
        }
        // P-61.2.3 mesitylene is general-only and cannot be substituted.
        "mesitylene" => P6123RingChainParentSelection::RetainedMesityleneGeneralOnlyNoSubstitution,
        // P-61.2.3 styrene/stilbene are general-only retained names with ring substitution rules.
        "styrene" | "stilbene" => {
            P6123RingChainParentSelection::RetainedStyreneStilbeneGeneralOnlyRingSubstitution
        }
        // P-61.2.3 fulvene is general-only and cannot be substituted.
        "fulvene" => P6123RingChainParentSelection::RetainedFulveneGeneralOnlyNoSubstitution,
        // P-61.2.3/P-52.2.8 ring parent is preferred to chain parent.
        "decylcyclohexane" => P6123RingChainParentSelection::RingPreferredToChain,
        "(prop-2-en-1-yl)cyclohexane" => {
            P6123RingChainParentSelection::RingSubstitutedByUnsaturatedChain
        }
        // P-61.2.3 uses simple multiplying prefixes around substituent names, not replacement
        // multiplicative prefixes such as tris(decyl).
        "1,3,5-tri(decyl)cyclohexane" => {
            P6123RingChainParentSelection::MultiplicativePrefixBoundary
        }
        // P-61.2.3 examples that import the P-44.3 longest-chain-before-unsaturation rule into
        // parent substituent prefix selection.
        "(5-methyl-2,3-dimethylidenehexyl)cyclohexane"
        | "[4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-yl]benzene" => {
            P6123RingChainParentSelection::LongerChainPreferredInComplexSubstituent
        }
        // P-61.2.3 named "not" alternatives or reversed parent choices.
        "1-cyclohexyldecane"
        | "3-cyclohexylprop-1-ene"
        | "allylcyclohexane"
        | "1,3,5-tris(decyl)cyclohexane"
        | "[2-methylidene-3-(2-methylpropyl)but-3-en-1-yl]cyclohexane"
        | "[1-methyl-3-(4-methylcyclohex-3-en-1-yl)prop-2-en-1-yl]benzene" => {
            P6123RingChainParentSelection::DeprecatedRetainedOrReversedName
        }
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
    // P-61.2.4: heterocyclic rings/ring systems are senior to chains, and ring-system seniority
    // controls the substituent prefix when heterocycles carry hydrocarbon chains or rings.
    let class = match name {
        // P-61.2.4 source PIN: pyridine parent with preferred unsaturated-chain substituent prefix.
        "2-(3-ethylidene-7-methyloct-6-en-2-yl)pyridine" => {
            P6124HeterocycleParentSelection::HeterocyclePreferredOverUnsaturatedChain
        }
        // P-61.2.4 source PIN: senior ring-system prefix selection.
        "2,6-di(tetraphen-1-yl)pyridine" => {
            P6124HeterocycleParentSelection::SeniorRingSystemPreferredAsPrefix
        }
        // P-61.2.4 nonpreferred alternatives shown against the preferred parent/substituent choice.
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
    // P-61.2.2: cyclic parent choice follows P-44 ring/ring-system seniority.
    let class = match name {
        // P-61.2.2/P-44.2.1: two-ring naphthalene is senior to one-ring benzene.
        "2-phenylnaphthalene" => P6122CyclicParentSelection::RingCountSeniority,
        // P-61.2.2/P-44.2.1: larger ring atom count controls when ring count does not.
        "cyclobutylcyclohexane" | "phenylcycloheptane" => {
            P6122CyclicParentSelection::RingAtomCountSeniority
        }
        // P-61.2.2/P-44.4.1: multiple-bond seniority can make benzene senior to cyclohexane.
        "cyclohexylbenzene" => P6122CyclicParentSelection::MultipleBondSeniority,
        // P-61.2.2: reversed parent choices are not preferred for these source-pattern examples.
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
