//! Executable general nomenclature operations from Blue Book P-10 through P-15.

use std::cmp::Ordering;

use crate::graph::ChemicalGraphV1;

use super::fundamentals::{
    Element, Locant, assembly_numerical_term, basic_numerical_term, complex_numerical_term,
    parse_basic_numerical_term,
};
use super::orthography::{TextStyle, indicated_hydrogen};
use super::preferred::{
    MultiplicativeNameUse, P51BaseNomenclature, P51NameConstructionProfile, P451EligibilityProfile,
    P451MultiplicativeCandidate, select_p45_1_multiplicative_candidate,
    select_p51_preferred_construction,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NameDesignation {
    Preferred,
    Preselected,
    RetainedPreferred,
    RetainedGeneral,
    GeneralSystematic,
}

impl NameDesignation {
    /// Whether this result satisfies a public request. Requests and name
    /// properties are separate: a retained PIN satisfies either request.
    pub const fn satisfies(self, requested: crate::NameKind) -> bool {
        // P-12.1/P-12.2/P-12.3: preselected parent names are not complete
        // organic PINs, and general retained names must not be promoted to PINs.
        match requested {
            crate::NameKind::Preferred => matches!(self, Self::Preferred | Self::RetainedPreferred),
            crate::NameKind::Retained => {
                matches!(self, Self::RetainedPreferred | Self::RetainedGeneral)
            }
            // P-12.1–.3: general use permits all five designations. This is
            // the application's request policy, not a new nomenclature class.
            crate::NameKind::Systematic => true,
        }
    }

    pub const fn token(self) -> &'static str {
        match self {
            // P-12.1: preferred names are the selected single names for the supported PIN path.
            Self::Preferred => "PIN",
            // P-12.2: preselected names are selected for parent hydrides outside ordinary carbon
            // organic compounds and must not be promoted as organic PINs.
            Self::Preselected => "preselected",
            // P-12.3: a retained name may itself be preferred.
            Self::RetainedPreferred => "retained-PIN",
            // P-12.3: some retained names remain allowed only in general nomenclature.
            Self::RetainedGeneral => "retained-general",
            // P-10/P-12.1: non-PIN systematic alternatives remain valid only when unambiguous.
            Self::GeneralSystematic => "general-systematic",
        }
    }

    pub fn parse(value: &str) -> Result<Self, String> {
        match value {
            "PIN" => Ok(Self::Preferred),
            "preselected" => Ok(Self::Preselected),
            "retained-PIN" => Ok(Self::RetainedPreferred),
            "retained-general" => Ok(Self::RetainedGeneral),
            "general-systematic" => Ok(Self::GeneralSystematic),
            _ => Err("P-12 unrecognized IUPAC name designation".into()),
        }
    }
}

/// Resolve public English name properties through the existing designation
/// vocabulary. This classifies a name already produced by a chemical route;
/// a name key never substitutes for input molecular structure. Migrated
/// grammars reuse typed parent/residue analysis only to classify the already
/// returned name; they are not inventories of whole-molecule answers.
pub fn qualified_public_name_designation(
    name: &str,
    legacy_kind: crate::NameKind,
) -> Option<NameDesignation> {
    if let Some(d)=super::plan::repeated_alcohol::designation(name){return d;}
    if super::silicon_amine::preselected(name) {return Some(NameDesignation::Preselected);}
    if super::p67_derivatives::neutral_bridge_conflict(name) {return Some(NameDesignation::GeneralSystematic);}
    match super::ester_owner::cyclic_acid_links::nitrile_read(name) {
        Ok(Some((_, designation, _))) => return designation,
        Err(_) => return None,
        Ok(None) => {}
    }
    if let Ok(Some((_,designation,_)))=super::ester_owner::cyclic_acid_links::read(name) {return designation;}
    if let Some(designation)=super::n_parent_link::source_designation(name) {return designation;}
    // P-45.1.1 is a method-level property, shared with name analysis.
    // It precedes suffix-specific shortcuts, including external acids.
    if let Some(designation)=super::organic_parser::amido_method_designation(name) {return designation;}
    if let Some(designation)=super::p66_secondary_hidden_amides::carbon_amide_source_designation(name) {return designation;}
    if let Some(designation)=super::p66_nitriles::complete_chalcogenide_source_designation(name) {return designation;}
    if let Some(designation)=super::p64_carbonyls::fused_carbonyl_source_designation(name) {return designation;}
    // P-66.6.2/P-15.3.2.1. The multiplicative formaldehyde
    // construction uses a carbonate ending but has its own grammar.
    if super::p66_aldehydes::diformic_count(name,crate::NameKind::Systematic).is_some() {
        return Some(NameDesignation::GeneralSystematic);
    }
    // P-65/P-12: complete ester ownership decides before a subordinate
    // ester prefix or external suffix can mask the selected parent.
    if let Ok(Some((_,_,designation)))=super::ester_owner::replacement::free_polyether_acid(name) {return designation;}
    match super::ester_owner::analyze_source(name) {
        Ok(Some(source))=>return source.designation,
        Err(_)=>return None, // P-12.4: recognized malformed owner source cannot borrow a legacy hint.
        Ok(None)=>(),
    }
    if let Some(designation)=super::plan::amido_prefix::amino_source_designation(name) {return designation;}
    if let Some(designation)=super::organic_parser::external_terminal_name_designation(name) {return designation;}
    if let Some(designation)=super::organic_parser::ester_prefix_name_designation(name) {return designation;}
    if let Some(designation)=super::organic_parser::carbamoyl_name_designation(name) {return designation;}
    if let Some(designation)=super::organic_parser::carbon_ring_hydride_designation(name) {return designation;}
    // P-12.4/P-21-P-24/P-31: a compatibility General tag is not
    // source qualification after optional hydrocarbon selection failed.
    if legacy_kind==crate::NameKind::Systematic {
        if let Some(designation)=super::parser::systematic_hydrocarbon_designation(name) {return designation;}
    }
    // P-68.3.1.1.1.2: actual functional-parent ports and a complete
    // source map determine this designation, never a legacy category.
    if let Some(designation)=super::functional_link::source_designation(name) {return designation;}
    // P-63.1.2/P-12: typed OH source proof precedes compatibility kind.
    if let Some(designation)=super::organic_parser::hydroxy_name_designation(name) {return designation;}
    if let Some(designation)=super::organic_parser::carbonyl_name_designation(name) {return designation;}
    // P-12/P-44/P-45: the migrated branched parent has direct mapping
    // qualification; a compatibility category cannot fill an unknown choice.
    if let Some(designation)=super::organic_parser::branched_parent_name_designation(name) {return designation;}
    // P-66.1.1.1.2/P-12: use the typed structural amide source properties,
    // including retained PIN versus an admitted general systematic spelling.
    if let Some(designation)=super::organic_parser::amide_name_designation(name) {return designation;}
    // P-12.4/P-69.2.7: an unresolved conflict is not a general/Preferred
    // property inferred from the old compatibility category.
    if super::p69_ocene::supplied_qualification_issue(name).is_some() {
        return None;
    }
    // P-65.1.2/P-12: typed polyacid properties cannot be replaced by
    // a shorter retained hydride prefix's unrelated compatibility category.
    if let Some(designation)=super::organic_parser::polyacid_name_designation(name) {return designation;}
    // P-65.5/P-12: properties belong to the interpreted acyl/class source.
    if let Some(designation)=super::acyl_class_plan::supplied_designation(name) {return designation;}
    // P-65.1.7/P-71.3.1/P-103.2.5: typed acyl source properties,
    // including unresolved retained competition, precede compatibility tags.
    if let Some(designation)=super::acyl_role::supplied_designation(name) {
        return designation;
    }
    // P-12.1/P-72/P-77: properties belong to the actual selected ionic
    // spelling, not the caller's legacy request category.
    if let Ok(Some(analysis)) = super::ionic_plan::analyze_ionic_name(name) {
        // P-12.1/.4/P-77: a recognized structural grammar may have no
        // established whole-name qualification. Preserve that actual unknown
        // instead of refilling it from a compatibility NameKind tag.
        return analysis.supplied_designation;
    }
    Some(legacy_name_designation(name, legacy_kind))
}

/// Infallible compatibility classifier. It cannot represent unknown and is
/// not a qualification proof. Public result properties and request eligibility
/// use `qualified_public_name_designation` instead. Other legacy domains still
/// require migration to construction-carried designation evidence (P-12).
pub fn public_name_designation(name: &str, legacy_kind: crate::NameKind) -> NameDesignation {
    qualified_public_name_designation(name, legacy_kind)
        .unwrap_or_else(|| legacy_name_designation(name, legacy_kind))
}

fn legacy_name_designation(name: &str, legacy_kind: crate::NameKind) -> NameDesignation {
    // P-12.1/.2/P-16.5: classify the already-produced mononuclear name
    // using its actual grammar/parent domain. This is result-property analysis,
    // not graph recognition or parser admission through a name inventory.
    // P-12.2/P-21.2.2: this migrated homogeneous domain is carbon-free.
    if let Ok(Some(parsed)) = super::organic_parser::parse_homogeneous_halide_name(name) {
        if let Ok(Some(plan)) = super::plan::plan_homogeneous_halogen_graph(&parsed.graph) {
            return if plan
                .structure
                .unwrap()
                .render()
                .is_ok_and(|n| n.name == name)
            {
                NameDesignation::Preselected
            } else {
                NameDesignation::GeneralSystematic
            };
        }
    }
    if let Ok(Some(parsed)) = super::organic_parser::parse_mononuclear_name(name) {
        if let Ok(Some(plan)) = super::plan::plan_mononuclear_halogen_graph(&parsed.graph) {
            let mapped = plan.structure.unwrap();
            let designation = mapped.mononuclear_designation();
            if mapped.render().is_ok_and(|named| named.name == name) {
                return designation;
            }
            return NameDesignation::GeneralSystematic;
        }
    }

    if let Some(designation) = retained_acid_designation(name) {
        return designation;
    }
    // P-31.1.2.1/P-52.2.1.1 (PDF316/441): unsubstituted acetylene
    // is both retained and preferred, independently of a compatibility kind.
    if name=="acetylene" {return NameDesignation::RetainedPreferred;}
    // P-12.1/P-12.3, PDF pp. 50 and 53: these retained names are PINs.
    if matches!(
        name,
        "aniline" | "naphthalene" | "pyridine" | "methane" | "ethane" | "propane" | "butane"
    ) {
        return NameDesignation::RetainedPreferred;
    }
    // P-22.1.2-.3, PDF pp. 144-145: use the existing parent vocabulary
    // and its preferred policy; the o/m/p aliases are not the locanted PINs.
    if name == "benzene" {
        return NameDesignation::RetainedPreferred;
    }
    if let Ok(parent) = super::retained_hydrocarbons::RetainedHydrocarbonParent::parse(name) {
        return if parent.preferred() && parent.name() == name {
            NameDesignation::RetainedPreferred
        } else {
            NameDesignation::RetainedGeneral
        };
    }
    // P-12.3 explicitly gives retained preselected examples. Parent
    // hydride legacy categories do not encode both properties together.
    if matches!(name, "hydrazine" | "hydroxylamine") {
        return NameDesignation::Preselected;
    }
    // P-12.1, PDF pp. 50-51: the retained spelling acetone is general-only,
    // even when a legacy route labels all of its general output Systematic.
    if name == "acetone" {
        return NameDesignation::RetainedGeneral;
    }
    // P-63.1.1.1-.2, PDF pp. 525-526: reuse the reviewed inventory so that
    // phenol is both retained and preferred, unlike the general-only polyols.
    if let Some(designation) = super::p63_retained_hydroxy::retained_name_designation(name) {
        return designation;
    }
    // P-12.2: recover the existing parent-hydride domain designation rather
    // than relabelling a preselected noncarbon parent as a general organic name.
    if let Ok(parent) = super::parent_hydrides::parse_acyclic_parent_hydride(name) {
        use super::parent_hydrides::ParentHydrideDesignation;
        match parent.designation {
            ParentHydrideDesignation::Preselected => return NameDesignation::Preselected,
            ParentHydrideDesignation::RetainedGeneral
            | ParentHydrideDesignation::CommonDeferred => {
                return NameDesignation::RetainedGeneral;
            }
            ParentHydrideDesignation::Preferred => {}
        }
    }
    // P-12.1/P-12.3: preserve the remaining route's declared status. This
    // compatibility path does not infer preferred status from retained identity.
    match legacy_kind {
        crate::NameKind::Preferred => NameDesignation::Preferred,
        crate::NameKind::Systematic => NameDesignation::GeneralSystematic,
        crate::NameKind::Retained => NameDesignation::RetainedGeneral,
    }
}

pub(crate) fn retained_acid_designation(name: &str) -> Option<NameDesignation> {
    use super::functional::P6511RetainedAcidStatus;
    // P-65.1.1, PDF pp. 568-572: reuse the acid inventory's five PINs,
    // general retained categories, and explicit obsolete-name exclusion.
    match super::functional::p65_1_1_retained_carboxylic_acid_status(name).ok()? {
        P6511RetainedAcidStatus::PreferredPin => Some(NameDesignation::RetainedPreferred),
        P6511RetainedAcidStatus::GeneralSubstitutionAllowed
        | P6511RetainedAcidStatus::GeneralFunctionalizationOnly
        | P6511RetainedAcidStatus::NaturalProductGeneralOnly => {
            Some(NameDesignation::RetainedGeneral)
        }
        P6511RetainedAcidStatus::ObsoleteRejected => None,
    }
}

pub fn public_name_is_retained(name: &str, legacy_kind: crate::NameKind) -> bool {
    // P-12.1/P-12.3, PDF pp. 50 and 53: retained identity is independent
    // of PIN/preselected status, including hydrazine and hydroxylamine.
    matches!(name, "hydrazine" | "hydroxylamine")
        || matches!(
            qualified_public_name_designation(name, legacy_kind),
            Some(NameDesignation::RetainedPreferred | NameDesignation::RetainedGeneral)
        )
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameCandidate {
    pub name: String,
    pub designation: NameDesignation,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrganicScopeClass {
    // P-10/P-11: carbon-containing compounds are handled by organic nomenclature.
    CarbonCompound,
    // P-11: compounds of Groups 13-17 may use the generalized organic parent-hydride
    // nomenclature, even when the selected parent itself contains no carbon.
    Group13To17ParentHydride,
    // P-11: derivatives of Groups 1-12 are named by inorganic nomenclature.
    Group1To12Compound,
    // P-11: polymers and natural products have their own nomenclature systems.
    Polymer,
    NaturalProduct,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrganicScopeRoute {
    Organic,
    GeneralizedOrganicParentHydride,
    Inorganic,
    SpecializedPolymer,
    SpecializedNaturalProduct,
}

pub const fn organic_nomenclature_route(class: OrganicScopeClass) -> OrganicScopeRoute {
    match class {
        OrganicScopeClass::CarbonCompound => OrganicScopeRoute::Organic,
        OrganicScopeClass::Group13To17ParentHydride => {
            OrganicScopeRoute::GeneralizedOrganicParentHydride
        }
        OrganicScopeClass::Group1To12Compound => OrganicScopeRoute::Inorganic,
        OrganicScopeClass::Polymer => OrganicScopeRoute::SpecializedPolymer,
        OrganicScopeClass::NaturalProduct => OrganicScopeRoute::SpecializedNaturalProduct,
    }
}

pub fn organic_scope_class_from_atomic_numbers(
    atomic_numbers: &[u8],
) -> Result<OrganicScopeClass, String> {
    if atomic_numbers.is_empty() || atomic_numbers.contains(&0) {
        return Err("P-11 scope classification requires valid atoms".into());
    }
    if atomic_numbers.contains(&6) {
        if atomic_numbers.iter().any(|number| group_1_to_12(*number)) {
            return Err(
                "P-11 carbon/Group 1-12 scope requires graph connectivity, not composition alone"
                    .into(),
            );
        }
        return Ok(OrganicScopeClass::CarbonCompound);
    }
    let group_13_to_17 = |number| {
        matches!(
            number,
            5..=9 | 13..=17 | 31..=35 | 49..=53 | 81..=85 | 113..=117
        )
    };
    if atomic_numbers
        .iter()
        .all(|number| *number == 1 || group_13_to_17(*number))
    {
        Ok(OrganicScopeClass::Group13To17ParentHydride)
    } else {
        // P-11 routes Groups 1-12 derivatives (and elements outside its organic
        // table) to inorganic nomenclature. Hydrogen does not by itself change the
        // route of a parent hydride.
        Ok(OrganicScopeClass::Group1To12Compound)
    }
}

/// Classifies the P-10/P-11 scope boundary from actual connectivity.
///
/// Carbon compounds remain on the organic route unless carbon is directly
/// bonded to a Group 1-12 element. That organometallic boundary cannot be
/// inferred from an atomic-number bag because an ionic countercomponent and a
/// carbon-metal bond have different nomenclature routes.
pub fn organic_scope_class_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<OrganicScopeClass, String> {
    // P-10/P-11, PDF pp. 48-49.
    graph.validate()?;
    let atoms = graph
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom.atomic_number))
        .collect::<std::collections::HashMap<_, _>>();
    let atomic_numbers = graph
        .atoms
        .iter()
        .map(|atom| atom.atomic_number)
        .collect::<Vec<_>>();
    if !atomic_numbers.contains(&6) {
        return organic_scope_class_from_atomic_numbers(&atomic_numbers);
    }
    let carbon_group_1_to_12_bond = graph.bonds.iter().any(|bond| {
        let left = atoms[bond.atoms[0].as_str()];
        let right = atoms[bond.atoms[1].as_str()];
        (left == 6 && group_1_to_12(right)) || (right == 6 && group_1_to_12(left))
    });
    Ok(if carbon_group_1_to_12_bond {
        OrganicScopeClass::Group1To12Compound
    } else {
        OrganicScopeClass::CarbonCompound
    })
}

const fn group_1_to_12(atomic_number: u8) -> bool {
    matches!(
        atomic_number,
        3 | 4
            | 11
            | 12
            | 19..=30
            | 37..=48
            | 55..=57
            | 71..=80
            | 87..=89
            | 103..=112
    )
}

pub fn organic_nomenclature_scope(carbon_atoms: usize) -> Result<(), String> {
    // P-10: this compatibility helper answers only whether a structure is a carbon compound.
    // P-11's noncarbon and specialized routes are represented by `organic_nomenclature_route`;
    // silently treating every noncarbon structure as the same kind of failure loses that rule.
    if carbon_atoms == 0 {
        Err("P-10 carbon-compound nomenclature requires at least one carbon atom".into())
    } else {
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PreferredNameDomain {
    OrganicCompound,
    NoncarbonParentOrComponent,
    AluminiumGalliumIndiumOrThalliumParent,
    NaturalProductWithoutSelectedPin,
}

pub const fn preferred_name_designation_for_domain(
    domain: PreferredNameDomain,
) -> Option<NameDesignation> {
    match domain {
        // P-12.1: a selected organic name is designated a PIN.
        PreferredNameDomain::OrganicCompound => Some(NameDesignation::Preferred),
        // P-12.2: selected noncarbon parents/components are preselected, not organic PINs.
        PreferredNameDomain::NoncarbonParentOrComponent => Some(NameDesignation::Preselected),
        // P-12.2: alumane, gallane, indigane, and thallane are explicitly preselected.
        // Their parent-hydride-based names do not thereby acquire PIN status; the
        // parent names remain available as bases for general organic names;
        // their derivatives do not thereby acquire organic PIN status.
        PreferredNameDomain::AluminiumGalliumIndiumOrThalliumParent => {
            Some(NameDesignation::Preselected)
        }
        // P-12.1: no preferred names are selected for natural products in these
        // recommendations.
        PreferredNameDomain::NaturalProductWithoutSelectedPin => None,
    }
}
// P-12.1/.2/P-100: edition scope is not an unimplemented candidate
// comparison. Reuse the same domain designation for strict request failure.
pub(crate) fn preferred_name_domain_issue(domain:PreferredNameDomain)->Option<crate::NamingFailure> {
    if preferred_name_designation_for_domain(domain).is_some_and(|d|d.satisfies(crate::NameKind::Preferred)){return None;}
    let (feature,section)=match domain {
        PreferredNameDomain::NaturalProductWithoutSelectedPin=>("the frozen 2013 edition has not selected an overall PIN between semisystematic and systematic names for this natural-product parent domain; verified general nomenclature remains available","P-100/P-103.1.1/P-103.2/P-12.1 frozen-edition PIN scope"),
        _=>("the selected domain supplies a preselected component rather than an organic PIN","P-12.1/P-12.2"),
    };
    Some(crate::NamingFailure::Unsupported {feature:feature.into(),rule_area:section.into()})
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PreferredMethod {
    Substitutive,
    FunctionalClass,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalClassPinException {
    Ester,
    AcidHalideOrPseudohalide,
    AcidAnhydride,
    AmineOxide,
}

pub const fn preferred_method(
    functional_class_exception: Option<FunctionalClassPinException>,
) -> PreferredMethod {
    // P-12.1: substitutive nomenclature is generally preferred; the specifically retained
    // functional-class families remain PIN constructions.
    if functional_class_exception.is_some() {
        PreferredMethod::FunctionalClass
    } else {
        PreferredMethod::Substitutive
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DesignatedNameUse {
    // P-12.1/P-12.3: select the complete preferred organic name.
    FinalOrganicPin,
    // P-12.2: select a noncarbon parent/component as the basis from which the
    // complete preferred name of an organic derivative will be constructed.
    OrganicDerivativeParentBasis,
}

pub fn select_designated_name(
    candidates: &[NameCandidate],
    name_use: DesignatedNameUse,
) -> Result<&NameCandidate, String> {
    // P-12.4: methodology requires selecting from designated preferred/preselected/retained
    // categories rather than returning whichever synonym was encountered first.
    if candidates.is_empty() {
        return Err("P-12.4 name selection requires candidates".into());
    }
    let eligible = |designation| match (name_use, designation) {
        // P-12.1/P-12.3: preferred and retained-preferred names can be complete PINs.
        (
            DesignatedNameUse::FinalOrganicPin,
            NameDesignation::Preferred | NameDesignation::RetainedPreferred,
        ) => true,
        // P-12.2: a preselected noncarbon parent/component is selected precisely
        // because it is the prescribed basis for an organic derivative's PIN.
        (
            DesignatedNameUse::OrganicDerivativeParentBasis,
            NameDesignation::Preselected,
        ) => true,
        // P-12.2: the preselected basis is not itself relabelled as a complete
        // organic PIN, and a complete PIN is not a noncarbon parent basis.
        (
            DesignatedNameUse::FinalOrganicPin,
            NameDesignation::Preselected,
        )
        | (
            DesignatedNameUse::OrganicDerivativeParentBasis,
            NameDesignation::Preferred | NameDesignation::RetainedPreferred,
        )
        // P-12.1/P-12.3: general systematic and retained-general alternatives
        // are not selected in either preferred-name role.
        | (_, NameDesignation::RetainedGeneral | NameDesignation::GeneralSystematic) => false,
    };
    let selected: Vec<_> = candidates
        .iter()
        .filter(|candidate| eligible(candidate.designation))
        .collect();
    match selected.as_slice() {
        [candidate] => Ok(candidate),
        [] => Err("P-12 no preferred or preselected candidate in the requested domain".into()),
        _ => Err("P-12.4 multiple preferred candidates require a downstream seniority rule".into()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AffixPosition {
    Prefix,
    Suffix,
    SeparateWord,
}

pub fn prefixed(parent: &str, prefix: &str, locants: &[&str]) -> Result<String, String> {
    // P-13.1/P-15.1.5: a detachable prefix modifies the selected parent; locants precede the
    // prefix when the introduced atom/group is position-specific.
    nonempty(parent, "parent")?;
    nonempty(prefix, "prefix")?;
    let head = if locants.is_empty() {
        prefix.into()
    } else {
        format!("{}-{prefix}", locants.join(","))
    };
    Ok(format!("{head}{parent}"))
}

pub fn suffixed(parent: &str, suffix: &str, locants: &[&str]) -> Result<String, String> {
    // P-13/P-15.1.3: suffix construction attaches a named ending to the selected parent, with
    // locants placed at the suffix junction when needed.
    nonempty(parent, "parent")?;
    nonempty(suffix, "suffix")?;
    if locants.is_empty() {
        Ok(format!("{parent}{suffix}"))
    } else {
        Ok(format!("{parent}-{}-{suffix}", locants.join(",")))
    }
}

pub fn separate_word(parent: &str, word: &str) -> Result<String, String> {
    // P-13.3.3/P-15.2: functional-class style names keep the class term as a separate word.
    nonempty(parent, "parent")?;
    nonempty(word, "separate word")?;
    Ok(format!("{parent} {word}"))
}

pub fn concatenated_substituent_group(components: &[&str]) -> Result<String, String> {
    // P-13.3.4: concatenation adds already named substituent groups without loss
    // of atoms (pentyloxy, chlorocarbonyl, ethane-1,2-diylbis(azanediyl)).
    if components.len() < 2 || components.iter().any(|component| component.is_empty()) {
        return Err("P-13.3.4 concatenation requires two or more named components".into());
    }
    Ok(components.concat())
}

pub fn validate_concatenated_substituent_group(
    value: &str,
    components: &[&str],
) -> Result<(), String> {
    if concatenated_substituent_group(components)? == value {
        Ok(())
    } else {
        Err("P-13.3.4 value does not match the supplied additive components".into())
    }
}

pub fn parse_affixed<'a>(
    value: &'a str,
    affix: &str,
    position: AffixPosition,
) -> Result<&'a str, String> {
    match position {
        // P-13/P-15: inverse parsing mirrors the affix position selected during name construction.
        AffixPosition::Prefix => value
            .strip_prefix(affix)
            .ok_or_else(|| "P-13/P-15 expected prefix".into()),
        AffixPosition::Suffix => value
            .strip_suffix(affix)
            .ok_or_else(|| "P-13/P-15 expected suffix".into()),
        AffixPosition::SeparateWord => value
            .strip_suffix(&format!(" {affix}"))
            .ok_or_else(|| "P-13/P-15 expected separate functional word".into()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NomenclatureOperation {
    Substitution,
    SkeletalReplacement,
    AdditionPrefix,
    AdditionSuffix,
    AdditionSeparateWord,
    AdditionConcatenation,
    MolecularAdduct,
    SubtractionSuffix,
    SubtractionEndingChange,
    DehydroOrNor,
    RingAssembly,
    ConjunctiveJuxtaposition,
    RingFormation,
    Multiplication,
    Fusion,
    NaturalProductDeOrDes,
    Anhydro,
}

pub fn operation_is_reversible(operation: NomenclatureOperation) -> bool {
    // P-13: the listed formal operations describe reversible relationships between a compound and
    // the parent structure used to construct its name.
    matches!(
        operation,
        NomenclatureOperation::Substitution
            | NomenclatureOperation::SkeletalReplacement
            | NomenclatureOperation::AdditionPrefix
            | NomenclatureOperation::AdditionSuffix
            | NomenclatureOperation::AdditionSeparateWord
            | NomenclatureOperation::AdditionConcatenation
            | NomenclatureOperation::MolecularAdduct
            | NomenclatureOperation::SubtractionSuffix
            | NomenclatureOperation::SubtractionEndingChange
            | NomenclatureOperation::DehydroOrNor
            | NomenclatureOperation::RingAssembly
            | NomenclatureOperation::ConjunctiveJuxtaposition
            | NomenclatureOperation::RingFormation
            | NomenclatureOperation::Multiplication
            | NomenclatureOperation::Fusion
            | NomenclatureOperation::NaturalProductDeOrDes
            | NomenclatureOperation::Anhydro
    )
}

pub fn skeletal_replacement_name(
    parent: &str,
    replacements: &[(usize, &str)],
) -> Result<String, String> {
    // P-13.2.1.1/P-15.4: skeletal replacement is expressed by locanted replacement "a" prefixes.
    nonempty(parent, "parent")?;
    if replacements.is_empty()
        || replacements
            .iter()
            .any(|(locant, prefix)| *locant == 0 || prefix.is_empty() || !prefix.ends_with('a'))
    {
        return Err("P-13.2/P-15.4 replacement requires locanted a-prefixes".into());
    }
    let seniority = |prefix: &str| {
        [
            "fluora", "chlora", "broma", "ioda", "astata", "oxa", "thia", "selena", "tellura",
            "polona", "aza", "phospha", "arsa", "stiba", "bisma", "carba", "sila", "germa",
            "stanna", "plumba", "bora", "alumina", "galla", "inda", "thalla",
        ]
        .iter()
        .position(|candidate| *candidate == prefix)
        .unwrap_or(usize::MAX)
    };
    let mut groups: Vec<(&str, Vec<usize>)> = Vec::new();
    for (locant, prefix) in replacements {
        if let Some((_, locants)) = groups.iter_mut().find(|(seen, _)| seen == prefix) {
            locants.push(*locant);
        } else {
            groups.push((*prefix, vec![*locant]));
        }
    }
    groups.sort_by_key(|(prefix, _)| (seniority(prefix), *prefix));
    let mut components = Vec::with_capacity(groups.len());
    for (prefix, mut locants) in groups {
        locants.sort_unstable();
        let count = locants.len();
        let locant_text = locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let multiplier = if count == 1 {
            String::new()
        } else {
            basic_numerical_term(count)?
        };
        components.push(format!("{locant_text}-{multiplier}{prefix}"));
    }
    let head = components.join("-");
    Ok(format!("{head}{parent}"))
}

pub fn additive_hydro_name(parent: &str, locants: &[usize]) -> Result<String, String> {
    // P-13.3.1: additive hydro prefixes record added hydrogen at explicit locants.
    if locants.is_empty() {
        return Err("P-13.3.1 additive hydro requires hydrogen-addition locants".into());
    }
    let prefix = if locants.len() == 1 {
        "hydro".into()
    } else {
        format!("{}hydro", basic_numerical_term(locants.len())?)
    };
    Ok(format!(
        "{}-{prefix}{parent}",
        locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",")
    ))
}

pub fn additive_ionic_suffix(parent: &str, hydron: bool) -> Result<String, String> {
    // P-13.3.2: additive suffixes can express addition of hydron or related ionic particles.
    suffixed(parent, if hydron { "ium" } else { "uide" }, &[])
}

pub fn subtractive_suffix(parent: &str, loss: &str) -> Result<String, String> {
    // P-13.4.1: subtractive suffixes distinguish loss of hydrogen, hydron, or hydride.
    let suffix = match loss {
        "H-radical" => "yl",
        "hydron" => "ide",
        "hydride" => "ylium",
        _ => return Err("P-13.4.1 unsupported subtractive particle".into()),
    };
    suffixed(parent, suffix, &[])
}

pub fn subtractive_parent_name(parent: &str, loss: &str) -> Result<String, String> {
    // P-13.4.1 examples operate on completed parent names, so the parent ending must
    // be transformed rather than blindly appending the cumulative suffix.
    nonempty(parent, "subtractive parent")?;
    match loss {
        "H-radical" => parent
            .strip_suffix("ane")
            .map(|stem| format!("{stem}yl"))
            .ok_or_else(|| "P-13.4.1 radical example requires an ane parent".into()),
        "hydron" => parent
            .strip_suffix('e')
            .map(|stem| format!("{stem}ide"))
            .ok_or_else(|| "P-13.4.1 anion example requires a terminal e".into()),
        "hydride" => parent
            .strip_suffix("ane")
            .map(|stem| format!("{stem}ylium"))
            .ok_or_else(|| "P-13.4.1 cation example requires an ane parent".into()),
        _ => Err("P-13.4.1 unsupported subtractive particle".into()),
    }
}

pub fn change_ending(parent: &str, old: &str, new: &str) -> Result<String, String> {
    // P-13.4.2: subtractive operation may be expressed by changing an ending, not by adding an
    // ordinary substitutive characteristic suffix.
    let stem = parent
        .strip_suffix(old)
        .ok_or("P-13.4.2 old ending is absent")?;
    nonempty(new, "new ending")?;
    Ok(format!("{stem}{new}"))
}

pub fn dehydro_or_nor(parent: &str, locants: &[usize], nor: bool) -> Result<String, String> {
    // P-13.4.3: dehydro/nor prefixes encode subtractive removal and therefore require locants.
    if locants.is_empty() {
        return Err("P-13.4.3 requires locants".into());
    }
    let locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let count = locants.matches(',').count() + 1;
    let operation = if nor { "nor" } else { "dehydro" };
    let prefix = if count == 1 {
        operation.into()
    } else {
        format!("{}{operation}", basic_numerical_term(count)?)
    };
    Ok(format!("{locants}-{prefix}{parent}"))
}

pub fn ring_assembly_name(parent: &str, count: usize) -> Result<String, String> {
    // P-13.5.1: ring assembly joins two or more identical ring units.
    if count < 2 {
        return Err("P-13.5.1 ring assembly requires at least two units".into());
    }
    Ok(format!("{}{parent}", assembly_numerical_term(count)?))
}

pub fn ring_assembly_name_with_locants(
    parent: &str,
    attachment_locants: &[&str],
) -> Result<String, String> {
    // P-13.5.1: each joined ring component has its own differentiated locant domain.
    if attachment_locants.len() < 2 || attachment_locants.iter().any(|locant| locant.is_empty()) {
        return Err("P-13.5.1 ring assembly requires at least two attachment locants".into());
    }
    Ok(format!(
        "{}-{}{}",
        attachment_locants.join(","),
        assembly_numerical_term(attachment_locants.len())?,
        parent
    ))
}

pub fn conjunctive_name(ring: &str, chain: &str, suffix: &str) -> Result<String, String> {
    // P-13.5.2: conjunctive operation juxtaposes ring and chain components before the suffix.
    for (value, role) in [(ring, "ring"), (chain, "chain"), (suffix, "suffix")] {
        nonempty(value, role)?;
    }
    Ok(format!("{ring}{chain}{suffix}"))
}

pub fn cyclize(parent: &str, locants: Option<(usize, usize)>) -> Result<String, String> {
    // P-13.5.3: cyclization forms a ring from a parent; explicit locants must be distinct when
    // supplied.
    nonempty(parent, "parent")?;
    Ok(match locants {
        Some((first, second)) if first > 0 && second > 0 && first != second => {
            format!("{first},{second}-cyclo{parent}")
        }
        Some(_) => {
            return Err("P-13.5.3 ring-formation locants must be distinct and positive".into());
        }
        None => format!("cyclo{parent}"),
    })
}

pub fn multiplicative_parent_name(
    parent: &str,
    multiplier: &str,
    locant_sets: &[&str],
) -> Result<String, String> {
    // P-13.6/P-15.3: multiplicative nomenclature repeats parent structures linked by a multivalent
    // group; it is not the same as an ordinary di-/tri- prefix on one parent.
    nonempty(parent, "parent")?;
    nonempty(multiplier, "multiplicative group")?;
    if locant_sets.len() < 2 || locant_sets.iter().any(|locant| locant.is_empty()) {
        return Err("P-13.6/P-15.3 multiplicative names require two or more locant domains".into());
    }
    Ok(format!(
        "{}-{multiplier}{}{parent}",
        locant_sets.join(","),
        basic_numerical_term(locant_sets.len())?
    ))
}

pub fn fusion_name(attached: &str, parent: &str, descriptor: &str) -> Result<String, String> {
    // P-13.7: fusion operation joins ring systems and therefore requires both components plus the
    // fusion descriptor.
    for (value, role) in [
        (attached, "attached component"),
        (parent, "parent"),
        (descriptor, "fusion descriptor"),
    ] {
        nonempty(value, role)?;
    }
    Ok(format!("{attached}[{descriptor}]{parent}"))
}

pub fn natural_product_removal(
    parent: &str,
    removed: &str,
    use_des: bool,
) -> Result<String, String> {
    // P-13.8.1: natural-product de/des operations record removal from a named parent framework.
    nonempty(parent, "natural-product parent")?;
    nonempty(removed, "removed group")?;
    // P-13.8.1: `de` is nondetachable (demethylmorphine), whereas `des` is followed by a
    // hyphenated locant/group expression (des-7-proline-oxytocin).
    if use_des {
        Ok(format!("des-{removed}-{parent}"))
    } else {
        Ok(format!("de{removed}{parent}"))
    }
}

pub fn natural_product_deoxy_name(
    parent: &str,
    oxygen_locants: &[usize],
) -> Result<String, String> {
    // P-13.8.1.1 exception: deoxy removes O from an OH group and reconnects
    // the hydrogen; the locant belongs immediately before the detachable prefix.
    nonempty(parent, "deoxy parent")?;
    if oxygen_locants.is_empty() || oxygen_locants.contains(&0) {
        return Err("P-13.8.1.1 deoxy requires positive hydroxy-group locants".into());
    }
    Ok(format!(
        "{}-deoxy-{parent}",
        oxygen_locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",")
    ))
}

pub fn anhydro_name(parent: &str, first: usize, second: usize) -> Result<String, String> {
    // P-13.8.2: anhydro names require two distinct hydroxy positions that form the internal ether.
    if first == 0 || second == 0 || first == second {
        return Err("P-13.8.2 anhydro requires two distinct hydroxy locants".into());
    }
    Ok(format!("{first},{second}-anhydro-{parent}"))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LocantOmissionContext {
    // P-14.3.4.1: terminal locants can be omitted for specified acyclic mono-/dicarboxylic-acid
    // families and corresponding derivatives when the terminal positions are fixed by the class.
    TerminalAcyclicMonoOrDiCharacteristicGroup,
    // P-14.3.4.2: locant 1 can be omitted in the listed single-position parent contexts.
    PositionOneUniqueParent,
    // P-14.3.4.3: monosubstituted symmetric parents with one kind of substitutable hydrogen do not
    // need a locant.
    SymmetricSingleHydrogenKind,
    // P-14.3.4.4: locants can be omitted when moving/interchanging the feature cannot generate a
    // different isomer.
    NoPositionalIsomerPossible,
    // P-14.3.4.5: if all substitutable positions are substituted or modified uniformly, locants are
    // omitted and multiplicity carries the count.
    CompletelyAndUniformlyModified,
    // P-14.3.4.6: parent compounds omit locants when all substitutable hydrogens share one locant.
    AllHydrogensShareOneLocant,
}

pub const fn locant_may_be_omitted(context: LocantOmissionContext) -> bool {
    // P-14.3.4: locants may be omitted only in the named contexts where the section makes omission
    // prescriptive for preferred IUPAC names.
    matches!(
        context,
        LocantOmissionContext::TerminalAcyclicMonoOrDiCharacteristicGroup
            | LocantOmissionContext::PositionOneUniqueParent
            | LocantOmissionContext::SymmetricSingleHydrogenKind
            | LocantOmissionContext::NoPositionalIsomerPossible
            | LocantOmissionContext::CompletelyAndUniformlyModified
            | LocantOmissionContext::AllHydrogensShareOneLocant
    )
}

pub fn position_locant(
    stem: &str,
    locant: &str,
    name_part: &str,
    contracted: bool,
) -> Result<String, String> {
    nonempty(stem, "stem")?;
    nonempty(locant, "locant")?;
    nonempty(name_part, "name part")?;
    Ok(if contracted {
        format!("{locant}-{stem}{name_part}")
    } else {
        format!("{stem}-{locant}-{name_part}")
    })
}

pub fn validate_complete_locants(required: &[&str], cited: &[&str]) -> Result<(), String> {
    let mut required = required.to_vec();
    let mut cited = cited.to_vec();
    required.sort_unstable();
    cited.sort_unstable();
    if required == cited {
        Ok(())
    } else {
        Err("P-14.3.3 preferred names cite every essential locant in the structural unit".into())
    }
}

pub fn compare_locant_sets(a: &[usize], b: &[usize]) -> Result<Ordering, String> {
    // P-14.3.5: cite each set in increasing order and compare term by term at
    // the first point of difference. A shorter otherwise-identical set is lower.
    if a.contains(&0) || b.contains(&0) {
        return Err("P-14.3.5 locant sets require positive locants".into());
    }
    let mut a = a.to_vec();
    let mut b = b.to_vec();
    a.sort_unstable();
    b.sort_unstable();
    Ok(a.cmp(&b))
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
enum NumericLocantTail {
    Plain,
    Primed(usize),
    Fused {
        letter: char,
        primes: usize,
        superscripts: Vec<u8>,
    },
    Superscript(Vec<u8>),
    Compound(usize),
    Other(String),
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
enum LowestLocantKey {
    // P-14.3.5: italic capital/lower-case letter locants precede Greek locants.
    ItalicLetter {
        symbol: String,
        // P-14.3.5/P-66.1.1.3.1.2: N′¹ follows N¹, before N³.
        // Compare multi-digit indices numerically, not digit by digit.
        superscripts: (usize, Vec<u8>),
        primes: usize,
    },
    // P-14.3.5: Greek locants follow italic Roman-letter locants and precede numerals.
    Greek {
        letter: char,
        primes: usize,
        superscripts: Vec<u8>,
    },
    Numeric {
        number: usize,
        tail: NumericLocantTail,
    },
}

fn superscript_digit(character: char) -> Option<u8> {
    match character {
        '⁰' => Some(0),
        '¹' => Some(1),
        '²' => Some(2),
        '³' => Some(3),
        '⁴' => Some(4),
        '⁵' => Some(5),
        '⁶' => Some(6),
        '⁷' => Some(7),
        '⁸' => Some(8),
        '⁹' => Some(9),
        _ => None,
    }
}

fn split_superscripts(value: &str) -> Option<Vec<u8>> {
    let digits = value
        .chars()
        .map(superscript_digit)
        .collect::<Option<Vec<_>>>()?;
    (!digits.is_empty()).then_some(digits)
}

fn composite_lowest_locant_key(value: &str) -> Result<LowestLocantKey, String> {
    let digit_end = value
        .char_indices()
        .find(|(_, character)| !character.is_ascii_digit())
        .map_or(value.len(), |(index, _)| index);
    if digit_end > 0 {
        let number = value[..digit_end]
            .parse::<usize>()
            .map_err(|_| "P-14.3.5 invalid numeric composite locant")?;
        let tail = &value[digit_end..];
        if let Some(superscripts) = split_superscripts(tail) {
            return Ok(LowestLocantKey::Numeric {
                number,
                tail: NumericLocantTail::Superscript(superscripts),
            });
        }
        let mut characters = tail.chars();
        if let Some(letter) = characters.next()
            && letter.is_ascii_lowercase()
        {
            let remainder = characters.as_str();
            let superscripts = if remainder.is_empty() {
                Vec::new()
            } else {
                split_superscripts(remainder).ok_or("P-14.3.5 invalid fused-locant superscript")?
            };
            return Ok(LowestLocantKey::Numeric {
                number,
                tail: NumericLocantTail::Fused {
                    letter,
                    primes: 0,
                    superscripts,
                },
            });
        }
        return Ok(LowestLocantKey::Numeric {
            number,
            tail: NumericLocantTail::Other(tail.into()),
        });
    }

    let mut characters = value.chars();
    let first = characters.next().ok_or("P-14.3.5 empty composite locant")?;
    if first.is_ascii_uppercase() || first.is_ascii_lowercase() {
        let mut symbol = first.to_string();
        if first.is_ascii_uppercase()
            && characters
                .clone()
                .next()
                .is_some_and(|character| character.is_ascii_lowercase())
        {
            symbol.push(characters.next().unwrap());
        }
        let remainder = characters.as_str();
        let superscripts = remainder
            .trim_matches('′')
            .chars()
            .map(superscript_digit)
            .collect::<Option<Vec<_>>>()
            .ok_or("P-14.3.5 invalid letter-locant superscript")?;
        let primes = remainder
            .chars()
            .filter(|character| *character == '′')
            .count();
        return Ok(LowestLocantKey::ItalicLetter {
            symbol,
            primes,
            superscripts: (superscripts.len(), superscripts),
        });
    }
    if ('α'..='ω').contains(&first) {
        let remainder = characters.as_str();
        let superscripts = remainder
            .trim_end_matches('′')
            .chars()
            .map(superscript_digit)
            .collect::<Option<Vec<_>>>()
            .ok_or("P-14.3.5 invalid Greek-locant superscript")?;
        let primes = remainder
            .chars()
            .filter(|character| *character == '′')
            .count();
        return Ok(LowestLocantKey::Greek {
            letter: first,
            primes,
            superscripts,
        });
    }
    Err("P-14.3.5 unsupported composite locant ordering form".into())
}

fn lowest_locant_key(locant: &Locant) -> Result<LowestLocantKey, String> {
    match locant {
        Locant::Arabic(number) if *number > 0 => Ok(LowestLocantKey::Numeric {
            number: *number,
            tail: NumericLocantTail::Plain,
        }),
        Locant::Primed { number, primes } if *number > 0 && *primes > 0 => {
            Ok(LowestLocantKey::Numeric {
                number: *number,
                tail: NumericLocantTail::Primed(*primes),
            })
        }
        Locant::Fused {
            number,
            primes,
            letter,
        } if *number > 0 && letter.is_ascii_lowercase() => Ok(LowestLocantKey::Numeric {
            number: *number,
            tail: NumericLocantTail::Fused {
                letter: *letter,
                primes: *primes,
                superscripts: Vec::new(),
            },
        }),
        Locant::ItalicElement(symbol) => Ok(LowestLocantKey::ItalicLetter {
            symbol: symbol.clone(),
            primes: 0,
            superscripts: (0, Vec::new()),
        }),
        Locant::LetterPrimed { symbol, primes } if *primes > 0 => {
            let key = if symbol.chars().count() == 1
                && symbol
                    .chars()
                    .next()
                    .is_some_and(|letter| ('α'..='ω').contains(&letter))
            {
                LowestLocantKey::Greek {
                    letter: symbol.chars().next().unwrap(),
                    primes: *primes,
                    superscripts: Vec::new(),
                }
            } else {
                LowestLocantKey::ItalicLetter {
                    symbol: symbol.clone(),
                    primes: *primes,
                    superscripts: (0, Vec::new()),
                }
            };
            Ok(key)
        }
        Locant::Greek(letter) => Ok(LowestLocantKey::Greek {
            letter: *letter,
            primes: 0,
            superscripts: Vec::new(),
        }),
        Locant::Compound { outer, inner } if *outer > 0 && *inner > 0 => {
            Ok(LowestLocantKey::Numeric {
                number: *outer,
                tail: NumericLocantTail::Compound(*inner),
            })
        }
        Locant::Composite(value) => composite_lowest_locant_key(value),
        _ => Err("P-14.3.5 locants must be valid positive locants".into()),
    }
}

pub fn compare_typed_locant_sets(a: &[Locant], b: &[Locant]) -> Result<Ordering, String> {
    // P-14.3.5: canonicalize each complete locant set, including primed,
    // number-letter, composite, italic-letter, and Greek forms, then compare
    // term by term at the first point of difference.
    let mut left = a
        .iter()
        .map(lowest_locant_key)
        .collect::<Result<Vec<_>, _>>()?;
    let mut right = b
        .iter()
        .map(lowest_locant_key)
        .collect::<Result<Vec<_>, _>>()?;
    left.sort();
    right.sort();
    Ok(left.cmp(&right))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum NumberingFeature {
    // P-14.4(a): fixed parent numbering is used before other low-locant choices.
    FixedParentHydride,
    // P-14.4(a) note: heteroatoms in chains are treated as part of the parent hydride and outrank
    // suffixes for numbering; heteroatoms in rings follow the same parent-hydride idea.
    Heteroatom,
    // P-14.4(b): indicated hydrogen for unsubstituted compounds.
    IndicatedHydrogen,
    // P-14.4(c): principal characteristic groups and free valences expressed by suffixes.
    PrincipalCharacteristicGroup,
    // P-14.4(d): added indicated hydrogen is considered after suffixes/free valences and before
    // hydro/dehydro and multiple-bond features.
    AddedIndicatedHydrogen,
    // P-14.4(e): hydro/dehydro prefixes precede the multiple-bond low-locant comparison.
    HydroDehydro,
    // P-14.4(e): ene/yne endings; multiple bonds are considered before the detailed
    // double-bond tie-break.
    MultipleBond,
    // P-14.4(f): detachable alphabetized prefixes considered as a numerical locant set.
    Substituent,
    // P-14.4(g): after prefix locant sets tie, the prefix cited first receives lower locants.
    FirstCitedPrefix,
    // P-14.4(h): nonstandard valence states of the same skeletal atom receive lower locants, with
    // higher nonstandard valence preferred if needed.
    NonstandardBondingNumber,
    // P-14.4(i): isotopic modification locants precede stereochemical descriptor tie-breaks.
    IsotopicModification,
    // P-14.4(j): stereochemical descriptor preferences are the final numbering tie-breaker here.
    StereochemicalDescriptor,
}

pub fn compare_numbering_feature(a: NumberingFeature, b: NumberingFeature) -> Ordering {
    a.cmp(&b)
}

pub fn compare_multiple_bond_numberings(
    all_multiple_bonds_a: &[usize],
    double_bonds_a: &[usize],
    all_multiple_bonds_b: &[usize],
    double_bonds_b: &[usize],
) -> Result<Ordering, String> {
    // P-14.4(e)(ii): compare all multiple-bond locants as one set first;
    // only an exact tie permits the double-bond locant set to decide.
    Ok(
        compare_locant_sets(all_multiple_bonds_a, all_multiple_bonds_b)?
            .then(compare_locant_sets(double_bonds_a, double_bonds_b)?),
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NonstandardBondingSite {
    pub locant: usize,
    pub bonding_number: u8,
}

pub fn compare_nonstandard_bonding_numberings(
    a: &[NonstandardBondingSite],
    b: &[NonstandardBondingSite],
) -> Result<Ordering, String> {
    // P-14.4(h): nonstandard states of the same skeletal element receive the
    // lower locants; when two nonstandard states compete, the higher bonding
    // number receives the lower locant.
    if a.iter()
        .chain(b)
        .any(|site| site.locant == 0 || site.bonding_number == 0)
    {
        return Err("P-14.4(h) nonstandard-bonding numbering requires positive values".into());
    }
    let left_locants = a.iter().map(|site| site.locant).collect::<Vec<_>>();
    let right_locants = b.iter().map(|site| site.locant).collect::<Vec<_>>();
    let locant_order = compare_locant_sets(&left_locants, &right_locants)?;
    if locant_order != Ordering::Equal {
        return Ok(locant_order);
    }
    let ranked = |sites: &[NonstandardBondingSite]| {
        let mut sites = sites.to_vec();
        sites.sort_by_key(|site| site.locant);
        sites
            .into_iter()
            .map(|site| std::cmp::Reverse(site.bonding_number))
            .collect::<Vec<_>>()
    };
    Ok(ranked(a).cmp(&ranked(b)))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IsotopicNumberingSite {
    pub locant: usize,
    pub atomic_number: u8,
    pub mass_number: u16,
}

pub fn compare_isotopic_numberings(
    a: &[IsotopicNumberingSite],
    b: &[IsotopicNumberingSite],
) -> Result<Ordering, String> {
    // P-14.4(i): first minimize all isotopically modified locants as a set.
    if a.iter()
        .chain(b)
        .any(|site| site.locant == 0 || site.atomic_number == 0 || site.mass_number == 0)
    {
        return Err("P-14.4(i) isotope numbering requires positive locants and nuclides".into());
    }
    let left_locants = a.iter().map(|site| site.locant).collect::<Vec<_>>();
    let right_locants = b.iter().map(|site| site.locant).collect::<Vec<_>>();
    let locant_order = compare_locant_sets(&left_locants, &right_locants)?;
    if locant_order != Ordering::Equal {
        return Ok(locant_order);
    }

    // If the modified-locant sets tie, higher atomic number receives the lower
    // locant; for isotopes of the same element, higher mass number does.
    let ranked = |sites: &[IsotopicNumberingSite]| {
        let mut sites = sites.to_vec();
        sites.sort_by_key(|site| site.locant);
        sites
            .into_iter()
            .map(|site| {
                (
                    std::cmp::Reverse(site.atomic_number),
                    std::cmp::Reverse(site.mass_number),
                )
            })
            .collect::<Vec<_>>()
    };
    Ok(ranked(a).cmp(&ranked(b)))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NumberingStereodescriptor {
    Z,
    R,
    M,
    LowerR,
    E,
    S,
    P,
    LowerS,
    Cis,
    Trans,
    Reference,
    LowerC,
    LowerT,
}

pub const fn stereodescriptor_numbering_rank(descriptor: NumberingStereodescriptor) -> u8 {
    // P-14.4(j): preferred CIP descriptors Z/R/M/r receive lower locants
    // than E/S/P/s; those CIP groups precede the non-CIP cis/trans and
    // reference/r,c,t descriptor family.
    match descriptor {
        NumberingStereodescriptor::Z
        | NumberingStereodescriptor::R
        | NumberingStereodescriptor::M
        | NumberingStereodescriptor::LowerR => 0,
        NumberingStereodescriptor::E
        | NumberingStereodescriptor::S
        | NumberingStereodescriptor::P
        | NumberingStereodescriptor::LowerS => 1,
        NumberingStereodescriptor::Cis
        | NumberingStereodescriptor::Trans
        | NumberingStereodescriptor::Reference
        | NumberingStereodescriptor::LowerC
        | NumberingStereodescriptor::LowerT => 2,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StereochemicalNumberingSite {
    pub locant: usize,
    pub descriptor: NumberingStereodescriptor,
}

pub fn compare_stereochemical_numberings(
    a: &[StereochemicalNumberingSite],
    b: &[StereochemicalNumberingSite],
) -> Result<Ordering, String> {
    if a.iter().chain(b).any(|site| site.locant == 0) {
        return Err("P-14.4(j) stereochemical numbering requires positive locants".into());
    }
    for rank in 0..=2 {
        let left = a
            .iter()
            .filter(|site| stereodescriptor_numbering_rank(site.descriptor) == rank)
            .map(|site| site.locant)
            .collect::<Vec<_>>();
        let right = b
            .iter()
            .filter(|site| stereodescriptor_numbering_rank(site.descriptor) == rank)
            .map(|site| site.locant)
            .collect::<Vec<_>>();
        let order = compare_locant_sets(&left, &right)?;
        if order != Ordering::Equal {
            return Ok(order);
        }
    }
    Ok(Ordering::Equal)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CitationKey {
    pub roman: String,
    pub italic: String,
    pub greek: String,
    pub primary_locants: Vec<usize>,
}

pub fn compare_citation_keys(a: &CitationKey, b: &CitationKey) -> Ordering {
    // P-14.5.3/P-14.5.4: compare Roman prefix letters first; only if they do not decide the
    // citation order do italic/Greek letters and then the locant set at the first point of
    // difference participate.
    a.roman
        .cmp(&b.roman)
        .then_with(|| a.italic.cmp(&b.italic))
        .then_with(|| a.greek.cmp(&b.greek))
        .then_with(|| a.primary_locants.cmp(&b.primary_locants))
}

pub fn strip_multiplicative_prefix(value: &str) -> &str {
    // P-14.5.1: for simple prefixes, multiplicative prefixes are inserted after the alphabetical
    // order has been established and therefore do not change that order.
    // P-14.2.1 supplies systematic basic terms through 9999, so limiting this
    // operation to mono- through nona- would make higher multiplied simple
    // prefixes sort under the numerical term rather than under the base prefix.
    value
        .char_indices()
        .map(|(index, _)| index)
        .chain(std::iter::once(value.len()))
        .filter(|index| *index > 0 && *index < value.len())
        .filter_map(|index| {
            parse_basic_numerical_term(&value[..index])
                .ok()
                .map(|_| &value[index..])
        })
        .last()
        .unwrap_or(value)
}

pub fn simple_prefix_citation_key(prefix: &str, locants: &[usize]) -> Result<CitationKey, String> {
    // P-14.5.1/P-14.5.4: simple-prefix order ignores an initial multiplicative prefix, then uses
    // the lowest locants only when two prefixes consist of identical Roman letters.
    let roman = strip_multiplicative_prefix(prefix).trim();
    if roman.is_empty() || locants.contains(&0) {
        return Err("P-14.5 simple prefix citation requires a name and positive locants".into());
    }
    let mut primary_locants = locants.to_vec();
    primary_locants.sort_unstable();
    Ok(CitationKey {
        roman: roman.to_ascii_lowercase(),
        italic: String::new(),
        greek: String::new(),
        primary_locants,
    })
}

/// P-14.5.2: order a substituent prefix by the first letter of its complete prefix name.
///
/// Locants and enclosing marks identify positions/domains; they do not replace the complete
/// substituent-prefix name for alphabetic ordering. In contrast to P-14.5.1/P-14.5.4, this
/// function does not remove a prefix such as `di` from a compound substituent name.
pub fn complete_substituent_prefix_key(prefix: &str) -> Result<String, String> {
    let value = prefix.trim();
    if value.is_empty() {
        return Err("P-14.5.2 substituent prefix cannot be empty".into());
    }
    let start = value
        .char_indices()
        .find_map(|(index, character)| character.is_alphabetic().then_some(index))
        .ok_or_else(|| "P-14.5.2 substituent prefix must contain a name word".to_string())?;
    Ok(value[start..]
        .chars()
        .filter(|character| character.is_alphanumeric())
        .flat_map(char::to_lowercase)
        .collect())
}

pub fn compare_complete_substituent_prefix_names(a: &str, b: &str) -> Result<Ordering, String> {
    Ok(complete_substituent_prefix_key(a)?.cmp(&complete_substituent_prefix_key(b)?))
}

fn substitutive_prefix_order_key(prefix: &str) -> Result<String, String> {
    let value = prefix.trim();
    if value.starts_with('(') {
        // P-14.5.2: compound substituent prefixes are alphabetized by the complete substituent name
        // inside the enclosing marks; do not strip a leading di-/tri- from that complete name.
        complete_substituent_prefix_key(value)
    } else {
        // P-14.5.1: simple prefixes ignore an inserted multiplicative prefix for citation order.
        let stripped = strip_multiplicative_prefix(value);
        if stripped.is_empty() {
            return Err("P-14.5.1 simple prefix cannot be empty".into());
        }
        Ok(stripped
            .chars()
            .filter(|character| character.is_alphanumeric())
            .flat_map(char::to_lowercase)
            .collect())
    }
}

pub fn compare_nonalphanumeric(a: char, b: char) -> Ordering {
    fn rank(character: char) -> u8 {
        if character.is_ascii_alphanumeric() {
            // P-14.6: letters or numbers are preferred to nonalphanumerical characters.
            return 0;
        }
        match character {
            // P-14.6 decreasing priority: braces, square brackets, parentheses, periods, commas,
            // semicolons, colons, hyphens.
            '{' | '}' => 1,
            '[' | ']' => 2,
            '(' | ')' => 3,
            '.' => 4,
            ',' => 5,
            ';' => 6,
            ':' => 7,
            '-' => 8,
            _ => 9,
        }
    }
    rank(a).cmp(&rank(b))
}

pub fn compare_nonalphanumeric_sequences(a: &str, b: &str) -> Ordering {
    // P-14.6 compares the complete character streams from left to right after
    // P-14.5 has failed to distinguish their alphanumerical sequences.  It is
    // important not to filter punctuation first: the printed example is
    // decided by a Roman `a` opposite an opening parenthesis at the same
    // character position.
    let mut left = a.chars().flat_map(char::to_lowercase);
    let mut right = b.chars().flat_map(char::to_lowercase);
    loop {
        match (left.next(), right.next()) {
            (None, None) => return Ordering::Equal,
            (None, Some(_)) => return Ordering::Less,
            (Some(_), None) => return Ordering::Greater,
            (Some(left), Some(right)) if left == right => {}
            (Some(left), Some(right)) => {
                let order = match (left.is_ascii_alphanumeric(), right.is_ascii_alphanumeric()) {
                    (true, true) => left.cmp(&right),
                    _ => compare_nonalphanumeric(left, right),
                };
                if order != Ordering::Equal {
                    return order;
                }
            }
        }
    }
}

pub fn indicated_hydrogen_prefix(locants: &[usize]) -> Result<String, String> {
    // P-14.7.1: indicated hydrogen is cited before the parent name as locant + italic H.
    if locants.is_empty() {
        return Err("P-14.7.1 indicated hydrogen requires at least one locant".into());
    }
    Ok(locants
        .iter()
        .map(|locant| indicated_hydrogen(Some(&locant.to_string())).map(|value| value.plain_text()))
        .collect::<Result<Vec<_>, _>>()?
        .join(","))
}

pub fn added_indicated_hydrogen(locant: usize, hydrogen_locant: usize) -> Result<String, String> {
    // P-14.7.2: added indicated hydrogen is parenthesized after the structural-feature locant.
    if locant == 0 || hydrogen_locant == 0 {
        return Err("P-14.7.2 added indicated hydrogen requires positive locants".into());
    }
    Ok(format!("{locant}({hydrogen_locant}H)"))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AddedIndicatedHydrogenCitationContext {
    OrdinarySuffixOperation,
    TwoIdenticalGroupsSymmetricallyRemoveOneDoubleBond,
}

pub const fn cite_added_indicated_hydrogen(context: AddedIndicatedHydrogenCitationContext) -> bool {
    // P-14.7.2: the parenthesized added-H notation is normally required for
    // suffix-driven structural modification, but it is omitted in PINs when
    // two identical characteristic groups symmetrically remove one parent
    // double bond.
    matches!(
        context,
        AddedIndicatedHydrogenCitationContext::OrdinarySuffixOperation
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AdductComponentKind {
    // P-14.8.1: organic adduct components are ordered by organic seniority, not alphabetically.
    Organic { seniority: usize },
    // P-14.8.2: inorganic components follow organic components and use inorganic formula order.
    Inorganic { order: usize },
    // P-14.8.2: water, if present, is cited last.
    Water,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AdductComponent {
    pub name: String,
    pub proportion: usize,
    pub kind: AdductComponentKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AdductNameStatus {
    PreferredOrganic,
    GeneralMixedOrganicInorganic,
}

pub fn adduct_name_status(components: &[AdductComponent]) -> Result<AdductNameStatus, String> {
    if components.len() < 2 {
        return Err("P-14.8 adduct status requires at least two components".into());
    }
    // P-14.8.1-.2: an all-organic adduct can have a PIN, whereas the book
    // expressly withholds PIN status from a mixed organic/inorganic adduct.
    Ok(
        if components
            .iter()
            .all(|component| matches!(component.kind, AdductComponentKind::Organic { .. }))
        {
            AdductNameStatus::PreferredOrganic
        } else {
            AdductNameStatus::GeneralMixedOrganicInorganic
        },
    )
}

pub fn adduct_name(components: &[AdductComponent]) -> Result<String, String> {
    // P-14.8.1/P-14.8.2: adduct names cite ordered component names joined by em dashes and append
    // the component ratio as solidus-separated arabic numbers in parentheses.
    if components.len() < 2
        || components
            .iter()
            .any(|component| component.name.is_empty() || component.proportion == 0)
    {
        return Err("P-14.8 adducts require at least two named positive-ratio components".into());
    }
    let mut ordered = components.to_vec();
    ordered.sort_by_key(|component| match component.kind {
        AdductComponentKind::Organic { seniority } => (0, seniority),
        AdductComponentKind::Inorganic { order } => (1, order),
        AdductComponentKind::Water => (2, 0),
    });
    Ok(format!(
        "{} ({})",
        ordered
            .iter()
            .map(|component| component.name.as_str())
            .collect::<Vec<_>>()
            .join("—"),
        ordered
            .iter()
            .map(|component| component.proportion.to_string())
            .collect::<Vec<_>>()
            .join("/")
    ))
}

pub fn general_hydrate_name(
    compound: &str,
    water_numerator: usize,
    water_denominator: usize,
) -> Result<String, String> {
    // P-14.8.1-.2: PINs use adduct ratios. General nomenclature may instead
    // use hydrate with a numerical prefix, including the retained fractional
    // terms hemi (1/2) and sesqui (3/2).
    nonempty(compound, "hydrate compound")?;
    if water_numerator == 0 || water_denominator == 0 {
        return Err("P-14.8 hydrate proportions must be positive".into());
    }
    let prefix = match (water_numerator, water_denominator) {
        (1, 2) => "hemi".into(),
        (3, 2) => "sesqui".into(),
        (count, 1) => basic_numerical_term(count)?,
        _ => {
            return Err(
                "P-14.8 general hydrate word supports integral, hemi, or sesqui proportions".into(),
            );
        }
    };
    Ok(format!("{compound} {prefix}hydrate"))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParentStructureKind {
    // P-15.1.1: parent hydrides have only hydrogen attached to the skeletal parent.
    ParentHydride,
    // P-15.1.1/P-15.1.3: functionalized parent hydrides carry characteristic suffixes.
    FunctionalizedParentHydride,
    // P-15.1.2: functional parent compounds such as retained acids/phenols have separate
    // modification limits.
    FunctionalParentCompound,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalParentModification {
    DetachablePrefix,
    CumulativeSuffix,
    HydroOrDehydro,
    UnsaturationEndingChange,
    NondetachablePrefix,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalParentDomain {
    // P-15.1.2.1: systematic organic functional parents have the narrow modification
    // boundary represented in Fig. 1.2.
    SystematicOrganic,
    // P-15.1.2.2: natural-product functional parents use their specified cyclo/nor/homo,
    // hydro/dehydro, and ene/yne modifications.
    NaturalProduct,
}

pub fn validate_functional_parent_modification_in_domain(
    domain: FunctionalParentDomain,
    modification: FunctionalParentModification,
) -> Result<(), String> {
    if domain == FunctionalParentDomain::NaturalProduct {
        // P-15.1.2.2 permits all of these categories only where Chapter P-10
        // specifies the concrete natural-product modification.
        return Ok(());
    }
    match modification {
        FunctionalParentModification::DetachablePrefix
        | FunctionalParentModification::CumulativeSuffix => Ok(()),
        FunctionalParentModification::HydroOrDehydro => Err(
            "P-15.1.2.1 systematic functional parent compounds cannot be modified by hydro/dehydro prefixes"
                .into(),
        ),
        FunctionalParentModification::UnsaturationEndingChange => Err(
            "P-15.1.2.1 systematic functional parent compounds cannot be modified by ane/ene/yne ending changes"
                .into(),
        ),
        FunctionalParentModification::NondetachablePrefix => Err(
            "P-15.1.2.1 systematic functional parent compounds cannot be modified by nondetachable prefixes"
                .into(),
        ),
    }
}

pub fn validate_functional_parent_modification(
    modification: FunctionalParentModification,
) -> Result<(), String> {
    // Compatibility boundary: callers without a domain are the systematic-organic path.
    validate_functional_parent_modification_in_domain(
        FunctionalParentDomain::SystematicOrganic,
        modification,
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SuffixKind {
    // P-15.1.3: a functional suffix denotes the principal characteristic group and excludes other
    // characteristic groups from suffix expression.
    Functional,
    // P-15.1.3: cumulative suffixes for radicals/ions/substituent groups can combine with other
    // cumulative suffixes and with functional suffixes.
    Cumulative,
}

pub fn unsaturation_before_functional_suffix(
    stem: &str,
    unsaturation: &str,
    functional: &str,
) -> Result<String, String> {
    // P-15.1.4: ene/yne endings describe unsaturation before a functional suffix is attached.
    for (value, role) in [
        (stem, "stem"),
        (unsaturation, "unsaturation ending"),
        (functional, "functional suffix"),
    ] {
        nonempty(value, role)?;
    }
    Ok(format!("{stem}{unsaturation}{functional}"))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum PrefixLayer {
    Nondetachable,
    IndicatedHydrogen,
    HydroDehydro,
    Dehydro,
    Hydro,
    Subtractive,
    SkeletalReplacement,
    Substituent,
}

pub fn order_prefix_layers(prefixes: &[(PrefixLayer, &str)]) -> Result<Vec<String>, String> {
    // P-15.1.5: rendered names put detachable alphabetizable prefixes before hydro/dehydro
    // prefixes, and put those before nondetachable prefixes that are attached nearest the parent.
    fn render_rank(layer: PrefixLayer) -> u8 {
        match layer {
            PrefixLayer::Substituent => 0,
            // P-15.1.5.2: when both occur, dehydro precedes hydro.
            PrefixLayer::Dehydro => 1,
            PrefixLayer::Hydro | PrefixLayer::HydroDehydro => 2,
            // P-15.1.5.1.3: indicated H precedes every other
            // nondetachable prefix but remains behind detachable hydro/dehydro.
            PrefixLayer::IndicatedHydrogen => 3,
            PrefixLayer::Nondetachable
            | PrefixLayer::SkeletalReplacement
            | PrefixLayer::Subtractive => 4,
        }
    }
    if prefixes.iter().any(|(_, prefix)| prefix.is_empty()) {
        return Err("P-15.1.5 prefixes must be nonempty".into());
    }
    let mut prefixes = prefixes.to_vec();
    prefixes.sort_by_key(|(layer, _)| render_rank(*layer));
    Ok(prefixes
        .into_iter()
        .map(|(_, prefix)| prefix.into())
        .collect())
}

pub fn validate_name_indicators(
    locants: &[&str],
    multiplicative_prefixes: &[&str],
    descriptors: &[(&str, TextStyle)],
) -> Result<(), String> {
    // P-15.1.6: locants, multiplicative prefixes, and stereodescriptors are independent
    // nomenclatural indicators; empty indicators are not meaningful rule objects.
    if locants.iter().any(|value| value.is_empty())
        || multiplicative_prefixes.iter().any(|value| value.is_empty())
        || descriptors.iter().any(|(value, _)| value.is_empty())
    {
        return Err("P-15.1.6 nomenclatural indicators cannot be empty".into());
    }
    Ok(())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SubstitutivePrefix {
    /// Locants that attach the complete prefix to the selected parent.
    pub locants: Vec<String>,
    /// P-14.5.4 initial locants inside the prefix name, used only when the
    /// prefixes have identical Roman letters. These are deliberately distinct
    /// from parent-attachment locants such as `N` and `4`.
    pub citation_locants: Vec<String>,
    pub prefix: String,
}

fn parse_substitutive_prefix_locants(locants: &[String]) -> Result<Vec<Locant>, String> {
    let mut parsed = Vec::new();
    for locant_set in locants {
        for locant in locant_set.split(',') {
            parsed.push(
                Locant::parse(locant, TextStyle::Roman)
                    .or_else(|_| Locant::parse(locant, TextStyle::Italic))
                    .map_err(|error| {
                        format!("P-15.1.7 invalid prefix locant `{locant}`: {error}")
                    })?,
            );
        }
    }
    Ok(parsed)
}

/// P-15.1.7: construct the basic substitutive skeleton from ordered prefixes plus a parent.
///
/// This is the first-chapter construction rule only. Domain-specific parent choice, suffix
/// seniority, retained-name eligibility, and detailed numbering remain section-specific.
pub fn construct_substitutive_name(
    parent: &str,
    prefixes: &[SubstitutivePrefix],
) -> Result<String, String> {
    nonempty(parent, "parent")?;
    let mut prefixes = prefixes.to_vec();
    for prefix in &prefixes {
        nonempty(&prefix.prefix, "substitutive prefix")?;
        if prefix.locants.iter().any(String::is_empty)
            || prefix.citation_locants.iter().any(String::is_empty)
        {
            return Err("P-15.1.7 prefix locants cannot be empty".into());
        }
        parse_substitutive_prefix_locants(&prefix.locants)?;
        let parsed_locants = parse_substitutive_prefix_locants(&prefix.citation_locants)?;
        compare_typed_locant_sets(&parsed_locants, &parsed_locants)?;
    }
    prefixes.sort_by(|a, b| {
        // P-15.1.7.1.5 applies the P-14.5 citation order while assembling substitutive names:
        // simple prefixes use P-14.5.1, compound substituent prefixes use P-14.5.2, and locants
        // decide ties under P-14.5.4.
        substitutive_prefix_order_key(&a.prefix)
            .unwrap_or_default()
            .cmp(&substitutive_prefix_order_key(&b.prefix).unwrap_or_default())
            .then_with(|| {
                compare_complete_substituent_prefix_names(&a.prefix, &b.prefix)
                    .unwrap_or(Ordering::Equal)
            })
            .then_with(|| {
                let left = parse_substitutive_prefix_locants(&a.citation_locants)
                    .expect("P-15.1.7 locants were validated before sorting");
                let right = parse_substitutive_prefix_locants(&b.citation_locants)
                    .expect("P-15.1.7 locants were validated before sorting");
                compare_typed_locant_sets(&left, &right)
                    .expect("P-15.1.7 validated locants have a defined P-14.3.5 order")
            })
            .then_with(|| a.prefix.cmp(&b.prefix))
    });
    let mut rendered_prefixes = Vec::new();
    for prefix in prefixes {
        rendered_prefixes.push(if prefix.locants.is_empty() {
            prefix.prefix
        } else {
            format!("{}-{}", prefix.locants.join(","), prefix.prefix)
        });
    }
    let mut name = rendered_prefixes.join("-");
    name.push_str(parent);
    Ok(name)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedParentSubstitutability {
    FreelySubstitutable,
    CarbonOnly,
    CharacteristicGroupOnly,
    NotSubstitutable,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedNameSubstitutionType {
    Type1,
    Type2a,
    Type2b,
    Type2c,
    Type3,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedSubstitutionRequest {
    PrefixLowerThanImpliedCharacteristicGroup,
    CompulsoryPrefix,
    ClassSpecificType2cSubstitution,
    CharacteristicGroupFunctionalization,
    OtherSubstitution,
}

pub const fn validate_retained_name_substitution_type(
    substitution_type: RetainedNameSubstitutionType,
    request: RetainedSubstitutionRequest,
) -> Result<(), &'static str> {
    // P-15.1.8.1-.3: Type 1 is unlimited; Type 2a admits prefixes below the
    // explicitly/implied principal group; Type 2b admits only the compulsory-prefix
    // list; Type 2c is decided by its class rule; Type 3 forbids substitution but still
    // permits functionalization such as salts, esters, and anhydrides.
    match (substitution_type, request) {
        (RetainedNameSubstitutionType::Type1, _) => Ok(()),
        (
            RetainedNameSubstitutionType::Type2a,
            RetainedSubstitutionRequest::PrefixLowerThanImpliedCharacteristicGroup,
        )
        | (RetainedNameSubstitutionType::Type2b, RetainedSubstitutionRequest::CompulsoryPrefix)
        | (
            RetainedNameSubstitutionType::Type2c,
            RetainedSubstitutionRequest::ClassSpecificType2cSubstitution,
        )
        | (
            RetainedNameSubstitutionType::Type3,
            RetainedSubstitutionRequest::CharacteristicGroupFunctionalization,
        ) => Ok(()),
        _ => Err("P-15.1.8 retained-name substitution is outside the selected type"),
    }
}

pub fn validate_retained_substitution(
    policy: RetainedParentSubstitutability,
    on_skeletal_heteroatom: bool,
    replaces_characteristic_hydrogen: bool,
) -> Result<(), String> {
    // P-15.1.8: retained parents carry substitutability classes, from unlimited substitution to
    // limited characteristic-group or compulsory-prefix substitution and finally no substitution.
    let allowed = match policy {
        RetainedParentSubstitutability::FreelySubstitutable => true,
        RetainedParentSubstitutability::CarbonOnly => !on_skeletal_heteroatom,
        RetainedParentSubstitutability::CharacteristicGroupOnly => replaces_characteristic_hydrogen,
        RetainedParentSubstitutability::NotSubstitutable => false,
    };
    allowed
        .then_some(())
        .ok_or_else(|| "P-15.1.8 retained parent is not substitutable at the requested site".into())
}

pub fn functional_class_name(group_names: &[&str], class: &str) -> Result<String, String> {
    // P-15.2.1: functional-class names cite substituent group names as separate words before the
    // class name; equal/different groups are ordered before the class word is emitted.
    if group_names.is_empty() || group_names.iter().any(|name| name.is_empty()) || class.is_empty()
    {
        return Err("P-15.2.1 functional-class names require group names and a class".into());
    }
    let mut groups = group_names.to_vec();
    groups.sort_by(|left, right| {
        // P-15.2.1.2/P-14.5: different group names are cited in
        // alphanumerical order, not raw Unicode/punctuation order.
        compare_complete_substituent_prefix_names(left, right).unwrap_or(Ordering::Equal)
    });
    if groups.windows(2).all(|pair| pair[0] == pair[1]) && groups.len() > 1 {
        // P-15.2.1.2: equal groups on a divalent (or polyvalent) class are cited
        // once with the appropriate multiplicative prefix.
        Ok(format!(
            "{}{} {class}",
            basic_numerical_term(groups.len())?,
            groups[0]
        ))
    } else {
        Ok(format!("{} {class}", groups.join(" ")))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalClassFamily {
    Ester,
    AcylHalide,
    AcylPseudohalide,
    AlkylGlycoside,
    Other,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalClassNameStatus {
    PreferredIupac,
    ApprovedCarbohydrate,
    GeneralOnly,
}

pub const fn functional_class_name_status(
    family: FunctionalClassFamily,
) -> FunctionalClassNameStatus {
    // P-15.2.1.1: PIN functional-class names are restricted to esters,
    // acyl halides, and acyl pseudohalides. Alkyl glycosides are approved
    // carbohydrate names; the remaining class-word forms are general names.
    match family {
        FunctionalClassFamily::Ester
        | FunctionalClassFamily::AcylHalide
        | FunctionalClassFamily::AcylPseudohalide => FunctionalClassNameStatus::PreferredIupac,
        FunctionalClassFamily::AlkylGlycoside => FunctionalClassNameStatus::ApprovedCarbohydrate,
        FunctionalClassFamily::Other => FunctionalClassNameStatus::GeneralOnly,
    }
}

pub fn functional_modifier_name(parent: &str, modifier: &str) -> Result<String, String> {
    // P-15.2.2: functional modifiers are separate words after the parent/class name.
    separate_word(parent, modifier)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalModifierContext {
    AcyclicAnhydride,
    NitrogenOxide,
    NitrogenSulfide,
    NitrogenSelenide,
    NitrogenTelluride,
    Other,
}

pub const fn functional_modifier_name_status(
    context: FunctionalModifierContext,
) -> NameDesignation {
    // P-15.2.2: the separate-word modifier is the PIN method only for the
    // explicitly listed anhydride and N-chalcogenide families.
    match context {
        FunctionalModifierContext::AcyclicAnhydride
        | FunctionalModifierContext::NitrogenOxide
        | FunctionalModifierContext::NitrogenSulfide
        | FunctionalModifierContext::NitrogenSelenide
        | FunctionalModifierContext::NitrogenTelluride => NameDesignation::Preferred,
        FunctionalModifierContext::Other => NameDesignation::GeneralSystematic,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum PreferredFunctionalClass {
    Anhydride,
    Ester,
    AcylHalideOrPseudohalide,
}

pub fn choose_preferred_functional_class(
    classes: &[PreferredFunctionalClass],
) -> Result<PreferredFunctionalClass, String> {
    // P-15.2.3: the local PIN seniority sequence is anhydrides, esters,
    // then acyl halides and pseudohalides.
    classes
        .iter()
        .min()
        .copied()
        .ok_or_else(|| "P-15.2.3 preferred functional-class choice requires candidates".into())
}

pub fn choose_functional_class<'a>(classes: &'a [(&'a str, usize)]) -> Result<&'a str, String> {
    // P-15.2.3: when functional classes compete, choose by the seniority order supplied from P-41
    // or the relevant class-specific section.
    classes
        .iter()
        .min_by_key(|(_, seniority)| *seniority)
        .map(|(name, _)| *name)
        .ok_or_else(|| "P-15.2.3 functional-class seniority requires candidates".into())
}

pub fn validate_polyfunctional_class(functions: &[&str], _same_class: bool) -> Result<(), String> {
    // P-15.2.4: functional-class nomenclature is not recommended for polyfunctional
    // compounds. This applies even when the functions belong to the same class; the
    // preferred construction is substitutive.
    if functions.len() < 2 || functions.iter().any(|function| function.is_empty()) {
        return Err("P-15.2.4 polyfunctional compounds require multiple functions".into());
    }
    Err("P-15.2.4 polyfunctional compounds require substitutive nomenclature".into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeLinkSymmetry {
    Symmetric,
    Unsymmetric,
}

pub fn validate_multiplicative_domain(
    identical_parents: usize,
    symmetry: MultiplicativeLinkSymmetry,
    all_links_equivalent: bool,
) -> Result<(), String> {
    // P-15.3.0/P-15.3.1: multiplicative nomenclature is reserved for two or more identical parent
    // structures linked through a di- or polyvalent group with the expected link equivalence.
    if identical_parents < 2 {
        return Err(
            "P-15.3 multiplicative nomenclature requires identical parent structures".into(),
        );
    }
    if !all_links_equivalent {
        return Err(
            "P-15.3.1.1 identical parent structures must be attached by identical bonds".into(),
        );
    }
    match symmetry {
        MultiplicativeLinkSymmetry::Symmetric | MultiplicativeLinkSymmetry::Unsymmetric => Ok(()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeParentClass {
    CyclicParentHydride,
    NonhydrocarbonAcyclicParentHydride,
    FunctionalizedParentHydride,
    FunctionalParentCompound,
    AcyclicHydrocarbon,
}

pub const fn validate_multiplicative_parent_class(
    class: MultiplicativeParentClass,
) -> Result<(), &'static str> {
    // P-15.3.1.1(a-d): the first four classes are admitted.  Carbon content
    // does not itself exclude an acyclic parent hydride; only saturated and
    // unsaturated acyclic hydrocarbons are expressly excluded.
    match class {
        MultiplicativeParentClass::AcyclicHydrocarbon => {
            Err("P-15.3.1.1 excludes acyclic hydrocarbons as identical parent structures")
        }
        _ => Ok(()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimpleMultiplicativeGroup {
    Methylene,
    Oxy,
    Sulfanediyl,
    Peroxy,
    Disulfanediyl,
    Nitrilo,
}

impl SimpleMultiplicativeGroup {
    pub const fn preferred_prefix(self) -> &'static str {
        // P-15.3.1.2.1.1: preferred/preselected simple polyvalent prefixes.
        // In particular, use `peroxy`, not the obsolete `dioxy`, and
        // `sulfanediyl`/`disulfanediyl` rather than their general-name
        // alternatives `thio`/`dithio`.
        match self {
            Self::Methylene => "methylene",
            Self::Oxy => "oxy",
            Self::Sulfanediyl => "sulfanediyl",
            Self::Peroxy => "peroxy",
            Self::Disulfanediyl => "disulfanediyl",
            Self::Nitrilo => "nitrilo",
        }
    }

    pub const fn valence(self) -> usize {
        match self {
            Self::Nitrilo => 3,
            _ => 2,
        }
    }
}

pub const fn validate_nitrilo_attachments(
    attachment_count: usize,
    distinct_attachment_atoms: usize,
) -> Result<(), &'static str> {
    // P-15.3.1.2.1.1: nitrilo denotes –N< only when its three bonds end at
    // three different atoms.  The divalent –N= group is azanylylidene.
    if attachment_count != 3 {
        return Err("P-15.3.1.2.1.1 divalent nitrogen is azanylylidene, not nitrilo");
    }
    if distinct_attachment_atoms != 3 {
        return Err("P-15.3.1.2.1.1 nitrilo requires three different attachment atoms");
    }
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeGroupComplexity {
    Simple,
    CompoundOrComplex,
    Concatenated,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConcatenatedMultiplicativeGroup<'a> {
    /// Named groups from the central group outward toward an identical parent.
    pub components: &'a [&'a str],
    /// One structural signature per outward branch.  Equal signatures mean
    /// identical atom/bond sequences including any substitution.
    pub branch_signatures: &'a [&'a str],
    /// Whether the citation repeats a multiplicative term at a later component.
    pub repeats_multiplier: bool,
}

pub fn validate_concatenated_multiplicative_group(
    group: &ConcatenatedMultiplicativeGroup<'_>,
) -> Result<(), String> {
    // P-15.3.1.2.2.1: cite the central group first, followed by one
    // multiplicative prefix and the successive groups toward the identical
    // parents.  Multiplicative prefixes are not repeated on later groups.
    if group.components.len() < 2 || group.components.iter().any(|part| part.is_empty()) {
        return Err(
            "P-15.3.1.2.2.1 concatenation requires a central and a successive group".into(),
        );
    }
    if group.repeats_multiplier {
        return Err(
            "P-15.3.1.2.2.1 a concatenated multiplicative group uses only one multiplier".into(),
        );
    }
    // P-15.3.1.2.2.3: substitution is allowed only when every branch from the
    // central group to an identical parent retains the same atom/bond sequence.
    let Some(first) = group.branch_signatures.first() else {
        return Err("P-15.3.1.2.2.3 concatenation requires explicit branch signatures".into());
    };
    if first.is_empty() || group.branch_signatures.iter().any(|branch| branch != first) {
        return Err(
            "P-15.3.1.2.2.3 substituted concatenated branches must be structurally identical"
                .into(),
        );
    }
    Ok(())
}

pub fn orient_multipart_multiplicative_components(
    terminal_locant_sets: &[Vec<u32>],
) -> Result<Vec<usize>, String> {
    // P-15.3.1.2.2.4: number each component from the end nearest a multiplied
    // parent (unless fixed numbering applies), choose the orientation giving
    // the lowest terminal locants, and cite the multiplied-parent locants last.
    if terminal_locant_sets.len() < 2
        || terminal_locant_sets
            .iter()
            .any(|locants| locants.is_empty())
    {
        return Err(
            "P-15.3.1.2.2.4 multipart groups require terminal locants for every component".into(),
        );
    }
    let mut order: Vec<_> = (0..terminal_locant_sets.len()).collect();
    order.sort_by(|&left, &right| {
        terminal_locant_sets[left]
            .cmp(&terminal_locant_sets[right])
            .then(left.cmp(&right))
    });
    Ok(order)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MultiplicativeName<'a> {
    pub attachment_locants: &'a [&'a str],
    pub linking_group: &'a str,
    pub identical_parent_count: usize,
    pub identical_parent_name: &'a str,
    pub parent_is_mononuclear_hydride: bool,
    pub parent_needs_enclosure: bool,
    pub multiplier_style: MultiplicativeMultiplierStyle,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeMultiplierStyle {
    Basic,
    Complex,
}

pub fn form_multiplicative_name(spec: &MultiplicativeName<'_>) -> Result<String, String> {
    // P-15.3.1.3(a-d): attachment locants, linking group, numerical
    // multiplicative prefix, then one complete identical parent name.
    if spec.identical_parent_count < 2
        || spec.linking_group.is_empty()
        || spec.identical_parent_name.is_empty()
    {
        return Err(
            "P-15.3.1.3 requires a linking group and at least two identical parents".into(),
        );
    }
    if !spec.parent_is_mononuclear_hydride
        && (spec.attachment_locants.len() != spec.identical_parent_count
            || spec
                .attachment_locants
                .iter()
                .any(|locant| locant.is_empty()))
    {
        return Err(
            "P-15.3.1.3(a) requires one attachment locant for each identical parent".into(),
        );
    }
    let multiplier = match spec.multiplier_style {
        // P-14.2.1/P-15.3.1.3: identical simple parents use the complete
        // basic numerical-term series, not a hard-coded di/tri/tetra slice.
        MultiplicativeMultiplierStyle::Basic => basic_numerical_term(spec.identical_parent_count)?,
        // P-14.2.2/P-15.3.1.3: enclosed compound/complex parents use
        // bis/tris and the general -kis series.
        MultiplicativeMultiplierStyle::Complex => {
            complex_numerical_term(spec.identical_parent_count)?
        }
    };
    let locants = if spec.parent_is_mononuclear_hydride {
        String::new()
    } else {
        format!("{}-", spec.attachment_locants.join(","))
    };
    let parent = if spec.parent_needs_enclosure {
        format!("({})", spec.identical_parent_name)
    } else {
        spec.identical_parent_name.to_owned()
    };
    Ok(format!(
        "{locants}{}{multiplier}{parent}",
        spec.linking_group
    ))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PreferredMultiplicativeConstruction<'a> {
    pub syntax: MultiplicativeName<'a>,
    pub eligibility: P451EligibilityProfile,
    /// A real substitutive construction for the same graph. P-45.1 chooses
    /// between this and the generated multiplicative construction.
    pub substitutive_alternative: &'a str,
}

pub fn form_preferred_multiplicative_name(
    construction: &PreferredMultiplicativeConstruction<'_>,
) -> Result<String, String> {
    // P-15.3 constructs the candidate spelling; P-45.1 selects it over the
    // competing substitutive spelling only when the structural conditions
    // repeated in P-51.3.1 are satisfied.
    if construction.substitutive_alternative.trim().is_empty()
        || construction.syntax.identical_parent_count
            != construction.eligibility.identical_parent_structures
    {
        return Err(
            "P-45.1/P-51.3 selection requires one graph-consistent parent count and a substitutive alternative"
                .into(),
        );
    }
    let multiplicative_name = form_multiplicative_name(&construction.syntax)?;
    let multiplicative = P451MultiplicativeCandidate {
        name: multiplicative_name.clone(),
        name_use: MultiplicativeNameUse::Multiplicative,
        parent_is_alkane: construction.eligibility.parent_structures_are_alkanes,
        identical_parent_count: construction.eligibility.identical_parent_structures,
        identical_linking_bonds: construction.eligibility.identical_linking_bonds,
        symmetrically_substituted_units: construction.eligibility.symmetrically_substituted_units,
        identical_substituent_locants: construction.eligibility.identical_substituent_locants,
        identical_configurations: construction.eligibility.identical_configurations,
    };
    let substitutive = P451MultiplicativeCandidate {
        name: construction.substitutive_alternative.into(),
        name_use: MultiplicativeNameUse::Substitutive,
        parent_is_alkane: construction.eligibility.parent_structures_are_alkanes,
        identical_parent_count: 1,
        identical_linking_bonds: construction.eligibility.identical_linking_bonds,
        symmetrically_substituted_units: construction.eligibility.symmetrically_substituted_units,
        identical_substituent_locants: construction.eligibility.identical_substituent_locants,
        identical_configurations: construction.eligibility.identical_configurations,
    };
    let p45_candidates = [multiplicative, substitutive];
    let p45 = select_p45_1_multiplicative_candidate(&p45_candidates)?;
    if p45.name != multiplicative_name {
        return Err(format!(
            "P-45.1 requires the substitutive construction for these structural facts: {:?}",
            construction.eligibility
        ));
    }

    let p51_profile =
        |name: String, uses_multiplicative_nomenclature: bool| P51NameConstructionProfile {
            name,
            base: P51BaseNomenclature::Substitutive,
            functional_class_family: None,
            uses_functional_class_nomenclature: false,
            multiplicative: Some(construction.eligibility.into()),
            uses_multiplicative_nomenclature,
            multiplicative_choice: None,
            skeletal_replacement: None,
            uses_skeletal_replacement: false,
            phane_eligible: false,
            uses_phane_nomenclature: false,
        };
    let p51_candidates = [
        p51_profile(multiplicative_name.clone(), true),
        p51_profile(construction.substitutive_alternative.into(), false),
    ];
    let p51 = select_p51_preferred_construction(&p51_candidates)?;
    if p51.name != multiplicative_name {
        return Err(
            "P-51.3 selected the substitutive construction despite P-45.1 eligibility".into(),
        );
    }
    Ok(multiplicative_name)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativePrimeChoiceStatus {
    Preferred,
    GeneralNameOnly,
}

pub const fn multiplicative_prime_choice_status(
    attachment_locants_differ: bool,
) -> MultiplicativePrimeChoiceStatus {
    // P-15.3.2.1.1: if equivalent parent units differ only in which unit
    // receives primes, give the greater number of primes to the unit with the
    // higher attachment locant.  Such a multiplicative name is general only;
    // the PIN is generated substitutively.
    if attachment_locants_differ {
        MultiplicativePrimeChoiceStatus::GeneralNameOnly
    } else {
        MultiplicativePrimeChoiceStatus::Preferred
    }
}

pub fn assign_multiplicative_prime_series(
    attachment_locants: &[u32],
) -> Result<Vec<usize>, String> {
    if attachment_locants.len() < 2 || attachment_locants.contains(&0) {
        return Err("P-15.3.2.1.1 prime assignment requires two or more positive locants".into());
    }
    let mut indices: Vec<_> = (0..attachment_locants.len()).collect();
    indices.sort_by_key(|&index| attachment_locants[index]);
    let mut primes = vec![0; attachment_locants.len()];
    for (series, index) in indices.into_iter().enumerate() {
        primes[index] = series;
    }
    Ok(primes)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeNitrogenLocantKind {
    SingleCharacteristicGroup,
    RepeatedCharacteristicGroup,
}

pub fn multiplicative_nitrogen_locant(
    kind: MultiplicativeNitrogenLocantKind,
    parent_position: Option<u32>,
    primes: usize,
) -> Result<String, String> {
    // P-15.3.2.2.1: one N-characteristic group per identical unit is
    // distinguished as N, N′, N″ ... .
    // P-15.3.2.2.2: two or more such groups on each unit additionally require
    // the superscript parent position, e.g. N¹, N¹′.
    if matches!(
        kind,
        MultiplicativeNitrogenLocantKind::RepeatedCharacteristicGroup
    ) && parent_position.is_none_or(|position| position == 0)
    {
        return Err(
            "P-15.3.2.2.2 repeated nitrogen groups require a positive superscript parent locant"
                .into(),
        );
    }
    if matches!(
        kind,
        MultiplicativeNitrogenLocantKind::SingleCharacteristicGroup
    ) && parent_position.is_some()
    {
        return Err(
            "P-15.3.2.2.1 a single nitrogen group uses primes without a parent-position superscript"
                .into(),
        );
    }
    fn superscript(value: u32) -> String {
        value
            .to_string()
            .chars()
            .map(|digit| match digit {
                '0' => '⁰',
                '1' => '¹',
                '2' => '²',
                '3' => '³',
                '4' => '⁴',
                '5' => '⁵',
                '6' => '⁶',
                '7' => '⁷',
                '8' => '⁸',
                '9' => '⁹',
                _ => unreachable!(),
            })
            .collect()
    }
    let mut locant = String::from("N");
    if let Some(position) = parent_position {
        locant.push_str(&superscript(position));
    }
    locant.push_str(&super::orthography::render_primes(primes)?);
    Ok(locant)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstitutedMultiplicativeCitation {
    WithEachIdenticalParent,
    AtAssemblyFrontGeneralNameOnly,
}

pub const fn substituted_multiplicative_citation(
    linking_bonds_identical: bool,
    substituent_and_suffix_locants_identical: bool,
) -> SubstitutedMultiplicativeCitation {
    // P-15.3.2.4.1: keep substituent prefixes with each multiplied parent only
    // when both the linking bonds and every substituent/suffix locant match.
    // P-15.3.2.4.2: otherwise cite substituents at the assembly front; that
    // multiplicative construction is general only and the PIN is substitutive.
    if linking_bonds_identical && substituent_and_suffix_locants_identical {
        SubstitutedMultiplicativeCitation::WithEachIdenticalParent
    } else {
        SubstitutedMultiplicativeCitation::AtAssemblyFrontGeneralNameOnly
    }
}

pub fn assign_unprimed_parent_by_substituent_order<'a>(
    first_parent_prefixes: &'a [&'a str],
    second_parent_prefixes: &'a [&'a str],
) -> Result<usize, String> {
    // P-15.3.2.4.3: when either equivalent unit can be unprimed, choose the one
    // whose substituent is cited first in P-14.5 alphanumerical order.
    let first = first_parent_prefixes
        .iter()
        .min_by(|left, right| {
            compare_complete_substituent_prefix_names(left, right).unwrap_or(Ordering::Equal)
        })
        .ok_or_else(|| "P-15.3.2.4.3 first parent requires a substituent prefix".to_string())?;
    let second = second_parent_prefixes
        .iter()
        .min_by(|left, right| {
            compare_complete_substituent_prefix_names(left, right).unwrap_or(Ordering::Equal)
        })
        .ok_or_else(|| "P-15.3.2.4.3 second parent requires a substituent prefix".to_string())?;
    Ok(
        match compare_complete_substituent_prefix_names(first, second)? {
            Ordering::Greater => 1,
            Ordering::Less | Ordering::Equal => 0,
        },
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnsymmetricalMultiplicativeGroup {
    TwoDifferentComponents,
    DifferentTerminalFreeValencies,
    UnsymmetricallySubstitutedUnit,
}

pub fn validate_unsymmetrical_central_multiplicative_group(
    identical_units: usize,
    individual_groups_in_multiplier: usize,
    subsequent_bonds_identical: bool,
) -> Result<(), String> {
    // P-15.3.3.1: an unsymmetrical central multiplicative substituent group is allowed only when
    // subsequent groups are attached by identical bonds; the rule sets no upper limit on the
    // number of individual groups in the full central multiplier.
    if identical_units < 2 {
        return Err("P-15.3.3.1 requires two or more identical structural units".into());
    }
    if individual_groups_in_multiplier == 0 {
        return Err("P-15.3.3.1 requires at least one group in the central multiplier".into());
    }
    if !subsequent_bonds_identical {
        return Err(
            "P-15.3.3.1 unsymmetrical central multiplier requires identical subsequent bonds"
                .into(),
        );
    }
    Ok(())
}

/// Reject one of the three superficially plausible but forbidden
/// "unsymmetrical multiplicative groups".
pub fn validate_unsymmetrical_multiplicative_group(
    identical_units: usize,
    group: UnsymmetricalMultiplicativeGroup,
    terminal_descriptors: &[&str],
) -> Result<(), String> {
    if identical_units < 2 {
        return Err("P-15.3.3 requires two or more identical structural units".into());
    }
    if terminal_descriptors.len() < 2 || terminal_descriptors.iter().any(|value| value.is_empty()) {
        return Err("P-15.3.3 requires explicit terminal descriptors for the linking group".into());
    }
    // P-15.3.4.1.1-.3: unlike the branched central construction admitted by
    // P-15.3.3.1, groups made from different components, different terminal
    // free-valence types, or unsymmetrically substituted component units are
    // all forbidden in multiplicative nomenclature.
    let reason = match group {
        UnsymmetricalMultiplicativeGroup::TwoDifferentComponents => {
            "two or more different components"
        }
        UnsymmetricalMultiplicativeGroup::DifferentTerminalFreeValencies => {
            "different terminal free-valence types"
        }
        UnsymmetricalMultiplicativeGroup::UnsymmetricallySubstitutedUnit => {
            "an unsymmetrically substituted component unit"
        }
    };
    Err(format!(
        "P-15.3.4.1 disallows an unsymmetrical multiplicative group containing {reason}"
    ))
}

pub fn choose_multiplicative_name_by_identical_parent_count<'a>(
    candidates: &[(&'a str, usize)],
) -> Result<&'a str, String> {
    // P-15.3.3.2.1: when alternative multiplicative names are possible, the preferred name is the
    // one that multiplies the greatest number of identical parent structures.
    let max_count = candidates
        .iter()
        .map(|(_, count)| *count)
        .max()
        .ok_or_else(|| "P-15.3.3.2.1 multiplicative-name choice requires candidates".to_string())?;
    let mut selected: Vec<_> = candidates
        .iter()
        .filter(|(_, count)| *count == max_count)
        .collect();
    if max_count < 2 || selected.iter().any(|candidate| candidate.0.is_empty()) {
        return Err("P-15.3.3.2.1 selected multiplicative candidate is invalid".into());
    }
    // P-15.3.3.2.1 examples: after maximizing the number of identical parent
    // structures, resolve a remaining choice by P-14.5 alphanumerical order.
    selected.sort_by(|left, right| {
        complete_substituent_prefix_key(left.0)
            .unwrap_or_default()
            .cmp(&complete_substituent_prefix_key(right.0).unwrap_or_default())
    });
    selected
        .first()
        .map(|candidate| candidate.0)
        .ok_or_else(|| "P-15.3.3.2.1 no multiplicative candidate selected".into())
}

pub fn choose_multiplicative_parent_by_class_seniority<'a>(
    candidates: &[(&'a str, usize)],
) -> Result<&'a str, String> {
    // P-15.3.3.2.2: when choosing between a parent structure and a component of a multiplicative
    // group, the seniority order of classes supplied by P-41 decides the preferred parent class.
    let min_rank = candidates
        .iter()
        .map(|(_, rank)| *rank)
        .min()
        .ok_or_else(|| "P-15.3.3.2.2 class-seniority choice requires candidates".to_string())?;
    let selected: Vec<_> = candidates
        .iter()
        .filter(|(name, rank)| !name.is_empty() && *rank == min_rank)
        .collect();
    match selected.as_slice() {
        [candidate] => Ok(candidate.0),
        [] => Err("P-15.3.3.2.2 no valid senior class candidate".into()),
        _ => Err("P-15.3.3.2.2 tied class candidates require downstream seniority".into()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeNomenclatureLimitation {
    UnitsNotIdentical,
    LinkageCannotBeOriented,
    SubstitutiveNameIsPreferred,
    AlkaneUnitsNotAllowedAsIdenticalUnits,
}

pub fn validate_multiplicative_nomenclature_limit(
    limitation: Option<MultiplicativeNomenclatureLimitation>,
) -> Result<(), String> {
    // P-15.3.4: if any disallowed group/unit condition is present, preferred naming falls back to
    // substitutive nomenclature instead of a multiplicative name.
    match limitation {
        None => Ok(()),
        Some(MultiplicativeNomenclatureLimitation::UnitsNotIdentical) => {
            Err("P-15.3.4 multiplicative nomenclature requires identical units".into())
        }
        Some(MultiplicativeNomenclatureLimitation::LinkageCannotBeOriented) => Err(
            "P-15.3.4 multiplicative nomenclature requires an orientable multiplicative group"
                .into(),
        ),
        Some(MultiplicativeNomenclatureLimitation::SubstitutiveNameIsPreferred) => Err(
            "P-15.3.4 multiplicative nomenclature is not used when the substitutive name is required"
                .into(),
        ),
        Some(MultiplicativeNomenclatureLimitation::AlkaneUnitsNotAllowedAsIdenticalUnits) => Err(
            "P-15.3.4 alkanes are not accepted as identical units for this multiplicative construction"
                .into(),
        ),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReplacementNomenclatureKind {
    Skeletal,
    Functional,
}

pub const fn replacement_nomenclature_kind(
    replaces_skeletal_atom: bool,
) -> ReplacementNomenclatureKind {
    // P-13.2: replacement first branches on whether the exchanged unit is part of the skeleton or
    // a characteristic/functional group, because later eligibility rules differ for the two paths.
    if replaces_skeletal_atom {
        ReplacementNomenclatureKind::Skeletal
    } else {
        ReplacementNomenclatureKind::Functional
    }
}

pub const fn skeletal_replacement_prefix(element: Element) -> &'static str {
    // P-13.2.1.1/P-15.4: skeletal replacement uses element-specific "a" prefixes for the atom
    // introduced into the skeleton.
    match element {
        Element::B => "bora",
        Element::Al => "alumina",
        Element::Ga => "galla",
        Element::In => "inda",
        Element::Tl => "thalla",
        Element::C => "carba",
        Element::Si => "sila",
        Element::Ge => "germa",
        Element::Sn => "stanna",
        Element::Pb => "plumba",
        Element::N => "aza",
        Element::P => "phospha",
        Element::As => "arsa",
        Element::Sb => "stiba",
        Element::Bi => "bisma",
        Element::O => "oxa",
        Element::S => "thia",
        Element::Se => "selena",
        Element::Te => "tellura",
        Element::Po => "polona",
        Element::F => "fluora",
        Element::Cl => "chlora",
        Element::Br => "broma",
        Element::I => "ioda",
        Element::At => "astata",
    }
}

pub const fn skeletal_replacement_seniority_rank(element: Element) -> u8 {
    // P-13.2.1.1/P-15.4: multiple skeletal replacement prefixes need the replacement-element
    // seniority order before spelling is assembled.
    match element {
        Element::F => 0,
        Element::Cl => 1,
        Element::Br => 2,
        Element::I => 3,
        Element::At => 4,
        Element::O => 5,
        Element::S => 6,
        Element::Se => 7,
        Element::Te => 8,
        Element::Po => 9,
        Element::N => 10,
        Element::P => 11,
        Element::As => 12,
        Element::Sb => 13,
        Element::Bi => 14,
        Element::C => 15,
        Element::Si => 16,
        Element::Ge => 17,
        Element::Sn => 18,
        Element::Pb => 19,
        Element::B => 20,
        Element::Al => 21,
        Element::Ga => 22,
        Element::In => 23,
        Element::Tl => 24,
    }
}

pub fn compare_skeletal_replacement_seniority(a: Element, b: Element) -> Ordering {
    skeletal_replacement_seniority_rank(a).cmp(&skeletal_replacement_seniority_rank(b))
}

pub const fn standard_skeletal_bonding_number(element: Element) -> u8 {
    // P-15.4.1.1, Table 1.5: neutral skeletal-replacement `a` prefixes are
    // classified by their standard bonding number.
    match element {
        Element::B | Element::Al | Element::Ga | Element::In | Element::Tl => 3,
        Element::C | Element::Si | Element::Ge | Element::Sn | Element::Pb => 4,
        Element::N | Element::P | Element::As | Element::Sb | Element::Bi => 3,
        Element::O | Element::S | Element::Se | Element::Te | Element::Po => 2,
        Element::F | Element::Cl | Element::Br | Element::I | Element::At => 1,
    }
}

pub fn render_skeletal_replacement_site(
    locant: usize,
    element: Element,
    bonding_number: u8,
) -> Result<String, String> {
    // P-15.4.1.2-.3: every skeletal heteroatom locant is essential.  For a
    // nonstandard neutral bonding number, λⁿ follows the locant immediately
    // (no intervening hyphen) before the replacement prefix.
    if locant == 0 || bonding_number == 0 {
        return Err(
            "P-15.4.1 replacement sites require positive locants and bonding numbers".into(),
        );
    }
    let descriptor = if bonding_number == standard_skeletal_bonding_number(element) {
        String::new()
    } else {
        format!("λ{bonding_number}")
    };
    Ok(format!(
        "{locant}{descriptor}-{}",
        skeletal_replacement_prefix(element)
    ))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SkeletalReplacementApplication {
    IndividualHeterocycle,
    TwoStepCompositeHeterocycle,
    ModifiedMancudeFusionComponent,
}

pub const fn skeletal_replacement_application(
    application: SkeletalReplacementApplication,
) -> &'static str {
    // P-15.4.2.1-.3: skeletal replacement is used directly for an individual
    // heterocycle, in two steps for spiro/phane/ring-assembly components, or
    // with the prescribed modification for mancude fusion components.
    match application {
        SkeletalReplacementApplication::IndividualHeterocycle => {
            "name the individual heterocyclic parent directly"
        }
        SkeletalReplacementApplication::TwoStepCompositeHeterocycle => {
            "name the hydrocarbon composite first, then cite replacement prefixes at the front"
        }
        SkeletalReplacementApplication::ModifiedMancudeFusionComponent => {
            "modify the heteromonocyclic mancude replacement name for fusion"
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IonicSkeletalReplacementCharge {
    Anionic,
    Cationic,
}

pub const fn ionic_skeletal_replacement_is_preselected(
    _charge: IonicSkeletalReplacementCharge,
) -> bool {
    // P-15.4.1.4: both anionic and cationic skeletal-replacement prefixes are
    // preselected.  P-72.4/P-73.4 own their detailed ionic formation rules.
    true
}

pub const fn heteroacyclic_terminal_atom_is_allowed(element: Element) -> bool {
    // P-15.4.3.1: C and the listed Groups 13-15/14 heavier elements may
    // terminate the heteroacyclic chain; O/S/Se/Te/Po, N, and halogens may not.
    matches!(
        element,
        Element::C
            | Element::P
            | Element::As
            | Element::Sb
            | Element::Bi
            | Element::Si
            | Element::Ge
            | Element::Sn
            | Element::Pb
            | Element::B
            | Element::Al
            | Element::Ga
            | Element::In
            | Element::Tl
    )
}

pub fn validate_acyclic_skeletal_replacement_parent(
    heteroatom_locants: &[usize],
    terminal_atom_is_allowed: bool,
) -> Result<(), String> {
    // P-15.4.3.1/P-15.4.3.2: acyclic skeletal-replacement parents need explicit heteroatom
    // locants and may terminate only on the allowed carbon/heteroatom set.
    if heteroatom_locants.is_empty() || heteroatom_locants.contains(&0) {
        return Err(
            "P-15.4.3 heteroacyclic parent hydrides require positive heteroatom locants".into(),
        );
    }
    if !terminal_atom_is_allowed {
        return Err(
            "P-15.4.3 heteroacyclic chains must terminate on an allowed terminal atom".into(),
        );
    }
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HeteroChainAtom {
    pub element: Element,
    pub bonding_number: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HeteroChainNumberingDirection {
    Forward,
    Reverse,
}

fn hetero_chain_numbering_key(atoms: &[HeteroChainAtom]) -> Vec<Vec<usize>> {
    let mut key = Vec::new();
    key.push(
        atoms
            .iter()
            .enumerate()
            .filter_map(|(index, atom)| (atom.element != Element::C).then_some(index + 1))
            .collect(),
    );
    // P-15.4.3.2.1: after minimizing all heteroatom locants without regard to
    // kind, minimize locants element-by-element in P-15.4.1.2 seniority order.
    for rank in 0..=24 {
        key.push(
            atoms
                .iter()
                .enumerate()
                .filter_map(|(index, atom)| {
                    (atom.element != Element::C
                        && skeletal_replacement_seniority_rank(atom.element) == rank)
                        .then_some(index + 1)
                })
                .collect(),
        );
    }
    // P-15.4.3.2.5(b): within an otherwise identical heteroatom assignment,
    // higher nonstandard bonding numbers receive lower locants.
    let max_bonding = atoms
        .iter()
        .map(|atom| atom.bonding_number)
        .max()
        .unwrap_or(0);
    for bonding_number in (1..=max_bonding).rev() {
        key.push(
            atoms
                .iter()
                .enumerate()
                .filter_map(|(index, atom)| {
                    (atom.element != Element::C
                        && atom.bonding_number == bonding_number
                        && atom.bonding_number != standard_skeletal_bonding_number(atom.element))
                    .then_some(index + 1)
                })
                .collect(),
        );
    }
    key
}

pub fn choose_heteroacyclic_numbering(
    atoms: &[HeteroChainAtom],
) -> Result<HeteroChainNumberingDirection, String> {
    // P-15.4.3.2: the chain is numbered continuously from one end.  This
    // numbering becomes fixed before free valencies, suffixes, and multiple
    // bonds receive their locants.
    if atoms.len() < 2 || atoms.iter().all(|atom| atom.element == Element::C) {
        return Err("P-15.4.3.2 requires a heteroacyclic chain of at least two atoms".into());
    }
    if !heteroacyclic_terminal_atom_is_allowed(atoms[0].element)
        || !heteroacyclic_terminal_atom_is_allowed(atoms[atoms.len() - 1].element)
    {
        return Err("P-15.4.3.1 chain terminates with a disallowed atom".into());
    }
    if atoms.iter().any(|atom| atom.bonding_number == 0) {
        return Err("P-15.4.3.2.5 skeletal atoms require positive bonding numbers".into());
    }
    let forward = hetero_chain_numbering_key(atoms);
    let reverse_atoms: Vec<_> = atoms.iter().copied().rev().collect();
    let reverse = hetero_chain_numbering_key(&reverse_atoms);
    Ok(if reverse < forward {
        HeteroChainNumberingDirection::Reverse
    } else {
        HeteroChainNumberingDirection::Forward
    })
}

pub fn heteroacyclic_locant(
    chain_length: usize,
    original_position: usize,
    direction: HeteroChainNumberingDirection,
) -> Result<usize, String> {
    // P-15.4.3.2.2-.4: free valencies, suffix characteristic groups, and
    // multiple bonds retain locants from the already fixed heterochain
    // numbering; no independent renumbering is allowed.
    if chain_length == 0 || original_position == 0 || original_position > chain_length {
        return Err("P-15.4.3.2 fixed-numbering locant is outside the chain".into());
    }
    Ok(match direction {
        HeteroChainNumberingDirection::Forward => original_position,
        HeteroChainNumberingDirection::Reverse => chain_length + 1 - original_position,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalReplacementTarget {
    Prefix,
    Suffix,
    FunctionalParentCompound,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalReplacementHeterocycle {
    Pyran,
    Morpholine,
    Chromene,
    Isochromene,
    Xanthene,
}

pub const fn functional_replacement_heterocycle_is_admitted(
    _parent: FunctionalReplacementHeterocycle,
) -> bool {
    // P-15.5.3.1: functional replacement modifies only the limited retained
    // heterocyclic parent set routed to Tables 2.2, 2.3, 2.8, and 3.1.
    true
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalReplacementSuffixProduct {
    Peroxy,
    DoubleOrSingleSulfur,
    DoubleOrSingleSelenium,
    DoubleOrSingleTellurium,
    Imido,
    Hydrazono,
}

pub const fn functional_replacement_suffix_product_is_admitted(
    _product: FunctionalReplacementSuffixProduct,
) -> bool {
    // P-15.5.3.2: this is the complete admitted product set for suffix
    // functional replacement; combinations of these products are also allowed.
    true
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalReplacementSuffixClass {
    OrdinaryOxygenSuffix,
    CarbonContainingSuffix,
    SulfonicOrSulfinicAcidAnalogue,
}

pub const fn functional_replacement_suffix_class_is_admitted(
    class: FunctionalReplacementSuffixClass,
) -> bool {
    // P-15.5.3.2: carbon-containing suffixes and the sulfonic/sulfinic acid
    // families are modified by prefixes rather than by infix replacement.
    matches!(
        class,
        FunctionalReplacementSuffixClass::OrdinaryOxygenSuffix
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalReplacementToken {
    Amido,
    Azido,
    Bromo,
    Chloro,
    Cyanato,
    Cyano,
    Diselenoperoxy,
    Ditelluroperoxy,
    Dithioperoxy,
    Fluoro,
    Hydrazido,
    Thio,
    Seleno,
    Telluro,
    Imido,
    Hydrazono,
    Iodo,
    Isocyanato,
    Isocyano,
    Isoselenocyanato,
    Isotellurocyanato,
    Isothiocyanato,
    Nitrido,
    Peroxy,
    Selenocyanato,
    Selenoperoxy,
    Thiocyanato,
    Thioperoxy,
    Tellurocyanato,
    Telluroperoxy,
}

pub fn validate_functional_replacement_scope(
    target: FunctionalReplacementTarget,
    token: FunctionalReplacementToken,
) -> Result<(), String> {
    // P-15.5.3.3: oxygen-containing prefixes are modified only by thio/seleno/telluro.
    // P-15.5.3.2 and Table 1.6 admit the full replacement table in suffixes.
    // P-15.5.3.4 limits retained functional parents to their class-specific replacement
    // families; this chapter-level boundary accepts the table token and leaves the narrower
    // acid/oxoacid/urea rule to the class module.
    match target {
        FunctionalReplacementTarget::Prefix
            if !matches!(
                token,
                FunctionalReplacementToken::Thio
                    | FunctionalReplacementToken::Seleno
                    | FunctionalReplacementToken::Telluro
            ) =>
        {
            Err("P-15.5.3.3 prefixes are modified only by thio, seleno, or telluro".into())
        }
        _ => Ok(()),
    }
}

pub const fn functional_replacement_token(token: FunctionalReplacementToken) -> &'static str {
    match token {
        FunctionalReplacementToken::Amido => "amido",
        FunctionalReplacementToken::Azido => "azido",
        FunctionalReplacementToken::Bromo => "bromo",
        FunctionalReplacementToken::Chloro => "chloro",
        FunctionalReplacementToken::Cyanato => "cyanato",
        FunctionalReplacementToken::Cyano => "cyano",
        FunctionalReplacementToken::Diselenoperoxy => "diselenoperoxy",
        FunctionalReplacementToken::Ditelluroperoxy => "ditelluroperoxy",
        FunctionalReplacementToken::Dithioperoxy => "dithioperoxy",
        FunctionalReplacementToken::Fluoro => "fluoro",
        FunctionalReplacementToken::Hydrazido => "hydrazido",
        FunctionalReplacementToken::Hydrazono => "hydrazono",
        FunctionalReplacementToken::Imido => "imido",
        FunctionalReplacementToken::Iodo => "iodo",
        FunctionalReplacementToken::Isocyanato => "isocyanato",
        FunctionalReplacementToken::Isocyano => "isocyano",
        FunctionalReplacementToken::Isoselenocyanato => "isoselenocyanato",
        FunctionalReplacementToken::Isotellurocyanato => "isotellurocyanato",
        FunctionalReplacementToken::Isothiocyanato => "isothiocyanato",
        FunctionalReplacementToken::Nitrido => "nitrido",
        FunctionalReplacementToken::Peroxy => "peroxy",
        FunctionalReplacementToken::Selenocyanato => "selenocyanato",
        FunctionalReplacementToken::Selenoperoxy => "selenoperoxy",
        FunctionalReplacementToken::Seleno => "seleno",
        FunctionalReplacementToken::Telluro => "telluro",
        FunctionalReplacementToken::Thio => "thio",
        FunctionalReplacementToken::Thiocyanato => "thiocyanato",
        FunctionalReplacementToken::Thioperoxy => "thioperoxy",
        FunctionalReplacementToken::Tellurocyanato => "tellurocyanato",
        FunctionalReplacementToken::Telluroperoxy => "telluroperoxy",
    }
}

pub const fn functional_replacement_infix(token: FunctionalReplacementToken) -> &'static str {
    // P-15.5 Table 1.6: several -OH replacement forms use an infix ending
    // in `-ido`; the remaining prefix and infix spellings are identical.
    match token {
        FunctionalReplacementToken::Bromo => "bromido",
        FunctionalReplacementToken::Chloro => "chlorido",
        FunctionalReplacementToken::Cyanato => "cyanatido",
        FunctionalReplacementToken::Cyano => "cyanido",
        FunctionalReplacementToken::Diselenoperoxy => "diselenoperoxo",
        FunctionalReplacementToken::Ditelluroperoxy => "ditelluroperoxo",
        FunctionalReplacementToken::Fluoro => "fluorido",
        FunctionalReplacementToken::Iodo => "iodido",
        FunctionalReplacementToken::Isocyanato => "isocyanatido",
        FunctionalReplacementToken::Isocyano => "isocyanido",
        FunctionalReplacementToken::Isoselenocyanato => "isoselenocyanatido",
        FunctionalReplacementToken::Isotellurocyanato => "isotellurocyanatido",
        FunctionalReplacementToken::Isothiocyanato => "isothiocyanatido",
        FunctionalReplacementToken::Selenocyanato => "selenocyanatido",
        FunctionalReplacementToken::Selenoperoxy => "selenoperoxo",
        FunctionalReplacementToken::Thiocyanato => "thiocyanatido",
        FunctionalReplacementToken::Tellurocyanato => "tellurocyanatido",
        FunctionalReplacementToken::Telluroperoxy => "telluroperoxo",
        FunctionalReplacementToken::Dithioperoxy => "dithioperoxo",
        FunctionalReplacementToken::Peroxy => "peroxo",
        FunctionalReplacementToken::Thioperoxy => "thioperoxo",
        _ => functional_replacement_token(token),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FunctionalReplacementExchange {
    pub replaced_group: &'static str,
    pub replacement_group: &'static str,
}

pub const fn functional_replacement_exchange(
    token: FunctionalReplacementToken,
) -> FunctionalReplacementExchange {
    // P-15.5.1-.2, Table 1.6: executable meaning of each prefix/infix.
    // Starred thio rows include the stated Se/Te analogues.
    let (replaced_group, replacement_group) = match token {
        FunctionalReplacementToken::Amido => ("–OH", "–NH2"),
        FunctionalReplacementToken::Azido => ("–OH", "–N3"),
        FunctionalReplacementToken::Bromo => ("–OH", "–Br"),
        FunctionalReplacementToken::Chloro => ("–OH", "–Cl"),
        FunctionalReplacementToken::Cyanato => ("–OH", "–OCN"),
        FunctionalReplacementToken::Cyano => ("–OH", "–CN"),
        FunctionalReplacementToken::Dithioperoxy => ("–O–", "–S–S–"),
        FunctionalReplacementToken::Diselenoperoxy => ("–O–", "–Se–Se–"),
        FunctionalReplacementToken::Ditelluroperoxy => ("–O–", "–Te–Te–"),
        FunctionalReplacementToken::Fluoro => ("–OH", "–F"),
        FunctionalReplacementToken::Hydrazido => ("–OH", "–NH–NH2"),
        FunctionalReplacementToken::Hydrazono => ("=O", "=N–NH2"),
        FunctionalReplacementToken::Imido => ("=O", "=NH"),
        FunctionalReplacementToken::Iodo => ("–OH", "–I"),
        FunctionalReplacementToken::Isocyanato => ("–OH", "–NCO"),
        FunctionalReplacementToken::Isocyano => ("–OH", "–NC"),
        FunctionalReplacementToken::Isothiocyanato => ("–OH", "–NCS"),
        FunctionalReplacementToken::Isoselenocyanato => ("–OH", "–NCSe"),
        FunctionalReplacementToken::Isotellurocyanato => ("–OH", "–NCTe"),
        FunctionalReplacementToken::Nitrido => ("=O + –OH", "≡N"),
        FunctionalReplacementToken::Peroxy => ("–O–", "–O–O–"),
        FunctionalReplacementToken::Seleno => ("=O or –OH", "=Se or –SeH"),
        FunctionalReplacementToken::Telluro => ("=O or –OH", "=Te or –TeH"),
        FunctionalReplacementToken::Thio => ("=O or –OH", "=S or –SH"),
        FunctionalReplacementToken::Thiocyanato => ("–OH", "–SCN"),
        FunctionalReplacementToken::Selenocyanato => ("–OH", "–SeCN"),
        FunctionalReplacementToken::Tellurocyanato => ("–OH", "–TeCN"),
        FunctionalReplacementToken::Thioperoxy => ("–O–", "–O–S– or –S–O–"),
        FunctionalReplacementToken::Selenoperoxy => ("–O–", "–O–Se– or –Se–O–"),
        FunctionalReplacementToken::Telluroperoxy => ("–O–", "–O–Te– or –Te–O–"),
    };
    FunctionalReplacementExchange {
        replaced_group,
        replacement_group,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalParentReplacementClass {
    MonocarboxylicAcidRetainedName,
    MononuclearOrPolynuclearOxoacid,
    UreaOrSemicarbazideRetainedName,
    KetoneAlcoholAcetalOrKetal,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalParentReplacementStatus {
    Preferred,
    GeneralNameOnly,
    NotPermitted,
}

pub const fn functional_parent_replacement_status(
    class: FunctionalParentReplacementClass,
    token: FunctionalReplacementToken,
) -> FunctionalParentReplacementStatus {
    // P-15.5.3.4.1: retained monocarboxylic-acid names accept peroxy and the
    // three chalcogen replacement prefixes in general nomenclature; the
    // systematic acid name is the PIN.
    match class {
        FunctionalParentReplacementClass::MonocarboxylicAcidRetainedName => {
            if matches!(
                token,
                FunctionalReplacementToken::Peroxy
                    | FunctionalReplacementToken::Thio
                    | FunctionalReplacementToken::Seleno
                    | FunctionalReplacementToken::Telluro
            ) {
                FunctionalParentReplacementStatus::GeneralNameOnly
            } else {
                FunctionalParentReplacementStatus::NotPermitted
            }
        }
        // P-15.5.3.4.2: Table 1.6 affixes modify mononuclear and
        // polynuclear oxoacids under P-67.
        FunctionalParentReplacementClass::MononuclearOrPolynuclearOxoacid => {
            FunctionalParentReplacementStatus::Preferred
        }
        // P-15.5.3.4.3: only thio/seleno/telluro modify the retained
        // polynitrogen parents urea and semicarbazide.
        FunctionalParentReplacementClass::UreaOrSemicarbazideRetainedName => {
            if matches!(
                token,
                FunctionalReplacementToken::Thio
                    | FunctionalReplacementToken::Seleno
                    | FunctionalReplacementToken::Telluro
            ) {
                FunctionalParentReplacementStatus::Preferred
            } else {
                FunctionalParentReplacementStatus::NotPermitted
            }
        }
        // P-15.5.3.4: do not replace oxygen in ketones, alcohols, acetals,
        // ketals, or their derivatives; use systematic nomenclature.
        FunctionalParentReplacementClass::KetoneAlcoholAcetalOrKetal => {
            FunctionalParentReplacementStatus::NotPermitted
        }
    }
}

pub fn functional_replacement_name(
    parent: &str,
    oxygen_replacements: &[&str],
) -> Result<String, String> {
    // P-13.2.2.2/P-15.5: chalcogen/imido-style replacement affixes replace oxygen or
    // oxygen-containing characteristic-group atoms, not arbitrary skeletal atoms.
    // P-15.5.2, Table 1.6 footnote: every starred thio entry also admits the
    // selenium and tellurium analogue formed by literal seleno/telluro
    // replacement. Keep those eight derived rows in the same executable
    // vocabulary rather than treating the footnote as prose only.
    const TABLE_1_6_PREFIXES: [&str; 30] = [
        "amido",
        "azido",
        "bromo",
        "chloro",
        "cyanato",
        "cyano",
        "diselenoperoxy",
        "ditelluroperoxy",
        "dithioperoxy",
        "fluoro",
        "hydrazido",
        "hydrazono",
        "imido",
        "iodo",
        "isocyanato",
        "isocyano",
        "isoselenocyanato",
        "isotellurocyanato",
        "isothiocyanato",
        "nitrido",
        "peroxy",
        "seleno",
        "selenocyanato",
        "selenoperoxy",
        "telluro",
        "tellurocyanato",
        "telluroperoxy",
        "thio",
        "thiocyanato",
        "thioperoxy",
    ];
    if oxygen_replacements.is_empty()
        || oxygen_replacements
            .iter()
            .any(|replacement| !TABLE_1_6_PREFIXES.contains(replacement))
    {
        return Err(
            "P-15.5 functional replacement is limited to documented O/OH replacements".into(),
        );
    }
    let mut replacements = oxygen_replacements.to_vec();
    // P-15.5.2: unlike replacements are cited alphabetically.
    replacements.sort_unstable();
    Ok(format!("{}{parent}", replacements.join("")))
}

pub fn functional_replacement_component(
    parent: &str,
    token: FunctionalReplacementToken,
    as_suffix: bool,
) -> Result<String, String> {
    // P-13.2.2/P-15.5: the same functional-replacement token family can be rendered as a prefix or
    // suffix-like component depending on the characteristic-group construction selected upstream.
    nonempty(parent, "functional replacement parent")?;
    if as_suffix {
        Ok(format!("{parent}{}", functional_replacement_infix(token)))
    } else {
        Ok(format!("{}{parent}", functional_replacement_token(token)))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConjunctiveNameStatus {
    GeneralNameOnly,
}

pub const fn conjunctive_name_status() -> ConjunctiveNameStatus {
    // P-15.6.0/P-15.6.3: conjunctive names remain valid in general
    // nomenclature, but the corresponding substitutive name is the PIN.
    ConjunctiveNameStatus::GeneralNameOnly
}

pub fn form_locanted_conjunctive_name(
    cyclic_component: &str,
    cyclic_attachment_locant: Option<&str>,
    side_chain_parent: &str,
    suffix: &str,
) -> Result<String, String> {
    // P-15.6.1.1-.2: juxtapose the cyclic component first and the
    // principal-group side-chain parent second. Cite the cyclic attachment
    // locant at their boundary when the point of attachment is not unique.
    for (value, role) in [
        (cyclic_component, "cyclic component"),
        (side_chain_parent, "side-chain parent"),
        (suffix, "suffix"),
    ] {
        nonempty(value, role)?;
    }
    if cyclic_attachment_locant.is_some_and(str::is_empty) {
        return Err("P-15.6.1.2 cyclic attachment locant cannot be empty".into());
    }
    Ok(match cyclic_attachment_locant {
        Some(locant) => {
            format!("{cyclic_component}-{locant}-{side_chain_parent}{suffix}")
        }
        None => format!("{cyclic_component}{side_chain_parent}{suffix}"),
    })
}

pub fn conjunctive_greek_locant(
    carbon_distance_from_principal_group: usize,
    side_chain_index: Option<usize>,
) -> Result<String, String> {
    // P-15.6.1.2: carbon atoms are lettered from the principal group toward
    // the cyclic component; a characteristic-group carbon in acids,
    // aldehydes, nitriles, etc. is not counted.
    const GREEK: [&str; 12] = ["α", "β", "γ", "δ", "ε", "ζ", "η", "θ", "ι", "κ", "λ", "μ"];
    if carbon_distance_from_principal_group == 0
        || carbon_distance_from_principal_group > GREEK.len()
    {
        return Err("P-15.6.1.2 Greek side-chain locant is outside the supported sequence".into());
    }
    let mut locant = GREEK[carbon_distance_from_principal_group - 1].to_owned();
    if let Some(index) = side_chain_index {
        if index == 0 {
            return Err("P-15.6.1.4 side-chain superscripts are positive arabic numbers".into());
        }
        let superscript: String = index
            .to_string()
            .chars()
            .map(|digit| match digit {
                '0' => '⁰',
                '1' => '¹',
                '2' => '²',
                '3' => '³',
                '4' => '⁴',
                '5' => '⁵',
                '6' => '⁶',
                '7' => '⁷',
                '8' => '⁸',
                '9' => '⁹',
                _ => unreachable!(),
            })
            .collect();
        locant.push_str(&superscript);
    }
    Ok(locant)
}

pub fn validate_conjunctive_side_chain_extent(
    principal_group_position: usize,
    ring_attachment_position: usize,
    included_chain_positions: &[usize],
) -> Result<(), String> {
    // P-15.6.1.3: the conjunctive side chain is exactly the continuous path
    // from the principal group to the cyclic component. Any atom extending
    // beyond either end is expressed as a substituent instead.
    if principal_group_position == 0
        || ring_attachment_position == 0
        || principal_group_position > ring_attachment_position
    {
        return Err("P-15.6.1.3 invalid principal-group/ring path".into());
    }
    let expected: Vec<_> = (principal_group_position..=ring_attachment_position).collect();
    if included_chain_positions != expected {
        return Err(
            "P-15.6.1.3 conjunctive chain must include only the principal-group-to-ring path"
                .into(),
        );
    }
    Ok(())
}

pub fn conjunctive_identical_side_chain_prefix(count: usize) -> Result<String, String> {
    // P-15.6.1.4: two or more identical side chains use di-, tri-, etc.; the
    // individual Greek locants are distinguished by superscript arabic
    // side-chain numbers.
    if count < 2 {
        Err("P-15.6.1.4 requires at least two identical conjunctive side chains".into())
    } else {
        basic_numerical_term(count)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ConjunctiveSideChainCandidate<'a> {
    pub name: &'a str,
    pub contains_principal_group: bool,
    pub principal_group_count: usize,
    /// Lower P-44.3 rank is senior.
    pub chain_seniority_rank: usize,
}

pub fn choose_conjunctive_side_chain<'a>(
    candidates: &[ConjunctiveSideChainCandidate<'a>],
) -> Result<&'a str, String> {
    // P-15.6.1.5: first require a side chain containing the principal group,
    // then maximize the number of principal groups, then apply P-44.3 chain
    // seniority.
    candidates
        .iter()
        .filter(|candidate| candidate.contains_principal_group && !candidate.name.is_empty())
        .max_by(|left, right| {
            left.principal_group_count
                .cmp(&right.principal_group_count)
                .then_with(|| right.chain_seniority_rank.cmp(&left.chain_seniority_rank))
        })
        .map(|candidate| candidate.name)
        .ok_or_else(|| "P-15.6.1.5 no eligible principal-group side chain".into())
}

pub fn choose_conjunctive_cyclic_component<'a>(
    candidates: &[(&'a str, usize)],
) -> Result<&'a str, String> {
    // P-15.6.1.6: when the same side chain joins two different cyclic
    // components, select the senior ring/ring system by P-44.2.
    let senior_rank = candidates
        .iter()
        .filter(|(name, _)| !name.is_empty())
        .map(|(_, rank)| *rank)
        .min()
        .ok_or_else(|| "P-15.6.1.6 cyclic-component choice requires candidates".to_string())?;
    let selected: Vec<_> = candidates
        .iter()
        .filter(|(name, rank)| !name.is_empty() && *rank == senior_rank)
        .collect();
    match selected.as_slice() {
        [candidate] => Ok(candidate.0),
        [] => Err("P-15.6.1.6 no senior cyclic component".into()),
        _ => Err("P-15.6.1.6 tied cyclic components require downstream P-44.2 criteria".into()),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConjunctiveNameLimitation {
    // P-15.6.2(a): no conjunctive name when a double bond links the side chain to the ring.
    DoubleBondLinksSideChainToRing,
    // P-15.6.2(b): a double bond or heteroatom in the side chain blocks the conjunctive method.
    SideChainContainsDoubleBondOrHeteroatom,
    // P-15.6.2(c): two identical characteristic groups on the side chain require substitutive
    // treatment unless the maximum-principal-group condition is still satisfied upstream.
    SideChainHasTwoIdenticalPrincipalGroups,
    // P-15.6.2(d): a higher-priority principal group directly on the cyclic component blocks this
    // conjunctive construction.
    HigherPriorityPrincipalGroupOnRing,
    // P-15.6.2(e): multiple same-kind principal groups on the cyclic component block the method.
    SamePrincipalGroupRepeatedOnRing,
}

pub fn validate_conjunctive_nomenclature(
    ring_component: &str,
    side_chain: &str,
    limitation: Option<ConjunctiveNameLimitation>,
) -> Result<(), String> {
    nonempty(ring_component, "cyclic component")?;
    nonempty(side_chain, "side-chain component")?;
    match limitation {
        None => Ok(()),
        Some(ConjunctiveNameLimitation::DoubleBondLinksSideChainToRing) => {
            Err("P-15.6.2 conjunctive nomenclature is not used when a double bond links the side chain to the ring".into())
        }
        Some(ConjunctiveNameLimitation::SideChainContainsDoubleBondOrHeteroatom) => Err(
            "P-15.6.2 conjunctive nomenclature is not used when the side chain contains a double bond or heteroatom".into(),
        ),
        Some(ConjunctiveNameLimitation::SideChainHasTwoIdenticalPrincipalGroups) => Err(
            "P-15.6.2 conjunctive nomenclature is not used for this repeated side-chain principal-group pattern".into(),
        ),
        Some(ConjunctiveNameLimitation::HigherPriorityPrincipalGroupOnRing) => Err(
            "P-15.6.2 conjunctive nomenclature is not used when a higher-priority principal group is directly attached to the ring".into(),
        ),
        Some(ConjunctiveNameLimitation::SamePrincipalGroupRepeatedOnRing) => Err(
            "P-15.6.2 conjunctive nomenclature is not used when same-kind principal groups are located on the ring".into(),
        ),
    }
}

pub fn analyze_conjunctive_name<'a>(
    value: &'a str,
    ring: &str,
    chain: &str,
    suffix: &str,
) -> Result<(&'a str, &'a str, &'a str), String> {
    // P-15.6.3: a conjunctive name is analyzable into cyclic component, side chain, and suffix even
    // when the preferred IUPAC name is the substitutive alternative.
    let expected = conjunctive_name(ring, chain, suffix)?;
    if value == expected {
        let ring_end = ring.len();
        let chain_end = ring_end + chain.len();
        Ok((
            &value[..ring_end],
            &value[ring_end..chain_end],
            &value[chain_end..],
        ))
    } else {
        Err("P-15.6 conjunctive name does not match the ring-chain-suffix analysis".into())
    }
}

fn nonempty(value: &str, role: &str) -> Result<(), String> {
    if value.is_empty() {
        Err(format!("{role} cannot be empty"))
    } else {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{
        AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
    };

    fn carbon_magnesium_scope_graph(bonded: bool) -> ChemicalGraphV1 {
        ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: vec![
                AtomV1 {
                    id: "c".into(),
                    atomic_number: 6,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens: if bonded { 3 } else { 4 },
                },
                AtomV1 {
                    id: "mg".into(),
                    atomic_number: 12,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens: 0,
                },
            ],
            bonds: if bonded {
                vec![BondV1 {
                    id: "c-mg".into(),
                    atoms: ["c".into(), "mg".into()],
                    kind: BondKind::Single,
                    dative_direction: None,
                }]
            } else {
                Vec::new()
            },
            stereo: Vec::new(),
            components: if bonded {
                vec![ComponentV1 {
                    id: "component-1".into(),
                    atoms: vec!["c".into(), "mg".into()],
                    count: 1,
                }]
            } else {
                vec![
                    ComponentV1 {
                        id: "component-1".into(),
                        atoms: vec!["c".into()],
                        count: 1,
                    },
                    ComponentV1 {
                        id: "component-2".into(),
                        atoms: vec!["mg".into()],
                        count: 1,
                    },
                ]
            },
            assumptions: Vec::new(),
        }
    }

    #[test]
    fn p10_p12_scope_and_name_designations_roundtrip() {
        organic_nomenclature_scope(1).unwrap();
        assert!(organic_nomenclature_scope(0).is_err());
        assert_eq!(
            organic_nomenclature_route(OrganicScopeClass::Group13To17ParentHydride),
            OrganicScopeRoute::GeneralizedOrganicParentHydride
        );
        assert_eq!(
            organic_nomenclature_route(OrganicScopeClass::Group1To12Compound),
            OrganicScopeRoute::Inorganic
        );
        assert_eq!(
            organic_scope_class_from_atomic_numbers(&[14, 1, 1, 1, 1]).unwrap(),
            OrganicScopeClass::Group13To17ParentHydride
        );
        assert_eq!(
            organic_scope_class_from_atomic_numbers(&[12, 1, 1]).unwrap(),
            OrganicScopeClass::Group1To12Compound
        );
        assert_eq!(
            preferred_name_designation_for_domain(PreferredNameDomain::NoncarbonParentOrComponent),
            Some(NameDesignation::Preselected)
        );
        assert_eq!(
            preferred_name_designation_for_domain(
                PreferredNameDomain::AluminiumGalliumIndiumOrThalliumParent
            ),
            Some(NameDesignation::Preselected)
        );
        assert_eq!(
            preferred_method(Some(FunctionalClassPinException::Ester)),
            PreferredMethod::FunctionalClass
        );
        assert_eq!(preferred_method(None), PreferredMethod::Substitutive);
        for designation in [
            NameDesignation::Preferred,
            NameDesignation::Preselected,
            NameDesignation::RetainedPreferred,
            NameDesignation::RetainedGeneral,
            NameDesignation::GeneralSystematic,
        ] {
            assert_eq!(
                NameDesignation::parse(designation.token()).unwrap(),
                designation
            );
        }
        let candidates = [NameCandidate {
            name: "methane".into(),
            designation: NameDesignation::RetainedPreferred,
        }];
        assert_eq!(
            select_designated_name(&candidates, DesignatedNameUse::FinalOrganicPin)
                .unwrap()
                .name,
            "methane"
        );
        let preselected = [NameCandidate {
            name: "alumane".into(),
            designation: NameDesignation::Preselected,
        }];
        assert_eq!(
            select_designated_name(
                &preselected,
                DesignatedNameUse::OrganicDerivativeParentBasis
            )
            .unwrap()
            .name,
            "alumane"
        );
        assert!(select_designated_name(&preselected, DesignatedNameUse::FinalOrganicPin).is_err());
    }

    #[test]
    fn p11_uses_carbon_metal_connectivity_not_an_element_bag() {
        assert!(organic_scope_class_from_atomic_numbers(&[6, 12]).is_err());
        assert_eq!(
            organic_scope_class_from_graph(&carbon_magnesium_scope_graph(true)).unwrap(),
            OrganicScopeClass::Group1To12Compound
        );
        assert_eq!(
            organic_scope_class_from_graph(&carbon_magnesium_scope_graph(false)).unwrap(),
            OrganicScopeClass::CarbonCompound
        );
    }

    #[test]
    fn p13_operations_construct_and_validate_all_operation_families() {
        for operation in [
            NomenclatureOperation::Substitution,
            NomenclatureOperation::SkeletalReplacement,
            NomenclatureOperation::AdditionPrefix,
            NomenclatureOperation::AdditionSuffix,
            NomenclatureOperation::AdditionSeparateWord,
            NomenclatureOperation::AdditionConcatenation,
            NomenclatureOperation::MolecularAdduct,
            NomenclatureOperation::SubtractionSuffix,
            NomenclatureOperation::SubtractionEndingChange,
            NomenclatureOperation::DehydroOrNor,
            NomenclatureOperation::RingAssembly,
            NomenclatureOperation::ConjunctiveJuxtaposition,
            NomenclatureOperation::RingFormation,
            NomenclatureOperation::Multiplication,
            NomenclatureOperation::Fusion,
            NomenclatureOperation::NaturalProductDeOrDes,
            NomenclatureOperation::Anhydro,
        ] {
            assert!(operation_is_reversible(operation));
        }
        assert_eq!(
            prefixed("ethane", "chloro", &["1"]).unwrap(),
            "1-chloroethane"
        );
        assert_eq!(
            skeletal_replacement_name("cyclohexane", &[(1, "oxa")]).unwrap(),
            "1-oxacyclohexane"
        );
        assert_eq!(
            additive_hydro_name("naphthalene", &[1, 2, 3, 4]).unwrap(),
            "1,2,3,4-tetrahydronaphthalene"
        );
        assert_eq!(
            additive_ionic_suffix("pyridin-1-", true).unwrap(),
            "pyridin-1-ium"
        );
        assert_eq!(subtractive_suffix("meth", "H-radical").unwrap(), "methyl");
        assert_eq!(
            subtractive_parent_name("methane", "H-radical").unwrap(),
            "methyl"
        );
        assert_eq!(
            subtractive_parent_name("ethane", "hydron").unwrap(),
            "ethanide"
        );
        assert_eq!(
            subtractive_parent_name("butane", "hydride").unwrap(),
            "butylium"
        );
        assert_eq!(
            change_ending("benzenesulfonic acid", "ic acid", "ate").unwrap(),
            "benzenesulfonate"
        );
        assert_eq!(
            dehydro_or_nor("bornane", &[10], true).unwrap(),
            "10-norbornane"
        );
        assert_eq!(
            dehydro_or_nor("oxepane", &[2, 3], false).unwrap(),
            "2,3-didehydrooxepane"
        );
        assert_eq!(ring_assembly_name("pyridine", 2).unwrap(), "bipyridine");
        assert_eq!(
            ring_assembly_name_with_locants("pyridine", &["2", "2′"]).unwrap(),
            "2,2′-bipyridine"
        );
        assert_eq!(
            skeletal_replacement_name(
                "dodecane",
                &[(8, "oxa"), (2, "oxa"), (5, "thia"), (4, "thia")]
            )
            .unwrap(),
            "2,8-dioxa-4,5-dithiadodecane"
        );
        assert_eq!(
            conjunctive_name("benzene", "propan", "ol").unwrap(),
            "benzenepropanol"
        );
        assert_eq!(cyclize("propane", None).unwrap(), "cyclopropane");
        assert_eq!(
            fusion_name("benzo", "pyridine", "b").unwrap(),
            "benzo[b]pyridine"
        );
        assert_eq!(
            concatenated_substituent_group(&["pentyl", "oxy"]).unwrap(),
            "pentyloxy"
        );
        validate_concatenated_substituent_group("chlorocarbonyl", &["chloro", "carbonyl"]).unwrap();
        assert_eq!(
            multiplicative_parent_name("benzonitrile", "methylene", &["2", "2′"]).unwrap(),
            "2,2′-methylenedibenzonitrile"
        );
        assert_eq!(
            natural_product_removal("morphine", "methyl", false).unwrap(),
            "demethylmorphine"
        );
        assert_eq!(
            natural_product_deoxy_name("β-D-xylo-hexopyranose", &[4]).unwrap(),
            "4-deoxy-β-D-xylo-hexopyranose"
        );
        assert_eq!(
            anhydro_name("mannose", 3, 6).unwrap(),
            "3,6-anhydro-mannose"
        );
    }

    #[test]
    fn p14_locants_numbering_order_hydrogen_and_adducts_are_typed() {
        assert_eq!(
            position_locant("hex", "2", "ene", false).unwrap(),
            "hex-2-ene"
        );
        validate_complete_locants(&["1", "2"], &["2", "1"]).unwrap();
        assert!(validate_complete_locants(&["1", "2"], &["2"]).is_err());
        assert_eq!(
            compare_locant_sets(&[2, 3, 5], &[2, 4, 5]).unwrap(),
            Ordering::Less
        );
        // P-14.3.5, PDF p. 71: the lowest-set comparison is defined for
        // typed locants, not only for bare positive integers.
        for (lower, higher) in [
            (
                Locant::Arabic(2),
                Locant::Primed {
                    number: 2,
                    primes: 1,
                },
            ),
            (
                Locant::Arabic(3),
                Locant::Fused {
                    number: 3,
                    primes: 0,
                    letter: 'a',
                },
            ),
            (
                Locant::Fused {
                    number: 8,
                    primes: 0,
                    letter: 'a',
                },
                Locant::Fused {
                    number: 8,
                    primes: 0,
                    letter: 'b',
                },
            ),
            (
                Locant::Primed {
                    number: 4,
                    primes: 1,
                },
                Locant::Fused {
                    number: 4,
                    primes: 0,
                    letter: 'a',
                },
            ),
            (
                Locant::Fused {
                    number: 4,
                    primes: 0,
                    letter: 'a',
                },
                Locant::Fused {
                    number: 4,
                    primes: 1,
                    letter: 'a',
                },
            ),
            (
                Locant::Composite("1²".into()),
                Locant::Composite("1³".into()),
            ),
            (
                Locant::Composite("1⁴".into()),
                Locant::Primed {
                    number: 2,
                    primes: 1,
                },
            ),
            (
                Locant::Fused {
                    number: 3,
                    primes: 0,
                    letter: 'a',
                },
                Locant::Composite("3a¹".into()),
            ),
        ] {
            assert_eq!(
                compare_typed_locant_sets(&[lower], &[higher]).unwrap(),
                Ordering::Less
            );
        }
        assert_eq!(
            compare_typed_locant_sets(
                &[
                    Locant::ItalicElement("N".into()),
                    Locant::Greek('α'),
                    Locant::Arabic(1),
                    Locant::Arabic(2),
                ],
                &[
                    Locant::Arabic(1),
                    Locant::Arabic(2),
                    Locant::Arabic(4),
                    Locant::Arabic(6),
                ],
            )
            .unwrap(),
            Ordering::Less
        );
        for context in [
            LocantOmissionContext::TerminalAcyclicMonoOrDiCharacteristicGroup,
            LocantOmissionContext::PositionOneUniqueParent,
            LocantOmissionContext::SymmetricSingleHydrogenKind,
            LocantOmissionContext::NoPositionalIsomerPossible,
            LocantOmissionContext::CompletelyAndUniformlyModified,
            LocantOmissionContext::AllHydrogensShareOneLocant,
        ] {
            assert!(locant_may_be_omitted(context));
        }
        assert_eq!(
            compare_numbering_feature(NumberingFeature::Heteroatom, NumberingFeature::Substituent),
            Ordering::Less
        );
        assert_eq!(
            compare_multiple_bond_numberings(&[1, 4], &[1], &[1, 4], &[4]).unwrap(),
            Ordering::Less
        );
        assert_eq!(
            compare_nonstandard_bonding_numberings(
                &[
                    NonstandardBondingSite {
                        locant: 1,
                        bonding_number: 6,
                    },
                    NonstandardBondingSite {
                        locant: 4,
                        bonding_number: 4,
                    },
                ],
                &[
                    NonstandardBondingSite {
                        locant: 1,
                        bonding_number: 4,
                    },
                    NonstandardBondingSite {
                        locant: 4,
                        bonding_number: 6,
                    },
                ],
            )
            .unwrap(),
            Ordering::Less
        );
        assert_eq!(
            compare_isotopic_numberings(
                &[
                    IsotopicNumberingSite {
                        locant: 2,
                        atomic_number: 6,
                        mass_number: 14,
                    },
                    IsotopicNumberingSite {
                        locant: 3,
                        atomic_number: 1,
                        mass_number: 2,
                    },
                ],
                &[
                    IsotopicNumberingSite {
                        locant: 2,
                        atomic_number: 1,
                        mass_number: 2,
                    },
                    IsotopicNumberingSite {
                        locant: 3,
                        atomic_number: 6,
                        mass_number: 14,
                    },
                ],
            )
            .unwrap(),
            Ordering::Less
        );
        assert_eq!(
            compare_stereochemical_numberings(
                &[
                    StereochemicalNumberingSite {
                        locant: 2,
                        descriptor: NumberingStereodescriptor::Z,
                    },
                    StereochemicalNumberingSite {
                        locant: 5,
                        descriptor: NumberingStereodescriptor::E,
                    },
                ],
                &[
                    StereochemicalNumberingSite {
                        locant: 2,
                        descriptor: NumberingStereodescriptor::E,
                    },
                    StereochemicalNumberingSite {
                        locant: 5,
                        descriptor: NumberingStereodescriptor::Z,
                    },
                ],
            )
            .unwrap(),
            Ordering::Less
        );
        assert_eq!(strip_multiplicative_prefix("trichloro"), "chloro");
        assert_eq!(strip_multiplicative_prefix("decachloro"), "chloro");
        assert_eq!(strip_multiplicative_prefix("henicosachloro"), "chloro");
        assert_eq!(strip_multiplicative_prefix("diliafluoro"), "fluoro");
        assert_eq!(compare_nonalphanumeric('{', '['), Ordering::Less);
        assert_eq!(
            compare_nonalphanumeric_sequences("abc", "a-bc"),
            Ordering::Less
        );
        assert_eq!(
            compare_nonalphanumeric_sequences("3-[amino(methyl)silyl]", "3-[(aminomethyl)silyl]"),
            Ordering::Less
        );
        assert_eq!(indicated_hydrogen_prefix(&[1]).unwrap(), "1H");
        assert_eq!(added_indicated_hydrogen(2, 1).unwrap(), "2(1H)");
        assert!(cite_added_indicated_hydrogen(
            AddedIndicatedHydrogenCitationContext::OrdinarySuffixOperation
        ));
        assert!(!cite_added_indicated_hydrogen(
            AddedIndicatedHydrogenCitationContext::TwoIdenticalGroupsSymmetricallyRemoveOneDoubleBond
        ));
        let adduct = adduct_name(&[
            AdductComponent {
                name: "water".into(),
                proportion: 1,
                kind: AdductComponentKind::Water,
            },
            AdductComponent {
                name: "organic".into(),
                proportion: 1,
                kind: AdductComponentKind::Organic { seniority: 1 },
            },
            AdductComponent {
                name: "inorganic".into(),
                proportion: 2,
                kind: AdductComponentKind::Inorganic { order: 1 },
            },
        ])
        .unwrap();
        assert_eq!(adduct, "organic—inorganic—water (1/2/1)");
        let organic_components = [
            AdductComponent {
                name: "ethanol".into(),
                proportion: 1,
                kind: AdductComponentKind::Organic { seniority: 1 },
            },
            AdductComponent {
                name: "pyridine".into(),
                proportion: 1,
                kind: AdductComponentKind::Organic { seniority: 2 },
            },
        ];
        assert_eq!(
            adduct_name_status(&organic_components).unwrap(),
            AdductNameStatus::PreferredOrganic
        );
        assert_eq!(
            adduct_name_status(&[
                organic_components[0].clone(),
                AdductComponent {
                    name: "water".into(),
                    proportion: 1,
                    kind: AdductComponentKind::Water,
                },
            ])
            .unwrap(),
            AdductNameStatus::GeneralMixedOrganicInorganic
        );
        assert_eq!(
            general_hydrate_name("2-amino-N-(4-ethoxyphenyl)acetamide", 1, 1).unwrap(),
            "2-amino-N-(4-ethoxyphenyl)acetamide monohydrate"
        );
        assert_eq!(
            general_hydrate_name("oxalic acid—ethane-1,2-diamine", 3, 2).unwrap(),
            "oxalic acid—ethane-1,2-diamine sesquihydrate"
        );
    }

    #[test]
    fn p15_nomenclature_types_have_bidirectional_component_boundaries() {
        assert_eq!(
            unsaturation_before_functional_suffix("hex", "en", "ol").unwrap(),
            "hexenol"
        );
        assert_eq!(
            order_prefix_layers(&[
                (PrefixLayer::Substituent, "methyl"),
                (PrefixLayer::HydroDehydro, "hydro")
            ])
            .unwrap(),
            ["methyl", "hydro"]
        );
        assert_eq!(
            order_prefix_layers(&[
                (PrefixLayer::SkeletalReplacement, "oxa"),
                (PrefixLayer::Hydro, "hydro"),
                (PrefixLayer::IndicatedHydrogen, "1H"),
                (PrefixLayer::Substituent, "methyl"),
                (PrefixLayer::Dehydro, "dehydro"),
            ])
            .unwrap(),
            ["methyl", "dehydro", "hydro", "1H", "oxa"]
        );
        validate_name_indicators(&["1"], &["di"], &[("R", TextStyle::Italic)]).unwrap();
        validate_retained_substitution(RetainedParentSubstitutability::CarbonOnly, false, false)
            .unwrap();
        validate_retained_name_substitution_type(
            RetainedNameSubstitutionType::Type2a,
            RetainedSubstitutionRequest::PrefixLowerThanImpliedCharacteristicGroup,
        )
        .unwrap();
        assert!(
            validate_retained_name_substitution_type(
                RetainedNameSubstitutionType::Type2b,
                RetainedSubstitutionRequest::OtherSubstitution,
            )
            .is_err()
        );
        validate_retained_name_substitution_type(
            RetainedNameSubstitutionType::Type3,
            RetainedSubstitutionRequest::CharacteristicGroupFunctionalization,
        )
        .unwrap();
        assert_eq!(
            functional_class_name(&["methyl", "ethyl"], "ether").unwrap(),
            "ethyl methyl ether"
        );
        assert_eq!(
            functional_class_name(&["methyl", "methyl"], "ether").unwrap(),
            "dimethyl ether"
        );
        assert_eq!(
            functional_modifier_name("triphenylphosphane", "oxide").unwrap(),
            "triphenylphosphane oxide"
        );
        assert_eq!(
            functional_class_name_status(FunctionalClassFamily::Ester),
            FunctionalClassNameStatus::PreferredIupac
        );
        assert_eq!(
            functional_class_name_status(FunctionalClassFamily::AlkylGlycoside),
            FunctionalClassNameStatus::ApprovedCarbohydrate
        );
        assert_eq!(
            functional_class_name_status(FunctionalClassFamily::Other),
            FunctionalClassNameStatus::GeneralOnly
        );
        assert_eq!(
            functional_modifier_name_status(FunctionalModifierContext::NitrogenOxide),
            NameDesignation::Preferred
        );
        assert_eq!(
            functional_modifier_name_status(FunctionalModifierContext::Other),
            NameDesignation::GeneralSystematic
        );
        assert_eq!(
            choose_preferred_functional_class(&[
                PreferredFunctionalClass::AcylHalideOrPseudohalide,
                PreferredFunctionalClass::Anhydride,
                PreferredFunctionalClass::Ester,
            ])
            .unwrap(),
            PreferredFunctionalClass::Anhydride
        );
        validate_functional_parent_modification_in_domain(
            FunctionalParentDomain::NaturalProduct,
            FunctionalParentModification::HydroOrDehydro,
        )
        .unwrap();
        assert!(
            validate_functional_parent_modification_in_domain(
                FunctionalParentDomain::SystematicOrganic,
                FunctionalParentModification::HydroOrDehydro,
            )
            .is_err()
        );
        assert_eq!(
            choose_functional_class(&[("ester", 1), ("ether", 2)]).unwrap(),
            "ester"
        );
        assert!(validate_polyfunctional_class(&["ether", "ether"], true).is_err());
        for token in [
            FunctionalReplacementToken::Amido,
            FunctionalReplacementToken::Azido,
            FunctionalReplacementToken::Bromo,
            FunctionalReplacementToken::Chloro,
            FunctionalReplacementToken::Cyanato,
            FunctionalReplacementToken::Cyano,
            FunctionalReplacementToken::Diselenoperoxy,
            FunctionalReplacementToken::Ditelluroperoxy,
            FunctionalReplacementToken::Dithioperoxy,
            FunctionalReplacementToken::Fluoro,
            FunctionalReplacementToken::Hydrazido,
            FunctionalReplacementToken::Hydrazono,
            FunctionalReplacementToken::Imido,
            FunctionalReplacementToken::Iodo,
            FunctionalReplacementToken::Isocyanato,
            FunctionalReplacementToken::Isocyano,
            FunctionalReplacementToken::Isoselenocyanato,
            FunctionalReplacementToken::Isotellurocyanato,
            FunctionalReplacementToken::Isothiocyanato,
            FunctionalReplacementToken::Nitrido,
            FunctionalReplacementToken::Peroxy,
            FunctionalReplacementToken::Seleno,
            FunctionalReplacementToken::Selenocyanato,
            FunctionalReplacementToken::Selenoperoxy,
            FunctionalReplacementToken::Telluro,
            FunctionalReplacementToken::Tellurocyanato,
            FunctionalReplacementToken::Telluroperoxy,
            FunctionalReplacementToken::Thio,
            FunctionalReplacementToken::Thiocyanato,
            FunctionalReplacementToken::Thioperoxy,
        ] {
            assert!(!functional_replacement_token(token).is_empty());
            assert!(!functional_replacement_infix(token).is_empty());
            validate_functional_replacement_scope(FunctionalReplacementTarget::Suffix, token)
                .unwrap();
        }
        assert_eq!(
            functional_replacement_infix(FunctionalReplacementToken::Chloro),
            "chlorido"
        );
        assert_eq!(
            functional_replacement_infix(FunctionalReplacementToken::Diselenoperoxy),
            "diselenoperoxo"
        );
        assert_eq!(
            functional_replacement_infix(FunctionalReplacementToken::Isotellurocyanato),
            "isotellurocyanatido"
        );
        assert_eq!(
            functional_replacement_name(
                "acid",
                &["selenoperoxy", "tellurocyanato", "diselenoperoxy"]
            )
            .unwrap(),
            "diselenoperoxyselenoperoxytellurocyanatoacid"
        );
        assert_eq!(
            functional_replacement_name("acid", &["thio", "seleno"]).unwrap(),
            "selenothioacid"
        );
        assert!(
            validate_functional_replacement_scope(
                FunctionalReplacementTarget::Prefix,
                FunctionalReplacementToken::Amido
            )
            .is_err()
        );
        validate_multiplicative_domain(2, MultiplicativeLinkSymmetry::Symmetric, true).unwrap();
        validate_multiplicative_domain(2, MultiplicativeLinkSymmetry::Unsymmetric, true).unwrap();
        assert!(
            validate_multiplicative_domain(2, MultiplicativeLinkSymmetry::Unsymmetric, false)
                .is_err()
        );
        assert!(
            validate_multiplicative_parent_class(MultiplicativeParentClass::AcyclicHydrocarbon)
                .is_err()
        );
        assert_eq!(
            SimpleMultiplicativeGroup::Peroxy.preferred_prefix(),
            "peroxy"
        );
        assert_eq!(SimpleMultiplicativeGroup::Nitrilo.valence(), 3);
        validate_nitrilo_attachments(3, 3).unwrap();
        assert!(validate_nitrilo_attachments(2, 2).is_err());
        validate_concatenated_multiplicative_group(&ConcatenatedMultiplicativeGroup {
            components: &["oxy", "ethane-2,1-diyl"],
            branch_signatures: &["O-C-C", "O-C-C"],
            repeats_multiplier: false,
        })
        .unwrap();
        assert!(
            validate_concatenated_multiplicative_group(&ConcatenatedMultiplicativeGroup {
                components: &["oxy", "ethane-2,1-diyl"],
                branch_signatures: &["O-C-C", "O-C-N"],
                repeats_multiplier: false,
            })
            .is_err()
        );
        assert_eq!(
            orient_multipart_multiplicative_components(&[vec![2, 1], vec![1, 2]]).unwrap(),
            vec![1, 0]
        );
        assert_eq!(
            form_multiplicative_name(&MultiplicativeName {
                attachment_locants: &["1", "1′"],
                linking_group: "peroxy",
                identical_parent_count: 2,
                identical_parent_name: "benzene",
                parent_is_mononuclear_hydride: false,
                parent_needs_enclosure: false,
                multiplier_style: MultiplicativeMultiplierStyle::Basic,
            })
            .unwrap(),
            "1,1′-peroxydibenzene"
        );
        assert_eq!(
            form_multiplicative_name(&MultiplicativeName {
                attachment_locants: &[],
                linking_group: "methylene",
                identical_parent_count: 2,
                identical_parent_name: "disilane",
                parent_is_mononuclear_hydride: true,
                parent_needs_enclosure: true,
                multiplier_style: MultiplicativeMultiplierStyle::Complex,
            })
            .unwrap(),
            "methylenebis(disilane)"
        );
        assert_eq!(
            form_multiplicative_name(&MultiplicativeName {
                attachment_locants: &["1", "1'", "1''", "1'''", "1''''"],
                linking_group: "nitrilobis(methanetriyl)",
                identical_parent_count: 5,
                identical_parent_name: "benzene",
                parent_is_mononuclear_hydride: false,
                parent_needs_enclosure: false,
                multiplier_style: MultiplicativeMultiplierStyle::Basic,
            })
            .unwrap(),
            "1,1',1'',1''',1''''-nitrilobis(methanetriyl)pentabenzene"
        );
        assert_eq!(
            form_multiplicative_name(&MultiplicativeName {
                attachment_locants: &["2", "2'", "2''", "2'''", "2''''"],
                linking_group: "oxy",
                identical_parent_count: 5,
                identical_parent_name: "chlorobenzoic acid",
                parent_is_mononuclear_hydride: false,
                parent_needs_enclosure: true,
                multiplier_style: MultiplicativeMultiplierStyle::Complex,
            })
            .unwrap(),
            "2,2',2'',2''',2''''-oxypentakis(chlorobenzoic acid)"
        );
        assert_eq!(
            assign_multiplicative_prime_series(&[2, 4]).unwrap(),
            vec![0, 1]
        );
        assert_eq!(
            multiplicative_prime_choice_status(true),
            MultiplicativePrimeChoiceStatus::GeneralNameOnly
        );
        assert_eq!(
            multiplicative_nitrogen_locant(
                MultiplicativeNitrogenLocantKind::SingleCharacteristicGroup,
                None,
                2
            )
            .unwrap(),
            "N′′"
        );
        assert_eq!(
            multiplicative_nitrogen_locant(
                MultiplicativeNitrogenLocantKind::RepeatedCharacteristicGroup,
                Some(1),
                1
            )
            .unwrap(),
            "N¹′"
        );
        assert_eq!(
            substituted_multiplicative_citation(true, true),
            SubstitutedMultiplicativeCitation::WithEachIdenticalParent
        );
        assert_eq!(
            substituted_multiplicative_citation(true, false),
            SubstitutedMultiplicativeCitation::AtAssemblyFrontGeneralNameOnly
        );
        assert_eq!(
            assign_unprimed_parent_by_substituent_order(&["bromo"], &["chloro"]).unwrap(),
            0
        );
        for forbidden in [
            UnsymmetricalMultiplicativeGroup::TwoDifferentComponents,
            UnsymmetricalMultiplicativeGroup::DifferentTerminalFreeValencies,
            UnsymmetricalMultiplicativeGroup::UnsymmetricallySubstitutedUnit,
        ] {
            assert!(
                validate_unsymmetrical_multiplicative_group(2, forbidden, &["left", "right"])
                    .is_err()
            );
        }
        assert_eq!(
            choose_multiplicative_name_by_identical_parent_count(&[
                ("triphenylmethoxy candidate", 2),
                ("diphenyltriphenylmethoxy candidate", 2),
            ])
            .unwrap(),
            "diphenyltriphenylmethoxy candidate"
        );
        assert_eq!(
            render_skeletal_replacement_site(1, Element::O, 2).unwrap(),
            "1-oxa"
        );
        assert_eq!(
            render_skeletal_replacement_site(6, Element::P, 5).unwrap(),
            "6λ5-phospha"
        );
        let forward_chain = [
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::Si,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::Si,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::Si,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::Si,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
        ];
        assert_eq!(
            choose_heteroacyclic_numbering(&forward_chain).unwrap(),
            HeteroChainNumberingDirection::Forward
        );
        let seniority_tie_chain = [
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::Si,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::Si,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::Si,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
            HeteroChainAtom {
                element: Element::O,
                bonding_number: 2,
            },
            HeteroChainAtom {
                element: Element::C,
                bonding_number: 4,
            },
        ];
        assert_eq!(
            choose_heteroacyclic_numbering(&seniority_tie_chain).unwrap(),
            HeteroChainNumberingDirection::Reverse
        );
        assert_eq!(
            heteroacyclic_locant(10, 10, HeteroChainNumberingDirection::Forward).unwrap(),
            10
        );
        assert!(heteroacyclic_terminal_atom_is_allowed(Element::C));
        assert!(heteroacyclic_terminal_atom_is_allowed(Element::P));
        assert!(!heteroacyclic_terminal_atom_is_allowed(Element::O));
        assert_eq!(
            functional_replacement_exchange(FunctionalReplacementToken::Nitrido),
            FunctionalReplacementExchange {
                replaced_group: "=O + –OH",
                replacement_group: "≡N",
            }
        );
        assert!(functional_replacement_heterocycle_is_admitted(
            FunctionalReplacementHeterocycle::Pyran
        ));
        assert!(functional_replacement_suffix_product_is_admitted(
            FunctionalReplacementSuffixProduct::Hydrazono
        ));
        assert!(!functional_replacement_suffix_class_is_admitted(
            FunctionalReplacementSuffixClass::CarbonContainingSuffix
        ));
        assert_eq!(
            functional_parent_replacement_status(
                FunctionalParentReplacementClass::MonocarboxylicAcidRetainedName,
                FunctionalReplacementToken::Thio
            ),
            FunctionalParentReplacementStatus::GeneralNameOnly
        );
        assert_eq!(
            functional_parent_replacement_status(
                FunctionalParentReplacementClass::KetoneAlcoholAcetalOrKetal,
                FunctionalReplacementToken::Thio
            ),
            FunctionalParentReplacementStatus::NotPermitted
        );
        assert_eq!(
            functional_parent_replacement_status(
                FunctionalParentReplacementClass::UreaOrSemicarbazideRetainedName,
                FunctionalReplacementToken::Seleno
            ),
            FunctionalParentReplacementStatus::Preferred
        );
        assert_eq!(
            conjunctive_name_status(),
            ConjunctiveNameStatus::GeneralNameOnly
        );
        assert_eq!(
            form_locanted_conjunctive_name("naphthalene", Some("2"), "propan", "ol").unwrap(),
            "naphthalene-2-propanol"
        );
        assert_eq!(conjunctive_greek_locant(3, None).unwrap(), "γ");
        assert_eq!(conjunctive_greek_locant(1, Some(3)).unwrap(), "α³");
        validate_conjunctive_side_chain_extent(1, 4, &[1, 2, 3, 4]).unwrap();
        assert!(validate_conjunctive_side_chain_extent(1, 4, &[1, 2, 3, 4, 5]).is_err());
        assert_eq!(conjunctive_identical_side_chain_prefix(3).unwrap(), "tri");
        assert_eq!(conjunctive_identical_side_chain_prefix(5).unwrap(), "penta");
        assert_eq!(
            choose_conjunctive_side_chain(&[
                ConjunctiveSideChainCandidate {
                    name: "alcohol chain",
                    contains_principal_group: true,
                    principal_group_count: 1,
                    chain_seniority_rank: 1,
                },
                ConjunctiveSideChainCandidate {
                    name: "acid chain",
                    contains_principal_group: true,
                    principal_group_count: 2,
                    chain_seniority_rank: 3,
                },
            ])
            .unwrap(),
            "acid chain"
        );
        assert_eq!(
            choose_conjunctive_cyclic_component(&[("cyclohexane", 2), ("naphthalene", 1)]).unwrap(),
            "naphthalene"
        );
        assert_eq!(
            functional_replacement_name("acetic acid", &["thio"]).unwrap(),
            "thioacetic acid"
        );
        assert_eq!(
            analyze_conjunctive_name("benzenepropanol", "benzene", "propan", "ol").unwrap(),
            ("benzene", "propan", "ol")
        );
        assert_eq!(
            parse_affixed("methyl ether", "ether", AffixPosition::SeparateWord).unwrap(),
            "methyl"
        );
    }
}

// P-12/P-44/P-103: display an actual unresolved/unsupported construction
// before an identical known edition-scope marker; this does not rank names.
pub(crate) fn select_preferred_issue(issues:impl IntoIterator<Item=crate::NamingFailure>)->Option<crate::NamingFailure> {
    let scope=preferred_name_domain_issue(PreferredNameDomain::NaturalProductWithoutSelectedPin);
    let mut first_scope=None;
    for issue in issues {
        if scope.as_ref()!=Some(&issue){return Some(issue);}
        if first_scope.is_none(){first_scope=Some(issue);}
    }
    first_scope
}
