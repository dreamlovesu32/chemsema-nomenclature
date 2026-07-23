//! Executable general nomenclature operations from Blue Book P-10 through P-15.

use std::cmp::Ordering;

use super::fundamentals::{Element, assembly_numerical_term, basic_numerical_term};
use super::orthography::{TextStyle, indicated_hydrogen};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NameDesignation {
    Preferred,
    Preselected,
    RetainedPreferred,
    RetainedGeneral,
    GeneralSystematic,
}

impl NameDesignation {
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

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameCandidate {
    pub name: String,
    pub designation: NameDesignation,
}

pub fn organic_nomenclature_scope(carbon_atoms: usize) -> Result<(), String> {
    // P-10/P-11: the organic-nomenclature scope used here requires carbon as the principal element.
    if carbon_atoms == 0 {
        Err("P-10/P-11 organic nomenclature requires at least one carbon atom".into())
    } else {
        Ok(())
    }
}

pub fn select_designated_name(
    candidates: &[NameCandidate],
    organic_derivative: bool,
) -> Result<&NameCandidate, String> {
    // P-12.4: methodology requires selecting from designated preferred/preselected/retained
    // categories rather than returning whichever synonym was encountered first.
    if candidates.is_empty() {
        return Err("P-12.4 name selection requires candidates".into());
    }
    let eligible = |designation| match designation {
        // P-12.1/P-12.3: preferred and retained-preferred names are eligible in organic PIN space.
        NameDesignation::Preferred | NameDesignation::RetainedPreferred => true,
        // P-12.2: preselected names are not used as organic PINs for organic derivatives.
        NameDesignation::Preselected => !organic_derivative,
        // P-12.1/P-12.3: general systematic and retained-general alternatives are not PIN choices.
        NameDesignation::RetainedGeneral | NameDesignation::GeneralSystematic => false,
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
    let head = replacements
        .iter()
        .map(|(locant, prefix)| format!("{locant}-{prefix}"))
        .collect::<Vec<_>>()
        .join("-");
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
    Ok(format!(
        "{locants}-{}{parent}",
        if nor { "nor" } else { "dehydro" }
    ))
}

pub fn ring_assembly_name(parent: &str, count: usize) -> Result<String, String> {
    // P-13.5.1: ring assembly joins two or more identical ring units.
    if count < 2 {
        return Err("P-13.5.1 ring assembly requires at least two units".into());
    }
    Ok(format!("{}{parent}", assembly_numerical_term(count)?))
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
        "{}-{}({parent})",
        locant_sets.join(","),
        multiplier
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
    Ok(format!(
        "{}-{removed}-{parent}",
        if use_des { "des" } else { "de" }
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
    // P-14.4(e): hydro/dehydro prefixes and ene/yne endings; multiple bonds are considered before
    // double-bond tie-breaks in the detailed rules.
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
    [
        "mono", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona",
    ]
    .into_iter()
    .find_map(|prefix| value.strip_prefix(prefix))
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

pub fn validate_functional_parent_modification(
    modification: FunctionalParentModification,
) -> Result<(), String> {
    // P-15.1.2: functional parent compounds may be modified by detachable prefixes and cumulative
    // suffixes, but not by hydro/dehydro, ane->ene/yne ending changes, or nondetachable prefixes
    // that would create a different parent structure.
    match modification {
        FunctionalParentModification::DetachablePrefix
        | FunctionalParentModification::CumulativeSuffix => Ok(()),
        FunctionalParentModification::HydroOrDehydro => Err(
            "P-15.1.2 functional parent compounds cannot be modified by hydro/dehydro prefixes"
                .into(),
        ),
        FunctionalParentModification::UnsaturationEndingChange => Err(
            "P-15.1.2 functional parent compounds cannot be modified by ane/ene/yne ending changes"
                .into(),
        ),
        FunctionalParentModification::NondetachablePrefix => Err(
            "P-15.1.2 functional parent compounds cannot be modified by nondetachable prefixes"
                .into(),
        ),
    }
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
    HydroDehydro,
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
            PrefixLayer::HydroDehydro | PrefixLayer::Subtractive => 1,
            PrefixLayer::Nondetachable | PrefixLayer::SkeletalReplacement => 2,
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
    pub locants: Vec<String>,
    pub prefix: String,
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
        if prefix.locants.iter().any(String::is_empty) {
            return Err("P-15.1.7 prefix locants cannot be empty".into());
        }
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
            .then_with(|| a.locants.cmp(&b.locants))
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
    groups.sort_unstable();
    Ok(format!("{} {class}", groups.join(" ")))
}

pub fn functional_modifier_name(parent: &str, modifier: &str) -> Result<String, String> {
    // P-15.2.2: functional modifiers are separate words after the parent/class name.
    separate_word(parent, modifier)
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

pub fn validate_polyfunctional_class(functions: &[&str], same_class: bool) -> Result<(), String> {
    // P-15.2.4: polyfunctional compounds should normally move to substitutive nomenclature;
    // same-class repetition can be represented, mixed classes need the seniority table.
    if functions.len() < 2 || functions.iter().any(|function| function.is_empty()) {
        return Err("P-15.2.4 polyfunctional compounds require multiple functions".into());
    }
    if same_class {
        Ok(())
    } else {
        Err("P-15.2.4 mixed classes require the specific seniority table".into())
    }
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
    match symmetry {
        MultiplicativeLinkSymmetry::Symmetric if all_links_equivalent => Ok(()),
        MultiplicativeLinkSymmetry::Unsymmetric if !all_links_equivalent => Ok(()),
        _ => Err("P-15.3 link symmetry does not match the multiplicative description".into()),
    }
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

/// P-15.3.3 records the special case where identical units are connected through an
/// unsymmetrical multiplicative group. The identical units may still be multiplied, but the
/// linking group must be represented as unsymmetrical rather than collapsed to a symmetric bond.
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
    let has_distinction = terminal_descriptors
        .windows(2)
        .any(|pair| pair[0] != pair[1]);
    match group {
        UnsymmetricalMultiplicativeGroup::TwoDifferentComponents
        | UnsymmetricalMultiplicativeGroup::DifferentTerminalFreeValencies
        | UnsymmetricalMultiplicativeGroup::UnsymmetricallySubstitutedUnit
            if has_distinction =>
        {
            Ok(())
        }
        _ => Err("P-15.3.3 unsymmetrical multiplicative group was not distinguished".into()),
    }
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
    let selected: Vec<_> = candidates
        .iter()
        .filter(|(_, count)| *count == max_count)
        .collect();
    match selected.as_slice() {
        [candidate] if max_count >= 2 && !candidate.0.is_empty() => Ok(candidate.0),
        [_] => Err("P-15.3.3.2.1 selected multiplicative candidate is invalid".into()),
        [] => Err("P-15.3.3.2.1 no multiplicative candidate selected".into()),
        _ => Err("P-15.3.3.2.1 tied candidates require alphanumerical seniority".into()),
    }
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
pub enum FunctionalReplacementTarget {
    Prefix,
    Suffix,
    FunctionalParentCompound,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FunctionalReplacementToken {
    Thio,
    Seleno,
    Telluro,
    Imido,
    Hydrazono,
    Halogeno,
}

pub fn validate_functional_replacement_scope(
    target: FunctionalReplacementTarget,
    token: FunctionalReplacementToken,
) -> Result<(), String> {
    // P-13.2.2/P-15.5: functional replacement tokens may modify prefixes, suffixes, or functional
    // parent compounds, but they stay on the functional-replacement side of the operation split.
    match (target, token) {
        (
            FunctionalReplacementTarget::Prefix
            | FunctionalReplacementTarget::Suffix
            | FunctionalReplacementTarget::FunctionalParentCompound,
            FunctionalReplacementToken::Thio
            | FunctionalReplacementToken::Seleno
            | FunctionalReplacementToken::Telluro
            | FunctionalReplacementToken::Imido
            | FunctionalReplacementToken::Hydrazono
            | FunctionalReplacementToken::Halogeno,
        ) => Ok(()),
    }
}

pub fn functional_replacement_name(
    parent: &str,
    oxygen_replacements: &[&str],
) -> Result<String, String> {
    // P-13.2.2.2/P-15.5: chalcogen/imido-style replacement affixes replace oxygen or
    // oxygen-containing characteristic-group atoms, not arbitrary skeletal atoms.
    if oxygen_replacements.is_empty()
        || oxygen_replacements.iter().any(|replacement| {
            !matches!(
                *replacement,
                "thio" | "seleno" | "telluro" | "imido" | "halogen"
            )
        })
    {
        return Err(
            "P-15.5 functional replacement is limited to documented O/OH replacements".into(),
        );
    }
    Ok(format!("{}{parent}", oxygen_replacements.join("")))
}

pub fn functional_replacement_component(
    parent: &str,
    token: FunctionalReplacementToken,
    as_suffix: bool,
) -> Result<String, String> {
    // P-13.2.2/P-15.5: the same functional-replacement token family can be rendered as a prefix or
    // suffix-like component depending on the characteristic-group construction selected upstream.
    nonempty(parent, "functional replacement parent")?;
    let token = match token {
        FunctionalReplacementToken::Thio => "thio",
        FunctionalReplacementToken::Seleno => "seleno",
        FunctionalReplacementToken::Telluro => "telluro",
        FunctionalReplacementToken::Imido => "imido",
        FunctionalReplacementToken::Hydrazono => "hydrazono",
        FunctionalReplacementToken::Halogeno => "halogeno",
    };
    if as_suffix {
        Ok(format!("{parent}{token}"))
    } else {
        Ok(format!("{token}{parent}"))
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
    // P-15.6.1.5/P-15.6.2: competing side chains require seniority analysis or substitutive names.
    MoreThanOneDifferentSideChainCompetes,
    // P-15.6.3: examples make the substitutive analysis the PIN even when a conjunctive name can be
    // analyzed.
    SubstitutiveNameRequiredAsPin,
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
        Some(ConjunctiveNameLimitation::MoreThanOneDifferentSideChainCompetes) => Err(
            "P-15.6.2 competing different side chains require substitutive analysis".into(),
        ),
        Some(ConjunctiveNameLimitation::SubstitutiveNameRequiredAsPin) => Err(
            "P-15.6.2 the preferred IUPAC name is the substitutive name in this domain".into(),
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

    #[test]
    fn p10_p12_scope_and_name_designations_roundtrip() {
        organic_nomenclature_scope(1).unwrap();
        assert!(organic_nomenclature_scope(0).is_err());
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
            select_designated_name(&candidates, true).unwrap().name,
            "methane"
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
            change_ending("benzenesulfonic acid", "ic acid", "ate").unwrap(),
            "benzenesulfonate"
        );
        assert_eq!(
            dehydro_or_nor("bornane", &[10], true).unwrap(),
            "10-norbornane"
        );
        assert_eq!(ring_assembly_name("pyridine", 2).unwrap(), "bipyridine");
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
            natural_product_removal("morphine", "methyl", false).unwrap(),
            "de-methyl-morphine"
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
        assert_eq!(strip_multiplicative_prefix("trichloro"), "chloro");
        assert_eq!(compare_nonalphanumeric('{', '['), Ordering::Less);
        assert_eq!(indicated_hydrogen_prefix(&[1]).unwrap(), "1H");
        assert_eq!(added_indicated_hydrogen(2, 1).unwrap(), "2(1H)");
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
        validate_name_indicators(&["1"], &["di"], &[("R", TextStyle::Italic)]).unwrap();
        validate_retained_substitution(RetainedParentSubstitutability::CarbonOnly, false, false)
            .unwrap();
        assert_eq!(
            functional_class_name(&["methyl", "ethyl"], "ether").unwrap(),
            "ethyl methyl ether"
        );
        assert_eq!(
            functional_modifier_name("triphenylphosphane", "oxide").unwrap(),
            "triphenylphosphane oxide"
        );
        assert_eq!(
            choose_functional_class(&[("ester", 1), ("ether", 2)]).unwrap(),
            "ester"
        );
        validate_polyfunctional_class(&["ether", "ether"], true).unwrap();
        validate_multiplicative_domain(2, MultiplicativeLinkSymmetry::Symmetric, true).unwrap();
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
