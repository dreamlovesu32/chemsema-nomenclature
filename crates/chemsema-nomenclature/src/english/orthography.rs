//! Executable English name-writing rules from Blue Book P-16.0 through P-16.5.4.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiplicativeStyle {
    Basic,
    Complex,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultipliedComponent {
    FunctionalOrCumulativeSuffix,
    SimpleSubstituent { has_locants: bool },
    SkeletalReplacementPrefix,
    RetainedOrSystematicComponent,
    SimpleFunctionalModifier,
    SimpleBeginningWithMultiplicativePrefix,
    SimpleBeginningWithDec,
    FunctionalizedParentWithLocants,
    SimpleContainingBrackets,
    CompoundOrComplexPrefix,
    ThioicOrDithioicSuffix,
    MultipleCumulativeSuffix,
    SubstitutedFunctionalModifier,
    SubstitutedParentCompound,
    AmbiguousMononuclearGroup,
    RetainedDivalentGroup,
    ReplacementNameComponent,
    FusionNameComponent,
    BeginsWithDi,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpaceContext {
    AcidOrSalt,
    FunctionalClass,
    FunctionalModifier,
    AdditiveName,
    SubstitutiveName,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Enclosure {
    Round,
    Square,
    Curly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnclosureContext {
    CompoundOrComplexPrefix,
    MultipliedByBisTris,
    MultipliedParentOrPrefix,
    SeparateLocantDomains,
    LaterParentHydrideSubstituent,
    UniquelySubstitutableParent,
    ParentHydrideBearingPrefix,
    MultiSubstituentAmine,
    CompoundLocant,
    AddedHydrogenStereoOrIsotope,
    FunctionalReplacementClarifier,
    MultiparentSystem,
    AmbiguityAvoidingBisTrisTerm,
    LinearFormulaBranch,
    RadicalIonDotsAndCharges,
    FusionBridgeSpiroOrRingAssembly,
    ComponentStructuralLocants,
    AnnuleneOrFullereneSize,
    PrefixContainingParentheses,
    IsotopeDescriptor,
    FormulaRepeatCount,
    PrefixContainingSquareAndRound,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NestingMarkRole {
    AddedIndicatedHydrogen,
    IntegralFusionSpiroAssemblyOrVonBaeyer,
    CompoundOrPhaneLocant,
    Stereochemistry,
    SpecificIsotope,
    MulticenterBonding,
    OrdinaryEnclosure,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TextStyle {
    Roman,
    Italic,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StyledToken {
    pub text: String,
    pub style: TextStyle,
}

pub fn normalize_element_spelling(value: &str) -> Result<&str, String> {
    match value {
        "sulfur" | "aluminium" | "caesium" => Ok(value),
        "sulphur" => Err("P-16.1 requires sulfur, not sulphur".into()),
        "aluminum" => Err("P-16.1 requires aluminium, not aluminum".into()),
        "cesium" => Err("P-16.1 requires caesium, not cesium".into()),
        _ => Ok(value),
    }
}

pub fn validate_initial_case(name: &str, sentence_initial: bool) -> Result<(), String> {
    let first = name.chars().find(|character| character.is_alphabetic());
    if !sentence_initial && first.is_some_and(char::is_uppercase) {
        return Err(
            "P-16.0 organic names are not proper nouns and use a lower-case initial".into(),
        );
    }
    Ok(())
}

pub fn comma_separated<T: ToString>(items: &[T]) -> Result<String, String> {
    if items.is_empty() {
        return Err("P-16.2.1 requires at least one locant or descriptor".into());
    }
    Ok(items
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(","))
}

pub fn full_stop_separated(numbers: &[usize]) -> Result<String, String> {
    if numbers.len() < 2 {
        return Err("P-16.2.2 bridge or spiro-chain descriptors require multiple lengths".into());
    }
    Ok(numbers
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join("."))
}

pub fn related_locant_sets(groups: &[Vec<String>]) -> Result<String, String> {
    if groups.is_empty() || groups.iter().any(Vec::is_empty) {
        return Err("P-16.2.3 locant groups must be nonempty".into());
    }
    let rendered: Vec<String> = groups.iter().map(|group| group.join(":")).collect();
    Ok(rendered.join(";"))
}

pub fn locanted_fragment(locants: &str, fragment: &str) -> Result<String, String> {
    if locants.is_empty() || fragment.is_empty() {
        return Err("P-16.2.4 requires locants and a name fragment".into());
    }
    Ok(format!("{locants}-{fragment}"))
}

pub fn fusion_descriptor(numbers: &str, letters: &str) -> Result<String, String> {
    if numbers.is_empty() || letters.is_empty() {
        return Err("P-16.2.4.3 requires both halves of a fusion descriptor".into());
    }
    Ok(format!("{numbers}-{letters}"))
}

pub fn stereodescriptor(descriptor: &str, name: &str) -> Result<String, String> {
    if descriptor.is_empty() || name.is_empty() {
        return Err("P-16.2.4.4 requires a descriptor and name".into());
    }
    Ok(format!("({descriptor})-{name}"))
}

pub fn adduct_name(components: &[&str]) -> Result<String, String> {
    if components.len() < 2 || components.iter().any(|component| component.is_empty()) {
        return Err("P-16.2.4.5 adducts require at least two named components".into());
    }
    Ok(components.join("—"))
}

pub fn spaced_components(context: SpaceContext, components: &[&str]) -> Result<String, String> {
    if components.is_empty() || components.iter().any(|component| component.is_empty()) {
        return Err("P-16.2.5 name components must be nonempty".into());
    }
    if context == SpaceContext::SubstitutiveName && components.len() > 1 {
        return Err("P-16.2.5 substitutive names are continuous and do not insert spaces".into());
    }
    Ok(components.join(" "))
}

pub fn multiplicative_style(component: MultipliedComponent) -> MultiplicativeStyle {
    match component {
        MultipliedComponent::FunctionalOrCumulativeSuffix
        | MultipliedComponent::SimpleSubstituent { .. }
        | MultipliedComponent::SkeletalReplacementPrefix
        | MultipliedComponent::RetainedOrSystematicComponent
        | MultipliedComponent::SimpleFunctionalModifier
        | MultipliedComponent::SimpleBeginningWithMultiplicativePrefix
        | MultipliedComponent::SimpleBeginningWithDec
        | MultipliedComponent::FunctionalizedParentWithLocants
        | MultipliedComponent::SimpleContainingBrackets => MultiplicativeStyle::Basic,
        _ => MultiplicativeStyle::Complex,
    }
}

pub fn requires_parentheses(component: MultipliedComponent) -> bool {
    match component {
        MultipliedComponent::SimpleSubstituent { has_locants } => has_locants,
        MultipliedComponent::SimpleBeginningWithMultiplicativePrefix
        | MultipliedComponent::SimpleBeginningWithDec
        | MultipliedComponent::FunctionalizedParentWithLocants
        | MultipliedComponent::SimpleContainingBrackets
        | MultipliedComponent::CompoundOrComplexPrefix
        | MultipliedComponent::ThioicOrDithioicSuffix
        | MultipliedComponent::MultipleCumulativeSuffix
        | MultipliedComponent::SubstitutedFunctionalModifier
        | MultipliedComponent::SubstitutedParentCompound
        | MultipliedComponent::AmbiguousMononuclearGroup
        | MultipliedComponent::RetainedDivalentGroup
        | MultipliedComponent::ReplacementNameComponent
        | MultipliedComponent::FusionNameComponent
        | MultipliedComponent::BeginsWithDi => true,
        _ => false,
    }
}

pub fn basic_multiplicative_prefix(count: usize) -> Option<&'static str> {
    [
        "",
        "mono",
        "di",
        "tri",
        "tetra",
        "penta",
        "hexa",
        "hepta",
        "octa",
        "nona",
        "deca",
        "undeca",
        "dodeca",
        "trideca",
        "tetradeca",
        "pentadeca",
        "hexadeca",
        "heptadeca",
        "octadeca",
        "nonadeca",
        "icosa",
    ]
    .get(count)
    .copied()
}

pub fn complex_multiplicative_prefix(count: usize) -> Option<&'static str> {
    [
        "",
        "",
        "bis",
        "tris",
        "tetrakis",
        "pentakis",
        "hexakis",
        "heptakis",
        "octakis",
        "nonakis",
        "decakis",
        "undecakis",
        "dodecakis",
        "tridecakis",
        "tetradecakis",
        "pentadecakis",
        "hexadecakis",
        "heptadecakis",
        "octadecakis",
        "nonadecakis",
        "icosakis",
    ]
    .get(count)
    .copied()
}

pub fn multiply_component(
    count: usize,
    component: &str,
    kind: MultipliedComponent,
) -> Result<String, String> {
    if count < 2 || component.is_empty() {
        return Err(
            "P-16.3 multiplication requires at least two identical nonempty components".into(),
        );
    }
    let style = multiplicative_style(kind);
    let prefix = match style {
        MultiplicativeStyle::Basic => basic_multiplicative_prefix(count),
        MultiplicativeStyle::Complex => complex_multiplicative_prefix(count),
    }
    .ok_or("multiplicity is outside the implemented systematic numerical table")?;
    if requires_parentheses(kind) {
        Ok(format!("{prefix}({component})"))
    } else {
        Ok(format!("{prefix}{component}"))
    }
}

pub fn ring_assembly_prefix(count: usize) -> Option<&'static str> {
    [
        "", "", "bi", "ter", "quater", "quinque", "sexi", "septi", "octi", "novi", "deci",
    ]
    .get(count)
    .copied()
}

pub fn mono_prefix(characteristic_group_modified: bool) -> Option<&'static str> {
    characteristic_group_modified.then_some("mono")
}

pub fn validate_numerical_term(term: &str, iupac_name: bool) -> Result<(), String> {
    if iupac_name && term == "sesqui" {
        return Err("P-16.4.3 sesqui is descriptive and not an IUPAC numerical prefix".into());
    }
    if term.ends_with("kis") && term.starts_with("mono") {
        return Err("P-16.4.2 mono is never combined with the ending kis".into());
    }
    Ok(())
}

pub fn enclosure_for(context: EnclosureContext) -> Enclosure {
    match context {
        EnclosureContext::FusionBridgeSpiroOrRingAssembly
        | EnclosureContext::ComponentStructuralLocants
        | EnclosureContext::AnnuleneOrFullereneSize
        | EnclosureContext::PrefixContainingParentheses
        | EnclosureContext::IsotopeDescriptor
        | EnclosureContext::FormulaRepeatCount => Enclosure::Square,
        EnclosureContext::PrefixContainingSquareAndRound => Enclosure::Curly,
        _ => Enclosure::Round,
    }
}

pub fn nesting_enclosure(depth_from_inner: usize) -> Enclosure {
    match depth_from_inner % 3 {
        0 => Enclosure::Round,
        1 => Enclosure::Square,
        _ => Enclosure::Curly,
    }
}

pub fn counts_for_nesting(role: NestingMarkRole) -> bool {
    !matches!(
        role,
        NestingMarkRole::AddedIndicatedHydrogen
            | NestingMarkRole::IntegralFusionSpiroAssemblyOrVonBaeyer
    )
}

pub fn enclose(value: &str, enclosure: Enclosure) -> Result<String, String> {
    if value.is_empty() {
        return Err("P-16.5 enclosing marks require nonempty content".into());
    }
    let (open, close) = match enclosure {
        Enclosure::Round => ('(', ')'),
        Enclosure::Square => ('[', ']'),
        Enclosure::Curly => ('{', '}'),
    };
    Ok(format!("{open}{value}{close}"))
}

pub fn nested_enclose(value: &str, levels: usize) -> Result<String, String> {
    if levels == 0 {
        return Ok(value.into());
    }
    let mut output = value.to_owned();
    for depth in 0..levels {
        output = enclose(&output, nesting_enclosure(depth))?;
    }
    Ok(output)
}

pub fn validate_balanced_enclosures(value: &str) -> Result<(), String> {
    let mut stack = Vec::new();
    for character in value.chars() {
        match character {
            '(' | '[' | '{' => stack.push(character),
            ')' | ']' | '}' => {
                let open = stack.pop().ok_or("closing enclosure has no opener")?;
                if !matches!((open, character), ('(', ')') | ('[', ']') | ('{', '}')) {
                    return Err("mismatched enclosing marks".into());
                }
            }
            _ => {}
        }
    }
    if stack.is_empty() {
        Ok(())
    } else {
        Err("unclosed enclosing mark".into())
    }
}

pub fn fusion_site_letter(value: char) -> Result<StyledToken, String> {
    if !value.is_ascii_lowercase() {
        return Err("P-16.6.1 fusion-site descriptors use lower-case italic letters".into());
    }
    Ok(StyledToken {
        text: value.to_string(),
        style: TextStyle::Italic,
    })
}

pub fn benzene_relative_descriptor(value: char, preferred: bool) -> Result<StyledToken, String> {
    if !matches!(value, 'o' | 'm' | 'p') {
        return Err("benzene relative descriptor must be o, m, or p".into());
    }
    if preferred {
        return Err(
            "P-16.6.1 strongly discourages o/m/p and excludes them from preferred names".into(),
        );
    }
    Ok(StyledToken {
        text: value.to_string(),
        style: TextStyle::Italic,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p16_0_and_p16_1_case_and_iupac_spelling() {
        validate_initial_case("ethane", false).unwrap();
        assert!(validate_initial_case("Ethane", false).is_err());
        for valid in ["sulfur", "aluminium", "caesium"] {
            normalize_element_spelling(valid).unwrap();
        }
        for invalid in ["sulphur", "aluminum", "cesium"] {
            assert!(normalize_element_spelling(invalid).is_err());
        }
    }

    #[test]
    fn p16_2_punctuation_rules_render_normative_shapes() {
        assert_eq!(comma_separated(&[1, 2]).unwrap(), "1,2");
        assert_eq!(full_stop_separated(&[3, 2, 1]).unwrap(), "3.2.1");
        assert_eq!(
            related_locant_sets(&[vec!["1".into(), "2".into()], vec!["3".into(), "4".into()]])
                .unwrap(),
            "1:2;3:4"
        );
        assert_eq!(locanted_fragment("2", "chloro").unwrap(), "2-chloro");
        assert_eq!(fusion_descriptor("1,2", "a").unwrap(), "1,2-a");
        assert_eq!(
            stereodescriptor("2E", "but-2-ene").unwrap(),
            "(2E)-but-2-ene"
        );
        assert_eq!(
            adduct_name(&["carbon monoxide", "methylborane"]).unwrap(),
            "carbon monoxide—methylborane"
        );
        assert_eq!(
            spaced_components(SpaceContext::AcidOrSalt, &["acetic", "acid"]).unwrap(),
            "acetic acid"
        );
        assert!(spaced_components(SpaceContext::SubstitutiveName, &["ethyl", "benzene"]).is_err());
    }

    #[test]
    fn p16_3_all_basic_and_complex_categories_are_exhaustive() {
        let basic = [
            MultipliedComponent::FunctionalOrCumulativeSuffix,
            MultipliedComponent::SimpleSubstituent { has_locants: false },
            MultipliedComponent::SkeletalReplacementPrefix,
            MultipliedComponent::RetainedOrSystematicComponent,
            MultipliedComponent::SimpleFunctionalModifier,
        ];
        for component in basic {
            assert_eq!(multiplicative_style(component), MultiplicativeStyle::Basic);
        }
        let complex = [
            MultipliedComponent::CompoundOrComplexPrefix,
            MultipliedComponent::ThioicOrDithioicSuffix,
            MultipliedComponent::MultipleCumulativeSuffix,
            MultipliedComponent::SubstitutedFunctionalModifier,
            MultipliedComponent::SubstitutedParentCompound,
            MultipliedComponent::AmbiguousMononuclearGroup,
            MultipliedComponent::RetainedDivalentGroup,
            MultipliedComponent::ReplacementNameComponent,
            MultipliedComponent::FusionNameComponent,
            MultipliedComponent::BeginsWithDi,
        ];
        for component in complex {
            assert_eq!(
                multiplicative_style(component),
                MultiplicativeStyle::Complex
            );
        }
        assert_eq!(
            multiply_component(2, "methyl", basic[1]).unwrap(),
            "dimethyl"
        );
        assert_eq!(
            multiply_component(
                2,
                "propan-2-yl",
                MultipliedComponent::SimpleSubstituent { has_locants: true }
            )
            .unwrap(),
            "di(propan-2-yl)"
        );
        assert_eq!(
            multiply_component(
                2,
                "2-chloropropan-2-yl",
                MultipliedComponent::CompoundOrComplexPrefix
            )
            .unwrap(),
            "bis(2-chloropropan-2-yl)"
        );
        assert_eq!(
            multiply_component(
                3,
                "sulfanyl",
                MultipliedComponent::AmbiguousMononuclearGroup
            )
            .unwrap(),
            "tris(sulfanyl)"
        );
        assert_eq!(
            multiply_component(2, "decyl", MultipliedComponent::SimpleBeginningWithDec).unwrap(),
            "di(decyl)"
        );
        assert_eq!(
            multiply_component(
                2,
                "benzene-1-sulfonic acid",
                MultipliedComponent::FunctionalizedParentWithLocants
            )
            .unwrap(),
            "di(benzene-1-sulfonic acid)"
        );
    }

    #[test]
    fn p16_4_other_numerical_terms_are_distinct() {
        assert_eq!(ring_assembly_prefix(2), Some("bi"));
        assert_eq!(ring_assembly_prefix(3), Some("ter"));
        assert_eq!(ring_assembly_prefix(4), Some("quater"));
        assert_eq!(mono_prefix(false), None);
        assert_eq!(mono_prefix(true), Some("mono"));
        assert!(validate_numerical_term("monokis", true).is_err());
        assert!(validate_numerical_term("sesqui", true).is_err());
        validate_numerical_term("sesqui", false).unwrap();
    }

    #[test]
    fn p16_5_contexts_and_nesting_cover_round_square_and_curly_rules() {
        assert_eq!(
            enclosure_for(EnclosureContext::CompoundOrComplexPrefix),
            Enclosure::Round
        );
        assert_eq!(
            enclosure_for(EnclosureContext::FusionBridgeSpiroOrRingAssembly),
            Enclosure::Square
        );
        assert_eq!(
            enclosure_for(EnclosureContext::PrefixContainingSquareAndRound),
            Enclosure::Curly
        );
        assert_eq!(nested_enclose("x", 6).unwrap(), "{[({[(x)]})]}");
        assert!(!counts_for_nesting(NestingMarkRole::AddedIndicatedHydrogen));
        assert!(!counts_for_nesting(
            NestingMarkRole::IntegralFusionSpiroAssemblyOrVonBaeyer
        ));
        assert!(counts_for_nesting(NestingMarkRole::Stereochemistry));
        validate_balanced_enclosures("3-({5-[(phenyl)oxy]pentyl}oxy)propane").unwrap();
        assert!(validate_balanced_enclosures("([)]").is_err());
    }

    #[test]
    fn p16_6_1_lowercase_italic_fusion_and_discouraged_benzene_letters() {
        assert_eq!(fusion_site_letter('b').unwrap().style, TextStyle::Italic);
        assert!(fusion_site_letter('B').is_err());
        assert!(benzene_relative_descriptor('o', true).is_err());
        assert_eq!(
            benzene_relative_descriptor('m', false).unwrap().style,
            TextStyle::Italic
        );
    }
}
