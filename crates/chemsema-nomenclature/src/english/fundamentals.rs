//! Executable general English nomenclature rules from Blue Book P-14.1 through P-14.3.1.

use super::orthography::{StyledText, StyledToken, TextStyle, render_primes};
use std::collections::HashMap;
use std::sync::OnceLock;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Element {
    B,
    Al,
    Ga,
    In,
    Tl,
    C,
    Si,
    Ge,
    Sn,
    Pb,
    N,
    P,
    As,
    Sb,
    Bi,
    O,
    S,
    Se,
    Te,
    Po,
    F,
    Cl,
    Br,
    I,
    At,
}

pub fn parse_standard_bonding_element(symbol: &str) -> Result<Element, String> {
    match symbol {
        "B" => Ok(Element::B),
        "Al" => Ok(Element::Al),
        "Ga" => Ok(Element::Ga),
        "In" => Ok(Element::In),
        "Tl" => Ok(Element::Tl),
        "C" => Ok(Element::C),
        "Si" => Ok(Element::Si),
        "Ge" => Ok(Element::Ge),
        "Sn" => Ok(Element::Sn),
        "Pb" => Ok(Element::Pb),
        "N" => Ok(Element::N),
        "P" => Ok(Element::P),
        "As" => Ok(Element::As),
        "Sb" => Ok(Element::Sb),
        "Bi" => Ok(Element::Bi),
        "O" => Ok(Element::O),
        "S" => Ok(Element::S),
        "Se" => Ok(Element::Se),
        "Te" => Ok(Element::Te),
        "Po" => Ok(Element::Po),
        "F" => Ok(Element::F),
        "Cl" => Ok(Element::Cl),
        "Br" => Ok(Element::Br),
        "I" => Ok(Element::I),
        "At" => Ok(Element::At),
        _ => Err("P-14.1.2 element is outside the standard bonding-number table".into()),
    }
}

/// P-14.1.1 bonding number: total bond equivalents to adjacent skeletal atoms plus hydrogens.
pub fn bonding_number(bond_orders: &[u8], hydrogen_count: u8) -> Result<u8, String> {
    if bond_orders.iter().any(|order| !matches!(order, 1..=4)) {
        return Err(
            "P-14.1.1 bonding equivalents must be single, double, triple, or quadruple".into(),
        );
    }
    bond_orders
        .iter()
        .try_fold(hydrogen_count, |sum, order| sum.checked_add(*order))
        .ok_or_else(|| "P-14.1.1 bonding number overflow".into())
}

/// P-14.1.2 standard bonding numbers for Groups 13 through 17.
pub const fn standard_bonding_number(element: Element) -> u8 {
    match element {
        Element::B | Element::Al | Element::Ga | Element::In | Element::Tl => 3,
        Element::C | Element::Si | Element::Ge | Element::Sn | Element::Pb => 4,
        Element::N | Element::P | Element::As | Element::Sb | Element::Bi => 3,
        Element::O | Element::S | Element::Se | Element::Te | Element::Po => 2,
        Element::F | Element::Cl | Element::Br | Element::I | Element::At => 1,
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LambdaDescriptor {
    pub locant: Option<String>,
    pub bonding_number: u8,
}

impl LambdaDescriptor {
    /// P-14.1.3 uses λ followed by a nonitalic arabic number, immediately after its locant.
    pub fn render(&self) -> Result<String, String> {
        Ok(self.render_styled()?.plain_text())
    }

    /// Preserve the convention's typography: the optional locant and bonding number are Roman,
    /// while the lambda symbol is an italic semantic token.
    pub fn render_styled(&self) -> Result<StyledText, String> {
        if self.bonding_number == 0 || self.locant.as_ref().is_some_and(String::is_empty) {
            return Err("P-14.1.3 requires a positive bonding number and a nonempty locant".into());
        }
        let mut segments = Vec::new();
        if let Some(locant) = &self.locant {
            segments.push(StyledToken {
                text: locant.clone(),
                style: TextStyle::Roman,
            });
        }
        segments.push(StyledToken {
            text: "λ".into(),
            style: TextStyle::Italic,
        });
        segments.push(StyledToken {
            text: self.bonding_number.to_string(),
            style: TextStyle::Roman,
        });
        Ok(StyledText { segments })
    }

    pub fn parse(value: &str) -> Result<Self, String> {
        let (locant, number) = value
            .split_once('λ')
            .ok_or("P-14.1.3 lambda descriptor must contain λ")?;
        if number.is_empty() || !number.chars().all(|character| character.is_ascii_digit()) {
            return Err("P-14.1.3 lambda descriptor requires an arabic bonding number".into());
        }
        let bonding_number = number
            .parse::<u8>()
            .map_err(|_| "P-14.1.3 bonding number is outside the supported integer range")?;
        if bonding_number == 0 {
            return Err("P-14.1.3 bonding number must be positive".into());
        }
        Ok(Self {
            locant: (!locant.is_empty()).then(|| locant.to_owned()),
            bonding_number,
        })
    }
}

pub fn render_lambda_descriptor(value: &LambdaDescriptor) -> Result<StyledText, String> {
    value.render_styled()
}

pub fn parse_lambda_descriptor(value: &str) -> Result<LambdaDescriptor, String> {
    LambdaDescriptor::parse(value)
}

const UNIT: [&str; 10] = [
    "", "hen", "do", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona",
];
const TENS: [&str; 10] = [
    "",
    "deca",
    "icosa",
    "triaconta",
    "tetraconta",
    "pentaconta",
    "hexaconta",
    "heptaconta",
    "octaconta",
    "nonaconta",
];
const HUNDREDS: [&str; 10] = [
    "", "hecta", "dicta", "tricta", "tetracta", "pentacta", "hexacta", "heptacta", "octacta",
    "nonacta",
];
const THOUSANDS: [&str; 10] = [
    "", "kilia", "dilia", "trilia", "tetralia", "pentalia", "hexalia", "heptalia", "octalia",
    "nonalia",
];

/// P-14.2.1 systematic basic numerical term for 1 through 9999.
pub fn basic_numerical_term(number: usize) -> Result<String, String> {
    if !(1..=9999).contains(&number) {
        return Err("P-14.2.1 numerical terms are implemented for 1 through 9999".into());
    }
    if number == 1 {
        return Ok("mono".into());
    }
    if number == 2 {
        return Ok("di".into());
    }
    if number == 11 {
        return Ok("undeca".into());
    }
    let ones = number % 10;
    let tens = number / 10 % 10;
    let hundreds = number / 100 % 10;
    let thousands = number / 1000;
    let mut term = String::new();
    if number % 100 == 11 {
        term.push_str("undeca");
    } else {
        if ones != 0 {
            term.push_str(UNIT[ones]);
        }
        if tens != 0 {
            let tens_term = TENS[tens];
            if tens == 2 && term.ends_with(['a', 'i', 'o', 'u', 'e']) {
                term.push_str(&tens_term[1..]);
            } else {
                term.push_str(tens_term);
            }
        }
    }
    if hundreds != 0 {
        term.push_str(HUNDREDS[hundreds]);
    }
    if thousands != 0 {
        if thousands == 1 && number % 1000 == 1 {
            term.push_str("killa");
        } else if thousands == 1 {
            term.push_str("kilia");
        } else {
            term.push_str(THOUSANDS[thousands]);
        }
    }
    Ok(term)
}

pub fn parse_basic_numerical_term(term: &str) -> Result<usize, String> {
    if term.is_empty() {
        return Err("P-14.2.1 basic numerical term cannot be empty".into());
    }
    static TERMS: OnceLock<HashMap<String, usize>> = OnceLock::new();
    TERMS
        .get_or_init(|| {
            (1..=9999)
                .map(|number| (basic_numerical_term(number).unwrap(), number))
                .collect()
        })
        .get(term)
        .copied()
        .ok_or_else(|| "P-14.2.1 unrecognized basic numerical term".into())
}

/// P-14.2.2 numerical term for a compound or complex feature.
pub fn complex_numerical_term(number: usize) -> Result<String, String> {
    match number {
        1 => Err("P-14.2.2 has no complex multiplicative counterpart of mono".into()),
        2 => Ok("bis".into()),
        3 => Ok("tris".into()),
        _ => Ok(format!("{}kis", basic_numerical_term(number)?)),
    }
}

pub fn parse_complex_numerical_term(term: &str) -> Result<usize, String> {
    match term {
        "bis" => Ok(2),
        "tris" => Ok(3),
        _ => {
            let basic = term
                .strip_suffix("kis")
                .ok_or("P-14.2.2 complex numerical term must be bis, tris, or end in kis")?;
            let number = parse_basic_numerical_term(basic)?;
            (number >= 4)
                .then_some(number)
                .ok_or_else(|| "P-14.2.2 kis series begins at four".into())
        }
    }
}

/// P-14.2.3 numerical term for an assembly of identical ring units.
pub fn assembly_numerical_term(number: usize) -> Result<String, String> {
    let retained = [
        "", "", "bi", "ter", "quater", "quinque", "sexi", "septi", "octi", "novi", "deci",
    ];
    if number < 2 {
        return Err("P-14.2.3 an assembly multiplicative term requires at least two units".into());
    }
    if let Some(term) = retained.get(number) {
        return Ok((*term).into());
    }
    let mut term = basic_numerical_term(number)?;
    if !term.ends_with('a') {
        return Err("P-14.2.3 assembly term requires a basic term ending in a".into());
    }
    term.pop();
    term.push('i');
    Ok(term)
}

pub fn parse_assembly_numerical_term(term: &str) -> Result<usize, String> {
    if term.is_empty() {
        return Err("P-14.2.3 assembly numerical term cannot be empty".into());
    }
    static TERMS: OnceLock<HashMap<String, usize>> = OnceLock::new();
    TERMS
        .get_or_init(|| {
            (2..=9999)
                .map(|number| (assembly_numerical_term(number).unwrap(), number))
                .collect()
        })
        .get(term)
        .copied()
        .ok_or_else(|| "P-14.2.3 unrecognized assembly numerical term".into())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Locant {
    Arabic(usize),
    Primed {
        number: usize,
        primes: usize,
    },
    LetterPrimed {
        symbol: String,
        primes: usize,
    },
    Fused {
        number: usize,
        primes: usize,
        letter: char,
    },
    ItalicElement(String),
    Greek(char),
    Compound {
        outer: usize,
        inner: usize,
    },
    Composite(String),
}

impl Locant {
    /// P-14.3.1 renders the traditional and newer composite locant families without losing type.
    pub fn render(&self) -> Result<StyledText, String> {
        let (text, style) = match self {
            Self::Arabic(number) => (number.to_string(), TextStyle::Roman),
            Self::Primed { number, primes } => (
                format!("{number}{}", render_primes(*primes)?),
                TextStyle::Roman,
            ),
            Self::LetterPrimed { symbol, primes } => {
                let greek = symbol.chars().count() == 1
                    && symbol.chars().next().is_some_and(is_lower_greek);
                if (!is_element_symbol(symbol) && !greek) || *primes == 0 {
                    return Err("P-14.3.1 primed letter locant requires an element/Greek symbol and at least one prime".into());
                }
                return Ok(StyledText {
                    segments: vec![
                        StyledToken {
                            text: symbol.clone(),
                            style: TextStyle::Italic,
                        },
                        StyledToken {
                            text: render_primes(*primes)?,
                            style: TextStyle::Roman,
                        },
                    ],
                });
            }
            Self::Fused {
                number,
                primes,
                letter,
            } => {
                if !letter.is_ascii_lowercase() {
                    return Err(
                        "P-14.3.1 fused locant suffix must be a lower-case Roman letter".into(),
                    );
                }
                (
                    format!("{number}{}{letter}", render_primes(*primes)?),
                    TextStyle::Roman,
                )
            }
            Self::ItalicElement(symbol) => {
                if !is_element_symbol(symbol) {
                    return Err("P-14.3.1 italic letter locant must be an element symbol".into());
                }
                (symbol.clone(), TextStyle::Italic)
            }
            Self::Greek(letter) => {
                if !matches!(
                    letter,
                    'α' | 'β'
                        | 'γ'
                        | 'δ'
                        | 'ε'
                        | 'ζ'
                        | 'η'
                        | 'θ'
                        | 'ι'
                        | 'κ'
                        | 'λ'
                        | 'μ'
                        | 'ν'
                        | 'ξ'
                        | 'ο'
                        | 'π'
                        | 'ρ'
                        | 'σ'
                        | 'τ'
                        | 'υ'
                        | 'φ'
                        | 'χ'
                        | 'ψ'
                        | 'ω'
                ) {
                    return Err("P-14.3.1 Greek locant requires a lower-case Greek letter".into());
                }
                (letter.to_string(), TextStyle::Roman)
            }
            Self::Compound { outer, inner } => (format!("{outer}({inner})"), TextStyle::Roman),
            Self::Composite(value) => {
                if value.is_empty() || !value.chars().any(is_number_character) {
                    return Err(
                        "P-14.3.1 composite locant must be nonempty and contain a number".into(),
                    );
                }
                if let Some(symbol_length) = leading_italic_symbol_length(value) {
                    return Ok(StyledText {
                        segments: vec![
                            StyledToken {
                                text: value[..symbol_length].into(),
                                style: TextStyle::Italic,
                            },
                            StyledToken {
                                text: value[symbol_length..].into(),
                                style: TextStyle::Roman,
                            },
                        ],
                    });
                }
                (value.clone(), TextStyle::Roman)
            }
        };
        Ok(StyledText {
            segments: vec![StyledToken { text, style }],
        })
    }

    pub fn parse(value: &str, style: TextStyle) -> Result<Self, String> {
        if value.is_empty() {
            return Err("P-14.3.1 locant cannot be empty".into());
        }
        if style == TextStyle::Italic {
            if value.chars().any(is_number_character) {
                let locant = Self::Composite(value.into());
                locant.render()?;
                return Ok(locant);
            }
            if is_element_symbol(value) {
                return Ok(Self::ItalicElement(value.into()));
            }
            let symbol_end = value
                .char_indices()
                .find(|(_, character)| *character == '′' || *character == ' ')
                .map_or(value.len(), |(index, _)| index);
            if symbol_end < value.len() {
                let locant = Self::LetterPrimed {
                    symbol: value[..symbol_end].into(),
                    primes: super::orthography::parse_primes(&value[symbol_end..])?,
                };
                locant.render()?;
                return Ok(locant);
            }
            return Err("P-14.3.1 italic locant must be an element/Greek symbol".into());
        }
        if value.chars().count() == 1 {
            let character = value.chars().next().unwrap();
            if character.is_ascii_digit() {
                return Ok(Self::Arabic(character.to_digit(10).unwrap() as usize));
            }
            if matches!(
                character,
                'α' | 'β'
                    | 'γ'
                    | 'δ'
                    | 'ε'
                    | 'ζ'
                    | 'η'
                    | 'θ'
                    | 'ι'
                    | 'κ'
                    | 'λ'
                    | 'μ'
                    | 'ν'
                    | 'ξ'
                    | 'ο'
                    | 'π'
                    | 'ρ'
                    | 'σ'
                    | 'τ'
                    | 'υ'
                    | 'φ'
                    | 'χ'
                    | 'ψ'
                    | 'ω'
            ) {
                return Ok(Self::Greek(character));
            }
        }
        if let Some((outer, rest)) = value.split_once('(')
            && let Some(inner) = rest.strip_suffix(')')
        {
            return Ok(Self::Compound {
                outer: outer
                    .parse()
                    .map_err(|_| "P-14.3.1 invalid outer compound locant")?,
                inner: inner
                    .parse()
                    .map_err(|_| "P-14.3.1 invalid inner compound locant")?,
            });
        }
        let digit_end = value
            .char_indices()
            .find(|(_, character)| !character.is_ascii_digit())
            .map_or(value.len(), |(index, _)| index);
        if digit_end > 0 {
            let number = value[..digit_end]
                .parse::<usize>()
                .map_err(|_| "P-14.3.1 invalid arabic locant")?;
            let tail = &value[digit_end..];
            if tail.is_empty() {
                return Ok(Self::Arabic(number));
            }
            let (prime_text, letter) = tail
                .char_indices()
                .find(|(_, character)| character.is_ascii_lowercase())
                .map_or((tail, None), |(index, character)| {
                    (&tail[..index], Some(character))
                });
            let primes = render_primes(super::orthography::parse_primes(prime_text)?)?;
            if primes != prime_text {
                return Err("P-14.3.1 prime grouping is not canonical".into());
            }
            return Ok(match letter {
                Some(letter) if tail.ends_with(letter) => Self::Fused {
                    number,
                    primes: super::orthography::parse_primes(prime_text)?,
                    letter,
                },
                Some(_) => return Err("P-14.3.1 fused letter must terminate the locant".into()),
                None => Self::Primed {
                    number,
                    primes: super::orthography::parse_primes(prime_text)?,
                },
            });
        }
        if value.chars().any(is_number_character) {
            return Ok(Self::Composite(value.into()));
        }
        Err("P-14.3.1 unrecognized locant form".into())
    }
}

pub fn render_locant(value: &Locant) -> Result<StyledText, String> {
    value.render()
}

pub fn parse_locant(value: &str, style: TextStyle) -> Result<Locant, String> {
    Locant::parse(value, style)
}

fn is_number_character(character: char) -> bool {
    character.is_ascii_digit()
        || matches!(
            character,
            '⁰' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹'
        )
}

fn leading_italic_symbol_length(value: &str) -> Option<usize> {
    if value.chars().next().is_some_and(is_lower_greek) {
        return value.chars().next().map(char::len_utf8);
    }
    let mut characters = value.char_indices();
    let (_, first) = characters.next()?;
    if !first.is_ascii_uppercase() {
        return None;
    }
    if let Some((second_index, second)) = characters.next()
        && second.is_ascii_lowercase()
    {
        let end = second_index + second.len_utf8();
        if is_element_symbol(&value[..end]) {
            return Some(end);
        }
    }
    is_element_symbol(&value[..first.len_utf8()]).then_some(first.len_utf8())
}

fn is_lower_greek(character: char) -> bool {
    matches!(
        character,
        'α' | 'β'
            | 'γ'
            | 'δ'
            | 'ε'
            | 'ζ'
            | 'η'
            | 'θ'
            | 'ι'
            | 'κ'
            | 'λ'
            | 'μ'
            | 'ν'
            | 'ξ'
            | 'ο'
            | 'π'
            | 'ρ'
            | 'σ'
            | 'τ'
            | 'υ'
            | 'φ'
            | 'χ'
            | 'ψ'
            | 'ω'
    )
}

pub fn is_element_symbol(symbol: &str) -> bool {
    matches!(
        symbol,
        "H" | "He"
            | "Li"
            | "Be"
            | "B"
            | "C"
            | "N"
            | "O"
            | "F"
            | "Ne"
            | "Na"
            | "Mg"
            | "Al"
            | "Si"
            | "P"
            | "S"
            | "Cl"
            | "Ar"
            | "K"
            | "Ca"
            | "Sc"
            | "Ti"
            | "V"
            | "Cr"
            | "Mn"
            | "Fe"
            | "Co"
            | "Ni"
            | "Cu"
            | "Zn"
            | "Ga"
            | "Ge"
            | "As"
            | "Se"
            | "Br"
            | "Kr"
            | "Rb"
            | "Sr"
            | "Y"
            | "Zr"
            | "Nb"
            | "Mo"
            | "Tc"
            | "Ru"
            | "Rh"
            | "Pd"
            | "Ag"
            | "Cd"
            | "In"
            | "Sn"
            | "Sb"
            | "Te"
            | "I"
            | "Xe"
            | "Cs"
            | "Ba"
            | "La"
            | "Ce"
            | "Pr"
            | "Nd"
            | "Pm"
            | "Sm"
            | "Eu"
            | "Gd"
            | "Tb"
            | "Dy"
            | "Ho"
            | "Er"
            | "Tm"
            | "Yb"
            | "Lu"
            | "Hf"
            | "Ta"
            | "W"
            | "Re"
            | "Os"
            | "Ir"
            | "Pt"
            | "Au"
            | "Hg"
            | "Tl"
            | "Pb"
            | "Bi"
            | "Po"
            | "At"
            | "Rn"
            | "Fr"
            | "Ra"
            | "Ac"
            | "Th"
            | "Pa"
            | "U"
            | "Np"
            | "Pu"
            | "Am"
            | "Cm"
            | "Bk"
            | "Cf"
            | "Es"
            | "Fm"
            | "Md"
            | "No"
            | "Lr"
            | "Rf"
            | "Db"
            | "Sg"
            | "Bh"
            | "Hs"
            | "Mt"
            | "Ds"
            | "Rg"
            | "Cn"
            | "Nh"
            | "Fl"
            | "Mc"
            | "Lv"
            | "Ts"
            | "Og"
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p14_1_bonding_number_table_and_lambda_are_bidirectional() {
        assert_eq!(bonding_number(&[], 2).unwrap(), 2);
        assert_eq!(bonding_number(&[1, 1, 1], 2).unwrap(), 5);
        assert_eq!(standard_bonding_number(Element::S), 2);
        assert_eq!(standard_bonding_number(Element::P), 3);
        assert_eq!(standard_bonding_number(Element::C), 4);
        let descriptor = LambdaDescriptor {
            locant: Some("6".into()),
            bonding_number: 5,
        };
        assert_eq!(descriptor.render().unwrap(), "6λ5");
        assert_eq!(LambdaDescriptor::parse("6λ5").unwrap(), descriptor);
        assert!(LambdaDescriptor::parse("λx").is_err());
    }

    #[test]
    fn p14_2_all_three_multiplicative_families_follow_the_tables() {
        for (number, expected) in [
            (1, "mono"),
            (2, "di"),
            (11, "undeca"),
            (14, "tetradeca"),
            (21, "henicosa"),
            (22, "docosa"),
            (111, "undecahecta"),
            (363, "trihexacontatricta"),
            (486, "hexaoctacontatetracta"),
            (1001, "henkilla"),
            (1002, "dokilia"),
        ] {
            assert_eq!(basic_numerical_term(number).unwrap(), expected);
        }
        assert_eq!(complex_numerical_term(2).unwrap(), "bis");
        assert_eq!(complex_numerical_term(3).unwrap(), "tris");
        assert_eq!(complex_numerical_term(4).unwrap(), "tetrakis");
        assert_eq!(complex_numerical_term(231).unwrap(), "hentriacontadictakis");
        assert!(complex_numerical_term(1).is_err());
        assert_eq!(assembly_numerical_term(2).unwrap(), "bi");
        assert_eq!(assembly_numerical_term(4).unwrap(), "quater");
        assert_eq!(assembly_numerical_term(11).unwrap(), "undeci");
        assert_eq!(assembly_numerical_term(40).unwrap(), "tetraconti");
        for number in 1..=9999 {
            let basic = basic_numerical_term(number).unwrap();
            assert_eq!(parse_basic_numerical_term(&basic).unwrap(), number);
            if number >= 2 {
                let assembly = assembly_numerical_term(number).unwrap();
                assert_eq!(parse_assembly_numerical_term(&assembly).unwrap(), number);
            }
            if number >= 2 {
                let complex = complex_numerical_term(number).unwrap();
                assert_eq!(parse_complex_numerical_term(&complex).unwrap(), number);
            }
        }
    }

    #[test]
    fn p14_3_1_locant_types_preserve_prime_and_style_semantics() {
        assert_eq!(Locant::Arabic(3).render().unwrap().plain_text(), "3");
        assert_eq!(
            Locant::Primed {
                number: 1,
                primes: 2
            }
            .render()
            .unwrap()
            .plain_text(),
            "1′′"
        );
        assert_eq!(
            Locant::Fused {
                number: 4,
                primes: 1,
                letter: 'a'
            }
            .render()
            .unwrap()
            .plain_text(),
            "4′a"
        );
        assert_eq!(
            Locant::ItalicElement("N".into()).render().unwrap().segments[0].style,
            TextStyle::Italic
        );
        assert_eq!(Locant::Greek('β').render().unwrap().plain_text(), "β");
        assert_eq!(
            Locant::Compound {
                outer: 1,
                inner: 10
            }
            .render()
            .unwrap()
            .plain_text(),
            "1(10)"
        );
        assert_eq!(
            Locant::Composite("N2′".into())
                .render()
                .unwrap()
                .plain_text(),
            "N2′"
        );
        assert!(
            Locant::Fused {
                number: 4,
                primes: 1,
                letter: 'A'
            }
            .render()
            .is_err()
        );
        for locant in [
            Locant::Arabic(32),
            Locant::Primed {
                number: 2,
                primes: 2,
            },
            Locant::LetterPrimed {
                symbol: "N".into(),
                primes: 1,
            },
            Locant::Fused {
                number: 3,
                primes: 1,
                letter: 'a',
            },
            Locant::ItalicElement("O".into()),
            Locant::Greek('α'),
            Locant::Compound {
                outer: 5,
                inner: 17,
            },
            Locant::Composite("N²′".into()),
        ] {
            let text = locant.render().unwrap();
            assert_eq!(
                Locant::parse(&text.plain_text(), text.segments[0].style).unwrap(),
                locant
            );
        }
        let primed_n = Locant::LetterPrimed {
            symbol: "N".into(),
            primes: 1,
        }
        .render()
        .unwrap();
        assert_eq!(primed_n.segments[0].style, TextStyle::Italic);
        assert_eq!(primed_n.segments[1].style, TextStyle::Roman);
    }
}
