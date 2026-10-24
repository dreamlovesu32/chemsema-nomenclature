use std::cmp::Ordering;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P69MetalClass {
    Groups1To12,
    Groups13To16,
}

/// P-69.2, PDF pp. 776-780: additive organometallic nomenclature applies to
/// the transition elements in Groups 3-12. Centralize their element names so
/// graph-backed generators do not silently support only the metals selected
/// for printed examples. Both historical Group 3 branches represented by the
/// 2013 element sequence table are retained.
pub fn p69_transition_metal_name(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        21 => Some("scandium"),
        22 => Some("titanium"),
        23 => Some("vanadium"),
        24 => Some("chromium"),
        25 => Some("manganese"),
        26 => Some("iron"),
        27 => Some("cobalt"),
        28 => Some("nickel"),
        29 => Some("copper"),
        30 => Some("zinc"),
        39 => Some("yttrium"),
        40 => Some("zirconium"),
        41 => Some("niobium"),
        42 => Some("molybdenum"),
        43 => Some("technetium"),
        44 => Some("ruthenium"),
        45 => Some("rhodium"),
        46 => Some("palladium"),
        47 => Some("silver"),
        48 => Some("cadmium"),
        57 => Some("lanthanum"),
        71 => Some("lutetium"),
        72 => Some("hafnium"),
        73 => Some("tantalum"),
        74 => Some("tungsten"),
        75 => Some("rhenium"),
        76 => Some("osmium"),
        77 => Some("iridium"),
        78 => Some("platinum"),
        79 => Some("gold"),
        80 => Some("mercury"),
        89 => Some("actinium"),
        103 => Some("lawrencium"),
        104 => Some("rutherfordium"),
        105 => Some("dubnium"),
        106 => Some("seaborgium"),
        107 => Some("bohrium"),
        108 => Some("hassium"),
        109 => Some("meitnerium"),
        110 => Some("darmstadtium"),
        111 => Some("roentgenium"),
        112 => Some("copernicium"),
        _ => None,
    }
}

/// Atomic-number domain paired with [`p69_transition_metal_name`].
pub fn p69_transition_metal_atomic_numbers() -> &'static [u8] {
    &[
        21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 57, 71, 72,
        73, 74, 75, 76, 77, 78, 79, 80, 89, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112,
    ]
}

// P-69.5, PDF p. 782: the first seniority decision is the explicit
// division between Groups 1-12 and Groups 13-16.
pub fn p69_metal_class(atomic_number: u8) -> Option<P69MetalClass> {
    // P-69.5.1 and P-69.5.3 provide the operational element domains for
    // the two classes.  Do not approximate periodic-table groups with broad
    // atomic-number ranges: that incorrectly admits the interior
    // lanthanoids/actinoids to class (1) and nonmetal P/S/Se/Te to class (2).
    if P6951_ORDER.contains(&atomic_number) {
        Some(P69MetalClass::Groups1To12)
    } else if P6953_ORDER.contains(&atomic_number) {
        Some(P69MetalClass::Groups13To16)
    } else {
        None
    }
}

/// Element names for the complete P-69.5.1 class-(1) sequence. This is used
/// only after the source-backed domain check, so intervening f-block elements
/// are not admitted by atomic-number range.
pub fn p69_class1_metal_name(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        3 => Some("lithium"),
        11 => Some("sodium"),
        19 => Some("potassium"),
        37 => Some("rubidium"),
        55 => Some("caesium"),
        87 => Some("francium"),
        4 => Some("beryllium"),
        12 => Some("magnesium"),
        20 => Some("calcium"),
        38 => Some("strontium"),
        56 => Some("barium"),
        88 => Some("radium"),
        _ => p69_transition_metal_name(atomic_number),
    }
}

pub fn p69_class1_metal_atomic_numbers() -> &'static [u8] {
    P6951_ORDER
}

pub fn p69_class1_metal_symbol(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        3 => Some("Li"),
        4 => Some("Be"),
        11 => Some("Na"),
        12 => Some("Mg"),
        19 => Some("K"),
        20 => Some("Ca"),
        21 => Some("Sc"),
        22 => Some("Ti"),
        23 => Some("V"),
        24 => Some("Cr"),
        25 => Some("Mn"),
        26 => Some("Fe"),
        27 => Some("Co"),
        28 => Some("Ni"),
        29 => Some("Cu"),
        30 => Some("Zn"),
        37 => Some("Rb"),
        38 => Some("Sr"),
        39 => Some("Y"),
        40 => Some("Zr"),
        41 => Some("Nb"),
        42 => Some("Mo"),
        43 => Some("Tc"),
        44 => Some("Ru"),
        45 => Some("Rh"),
        46 => Some("Pd"),
        47 => Some("Ag"),
        48 => Some("Cd"),
        55 => Some("Cs"),
        56 => Some("Ba"),
        57 => Some("La"),
        71 => Some("Lu"),
        72 => Some("Hf"),
        73 => Some("Ta"),
        74 => Some("W"),
        75 => Some("Re"),
        76 => Some("Os"),
        77 => Some("Ir"),
        78 => Some("Pt"),
        79 => Some("Au"),
        80 => Some("Hg"),
        87 => Some("Fr"),
        88 => Some("Ra"),
        89 => Some("Ac"),
        103 => Some("Lr"),
        104 => Some("Rf"),
        105 => Some("Db"),
        106 => Some("Sg"),
        107 => Some("Bh"),
        108 => Some("Hs"),
        109 => Some("Mt"),
        110 => Some("Ds"),
        111 => Some("Rg"),
        112 => Some("Cn"),
        _ => None,
    }
}

// P-69.5.2, PDF pp. 782-783: when a class-(1) and a class-(2)
// metal occur together, the Groups 1-12 atom is the additive central
// atom; the Groups 13-16 atom is expressed as a substituent or neutral
// ligand.
pub fn p69_5_2_additive_central_atom(
    left_atomic_number: u8,
    right_atomic_number: u8,
) -> Option<u8> {
    match (
        p69_metal_class(left_atomic_number),
        p69_metal_class(right_atomic_number),
    ) {
        (Some(P69MetalClass::Groups1To12), Some(P69MetalClass::Groups13To16)) => {
            Some(left_atomic_number)
        }
        (Some(P69MetalClass::Groups13To16), Some(P69MetalClass::Groups1To12)) => {
            Some(right_atomic_number)
        }
        _ => None,
    }
}

// P-69.5.1, Blue Book PDF p. 782, delegates the complete class-(1)
// ordering to Red Book 2005 IR-9.2.5 and Element Sequence Table VI
// (official PDF p. 260). This is the arrow traversal beginning
// Zn > Cd > Hg > ... and ending Li > Na > K > Rb > Cs > Fr.
const P6951_ORDER: &[u8] = &[
    30, 48, 80, 112, 29, 47, 79, 111, 28, 46, 78, 110, 27, 45, 77, 109, 26, 44, 76, 108, 25, 43,
    75, 107, 24, 42, 74, 106, 23, 41, 73, 105, 22, 40, 72, 104, 21, 39, 57, 71, 89, 103, 4, 12, 20,
    38, 56, 88, 3, 11, 19, 37, 55, 87,
];

pub fn p69_5_1_class1_priority(
    left_atomic_number: u8,
    right_atomic_number: u8,
) -> Option<Ordering> {
    let left = P6951_ORDER
        .iter()
        .position(|element| *element == left_atomic_number)?;
    let right = P6951_ORDER
        .iter()
        .position(|element| *element == right_atomic_number)?;
    Some(right.cmp(&left))
}

pub fn p69_5_1_senior_element(left_atomic_number: u8, right_atomic_number: u8) -> Option<u8> {
    match p69_5_1_class1_priority(left_atomic_number, right_atomic_number)? {
        Ordering::Greater | Ordering::Equal => Some(left_atomic_number),
        Ordering::Less => Some(right_atomic_number),
    }
}

// P-69.5.3, PDF p. 783: for two class-(2) atoms, substitutive
// nomenclature follows this stated parent-hydride priority order.
const P6953_ORDER: &[u8] = &[51, 83, 32, 50, 82, 13, 31, 49, 81];

pub fn p69_5_3_class2_parent_priority(
    left_atomic_number: u8,
    right_atomic_number: u8,
) -> Option<Ordering> {
    let left = P6953_ORDER
        .iter()
        .position(|element| *element == left_atomic_number)?;
    let right = P6953_ORDER
        .iter()
        .position(|element| *element == right_atomic_number)?;
    Some(right.cmp(&left))
}

pub fn p69_5_3_parent_element(left_atomic_number: u8, right_atomic_number: u8) -> Option<u8> {
    match p69_5_3_class2_parent_priority(left_atomic_number, right_atomic_number)? {
        Ordering::Greater | Ordering::Equal => Some(left_atomic_number),
        Ordering::Less => Some(right_atomic_number),
    }
}
