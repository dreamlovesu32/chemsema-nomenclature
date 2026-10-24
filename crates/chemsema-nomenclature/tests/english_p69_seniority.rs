use std::cmp::Ordering;

use chemsema_nomenclature::english::{
    P69MetalClass, p69_5_1_class1_priority, p69_5_1_senior_element, p69_5_2_additive_central_atom,
    p69_5_3_class2_parent_priority, p69_5_3_parent_element, p69_metal_class,
};

#[test]
fn p69_5_divides_metals_into_the_two_printed_classes() {
    assert_eq!(p69_metal_class(80), Some(P69MetalClass::Groups1To12));
    assert_eq!(p69_metal_class(51), Some(P69MetalClass::Groups13To16));
    assert_eq!(p69_metal_class(6), None);
    // P-69.5.1/.3 use explicit element sequences. Broad atomic-number
    // ranges would silently misclassify these intervening elements.
    for atomic_number in [58, 70, 90, 102, 15, 16, 33, 34, 52, 84] {
        assert_eq!(p69_metal_class(atomic_number), None, "Z={atomic_number}");
    }
}

#[test]
fn p69_5_2_always_uses_the_groups_1_to_12_metal_as_central_atom() {
    assert_eq!(p69_5_2_additive_central_atom(80, 51), Some(80));
    assert_eq!(p69_5_2_additive_central_atom(51, 80), Some(80));
    assert_eq!(p69_5_2_additive_central_atom(80, 78), None);
}

#[test]
fn p69_5_1_implements_the_official_element_sequence_table_traversal() {
    let order = [
        30, 48, 80, 112, 29, 47, 79, 111, 28, 46, 78, 110, 27, 45, 77, 109, 26, 44, 76, 108, 25,
        43, 75, 107, 24, 42, 74, 106, 23, 41, 73, 105, 22, 40, 72, 104, 21, 39, 57, 71, 89, 103, 4,
        12, 20, 38, 56, 88, 3, 11, 19, 37, 55, 87,
    ];
    for pair in order.windows(2) {
        assert_eq!(
            p69_5_1_class1_priority(pair[0], pair[1]),
            Some(Ordering::Greater)
        );
        assert_eq!(p69_5_1_senior_element(pair[0], pair[1]), Some(pair[0]));
        assert_eq!(p69_5_1_senior_element(pair[1], pair[0]), Some(pair[0]));
    }
    assert_eq!(p69_5_1_senior_element(80, 3), Some(80));
}

#[test]
fn p69_5_3_implements_the_complete_printed_class2_priority_chain() {
    let order = [51, 83, 32, 50, 82, 13, 31, 49, 81];
    for pair in order.windows(2) {
        assert_eq!(
            p69_5_3_class2_parent_priority(pair[0], pair[1]),
            Some(Ordering::Greater)
        );
        assert_eq!(p69_5_3_parent_element(pair[0], pair[1]), Some(pair[0]));
        assert_eq!(p69_5_3_parent_element(pair[1], pair[0]), Some(pair[0]));
    }
}
