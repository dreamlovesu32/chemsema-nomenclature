use chemsema_nomenclature::english::advanced::{
    PhaneParentNumberingProfile, SimplifiedPhaneSkeleton, compare_phane_parent_numberings,
};

#[test]
fn p26_2_1_all_four_simplified_skeleton_classes_roundtrip() {
    let skeletons = [
        SimplifiedPhaneSkeleton::Acyclic(9),
        SimplifiedPhaneSkeleton::Monocyclic(7),
        SimplifiedPhaneSkeleton::VonBaeyer {
            nodes: 14,
            bridges: [6, 6, 0],
        },
        SimplifiedPhaneSkeleton::Spiro {
            // P-26.2.1 delegates to the P-24 spiro descriptor: both path
            // counts exclude the one shared spiro node (5 + 7 + 1 = 13).
            nodes: 13,
            paths: [5, 7],
        },
    ];
    for skeleton in skeletons {
        let name = skeleton.name().unwrap();
        assert_eq!(SimplifiedPhaneSkeleton::parse(&name).unwrap(), skeleton);
    }
}

#[test]
fn p26_4_numbering_applies_the_complete_hierarchy() {
    let preferred = PhaneParentNumberingProfile {
        superatom_locants: vec![1, 4, 7],
        amplificant_seniority_by_superatom: vec![0, 1, 2],
        adjacent_attachment_locants_by_skeleton_locant: vec![2, 3, 5],
        attachment_sets_by_amplificant_seniority: vec![vec![2, 4], vec![3, 5], vec![2, 5]],
        attachment_sets_by_superatom: vec![vec![2, 4], vec![3, 5], vec![2, 5]],
    };
    let worse_superatoms = PhaneParentNumberingProfile {
        superatom_locants: vec![1, 5, 7],
        ..preferred.clone()
    };
    assert!(compare_phane_parent_numberings(&preferred, &worse_superatoms).is_lt());

    let worse_final_attachment = PhaneParentNumberingProfile {
        attachment_sets_by_superatom: vec![vec![2, 5], vec![3, 5], vec![2, 5]],
        ..preferred.clone()
    };
    assert!(compare_phane_parent_numberings(&preferred, &worse_final_attachment).is_lt());
}
