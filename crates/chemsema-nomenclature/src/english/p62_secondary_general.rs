//! P-62.2.2 explicit exclusions. Positive names use structural grammar.
const REJECTED_NAMES: &[&str] = &[
    "azanediyldibenzene",
    "2,2′-dichlorodiethylamine",
    "N-(2-chloroethyl)propylamine",
    "N-ethyl-N-propylbutylamine",
    "disilazane",
    "N-(pyridin-3-yl)aniline",
    "N-cyclopropylbutan-1-amine",
    "5,6,7,8-tetrahydrodi(2-naphthyl)amine",
];

pub(crate) fn p62_2_2_rejected_general_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{NameInput, NameKind, NamingLanguage, name_to_structure};
    #[test]
    fn every_printed_not_name_is_a_hard_boundary() {
        for &name in REJECTED_NAMES {
            assert!(p62_2_2_rejected_general_name(name));
            assert!(
                name_to_structure(&NameInput {
                    name: name.into(),
                    kind: Some(NameKind::Systematic),
                    language: NamingLanguage::English
                })
                .is_err(),
                "{name}"
            );
        }
    }
}
