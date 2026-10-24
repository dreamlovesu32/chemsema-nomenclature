//! Family ownership used by the executable dispatchers, separate from failure.
use crate::{NamingFailure, NamingResult};

pub(crate) enum FamilyAttempt<T> {
    NotApplicable,
    Owned(Result<T, NamingFailure>),
}

impl<T> FamilyAttempt<T> {
    /// A recognizer must return None only before claiming its structural domain.
    /// Public callers validate the graph before invoking these recognizers.
    pub(crate) fn from_recognition(result: Result<Option<T>, NamingFailure>) -> Self {
        match result {
            Ok(None) => Self::NotApplicable,
            Ok(Some(value)) => Self::Owned(Ok(value)),
            Err(error) => Self::Owned(Err(error)),
        }
    }

    pub(crate) fn into_result(
        self,
        outside_domain: impl FnOnce() -> NamingFailure,
    ) -> Result<T, NamingFailure> {
        match self {
            Self::NotApplicable => Err(outside_domain()),
            Self::Owned(result) => result,
        }
    }
}

/// P-12.4: no generic ordering of family names establishes a chemical winner.
/// Recognizers supply their own candidates; different remaining constructions
/// require a rule comparator before this shared boundary may select one.
pub(crate) fn select_family_names(
    attempts: impl IntoIterator<Item = (&'static str, FamilyAttempt<NamingResult>)>,
    request: crate::NameKind,
) -> FamilyAttempt<NamingResult> {
    let mut names: Vec<NamingResult> = Vec::new();
    let mut causes = Vec::new();
    let mut families = Vec::new();
    let mut ineligible = Vec::new();
    for (family, attempt) in attempts {
        let FamilyAttempt::Owned(result) = attempt else {
            continue;
        };
        families.push(family);
        match result {
            Ok(candidate) => {
                // P-12.1/.4: a proven general-only construction cannot compete
                // for PIN, but still owns its structural domain against fallback.
                if !crate::engine::public_name_kind_matches(
                    &candidate.name,
                    candidate.kind,
                    request,
                ) {
                    ineligible.push(candidate.name);
                    continue;
                }
                if let Some(same) = names.iter_mut().find(|n| {
                    n.name == candidate.name
                        && n.kind == candidate.kind
                        && n.language == candidate.language
                        && n.rule_set == candidate.rule_set
                }) {
                    for decision in candidate.decisions {
                        if !same.decisions.contains(&decision) {
                            same.decisions.push(decision);
                        }
                    }
                    for warning in candidate.warnings {
                        if !same.warnings.contains(&warning) {
                            same.warnings.push(warning);
                        }
                    }
                } else {
                    names.push(candidate);
                }
            }
            Err(error) => causes.push(error),
        }
    }
    if families.is_empty() {
        return FamilyAttempt::NotApplicable;
    }
    if names.len() == 1 && causes.is_empty() {
        return FamilyAttempt::Owned(Ok(names.pop().unwrap()));
    }
    if names.is_empty() && causes.is_empty() {
        return FamilyAttempt::Owned(Err(NamingFailure::Unsupported {
            feature: format!(
                "recognized structural families have only names ineligible for {request:?}: {ineligible:?}"
            ),
            rule_area: families.join(" / "),
        }));
    }
    if names.is_empty() && causes.len() == 1 {
        return FamilyAttempt::Owned(Err(causes.pop().unwrap()));
    }
    FamilyAttempt::Owned(Err(NamingFailure::Unresolved {
        message: format!(
            "applicable families require an implemented comparison; surviving names: {:?}",
            names.iter().map(|n| (&n.name, n.kind)).collect::<Vec<_>>()
        ),
        rule_area: families.join(" / "),
        causes,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{NameKind, NamingLanguage, RuleSetId};
    fn candidate(name: &str) -> FamilyAttempt<NamingResult> {
        FamilyAttempt::Owned(Ok(NamingResult {
            name: name.into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: Vec::new(),
            warnings: Vec::new(),
        }))
    }
    #[test]
    fn a_possible_better_construction_cannot_disappear_behind_a_success() {
        for reverse in [false, true] {
            let mut attempts = vec![
                ("selected", candidate("candidate-a")),
                (
                    "unresolved",
                    FamilyAttempt::Owned(Err(NamingFailure::Unresolved {
                        message: "an applicable comparator is missing".into(),
                        rule_area: "comparison".into(),
                        causes: Vec::new(),
                    })),
                ),
            ];
            if reverse {
                attempts.reverse();
            }
            assert!(
                matches!(select_family_names(attempts, NameKind::Preferred), FamilyAttempt::Owned(Err(NamingFailure::Unresolved { causes, .. })) if causes.len() == 1)
            );
        }
    }
    #[test]
    fn distinct_names_need_rules_and_lexical_order_cannot_decide() {
        for (a, b) in [("z-name", "a-name"), ("a-name", "z-name")] {
            assert!(matches!(
                select_family_names(
                    [("one", candidate(a)), ("two", candidate(b))],
                    NameKind::Preferred
                ),
                FamilyAttempt::Owned(Err(NamingFailure::Unresolved { .. }))
            ));
        }
        assert!(matches!(
            select_family_names(
                [("one", candidate("same")), ("two", candidate("same"))],
                NameKind::Preferred
            ),
            FamilyAttempt::Owned(Ok(_))
        ));
    }
}
