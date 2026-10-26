//! Graph-level retained hydrocarbon parents from Blue Book P-22.1.3.

use crate::graph::{BondKind, ChemicalGraphV1};

use super::fundamentals::Element;
use super::parent_graph::{ParentHydrideAtom, ParentHydrideBond, ParentHydrideSkeleton};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedHydrocarbonParent {
    Toluene,
    OrthoXylene,
    MetaXylene,
    ParaXylene,
    Mesitylene,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedSubstitutionPolicy {
    ListedGroupsGeneralNomenclatureOnly,
    NoSubstitution,
}

impl RetainedHydrocarbonParent {
    pub const fn name(self) -> &'static str {
        // P-22.1.3: toluene and the three locanted xylene isomers are preferred retained parent
        // hydrides; mesitylene is retained for general nomenclature only.
        match self {
            Self::Toluene => "toluene",
            Self::OrthoXylene => "1,2-xylene",
            Self::MetaXylene => "1,3-xylene",
            Self::ParaXylene => "1,4-xylene",
            Self::Mesitylene => "mesitylene",
        }
    }

    pub const fn preferred(self) -> bool {
        !matches!(self, Self::Mesitylene)
    }

    pub const fn substitution_policy(self) -> RetainedSubstitutionPolicy {
        // P-22.1.3/P-15.1.8: retained hydrocarbon parents in this set are not freely
        // substitutable; toluene's listed-substitution allowance is general nomenclature only.
        match self {
            Self::Toluene => RetainedSubstitutionPolicy::ListedGroupsGeneralNomenclatureOnly,
            Self::OrthoXylene | Self::MetaXylene | Self::ParaXylene | Self::Mesitylene => {
                RetainedSubstitutionPolicy::NoSubstitution
            }
        }
    }

    pub fn graph(self) -> Result<ChemicalGraphV1, String> {
        let substituents: &[usize] = match self {
            Self::Toluene => &[0],
            Self::OrthoXylene => &[0, 1],
            Self::MetaXylene => &[0, 2],
            Self::ParaXylene => &[0, 3],
            Self::Mesitylene => &[0, 2, 4],
        };
        alkylbenzene_graph(substituents)
    }

    pub fn parse(name: &str) -> Result<Self, String> {
        // P-22.1.3: o-, m-, and p-xylene are accepted general-name aliases for the preferred
        // locanted xylene names, but cumene and cymene are deliberately absent.
        match name {
            "toluene" => Ok(Self::Toluene),
            "1,2-xylene" | "o-xylene" => Ok(Self::OrthoXylene),
            "1,3-xylene" | "m-xylene" => Ok(Self::MetaXylene),
            "1,4-xylene" | "p-xylene" => Ok(Self::ParaXylene),
            "mesitylene" => Ok(Self::Mesitylene),
            _ => Err("P-22.1.3 unrecognized retained hydrocarbon parent".into()),
        }
    }
}

pub fn retained_hydrocarbon_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<RetainedHydrocarbonParent>, String> {
    graph.validate()?;
    for candidate in [
        RetainedHydrocarbonParent::Toluene,
        RetainedHydrocarbonParent::OrthoXylene,
        RetainedHydrocarbonParent::MetaXylene,
        RetainedHydrocarbonParent::ParaXylene,
        RetainedHydrocarbonParent::Mesitylene,
    ] {
        if crate::chemistry::same_benzene_core_representation(graph,&candidate.graph()?)? {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn alkylbenzene_graph(substituents: &[usize]) -> Result<ChemicalGraphV1, String> {
    let atoms = vec![
        ParentHydrideAtom {
            element: Element::C,
            bonding_number: 4,
        };
        6 + substituents.len()
    ];
    let mut bonds = (0..6)
        .map(|index| ParentHydrideBond {
            atoms: [index, (index + 1) % 6],
            kind: if index % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        })
        .collect::<Vec<_>>();
    for (offset, ring_atom) in substituents.iter().copied().enumerate() {
        if ring_atom >= 6 {
            return Err("P-22.1.3 invalid ring locant".into());
        }
        bonds.push(ParentHydrideBond {
            atoms: [ring_atom, 6 + offset],
            kind: BondKind::Single,
        });
    }
    ParentHydrideSkeleton { atoms, bonds }.to_chemical_graph()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p22_1_3_retained_parents_roundtrip_as_graphs_and_keep_policy() {
        for parent in [
            RetainedHydrocarbonParent::Toluene,
            RetainedHydrocarbonParent::OrthoXylene,
            RetainedHydrocarbonParent::MetaXylene,
            RetainedHydrocarbonParent::ParaXylene,
            RetainedHydrocarbonParent::Mesitylene,
        ] {
            let graph = parent.graph().unwrap();
            assert_eq!(retained_hydrocarbon_name(&graph).unwrap(), Some(parent));
            assert_eq!(
                RetainedHydrocarbonParent::parse(parent.name()).unwrap(),
                parent
            );
        }
        assert!(RetainedHydrocarbonParent::Toluene.preferred());
        assert!(!RetainedHydrocarbonParent::Mesitylene.preferred());
        assert_eq!(
            RetainedHydrocarbonParent::MetaXylene.substitution_policy(),
            RetainedSubstitutionPolicy::NoSubstitution
        );
    }
}
