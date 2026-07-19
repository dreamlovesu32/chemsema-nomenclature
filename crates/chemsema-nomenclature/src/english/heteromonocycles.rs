//! Retained P-22.2.1 heteromonocycle graph vocabulary.

use crate::graph::{BondKind, ChemicalGraphV1};

use super::fundamentals::Element;
use super::parent_graph::{ParentHydrideAtom, ParentHydrideSkeleton};
use super::parent_hydrides::standard_mononuclear_hydride;

pub fn parse_retained_heteromonocycle(name: &str) -> Result<ChemicalGraphV1, String> {
    retained_specs()
        .into_iter()
        .find(|spec| spec.name == name)
        .ok_or_else(|| "P-22.2.1 unrecognized retained heteromonocycle".to_string())?
        .skeleton
        .to_chemical_graph()
}

pub fn retained_heteromonocycle_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, String> {
    for spec in retained_specs() {
        let candidate = spec.skeleton.to_chemical_graph()?;
        if graph.is_isomorphic_to(&candidate)? {
            return Ok(Some(spec.name));
        }
    }
    Ok(None)
}

struct RetainedSpec {
    name: &'static str,
    skeleton: ParentHydrideSkeleton,
}

fn retained_specs() -> Vec<RetainedSpec> {
    let mut specs = Vec::new();
    let mut add = |name, elements: Vec<Element>, bonds: Vec<BondKind>| {
        specs.push(RetainedSpec {
            name,
            skeleton: ring(&elements, &bonds),
        });
    };

    for (name, element) in [
        ("furan", Element::O),
        ("thiophene", Element::S),
        ("selenophene", Element::Se),
        ("tellurophene", Element::Te),
        ("1H-pyrrole", Element::N),
    ] {
        add(
            name,
            vec![element, Element::C, Element::C, Element::C, Element::C],
            mancude_five(),
        );
    }
    add(
        "imidazole",
        vec![Element::N, Element::C, Element::N, Element::C, Element::C],
        mancude_five(),
    );
    add(
        "1H-pyrazole",
        vec![Element::N, Element::N, Element::C, Element::C, Element::C],
        mancude_five(),
    );
    for (normal, iso, element) in [
        ("oxazole", "isoxazole", Element::O),
        ("thiazole", "isothiazole", Element::S),
        ("selenazole", "isoselenazole", Element::Se),
        ("tellurazole", "isotellurazole", Element::Te),
    ] {
        add(
            normal,
            vec![element, Element::C, Element::N, Element::C, Element::C],
            mancude_five(),
        );
        add(
            iso,
            vec![element, Element::N, Element::C, Element::C, Element::C],
            mancude_five(),
        );
    }

    for (name, element) in [
        ("2H-pyran", Element::O),
        ("2H-thiopyran", Element::S),
        ("2H-selenopyran", Element::Se),
        ("2H-telluropyran", Element::Te),
    ] {
        add(
            name,
            vec![
                element,
                Element::C,
                Element::C,
                Element::C,
                Element::C,
                Element::C,
            ],
            vec![
                BondKind::Single,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
            ],
        );
    }
    for (name, nitrogens) in [
        ("pyridine", &[0usize][..]),
        ("pyridazine", &[0, 1][..]),
        ("pyrimidine", &[0, 2][..]),
        ("pyrazine", &[0, 3][..]),
    ] {
        let mut elements = vec![Element::C; 6];
        for index in nitrogens {
            elements[*index] = Element::N;
        }
        let bonds = if nitrogens == [0, 1] {
            vec![
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
            ]
        } else {
            vec![
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
                BondKind::Double,
                BondKind::Single,
            ]
        };
        add(name, elements, bonds);
    }

    for (name, elements) in [
        (
            "1,3-oxazolidine",
            vec![Element::O, Element::C, Element::N, Element::C, Element::C],
        ),
        (
            "1,3-thiazolidine",
            vec![Element::S, Element::C, Element::N, Element::C, Element::C],
        ),
        (
            "1,3-selenazolidine",
            vec![Element::Se, Element::C, Element::N, Element::C, Element::C],
        ),
        (
            "1,3-tellurazolidine",
            vec![Element::Te, Element::C, Element::N, Element::C, Element::C],
        ),
        (
            "1,2-oxazolidine",
            vec![Element::O, Element::N, Element::C, Element::C, Element::C],
        ),
        (
            "1,2-thiazolidine",
            vec![Element::S, Element::N, Element::C, Element::C, Element::C],
        ),
        (
            "1,2-selenazolidine",
            vec![Element::Se, Element::N, Element::C, Element::C, Element::C],
        ),
        (
            "1,2-tellurazolidine",
            vec![Element::Te, Element::N, Element::C, Element::C, Element::C],
        ),
        (
            "pyrrolidine",
            vec![Element::N, Element::C, Element::C, Element::C, Element::C],
        ),
        (
            "pyrazolidine",
            vec![Element::N, Element::N, Element::C, Element::C, Element::C],
        ),
        (
            "imidazolidine",
            vec![Element::N, Element::C, Element::N, Element::C, Element::C],
        ),
    ] {
        add(name, elements, vec![BondKind::Single; 5]);
    }
    for (name, first, second) in [
        ("morpholine", Element::O, Element::N),
        ("thiomorpholine", Element::S, Element::N),
        ("selenomorpholine", Element::Se, Element::N),
        ("telluromorpholine", Element::Te, Element::N),
    ] {
        add(
            name,
            vec![
                first,
                Element::C,
                Element::C,
                second,
                Element::C,
                Element::C,
            ],
            vec![BondKind::Single; 6],
        );
    }
    add(
        "piperidine",
        vec![
            Element::N,
            Element::C,
            Element::C,
            Element::C,
            Element::C,
            Element::C,
        ],
        vec![BondKind::Single; 6],
    );
    add(
        "piperazine",
        vec![
            Element::N,
            Element::C,
            Element::C,
            Element::N,
            Element::C,
            Element::C,
        ],
        vec![BondKind::Single; 6],
    );
    specs
}

fn ring(elements: &[Element], bonds: &[BondKind]) -> ParentHydrideSkeleton {
    let atoms = elements
        .iter()
        .map(|element| ParentHydrideAtom {
            element: *element,
            bonding_number: standard_mononuclear_hydride(*element).hydrogen_count,
        })
        .collect::<Vec<_>>();
    ParentHydrideSkeleton::cycle(&atoms, bonds).expect("retained ring table must be valid")
}

fn mancude_five() -> Vec<BondKind> {
    vec![
        BondKind::Single,
        BondKind::Double,
        BondKind::Single,
        BondKind::Double,
        BondKind::Single,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_p22_2_1_retained_ring_roundtrips_through_graph_isomorphism() {
        for spec in retained_specs() {
            let graph = parse_retained_heteromonocycle(spec.name).unwrap();
            assert_eq!(
                retained_heteromonocycle_name(&graph).unwrap(),
                Some(spec.name)
            );
            assert!(
                graph
                    .is_isomorphic_to(&spec.skeleton.to_chemical_graph().unwrap())
                    .unwrap()
            );
        }
    }
}
