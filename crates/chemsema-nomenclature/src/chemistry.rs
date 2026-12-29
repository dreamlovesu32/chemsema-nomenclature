//! Language-independent local connectivity facts. No suffix or parent priority is assigned here.
use crate::graph::{BondKind, ChemicalGraphV1};

/// Extract one physical cycle in an induced carbon skeleton, pruning its
/// pendant carbon trees. Start/direction carry no chemical numbering priority.
/// Two cycles (connected or disconnected) are not silently reduced to one.
pub fn simple_carbon_cycle(graph:&ChemicalGraphV1,allowed:&std::collections::BTreeSet<String>)->Result<Option<Vec<String>>,String> {
    graph.validate()?;
    let atoms=graph.atoms.iter().map(|a|(a.id.as_str(),a.atomic_number)).collect::<std::collections::HashMap<_,_>>();
    if allowed.iter().any(|id|atoms.get(id.as_str())!=Some(&6)) {return Err("carbon skeleton contains an absent or noncarbon atom".into());}
    let mut adjacency=allowed.iter().map(|id|(id.clone(),Vec::new())).collect::<std::collections::BTreeMap<_,_>>();
    for bond in &graph.bonds {
        if bond.atoms.iter().all(|id|allowed.contains(id)) {
            adjacency.get_mut(&bond.atoms[0]).unwrap().push(bond.atoms[1].clone());
            adjacency.get_mut(&bond.atoms[1]).unwrap().push(bond.atoms[0].clone());
        }
    }
    let mut core=allowed.clone();
    loop {
        let leaves=core.iter().filter(|id|adjacency[*id].iter().filter(|n|core.contains(*n)).count()<2).cloned().collect::<Vec<_>>();
        if leaves.is_empty(){break;}for id in leaves {core.remove(&id);}
    }
    if core.len()<3||core.iter().any(|id|adjacency[id].iter().filter(|n|core.contains(*n)).count()!=2) {return Ok(None);}
    let first=core.iter().next().unwrap().clone();let mut path=vec![first.clone()];
    while path.len()<core.len() {
        let next=adjacency[path.last().unwrap()].iter().find(|n|core.contains(*n)&&!path.contains(*n));
        let Some(next)=next else{return Ok(None);};path.push(next.clone());
    }
    if !adjacency[path.last().unwrap()].contains(&first) {return Ok(None);}
    Ok(Some(path))
}

/// Daylight SMILES 3.4.2/3.4.3: aromatic notation and a valid Kekule
/// assignment can represent the same neutral mancude monocycle. This is a
/// representation comparison, not parent selection or tautomer normalization.
pub fn same_mancude_monocycle_representation(
    left: &ChemicalGraphV1,
    right: &ChemicalGraphV1,
) -> Result<bool, String> {
    if left.is_isomorphic_to(right)? {
        return Ok(true);
    }
    let (Some(left), Some(right)) = (
        aromatic_monocycle_reference(left)?,
        aromatic_monocycle_reference(right)?,
    ) else {
        return Ok(false);
    };
    left.is_isomorphic_to(&right)
}

fn aromatic_monocycle_reference(graph: &ChemicalGraphV1) -> Result<Option<ChemicalGraphV1>, String> {
    graph.validate()?;
    // Daylight SMILES 3.4.2: this certificate covers a complete simple ring,
    // not fused/bridged systems, salts, stereo carriers or exocyclic bonds.
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.atoms.len() < 3
        || graph.bonds.len() != graph.atoms.len()
    {
        return Ok(None);
    }
    let aromatic = graph.bonds.iter().all(|b| b.kind == BondKind::Aromatic);
    let kekule = graph.bonds.iter().all(|b| matches!(b.kind, BondKind::Single | BondKind::Double));
    if !aromatic && !kekule {
        return Ok(None);
    }
    let mut electrons = 0usize;
    for atom in &graph.atoms {
        if atom.formal_charge != 0 || atom.radical != crate::graph::RadicalState::None {
            return Ok(None);
        }
        let incident: Vec<_> = graph.bonds.iter().filter(|b| b.atoms.contains(&atom.id)).collect();
        if incident.len() != 2 {
            return Ok(None);
        }
        // P-22.2.1 Table 2.2 / Daylight 3.4.2--3: pyridyl N contributes
        // one electron; pyrrolic NH and divalent chalcogens contribute a pair.
        // H counts remain attributes: no proton transfer or inferred H repair.
        let contribution = match (atom.atomic_number, atom.implicit_hydrogens) {
            (6, 1) | (7, 0) => 1,
            (7, 1) | (8 | 16 | 34 | 52, 0) => 2,
            _ => return Ok(None),
        };
        if kekule && incident.iter().filter(|b| b.kind == BondKind::Double).count()
            != usize::from(contribution == 1)
        {
            return Ok(None);
        }
        electrons += contribution;
    }
    // Daylight SMILES 3.4.2: only a complete 4n+2 system receives this
    // certificate; saturated/sp3 or antiaromatic cycles are not collapsed.
    if electrons < 2 || electrons % 4 != 2 {
        return Ok(None);
    }
    let mut reference = graph.clone();
    for bond in &mut reference.bonds {
        bond.kind = BondKind::Aromatic;
    }
    Ok(Some(reference))
}

/// Daylight SMILES3.4.2: certificate for one ordinary benzene core,
/// allowing pendant atoms. No H, charge, element, isotope or stereo is repaired.
/// This is shared chemistry perception, never language-specific parent choice.
pub fn benzene_core_atoms(graph:&ChemicalGraphV1)->Result<Option<std::collections::BTreeSet<String>>,String> {
    use std::collections::BTreeSet;
    graph.validate()?;
    if graph.components.len()!=1 || graph.components[0].count!=1 || !graph.stereo.is_empty()
        || graph.bonds.len()!=graph.atoms.len()
        || graph.atoms.iter().any(|a|a.formal_charge!=0||a.isotope.is_some()||a.radical!=crate::graph::RadicalState::None) {return Ok(None);}
    let adjacent=|id:&str|graph.bonds.iter().filter(|b|b.atoms.iter().any(|a|a==id)).map(|b|(if b.atoms[0]==id {&b.atoms[1]}else{&b.atoms[0]},b.kind)).collect::<Vec<_>>();
    let mut core=graph.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
    loop {let leaves=core.iter().filter(|id|adjacent(id).iter().filter(|(n,_)|core.contains(*n)).count()<2).cloned().collect::<Vec<_>>();if leaves.is_empty(){break;}for id in leaves{core.remove(&id);}}
    if core.len()!=6 || core.iter().any(|id|adjacent(id).iter().filter(|(n,_)|core.contains(*n)).count()!=2){return Ok(None);}
    let mut reached=BTreeSet::new();let mut pending=vec![core.iter().next().unwrap().clone()];
    while let Some(id)=pending.pop(){if !reached.insert(id.clone()){continue;}pending.extend(adjacent(&id).iter().filter(|(n,_)|core.contains(*n)).map(|(n,_)|(*n).clone()));}
    if reached!=core{return Ok(None);}
    let ring=graph.bonds.iter().filter(|b|b.atoms.iter().all(|a|core.contains(a))).collect::<Vec<_>>();
    let aromatic=ring.iter().all(|b|b.kind==BondKind::Aromatic);
    let kekule=ring.iter().all(|b|matches!(b.kind,BondKind::Single|BondKind::Double))&&core.iter().all(|id|adjacent(id).iter().filter(|(n,k)|core.contains(*n)&&*k==BondKind::Double).count()==1);
    if !aromatic&&!kekule{return Ok(None);}
    for id in &core {
        let a=graph.atoms.iter().find(|a|&a.id==id).unwrap();
        let used=adjacent(id).iter().map(|(_,k)|match k {BondKind::Single=>2,BondKind::Double=>4,BondKind::Triple=>6,BondKind::Aromatic=>3,_=>100}).sum::<usize>()+2*usize::from(a.implicit_hydrogens);
        if a.implicit_hydrogens>1||used!=8{return Ok(None);}
    }
    Ok(Some(core))
}

/// Daylight SMILES3.4.2: compare full substituted structures using
/// individually proved isolated benzene encodings, without changing input.
pub fn same_benzene_core_representation(left:&ChemicalGraphV1,right:&ChemicalGraphV1)->Result<bool,String> {
    if left.is_isomorphic_to(right)? {return Ok(true);}
    normalized_benzene_representation(left)?.is_isomorphic_to(&normalized_benzene_representation(right)?)
}

pub(crate) fn normalized_benzene_representation(g:&ChemicalGraphV1)->Result<ChemicalGraphV1,String> {
    // Daylight SMILES3.4.2: several benzene cores may be separated
    // by heteroatom bridges. Certify each physical six-cycle; a fused or
    // interconnected carbon core is deliberately left unchanged. This is
    // encoding equivalence, never a license to alter H/charge/stereo.
        use std::collections::BTreeSet;
        // Peripheral charge (e.g. a carbon-bound nitro group) survives
        // unchanged. Require neutrality on each re-encoded ring itself.
        g.validate()?;let mut result=g.clone();
        if !g.stereo.is_empty()||g.atoms.iter().any(|a|a.isotope.is_some()||a.radical!=crate::graph::RadicalState::None) {return Ok(result);}
        let adjacent=|id:&str|g.bonds.iter().filter(|b|b.atoms.iter().any(|a|a==id)).map(|b|(if b.atoms[0]==id {&b.atoms[1]}else{&b.atoms[0]},b.kind)).collect::<Vec<_>>();
        let mut core=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect::<BTreeSet<_>>();
        loop {let leaves=core.iter().filter(|id|adjacent(id).iter().filter(|(n,_)|core.contains(*n)).count()<2).cloned().collect::<Vec<_>>();if leaves.is_empty(){break;}for id in leaves {core.remove(&id);}}
        let mut remaining=core.clone();
        while let Some(start)=remaining.iter().next().cloned() {
            let mut ring=BTreeSet::new();let mut pending=vec![start];
            while let Some(id)=pending.pop(){if !remaining.remove(&id){continue;}ring.insert(id.clone());pending.extend(adjacent(&id).iter().filter(|(n,_)|core.contains(*n)).map(|(n,_)|(*n).clone()));}
            if ring.len()!=6||ring.iter().any(|id|adjacent(id).iter().filter(|(n,_)|ring.contains(*n)).count()!=2) {continue;}
            let edges=g.bonds.iter().filter(|b|b.atoms.iter().all(|a|ring.contains(a))).collect::<Vec<_>>();
            let aromatic=edges.iter().all(|b|b.kind==BondKind::Aromatic);
            let kekule=edges.iter().all(|b|matches!(b.kind,BondKind::Single|BondKind::Double))&&ring.iter().all(|id|adjacent(id).iter().filter(|(n,k)|ring.contains(*n)&&*k==BondKind::Double).count()==1);
            if !aromatic&&!kekule {continue;}
            if ring.iter().any(|id| {let a=g.atoms.iter().find(|a|&a.id==id).unwrap();a.formal_charge!=0||a.implicit_hydrogens>1||adjacent(id).iter().map(|(_,k)|match k {BondKind::Single=>2,BondKind::Double=>4,BondKind::Triple=>6,BondKind::Aromatic=>3,_=>100}).sum::<usize>()+2*usize::from(a.implicit_hydrogens)!=8}) {continue;}
            for b in &mut result.bonds {if b.atoms.iter().all(|a|ring.contains(a)) {b.kind=BondKind::Aromatic;}}
        }
        Ok(result)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FunctionalOccurrence {
    /// Local neutral C-Ch-C connectivity, Ch = O/S/Se/Te; ester overlap is intentional.
    /// Consumers assign roles and check whole components, including cyclic reconnection.
    DivalentChalcogenBridge {chalcogen:String,carbons:[String;2]},
    /// Actual neutral C(=O)-NH2 connectivity; class/suffix ownership is a consumer decision.
    PrimaryCarboxamide {carbon:String,oxygen:String,nitrogen:String},
    /// Actual neutral terminal C#N connectivity; its naming role is not implied.
    Nitrile { carbon: String, nitrogen: String },
    /// Local neutral N(H)0..1 single-bound to C/O, including at least one C.
    /// N-O functional substitution remains an occurrence, not a naming role.
    /// Carbonyl overlap and cyclic reconnection remain consumer decisions.
    SubstitutedAmino {
        nitrogen: String,
        attached_atoms: Vec<String>,
    },
    /// Local NH2 connectivity, including overlaps such as amide nitrogen.
    /// Language-specific role assignment must account for the complete graph.
    Amino {
        attached_atom: String,
        nitrogen: String,
    },
    Hydroxy {
        carbon: String,
        oxygen: String,
    },
    Carbonyl {
        carbon: String,
        oxygen: String,
    },
    Carboxyl {
        carbon: String,
        oxo: String,
        hydroxy: String,
    },
    /// Physical C(=O)-O-OH connectivity, without assigning suffix priority.
    Peroxycarboxyl {carbon:String,oxo:String,proximal:String,terminal:String},
    Ester {
        carbon: String,
        oxo: String,
        oxygen: String,
        organyl: String,
    },
    /// Local C(=Ch)-Ch'-C connectivity with at least one non-O chalcogen.
    /// The legacy `oxo` field denotes the actual double-bonded atom ID;
    /// its element is retained in the graph, never assumed to be oxygen.
    ChalcogenEster {
        carbon: String,
        oxo: String,
        chalcogen: String,
        organyl: String,
    },
    Halogen {
        carbon: String,
        atom: String,
        atomic_number: u8,
    },
    /// Local neutral covalent C-X(=Ch)1..3 topology, Ch = O/S/Se/Te.
    /// The occurrence preserves atoms; it is not a complete-molecule class.
    HalogenChalcogen {
        carbon: String,
        halogen: String,
        ligands: Vec<String>,
    },
}

/// Neutral terminal C(=Ch)-Ch'H, including O/O. Both terminal atoms
/// and their actual bond orders are retained. No acid priority is implied.
pub(crate) struct TerminalChalcogens<'a> {
    pub double:&'a crate::graph::AtomV1,
    pub single:&'a crate::graph::AtomV1,
}
pub(crate) fn terminal_chalcogens<'a>(g:&'a ChemicalGraphV1,c:&str)->Option<TerminalChalcogens<'a>> {
    let carbon=g.atoms.iter().find(|a|a.id==c)?;
    if carbon.atomic_number!=6||carbon.formal_charge!=0||carbon.radical!=crate::graph::RadicalState::None {return None;}
    let mut double=None;
    let mut single=None;
    for bond in g.bonds.iter().filter(|b|b.atoms.iter().any(|id|id==c)) {
        let id=bond.atoms.iter().find(|id|*id!=c)?;
        let a=g.atoms.iter().find(|a|&a.id==id)?;
        if !matches!(a.atomic_number,8|16|34|52){continue;}
        if a.formal_charge!=0||a.radical!=crate::graph::RadicalState::None||
            g.bonds.iter().filter(|b|b.atoms.contains(id)).count()!=1 {return None;}
        match (bond.kind,a.implicit_hydrogens) {
            (BondKind::Double,0) if double.is_none()=>double=Some(a),
            (BondKind::Single,1) if single.is_none()=>single=Some(a),
            _=>return None,
        }
    }
    Some(TerminalChalcogens{double:double?,single:single?})
}

/// Local C(=Ch)-X-YH connectivity, preserving which chalcogen is adjacent to C.
pub(crate) fn peroxy_chalcogens<'a>(g:&'a ChemicalGraphV1,c:&str)->Option<[&'a crate::graph::AtomV1;3]> {
    let adjacent=|id:&str|g.bonds.iter().filter(|b|b.atoms.iter().any(|a|a==id))
        .filter_map(|b|{let other=b.atoms.iter().find(|a|*a!=id)?;Some((g.atoms.iter().find(|a|&a.id==other)?,b.kind))}).collect::<Vec<_>>();
    let edges=adjacent(c);
    let (d,_)=edges.iter().find(|(a,k)|*k==BondKind::Double&&matches!(a.atomic_number,8|16|34|52))?;
    let (p,_)=edges.iter().find(|(a,k)|*k==BondKind::Single&&matches!(a.atomic_number,8|16|34|52))?;
    let link=adjacent(&p.id);
    let (t,_)=link.iter().find(|(a,k)|a.id!=c&&*k==BondKind::Single&&matches!(a.atomic_number,8|16|34|52))?;
    if adjacent(&d.id).len()!=1||link.len()!=2||adjacent(&t.id).len()!=1
        ||(d.implicit_hydrogens,p.implicit_hydrogens,t.implicit_hydrogens)!=(0,0,1)
        ||[d,p,t].iter().any(|a|a.formal_charge!=0||a.radical!=crate::graph::RadicalState::None){return None;}
    Some([d,p,t])
}

/// Detects local C/N/O/halogen connectivity, including overlapping acid and hydroxy facts.
/// A consumer must still check valence, account for the whole graph and assign naming roles.
pub fn functional_occurrences(
    graph: &ChemicalGraphV1,
) -> Result<Vec<FunctionalOccurrence>, String> {
    graph.validate()?;
    let mut facts = Vec::new();
    let neighbors = |id: &str| {
        graph
            .bonds
            .iter()
            .filter_map(|b| {
                let other = if b.atoms[0] == id {
                    &b.atoms[1]
                } else if b.atoms[1] == id {
                    &b.atoms[0]
                } else {
                    return None;
                };
                Some((graph.atoms.iter().find(|a| &a.id == other).unwrap(), b.kind))
            })
            .collect::<Vec<_>>()
    };
    // Local connectivity only (P-63.2.2 consumers); no ether naming role is inferred.
    for atom in &graph.atoms {
        if matches!(atom.atomic_number,8|16|34|52) && atom.formal_charge==0
            && atom.radical==crate::graph::RadicalState::None && atom.implicit_hydrogens==0 {
            let ns=neighbors(&atom.id);
            if ns.len()==2 && ns.iter().all(|(a,k)|a.atomic_number==6&&*k==BondKind::Single) {
                facts.push(FunctionalOccurrence::DivalentChalcogenBridge {chalcogen:atom.id.clone(),carbons:[ns[0].0.id.clone(),ns[1].0.id.clone()]});
            }
        }
    }
    for carbon in graph.atoms.iter().filter(|a| a.atomic_number == 6) {
        let adjacent = neighbors(&carbon.id);
        for &(atom, kind) in &adjacent {
            // Molecular fact only: P-66.5 consumers choose nitrile/cyano/class roles.
            if atom.atomic_number == 7 && kind == BondKind::Triple
                && atom.formal_charge == 0 && atom.implicit_hydrogens == 0
                && atom.radical == crate::graph::RadicalState::None && neighbors(&atom.id).len() == 1 {
                facts.push(FunctionalOccurrence::Nitrile {carbon:carbon.id.clone(),nitrogen:atom.id.clone()});
            }
            if atom.atomic_number == 8
                && kind == BondKind::Single
                && atom.implicit_hydrogens == 1
                && neighbors(&atom.id).len() == 1
            {
                facts.push(FunctionalOccurrence::Hydroxy {
                    carbon: carbon.id.clone(),
                    oxygen: atom.id.clone(),
                });
            }
            if matches!(atom.atomic_number, 9 | 17 | 35 | 53) && kind == BondKind::Single {
                let attached = neighbors(&atom.id);
                let ligands = attached
                    .iter()
                    .filter(|(a, _)| a.id != carbon.id)
                    .collect::<Vec<_>>();
                // Neutral terminal chalcogens have bonding number two in this
                // representation. Language-specific consumers assign prefixes.
                if (1..=3).contains(&ligands.len())
                    && atom.implicit_hydrogens == 0
                    && atom.formal_charge == 0
                    && atom.radical == crate::graph::RadicalState::None
                    && ligands.iter().all(|(a, bond)| {
                        matches!(a.atomic_number, 8 | 16 | 34 | 52)
                            && *bond == BondKind::Double
                            && neighbors(&a.id).len() == 1
                            && a.implicit_hydrogens == 0
                            && a.formal_charge == 0
                            && a.radical == crate::graph::RadicalState::None
                    })
                {
                    facts.push(FunctionalOccurrence::HalogenChalcogen {
                        carbon: carbon.id.clone(),
                        halogen: atom.id.clone(),
                        ligands: ligands.iter().map(|(a, _)| a.id.clone()).collect(),
                    });
                }
                if attached.len() != 1 {
                    continue;
                }
                facts.push(FunctionalOccurrence::Halogen {
                    carbon: carbon.id.clone(),
                    atom: atom.id.clone(),
                    atomic_number: atom.atomic_number,
                });
            }
            // P-65.6.3.3.7.1/P-65.1.5: detect each actual ester role
            // before choosing a language-specific principal class.
            if !matches!(atom.atomic_number,8|16|34|52) || kind != BondKind::Double {
                continue;
            }
            if atom.atomic_number!=8 {
                if atom.formal_charge==0 && atom.implicit_hydrogens==0
                    && atom.radical==crate::graph::RadicalState::None && neighbors(&atom.id).len()==1 {
                    for &(carrier,bond) in &adjacent {
                        if !matches!(carrier.atomic_number,8|16|34|52)||bond!=BondKind::Single
                            ||carrier.formal_charge!=0||carrier.implicit_hydrogens!=0
                            ||carrier.radical!=crate::graph::RadicalState::None {continue;}
                        let cn=neighbors(&carrier.id);
                        if cn.len()==2 && let Some((organyl,BondKind::Single))=cn.iter().find(|(a,_)|a.id!=carbon.id)
                            && organyl.atomic_number==6 {
                            facts.push(FunctionalOccurrence::ChalcogenEster {carbon:carbon.id.clone(),oxo:atom.id.clone(),chalcogen:carrier.id.clone(),organyl:organyl.id.clone()});
                        }
                    }
                }
                continue;
            }
            facts.push(FunctionalOccurrence::Carbonyl {
                carbon: carbon.id.clone(),
                oxygen: atom.id.clone(),
            });
            // Local connectivity fact only: it can overlap urea, carbonic
            // derivatives or acid pseudohalides. Naming chooses the class.
            for &(n,single) in &adjacent {
                if n.atomic_number==7 && single==BondKind::Single && n.formal_charge==0
                    && n.radical==crate::graph::RadicalState::None
                    && n.implicit_hydrogens==2 && neighbors(&n.id).len()==1 {
                    facts.push(FunctionalOccurrence::PrimaryCarboxamide {carbon:carbon.id.clone(),oxygen:atom.id.clone(),nitrogen:n.id.clone()});
                }
            }
            for &(single_o, single) in &adjacent {
                // P-65.6.3.3.5 consumers retain the actual neutral carrier;
                // this fact alone does not select an ester suffix or PIN.
                if matches!(single_o.atomic_number,16|34|52) && single==BondKind::Single
                    && single_o.formal_charge==0 && single_o.implicit_hydrogens==0
                    && single_o.radical==crate::graph::RadicalState::None {
                    let carrier_neighbors=neighbors(&single_o.id);
                    if carrier_neighbors.len()==2 && let Some((organyl,BondKind::Single))=
                        carrier_neighbors.iter().find(|(a,_)|a.id!=carbon.id)
                        && organyl.atomic_number==6 {
                        facts.push(FunctionalOccurrence::ChalcogenEster {carbon:carbon.id.clone(),oxo:atom.id.clone(),chalcogen:single_o.id.clone(),organyl:organyl.id.clone()});
                    }
                }
                if single_o.atomic_number != 8 || single != BondKind::Single {
                    continue;
                }
                let others = neighbors(&single_o.id);
                if single_o.implicit_hydrogens == 1 && others.len() == 1 {
                    facts.push(FunctionalOccurrence::Carboxyl {
                        carbon: carbon.id.clone(),
                        oxo: atom.id.clone(),
                        hydroxy: single_o.id.clone(),
                    });
                } else if single_o.implicit_hydrogens == 0 && others.len() == 2 {
                    if let Some((organyl, BondKind::Single)) =
                        others.iter().find(|(a, _)| a.id != carbon.id)
                    {
                        if organyl.atomic_number==8 && organyl.implicit_hydrogens==1
                            && organyl.formal_charge==0 && single_o.formal_charge==0
                            && organyl.radical==crate::graph::RadicalState::None && single_o.radical==crate::graph::RadicalState::None
                            && neighbors(&organyl.id).len()==1 {
                            facts.push(FunctionalOccurrence::Peroxycarboxyl{carbon:carbon.id.clone(),oxo:atom.id.clone(),
                                proximal:single_o.id.clone(),terminal:organyl.id.clone()});
                        }
                        if organyl.atomic_number == 6 {
                            facts.push(FunctionalOccurrence::Ester {
                                carbon: carbon.id.clone(),
                                oxo: atom.id.clone(),
                                oxygen: single_o.id.clone(),
                                organyl: organyl.id.clone(),
                            });
                        }
                    }
                }
            }
        }
    }
    // Local standard-valence NH2 topology; not a whole-molecule amine label.
    // A carbonyl-bound NH2 can also belong to an amide occurrence.
    for nitrogen in graph.atoms.iter().filter(|a| a.atomic_number == 7) {
        let adjacent = neighbors(&nitrogen.id);
        if nitrogen.formal_charge == 0
            && nitrogen.radical == crate::graph::RadicalState::None
            && nitrogen.implicit_hydrogens < 2
            && adjacent.len() + usize::from(nitrogen.implicit_hydrogens) == 3
            && adjacent
                .iter()
                .all(|(a, k)| (matches!(a.atomic_number,6|8)||terminal_n_silicon(graph,a)) && *k == BondKind::Single)
            // ChemicalGraphV1 valence/P-68.3.1.1.1: N-OH/O-R
            // remains an actual substituted amino occurrence on carbon.
            && adjacent.iter().any(|(a,_)|a.atomic_number==6)
        {
            facts.push(FunctionalOccurrence::SubstitutedAmino {
                nitrogen: nitrogen.id.clone(),
                attached_atoms: adjacent.iter().map(|(a, _)| a.id.clone()).collect(),
            });
        }
        if nitrogen.formal_charge == 0
            && nitrogen.radical == crate::graph::RadicalState::None
            && nitrogen.implicit_hydrogens == 2
            && adjacent.len() == 1
            && adjacent[0].1 == BondKind::Single
            && adjacent[0].0.atomic_number != 1
        {
            facts.push(FunctionalOccurrence::Amino {
                attached_atom: adjacent[0].0.id.clone(),
                nitrogen: nitrogen.id.clone(),
            });
        }
    }
    Ok(facts)
}

#[cfg(test)]
mod benzene_representation_tests {
    use super::*;
    #[test]
    fn peripheral_charge_is_preserved_and_a_charged_core_is_never_rewritten() {
        let aromatic=crate::smiles::parse_smiles("c1ccccc1[N+](=O)[O-]").unwrap();
        let mut g=crate::smiles::parse_smiles("C1=CC=CC=C1[N+]([O-])=O").unwrap();
        let original=g.clone();
        assert!(same_benzene_core_representation(&g,&aromatic).unwrap());
        assert_eq!(g,original);
        g.atoms.iter_mut().find(|a|a.formal_charge<0).unwrap().formal_charge=0;
        assert!(!same_benzene_core_representation(&g,&aromatic).unwrap());
        g=original;g.atoms[0].formal_charge=1;
        assert_eq!(normalized_benzene_representation(&g).unwrap(),g);
    }
    #[test]
    fn pendant_graph_and_properties_survive_benzene_representation_comparison() {
        let aromatic=crate::smiles::parse_smiles("c1ccccc1C=S").unwrap();
        let kekule=crate::smiles::parse_smiles("C1=CC=CC=C1C=S").unwrap();let before=kekule.clone();
        assert!(same_benzene_core_representation(&aromatic,&kekule).unwrap());assert_eq!(kekule,before);
        for text in ["c1ccccc1C=O","S=CC1=CC=CCC1"] {let other=crate::smiles::parse_smiles(text).unwrap();assert!(!same_benzene_core_representation(&aromatic,&other).unwrap());}
        let mut changed=kekule.clone();changed.atoms[0].formal_charge=1;assert!(!same_benzene_core_representation(&aromatic,&changed).unwrap());
        let mut changed=kekule.clone();changed.atoms[0].isotope=Some(13);assert!(!same_benzene_core_representation(&aromatic,&changed).unwrap());
    }
    #[test]
    fn separate_benzenes_are_certified_individually_without_changing_other_bonds() {
        let aromatic=crate::smiles::parse_smiles("CN(C(=O)c1ccccc1)c1ccccc1").unwrap();
        let kekule=crate::smiles::parse_smiles("CN(C(=O)C1=CC=CC=C1)C1=CC=CC=C1").unwrap();let before=kekule.clone();
        assert!(same_benzene_core_representation(&aromatic,&kekule).unwrap());assert_eq!(kekule,before);
        for s in ["CN(C(=O)c1ccccc1)C1=CC=CCC1","CN(C(=S)c1ccccc1)c1ccccc1","CN(C(=O)c1ccccc1)c1cccc(C)c1"] {
            assert!(!same_benzene_core_representation(&aromatic,&crate::smiles::parse_smiles(s).unwrap()).unwrap(),"{s}");
        }
    }
}

#[cfg(test)]
mod carbon_cycle_fact_tests {
    use super::*;
    #[test]
    fn physical_cycle_has_actual_edges_and_cannot_choose_one_of_two_cycles() {
        let g=crate::smiles::parse_smiles("OCC1CCCC1C").unwrap();
        let allowed=g.atoms.iter().filter(|a|a.atomic_number==6).map(|a|a.id.clone()).collect();
        let cycle=simple_carbon_cycle(&g,&allowed).unwrap().unwrap();assert_eq!(cycle.len(),5);
        assert_eq!(cycle.iter().collect::<std::collections::BTreeSet<_>>().len(),cycle.len());
        for i in 0..cycle.len() {assert!(g.bonds.iter().any(|b|b.atoms.contains(&cycle[i])&&b.atoms.contains(&cycle[(i+1)%cycle.len()])));}
        for text in ["CC(C)CC","C1CC1.C1CCC1","C1CC2CCC1C2"] {
            let g=crate::smiles::parse_smiles(text).unwrap();let allowed=g.atoms.iter().map(|a|a.id.clone()).collect();assert!(simple_carbon_cycle(&g,&allowed).unwrap().is_none(),"{text}");
        }
    }
}

/// Terminal, neutral SiH3 with exactly one single bond to nitrogen.
pub(crate) fn terminal_n_silicon(g:&ChemicalGraphV1,a:&crate::graph::AtomV1)->bool {
    if a.atomic_number!=14 || a.implicit_hydrogens!=3 || a.formal_charge!=0
        || a.radical!=crate::graph::RadicalState::None || a.isotope.is_some() {return false;}
    let mut bonds=g.bonds.iter().filter(|b|b.atoms.contains(&a.id));
    let Some(b)=bonds.next() else{return false};
    bonds.next().is_none() && b.kind==BondKind::Single
        && g.atoms.iter().any(|n|n.atomic_number==7 && b.atoms.contains(&n.id))
}

/// Terminal neutral –N=O attached by one single bond to the given atom.
/// Return the oxygen identity without inferring a nomenclatural role.
pub(crate) fn nitroso_oxygen<'a>(g:&'a ChemicalGraphV1, parent:&str, n:&str)->Option<&'a str> {
    let neutral=|id:&str,z|g.atoms.iter().any(|a|a.id==id && a.atomic_number==z
        && a.formal_charge==0 && a.implicit_hydrogens==0 && a.radical==crate::graph::RadicalState::None);
    if !neutral(n,7){return None;}
    let mut oxygen=None;
    let mut attached=false;
    for b in g.bonds.iter().filter(|b|b.atoms.iter().any(|id|id==n)){
        let id=b.atoms.iter().find(|id|id.as_str()!=n)?;
        match b.kind {
            BondKind::Single if id==parent && !attached=>attached=true,
            BondKind::Double if neutral(id,8)&&oxygen.is_none()=>oxygen=Some(id.as_str()),
            _=>return None,
        }
    }
    let o=oxygen?;
    (attached && g.bonds.iter().filter(|b|b.atoms.iter().any(|id|id==o)).count()==1).then_some(o)
}

/// Two carbon neighbours and a pendant N=O. Keep this topology
/// separate from ordinary amino groups for role-specific consumers.
pub(crate) fn nitroso_amino_bridges(graph: &ChemicalGraphV1) -> Vec<FunctionalOccurrence> {
    let mut groups = Vec::new();
    for atom in graph.atoms.iter().filter(|a| a.atomic_number == 7
        && a.implicit_hydrogens == 0 && a.formal_charge == 0
        && a.radical == crate::graph::RadicalState::None)
    {
        let links = graph.bonds.iter()
            .filter(|b| b.atoms.contains(&atom.id))
            .filter_map(|b| b.atoms.iter().find(|id| *id != &atom.id).map(|id| (id, b.kind)))
            .collect::<Vec<_>>();
        if links.len() == 3
            && links.iter().all(|(_, k)| *k == BondKind::Single)
            && links.iter().filter(|(id, _)| graph.atoms.iter()
                .any(|a| &a.id == *id && a.atomic_number == 6)).count() == 2
            && links.iter().any(|(id, _)| nitroso_oxygen(graph, &atom.id, id).is_some())
        {
            groups.push(FunctionalOccurrence::SubstitutedAmino {
                nitrogen: atom.id.clone(),
                attached_atoms: links.into_iter().map(|(id, _)| id.clone()).collect(),
            });
        }
    }
    groups
}

/// Maximal biconnected atom sets containing a cycle. Bridges and
/// single atoms are excluded. Used by spiro and phane topology.
pub(crate) fn biconnected_atom_blocks(graph: &ChemicalGraphV1) -> Result<Vec<Vec<usize>>, String> {
    use std::collections::{HashMap, HashSet};
    graph.validate()?;
    let id_to_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::<(usize, usize)>::new(); graph.atoms.len()];
    for (edge, bond) in graph.bonds.iter().enumerate() {
        let left = id_to_index[bond.atoms[0].as_str()];
        let right = id_to_index[bond.atoms[1].as_str()];
        adjacency[left].push((right, edge));
        adjacency[right].push((left, edge));
    }
    struct Search<'a> {
        graph: &'a ChemicalGraphV1,
        id_to_index: &'a HashMap<&'a str, usize>,
        adjacency: &'a [Vec<(usize, usize)>],
        time: usize,
        discovery: Vec<usize>,
        low: Vec<usize>,
        edge_stack: Vec<usize>,
        blocks: Vec<Vec<usize>>,
    }
    impl Search<'_> {
        fn visit(&mut self, atom: usize, parent_edge: Option<usize>) {
            self.time += 1;
            self.discovery[atom] = self.time;
            self.low[atom] = self.time;
            for &(next, edge) in &self.adjacency[atom] {
                if Some(edge) == parent_edge {
                    continue;
                }
                if self.discovery[next] == 0 {
                    self.edge_stack.push(edge);
                    self.visit(next, Some(edge));
                    self.low[atom] = self.low[atom].min(self.low[next]);
                    if self.low[next] >= self.discovery[atom] {
                        let mut atoms = HashSet::new();
                        while let Some(popped) = self.edge_stack.pop() {
                            let bond = &self.graph.bonds[popped];
                            atoms.insert(self.id_to_index[bond.atoms[0].as_str()]);
                            atoms.insert(self.id_to_index[bond.atoms[1].as_str()]);
                            if popped == edge {
                                break;
                            }
                        }
                        let mut atoms = atoms.into_iter().collect::<Vec<_>>();
                        atoms.sort_unstable();
                        self.blocks.push(atoms);
                    }
                } else if self.discovery[next] < self.discovery[atom] {
                    self.edge_stack.push(edge);
                    self.low[atom] = self.low[atom].min(self.discovery[next]);
                }
            }
        }
    }
    let mut search = Search {
        graph,
        id_to_index: &id_to_index,
        adjacency: &adjacency,
        time: 0,
        discovery: vec![0; graph.atoms.len()],
        low: vec![0; graph.atoms.len()],
        edge_stack: Vec::new(),
        blocks: Vec::new(),
    };
    for atom in 0..graph.atoms.len() {
        if search.discovery[atom] == 0 {
            search.visit(atom, None);
        }
    }
    search.blocks.retain(|block| block.len() >= 3);
    Ok(search.blocks)
}
