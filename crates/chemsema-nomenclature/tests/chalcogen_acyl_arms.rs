//! P-65.1.5.1 and P-65.1.7.2.3. Independent external acyl-site inventory.
use chemsema_nomenclature::*;

#[test]
fn carbon_bound_sites_keep_the_actual_element_and_position() {
    let language=NamingLanguage::English;
    let mut failed=vec![];
    for (sm,pin,alias) in [
        ("O=C(O)c1ccc(C(=S)C)cc1","4-(ethanethioyl)benzoic acid","4-(thioacetyl)benzoic acid"),
        ("O=C(O)c1cc(C(=[Se])C)ccc1","3-(ethaneselenoyl)benzoic acid","3-(selenoacetyl)benzoic acid"),
        ("O=C(O)c1ccccc1C(=[Te])C","2-(ethanetelluroyl)benzoic acid","2-(telluroacetyl)benzoic acid"),
        ("O=C(O)c1ccc(C(=S)CC)cc1","4-(propanethioyl)benzoic acid",""),
        ("O=C(O)c1ccc(C(=S)c2ccccc2)cc1","4-(benzenecarbothioyl)benzoic acid","4-(thiobenzoyl)benzoic acid"),
        ("O=C(O)C1CCC(C(=S)C)CC1","4-(ethanethioyl)cyclohexane-1-carboxylic acid",""),
        ("O=C(O)c1ccc(C=S)cc1","4-(methanethioyl)benzoic acid","4-(thioformyl)benzoic acid"),
        ("O=C(O)c1cc(C(=S)C)cc(C(=S)C)c1","3,5-bis(ethanethioyl)benzoic acid",""),
        ("N#Cc1ccc(C(=S)C)cc1","4-(ethanethioyl)benzonitrile",""),
        ("O=C(O)c1ccc(C(=O)C)cc1","4-acetylbenzoic acid",""),
        ("O=C(O)CCC(=O)S","4-oxo-4-sulfanylbutanoic acid",""),
        ("O=C(O)CCC(=S)O","4-hydroxy-4-sulfanylidenebutanoic acid",""),
        ("O=C(O)C(=S)O","hydroxy(sulfanylidene)acetic acid",""),
        ("O=C(O)C(=O)S","oxo(sulfanyl)acetic acid",""),
        ("O=C(O)CCC(=[Se])O","4-hydroxy-4-selanylidenebutanoic acid",""),
        ("O=C(O)CCCC(=O)[TeH]","5-oxo-5-tellanylpentanoic acid",""),
        ("O=C(O)c1cc(C(=S)O)ccc1","3-(hydroxycarbonothioyl)benzoic acid",""),
        ("O=C(O)c1ccccc1C(=O)S","2-(sulfanylcarbonyl)benzoic acid",""),
        ("O=C(O)c1ccc(C(=O)[SeH])cc1","4-(selanylcarbonyl)benzoic acid",""),
        ("O=C(O)c1ccc(C(=S)S)cc1","4-(dithiocarboxy)benzoic acid","4-(sulfanylcarbonothioyl)benzoic acid"),
        ("O=C(O)c1ccc(C(=[Se])S)cc1","4-(sulfanylcarbonoselenoyl)benzoic acid",""),
        ("O=C(O)c1ccc(C(=S)[SeH])cc1","4-(selanylcarbonothioyl)benzoic acid",""),
        ("O=C(O)c1ccc(C(=[Se])C=C)cc1","4-(prop-2-eneselenoyl)benzoic acid","4-(selenoacryloyl)benzoic acid"),
        ("CCC(=N)S","propanimidothioic acid",""),
        ("CCCC(=NN)[SeH]","butanehydrazonoselenoic acid",""),
        ("C1CCCC1C(=NS)O","N-sulfanylcyclopentanecarboximidic acid",""),
        ("C1CCCCC1C(=NO)[SeH]","N-hydroxycyclohexanecarboximidoselenoic acid",""),
        ("CCC(=N[SeH])S","N-selanylpropanimidothioic acid",""),
        ("CCC(=NS)[SeH]","N-sulfanylpropanimidoselenoic acid",""),
        ("O=C(O)CCC(=S)OS","4-sulfanylidene-4-(sulfanyloxy)butanoic acid","3-[(SO-thiohydroperoxy)carbonothioyl]propanoic acid"),
        ("O=C(O)C(=O)SO","(hydroxysulfanyl)oxoacetic acid",""),
        ("O=C(O)C1CCC(C(=O)SO)CC1","4-[(hydroxysulfanyl)carbonyl]cyclohexane-1-carboxylic acid","4-[(OS-thiohydroperoxy)carbonyl]cyclohexane-1-carboxylic acid"),
        ("O=C(O)c1cc(C(=O)OS)ccc1","3-[(sulfanyloxy)carbonyl]benzoic acid",""),
        ("CCCCCC(=S)O","hexanethioic O-acid",""),
        ("CCCCCC(=O)S","hexanethioic S-acid",""),
        ("CCCCCC(=S)[SeH]","hexaneselenothioic Se-acid",""),
        ("CCCCCC(=[Se])S","hexaneselenothioic S-acid",""),
        ("OC(=S)CCCCC(=O)S","6-oxo-6-sulfanylhexanethioic O-acid",""),
        ("OC(=S)c1ccccc1C(=O)S","2-(sulfanylcarbonyl)benzene-1-carbothioic O-acid",""),
        ("SC(=S)c1ccccc1C(=S)S","benzene-1,2-dicarbodithioic acid",""),
        ("SC(=S)CCC(=S)S","butanebis(dithioic acid)",""),
        ("CCSC(N)=CC(=S)S","3-amino-3-(ethylsulfanyl)prop-2-ene(dithioic acid)",""),
        ("CC(=S)O","ethanethioic O-acid","thioacetic O-acid"),
        ("O=C([SeH])c1ccccc1","benzenecarboselenoic Se-acid",""),
        ("NC(=O)C(=O)C(=O)S","3-amino-2,3-dioxopropanethioic S-acid",""),
        ("CC(=O)OS","ethane(thioperoxoic) OS-acid",""),
        ("CCC(=O)OS","propane(thioperoxoic) OS-acid",""),
        ("CCC(=O)SO","propane(thioperoxoic) SO-acid",""),
        ("CCC(=S)OO","propaneperoxothioic acid",""),
        ("CCCC(=[Se])OO","butaneperoxoselenoic acid",""),
        ("CCC(=[Se])SS","propane(dithioperoxo)selenoic acid",""),
        ("O=C(SO)c1ccccc1","benzenecarbo(thioperoxoic) SO-acid",""),
        ("O=C(OS)c1ccccc1","benzenecarbo(thioperoxoic) OS-acid",""),
        ("S=C(OO)c1ccccc1","benzenecarboperoxothioic acid",""),
        ("SC(=O)C","ethanethioic S-acid","thioacetic S-acid"),
        ("O=C(O)CCC(=S)SO","4-(hydroxysulfanyl)-4-sulfanylidenebutanoic acid",""),
        ("O=C(O)C(=S)SO","(hydroxysulfanyl)sulfanylideneacetic acid",""),
        ("OC(=S)CCC(=O)OS","4-hydroxy-4-sulfanylidenebutane(thioperoxoic) OS-acid",""),
        ("SC(=O)CCC(=O)SO","4-oxo-4-sulfanylbutane(thioperoxoic) SO-acid",""),
        ("SC(=S)CCC(=S)OO","4-sulfanyl-4-sulfanylidenebutaneperoxothioic acid",""),
        ("SC(=O)c1ccc(C(=O)OS)cc1","4-(sulfanylcarbonyl)benzene-1-carbo(thioperoxoic) OS-acid",""),
        ("OSC(=O)CCC(=O)OS","4-oxo-4-(sulfanyloxy)butane(thioperoxoic) SO-acid",""),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(3);
        g.bonds.reverse();
        for b in &mut g.bonds {b.atoms.swap(0,1);}
        match structure_to_name(&g,&NamingOptions{language,kind:NameKind::Preferred}){
            Ok(v) if v.name==pin=>{},
            Ok(v)=>failed.push(format!("{pin}: {}",v.name)),
            Err(e)=>failed.push(format!("{pin} naming: {e:?}")),
        }
        for (name,kind) in [(pin,NameKind::Preferred),(alias,NameKind::Systematic)] {
            if name.is_empty(){continue;}
            if kind==NameKind::Systematic&&name_to_structure(&NameInput{language,kind:Some(NameKind::Preferred),name:name.into()}).is_ok(){
                failed.push(format!("{name} incorrectly qualified as PIN"));
            }
            match name_to_structure(&NameInput{language,kind:Some(kind),name:name.into()}) {
                Ok(p) if p.graph.is_isomorphic_to(&g).unwrap()=>{},
                Ok(_)=>failed.push(format!("{name} wrong graph")),
                Err(e)=>failed.push(format!("{name} reading: {e:?}").chars().take(240).collect::<String>()),
            }
        }
    }
    assert!(failed.is_empty(),"{}",failed.join("\n"));
}

#[test]
fn position_free_acids_do_not_promise_a_unique_graph() {
    let language=NamingLanguage::English;
    for (name,sm,kind) in [
        ("3-(thiocarboxy)benzene-1-carbothioic S-acid","SC(=O)c1cc(C(=S)O)ccc1",NameKind::Preferred),
        ("octaneselenothioic acid","CCCCCCCC(=S)[SeH]",NameKind::Preferred),
        ("propanethioic acid","CCC(=O)S",NameKind::Preferred),
        ("selenoacetic acid","CC(=O)[SeH]",NameKind::Systematic),
        ("4-(dithiocarbonoperoxoyl)butanoic acid","O=C(O)CCCC(=S)SO",NameKind::Preferred),
    ] {
        let result=name_to_structure(&NameInput{language,kind:Some(kind),name:name.into()}).unwrap();
        assert!(result.warnings.iter().any(|w|w.contains("unspecified")),"{name}");
        assert!(result.graph.is_isomorphic_to(&smiles::parse_smiles(sm).unwrap()).unwrap(),"{name}");
    }
}

#[test]
fn element_locants_must_belong_to_the_specified_pair() {
    for name in ["propanethioic Se-acid","butaneselenothioic O-acid","propane(thioperoxoic) SS-acid",
                 "ethylthioacetic O-acid","thioacetic Se-acid","propane(dithioic O-acid)","thiosuccinic acid",
                 "propane(thioperoxoic) OO-acid","benzene-1,2-dicarboselenoic S-acid"] {
        assert!(name_to_structure(&NameInput{language:NamingLanguage::English,kind:None,name:name.into()}).is_err(),"{name}");
    }
}

#[test]
fn peroxide_competes_before_oxygen_projection() {
    let language=NamingLanguage::English;
    let g=smiles::parse_smiles("OC(=S)CCC(=O)OS").unwrap();
    let n=structure_to_name(&g,&NamingOptions{language,kind:NameKind::Preferred});
    let lower=name_to_structure(&NameInput{language,kind:Some(NameKind::Preferred),
        name:"4-oxo-4-(sulfanyloxy)butanethioic O-acid".into()});
    assert!(lower.is_err()&&n.as_ref().is_ok_and(|v|v.name=="4-hydroxy-4-sulfanylidenebutane(thioperoxoic) OS-acid"),
        "selected {:?}, lower-ranked source accepted {}",n.map(|v|v.name),lower.is_ok());
}
