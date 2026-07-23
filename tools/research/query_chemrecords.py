"""Read-only sample discovery from the local WSL ChemRecords database.

This helper intentionally treats ChemRecords and external services as comparison
and fixture-discovery sources only. Normative rule behavior still comes from the
recorded IUPAC/CCS rule documents and repository rule cards.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path


def default_chemrecords_root() -> Path:
    for candidate in (
        Path("/mnt/d/Projects/chemrecords"),
        Path("/home/jiajun/chemrecords"),
    ):
        if candidate.exists():
            return candidate
    return Path("/mnt/d/Projects/chemrecords")


def load_chemrecords():
    root = Path(os.environ.get("CHEMRECORDS_ROOT", default_chemrecords_root()))
    sys.path.insert(0, str(root))
    os.chdir(root)
    from sqlalchemy import text
    from backend.database import engine

    return engine, text


def row_dict(row) -> dict[str, object]:
    return dict(row._mapping)


COMMON_COLUMNS = "id, name, smiles, formula, inchikey"


def query_groups(groups: dict[str, str], limit: int) -> dict[str, object]:
    engine, text = load_chemrecords()
    with engine.connect() as conn:
        chemical_count = conn.execute(text("select count(*) from chemical")).scalar()
        samples = {
            key: [row_dict(row) for row in conn.execute(text(sql), {"limit": limit})]
            for key, sql in groups.items()
        }
    return {
        "source": "local-wsl-chemrecords",
        "mode": "read-only-comparison-fixture-discovery",
        "chemicalCount": chemical_count,
        "samples": samples,
    }


def p63_ether_samples(limit: int) -> dict[str, object]:
    queries = {
        "nameAlkoxy": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~
                '(methoxy|ethoxy|propoxy|butoxy|pentoxy|hexoxy)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "smilesCOC": """
            select {columns}
            from chemical
            where smiles ~ 'C[^A-Za-z0-9]*O[^A-Za-z0-9]*C'
               or smiles ~ 'COC'
               or smiles ~ 'OCC'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "sulfideSelenideTelluride": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~
                '(sulfide|selenide|telluride|thioether|selenoether|telluroether)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "peroxideLike": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~ '(peroxide|disulfide|diselenide|ditelluride)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
    }
    return query_groups(queries, limit)


def p61_prefix_samples(limit: int) -> dict[str, object]:
    queries = {
        "nitroNitrosoAzido": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~ '(nitro|nitroso|azido|diazo)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "isocyanatoIsocyano": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~
                '(isocyanato|isothiocyanato|isoselenocyanato|isotellurocyanato|isocyano)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "heteroatomHalogen": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~
                '(fluoro|chloro|bromo|iodo).*(borane|silane|germane|stannane|phosphane|azane)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
    }
    return query_groups(queries, limit)


def p62_amine_samples(limit: int) -> dict[str, object]:
    queries = {
        "primaryAmines": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~ '(methanamine|ethanamine|propan-[0-9]+-amine|butan-[0-9]+-amine|aniline)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "secondaryTertiaryAmines": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~ '(n-methyl|n-ethyl|n,n-dimethyl|diethylamine|triethylamine)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "iminesOxidesSalts": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~ '(imine|amine oxide|iminium|aminium|azanide)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
    }
    return query_groups(queries, limit)


def p63_hydroxy_samples(limit: int) -> dict[str, object]:
    queries = {
        "alcoholPhenolEnolYnol": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~
                '(methanol|ethanol|propan-[0-9]+-ol|butan-[0-9]+-ol|phenol|enol|ynol)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "hydroxyPrefix": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~ '(hydroxy|sulfanyl|selanyl|tellanyl)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
        "saltsAndHeterols": """
            select {columns}
            from chemical
            where lower(coalesce(name, '')) ~ '(olate|thiolate|selenolate|telluroate|heterol)'
            order by id
            limit :limit
        """.format(columns=COMMON_COLUMNS),
    }
    return query_groups(queries, limit)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--family", default="p63-ethers")
    parser.add_argument("--limit", type=int, default=40)
    args = parser.parse_args()
    families = {
        "p61-prefixes": p61_prefix_samples,
        "p62-amines": p62_amine_samples,
        "p63-ethers": p63_ether_samples,
        "p63-hydroxy": p63_hydroxy_samples,
    }
    if args.family not in families:
        raise SystemExit(f"unsupported family: {args.family}")
    print(json.dumps(families[args.family](args.limit), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
