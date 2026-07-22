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


def load_chemrecords():
    root = Path(os.environ.get("CHEMRECORDS_ROOT", "/home/jiajun/chemrecords"))
    sys.path.insert(0, str(root))
    os.chdir(root)
    from sqlalchemy import text
    from backend.database import engine

    return engine, text


def row_dict(row) -> dict[str, object]:
    return dict(row._mapping)


def p63_ether_samples(limit: int) -> dict[str, object]:
    engine, text = load_chemrecords()
    queries = {
        "nameAlkoxy": """
            select id, name, smiles, formula, inchikey
            from chemical
            where lower(coalesce(name, '')) ~
                '(methoxy|ethoxy|propoxy|butoxy|pentoxy|hexoxy)'
            order by id
            limit :limit
        """,
        "smilesCOC": """
            select id, name, smiles, formula, inchikey
            from chemical
            where smiles ~ 'C[^A-Za-z0-9]*O[^A-Za-z0-9]*C'
               or smiles ~ 'COC'
               or smiles ~ 'OCC'
            order by id
            limit :limit
        """,
        "sulfideSelenideTelluride": """
            select id, name, smiles, formula, inchikey
            from chemical
            where lower(coalesce(name, '')) ~
                '(sulfide|selenide|telluride|thioether|selenoether|telluroether)'
            order by id
            limit :limit
        """,
        "peroxideLike": """
            select id, name, smiles, formula, inchikey
            from chemical
            where lower(coalesce(name, '')) ~ '(peroxide|disulfide|diselenide|ditelluride)'
            order by id
            limit :limit
        """,
    }
    with engine.connect() as conn:
        chemical_count = conn.execute(text("select count(*) from chemical")).scalar()
        samples = {
            key: [row_dict(row) for row in conn.execute(text(sql), {"limit": limit})]
            for key, sql in queries.items()
        }
    return {
        "source": "local-wsl-chemrecords",
        "mode": "read-only-comparison-fixture-discovery",
        "chemicalCount": chemical_count,
        "samples": samples,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--family", default="p63-ethers")
    parser.add_argument("--limit", type=int, default=40)
    args = parser.parse_args()
    if args.family != "p63-ethers":
        raise SystemExit(f"unsupported family: {args.family}")
    print(json.dumps(p63_ether_samples(args.limit), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
