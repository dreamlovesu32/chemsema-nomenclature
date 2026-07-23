from __future__ import annotations

import argparse
import collections
import glob
import json
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Summarize ChemRecords comparison JSONL reports."
    )
    parser.add_argument("patterns", nargs="+", help="Report glob(s) to summarize")
    parser.add_argument("--top", type=int, default=30)
    parser.add_argument(
        "--examples-for",
        help="Print example records whose unsupported failure contains this text.",
    )
    args = parser.parse_args()

    paths: list[Path] = []
    for pattern in args.patterns:
        paths.extend(Path(p) for p in glob.glob(pattern))
    paths = sorted(set(paths))

    unsupported = collections.Counter()
    mismatches: list[tuple[object, object, object, list[object]]] = []
    bad_lines = 0
    records = 0

    for path in paths:
        with path.open(encoding="utf-8") as handle:
            for line in handle:
                records += 1
                try:
                    record = json.loads(line)
                except json.JSONDecodeError:
                    bad_lines += 1
                    continue
                classification = record.get("classification") or record.get("status")
                if classification == "unsupported":
                    failure = record.get("failure") or {}
                    failure_text = (
                        failure
                        if isinstance(failure, str)
                        else f"{failure.get('feature')}; rule area: {failure.get('ruleArea')}"
                    )
                    if args.examples_for and args.examples_for in failure_text:
                        print(
                            repr(
                                (
                                    record.get("chemicalId")
                                    or record.get("recordIndex"),
                                    record.get("smiles"),
                                    (
                                        record.get("chemrecordsCandidateNames")
                                        or record.get("externalNames")
                                        or []
                                    )[:5],
                                    failure_text,
                                )
                            )
                        )
                    if isinstance(failure, str):
                        failure = {"ruleArea": None, "feature": failure}
                    unsupported[
                        (failure.get("ruleArea"), failure.get("feature"))
                    ] += 1
                elif classification in {"named-mismatch", "mismatch"}:
                    mismatches.append(
                        (
                            record.get("chemicalId") or record.get("recordIndex"),
                            record.get("smiles"),
                            record.get("chemsemaName") or record.get("computedName"),
                            (
                                record.get("chemrecordsCandidateNames")
                                or record.get("externalNames")
                                or []
                            )[:4],
                        )
                    )

    print(f"files={len(paths)} records={records} bad_lines={bad_lines}")
    print("unsupported clusters:")
    for (rule_area, feature), count in unsupported.most_common(args.top):
        print(f"{count}\t{rule_area}\t{feature}")
    print(f"mismatches={len(mismatches)}")
    for mismatch in mismatches[: args.top]:
        print(repr(mismatch))


if __name__ == "__main__":
    main()
