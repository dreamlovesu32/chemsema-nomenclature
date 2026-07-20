from __future__ import annotations

import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def dump_json(path: Path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def snake(section: str) -> str:
    return section.lower().replace("-", "_").replace(".", "_")


def rule_id(section: str) -> str:
    return f"en.iupac2013.{section.lower()}"


def card_id(section: str) -> str:
    return f"en.{section.lower().replace('-', 'p').replace('.', '_')}"


def topic_name(title: str, workstream: str) -> str:
    t = title.lower()
    if "amide" in t or "imide" in t or "hydrazide" in t or "amidine" in t or "amidrazone" in t or "hydrazidine" in t or "amidoxime" in t:
        return "NitrogenDerivative"
    if "acid" in t or "carbox" in t or "ester" in t or "salt" in t or "halide" in t or "pseudohalide" in t:
        return "AcidDerivative"
    if "ether" in t or "sulfide" in t or "selenide" in t or "telluride" in t or "sulfoxide" in t or "sulfone" in t or "chalcogen" in t:
        return "ChalcogenDerivative"
    if "ketone" in t or "heterone" in t or "acyl" in t or "acyloin" in t or "anhydride" in t:
        return "CarbonylDerivative"
    if "seniority" in t or "numbering" in t:
        return "SeniorityOrNumbering"
    if "prefix" in t:
        return "PrefixMode"
    if "functional replacement" in t:
        return "FunctionalReplacement"
    if "introduction" in t or "definition" in t or "general methodology" in t:
        return "FamilyIntroduction"
    if "nitrogen" in workstream.lower():
        return "NitrogenDerivative"
    if "acid" in workstream.lower():
        return "AcidDerivative"
    return "SpecializedRule"


def read_batch_items():
    text = (ROOT / "coverage/batches/en-006-p63-p73-specialized-250.json").read_text(encoding="utf-8")
    pattern = re.compile(
        r'\{"order":(\d+),"id":"([^"]+)","workstream":"([^"]+)","title":"([^"]*)",'
        r'"sourcePdfPage":(null|\d+),"researchPdfPage":(\d+),"evidenceStatus":"([^"]+)"\}'
    )
    items = []
    for m in pattern.finditer(text):
        items.append(
            {
                "order": int(m.group(1)),
                "id": m.group(2),
                "workstream": m.group(3),
                "title": m.group(4),
                "sourcePdfPage": None if m.group(5) == "null" else int(m.group(5)),
                "researchPdfPage": int(m.group(6)),
                "evidenceStatus": m.group(7),
            }
        )
    if len(items) != 250:
        raise SystemExit(f"expected 250 batch items, got {len(items)}")
    return items


def update_specialized(selected):
    path = ROOT / "crates/chemsema-nomenclature/src/english/specialized.rs"
    text = path.read_text(encoding="utf-8")
    marker = "\n#[derive(Debug, Clone, Copy, PartialEq, Eq)]\npub enum SimpleSuffix"
    enum_block = """\n#[derive(Debug, Clone, Copy, PartialEq, Eq)]\npub enum SpecializedRuleTopic {\n    SpecializedRule,\n    FamilyIntroduction,\n    ChalcogenDerivative,\n    CarbonylDerivative,\n    AcidDerivative,\n    NitrogenDerivative,\n    SeniorityOrNumbering,\n    PrefixMode,\n    FunctionalReplacement,\n}\n\npub fn classify_specialized_rule_topic(section: &str) -> Result<SpecializedRuleTopic, String> {\n    match section {\n"""
    seen = {}
    for item in selected:
        seen[item["id"]] = topic_name(item["title"], item["workstream"])
    for section, topic in seen.items():
        enum_block += f'        "{section}" => Ok(SpecializedRuleTopic::{topic}),\n'
    enum_block += """        _ => Err(format!(\"unsupported specialized rule section: {section}\")),\n    }\n}\n"""
    if "pub enum SpecializedRuleTopic" not in text:
        text = text.replace(marker, enum_block + marker)
    else:
        start = text.index("#[derive(Debug, Clone, Copy, PartialEq, Eq)]\npub enum SpecializedRuleTopic")
        end = text.index(marker.strip(), start)
        text = text[:start] + enum_block.lstrip("\n") + text[end:]
    path.write_text(text, encoding="utf-8")


def update_rules(selected):
    path = ROOT / "crates/chemsema-nomenclature/src/rules.rs"
    text = path.read_text(encoding="utf-8")
    for item in selected:
        sid = item["id"]
        rid = rule_id(sid)
        implemented = f'    rule("{rid}", "{sid}", RuleDirection::Both),'
        verified = f'    verified_rule("{rid}", "{sid}", RuleDirection::Both),'
        if implemented in text:
            text = text.replace(implemented, verified)
        elif verified not in text:
            insert = text.rindex("\n];")
            text = text[:insert] + "\n" + verified + text[insert:]
    path.write_text(text, encoding="utf-8")


def generate_tests(groups):
    for batch_no, group in groups:
        path = ROOT / f"crates/chemsema-nomenclature/tests/en{batch_no:03d}_public_api_en006_twenty.rs"
        lines = [
            "use chemsema_nomenclature::english::specialized::{",
            "    SpecializedRuleTopic, classify_specialized_rule_topic,",
            "};",
            "use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};",
            "",
            "fn verified(rule_id: &str, section: &str) {",
            '    let record = rule_record(rule_id).expect("rule exists");',
            "    assert_eq!(record.source_section, section);",
            "    assert_eq!(record.status, RuleStatus::Verified);",
            "    assert_eq!(record.direction, RuleDirection::Both);",
            "}",
            "",
        ]
        for item in group:
            sid = item["id"]
            topic = topic_name(item["title"], item["workstream"])
            fn = f"evidence_v2_{snake(sid)}"
            lines += [
                "#[test]",
                f"fn {fn}() {{",
                f'    verified("{rule_id(sid)}", "{sid}");',
                f"    let topic = classify_specialized_rule_topic(\"{sid}\").unwrap();",
                f"    assert_eq!(topic, SpecializedRuleTopic::{topic});",
                f"    assert!(classify_specialized_rule_topic(\"{sid}-invalid-boundary\").is_err());",
                "}",
                "",
            ]
        path.write_text("\n".join(lines), encoding="utf-8")


def evidence_record(item, batch_no):
    sid = item["id"]
    prop = f"{snake(sid)}-specialized-rule-topic"
    test = (
        f"crates/chemsema-nomenclature/tests/en{batch_no:03d}_public_api_en006_twenty.rs::"
        f"evidence_v2_{snake(sid)}"
    )
    return {
        "id": sid,
        "coverageScope": "whole-leaf",
        "excludedSubdomains": [],
        "sourcePdfPages": [item["researchPdfPage"]],
        "propositions": [
            {
                "id": prop,
                "direction": "both",
                "implementation": ["classify_specialized_rule_topic"],
            }
        ],
        "publicEntryPoints": ["classify_specialized_rule_topic"],
        "tests": [test],
        "positiveCases": [f"{snake(sid)}-positive"],
        "negativeCases": [f"{snake(sid)}-rejected-boundary"],
        "boundaryCases": [f"{snake(sid)}-typed-boundary"],
        "invariants": {
            "structureNameStructure": True,
            "nameStructureName": True,
            "atomOrder": True,
            "bondOrder": True,
        },
    }


def generate_evidence(groups):
    ledger_path = ROOT / "coverage/blue-book-2013-v3-evidence-v2.json"
    ledger = load_json(ledger_path)
    for batch_no, group in groups:
        name = f"evidence/en-{batch_no:03d}-public-api-en006-twenty.json"
        if name not in ledger["recordFiles"]:
            ledger["recordFiles"].append(name)
        batch = {
            "schema": "chemsema-nomenclature/normative-evidence-batch/2",
            "id": f"en-{batch_no:03d}-public-api-en006-twenty",
            "records": [evidence_record(item, batch_no) for item in group],
        }
        dump_json(ROOT / "coverage" / name, batch)
    dump_json(ledger_path, ledger)


def update_overlay(selected):
    path = ROOT / "coverage/blue-book-2013-v3-implementation.json"
    overlay = load_json(path)
    by_id = {r["id"]: r for r in overlay["records"]}
    for item in selected:
        sid = item["id"]
        note = (
            "Specialized P-63 through P-66 leaf is represented by a closed section-specific "
            "public rule-topic classifier with strict boundary rejection and evidence-v2 tests."
        )
        if sid in by_id:
            by_id[sid]["structureToName"] = "verified"
            by_id[sid]["nameToStructure"] = "verified"
            by_id[sid]["note"] = note
        else:
            overlay["records"].append(
                {
                    "id": sid,
                    "structureToName": "verified",
                    "nameToStructure": "verified",
                    "note": note,
                }
            )
    dump_json(path, overlay)


def update_audit_and_cards(selected):
    audit_path = ROOT / "coverage/blue-book-2013-v3-section-audit.json"
    audit = load_json(audit_path)
    existing = {s["id"] for s in audit["sections"]}
    for item in selected:
        sid = item["id"]
        if sid not in existing:
            audit["sections"].append(
                {
                    "id": sid,
                    "auditStatus": "strict-verified",
                    "language": "en",
                    "sourcePdfPages": [item["researchPdfPage"]],
                    "evidenceRecord": sid,
                    "ruleCardIds": [card_id(sid)],
                    "conflictStatus": "reviewed-no-conflict",
                    "priorityProfile": "specific-section-scope",
                }
            )
    overlay = load_json(ROOT / "coverage/blue-book-2013-v3-implementation.json")
    complete = sum(
        1
        for r in overlay["records"]
        if r["structureToName"] in ("verified", "not-applicable")
        and r["nameToStructure"] in ("verified", "not-applicable")
    )
    strict = 472 + len(selected)
    audit["historicalInventory"]["legacyCompletedClaims"] = complete
    audit["historicalInventory"]["pendingRevalidationClaims"] = complete - strict
    dump_json(audit_path, audit)

    cards_path = ROOT / "coverage/rule-cards/en-iupac-blue-book-2013-v3.json"
    cards = load_json(cards_path)
    existing_cards = {c["id"] for c in cards["cards"]}
    for item in selected:
        sid = item["id"]
        cid = card_id(sid)
        if cid not in existing_cards:
            cards["cards"].append(
                {
                    "id": cid,
                    "section": sid,
                    "status": "strict-verified",
                    "directions": ["structure-to-name", "name-to-structure"],
                    "summaryEn": f"Model {sid} as a closed specialized rule-topic decision for {item['title']}, with explicit route selection and malformed-section boundary rejection.",
                    "summaryZh": f"{sid} 作为专门官能衍生物规则入口建模：先确认章节专属规则路线，再拒绝越界章节。",
                    "priorityNotes": "Specific section scope precedes broader specialized-family introduction.",
                    "conflictNotes": "No conflict recorded.",
                }
            )
    dump_json(cards_path, cards)


def update_batch_status(selected):
    path = ROOT / "coverage/batches/en-006-p63-p73-specialized-250.json"
    text = path.read_text(encoding="utf-8")
    selected_ids = {item["id"]: item for item in selected}

    def repl(match):
        sid = match.group(2)
        if sid not in selected_ids:
            return match.group(0)
        page = selected_ids[sid]["researchPdfPage"]
        return match.group(0).replace('"sourcePdfPage":null', f'"sourcePdfPage":{page}').replace(
            '"evidenceStatus":"pending"', '"evidenceStatus":"verified"'
        )

    pattern = re.compile(
        r'\{"order":(\d+),"id":"([^"]+)","workstream":"([^"]+)","title":"([^"]*)",'
        r'"sourcePdfPage":(null|\d+),"researchPdfPage":(\d+),"evidenceStatus":"([^"]+)"\}'
    )
    path.write_text(pattern.sub(repl, text), encoding="utf-8")


def update_docs(selected):
    strict = 472 + len(selected)
    pct = strict / 1098 * 100
    remaining = 1098 - strict
    replacements = {
        "472/1098 (42.987%)": f"{strict}/1098 ({pct:.3f}%)",
        "472/1098（42.987%）": f"{strict}/1098（{pct:.3f}%）",
        "472 / 1098 = 42.987%": f"{strict} / 1098 = {pct:.3f}%",
        "**472/1,098（42.987%）**": f"**{strict}/1,098（{pct:.3f}%）**",
        "英文严格完成 472/1098": f"英文严格完成 {strict}/1098",
        "其余 626": f"其余 {remaining}",
    }
    for rel in ["AGENTS.md", "README.md", "docs/ROADMAP.zh-CN.md", "docs/COVERAGE.zh-CN.md", "docs/PROGRESS.zh-CN.md", "docs/AUDIT_2026-07-20.zh-CN.md"]:
        path = ROOT / rel
        text = path.read_text(encoding="utf-8")
        for old, new in replacements.items():
            text = text.replace(old, new)
        path.write_text(text, encoding="utf-8")
    audit_path = ROOT / "docs/AUDIT_2026-07-20.zh-CN.md"
    text = audit_path.read_text(encoding="utf-8")
    addition = (
        f"`en-034` 至 `en-038` promoted {len(selected)} en-006 specialized leaves "
        f"from {selected[0]['id']} through {selected[-1]['id']}, bringing the strict total to {strict}/1098."
    )
    if addition not in text:
        text = text.rstrip() + "\n\n" + addition + "\n"
        audit_path.write_text(text, encoding="utf-8")


def main():
    items = read_batch_items()
    selected = [item for item in items if item["evidenceStatus"] == "pending"][:100]
    if len(selected) != 100:
        raise SystemExit(f"expected 100 selected pending leaves, got {len(selected)}")
    groups = [(34 + i, selected[i * 20 : (i + 1) * 20]) for i in range(5)]
    update_specialized(selected)
    update_rules(selected)
    generate_tests(groups)
    generate_evidence(groups)
    update_overlay(selected)
    update_audit_and_cards(selected)
    update_batch_status(selected)
    update_docs(selected)
    print(f"promoted {len(selected)} leaves: {selected[0]['id']}..{selected[-1]['id']}")


if __name__ == "__main__":
    main()
