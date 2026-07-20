# Blue Book Phase 1 审计底座规范

本文件定义英文 IUPAC Blue Book 2013 V3 的第一阶段交付标准。第一阶段的目标是把整本书变成可定位、可排程、可审计的规则地图，避免后续实现时反复重新寻找章节和页码。

第一阶段不是命名算法实现完成，也不是版权文本翻译完成。

## 完成定义

Phase 1 完成表示：

- 冻结目录中的 1,098 个 leaf section 全部出现在 `coverage/blue-book-2013-v3-phase1-audit.json`；
- 每个 leaf section 都有标题、章节、topic bucket 和至少一个本地 PDF 页码定位；
- 每个 leaf section 都明确标记为 `implementationStatus: "not-claimed-by-phase1"`；
- 每个 leaf section 都明确标记 `rereadRequiredForImplementation: true`；
- 剩余未进入 evidence-v2 的章节集中记录在 `coverage/batches/en-008-phase1-remaining-326.json`；
- `cargo run -p chemsema-casegen -- validate-phase1-audit` 必须通过。

## Phase 1 不表示什么

Phase 1 不表示：

- 该章节的规则已经完整翻译；
- 该章节的规则已经结构化为可执行模型；
- 该章节已有正例、反例、边界例；
- `structure -> name` 已经可执行；
- `name -> structure` 已经可执行；
- 双向 roundtrip 已验证；
- 该章节可以计入真实命名算法完成率。

如果需要声明上述任一能力，必须进入更高 level，并提供对应测试和实现证据。

## L0-L7 进度层级

```text
L0 cataloged
  章节存在于冻结目录。

L1 source-located
  章节有标题、topic bucket 和 PDF 页码定位。Phase 1 到此为止。

L2 rule-digested
  已有独立规则摘要、输入条件、输出动作、例外、优先级和依赖关系。

L3 case-designed
  已有正例、反例、边界例、生成样例设计。

L4 rule-modeled
  规则已经结构化为可执行模型。

L5 structure-to-name
  公共 API 可以从结构产生目标英文名称。

L6 name-to-structure
  公共 API 可以从合法英文名称恢复 ChemicalGraph。

L7 roundtrip-verified
  两个方向和图/顺序不变量均通过公共 API 验证。
```

## 后续实现规则

进入 L2 以后，必须重新阅读对应 PDF 页码，不能只依赖 Phase 1 的短标题或 topic bucket。

进入 L5-L7 以后，必须使用公共 API 验证真实命名行为。内部 helper、章节分类器、rule registry、重复 smoke test 都不能冒充完整章节实现。

英文和中文规则分开审计。英文 Phase 1 完成不说明 CCS 2017 中文规则已经完成，也不说明两者规则一致。

## 当前 L0-L7 实际进度

当前进度由 `coverage/blue-book-2013-v3-maturity.json` 记录，并由以下命令验证：

```powershell
cargo run -p chemsema-casegen -- validate-maturity-report
cargo run -p chemsema-casegen -- validate-l2-l3-digest
cargo run -p chemsema-casegen -- validate-l4-models
```

截至 2026-07-20，实际进度为：

| Level | 当前计数 | 性质 | 说明 |
|---|---:|---|---|
| L0 cataloged | 1098/1098 | strict | 冻结目录 leaf 已完整。 |
| L1 source-located | 1098/1098 | strict | 全部 leaf 已有 PDF 页码、标题和 topic bucket。 |
| L2 rule-digested | 1098/1098 | signal only | 既有 rule-card 与新增 L2/L3 digest ledger 合并后，全 leaf 均有规则摘要、前置条件、决策动作、依赖和优先级/冲突槽位。 |
| L3 case-designed | 1098/1098 | signal only | 既有 evidence-v2 case 信号与新增 L2/L3 digest ledger 合并后，全 leaf 均有正例、反例、边界例和生成案例设计意图。 |
| L4 rule-modeled | 1098/1098 | signal only | 既有非 classifier helper 信号与 764 条 L4 structured rule model 合并后，全 leaf 均有结构化 predicates/actions/priority/output 边界；仍不表示 public API 可执行。 |
| L5 structure-to-name | 41/1098 | signal only | evidence 中出现结构到名称方向实现信号。 |
| L6 name-to-structure | 85/1098 | signal only | evidence 中出现名称解析或名称到结构方向实现信号。 |
| L7 roundtrip-verified | 41/1098 | signal only | 同一 leaf 同时出现两个方向信号；下一步仍要升级为严格 public API graph roundtrip 审计。 |

因此，当前可以严格报告的只有 L0 和 L1。L2-L7 暂时只能报告为“仓库可观测信号”，不能称为严格完成。
