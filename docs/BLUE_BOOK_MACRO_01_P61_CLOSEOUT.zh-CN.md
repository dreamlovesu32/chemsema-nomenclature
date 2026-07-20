# Blue Book 宏任务 01 收口报告：P-61 detachable prefix / functional-class replacement

日期：2026-07-20

## 结论

宏任务 01 已收口，但不是全书严格完成数增加。

本任务的完成含义是：P-61 的 21 个 leaf section 已全部进入可审计状态。能独立落公共 API 的规则族已经实现并测试；不能独立升为 whole-leaf evidence-v2 的部分，已经记录精确架构 blocker 和后续宏任务依赖。

当前严格完成度：

```text
P-61 宏任务 strict：4/21
P-61 partial public API：6/21
全书 strict：772/1098 = 70.310%
```

严格完成数没有增加，原因是本轮新增实现仍属于子域公共 API，不满足 whole-leaf evidence-v2 的完整章节标准。

## 已严格完成的 P-61 leaf

- P-61.3.1
- P-61.3.4
- P-61.11.1
- P-61.11.2

这些 leaf 已在 evidence-v2、section audit、rule card 和公共测试层有记录。

## 已实现的 partial public API 子域

- P-61.3.2：单核杂原子 parent hydride 上的卤素前缀切片。
- P-61.4：简单 parent 上的 diazo 前缀切片。
- P-61.5.1：简单 parent 上的 nitro/nitroso 前缀切片。
- P-61.7：简单 parent 上的 azido 前缀切片。
- P-61.8：简单烃 parent 与单核杂原子 parent 上的 isocyanato、isothiocyanato、isoselenocyanato、isotellurocyanato 切片。
- P-61.9：简单 parent 上的 isocyano 前缀切片。

这些实现均通过公共结构到名称、名称到结构、图同构、负例或边界测试；但它们不是 whole-leaf 完成。

## 剩余 blocker 与后续宏任务依赖

| P-61 leaf | 当前状态 | 依赖宏任务 | 原因 |
| --- | --- | --- | --- |
| P-61.0 | blocked | 16 | 引言性范围 leaf 依赖 P-61 全家族与通用规则收口。 |
| P-61.1 | blocked | 16 | general methodology 依赖 seniority、parent selection、prefix construction 整合。 |
| P-61.2.1 | blocked | 16 | acyclic parent selection 与 P-61 前缀 placement 尚未全域统一。 |
| P-61.2.2 | blocked | 16 | cyclic parent selection 与 P-61 前缀 placement 尚未全域统一。 |
| P-61.2.3 | blocked | 16 | ring-chain seniority 与 preferred substituent-prefix rules 尚未全域统一。 |
| P-61.2.4 | blocked | 16 | heterocycle parent seniority 与 substituent prefix integration 依赖后续统一。 |
| P-61.3.2 | partial | 08 | 更广 heteroatom parent、seniority exceptions、主族元素 parent hydride 体系未闭合。 |
| P-61.3.3 | blocked | 08 | I(OH)2 类 hypervalent iodane 需要主族/高价碘语义。 |
| P-61.4 | partial | 03/05/16 | functional parent hydride、ester/senior characteristic group 语境尚未闭合。 |
| P-61.5.1 | partial | 05 | nitric/nitrous acid derivatives、esters、anhydrides、amides、hydrazides 需要 P-67/P-65 路由。 |
| P-61.5.2 | blocked | 02/03 | heteroatom-attached nitro/nitroso、N-nitroso、N-locant 与 senior suffix parent context 尚未统一。 |
| P-61.5.3 | blocked | 08 | aci-nitro / azinic acid 需要 tautomer、valence、preferred/general-name 区分。 |
| P-61.6 | blocked | 08 | P/As oxo、dioxo heterone 需要主族 valence 和 seniority 模型。 |
| P-61.7 | partial | 03/05/16 | senior sulfonic-acid 等 suffix context 与 broader parent selection 尚未闭合。 |
| P-61.8 | partial | 03/05/08/16 | functional parent hydrides、senior suffix contexts、acid-pseudohalide exceptions、broader parent selection 尚未闭合。 |
| P-61.9 | partial | 16 | broader parent selection 与 senior suffix context 尚未闭合。 |
| P-61.10 | blocked | 08 | nitrile oxide、hydroxylamine isomer、fulminate rejection 需要异构/价态模型。 |

## 后续规则

Macro 01 之后不再继续做 P-61 微切片，除非某个后续宏任务已经交付了对应 blocker 所需架构。届时应回到对应 P-61 leaf，将 partial 或 blocked 记录升级为 whole-leaf evidence-v2，而不是新开一堆散碎测试。

这个收口方式的目的，是避免再次出现“看起来推进很快，但其实只是重复加 fixture”的假进度。
