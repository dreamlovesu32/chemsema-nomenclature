# Blue Book 英文实现宏任务计划

本文件定义英文 IUPAC Blue Book 2013 V3 的收尾工作方式。目标不是让用户对
1,098 个 leaf section 逐个发出“继续”，而是把剩余规则压缩成 20–50 个可持续推进的
宏任务。每个宏任务内部由实现者自行拆分、实现、测试、提交和审计。

## 宏任务完成口径

宏任务不是一个宽松的进度包装。它只是工作组织单位；真正完成仍只来自
`coverage/blue-book-2013-v3-evidence-v2.json` 及其 record files 中的 whole-leaf
证据。

每个宏任务交付时必须报告：

- 任务 leaf set 和 denominator；
- 本任务中新晋级 evidence-v2 的 strict leaves；
- 本任务中新加的 partial public API 子域；
- 未晋级 leaf 的精确 blocker；
- 运行过的验证命令；
- commit ids；
- 全书严格进度变化，例如 `772/1098 -> 790/1098`。

如果一个宏任务只增加了 public API 子域、测试或审计基础设施，但没有任何 leaf 晋级
evidence-v2，必须明确报告“严格完成数未增加”。这类工作仍然有价值，但不能冒充整节完成。

## 20 个英文收尾宏任务

```text
00. 宏任务制度、台账和门禁
01. P-61 detachable prefix / functional-class replacement
02. P-62 amines / imines
03. P-63 chalcogen, alcohol, phenol, ether residue
04. P-64 carbonyl, ketone, aldehyde residue
05. P-65 acids and acid derivatives
06. P-66 nitrogen functional derivatives
07. P-67 inorganic oxoacid organic derivatives
08. P-68 main-group parent hydrides and organoelement compounds
09. P-69 organometallic and ChemicalGraphV2 interaction support
10. P-70/P-71 radicals, ions, radical ions
11. P-72 isotope and descriptor integration
12. P-73 salts, zwitterions, and multicomponent forms
13. P-8 isotope modifications remaining
14. P-9 stereochemistry remaining
15. P-10 natural products and retained special classes
16. P-1/P-2/P-3/P-4/P-5 residual general rules
17. Appendices and correction reconciliation
18. Whole-book conflict and priority audit
19. Whole-book generated case expansion
20. Final evidence-v2 promotion, validation, and release audit
```

The list is allowed to split a macro task if implementation reveals a real architectural blocker,
but it must not expand back into hundreds of user-driven micro-prompts.

## 当前宏任务 01

Macro 01 covers all P-61 leaf sections:

```text
P-61.0, P-61.1, P-61.2.1, P-61.2.2, P-61.2.3, P-61.2.4,
P-61.3.1, P-61.3.2, P-61.3.3, P-61.3.4,
P-61.4, P-61.5.1, P-61.5.2, P-61.5.3, P-61.6,
P-61.7, P-61.8, P-61.9, P-61.10, P-61.11.1, P-61.11.2
```

Initial strict state:

```text
Macro 01 denominator: 21
Evidence-v2 strict complete: 4/21
Partial public API subdomains: 6/21
Macro strict progress: 19.05%
Whole-book strict progress: 772/1098 = 70.310%
```

The current partial public API work covers a heteroatom-halogen slice for P-61.3.2 and
simple-parent slices for P-61.4, P-61.5.1, P-61.7, P-61.8, and P-61.9, plus the
strict-attempt audit record for the full P-61 family.
It does not yet complete Macro 01.
