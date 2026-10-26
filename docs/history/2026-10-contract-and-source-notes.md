# 2026年10月：接口与来源核验记录

以下为当时的实现与验证记录，按原文迁移，不代表当前支持范围或重新验收。日期、失败及当时限制保留；恢复开发须读取当前状态。永久设计见[架构](../ARCHITECTURE.md)，记录入口见[开发记录](../DEVELOPMENT_LOG.zh-CN.md)。

## 原文出处：RULE_ENGINE_SPEC.zh-CN.md

## 2026-10-24 首选回退的错误与资格语义（部分迁移）

P12.1/.3/.4 下，存在可用一般名不等于已选出PIN。默认图到首选名回退中的 `select_legacy_preferred_route` 使用现有NameDesignation请求资格，不能让早到的一般名截断后续首选构造。Unresolved、ResourceLimit、Internal不是普通未匹配，不能越过后被其他成功结果掩盖；主要P22/organic尝试及最终错误选择保留这些具体原因。

旧InvalidInput/Unsupported尚不能可靠表示适用域，片段Ambiguous还有临时策略；本次不据此声称全路由所有权、规范优先级或A04已完成。独立四碳二酸图及真实succinic一般名／butanedioic首选构造用于回归；错误生产器仅验证协议，不充当化学规范证据。证据见work/nomenclature-english-development/runs/20261024-route-failure-propagation。


## 2026-10-25 烃 AST 解释与可失败首选分析（部分迁移）

parse_hydrocarbon_name只构造并校验真实图，旧canonical_name字段保留输入拼写作兼容，不再宣称该字段证明PIN；analyze_hydrocarbon_name把preferred结果和supplied属性单独返回。公共V1/V2消费同一解释与资格证据，生成失败不能取消已确定结构；无资格的源拼写不能借规范化输出或NameKind获得许可。源饱和裸母体以及有限无取代不饱和链/单环可依据AST编号、真实键与语法独立判断General；完整规则域仍未实现。旧同位素/立体/phane首选母体合同显式调用parse_preferred_hydrocarbon_name，尚未完成其全语法首选性分离，不把这一兼容校验当成通用结构解析入口。


## 原文出处：CHEMICAL_GRAPH_V1.zh-CN.md：公共图边界

2026-10-23 的公共边界修复明确拒绝仅以 `iupac-p8-isotope-hydrogen` 或
`iupac-p8-isotope-label` 假设记录承载的同位素信息。氢同位素替换需要真实氢原子、
质量数和正确的氢计数；标记组成需要相应的正式类型支持。在这些语义尚未表达前，
名称解析和命名均返回 `unsupported`，不能用删除假设或返回未标记母体图完成往返。

同一边界也适用于仅以 `iupac-p9-racemate`、`iupac-p9-relative-configuration` 或
`iupac-p9-ambo` 记录的立体组成。一个绝对构型图加上字符串标签不能替代相对构型或混合物；
旧 `rac-`、`rel-`、`ambo-` 前缀路径在完成正式类型映射前返回 `unsupported`。



## 原文出处：CHEMICAL_GRAPH_V1.zh-CN.md：内部上下文

### 2026-10-23 公开辅助函数与内部选择用途

主公共入口之外，烷烃、烃、有机物、含氧和胺的主要命名辅助函数也使用未表达的
同位素标记组成、相对/混合立体组成及聚合物标记拒绝边界。公开烷烃、烃和含氧
调用不能通过 `iupac-p8-preserve-isotopes-for-base-selection` 或 P9 对应标签
开启省略描述符的内部过程。`NamingPurpose` 只在内部作为过程上下文传递；输入图
的真实同位素和立体字段保持不变。当前旧验证器仍由内部兼容视图承接，不代表所有
命名家族已完成上下文迁移，也不代表 B01/C04 已验收。


## 原文出处：SOURCES.md：冻结来源核验

### Revalidated local English baseline (2026-10-23, EN-PLAN-1 A01)

All three original byte hashes were recomputed and matched that frozen manifest:

- PDF: `reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf`, 1149 PDF pages.
- V3 corrections: `tmp/bluebook-corrections-2026-07-20/changes2.html`.
- Consolidated errata: `tmp/bluebook-corrections-2026-07-20/BBerrors.html`.

The correction HTML caches are local ignored research material, not newly downloaded substitutes.
Live pages fetched on 2026-10-23 have different hashes and were retained separately under the work
run directory; they are **not adopted** into the frozen rule set. A rule implementation must read
applicable entries in the frozen correction caches, not silently consult only the newest page.
PDF page numbers in development evidence are one-based file pages; do not assume a universal offset
to printed page labels. The P-1 title, P-10 introduction and P-11 start are on PDF page 48; Table 1.1
and P-12.1 start are on page 49; P-12.2/.3/.4 are on page 53. The PDF table was visually checked.

Scope was personally reread on pages 48–53 (P-10/P-11/P-12). Natural-product parent nomenclature is
included, while a PIN must not be claimed where this edition has not defined one. A rule record or
source heading alone is not evidence of a complete molecule generator.



## 原文出处：SOURCES.md：芳香氢与表示修复

### Aromatic hydrogen ingress correction (2026-10-24)

Daylight SMILES Theory 3.4.1--3.4.3 was read directly and cached with its hash in
the EN-PLAN-1 work run `20261024-local-reference-corpus`. Bare aromatic `n`
has no attached H; pyrrolic H requires `[nH]` or an actual H neighbour.
OpenSMILES 3.1.5/3.5.2 supplies the normal-valence/aromatic representation
boundary for neutral thiophene sulfur: two aromatic neighbours do not imply H.
`smiles::hydrogen_counts` now preserves these states instead of borrowing the
aliphatic/trivalent defaults. Explicit bracket H, charge and isotope handling
remain separate. This corrects the actual public SMILES-to-graph ingress, not
the nomenclature edition or a retained-name lookup.

Frozen Blue Book P-22.2.1 Table 2.2, PDF pages 146--147, was reread for the
independent pyridine/furan/thiophene and indicated-H parent checks. Literal
graphs in `tests/smiles_aromatic_hydrogen.rs` do not call a name parser to obtain
their targets. Full aromaticity validation, other aromatic-element defaults,
and the existing large-structure naming timeouts are still open.

The same source review exposed a separate representation join: retained P-22.2.1
parents were recognized only by their stored Kekule bond orders. The shared
`chemistry::same_mancude_monocycle_representation` now compares certified neutral
simple-ring aromatic/Kekule forms with unchanged H/isotope/charge/connectivity.
The certificate requires two ring neighbours, compatible pi-electron roles and
4n+2 electrons; saturated, antiaromatic, fused, charged and stereo-bearing
nonexact comparisons remain outside it. Both retained and PIN vocabulary
recognition consume this helper. No public input graph is mutated.
