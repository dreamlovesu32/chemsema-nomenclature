# Blue Book 宏任务 02 收口报告：P-62 amines and imines

日期：2026-07-20

## 结论

宏任务 02 已收口，但不是 P-62 全章 strict evidence-v2 完成。

这轮首先纠正了一个严重口径问题：旧账本把 P-62 当成 chalcogen-functional placeholder 处理，实际并没有实现胺/亚胺规则。因此旧的 13 个 P-62 strict claims 已经降级，全书 strict 进度从 772/1098 回到 759/1098。

当前 P-62 状态：

```text
P-62 strict evidence-v2：0/13
P-62 partial public API：3/13
全书 strict evidence-v2：759/1098 = 69.126%
```

这里的“任务 2 做完”含义是：P-62 作为一个独立宏任务已经完成审计收口；能独立实现并通过公共 API 验证的小切片已经实现；不能独立 strict 完成的 leaf 已全部挂到明确的架构 blocker 和后续宏任务依赖上。它不是把 P-62.0 到 P-62.6.2 全部冒充为 whole-leaf 完成。

## 本轮实际实现的 public API 切片

- P-62.2.1：中性一级烷胺后缀切片，包括 methanamine、ethanamine、propan-1-amine、propan-2-amine。
- P-62.2.2：中性 N-烷基二级/三级烷胺切片，包括 N-methylmethanamine、N,N-dimethylmethanamine、N-methylethanamine、N-ethylethanamine。
- P-62.2.4：中性一级烷二胺后缀切片，包括 ethane-1,2-diamine、propane-1,3-diamine。

这些切片均通过：

- `parse_p62_amine`
- `name_p62_amine`
- `name_to_structure`
- `structure_to_name`
- 图同构检查
- 存储顺序不变性检查
- 非规范/过时/超域名称拒绝测试

P-62.2.2 特别拒绝 deprecated functional-class/common forms，例如 dimethylamine、triethylamine，以及当前未纳入 preferred-name 公共切片的 azane 替代形式。

## 为什么没有提升 strict evidence-v2

P-62 的每个 strict leaf 要求整条 leaf 的规范命题全部实现并测试。当前实现只是可审计的 public API 子域，仍缺：

- retained aniline 及其 N/环取代边界；
- toluidine、anisidine、phenetidine、xylidine 等不再推荐名称的完整拒绝/替代策略；
- 二级/三级胺的完整 parent selection；
- ring over chain 等 P-62.2.2 parent 选择优先级；
- 混合三级 N-substitution 的完整排序；
- cyclic/aromatic parent 胺；
- azane 替代命名作为非 PIN/general form 的分类；
- amino prefix 与 senior characteristic group 的联动；
- imine C=N 识别和相关立体边界；
- amine/imine oxide、chalcogen analogue、ion、salt/adduct 的电荷与多组分模型。

这些缺口不是“以后补点 fixture”能解决的，而是依赖后续宏任务的结构能力。

## P-62 leaf 收口状态

| leaf | 状态 | 说明 |
| --- | --- | --- |
| P-62.0 | blocked | 引言依赖 P-62 全家族闭合。 |
| P-62.1 | blocked | general methodology 依赖 seniority、parent selection、suffix/prefix 和 retained-name 边界。 |
| P-62.2.1 | partial public API | 已实现简单一级烷胺；aniline retained family 和 broader parent 未闭合。 |
| P-62.2.2 | partial public API | 已实现中性 N-烷基烷胺切片；完整二/三级胺选择规则未闭合。 |
| P-62.2.3 | blocked | amino prefix 依赖 senior characteristic group。 |
| P-62.2.4 | partial public API | 已实现简单一级烷二胺；复杂 polyamine 和 multiplicative nomenclature 未闭合。 |
| P-62.2.5 | blocked | 依赖 multiplicative nomenclature 与多 parent assembly。 |
| P-62.2.6 | blocked | 依赖 unsaturation/hydrogenation parent modification。 |
| P-62.3.1 | blocked | 依赖 imine C=N 模型和相关 stereo boundary。 |
| P-62.4 | blocked | 依赖 heteroatom N-substitution 与主族 valence 模型。 |
| P-62.5 | blocked | 依赖 amine/imine oxide 的 charge graph 和 functional replacement。 |
| P-62.6.1 | blocked | 依赖 ion center naming 和 charge-preserving roundtrip。 |
| P-62.6.2 | blocked | 依赖 multicomponent salts/adducts 表示策略。 |

## 后续依赖

- Macro 03：characteristic group、chalcogen replacement、amino prefix seniority。
- Macro 05：acid / acid derivative senior suffix contexts。
- Macro 08：main-group parent hydrides、heteroatom N-substitution、valence/replacement semantics。
- Macro 10：charged compounds、amine oxide、amine/imine ions。
- Macro 12：salts/adducts、multicomponent 与非定结构。
- Macro 14：stereochemistry，尤其 imine 的 C=N 边界。
- Macro 16：通用 parent selection、ring-vs-chain、preferred-name priority、unsaturation modification。
- Macro 19：multiplicative nomenclature 与 complex assembly。

## 后续规则

Macro 02 不应继续以零散微切片重开。后续只有当上面某个依赖宏任务交付了对应架构，且某个 P-62 leaf 能一次性满足 whole-leaf evidence-v2 标准时，才回到 P-62 升级 strict。

这个收口的目的很简单：宁可承认 0/13 strict，也不要再制造“看起来很快，实际埋雷”的假进度。
