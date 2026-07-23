# 规则原子账本规范

本项目的真实完成进度不得再用“节数”作为分母。节只用于定位来源；真正的分母是
`rule atom`（规则原子）。

## 规则原子定义

一个 `rule atom` 是 Blue Book / CCS 文本中最小的可审计规范单元：

- 一个规范句子是一条规则；
- 一个条件从句是一条规则；
- 一个例外是一条规则；
- 一个优先级或 tie-breaker 是一条规则；
- 一个输出形式要求是一条规则；
- 一个会改变当前节行为的跨节引用是一条规则；
- 一个例子若只说明规则适用，是测试案例；若例子携带 `not` / `nor` / `preferred` /
  `PIN` / `retained` / `senior` 等规范判断，则对应一条规则；
- 列举型内容不逐项膨胀成无意义的上千条规则，而是记成可泛化规则，例如
  “alkyl / aryl / organyl group family”，并在 atom 中记录枚举域和泛化策略。

## 机器账本与人工复核的关系

机器拆分账本是地图，不是完成证明。

当前账本允许先由脚本从已经提取的原文中建立 `machine-bootstrap` 规则候选，用来给全书建立
一个初始分母，防止漏账和继续用节数偷换进度。但是：

- `machine-bootstrap` atom 默认全部是 `unimplemented`；
- 机器 atom 只能说明“这段来源文本已经被纳入账本候选”，不能说明“规则已经理解、实现或测试”；
- 机器 atom 可能需要在实现时拆分、合并、删除提取噪声、修正乱码、改成 `non-executable`，
  或重新分类为条件、例外、优先级、输出形式、枚举族等；
- 不要求在开始编码前一次性人工复核全书所有 atom。复核应作为实现流程的一部分，对当前正在
  实现的节、规则簇或宏任务做局部强复核；
- 只有经过局部强复核并挂上实现和测试证据的 atom，才允许从 `unimplemented` 改为
  `implemented`、`non-executable`、`not-applicable` 或 `blocked`。

## 防止浅层批量提升

`implemented` 不是“能被某个 registry 查到”，也不是“一个 smoke test 覆盖了一批 id”。
为了防止把一批 atom 用同一个模板案例敷衍掉，审计脚本必须拒绝浅层提升：

- 每个 `implemented` atom 必须有 `localReview`；
- `localReview.sourceChecked` 必须为 `true`；
- `localReview.normativeClaim` 必须写清这一条 atom 的独立规范命题；
- `localReview.implementationClaim` 必须写清真实实现了什么行为；
- `localReview.caseDesignRationale` 必须说明为什么这些正例、负例、边界例能激活该 atom；
- `implementationSymbols` 不能只有 registry / lookup / rule_for_section /
  rule_atom_policy / index 之类索引符号；
- 正例、负例、边界例都必须显式包含当前 atom id；
- 多个 atom 可以共享 helper，但不能共享同一个没有独立断言的模板测试。

如果只能做到“这一节已经被索引、能查到摘要”，状态应保持 `unimplemented` 或 `blocked`，
不能标 `implemented`。

因此，汇报时必须区分：

- 机器候选规则数：例如“9031 条 machine-bootstrap rule atom candidates”；
- 已复核规则数；
- 已实现并由 public API 激活的规则数；
- 不可执行 / 不适用 / 阻塞规则数。

不得把机器候选规则数说成已实现规则数。

## 规则原子必须记录的内容

每条 atom 至少包含：

- `id`：稳定编号；
- `section`：来源节；
- `sourceRefs`：页、段、句或枚举定位；
- `sourceUnitDigests` / `sourceTextDigest`：来源片段哈希，避免未来文本漂移；
- `kind`：例如 definition / condition / operation / exception / priority /
  enumeration-family / table-family / output-form / cross-reference / example-role / boundary；
- `paraphrase`：独立改写后的规则含义，不能依赖大段原文复制；
- `genericity`：singleton / enumeration-family / table-family / algorithmic；
- `implementationStatus`：implemented / blocked / not-applicable / non-executable /
  unimplemented；
- `implementationSymbols`：真实代码符号；
- `publicApiCases`：结构到名、名到结构、负例、边界例；
- `conflictPolicy`：如果与别处规则冲突，记录优先级、适用范围或保持 unsupported /
  ambiguous 的原因。

## 实现时的局部强复核流程

实现某一节或某一规则簇前，必须先复核其相关 atom：

1. 打开来源节的原文记录，必要时回到 PDF 页面对照；
2. 清理标题混入正文、页眉页脚、乱码符号、表格断裂、TOC 误抽取等问题；
3. 判定每条 atom 是可执行规则、说明性注释、纯引用、例子、边界、还是非项目适用内容；
4. 对过粗 atom 拆分；对重复 atom 合并；对噪声 atom 标记为 `non-executable` 并说明理由；
5. 对枚举族 atom 写清枚举域、生成策略、至少一个代表例，以及必要的边界覆盖；
6. 对跨节引用 atom 写清依赖节、优先级和冲突处理；
7. 为每个可执行 atom 生成或查找合理测试对象，优先使用书中例子，其次使用规则生成例，
   再用 ChemRecords / PubChem / 其他商业或开源引擎做 comparison-only 复核；
8. 实现规则时必须从 `ChemicalGraphV1` / 名称 AST 进入，不得用 SMILES 字符串模式冒充命名；
9. 通过 public API 激活正例、负例、边界例和必要的双向 roundtrip；
10. 只有上述证据齐备，才能把 atom 标成 `implemented`。

## 完成口径

一个节完成，必须满足：

1. 该节所有 source-derived rule atoms 已记账；
2. 该节所有机器候选 atom 已经过局部强复核，不再停留在未经审查的
   `machine-bootstrap` 状态；
3. 每个可执行 atom 已通过 public API 激活；
4. 每个不可执行 / 不适用 atom 有明确理由；
5. 列举型 atom 有泛化测试，而不是只测一个手写例子；
6. ChemRecords / 真实结构回归不得在该 atom 覆盖域内出现未解释的 unsupported；
7. `audit_rule_atom_accounting.py --strict` 或对应章节/范围门禁通过。

如果某节只有一个总括 atom，默认不能算完成，除非源文本极短且人工标记
`atomizationStatus: "trivial-reviewed"`。

## 汇报口径

每次向用户报告进度时，应优先报告 rule atom 级别的账：

- `implemented / reviewed / total rule atoms`；
- 本次新增实现了哪些 atom；
- 哪些 atom 被改为 `non-executable` 或 `blocked`，理由是什么；
- 对应的章节变化只是辅助定位，不是主进度；
- 如果只建立或更新了机器账本，必须说“候选分母建立/更新”，不能说“实现完成”。
