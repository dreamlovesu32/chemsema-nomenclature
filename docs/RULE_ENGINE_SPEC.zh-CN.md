# 规则引擎工程规范

## 1. 目的

本规范定义如何把 IUPAC Blue Book 2013 和中国化学会《有机化合物命名原则 2017》
转化为可执行、可追溯、可验证的 Rust 规则。它约束规则研究、候选构造、选择、排序、
名称生成和名称解析，不复述规范正文。

当前开发顺序是英文优先。英文实现不得成为中文实现的隐式基类；中文阶段必须依据 CCS
2017 独立构造候选、执行比较链、生成名称 AST 和解析名称。

## 2. 三类“顺序”必须分开

命名程序中至少存在三种完全不同的顺序：

1. **程序遍历顺序**：图中原子、键、环、路径或候选在内存中的出现顺序。它没有化学
   意义，任意重排不得改变结果。
2. **规范选择顺序**：规范规定的一串逐级判据，例如母体结构 seniority、主链选择、
   编号方向和最低位次比较。它属于具体规则集。
3. **名称列举顺序**：前缀、取代基、描述符和名称构件在最终字符串中的引用次序。它属于
   具体语言的语法和词法。

严禁用程序的 `Vec` 顺序、图遍历顺序、SMILES 原子顺序或排序算法的稳定性代替后两者。
Blue Book 分别在 P-44、P-45 和 P-14.5 等章节处理母体 seniority、首选名称选择和字母数字
顺序，已经表明这些不是一个通用排序问题。CCS 2017 也按具体结构家族分别规定环组分选择、
排列取向和编号，例如 3.5.2 与 3.5.4；不能推定它与英文使用同一比较链。

## 3. 分层边界

```text
ChemicalGraphV1
  -> SharedChemicalFacts
       连通分量、原子和键属性、路径、环和环系事实
       官能团出现、对称性、立体关系、同位素事实
  -> EnglishCandidateBuilder (IUPAC 2013)
       -> EnglishDecisionProgram
       -> EnglishNamingPlan -> EnglishNameAst -> English text
  -> ChineseCandidateBuilder (CCS 2017)
       -> ChineseDecisionProgram
       -> ChineseNamingPlan -> ChineseNameAst -> Chinese text
```

共享层只能陈述语言和规范无关的化学事实，不得包含以下结论：

- 哪个对象是母体或主链；
- 哪个特征基团作为主特征基团；
- 哪套编号获胜；
- 哪个保留名称可用或优先；
- 取代基在名称中的先后次序；
- 最终使用 preferred、general systematic、retained 或 common 名称。

“生成所有路径、所有环事实”可以共享；“哪些路径是合法母体候选”默认不共享。只有两份
规范都已建立独立来源证据时，某个候选构造算法才可抽取为共享实现。抽取共享代码不改变
两套规则记录和测试必须分别存在的要求。

## 4. 无序候选域

候选构造器返回概念上的集合或等价类，不返回有语义的顺序。实现可以为缓存、序列化和
调试建立确定的内部顺序，但该顺序不得参与命名决定。

每个候选必须具有由化学语义导出的稳定身份，例如原子集合、键集合、连接角色和必要的
属性；不得以输入 `AtomId` 的大小作为身份或优先级。候选比较必须显式调用规则判据。

对任何支持的结构，测试必须随机置换：

- 原子和键标识；
- 原子、键、组分和候选数组顺序；
- 等价 SMILES 的书写和遍历顺序；
- 等价芳香式与 Kekule 式表示。

名称、获胜候选和规范决策轨迹必须保持等价。

## 5. 语言专属候选构造与决策程序

每个规则集拥有独立的：

- `CandidateBuilder`：定义候选资格和候选边界；
- `DecisionProgram`：按规范次序应用判据；
- `NamingPlan`：记录母体、编号、前后缀、描述符及其来源；
- `NameAst`：表达该语言合法的名称语法；
- `Realizer` 与 `Parser`：分别负责 AST 到文字和文字到 AST。

选择程序使用规范定义的字典序比较链，而不是一个加权总分：

```text
criterion 1 -> 若已决出胜负则停止
criterion 2 -> 仅比较上一步仍相等的候选
...
final criterion -> 胜者、规范等价候选，或 unresolved/unsupported
```

判据不得通过任意权重相加，因为低级判据不能抵消高级判据。规范没有给出最终消歧规则时，
不得用内部稳定顺序挑选一个结果。

## 6. 可执行规则记录

每条规则使用稳定 id，并至少记录：

```text
rule_id              例如 en.iupac2013.p44.3.2
authority            IUPAC 或 CCS
edition              固定版本与勘误快照
source_section        精确章节
language              en 或 zh
name_mode             preferred/general-systematic/retained/common/parse
direction             structure-to-name/name-to-structure/both
scope                 适用结构域
preconditions         可执行前置条件
operation             generate/filter/compare/construct/parse/validate
priority_after        本判据在比较链中的直接前驱
decision              可执行语义摘要
exceptions            例外规则 id
status                researched/implemented/verified/unsupported/not-applicable
tests                 正例、反例、边界、置换和往返用例 id
```

规则状态提升需要真实规范和公共行为证据：`researched -> implemented -> verified`。发现反例、错误源文或失效的公共路径时必须撤回/降级状态并记录原因，不能为保住旧完成声明维持错误状态。文档中存在但尚未实现的规则不能因没有测试而消失。

## 7. 英文第一阶段的模块边界

英文代码位于独立命名空间，建议使用以下边界：

```text
rules::en::iupac2013       规则记录、候选资格和比较链
language::en::ast          EnglishNameAst
language::en::morphology   词干、词缀、省略和拼接
language::en::parser       英文名称到 AST
language::en::realizer     AST 到规范英文名称
```

第一条端到端纵切选择无环饱和烃，但基础设施从第一天就必须支持：规则 id、来源章节、拒绝
候选原因、原子置换测试和名称往返。不得先写一个无法追踪的“最长链函数”，以后再补规则。

英文开发完成的含义是冻结的 Blue Book 版本中每条规范性规则均进入覆盖台账，并达到
`verified` 或经书面论证的 `not-applicable`；不能用“常见有机物大多可命名”代替全文覆盖。

## 8. 名称到结构不是生成方向的倒放

名称解析必须使用英文或中文自己的词法、语法和语义动作。生成器的比较规则可以帮助判断
解析出的名称是否为首选名，但不能替代解析语法。

解析结果分为：

- `unique`：唯一构造出通过验证的 `ChemicalGraphV1`；
- `ambiguous`：存在多个非同构合法解释；
- `invalid`：违反指定规则集的语法或语义；
- `unsupported`：名称涉及尚未实现的规则。

对受支持规则族，结构到名称再到结构必须图同构；名称到结构再到名称必须返回分类明确的
规范名称，并说明原名称是否等价、非首选或歧义。

## 9. 文档更新策略

规则集按权威、版本、勘误快照和语言固定，例如 `en-iupac-blue-book-2013-v3`。规范更新时：

1. 冻结旧规则集，保证已有结果可复现；
2. 建立新版规则集和章节差异台账；
3. 只复用有独立证据证明未改变的规则；
4. 对受影响规则重新运行正反例、置换、属性和双向测试；
5. 调用方显式选择版本，升级不得静默改变名称。

AI 可以快速实现变更，但任何新规则都必须先进入来源台账和差异测试。代码生成速度不能
成为省略规范判断的理由。



## 2026-10-24 首选回退的错误与资格语义（部分迁移）

P12.1/.3/.4 下，存在可用一般名不等于已选出PIN。默认图到首选名回退中的 `select_legacy_preferred_route` 使用现有NameDesignation请求资格，不能让早到的一般名截断后续首选构造。Unresolved、ResourceLimit、Internal不是普通未匹配，不能越过后被其他成功结果掩盖；主要P22/organic尝试及最终错误选择保留这些具体原因。

旧InvalidInput/Unsupported尚不能可靠表示适用域，片段Ambiguous还有临时策略；本次不据此声称全路由所有权、规范优先级或A04已完成。独立四碳二酸图及真实succinic一般名／butanedioic首选构造用于回归；错误生产器仅验证协议，不充当化学规范证据。证据见work/nomenclature-english-development/runs/20261024-route-failure-propagation。


## 2026-10-25 烃 AST 解释与可失败首选分析（部分迁移）

parse_hydrocarbon_name只构造并校验真实图，旧canonical_name字段保留输入拼写作兼容，不再宣称该字段证明PIN；analyze_hydrocarbon_name把preferred结果和supplied属性单独返回。公共V1/V2消费同一解释与资格证据，生成失败不能取消已确定结构；无资格的源拼写不能借规范化输出或NameKind获得许可。源饱和裸母体以及有限无取代不饱和链/单环可依据AST编号、真实键与语法独立判断General；完整规则域仍未实现。旧同位素/立体/phane首选母体合同显式调用parse_preferred_hydrocarbon_name，尚未完成其全语法首选性分离，不把这一兼容校验当成通用结构解析入口。
