# Repository instructions

This repository researches and implements bilingual systematic chemical nomenclature for
ChemSema. Read `README.md`, `docs/PROJECT_BRIEF.zh-CN.md`, `docs/SOURCES.md`,
`docs/ARCHITECTURE.md`, `docs/INTEGRATION_CONTEXT.zh-CN.md`, `docs/RULE_ENGINE_SPEC.zh-CN.md`,
and `docs/DEVELOPMENT_WORKFLOW.zh-CN.md` before changing code or research records.

## Current working discipline

- Do not treat any gate, audit script, coverage percentage, section count, generated ledger, or test
  count as the implementation goal.
- Do not treat an existing commit, existing helper API, existing test name, or an earlier
  "section completed" message as evidence that a rule section was read or implemented. Only a
  source-reviewed rule record plus executable behavior can support a completion claim.
- A rule is only implemented when it changes the real Rust naming kernel: graph-to-name,
  name-to-graph, rule selection, source-backed decision traces, priority handling, conflict
  resolution, or an exported rule API that is consumed by those paths.
- A generated rule fact table, checklist, audit record, fixture list, or documentation-only entry is
  not implementation.
- Tests may be written and run as sanity checks, but passing tests is not completion. Completion is
  the concrete source rule being represented in executable nomenclature behavior.
- Do not report "done" for a section, chapter, or book unless every normative statement that was
  read for that scope has been mapped either to executable code or to an explicit, source-backed
  unsupported limitation in the kernel.
- When the user asks to complete a chapter, every leaf section in that chapter must have:
  1. a direct source review note for the selected PDF/cache boundary;
  2. paraphrased rule atoms for every normative instruction, exception, priority, note, and example
     that affects implementation;
  3. code linkage to the real Rust engine path or exported rule API;
  4. section identifiers beside the code branches that implement or reject that behavior; and
  5. at least one reviewer-created sanity example unless the section is purely definitional or
     explicitly not applicable, in which case the reason must be recorded.
- If any leaf section lacks the five items above, report the chapter as incomplete and list the
  missing sections. Do not average this away with a percentage or a nearby implemented section.
- "Read" means the implementer personally inspected the section body during the current completion
  pass or there is a dated rule document saying exactly that. A machine extraction count, raw cache
  existence, grep output, or inherited test file is not reading.

## Reading source rules

- Read source sections directly. Do not use automated scripts to scan original rule text and count
  sentences as a substitute for human reading.
- Extraction tools may help locate files, pages, or code, but the rule text itself must be read and
  checked by the implementer before code is changed.
- "Review" means returning to the source section itself, checking the selected extraction boundary,
  heading, body text, tables, notes, and examples against the actual PDF or repaired source cache,
  and deciding whether the cache is correct enough to implement. Reviewing an audit result,
  generated ledger, grep hit, or test name is not source review.
- If extracted source text looks suspicious, incomplete, table-of-contents-like, OCR-corrupted, or
  inconsistent with nearby headings, repair or re-extract that source before implementing from it.
- If source extraction is wrong, fix the extracted source cache or create a clearly documented
  repaired-source note first, then update the rule documentation, then implement or correct the
  Rust kernel behavior. Do not leave a known extraction error as a future TODO when the current
  rule implementation depends on it.
- Record source section identifiers in code-facing decisions whenever a rule affects output.
- If two source statements conflict, preserve both citations and implement the higher-priority rule
  only after the conflict is made explicit in code or rule documentation.
- For repaired or suspicious source sections, the rule documentation must say whether the cache was
  accepted, repaired, or only used as a non-normative pointer to the PDF. Never implement from a
  section marked suspicious without making the implementation basis explicit.

## Source citations in code

- Every rule-bearing function, branch, condition, priority comparison, suffix/prefix construction,
  parser acceptance rule, parser rejection rule, graph mutation, graph validation, retained-name
  selection, and fallback/unsupported boundary should carry the relevant source section identifier
  near the code it controls.
- Use compact section comments such as `// P-13.1`, `// P-12.1`, or `// CCS 2017 1.2`; when several
  rules interact, list all relevant identifiers and explain the implemented priority in our own
  words.
- Do not paste long original prose into code comments. Quote only short official terms when needed,
  and otherwise paraphrase the implementation meaning.
- Code comments must describe why that code exists, what rule behavior it implements, and what
  source section was read. They must not claim completion, coverage, or gate status.
- If a function implements a family of rules, put a family-level comment on the function and
  narrower section comments on individual branches. A broad comment on the function does not excuse
  missing rule identifiers on branch-specific behavior.
- If the source text was suspicious or repaired before implementation, mention the reviewed source
  location in the associated rule documentation and keep the code comment limited to the final
  source section identifier and implementation meaning.
- Rule documentation must carry the same section identifiers used in code. The documentation and
  code should be mutually navigable: a reader seeing a code branch should know which rule section to
  inspect, and a reader seeing a rule record should know which engine path implements it.
- These citations are traceability aids, not gates. Do not turn comment presence into a completion
  metric or automated pass/fail target unless the user explicitly asks for that later.

## Rule implementation workflow

For each rule-sized unit:

1. Read the source section or paragraph.
2. State the chemical naming behavior in implementation terms.
3. Add or update the rule documentation with the source section identifier and our paraphrased
   implementation meaning.
4. Modify the existing Rust naming modules or engine path; do not build a disconnected shadow
   implementation.
5. Add section-number comments beside the concrete functions and branches that implement the rule.
6. If the rule affects output names, parsing, parent selection, suffix/prefix choice, locants,
   stereochemical descriptors, retained-name status, or priority, wire it into the public
   `ChemicalGraphV1` / `NameInput` path.
7. Add a small sanity check only when it helps protect the changed behavior.
8. Report the changed kernel behavior and cited source sections, not a gate result.

Cross-chapter rule dependencies are part of the same implementation unit. If a P-3 modifier acts on
a P-2 parent hydride, completion requires the P-2 parent construction/numbering, the P-3
modification, and the combined public graph-to-name and name-to-graph path. Do not waive a missing
join as belonging to the “owning chapter”, and do not count two disconnected helper APIs as the
combined rule. Keep any still-unsupported parent families explicit and narrower than the supported
join.

## Architecture commitments

- `ChemicalGraphV1` is the internal semantic medium. SMILES is an adapter/import/export format, not
  the canonical naming model.
- English IUPAC 2013 and Chinese CCS 2017 naming are separate rule systems. Do not mix their rule
  databases, priorities, spelling, punctuation, retained-name policies, or preferred-name semantics.
- English work must cite English source sections; Chinese work must cite Chinese source sections.
- Shared chemistry concepts may be reused at the graph level only when the rule systems agree.
- Prefer adding behavior to existing modules in `crates/chemsema-nomenclature/src/english/` or the
  public engine in `crates/chemsema-nomenclature/src/engine.rs`.

## Reporting discipline

- Be explicit about what code changed.
- Be explicit about what source section was read.
- Be explicit about what remains unsupported.
- Do not convert partial implementation into chapter/book completion language.
- Do not create a new audit or gate to prove progress unless the user explicitly asks for one.

## 英文开发与子代理执行规范（EN-EXEC-2，2026-10-26）

本节是当前调度、子代理、评估、额度和发布的唯一执行规范，取代旧的追加条款。完整英文 EN-PLAN-1 的60步/500点与化学验收标准不变，中文暂缓。阅读本仓库 `docs/DEVELOPMENT_WORKFLOW.zh-CN.md`、工作目录 `英文命名完整开发指南.md` 及 `progress.json`；只读取本包相关规范和证据，不每次重读全部历史。

### 开发方式

1. 主线负责架构、化学决策、实现、整合和最终验收。每次只推进一个里程碑、一个在做的共享能力工作包；允许为其必要依赖跨模块修改，不按整分子特例或章节数量扩展。
2. 工作包开始前确定结构域、公共路径、通用操作、独立目标、旧路径退役清单、结束条件和乐观/通常/保守有效工时。已有正确算法经相关证据核对后复用，不推倒重写。
3. 修改真实图事实、候选比较、映射计划、AST、生成或直接构图的正确层。解析不依赖重新生成字符串作为准入；首选性另行证明；共享层记录事实，不决定母体。
4. 已知错误成功、错误结构和丢失信息优先。新发现的域内阻塞纳入本包；其他问题进入既有待办，不顺着邻域无限扩张。超过通常估时1.5倍或连续两次尝试没有新证据，必须明确原因并重排、缩分工作包或触发定向审查，不能降低验收。
5. 禁止占位图、fixture标签、预存整分子答案、任意遍历/字典序兜底、删测试或抹除立体/电荷来制造成功。真实保留母体词表仍允许，但必须有真实结构、来源与适用条件。
6. 通用能力验收必须进入公共API，保留全部原子/连接角色，独立目标图不由待测解析器生成；选有判别力的组合、竞争和置换检查。跨家族适用的能力至少验证两个已有消费者；确实只有一个适用家族时说明规范原因，不为凑数量造例。
7. 一次改动先跑相关测试；共享协议/比较/渲染/解析改动再跑消费者回归。发布前执行必要集成与构建。源代码冻结后再验证；Cargo/native/发布命令执行中不改其输入，不让多代理争抢构建目录。相同代码和数据的检查可复用，不重复全量跑来增加记录。
8. 每包只保留一份简明交付记录和必要原始命令日志、失败、来源、目标及代码身份。原始证据不能删；不为每个小改动生成全仓哈希清单或重复长报告。身份必须能对应实际输入，保存后按文件字节计算哈希。

### 模型和子代理调用规范

主线默认 `gpt-6.1-sol` / medium / Standard；简单机械修改可low，复杂规则可high，不默认max/ultra。此为后续任务的选择规则，不宣称文档能切换当前对话模型或实际服务档位，不改全局配置。

| 角色 | 模型/推理 | 何时调用 | 权限与交付 |
| --- | --- | --- | --- |
| quota_monitor（保留） | gpt-6-luna / low | 每次经用户授权恢复实际开发时启动或复用；全过程常驻 | 唯一额度查询者，只读额度；到阈值通知，不写代码、不评分、不派生 |
| locator（可选） | gpt-6-luna / low；复杂检索可medium | 有明确范围、主线同时能做独立工作且预计节省时间时 | 只读指定源码/规范索引/日志；返回文件、符号和证据；不裁定化学、不扫全仓、不写新审计体系 |
| code_reviewer（可选） | gpt-6.1-sol / medium；高风险可high | 共享协议、候选优先级、语法歧义等实质改动冻结后，或两次无进展时；普通局部修复主线自查 | 只读指定差异与实际规范，给可复现缺陷、位置、严重性和修复建议；不评项目百分比、不做全60步复审 |
| rule_adviser（罕用） | gpt-6-astra / high | 主线读原文后仍有两种冲突解释，或一次Sol定向审查仍未解决影响多个家族的架构问题 | 只读一个明确争议，返回规则依据、取舍与可判别结构；不接管主线、不扩范围、不评进度 |
| progress_assessor（仅收尾） | gpt-6.1-sol / medium | **一次实际开发安全收尾时，且自上次评估有实质代码/验收变化时调用一次** | 只读冻结代码身份、已存结果、工作包/里程碑和估时；只写指定进度评估文件，核对成果、缺口、工期与误差，不做代码审查或补跑大测试 |

代码审查和进度评估是不同角色、不同交付，不能合并调用。开发过程中、每个小包结束时、每次提交后、用户仅查询进度时均不调用进度评估。纯文档整理或没有实质变化的重复收尾复用上次评估，并标明时间和版本。最终完成交付也是一次收尾。

默认只运行主线+额度监控。额外辅助槽位最多一个，locator、code_reviewer、rule_adviser、progress_assessor互斥，不为填满并发启动代理。辅助代理禁止再派生代理，禁止查询额度；主线是唯一代码写入者。只读代理不可偷偷启动验证/COM/数据库；要执行具体复现，由主线安排冻结与资源预算。

调用时提供精简上下文：目标、允许文件/规范页、代码身份、已知证据、明确问题、禁止事项、输出上限及结束条件。使用 `fork_turns="none"` 并明确本表模型/推理；同一未结束问题优先复用代理，避免复制长对话。返回后主线只复核具体发现和受影响路径，不再做一遍同等全量审查。

预算是上限不是定时任务：locator一次最多10分钟；Sol代码审查一次最多20分钟，修复后最多一次定向复核；Astra一次最多20分钟，每里程碑通常最多一次；收尾进度评估一次最多10分钟。超过预算则返回已核实结论与未查范围，不为得到完整报告反复续跑。主线按不超过60秒的等待片段检查状态；这些预算不能作为化学完成证据。

主线不用Fast/Ultrafast，不改全局速度设置。可指定Standard时辅助代理也选Standard；当前代理工具若仅提供priority，用户本次授权主线规划分工，本表限定的辅助调用可用该工具档位，但必须计入调用预算，不扩大为主线加速或无限并发。不声称低模型一定更省；两轮没有减少等待或返工时停用该可选角色。没有必要时不调用。

### 额度监控与安全收尾

额度监控的当前生效条件只维护在work的`额度监控规则.md`（绝对路径D:/Projects/work/nomenclature-english-development/额度监控规则.md）；主线和监控每次采用最新文件，不沿用旧阈值。用户直接修改该文档即可调整后续限制。

- 只有quota_monitor调用额度工具，授权开发开始先读一次，此后每30分钟一次。查询前重读额度监控规则；字段不可用报告未知，不当作零或密集重试。主线及其他代理禁止查询额度。
- quota_monitor在开发启动前预检额度规则，并在每次查询前重读最新文档；指标、阈值、比较方向和动作均取自该文档，不在目标、AGENTS、提示词或代码中另存当前阈值。用户写“提醒安全收尾”就表示触线后提醒并开始安全收尾，不能降格为只报数字，也不能用旧的关闭字段覆盖。若确有无法执行的冲突，监控子代理须在开发前直接向用户发起简短澄清（使用用户输入工具），同时通知主线暂缓新增工作；不得只私信主线后按自选解释继续。
- 达到提醒条件时，quota_monitor立即向主线发送“额度提醒／需用户可见”，附UTC及本机时间、窗口、已用/剩余、触发条件与动作。主线必须在下一条用户可见消息中明确播报，并向监控回执、在progress.json记录通知时间与已执行动作；子代理私信不算已经通知用户。监控60秒未收到回执时补发一次，不额外查询额度。触线信息未经用户确认前，主线最终回复必须保留提醒，不能只留在会折叠的开发播报里。
- 最新文档规定的动作是“提醒安全收尾”时，触线后主线立即执行：明确通知用户，停止新增实现、可选代码审查、采集和大型验证，保存本轮命令与工作树状态并形成精确续接点。用户明确要求停止时也执行同样流程。不得另设自动停止开关否决这条动作；安全收尾不等于强杀进程，仅等待/结束本轮拥有的命令。若用户明确只要求提醒，则按文档原意提醒，不擅自替换动作。工具不可继续或完整目标达成时也安全收尾。
- 有实质新成果且条件允许时，安全收尾调用一次有上限的progress_assessor，只消费现有证据；发现问题记入下一包，不因此重开本轮开发。额度不足或要求立即停止时跳过并记录，不为评估延长开发。
- 开发运行期间保留监控；主线安全停止后通知监控结束本轮，不自动恢复。纯文档/状态问答不启动新的监控轮次。

### 进度、估时和验收

主线每包更新 `progress.json` 的实际交付、仍缺、工作包状态、有效工时、预计剩余和代码身份，自动渲染 `进度报告.md`。这是执行记录，不冒充独立评估。60步完整验收、当前里程碑工作包完成比例、工程工时预测三者分开；不得把测试数量或2个准备步骤变成产品完成百分比。

工时包括实际分析/实现/必要验证/审核等待，额度暂停和用户等待另列；并行重叠不相加成日历时间。每包保留原估计与修订原因；从实际交付校准同类剩余包。未知范围必须列明并给估时到期点，不能无限报告null。收尾评估只核验变化、已交付和待做规模，给出有依据的区间/信心/下轮预计交付；无法估算时说明具体缺口，不凭印象填百分比或承诺日期。

`independent-progress/` 中已归档的原始评估保留不改；它们是当时的证据，不是当前调度规则。新收尾评估无需重读全部原始文件或重列全部60步，只复核受影响步骤及剩余任务分母。普通代码审查发现不会自动增加进度，只有真实实现和验收改变状态。

### 数据、发布与仓库保护

仅本机隐藏ChemDraw COM，唯一运行器为工作目录 `reference-runners/run-local-reference.ps1`，ChemSema准备结构。既有用户会话、不可用或前台干扰时记录参考缺失并继续独立内核；不接管用户会话、剪贴板或前台，不切换到其他执行环境。ChemRecords只读，完整结构含电荷/同位素/立体必须核对，外部名称不能自动证明PIN，工具不进入正式Rust命名运行时。

保留原HEAD、索引和用户已有工作，不整仓备份。实质批次验证后定期直接推送GitHub main，不为每个小修复推送，不新建发布分支，不强推。含私有参考PDF的本地祖先不得上传；从核验的干净公开历史构造快照，用现有安全发布脚本检查新增历史与文件。未修错误成功阻止相关代码发布；文档清理不能顺带发布脏工作树中的未验收代码。提交/推送不依赖收尾进度评估，也不等于化学验收。

### 构建缓存、调试符号与证据存储

1. `target`只存可重建的Cargo产物，不是成果档案。源码、Cargo.lock、构建命令/工具链、输入、退出结果、失败日志、代码/二进制身份才是验证证据，继续保存在既有work/runs位置；原始参考数据、规范提取、数据库导出也不得新放入target。历史混放内容迁出前须核对哈希和活跃引用，保留原证据，不因清理缓存丢失数据。
2. 日常dev/test使用工作区Cargo.toml的`debug=0`，关闭完整Rust调试信息；Windows链接器仍可能生成较小的基础PDB，不宣称PDB为零。Rust断言/panic仍记录发生处源码位置。不得为了节省空间关闭断言、溢出检查或减少必要测试。需要调用栈文件/行号时针对相关目标使用`--profile trace`（line-tables-only）；需要查看变量/类型时使用`--profile diagnostic`（完整符号）。这两类诊断目录放work/build-cache/diagnostic/<问题>，解决后只在必要时保留对应exe/PDB、源码身份和工具链记录，不归档整个target。
3. 同仓库、同工具链/目标/特征与profile的活跃命令复用一个主target，不每工作包复制依赖和缓存。外部manifest的profile不继承依赖仓库配置；探针迁移到共享target前须显式统一profile、更新活跃构建/调用脚本，并验证实际二进制哈希。不得改了构建目录却继续测旧探针。多命令仍顺序构建，不争抢缓存；不同平台/特征需要的独立缓存要注明用途。
4. 大型验证前及工作包交付时查看缓存体积。主target和本包活跃探针缓存合计20GiB为维护提示、40GiB为回收触发线，均为工程存储预算，与额度及化学验收无关。超线优先清理确认可重建的旧profile/已停用目标及过期增量缓存；没有可删的明确缓存时记录原因和下一次处理点，不靠删证据或少测过关。不在每次小改动后全量clean，避免反复重编译。
5. 清理前确认没有相关Cargo/rustc/链接器、测试或探针进程，核对绝对路径、用途及需要保留的故障二进制；先预览范围，再用限定profile/包的Cargo清理或精确路径操作。mtime、文件名哈希和大小只能帮助判断，不能单独证明文件无用。历史混放尚未迁出时禁止无参数cargo clean或整删target；不备份整个仓库，不移动到别处冒充空间回收。

### 文档维护规范

- README只写稳定的项目简介、能力目标、使用/构建入口和文档导航，不追加日期播报、测试数量、临时缺口、工期、额度读数或提交状态。
- 架构、图协议、产品合同、规范来源和开发流程按主题维护长期内容；设计变化改对应正文，不在末尾不断追加“本轮已完成”。
- 当前状态、工作包、剩余工时、阻塞及下一步只维护于work的progress.json、进度报告和当前开发计划；其他文档只链接，不复制动态值。
- 每次实质变更的简明播报写docs/DEVELOPMENT_LOG.zh-CN.md或其按月记录；本机环境/参考采集写work的开发记录。原始测试日志、失败、规范阅读证据和独立评估留在原目录，不冒充实时状态。
- 无有效内容的重复入口删除并修复引用；有价值的历史记录归档并标明日期和失效范围。不得把未确认历史事实改成当前合同，也不得借整理删除尚未解决的失败证据。
- 同一事实只有一个主要维护位置；文档搬迁检查相对链接及现有脚本引用。子代理规则与额度条件继续以本AGENTS为准。`tools/promote_next_200.py`、`tools/promote_en006_hundred.py`等历史章节晋级/播报脚本已退出当前工作流，不得运行来改写README、状态或已归档文档；原脚本仅作历史资产。

### 规范优先级及恢复入口

用户最新明确指令优先。本节在仓库及work两份AGENTS保持一致，其他指南只引用，不追加第二套阈值/模型/评估规则。规则正文和化学合同不因调度优化而削弱。恢复时先读取当前状态与本包已有证据，按progress.json与当前开发计划接续；不重复已经验收的准备工作，不从历史宏任务或旧启动脚本恢复。文档或状态问答不构成恢复开发授权。 历史runs中的record_*/finalize_*/synchronize_*及独立评估生成脚本只作历史证据，不直接重跑以覆盖当前schema_version=3状态；复用算法前核对其输入和写入范围。
