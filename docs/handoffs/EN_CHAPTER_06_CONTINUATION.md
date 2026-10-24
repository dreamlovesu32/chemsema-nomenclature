# 英文第六章续作交接

更新时间：2026-08-11

基线分支：`main`

基线提交：`03dd3fc4`（开始本轮 GraphV2 协调前）

## 0. 2026-08-11 当前目标覆盖与第一章进度

用户已明确把当前目标从“只续作第六章”扩展为：先从英文 Blue Book
第一章到第六章逐页人工阅读 PDF，沉淀成可独立复核的 Markdown 和 GraphV2
例子，同时复核真实 Rust 公开双向路径、修正规范错误，并以规范文档为依据
评估和重构架构；不增加范围外新功能，严格禁止名称或分子特例。

当前稳定提交为 `55952908`；PDF p. 153 已目视读取一次但尚未形成页面实现提交。
早期 P-10 至 P-13 提交仍保留在历史中；
最近的逐页闭合提交为：

- `a77c7188`：闭合 P-15.5 当前轮逐页复核；
- `d7d68f00`：闭合 P-15.6 当前轮逐页复核；
- `3533e44f`：复核 PDF p. 118 的 P-16 开篇和标点规则；
- `fb122c00`：复核 PDF p. 119 的冒号、分号、连字符和空格开篇；
- `7d04ae2b`：复核 PDF p. 120 的空格规则和乘法前缀开篇；
- `5ef29999`：复核 PDF p. 121 的基本乘法组件和括号开篇；
- `d2eaebb7`：复核 PDF p. 122 的括号组件和复杂乘法前缀开篇；
- `ca18b519`：复核 PDF p. 123 的复杂乘法与消歧前缀；
- `147fcb4f`：复核 PDF p. 124 的剩余消歧前缀和环集合数词；
- `c17ded2f`：补齐 PDF p. 124 的 P-16.3.6 结构/基本片段；
- `3f7c8195`：复核 PDF p. 125 的 `mono`、`sesqui`、enclosing marks 开篇和
  P-16.5.1.1 前六个结构例子；
- `98bfd34e`：复核 PDF p. 126 的 P-16.5.1.1 结尾、P-16.5.1.2 和
  P-16.5.1.3.1 开篇；
- `0a3a2218`：复核 PDF p. 127 的 P-16.5.1.3.1 结尾和 P-16.5.1.3.2
  开篇；
- `4d45aac4`：复核 PDF p. 128 的 P-16.5.1.3.2 结尾、P-16.5.1.4-.7
  和 P-16.5.1.8 开篇；
- `5979a67b`：复核 PDF p. 129 的 P-16.5.1.8-.12、P-16.5.2.1 和
  P-16.5.2.2 开篇，并把 P-16.5.2 从错误的 Verified 降为 partial；
- `62b38fc8`：复核 PDF p. 130 的 P-16.5.2.2-.6、P-16.5.3 和
  P-16.5.4/Fig. 1.3 开篇，并把 P-16.5.3-.4 从错误的 Verified 降为 partial；
- `c7172f9b`：一次性目视复核并转录 PDF p. 131 的 P-16.5.4.1-.1.5，
  恢复十个新结构并复用一个 added-H 结构；
- `436ecfdc`：恢复 p. 131 的 P-24 trispiro、三 E 双环和两个真实 P-69
  multicenter GraphV2；
- `c2e5b1e7`：按 P-44.1.2.1 图恢复 phane-silane，并精确定位 P-93.5.2.3
  cumulene-axis E/Z 的 core GraphV2 类型缺口；
- `533e4823`：闭合 PDF p. 132 的 P-16.5.4.1.5 和 P-16.6.1-.4，新增六个
  core-valid 图，并把四条斜体规则从错误的 Verified 降为 partial；
- `155253bc`：闭合 PDF p. 133 的 P-16.7.1 和 P-16.7.2(a)-(b)，新增十五个
  molecular entities 与两个 fragments，并把两条元音规则降为 partial；
- `6f9a8957`：闭合 PDF p. 134 的 P-16.7.2(c)-(g)、P-16.8.1-.2 和
  P-16.9/P-16.9.1 开篇，新增十份 GraphV2，纠正通用 nitrido 两位点图操作，
  并把 P-16.8.1-.2、P-16.9.1 从错误的 Verified 降为 partial；
- `a3e1fb93`：闭合 PDF p. 135 的 P-16.9.1 例子并转录 P-16.9.2 开篇，
  新增九份 core-valid GraphV2，把 P-16.9.2 从错误的 Verified 降为 partial；
- `ad7d16e3`：闭合 PDF p. 136 的 P-16.9.2 与 P-16.9.3，新增七份
  core-valid GraphV2，通用修正 nitrogen locant 中 prime/superscript 的顺序，
  并删除一个会覆盖规范 PIN 的错误重复 P-66 记录；
- `9a9ce525`：闭合 PDF p. 137 的 P-16.9.3 剩余例子与 P-16.9.4，新增十份
  并复用两份 core-valid GraphV2，把 prime ownership 显式建模为 nitrogen-symbol
  或 parent-position target，并把 P-16.9.4 从错误 Verified 降为 partial。
- `447cb551`：闭合 PDF p. 138 的 P-16.9.5 和 P-16.9.6 开篇，新增五份
  core-valid GraphV2，把 P-16.9.5-.6 从错误 Verified 降为 partial，并按
  印刷原文将 cyclopenta-bis(oxathiine) 第二稠合边界从 `1,5-b′`
  纠正为 `5,1-b′`。
- `d0a02383`：闭合 PDF p. 139 的 Chapter P-2 首页、P-20 和 P-21.1.1.1 开篇，
  新增二十三份并复用七份 core-valid GraphV2，把 P-20/P-21.1.1 从错误
  Verified 降为 partial，并以单核父氢化物图语义修正 P-21 与 P-68 的类别优先级。
- `985ac5f7`：闭合 PDF p. 140 的 Table 2.1、铝/铟排除说明、一般 `ane`
  段落和 P-21.1.1.2 开篇；新增十八份 core-valid GraphV2，并把既有 P-31
  部分饱和 mancude 保留名表以优选名解析加图同构的通用方式接入公开双向路径，
  没有增加 `indane` 名称分支。
- `f138529b`：闭合 PDF p. 141 的 P-21.1.1.2 和 P-21.1.2，并开启
  P-21.2.1；新增六份非标准键合数单核氢化物及 heptane/icosane 共八份
  core-valid GraphV2。P-21.1.1/.2 经源文与公共双向路径复核后闭合；P-21.2.1
  因续至 p. 142 从过早的 Verified 降为 partial。
- `5f18a839`：闭合 PDF p. 142 的 P-21.2.1 和 P-21.2.2，并开启
  P-21.2.3.1；新增十二份 core-valid GraphV2。P-21.2.1/.2 闭合，P-21.2.3
  因续至 p. 143 且氮链到胺的真实图路径错误而从 Verified 降为 partial；P-21
  完整直链的类别优先级已在公共正反两向对称提前，没有名称分支。
- `ca985351`、`ae09d235`、`57c0eb54`：依次闭合 PDF pp. 143-145 的
  P-21 收尾、饱和单环烃、annulene 与保留烃母体；
- `d84f01e6`、`4e826735`、`7de840a0`：依次复核 PDF pp. 146-148，闭合
  P-22.2.1 两张保留杂单环表，以同一语义记录统一保留名、PIN 和共享图，并开启
  P-22.2.2；没有名称或分子特例。
- `ff54ae59`：复核 PDF p. 149 的 Hantzsch-Widman 前缀表、词干表、三个印刷
  结构和相同杂原子倍数规则；既有通用内核与公开双向路径通过，无生产代码改动。
- `90786d3c`：复核 PDF p. 150 的异种杂原子引用/编号规则与 indicated-H 开篇；
  六个正例和五个印刷负例均由通用图规则执行，无生产代码改动。
- `7eb0910b`：复核 PDF p. 151 的 indicated-H 例子和小环双词干选择；九个新图
  由既有通用语法生成并通过公开双向路径，无生产代码改动。
- `3be3b9c5`：复核 PDF p. 152 的小环收尾和六元环 A/B/C 词干选择；八个新图
  由最低优先级杂原子的通用图规则执行，无生产代码改动。

新的固定工作流见 `docs/PDF_TO_MARKDOWN_AND_KERNEL_REVIEW.md`。第一章逐页账本为
`rules/en/iupac-blue-book-2013-v3/sections/P-01/P-01.page-review.md`。当前已经
逐页目视复核 PDF pp. 48-153；不要重读 p. 131-153。下一步不是再看 PDF，
而是落实下述 p. 153 内容并提交；完成后下一页才是 PDF p. 154。
均已入 Markdown。p. 140 的
Table 2.1 二十五个单核父氢化物已经逐项核对真实公共路径；十六个新表中图、
`aluminane`/`indane` 两个对照图和九个复用图均已嵌入。`carbane` 与 `alane`
保持拒绝；`indane` 现在通过整张 P-31 保留名表的通用映射双向执行，不能退化为
精确名字特例。到 p. 140 结束时 P-21.1.1 仍为 partial/source-incomplete，因为保留名状态续至 p. 141。
p. 141 已闭合该状态：P-21.1.1 和 P-21.1.2 现为 source-complete/implemented。
六个 λ 结构、heptane 与 icosane 均经核心真实 GraphV2 类型验证；保留名只复用
同一结构。`λ⁵-arsane` 已补入公共回归，五个不推荐传统名均保持拒绝，`eicosane`
只作为 Beilstein/CAS index spelling 记录并被 IUPAC 公共路径拒绝。聚焦回归通过；
旧 P-21.2.1 组合测试因其中 9999 碳压力断言两次超过 304 秒，不能报为通过，且
两个超时包装器遗留的精确测试进程树已终止。该压力边界已与本页例子拆成测试入口，
没有改生产功能。

p. 142 的 tricosane、heptacontane、五个同核杂原子链和五个异核链均按印刷公式
直接构图并通过核心真实 GraphV2 校验，不使用 PubChem。公共探针发现后章节会把
P-21 的 pentaphosphane、tetrastannoxane、hydrazine 等重标类别；修复方式是让完整
P-21 acyclic grammar 在正反两向统一先于 cross-reference routes，未列任何名字。
修复后 en014 P-21 五个测试整文件约 33 秒通过，p. 141/142 四个聚焦烷烃约 5 秒
通过，`cargo check --workspace` 通过。唯一明确未闭合正例为 `N-silylsilanamine`：
旧 P-62.2.2 exact representative inverse 构造 N-Si-Si，而印刷图是 Si-N-Si；正确图
正向 unsupported。禁止添加 exact-name graph，后续须把 P-62 重构为 parent/substituent
fragments + mapped N join，并让正反共享。P-21.2.3 也仍续至 p. 143。

为裁决
`phenylphosphononitridic acid` 的结构歧义，还定点复核了 PDF p. 697 的印刷公式；
该结论也已同步写入 P-67 Markdown，不需要重读。为恢复
`naphtho[2′,1′:2,3]-5α-androstane` 的真实图，另定点复核了 PDF p. 976；
该页也已沉淀到 fixture 及 P-16.9.5 Markdown，不需要重读。

P-16 当前轮的关键结论：

- P-16.0、P-16.1、P-16.2.1、P-16.2.3-.5、P-16.3.1-.4 均已按真实
  生产调用关系降为 `PartiallyImplemented`；P-16.2.2 是目前少数仍有
  两类印刷家族真实公开双向路径的叶子。
- 已删除“名称含连字符就引用 P-16.2.4”“任何名称都引用 P-16.2.5”以及
  酸名反向路径并未执行空格语义却宣称双向覆盖的假证据。
- P-16.2.5 的同一结构多名称只保存一份 GraphV2；PDF p. 120 的七个不同
  结构均已由核心真实类型反序列化和校验。
- P-16.3 的 `SpaceContext`、`MultipliedComponent`、`requires_parentheses`
  等 helper 都接收调用者预先给出的语义分类；它们不是从图或名称推导
  规范类别的通用分类器，因此不能标记整节已实现。
- `molecular-fragment` profile 要求一个 count=1 的开放价片段。`di(...)`、
  `tetra(...)` 描述的是把同一片段重复应用到尚未给出的母体上的语法/图操作，
  不能伪装为 GraphV2 `components.count`。PDF p. 121 的八个可定义结构例子
  保存为精确 base fragment + `freeValences`，倍率保留在名称语法中；其余
  suffix、replacement 和 modifier 例子已逐项嵌入 Markdown，但因缺少母体或
  attachment positions 不指定唯一图，禁止发明 fixture。
- PDF pp. 122-123 又增加 26 个经核心真实类型校验的完整实体/离子/基本片段
  fixture；重复倍率仍保留在语法层。复杂 `8,8′-oxydi(spiro[4.5]decane)`、
  `[4-²H]benzoyl` 和 D-fructofuranose phosphate 分别保存了完整拓扑、显式氘
  同位素/酰基自由价和四面体立体信息。P-16.3.5 已闭合当前轮，P-16.3.6
  正文随后在 p. 124 闭合。
- P-16.3.6 已闭合当前轮正文和 p. 124 fixture：三个完整
  azo/sulfonyl/sulfinyl 例子、replacement/fusion 组件及 diazenyl/disulfanyl/
  dihydrogen phosphate 共十一份新增 GraphV2 均经核心真实类型校验；仅缺母体的
  `diazonium` suffix 保留为语法而不发明图。P-16.4.1 两个印刷 PIN 均有真实公开 family 路径；quaterpyridine
  GraphV2 已从该路径恢复并由核心校验，但有限 family record 与数词 helper
  仍不构成一般 ring-assembly 识别，因此本节保持 partial。
- P-16.4.2、P-16.4.3 和 P-16.5.1 已从错误的 `Verified` 降为 partial：
  `mono_prefix` 由调用者预先提供“恰有一个 characteristic group 被修改”的
  结论，`validate_numerical_term("sesqui", ...)` 没有生产调用者，enclosure
  helper 也由调用者预先给出语义 context 或“无歧义”布尔值。它们都不是从
  GraphV2/名称候选空间作出的通用规范决策。
- PDF p. 125 的九个不同结构或基本片段均已保存为 GraphV2 并经核心真实类型
  校验；`oxydi(tetradecane-14,1-diyl)` 使用单个 `molecular-fragment` 和两个
  `freeValences`，没有把前缀倍率伪装成离散组分数。任何括号名称一律引用
  P-16.3.4 的错误通用 trace 已删除；P-16.5.1 的广义 trace 暂保留并明确标作
  partial，等待后续页给出完整语义边界。
- PDF p. 126 的七个新增结构和一份复用结构均已通过核心 GraphV2 校验。
  `SeparateLocantDomains` 与 `LaterParentHydrideSubstituent` 仍只有测试调用，
  不能从括号字符反推语义；因此“任何含圆括号名称都引用 P-14.5.2/P-16.5.1”
  的剩余假 trace 已完整删除。
- 公开 P-62.2.2 对 `N-(furan-2-yl)-1H-pyrrol-2-amine` 返回的是错误的十原子
  representative aromatic chain，而非 PDF 印刷的两个五元杂环经 `NH` 相连图。
  正确印刷图已存 fixture；内核错误不得再加 exact-name graph map，后续应以通用
  substituent fragment + mapped join 取代 `p62_2_2_source_graph(name, size)` 这一整类
  伪图构造器。
- p. 126 聚焦 P-16.5.1 测试、相关 P-16.4.2 公开测试和 `cargo check --workspace`
  通过。整个 `en026_public_api_p14_p16_writing_twenty` 仍有四个既有失败：
  P-16.7.1 醇 canonicalization、P-16.7.2 逆向 trace、P-14.5.3 和 P-14.5.4
  正向 trace；不得把该测试文件报告为通过，也不能用这些旧断言替代逐页证据。
- PDF p. 127 的十一张结构均已按印刷名恢复、与公式/绘图核对并通过核心
  GraphV2 校验。公开探针只有 `methyl(phenyl)phosphinic acid` 双向成功，且其
  公开图已与印刷图断言同构；其余十个 PIN 均明确 unsupported，未增加特例。
- P-16.5.1.3.1-.2 说明 enclosure 只能在候选已知最终引用顺序、compound/locanted
  属性、母体可取代位置以及取代后母体是否仍合法之后渲染。现有两个 enum helper
  只接收调用者标签且无生产调用者，是未来通用 candidate/graph-operation pipeline
  的输入接口草图，不是规则实现。
- PDF p. 128 的十个新增和两个复用 GraphV2 均经核心校验。公开图对照中，
  `N-ethyl-N-propylbutan-1-amine`、bicyclo、phane、fullerene 与 `(2E)-but-2-ene`
  匹配印刷图；`N-(2-chloroethyl)propan-1-amine` 再次命中错误 P-62 representative
  chain；`(13C)methane` 则由 high-order exact macro 返回 isotope=null 的普通甲烷。
  正确 fixture 明确存为 isotope=13。
- 不得为上述两个错误名称增加分支。P-62 应整体改为 substituent fragments + mapped
  joins；P-80--P-93 的 `exact_fixture_graph` 目前为大量无关名称生成 methane
  placeholder，应整体迁移到 descriptor grammar + 真实图操作，而不是逐函数改 atom。
- P-16.5.1.4-.7 对应的四个 enclosure context enum 均无生产调用者；它们只返回
  圆括号，不会识别 parent-hydride boundary、amine pseudo-parent、compound locant、
  added-H、stereo 或 isotope 语义。
- PDF p. 129 已闭合 P-16.5.1 当前轮正文。新增七个 P-16.5.1 和五个
  P-16.5.2 GraphV2 均经核心真实类型校验；`disilylmethyl` 和 bipyridyl 使用
  `molecular-fragment` 自由价，而 multiplier 保持在语法层。
- P-16.5.1.12 的 biphenyl radical dianion 只规定整体 2− 电荷和两个 radical
  electrons，并未指定原子局域化。核心 GraphV2 目前只有 atom-local
  `formalCharge`/`radical`，不得任意选择两个碳伪造 fixture；后续一般架构需要
  molecule-level electronic state，并与可选局域化表达分离。
- P-16.5.2 已从错误的 Verified 降为 partial。现有 square-bracket context helper
  由调用者预选融合、桥环、螺环、ring assembly 或 component-locant 语义且无生产
  调用者；公开 decision layer 仍以“名称含方括号”泛化引用整节，不能作为规范证据。
  应在读完 p. 130 后由各真实 family parser/renderer 产生语义决策，禁止列出印刷名
  作为分支。
- p. 129 的复杂
  `6,7-(epiprop[1]en[1]yl[3]ylidene)benzo[a]cyclohepta[e][8]annulene`
  无 OPSIN/PubChem 命中；p. 130 只有另一例名称，未给该图，故其结构等待所引
  P-25.4.3.4.2 的局部图式核对，不得猜图。
- PDF p. 130 新增十一份 GraphV2 并复用两份既有结构；Fig. 1.3 的 a-d
  保存为一个自由价片段，e 保存为两个自由价片段，f 才是完整分子。全部通过
  核心真实 GraphV2 校验，不能把 a-e 错存成完整分子或把 nesting multiplier
  存进 `components.count`。
- P-16.5.3-.4 已降为 partial：现有 helpers 仅对 caller-supplied context/depth/role
  循环包 delimiter，无生产调用者，也不会构建 Fig. 1.3 的 substituent tree、识别
  integral parent marks 或推导 attachment points。后续架构应让 grammar AST 保存
  组件层级和语义角色，再由同一树正向渲染、反向解析；禁止扫描字符后补引用。
- p. 130 公开图探针确认 `4-[(hydroxyselanyl)methyl]benzoic acid` 双向同构；
  `5H-pyrido[2,3-d][1,2]oxazine` 逆向 unsupported，正向给出另一系统名；
  P-16.5.3 的 printed PIN 双向 unsupported。包含 C70 和 Fig. 1.3 完整图的组合探针
  超过 120 秒，记为未决性能/覆盖边界，不得记作成功或普通 unsupported。
- p. 131 已 core-validate 的十个新结构为 diglycine 双名、methanesulfonic-acid
  纠错查询图、biphenyl didecanoic acid、dibenzofuranyl acetamide、bicyclo alcohol、
  phosphabicyclo phenoxazine、¹³C-dimethylbenzene、³⁴S-trisulfanyl acid、
  ¹⁴C-aminomethyl cyclopentanol 和 quinapril；另复用 p. 118 的 added-H ethanone。
- p. 131 源文本明确保留两处问题：印刷 `methanesufonic` 少 `l`，结构查询使用
  chemically corrected `methanesulfonic`；长 quinapril 例前段印 `(1S)`，同页
  P-16.5.4.1.5/Stage 1 使用实际立体中心 `(2S)`，fixture 采用后者与 PubChem CID
  54892 的同构结构，不能静默抹去该冲突。
- p. 131 的 P-24 trispiro、phane silane、三 E 双环和两个 P-69 配合物均已恢复；
  P-69 fixture 保留 distinct multicenter interactions。唯一未落图是
  `[1(44)E,2S,26R]-bicyclo[24.20.1]...`：P-93.5.2.3 p. 932 已直接复核，拓扑为
  `44=C45=C46=C1` cumulene axis，另有 2S/26R。core typed extended stereo 没有
  cumulene-axis E/Z（不能拿 double-bond opposite、trans 或 ax-R 冒充）。本轮禁止
  feature expansion，故删除失败草稿并继续 p. 132；未来若允许一般 schema refactor，
  添加 axis E/Z 后即可按已记录 carriers/CIP 信息生成，无需重读 PDF。
- p. 132 新增 selenophenoselenophene、ortho-xylene、triethylamine、O-ethyl
  hexaneselenoate、1H-azepine 和 quinolin-2(1H)-one 六个 GraphV2；均 core-valid。
  前五个真实公开双向图同构；quinolinone 逆向虽返回同名但图不相似，正向 unsupported。
- P-16.6.1-.4 全部降为 partial。`fusion_site_letter`、element locant、indicated-H
  和 descriptor-style helpers 均无生产调用者；更根本的是公开 `NamingResult.name`
  只有 plain String，不能携带 italic spans。未来一般 grammar/name AST 应保存 styled
  runs 并由公开正反路径共同消费，不能靠最终字符串或有限 descriptor classifier 猜样式。
- p. 133 的六类 mandatory elision 与 P-16.7.2 前两类 protected junction 已完整
  转录；错误拼写只作同图负例，不复制 fixture。十五个实体及 sulfanyl/
  tetrasilaudecan-11-yl 两个自由价片段均 core-valid。
- P-16.7.1-.2 已降为 partial。`join_vowel_junction`/inverse 没有生产调用者，要求
  caller 先切好 morphemes 并选择 `VowelJunction`；它们不能从 graph/name AST 推导
  parent ending、Hantzsch-Widman `a` prefix、replacement infix、fusion component 或
  protected context。P-16.7.2 的七类保护语境现已 source-complete，但真实公开规则
  仍为 partial。
- p. 134 的十份新 GraphV2 加上复用的 `naphtho[1,2-a]azulene` 共覆盖十一种
  不同结构，均经 ChemSema 核心真实类型校验；`chloroamino`、`aminooxy` 是带一个
  `freeValence` 的 molecular fragments，负拼写不复制图。
- P-16.8.1-.2 已从 Verified 降为 partial。四个印刷正例都能真实公开双向同构，
  但 `functional_replacement_junction` 与 `polyunsaturated_junction` 及其 inverse
  只有测试调用；公开 trace 仍在最终字符串上匹配固定 substring，不能证明通用
  morpheme rule 被公开路径消费。后续架构应让 root/replacement/unsaturation ending
  成为 grammar/name AST 节点，再由渲染和解析共享。
- `phenylphosphononitridic acid` 的公开探针首次暴露旧 P-67 图错误：内核曾生成
  `C6H5-P(O)(≡N)(OH)`，而 p. 697 明确印 `C6H5-P(≡N)(OH)`。现已把 nitrido 一般化为
  `=O + -OH -> ≡N` 两位点图操作，逆向同时恢复 oxo/hydroxy；不含名称或分子分支，
  四个 p. 134 P-16.8 正例现均公开双向图同构。
- P-16.9 总则已落独立 Markdown：prime 紧随 locant/symbol，不斜体；可接在上标
  阿拉伯母体位次之后；超过三个时三枚一组。P-16.9.1 只在 p. 134 开篇，继续
  p. 135，故已先从 Verified 降为 partial。该族进一步证明 public name AST 必须
  表达 italic symbol、superscript digits、roman primes 与组间空格，plain String
  不能保存全部语义。
- p. 135 的五个 P-16.9.1 和四个 P-16.9.2 不同结构均 core-valid。
  `pentanehydrazide`、`hexanimidamide`、`butanehydrazonohydrazide` 与
  `N¹,N⁵-dimethylpentanediamide` 能和 PDF fixture 真实公开双向同构；完全取代的
  butanehydrazide 及三个带 superscript-N locant 的 PIN unsupported，禁止添加名称
  分支。P-16.9.1 已 source-complete 但 helper 只有测试调用，仍为 partial；
  P-16.9.2 继续 p. 136。
- `benzenecarbohydrazonamide` 的既有 aromatic-bond 记录能内部同名回环，但与
  PDF/OPSIN Kekule fixture 在 core 当前 `explicit-aromatic-bonds` 身份契约下不相似，
  且 Kekule 图正向 unsupported。这是 aromatic normalization/identity 架构边界，
  不能用 exact-name graph map 掩盖。
- p. 136 的 P-16.9.2 两个和 P-16.9.3 五个不同结构均 core-valid。
  `1,3-diimidodicarbonic acid`、三个 ethane hydrazonamide/hydrazide 与环己烷
  dicarboximidamide 公开图同构；superscript-S 的 dithio acid 和 superscript-N
  geminal diamine unsupported，未添加 alias。
- p. 136 首先暴露旧 `NitrogenLocant` 对 `N′³`、`N′′′¹` 顺序的错误假设；p. 137
  随后又给出合法 `N¹′`，最终模型因此不是硬编码单一顺序，而是显式 prime target。
  helper 仍只有测试 caller，故 P-16.9.3 保持 partial，不能因修正 helper 就宣称
  公开规则完成。
- P-66 amidine record table 曾对同一环己烷图保存两条 PIN，较早错误记录把
  `N¹,N′¹` 反排为 `N′¹,N¹` 并覆盖后面的规范记录。错误重复项已删除；现有一般
  family record 公开双向输出 p. 136 印刷顺序，并有持久回归。没有新增名称分支。
- p. 137 的 P-16.9.3 五个与 P-16.9.4 七个不同结构均 core-valid，其中 spiro
  cyclohexane/indene 与 biphenyl 复用既有 fixture。P-16.9.4 三个语义域为
  multiplicative units、spiro polycycles、ring assemblies；fused ring letter locant
  的 prime 位于数字后、字母前。helper/inverse 仍只有测试 caller，故降为 partial。
- p. 137 证明 `N′³` 和 `N¹′` 都可能规范：前者 prime 修饰 nitrogen symbol，后者
  prime 修饰 repeated parent-position locant。`NitrogenLocant` 现增加显式
  `NitrogenPrimeTarget`，同一 parser/renderer 往返两种顺序；这取代了只存数字和
  prime count 的丢语义模型，不是名称特例。
- p. 137 真实公开探针中，P-16.9.4 的 spirobi、bi(cyclopropane)、biphenyl、
  biindene 与 fixture 双向同构；nitrilotriethanol、dispiroter[naphthalene]
  unsupported；cyclohexane/indene spiro 受 aromatic-vs-Kekule identity 边界影响。
  P-16.9.3 前三个 superscript-heavy PIN unsupported，两个芳香例走既有 aromatic
  records 但与 PDF Kekule fixture 不相似；均未增加 exact map。
- p. 138 的 P-16.9.5 五个结构均已通过核心 GraphV2 真实类型校验。
  两个 OPSIN 可恢复的普通稠合图与公开图同构；三个普通稠合例和 fullerene
  例的公开名到图/图到名均可达。天然产物例在 OPSIN/PubChem 精确名查询失败后，
  依 p. 976 印刷图在 5α-androstane 2,3 位稠合萈环并保留六个四面体立体中心；
  其公开 P-10 路径仍明确 unsupported，未增加特例。
- P-16.9.5 的 context-label helper 只有测试 caller，且由 caller 预先选定语义域，
  故不是 fusion/fullerene/natural-product 公开路径实现。P-16.9.6 的
  `render_primes` 确有生产 locant caller，但规则正文延续至 p. 139，在读完前仍保持 partial。
- p. 138 明文把八个 prime 分组为 `′′′ ′′′ ′′`，取代早期 spiro 名中每四个
  prime 加空格的做法。同页另暴露已有 P-25 记录把印刷
  `cyclopenta[1,2-b:5,1-b′]bis([1,4]oxathiine)` 转录成 `1,5-b′`；
  已修正共享常量、公开回归和相关 P-25 Markdown，没有新增名称分支。
- p. 139 已确认是 Chapter P-2 首页，而非 P-16.9.6 续页。P-16.9.6 的源页已
  从错误 `138-139` 纠正为 `138`；规则虽 source-complete，但普通 locant renderer 与
  fullerene 家族仍重复实现长 prime 分组，且 chapter-wide trace 对无长 prime 的名称
  也无条件引用该节，故保持 partial。
- p. 139 的 P-20 十五个和 P-21.1.1 十五个印刷结构均已入图：新增十个
  P-20、十三个 P-21.1.1 fixture，复用七个 P-1 fixture，全部通过核心 GraphV2
  校验。复杂 spiro 例是按 dioxolane-2/1H-indene-1 共用节点组合得到，
  没有加入内核名称图表。
- P-20 已从 Verified 降为 partial：其真实公开行为分散在 acyclic、cyclic、
  Hantzsch-Widman、fused、spiro 和 retained 家族，无一个完整 P-20 分类器；联合
  三十结构的初始公开探针超过 120 秒，记为性能/覆盖边界而非成功。
- P-21.1.1 也已从 Verified 降为 partial：本页只到 systematic-names 开篇，
  Table 2.1 与 retained names 在 pp. 140-141，必须继续直接复核。当前公开引擎已先以
  `AcyclicParentFamily::Mononuclear` 及无自由价图语义确定 P-21 类别，再进入 P-68
  交叉引用；因此 `borane`/`silane` 不再误标 Preferred，Systematic 请求也不再把
  `phosphane` 替换成保留名 `phosphine`。这是图语义/语法优先级修正，不是名称特例。
- p. 139 定向 P-20、P-21.1.1 和 Group-13 单核类别回归以及 `cargo check --workspace`
  通过。全量 `english_p68_group13` 仍在 `boranyl` 的“首条 trace 必须 P-68.1”断言失败，
  因实际公开优先路径首先引用 P-67.1.4.2；全量 `english_p68_group14` 也在 method-two
  自由价前缀的同类首-trace 断言失败。两者名称回环本身正确，且不属于 p. 139
  单核父氢化物修正；不得将这两个文件报告为全通过。

核心仓库 `D:\Projects\chemsema` 当前存在大量与本任务无关的 GUI/engine 用户改动；
所有本任务临时 GraphV2 验证测试均已删除。继续工作时只能读取/临时验证核心
图类型，不得清理、提交或覆盖那些外部改动，也不得再声称核心工作区干净。

已确认并处理的关键问题：

- P-11 的公开命名入口原先只看元素集合，无法区分真实 C-Mg 键和断开的
  C/Mg 组分；现已改为图连接判定，并在真实公开入口消费。
- P-10、P-11、P-12.1 至 P-12.4、P-13.1、P-13.2 原先被规则表标成
  `Verified`，但多项 helper 只有测试调用或使用无关己烷 round-trip；现已
  引入 `PartiallyImplemented` 并据真实生产调用关系降级，不能再用孤立 helper
  或无关公开 round-trip 作为完成证据。
- P-12.3 表明 `retained` 是词汇来源，而 `preferred`、`preselected` 和
  general-only 是选择角色；书中存在 retained preselected，当前扁平
  `NameDesignation` 无法无损表达。这是后续通用候选架构重构的直接规范依据，
  暂不边读边仓促改公共类型。
- P-12.1/P-12.4 要求候选携带构造方法、选择角色、词汇来源、适用域、来源规则
  和排序依据，并由公开路径统一选择。当前 `preferred_method` 和
  `select_designated_name` 没有生产调用者。
- P-13.1 的 affix helper 只是已成形字符串拼接；P-13.2 的多数 replacement
  helper 也只有测试调用。`2H-thiopyran` 是 P-13.2 当前确认的真实公开双向例，
  但不能据此宣称整节实现。
- P-13.3.4 的三个取代基例子已用核心 GraphV2 `molecular-fragment` 与显式
  `freeValences` 表示；P-13.3.5 的加合物用 `discrete-composition` 表示。
  这直接证明完整分子、开放价片段和离散组成应共享核心图模型的不同 profile，
  而不是继续给 GraphV1 assumptions 或字符串 helper 打补丁。

P-10 至当前 P-13.3.5 批次累计 54 个 GraphV2 fixture，均已由核心仓库真实
`chemsema_chemical_graph::ChemicalGraphV2` 反序列化并通过 `validate()`；核心仓库
临时验证文件已删除且工作区保持干净。该结果只证明 fixture 合法，不证明命名规则完成。

P-13.2 仍待补齐的结构 fixture 包括 PDF pp. 54-55 的 fused hexaaza 体系、
borane cluster、`(4βH)-4-carbayohimban` 以及各 functional-replacement 前后图。
复杂结构按用户要求先用印刷系统名查询 PubChem 候选结构，再回到 PDF 图核对连接、
位次、氢、电荷和立体；PubChem 不决定名称或 PIN 状态。已查到
cyclopenta[cd]pentalene 的 PubChem CID 13484333 与 SMILES
`C1=CC2=CC=C3C2=C1C=C3`，尚未落 fixture。

当前窄验证状态：P-10/P-11/P-12/P-13 命中的证据测试通过，
`cargo check --workspace` 与 `git diff --check` 通过。全库 `cargo fmt --all -- --check`
会报告大量本轮之前已有的格式漂移；不要批量格式化无关文件。

## 1. 唯一目标

逐页、逐节、逐条阅读 IUPAC Blue Book 2013 第六章 P-60 至 P-69，把每一项会影响命名结果的规范落实到真实 Rust 命名内核、公开图到名称/名称到图路径、优先级决策和必要的数据模型中，同时完成与前五章的跨章连接。

完成的含义始终是“第六章全部规范内容均已落实或被源文支持地明确标为当前表示模型无法表达”，不是通过某个门禁、拥有规则文档、增加若干测试或达到章节计数。

## 2. 规范来源

- 唯一规范 PDF：`reference/normative/en/IUPAC_Blue_Book_2013_V3.pdf`
- 绝对路径：`D:\Projects\chemsema-nomenclature\reference\normative\en\IUPAC_Blue_Book_2013_V3.pdf`
- SHA-256：`F577437DA72309EE28B49D290A441BDD340E709225FD07794D7EFCFE5B593F74`
- 仓库提取稿：`rules/en/iupac-blue-book-2013-v3/sections/P-06/`
- P-67～P-69 直接复核账本：`rules/en/iupac-blue-book-2013-v3/sections/P-06/P-67-P-69.direct-review.md`

提取稿、规则原子、审计 JSON 和测试只能帮助定位，不能替代对 PDF 页面本身的人工阅读。发现提取错字、漏段、公式乱码或图例信息缺失时，先看 PDF 修复规则文档，再实现代码。

## 3. 每个规则的固定工作方式

1. 在 PDF 中人工查看该节正文、注、表、图、例以及前后承接句；不使用自动扫描结果代替阅读。
2. 对照对应的 `rules/en/iupac-blue-book-2013-v3/sections/P-06/P-*.md` 和 `.rule-atoms.md`；修正遗漏或误提取，并用自己的话记录完整语义与适用边界。
3. 找到当前公开命名路径中真正消费该决策的位置。仅新增分类器、常量表、审计记录或孤立 helper 不算实现。
4. 修改 Rust 内核，使规则能改变真实名称生成、名称解析、优先级选择、诊断或明确的 unsupported 结果。
5. 在规则分支附近写明精确节号及简短依据；必要时注明跨章依赖。
6. 增加最小但有区分力的例子，验证规则分支确实被公开路径激活。测试是回归证据，不是工作目标。
7. 同时检查反向路径。无法在 `ChemicalGraphV1` 表达的多中心、配位或 haptic 语义必须明确落到 V2 能力边界，不能静默近似。
8. 完成一个规则簇后提交；提交信息描述实际命名能力，不描述“通过门禁”。

代码媒介维持既定方案：`ChemicalGraphV1` 是常规共价结构的规范语义媒介，SMILES 只是适配输入；多中心、配位和 haptic 结构进入 Graph V2。英文规则不得与中文规则混库或共享语言特有排序。

### 3.1 PDF、Markdown 与结构例子的单向沉淀流程

第六章的最终规范载体是仓库 Markdown，不是反复读取 PDF。每个范围只在首次复核或现有
Markdown 仍有歧义时直接人工打开 PDF；一旦解决，必须在同一增量中把正文规则、注、表格、
例外和例子补入相应 `P-*.md` / `.rule-atoms.md`。以后实现优先读取已经复核的 Markdown，
不得为了重新获得同一上下文而反复渲染相同 PDF 页面。

每个印刷结构例子必须在 Markdown 中有可机器读取的 GraphV2 表示或指向仓库内 GraphV2
fixture 的稳定链接。图式简单且 PDF 已唯一确定时人工录入；复杂结构先用印刷系统名查询
PubChem 结构，再把结果规范化为 GraphV2，并人工对照 PDF 的连接、位次、氢、电荷和自由价。
PubChem 只帮助恢复结构，不替代 IUPAC PDF 对规则、名称和 preferred 状态的裁决。

ChemSema 核心仓库 `D:\Projects\chemsema` 已在提交 `e2864e8` 将权威
`chemsema-chemical-graph` V2 扩展为正式的 `molecular-fragment` profile，并增加身份相关的
结构化 `freeValences: [{atom, order}]`；`order` 为 `single`、`double` 或 `triple`，重复项不
折叠。校验、稳定排序、精确图同构和外部格式损失报告都消费该字段。规范示例为核心仓库
`fixtures/chemical-graph-v2/valid/propan-2-yl.json`。

核心 V2 的 `normalized()` 保留来源原子 id，只提供稳定传输顺序，不是规范分子标识符；
化学身份由 `is_isomorphic_to()` 比较。不同 SMILES 只有在导入器按声明的芳香性、已解析氢、
价态、电荷和立体语义完成归一后，才可能落到同构 V2。不得把 SMILES 文本或
`normalized()` JSON 的直接散列当作结构唯一键。

本仓库 `src/graph_v2.rs` 仍是早期同名副本，缺少核心 semantics、自由价、完整立体和损失
报告。它与核心使用相同 schema id，属于待关闭的 split-brain 边界：在核心提交能够作为
公开、固定版本的依赖之前，不得用跨仓库本地 path dependency 假装完成迁移；也不得继续把
新的第六章 GraphV2 例子只写进该旧模型。迁移时应直接消费核心 crate 并删除同名模型，而
不是再加兼容 wrapper。

## 4. 当前可确认的窄证据

以下只证明相应小范围回归，不证明 P-68、P-69 或第六章完成：

- P-67.1.2.3～P-67.1.2.4：mixed S/Se/Te direct replacement 已接入公开双向路径；等价 hydroxy 位点覆盖 `selenothiosilicic acid`、`selenodithiosilicic acid`，跨 oxo/hydroxy 角色由 `phosphonoselenothioic S-acid` / `Se-acid` 区分，反序和无 locant 歧义名被拒绝。Phosphoric acid 的 16 种 directed E-E'（E/E' = O/S/Se/Te）peroxo 单链子空间也已按真实链方向生成相应元素顺序 locant；规则 token 同步使用字母顺序 `selenotelluroperoxo`/`selenotelluroperoxy`，拒绝反序拼写。P-67.1.2.3.5 的相同 infix 倍增现已落实到两个和三个独立 O-O-H 链，公开双向生成 `phosphorodiperoxoic acid` / `phosphorotriperoxoic acid`。
- P-67.1.3.2：normal C1～C20 alkyl phosphate mono/di/triesters 已从印刷例表泛化到公开双向图路径，覆盖 group 排序、`di`/`tri` 与 residual `hydrogen`/`dihydrogen`。
- P-67.1.3.3：normal C1～C20 carboxylic acids 与 boric/phosphoric/sulfuric acid 的完全中性酸酐已按两个酸图生成；完整酸名排序及实际连接数导出的 `di`/`tri` 在公开双向路径生效，残留 OH 仍拒绝并转交 P-67.3.1。
- P-67.1.4.1.1：已直接复核 PDF pp. 704-708 并落实 method 顺序。`-P(O)(OH)2` 必须先命名为 method-1.1.1 保留前缀 `phosphono`，method 1.1.5 明确不得把它再生为 `dihydroxyphosphoryl`；公开正反路径现均执行该边界。其余从相应酸图执行的配体替换和羟基移除继续生成单价 phosphoryl 的非全氧 OH/SH/SeH/TeH 双配体子空间，以及 phosphoryl/phosphoroselenoyl/arsoryl/stiboryl 上相同或不同的 normal C1～C9999 alkoxy/alkylsulfanyl 对；逆向直接解析两个 P-14 配体词并只构造一个图，正向由真实链恢复碳数，不枚举高碳配体对。中心元素与双键硫属元素参与 base 识别，重复/异配体拼写及排序由真实链图导出。
- P-67.1.4.2：已直接复核 PDF pp. 708-709，并回读 pp. 296-300 的 P-29.1.2/P-29.2/P-29.3.1-.2、pp. 539-543 的 P-63.3.1/P-63.4.1-.2 及 p. 125 的 P-16.5.1.1；`-B(OH)2` 的保留预选前缀 `borono` 在公开正反路径优先于 `dihydroxyboranyl`。其余受支持的 amino/halogen/hydroxy/normal-alkyl/normal-alkoxy/hydroperoxy/normal-alkylperoxy/disulfanyl/oxo/chalcogen-hydride 配体按真实 borane/silane 图和自由价后缀组装；C-bound normal alkyl、O-bound normal alkoxy 与 O-O-bound normal alkylperoxy 均接到 P-14 当前 C1～C9999 数词域，`disulfanyl` 则保留真实 S-SH 支路。正向区分并完整消费 O-C、O-O-H、O-O-C、S-SH 拓扑；逆向只恢复输入中的 maximal alkyl/alkoxy/alkylperoxy 词，在至多四个位点内分配重复数后展开真实链，不枚举碳数域。`hydroperoxy` 与 `alkylperoxy` 作为 compound prefix 必须带括号，重复使用 `bis`/`tris`/`tetrakis`；单个 `disulfanyl` 不加括号，重复使用 `bis(disulfanyl)`，在 mixed ligand composition 中才括起。明确拒绝 `alkyldioxy`、遗漏括号、简单 peroxy `di`/`tri`、单个 `(disulfanyl)` 与 `didisulfanyl`。这些新增两硫属配体只接到直接复核的 B/Si 路线，未向共享 N/P/As/Sb 路线外推。
- P-67.1.4.4.2：已直接复核 PDF pp. 710-712；八种已复核 sulfur/bridge/terminal 模板不再局限于印刷 propanoic acid，而是接到 P-14 当前可表达的 normal C2～C9999 alkanoic-acid 链，末端 locant、完整母体名及 preferred/general 分支均由公开双向图路径导出。
- P-67.1.4.3.2：nitro/nitroso × amino/azanediyl/imino 的 2×3 载体空间已由真实氮图生成，`nitramido` 保留例外生效；`nitrosoazanediyl` 的两个单自由价与 `nitrosoimino` 的一个双自由价在公开双向路径中保持不同。
- P-67.1.4.3.3：已生成 nitro/nitroso × 三种简单 hydrazine 自由价/取代 profile：hydrazin-1-yl 的 N-1/N-2 取代，以及 hydrazin-1-ylidene 的 N-2 取代，共六个组合；定位与单/双自由价均由真实氮链图和公开双向路径保持。
- P-67.1.2.5.1：完整 mixed pseudohalide 衍生物已覆盖 P-67.1.5.2 明确排序的 azide～isotellurocyanate 七类；图中的最先出现类成为最终 class word，后续类保留为 acid-stem replacement infix，senior 位点乘数与 junior 连接均由真实图导出并走公开双向路径。
- P-67.1.2.6.1：同一 mononuclear center 上的 unsubstituted amide/hydrazide 完全 mixed derivative 已按 amide > hydrazide 生成；junior hydrazido 先由真实 partial-acid replacement 路径构成 `phosphorohydrazidic`/`phosphorodihydrazidic` stem，senior amide count 再形成最终 class word。Senior halide 或 pseudohalide 与一个或多个 unsubstituted amide/hydrazide 的 phosphoric-acid 三位点组合也复用 typed partial-acid operation；distinct pseudohalide pair 由 P-67.1.5.2 选择最终 class，junior pseudo 与 nitrogen infix 按裸词字母顺序组装。公开双向路径覆盖 `phosphorodiamidic chloride`、`phosphorohydrazidic dicyanide`、`phosphoroamidoisocyanidic cyanide` 等并拒绝反序 senior class。
- P-67.1.5.2：ordered attachment comparator 已开始消费到非印刷整名生成；normal C2～C20 polymethylene-linked 双 `P(=O)X2` 的六种异卤对、`P(=O)X2`/`P(=S|Se|Te)Y2` 的全部 F/Cl/Br/I 组合、双 oxo 中心上规范所列 azide～isotellurocyanate 七类的异 pseudohalide 对，以及 diamide 对 dihydrazide，均由 profile 选择主中心并组装 subordinate acyl prefix，走公开双向图路径。正向先从真实 P-to-P 单键碳路径导出链长、末端 locant 与 alkyl 载体名，再只生成该链长候选；azide/isocyanide 形式电荷和 amide/hydrazide 氮连接均保留在真实图中。
- P-67.1.6：normal C1～C20 `R-CH=N(O)OH` 已由共享 alkane roots 生成 preferred `alkylideneazinic acid` 与 general `aci-nitroalkane` 名；`R2N(O)-CH2-CN` 的两个 R 也已覆盖相同或不同的 normal C1～C20 alkyl 对，从同一真实 `N(+)-O(-)` 图导出 P-62.5 whole-molecule PIN 与 P-67.1.6 azinoyl general alternative，均走公开双向路径并拒绝对应 nitroryl 名。
- P-67.2.1：已把印刷的 tri-acid 价态模板泛化为按中心数生成的氧桥 phosphonic/phosphoric/sulfuric 高聚核酸；tetra/penta/hexa 示例均走公开双向图路径，64 中心仅是当前防分配上限。
- P-67.2.2：单点 thio/seleno/telluro/imido/amido 图置换已从有限母体继续到上述生成式高阶 phosphonic/phosphoric/sulfuric 链；正向按输入图中心数生成候选，逆向从名称恢复母体，均走公开双向路径并保留酸原子元素位次。二至八中心 parent 还分别在 oxo、chain-bridge、acid-OH 同角色内生成 homogeneous multisite replacement。三至八中心 generated phosphoric chain 的 mixed acid-site 路径现覆盖 thio/seleno/telluro 中一类、两类或全部三类的任意非空分布，并可选叠加 amido，直至用完全部 acid sites。链向先按 P-43.1/Table 4.3 的 acid suffix 资序 O > S > Se > Te 选择最高资序存续酸原子类别，再按 P-15.5.2 的 amido/seleno/telluro/thio 字母顺序 locant 元组破平局；每类有独立 locant 与乘数，每个 acid chalcogen 保留 element locant，acid word 按 acid-seniority 次序引用元素组。同一母体的 oxo/bridge same-role 与 cross-role 路径均已覆盖当前 imido/seleno/telluro/thio vocabulary 内两类至全部四类、到全部可用位点的分布，从名称 profile 与真实键角色双向恢复。
- P-67.2.3：完整同类 acid halide/pseudohalide 置换已接到上述三类高阶链，F/Cl/Br/I、N3、CN、NC、NCO/NCS/NCSe/NCTe 端基均按真实连接生成；乘数来自实际替换 OH 数并支持 `hepta-` 以上。恰有两个酸位点的 finite parent 及 phosphonic/sulfuric 高阶链生成全部 distinct class pair，覆盖到现有 64 中心上限。三位点以上、二至八中心的 parent 已生成任意非空二类分布以及三类以上完整分布；每类独立保留 locant 与乘数，规范 class 顺序的完整 locant-vector tuple 决定链方向，公开正向从真实 X/N3/CN/NC/NCX 端基恢复 profile 并以重建同构为门槛。
- P-67.2.4：完整同类 amide/hydrazide 置换已接到上述三类高阶链，NH2 与 NH-NH2 连接由真实图替换生成，乘数来自实际 OH 数并走公开双向路径。规范 pp. 719-720 连续给出的 phosphoric-amide imido 序列现也从 diphosphoric 延伸到 64 中心：一族把全部 bridge O 换为 NH 并保留偶数链 locant，另一族把全部 bridge O 与 oxo O 换为 NH 并因角色全置换而省略 locant；imido 与 amide 乘数分别从真实角色位点计数。二至八中心的 finite/generated parent 会按每个中心的真实酸位点生成全部 mixed amide/hydrazide 分布；恰有两个酸位点的 phosphonic/sulfuric 链进一步延伸到 64 中心。链方向以 senior amide 的最低 locant 序列确定，其余位点写成带 locant 的 multiplied `hydrazido` 前缀；同一中心等价 OH 的排列不重复枚举。另已把印刷 `2-thiodiphosphoric tetraamide` 语义扩为二至八中心 oxygen-bridged phosphoric parent 上任意非空的一类或多类 S/Se/Te replacement，并与 uniform 或 mixed amide/hydrazide 组合；拓扑恢复真实 P 链、P=E/P-E-P 与 terminal N-N profile，先按 senior amide locants 定向，再按 P-15.5.2 将 `hydrazido`/`seleno`/`telluro`/`thio` 排序置于完整 locanted amide name 之前。全部 oxo/bridge O 被同一 chalcogen 修改时，无论 acid-site derivative class 是 uniform 还是 mixed，均按 P-14.3.4.5 省略 replacement locants而保留独立 hydrazido/amide locants；多类完整分布仍逐类保留必要 locant。
- P-67.2.5：sodium/potassium salt 与 homogeneous normal C1～C20 organyl ester 已接到上述三类高阶链；完整中性产物均生成，两酸位点对称的 phosphonic/sulfuric 高阶链也生成无歧义 partial product。C3～C20 采用 name-directed inverse 与独立 forward fallback，不扩大既有 sodium/potassium/methyl/ethyl 快路径。三至八中心 phosphoric 链的 partial ester 现已覆盖单一及任意两种或更多不同 normal C1～C20 group 的所有非完全分布；每组以独立 `O`+中心 locant 集和乘数按 alphanumerical 顺序引用，完整 group-locant tuple 定向，剩余 OH 数把 multiplied `hydrogen` 插在最后一个 group 与 anion 之间。PDF p. 720 对 acid salt 只规定插入 residual `hydrogen` word，并无 locanted salt 构造；不等价局域负电荷图共享无 locant 名称的问题改列为 graph normalization 边界，不得发明盐 locant。所有 finite/higher parent 的 fully deprotonated neutral salt 都生成每种非零 K/Na 配比分区，counterion 保持独立带电组分并由真实数目导出各自乘数。恰有两个酸位点的 parent 生成任意两个不同 normal C1～C20 alkyl 的完全酯并覆盖到 64 中心；二至八中心 finite/generated parent 的完全酯已覆盖两种、三种或更多不同 normal C1～C20 alkyl。名称侧从所有完整 locanted group words 恢复 identity/count profile，图侧从所有 central-O-alkyl 支路恢复链长与计数；各组分别保留完整 O-locant 集与乘数，并按 alphanumerical 顺序引用，完整 locant-vector tuple 决定链方向。所有支持的 polyacid 还与每种 normal C2～C20 monocarboxylic acid 生成同源 neutral anhydride，实际 acyl-link 数同时导出有机酸与 `anhydride` 乘数，完整酸名决定字母顺序；恰有两个酸位点的 parent 还生成任意两种不同 normal C2～C20 acid 的 heterogeneous dianhydride。三位点以上 heterogeneous profile 仅在所有位点分配图同构时进入公开双向路径；每种重复酸与 class multiplier 均从真实 linkage count 导出，非同构的无 locant 位置异构体明确拒绝。
- P-67.2.6：三个印刷 connectivity template 都已扩为共享烷烃词根支持的 normal C2～C20 carboxylic tail。O-linked diphosphoric 族的 method-2 PIN 与 method-1 general name 由同一图生成；O-linked trisulfur oxoacid 与 sulfur-rich S-linked 两族的动态真实图同时导出 method-3 skeletal PIN 的完整杂链长度、method-2 canonical general name 的末端 locant 和 method-1 alias，后者规范化回 method 2。
- P-67.3.1：acidic organic/noncarbon O-acyl anhydride 已扩为 normal C2～C20 organic acids × boric/phosphoric parents；preferred substitutive 名与按完整酸名排序的 general monoanhydride 名由同一图生成。独立的 organic/dicarbonic 三羰基 O-linked 印刷族也已扩为 normal C2～C20：preferred 路径保留 formic acid parent，general 路径把完整 organic/dicarbonic acid name 排序。O-bridged borate/phosphate ester-anhydride 也生成两端独立的 normal C1～C20 alkyl 交叉组合；PIN 固定由 senior phosphonate 端作母体，general 路径先形成两个完整 ester-acid component 再排序。印刷 methyl O-bridged dialkoxyphosphoryl phosphonate 还扩为三个 ester 位点使用同一 normal C1～C20 alkyl 的 homogeneous 族，hydride-bearing phosphonate 主中心与 subordinate dialkoxyphosphoryl 连接均保留在真实图中。
- P-67.3.2：已按 PDF 第 723 页纠正旧的“裸名歧义”实现：`disulfurous acid` 公开逆向现在返回规范已指定的不对称 direct S-S 图 HO-S(O)-S(O)2-OH；对称 O-bridged 图仍只命名为 dithioxane preselected name，两图经同构检查明确不同。对 normal C1～C9999 完全酯化 profile，一端 `=O`、一端 `=NH` 的 mixed 状态现按 P-59.1.9/P-59.1.10/P-64.7.1/P-43.1/P-68.4.3.4 生成 locant-1 `one` suffix、`3-imino` prefix 和 `dithioxan` 元音省略形式；imino 与 alkoxy detachable prefixes 统一按字母顺序引用。
- P-68.1.6.2：除既有 C1～C4 trialkylamine/trihaloborane 与 trihaloborane/water association 外，normal C3～C20 terminal alkane-1,n-diamine 已生成两个明确 donor→acceptor N→B 键；`(1/2)` ratio 为稳定 systematic 输出，`bis(borane)` 作为同图 multiplicative 输入。
- P-68.2.1.2 与 P-68.3.2.2：含 Si/Ge/Sn/Pb 或 P/As/Sb 的受支持 3～10 元 Hantzsch-Widman 单环已分别在对应元素章路径中委托给共享 P-22.2.2 图命名器和逆解析器；公开优选命名同时记录元素章与 P-22 决策，且更具体的印刷结构路线保持优先。
- P-68.3.2.3.1/P-68.3.3：P/As/Sb/Bi 上 =O/=S/=Se/=Te/=NH 的 homogeneous normal C1～C20 trialkyl λ5 后缀族已由真实图生成；P/As/Sb 的 normal C1～C20 N-alkyl parent-imine 另保留 N attachment 与一个 parent hydrogen。候选图只初始化一次，公开正反路径共享同一规范图集。
- P-68.4.3.1：规范印刷 `λ4-thiane` 与 `1H-1λ4,3λ4-dithiepine` 的环状连接已落实到共享 P-22.2.2/P-22.2.7：含非标准键合数 S/Se/Te 的受支持 3～10 元 Hantzsch-Widman 单环走公开双向图路径；唯一杂原子的 `1` 省略但 λ 保留，多杂原子仍保留 locanted λ。
- P-68.4.1.1/.2/.3：至少三个连续相同 O/S/Se/Te 的 parent-hydride、complete-chain divalent-prefix 与 acyl-terminated pseudoketone 路径已脱离印刷例静态图。parent 逆向从零至两个 normal C1～C20 alkyl/phenyl 终端、P-14.2.1 basic numerical term 和元素 stem 定向构造一个图；不同终端组按字母顺序并包围第二组，相同组用 `di`。prefix 逆向从同一数词域和 preferred `...anediyl` 或 general replacement 词尾恢复完整链并保留两端自由价；acyl 路径生成 terminal H 或 normal C1～C20 alkyl 的单酰基链，以及 normal C2～C20 相同/不同双酰基链。对称双酰基走 multiplicative，非对称双酰基选择较长 carbonyl component 为 pseudoketone parent。正向均从真实图恢复 profile。当前链计数边界为已实现 P-14.2.1 1～9999 数词域。
- P-68.4.3.2：uniform 与 arbitrary mixed λ4/mono-oxo、λ6/di-oxo S/Se/Te chain 均不再受候选枚举上限约束；normal C1～C20 两端基团可独立选择。逆向先从 P-14.2.1 parent numerical term 恢复中心数，再从完整 lambda sequence 恢复逐中心 oxo profile，并直接从共享 normal-alkane vocabulary 解析两个 terminal group，校验 oxo locant 与 suffix multiplier 后只建一个图；正向沿真实中心链读取逐中心 oxo 数及两端 carbon component。编号先最小化 suffix locant sequence，平局再按 detachable prefix 定向。当前真实边界是 parent multiplier 与 total-oxo multiplier 都必须落在已实现的 P-14.2.1 1～9999 数词域。
- P-68.4.3.3～.8：S/Se/Te 的受支持 parent-imine profile 已改为 name-/graph-directed。.3 的 E-bound 相同 normal C1～C20 alkyl 与 N-bound normal C1～C20 alkyl/phenyl；.4 的 normal C1～C20 N-alkyl/phenyl 与一或两个 oxo；.5 的两个独立 E-bound normal C1～C20 alkyl/phenyl 与两个 terminal `=NH`；.6 的两个相同 E-bound normal C1～C20 alkyl、一个 oxo 与独立 N-bound normal C1～C20 alkyl/phenyl；.7 的两个独立 normal C1～C20 N-alkyl；以及 .8 的三个相同 normal C1～C20 N-alkyl 或两个相同 normal C1～C20 N-alkyl 加 phenyl，均从真实 attachment 恢复并重建同构确认；印刷 nonhydrocarbyl senior-parent 路径保持独立。
- P-69.2.5：印刷 azulene-diiron 已确认使用真实 GraphV2 双 haptic donor set、各自 Fe acceptor、Fe-Fe bond 与 3+2 carbonyl 分布；公开正向名称现在实际消费 μ bridge renderer，并把 trailing hyphen 放在完整花括号组之后，即 `{μ-[...]azulene}-`，修正了原 helper 的 `{...azulene-}` 标点错误。
- P-69.2.6：已把“普通取代命名的完整有机配体”真正接入普通英文 GraphV1 内核。当前严格生成边界为：唯一六碳环以全部六个原子形成 η6 donor、一个 Groups 3-12 metal acceptor、恰有三个显式 metal-CO 单元；名到图先用普通内核解析完整配体，图到名先剥离 metal/CO 子图再用普通内核命名。`(η⁶-benzene)tricarbonylchromium` 与 `tricarbonyl(η⁶-phenol)chromium` 经公开 GraphV2 路径往返，并真实消费 P-69.2.2 的配体字母顺序，不能固定 carbonyl 的位置。
- P-69.2.7：原先孤立的 ocene seniority helper 已进入真实公开母体选择。两个不同已复核金属族的 retained ocene 以各自一个环碳直接相连时，较高族序 ocene 成为母体，较低者按 P-29.2 形成 `ocen-1-yl` 前缀；nickelocene/ferrocene、cobaltocene/ferrocene、chromocene/vanadocene 三组公开 GraphV2 往返，反向选择低资序母体会拒绝。同属 Group 8 的 Fe/Ru/Os 内部次序未由本段给出，当前不猜测。
- P-69.4：已直接复核 Blue Book PDF pp. 781-782、Table 2.5，并直接查看本节所依赖的 Red Book 2005 Table X 印刷 pp. 337-339。P-69.4 Groups 2-12 范围内 47 个有表列 `a` 词干（含两条历史 Group 3 分支）的无取代饱和及最大非累积双键 3～10 元单金属环现由真实图生成；扩展 Hantzsch-Widman 的对应词尾与 locanted skeletal-replacement 名解析为同图，公开正向统一输出前者。同一简单环族已继续消费 detachable-modification：1～4 个同种且显式连在环金属上的 F/Cl/Br/I，由真实图导出重复 `1` locant、乘数与 `fluoro`/`chloro`/`bromo`/`iodo`，两种母体构造仍往返到同图。元素 112 在 2005 表中尚无永久名及 `a` 词干，因此明确不猜造 `copernica`。
- P-69.5.2：已直接复核 Blue Book pp. 782-783 及其 Red Book IR-10.4.2 交叉规则。现有 class comparator 不再是唯一泛化证据：完整 class-(1) 元素序列 × class-(2) 明列序列的 `di/triphenyl...yl` 配体结构由真实图生成，class-(2) 母体价态决定苯基数，class-(1) 原子实际成为公开加合名称中心；`(triphenylgermyl)lithium` 等走公开双向 GraphV2 路径。
- P-69.5.1：已直接查看 Red Book Table VI 印刷 p. 260 并按 IR-9.2.5 格式让完整元素序列进入真实名称。两个不同 class-(1) 中心直接成键且各有 1～8 个显式 terminal carbonyl 时，公开路径由图决定较低资序中心/locant 1 在前、较高资序中心/locant 2 在后、总 carbonyl 乘数、两组 κ 计数和末尾元素符号键描述；`nonacarbonyl-1κ⁵C,2κ⁴C-rheniumcobalt(Re—Co)` 已双向复现。
- P-69.3：Groups 1/2 finite stoichiometric branch 已从 normal C1～C4 扩到 C1～C20，覆盖 Li/Na/K/Rb/Cs/Fr 与 Be/Mg/Ca/Sr/Ba/Ra；Group 2 hydrido 保留为显式金属连接氢，并与完整 organyl 词按字母顺序组成公开双向名称。
- P-22 交叉回归状态必须单独报告：本次新增 Hantzsch-Widman λ 单元往返与 `english_p68_chalcogen` 整组通过；`en015_public_api_p22_ring_parents::evidence_v2_p_22_2_2` 仍在既有 `azetidine` 图上被公开引擎误命名为 `N-propylpropan-1-amine`，且已在改动前提交 `b83924eb` 的独立临时 worktree 复现。该历史分派缺陷未由本簇引入，也尚未修复，不能把 P-22 整文件记为通过。
- P-69 seniority 回归：4 项通过。
- `cargo check -p chemsema-nomenclature` 通过。
- `git diff --check` 通过，基线工作区干净。

最近一组真实实现提交：

- `8c6d1d3d`：把 P-69.3 Groups 1/2 normal alkyl stoichiometric names 扩到 C20。
- `d42658f1`：修正并真实消费 P-69.2.5 完整 μ bridging-group 后置连字符。
- `78210af7`：把 P-68.4.3.2 uniform chalcogen oxide chains 扩到 20 中心。
- `1b677a5e`：把 P-68.4.3.1 cyclic lambda S/Se/Te parents 接入共享 P-22 图路径。
- `b83924eb`、`2b103c6a`：把 P/As/Sb 后缀族扩到 C20，并把其 3～10 元单环接入 P-22。
- `5bd64b7d`、`a9abace2`：把 Group 14 后缀族扩到 C20，并把其 3～10 元单环接入 P-22。
- `61ad6f03`：生成 normal C3～C20 terminal diamine/bis(borane) 加合物。
- `b0eb6f76`、`0f7002f0`、`e9ef24c3`：生成 P-67 organic/dicarbonic anhydride 及两个 sulfur-rich polyacid prefix 家族。

## 5. 禁止当作完成证据的材料

- `coverage/audits/chapter-06-all-content-audit-2026-07-23.md` 及 JSON 中的 `266/266`。
- `coverage/chapter-plans/en-p6-sixth-chapter-gap-audit.json` 的章节或状态计数。
- 历史 coverage 百分比、L0～L7 标签、测试总数、文件数、注释数或“每节一个 atom”。
- 仅能识别结构类别但没有接入公开命名路径的 classifier/helper。
- 旧对话中任何“整章完成”的口头结论。
- 精确图例映射通过，不能证明相邻规则已被泛化实现。

这些文件可作为待查目录和历史记录，但其状态字段在逐页复核前一律视为陈旧。

## 6. 已知未闭合边界

P-67～P-69 的直接复核账本已经明确暴露以下限制；新对话必须把它们作为未完成项，而不是重新宣布完成：

- P-68.1.6.2：terminal diamine/bis(borane) 同系族已生成；其他多组分、cage、substituted donor 和一般多供体实例仍含精确图路由。
- P-68.2.1.2：含 Si/Ge/Sn/Pb 的 3～10 元 Hantzsch-Widman 单环已通过共享 P-22.2.2 图命名/逆解析器接入公开路径，并保持印刷 spiro/bridged/skeletal 精确路线优先；更大环及一般 fused/bridged/spiro/phane 仍受 P-23～P-28 能力边界限制。
- P-68.2.5：homogeneous normal C1～C20 organyl × Si/Ge/Sn/Pb 的 `ol/diol/triol`、`amine/diamine/triamine` 与 `thiol` 已由真实 O/N/S attachment 图生成并执行 suffix-over-prefix；mixed/branched/complex organyl 与其他复杂后缀实例仍含精确路由。
- P-68.3.2.2：含 P/As/Sb 的 3～10 元 Hantzsch-Widman 单环已通过共享 P-22.2.2 图命名/逆解析器接入公开路径，并保持印刷精确路线优先；更大环、一般 fused/bridged/bicyclic/polycyclic 及共享 P-22～P-28 尚不支持的异质 parent 仍是精确或有限路由。Bi 不属于本节。
- P-68.3.2.3.1：homogeneous normal C1～C20 trialkyl λ5 五后缀族、normal C1～C20 N-alkyl parent-imine 和 single-phenyl chalcogen suffix matrix 已生成；mixed/branched/cyclic/otherwise complex substituent patterns（包括复杂环状实例）仍是精确或有限路由。
- P-68.4.3.1：含非标准键合数 S/Se/Te 的 3～10 元 Hantzsch-Widman 单环已接入共享 P-22.2.2/P-22.2.7；更大环及一般 fused/bridged/polycyclic lambda parents 仍是精确或有限路由。
- P-68.4.1：homogeneous parent hydride、complete-chain divalent prefix 与上述 normal acyl-termination assembly 已移除印刷例静态路由；超出 P-14 数词域的计数、branched/cyclic/functionalized alkyl/acyl 组件、phenyl 之外的 aryl/heteroaryl 终端、C20 以上 normal carbon component，以及复杂/取代 central-chain prefix 仍未闭合。印刷 functional-class general names 仍只按源文列出的组合保留，未外推为任意 terminal profile。
- P-68.4.3.2：均一链及任意逐中心 1/2 oxo mixed distribution 均已由名称定向解析覆盖 P-14.2.1 已实现数词域内的 S/Se/Te chain，normal terminal alkyl 已到 C20。超出数词域的计数、C20 以上 normal alkyl、branched/aryl/heteroaryl/complex 两端基团的一般路径，以及 functional-class general name 的任意 mixed profile 组装尚未闭合。
- P-68.4.3.3～.8：.3 的 E-bound homogeneous normal alkyl × N-bound normal alkyl/phenyl、.4 的 normal N-alkyl/phenyl × mono-/dioxo profile、.5 的两个独立 E-bound normal alkyl/phenyl、.6 的 homogeneous E-bound normal alkyl × N-bound normal alkyl/phenyl、.7 的两个独立 N-bound normal alkyl，以及 .8 的三个相同 normal N-alkyl 或两个相同 normal N-alkyl 加 phenyl 均已到 C20 并移除对应候选笛卡尔积。未闭合边界为 .3 的 mixed/branched/cyclic/aryl center groups 与其他 N substituent，.4/.5 的 branched/cyclic/heteroaryl/functionalized R/R′，.6 的 mixed E-bound groups 及 branched/cyclic/aryl/heteroaryl/functionalized center groups，.7 的非 normal-alkyl N groups，.8 的三个互异或其他 N-substituent profile；nonhydrocarbyl group 触发 senior parent 的一般判定也仍是精确边界。
- P-69.2.5：印刷结构已走公开 GraphV2 双向路径且 μ/colon/trailing-hyphen/Fe-Fe 决策被真实名称消费；任意 bridging ligand、metal-position assignment、ancillary ligand 与 direct-metal-bond descriptor 的通用组装仍未闭合。
- P-69.2.6：唯一六碳环 η6 + tricarbonyl + 单一 Groups 3-12 metal 已接普通有机内核和公开双向路径；多个/稠合芳环的 donor ring 选择、初始 locant/立体描述符的字母排序、其他 hapticity、其他 ancillary ligand 组合及印刷复杂 phosphanyl/amine 配体自身的通用装配仍未闭合。
- P-69.2.7：不同族 retained ocene 的单一直接环碳连接已真实消费资序并走公开双向路径；同族 Fe/Ru/Os 的 tie-break、带 spacer/多连接/特征基的 mixed ocene、相同单元的通用 multiplicative assembly 以及 phane/ring-assembly 一般路径仍未闭合。
- P-69.4：Red Book 2005 Table X 中能落入 Groups 2-12 的 47 个金属 `a` 词干，已闭合无取代饱和及最大非累积双键 3～10 元单金属环的 Hantzsch-Widman/Table 2.5 与 skeletal-replacement 两种公开双向构造，并闭合其 1～4 个同种金属连 F/Cl/Br/I 的 detachable-prefix 子族；元素 112 因被引用表无词干而显式 unsupported。partial-unsaturation/multimetal/carbon-substituted 环、mixed/nonhalogen ligand set、一般 fused/bridged/spiro metallacycle 及复杂印刷结构的通用装配仍未闭合。
- P-69.5：P-69.5.1 已生成上述 heterodinuclear terminal-carbonyl 子族，P-69.5.2 已生成 phenyl-metal ligand 子族，P-69.5.3 已有完整明列资序驱动的简单二元氢化物；P-69.5.1 的其他 ligand/bridging/charge/homonuclear/三中心以上装配、P-69.5.2 的 arbitrary organyl/multicentre/charged/bridging/mixed-ligand 组合及 P-69.5.3 的复杂 P-68 substitutive composition 仍未闭合。
- P-69.3：normal C1～C20 finite Group 1 alkyl 与 Group 2 alkyl/hydrido 组成已生成；branched/unsaturated/functionalized organic ligand、非印刷 finite aggregate、一般 solvate 忽略规则以及任意 polymer repeat composition 仍未闭合。
- P-69 的多中心、metallacycle、ocene/haptic 等语义必须完成 Graph V2 表达和公开消费路径，不能只保留分类结果。
- P-67 规模大，现有模块与测试不等于逐条实现；需要重新由 PDF 驱动逐节核对。
- P-67.1.2.3～P-67.1.2.4：phosphoric acid 上 16 种 directed E-E'（E/E' = O/S/Se/Te）单 peroxo 链，以及两个/三个相同 O-O-H 链的 `di`/`tri` 倍增路径已闭合；mixed multiple peroxo、其他母体上的 multi-peroxo、peroxo 与其他 replacement 的一般组合、halide/pseudohalide 跨类别组合及其他多 token 路径仍未闭合。mixed direct chalcogen 已闭合到保留至少一个 OH 的同类及跨 oxo/hydroxy 角色路径，但不能外推为整个 functional-replacement 规则簇完成。
- P-67.1.2.5：七类显式排序 pseudohalide 的 complete mixed derivatives 已闭合到 senior class word + junior acid-stem infix；cyanate/selenocyanate/tellurocyanate/thiocyanate 未出现在 P-67.1.5.2 的相对顺序中，其 complete mixed 组合、其他跨 derivative-class 组合及任意 N-substituted imido inverse 仍未闭合。
- P-67.1.3.2～P-67.1.3.3：除 normal C1～C20 phosphate ester、normal C1～C20 carboxylic × boric/phosphoric/sulfuric complete neutral anhydride 与印刷结构外，其他酸母体/有机基团的通用 ester inverse，以及 peroxy/thio/cyanic anhydride 的非印刷组合仍未闭合。
- P-67.1.4.1.1.5：除上述按保留名前置规则排除全氧冲突后的 phosphoryl OH/SH/SeH/TeH 双配体、phosphoryl/phosphoroselenoyl/arsoryl/stiboryl normal C1～C9999 alkoxy/alkylsulfanyl-pair 子空间及印刷结构外，branched/complex OR/SR、通用 peroxy 配体链、其他 functional-replacement 酰基底座及更广的 As/Sb 家族仍未闭合；不得把这些子空间外推为连接法完成。
- P-67.1.4.2：当前可生成范围限于 amino、F/Cl/Br/I、hydroxy、normal C1～C9999 alkyl/alkoxy（同一 prefix 内可有不同链长及 mixed C/O attachment）、oxo、sulfanyl/selanyl/tellanyl 配体词汇及其 parent-hydride valence/free-valence 组合；branched/cyclic/unsaturated/complex organyl、peroxy 配体与任意更广 borane/silane 组合尚未闭合。
- P-67.1.4.4：P-65.3.2.3 的 S/Se/Te 中心、高/低价母体以及 =S/=Se/=Te/=NH/=N-NH2 的全部单替换、同种双替换和异种双替换 profile 已由共享组合内核覆盖；异种 infix 按 P-15.5.2 的裸词字母顺序引用，并执行规范已印出的 hydrazono/imido 元音缩合。完整 Table 6.3 的 F/Cl/Br/I 与 azido/cyano/isocyano/isocyanato/isothiocyanato/isoselenocyanato/isotellurocyanato，以及 `hydro`，也可组合接到每个已支持二价 acyl base 上并保留另一中心自由价。无 imido/hydrazono 配体的 base 另支持 amino，以及 P-14 当前 C1～C9999 normal alkoxy/acyloxy/alkyl-sulfanyl/selanyl/tellanyl；六个全氧 S/Se/Te 高低价 base 还支持 P-14 当前 C1～C9999 normal 单 N-alkylamino、两个独立 normal N,N-dialkylamino、单/双 N-phenylamino 与 normal alkyl/phenyl N,N-amino。含氮 base 上的 amino 与 P-14 当前 C1～C9999 normal alkoxy 已按真实中心生成 `S-`/`Se-`/`Te-` element locant。含氮 base 上的 acyloxy/alkylchalcogenyl element-locant、phenyl 以外的 aryl 以及 branched/cyclic/functionalized N-substituent、其他 characteristic-group concatenation、其他主特征基、其他 bridge/terminal 组合及 complex senior parent 仍未闭合。八种 compound-prefix 模板的 normal alkanoic-acid 母体已到 P-14 当前 C2～C9999 词干域；更大 normal parent 与 branched/cyclic/unsaturated/functionalized parent 仍是 compound-prefix 边界。
- P-67.1.4.5：F/Cl/Br/I 中心、1～3 个 O/S/Se/Te ligand 的 compulsory halogen-acid prefix 已组成化，并已在 benzene parent 上走通真实 graph 与公开双向路径；其他 hydrocarbyl/heterocyclic/functionalized parent 仍依赖尚未统一的 substitutive composer，不能把 benzene profile 外推为全节闭合。
- P-67.1.4.3.3：上述六个简单组合已生成，但规范“etc.”可能包含的多自由价 hydrazine 其他模板仍需结合 P-29/P-35 直接复核，不能宣称本叶全部闭合。
- P-67.1.5：附件序列 seniority 比较器已覆盖规范顺序，完整多中心名称组装除印刷图外新增 normal C2～C20 polymethylene-linked oxo/oxo 异卤对、oxo/thio/seleno/telluro 全卤素组合、双 oxo 中心的七类异 pseudohalide 对及 diamide/dihydrazide 对；单中心 unsubstituted amide/hydrazide mixed class 及 phosphoric-acid 三位点上的 halide/pseudohalide + amide/hydrazide 已闭合到最多三类。四类组合、substituted amide/hydrazide mixtures、branched/noncarbon bridge 与更多中心仍未一般化。
- P-67.1.6：normal C1～C20 aci-nitro tautomer 与印刷 acetonitrile parent 上的 normal C1～C20 dialkyl azinoyl 子空间已生成；branched/cyclic/substituted/otherwise complex R、其他 prefix parent、任意 azinoyl 组合及 senior-suffix parent 上的一般 azanylidene 定位仍依赖 P-29/P-62 composer。
- P-67.2.1～P-67.2.5：除 oxygen-bridged phosphonic/phosphoric/sulfuric 高聚核链外，其他未印刷的更高聚核家族仍未从有限 retained-name 表安全外推。P-67.2.2 generated phosphoric acid-site homogeneous/mixed thio/seleno/telluro + optional amido，以及四类 vocabulary 内的 oxo/bridge homogeneous/mixed replacement，均已用 exact profiles 覆盖 9～64 中心；complete homogeneous oxo+bridge 按 P-14.3.4.5 省略 numerical locants，complete homogeneous chalcogen acid-site 另按 p. 705 保留重复的无数字 element symbols。其他高阶 parent family 与更广 replacement vocabulary 未闭合。P-67.2.3 的 11 类 mixed halide/pseudohalide 已用 exact profile 覆盖 9～64 中心 phosphoric chain，其他高阶 mixed parent family 仍未闭合。P-67.2.4 的 higher phosphoric mixed amide/hydrazide 及其 chalcogen replacement exact profile 已覆盖 9～64 中心；非 phosphoric higher family 和未进入该 profile 的其他 functional-replacement classes 仍是边界。P-67.2.5 的 higher phosphoric normal C1～C20 mixed partial/full ester exact profile 已覆盖 9～64 中心；branched/cyclic/aryl/complex groups、其他高阶 parent family、acid-salt 非局域化图规范化，以及无 locant heterogeneous anhydride 的非同构 placement 仍未闭合，后三中心以上 phosphoric heterogeneous profile 已按结构非唯一性显式拒绝而非枚举猜测。
- P-67.2.6：三个印刷 connectivity template 的 normal C2～C20 carboxylic tail 已生成；branched carboxylic parents 和任意 method-1/2/3 组装尚未闭合。
- P-67.3.1：除 normal C2～C20 organic acid × boric/phosphoric 的 acidic O-acyl family、独立的 organic/dicarbonic 三羰基族、normal C1～C20 × C1～C20 borate/phosphate ester-anhydride，以及三个 ester 位点各自独立 normal C1～C20 alkyl 的 dialkoxyphosphoryl phosphonate 外，direct P-P phosphanyl/phosphinic-acid 与 P-P-P phosphinous-acid 族现共享 p. 707/p. 722 直接建立的 typed ligand vocabulary：hydroxy、amino、F/Cl/Br/I、normal C1～C20 alkoxy、normal C1～C20 alkyl。每个 P 上两配体相同用 `di`，不同按 P-14.5.1 排序并包围第二项；P-P-P 的相同完整 terminal prefix 用 `bis`，不同完整 prefix 各自加括号并按 P-14.5.2 排序。branched/cyclic/aryl/complex group 与其他 phosphanyl ligand class 仍未闭合，不得以 class-priority helper 或这些生成家族外推本节完成。
- P-60～P-66 虽已有大量规则文档和 Rust 文件，也必须逐页复核真实消费路径及与前五章的 parent selection、prefix/suffix、seniority、locant、multiplicative 和 stereochemical 连接。

## 7. 推荐续作顺序

这只是减少返工的执行顺序，不改变全章目标：

当前直接续点：P-67.2.2 oxo/bridge 与 acid-site homogeneous/mixed replacement、P-67.2.3 mixed halide/pseudohalide、P-67.2.4 mixed amide/hydrazide + chalcogen，以及 P-67.2.5 normal-alkyl partial/full ester 的 9～64 中心 phosphoric exact profiles 均已接入公开双向路径，不再把这些旧的八中心边界列为待办。下一步优先继续 P-67.3.1 其他明确未闭合 connectivity 或重新逐结构复核 P-67.1 的剩余组合；非 phosphoric higher families、peroxo/取代 imido 等更广 composition、P-67.2.5 acid-salt graph normalization 和无 locant heterogeneous anhydride 的非同构 placement 仍需保持显式边界。不得以已读到章节末页、现有有限生成族、精确图例、helper 或测试数量宣称 P-67、P-69 或第六章闭合。

1. 从 P-67 开始，逐叶阅读并检查 `p67_*` 模块是否真正接入公开图到名/名到图路径；先处理通用无机酸、functional replacement、polyacid derivatives 和 seniority 的规则簇。
2. 闭合上节列出的 P-68 精确路由与有限枚举，把能泛化的结构模式转成图语义规则；确实需要保留表列名时记录其规范依据。
3. 完成 P-69 的 seniority 消费路径以及 Graph V2 多中心、haptic、metallacycle 能力，再处理反向解析。
4. 回到 P-60～P-66，按 PDF 顺序逐节复核，不能因已有文件和测试而跳过。
5. 对 P-60～P-69 做跨章联调，尤其检查前五章决定的 parent selection、numbering、indicated hydrogen、stereochemistry 和 general nomenclature 是否在第六章路径中真实生效。

每次上下文接近上限时，先更新本文的“当前可确认窄证据”和“已知未闭合边界”，提交后再开新对话；不要把整段聊天历史带入下一轮。

最新执行基线（2026-08-09）：`a87ed9b1` 闭合 P-67.2.2 一处 oxo + 一处 bridge 的异类 cross-role pair；`8aa22dc6` 闭合 P-67.3.1 三个独立 normal C1～C20 ester 位点；`718f0d41` 闭合三至五中心 phosphoric 同角色 two-plus-one 异类前缀；`911317ff` 闭合两酸位点任意异 normal C1～C20 mixed full ester，并按 PDF p. 720 将所谓 locanted partial salt 更正为无 locant acid-salt 名称与局域电荷图之间的 normalization 边界；`4024c7ac` 将二至八中心多酸位点 full ester 扩为恰好两种不同 normal C1～C20 group 的全部分布，逆向按 group word、正向按真实 central-O-alkyl 链长对定向；`0cd7665f` 把 P-67.2.2 same-role two-plus-one 改为名称/真实键角色定向并扩到六至八中心；`1ba91213` 沿用同一 profile，把同角色两类异前缀扩到总置换数四的 1+3/2+2/3+1 分布；`c0bc1de8` 消除总数四的人为上限，覆盖到三至八中心 oxo/bridge 角色的全部可用位点；`b741e8a8` 增加同角色恰好三类异前缀的全部分布，继续由名称 profile 与真实键角色双向定向；`af5a618f` 增加全部四类异前缀的同角色分布，闭合当前四类 replacement vocabulary 内的同角色类别数边界；`292accd4` 将 cross-role 从一处 oxo + 一处 bridge 推进到恰好两类异前缀跨两个角色、到全部可用位点的所有分布，以名称奇偶 locant 和真实键型双向恢复角色 profile。下一步继续三/四类 cross-role、mixed acid-OH 或 P-67.3.1 other connectivity，必须继续走真实图与公开双向路径。

后续执行基线（2026-08-09）：`bd3caf60` 将同一 cross-role profile/生成器扩到三类和全部四类异前缀，以通用有序名称分段器和真实键角色计数闭合三至八中心 phosphoric chain、当前四类 replacement vocabulary 内的跨角色类别数边界；完整 P-67.2.2 子集 31/31 通过（573.17 秒）。当前下一步为 other mixed acid-OH 或 P-67.3.1 other connectivity；测试数仅作回归证据，不作规范闭合证据。

最新增量基线（2026-08-09）：`6fa2c9e9` 将 generated phosphoric mixed acid-site 从一处 amido + 一处 chalcogen 扩到任意正数 amido + 任意正数单一 thio/seleno/telluro 类别，覆盖全部 acid sites；正向从真实单键 P-NH2/P-EH 图恢复 profile，逆向从各自 locant/乘数和 element-locant acid word 恢复 profile。有 OH 时按 OH locants 优先，无 OH 时由仍属 principal acid function 的 chalcogen-H locants 优先。完整 P-67.2.2 子集 32/32 通过（580.23 秒）。当前下一步为多 chalcogen mixed acid-site 或 P-67.3.1 other connectivity；测试数仅作回归证据。

### 2026-08-09 P-67.3.2 增量基线

在人工复核规范 PDF p. 723 的 P-67.3.2 三个对称 dithioxane 印刷结构与名称后，又直接人工复核了 PDF pp. 77-78 的 P-14.5/P-14.5.1：简单可拆取代前缀按字母顺序引用，先建立顺序再插入倍增前缀。`p67_disulfurous.rs` 现不再只枚举 dimethoxy 常量，而是从真实图识别 S-O-S 骨架、两个 terminal S-O-C 分支、各自 normal C1-C20 链长及一致的 S=O 或 S=NH 双键端基；重建 profile 并同构确认后，公开图到名路径生成 homogeneous/heterogeneous normal alkoxy dione 或 diimine 名称，公开名到图路径只接受规范方向。1/3 对称位上不同 alkoxy 前缀由完整前缀字母顺序决定，较早者取得 locant 1；反向 locant 镜像被拒绝。

本增量没有把 P-67.3.2 宣称为完成。branched/cyclic/aryl/complex alkoxy、one oxo + one imido、partial hydroxy/ester 等仍未闭合；P-67.2.2 多 chalcogen mixed acid-site 与 P-67.3.1 其余 connectivity classes 也仍在未闭合清单。定向公开双向/镜像回归与 `cargo check -p chemsema-nomenclature` 已通过；这些只证明本次小范围实现可回归，不是章节完成证据。下一步继续直接阅读并处理 P-67 未闭合边界。

### 2026-08-09 P-67.3.2 单酯续增量

沿同一页 dihydroxy acid 到 dimethoxy dione 的直接关系，`p67_disulfurous.rs` 现又闭合了一端 hydroxy + 一端 normal C1-C20 alkoxy 的 dione 单酯。正向从 terminal O 的隐式氢或 S-O-C 正构链恢复 profile，逆向只接受按完整 `hydroxy`/alkoxy 前缀字母顺序定向的 1/3 locant；两个反向镜像均被公开路径拒绝。没有把该组合外推到 hydroxy-bearing diimine，后者仍显式 unsupported。定向公开双向回归通过；这仍只是 P-67.3.2 的一个窄实现增量。

### 2026-08-09 P-67.3.1 uniform bis(dialkylphosphanyl) 增量

对 PDF p. 722 印刷的 `bis(dimethylphosphanyl)phosphinous acid` connectivity，现已沿完全相同的 P-P-P/hydroxy/四 alkyl 位点语义扩到 uniform normal C1-C20 homologues。正向先从图找中央 hydroxy-bearing P、两个直接 terminal P，再从每个末端恢复两条 normal chain；只有四条链长度全部相等并重建同构时才生成 `bis(di...ylphosphanyl)phosphinous acid`。逆向公开路径恢复同一真实图。mixed/unequal/branched/cyclic/aryl/complex phosphanyl composition 仍未闭合，不得用本次同系物扩展宣称 P-67.3.1 完成。

### 2026-08-09 P-67.3.1 repeated mixed-terminal phosphanyl 增量

再次直接人工打开 PDF p. 722，确认印刷结构是两个相同 terminal `dimethylphosphanyl` 直接连接 hydroxy-bearing phosphinous-acid P；结合此前已直接复核的 PDF pp. 77-78 P-14.5/P-14.5.1，现把“所有四链同长”推广为“两个 terminal phosphanyl 各自具有同一 unordered normal C1-C20 alkyl pair”。相同 ligand 保持 `di...ylphosphanyl`；不同 ligand 先按未乘 simple prefix 字母顺序形成 compound prefix，再由 `bis[...]` 表示两个相同 terminal groups。正向从两个 terminal P 分别恢复两条真实 normal chain 并比较 profile，逆向只接受规范 prefix 顺序，最后都重建整幅 P-P-P 图作同构门槛。两个 terminal profile 不同、branched/cyclic/aryl/complex ligand 仍未闭合。

新增三组 mixed pair 与既有三组 uniform homologue 的定向公开往返 1/1 通过（测试体 58.28 秒，命令总计 80.8 秒，含 20.62 秒重编译）；反序 compound prefix 与 branched ligand 拒绝。完整 `english_p67_nonfundamental` 文件随后 17/17 通过（测试体 113.37 秒，命令总计 114.5 秒）。这些结果仅作本窄族与既有 P-67.3.1 路径的回归证据，不是 P-67.3.1 或章节完成证据。

### 2026-08-09 P-67.3.1 independent terminal phosphanyl 增量

直接人工打开 PDF p. 78 的 P-14.5.2，确认取代前缀排序从其“完整名称”的首字母开始；并再次对照 p. 722 的中心 phosphinous-acid P 与两个等价 direct P-P bonds。上一增量只允许两个 terminal phosphanyl profile 相同，现改为分别从真实图恢复每个 terminal P 上的 unordered normal C1-C20 alkyl pair。每个 terminal 内仍按 P-14.5.1 处理 equal/unlike simple ligand；两个完整 phosphanyl prefix 相同时使用 `bis(...)` 或 `bis[...]`，不同时各自括起并按 P-14.5.2 比较完整 prefix，例如 `(diethylphosphanyl)(dimethylphosphanyl)phosphinous acid`。正向重建两个 terminal profile 的整幅 P-P-P 图，逆向拒绝完整 prefix 反序。branched/cyclic/aryl/complex terminal ligand 仍未闭合。

新增三个 unequal-terminal profile 与原六个 repeated profile 的定向公开往返 1/1 通过（测试体 89.49 秒，命令总计 111.1 秒，含 19.68 秒重编译）；两种完整 prefix 反序及 branched ligand 拒绝。完整 `english_p67_nonfundamental` 文件随后 17/17 通过（测试体 114.85 秒，命令总计 115.9 秒）。测试结果仅作本真实路径及既有窄实现的回归证据，不是 P-67.3.1 或章节完成证据。

### 2026-08-09 P-67.3.1 shared typed phosphanyl ligands 增量

直接人工打开 PDF p. 707 的 P-67.1.4.1.1.6：该规则以 BH3/PH3/AsH3/SbH3 及 pentavalent analogues 的 substitutive nomenclature 形成酸衍生 substituent，印刷 `dihydroxyphosphanyl`、`diaminophosphanyl`、`dimethoxyphosphanyl` 与 `chloroarsanyl`；p. 722 又直接印出 `dimethylphosphanyl`。据此把 P-67.3.1 的 direct P-P 与 P-P-P 两套局部 profile 合并为同一个 typed ligand vocabulary：hydroxy、amino、F/Cl/Br/I、normal C1-C20 alkoxy、normal C1-C20 alkyl。每种 ligand 都构造真实 P-OH、P-NH2、P-X、P-O-C 或 P-C attachment；名称从同一 profile 生成，equal/unlike ligand 按 P-14.5.1 处理，两个 terminal complete prefix 再按 P-14.5.2/`bis` 处理。P-P-P 正向不再只寻找碳链，而是从实际邻接原子及链连接恢复 typed pair 后重建同构；逆向按完整 prefix 解析，不枚举全部 terminal-pair 笛卡尔图。

P-P 与 P-P-P 的新增 alkyl/alkoxy/amino/hydroxy/四卤素组合定向子集 3/3 通过（测试体 115.27 秒，命令总计 144.6 秒，含 27.96 秒重编译）；反序 inner/outer prefix 与 branched ligand 拒绝。完整 `english_p67_nonfundamental` 文件随后 17/17 通过（测试体 153.11 秒，命令总计 157.1 秒，含 2.16 秒增量编译）。这些结果仅作共享 typed graph path 与既有窄实现的回归证据，不是 P-67.3.1 或章节完成证据。

### 2026-08-09 P-67.3.1 hydroxy(dihalo)disulfane 增量

对 PDF p. 722 的 `1-hydroxy-1,1-diiodo-1λ4-disulfane-2-carbonitrile` 印刷图，结合已直接复核的 P-14.5/P-14.5.1 简单前缀规则，现已生成 F/Cl/Br/I 的十种无序二位点组合。两个卤素都必须在真实图的 sulfur locant 1，S-S-C≡N connectivity 不变；同卤素合并 `di`，异卤素分开，未乘的 halogen prefix 与 `hydroxy` 一起按字母顺序引用。正向从图恢复元素并重建同构，逆向拒绝反序拼法。该增量不等于其余 nonfundamental connectivity 已闭合。

### 2026-08-09 P-67.3.1 arsonochalcogenyl bridge 增量

已直接人工阅读 PDF pp. 111-112 的 P-15.5/Table 1.6，确认 `thio`/`seleno`/`telluro` 对 =O/–OH 的功能替换及对 prefix characteristic group 的修改规则。由此把 p. 722 印刷的 `(arsonosulfanyl)phosphonic acid` / `arsoric phosphoric thiomonoanhydride` 同一 As-S-P 图严格扩为 E=S/Se/Te 三种 bridge：preferred 名保持 phosphonic acid parent 并生成 `arsono...anyl`，general 名保持相同 bridge identity 为 `thio`/`seleno`/`telluro` monoanhydride。Se/Te 的公开 preferred/general 双向定向回归通过。O bridge、酸残基变化及其他组合仍未闭合。提交后应先运行完整 `english_p67_nonfundamental` 文件，再继续 P-67.3.1 其余 connectivity 或 P-67.2.2 multi-chalcogen acid-site。

最新验证补记：提交 `5ae7464e` 后，完整 `english_p67_nonfundamental` 定向文件已通过（12 个当前回归，95.56 秒）；这只证明现有 P-67.3.1 窄实现之间没有回归，不是规则或章节完成证据。工作树在补记提交后应保持 clean。

### 2026-08-09 P-67.3.1 mixed S/Se/Te oxoacid anhydride 增量

已直接人工阅读 PDF pp. 358-360，尤其 P-42.4 p. 359 明列本类 central-atom seniority `P > As > Sb > Si > B > S > Se > Te`；结合 P-67.1.3.3 的完整酸名字母排序，把 p. 723 的 `selenic sulfuric anhydride` 严格扩到 S/Se/Te 三个 unlike O-bridged residue pair。preferred 名按完整 `selenic/sulfuric/telluric` acid name 排序；general substitutive 名以 senior center 为 `λ6-sulfanedione` 或 `λ6-selanedione`，junior residue 为 `selenonooxy`/`telluronooxy`。公开双向覆盖 S-O-Te 与 Se-O-Te，拒绝反序酸名和 junior-centered general 名。homonuclear anhydride 仍由 fundamental polyacid 路径处理。

### 2026-08-09 P-67.3.1 diligand phosphanyl/phosphinic acid 增量

沿 p. 722 印刷的 `(dihydroxyphosphanyl)phosphinic acid` direct P-P connectivity，并复用已直接复核的 P-67.1.4.1.1.6 monovalent parent-hydride prefix 词汇，现覆盖 subordinate P 上两个相同 hydroxy、两个 amino 或两个相同 normal C1-C20 alkoxy 配体。principal P 始终保留 P-H/P=O/P-OH phosphinic-acid 图；subordinate P 必须单键直连并恰有两个同类配体。公开双向覆盖 diamino、dimethoxy、diethoxy、diicosyloxy 等；mixed ligand 与 branched/cyclic/aryl/complex 组合仍拒绝。该增量只闭合这一个直接 P-P prefix family。

完整 `english_p67_nonfundamental` 定向文件随后 14/14 通过（102.99 秒）；这只证明已实现窄族之间没有回归，不是 P-67.3.1 或第六章完成证据。

### 2026-08-09 P-67.3.1 P-O-P class-priority profile 增量

再次直接人工阅读 PDF p. 722 顶部两个 P-O-P 例子。原先四个 preferred/general 名称与两个编号图的静态对应，现改为同一个 O-bridged P(III)-O-P(V) graph constructor 的两个规范明示 ligand profile：两端各一 amino/一 hydroxy 时仍有 acid class，故 preferred 为 `{[amino(hydroxy)phosphanyl]oxy}phosphonamidic acid`；两端酸位点全换为 amino 时无 acid class，故 anhydride 优先于 amide，preferred 为 `phosphorodiamidic phosphorodiamidous anhydride`。公开 preferred/systematic 双向均由真实 amino/hydroxy 数和 P(V)=O 图定向；额外 mixed profile 明确拒绝，未把两个例子外推成未经 PDF 支持的任意组合。

完整 `english_p67_nonfundamental` 定向文件随后 15/15 通过（107.79 秒）；仍只作为本轮回归证据。

### 2026-08-09 P-67.3.1 substitutive-only P-NH-P 增量

沿 PDF p. 722 的 `(HO)HP(O)-NH-P(O)(OH)2`，`N-(hydroxyphosphonoyl)phosphoramidic acid` 已从静态编号图迁入独立的 graph-derived candidate：保留 bridging NH、hydride-bearing hydroxyphosphonoyl P 及两端各自 oxo/hydroxy population。PDF 明说此处 only a substitutive name is possible，因此公开 preferred 路径双向可达，systematic/anhydride 请求与把 bridge 改为 O 的近邻图均拒绝。本增量未外推其他 N-bridged residue combination。

完整 `english_p67_nonfundamental` 定向文件随后 16/16 通过（107.32 秒）；仍只作为窄实现回归证据。

### 2026-08-09 P-67.3.1 静态阴影路径移除

此前 p. 722-723 的 printed canonical names 虽已有生成 family/candidate，但原始例名仍会先命中 preferred/general 常量表与 `graph_3`～`graph_13` 编号图，导致扩展名走真实生成器而原名走静态阴影。该表、分派函数与十个重复 builder 现已删除；印刷原名、支持的 homologues/element variants 及公开正反向都经过同一 graph-derived 路径。`monoacetyl phosphate` 仅作为 PDF 标注的 former name 定向到生成的 acetic/phosphoric graph 与 canonical general name。完整定向文件 16/16 通过（96.83 秒）；这证明阴影移除没有破坏当前窄实现，不代表 P-67.3.1 完成。

### 2026-08-09 P-68.4.3.2 uniform oxide chain 数词定向增量

已再次直接人工阅读 PDF pp. 771-772；规则明定 `R-[EO]n-R′` 与 `R-[EO2]n-R′` 的 `n ≥ 2`，20 并非规范上限。原逆向 `2..=20` 候选枚举已替换为 name-directed parsing：从 parent basic numerical term 直接恢复中心数，逐项核对完整 λ locant、oxo suffix locant 与 total-oxo multiplier，最后只构建一个真实图。正向也移除 20 上限。21 中心 `henicosasulfane` mono-oxo 路径公开双向通过，错误 λ21 descriptor 拒绝。当前诚实边界是共享 P-14.2.1 数词实现仅到 9999，因此 parent multiplier 与 total-oxo multiplier 均须可表达；mixed oxidation 仍只覆盖规范印刷的 two-center 2+1 oxo profile。

完整 `english_p68_chalcogen` 定向文件随后 17/17 通过（37.97 秒）；仅作为本次路径回归证据。

### 2026-08-09 P-68.4.1.1 homogeneous parent 数词定向增量

已直接人工重读 PDF pp. 767-769；P-68.4.1.1 对三个或更多连续相同 chalcogen 规定 parent-hydride treatment，没有 20 原子上限。原 `3..=20` 正反限制与 inverse enumeration 已移除：名称按 `methyl`/`dimethyl` terminal state、P-14.2.1 basic numerical term 和 `oxidane/sulfane/selane/tellane` stem 唯一恢复图，正向从真实链长度和终端碳数生成。21 原子的无碳、单 methyl、双 methyl 三种路径公开双向通过，非法 numerical term 拒绝。P-68.4.1.3 仍按上述未闭合边界处理。

完整 `english_p68_chalcogen` 定向文件随后 18/18 通过（41.44 秒）；仅作为当前 P-68.4 窄实现回归证据。

### 2026-08-09 P-68.4.1.2 homogeneous divalent prefix 数词定向增量

已直接人工复核 PDF p. 768 的 P-68.4.1.2，并回读其引用的 P-29.3.2.2：complete homogeneous central chain 可作为两端各有一个自由价的二价前缀。实现不再只列印刷的 `trioxidanediyl`/`trisulfanediyl`/`tetraselanediyl` 三个图，而是从 P-14.2.1 basic numerical term 与 O/S/Se/Te 词尾定向恢复完整链；preferred 路径生成 `...oxidanediyl`/`...sulfanediyl`/`...selanediyl`/`...tellanediyl`，general 路径生成 `...oxy`/`...thio`/`...seleno`/`...telluro`。真实图在两个 terminal chalcogen 上各保留一个 single `FreeValenceTopologyV1` site，正向由图同构确认后恢复相应名称。四种元素的 21 中心 preferred/general 名均经公开名称到图、图到名称路径往返，非法 numerical spelling 拒绝。复杂或带取代 central chain 与 P-68.4.1.3 acyl termination 未由本增量外推。

完整 `english_p68_chalcogen` 定向文件随后 19/19 通过（测试体 43.06 秒，命令总计 44.3 秒）；仅作为本次真实路径的窄回归证据，不作为 P-68 或第六章完成证据。

### 2026-08-09 P-68.4.3.2 arbitrary mixed oxidation profile 增量

已再次直接人工复核 PDF pp. 771-772：method (1) 不仅产生 PIN，也明确用于 mixed sulfoxide-sulfones；印刷的 `Et-Se(O)2-Se(O)-Et` 名称确认二氧中心取 locant 1、逐中心 λ⁶/λ⁴ 与全部 oxo suffix locant 必须一致列出。现有 uniform 与单个 two-center mixed 候选路径已合并为同一个真实链分析器。正向沿 S/Se/Te 单键链逐中心读取一个或两个 =O，按 P-14.4 先比较 suffix-locant sequence、平局再比较 detachable-prefix locant，随后从完整 profile 生成 λ descriptors、oxo locants 与总 oxo multiplier；逆向从 parent numerical term 和完整 lambda sequence 直接恢复 profile 并只构建一个图，不枚举 `2^n` 分布。五中心 `[2,1,2,1,1]`、三中心 `[2,2,1]` 与回文 `[2,1,2]` 的 S/Se/Te 未印刷组合已走公开双向路径，反向高 locant 及回文时错误字母定向均拒绝。normal terminal 随后已在下一增量扩到 C20；任意 mixed functional-class general name 未从本段外推。

完整 `english_p68_chalcogen` 定向文件随后 20/20 通过（测试体 52.95 秒，命令总计 54.1 秒）；仅作为本次真实 mixed-profile 路径的窄回归证据。

### 2026-08-09 P-68.4.1.3 trioxidanyl 源文纠正

直接人工重读 PDF p. 768 后确认，`CH3CH2CO-OO-OH` 的 PIN 是 `1-trioxidanylpropan-1-one`，一般名是 `1-hydrotrioxypropan-1-one`。旧静态表分别误写成 `trioxidan-1-yl` 与 `hydroxytrioxy`，现已纠正公开 preferred/general 名到图与图到名路径，并把两个旧错拼列为明确拒绝输入。该提交本身只恢复一个印刷结构的规范拼法；随后的一般 acyl-termination 增量见下节。

### 2026-08-09 P-68.4.1.3 acyl-terminated pseudoketone 增量

已直接人工复核 PDF pp. 768-769 的 P-68.4.1.3，并逐条回读 P-64.1.2.1（PDF pp. 549-550）、P-64.3.2（p. 560）和 P-65.7.5.1（p. 630）。规范关系是：羰基碳直接连接无环骨架杂原子属于 pseudoketone；`one` 后缀优先于把同一 –CO–R 写成 acyl prefix；相同双酰基满足条件时优先 multiplicative，不同双酰基走 substitutive。五个 P-68.4.1.3 印刷结构已从静态 `SPECS` 移入同一个 graph-derived family，并另存 source-name 登记以继续逐名走公开路径。当前 family 覆盖 O/S/Se/Te、P-14.2.1 可表达的同核链长、terminal H 或 normal C1～C20 alkyl 的单酰基链，以及 normal C2～C20 的相同/不同双酰基链；相同双酰基生成 complete-chain `...anediyldi(...)`，不同双酰基选择较长 carbonyl component 为 parent、较短者生成 `acetyl`/systematic `...anoyl` prefix。正向从真实链两端判定 H/alkyl/acyl 并重建同构后命名；逆向先解析链数词和 terminal component 再只建一个图。未生成任何复杂/支链/环/芳基 acyl 或 mixed-chalcogen central chain。

完整 `english_p68_chalcogen` 定向文件随后 22/22 通过（测试体 41.26 秒，命令总计 42.2 秒）；仅作为本次 pseudoketone family 的窄回归证据。

### 2026-08-09 P-68.4.1.1 normal alkyl/phenyl terminal 增量

已直接人工重读 PDF pp. 767-768 的完整 parent-hydride 例序，包括 `methyltrisulfane`、`dimethyltrioxidane`、`dimethyltrisulfane`、`methyl(phenyl)triselane` 与 `diphenyltriselane`。原 parent path 只识别 methyl count 0/1/2，phenyl 两例仍落入静态 `SPECS`；现改为从真实同核链两端判定 H、normal C1～C20 alkyl 或 phenyl。名称生成对相同双端组使用 `di`，对不同组按完整 group word 字母顺序并依印刷 `methyl(phenyl)` 范式包围第二组；逆向从 terminal prefix 与 P-14 numerical term 直接恢复同一图。六个印刷 preferred 名已从静态图移入独立 source-name 登记，保证仍逐名走公开动态路径。新增 C20 单端/双端、不同 normal alkyl、alkyl/phenyl 与 diphenyl 组合均往返，反序名称拒绝。复杂/支链/环状/functionalized 终端与 phenyl 以外 aryl 未外推；源文 general functional-class 名仍只保留印刷组合。

完整 `english_p68_chalcogen` 定向文件随后 23/23 通过（测试体 57.93 秒，命令总计 59.0 秒）；仅作为本次 terminal-profile 路径的窄回归证据。

### 2026-08-09 P-68.4.3.2 normal C1～C20 terminal 增量

沿已直接复核的 PDF pp. 771-772 通式 `R-[EO]n-R′` / `R-[EO2]n-R′`，移除动态 oxide-chain 路径中 normal terminal alkyl 的 C4 人为上限。名称逆向现在从 locanted/unlocanted substituent segment 直接解析两个共享 normal-alkane group word，不再枚举 C1～C4 group pair；正向从真实 S/Se/Te chain 两端的 carbon component 恢复各自长度并重建同构。uniform、two-center mixed 与更长 arbitrary mixed profile 均覆盖到 C20，新增 ethyl/icosyl、diicosyl 及 butyl/icosyl 组合公开往返；C21 与 branched/aryl/complex terminal 仍拒绝或留在既有印刷精确路径。

完整 `english_p68_chalcogen` 定向文件随后 24/24 通过（测试体 41.32 秒，命令总计 42.3 秒）；仅作为本次 terminal-alkyl 扩展的窄回归证据。

### 2026-08-09 P-68.4.3.3 name-directed imide 增量

已直接人工复核 PDF p. 772：`H2E=NH`（E = S, Se, Te）的 method (1) 由 λ4 parent hydride 加 `imine` 产生 PIN，且中心 E 与 imino N 的取代位置必须分别保留；nonhydrocarbyl substituent 可能触发更 senior parent。原 preferred 路径为 center C1～C4 × N C1～C4/phenyl 候选笛卡尔积，现替换为 `E,E-di...-N-...-λ4-...animine` 名称定向解析与中心图分析。逆向分别解析 E-bound normal C1～C20 pair 和 N-bound normal C1～C20/phenyl，只构建一个 E=N 图；正向从唯一 S/Se/Te center 的两条相同 E–alkyl 链、E=N 及 N substituent 恢复名称并重建同构。Se/Te、center/N C20 与 phenyl 组合均公开往返，C21 拒绝。印刷 benzenesulfonamide senior-parent 图仍走独立精确路径，未被错误吸收到 hydrocarbyl family。

完整 `english_p68_chalcogen` 定向文件随后 25/25 通过（测试体 50.78 秒，命令总计 51.8 秒）；仅作为本次 P-68.4.3.3 真实路径的窄回归证据。

### 2026-08-09 P-68.4.3.7 independent N-substituent 增量

已直接人工复核 PDF p. 773：`HN=E=NH`（E = S, Se, Te）derivative 的 PIN 由 λ4 parent hydride 形成，印刷 `ethyl(methyl)-λ4-sulfanediimine` 明确展示两个 imino N 独立取代、异类 group 字母排序及第二组包围。原实现生成 C1～C4 × C1～C4 pair candidates；现由 `...-λ4-...anediimine` 前段直接解析两个 normal C1～C20 alkyl，same pair 用 `di`，different pair 规范排序后只构建一个 E(=N–R)2 图。正向从唯一 S/Se/Te center 的两条 E=N 键分别恢复 N-bound carbon component，再重建同构并命名。S/Se/Te 的 butyl/icosyl、diicosyl、ethyl/icosyl 已公开往返，反序及 C21 拒绝；general sulfur-diimide class 仍只保留印刷组合。

完整 `english_p68_chalcogen` 定向文件随后 26/26 通过（测试体 47.19 秒，命令总计 48.3 秒）；仅作为本次 P-68.4.3.7 真实路径的窄回归证据。

### 2026-08-09 P-68.4.3.8 source-supported triimine profiles 增量

已直接人工复核 PDF p. 773：`E(=NR)3`（E = S, Se, Te）以 λ6 parent hydride 的 `triimine` 替代命名形成 PIN；印刷同时给出三个相同 N-alkyl 与两个相同 N-alkyl 加一个 N-phenyl 两类 profile，并明确扩展至 Se/Te analogues。原 C1～C4 `tri...`/`di...(phenyl)` candidates 已移除；逆向从这两种受源文支持的词形直接解析 normal C1～C20 alkyl，只构建一个含三条 E=N–C attachment 的图。正向分别识别三个相同 alkyl 或两个相同 alkyl 加 phenyl，并以重建同构为准入。C20 的 sulfur/selenium 与 tellurium phenyl 组合已公开往返，C21 拒绝。本段没有给出三个互异 R/R′/R′′ 的完整排序词法，当前不猜测。

完整 `english_p68_chalcogen` 定向文件随后 27/27 通过（测试体 53.39 秒，命令总计 53.47 秒）；仅作为本次 P-68.4.3.8 真实路径的窄回归证据。

### 2026-08-09 P-68.4.3.4 name-directed sulfinylamine/sulfonylamine 增量

已直接人工复核 PDF p. 772：定义式分别为 `RN=E=O` 和 `RN=E(=O)2`（E = S, Se, Te），PIN 由 λ4/λ6 parent hydride 的 `one`/`dione` 后缀与 `(Rimino)` prefix 组成。印刷 phenyl mono-oxo 与 methyl dioxo 不再由静态 source graph 或 C1～C4 candidate 命中；逆向直接解析 normal C1～C20 alkyl/phenyl、元素与 oxo count，只构建一个 E=N–R 加一或两条 E=O 的图。正向从唯一 S/Se/Te center 恢复 double-bonded O/N profile 与 N-bound carbon component，重建同构后命名。S/Se/Te、mono-/dioxo、C20 与 phenyl 组合已公开往返，C21 拒绝。两个印刷的 `N-sulfinyl`/`N-sulfonyl` 非 PIN 继续拒绝，senior benzenesulfonamide 路径保持精确独立。

完整 `english_p68_chalcogen` 定向文件随后 28/28 通过（测试体 53.52 秒，命令总计 53.60 秒）；仅作为本次 P-68.4.3.4 真实路径的窄回归证据。

### 2026-08-09 P-68.4.3.5 independent center-substituent 增量

已直接人工复核 PDF p. 773：定义式 `RE(=NH)2R′`（E = S, Se, Te）把 R/R′ 置于中心 E，两个 imino N 保持 terminal `=NH`；PIN 由 λ6 parent hydride 替代命名形成，`sulfonediimine` 类名明确不推荐。原实现只生成相同 C1～C4 alkyl 与 diphenyl，现改为两个独立 E-bound normal C1～C20 alkyl/phenyl 的名称定向解析和图恢复。相同 group 用 `di`，异类 group 按字母顺序并包围第二组；逆向只构建一个 E(R)(R′)(=NH)2 图，正向从两个 E–C component 与两条 E=N 恢复并重建同构。S/Se/Te 的 di-C20、C2/C20、C20/phenyl 与 diphenyl 已公开往返，反序和 C21 拒绝；与 P-68.4.3.7 的 N-bound 异构体仍由 λ6/λ4 和真实 attachment 区分。

完整 `english_p68_chalcogen` 定向文件随后 29/29 通过（测试体 57.82 秒，命令总计 57.90 秒）；仅作为本次 P-68.4.3.5 真实路径的窄回归证据。

### 2026-08-09 P-68.4.3.6 name-directed sulfoximide 增量

已直接人工复核 PDF p. 773 的定义式 `R2E(=O)=NR′`（E = S, Se, Te）与印刷 `dimethyl(phenylimino)-λ6-sulfanone`：PIN 基于 λ6 parent hydride，`sulfoximide` functional-parent 名只作为 general alternative。另直接复核 PDF p. 77 的 P-14.5/P-14.5.1：detachable prefixes 按 alphanumerical order 引用，且 multiplicative `di` 不改变排序。因此原 C1～C4 笛卡尔 candidates 已移除，逆向从 normal C1～C20 center alkyl 和独立 normal C1～C20 N-alkyl/phenyl 只构建一个 E(R)2(=O)=N–R′ 图；正向恢复两个相同 E–alkyl component、E=O、E=N 与 N-bound component，重建同构后按 P-14.5.1 排序。这同时修正了旧测试中非规范的 `diethyl(butylimino)-...`，正确 PIN 为 `(butylimino)diethyl-...`。S/Se/Te、center/N C20、phenyl 和两种 prefix 布局已公开往返，非规范顺序与 C21 拒绝。center phenyl/mixed/complex R2 未从单个印刷例猜测，仍列为边界。

完整 `english_p68_chalcogen` 定向文件首次运行准确暴露上述旧非规范测试名；更正后 30/30 通过（测试体 54.33 秒，命令总计 56.68 秒），仅作为本次 P-68.4.3.6/P-14.5.1 真实路径的窄回归证据。

### 2026-08-09 P-67.2.2 multi-chalcogen acid-site 增量

已再次直接人工复核 PDF p. 717 的 acid-atom element locant 例型，p. 111 的 P-15.5.2（多个 functional-replacement prefix 按字母顺序），p. 361 的 P-43.1/Table 4.3（acid suffix 资序 O > S > Se > Te），以及 p. 582 的 P-65.1.5.1（元素符号作为 acid-atom locant）。原 profile 只能表示 amido + 单一 chalcogen 类，现改为独立 Se/Te/S count 向量；三至八中心 generated phosphoric chain 可将一类、两类或全部三类 chalcogen 分布到任意非空 acid-site 组合，并可选叠加 amido，直至用完所有 acid sites。定向先只比较最高资序仍存在的 acid-atom 类，再比较 P-15.5.2 顺序 `amido, seleno, telluro, thio` 的 locant 元组；较低资序酸类不会提前抢占编号决策。acid word 按 S > Se > Te 的存续酸资序分组并保留每个元素 locant。新增 amido+Se+S、Se+S 及无 OH 的 Se+Te+S 全酸位点公开往返，三组镜像名拒绝；原单 chalcogen mixed tests 保持通过。八中心以上仍是边界。

完整 `p67_2_2_` 定向子集随后 33/33 通过（测试体 552.10 秒，命令总计 552.24 秒）；仅作为本次 multi-chalcogen acid-site profile 与现有 P-67.2.2 路径的窄回归证据。

### 2026-08-09 P-67.2.3 arbitrary binary class-count 增量

已直接人工复核 PDF p. 718：P-67.2.3 要求所有 acid OH 被 halide/pseudohalide 类取代，并给出 halide 字母顺序后接 N3 > CN > NC > NCO > NCS > NCSe > NCTe 的 class seniority；源文没有把两类混合限制为 `1 + (n-1)`。原 generator 只生成 senior 或 junior 恰占一位的 edge distribution，现改为二至八中心、三个以上 acid sites 中 senior count 从 1 到 total-1 的全部非空二类分布。每类从真实 terminal connectivity 获得独立 locant 与乘数，senior locant 序列定向，平局再比较 junior；镜像名拒绝。新增 2+2 bromide/chloride、3+2 bromide/chloride 与 2+3 azide/cyanide 公开往返。三类以上及八中心以上仍是真实边界。

完整 `p67_2_3_` 定向子集随后 7/7 通过（测试体 509.63 秒，命令总计 509.71 秒）；仅作为本次二类中间计数增量的窄回归证据。

### 2026-08-09 P-67.2.4 two-site chalcogen replacement + uniform class 增量

沿已直接复核的 P-67.2.4 pp. 718-719 whole-name prefix 规则与 `2-thiodiphosphoric tetraamide` 真实 bridge 语义，把上一增量的一处 S/Se/Te oxo/bridge replacement 扩到恰好两处同类 replacement。二至八中心 oxygen-bridged phosphoric parent 的任意两个真实 oxo/bridge sites 形成完整 locant pair，与镜像 pair 作字典序定向；名称使用 `di` replacement multiplier，随后为完整 uniform amide/hydrazide class。正向重建两处 P=E/P-E-P、全部 terminal amide/hydrazide attachments 并同构核验，逆向拒绝镜像编号。新增 di-seleno oxo pair、telluro oxo+bridge pair 与 thio bridge+oxo pair 的公开往返。三处以上 replacement、mixed S/Se/Te replacement class、replacement + mixed amide/hydrazide 仍未闭合。

新增定向用例 1/1 通过（测试体 88.46 秒，命令总计 115.5 秒，含 24.95 秒重编译）。完整 `p67_2_4_` 子集随后 10/10 通过（测试体 512.28 秒，命令总计 513.4 秒；较上一轮约增加 39 秒）。这些测试数只作本增量与现有窄路径的回归证据，不是 P-67.2.4 或第六章完成证据。

### 2026-08-09 P-67.2.5 three-or-more full-ester groups 增量

已直接人工复核 PDF pp. 720-721 的 P-67.2.5.2：fully esterified polybasic noncarbon oxoacids 按 neutral salt 方法命名，多个 allowed groups（alkyl、aryl 等）按 alphanumerical order 引用；原文没有把 distinct group class 限制为两个。现把二至八中心 finite/generated parent 的 normal C1～C20 full ester 从恰好两种 group 扩到三种或更多。名称侧逐个解析 locanted group word，恢复 normal-alkyl identity 与 O-locant count，要求完整 group name 严格递增且 counts 耗尽全部 acid sites；图侧从所有 central-O-C 支路恢复 normal chain length/count profile。候选按每组独立完整 O-locant vector 的有序 tuple 与镜像比较定向，再构造真实 ester attachments 并以整图同构准入。新增三组 1+1+2、三组 1+1+3 与四组 1+1+1+1 的公开往返，group 反序和镜像 locant 拒绝。branched/cyclic/aryl/complex groups、mixed partial ester 与八中心以上多位点 mixed ester 仍是真实边界。

新增定向用例 1/1 通过（测试体 74.75 秒，命令总计 96.5 秒，含 20.12 秒重编译）。完整 `p67_2_5_` 子集随后 21/21 通过（测试体 218.69 秒，命令总计 219.8 秒）。这些测试数只作本增量与现有窄路径的回归证据，不是 P-67.2.5 或第六章完成证据。

### 2026-08-09 P-67.2.4 single chalcogen replacement + uniform class 增量

已直接人工复核 PDF pp. 718-719：P-67.2.4 明确要求 functional-replacement prefix 位于 whole name 之前而不是只放在 class word 前，并印出真实 P-S-P bridge 的 `2-thiodiphosphoric tetraamide`。结合 P-67.2.2 已人工复核并落实的 S/Se/Te functional-replacement vocabulary，现对二至八中心 oxygen-bridged phosphoric parent 生成一处 oxo 或 bridge O 的 thio/seleno/telluro replacement，再把全部 acid OH 统一转换为 NH2 或 NH-NH2，形成完整 amide/hydrazide class name。locant 由真实 oxo/bridge role 与链镜像定向；正向重建 P=E/P-E-P 和全部 terminal nitrogen connectivity，逆向只接受 prefix 位于 whole derivative name 前的 canonical 名。新增 Se/Te、amide/hydrazide、二/三中心公开往返与镜像拒绝。multiple replacement sites、multiple replacement classes、replacement prefix + mixed amide/hydrazide 仍未闭合。

新增定向用例 1/1 通过（测试体 103.91 秒，命令总计 120 秒，含 14.66 秒重编译）。完整 `p67_2_4_` 子集随后 9/9 通过（测试体 473.34 秒，命令总计 474.4 秒）。这些测试数只作本增量与现有窄路径的回归证据，不是 P-67.2.4 或第六章完成证据。

### 2026-08-09 P-67.3.1 mixed diligand phosphanyl 增量

已直接人工复核 PDF p. 722 的 `(dihydroxyphosphanyl)phosphinic acid` direct P-P connectivity、p. 707 的 P-67.1.4.1.1.6（由 PH3 substitutive nomenclature 形成此类 prefix，并印出 dihydroxyphosphanyl、diaminophosphanyl、dimethoxyphosphanyl），以及 p. 77 的 P-14.5/P-14.5.1 detachable-prefix 排序。原 candidate 只生成两 ligand 相同的 hydroxy、amino 或 normal C1～C20 alkoxy；现对该已明示词汇生成全部无序 pair。相同 ligand 仍用 `di`，不同 ligand 先按完整 prefix 字母顺序排列，再包围第二项，形成如 `(amino(hydroxy)phosphanyl)phosphinic acid`、`(ethoxy(hydroxy)phosphanyl)phosphinic acid`。正反向均走真实 subordinate-P/principal-P、principal P-H/P=O/P-OH 与两个 ligand attachment 的候选图；反序名拒绝。non-normal alkoxy、organyl、halogen 及其他未在本规则词汇中明示的 ligand class 仍是真实边界。

新增单测定向通过（测试体 25.81 秒，命令总计 52.1 秒，含 24.89 秒重编译）；同类新旧两项随后 2/2 通过（测试体 32.70 秒，命令总计 33.9 秒）。完整 `english_p67_nonfundamental` 文件随后 17/17 通过（测试体 108.64 秒，命令总计 112.7 秒）。这些测试数只作本增量与现有窄路径的回归证据，不是 P-67.3.1 或第六章完成证据。

### 2026-08-09 P-67.2.3 three-or-more-class distribution 增量

继续以 PDF p. 718 为规范依据：完整 derivative 必须替换所有 acid OH，且 halide 字母顺序后接 N3 > CN > NC > NCO > NCS > NCSe > NCTe 的 class seniority 是一个完整序列，并未把混合限制为两类。现增加二至八中心 parent 的三类以上 profile-directed 公开双向路径：名称侧逐类解析独立 locant 与乘数，要求 class 顺序严格递增且总数恰好耗尽全部 acid sites；候选生成按完整 class-locant-vector tuple 与镜像比较定向。图侧从真实 P-X、P-N=N=N、P-C#N、P-N#C、P-N=C=X 连接恢复 11 类 count profile，再按 parent/profile 重建并以图同构作为输出门槛。新增 Br/Cl/F 的 1+1+2、Br/Cl/F/I 的 1+1+1+1，以及 azide/cyanide/isocyanide/isocyanate 的 1+1+1+2 公开往返，镜像名称拒绝。实现过程中确认新分支曾误接 P-67.2.2 入口，已移到 `name_p67_2_3_acid_halide_or_pseudohalide`；所有临时诊断输出均已移除。八中心以上、具有三个或更多 acid sites 的 mixed distribution 仍是真实边界。

单个新增定向用例已通过（测试体 89.37 秒；命令总计 103.5 秒，包含 12.65 秒重编译）。完整 `p67_2_3_` 定向子集随后 8/8 通过（测试体 454.61 秒，命令总计 455.5 秒）。这些结果只证明本增量的公开往返、镜像拒绝及现有 P-67.2.3 窄路径没有回归，不是 P-67.2.3 或第六章完成证据。

### 2026-08-09 P-67.2.4 multisite chalcogen replacement profile 增量

继续以已直接人工复核的 PDF pp. 718-719 为规范依据：P-67.2.4 要求其他 functional-replacement prefix 放在完整 amide/hydrazide 名称之前，印刷 `2-thiodiphosphoric tetraamide` 明确给出真实 P-S-P bridge 语义。此前恰好一处和两处的实现现推广为二至八中心 oxygen-bridged phosphoric parent 上任意非空、但未耗尽全部 oxo/bridge O 的同类 thio/seleno/telluro replacement profile，再与完整 uniform amide 或 hydrazide 形成同一真实图。三处以上时，名称侧先解析 replacement element/count，图侧先恢复 S/Se/Te 的 P=E/P-E-P profile，再只生成该 profile 的有界候选；locant tuple 与镜像比较定向，整图同构仍是公开正向准入门槛。新增 triseleno、tritelluro、tetrathio 公开往返并拒绝镜像名称。

本增量没有从单个印刷 bridge 例猜测“全部 oxo/bridge 位点都被替换”时是否像 complete imido 特例一样省略 locant，因此该完整替换语法仍明确排除；mixed S/Se/Te replacement class 及其与 mixed amide/hydrazide 的组合也仍未闭合。新增定向用例 1/1 通过（测试体 37.19 秒，命令总计 56.7 秒，含 17.95 秒重编译）。完整 `p67_2_4_` 子集随后 11/11 通过（测试体 490.32 秒，命令总计 491.5 秒）。这些数值只作本增量窄路径的回归证据，不是 P-67.2.4 或第六章完成证据。

### 2026-08-09 P-67.2.4 mixed chalcogen replacement + uniform class 增量

已重新直接人工阅读 PDF p. 718 的 P-67.2.4 正文与 p. 111 的 P-15.5.2：前者要求 functional replacement prefix 位于 whole amide/hydrazide name 之前，后者明确要求两个或更多不同 replacement prefix/infix 按字母顺序引用。由此把上一增量的 homogeneous profile 推进为二至八中心 oxygen-bridged phosphoric parent 上任意非空 proper oxo/bridge 子集的一至三类 S/Se/Te profile。每类独立保留 locant 与乘数，名称严格按 `seleno`、`telluro`、`thio` 排序；完整 class-locant-vector tuple 与镜像比较决定链向。名称侧从每个 prefix segment 的 locant 奇偶恢复 oxo/bridge 数，图侧从真实 P=E/P-E-P 键恢复同一 profile，随后只生成该 profile 并以整图同构准入公开正向路径。当前新增覆盖同角色 Se/S、跨角色 Se/S、Se/Te multiplicity 与 Se/Te/S 三类组合；反序 prefix、镜像 locant 与耗尽全部 oxo/bridge O 的组合均拒绝。

本增量仍不猜测全部 oxo/bridge O 完整替换时的 locant 省略规则，也尚未把 chalcogen replacement 与 mixed amide/hydrazide 组合。新增定向用例 1/1 首轮通过（测试体 67.43 秒，命令总计 96.3 秒，含 27.51 秒重编译）；完整 `p67_2_4_` 子集随后 12/12 通过（测试体 461.06 秒，命令总计 464.1 秒，含 1.76 秒重编译）。这些结果只证明新增真实双向窄路径与既有 P-67.2.4 窄实现没有回归，不是 P-67.2.4 或第六章完成证据。

### 2026-08-09 P-67.2.4 chalcogen replacement + mixed amide/hydrazide 增量

继续按已直接人工阅读的 PDF p. 718 P-67.2.4 与 p. 111 P-15.5.2 组合规则落实，而不是把字符串机械拼接到旧名：amide 是 senior class，先获得较低 locants；junior hydrazide 作为 `hydrazido` functional-replacement prefix，与 `seleno`、`telluro`、`thio` 一起按字母顺序置于 whole locanted amide name 之前。二至八中心 oxygen-bridged phosphoric parent 现可把任意非空 proper 单类或多类 chalcogen oxo/bridge profile 与任意非空、非全部的 hydrazide acid-site distribution 组合。正向不依赖 atom id：从图拓扑恢复两种 P-chain 方向、P=E/P-E-P replacement role、terminal P-NH2 与 P-NH-NH2 数量，按 amide locants、hydrazide locants、alphabetized chalcogen locant vectors 的完整键选 canonical 方向；逆向从 hydrazido locants 和各 chalcogen prefix segment 恢复有界 profile，只生成该 profile 并以整图同构准入。新增单 thio、Se/S、Se/Te/S 与 mixed amide/hydrazide 的公开往返，并拒绝 prefix 反序和违反 amide 低 locant 的镜像名。

全部 oxo/bridge O 都被 functional replacement 耗尽时是否省略 locants 仍没有从印刷 `2-thiodiphosphoric tetraamide` 得到直接依据，因此继续明确拒绝，不能类比 complete imido 特例。新增定向用例 1/1 首轮通过（测试体 66.07 秒，命令总计 96.0 秒，含 28.55 秒重编译）；完整 `p67_2_4_` 子集随后 13/13 通过（测试体 463.88 秒，命令总计 465.0 秒）。这些结果只作本组合路径与既有 P-67.2.4 窄实现的回归证据，不是 P-67.2.4 或第六章完成证据。

### 2026-08-09 P-67.2.4 complete chalcogen replacement locant 增量

为处理上一增量保留的“全部 oxo/bridge O 被替换”边界，先在整部规范 PDF 中定位 locant omission 条款，再直接人工打开并阅读 PDF p. 70 的 P-14.3.4.5。源文明确规定：所有可替换位置以同一种方式完全 substituted/modified 时省略全部 locants；若只是 partial modification，则所有 numerical locants 必须指明。结合 P-14.3.3 对结构必要 locant 的要求，本增量在 uniform amide/hydrazide class 下区分两种完整 profile：同一 S/Se/Te class 耗尽全部 oxo/bridge O 时，保留乘数但省略 replacement locants，如 `trithiodiphosphoric tetraamide`、`pentaselenotriphosphoric pentahydrazide`；两类或三类 chalcogen 共同耗尽位置时并非“in the same way”，因此每类仍保留独立 locants。两种情况均从真实 P=E/P-E-P 图恢复并走公开双向路径；反而显式写出 homogeneous complete profile 的全部 locants 会被拒绝。

本增量仍不把这一 omission 机械套到 complete chalcogen replacement + mixed amide/hydrazide，因为同一 parent 此时还有必要的 hydrazido/amide locants，P-14.3.3 与 P-14.3.4.5 的跨特征交互没有在 P-67.2.4 印刷例中直接展示。新增定向用例 1/1 首轮通过（测试体 105.36 秒，命令总计 122.4 秒，含 15.35 秒重编译）；完整 `p67_2_4_` 子集随后 14/14 通过（测试体 465.08 秒，命令总计 466.0 秒）。这些结果只作本 locant 边界与既有 P-67.2.4 窄实现的回归证据，不是章节完成证据。

### 2026-08-09 P-67.2.4 complete replacement + mixed derivative 增量

再次并读 PDF pp. 718-720 的 P-67.2.4 与 p. 70 的 P-14.3.4.5 后，闭合上一增量保留的跨特征边界。P-14.3.4.5 的判断域是“所有可替换位置是否以同一种方式全部 modified”：mixed amide/hydrazide 位于独立 acid-OH derivative sites，不改变 oxo/bridge replacement domain 是否 complete homogeneous。因此单一 S/Se/Te class 耗尽全部 `n` 个 oxo 与 `n-1` 个 bridge 时仍省略 replacement locants，同时保留必要的 hydrazido/amide locants；多个 chalcogen classes 共同耗尽这些位置时不是同一种方式，仍逐类保留 locants。逆向新增的无 locant 语法只在 multiplier 恰为 `2n-1` 且单一 class 时恢复 `[n oxo, n-1 bridge]` profile；partial 或 mixed-class 名称不能进入该分支。正向从真实 P=E/P-E-P 与 terminal amide/hydrazide 图恢复相同 profile 并重建同构。

新增 complete homogeneous S/Se 与 complete mixed S/Se/Te 配合 mixed amide/hydrazide 的定向公开往返第二轮 1/1 通过（测试体 138.37 秒，命令总计 148.2 秒，含 8.45 秒重编译）；显式写出 complete homogeneous replacement locants 的名称拒绝。首轮曾因 inverse 只接受 locanted chalcogen segment 而失败，随后以上述严格 `2n-1` parser 修复。完整 `p67_2_4_` 子集随后 14/14 通过（测试体 436.91 秒，命令总计 437.9 秒）。测试结果仅作本真实路径与既有窄实现的回归证据，不是 P-67.2.4 或章节完成证据。

### 2026-08-09 P-67.2.5 two-group partial ester 增量

已重新直接人工阅读 PDF pp. 720-721 的 P-67.2.5.2：fully esterified polyacid 用 neutral-salt procedure，并把一个以上 allowed group 按 alphanumerical order 引用；partial acid ester 则沿用 neutral ester/acid salt procedure，把带适当乘数的单独 `hydrogen` word 插在 organic group 与 anion 之间。由此将三至八中心 generated phosphoric chain 的 locanted partial ester 从单一 normal C1-C20 alkyl class 扩到恰好两种不同 normal C1-C20 group 的全部非完全分布。每组独立保留完整重复 `O`-center locants 与乘数，按完整 group word 排序；完整 group-locant-vector tuple 与镜像比较定向，残留 OH 数生成最后一个 group 与 anion 之间的 multiplied `hydrogen`。名称侧从两个 locanted group words 恢复 chain length/count profile，图侧只读取真实 central-O-normal-alkyl branches 且要求仍有 residual P-OH，再生成该 profile 并以整图同构准入。新增 ethyl/methyl、diethyl/methyl 与 decyl/icosyl 公开往返，并拒绝 group 反序和镜像 locants。

三种以上 distinct group 的 partial ester、branched/cyclic/aryl/complex mixed partial 及八中心以上 phosphoric partial 仍未闭合。新增定向用例 1/1 首轮通过（测试体 27.48 秒，命令总计 50.6 秒，含 21.39 秒重编译）；完整 `p67_2_5_` 子集随后 22/22 通过（测试体 211.69 秒，命令总计 212.6 秒）。这些结果只作本 mixed-partial 真实路径与既有 P-67.2.5 窄实现的回归证据，不是 P-67.2.5 或章节完成证据。

### 2026-08-09 P-67.2.5 three-or-more-group partial ester 增量

继续按刚刚重读的 P-67.2.5.2 原文推进：partial ester 沿 neutral ester procedure 引用 allowed groups，而源文的 “when more than one” 没有把 distinct group 数限制为两类。两组 partial generator 因此已改为通用 profile，并增加三类以上 normal C1-C20 group 的名称/图 profile 入口。名称侧逐个解析所有 locanted group word，要求完整 group name 严格 alphanumerical、正计数总和小于 acid-site 总数；图侧从所有 central-O-normal-alkyl branches 聚合每种 chain length/count，并单独确认至少一个 residual P-OH。候选按每组完整 locant vector 的有序 tuple 与镜像定向，逐组构造真实 ester linkage，最后插入 graph-derived multiplied `hydrogen`。新增三组、四组与 C10/C2/C20 三组公开往返，并拒绝 group 反序和镜像 locants。

normal C1-C20 词汇内的 mixed partial distinct-class count 已不再是边界；branched/cyclic/aryl/complex groups、八中心以上 partial phosphoric chain 与其他 parent family 仍未闭合。新增定向用例 1/1 首轮通过（测试体 27.49 秒，命令总计 48.7 秒，含 19.40 秒重编译）；完整 `p67_2_5_` 子集随后 23/23 通过（测试体 221.87 秒，命令总计 223.1 秒）。这些结果只作本 generalized partial profile 的窄回归证据，不是 P-67.2.5 或章节完成证据。

### 2026-08-09 P-67.2.5 isomorphism-unique heterogeneous anhydride 增量

再次直接人工阅读 PDF p. 721 的 P-67.2.5.3。原文要求 neutral organic/polyacid anhydride 按完整酸名 alphabetical citation，并以 `di`、`tri` 等表示 anhydride linkage multiplicity；印刷 `tetraacetic hypodiphosphoric tetraanhydride` 同时确认重复有机酸 citation 自身也带实际计数词头。现增加 normal C2-C20 acid/count profile 的名称解析与真实 O-C(=O)-normal-chain 图恢复。对三位点以上 heterogeneous profile，内核枚举全部酸位点分配：只有所有结果图同构时才生成一个无 locant 名并允许公开双向；若同一名称覆盖 terminal/internal 等非同构 placement，则拒绝 inverse，而不任意选择一图或发明源文未规定的 locant。

`triacetic hypodiphosphoric propanoic tetraanhydride` 的定向公开往返 1/1 通过（测试体 36.36 秒，命令总计 57.6 秒，含 19.78 秒重编译）；triphosphoric 4+1 非同构 placement 与错误 acid order 均拒绝。完整 `p67_2_5_` 子集随后 24/24 通过（测试体 220.89 秒，命令总计 221.9 秒）。这些结果仅是本次可逆边界及既有窄实现的回归证据，不是 P-67.2.5 或章节完成证据。

### 2026-08-09 P-67.2.4 higher phosphoric mixed amide/hydrazide 增量

继续按已直接人工复核的规范 PDF pp. 719-720 落实 P-67.2.4：amide 是 senior class，剩余 hydrazide 作为 `hydrazido` functional-replacement prefix 引用，链编号先使完整 amide locant sequence 最低，平局时再比较 hydrazido locants。此前 mixed derivative 候选按每个酸性 OH 的类别分配做笛卡尔展开；对 phosphoric parent，acid-site 数为 `n+2`，因此代码把三位点以上的 mixed distribution 人为截在八个中心。该限制现已由名称定向和拓扑定向的双向路径替代，而不是把枚举上限机械改大。

逆向现在从完整 `hydrazido...phosphoric ...amide` 名称直接解析两组重复 locants 与各自 multiplier，要求每个奇数 phosphorus locant 的总占用恰好等于该中心真实 acid-site 容量（两端各 2、内部各 1），并按 amide-first、hydrazido-second 的完整向量与镜像比较 canonical 方向；随后只构建一个 parent/profile 图。正向从任意 atom id 的真实 P-O-P 链恢复两个方向、逐中心区分 P-NH2 与 P-NH-NH2，再按同一 locant key 定向并重建唯一候选，整图同构仍是公开输出准入门槛。为避免外部图在入口处被内部 `e1...eN` id 计数挡住，P-67.2.4 对 phosphorus chain 增加了元素计数后备，并用 atom/bond/component 全部重标号及逆序的 12-center 图验证。

当前增量覆盖 generated higher phosphoric parents 的 9-64 个中心；64 来自现有 P-67.2.1 parent generator 的明确上限。它没有外推八中心以上的 chalcogen-replacement composition，也没有改变其他 P-67 family 的既有边界。新增 12-center 单 hydrazide、terminal/internal 三 hydrazide 公开往返，并拒绝把 hydrazido 放到较低 locant 的镜像名。首次重标号测试暴露入口仍依赖内部 atom id，修正中心计数后通过。完整 `p67_2_4_` 定向子集随后 16/16 通过（测试体 444.36 秒，命令总计 446 秒）；这些数值只证明本增量和既有窄路径没有回归，不是 P-67.2.4 或第六章完成证据。此次没有使用 PubChem，因为该增量不需要从复杂印刷结构恢复新图；规范判断仍只来自本地 Blue Book PDF。

### 2026-08-09 P-67.2.4 higher chalcogen + mixed derivative 增量

为继续处理上一增量保留的八中心以上 chalcogen composition，重新从本地规范 PDF 渲染并直接人工阅读 pp. 718-720。P-67.2.4 正文确认：所有 acid OH 必须完全由 `-NH2` 或 `-NHNH2` 取代；其他 functional-replacement prefixes 引用于 whole name 之前；需要选择编号方向时，amide senior 于 hydrazide 并取得较低 locants。印刷的 `2-thiodiphosphoric tetraamide` 继续提供 P-S-P bridge 的直接结构语义；更长链组合是依这些明文规则形成的受限组合，不是由测试或旧审计推断。

9-64 中心 oxygen-bridged phosphoric parent 现增加 exact-locant 双向路径。逆向逐段解析按 P-15.5.2 顺序排列的 `seleno`、`telluro`、`thio` prefix：odd locant 唯一映射到相应 P=O 位点，even locant 唯一映射到相邻 P-O-P bridge；每个 replacement locant 只能使用一次。它与完整 amide/hydrazido locants 一起按 amide、hydrazido、alphabetized chalcogen-vector 的规则优先级与镜像比较，只构建一个图。正向从任意 atom id 的真实 P chain 恢复 P=E/P-E-P、P-NH2/P-NH-NH2 和两个链方向，生成同一 exact profile 后重建整图同构复核。complete homogeneous replacement 仍依 P-14.3.4.5 省略 replacement locants；显式列出全部 locants 的写法不会等于生成的 canonical name。

新增 12-center 单 oxo Se、Se/Te/S 跨 oxo/bridge、complete homogeneous 23-S replacement、prefix 乱序拒绝，以及 amide/hydrazido locant vectors 完全回文时由 chalcogen locant 决定方向的 1-vs-23 镜像用例；所有正向样例都用 atom、bond、component 全重标号并逆序的图进入公开 API。完整 `p67_2_4_` 子集在加入最后一个 tie-break 用例前 18/18 通过（测试体 470.84 秒，命令总计 484.8 秒）；加入该用例后，新增长链定向子集再次 2/2 通过（测试体 48.92 秒，命令总计 52.4 秒），其余 16 项代码未再变化。编译与 `git diff --check` 通过；普通 Clippy 未在新增区段报告告警，严格 `-D warnings` 仍被仓库既有跨模块告警挡住。测试数仅是本增量回归证据，不是 P-67.2.4 或第六章完成证据。当前边界仍包括 generated parent 的 64-center 上限、八中心以上非 phosphoric family，以及 P-67.2.4 未由本 exact profile 表示的其他 functional-replacement classes。此次不需要 PubChem；结构直接由规范定义的 parent 与 locant role 恢复。

### 2026-08-09 P-67.2.5 higher partial ester exact profile 增量

直接人工重读本地规范 PDF pp. 720-721 的 P-67.2.5.2。正文规定 fully esterified product 沿 neutral-salt procedure 命名，多个 allowed groups 按 alphanumerical order 引用；partial ester 沿 neutral ester/acid salt procedure 命名，并把带适当 multiplying prefix 的单独 `hydrogen` word 插在 organic group 与 anion 之间。续页印刷的 mixed-group partial ester 同时展示独立 O-locants、不同 allowed groups 和 separate hydrogen word。原三至八中心 phosphoric partial generator 会枚举所有 acid-site 分配；现已为 9-64 中心 oxygen-bridged phosphoric parent 增加名称/拓扑定向 exact profile，不再扩大该组合枚举。

逆向逐个解析按完整 group word 排序的 `O...-<multiplier><normal-alkyl>` segment，直接把每个 odd O-locant 映射到相应 phosphorus center 的 acid OH；同一 terminal locant 最多可由两个真实 OH site 承载，不同 group 的总占用必须服从逐中心容量，且至少保留一个 residual OH。完整 group-locant-vector tuple 与镜像比较后只构建一个图，residual site count 生成最后的 multiplied `hydrogen` word。正向从任意 atom id 的真实 P-O-P chain 逐中心恢复 central-O-normal-C1-C20 branches，按完整 group word 排序和同一 locant tuple 定向，再用重建整图同构准入公开名称。P-67.2.5 入口也加入 phosphorus 元素计数后备，因此重标号外部图不会被内部 `e1...eN` id 挡住。

新增 12-center 单 methyl、ethyl/methyl、repeated ethyl + methyl、decyl/ethyl/icosyl partial esters，全部以 atom/bond/component 重标号逆序图验证公开正向；镜像 locants 与 group 乱序拒绝。新增定向子集 2/2 通过（测试体 10.36 秒，命令总计 29.4 秒）；完整 `p67_2_5_` 子集随后 26/26 通过（测试体 198.75 秒，命令总计 199.7 秒）。编译和 `git diff --check` 通过；普通 Clippy 未在新增区段报告告警。测试仅证明本 exact-profile 路径及既有窄实现没有回归，不是 P-67.2.5 或第六章完成证据。当前边界仍是 P-67.2.1 generated parent 的 64-center 上限、八中心以上非 phosphoric family，以及 branched/cyclic/aryl/complex allowed groups；本增量没有使用 PubChem，因为规范 parent 与 O-locant 已足以唯一恢复图。

### 2026-08-09 P-67.2.5 higher fully esterified mixed profile 增量

沿刚直接复核的 P-67.2.5.2 pp. 720-721 继续闭合相邻边界。Fully esterified polyacid 沿 neutral-salt procedure 命名，allowed groups 在多于一种时按完整 group word 的 alphanumerical order 引用；与 partial ester 的区别是所有 acid OH 恰好被 esterified，名称中没有 residual `hydrogen` word。原 fully esterified mixed-group generator 同样只在二至八中心 phosphoric parent 枚举全部位点分配；现复用 exact O-locant profile，将 9-64 中心路径改为名称定向和真实图定向。

逆向要求至少两种不同 normal C1-C20 alkyl group，每个 group 独立携带完整、递增、乘数匹配的 O-locant vector；逐中心容量校验后总占用必须恰好等于 `n+2` 个 acid sites。完整 ordered group-locant tuple 与镜像比较，只构建一个 fully esterified graph。正向确认不存在 residual P-OH，从重标号 P-O-P chain 恢复全部 central-O-alkyl branches，按完整 group word 排序并用同一 tuple 定向，再以整图同构准入。Uniform full ester 仍由既有 neutral-salt 路径负责，partial 与 full 由真实 residual OH/总占用区分，不共享模糊名称分支。

新增 12-center ethyl/methyl 和 decyl/ethyl/icosyl fully esterified profiles，以及终端镜像拒绝；公开正向继续使用 atom/bond/component 重标号逆序图。新增定向子集 2/2 通过（测试体 10.84 秒，命令总计 29.3 秒）；完整 `p67_2_5_` 子集随后 28/28 通过（测试体 197.17 秒，命令总计 198.2 秒）。这些测试只证明该 exact-profile 路径与既有窄实现没有回归，不是 P-67.2.5 或第六章完成证据。范围仍受 64-center generated parent 与 normal C1-C20 group 词汇限制，branched/cyclic/aryl/complex groups 及非 phosphoric higher families 未外推；没有使用 PubChem。

### 2026-08-09 P-67.2.5.3 higher heterogeneous anhydride uniqueness 增量

再次直接人工阅读本地规范 PDF p. 721 的 P-67.2.5.3。Neutral organic/polyacid anhydrides 只按完整 acid names 的 alphabetical order 引用，并以 `di`、`tri` 等表示 anhydride linkage multiplicity；本 functional-class 规则没有给 organic-acid attachment 的 acid-site locants。由此，高阶 oxygen-bridged phosphoric parent 不是等待增加更多候选的可逆范围：任意至少三中心的链都同时具有 terminal acid-OH 与 internal acid-OH 两个不同拓扑轨道；对任意含两种以上 organic acid 的 complete profile，把某一 acid class 在 terminal/internal 轨道间交换，必得到名称、acid counts 和 linkage multiplier 完全相同但图不同构的 assignment。

内核现把上述结论写成 P-67.2.5.3 的显式拓扑拒绝：三中心以上 phosphoric heterogeneous profile 直接返回非唯一，不再枚举所有 disjoint site distributions；两中心 parent 仍进入原有整图同构唯一性检查，因此印刷支持语义下真正唯一的 `triacetic hypodiphosphoric propanoic tetraanhydride` 保持公开双向。新增 12-center 13+1 与 7+7 organic-acid profiles 的 inverse rejection，并保留 triphosphoric 4+1 拒绝及错误 acid citation order 拒绝。

新增定向用例 1/1 通过（测试体 34.74 秒，命令总计 44.0 秒）；完整 `p67_2_5_` 子集随后 28/28 通过（测试体 210.88 秒，命令总计 211.9 秒）。这些测试只是结构性拒绝和既有窄路径的回归证据；完成依据是规范缺少 locants 与 terminal/internal 非同构轨道的直接组合证明，不是测试数量。其他非 phosphoric parent 仍保留逐 profile 的同构唯一性检查；本增量没有使用 PubChem。

### 2026-08-09 P-67.2.6 higher normal carboxylic tail 增量

重新直接人工阅读本地规范 PDF p. 721 的 P-67.2.6，并连读 p. 722 以确认下一节边界。P-67.2.6 规定 polyacid prefix 可由三种方法形成：acyl-group combination、以含最多 P/As/Sb/S/Se/Te centers 的 group 为基础、或满足条件时用 skeletal replacement；parent substituent 先按最大 size、必要时再按 alphanumerical order 选择。三个印刷 connectivity templates 此前只随 `ALKANE_ROOTS` 静态表扩到 normal C20 carboxylic tail，但规范没有 20 碳上限，共享 P-14 alkane root 已可表达至 9999。

现为三个 templates 增加 higher normal-tail 名称定向与图定向路径。逆向从开头 attachment locant 直接恢复 carboxylic carbon count；method-3 skeletal PIN 则从末端 `an-N-oic acid` locant 减去固定 heterochain 长度恢复 tail，只在 method-1/2/3 词形匹配后构造一个图。正向从真实图的 carbon inventory 得到唯一可能 tail count，最多比较 diphosphoric、trisulfoxan、pentasulfanyl 三个模板，不枚举 21-9999 的图。Graph builders 的 methylene count 已由 `u8` 改为 `usize`；diphosphoric tail 可到 shared 9999 上限，method-3 总 skeletal count 也必须仍可由共享 P-14 root 表达，因此 trisulfoxan/pentasulfanyl 的实际最高 tail 分别受 `tail+8`/`tail+6` 限制。

新增 C21 三个 templates 的 preferred/general 公开双向，以及两个 method-1 aliases 规范化回 method-2 general name；preferred 正向使用 atom/bond/component 重标号逆序图。新增定向用例最终 1/1 通过（测试体 78.31 秒，命令总计 89.2 秒）；完整 `p67_2_6_` 子集在最后一次 parser 上限防护前 6/6 通过（测试体 125.98 秒，命令总计 127.0 秒），防护后相关 C21 定向用例再次通过。测试仅证明新增 higher-normal 路径和既有窄实现的回归，不是 P-67.2.6 或第六章完成证据。Branched carboxylic parents、任意新 connectivity assembly 和完整 parent-substituent competition 仍是明确边界；此次没有使用 PubChem。

### 2026-08-09 P-67.3.1 higher normal organic acidic anhydride 增量

直接人工重读本地规范 PDF pp. 722-723 的 P-67.3.1，并逐一核对本增量所依赖的三个印刷结构模板：有机酸/磷酸酸性单酐以剩余的 phosphonic acid 为 preferred parent；有机酸/硼酸酸性单酐以 boronic acid 为 preferred parent；有机酸/二碳酸酸性单酐以 formic acid 为 preferred parent。相应 general anhydride name 按完整酸名的 alphanumerical order 引用。规范没有给 normal organic-acid chain 设置 C20 上限；旧实现的 C2-C20 边界仅来自 `ALKANE_ROOTS` 静态表。

现已把这三个模板的 C21-C9999 范围改为名称定向和图定向路径。逆向从 `...anoyloxy` 或 general name 中的 `...anoic` 词干恢复 P-14.2.1 basic numerical term，校验它确实是共享 `alkane_root` 的 canonical spelling，然后最多构造 phosphonic、boronic、dicarbonic 三个候选；正向从真实图的 carbon inventory 恢复 organic-acid carbon count，并以整图同构作为输出准入。没有扫描 21-9999，也没有根据旧审计或测试数量外推规则。低碳既有路径仍保留；graph builder 的 acyl-chain count 从 `u8` 改为 `usize`。

新增 C21 的 `(henicosanoyloxy)phosphonic acid`、`(henicosanoyloxy)boronic acid`、`{[(henicosanoyloxy)carbonyl]oxy}formic acid` 及各自 general name 的公开双向验证；正向使用 atom/bond/component 全部重标号并逆序的图，错误 parent 和错误 numerical spelling 均拒绝。定向用例 1/1 通过（测试体 47.42 秒，命令总计 64.3 秒）；完整 `english_p67_nonfundamental` 随后 18/18 通过（测试体 235.30 秒，命令总计 236.3 秒）。这些结果只证明本次真实路径和既有窄实现没有回归，不是 P-67.3.1 或第六章完成证据。当前诚实边界仍包括 branched/cyclic/unsaturated/aryl/complex organic acid residues，以及 P-67.3.1 其余尚未逐结构闭合的 printed families。本增量结构可由规范模板唯一恢复，没有使用 PubChem。

### 2026-08-09 P-67.3.2 higher normal alkoxy profile 增量

直接人工重读本地规范 PDF p. 723 的完整 P-67.3.2。正文把 `disulfurous acid` 保留给 reported asymmetric `HO-S(O)-S(O)2-OH` graph，并要求 homogeneous `HO-S(O)-O-S(O)-OH` 改用 substitutive `1,3-dihydroxy-1λ4,3λ4-dithioxane-1,3-dione`；随后印刷两个 dimethoxy derivatives，分别为 dione 和 diimine。现有内核已按真实 O-bridged graph 扩展 normal alkoxy/monoester profiles，但 inverse pair enumeration 和正向 carbon-chain reader 均被 `ALKANE_ROOTS` 人工限制在 C20。

该边界现已改为名称定向和图定向。逆向先分解完整 `1,3-di...` 或 `1-...-3-...` prefix profile，再从 normal alkoxy word 恢复唯一 carbon count；C21 以上只解析 P-14.2.1 basic numerical stem 并以共享 `alkane_root` 回验 canonical spelling，不枚举 21-9999 的 group pairs。正向沿真实 O-C normal chain 计数到共享 `ALKANE_STEM_LIMIT`，再重建完整 profile graph 并通过整图同构准入。dione/diimine identity、hydroxy terminal 限制和 alphabetically first prefix 取得 locant 1 的规则均保持不变。

新增 C21 的 symmetric dione、symmetric diimine、ethyl/henicosyl mixed dione 和 henicosyl monoester；所有正向样例都使用 atom/bond/component 全部重标号并逆序的图，错误 numerical spelling 和反向 prefix locants 拒绝。定向用例 1/1 通过（测试体 37.65 秒，命令总计 46.5 秒）；完整 `english_p67_disulfurous` 随后 7/7 通过（测试体 40.66 秒，命令总计 41.6 秒）。测试数量只作为本增量回归证据；P-67.3.2 的规范结论来自 p. 723 原文和结构式。Branched/cyclic/unsaturated/aryl/complex O-substituents、非印刷 mixed oxo/imino profiles 仍未外推。本增量不需要 PubChem。

### 2026-08-09 P-67.3.1 higher dialkoxyphosphoryl phosphonate 增量

继续直接人工复核本地规范 PDF p. 722 的 `(CH3O)2P(O)-O-HP(O)-OCH3` 结构及其 PIN `methyl [(dimethoxyphosphoryl)oxy]phosphonate`。图中三个 alkyl roles 并不等价：principal phosphonate ester group 位于 hydride-bearing P；另外两个 alkoxy ligands 位于 subordinate phosphoryl P。此前虽然这三个 roles 已能各自取 normal C1-C20，但逆向通过 `20 × 20 × 20` candidate enumeration 命中，正向 normal-chain reader 也在 C20 截断；规范没有给该结构模板设置 C20 上限。

现已用名称定向 parser 取代整个三重枚举。逆向分别解析 principal normal alkyl word、相同 subordinate alkoxy 的 `di...` 形式或两个不同 alkoxy 的 `first(second)` 形式；C21 以上从 P-14.2.1 numerical stem 恢复 carbon count，并用共享 `alkane_root` 校验 canonical spelling 和完整 ligand order，随后只构建一个图。正向仍先识别 hydride-bearing principal P、subordinate P 和唯一 P-O-P bridge，再分别读取一条 principal O-C chain 与两条 subordinate O-C chains；仅这一已闭合模板使用到共享 9999 数词上限，其他 phosphanyl typed-ligand family 的既有 C20 reader 没有被暗中扩大。最终以重建整图同构准入。

新增 principal C21、单个 subordinate C21、两个相同 subordinate C21、以及 subordinate C21/C22 的公开双向用例，正向全部使用 atom/bond/component 全重标号逆序图；错误 numerical spelling 和 subordinate ligand 反序拒绝。定向用例 1/1 通过（测试体 98.22 秒，命令总计 115.7 秒）；完整 `english_p67_nonfundamental` 随后 19/19 通过（测试体 242.00 秒，命令总计 242.9 秒）。这些数量只证明本次路径没有回归，不是 P-67.3.1 或第六章完成证据。Branched/cyclic/unsaturated/aryl/complex ligand、其他 phosphanyl ligand classes 和其余未闭合 P-67.3.1 families 仍保持明确边界。本增量不需要 PubChem。

### 2026-08-09 P-67.3.1 higher borate/phosphate ester-anhydride 增量

继续直接人工复核本地规范 PDF p. 722 最后一项 `CH3O-P(O)(OH)-O-B(OH)-O-CH2CH3` 结构。PIN `methyl hydrogen {[ethoxy(hydroxy)boranyl]oxy}phosphonate` 以 phosphonate 端为 preferred parent；general name `(ethyl dihydrogen borate) (methyl dihydrogen phosphate) anhydride` 按两个完整 ester-acid components 的 alphanumerical order 引用。该结构有彼此独立的 phosphate ester alkyl 与 borate ester alkyl；旧内核通过 C1-C20 两重候选表构造 400 个图，规范没有 C20 上限。

现保留低碳既有路径并为 C21-C9999 增加名称定向和图定向路径。preferred inverse 从 principal alkyl 和 boranyl alkoxy word 分别恢复链长；general inverse 从两个带 class identity 的 parenthesized components 恢复 phosphate/borate roles，并以重新生成的完整 component order 拒绝反序。C21 以上均解析 P-14.2.1 numerical stem，并用共享 `alkane_root` 回验 canonical spelling。正向识别唯一 P、B 及共同 O bridge，再从 P/B 各自的其余 O-C branch 恢复一个 normal chain；最多构造一个 higher candidate，并以整图同构准入 preferred/systematic 公共路径。

新增 phosphate C21、borate C21 和两端同时 C21 的 preferred/general 公开往返；正向全部使用 atom/bond/component 全重标号逆序图，错误 numerical spelling与 general component 反序拒绝。定向用例 1/1 通过（测试体 54.26 秒，命令总计 70.9 秒）；完整 `english_p67_nonfundamental` 随后 20/20 通过（测试体 246.04 秒，命令总计 247.0 秒）。测试数只作本增量回归证据，不是 P-67.3.1 或第六章完成证据。Branched/cyclic/unsaturated/aryl/complex ester groups、其他 acidic-anhydride connectivity 和其余明确未闭合 families 仍未外推。本增量不需要 PubChem。

### 2026-08-09 P-67.3.1 higher direct P-P phosphanyl ligand 增量

继续直接人工复核本地规范 PDF p. 722 的 `(HO)2P-PH(O)-OH` direct P-P structure 与 PIN `(dihydroxyphosphanyl)phosphinic acid`，并沿此前已直接复核的 p. 707 P-67.1.4.1.1.6 typed phosphanyl vocabulary 和 p. 77 P-14.5.1 prefix order 处理同一真实连接模板。现有 direct P-P family 已允许 hydroxy、amino、F/Cl/Br/I、normal alkoxy、normal alkyl 的任意 ligand pair，但 normal groups 只从 C1-C20 profile table 生成；本增量没有把该规则外推到新的 ligand class。

现为 direct P-P family 增加独立的 higher name/graph-directed path。逆向从完整 `di<ligand>phosphanyl` 或 `<first>(<second>)phosphanyl` prefix 解析两个 typed ligands；normal C21-C9999 alkyl/alkoxy 由 P-14.2.1 numerical stem 恢复并通过共享 `alkane_root` 回验，随后重排完整 ligand words、重生成 canonical prefix 并只构建一个 P-P graph。正向识别 hydride-bearing P(=O)-OH principal center 和另一端 subordinate P，读取后者恰好两个 ligand attachments；仅 higher direct P-P reader 将 normal carbon chain 上限提升到共享数词域，既有 P-P-P terminal reader 仍保留 C20，防止单向暗扩。重建整图同构继续作为输出门槛。

新增 di-C21 alkoxy、di-C21 alkyl、amino/C21 alkoxy、C21 alkyl/iodo、以及同为 C21 的 alkyl/alkoxy mixed prefix 公开往返；正向全部使用 atom/bond/component 全重标号逆序图，错误 numerical spelling 和 prefix 反序拒绝。定向用例 1/1 通过（测试体 119.81 秒，命令总计 137.4 秒）；完整 `english_p67_nonfundamental` 随后 21/21 通过（测试体 233.79 秒，命令总计 234.7 秒）。这些数量只作回归证据，不是 P-67.3.1 或第六章完成证据。P-P-P higher terminal profiles、branched/cyclic/aryl/complex groups 和新的 phosphanyl ligand classes 仍是明确边界。本增量不需要 PubChem。

### 2026-08-09 P-67.3.1 higher P-P-P terminal phosphanyl profile 增量

继续直接人工复核本地规范 PDF p. 722 的 `(CH3)2P-P(OH)-P(CH3)2` 结构及 PIN `bis(dimethylphosphanyl)phosphinous acid`，并沿此前已直接复核的 p. 707 typed phosphanyl ligand vocabulary 与 p. 78 P-14.5.2 compound-prefix order 单独处理 P-P-P 层级。两个 terminal phosphanyl prefixes 相同，使用 `bis`；若单个完整 prefix 自身含内部括号，外层改用方括号；两个 terminal prefixes 不同则分别包围，并按完整 prefix name 排序。这一层不能由单个 ligand 的 P-14.5.1 排序替代。

原 inverse 会先生成所有 C1-C20 typed ligand pairs，再生成 terminal-profile combinations。现改为先从名称直接解析一个完整 typed phosphanyl prefix，然后解析 `bis(...)`/`bis[...]` 或两个相邻 enclosed prefixes；每个 C21-C9999 normal alkyl/alkoxy 都由 P-14.2.1 stem 恢复并以共享 `alkane_root` 回验。两个 terminal profiles 组合后重生成完整 name，只有 canonical enclosure 与 second-level ordering 匹配才构建一个 P-P-P graph。正向从三磷链的中心 P-OH 及两个 terminal P 各自恢复恰好两个 typed ligands，按同一两层规则生成名称，并通过整图同构准入。

新增 identical simple C21 prefix、identical mixed C21 prefix（验证 `bis[...]`）、different low/high terminal prefixes、以及两个不同 complex higher terminal prefixes 的公开双向用例；正向全部使用 atom/bond/component 全重标号逆序图，terminal-prefix 反序和内部 ligand 反序拒绝。定向用例 1/1 通过（测试体 51.05 秒，命令总计 68.8 秒）；完整 `english_p67_nonfundamental` 随后 22/22 通过（测试体 274.09 秒，命令总计 275.9 秒）。测试数量只作本增量回归证据，不是 P-67.3.1 或第六章完成证据。Typed vocabulary 之外的 ligand、branched/cyclic/aryl/complex groups 及其他 P-67.3.1 connectivity 仍是明确边界。本增量不需要 PubChem。

### 2026-08-09 P-67.2.3 higher phosphoric mixed exact profile 增量

再次直接人工阅读本地规范 PDF p. 718 的完整 P-67.2.3。正文要求 acid halides/pseudohalides 中所有 acid OH 都被替换；class seniority 为 halides 按字母顺序，随后依次 N3、CN、NC、NCO、NCS、NCSe、NCTe。该规则给出一个完整资序序列，并未限制 distinct class count 或 polyacid center count。此前 uniform derivatives 已到 generated higher parents，但 mixed binary/multiclass site distributions 仍靠二至八中心的组合枚举；九中心以上只闭合了恰有两个 acid sites 的其他 parent family。

现为 9-64 中心 oxygen-bridged phosphoric parent 增加统一 exact-locant path。逆向从 parent numerical term 和每个按资序排列的 `<locants>-<multiplier><class>` token 直接恢复 11 类 locant vectors；要求所有 locants 为有效 odd acid-site locants、每个 terminal center 容量 2、每个 internal center 容量 1、总占用恰为 `n+2`、至少两类且 class order 严格。完整 ordered class-locant tuple 与镜像比较决定链方向，随后只构建一个 derivative graph。正向从任意 atom id 的真实 P-O-P chain 两种方向逐中心读取 P-X、P-N=N=N、P-C#N、P-N#C、P-N=C=O/S/Se/Te terminal topology，以同一 tuple 定向，再重建整图同构准入。P-67.2.3 入口增加 phosphorus 元素计数后备，避免重标号外部图被内部 `p1...pN` id 假设挡住。

新增 12-center 的 7+7 bromide/chloride binary profile、1+1+12 bromide/chloride/fluoride profile，以及 8+6 azide/cyanide pseudohalide profile；全部经公开 inverse 和重标号逆序图 forward 往返，镜像资序、缺一个 acid site 和 class 反序拒绝。定向用例 1/1 通过（测试体 33.69 秒，命令总计 47.1 秒）。第一次完整 `p67_2_3_` 子集运行的外层 484 秒包装超时，而测试进程随后数秒完成但最终退出码丢失，未把它算作通过；以 720 秒时限重跑后 9/9 明确通过（测试体 513.33 秒，命令总计 514.8 秒）。测试只作真实路径和既有窄族的回归证据；规范依据仍是 p. 718 原文。当前边界仍包括 generated parent 的 64-center 上限、九中心以上非 phosphoric mixed parent families，以及本 11 类之外的 derivative composition。本增量不需要 PubChem。

### 2026-08-09 P-67.2.2 higher phosphoric mixed acid-site exact profile 增量

重新直接人工阅读本地规范 PDF pp. 716-718 的完整 P-67.2.2。P-67.2.2.1 要求先选择 principal function，再从链的一端到另一端编号，使 principal function 取得较低 locant；functional-replacement prefixes 按字母顺序引用。P-67.2.2.2 将酸性羟基上的 O 替换为 S/Se/Te 或 NH2 的结构语义与 acid-atom element locants 明确写出。结合已直接复核的 P-43.1/Table 4.3，存续酸函数的资序为 O > S > Se > Te；规范没有给 polyacid center count 设置八中心上限。原 3-8 中心 mixed acid-site 路径之所以停止，是因为它枚举所有 disjoint site assignments，而不是规则本身停止。

现为 9-64 中心 oxygen-bridged phosphoric parent 增加 exact-locant 双向路径。逆向按 P-15.5.2 的 `amido, seleno, telluro, thio` 顺序直接解析每类完整 locant vector 与 multiplier，逐中心校验 terminal capacity 2、internal capacity 1；允许 residual OH，也允许全部 OH 被 amido/chalcogen classes 占用。链方向先比较最高资序存续 acid function 的 locants，再比较上述 alphabetized replacement vectors。acid word 只按 S > Se > Te 分组列出真实 element locants。随后只构造一个 parent/profile 图，不枚举组合。正向从任意 atom id 的真实 P-O-P 链恢复两个方向，逐中心读取 P-OH、P-NH2、P-SH/P-SeH/P-TeH，同一 key 定向后重建整图并以同构准入；P-67.2.2 入口增加 phosphorus 元素计数后备，外部重标号图不再依赖内部 `e1...eN` id。

新增 12-center residual-OH 四类 profile、无 OH 的 amido/Se/Te/S profile、atom/bond/component 全重标号逆序正向，以及镜像编号和错误 acid-element citation order 拒绝。新增定向用例单独 1/1 通过（测试体 31.95 秒，命令总计 66.5 秒，含 27.30 秒重编译）；完整 `p67_2_2_` 子集随后 34/34 明确通过（测试体 616.88 秒，命令总计 639.9 秒，含 21.49 秒重编译）。测试只证明本 exact-profile 与既有窄路径没有回归，不是 P-67.2.2、P-67 或第六章完成证据。当前边界仍包括 P-67.2.1 generated parent 的 64-center 上限、9 中心以上非 phosphoric mixed parent、9 中心以上 oxo/bridge same-role 与 cross-role mixed replacement、peroxo/取代 imido 等本 profile 之外的 composition。本增量无需 PubChem；结构由规范 parent、连接角色和 locants 唯一恢复。

### 2026-08-09 P-67.2.2 higher phosphoric mixed oxo/bridge exact profile 增量

沿刚刚重新直接人工阅读的 P-67.2.2 pp. 716-718 继续闭合相邻边界。正文把 oxo O 与 chain-linkage O 的 `imido`、`seleno`、`telluro`、`thio` replacement 统一作为 functional-replacement prefixes，并要求 prefixes 按字母顺序引用；编号方向由完整有序 locant sequence 决定。规范没有给这些 replacement 设置八中心上限。原 same-role/cross-role generator 只在三至八中心枚举 disjoint oxo/bridge assignments，这同样是实现边界而非规范边界。

现为 9-64 中心 oxygen-bridged phosphoric parent 增加统一 exact-locant path。逆向逐段解析严格按 `imido, seleno, telluro, thio` 排列的完整 locant vector 与 multiplier；odd locant 唯一映射到相应 P=O，even locant 唯一映射到相邻 P-O-P bridge，每个 replacement position 只允许占用一次，至少存在两类不同 replacement。完整 class-locant vectors 与镜像比较后只构建一个 graph，因此 same-role 与 cross-role 不再需要两套高阶组合枚举。正向从任意 atom id 的真实 P chain 恢复 P=E 或 P-E-P connectivity、两个链方向和四类 profile，用同一 ordered vectors 定向，再以重建整图同构准入公开名称；acid-site P-EH 与 P-NH2 因键角色不同不会误入本路径。

新增 12-center 四类 mixed oxo same-role profile、四类跨 oxo/bridge profile、atom/bond/component 全重标号逆序正向，以及镜像编号与 prefix 反序拒绝。新增定向用例 1/1 通过（测试体 32.19 秒，命令总计 53.0 秒，含 19.16 秒重编译）；完整 `p67_2_2_` 子集随后 35/35 明确通过（测试体 608.55 秒，命令总计 610.1 秒）。编译、`git diff --check` 通过；普通 Clippy 只报告该大文件既有区段告警，未在新增区段产生告警。测试只作本 exact profile 与既有窄路径的回归证据，不是 P-67.2.2、P-67 或第六章完成证据。当前边界仍包括 64-center parent 上限、9 中心以上非 phosphoric family、homogeneous 单类高阶 multisite replacement，以及 peroxo/取代 imido 等四类 vocabulary 之外的组合。本增量不需要 PubChem，结构由规范 parent 与 locant role 唯一恢复。

### 2026-08-09 P-67.2.2 higher homogeneous oxo/bridge locant 增量

为闭合上一增量保留的单类高阶 multisite boundary，直接重新打开并人工阅读规范 PDF p. 70 的 P-14.3.4.5，同时与 pp. 716-717 的 P-67.2.2 印刷例交叉核对。P-14.3.4.5 明确规定：所有可替换位置以同一种方式全部 modified 时省略全部 locants；partial modification 必须给出全部 numerical locants。印刷 `1,3-diimidodiphosphoric acid` 只替换全部 oxo 而未替换 P-O-P bridge，因此仍保留 locants；这确认省略域是完整 oxo + bridge 的 `2n-1` positions，不能按单一角色错误省略。

上一增量的 9-64 中心 exact profile 现允许恰好一类 `imido`/`seleno`/`telluro`/`thio`、至少两个 replacement positions。部分 profile 继续解析和生成完整 locant vector；单一 class 恰好耗尽全部 `2n-1` positions 时，逆向只接受无 locant 的 multiplied prefix，正向也省略 locants。显式列出完整 homogeneous profile 的所有 locants会因 canonical name 不匹配而拒绝。首次定向运行暴露公开逆向入口仍有旧的“所有 generated names 必须以数字开头”防护；现只把已经由高阶 complete-homogeneous parser 重建成功的无 locant name 提前放行，其他裸名仍被原防护拒绝。

新增 12-center partial `1,2,3,4-tetraimido...`、complete `tricosathiododecaphosphoric acid`、完整 profile 显式 locants 拒绝，并继续与 mixed same-role/cross-role、重标号正向和 prefix 反序用例同测。首轮因上述旧入口防护失败；修正后定向用例 1/1 通过（测试体 59.26 秒，命令总计 69.6 秒，含 8.92 秒重编译）。完整 `p67_2_2_` 子集随后 35/35 明确通过（测试体 601.82 秒，命令总计 603.0 秒）。测试只作规则实现与旧路径的回归证据，不是 P-67.2.2 或章节完成证据。当前边界仍包括 64-center parent 上限、9 中心以上非 phosphoric family、acid-site homogeneous 多点 replacement，以及 peroxo/取代 imido 等更广 composition。本增量不需要 PubChem。

### 2026-08-09 P-67.2.2 higher homogeneous acid-site proper subset 增量

继续使用已直接人工复核的 P-67.2.2 pp. 716-718：acid-site chalcogen replacement 必须保留具体 acid-atom element locants；amido replacement 不改变存续 O-acid function，因此名称仍是普通 `...phosphoric acid`。本增量只处理仍至少保留一个 OH 的 homogeneous proper subset。全部 acid OH 都变成 amido 时已无 principal acid function，明确拒绝；全部 acid OH 都变成同一种 S/Se/Te 时是否依 P-14.3.4.5 省略 prefix locants及/或 acid-element locants，印刷页没有直接例证，本批不类推，继续列为规范复核边界。

9-64 中心 higher phosphoric acid-site exact profile 现允许至少两处 homogeneous amido 或同一种 thio/seleno/telluro。逆向仍逐段解析完整 odd acid-site locants 与 multiplier，逐中心执行 terminal capacity 2/internal capacity 1；homogeneous amido 生成 `locanted-amido + parent acid`，homogeneous chalcogen 生成 locanted prefix，并在 acid word 中逐个保留 S/Se/Te element locants。正向从任意 atom id 的真实 P-O-P chain 读取 P-NH2、P-SH/P-SeH/P-TeH 与 residual P-OH，先用残余 O-acid locants定向，再重建唯一 graph 并同构准入。该放宽只在 9-64 exact path 生效，未改变二至八中心旧 generator 的边界。

新增 12-center 三 amido、三 thio proper subsets、homogeneous 重标号逆序正向、镜像名拒绝和全 acid-site amido 拒绝。定向用例首轮 1/1 通过（测试体 51.85 秒，命令总计 61.2 秒，含 7.86 秒重编译）；补足重标号与拒绝用例后，完整 `p67_2_2_` 子集 35/35 明确通过（测试体 545.49 秒，命令总计 548.7 秒，含 1.75 秒重编译）。编译、`git diff --check` 通过；普通 Clippy 未在新增区段产生告警。测试只作本 proper-subset 路径和既有实现的回归证据，不是 P-67.2.2 或章节完成证据。本增量不需要 PubChem。

### 2026-08-09 P-67.2.2 complete homogeneous chalcogen acid-site 增量

为解决上一增量保留的语法边界，先用文本检索只定位候选页，再直接打开并人工阅读规范 PDF pp. 705-706 与 p. 70，并与 pp. 716-718 连读。p. 705 的 P-67.1.4.1.1.2 明列 complete acid-site replacement `phosphorotrithioic S,S,S-acid, P(O)(SH)3`，确认即使全部 OH 都换成同一种 chalcogen，acid word 仍逐个保留无数字 element symbols。P-14.3.4.5 同时要求所有可替换位置以同一种方式完全 modified 时省略全部 numerical locants。应用到多核 P-67.2.2 链后，canonical 语法因此是无中心 locants 的 multiplied `thio`/`seleno`/`telluro` prefix，加上重复次数等于全部 acid sites 的无数字 `S,S,...`/`Se,Se,...`/`Te,Te,...-acid`；不是把 element symbols 也删除。

9-64 中心 higher phosphoric acid-site exact path 现接受这一严格 complete-homogeneous 分支。逆向只在 prefix multiplier 恰等于 `n+2`、class 恰为单一 S/Se/Te、acid word 的重复 element-symbol 数和 identity 完全匹配时，恢复两端容量 2、内部容量 1 的全部 odd acid-site locants并构造一个 graph。正向检测没有 residual P-OH 且所有 P-EH 属同一 class 时，省略数值 locants，但输出完整重复 element-symbol acid word；重标号图仍由真实 P chain 恢复。公开逆向旧的“generated name 必须以数字开头”防护也只为已经完整解析和重建成功的 higher acid candidate 提前放行，其余无数字裸名不受影响。

新增 12-center `tetradecathiododecaphosphoric S,S,S,S,S,S,S,S,S,S,S,S,S,S-acid` 公开双向及重标号正向，显式写出全部数值 locants的完整 homogeneous 名称拒绝，少一个 `S` 的 acid word 拒绝。首轮被旧入口防护挡住；修正后定向用例 1/1 通过（测试体 92.00 秒，命令总计 102.1 秒，含 8.65 秒重编译）。完整 `p67_2_2_` 子集随后 35/35 明确通过（测试体 593.52 秒，命令总计 595.8 秒）。编译、`git diff --check` 通过；普通 Clippy 未在新增区段产生告警。测试只是这条规范组合及既有窄路径的回归证据，不是 P-67.2.2 或章节完成证据。当前边界仍包括 64-center 上限、非 phosphoric higher families、peroxo/取代 imido 和其他未进入 exact profiles 的 composition。本增量不需要 PubChem，因为规范文字与结构式已唯一确定图。

### 2026-08-09 P-67.1.4.5 halogen-acid prefix composition 增量

直接重新打开并人工阅读规范 PDF p. 712 的完整 P-67.1.4.5。该页先列 `chlorosyl`、`thiochlorosyl`、`chloryl`、`perchloryl`，随后明确规定相应 Br、F、I groups 以同样方式命名；同节交叉引用的 Table 5.1 已直接支持 O/S/Se/Te chalcogen analogues。原 prefix 内核虽然已经实现 F/Cl/Br/I × 1～3 个 O/S/Se/Te ligand 的组成与 free-valence topology，但 complete-molecule 路径只接受印刷 `bromosylbenzene`，所以规则没有真正进入一般公开消费路径。

现把同一 prefix graph 的 halogen-center 单自由价真实接到 benzene C-1：单 ligand 保持规范图的 center-E single bond，二/三 ligand 使用现有 prefix graph 的 double-bond roles；正向从完整图的 halogen center 与每个 O/S/Se/Te neighbor 恢复 canonical prefix，逆向先用同一 prefix parser 拒绝错误词序/倍数词，再消费自由价并构造完整 aromatic graph。旧 `bromosylbenzene` 精确 API 继续保留兼容，但公开 route 已改用组成化入口。

新增 `fluorosylbenzene`、`thiofluorosylbenzene`、`selenochlorylbenzene`、`dithiobromylbenzene`、`tritelluroperiodylbenzene` 的 direct 与公开双向用例，并继续验证印刷 C6H5-BrO 的连接点确为 Br 而不是 O。定向组成用例 1/1 通过（测试体 39.30 秒，命令总计 61.8 秒，含 20.88 秒重编译）；完整 `p67_1_4_5` 过滤子集 3/3 通过（测试体 41.77 秒，命令总计约 42 秒）。`cargo check`、`git diff --check` 通过；普通 Clippy 未在 `p67_prefixes.rs` 新增区段产生告警，`-D warnings` 全库运行因 211 个既有告警失败，未把它误报为本增量失败。测试只作规则实现与旧路径回归证据，不是 P-67.1.4.5、P-67 或第六章完成证据。其他 parent 的统一 substitutive composer 仍是边界。本增量不需要 PubChem。

同轮还重新人工阅读 p. 707 与 p. 722，确认 p. 707 明列的 phosphanyl ligand 已被当前 typed vocabulary 覆盖；arsanyl、stibanediyl、phosphanylidene、boranylidene 是不同 center/free-valence type，不能塞入 phosphanyl parser。p. 722 两个 P-O-P 名称由具体两端 acid/amide class 决定，不能把现有 phosphanyl ligand pairs 机械替换进去。随后直接重读 pp. 700-701 的 P-67.1.2.6.2 与 p. 713 的 P-67.1.5.2：四类比较算法本身没有类别数上限，但唯一四 OH parent silicic acid 的 amide/hydrazide 必须改走 silane substitutive nomenclature，因此仍保留现有 four-class functional-class 拒绝，等待统一 silane composer，而不是生成伪 `silicic ...amide` 名称。

### 2026-08-09 P-67.1.4.2 parent-hydride halogen ligand 增量

直接重新打开并人工阅读规范 PDF pp. 708-709 的完整 P-67.1.4.2。正文要求 boron/silicon acid groups 通过 parent hydrides `borane`/`silane` 的 substitutive nomenclature 形成，而不是限于印刷 ligand 表；同轮已直接复核 p. 707 的 `chloroarsanyl`，仓内 P-68 规范路径还直接给出 `(difluoroboranyl)tri(methyl)silane`，因此 F/Cl/Br/I 是同一 parent-hydride substituent class，而不是只允许 `chloro`。本批只扩 halogen class；normal higher alkoxy 与更广 chalcogen/organyl 仍保留为边界。

原 parent-hydride prefix composer 的单个 `chloro` 计数槽现拆成按 simple-prefix alphabetic order 排列的 bromo/chloro/fluoro/iodo 槽，并继续与 amino/hydroxy/methoxy/oxo/sulfanyl、center implicit H、free-valence weight 共同执行 B=3、Si=4、N/P/As/Sb=3/5 的真实价态校验。正向从 graph 的实际 center-X 键恢复各卤素计数；逆向从 canonical name 重建各元素节点，错误的 `fluorobromo...` 次序因正向回验不一致而拒绝。为避免新增槽使旧 inverse 全组合枚举爆炸，候选生成现先按名称实际出现的 ligand word 预筛；retained `borono` 单独允许被省略的 hydroxy 槽。

新增 `difluoroboranyl`、`bromofluoroboranyl`、`bromochlorofluorosilyl`、`triiodosilyl`、`aminoiodosilanediyl` 的公开双向用例，以及 `fluorobromoboranyl` 反序拒绝。120 秒 wrapper 两次超时，第一次发生在预筛前，第二次是含二十余既有 public roundtrips 的整项测试仍超过时限；预筛后以 300 秒时限运行，定向测试 1/1 明确通过（测试体 127.96 秒，命令总计 129.2 秒）。`cargo check`、`git diff --check` 通过；测试耗时与数量只作回归记录，不是 P-67.1.4.2 或章节完成证据。本增量不需要 PubChem。

### 2026-08-09 P-67.1.4.2 normal alkoxy ligand 增量

沿同一直接阅读的 P-67.1.4.2 pp. 708-709 继续处理印刷 `methoxyboranyl` 与 `trimethoxysilyl`。这些词是 borane/silane 上的普通 substituent，不是保留的 acid-acyl ligand；结合项目内已复核 P-14 normal alkyl/alkoxy 词根，本批把同一种 normal alkoxy 从 C1 扩至 C20。不同 alkoxy 链长共存会涉及更复杂的逐项 multiplier/enclosure 组合，本批显式拒绝而不猜测。

正向不再把 single-bonded center-O-C 只识别为 O-CH3，而是沿 O-C-C... 逐原子验证：全为 single bond、无支链/环、首/中间 C 为 CH2、terminal C 为 CH3、总长 C1～C20；每条链的全部 atom id 都必须被消费。实际 alkoxy word 与 amino/halogen/hydroxy/oxo/sulfanyl 一起按完整 simple-prefix word 排序，因此 `chloro` 与 `decyloxy` 的先后不是固定槽位。逆向先把唯一 higher normal alkoxy word canonical 地映射为 methoxy 骨架，复用 parent-hydride valence/free-valence parser，再把每条真实 O-CH3 扩成指定长度并以正向 canonical name 回验；没有枚举碳骨架。

新增 `ethoxyboranyl`、`diethoxyboranyl`、`triethoxysilyl`、`aminoethoxysilyl`、`chlorodecyloxysilyl`、`triicosyloxysilyl` 的公开双向用例，以及 `ethoxychlorosilyl` 错误字母次序拒绝。编译与 `git diff --check` 先通过；含全部既有 P-67.1.4.2 public roundtrips 的定向测试 1/1 明确通过（测试体 197.88 秒，命令总计 225.7 秒，其中重编译 22.83 秒）。普通 Clippy 未在新增区段产生告警。测试只作真实 O-C chain 路径与旧词汇的回归证据，不是 P-67.1.4.2 或章节完成证据。本增量不需要 PubChem。

### 2026-08-09 P-67.1.4.2 Se/Te ligand 与公开路由优先级增量

继续应用直接阅读的 P-67.1.4.2 pp. 708-709 中 “boron and silicon mononuclear acids and their analogues” 的 parent-hydride substitutive operation。印刷 `dihydroxy(sulfanyl)silyl` 的 center-SH 单键角色现扩到同族 center-SeH/TeH；这仍是相同自由价/价态规则，不引入 organyl 或 peroxy 配体。正向按实际原子序数区分 selanyl/sulfanyl/tellanyl，并把完整 ligand word 与其他 simple prefixes 排序；单个复杂 chalcogen ligand 与其他类共存时加括号，相同多个使用 `bis`/`tris`/`tetrakis`。逆向重建真实 SeH/TeH atom，而不是把新词当作 sulfanyl alias。

首次整项测试在 `bis(selanyl)boranyl` 失败：P-67 direct inverse/forward 均正确，但公开名称在到达 P-67 前被 P-68 broader Group 13 parser 抢先标成 `Systematic`。现只把“完整输入自身以 boranyl/boranediyl/.../silyl/silanediyl/... 结尾且确由 P-67.1.4.2 parser 重建”的 exact prefix 路由提前；`(difluoroboranyl)tri(methyl)silane` 等 embedded-prefix 完整 P-68 分子不匹配这些 suffix，仍进入后续 P-68 route。

新增 `bis(selanyl)boranyl`、`bis(tellanyl)boranyl`、`dihydroxy(selanyl)silyl`、`dihydroxy(tellanyl)silyl`、`ethoxy(selanyl)silanediyl` 的 direct 与公开双向用例。修复后新增子集 1/1 通过（测试体 37.62 秒，命令总计 51.1 秒，含 12.01 秒重编译）；完整 `p67_1_4_2` 过滤子集 2/2 通过（测试体 254.76 秒，命令总计 255.9 秒）。测试只作真实 chalcogen atom path、路由类别与既有词汇的回归证据，不是本节或章节完成证据。本增量不需要 PubChem。

### 2026-08-09 P-67.1.4.4.1 homogeneous chalcogen-acyl profile 增量

直接重新打开并人工阅读规范 PDF pp. 710-711 的完整 P-67.1.4.4.1，再按其明确交叉引用直接阅读 pp. 604-606 的 P-65.3.2.2-.3。P-67 的 method (1) 调用 P-65.3.2.3 的 infix/concatenation 机制，并非把任意 P-67.1.2 酸名机械改尾缀。P-65.3.2.3 明确给出 S/Se/Te 的高价二双键和低价一双键 mononuclear acyl bases，允许以 =S、=Se、=Te、=NH、=N-NH2 infix 修改；P-67 p. 711 同时明确 method (2) 不可用于 sulfurous、selenic、selenous、telluric、tellurous acids，因为会产生歧义。由此撤回了未经规范支持、试图把 `sulfonoselenoic acid` 送入普通酸名改尾缀路径的实验，没有把猜测保留在代码或测试中。

共享 `p65_chalcogen_acyl` 内核现按真实中心与双键配体 profile 组合 preferred divalent prefixes：S/Se/Te 三种中心；高价/低价母体；单一 replacement kind 的一次替换，以及高价母体上的同种双替换。词形由母体 stem、必要的连接 `o`、`di` 与 thio/seleno/telluro/imido/hydrazono infix 导出；正向一次遍历自由价 topology、中心及配体连接，反向只接受组合器产生的 canonical name 并构造唯一真实图。本段记录时不同 replacement kind 共存的 infix 排序尚未完成交叉复核；该边界已由紧随其后的增量闭合。既有 P-65 public route 本来就先于 P-67 acid-prefix route；本增量扩展的是该真实共享内核并附加 P-67.1.4.4.1 决策，不重复增加另一条孤立路由。

新增 `sulfonoselenoyl`、`sulfonodiselenoyl`、`selenonotelluroyl`、`selenonoditelluroyl`、`telluronimidoyl`、`telluronodiimidoyl`、`seleninohydrazonoyl` 的公开双向用例，并拒绝尚未复核不同 infix 排序的 `sulfonoselenotelluroyl`。定向新增用例首轮 1/1 通过（测试体 55.64 秒，命令总计 84.66 秒，含 28.54 秒重编译）；P-65 既有 typed-free-valence 用例与 P-67 十三个印刷词形用例随后分别通过（测试体 36.28 秒与 90.74 秒）。把正向从候选图同构枚举改为一次图遍历后，编译检查 13.91 秒通过；两个 P-67.1.4.4.1 用例并行运行 2/2 通过（测试体 101.15 秒，命令总计 122.21 秒，含 20.37 秒重编译）。这些测试仅是本组合路径及旧词形的回归证据，不是 P-67.1.4.4、P-67 或第六章完成证据。本增量不需要 PubChem，因为规范文字与结构式已唯一确定图；复杂结构仍可按用户授权用 PubChem 系统名辅助恢复，但规范判断保持来自 PDF。

### 2026-08-09 P-67.1.4.4.1 unlike replacement-infix 增量

为闭合上一增量留下的不同 infix 排序边界，直接打开并人工阅读规范 PDF pp. 111-112 的 P-15.5.2。正文明确规定两个或更多不同 replacement prefixes/infixes 必须在名称中按字母顺序引用，并明确允许这些 affix 的组合用于 suffix functional replacement；这与 p. 605 的 `selenonimidothioyl` 和同页 P-65.3.1 既有 `selenonohydrazonimidothioic acid` 相互印证。后者还直接确定 hydrazono 后接 imido 时删除前者末尾 `o`，形成 `hydrazonimido`，而不是保留未经证实的元音连写。

共享组合器现为每个 S/Se/Te 高价中心生成五种 replacement ligand 中任意两个不同成员的真实双键配体图。渲染先按裸 infix word 排序（hydrazono、imido、seleno、telluro、thio），不让 multiplier 影响顺序；随后执行首 infix connector 与 hydrazono/imido 缩合。反向只从同一 canonical profile 表构造图，所以反序拼写不能靠解析顺序进入公开路径。低价母体只有一个双键配体，不存在异种双 infix 组合。

新增 `sulfonoselenothioyl`、`selenonimidotelluroyl`、`telluronohydrazonoselenoyl`、`sulfonohydrazonimidoyl` 和印刷 `selenonimidothioyl` 的公开双向用例，并拒绝 `sulfonothioselenoyl` 与 `sulfonoimidohydrazonoyl`。定向用例 1/1 通过（测试体 49.20 秒，命令总计 65.72 秒，含 16.04 秒重编译）；完整三个 P-67.1.4.4.1 用例随后 3/3 通过（测试体 85.90 秒，命令总计 85.97 秒）。普通 Clippy 用时 6.63 秒，未在改动文件产生新警告；仓库其余既有警告不计为本增量结果。测试仅是字母排序、缩合和公开图往返的回归证据，不是 P-67.1.4.4 或章节完成证据。本增量不需要 PubChem。

### 2026-08-09 P-67.1.4.4.1 halogen/hydro concatenation 增量

继续应用已直接人工阅读的 P-65.3.2.3（PDF pp. 605-606）：正文明确规定 characteristic-group prefixes 可接到二价 mononuclear acyl group names 上，并明确 `hydro` 可用于 H；印刷例给出 `chlorosulfonyl`、`chlorosulfinyl`、`hydrosulfinyl`、`hydroselenonyl`。本增量只推广结构身份明确的 F/Cl/Br/I 与 H，不把尚未逐类处理连接原子的 pseudohalo 或复杂 characteristic group 一并猜测推广。

共享 concatenated-acyl 内核现在从任意已支持的 S/Se/Te 高/低价及 functional-replacement divalent base 出发：反向先解析规范 base name，把一个中心单自由价消耗为真实 center-X 单键或 center-H implicit hydrogen，并保留另一个 typed single free valence；正向从唯一自由价中心识别 H 或末端 F/Cl/Br/I，移除该连接后恢复两个自由价，再调用同一 divalent-base 图分析器得到 canonical base name。由此新路径不是独立字符串表，也不会把 halogen attachment 错放在双键配体或 terminal hydrazono nitrogen 上。

首次新增用例在 `fluorosulfonyl` 暴露既有 P-65.5.4 图同时使用 sulfur doublet radical 与 typed free valence，导致公开聚合器把同一名称报告为两个非同构结构。现已把旧图统一为非自由基 sulfur：剩余 attachment 只由 typed free-valence topology 表达；P-65.5.4 的纯 `...sulfonyl` compound-prefix 结果同时附加 P-67.1.4.4.1 交叉决策，完整 P-65 分子名称不受该判定影响。修正后的 `fluorosulfonyl`、`bromosulfinothioyl`、`iodoselenonimidoyl`、`chlorotelluronohydrazonimidoyl`、`hydroseleninothioyl` 均公开双向，并拒绝 `sulfonylfluoro` 与把 hydro/halogen 双重接入同一剩余位点的拼法。

新增定向用例修正后 1/1 通过（测试体 53.60 秒，命令总计 62.11 秒，含 8.04 秒重编译）；P-65.5.4 原用例随后测试体 138.23 秒通过，四个 P-67.1.4.4.1 用例测试体 87.42 秒通过，组合命令总计 227.81 秒（含 1.60 秒重编译）。普通 Clippy 用时 6.44 秒，本增量新增区域无警告；输出提到 `p65_halide_substituents.rs:163` 的旧 `collapsible_if`，不在本次改动行。测试只证明本连接操作、旧 Table 6.3 路由和已有 P-67 词形未回归，不是本节或章节完成证据。本增量不需要 PubChem。

### 2026-08-09 P-67.1.4.4.1 Table 6.3 pseudohalo concatenation 增量

继续沿规范交叉引用直接复用已人工复核的 P-65.5.4 method (2)（PDF pp. 610-611）：halo or pseudohalo prefix 必须与 appropriate divalent acyl group 连接。旧实现虽已把 Table 6.3 全部十一类生成到 `sulfonyl`，但其他 S/Se/Te 高/低价及 functional-replacement acyl bases 仍没有消费这条通则。本增量复用 `p65_acyl_classes` 的同一 class vocabulary、近端原子、形式电荷和真实键图，不另造 pseudohalo 字符串表。

反向按最长 class prefix 匹配 Table 6.3 后解析完整 divalent base name，消费 base 的一个中心自由价，把 class free-valence graph 的近端原子通过真实单键接到中心，并保留另一个 typed free valence。正向从唯一自由价中心找到唯一 single-bond attachment branch，在排除中心后遍历整条支路，给近端原子恢复一个 typed free valence，再与十一种 class graph 做小范围同构识别；随后完整删除支路、恢复中心两个自由价，并交回共享 divalent-base 分析器。这样 azide、C-bound cyanide、带形式电荷的 N-bound isocyanide，以及 N=C=O/S/Se/Te 的四种 isochalcogenocyanate 连接点均不会被混同。

新增 `azidoselenonothioyl`、`cyanosulfinimidoyl`、`isocyanatotelluronyl`、`isothiocyanatoselenonimidothioyl`、`isotellurocyanatosulfonohydrazonimidoyl` 与既有 `cyanosulfonyl` 的公开双向用例，并拒绝后置 class、错误 `cyanido` prefix 等非规范词形。定向用例 1/1 通过（测试体 104.73 秒，命令总计 122.74 秒，含 17.50 秒重编译）；P-65.5.4 原用例随后测试体 118.20 秒通过，四个 P-67.1.4.4.1 用例测试体 119.72 秒通过，组合命令总计 240 秒（含 1.58 秒重编译）。普通 Clippy 用时 6.60 秒，本增量新增区域无警告；仍只报告 `p65_halide_substituents.rs:163` 的既有 `collapsible_if`。测试只证明 Table 6.3 支路连接、共享路由与已有词形未回归，不是本节或章节完成证据。本增量不需要 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal alkoxy concatenation 增量

继续人工对照 P-65.3.2.3（PDF pp. 605-606）的 `methoxysulfonyl` 与 `S-methoxysulfinimidoyl`。前者确定 center-O-alkyl concatenation；后者同时表明含 imido nitrogen 时必须用 `S-` element locant 指明 methoxy 位于 sulfur，而不能把无 locant `methoxysulfinimidoyl` 当作同一通用词形。本增量因此只把无 imido/hydrazono 配体的 base 扩到项目共享 normal C1～C20 alkoxy 词根，保留含氮 base 的 element-locant 一般化边界；印刷 `S-methoxysulfinimidoyl` 继续走精确路径。

反向从名称开头解析 `methoxy`～`butoxy` 或 C5～C20 `...yloxy`，构造真实 center-O-CH2-...-CH3 支路并保留一个中心自由价。正向在 Table 6.3 支路识别失败后检查同一 attachment branch：近端必须是中性 O；所有键必须为单键；碳链无支化、无环；内部碳为 CH2、末端为 CH3；整条支路必须完全消费且长度不超过 20。随后删除支路、恢复二价 base 并由共享分析器生成完整 base name；若 base 含 imido/hydrazono，明确不生成无 element-locant 名称。

新增 `ethoxysulfonyl`、`decyloxysulfinothioyl`、`icosyloxyselenonoditelluroyl`、`pentyloxytelluronoselenothioyl` 的公开双向用例，并拒绝无 locant 含氮 base、C21 与后置 alkoxy。定向用例 1/1 通过（测试体 51.46 秒，命令总计 83.55 秒，含 31.54 秒重编译）；P-65 concatenated-prefix 原用例随后测试体 67.08 秒通过，五个 P-67.1.4.4.1 用例测试体 132.82 秒通过，组合命令总计 202.20 秒（含 1.67 秒重编译）。普通 Clippy 用时 14.63 秒，本增量新增区域无警告；仍只报告 `p65_halide_substituents.rs:163` 的既有 `collapsible_if`。测试只证明 normal-chain graph operation 与旧精确路径未回归，不是本节或章节完成证据。本增量不需要 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal acyloxy concatenation 增量

直接打开并人工阅读规范 PDF p. 613 的 P-65.6.3.2.3 及 p. 614 的承接例；正文把 `R-C(O)-O-` 明确定义为 `acyloxy` prefix，并规定系统名 `acetyloxy` 优先于仅可用于一般命名的缩合名 `acetoxy`。这与已直接复核的 P-65.3.2.3（PDF pp. 605-606）印刷首选 `(acetyloxy)sulfonyl` 相互确定了结构方向、括号和 name kind。由此只把无 imido/hydrazono 配体的 divalent base 扩为 normal C1～C20 acyloxy；含氮 base 仍保留 `E-acyloxy` element-locant 边界，既有一般名 `acetoxysulfonyl` 继续走精确路径。

反向从名称开头解析带括号的 `formyloxy`、`acetyloxy` 或 C3～C20 `...anoyloxy`，构造真实 center-O-C(=O)-normal-chain 支路并保留一个中心 typed single free valence。正向在 Table 6.3 与 normal alkoxy 识别失败后检查同一完整支路：近端必须为中性 O；羰基必须恰有一个 =O；C1 羰基碳带 H，C2～C20 的其余碳必须构成无支化、无环的 CH2...CH3 单键链；整条支路的所有原子必须被完全消费。随后删除支路、恢复二价 base 的两个中心自由价，并由共享分析器恢复 canonical base name；输出始终保留 `(acyloxy)` 括号，且不把 `acetoxy` 一般名外推到其他酸。

新增 `(formyloxy)sulfonyl`、`(propanoyloxy)sulfinothioyl`、`(icosanoyloxy)selenonoditelluroyl`、`(pentanoyloxy)telluronoselenothioyl` 的公开双向用例，并拒绝无 locant 含氮 base、C21、无括号及后置拼法。定向用例 1/1 通过（测试体 53.91 秒，命令总计 54.9 秒；首次误用包级过滤命令已明确记为 242.1 秒超时，仅完成编译并枚举无关测试，不计为通过证据）。P-65 concatenated-prefix 原用例测试体 77.53 秒通过；全部六个 P-67.1.4.4.1 回归测试体 137.08 秒通过。`cargo check` 10.73 秒通过，普通 Clippy 8.04 秒完成并仍报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明该 acyloxy 图操作与既有公开路径未回归，不是 P-67.1.4.4 或第六章完成证据。本增量的结构由规范文字和简单线式唯一确定，未使用 PubChem；复杂印刷结构仍可按用户授权用 PubChem 系统名辅助恢复，但规范判断必须来自 PDF。

### 2026-08-09 P-67.1.4.4.1 amino concatenation 增量

再次直接查看 P-65.3.2.3（PDF pp. 605-606）的完整承接段与例表。正文规定 characteristic-group prefixes 可接到这些二价 mononuclear acyl group names，并说明该传统方法生成 preferred IUPAC names；紧随其后的例表把 `H2N-SO2-` 命名为保留首选 `sulfamoyl`，把 `aminosulfonyl` 列为一般替代。这既支持 `amino + divalent base` 的通则，也明确禁止用生成式首选名覆盖 sulfonyl 的保留例外。含 imido/hydrazono 的 base 可能同时提供氮连接位置，本增量继续保留 element-locant 一般化边界，不生成无 locant 的歧义名称。

共享 attachment 图操作新增中性 `-NH2` 支路：反向只对无 imido/hydrazono 的 canonical divalent base 消费一个中心自由价，建立真实 center-N 单键并保留另一个 typed single free valence；正向只接受从中心拆出的完整单原子中性 NH2 支路，删除后恢复二价 base 并重新分析 canonical name。若 base 为 sulfonyl，首选输出显式改为 `sulfamoyl`；既有 Systematic 路径仍输出 `aminosulfonyl`。因此保留名、一般名和其他生成式 amino base 均来自同一真实图，而不是彼此独立的字符串别名。

新增 `aminosulfinyl`、`aminoselenonyl`、`aminotelluronoselenothioyl` 与 `sulfamoyl` 的公开双向用例，并拒绝 Preferred `aminosulfonyl`、无 element-locant 含氮 base 及后置 amino。定向用例 1/1 通过（测试体 39.30 秒，命令总计 56 秒，含 15.31 秒重编译）；P-65 concatenated-prefix 原用例测试体 70.30 秒通过；全部七个 P-67.1.4.4.1 回归测试体 115.64 秒通过。`cargo check` 2.93 秒通过，普通 Clippy 7.26 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明 amino 支路、name-kind 分工与其他 attachment 路径未回归，不是本节或章节完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal alkylchalcogenyl concatenation 增量

直接打开并人工阅读 P-63.2.5（PDF pp. 536-537）：方法 (1) 明确把 `R-sulfanyl`、`R-selanyl`、`R-tellanyl` 定为可接到任意母体原子的 compulsory prefixes，并说明该 substitutive method 生成 preferred IUPAC names；`R-thio/R-seleno/R-telluro` 仅可用于一般命名。结合 P-65.3.2.3 的 characteristic-prefix 拼接通则，以及 P-65.6.3.2.3 承接例中真实印刷的 `[(phenylsulfanyl)sulfonyl]`，本增量生成无 imido/hydrazono base 上的 normal C1～C20 alkyl-sulfanyl/selanyl/tellanyl，保留完整复合前缀括号；branched/cyclic/aryl/functionalized R 与含氮 base 的 element locant 仍未一般化。

反向从括号内的 normal alkyl 词根和 compulsory chalcogenyl suffix 构造真实 center-E-C...C 支路；E 为 S/Se/Te，碳链限 C1～C20、全单键、无支化/无环、内部 CH2、末端 CH3，并保留另一个中心 typed free valence。正向从中心拆出完整支路后验证同一图约束，恢复二价 base 的两个中心自由价，再由共享分析器组合 canonical base name。Table 6.3 仍先按完整 class graph 识别，因此 N=C=S/Se/Te 等 pseudohalo 支路不会被误判为 alkylchalcogenyl。

新增 `(methylsulfanyl)sulfonyl`、`(decylselanyl)sulfinothioyl`、`(icosyltellanyl)selenonoditelluroyl`、`(pentylsulfanyl)telluronoselenothioyl` 的公开双向用例，并拒绝无 locant 含氮 base、C21、无括号、一般 `thio` 词形及反序。定向用例 1/1 通过（测试体 65.19 秒，命令总计 83.8 秒，含 17.16 秒重编译）；P-65 concatenated-prefix 原用例测试体 93.25 秒通过；全部八个 P-67.1.4.4.1 回归测试体 152.61 秒通过。`cargo check` 4.01 秒通过，普通 Clippy 9.57 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明该真实支路与现有 attachment 路由未回归，不是本节或章节完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 element-locanted normal alkoxy 增量

直接打开并人工阅读 P-14.3.1-.2（PDF pp. 65-66）：规范把斜体 O/N/P 等元素符号列为正式 locant，并规定 locant 必须紧邻它所修饰的名称部分。再与 P-65.3.2.3（PDF p. 606）印刷 `S-methoxysulfinimidoyl` 对照，可确定含 imido/hydrazono nitrogen 的 base 上，中心 chalcogen 的 alkoxy attachment 需在 `alkoxy` 前写中心元素 locant。本增量只推广该有直接范式的 alkoxy 子族；amino、acyloxy、alkylchalcogenyl 的含氮 element-locant 仍未一般化。

反向解析 `S-`/`Se-`/`Te-` + normal C1～C20 alkoxy + canonical nitrogenous divalent base，重建 center-O-normal-chain 支路，并验证 locant 元素与 base 真实中心原子序数一致。正向复用同一支路分析器；当 base 含 imido/hydrazono 且 attachment 确为 alkoxy 时，按中心原子生成元素 locant，否则无歧义 base 仍不加 locant。既有精确 `S-methoxysulfinimidoyl` 因而与生成路径返回同一真实图和同一 canonical name，没有形成非同构别名。

新增 `S-ethoxysulfinimidoyl`、`Se-decyloxyselenonohydrazonoyl`、`Te-icosyloxytelluronohydrazonimidoyl` 与印刷 `S-methoxysulfinimidoyl` 的公开双向用例，并拒绝错误中心符号、漏 locant、无歧义 base 的多余 locant 和 C21。定向用例 1/1 通过（测试体 52.33 秒，命令总计 79.7 秒，含 25.84 秒重编译）；P-65 concatenated-prefix 原用例测试体 75.88 秒通过；全部九个 P-67.1.4.4.1 回归测试体 119.30 秒通过。`cargo check` 13.50 秒通过，普通 Clippy 16.63 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明该元素位次图路径与既有 attachment 路由未回归，不是本节或章节完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 element-locanted amino 增量

直接打开并人工阅读 P-66.4.1.3.4（PDF pp. 669-670）。正文明确规定 sulfonimidamide/sulfinimidamide 及相应 selenium/tellurium suffix 的 substituent prefixes 由 `amino` 与适当 acyl group 拼接；例表明列 `S-aminosulfonimidoyl`、`S-aminosulfonodiimidoyl`、`S-aminosulfinimidoyl`，并专门说明斜体 `S` locant 用于避免把取代误解为发生在 imido nitrogen。由“相应 Se/Te suffix”与 P-14.3 元素 locant 通则可直接把同一操作用于真实 Se/Te 中心。

反向解析 `S-`/`Se-`/`Te-` + `amino` + canonical nitrogenous divalent base，建立真实 center-NH2 单键并校验 locant 元素与 base 中心原子相同。正向只在 amino attachment 与 imido/hydrazono base 共存时添加中心元素 locant；无含氮配体的 `aminosulfinyl` 等仍不加 locant，`sulfamoyl/aminosulfonyl` 的 Preferred/Systematic 分工也不改变。

新增规范三个 S 名称以及 `Se-aminoselenonohydrazonoyl`、`Te-aminotelluronohydrazonimidoyl` 的公开双向用例，并拒绝错误中心符号、漏 locant 和无歧义 base 的多余 locant。定向用例 1/1 通过（测试体 49.41 秒，命令总计 62.7 秒，含 11.85 秒重编译）；P-65 concatenated-prefix 原用例测试体 73.01 秒通过；全部十个 P-67.1.4.4.1 回归测试体 121.04 秒通过。`cargo check` 3.59 秒通过，普通 Clippy 7.20 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明该 amino 元素位次路径与既有 name-kind/attachment 路由未回归，不是本节或章节完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal N-substituted amino 增量

直接打开并人工阅读 P-66.1.1.4.2（PDF p. 644）。规范明确覆盖 `-SO2-NH2`、`-SO-NH2` 及 Se/Te analogues：sulfonamide 的 preferred prefix 使用 sulfamoyl 方法，其他五个全氧 base 的 preferred prefix 只能使用 `(amino...)sulfonyl/sulfinyl/selenonyl/seleninyl/telluronyl/tellurinyl` 方法。印刷例直接给出 `dimethylsulfamoyl`、`phenylsulfamoyl`、`(dimethylamino)sulfonyl` 一般替代和首选 `(methylamino)sulfinyl`。本增量只生成 normal C1～C20 单 N-alkyl 与两条相同 normal 链的 N,N-dialkyl 子族；不同双链、branched/cyclic/aryl/functionalized substituent 和 functional-replacement base 仍未外推。

反向对 sulfonyl 接受 `alkylsulfamoyl/dialkylsulfamoyl`，对其他五个 base 接受带括号的 `(alkylamino)/(dialkylamino)+base`，并构造真实 center-N、N-C 及一条或两条独立碳链。正向从 attachment branch 验证中性 N 的氢数、N 上一条或两条碳链、每条链全单键/无支化/无环/内部 CH2/末端 CH3、两条链长度相同且所有支路原子完全消费；随后恢复二价 base。只有规范明定的六个全氧 base 进入该命名分支。

新增 `methylsulfamoyl`、`diicosylsulfamoyl`、`(methylamino)sulfinyl`、`(dimethylamino)sulfinyl`、`(didecylamino)selenonyl`、`(icosylamino)tellurinyl` 的公开双向用例，并拒绝缺括号、不同 normal 双链、functional-replacement base 与 C21。首轮负例把合法 `(dimethylamino)sulfinyl` 错列为拒绝项而失败；规范复核后将其移入正例，修正后定向用例 1/1 通过（测试体 70.47 秒，命令总计 73.9 秒）。P-65 concatenated-prefix 原用例测试体 92.55 秒通过；全部十一个 P-67.1.4.4.1 回归测试体 139.63 秒通过。`cargo check` 5.32 秒通过，普通 Clippy 6.87 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明该 N-substituted amino 图路径与既有 attachment 路由未回归，不是本节或章节完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 phenylamino 增量

继续直接人工阅读 P-66.1.1.4.2（PDF p. 644）的完整例表。规范明确把 `phenylsulfamoyl` 列为 sulfonyl 家族的 preferred prefix，并把 `(phenylamino)sulfonyl` 列为 method (3) 的替代名称；同一段又规定 sulfinyl 以及 Se/Te 的五个对应全氧 base 只能用 method (3) 形成 preferred prefix。因此本增量对 sulfonyl 只接受首选保留式 `phenylsulfamoyl`，对 sulfinyl/selenonyl/seleninyl/telluronyl/tellurinyl 接受带括号的 `(phenylamino)...`；不把 sulfonyl 的一般替代拼法当作 Preferred，也不外推到 functional-replacement base。

反向从名称构造真实 center-NH-C6H5 支路：N 为中性并带一个隐式氢，六个碳以芳香键闭环，连接 N 的 ipso carbon 无氢，其余五个碳各带一个氢；中心另保留一个 typed single free valence。正向从中心拆出完整支路后，将它与同一苯氨基规范图做同构核验，再恢复二价 base 并由共享分析器生成规范名称。由此苯基不是标签或分类器结果，而是由公开 name-to-graph 与 graph-to-name 两条路径共同消费的实际芳香图。

新增 `phenylsulfamoyl`、`(phenylamino)sulfinyl`、`(phenylamino)selenonyl`、`(phenylamino)tellurinyl` 的公开双向用例，并拒绝 Preferred `(phenylamino)sulfonyl`、漏括号及 functional-replacement base。定向用例 1/1 通过（测试体 47.02 秒，命令总计 65.3 秒，含 16.64 秒重编译）；P-65 concatenated-prefix 原用例测试体 76.21 秒通过；全部十二个 P-67.1.4.4.1 回归测试体 123.45 秒通过。`cargo check` 3.69 秒通过；普通 Clippy 初次显示 212 条警告，定位到本增量两个相同拒绝分支后已合并，复验恢复为仓库既有 211 条且本改动文件无警告；`git diff --check` 通过。测试只证明该 phenylamino 芳香支路与既有 attachment/name-kind 路由未回归，不是 P-67.1.4.4 或第六章完成证据。结构由规范线式唯一确定，本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 mixed normal N,N-dialkylamino 增量

直接人工打开并连读 PDF pp. 644-645。P-66.1.1.4.1.1 的印刷结构 `-CO-N(CH3)-C6H5` 明确给出 method (2) `methyl(phenyl)carbamoyl` 与 method (3) `{[methyl(phenyl)amino]carbonyl}`；紧接的 P-66.1.1.4.2 明说 `-SO2-NH2`、`-SO-NH2` 及 Se/Te analogues 采用与上述 carbonamide 对应的 methods (2)/(3)。结合已直接复核的 P-14.5/P-14.5.1 detachable-prefix 字母排序，本增量将原先只允许两条相同 normal chain 的 N,N-dialkylamino 扩为两个独立 normal C1～C20 chain；不同 group 以完整 alkyl word 字母排序并包围第二项，相同 group 仍用 `di`。这只闭合 normal/normal pair，不外推 alkyl/phenyl、branched、cyclic 或 functionalized pair。

反向不再枚举“单链或相同双链”两个 profile，而是从一个单链或两个无序 normal-chain 长度生成规范词形；sulfonyl family 去掉末尾 `amino` 后形成 `...sulfamoyl`，其余五个全氧 base 保留 `(...amino)` 括号。图构造在中心与中性 N 之间建立单键，并从 N 独立生长一条或两条全单键 normal carbon chain。正向从 attachment branch 验证 N 的隐式氢数、两条链各自无支化/无环、内部 CH2/末端 CH3、C1～C20 范围及整支路完全消费，然后按同一字母规则恢复名称；两条链不再被强制等长。

新增 `ethyl(methyl)sulfamoyl`、`(ethyl(methyl)amino)selenonyl` 与 `(butyl(icosyl)amino)tellurinyl` 的公开双向用例，并拒绝无括号拼接及反字母顺序 `(methyl(ethyl)amino)selenonyl`。定向用例 1/1 通过（测试体 99.44 秒，命令总计 116.51 秒，含 16.53 秒重编译）；相邻 phenylamino 用例测试体 46.85 秒通过，P-65 concatenated-prefix 原用例测试体 61.71 秒通过；全部十二个 P-67.1.4.4.1 回归测试体 121.55 秒通过。`cargo check` 3.26 秒通过；普通 Clippy 9.83 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明该 mixed normal pair 图路径与相邻路由未回归，不是 P-67.1.4.4 或第六章完成证据。本增量结构简单且由规范图与名称唯一确定，未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal alkyl/phenyl N,N-amino 增量

沿刚刚直接人工打开的 PDF pp. 644-645 继续处理同一印刷范式。P-66.1.1.4.1.1 的实际 `-CO-N(CH3)-C6H5` 结构与 `methyl(phenyl)carbamoyl` / `{[methyl(phenyl)amino]carbonyl}` 名称直接确定 normal alkyl/phenyl mixed N,N attachment、复合组括号和字母顺序；P-66.1.1.4.2 明确把硫/硒/碲六个全氧 base 的 methods (2)/(3) 对应到前一 carbamoyl 方法。本增量据此生成 normal C1～C20 alkyl + phenyl，而不把单个 phenyl 例外推为任意 aryl、heteroaryl 或多环基团。

反向从按完整 group word 排序的 `alkyl(phenyl)amino` 或 `phenyl(alkyl)amino` 构造中性三级 N：一侧为 C1～C20 全单键 normal chain，另一侧为六碳芳香环，N 再以单键接到 chalcogen center，中心保留另一个 typed single free valence。sulfonyl family 生成去掉 `amino` 的 `...sulfamoyl`；其余五个全氧 base 保留外层括号。正向从中心拆出完整 branch 后，与二十个按链长定向构造的 alkyl/phenyl branch graph 做同构核验，再按 P-14.5 字母顺序恢复规范词形；因此 chain 与 phenyl 的 attachment 身份均来自实际图。

新增 `methyl(phenyl)sulfamoyl`、`(methyl(phenyl)amino)sulfinyl`、`(icosyl(phenyl)amino)tellurinyl` 与跨排序边界的 `(phenyl(tridecyl)amino)selenonyl` 公开双向用例，并拒绝反序、漏括号及 functional-replacement base。定向用例 1/1 通过（测试体 54.07 秒，命令总计 71.09 秒，含 16.50 秒重编译）；全部十三个 P-67.1.4.4.1 回归测试体 123.14 秒通过，P-65 concatenated-prefix 原用例测试体 76.30 秒通过。`cargo check` 3.37 秒通过；普通 Clippy 10.05 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明该 alkyl/phenyl 芳香图路径与相邻路由未回归，不是 P-67.1.4.4 或第六章完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 N,N-diphenylamino 增量

直接人工打开 PDF pp. 640-641 的 P-66.1.1.3.1.1。正文明确给出 substituted primary amide 的一般结构 `R-CO-NR′R″`，并明确说相同规则适用于 corresponding amides derived from chalcogen acids；R′/R″ 均作为 N substituent 引用。与已直接阅读的 pp. 644-645 method (2)/(3) 对应关系及 P-14.5 multiplicative-prefix 规则合用，两个相同 phenyl 因此规范生成为 `diphenylsulfamoyl` 或 `(diphenylamino)+base`。本增量只实例化项目已有的 phenyl 词汇，不把一般 R′/R″ 声明误当成任意 aryl/heteroaryl 解析已经完成。

反向构造中性三级 N 与两个独立六碳芳香环：每个 ipso carbon 无氢，其余十个 ring carbon 各带一个氢，所有环键为 aromatic，N 再以单键连接 chalcogen center，中心保留另一个 typed single free valence。正向从中心拆出 attachment branch，与同一 N,N-diphenyl 规范图做完整同构核验，再恢复二价 base；sulfonyl 使用 `diphenylsulfamoyl`，其他五个全氧 base 使用 `(diphenylamino)...`。

新增 `diphenylsulfamoyl`、`(diphenylamino)sulfinyl`、`(diphenylamino)seleninyl` 与 `(diphenylamino)telluronyl` 的公开双向用例，并拒绝展开为 `phenyl(phenyl)`、漏括号及 functional-replacement base。定向用例 1/1 通过（测试体 52.15 秒，命令总计 68.24 秒，含 15.55 秒重编译）；全部十四个 P-67.1.4.4.1 回归测试体 129.84 秒通过，P-65 concatenated-prefix 原用例测试体 80.40 秒通过。`cargo check` 3.21 秒通过；普通 Clippy 9.61 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明该 N,N-diphenyl 芳香图路径与相邻路由未回归，不是 P-67.1.4.4 或第六章完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.2 P-14 normal-parent 数词域增量

重新直接人工阅读 PDF pp. 711-712 的 P-67.1.4.4.2。正文规定当 sulfur-containing group 通过 O/chalcogen/N 接到含有更高资序 principal group 的化合物时，使用 P-65.3.2.3/P-67.1.4.4.1 的 appropriate concatenated/substitutive prefix；八个印刷例全部落在 propanoic acid，但规则没有给 normal parent 设置 C20 上限。原实现已把这八个真实 sulfur/bridge/terminal connectivity template 扩到 C2～C20，却在正反向枚举 `ALKANE_ROOTS`；本增量把边界改为项目 P-14 `alkane_root` 当前可表达的 C2～C9999。

逆向现在先从名称首个 terminal locant 直接得到 carbon count，再分离八种已核读 middle prefix 与 `...anoic acid` root，要求 locant、P-14 root 和碳数三者完全一致，随后只构建一个真实链图。正向不再枚举 C2～C20 候选，而是从图中实际碳原子数扣除 methoxy template 独有的 terminal methyl，得到母体碳数；再按对应 template 重建整图并以同构核验后输出名称。这样含 `[(methoxysulfonyl)amino]` 的图不会把 terminal methoxy carbon 错算入 alkanoic parent。

新增 `21-(sulfooxy)henicosanoic acid` 与 `21-[(methoxysulfonyl)amino]henicosanoic acid` 的公开双向用例，并拒绝 locant/root 不一致及 C10000 超出当前 P-14 词干域的名称。定向用例 1/1 通过（测试体 102.22 秒，命令总计 116.12 秒，含 13.40 秒重编译）；全部十五个 P-67.1.4.4 回归测试体 128.21 秒通过。`cargo check` 3.26 秒通过；普通 Clippy 9.67 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明 normal-parent 数词定向路径与八个模板未回归，不是 P-67.1.4.4.2 或第六章完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal alkoxy P-14 数词域增量

沿已直接人工阅读的 P-65.3.2.3（PDF pp. 605-606）与 P-14.3（PDF pp. 65-66）继续：前者规定 characteristic-group prefix 可与二价 mononuclear acyl group 拼接，并印出 `methoxysulfonyl` 与 `S-methoxysulfinimidoyl`；后者规定元素 locant 紧邻所修饰名称部分。规则没有给 normal alkoxy 设置 C20 上限，原限制来自 `ALKANE_ROOTS` 静态表。本增量只把无含氮 base 与含 imido/hydrazono base 的同一 center-O-normal-chain 操作扩到项目 P-14 当前 C1～C9999 `alkane_root` 域；acyloxy、alkylchalcogenyl 与 N-alkylamino 仍保持各自未处理的 C20 边界。

反向的 unlocanted 与 `S-`/`Se-`/`Te-` locanted 两条路径均使用 P-14 alkane root 生成 normal alkoxy 词，不再停在二十个静态词根；图构造仍逐碳建立 center-O-CH2...CH3。正向 branch analyzer 将完整消费、全单键、无支化/无环、内部 CH2/末端 CH3 的链长上限同步改为 P-14 当前数词域，再从实际碳数恢复同一词根。含氮 base 仍必须带真实中心元素 locant，无歧义 base 仍不得多加 locant。

新增 `henicosyloxysulfonyl` 与 `S-henicosyloxysulfinimidoyl` 的公开双向用例；原拼错数词的 `heneicosyloxy` 继续拒绝。无 locant 定向用例测试体 55.80 秒通过，element-locanted 定向用例测试体 60.53 秒通过；全部十五个 P-67.1.4.4 回归测试体 132.70 秒通过，P-65 concatenated-prefix 原用例测试体 79.63 秒通过。`cargo check` 3.42 秒通过；普通 Clippy 10.36 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明 normal alkoxy 数词域扩展与 locant 分支未回归，不是 P-67.1.4.4.1 或第六章完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal acyloxy P-14 数词域增量

沿已直接人工阅读的 P-65.6.3.2.3（PDF pp. 613-614）与 P-65.3.2.3（PDF pp. 605-606）继续。前者把 `R-C(O)-O-` 定义为 acyloxy prefix，并规定系统 `acetyloxy` 优先于一般 `acetoxy`；后者印出 `(acetyloxy)sulfonyl`。规则没有 C20 上限，原实现只因静态 `ALKANE_ROOTS` 停止。本增量保持 C1 `formyloxy`、C2 `acetyloxy` 与 C3 以上 `...anoyloxy` 的词形分工，只把 normal acyl chain 扩到 P-14 当前 C1～C9999 `alkane_root` 域；含 imido/hydrazono base 的 element-locant 仍未由本段猜测。

反向从带括号的 normal acyloxy word 恢复 center-O-C(=O)-normal-chain 图；正向 branch analyzer 继续要求唯一中性近端 O、唯一 carbonyl =O、C1 carbonyl H 或 C2 以上全单键无支化链、内部 CH2/末端 CH3 与整支路完全消费，只把链长上限同步改为 P-14 当前域。输出仍强制保留 compound-prefix 括号，且不把一般名 `acetoxy` 外推。

新增 `(henicosanoyloxy)sulfonyl` 的公开双向用例，并将错误数词 `(heneicosanoyloxy)sulfonyl` 保持为拒绝。定向用例测试体 60.47 秒通过；全部十五个 P-67.1.4.4 回归测试体 129.72 秒通过，P-65 concatenated-prefix 原用例测试体 80.37 秒通过。`cargo check` 3.12 秒通过；普通 Clippy 9.67 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明 normal acyloxy 数词域扩展未回归，不是 P-67.1.4.4.1 或第六章完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal alkylchalcogenyl P-14 数词域增量

沿已直接人工阅读的 P-63.2.5（PDF pp. 536-537）继续。规范把 `R-sulfanyl`、`R-selanyl`、`R-tellanyl` 定为可接到任意母体原子的 compulsory prefixes，并规定 substitutive method 生成 PIN；与 P-65.3.2.3 的 characteristic-prefix 拼接规则结合时，normal alkyl 长度没有 C20 上限。原实现已经用真实 center-E-C...C 支路区分 S/Se/Te 与 Table 6.3 pseudohalo，只因静态 `ALKANE_ROOTS` 停止。本增量将 normal alkyl 扩到 P-14 当前 C1～C9999 `alkane_root` 域；含 imido/hydrazono base 的 element-locant 仍保持未闭合。

反向从括号内 P-14 normal alkyl word 加 compulsory `sulfanyl/selanyl/tellanyl` 恢复真实近端 E 与完整 carbon chain；正向继续要求近端为 S/Se/Te、全单键、无支化/无环、内部 CH2/末端 CH3、整支路完全消费，并只把链长上限同步改为当前 P-14 域。Table 6.3 class graph 仍先识别，所以 `N=C=S/Se/Te` 不会被当作 alkylchalcogenyl。

新增 `(henicosylsulfanyl)sulfonyl` 的公开双向用例，并保持错误数词 `(heneicosylsulfanyl)sulfonyl` 为拒绝。定向用例测试体 63.53 秒通过；全部十五个 P-67.1.4.4 回归测试体 126.77 秒通过，P-65 concatenated-prefix 原用例测试体 73.97 秒通过。`cargo check` 3.16 秒通过；普通 Clippy 9.61 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明 normal alkylchalcogenyl 数词域扩展及 pseudohalo 路由未回归，不是 P-67.1.4.4.1 或第六章完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal N-alkyl P-14 名称定向增量

沿已直接人工阅读的 P-66.1.1.3.1（PDF pp. 640-641）、P-66.1.1.4.1-.2（PDF pp. 644-645）及 P-14.5 继续。规范一般结构 `R-CO-NHR′`/`R-CO-NR′R″` 明确覆盖 corresponding chalcogen amides；P-66.1.1.4.2 决定 sulfonyl family 使用 substituted sulfamoyl，而其他五个全氧 base 使用 `(substituted amino)+base`；两个不同 substituent 按完整 group word 字母排序。原实现把 single/same/mixed normal chain 生成到 C20，并对双链做有限组合枚举。本增量将一条或两条独立 normal chain 扩到 P-14 当前 C1～C9999 域，但 normal alkyl/phenyl mixed profile 仍保持此前 C20 边界。

逆向不再枚举 chain pair：先按 sulfonyl/non-sulfonyl 外层语法取出 `...amino` word，再区分 single、`di...` 相同双链或 `first(second)` 不同双链，直接用 P-14 basic numerical term 恢复 C21 以上词根，并校验不同组严格按字母顺序。随后只构造一个 center-N 与一条或两条 normal carbon chain 的图。正向从真实 N 隐式氢数判断一/二取代，分别完全消费每条全单键、无支化/无环、内部 CH2/末端 CH3 的链，再从实际长度恢复同一词形；双链不要求等长。

新增 `henicosylsulfamoyl`、`dihenicosylsulfamoyl`、`(docosyl(henicosyl)amino)selenonyl` 与 `(henicosylamino)tellurinyl` 的公开双向用例，并拒绝错误 `heneicosyl` 与反字母顺序 `henicosyl(docosyl)`。最终定向用例测试体 136.05 秒通过（命令总计 148.14 秒，含 11.61 秒重编译）；全部十五个 P-67.1.4.4 回归测试体 162.09 秒通过，P-65 concatenated-prefix 原用例测试体 75.02 秒通过。`cargo check` 3.90 秒通过；普通 Clippy 10.98 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明 normal N-alkyl 名称定向路径与现有 graph branches 未回归，不是 P-67.1.4.4.1 或第六章完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.4.1 normal alkyl/phenyl N,N-amino P-14 名称定向增量

沿已直接人工阅读的 P-66.1.1.4.1.1（PDF p. 644）实际 `-CO-N(CH3)-C6H5`、`methyl(phenyl)carbamoyl` 与 `{[methyl(phenyl)amino]carbonyl}` 范式，以及 P-66.1.1.4.2 的 corresponding method 声明继续。原实现已真实区分一个 normal alkyl chain 与一个 phenyl aromatic ring，但为了逆向候选枚举把 alkyl 限在 C20。本增量将 normal alkyl 扩到 P-14 当前 C1～C9999 域；phenyl 仍是唯一受支持 aryl，不外推 heteroaryl 或其他芳环。

逆向从 sulfonyl/non-sulfonyl 外层语法取出 `first(second)amino`，要求恰有一个 group 是 phenyl、另一个是可由 P-14 basic numerical term 恢复的 normal alkyl，并校验完整 group word 字母顺序。图到名不再构造二十个候选：从 branch 实际 carbon count 减去 phenyl 的六个碳得到唯一 normal-chain 长度，只构造一个中性三级 N + aromatic C6 ring + normal chain 的规范图并做整支路同构核验。

新增 `henicosyl(phenyl)sulfamoyl` 与跨排序边界的 `(phenyl(triacontyl)amino)telluronyl` 公开双向用例，并拒绝错误数词 `heneicosyl`。定向用例测试体 76.40 秒通过（命令总计 93.08 秒，含 16.16 秒重编译）；全部十五个 P-67.1.4.4 回归测试体 160.46 秒通过，P-65 concatenated-prefix 原用例测试体 79.71 秒通过。`cargo check` 2.94 秒通过；普通 Clippy 8.92 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明 normal alkyl/phenyl 名称定向芳香图路径未回归，不是 P-67.1.4.4.1 或第六章完成证据。本增量未使用 PubChem。

### 2026-08-09 P-67.1.4.1.1.5 normal organyl-pair P-14 名称定向增量

重新渲染并直接人工阅读本地规范 PDF pp. 706-708，重点复核 p. 706 末至 p. 707 的 P-67.1.4.1.1.5。正文规定用 acyl group 的 additive concatenation 重新引入 `-OR`、`-SR` 等不作为 functional-replacement infix 处理的配体，并要求不得用本方法重造 P-67.1.4.1.1.1 已优先决定的 prefix；印刷 `dimethoxyphosphoroselenoyl` 直接给出相同 normal alkoxy pair 范式。规则没有 C20 上限，原边界只来自 `ALKANE_ROOTS` 二重枚举。

normal alkoxy 与 normal alkylsulfanyl pair 现扩到项目 P-14 当前 C1～C9999 数词域。逆向先从 phosphoryl/phosphoroselenoyl/arsoryl/stiboryl base 后缀分离完整 pair word：相同 alkoxy 只接受 `di...`，相同 alkylsulfanyl 只接受 `bis(...)`，不同 ligand 只接受按完整词字母顺序的 `first(second)`；C21 以上用 basic numerical term 恢复 root 并以 `alkane_root` 回验 canonical spelling，随后只构造一个真实 center-E-normal-chain pair graph。正向从两个中心单键配体逐碳验证全单键、无支化、无环、内部 CH2、末端 CH3 和整图完全消费，再由实际链长恢复同一 P-14 词根。保留 `phosphono` 的 method-1.1.1 优先级未改变，parent-hydride method-1.1.6 仍受自身 parser 边界约束。

新增 `dihenicosyloxyphosphoryl`、`docosyloxy(henicosyloxy)phosphoroselenoyl`、`bis(henicosylsulfanyl)phosphoryl` 与 `docosylsulfanyl(henicosylsulfanyl)arsoryl` 的直接及公开双向用例，并拒绝错误 `heneicos...` 数词与两类反字母顺序名称。当前工作树上的主定向用例测试体 251.59 秒通过（命令总计 260.6 秒）；method-1.1.1、method-1.1.4 与 method-1.1.6 邻接用例分别在 7.11、88.92、126.43 秒通过。`cargo check` 2.95 秒通过；普通 Clippy 6.26 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。包级格式检查仍会报告仓库其他既有文件与当前 rustfmt 的格式差异，本轮未批量改写，且已撤回两个改动文件中无关的格式变化。测试只证明本 normal-pair 路径和相邻方法未回归，不是 P-67.1.4.1.1、P-67 或第六章完成证据。branched/cyclic/complex OR/SR、peroxy ligand chain、其他 functional-replacement acyl base 与更广 As/Sb family 仍未闭合。本增量不需要 PubChem，因为规范文字和简单结构式已唯一确定图。

### 2026-08-09 P-67.1.4.2 normal alkoxy P-14 名称定向增量

重新查看规范 PDF p. 708 的 P-67.1.4.2 起始段和 p. 709 的全部印刷结构。该节要求从 `borane`/`silane` parent hydrides 用 substitutive nomenclature 形成前缀；`methoxyboranyl` 与 `trimethoxysilyl` 的 O-alkyl 是普通取代配体，正文没有 C20 限制。原正向图分析已经能识别完整 normal O-C...C 支路，但逆向仍在静态 C1～C20 表中找名称。本增量将同一种 normal alkoxy 接到项目 P-14 当前 C1～C9999 数词域；不同 alkoxy 链长共存仍显式保留为未闭合边界，不从 homogeneous 印刷范式外推。

逆向现在只在实际复合名称的字符边界中寻找能由 P-14 精确反解并用 `alkane_root` 回验的完整 alkoxy word，将它替换为 methoxy 走既有 parent-hydride composition parser，再把每个 O-CH3 placeholder 展开为真实长度的 O-C...C 链；最后仍以图到名结果校验整个输入的乘数、配体字母顺序和 canonical spelling。该算法受输入长度约束，不扫描 C1～C9999 候选表。

新增 `henicosyloxyboranyl`、`dihenicosyloxyboranyl`、`trihenicosyloxysilyl` 与 `aminohenicosyloxysilyl` 的公开 preferred 双向用例，并拒绝错误数词 `heneicosyloxyboranyl` 与反序 `henicosyloxyaminosilyl`。定向整组测试体 263.71 秒通过（命令总计 281.9 秒，含 16.71 秒重编译）；相邻 chalcogen-analogue parent-hydride 用例测试体 32.87 秒通过。`cargo check` 3.15 秒通过；普通 Clippy 6.27 秒完成并仍仅报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试只证明本 homogeneous normal-alkoxy 真实图路径与既有组合未回归，不是 P-67.1.4.2、P-67 或第六章完成证据。本增量不需要 PubChem，因为 PDF 的取代关系和结构已足以唯一确定连接。

### 2026-08-09 P-67.3.1/.2 当前边界复核

提交 `c89b5d55` 后按推荐顺序重新渲染并逐页人工阅读规范 PDF pp. 720-723。逐个对照当前 `p67_nonfundamental.rs` 后确认：印刷 P-S/Se/Te-As、P-NH-P、异核 S/Se/Te-O-bridge、direct P-P diligand 与 P-P-P terminal phosphanyl 已经走图导出的公开族；其中 direct P-P diligand 及 P-67.3.2 normal alkoxy 也已由更晚提交接到 P-14 C1～C9999 名称定向路径，规则卡中残留的 C20 描述已在本轮纠正，不能把旧卡片当成待实现证据。

对 P-67.3.2 一端 `=O`、一端 `=NH` 的 mixed 状态，又直接人工阅读 P-43.1 PDF pp. 360-363。Table 4.2 明确 `imido` 是 `=O`→`=NH` replacement，后续准则也规定多个可替换氧的资序；但这些条文没有单独给出该 dithioxane 骨架 mixed `one`/`imine` suffix 的完整组装和 locant 写法。因而仍不得从 p. 723 的 homogeneous dione/diimine 两例猜出公开名称；下一轮如继续此边界，必须先直接复核适用的 skeletal suffix/locant 条文，否则转向另一个由源文唯一确定的 P-67.3.1 connectivity。此次边界复核没有使用 PubChem。

### 2026-08-09 P-67.3.2 fully esterified mixed oxo/imido 增量

在上述暂停点继续直接人工阅读规范 PDF：P-59.1.9（pp. 480-481）规定普通中性 substitutive name 只把最高资序的一类 characteristic group 写作 suffix，并在完整 suffix 以元音开头时省略 parent hydride 末尾 `e`；P-59.1.10 要 principal suffix 取得最低 locant。P-64.7.1（pp. 566-567）明确 ketone/pseudoketone/heterone 的 `=O` 高于 amine/imine，并印出 `3-imino-...-1-one`。P-43.1（pp. 360-363）确认 imido 是 `=O`→`=NH` replacement。P-68.4.3.4（p. 772）又直接印出 `(phenylimino)-λ4-sulfanone` 和 `(methylimino)-λ6-sulfanedione`，确认 chalcogen center 上 imino prefix 与 one/dione suffix 的并用。因此 mixed dithioxane 的名称不再依赖猜测：oxo center 固定为 locant 1，另一端写作 `3-imino`，parent 写成 `1λ4,3λ4-dithioxan-1-one`。

`p67_disulfurous.rs` 已把原先全环共用的 dione/diimine 枚举改成每个 sulfur site 独立的 oxo/imido profile。正向从真实双键端原子区分 O 与 NH；mixed profile 先按 principal suffix 把 oxo site 定向为 locant 1，再把 `imino` 与两个 normal alkoxy detachable prefixes 按完整词字母顺序引用，identical alkoxy 的 `di` 不参与排序。逆向接受并恢复两个 oxo/imido 打破对称后真正不同的 unlike-alkoxy 位置异构体，随后仍重建整图并同构核验。公开双向覆盖 ethoxy/methoxy 两种方向、identical alkoxy 和 C21 数词路径；错误 prefix 顺序、把 imino/one locant 对调、不省略 terminal `e`、以及 hydroxy-bearing mixed imido 均拒绝。

当前 P-67.3.2 仍未闭合 branched/cyclic/unsaturated/aryl/functionalized/complex O-substituents、hydroxy-bearing imido profile 及更广 replacement 组合。本增量提交为 `b7ca9330`。没有使用 PubChem，因为规范文字与结构式已经唯一确定连接和命名组装。新增 mixed 定向子集 2/2 通过（36.77 秒），完整 `english_p67_disulfurous` 9/9 通过（44.26 秒）；`cargo check -p chemsema-nomenclature` 通过；普通 Clippy 完成并仍报告仓库既有 211 条警告，本增量文件无新增警告；`git diff --check` 通过。测试结果仅作本窄路径回归证据，不是 P-67.3.2、P-67 或第六章完成证据。

### 2026-08-09 P-67.3.2 printed bis(propan-2-yloxy) 路由迁移

继续逐图对照 PDF p. 721 的 P-67.2.5.2 印刷例。规范给出的结构是两个 sulfur centers 由 O bridge 相连、每端各一 `=O` 和一个 O-propan-2-yl 支路；PIN 明确为 `1,3-bis[(propan-2-yl)oxy]-1λ4,3λ4-dithioxane-1,3-dione`，并在同一行明确排除 `di(propan-2-yl) disulfite`、指向 P-67.3.2。仓库此前虽能公开往返该图，却由 P-67.2.5 静态名称表和通用 `chain_graph` 命中，再附加一条 P-67.3.2 decision；这会让印刷名称继续受错误的静态主路由遮蔽。

现已把该印刷 PIN 和真实 branched graph builder 移入 `p67_disulfurous.rs` 的 P-67.3.2 正反向入口，并从 P-67.2.5 名表、图分派、测试清单和不再使用的 `IsopropylEster` 静态 ligand variant 中删除。公开 structure-to-name 原本就优先 P-67.3.2；公开 name-to-structure 现在也会在 P-67.2.5 拒绝后进入 P-67.3.2，decision trace 只记录 P-67.3.2。此迁移只覆盖规范印刷的 symmetric bis(propan-2-yloxy) dione，不把其他 branched group、mixed branched/normal profile 或 branched imido profile 外推为已实现。静态阴影定向用例 1/1 通过（3.77 秒），迁移后的 P-67.2.5 印刷集 1/1 通过（10.24 秒），excluded disulfite 拒绝 1/1 通过，完整 `english_p67_disulfurous` 10/10 通过（44.71 秒）；`cargo check`、普通 Clippy（仍为仓库既有 211 条警告）与 `git diff --check` 通过。没有使用 PubChem，因为 p. 721 的结构与 p. 723 的 ring construction 已唯一确定连接。

### 2026-08-11 P-67.1.4.2 mixed normal alkoxy 增量

重新渲染并直接人工阅读规范 PDF pp. 708-709 的 P-67.1.4.2，同时回读 pp. 77-78 的 P-14.5/P-14.5.1。前者规定 boron/silicon acid substituent groups 采用 `borane`/`silane` parent-hydride substitutive nomenclature；后者规定简单可拆前缀按字母顺序引用，而且先确定顺序、再插入 multiplying prefix。规范没有要求同一 borane/silane prefix 上的全部 alkoxy 配体具有相同链长，因此原实现对 mixed normal alkoxy 的拒绝是人为边界，不是规范边界。

`p67_prefixes.rs` 正向现在从真实中心-O-normal-chain 支路分别恢复每个 C1～C9999 alkoxy word，先按未加乘数的完整词排序，再只对重复词插入 `di`/`tri`。逆向不枚举任意两条 C1～C9999 链的笛卡尔积：它只识别输入中实际出现且不被更长合法词包含的 maximal alkoxy words，然后在 borane/silane 至多四个配体位点的范围内枚举这些输入词的正重复数，把 methoxy placeholders 分别展开成真实 O-C...C 链，并以正向名称严格回验整体排序、乘数、拼写和 parent-hydride suffix。

新增公开 preferred 双向用例覆盖 `ethoxymethoxyboranyl`、`diethoxymethoxysilyl`、三个不同链长、与 hydroxy 混合的三配体、C21/C22 mixed profile 以及高碳重复 profile；反序名称继续拒绝。加入最大三种不同 alkoxy profile 后的最终定向测试 1/1 通过（测试体 340.11 秒，命令总计 343.2 秒）；相邻 chalcogen-analogue 用例 1/1 通过（31.75 秒）。`cargo check -p chemsema-nomenclature` 与 `git diff --check` 通过；普通 Clippy 仍只有仓库既有 211 条警告，本增量文件无新增警告。全库格式检查仍报告仓库其他既有文件与当前 rustfmt 的大范围格式漂移，本轮没有批量改写。本增量结构由规范文字和简单连接唯一确定，未使用 PubChem。测试只证明本 mixed-normal-alkoxy 路径的回归，不是 P-67.1.4.2、P-67 或第六章完成证据；branched/cyclic/complex organyl、peroxy 配体和更广 ligand vocabulary 仍未闭合。

### 2026-08-11 P-67.1.4.2 normal alkyl 与 mixed C/O attachment 增量

继续直接人工阅读规范 PDF：pp. 296-297 的 P-29.1.2 规定 compound substituent group 优先通过 substitution 形成；pp. 297-298 的 P-29.2 给出 free-valence suffix 方法和 simple prefix；pp. 299-300 的 P-29.3.1-.2 明确末端正构烃基采用 method (1) 的 unlocanted `methyl`/`ethyl`/`propyl`/`butyl` 等 alkyl prefix。与 P-67.1.4.2 要求 boron/silicon acid substituent group 采用 borane/silane substitutive nomenclature 合读后，C-bound normal alkyl 是有直接规则依据的配体类，不是从 methoxy 印刷例猜出的类比。

`p67_prefixes.rs` 的 parent-hydride composition 现增加独立 normal-alkyl profile。正向从中心直接连接的无支化、无环、全单键 C1～C9999 链恢复 alkyl word，并与 O-bound alkoxy 及其他简单配体按未加乘数的完整词统一排序；反向从输入同时识别 alkyl/alkoxy，但先跨 attachment class 消除被更长合法词包含的候选，因此 `henicosyloxy` 内的 `henicosyl` 不会被误认成另一条 C-bound ligand。随后分别在最多四个配体位点内恢复两类 multiplicity profile，展开真实中心-C-C...C 或中心-O-C...C 图，并用正向规范名回验。碳数域没有做 Cartesian enumeration。

公开 preferred 双向用例覆盖 methyl/ethyl 的重复与混合、`trimethylsilyl`、normal alkyl + alkoxy、三种不同简单配体、C21/C22 跨 attachment profile，并拒绝各类反字母顺序。包含旧 high-alkoxy substring 边界在内的 P-67.1.4.2 定向测试 1/1 通过（测试体 447.84 秒，命令总计 467.9 秒，含 18.52 秒增量编译）；共享 method-1.1.6 的 methyl/dimethyl/mixed/high normal-alkyl P/As 回归 1/1 通过（测试体 166.39 秒，命令总计 169.9 秒）；相邻 chalcogen-analogue 回归 1/1 通过（32.95 秒）。`cargo check`、普通 Clippy（仍为仓库既有 211 条警告，本增量文件无新增警告）和 `git diff --check` 通过。本增量不使用 PubChem，因为规范文字与简单连接已经唯一确定结构。branched/cyclic/unsaturated/complex organyl、peroxy ligand 和更广词汇仍未闭合；这些测试不是 P-67.1.4.2、P-67 或第六章完成证据。

### 2026-08-11 P-67.1.4.2 hydroperoxy / normal alkylperoxy 配体增量

继续直接人工阅读规范 PDF：P-63.3.1（pp. 539-540）规定 R-O-O-R′ 的优选取代命名把 R′ 的取代基前缀与 `peroxy` 加合成 `R′-peroxy`，明确排除 `R′-dioxy`，并印出 `(methylperoxy)ethane`、`(ethylperoxy)benzene` 等真实结构/名称；P-63.4.1-.2（pp. 541-543）规定 `hydroperoxy` 表示作为前缀的 `-O-OH`，且 compound prefix 的重复可用 `bis(...)`；P-16.5.1.1（p. 125）明确优选名中的 compound prefix 必须带 enclosing marks，`bis`、`tris` 等后也必须括起。与 P-67.1.4.2（pp. 708-709）的 borane/silane substitutive route 合读后，B/Si 中心上的 `-O-OH` 与 `-O-O-normal-alkyl` 配体已有唯一的规则与结构依据。本轮结构式均由 PDF 直接确定，未使用 PubChem；用户允许在复杂图式难以可靠读取时用 PubChem 系统名回填结构，但数据库结果不替代规范判断。

`p67_prefixes.rs` 的共享 parent-hydride composition 现增加 hydroperoxy 与 normal alkylperoxy 两类真实配体。正向从中心相邻支路逐原子区分并完整消费 `center-O-C...C`、`center-O-O-H` 与 `center-O-O-C...C`；normal alkylperoxy 从真实链长恢复 `methylperoxy`/`ethylperoxy`/高碳对应词。compound prefix 总是写在圆括号内，重复项使用 `bis`/`tris`/`tetrakis`，并与其他配体按未加乘数的完整词排序。逆向词扫描新增独立 alkylperoxy 类并跨 alkyl/alkoxy/alkylperoxy 消除被更长合法词包含的候选，避免把 `methylperoxy` 内的 `methyl` 当成第二条配体；随后只在母体氢化物最多四个位点内恢复输入实际词的重复数，以 methylperoxy placeholder 构图并展开真实 O-O-C...C 链，最后用正向规范名回验。旧 methoxy placeholder 识别也已收紧为必须实际看到直接 O-C 占位键，不能再误吞 O-O-C。Peroxy 词汇在共享 N/P/As/Sb 路径上明确拒绝，等待相应源节直接复核后再决定是否扩展。

新增公开 preferred 双向例覆盖 `(hydroperoxy)boranyl`、`bis(hydroperoxy)boranyl`、`(methylperoxy)boranyl`、`bis(methylperoxy)boranyl`、`(ethylperoxy)boranyl`、`amino(methylperoxy)silyl` 与 `(hydroperoxy)methoxysilyl`；拒绝缺括号的 `hydroperoxyboranyl`、简单倍增 `dihydroperoxyboranyl`、禁用 `methyldioxy` 和未经复核的 `(methylperoxy)phosphanyl`。私有组合器定向 1/1 通过（测试体 0.03 秒），直接 P-67 酸前缀单例 1/1 通过（0.01 秒）；完整 P-67.1.4.2 公开聚焦回归 1/1 通过（测试体 520.05 秒，命令 529.6 秒）；相邻 P-63.3.1 与 P-63.4.1 回归各 1/1 通过（66.87 秒、89.82 秒）；`cargo check -p chemsema-nomenclature` 通过。测试只证明这一窄路线未回归，不是 P-67.1.4.2、P-67 或第六章完成证据。当前仍未闭合 branched/cyclic/unsaturated/complex organyl、非 normal alkylperoxy、其他 chalcogen-peroxy 配体及更广 arbitrary ligand composition。

### 2026-08-11 P-67.1.4.2 disulfanyl 配体增量

在提交 `c91f2662` 后继续逐行人工复核规范 PDF pp. 542-543 的 P-63.4.2/Table 6.1/P-63.4.2.2。方法 (1) 直接把 `-S-SH` 指定为 preferred prefix `disulfanyl`；印刷单例为 `disulfanylacetic acid`，重复例为 `3,4-bis(disulfanyl)benzamide`。因此这一窄边界不需要从 O-O 类比：单个词不带括号，重复必须用 derived multiplier，不能生成 `(disulfanyl)` 单例或 `didisulfanyl`。表中其余定向 X-YH 虽给出 suffix，prefix 段只说明用 simple prefixes 组合，连接次序与嵌套仍需逐项复核，本轮没有批量外推。

`p67_prefixes.rs` 的 B/Si parent-hydride composition 新增显式 `center-S-SH` 配体。正向要求近端 S 为零氢、恰有中心与末端 S 两条单键，末端 S 为中性一氢且只连近端 S，并完整消费两原子；反向 composition builder 构造同一真实 S-SH 支路。名称生成单个为 `disulfanyl...`，重复为 `bis(disulfanyl)...`，与其他配体混合时按完整未加乘数词排序并括起；共享 N/P/As/Sb 路线显式禁用。公开 preferred 双向覆盖 `disulfanylboranyl`、`bis(disulfanyl)boranyl`、`(disulfanyl)hydroxysilyl` 与 `(disulfanyl)(hydroperoxy)silyl`；公开反向拒绝 `(disulfanyl)boranyl`、`didisulfanylboranyl` 与 `disulfanylphosphanyl`。

私有组合器定向 1/1 通过（测试体 0.02 秒）；新增独立公开双向与否定边界测试 1/1 通过（最终测试体 44.32 秒）；`cargo check -p chemsema-nomenclature` 通过。相邻 P-63.4.2 回归首次运行还暴露出公开 source-example trace 发出 `P-63.4.2.1/.2`、规则注册表却只注册父节的既有缺口；现已精确注册两个子节，并让父节断言接受已注册子节，最终相邻回归 1/1 通过（36.44 秒）。该测试只证明 `disulfanyl` 的 B/Si 窄路线与 P-63.4.2 既有路线未回归，不是 P-63.4.2、P-67.1.4.2 或第六章完成证据。当前继续未闭合的相邻边界是其余定向 chalcogen-hydroperoxy preferred prefix（例如 `sulfanyloxy`、`hydroxyselanyl` 等）的连接次序、括号与组合实现。本增量不需要 PubChem，因为 PDF 的文本、结构式和两个印刷前缀例已唯一确定 S-SH 图。

### 2026-08-11 P-67.1.4.2 sulfanyloxy / hydroxyselanyl 定向配体增量

继续直接人工阅读规范 PDF p. 543 的 P-63.4.2.2 两个印刷结构，并回读 p. 354 的 P-35.3.1 与 p. 125 的 P-16.5.1.1。`3-(sulfanyloxy)propanenitrile` 的结构明确为 HS-O-CH2-CH2-CN，因此 `sulfanyloxy` 的 attachment atom 是 O；`4-[(hydroxyselanyl)methyl]benzoic acid` 的结构明确为 HO-Se-CH2-Ar，因此 `hydroxyselanyl` 的 attachment atom 是 Se。P-35.3.1 规定通过把 simple prefix 取代进另一个 simple prefix 形成 compound prefix，P-16.5.1.1 则要求 preferred name 中 compound prefix 必须带圆括号，重复时使用 `bis`/`tris`/`tetrakis`。本轮只落实这两个有印刷名称和结构的方向，不从 Table 6.1 批量猜测其余定向组合。

`p67_prefixes.rs` 的 B/Si parent-hydride composition 现分别识别并完整消费真实 `center-O-SH` 与 `center-Se-OH` 支路；逆向 composition builder 构造相同方向的图，名称生成对单个 compound prefix 也保留括号，对重复项使用 derived multiplier，并与其他配体按未加乘数的完整词排序。共享 N/P/As/Sb 路径继续显式拒绝这两个新增组合。公开 preferred 双向覆盖 `(sulfanyloxy)boranyl`、`bis(sulfanyloxy)boranyl`、`(hydroxyselanyl)boranyl`、`bis(hydroxyselanyl)boranyl` 与 `(hydroxyselanyl)(sulfanyloxy)silyl`；否定边界覆盖漏括号、伪造简单倍增、错误扩写及未经复核的 phosphanyl 路径。

最终收紧近端原子中性电荷条件后，私有方向/括号往返测试 1/1 通过（0.02 秒），独立公开 name→graph→name 与否定边界测试 1/1 通过（65.05 秒）；收紧前包含全部旧词汇、高碳与 mixed profile 的完整 P-67.1.4.2 聚焦回归 1/1 通过（607.18 秒），该条件不改变这些中性规范图；相邻 P-63.4.2 终端含氢路线 1/1 通过（38.12 秒）。一次测试命令因没有限定 test target 而在编译成功后遍历大量无关二进制并于 122.4 秒超时，随后已改用精确 target；这不是规则失败，也不作为通过证据。`cargo check -p chemsema-nomenclature` 与 `git diff --check` 通过；普通 Clippy 完成并只报告仓库既有告警，两个改动 Rust 文件无告警命中。全库及这两个既有大文件的 rustfmt 检查仍报告仓库原有的大范围格式漂移，本轮没有批量改写。结构在 PDF 中已经简单且唯一，本增量没有使用 PubChem；PubChem 只保留给后续复杂或模糊结构的辅助还原，不能替代规范判断。当前相邻未闭合边界是其余逐项未复核的 oriented chalcogen-hydroperoxy compound prefixes，以及 branched/cyclic/unsaturated/complex organyl、非 normal alkylperoxy 和更广 arbitrary ligand composition。这些测试不是 P-63.4.2、P-67.1.4.2、P-67 或第六章完成证据。

### 2026-08-11 P-67.1.4.2 selanylsulfanyl 定向配体增量

继续直接人工阅读规范 PDF p. 354 的 P-35.3.1，并与 p. 542 Table 6.1 的 `-S-SeH` 定向行及 p. 543 P-63.4.2.2 的 simple-prefix combination 方法合读。P-35.3.1 直接印出结构 `-SSeH` 和 preselected compound prefix `selanylsulfanyl`，所以 attachment atom 是 S、末端含氢原子是 Se，词序不能反转。本轮只落实这一直接印刷的第四个方向，不从 suffix 表外推 `-Se-SH` 或含 Te 的 prefix 词形；P-16.5.1.1 继续要求嵌入 parent-hydride prefix 时单个 compound prefix 也带括号，重复时用 derived multiplier。

`p67_prefixes.rs` 现在把近端零氢中性 S 的远端原子分成 S-H 与 Se-H：前者仍为 `disulfanyl`，后者为 `selanylsulfanyl`；两条支路都完整检查末端一氢、唯一连接和全图消费。逆向 composition builder 构造真实 center-S-SeH，正向按完整未加乘数词参与排序。公开 preferred 双向新增 `(selanylsulfanyl)boranyl`、`bis(selanylsulfanyl)boranyl`、`hydroxy(selanylsulfanyl)silyl` 与 `(hydroxyselanyl)(selanylsulfanyl)silyl`；漏括号、伪造 simple multiplier、反向词序和未经复核的 phosphanyl 路径拒绝。私有九组方向测试 1/1 通过（0.03 秒）；公开九组双向和否定边界 1/1 通过（109.15 秒）；包含全部旧词汇、高碳与 mixed profile 的完整 P-67.1.4.2 回归 1/1 通过（667.27 秒）；相邻 P-63.4.2 终端含氢路线 1/1 通过（38.76 秒）。`cargo check` 通过；普通 Clippy 完成并只报告仓库既有告警，两个改动 Rust 文件无告警命中；`git diff --check` 在提交前复核。本轮结构简单且由源页唯一确定，未使用 PubChem。这些测试不构成 P-63.4.2、P-67.1.4.2、P-67 或第六章完成证据。

### 2026-08-11 P-57.4 / P-67.1.4.2 sulfanylselanyl 反向定向增量

为避免从 Table 6.1 猜测剩余 prefix 词序，直接渲染并人工阅读规范 PDF pp. 468-469 的 P-57.4。正文规定 linear compound/complex prefix 从自由价开始逐组件向后构造，每一步有选择时取最大的 nomenclaturally significant component，缩合前缀按系统展开形式比较。与 p. 543 P-63.4.2.2 的 simple-prefix substitution 及 p. 354 P-35.3.1 合读后，`-Se-SH` 的 primary component 是连接自由价的 `selanyl`，远端 SH 以 `sulfanyl` 取代，故 compound prefix 唯一为 `sulfanylselanyl`；这与 `-S-SeH` 的 `selanylsulfanyl` 是两张方向不同的图。本轮仍不批量外推 Te 组合。

`p67_prefixes.rs` 现在对近端零氢中性 Se 的远端 O-H/S-H 分别生成 `hydroxyselanyl`/`sulfanylselanyl`，并构造真实 center-Se-SH 逆向图；单个嵌套 compound prefix 保留括号，重复使用 `bis`/`tris`/`tetrakis`。逆向预筛会先移除已命中的完整 chalcogen compound word，再判断词外是否另有 `hydroxy`/`sulfanyl`/`selanyl` 简单配体，避免把复合词内部组件误作同层配体；正向规范化仍是最终接受门。公开 preferred 正例加入 `(sulfanylselanyl)boranyl`、`bis(sulfanylselanyl)boranyl` 与同时含两种 S/Se 方向的 `(selanylsulfanyl)(sulfanylselanyl)silyl`，漏括号、伪造 simple multiplier 与未经复核的 phosphanyl 路径拒绝。首轮公开测试的失败来自上一增量把 `(sulfanylselanyl)boranyl` 保留为“反向错误词”的旧负例；P-57.4 复核后它正是本轮合法词，移入正例后公开十二组双向/否定边界 1/1 通过（最终 139.20 秒），私有方向测试 1/1 通过（0.04 秒）。这次失败是审计边界随直接源文复核而更新，不是通过证据。包含全部旧词汇、高碳与 mixed profile 的完整 P-67.1.4.2 回归 1/1 通过（698.17 秒），相邻 P-63.4.2 终端含氢路线 1/1 通过（38.37 秒）；`cargo check` 通过；普通 Clippy 完成并只报告仓库既有告警；`git diff --check` 在提交前复核。本轮未使用 PubChem；这些测试不是 P-57.4、P-63.4.2、P-67.1.4.2 或第六章完成证据。

### 2026-08-11 P-57.4 / P-67.1.4.2 selanyloxy 定向增量

沿已直接人工阅读的 P-57.4（PDF pp. 468-469）继续逐项合读 P-63.4.2 Table 6.1（p. 542）：`-O-SeH` 从自由价向后构造时 primary component 是 `oxy`，远端 SeH 以 `selanyl` 取代，因此 compound prefix 为 `selanyloxy`。本轮只落实这一方向，不外推 `-O-TeH`。`p67_prefixes.rs` 现以远端 S/Se 区分 center-O-SH `sulfanyloxy` 与 center-O-SeH `selanyloxy`，逆向构造真实 O-SeH 图，并把完整 `selanyloxy` 从简单词同层候选预筛中移除。公开 preferred 新增 `(selanyloxy)boranyl`、`bis(selanyloxy)boranyl` 与 `(selanyloxy)(sulfanyloxy)silyl`；漏括号、simple multiplier 和 phosphanyl 路径拒绝。

私有十五组方向/括号往返 1/1 通过（0.05 秒），公开十五组双向与否定边界 1/1 通过（180.26 秒），相邻 P-63.4.2 终端含氢路线 1/1 通过（36.80 秒）；`cargo check` 通过；普通 Clippy 完成并只报告仓库既有告警；`git diff --check` 在提交前复核。本轮未使用 PubChem。交接点提交 `26de87a4` 后，首先补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 706.48 秒，命令 707.5 秒）。这些结果不是 P-57.4、P-63.4.2、P-67.1.4.2 或第六章完成证据；下一条逐项边界是 Table 6.1 的 `-O-TeH`，必须继续按 P-57.4 构造并保持 Te 之外未复核组合的边界。

### 2026-08-11 P-57.4 / P-67.1.4.2 tellanyloxy 定向增量

继续用已直接阅读的 P-57.4 向后构造规则逐项合读 P-63.4.2 Table 6.1：`-O-TeH` 从自由价开始的 primary component 是 `oxy`，远端 TeH 以 `tellanyl` 取代，得到 compound prefix `tellanyloxy`。本轮只落实这个 O/Te 方向，不外推其他 Te-bearing pair。内核以远端 S/Se/Te 原子分别区分 `sulfanyloxy`/`selanyloxy`/`tellanyloxy`，逆向构造真实 O-TeH 图并屏蔽完整复合词内部的 `tellanyl` 简单词候选。公开 preferred 新增 `(tellanyloxy)boranyl`、`bis(tellanyloxy)boranyl` 与 `(selanyloxy)(tellanyloxy)silyl`；漏括号、simple multiplier 和 phosphanyl 路径拒绝。

私有十八组方向/括号往返 1/1 通过（0.05 秒），公开十八组双向与否定边界 1/1 通过（204.33 秒），相邻 P-63.4.2 终端含氢路线 1/1 通过（37.13 秒）；`cargo check` 通过；普通 Clippy 完成并只报告仓库既有告警；`git diff --check` 在提交前复核。本轮未使用 PubChem。提交 `f3d9cee8` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 758.05 秒，命令 759.1 秒）。这些结果不是 P-57.4、P-63.4.2、P-67.1.4.2 或第六章完成证据；下一条逐项边界应从 Te 载体方向开始，先按 P-57.4 核对 `-Te-OH` 的 compound prefix，不批量外推其余 Te-bearing pair。

### 2026-08-11 P-57.4 / P-67.1.4.2 hydroxytellanyl 定向增量

重新直接查看规范 PDF p. 542 Table 6.1 的 `-Te-OH` 行及 p. 468 P-57.4：从自由价向后构造时连接母体的 primary component 是 `tellanyl`，远端 OH 作为 `hydroxy` 取代，得到 compound prefix `hydroxytellanyl`。这与 center-O-TeH 的 `tellanyloxy` 是两张方向不同的真实图。本轮只落实这一方向，不外推 Te-S/Se/TeH 组合；结构由 PDF 与规则唯一确定，未使用 PubChem。

`p67_prefixes.rs` 现从实际 center-Te-OH 支路恢复 `hydroxytellanyl`，逆向构造同一 Te-OH 图；单个 compound prefix 保留括号，重复使用 derived multiplier，共享 N/P/As/Sb 路线继续拒绝。公开 preferred 新增 `(hydroxytellanyl)boranyl`、`bis(hydroxytellanyl)boranyl` 与 `(hydroxyselanyl)(hydroxytellanyl)silyl`，并拒绝漏括号、simple multiplier 和 phosphanyl 路径。首次内部命令因误用不含模块路径的 `--exact` 只编译并筛成 0 个测试，不作通过证据；随后完整路径私有 21 组方向测试 1/1 通过（0.06 秒），公开 21 组双向/否定边界 1/1 通过（测试体 253.18 秒，命令 272.7 秒，含 17.93 秒重编译），相邻 P-63.4.2 终端含氢路线 1/1 通过（测试体 40.15 秒）。`cargo check` 通过；普通 Clippy 完成且未命中本次两个 Rust 文件；`git diff --check` 通过。提交 `33835e68` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 759.01 秒，命令 760.2 秒）。这些结果不是 P-57.4、P-63.4.2、P-67.1.4.2 或第六章完成证据；下一条应从仍未闭合的 Te-S/Se/TeH 定向中逐条选择并直接复核。

### 2026-08-11 P-57.4 / P-67.1.4.2 sulfanyltellanyl 定向增量

重新直接查看规范 PDF p. 543 P-63.4.2.2 的优选 simple-prefix combination 方法、p. 542 Table 6.1 的 `-Te-SH` 行及 pp. 468-469 P-57.4。由自由价向后构造时连接母体的 primary component 是 `tellanyl`，末端 SH 以 `sulfanyl` 取代，得到 `sulfanyltellanyl`；它不是尚未复核的 center-S-TeH 方向。本轮只实现 center-Te-SH，不外推 Te-Se/TeH 或反向载体；结构简单且唯一，未使用 PubChem。

`p67_prefixes.rs` 现从真实 center-Te-SH 支路恢复 `sulfanyltellanyl`，逆向构造同一 Te-SH 图；单个 compound prefix 保留括号，重复使用 derived multiplier，共享 N/P/As/Sb 路线继续拒绝。公开 preferred 新增 `(sulfanyltellanyl)boranyl`、`bis(sulfanyltellanyl)boranyl` 与 `(sulfanylselanyl)(sulfanyltellanyl)silyl`，并拒绝漏括号、simple multiplier 和 phosphanyl 路径。私有 24 组方向测试 1/1 通过（0.08 秒）；公开 24 组双向/否定边界 1/1 通过（测试体 277.89 秒，命令 293.2 秒，含 13.90 秒重编译）；相邻 P-63.4.2 终端含氢路线 1/1 通过（测试体 36.97 秒）。`cargo check` 通过；普通 Clippy 完成且未命中本次两个 Rust 文件；`git diff --check` 通过。提交 `43401486` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 818.77 秒，命令 819.9 秒）。这些结果不是 P-57.4、P-63.4.2、P-67.1.4.2 或第六章完成证据；下一条仍须从 Te-Se/TeH 或反向载体中逐条复核。

### 2026-08-11 P-57.4 / P-67.1.4.2 tellanylsulfanyl 定向增量

继续逐项合读规范 PDF p. 542 Table 6.1 的 `-S-TeH` 行、p. 543 P-63.4.2.2 的优选 simple-prefix combination 方法与 pp. 468-469 P-57.4。自由价连接的是 primary `sulfanyl`，远端 TeH 以 `tellanyl` 取代，因此 compound prefix 为 `tellanylsulfanyl`；这与 center-Te-SH 的 `sulfanyltellanyl` 是方向相反的真实图。本轮只实现 center-S-TeH，不外推 Se/Te 或 Te/Te 组合；结构简单且唯一，未使用 PubChem。

`p67_prefixes.rs` 现从真实 center-S-TeH 支路恢复 `tellanylsulfanyl`，逆向构造同一 S-TeH 图；单个 compound prefix 保留括号，重复使用 derived multiplier，共享 N/P/As/Sb 路线继续拒绝。公开 preferred 新增 `(tellanylsulfanyl)boranyl`、`bis(tellanylsulfanyl)boranyl` 与 `(selanylsulfanyl)(tellanylsulfanyl)silyl`，并拒绝漏括号、simple multiplier 和 phosphanyl 路径。私有 27 组方向测试 1/1 通过（0.09 秒）；公开 27 组双向/否定边界 1/1 通过（测试体 314.43 秒，命令 329.5 秒，含 13.60 秒重编译）；相邻 P-63.4.2 终端含氢路线 1/1 通过（测试体 37.69 秒）。`cargo check` 通过；普通 Clippy 完成且未命中本次两个 Rust 文件；`git diff --check` 通过。提交 `660b60ac` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 862.09 秒，命令 863.2 秒）。这些结果不是 P-57.4、P-63.4.2、P-67.1.4.2 或第六章完成证据；下一条仍须逐项复核 Se/Te 与 Te/Te 等剩余定向。

### 2026-08-11 P-57.4 / P-67.1.4.2 hydroxysulfanyl 定向增量

逐表回查规范 PDF p. 542 Table 6.1 时确认此前尚未闭合 `-S-OH`。结合 p. 543 P-63.4.2.2 的优选 simple-prefix combination 方法与 pp. 468-469 P-57.4，自由价连接的 primary component 是 `sulfanyl`，末端 OH 以 `hydroxy` 取代，得到 `hydroxysulfanyl`；它与 center-O-SH 的 `sulfanyloxy` 是方向相反的真实图。本轮只实现 center-S-OH，不顺带推导其余 Se/Te 组合；结构简单且唯一，未使用 PubChem。

`p67_prefixes.rs` 现从真实 center-S-OH 支路恢复 `hydroxysulfanyl`，逆向构造同一 S-OH 图；单个 compound prefix 保留括号，重复使用 derived multiplier，共享 N/P/As/Sb 路线继续拒绝。公开 preferred 新增 `(hydroxysulfanyl)boranyl`、`bis(hydroxysulfanyl)boranyl` 与 `(hydroxyselanyl)(hydroxysulfanyl)silyl`，并拒绝漏括号、simple multiplier 和 phosphanyl 路径。私有 30 组方向测试 1/1 通过（0.09 秒）；公开 30 组双向/否定边界 1/1 通过（测试体 344.04 秒，命令 358.4 秒，含 13.01 秒重编译）；相邻 P-63.4.2 终端含氢路线 1/1 通过（测试体 37.42 秒）。`cargo check` 通过；普通 Clippy 完成且未命中本次两个 Rust 文件；`git diff --check` 通过。提交 `f6cb7877` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 911.52 秒，命令 912.6 秒）。这些结果不是 P-57.4、P-63.4.2、P-67.1.4.2 或第六章完成证据；下一条仍须逐项复核 Se/Te 与同元素 Se-Se/Te-Te 方向。

### 2026-08-11 P-63.3.1 / P-67.1.4.2 diselanyl 同元素链增量

为避免把 Table 6.1 的 `-Se-SeH` 猜成 `selanylselanyl`，直接重新人工阅读规范 PDF pp. 539-540 的 P-63.3.1。方法 (1) 明列同元素 Se-Se 的 `R'-diselanyl` 前缀，并印出真实 Se-Se 结构；正文同时列出 parent hydride `diselane`。结合 p. 542 的 center-Se-SeH 行，末端 HSe-Se- 前缀确定为 `diselanyl`。它与 `disulfanyl` 同属完整链前缀：单独使用不加括号，重复或与其他配体混合时使用 derived multiplier/括号，不走 compound prefix 的单个强制括号分支。本轮只实现 Se-SeH，不顺带实现 Te-TeH；结构简单且唯一，未使用 PubChem。

`p67_prefixes.rs` 现从真实 center-Se-SeH 支路恢复 `diselanyl`，逆向构造同一 Se-SeH 图，并把完整词从内含 `selanyl` 的同层简单词候选中移除。公开 preferred 覆盖 `diselanylboranyl`、`bis(diselanyl)boranyl`、`(diselanyl)hydroxysilyl` 与 `(diselanyl)(hydroperoxy)silyl`，并拒绝单个错误括号、`didiselanyl` 与 phosphanyl 路径。私有 S-SH/Se-SeH 同元素链测试 1/1 通过（0.02 秒）；公开双向/否定边界 1/1 通过（测试体 82.28 秒，命令 98.9 秒，含 15.16 秒重编译）；相邻 P-63.3.1 同元素路线与 P-63.4.2 终端含氢路线均 1/1 通过（69.34 秒、38.68 秒）。`cargo check` 通过；普通 Clippy 完成且未命中本次两个 Rust 文件；`git diff --check` 通过。提交 `f9a8b115` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 908.13 秒，命令 909.1 秒）。这些结果不是 P-63.3.1、P-63.4.2、P-67.1.4.2 或第六章完成证据；下一条仍须逐项复核 Te-TeH 与 Se/Te 交叉方向。

### 2026-08-11 P-63.3.1 / P-67.1.4.2 ditellanyl 同元素链增量

沿刚刚直接重读的规范 PDF pp. 539-540 P-63.3.1，方法 (1) 在 `R'-diselanyl` 同一句明确列出 `R'-ditellanyl`，正文列出 parent hydride `ditellane`，后页印刷 mixed 示例也实际使用 `methylditellanyl`。结合 p. 542 Table 6.1 的 center-Te-TeH 行，末端 HTe-Te- 前缀确定为 `ditellanyl`。它与 `disulfanyl`/`diselanyl` 同属完整链前缀：单独使用不加括号，重复或 mixed composition 使用 derived multiplier/括号。本轮只实现 Te-TeH，不外推 Se/Te 交叉方向；结构简单且唯一，未使用 PubChem。

`p67_prefixes.rs` 现从真实 center-Te-TeH 支路恢复 `ditellanyl`，逆向构造同一 Te-TeH 图，并把完整词从内含 `tellanyl` 的同层简单词候选中移除。公开 preferred 覆盖 `ditellanylboranyl`、`bis(ditellanyl)boranyl`、`(ditellanyl)hydroxysilyl` 与 `(ditellanyl)(hydroperoxy)silyl`，并拒绝单个错误括号、`diditellanyl` 与 phosphanyl 路径。私有 S/Se/Te 同元素链测试 1/1 通过（0.03 秒）；公开双向/否定边界 1/1 通过（测试体 122.62 秒，命令 139.3 秒，含 15.02 秒重编译）；相邻 P-63.3.1 同元素路线与 P-63.4.2 终端含氢路线均 1/1 通过（63.36 秒、36.36 秒）。`cargo check` 通过；普通 Clippy 完成且未命中本次两个 Rust 文件；`git diff --check` 通过。提交 `496369a3` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 942.21 秒，命令 943.2 秒）。这些结果不是 P-63.3.1、P-63.4.2、P-67.1.4.2 或第六章完成证据；Table 6.1 当前剩余未闭合定向为 center-Te-SeH 与 center-Se-TeH，须继续逐方向复核。

### 2026-08-11 P-57.4 / P-67.1.4.2 selanyltellanyl 定向增量

继续逐项合读规范 PDF p. 542 Table 6.1 的 `-Te-SeH` 行、p. 543 P-63.4.2.2 与 pp. 468-469 P-57.4。自由价连接的是 primary `tellanyl`，远端 SeH 以 `selanyl` 取代，因此 compound prefix 为 `selanyltellanyl`；反向 center-Se-TeH 应独立复核，不能共用同一图。本轮只实现 center-Te-SeH；结构简单且唯一，未使用 PubChem。

`p67_prefixes.rs` 现从真实 center-Te-SeH 支路恢复 `selanyltellanyl`，逆向构造同一 Te-SeH 图；单个 compound prefix 保留括号，重复使用 derived multiplier，共享 N/P/As/Sb 路线继续拒绝。公开 preferred 新增 `(selanyltellanyl)boranyl`、`bis(selanyltellanyl)boranyl` 与 `(selanyltellanyl)(sulfanyltellanyl)silyl`，并拒绝漏括号、simple multiplier 和 phosphanyl 路径。私有 33 组方向测试 1/1 通过（0.11 秒）；公开 33 组双向/否定边界 1/1 通过（测试体 429.38 秒，命令 445.4 秒，含 14.51 秒重编译）；相邻 P-63.4.2 终端含氢路线 1/1 通过（测试体 39.18 秒）。`cargo check` 通过；普通 Clippy 完成且未命中本次两个 Rust 文件；`git diff --check` 通过。提交 `e5666515` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 1145.66 秒，命令 1146.7 秒）。这些结果不是 P-57.4、P-63.4.2、P-67.1.4.2 或第六章完成证据；Table 6.1 当前只剩 center-Se-TeH prefix direction 未闭合。

### 2026-08-11 P-57.4 / P-67.1.4.2 tellanylselanyl 定向增量

继续逐项合读规范 PDF p. 542 Table 6.1 的最后一条未闭合方向 `-Se-TeH`、p. 543 P-63.4.2.2 与 pp. 468-469 P-57.4。自由价连接的是 primary `selanyl`，远端 TeH 以 `tellanyl` 取代，因此 compound prefix 为 `tellanylselanyl`；它与 center-Te-SeH 的 `selanyltellanyl` 是方向相反的真实图。本轮只实现这一方向；结构简单且唯一，未使用 PubChem。

`p67_prefixes.rs` 现从真实 center-Se-TeH 支路恢复 `tellanylselanyl`，逆向构造同一 Se-TeH 图；单个 compound prefix 保留括号，重复使用 derived multiplier，共享 N/P/As/Sb 路线继续拒绝。公开 preferred 新增 `(tellanylselanyl)boranyl`、`bis(tellanylselanyl)boranyl` 与 `(selanyltellanyl)(tellanylselanyl)silyl`，并拒绝漏括号、simple multiplier 和 phosphanyl 路径。私有 36 组方向测试 1/1 通过（0.12 秒）；公开 36 组双向/否定边界 1/1 通过（测试体 488.52 秒，命令 504.2 秒，含 14.25 秒重编译）；相邻 P-63.4.2 终端含氢路线 1/1 通过（测试体 50.63 秒）。`cargo check` 通过；普通 Clippy 完成且未命中本次两个 Rust 文件；`git diff --check` 通过。至此只确认 Table 6.1 的 15 个 two-atom oriented prefix graph/word mappings 在 B/Si join 中逐项闭合；提交 `d26ff6b1` 后已补跑包含全部旧高碳/mixed profile 的完整 P-67.1.4.2 长回归并明确通过（测试体 1111.49 秒，命令 1112.9 秒）。这仍不能据此宣称 P-63.4.2、P-67.1.4.2、P-67 或第六章完成；下一步必须回到 P-67.1.4.2 仍未闭合的 branched/cyclic/unsaturated/complex organyl、non-normal alkylperoxy 或 broader ligand composition，而不是继续把 Table 6.1 当作全部工作。

### 2026-08-11 P-29.3.2.2 / P-67.1.4.2 单一 propan-2-yl 增量

返回 P-67.1.4.2 的 organyl 边界后，直接人工阅读规范 PDF pp. 296-300 的 P-29.1、P-29.2、P-29.3.1 至 P-29.3.2.2。P-29.2 method (2) 规定自由价不在链端时必须引用 locant；P-29.3.2.2 印刷的三碳支链结构明确是中心 CH 连接两个末端 CH3，并给出 preferred prefix `propan-2-yl`，同时明确排除 `prop-2-yl`。本增量不把该例外推成任意支链算法，也没有使用 PubChem，因为原页结构已经唯一。

`p67_prefixes.rs` 现在只在 B/Si parent-hydride 路线识别一个真实 center-C(H)(CH3)2 支路，完整消费三个碳原子并生成 `propan-2-yl`；逆向从单个 methyl placeholder 展开为同一支链图，再由正向 canonicalization 准入。公开 preferred `propan-2-ylboranyl` 已完成 name→graph→name；`prop-2-ylboranyl` 和尚未直接复核 multiplier/enclosing-mark 组装的 `bis(propan-2-yl)boranyl` 拒绝。混合 `hydroxy(propan-2-yl)silyl` 的公开逆向仍未闭合，因此没有纳入本增量。定向公开用例 1/1 通过（测试体 16.31 秒），`cargo check -p chemsema-nomenclature` 与 `git diff --check` 通过。包级 rustfmt 检查仍会报告仓库既有大范围格式漂移，本轮未批量改写。测试只证明这一条真实双向路径，不是 P-29、P-67.1.4.2、P-67 或第六章完成证据；下一边界仍是 mixed/repeated/larger branched、cyclic、unsaturated、complex organyl，或 non-normal alkylperoxy。

提交 `15e20e1d` 后补跑包含既有 high-carbon、mixed attachment 与全部定向硫属配体组合的完整 P-67.1.4.2 聚焦回归，1/1 通过（测试体 1155.50 秒，命令 1156.5 秒）。这只说明新增单一支链 profile 未破坏该聚焦组，不增加规范覆盖结论。

### 2026-08-11 P-29.2 / P-67.1.4.2 单一 cyclohexyl 增量

继续使用已直接阅读的规范 PDF p. 298 P-29.2 印刷结构：`cyclohexyl` 明确表示饱和六碳单环失去一个氢所得的单价简单取代基。本增量只把这一张印刷图接到 P-67.1.4.2 B/Si parent-hydride 路线，不从相邻 bicyclo/spiro 示例或通则外推任意环大小、取代环、不饱和环或多环；原页结构唯一，不需要 PubChem。

正向内核只接受一个中心直接连接的 C6 全碳单环：六条内部单键、连接碳为 CH，其余五个为 CH2，并完整消费环图；逆向从 methyl placeholder 构造同一六元环，再经正向 canonicalization 准入。公开 preferred `cyclohexylboranyl` 已验证 name→graph→name，并额外断言逆向图确有六个碳与六条 C-C 环键；`cyclohexanylboranyl`、`dicyclohexylboranyl` 与 mixed `cyclohexylhydroxysilyl` 拒绝。收紧 mixed/repeated 边界后，propan-2-yl 与 cyclohexyl 定向公开用例各 1/1 通过（测试体 29.27 秒、28.80 秒），`cargo check`、普通 Clippy（未命中两个改动 Rust 文件）与 `git diff --check` 通过。这不是一般 cyclic-organyl、P-67.1.4.2 或章节完成证据；其他环大小、substituted/unsaturated/polycyclic、repeated/mixed cyclic ligand 及 non-normal alkylperoxy 仍未闭合。

### 2026-08-11 P-63.3.1 / P-29.3.2.2 propan-2-ylperoxy 增量

合读已直接人工复核的规范 PDF pp. 539-540 P-63.3.1 与 p. 298 P-29.2/P-29.3.2.2。P-63.3.1 method (1) 明确给出一般 `R'-peroxy` 前缀，P-29 又把 CH(CH3)2 的 preferred prefix 唯一定为 `propan-2-yl`，故该窄交叉规则得到 O-O-CH(CH3)2 与 compound prefix `propan-2-ylperoxy`。本增量只实现这一 R'，不外推其他 non-normal alkylperoxy；两张原页已经唯一确定结构，未使用 PubChem。

P-67.1.4.2 B/Si 内核现从真实 center-O-O-CH(CH3)2 支路恢复 `(propan-2-ylperoxy)`，逆向从 methylperoxy placeholder 展开同一三碳支链，并要求单个 compound prefix 的括号。公开 preferred `(propan-2-ylperoxy)boranyl` 已验证 name→graph→name，逆向图断言含两个氧和三个碳；漏括号、重复 `bis(...)` 与 phosphanyl 路线拒绝。定向公开用例 1/1 通过（测试体 30.37 秒）。这只是一个 source-composed non-normal peroxy 实例，不是一般 non-normal alkylperoxy、P-63.3.1、P-67.1.4.2 或章节完成证据。

提交 `a77363d8` 后补跑包含既有 high-carbon、mixed attachment、全部定向硫属配体，以及新 cyclohexyl/propan-2-ylperoxy 候选影响的完整 P-67.1.4.2 聚焦回归，1/1 通过（测试体 1175.32 秒，命令 1176.4 秒）。相对上一轮 1155.50 秒仍为同一量级；这只作共同未回归证据，不增加规则覆盖结论。

### 2026-08-11 P-29.3.4.1 / P-67.1.4.2 pyridin-2-yl 增量

继续直接渲染并人工阅读规范 PDF pp. 301-305。P-29.3.3 进一步确认 `cyclohexyl` 是 preferred prefix、`cyclohexanyl` 是非优选替代；P-29.3.4.1 随后印出 `pyridin-2-yl` 的明确 mancude 结构：一个 N、五个 C、三条交替双键，自由价位于与 N 相邻的 C-2。本增量只选这张精确图，不外推 pyridin-3/4-yl、其他 heteroaryl、added-H、fused、bicyclic、spiro 或 ring-assembly 体系；结构由原页唯一确定，未使用 PubChem。

P-67.1.4.2 B/Si 内核现以真实六元环、元素组成、交替键型、氢数和 N/C-2 邻接关系识别 `pyridin-2-yl`；逆向构造同一 Kekule 图。公开 preferred `pyridin-2-ylboranyl` 已验证 name→graph→name，并断言图含五碳一氮与三条双键；`pyridin-3-ylboranyl`、重复和 mixed hydroxy 形式拒绝。定向公开用例 1/1 通过（测试体 27.33 秒）。这不是一般 unsaturated/heteroaryl organyl、P-67.1.4.2 或章节完成证据。

提交 `4aab94f9` 后补跑完整 P-67.1.4.2 聚焦回归，1/1 通过（测试体 1270.51 秒，命令 1271.6 秒）。相对上一轮 1175.32 秒增加约 8.1%；功能未回归，但逐字符边界扫描中继续加入特殊完整词已有可见成本。下一轮在增加更多 cyclic/heteroaryl 特殊词前，应优先把 `propan-2-yl`、`cyclohexyl`、`pyridin-2-yl` 及对应 peroxy 完整词做直接边界识别，再保留 normal numerical-term 的通用扫描，以免每个精确规则继续放大长回归耗时。该性能记录不是规则覆盖证据。

### 2026-08-11 P-67.1.4.2 特殊完整词逆向扫描优化

按上一交接点先收敛性能债，没有新增任何规则覆盖。`propan-2-yl`、`cyclohexyl`、`pyridin-2-yl` 与 `propan-2-ylperoxy` 现在从输入中直接按完整词定位；通用逐边界扫描只处理当前支持的无 locant-hyphen normal alkyl/alkoxy/alkylperoxy 数词词根。候选仍统一经过 maximal-span 过滤，因此 `propan-2-ylperoxy` 内部的 `propan-2-yl` 不会被恢复成第二个同层配体，最终仍由 graph-to-name canonicalization 准入。

四条既有特殊结构公开双向/负例测试分别 1/1 通过（测试体 20.65、21.66、20.79、20.84 秒）；`cargo check -p chemsema-nomenclature` 通过。包含 normal、高碳、mixed attachment、peroxy 与全部定向硫属配体的完整 P-67.1.4.2 聚焦回归以退出码 0 完成，命令总计 1203.63 秒；相对上一轮 1271.6 秒约缩短 5.3%，说明特殊词解析成本确实下降，但主要耗时仍在后续 composition profile 搜索。该优化不增加 P-29、P-63、P-67.1.4.2 或第六章的规范覆盖；下一步仍须直接阅读并落实 branched/cyclic/unsaturated/complex organyl、其他 non-normal alkylperoxy 或 broader ligand composition。本增量没有使用 PubChem。

### 2026-08-11 P-29.3.4.1 / P-67.1.4.2 naphthalen-2-yl 增量

重新直接查看规范 PDF p. 303 的 P-29.3.4.1。印刷 `naphthalen-2-yl` 是十碳 naphthalene mancude system：两个六元环共用一条 fusion bond、共十一条 ring C-C bond 与五条交替双键，自由价位于不直接邻接 fusion atom 的 beta carbon 2。本增量只落实这张精确图，不外推 naphthalen-1-yl、其他 fused-ring substituent、added-H 或 ylidene 体系；图式已经清楚且唯一，未使用 PubChem。

P-67.1.4.2 B/Si parent-hydride 内核现从真实十碳 fused graph、由双键直接相连的两个 degree-3 fusion carbon、五条双键、每个 ring atom 的氢数及 attachment carbon 的 beta position 恢复 `naphthalen-2-yl`；逆向从 methyl placeholder 构造同一 Kekule graph。公开 preferred `naphthalen-2-ylboranyl` 完成 name→graph→name，并在 atom、bond、component 顺序反转后仍由 graph 恢复同名；测试断言十个碳、十一条 ring C-C bond 与五条双键。`naphthalen-1-ylboranyl`、重复与 mixed hydroxy 形式继续拒绝。最终收紧 fusion-bond 门槛后的定向公开用例 1/1 通过（测试体 30.08 秒，命令约 51.7 秒，含 21.63 秒重编译）；`cargo check`、普通 Clippy（未命中改动 Rust 文件）与 `git diff --check` 通过。收紧前已完成的完整 P-67.1.4.2 聚焦长回归以退出码 0 结束，命令总计 1160.00 秒；最后一处变更只拒绝 fusion atoms 不直接以规范双键相连的非目标双环图，不改变任何既有 profile 的构造或解析。测试只作真实双向路径与既有组合的回归证据，不是一般 fused organyl、P-29.3.4.1、P-67.1.4.2 或第六章完成证据。

### 2026-08-11 P-29.3.4.1 / P-67.1.4.2 pyridin-1(4H)-yl 增量

继续直接阅读规范 PDF p. 303 的 P-29.3.4.1。正文规定当取代基导出原子原本没有氢时，必须使用 added indicated hydrogen；印刷名称与图明确把自由价放在 pyridine N-1，并把 added H 引到 C-4，形成 `pyridin-1(4H)-yl`。为避免从缩放图误判两条双键位置，按用户授权查阅 PubChem 官方记录 CID 102255436 中同一 `4H-pyridin-1-yl` 片段；其 SMILES 环片段与图共同确认 N-C2、N-C6 为单键，C2=C3 与 C5=C6 为双键，C4 为 CH2。PubChem 只辅助还原结构，preferred prefix 与 added-H 规则判断仍完全来自 PDF。

P-67.1.4.2 B/Si 内核现从真实 N-bound 六元环识别该精确 profile：N 为中性零氢并以两个环内单键及一个 center-N attachment 成键，五个碳中恰一处为两条单键的 CH2，其余四个各参与一条双键。逆向从 methyl placeholder 改建同一 N-C2=C3-C4H2-C5=C6-N graph。公开 preferred `pyridin-1(4H)-ylboranyl` 完成 name→graph→name，并在 atom、bond、component 顺序反转后仍恢复同名；缺 added-H、错误 `(2H)`、重复和 mixed hydroxy 形式继续拒绝，共享 P/As/Sb 路线也不开放。定向公开用例 1/1 通过（测试体 35.66 秒，命令 59.0 秒，含 21.81 秒重编译）；`cargo check`、普通 Clippy（未命中改动 Rust 文件）与 `git diff --check` 通过。完整 P-67.1.4.2 聚焦长回归以退出码 0 完成，命令总计 1159.28 秒。测试只作这一 added-H 精确图与既有组合的回归证据，不是一般 added-H heterocycle、P-29.3.4.1、P-67.1.4.2 或第六章完成证据。

## 8. 代码与验证入口

- 内核：`crates/chemsema-nomenclature/src/english/`
- P-67：`p67_*.rs`
- P-68：`p68_*.rs`
- P-69：`p69_*.rs`
- 回归：`crates/chemsema-nomenclature/tests/english_p67_*.rs`、`english_p68_*.rs`、`english_p69_*.rs`
- 方法和跨路由：`p6_methodology.rs`、`english_p6_methodology.rs`、`english_p67_p69_rule_routes.rs`

窄验证按改动选择，完整编译至少运行：

```powershell
cargo check -p chemsema-nomenclature
cargo test -p chemsema-nomenclature --test english_p68_group14
cargo test -p chemsema-nomenclature --test english_p68_pnictogen
cargo test -p chemsema-nomenclature --test english_p68_chalcogen
cargo test -p chemsema-nomenclature --test english_p68_halogen
cargo test -p chemsema-nomenclature --test english_p69_seniority
git diff --check
```

对 P-67 或其他 P-60～P-66 的修改，应另运行命中的具体测试文件。测试失败、编译超时、生成物不同步和工作区脏状态必须分别报告，不能合并成一句“验证失败”。

## 9. 新对话启动检查

新对话开始后只做以下定位：

1. 完整阅读根目录 `AGENTS.md` 和本文。
2. 核对当前提交、工作区状态及 PDF 哈希；若已超过本文基线，以 Git 历史和更新后的本文为准。
3. 直接打开 PDF 的目标节页面并开始人工阅读；不要先跑全库扫描，也不要根据旧审计宣布进度。
4. 从规则语义走到真实代码、公开路径、最小回归和提交，然后继续下一个规则簇。
## 2026-08-11 P-1 through P-6 audit checkpoint: PDF pages 59-64

The active goal is still the expanded P-1 through P-6 manual PDF-to-Markdown,
GraphV2, public-bidirectional-kernel and architecture audit. The old Chapter 6
material below remains historical context; it is not the current next step.

Current stable commits after the earlier page-58 checkpoint:

- `284279fc`: P-13.4.1-.2 audit and removal of false suffix-string citations.
- `e918b0cc`: P-13.4.3 audit, typed `dehydro`/`nor` boundary and two GraphV2 fixtures.
- `52177cc8`: P-13.5 audit, six new printed-example GraphV2 fixtures, real P-28
  bipyridine public-path check, and downgrade of disconnected helpers.
- `55062ea5`: P-13.6-.7 audit and removal of lexical P-13.6 decision guessing.
- `69b2c001`: P-13.8 audit, including the previously missing P-13.8 prefix table.

PDF pages 48-64 have now been visually reviewed once and recorded in
`rules/en/iupac-blue-book-2013-v3/sections/P-01/P-01.page-review.md`. P-13 ends
on PDF page 64. The next page to render and inspect is PDF page 65, which
continues P-14.1.2 Table 1.3. Do not reread pages 48-64 merely to reconstruct
context; use the repaired Markdown first and return to a page only for a newly
identified ambiguity.

All 69 current P-01 GraphV2 example files were deserialized as the core
`chemsema_chemical_graph::ChemicalGraphV2` and passed `validate()`. This proves
only fixture validity, not rule completion. The temporary core integration test
was deleted and `D:\Projects\chemsema` was clean afterward.

The main architectural finding is now stronger: normative evidence must be
emitted by typed graph operations and candidate construction, not guessed after
rendering from name substrings. The P-13.4.1/.2 and P-13.6 lexical decision
hooks were removed. The eventual refactor should represent at least:

1. a typed graph edit with explicit atom mapping, hydrogen accounting and
   reversibility (`replace`, `add`, `subtract`, `join`, `fuse`, `cyclize`);
2. a candidate carrying construction method, selection role, lexical
   provenance, applicability domain, source rule and rank evidence;
3. grammar rendering/parsing that consumes that candidate rather than
   reclassifying its final string;
4. public forward and reverse routes sharing the same operation semantics.

Do not begin the broad refactor until more P-14/P-15 constraints have been read.
Small corrective deletions or status downgrades remain appropriate when the PDF
proves an existing claim false.

Unclosed printed-structure fixtures from pages 54-64 include the earlier P-13.2
complex replacement examples; P-13.4.3 labdane, germacrane, morphinan and
fullerene examples; P-13.5.3 androstane/fullerenic cyclizations; all five P-13.6
multiplicative products; both P-13.7 fusion constructions; and the P-13.8
morphine, carbohydrate, peptide and steroid examples. Recover complex graphs by
systematic-name lookup when useful, then verify connectivity, locants,
hydrogens, charge and stereochemistry against the already identified PDF page.
Never add exact molecule/name branches.

Latest narrow validation at this checkpoint:

- focused `en009_strict_section_evidence` tests through P-13.8 passed;
- `cargo check --workspace` passed;
- `git diff --check` passed;
- the core GraphV2 fixture validation described above passed;
- broad `cargo fmt --all -- --check` still has pre-existing unrelated drift, so
  do not bulk-format the repository.

### Follow-on checkpoint: PDF pages 65-71

The audit then continued through PDF page 71. Stable commits are:

- `64b9550e`: P-14.1 bonding-number and lambda audit; all three rules reduced
  to partial because production graph calculation and descriptor grammar are
  duplicated across P-22/P-25/P-27/P-46 and generic evidence is post-render.
- `2c2a47fc`: P-14.2 numerical-prefix audit; the shared 1-9999 basic, complex
  and assembly grammars remain verified production primitives.
- `a917a7d5`: P-14.3.1-.3 locant-type, position and citation audit; all reduced
  to partial because locant ASTs and structural-unit ownership are fragmented.
- `4cfa86f6`: P-14.3.4-.5 omission and lowest-set audit; both reduced to
  partial. `LocantOmissionContext` is only a test-called heading enum, while a
  real haloalkane lowest-locant route works but does not emit P-14.3.5 decision
  provenance.

The next PDF page is 72, continuing P-14.4 after page 71 introduced the
numbering seniority list and item (a). Pages 65-71 are recorded in the page
ledger and must not be reread merely to regain context.

New architecture constraints from this range:

- one shared bonding-number authority must replace duplicated P-25/P-46 and
  other route-local calculations;
- one typed locant tree must represent primary characters, primes,
  superscripts and structural-unit ownership across fusion, phane, assembly,
  element and ordinary numeric locants;
- locant omission needs graph-derived proof (parent family, symmetry,
  substitutable positions, complete modification and positional-isomer
  analysis), not a boolean enum label;
- rule decisions must originate before rendering from the typed candidate.

Printed GraphV2 fixtures for P-14.1, P-14.3.2 and the many P-14.3.4 examples
remain pending and are explicitly listed in their repaired Markdown files.

### Follow-on checkpoint: PDF pages 72-77

The audit continued through PDF page 77. Commit `4684058f` rewrote P-14.4 from
the complete six-page source and reduced it to partial. The general
`NumberingFeature` and within-tier comparators reproduce items (a)-(j) only for
caller-supplied profiles and have no production callers; actual alkane, cyclic,
fusion, isotope and stereo modules duplicate selected priority slices. The
post-render decision hook also cites P-14.4 merely from the presence of an
Arabic locant. The required refactor is therefore an ordered candidate rank
vector populated by typed graph analysis, not a final-name classifier.

PDF pages 72-76 contain the rest of P-14.4; page 77 starts P-14.5 and P-14.5.1.
All are recorded in the page ledger. The next PDF page is 78, continuing
P-14.5.1. Printed P-14.4 GraphV2 fixtures remain pending and are listed as a
single explicit boundary in the repaired P-14.4 Markdown.

### Follow-on checkpoint: PDF pages 78-85

The audit has now continued through PDF page 85. Stable commits after the
page-77 checkpoint are:

- `7e85e57b`: P-14.5.1-.4 audit; all four rules reduced to partial and false
  post-render P-14.5.3/.4 decisions removed.
- `ac41ef55`: P-14.6-.7 audit; corrected P-14.6 to compare complete character
  streams rather than punctuation-only streams, reused it in the real P-24.6
  component path, and added four core-valid pyrrole/phosphinine GraphV2
  fixtures.
- `5efd53eb`: P-14.8 audit; both adduct rules reduced to partial and one
  core-valid `discrete-composition` ethanol—pyridine fixture added.

PDF pages 78-85 are recorded in the page ledger. P-14 ends on page 84; P-15.0
ends on page 85 and P-15.1.1 begins there. The next PDF page to render and
inspect is page 86, continuing P-15.1.1 after Fig. 1.1. Do not reread pages
78-85 merely to reconstruct context.

P-14.5 showed that citation keys need formatted token provenance and explicit
ownership of internal substituent locants versus parent locants. P-14.6 showed
that the final tie-break must compare the original aligned character streams;
filtering punctuation first was normatively wrong. P-14.7 distinguishes
structurally present indicated hydrogen from hydrogen demanded by a suffix
operation, so the future graph-edit program must account for hydrogen demand
and atom mapping rather than infer either state from parenthesized `H` text.
P-14.8 requires a composition candidate with component graphs, integer counts,
P-41 class evidence, inorganic-order evidence and whole-name designation; the
current helper accepts caller-supplied integer ranks and has no public reverse
grammar.

P-15.0 adds a decisive architecture constraint: a nomenclature type is not one
exclusive enum attached to a final name. Most systems compose an ordered series
of substitutive, additive, subtractive, replacement, multiplication and other
operations. A candidate therefore needs an ordered reversible operation
program plus its allowed nomenclature system/domain and designation eligibility.
Rendering, parsing, selection and rule provenance must consume that same
program. Exact-name or exact-structure dispatch remains forbidden.

New embedded fixtures in this range are:

- `P-14.7.1-1H-pyrrole.graph-v2.json`;
- `P-14.7.1-3H-pyrrole.graph-v2.json`;
- `P-14.7.2-phosphinine.graph-v2.json`;
- `P-14.7.2-phosphinin-2-1H-one.graph-v2.json`;
- `P-14.8.1-ethanol-pyridine-1-1.graph-v2.json`.

Each was deserialized and validated by the core
`chemsema_chemical_graph::ChemicalGraphV2`; the temporary tests were deleted
and `D:\Projects\chemsema` was clean. This proves only fixture validity.
Remaining printed fixtures are explicitly inventoried in the corresponding
Markdown, including all P-14.5 ordering structures, three P-14.6 structures,
eight later P-14.7.2 structures and the other P-14.8 compositions. Complex
structures should be recovered by systematic-name lookup and checked against
the already reviewed PDF drawing.

Latest narrow validation:

- focused P-14.5, P-14.6, P-14.7 and P-14.8 evidence tests passed;
- the real P-24.6 public component-ordering test passed after shared-comparator
  reuse;
- the P-14 typed-helper unit test passed;
- `cargo check --workspace` and `git diff --check` passed.

### Follow-on checkpoint: PDF pages 86-100

The audit has continued through PDF page 100. Stable commits after the
page-85 checkpoint are:

- `5112f483`: P-15.1.1-.3;
- `f83de96d`: P-15.1.4-.6;
- `b653eb59`: P-15.1.7, including removal of unconditional global P-15.1.7
  provenance while preserving the real graph-derived P-15.1.7.1 alkane path;
- `46808ef7`: P-15.1.8 retained-name substitution;
- `44490d03`: P-15.2.0 functional-class scope;
- `d3a65147`: P-15.2.1-.2;
- `6e1eed28`: P-15.2.3-.4;
- `54e078ee`: P-15.3.0 and the opening of P-15.3.1;
- `8ec3d68a`, `d9254e96`, `41c6b435`: P-15.3.1 simple, concatenated and
  numbering rules through page 99;
- `aa56b599`: completion of the P-15.3.1 current pass and opening of
  P-15.3.2 on page 100.

PDF pages 86-100 are recorded in the page ledger. The next PDF page to render
and inspect is page 101, continuing P-15.3.2.1. Do not reread pages 86-100 to
reconstruct context; use the repaired P-15 Markdown and return to an image only
for a new ambiguity.

All P-15.1 and P-15.2 broad leaves inspected in this range are partial. In
particular, old post-render or unrelated-public-roundtrip assertions were not
accepted as evidence. The current retained-name and functional-class policy
helpers are isolated/test-only and overlap with family-specific decisions.
P-15.2 requires class seniority from P-41/the family section and rejects
functional-class naming for polyfunctional compounds in favor of substitutive
nomenclature.

P-15.3.0-.2 were also reduced to partial. The present general layer accepts
caller assertions for repeated-parent count, link equivalence, multiplier
style, enclosure and branch signatures. It does not discover repeated
isomorphic parent subgraphs, central linkers, identical substitution, retained
numbering or a reverse grammar from the public graph. Printed structures from
pages 95-100 are now inventoried in `P-15.3.0.md`, `P-15.3.1.md` and
`P-15.3.2.md`; their fixtures remain pending rather than being replaced with
dummy atoms or exact-name branches.

New architecture constraints from P-15 are:

1. nomenclature type is an ordered reversible operation program, not one
   exclusive enum on a rendered name;
2. prefix/suffix construction must preserve operation chronology as well as
   precedence rank;
3. GraphV2 needs typed external attachment ports carrying bond order before
   displayed polyvalent fragments can be represented faithfully;
4. multiplicative naming needs graph decomposition into repeated isomorphic
   parents and a typed central linker, with both multiplicative and ordinary
   substitutive candidates generated from the same decomposition;
5. multipart numbering orients each component from its multiplied-parent end
   and respects fixed numbering. The existing
   `orient_multipart_multiplicative_components` instead sorts caller-supplied
   component locant vectors and is not evidence of this rule.

The `MultiplicativeParentClass` acyclic eligible variant was corrected from
`NoncarbonAcyclicParentHydride` to
`NonhydrocarbonAcyclicParentHydride`: carbon content alone is not the
exclusion; saturated and unsaturated acyclic hydrocarbons are. This is a
general semantic correction, not a molecule special case.

Latest validation:

- focused `en009_strict_section_evidence` P-15.3 tests passed;
- `cargo check --workspace` passed;
- `git diff --check` passed;
- no exact molecule/name branches were added.

#### Page-101-to-105 addendum

The audit then continued through PDF page 105:

- `d5e8885a`: page 101 example inventory plus core-validated GraphV2 fixtures
  for 2,2′-oxydiacetic acid and 3,3′-oxydipropanoic acid;
- `9cfe43de`: page 102 prime/PIN boundary;
- `dc4a70ef`: page 103 nitrogen locants, `bis`/`tris` ambiguity and substituted
  identical-parent conditions;
- `df818171`: page 104 preferred example series and general-only boundary;
- `36ff8658`: completion of P-15.3.2 on page 105 and downgrade/opening audit of
  P-15.3.3.

The next PDF page is 106, continuing P-15.3.3.1. P-15.3.2 is now fully
represented in current-pass Markdown, but remains partial: locants, mapped
substituent ownership, symmetry, enclosure and alternative PIN selection are
still caller-supplied helper facts rather than one public GraphV2 candidate
pipeline. P-15.3.3 was reduced to partial and its unrelated hexane public
roundtrip assertion was removed. Latest focused P-15.3.2/.3 tests,
`cargo check --workspace` and `git diff --check` passed.

#### Page-106-to-113 addendum

The audit has now continued through PDF page 113. Stable commits after the
page-105 checkpoint are:

- `61d3ca77`: completion of P-15.3.3, including the rule that an
  unsymmetrical central group is usable only when its outward and subsequent
  bonds are identical;
- `7be03069`: P-15.3.4 forbidden linker/unit boundaries;
- `55447fa4`, `e2077ba6`, `b45965a6`: P-15.4 introduction, replacement
  prefixes/Table 1.5, application modes, and fixed heteroatom numbering;
- `92f4d4cf`: P-15.5 opening and the 4H-thiopyran example;
- `43e784ce`: complete visual transcription of Table 1.6 and all page-112
  suffix examples as molecular-fragment GraphV2 fixtures;
- `a77c7188`: completion of P-15.5.3 on page 113, addition of the previously
  missing P-15.6.0 leaf, and all distinct page-113 structures.

The next PDF page is 114, beginning the actual P-15.6.1 formation rules. Do
not reread pages 106-113 to reconstruct context. The repaired Markdown and
page ledger contain the source content; reopen a rendered page only for a
specific ambiguity.

P-15.3.3 and P-15.3.4 remain partial because repeated parent/linker identity,
link symmetry and excluded-unit classification are caller assertions, not
public GraphV2 decomposition. P-15.4.0-.3 remain partial because replacement
prefix/rank/bonding helpers consume caller-linearized parents and do not expose
a mapped `ReplaceSkeletalAtom` operation through both public directions.
P-15.5.1-.3 remain partial because the accurate Table 1.6 lexical vocabulary
and functional-parent routing still do not discover functional oxygen roles or
perform/reverse a mapped `ReplaceFunctionalOxygen` graph edit.

The earlier statement that GraphV2 still needed typed external attachment
ports is now superseded. The core `D:\Projects\chemsema` GraphV2 has the
`molecular-fragment` profile and structured `freeValences`; page-112 printed
suffix groups were therefore captured without dummy completion atoms or a
nomenclature-local schema patch. Ten page-112 fragments and eight distinct
page-113 molecular structures were deserialized as the real
`chemsema_chemical_graph::ChemicalGraphV2` type and passed `validate()`. The
temporary core tests were deleted and the core worktree was clean. This proves
only faithful structure storage.

P-15.6.0 adds another general architectural primitive: conjunctive
nomenclature is formally a hydrogen-subtracting mapped join between an
acyclic principal-group component and a cyclic component through C-C bond
formation. The present public layer has only string construction and a policy
status helper. The eventual shared operation should resemble
`JoinComponents { left_atom, right_atom, order, removed_hydrogens, atom_map }`
and must be consumed by both rendering and parsing. Exact molecule/name
dispatch remains forbidden.

Latest validation:

- all eighteen new page-112/113 GraphV2 fixtures passed real core validation;
- focused P-15.5 and new P-15.6.0 evidence tests passed;
- the new P-15.6.0 partial registry leaf and independent evidence probe passed;
- `cargo check --workspace` and `git diff --check` passed;
- no molecule/name special case or unrelated public roundtrip was added.

#### Page-114-to-117 addendum: P-15 closed

The P-15 current pass is now complete through PDF page 117. Stable commits are:

- `1fa18087`: P-15.6.1.1-.3 opening, six page-114 structures, and downgrade of
  the false verified status;
- `ce93fb1e`: P-15.6.1.3-.5 through page 115, six further structures, and the
  removal of the non-normative four-side-chain ceiling;
- `3824d7fe`: completion of P-15.6.1, opening audit of P-15.6.2, and five
  page-116 structures;
- `d7d68f00`: completion of P-15.6.2-.3 and four page-117 structures.

The next PDF page is 118, which begins P-16 Name Writing. Pages 114-117 are
fully represented in the repaired P-15.6 Markdown and page ledger; do not
reread them except to resolve a new, localized ambiguity.

P-15.6.1-.3 are all partial. The current helpers format caller strings,
distances, positions, pre-ranked candidates and pre-segmented names. They have
no production callers and do not discover the cyclic/acyclic decomposition,
principal-group path, limitations, ring seniority or reverse grammar from
GraphV2. The old public hexane roundtrip assertions were removed from all
three leaves. The five P-15.6.2 limitation enum values match the source but are
only caller-set rejection labels.

One general implementation defect was corrected without adding a special
case: `conjunctive_identical_side_chain_prefix` previously supported only
`di`, `tri`, and `tetra`, although P-15.6.1.4 says `di`, `tri`, etc. It now
reuses the existing P-14.2 `basic_numerical_term` generator; a `penta`
regression assertion confirms the removed artificial ceiling.

Seventeen distinct page-114-to-117 structures were embedded as GraphV2 and
passed the real core type's `validate()`. PubChem was used only to recover
connectivity for selected systematic names (including CIDs 11206232, 21220663
and parent 2H-isoindole CID 3013853), then every graph was checked against the
printed drawing. During this batch the core worktree acquired unrelated GUI
worker changes owned by another task/user. They were not touched; each
temporary nomenclature validation test was deleted. Do not claim the core
worktree itself is currently clean without rechecking.

Latest validation:

- focused P-15.6 evidence tests and independent section probes passed;
- the P-15 general unit test including the five-side-chain numerical prefix
  passed;
- `cargo check --workspace` and `git diff --check` passed;
- no exact molecule/name dispatch was added.

#### PDF page 143 addendum: P-21 source closed

Stable page commit: `ca985351` (`audit Blue Book page 143 acyclic parent
hydrides`). PDF page 143 was read visually once and must not be reread merely
to reconstruct context. The next page is PDF page 144, continuing P-22.1.1
with its printed examples.

Page 143 closes P-21.2.3.2 skeletal-replacement chains and all of P-21.2.4
nonstandard bonding numbers, then opens P-22/P-22.1/P-22.1.1. The nine distinct
page-143 printed structures are embedded as GraphV2: three carbon-containing
skeletal-replacement chains and six lambda-bearing chains. All nine were
deserialized and validated using the real
`chemsema_chemical_graph::ChemicalGraphV2` type in `D:\Projects\chemsema`;
the temporary core test was deleted and no unrelated core changes were touched.

The six P-21.2.4 printed examples and all three P-21.2.3.2 examples execute
through both public nomenclature directions. A general defect was found in the
alternating heterogeneous-chain route: it omitted lambda descriptors even
though the homogeneous and replacement routes handled them. The route now
composes the shared `render_chain_lambda_descriptors` head, and inverse parsing
uses `split_optional_lambda_head` plus `apply_lambda_head` before canonical
comparison. The public section trace now categorizes lambda-bearing homogeneous,
alternating, and replacement chains as P-21.2.4. No name or molecule branch was
added.

P-21 is now source-complete in the direct PDF pass. P-21.2.3 remains partial
for one already known architectural reason: the selected P-62 nitrogen route
must parse parent/substituent fragments and perform a mapped join at nitrogen.
The printed `N-silylsilanamine` graph is Si-N-Si, while the old representative
inverse table constructs N-Si-Si and forward naming of the correct graph is
unsupported. Do not add an exact-name graph patch.

P-22.1.1 was downgraded from premature Verified to partial because page 143
contains only its opening prose and the printed examples continue on page 144.
The old public evidence test now states the expected rule status explicitly,
so a working cyclohexane roundtrip is no longer allowed to imply source review
completion.

Validation at this checkpoint:

- all nine new page-143 fixtures passed real core GraphV2 validation;
- full `en014_public_api_p21_parent_hydrides` passed (5/5, approximately 32 s);
- focused P-22.1.1 public roundtrip/status evidence passed;
- `cargo check --workspace` and `git diff --check` passed;
- no temporary generator or core validator remains;
- no exact molecule/name branch was added.

#### PDF page 144 addendum: P-22.1.1 closed, annulene public gap exposed

Stable page commit: `ae09d235` (`audit Blue Book page 144 monocyclic
hydrocarbons`). PDF page 144 was read visually once and must not be reread to
reconstruct context. The next page is PDF page 145, continuing the printed
P-22.1.2 annulene examples.

Page 144 closes P-22.1.1 with cyclopropane, cyclohexane, and
cyclotetradecane. Their existing P-1 GraphV2 fixtures were reused and all three
now execute through both public directions with relabel/reversal invariance.
P-22.1.1 is therefore source-complete and restored to Verified only after the
continuation was read.

The page then gives P-22.1.2's annulene definition, odd/even indicated-H rule,
general-name versus standalone-PIN boundary, benzene exclusion, and numbering
difference between annulenes and cycloalkapolyenes. It prints benzene,
[10]annulene/cyclodeca-1,3,5,7,9-pentaene, and
[12]annulene/cyclododeca-1,3,5,7,9,11-hexaene; the examples continue on page
145. Five existing graphs were reused and a new twelve-membered alternating
ring GraphV2 was added. All six page-144 graphs passed the real core type's
deserialization and validation.

A public probe established that the two cycloalkapolyene PINs generate
correctly, but `[10]annulene` and `[12]annulene` fail public inverse parsing and
are misclassified by the broad bracket-name route under P-10. The internal
`annulene_name`/`parse_annulene_name` helpers have no production caller, and
systematic structure-to-name is also unsupported. P-22.1.2 was consequently
downgraded from false Verified to partial. After page 145 closes the examples,
the general solution should connect the annulene grammar to one alternating
mancude-ring recognizer/constructor shared by both directions. Do not add exact
annulene names.

Validation at this checkpoint:

- all six page-144 printed graphs passed real core GraphV2 validation;
- all three P-22.1.1 printed examples passed public bidirectional roundtrip in
  the focused evidence test (approximately 53 s);
- the P-22.1.2 lexical-boundary/status evidence passed;
- `cargo check --workspace` and `git diff --check` passed;
- all temporary probe/generator/core-validation tests were deleted;
- no exact molecule/name branch was added.

#### PDF page 145 addendum: general annulene path connected

Stable page commit: `57c0eb54` (`audit Blue Book page 145 annulenes and
retained parents`). PDF page 145 was read visually once and must not be reread
to reconstruct context. The next page is PDF page 146, beginning Table 2.2 for
P-22.2.1 retained mancude heteromonocycles.

Page 145 closes P-22.1.2 with the printed pairs
`1H-[7]annulene`/`cyclohepta-1,3,5-triene` and
`1H-[13]annulene`/`cyclotrideca-1,3,5,7,9,11-hexaene`. It then closes P-22.1.3
with toluene, the three xylene isomers and aliases, mesitylene versus
1,3,5-trimethylbenzene, the substitution restrictions, and rejection of
cumene/cymene. P-22.2.1 opens at the bottom; its Table 2.2 continues on pages
146-148, so that leaf was downgraded from false Verified to partial.

The page-144 public gap was fixed generically. `annulene_parent_graph` builds
an unsubstituted carbon ring above six members with the maximum number of
noncumulative double bonds; for odd rings, locant 1 is the unique carbon with
two single ring bonds. `annulene_parent_name` recognizes that same graph
property by carbon identity, ring degree, bond types, double-bond count, and
noncumulation, independent of atom ids or order. These operations are now
connected to the public systematic P-22 ring route in both directions.
Preferred requests for the same graphs remain on the independent P-31
cycloalkapolyene route. No annulene name or ring size is listed in production
code; an unprinted nine-membered ring round-trips as `1H-[9]annulene`.

Seven distinct page-145 graphs were checked as the real core GraphV2 type: the
two odd annulenes, toluene, all three xylene isomers, and mesitylene. The five
canonical retained parent names execute publicly; o-/m-/p-xylene inputs
canonicalize to locanted PINs, a Preferred request for the mesitylene graph
returns `1,3,5-trimethylbenzene`, and cumene/cymene remain rejected.

Validation at this checkpoint:

- all seven distinct page-145 graphs passed real core GraphV2 validation;
- all four printed annulene general names and all four corresponding PINs
  passed public graph/name checks (focused test approximately 99 s);
- the unprinted `1H-[9]annulene` public roundtrip passed (approximately 18 s);
- all five retained canonical parents passed public roundtrip (approximately
  80 s), and the alias/PIN/rejection probe passed (approximately 47 s);
- the complete P-22 integration test target compiled after P-22.2.1's status
  was downgraded;
- `cargo check --workspace` and `git diff --check` passed;
- all temporary generator/core-validation tests were deleted;
- no exact molecule/name branch was added.

#### PDF page 147 addendum: Table 2.2 closed, Table 2.3 opened

Stable page commit: `4e826735` (`audit Blue Book page 147 retained
heteromonocycles`). PDF page 147 was read visually once and must not be reread
to reconstruct context. The next page is PDF page 148, continuing Table 2.3.

Page 147 closes Table 2.2 with pyridine, pyrimidine, pyrrole/1H-pyrrole,
selenophene, tellurophene and thiophene. It then opens Table 2.3 with the
unlocanted oxazolidine/thiazolidine/selenazolidine/tellurazolidine retained
names and their 1,3-locanted PINs; the corresponding iso retained names and
1,2-locanted PINs; pyrrolidine; and morpholine plus its S/Se/Te analogues. Six
remaining Table 2.2 graphs and thirteen Table 2.3 graphs were validated as the
real core GraphV2 type; seventeen were new and two reused.

The semantic-record conclusion from page 146 is strengthened, not changed.
Pyrrole adds another retained-general versus indicated-H PIN pair. Saturated
oxazolidine and isoxazolidine families prove the same distinction exists in
Table 2.3, while pyrrolidine and morpholine-family retained spellings are
themselves PINs. The current catalogue stores only locanted oxazolidine forms,
so exact-name additions remain forbidden. Finish page 148, then refactor the
whole table once.

Validation at this checkpoint:

- all nineteen distinct page-147 graphs passed real core GraphV2 validation;
- all Markdown fixture links resolve;
- `cargo check --workspace` and `git diff --check` passed;
- all temporary generator/core-validation tests were deleted;
- no production code or exact molecule/name branch was added.

#### PDF page 153 pending implementation note (visually read once)

Do not reopen page 153. It closes P-22.2.2.1.6 with the preselected names
`1,3,5,2,4,6-triphosphatriborinine` and
`1,3,5,2,4,6-triphosphatriborinane` (see P-12.2). P-22.2.2.1.7 then states
that all locants are omitted from a parent Hantzsch-Widman name when there is
only one heteroatom or omission is unambiguous. Printed contrasts are
`thiepine` (not `1-thiepine`) and `1H-tetrazole` (not
`1H-1,2,3,4-tetrazole`). This makes P-22.2.2 source-complete, but restore its
Verified status only after graphs and real public paths are checked.

P-22.2.3 then opens: rings through ten members use extended Hantzsch-Widman;
fully saturated or fully unsaturated heteromonocycles with eleven or more ring
members use skeletal-replacement `a` prefixes before the corresponding
cycloalkane or annulene name, in the same decreasing Table 2.4 seniority order.
Printed examples are `thiacyclododecane` and
`1-azacyclotetradeca-1,3,5,7,9,11,13-heptaene` (PIN), with the alternative
`aza[14]annulene`. P-22.2.3.2.1 begins: one heteroatom receives locant 1,
omitted unless an indicated-H locant is present; numbering usually proceeds
clockwise unless substituted. Continue this rule on p. 154 only after the
p. 153 batch is committed.

#### PDF page 152 addendum: six-membered stem classes transcribed

Stable page commit: `3be3b9c5` (`audit Blue Book page 152 six-membered
stems`). PDF page 152 was read visually once and must not be reread. The next
page is PDF page 153; its continuation boundary is not yet known.

The page closes the saturated-small-ring series with
1,2,3-oxathiazolidine. For six-membered rings, the least senior heteroatom—the
prefix directly before the stem—selects Table 2.5 group A, B, or C and its
unsaturated/saturated stem. Examples are 1,4-dioxine, 1,3-thiaselenane,
1,3,5-triazine, 1,3-oxazinane, 1,3,5-triphosphinine, 1,3-oxarsinane and
hexasilinane (preselected; see P-12.2).

All eight graphs were added as GraphV2 and passed the real core type. The
existing grammar already selects the group from the least-senior graph atom;
no production change or name branch was required. Public bidirectional
evidence passed in approximately 146 s; internal family tests, Markdown links,
`cargo check --workspace`, and `git diff --check` passed. Temporary generator
and core-validator tests were deleted. P-22.2.2 remains partial until page 153
is read.

#### PDF page 151 addendum: indicated hydrogen closed, small-ring stems opened

Stable page commit: `7eb0910b` (`audit Blue Book page 151 indicated
hydrogen`). PDF page 151 was read visually once and must not be reread. The
next page is PDF page 152, continuing P-22.2.2.1.5.2.

The indicated-H examples are 1H-azepine, 1H-phosphole and 2H-1,3-dioxole.
For mancude three-membered rings, `irine` is used only when every heteroatom is
nitrogen; otherwise `irene` is used, illustrated by 1H-azirine, oxirene and
oxazirene. For saturated three-, four-, and five-membered rings,
`iridine`/`etidine`/`olidine` apply when nitrogen is present and the
corresponding `ane` stem otherwise; page-151 examples are oxetane, azetidine
and 1,2-oxaphospholane. The example series continues on page 152, so
P-22.2.2 remains partial.

All nine graphs were added as GraphV2 and validated by the real core type. The
existing general grammar already derives indicated H from graph bond/hydrogen
state and the stem from ring size, saturation and nitrogen presence; no
production change or name branch was needed. The public P-22.2.2 evidence,
including the newly added coverage categories, passed in approximately 116 s;
the internal complete example-family test, Markdown links,
`cargo check --workspace`, and `git diff --check` also passed. Temporary
generator/core-validation tests were deleted.

#### PDF page 150 addendum: unlike-heteroatom numbering closed

Stable page commit: `90786d3c` (`audit Blue Book page 150 heteroatom
numbering`). PDF page 150 was read visually once and must not be reread to
reconstruct context. The next page is PDF page 151, continuing the
P-22.2.2.1.4 indicated-hydrogen examples.

Page 150 first closes the identical-heteroatom example series with
1,3-dioxolane. P-22.2.2.1.3 then gives the complete unlike-heteroatom rule:
cite kinds in Table 2.4 seniority order; assign locant 1 to the most senior kind
present; first minimize the sorted locant set of all heteroatoms; and, on a
tie, assign lower locants successively in decreasing heteroatom seniority.
Locants are printed at the front in prefix citation order.

The printed examples are 1,3-thiazole, 1,2-oxathiolane,
1,2,6-oxadithiepane, 1,6,2-dioxazepane and 1,2,5-oxazaphosphole. Their five
printed higher-locant contrasts are retained as negative names, not duplicated
graphs. P-22.2.2.1.4 opens by defining indicated H after maximum
noncumulative unsaturation is assigned; an eligible bonding-number-three-or-
higher atom joined to both ring neighbors by single bonds and carrying H is
designated, with lowest locants breaking choices. Its examples continue on
page 151, so P-22.2.2 remains partial.

Four new GraphV2 fixtures were added; the existing 1,3-thiazole and
1,6,2-dioxazepane fixtures were reused. All six passed the real core type.
Public canonicalization accepts all six PINs and rejects all five printed
noncanonical alternatives. The 1,3-thiazole public trace correctly selects the
more specific P-22.2.1 retained-PIN table record, while the general
Hantzsch-Widman parser/renderer still supplies the shared graph semantics.

Validation at this checkpoint:

- all six distinct page-150 graphs passed real core GraphV2 validation;
- the internal Hantzsch-Widman example family test passed;
- public positive and printed-negative evidence passed (approximately 109 s);
- Markdown links, `cargo check --workspace`, and `git diff --check` passed;
- all temporary generator/core-validation tests were deleted;
- no production code, printed-name branch, or negative-name fixture was added.

#### PDF page 146 addendum: Table 2.2 semantic-record defect

Stable page commit: `d84f01e6` (`audit Blue Book page 146 retained
heteromonocycles`). PDF page 146 was read visually once and must not be reread
to reconstruct context. The next page is PDF page 147, continuing Table 2.2.

Page 146 states that saturated retained heteromonocycles are in Table 2.3 and
then gives seventeen distinct mancude Table 2.2 graphs: furan; imidazole;
normal and iso O/S/Se/Te azoles; pyran and its S/Se/Te analogues; pyrazine;
pyrazole; and pyridazine. The Markdown table now records retained general name,
PIN, and shared GraphV2 separately. Fourteen new fixtures plus three reused
fixtures were all validated using the real core `ChemicalGraphV2` type.

Direct public probes exposed a general data-model error. `RetainedSpec` has one
`name` per graph, but the source requires at least: retained-general aliases,
PIN, indicated-H/locanted form, and whether the retained spelling is itself a
PIN. Consequences include unsupported `1H-imidazole` with preferred output
`1H-1,3-diazole`; unsupported `pyrazole` while `1H-pyrazole` is misclassified
Retained; unsupported `pyran` while `2H-pyran` is misclassified Retained and its
preferred graph becomes `2H-oxine`. The oxazole family already has the correct
shape conceptually: an unlocanted retained general name and locanted PIN share
one graph.

Do not fix individual names. Read the remainder of Tables 2.2 and 2.3 through
page 148, then replace the one-string catalogue with semantic records used by
both public directions. The previous en015 test that asserted every catalogue
entry as a public Retained roundtrip was false evidence; it now checks internal
graph/catalogue consistency only, while the rule leaf stays partial.

Validation at this checkpoint:

- all seventeen distinct page-146 graphs passed real core GraphV2 validation;
- the four-family public status probe completed and documented the semantic
  failures (approximately 118 s); its temporary test was deleted;
- the corrected P-22.2.1 internal-catalogue consistency test passed (0.07 s);
- `cargo check --workspace` and `git diff --check` passed;
- all temporary generator/core-validation tests were deleted;
- no exact molecule/name branch was added.

#### PDF page 148 addendum: retained tables closed, preselected-ring priority repaired

Stable page commit: `7de840a0` (`audit Blue Book page 148
heteromonocycles`). PDF page 148 was read visually once and must not be reread
to reconstruct context. The next page is PDF page 149, continuing the printed
P-22.2.2.1 Hantzsch-Widman examples.

Page 148 closes Table 2.3 with pyrazolidine, imidazolidine, piperidine and
piperazine; for all four, the retained spelling is itself the PIN. Their four
new GraphV2 fixtures were built from the shared catalogue graph and validated
by the real ChemSema-core `ChemicalGraphV2` type. P-22.2.1 is now
source-complete.

The catalogue refactor is semantic and table-wide. Each `RetainedSpec` stores
`retained_name`, `pin`, and one graph skeleton. Separate forward and inverse
helpers consume those same records for retained-name and Preferred requests.
Representative public bidirectional tests cover unchanged PINs, indicated-H
PINs, locanted mancude PINs, locanted saturated PINs and iso retained aliases;
the module-level test exhaustively checks every table record without copying a
second name list into the integration test.

Public verification exposed two general route-order defects. First, the
generic Hantzsch-Widman renderer could output `oxole` for the furan graph before
the retained PIN table was consulted. Second, a generic amine route could
reinterpret the azetidine ring as `N-propylpropan-1-amine`. The repair moves one
preselected P-22 ring-parent layer ahead of generic functional and alternative
renderers. It does not inspect any molecule name and fixes the whole graph
class. P-22.2.2 remains partial because its examples and subsequent subrules
continue on page 149.

Page 148 also records that the extended Hantzsch-Widman system covers rings of
at most ten members with at least one heteroatom; combines replacement `a`
prefixes with ring-size/hydrogenation stems; elides final `a` at the specified
junctions; defines unsaturated members as mancude with at least one double
bond; includes Al/Ga/In/Tl and excludes Hg; forbids `azine` for pyridine and
`oxine` for pyran; and requires the final `e` in PINs while allowing its
omission only in general nomenclature.

Validation at this checkpoint:

- all four new page-148 graphs passed real core GraphV2 validation;
- every semantic catalogue record passed retained/PIN graph-isomorphism
  consistency;
- representative P-22.2.1 public retained/PIN bidirectional evidence passed
  (approximately 183 s);
- the P-22.2.2 public evidence remained passing after its honest status was
  downgraded to partial and route priority was repaired (approximately 42 s);
- Markdown links, JSON syntax, `cargo check --workspace`, and
  `git diff --check` passed;
- all temporary generator/core-validation tests were deleted;
- no exact molecule/name branch was added.

#### PDF page 149 addendum: Hantzsch-Widman prefix and stem tables transcribed

Stable page commit: `ff54ae59` (`audit Blue Book page 149 Hantzsch-Widman
tables`). PDF page 149 was read visually once and must not be reread to
reconstruct context. The next page is PDF page 150, continuing the
P-22.2.2.1.2 repeated-identical-heteroatom examples.

The page closes the preceding example pair with mancude thiepine and saturated
oxocane. It then gives complete Table 2.4 in decreasing seniority order: all
twenty-two supported elements, their normal bonding numbers, and exact `a`
prefixes, including `aluma` rather than alumina and `indiga` rather than inda.
Table 2.5 gives the unsaturated and saturated stems for ring sizes three
through ten, including the three six-membered least-senior-heteroatom classes.

P-22.2.2.1.2 opens by placing `di`, `tri`, `tetra`, etc. before the identical
heteroatom `a` term, eliding the multiplier's final `a` before a vowel
(`tetrazole`, not `tetraazole`), assigning the lowest possible heteroatom
locants with one at locant 1, and citing the complete locant sequence at the
front of the name. The first example is 1,5-diazocine; the examples continue on
page 150, so the rule remains partial.

No production change was needed. The general Hantzsch-Widman module already
contains the twenty-two-entry prefix/seniority table, the complete stem table,
general multiplier vowel elision, canonical graph numbering and inverse graph
reconstruction. Thiepine, oxocane and 1,5-diazocine were added as GraphV2
fixtures, validated by the real ChemSema-core type, and exercised through both
public directions without printed-name branches.

Validation at this checkpoint:

- all three new page-149 graphs passed real core GraphV2 validation;
- the internal full Hantzsch-Widman printed-example family test passed;
- the P-22.2.2 public bidirectional evidence, including all three page-149
  names, passed (approximately 61 s);
- Markdown links, `cargo check --workspace`, and `git diff --check` passed;
- all temporary generator/core-validation tests were deleted;
- no production code or exact molecule/name branch was added.
