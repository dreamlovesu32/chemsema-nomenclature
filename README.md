# ChemSema Nomenclature

ChemSema Nomenclature 是一个独立的双语化学系统命名研究与实现项目。项目以 SMILES
作为第一个公开输入接口，目标是在同一套分子图和命名决策上生成：

- 英文系统名称，规则基线为 IUPAC Blue Book；
- 中文系统名称，规则基线为中国化学会《有机化合物命名原则2017》；
- 可机器检查的命名过程、规则引用、覆盖状态和不支持原因。

这个仓库目前处于**研究脚手架阶段**：已经确定范围、资料入口、架构边界和 Rust API
形状，尚未实现真实命名算法。

## 最重要的设计约束

1. SMILES 是输入表示，不是命名算法。算法必须先把 SMILES 解析为分子图；不能按字符串
   模式拼接名称。等价结构可能有许多不同 SMILES，它们必须得到同一命名决策。
2. 中英文放在一个仓库，共享母体候选、特征基团、优先级、编号、取代基排序和立体化学
   分析；只在规则确有差异和最终语言实现时分叉。
3. 每个规则必须记录规范、版本和章节。不能把当前程序输出当作自己的正确性依据。
4. 不把英文名称机械翻译成中文名称。
5. 未覆盖结构必须明确返回 `unsupported`，不得猜测一个看似合理的名称。
6. 正式运行时以 Rust 为核心，不依赖 Python。C++/Java 商业工具及在线服务只可作为研究
   对照，不定义产品语义。

## 新任务从哪里开始

依次阅读：

1. [项目任务书](docs/PROJECT_BRIEF.zh-CN.md)
2. [资料目录](docs/SOURCES.md)
3. [架构草案](docs/ARCHITECTURE.md)
4. [与 ChemSema 的集成背景](docs/INTEGRATION_CONTEXT.zh-CN.md)
5. [研究清单](docs/RESEARCH_CHECKLIST.zh-CN.md)
6. [测试用例规则](cases/README.md)

Rust crate 当前只定义领域边界和结果类型：
`crates/chemsema-nomenclature`。第一项研究工作不是立即堆规则，而是建立可追溯的规则
清单，并确定 IUPAC 2013 与中国化学会 2017 在母体选择和名称实现上的共享与差异。

## 与 ChemSema 主项目的关系

本项目独立研究、独立测试、独立版本化。成熟后可作为 ChemSema 的 Rust 模块或库接入，
但当前不修改 ChemSema GUI，也不负责 SMILES/InChI/InChIKey 的剪贴板功能。
