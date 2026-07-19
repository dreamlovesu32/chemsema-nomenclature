# 测试数据规范 V1

## 1. 固定标识

单个用例的协议标识为：

```text
chemsema-nomenclature/test-case/1
```

文件使用 UTF-8 JSON Lines；一行一个完整用例。数组顺序不表达规范优先级。

## 2. 来源等级

从高到低分为：

1. `normative-minimal`：从权威规范的单个例题或明确规则最小化录入；
2. `original-reviewed`：项目原创并经规则章节人工复核；
3. `generated`：由版本固定的生成器构造，用于穷举和不变量；
4. `external-corpus`：ChEBI、PubChem、ChEMBL 等真实结构；
5. `external-engine`：OPSIN 或其他实现的输出。

后两级默认只能产生 `comparison-only`。外部记录即使字段名为 IUPAC name，也不自动成为
指定 Blue Book 或 CCS 版本的规范答案。

## 3. 结构要求

- `structure.graph` 必须符合记录所声明的 `ChemicalGraphV1` 或 `ChemicalGraphV2`；普通有机
  结构继续使用 V1，只有无法用二中心键无损表示的结构才使用 V2。
- `structure.representations.smiles` 可以有多个等价表示，但不能替代图。
- 原子 id 和键 id 只用于引用；验证器必须检查重排不变量。
- 输入无法无损表达的立体、电荷、同位素或组分信息不得静默丢弃。
- V2 用例必须把多中心相互作用计入图同构；删除 `interactions` 后得到的 V1 图不能充当
  往返成功。

## 4. 断言要求

`gold-name` 至少包含：语言、名称、名称类别、规则集和一个规范章节。它只能由
`normative-minimal` 或 `original-reviewed` 来源产生。

`invariant-only` 必须列出具体不变量，当前允许：

```text
graph-valid
atom-order-invariant
bond-order-invariant
equivalent-smiles-invariant
structure-name-structure-roundtrip-when-covered
```

`comparison-only` 必须记录外部系统名称和版本，且失败不得直接判定本项目错误。

## 5. 版权与许可

- 规范用例只录最小结构、名称、章节和项目自己的规则摘要。
- 不扫描、OCR 或转录整页例题集进入 Git。
- 开放数据库按其许可记录来源；大型原文件不重新分发。
- 生成语料属于项目原创，生成器版本和参数必须可重放。

## 6. 冻结与更新

每个语料快照记录：下载 URL、上游版本或日期、文件大小、SHA-256、许可、筛选条件和本地
缓存位置。`latest` URL 只能用于发现新版，不能作为可复现测试输入；下载后必须冻结哈希。

更新外部语料时建立新快照，不覆盖旧哈希。因上游数据改变造成的差异单独审查。

## 7. 首批英文数据范围

- Blue Book P-15.1.7.1、P-21.2.1、P-44.3 和 P-45.2 的最小例题；
- C1-C10 全部无环饱和烃构造异构体，作为不变量和覆盖探针；
- 每个结构后续生成原子、键和 SMILES 表示的置换变体；
- ChEBI 3-star SDF 作为首个真实结构语料，不采用其名称作为金标准。
