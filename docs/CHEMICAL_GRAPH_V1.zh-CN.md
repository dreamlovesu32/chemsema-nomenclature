# ChemicalGraphV1 规范

## 1. 状态与目标

`ChemicalGraphV1` 是 ChemSema Nomenclature 的稳定、公开、与宿主项目无关的化学结构
中间表示。它是结构到名称、名称到结构两个方向共同使用的唯一核心媒介。

固定协议标识为：

```text
chemsema-nomenclature/chemical-graph/1
```

SMILES、Molfile、CML、CDXML、CCJS 和第三方工具包对象都是外部适配格式，不是命名
算法的内部真相。核心库不得要求调用方依赖 ChemSema 主仓库、GUI 或某个第三方化学
工具包。

## 2. 双向边界

```text
外部结构格式或分子对象
  -> 格式解析与化学语义验证
  -> ChemicalGraphV1
       -> EnglishNamingPlan -> EnglishNameAst -> 英文名称
       -> ChineseNamingPlan -> ChineseNameAst -> 中文名称

英文名称 -> EnglishNameAst -> 语义解析 -> ChemicalGraphV1
中文名称 -> ChineseNameAst -> 语义解析 -> ChemicalGraphV1
ChemicalGraphV1 -> 外部结构格式或分子对象
```

结构侧和名称侧都可以有多个适配器，但规则引擎只接受 `ChemicalGraphV1`。名称解析器
必须先构造对应语言的名称 AST，再生成图；禁止通过查库或模型猜测一个未留规则轨迹的
结构。

## 3. 核心数据模型

概念上的 Rust 形状如下。正式实现可以拆分模块，但不得改变字段语义。

```rust
pub struct ChemicalGraphV1 {
    pub schema: GraphSchemaVersion,
    pub atoms: Vec<AtomV1>,
    pub bonds: Vec<BondV1>,
    pub stereo: Vec<StereoElementV1>,
    pub components: Vec<ComponentV1>,
    pub assumptions: Vec<GraphAssumptionV1>,
}
```

### 3.1 原子

```rust
pub struct AtomV1 {
    pub id: AtomId,
    pub atomic_number: u8,
    pub isotope: Option<u16>,
    pub formal_charge: i16,
    pub radical: RadicalState,
    pub implicit_hydrogens: u8,
}
```

约束：

- `id` 只用于引用，不具有排序、编号、母体优先级或立体优先级语义。
- `atomic_number` 必须是已声明支持的真实元素；查询原子和任意原子不进入 V1。
- `isotope` 是质量数，不是同位素丰度。
- `formal_charge` 是该输入结构的明确形式电荷，核心不得擅自中和。
- 显式氢必须作为普通原子节点出现；`implicit_hydrogens` 只记录未建节点但已确定的氢数，
  两者不得重复计数。
- 进入命名核心时隐式氢数必须已确定；未知氢数是无效输入，不得按常见价态静默猜测。

`RadicalState` 的 V1 取值为 `none`、`singlet`、`doublet`、`triplet`、`quartet`。无法无损映射的
自由基状态返回 `unsupported`。

### 3.2 键

```rust
pub struct BondV1 {
    pub id: BondId,
    pub atoms: [AtomId; 2],
    pub kind: BondKind,
    pub dative_direction: Option<DativeDirection>,
}
```

`BondKind` 的 V1 取值固定为：

```text
single | double | triple | quadruple | aromatic | dative
```

约束：

- 普通共价键的 `atoms` 次序没有化学意义。
- 配位键必须用 `dative_direction` 明确供体和受体；方向不能从数组次序推断。
- 不允许自环、重复键或引用不存在的原子。
- 芳香键是输入语义，不是名称中的“芳香”结论。芳香式与等价 Kekulé 式必须在感知层
  收敛到相同的命名候选和结果。
- 楔键、虚线键和绘图方向不得编码为 `BondKind`。

### 3.3 立体化学

立体化学必须表达化学关系，不得表达画布上的楔线方向或二维坐标。

```rust
pub enum StereoElementV1 {
    Tetrahedral {
        id: StereoElementId,
        center: AtomId,
        references: [StereoReferenceV1; 4],
        parity: TetrahedralParityV1,
    },
    DoubleBond {
        id: StereoElementId,
        bond: BondId,
        left_reference: AtomId,
        right_reference: AtomId,
        relation: DoubleBondRelationV1,
    },
    EnhancedGroup {
        id: StereoElementId,
        group_kind: EnhancedStereoKindV1,
        members: Vec<StereoElementId>,
    },
    Extended {
        id: StereoElementId,
        class: ExtendedStereoClassV1,
        descriptor: String,
        carriers: Vec<StereoCarrierV1>,
    },
    Conformation {
        id: StereoElementId,
        descriptor: ConformationDescriptorV1,
        carriers: Vec<StereoCarrierV1>,
    },
    Unspecified {
        id: StereoElementId,
        descriptor: UnspecifiedStereoDescriptorV1,
        carriers: Vec<StereoCarrierV1>,
    },
}
```

V1 支持四面体中心、双键相对构型以及 `absolute`、`and`、`or` 增强立体组。
`StereoReferenceV1` 可以引用原子或一个已确定的隐式氢。四面体引用不得重复，双键的两个
参考原子必须分别连接在双键两端，增强组只能引用已存在的非组立体元素；这些条件由图校验器
强制执行。`R/S`、`E/Z` 是规则计算结果，不能
作为输入图中唯一的邻接定义。

P-9 扩展后，`Extended` 和 `Conformation` 是正式 V1 图字段，不是审计假设。`Extended`
用于轴手性、面手性、螺旋手性、非四面体中心、多面体中心、spiro/phane/fullerene/ring
assembly 等构型对象；`Conformation` 用于扭转角、三角中心构象、共轭双键构象和环构象
对象。P-94 完成后，`ConformationDescriptorV1` 覆盖 `sp/ap/sc/ac`、`eclipsed`、
`staggered`、`gauche`（输入同义词 `skew` 规范化为 `gauche`）、`bisecting`、`eclipsing`、
`s-cis/s-trans`、`chair/boat/twist-boat/envelope/half-chair/crown/tub/in/out`。
二者必须通过
`StereoCarrierV1` 引用真实的原子、键、轴、平面、扭转、原子集合、孤电子对 phantom carrier、
double-bond duplicate-atom carrier，或共轭双键对 carrier，并参与
`validate`、JSON 往返和图同构。不得把 P-9 构型或构象只写入 `assumptions`，也不得把书写好的
stereodescriptor 字符串当作唯一结构身份。当前未由这些正式变体覆盖的立体单元仍返回
`unsupported`，不得复用现有变体猜测表达。

P-91 图形表示和未知构型使用 `Unspecified`，不是绘图坐标。`CapitalXi` 对应 `Ξ`，
用于未知或未指定的 capitalized CIP 类描述符（例如 E/Z/R/S 类）；`LowerXi` 对应 `ξ`，
用于 lower-case CIP 类；`Wavy` 表示由波浪线输入得到的未知构型状态。其 carrier 必须指向
对应的原子、键或其他正式 carrier，不能只保留“画了一条波浪线”的样式标记。

### 3.4 组分

```rust
pub struct ComponentV1 {
    pub id: ComponentId,
    pub atoms: Vec<AtomId>,
    pub count: u32,
}
```

- 每个原子必须且只能属于一个组分。
- `count` 表示明确的化学计量数，必须大于零。
- 组分数组次序没有命名优先级语义。
- “主成分”“反离子”“溶剂化物”等角色若需决定，必须由规则集根据结构和来源作出，
  不能通过输入数组顺序暗示。

### 3.5 假设记录

适配器作出的任何化学推断都必须结构化记录，例如：

```text
implicit-hydrogens-resolved
aromatic-form-perceived
wedge-bonds-converted-to-stereo
abbreviation-expanded
```

假设记录用于审计，不得替代实际图字段。会改变分子组成、连接、电荷、同位素或明确
立体状态的操作不能仅作为假设静默执行。

同位素替换必须使用真实原子、质量数和正确氢计数；相对构型、混合物和标记组成必须使用相应正式类型。假设字符串不能代替这些语义；无法无损表达时明确拒绝，不得删除信息后返回未标记图。

## 4. 图身份与确定性

以下内容不属于图身份：

- 原子、键、组分和立体数组的排列顺序；
- `AtomId`、`BondId` 等局部标识符的具体数值或字符串；
- 二维或三维坐标；
- 字体、颜色、键长、标签位置及其他绘图属性；
- 来源 SMILES 的书写顺序。

图等价以带属性的化学图同构为准。给定相同规则集版本，任何图同构输入必须产生相同的
名称、相同的规则结论和仅在局部对象引用上等价的决策轨迹。规范 SMILES 不得用作图
同构或命名正确性的定义。

## 5. 感知与规范化边界

进入 `ChemicalGraphV1` 前，适配器负责语法解析、引用完整性和显式语义转换。进入图后，
命名引擎可以计算邻接、连通分量、环系、对称性、价态检查、芳香/Kekulé 等价类、特性
基团和立体事实，但默认不得改变：

- 互变异构体；
- 质子化状态；
- 形式电荷；
- 同位素；
- 自由基；
- 已明确或未明确的立体状态；
- 组分数量和化学计量。

需要改变这些内容的未来标准化流程必须使用单独的、版本化的 profile，并同时返回变换
前后的图和逐步轨迹。

## 6. JSON 交换格式

公开线格式使用 UTF-8 JSON，并与 Rust 类型一一对应。顶层必须包含协议标识：

```json
{
  "schema": "chemsema-nomenclature/chemical-graph/1",
  "atoms": [
    {
      "id": "a1",
      "atomicNumber": 6,
      "isotope": null,
      "formalCharge": 0,
      "radical": "none",
      "implicitHydrogens": 4
    }
  ],
  "bonds": [],
  "stereo": [],
  "components": [
    { "id": "c1", "atoms": ["a1"], "count": 1 }
  ],
  "assumptions": []
}
```

正式发布 V1 前必须同时发布 JSON Schema、有效示例、无效示例和兼容性测试。解析器必须
拒绝未知的必需语义；不得忽略一个可能改变命名的字段后继续生成看似有效的名称。

## 7. 公开 API

核心 API 固定为图接口：

```rust
pub fn structure_to_name(
    graph: &ChemicalGraphV1,
    options: &NamingOptions,
) -> NamingOutcome;

pub fn name_to_structure(
    input: &NameInput,
) -> NameParseOutcome;
```

`NameInput` 必须显式包含语言、规则集和名称类别策略。自动语言识别只能是核心之外的
便利功能。

SMILES 是 V1 的第一个必需适配器：

```rust
pub fn graph_from_smiles(input: &str) -> Result<ChemicalGraphV1, StructureError>;
pub fn graph_to_smiles(graph: &ChemicalGraphV1) -> Result<String, RepresentationError>;
```

SMILES 导入的电子态约定：括号中的氢数是明确的，未写氢表示零，不能用自动补氢消除自由价。适配器在全部连接和闭环完成后，按主族价电子、电荷及实际键构造电子态；当前可确定的零/单自由电子分别映射为 `None`/`Doublet`，不从单个原子 token 提前判定。电荷、同位素、显式氢原子与立体引用必须保留。该计数是输入方言约定，不是 IUPAC 命名规则，也不代表多个自由基中心的分子总自旋。 中性氮按 OpenSMILES 3.1.5 保留三价及五价形式；这与部分工具的普通价态校验不同，不把五价氮的允许范围扩展给碳负离子。

仅凭普通 SMILES 无法确定多电子中心的单重态/三重态等信息时，公共 `name_smiles` 返回 `Unsupported`；语法错误及已确认超出支持价态的输入返回 `InvalidInput`。兼容的字符串错误解析入口仍保留。需要明确电子态的输入可提供完整 V1 图，不得用闭壳层占位图继续命名。芳香和配位环境须满足其各自适配约定，不能把局部价电子计数当作任意芳香体系或金属总自旋的验证。

名称生成不得调用 `graph_to_smiles` 再按字符串处理。名称解析也不得以“能生成一个
SMILES”为完成标准；它必须先产生通过 V1 校验的图。

## 8. 名称 AST 与规则集

`EnglishNameAst` 和 `ChineseNameAst` 是两个独立语法模型。它们可以共享语言无关的
结构引用类型，但不得共享词法、词序、连接符、词尾变化或保留名表。

结构到名称的每个方向均分为：

```text
ChemicalGraphV1
  -> 语言无关的化学事实与候选枚举
  -> 指定语言规则集独立选择和排序
  -> 该语言 NamingPlan
  -> 该语言 NameAst
  -> 字符串
```

名称到结构的每个方向均分为：

```text
字符串
  -> 该语言词法与语法解析
  -> 该语言 NameAst
  -> 带规则引用的语义操作
  -> ChemicalGraphV1
```

禁止把英文字符串翻译成中文名称，或把中文字符串翻译成英文后再解析结构。

## 9. 双向保证

### 9.1 结构往返

```text
Graph A -> 系统名称 -> Graph B
```

若两方向都声明支持该规则族，则 `A` 与 `B` 必须在连接、键型、电荷、同位素、氢、
自由基、组分和立体语义上同构。

### 9.2 名称往返

```text
Name A -> Graph -> Name B
```

不要求字符串相同。结果必须说明：

- `Name A` 是否在指定规则集下合法；
- 它解析出的结构及歧义；
- `Name B` 的名称类别和规则集；
- 两者是否为同一结构的不同系统名、保留名、一般名或首选名。

### 9.3 歧义

一个名称若可合法解析为多个非同构结构，必须返回 `ambiguous` 和候选摘要，不得任选其一。
结构或名称超出覆盖范围时返回 `unsupported`，不得调用在线数据库补全后冒充规则推导。

## 10. V1 首期范围

首期接受普通、完全指定的有机小分子图。以下内容在专门扩展规范发布前明确不支持：

- 查询原子、SMARTS 和 Markush；
- 聚合物、重复单元和不定组成；
- 未展开的缩写、别名和超级原子；
- 反应和原子映射语义；
- 未知键级、未知氢数或未定连接；
- 当前枚举未覆盖的配位和立体类型。

API 可以解析更宽的外部格式，但不得把无法无损落入 V1 的内容静默丢弃。

## 11. 版本兼容

- V1 的现有字段和枚举值发布后不得改变语义。
- 新增可选审计字段可以保持 V1；新增会影响图身份或命名的结构类型必须发布新版本。
- 读取高版本协议时，V1 实现必须明确拒绝，除非存在经过测试的降级转换。
- 每个命名结果必须同时记录图协议版本、规则集版本和适配器版本。

## 12. 验证要求

每个支持的规则族必须同时具有：

- 直接构造 `ChemicalGraphV1` 的正例和反例；
- 多个等价 SMILES 生成同构图并得到相同名称的测试；
- 原子和键任意重排不变性测试；
- 结构到名称再到结构的同构测试；
- 名称到结构再到规范名称的测试；
- 中文与英文各自独立的规范引用和人工复核记录；
- 明确的 `invalid`、`ambiguous` 和 `unsupported` 边界。


## 13. 内部操作上下文

内部母体选择用途由私有上下文传递；外部输入标签不能开启省略描述符的内部路径。原图中的真实同位素、电荷和立体字段保持不变。此约束适用于公共入口及公开辅助函数；各实现的迁移进展单独记入开发记录。
