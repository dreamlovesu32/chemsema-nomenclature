# ChemicalGraphV2 多中心相互作用扩展

## 1. 版本边界

固定协议标识：

```text
chemsema-nomenclature/chemical-graph/2
```

V2 完整保留 V1 的原子、二中心键、立体、组分和审计假设字段，并新增
`interactions`。V1 文件仍按 V1 读取；读取方不得把 V2 当作 V1，也不得忽略
`interactions` 后继续命名。

新增字段会影响图身份，因此没有多中心相互作用的 V2 可以经过校验降级为 V1；含有任意
相互作用的 V2 不可降级。V1 不是废弃版本，它仍是普通有机结构的稳定交换格式。

## 2. 为什么不能使用若干条普通键代替

η 配位、多中心键和桥联相互作用不是绘图样式。把 η⁵ 配位强行展开成五条普通二中心键，
或只在 `assumptions` 中写一段字符串，会改变或丢失化学身份，并使名称到结构无法判断
η³ 与 η⁵、端基与桥联、二中心与多中心表示。V2 因此把参与中心作为无序原子集合显式保存。

## 3. 数据模型

```rust
pub struct ChemicalGraphV2 {
    // V1 fields ...
    pub interactions: Vec<MultiCenterInteractionV2>,
}

pub struct MultiCenterInteractionV2 {
    pub id: String,
    pub kind: InteractionKindV2,
    pub centers: Vec<InteractionCenterV2>,
}

pub struct InteractionCenterV2 {
    pub role: InteractionRoleV2,
    pub atoms: Vec<AtomId>,
}
```

`kind` 当前封闭为：

- `coordination`：恰有一个供体中心及一个或多个受体中心；
- `delocalized-bond`：至少三个原子参与的无供受方向离域键。

`role` 封闭为 `donor | acceptor | shared`。配位相互作用不允许 `shared`；离域键只允许
`shared`。一个中心内和各中心之间都不得重复原子。

η、κ、μ 是指定规则集从图事实推导出的名称描述符，不存入图。二维虚线、键长、配位楔线
同样不属于图身份。

## 4. 校验与图同构

- 所有 V1 引用级约束继续适用；
- 组分连通性同时考虑普通键和 V2 相互作用；
- 相互作用 id 和数组顺序不具有化学意义；
- 原子 id、原子数组、中心数组及中心内原子顺序任意重排，不得改变图同构结论；
- η³ 与 η⁵、不同供受角色、不同相互作用种类必须判为不同图。

P-69 的结构到名称和名称到结构只有在相应结构能通过 V2 校验并完成含相互作用的图同构
往返时才算完成。普通单一金属—碳二中心键仍使用 V1/V2 的 `bonds`，不得为了统一而改写成
多中心相互作用。

## 5. P-69 图证据分类入口

`classify_p69_organometallic_graph_v2(...)` 是当前 P-69 生成器前置入口。它不渲染最终名称，
只把图事实落到可审计的章节触发项：

- P-69.2.3：普通二中心金属—碳单键；
- P-69.0/P-69.1：第 13-16 族主族金属—碳证据触发的有机金属范围；
- P-69.2.4：一个碳供体中心到一个金属受体中心的多中心配位；
- P-69.2.5：一个碳供体中心桥联到多个金属受体中心；
- P-69.2.6/P-69.2.7：五个及以上碳原子的 η/ocene 风格供体中心到金属受体中心；
- P-69.3：第 1/2 族金属—碳单键；
- P-69.4：处在环内的金属—碳键；
- P-69.5.1/P-69.5.2/P-69.5.3：有金属—碳证据且含多个金属原子时的多金属 seniority 触发。

这个入口的存在不等于 P-69 名称生成完成；它只是保证后续 generator 不再从普通 V1 键强行猜测
η、μ、桥联或 ocene 关系。
