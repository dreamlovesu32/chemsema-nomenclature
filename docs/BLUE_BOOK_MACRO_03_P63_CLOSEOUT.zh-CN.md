# Blue Book 宏任务 03 撤回的收口报告：P-63 hydroxy compounds, ethers, peroxides, and chalcogen analogues

日期：2026-07-20

## 更正结论

这份文件原本把 Macro 03 写成“已收口”。该口径已经撤回，不能作为“任务3完成”的依据。

用户指出得对：任务3原定义是 P-63 全章完成，而不是一次 partial public API / audit pass。因此当前真实状态是：

```text
任务3 / Macro 03：open / in-progress
P-63 strict evidence-v2：0/21
P-63 partial public API：5/21
全书 strict evidence-v2：747/1098 = 68.033%
```

上一版所谓“closeout”的有效部分只有两点：

1. 旧账中 12 个 classifier-only / topic-routing 的 P-63 strict claims 被正确降级。
2. 新增了一个真实但很窄的 P-63.2.4 简单系统醚 public API 子域。

这两点都不等于 P-63 全章完成。

## 本轮实际新增实现

新增 P-63.2.4 简单系统醚 public API 切片：

- `methoxymethane`
- `methoxyethane`
- `ethoxyethane`

覆盖能力：

- `name_oxygen_compound`
- `parse_oxygen_name`
- `structure_to_name`
- `name_to_structure`
- 图同构 roundtrip
- 存储顺序不变性
- 非规范、过时或超域名称拒绝，例如 `ethoxymethane`、`dimethyl ether`、`diethyl ether`、`1-methoxypropane`

这只是 P-63.2.4 的中性简单无环 ether 子域，不覆盖 retained ether names、cyclic ethers、polyethers、branched/longer alkyl ethers、unsaturated ethers 或 chalcogen analogues。

## 当前可保留的 partial public API

- P-63.0：简单 alcohol-family 入口。
- P-63.1.2：简单中性无环 alcohol / diol 后缀切片。
- P-63.1.4：简单 senior oxygen function 场景下的 hydroxy prefix 切片。
- P-63.2.4：简单中性无环 systematic ether 切片。
- P-63.7：简单中性无环 polyol 切片。

## P-63 当前 leaf 状态

| leaf | 状态 | 说明 |
| --- | --- | --- |
| P-63.0 | partial | family introduction 依赖 P-63.1-P-63.8 全家族闭合。 |
| P-63.1.1 | blocked | retained hydroxy names、phenol-family 和 name-kind priority 未闭合。 |
| P-63.1.2 | partial | alcohol/diol 子域存在；phenols、enols、ynols、rings、retained boundaries 未闭合。 |
| P-63.1.3 | blocked | heterols 依赖 heteroatom parent integration。 |
| P-63.1.4 | partial | 简单 hydroxy prefix 存在；完整 seniority/prefix/ring/chalcogen 语境未闭合。 |
| P-63.1.5 | blocked | thiol/selenol/tellurol 等 chalcogen analogue 需要 chalcogen graph semantics。 |
| P-63.2.1 | blocked | ether definitions/methodology 需要完整 ether graph/name framework。 |
| P-63.2.2 | blocked | alkoxy/sulfanyl/selanyl/tellanyl substituent groups 需要 free-valence/prefix 模型。 |
| P-63.2.3 | blocked | retained ether names 需要 retained-name inventory 与拒绝边界。 |
| P-63.2.4 | partial | 简单 systematic ether 子域存在；broader ether parent/substituent selection 未闭合。 |
| P-63.2.5 | blocked | sulfides/selenides/tellurides 需要 chalcogen replacement。 |
| P-63.3.1 | blocked | peroxides/disulfides 等需要 contiguous chalcogen bond semantics。 |
| P-63.3.2 | blocked | mixed chalcogen peroxide analogues 需要异种 chalcogen priority。 |
| P-63.4.1 | blocked | hydroperoxides/peroxols 需要 O-O-H 语义。 |
| P-63.4.2 | blocked | chalcogen hydroperoxide analogues 需要 main-group/chalcogen valence。 |
| P-63.5 | blocked | cyclic ethers/chalcogen rings 需要 heterocycle routing。 |
| P-63.6 | blocked | sulfoxides/sulfones 需要 sulfur oxide valence/charge-safe graph model。 |
| P-63.7 | partial | 简单 polyol 子域存在；broader polyfunctional/chalcogen/seniority 未闭合。 |
| P-63.8.1 | blocked | neutral salts 需要 ion/multicomponent graph policy。 |
| P-63.8.2 | blocked | cyclic salts 需要 heterocycle + salt routing。 |
| P-63.8.3 | blocked | partial salts 需要 stoichiometry、ion、site-specific representation。 |

## 进入任务4前的规则

Macro 03 已重新打开。除非用户明确改变任务定义，否则不能把任务4作为下一个主任务启动。

后续必须继续推进 P-63，直到：

1. P-63 达到 21/21 strict evidence-v2；或
2. 用户明确改变任务3定义；或
3. 某些 leaf 因当前结构模型或规范冲突暂时无法完成，并被记录为真正 blocker。

partial slices 必须继续标为 partial，不能再被包装成任务完成。
