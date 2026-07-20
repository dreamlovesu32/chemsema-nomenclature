# Blue Book 宏任务 03 收口报告：P-63 hydroxy compounds, ethers, peroxides, and chalcogen analogues

日期：2026-07-20

## 结论

宏任务 03 已收口，但不是 P-63 全章 strict evidence-v2 完成。

本任务先把 12 个 classifier-only / topic-routing 的 P-63 历史 strict claims 降级，然后保留并扩展真实 public API 切片。当前状态：

```text
P-63 strict evidence-v2：0/21
P-63 partial public API：5/21
全书 strict evidence-v2：747/1098 = 68.033%
```

这次没有新增 strict evidence-v2 leaf。原因是 P-63 每个 leaf 都跨 retained names、phenols/enols/ynols、ethers、peroxides、chalcogen analogues、cyclic systems、salts 或 polyfunctional priority 等更大结构能力；当前新增实现是可测试子域，不满足 whole-leaf 标准。

## 本轮实际新增实现

新增 P-63.2.4 简单系统醚 public API 切片：

- methoxymethane
- methoxyethane
- ethoxyethane

覆盖能力：

- `name_oxygen_compound`
- `parse_oxygen_name`
- `structure_to_name`
- `name_to_structure`
- 图同构 roundtrip
- 存储顺序不变性
- 非规范/过时/超域名称拒绝，例如 `ethoxymethane`、`dimethyl ether`、`diethyl ether`、`1-methoxypropane`

这只是 P-63.2.4 的中性简单无环 ether 子域，不覆盖 retained ether names、cyclic ethers、polyethers、branched/longer alkyl ethers、unsaturated ethers 或 chalcogen analogues。

## 当前可保留的 partial public API

- P-63.0：简单 alcohol-family 入口。
- P-63.1.2：简单中性无环 alcohol / diol 后缀切片。
- P-63.1.4：简单 senior oxygen function 场景下的 hydroxy prefix 切片。
- P-63.2.4：简单中性无环 systematic ether 切片。
- P-63.7：简单中性无环 polyol 切片。

## P-63 leaf 收口状态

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

## 后续依赖

- Macro 04：carbonyl 与 senior characteristic group，用于完整 hydroxy prefix priority。
- Macro 08：main-group/chalcogen parent hydrides、valence、functional replacement。
- Macro 10：charge/ion naming，用于 salts、sulfoxides/sulfones 和 ionic forms。
- Macro 12：multicomponent salts/adducts。
- Macro 16：retained-name eligibility、phenol/enol/ynol routing、parent selection、general priority。
- Macro 19：multiplicative nomenclature、polyethers、polyfunctional assembly。

## 后续规则

Macro 03 不应继续用零散微切片反复打开。后续只有当某个依赖宏任务交付了对应架构，并且某个 P-63 leaf 能一次满足 whole-leaf evidence-v2 标准时，才回到 P-63 升级 strict。

这轮的价值不是把数字做漂亮，而是让任务 3 变成可信的研发边界：哪里能跑，哪里不能跑，为什么不能跑，全部写到账本里。
