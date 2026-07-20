# Blue Book 宏任务 03 启动记录：P-63 hydroxy compounds, ethers, peroxides, and chalcogen analogues

日期：2026-07-20

## 结论

Macro 03 已启动。第一步不是新增一堆看起来很快的规则，而是先把 P-63 历史 strict 账本扶正。

本轮确认：旧账本中 12 个 P-63 leaf 被标为 strict evidence-v2，但证据主要是 classifier/topic routing 或 “能 render 出非空字符串” 类型，不满足当前 AGENTS.md 要求的 whole-leaf public API 标准。因此这些 strict claims 已经降级。

当前真实进度：

```text
P-63 strict evidence-v2：0/21
P-63 partial public API：4/21
全书 strict evidence-v2：747/1098 = 68.033%
```

## 已降级的旧 strict claims

- P-63.0
- P-63.1.3
- P-63.1.5
- P-63.2.1
- P-63.2.2
- P-63.2.3
- P-63.5
- P-63.6
- P-63.7
- P-63.8.1
- P-63.8.2
- P-63.8.3

这些 leaf 的 evidence-v2 记录已移除；section-audit 和 rule-card 已标为 pending revalidation；规则注册表从 Verified 降为 Implemented。

## 当前可保留的真实 partial public API

- P-63.0：简单 alcohol-family 入口可经公共 API 路由。
- P-63.1.2：简单中性无环 alcohol / diol 后缀切片。
- P-63.1.4：简单 senior oxygen function 场景下的 hydroxy prefix 切片。
- P-63.7：简单中性无环 polyol 切片。

这些是 partial，不是 whole-leaf。P-63.1.2 标题本身包含 alcohols、phenols、enols、ynols；当前只覆盖 alcohol/diol 的无环子域，所以不能 strict。

## 为什么这一步有价值

这一步把 Macro 03 的研发入口从“历史上好像完成了很多”改成“哪些是真的、哪些还缺什么”。后续可以在这个基础上继续实现：

- retained hydroxy names；
- phenols / enols / ynols；
- heterols；
- thiols / selenols / tellurols；
- ethers 和 ether retained names；
- alkoxy / sulfanyl / selanyl / tellanyl substituent groups；
- sulfides / selenides / tellurides；
- peroxides、hydroperoxides、mixed chalcogen analogues；
- cyclic ethers 和 heterocycle routing；
- sulfoxides / sulfones；
- hydroxy/chalcogen salts and partial salts。

后续每个 leaf 只有在完整规则、优先级、正例、反例、边界例、双向 public API、图同构和顺序不变性都满足时，才允许回到 evidence-v2。
