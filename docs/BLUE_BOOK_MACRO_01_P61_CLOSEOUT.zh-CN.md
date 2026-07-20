# Blue Book 宏任务 01 撤回的收口报告：P-61 detachable prefix and functional-class replacement

日期：2026-07-20

## 更正结论

这份文件原本把 Macro 01 / 任务1 写成“已收口”。该口径已经撤回，不能作为“任务1完成”的依据。

任务1的原定义是 P-61 全章在 whole-leaf evidence-v2 标准下完成；当前真实状态是：

```text
任务1 / Macro 01：open / in-progress
P-61 strict evidence-v2：4/21
P-61 partial public API：6/21
```

已经存在的 4 个 strict leaf 可以保留，但 4/21 不是 P-61 全章完成。

## 可保留成果

- strict evidence-v2 已有：P-61.3.1、P-61.3.4、P-61.11.1、P-61.11.2。
- partial public API 已有：P-61.3.2、P-61.4、P-61.5.1、P-61.7、P-61.8、P-61.9。
- 其余 leaf 的 blocker 记录仍有审计价值，但 blocker 记录不能替代实现。

## 当前规则

任务1仍未完成。除非用户明确改变任务定义，否则不能把审计、partial slice、blocker inventory 写成任务完成。
