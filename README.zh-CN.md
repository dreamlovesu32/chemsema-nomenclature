# ChemSema Nomenclature

**中文** · [English](README.md) · [ChemSema](https://github.com/dreamlovesu32/chemsema) · [Apache-2.0](LICENSE)

**研究阶段的 Rust 系统命名库，目前只覆盖部分英文命名规则。** 可由分子图生成名称，也可把支持的名称解析回结构。通过输入图、规则条款和测试案例，可以追查一个名称是如何选出的。

目前主要开发英文 IUPAC 命名。中文 CCS 命名计划按独立规则实现，尚未开放。仓库中的中文文档可直接阅读。

## 从三个问题开始

| 问题 | 可以查看的实例 |
| --- | --- |
| 甲烷如何表示为分子图？ | [烷烃案例](cases/normative/en/blue-book-2013-alkanes.jsonl)逐条列出分子图、预期名称和规范条款。 |
| 能生成一个合法名称，就可以标为首选名称吗？ | [酰基测试](crates/chemsema-nomenclature/tests/acyl_public_roles.rs)中，`2-aminopropanoyl` 可作一般名称，首选资格仍未确定。 |
| 某组规则适用于哪些结构？ | [开发记录](docs/DEVELOPMENT_LOG.zh-CN.md)列出了已验证的结构类型、反例和待解决的问题。 |

不同结构类型和解析方向的覆盖程度各异。部分烃类、环系、官能团和多酯结构已有可运行案例。非对称多酯网络、多个母体之间的竞争选择仍有缺口。名称能够解析或双向转换成功，都不足以证明它是首选 IUPAC 名称（PIN）。

## 运行两组测试

使用 Rust 1.97 或更高版本及 Cargo，在仓库根目录执行以下命令。

```sh
cargo test --locked -p chemsema-nomenclature --test english_alkanes
cargo test --locked -p chemsema-nomenclature --test acyl_public_roles
```

第一组从分子图案例读取输入。第二组检查连接位点和化学角色对命名的影响，也包含应被拒绝的情形。两组仅覆盖整个库的一小部分。

## 接入 Rust 接口

从[公开函数](crates/chemsema-nomenclature/src/lib.rs)开始。[V1 分子图](docs/CHEMICAL_GRAPH_V1.zh-CN.md)对应 `structure_to_name` 和 `name_to_structure`，[V2 分子图](docs/CHEMICAL_GRAPH_V2.zh-CN.md)对应 `structure_v2_to_name` 和 `name_to_structure_v2`。调用时请保留失败原因，单独检查名称资格。比较结果时，除拼写外还要核对连接关系、电荷和立体化学。

## 如何提交反例

请给出最小分子图或无歧义的结构、转换方向、请求的名称类型、实际输出、预期结果和规范条款。请区分结构解析错误与同一结构存在多个合法名称的情况。

另见[来源目录](docs/SOURCES.md)、[覆盖说明](docs/COVERAGE.zh-CN.md)、[文档导航](docs/README.md)和[第三方声明](NOTICE)。
