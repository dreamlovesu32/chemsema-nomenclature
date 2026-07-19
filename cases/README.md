# Test data contract

测试数据是规则证据，不是没有来源的名称集合。结构来源、名称来源和断言强度必须分别记录。
完整工程规则见 [`TEST_DATA_SPEC.zh-CN.md`](TEST_DATA_SPEC.zh-CN.md)。

## 目录

```text
cases/
  schema/case-v1.schema.json       单个 JSONL 记录的机器格式
  normative/en/                    英文规范中的最小金标准
  normative/zh/                    中文规范中的最小金标准
  original/                        为隔离某条规则原创的人工用例
  generated/                       可由固定 Rust 生成器重建的结构
  external/                        外部语料的抽样清单；大型文件不入 Git
```

## 四种断言

- `gold-name`：规范来源足以确定名称、类别和规则章节。
- `gold-status`：规范来源足以确定 invalid、ambiguous 或 unsupported 等状态。
- `invariant-only`：只断言图有效、置换不变或在覆盖后可往返，不提供名称真值。
- `comparison-only`：第三方数据库或引擎结果，只用于发现差异。

只有前两种能决定命名器是否符合规范。PubChem、ChEBI、ChEMBL 和 OPSIN 的名称都不能
未经规范复核升级为 `gold-name`。

## 修改规则

每个用例必须：

- 使用稳定 id；
- 包含 `ChemicalGraphV1`，SMILES 只是附加表示；
- 记录来源种类、版本、章节或外部记录 id；
- 为每个名称断言记录语言、名称类别和规则集；
- 说明该用例隔离的规则或不变量；
- 不复制规范的大段文字、整表或整套例题。

提交前运行：

```text
cargo run -p chemsema-casegen -- validate
cargo test --workspace
```

生成数据必须由 Rust 生成器重建，不手工修补生成文件。大型外部数据集放在忽略的缓存目录，
仓库只提交下载清单、版本、许可、筛选条件、记录 id 和 SHA-256。

