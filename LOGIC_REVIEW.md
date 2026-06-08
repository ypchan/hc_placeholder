# hc-placeholder 逻辑审查与优化建议

本文档审查 `hc_placeholder/core.py` 的表生成逻辑和方法学假设。结论先行：当前代码适合生成可追踪的 operational placeholder taxonomy，但这些 placeholder 不应被解释为正式分类单元；如果用于数据库发布或跨批次更新，需要增加稳定命名、版本记录、敏感性分析和质量控制。

## 当前逻辑

脚本执行一条自下而上的层级聚类链：

```text
original sequences
  -> species centroids, id 0.972
  -> genus centroids,   id 0.901
  -> family centroids,  id 0.801
  -> order centroids,   id 0.729
  -> class centroids,   id 0.722
  -> phylum centroids,  id 0.696
```

每一级 `vsearch --cluster_fast` 都使用上一级 centroid FASTA 作为输入。随后代码解析每个 UC 文件，把每条原始序列追踪到 species/genus/family/order/class/phylum centroid，并给每个 rank 的 centroid 分配占位名，例如 `FLPace16S_g000001`。最终输出完整原始序列的 SINTAX FASTA 和多个 TSV 表。

## 表逻辑审查

`placeholder.hierarchy.mapping.tsv` 是核心审计表。它保留：

- `seq_id`：去掉原始 header 中 `;tax=` 后的序列 ID。
- `original_id`：供 UC 追踪使用的原始 FASTA label。
- `*_centroid`：每个 rank 对应的 centroid ID。
- `*_name`：分配给 centroid 的 placeholder 名。
- `lineage`：最终 SINTAX lineage。

这个结构的优点是每条序列都可以追溯到聚类链条，没有只输出 centroid 而丢失原始序列。主要风险是 placeholder 编号依赖输入顺序和 `vsearch --cluster_fast` 的贪婪聚类结果；同一批生物序列如果输入顺序变化，编号可能变化。

## 生态学视角

当前输出适合描述“序列相似性定义的层级单元”，不适合直接声称为真实 phylum/class/order 等生态分类。尤其在群落生态分析中，placeholder rank 的丰富度、beta diversity 或指示类群结果应写成 operational clusters，而不是正式分类名。

建议：

- 把 placeholder taxonomy 用作参考数据库内部层级，而不是生态学结论中的正式系统发育分类。
- 对关键分析报告 singleton 数、各 rank cluster size 分布、每个 rank 的最大/中位 cluster size。
- 对阈值做敏感性分析，例如 species 0.970/0.972/0.985，观察 alpha/beta diversity 和差异类群结论是否稳定。
- 如果样本来自不同环境，应检查是否存在长枝、低质量序列或污染序列造成的人工高阶 cluster。

## 微生物学视角

16S 相似度阈值不能在所有古菌/细菌谱系中等价映射到物种、属、科等 rank。某些谱系 16S 保守，某些谱系分化快；固定阈值会在不同类群上产生不均一的生物学分辨率。

建议：

- 在 README 或发布说明中明确这些 rank 是 placeholder rank，不是命名法规意义上的 taxonomy。
- 输入前做 chimera 去除、非目标 marker 过滤、长度/方向/质量控制。
- 如果输入可能包含 Bacteria、Eukaryota、organelle 或非 SSU 序列，先做 domain 预筛选；`--domain` 只改输出标签，不会自动鉴定 domain。
- 可选保留原始 `;tax=` 字段到审计表，方便之后检查 placeholder 与已有注释是否冲突。

## 统计学视角

`--cluster_fast` 是贪婪聚类，结果通常受输入顺序、centroid 选择和阈值影响。placeholder 数量不是带置信区间的统计估计，也没有表达聚类不确定性。

建议：

- 记录每次运行的输入 FASTA checksum、阈值、`vsearch` 版本、命令行参数。
- 做输入顺序扰动或阈值扰动，估计 placeholder 编号和 cluster 数的稳定性。
- 输出每个 placeholder 的成员数，特别是 singleton 和低丰度 cluster。
- 对跨版本数据库，避免简单重跑后重编号；应使用旧的 centroid/name map 尽量保留已有名称，只给新增 cluster 分配新编号。

## 生物信息学视角

代码当前的核心追踪逻辑是合理的：species UC 把原始序列映射到 species centroid，后续 UC 把上一级 centroid 映射到更高一级 centroid。只要 FASTA label 在 vsearch 输出中不被改变，这条链是可验证的。

已修正或已加入的工程保护：

- `--skip-clustering` 不再强制要求本机有 `vsearch`。
- FASTA 空序列、重复原始 ID、重复 clean ID 会提前报错。
- UC 的 `S`/`H` 字段数会被校验。
- domain 不再硬编码为 `Archaea`，可用 `--domain` 设置。
- CLI 可通过 `pyproject.toml` 安装为 `hc-placeholder`。

建议继续优化：

- 增加运行 manifest，例如 `run.json`，记录版本、参数、阈值、输入 checksum、输出文件名。
- 增加 `cluster.summary.tsv`：rank、placeholder name、centroid ID、parent placeholder、member count。
- 增加可配置阈值文件，例如 TOML/YAML/TSV，而不是只能修改源码。
- 增加稳定命名策略，例如以 parent path + centroid sequence hash 排序，或加载旧 name map 做增量更新。
- 对大 FASTA 输入，考虑流式写输出和更明确的临时文件策略。
- 对 SINTAX 兼容性增加测试，包括 header 中分号、空白、重复 accession 的情况。
