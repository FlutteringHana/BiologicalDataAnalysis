# 羊栖菜 2 × 2 多组学因子分析流程

本项目按 `sex (F/M) × organ (QN/SZ)` 统一分析代谢组、RNA-seq 和 16S 数据，提取 `sexF`、`organSZ`、`sexF_organSZ` 三类效应，再在 KEGG pathway 层面比较跨组学方向一致性。流程强调可复核的关联证据，不把横断面结果解释为因果关系，也不假定不同组学样本已精确配对。

## 环境

- Python 3.10+（脚本 00 仅使用标准库）。
- R 4.2+。
- RNA-seq 脚本必须安装 Bioconductor `DESeq2`；它也会带入 `SummarizedExperiment`。安装命令：

```r
install.packages("BiocManager")
BiocManager::install("DESeq2")
```

其余 R 脚本使用 base R，不要求 `vegan`、`ggplot2` 或 `jsonlite`。本机若找不到 R，可直接使用：

```powershell
& 'D:\SFCode\SFR\R\bin\Rscript.exe' --version
```

## 输入准备

1. 编辑 [config/project_config.json](config/project_config.json)，确认阈值和路径。
2. 按列模板填写 `data_raw/metadata/sample_raw_table.csv`。`source_unit_id` 不确定时填写 `unknown` 或留空，不要虚构个体对应关系。
3. 放入各组学矩阵。第一列必须是唯一的 feature ID，后续样本列名必须与元数据中的 `assay_sample_id` 完全一致。
4. 编辑 [config/pathway_config.csv](config/pathway_config.csv)，提供 feature/KEGG compound 到 pathway 的映射。格式为：

```text
feature_type,feature_id,pathway_id,pathway_name
metabolome,C00078,map00380,Tryptophan metabolism
rnaseq,gene00001,map00380,Tryptophan metabolism
```

若结果注释列本身已含 `map00380` 或 `ko00380` 形式的 pathway ID，脚本 04 也会自动解析。仅有 compound ID（例如 `C00078`）不足以推断 pathway，仍需映射表。

## 推荐运行顺序

在项目根目录执行：

```powershell
python scripts/00_build_sample_manifest.py --config config/project_config.json
& 'D:\SFCode\SFR\R\bin\Rscript.exe' scripts/01_factorial_metabolome.R --config config/project_config.json
& 'D:\SFCode\SFR\R\bin\Rscript.exe' scripts/03_factorial_16s.R --config config/project_config.json
& 'D:\SFCode\SFR\R\bin\Rscript.exe' scripts/02_factorial_rnaseq.R --config config/project_config.json
& 'D:\SFCode\SFR\R\bin\Rscript.exe' scripts/04_pathway_effect_summary.R --config config/project_config.json
& 'D:\SFCode\SFR\R\bin\Rscript.exe' scripts/05_multiomics_effect_integration.R --config config/project_config.json
& 'D:\SFCode\SFR\R\bin\Rscript.exe' scripts/06_make_main_figures.R --config config/project_config.json
```

RNA raw count 尚未到位时跳过 02；04、05、06 能用已有组学继续运行。缺失组学会产生空的标准输出或在图中标记 `Input not available`。

## 方法与输出

| 脚本 | 方法 | 主要输出 |
|---|---|---|
| 00 | 元数据校验、保守推断 pairing level、矩阵样本名核验 | manifest CSV/JSON、QC 报告 |
| 01 | `log2(x + pseudo-count) ~ sex * organ (+ batch)` | 代谢物效应、归一化矩阵、显著表 |
| 02 | DESeq2 raw-count model `~ batch + sex + organ + sex:organ` | 基因效应、VST 矩阵、显著表 |
| 03 | Shannon/Observed ASV；Bray/Jaccard/Aitchison sequential PERMANOVA；CLR feature model | alpha、beta、taxa、PICRUSt2 效应 |
| 04 | feature → pathway；显著方向计数和 Fisher 合并 p 值 | 三类 pathway summary |
| 05 | RNA/代谢组权重 1.0，PICRUSt2 权重 0.3 | pathway 一致性与证据等级 |
| 06 | base R PDF 绘图 | Fig1–Fig5 |

主效应编码固定为 M 和 QN 参考水平：

- `sexF > 0`：F 高于 M。
- `organSZ > 0`：SZ 高于 QN。
- `sexF_organSZ > 0`：F-vs-M 差异在 SZ 中比 QN 更偏正。

批次只有在所有纳入样本均有批次值且至少存在两个水平时才进入模型。16S taxon 模型是 feature-wise CLR 线性模型，应作为探索性组成数据分析；PICRUSt2 只作为辅助功能证据。Faith PD 因需要系统发育树，当前未配置时明确跳过。

## 玩具数据自检

项目自带覆盖四个设计单元的玩具数据。运行除 RNA（需要 DESeq2）以外的端到端测试：

```powershell
powershell -ExecutionPolicy Bypass -File tests/run_toy_pipeline.ps1
```

安装 DESeq2 后可加 `-IncludeRNA`。测试会写入项目的 `data_intermediate/` 和 `results/`，便于直接检查所有表格、报告和 PDF。

## 结果解释边界

建议使用 “multi-omics association”、“pathway-level concordance”、“sex- and organ-dependent molecular signatures” 和 “cross-sectional evidence”。当样本只在组别层面对应或 16S 为 pooled sample 时，不应声称个体内精确配对、菌群驱动代谢重编程或因果调控。
