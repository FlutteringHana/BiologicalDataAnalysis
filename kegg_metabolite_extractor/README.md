# KEGG Metabolite Extractor

这个项目用于从 KEGG 富集结果中选出通路，再把 `Up_meta` / `Down_meta` 里的代谢物拆成明细表，并尽量从差异代谢物详情表补全 log2FC、P value、FDR、注释等级、m/z、RT 和各样本丰度。

## 双模式

- `manual`：只提取 `target_pathways` 手动配置的通路。
- `significant`：提取全局显著通路。优先按 FDR < `fdr_cutoff`，没有 FDR 时按 P value < `pvalue_cutoff`。
- `both`：同时提取手动通路和全局显著通路。

示例配置已经写入这三条手动通路：

- `map00380 Tryptophan metabolism`
- `map00400 Phenylalanine, tyrosine and tryptophan biosynthesis`
- `map00051 Fructose and mannose metabolism`

## 输入表

富集表会自动识别这类表头：

```text
PathwayID  Pathway  level1  level2  Up  Down  DEM  Total  Pvalue  FDR  Up_meta  Down_meta  URL
```

代谢物详情表也会自动识别常见列名，例如：

```text
FeatureID  Metabolite  KEGG_Compound_ID  log2FC  UpDown  Pvalue  FDR  AnnotationLevel  mz  RT
```

也支持这类差异代谢物表头：

```text
ID  meanControl  meanTreat  foldChange  log2FoldChange  pvalue  FDR  ...  rt(min)  m/z  Name  INCHIKEY  SMILES  Superclass  Class  Subclass  KEGG  Regulation
```

`sample_columns` 为 `auto` 时，程序会把未被识别为元数据的列作为样本丰度列输出。
`meanControl`、`meanTreat`、`foldChange`、`vip`、`INCHIKEY`、`SMILES`、`Superclass`、`Class`、`Subclass` 会自动排除，不会混进样本丰度列。

## 运行

```bat
copy config.example.json config.json
python extract_kegg_metabolites.py config.json
```

或双击：

```bat
run_extractor.bat
```

## 输出

默认输出到 `extractor_output/`：

- `selected_pathways.csv`：被选中的通路及其选择模式、证据等级和方向。
- `kegg_pathway_metabolites.csv`：通路-代谢物明细表。
- `pathway_metabolite_summary.csv`：每条通路拆出的上下调代谢物数量。
- `kegg_pathway_metabolites.json`：结构化结果。

明细表包含：

- 代谢物名称
- KEGG Compound ID
- feature ID
- meanControl / meanTreat / foldChange
- log2FC
- log2FC 公式提示
- VIP
- Up/Down
- P value / FDR
- 注释等级
- m/z
- RT
- 各样本丰度列
