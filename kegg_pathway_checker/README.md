# KEGG Pathway Checker

这个小工具用于检查 KEGG 富集结果表里是否命中指定通路，并输出更细的证据分级、上下调方向、通路内代谢物和 level1 / level2 大类汇总。

## 功能

- 自动识别常见表头：`PathwayID`、`ID`、`pathway_id`、`Pvalue`、`pvalue`、`P.Value`、`FDR`、`Up_meta`、`Down_meta` 等。
- 输出证据等级：
  - `strong`：FDR < 0.05。
  - `moderate`：P value < 0.05，但 FDR 未达显著。
  - `weak`：命中通路 ID 或名称，但 P value / FDR 不显著。
  - `none`：未命中。
- 自动拆分 `Up_meta` / `Down_meta`，生成“通路-代谢物-上下调方向”表。
- 根据 `Up` / `Down` 数量判断通路方向：`Up > Down`、`Down > Up`、`mixed`、`none`。
- 按 `level1` / `level2` 汇总命中通路，方便查看氨基酸代谢、糖代谢等大类结果。

## 文件

- `pathway_checker.py`：主程序。
- `config.example.json`：配置模板。
- `config.json`：本地运行配置，已被 `.gitignore` 排除。
- `run_checker.bat`：Windows 双击运行脚本。
- `checker_output/`：默认输出目录，已被 `.gitignore` 排除。

## 安装依赖

读取 `.tsv` / `.csv` 不需要额外依赖。读取 Excel 建议安装：

```bat
pip install pandas openpyxl xlrd
```

## 配置

首次使用时复制配置：

```bat
copy config.example.json config.json
```

如果表头是常见命名，保留 `auto` 即可：

```json
"default_columns": {
  "pathway_name": "auto",
  "pathway_id": "auto",
  "pvalue": "auto",
  "fdr": "auto",
  "up_meta": "auto",
  "down_meta": "auto"
}
```

也可以手动指定列名或 1 起始列号：

```json
"default_columns": {
  "pathway_name": "Pathway",
  "pathway_id": "PathwayID",
  "pvalue": "Pvalue",
  "fdr": "FDR"
}
```

目标通路示例：

```json
{
  "label": "Tryptophan metabolism",
  "ids": ["map00380", "ko00380"],
  "names": ["Tryptophan metabolism"],
  "enabled": true
}
```

## 运行

```bat
python pathway_checker.py config.json
```

或双击：

```bat
run_checker.bat
```

## 输出

默认输出到 `checker_output/`：

- `pathway_check_results.csv`：每个目标通路的最佳命中、证据等级、方向、P value / FDR。
- `pathway_metabolites.csv`：从 `Up_meta` / `Down_meta` 拆出的通路-代谢物-方向明细。
- `pathway_class_summary.csv`：按 `level1` / `level2` 汇总的命中通路。
- `pathway_check_results.json`：结构化结果。
- `pathway_check_report.md`：适合快速阅读的 Markdown 报告。
