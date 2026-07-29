from pathlib import Path
import re


BASE = Path(r"D:\MyDocuments\Execise for coding_VSCode\WebCrawler\downloads\output\analysisapp\2024\MI202406281520SB31\PN20240430003\MIPA2024064028")
REQUESTED_OUT = Path(r"D:\MyDocuments\Learning\ComputerScience\计算机学习\学习笔记\项目信息\注释文件.md")
FALLBACK_OUT = Path(r"C:\Users\zhang\Documents\Codex\2026-07-17\kegg\outputs\注释文件.md")


def note_for(rel: str) -> str:
    name = Path(rel).name
    parts = Path(rel).parts

    exact = {
        "input": "输入数据与项目配置，包含分组、原始峰表、代谢物注释和总览信息。",
        "Annotation": "代谢物注释结果，通常用于查看代谢物名称、分类、数据库编号和注释来源。",
        "groups": "样本分组信息，记录比较设计和样本所属组别。",
        "Treat1": "一个分析分组方案/处理方案，后续 pair 和 multi 比较基于它展开。",
        "multi": "多组比较设计文件所在目录。",
        "pair": "两两比较设计文件所在目录。",
        "metabolome": "代谢组定性定量主数据，区分 Merge、NEG、POS 等模式。",
        "overview": "项目概览、分析流程、参数和样本信息。",
        "raw": "正负离子模式原始或预处理峰表。",
        "report": "正式报告和默认展示图，用来判断报告主线和默认图表。",
        "results_origin": "平台默认/原始分析结果，通常最适合追溯标准流程输出。",
        "results_custom": "用户在平台上自定义重跑或调整参数后的结果。",
        "1_QC": "质控分析，评估数据稳定性、重复性和整体离群情况。",
        "1.1_TIC": "总离子流图，用于查看 LC-MS 采集过程稳定性。",
        "1.2_qcCor": "QC 样本相关性，用于判断质控样本聚集程度和仪器稳定性。",
        "1.3_qcRSD": "QC 样本 RSD 分布，用于评估代谢物检测重复性。",
        "1.4_allPCA": "全样本 PCA，用于检查整体分组趋势和异常样本。",
        "2_Classification": "代谢物分类统计，用来看代谢物大类组成。",
        "2.1_classification": "代谢物分类饼图/统计结果。",
        "3_Intensity": "全体代谢物丰度分布与样本间整体关系。",
        "3.1_allDensity": "全样本丰度密度分布，判断数据分布形态。",
        "3.2_allViolin": "全样本丰度小提琴图，比较样本整体强度分布。",
        "3.3_allCor": "样本间相关性分析，用于判断重复样本一致性。",
        "3.4_allHeatmap": "全体代谢物或样本热图，用于观察整体聚类关系。",
        "3.5_allCFtree": "全样本层次聚类树，用于观察样本相似性。",
        "4_Twogroup_diffAnalysis": "两两组间差异分析，是筛选差异代谢物和解释组间差异的核心目录。",
        "4.1_univariate": "单变量差异分析，通常包含火山图等结果。",
        "4.2_PCA": "两组比较中的 PCA，用于无监督观察分组趋势。",
        "4.3_PLSDA": "PLS-DA 监督判别分析，用于两组区分和变量筛选参考。",
        "4.4_OPLSDA": "OPLS-DA 监督判别分析，分离组间相关变异和无关变异。",
        "4.5_diffStat": "差异代谢物数量统计，查看上调/下调数量。",
        "4.6_venn": "差异代谢物交集/并集分析，用于比较多个对比组。",
        "4.7_heatmap": "差异代谢物热图，用于查看差异代谢物聚类模式。",
        "4.8_trend": "差异代谢物趋势/聚类分析，用于识别变化模式相似的代谢物。",
        "4.9_correlation": "差异代谢物相关性分析，用于发现代谢物模块或共变化关系。",
        "4.10_barViolin": "重点差异代谢物柱状图/小提琴图，用于展示单个代谢物组间差异。",
        "4.11_ROC": "ROC 分析，用于评估候选标志物区分能力。",
        "4.12_ML": "机器学习筛选或分类结果，用于辅助寻找关键代谢物。",
        "4.13_keggEnrichment": "KEGG 富集分析，把差异代谢物落到代谢通路上。",
        "5_Multigroup_diffAnalysis": "多组间差异分析，用于超过两组的整体比较和趋势筛选。",
        "5.1_multidiffAnalysis": "多组差异代谢物分析主结果。",
        "5.2_multiPCA": "多组 PCA，用于观察多组整体分离趋势。",
        "5.3_multiPLSDA": "多组 PLS-DA，用于多组监督判别。",
        "5.4_multidiffStat": "多组差异代谢物数量统计。",
        "5.5_multivenn": "多组差异代谢物交并集分析。",
        "5.6_multiheatmap": "多组差异代谢物热图。",
        "5.7_multitrend": "多组趋势聚类分析。",
        "5.8_multicorrelation": "多组差异代谢物相关性分析。",
        "5.9_multibarViolin": "多组重点代谢物柱状图/小提琴图。",
        "5.10_multiROC": "多组 ROC 或多分类标志物评估。",
        "5.11_multiML": "多组机器学习筛选或分类模型。",
        "5.12_multikeggEnrichment": "多组 KEGG 富集分析。",
        "NEG": "负离子模式结果。",
        "POS": "正离子模式结果。",
        "Merge": "正负离子合并结果。",
    }
    if name in exact:
        return exact[name]

    if re.match(r"FM-.+_vs_", name) or re.match(r"MM-.+_vs_", name):
        return "具体比较组结果目录，名称表示参与比较的样本组。"
    if "allPCA-" in name:
        return "自定义全样本 PCA 分析运行结果，后缀为平台生成的时间和任务 ID。"
    if "allHeatmap-" in name:
        return "自定义全样本热图分析运行结果，后缀为平台生成的时间和任务 ID。"
    if "barViolin-" in name:
        return "自定义柱状图/小提琴图运行结果，通常用于展示重点代谢物。"
    if "keggEnrichment-" in name:
        return "自定义 KEGG 富集分析运行结果。"
    if "PCA-" in name:
        return "自定义 PCA 分析运行结果。"
    if "diffStat-" in name:
        return "自定义差异代谢物统计运行结果。"
    if "venn-" in name:
        return "自定义 Venn/UpSet 交集分析运行结果。"
    if "heatmap-" in name:
        return "自定义热图分析运行结果。"

    if len(parts) > 0 and parts[0] in {"results_origin", "results_custom"}:
        return "平台结果子目录，按上级分析模块理解。"
    return "分析结果子目录，建议结合上级目录判断用途。"


def main() -> None:
    dirs = []
    for path in sorted([p for p in BASE.rglob("*") if p.is_dir()], key=lambda p: str(p).lower()):
        rel_parts = path.relative_to(BASE).parts
        # Keep the notes at navigation level. Do not expand ion-mode folders
        # or specific comparison groups under them.
        if any(part in {"Merge", "NEG", "POS"} for part in rel_parts):
            continue
        dirs.append(path)

    lines = [
        "# MIPA2024064028 代谢组分析结果目录注释",
        "",
        f"源目录：`{BASE}`",
        "",
        "说明：本注释文件只根据文件夹名称和层级推断用途，尽量不读取具体文件内容。为保持简洁，`Merge`、`NEG`、`POS` 及其下方具体比较组不展开。",
        "",
        "## 目录注释",
        "",
    ]

    previous_depth = -1
    for path in dirs:
        rel = str(path.relative_to(BASE))
        depth = len(Path(rel).parts) - 1
        indent = "  " * depth
        folder = Path(rel).name
        if depth <= 2:
            lines.append(f"{indent}- `{folder}/`：{note_for(rel)}")
        else:
            lines.append(f"{indent}- `{folder}/`：{note_for(rel)}")
        previous_depth = depth

    content = "\n".join(lines) + "\n"
    try:
        REQUESTED_OUT.parent.mkdir(parents=True, exist_ok=True)
        REQUESTED_OUT.write_text(content, encoding="utf-8")
        out = REQUESTED_OUT
        print("saved_requested")
    except PermissionError as exc:
        FALLBACK_OUT.parent.mkdir(parents=True, exist_ok=True)
        FALLBACK_OUT.write_text(content, encoding="utf-8")
        out = FALLBACK_OUT
        print(f"fallback_due_to_permission: {exc}")
    print(out)
    print(f"目录数量：{len(dirs)}")


if __name__ == "__main__":
    main()
