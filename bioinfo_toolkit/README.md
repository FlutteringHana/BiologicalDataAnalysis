# Bioinfo Toolkit

用于管理生物信息数据下载与转换任务的小工具集。当前核心工具是 `ncbi_downloader`，支持从 NCBI BioProject accession 解析 SRA/SRR 信息、下载 SRA 数据，并调用 SRA Toolkit 转换 FASTQ。

## 环境

推荐使用 Conda 环境：

```bat
conda env create -f environment.yml
conda activate bioinfo
```

Windows 下 `sra-tools` 通常不能直接通过 Conda 的 `win-64` 渠道安装。可以使用 NCBI 官方 Windows 版 SRA Toolkit，并在 `config.toml` 的 `[fastq]` 中配置：

```toml
[fastq]
fasterq_dump_path = ".tools/sratoolkit.3.4.1-win64/bin/fasterq-dump.exe"
prefetch_path = ".tools/sratoolkit.3.4.1-win64/bin/prefetch.exe"
```

`bioinfo_toolkit/.conda/` 和 `bioinfo_toolkit/.tools/` 都是本地目录，已被 `.gitignore` 忽略。

## 配置

复制模板后编辑本地配置：

```bat
copy config.example.toml config.toml
```

常用配置：

```toml
[bioproject]
accessions = ["PRJNA1418924"]

[download]
mode = "sra"
runs = []
max_runs = 0

[fastq]
enabled = true
prefetch_first = true
threads = 4
split_files = true
fallback_to_accession = false
```

说明：

- `bioproject.accessions`：BioProject 编号列表。
- `download.mode = "sra"`：根据 runinfo 里的下载地址保存 `.sra` 文件。
- `download.runs`：只处理指定 SRR；留空表示使用全部解析到的 runs。
- `download.max_runs`：测试时可设为 `1`；`0` 表示不限制。
- `fastq.prefetch_first = true`：先用 `prefetch` 获取完整 accession，再用 `fasterq-dump` 转 FASTQ。
- `fastq.fallback_to_accession = false`：避免 Windows 上直接远程 `fasterq-dump SRR...` 长时间卡住。

注意：runinfo 里的 `download_path` 有时会指向 lightweight/lite 对象。这类小 `.sra` 文件可能不能直接转 FASTQ，表现为 `failed to resolve column 'READ'`。遇到这种情况应使用 `prefetch` 获取完整 accession 目录。

## 工作流

获取 BioProject/SRA/SRR metadata：

```bat
run_metadata.bat
```

生成下载计划：

```bat
run_plan.bat
```

下载 `.sra`：

```bat
run_download.bat
```

转换 FASTQ：

```bat
run_fastq.bat
```

一次运行完整流程：

```bat
run_all.bat
```

当 `[fastq].enabled = true` 时，`all` 会在下载后自动执行 FASTQ 转换。

## 命令行

```bat
set PYTHONPATH=%CD%\src
python -m ncbi_downloader show-rate --config config.toml
python -m ncbi_downloader metadata --config config.toml
python -m ncbi_downloader plan --config config.toml
python -m ncbi_downloader download --config config.toml
python -m ncbi_downloader fastq --config config.toml
python -m ncbi_downloader all --config config.toml
```

## 输出

```text
metadata/<project_name>/runs.txt
metadata/<project_name>/download_plan.json
data/<project_name>/*.sra
data/<project_name>/prefetch/<SRR>/
data/<project_name>/fastq/*.fastq
.state/<project_name>/download_state.json
.state/<project_name>/fastq_state.json
```

`prefetch` 下载可以重复运行，失败后再次运行会尝试续传。
