# Bioinfo Toolkit

一个用于管理生物信息数据下载任务的小工具集。当前核心工具是 `ncbi_downloader`，支持从 NCBI BioProject accession，例如 `PRJNA1418924`，解析关联的 SRA/SRR 信息，并按配置生成下载计划或下载 `.sra` 文件。

## 环境

推荐在项目外或 Conda 默认环境目录中创建环境：

```bat
conda env create -f environment.yml
conda activate bioinfo
```

如果之前在项目目录里创建过 `bioinfo_toolkit/.conda/`，并且已经有可用的 `bioinfo` 环境，可以删除这个目录。它只是本地环境文件，已经被 `.gitignore` 忽略，不应该提交。

## 配置

复制模板后编辑本地配置：

```bat
copy config.example.toml config.toml
```

关键配置：

```toml
[bioproject]
accessions = ["PRJNA1000000"]

[download]
mode = "sra"
runs = []
max_runs = 0
```

说明：

- `bioproject.accessions`：BioProject 编号列表，例如 `PRJNA1418924`。
- `download.mode = "sra"`：根据 runinfo 里的 `download_path` 下载 `.sra` 文件。
- `download.mode = "runinfo"`：只通过 EFetch 保存 runinfo CSV，不下载 `.sra`。
- `download.runs`：只下载指定 SRR，例如 `["SRR123", "SRR456"]`；留空表示使用全部解析到的 runs。
- `download.max_runs`：限制下载数量，`0` 表示不限制；测试时可以设成 `1`。

`config.toml` 是本地配置，已被忽略；仓库只提交 `config.example.toml`。

## 工作流

1. 获取 BioProject/SRA/SRR metadata：

```bat
run_metadata.bat
```

输出：

```text
metadata/<project_name>/bioproject_esearch.json
metadata/<project_name>/bioproject_ids.txt
metadata/<project_name>/bioproject_to_sra_elink.json
metadata/<project_name>/sra_ids.txt
metadata/<project_name>/sra_esummary.json
metadata/<project_name>/runinfo.csv
metadata/<project_name>/runs.txt
metadata/<project_name>/runs.json
```

2. 生成下载计划：

```bat
run_plan.bat
```

输出：

```text
metadata/<project_name>/download_plan.json
```

3. 下载数据：

```bat
run_download.bat
```

输出：

```text
data/<project_name>/*.sra
```

也可以一次跑完整流程：

```bat
run_all.bat
```

## 命令行

```bat
set PYTHONPATH=%CD%\src
python -m ncbi_downloader show-rate --config config.toml
python -m ncbi_downloader metadata --config config.toml
python -m ncbi_downloader plan --config config.toml
python -m ncbi_downloader download --config config.toml
python -m ncbi_downloader all --config config.toml
```

## 断点续传

下载时会先写入 `.part` 临时文件，完成后再替换成正式文件。已完成的 run 会记录在：

```text
.state/<project_name>/download_state.json
```

再次运行时会跳过已完成文件。`.sra` 转 FASTQ 建议后续使用 SRA Toolkit，例如 `fasterq-dump`。
