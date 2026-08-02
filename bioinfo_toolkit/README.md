# Bioinfo Toolkit

这是一个生物信息相关工具开发环境。当前内置第一个工具：NCBI 自动化项目下载器，用于按项目保存 metadata、确认下载计划、下载 data，并记录日志和断点状态。

## 环境

当前项目环境位于：

```text
.conda/bioinfo
```

也可以用配置文件重建：

```bat
conda env create -f environment.yml
```

本工具目前只使用 Python 标准库，不强制安装第三方包。

## 配置

主要配置文件是 `config.toml`，可参考 `config.example.toml`。

重要字段：

- `ncbi.email`：建议填写，NCBI 推荐 API 请求带上联系邮箱。
- `ncbi.api_key`：可直接填写，但不建议提交到版本管理。
- `ncbi.api_key_env`：默认读取环境变量 `NCBI_API_KEY`。
- `rate_limit.without_api_key_requests_per_second`：无 API key 时默认 3 requests/s。
- `rate_limit.with_api_key_requests_per_second`：有 API key 时默认 10 requests/s。
- `search`：定义 metadata 检索数据库、关键词和返回数量。
- `download`：定义下载数据库、格式、批大小和人工确认后的 ID 列表。

## 工作流

1. 获取 metadata：

```bat
run_metadata.bat
```

输出到：

```text
metadata/<project_name>/esearch.json
metadata/<project_name>/ids.txt
metadata/<project_name>/esummary.json
```

2. 确认需要下载的数据：

查看 `ids.txt` 和 `esummary.json`。如果只想下载部分 ID，把它们写入 `config.toml` 的 `download.ids`。

3. 生成下载计划：

```bat
run_plan.bat
```

输出到：

```text
metadata/<project_name>/download_plan.json
```

4. 下载 data：

```bat
run_download.bat
```

输出到：

```text
data/<project_name>/
```

也可以一次运行完整流程：

```bat
run_all.bat
```

## 断点续传

工具以“记录/批次”为粒度断点续传：

- 每个下载批次先写入 `.part` 临时文件，完成后再替换为正式文件。
- 已完成批次记录在 `.state/<project_name>/download_state.json`。
- 重新运行 `run_download.bat` 时会跳过已完成文件。

这适合 EFetch 小文件、FASTA、GenBank、SRA runinfo 等记录型下载。真正的 SRA 原始 FASTQ 数据建议后续接入 SRA Toolkit。

## 命令行

```bat
set PYTHONPATH=%CD%\src
.conda\bioinfo\python.exe -m ncbi_downloader show-rate --config config.toml
.conda\bioinfo\python.exe -m ncbi_downloader metadata --config config.toml
.conda\bioinfo\python.exe -m ncbi_downloader plan --config config.toml
.conda\bioinfo\python.exe -m ncbi_downloader download --config config.toml
.conda\bioinfo\python.exe -m ncbi_downloader all --config config.toml
```

## 目录结构

```text
bioinfo_toolkit/
  .conda/bioinfo/          本地 conda 环境
  src/ncbi_downloader/     Python 源代码
  metadata/                NCBI metadata
  data/                    下载数据
  logs/                    日志
  .state/                  断点状态
  config.toml              当前项目配置
  config.example.toml      配置模板
```
