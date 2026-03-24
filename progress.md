# Progress Log（AF3_MMseqs_modified）

> 记录每次修改的文件、原因、以及任何静态校验输出。

## 2026-03-24
- 更新 `AF3_MMseqs_modified/run_af3complex.py`：
  - 新增 `--input_dir`（批量）并保留 `--json_path`（单文件/列表）；移除 `--input_json_type` 与 server 分支
  - 新增 `--mode/-m {normal,fast}`，并将调用 `run_intermediate.py` 的子进程参数统一改为“空格形式”
  - 批量输入时会创建临时目录，将每个 job 写成独立 JSON 后用 `run_intermediate.py --input_dir ...` 一次性提交（为后续 batch MSA 铺路）

- 更新 `AF3_MMseqs_modified/run_intermediate.py` 与 `AF3_MMseqs_modified/alphafold3/data/*`：
  - 新增 `--mode {normal,fast}`（同上说明），并通过 `DataPipelineConfig.mmseqs2_mode -> MMseqs2Config.mode` 传递到 MMseqs2 工具层
  - 修正 `mmseqs2_gpu_devices` 传入类型为 `tuple[str, ...]`（避免字符串被按字符索引）

- 更新 `AF3_MMseqs_modified/alphafold3/data/tools/mmseqs2.py`：
  - 增加 `mode` 参数：`normal` 走原完整流程；`fast` 仅保留 createdb/search/result2msa/unpackdb
  - 新增 `query_many()`：支持将多个序列写入同一 FASTA 后一次性跑 MMseqs，并按 `unpackdb` 结果 `0.a3m/1.a3m/...` 回填

- 清理 `AF3_MMseqs_modified/` 内绝对路径：
  - `run_intermediate.py`：移除 `model_dir/db_dir` 的硬编码默认值，改为运行时检查（`--run_inference` 需 `--model_dir`；`--run_data_pipeline` 需至少一个 `--db_dir`）
  - `database_pipeline/MMseqs_createDB_{normal,fast}.sh`：去除硬编码 `conda activate` 与 `BASE_DIR`，改为通过环境变量配置
  - `AF3_mmseqs_test.sh`：更新为新参数名（`--json_path`、移除 `--input_json_type`），并通过环境变量传入路径，避免写死用户目录

- 静态校验
  - `python -m py_compile` 已通过（未在本机运行任何推理/数据流水线）
