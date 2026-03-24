# Findings（AF3_MMseqs_modified）

> 记录关键发现：入口参数、数据流、mmseqs2调用点、batch实现参考点等。

## 入口与现状（2026-03-24）
- `AF3_MMseqs_modified/run_af3complex.py` 目前使用 argparse，只有 `--json_file_path`（必填），并存在 `--input_json_type {af3,server}` 分支；内部调用 `run_intermediate.py` 时使用 `--flag=value` 形式。
- `AF3_MMseqs_modified/run_intermediate.py` 使用 absl.flags，实际上已经同时提供 `--json_path` 与 `--input_dir`；但默认 `model_dir/db_dir` 为硬编码绝对路径（需清理）。
- data pipeline 里 protein MSA 走 `alphafold3/data/msa.py -> alphafold3/data/tools/mmseqs2.py`；当前 `mmseqs2.py` 为“完整流程”（createdb/search/mvdb/lndb/expandaln/align/filterresult/result2msa/unpackdb）。
- `alphafold3/data/pipeline.py` 当前是逐 fold_input 调 `DataPipeline.process(fold_input)`；批量输入时会导致每个 fold_input 单独跑 MMseqs pipeline（缺少真正的 batch createdb/search）。
- AlphaFast 参考点：
  - `alphafast/src/alphafold3/data/tools/mmseqs_batch.py`：实现“多序列 batch createdb + search + result2msa + unpackdb + 分发”
  - `alphafast/src/alphafold3/data/pipeline.py:process_batch`：将 batch MSA 结果回填到每个 fold_input/chain

