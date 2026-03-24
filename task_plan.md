# 任务计划（AF3_MMseqs_modified）

## 目标
- 仅修改 `AF3_MMseqs_modified/` 目录内代码
- 不改 Inference，仅优化 data pipeline（MSA/template 相关）

## 交付物（按用户需求拆分）
1. `run_af3complex.py`：支持 `--json_path`（单文件）与 `--input_dir`（批量目录），并输出完成计数
2. 参数规范：
   - `--json_file_path` 重命名为 `--json_path`
   - 统一命令行示例为“空格形式”，不使用 `--arg=val`
   - 移除 `--input_json_type` 及所有 `server` 分支，固定按 af3 逻辑
3. `alphafold3/data/tools/mmseqs2.py`：新增 `--mode/-m {normal,fast}`（默认 normal）
   - normal：保持原流程
   - fast：仅保留 `createdb + search + result2msa + unpackdb`（其余步骤跳过）
4. 当批量提交多个 JSON 时：
   - 将所有需要 MMseqs 查询的序列整合成一个 batch FASTA
   - 统一跑一次 MMseqs pipeline
   - 再将结果分发回每个 JSON 的各条链 MSA 字段，保证最终输出格式与单跑一致（仅加速）
5. 清理 `AF3_MMseqs_modified/` 内硬编码绝对路径：改为参数或相对路径（不要求把所有路径都暴露成参数，仅去除不可移植的绝对路径）

## 验收标准
- 单 JSON 行为不变（默认 `--mode normal`）
- 批量目录能遍历并依次完成，最终打印 `Finish folding N proteins.`
- `--mode fast` 可走简化 MMseqs 流程（与 normal 输出兼容）
- 不在本机运行 GPU/模型推理；只做静态检查（如语法编译）

## 状态
- [ ] 盘点入口与现状
- [ ] CLI 批量与参数规范
- [ ] mmseqs2 fast/normal
- [ ] batch MSA 合并/分发
- [ ] 清理绝对路径
- [ ] 静态校验

