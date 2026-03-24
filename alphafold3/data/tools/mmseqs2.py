"""MMseqs2 MSA tool."""
### Update 2025/5/26 Latest: solve the expandaln stuck problem ### 

import logging
import os
import re
import math
import subprocess
import tempfile
from typing import List, Union, Sequence
from pathlib import Path

from alphafold3.data import parsers
from alphafold3.data.tools import msa_tool

logger = logging.getLogger(__name__)

MODULE_OUTPUT_POS = {
    "align":        4,
    "convertalis":  4,
    "expandaln":    5,
    "filterresult": 4,
    "lndb":         2,
    "mergedbs":     2,
    "mvdb":         2,
    "pairaln":      4,
    "result2msa":   4,
    "search":       3,
}


def run_mmseqs(
    mmseqs: Path,
    params: List[Union[str, Path]],
    env: dict[str, str] | None = None,
):
    module = params[0]
    if module in MODULE_OUTPUT_POS:
        output_pos = MODULE_OUTPUT_POS[module]
        output_path = Path(params[output_pos]).with_suffix('.dbtype')
        if output_path.exists():
            logger.info(f"Skipping {module} because {output_path} already exists")
            return

    params_log = " ".join(str(i) for i in params)
    logger.info(f"Running {mmseqs} {params_log}")
    # hide MMseqs2 verbose paramters list that clogs up the log
    os.environ["MMSEQS_CALL_DEPTH"] = "1"
    subprocess.check_call([mmseqs] + params, env=env)


class MMseqs2(msa_tool.MsaTool):
    """Python wrapper for MMseqs2."""

    def __init__(
        self,
        *,
        binary_path: str,
        database_path: str,
        n_cpu: int = 16,
        e_value: float = 0.1,
        max_sequences: int = 10000,
        sensitivity: float = 7,
        mode: str = "normal",
        gpu_devices: tuple[str, ...] | None = None,
        num_iter: int = 3
    ):
        """Initializes the MMseqs2 runner.

        Args:
            binary_path: Path to the MMseqs2 binary.
            database_path: Path to the sequence database.
            n_cpu: Number of CPUs to use.
            e_value: E-value cutoff.
            max_sequences: Maximum number of sequences to return.
            sensitivity: Search sensitivity (from -s parameter).
            mode: Pipeline mode ('normal' or 'fast').
            gpu_devices: List of GPU devices to use (e.g. ["0", "1"]).
        """
        self.binary_path = binary_path
        self.database_path = database_path
        self.n_cpu = n_cpu
        self.e_value = e_value
        self.max_sequences = max_sequences
        self.sensitivity = sensitivity
        if mode not in ("normal", "fast"):
            raise ValueError(f"Unsupported MMseqs2 mode: {mode}")
        self.mode = mode
        self.use_gpu = gpu_devices is not None and len(gpu_devices) > 0
        self.gpu_devices = gpu_devices
        self.gpu_db = True
        self.num_iter = num_iter

        # 检查数据库文件是否存在
        # database_path example: /path/to/public_databases/uniprot_all_2021_04.fa
        if not os.path.exists(self.database_path):
            raise ValueError(f"Database file not found: {self.database_path}")

        # 获取数据库所在目录和基础名称
        ## db_dir example: /path/to/public_databases/
        db_dir = os.path.dirname(self.database_path)
        
        ## db_basename = uniprot_all_2021_04.fa
        db_basename = os.path.basename(self.database_path)
        
        ## db_name = uniprot_all_2021_04
        db_name = os.path.splitext(db_basename)[0]
        
        ## mmseqs_dir example: /path/to/public_databases/uniprot_all_2021_04_mmseqs2
        self.mmseqs_dir = os.path.join(db_dir, f"{db_name}_mmseqs2")
        os.makedirs(self.mmseqs_dir, exist_ok=True)
        
        # 基础数据库文件
        ## base_db example: /path/to/public_databases/uniprot_all_2021_04_mmseqs2/uniprot_all_2021_04
        ## base_db_type example: /path/to/public_databases/uniprot_all_2021_04_mmseqs2/uniprot_all_2021_04.dbtype
        self.base_db = os.path.join(self.mmseqs_dir, db_name)
        self.base_db_type = self.base_db + ".dbtype"

        if not os.path.exists(self.base_db_type):
            raise ValueError(f"Cannot find .dtype file for {self.base_db}, meaning that this mmseqs2 database is not established!")

        ######### Current Version: No CPU allowed since the expandable database is established on GPU database #######
        if not self.use_gpu:
            raise ValueError("Current Version: No CPU allowed since the expandable database is established on GPU database")
        
        if self.use_gpu:
            ## mmseqs_dir example: /path/to/public_databases/uniprot_all_2021_04_mmseqs2
            ## base_db example: /path/to/public_databases/uniprot_all_2021_04_mmseqs2/uniprot_all_2021_04

            if not os.path.exists(self.base_db + '.dbtype'):
                raise ValueError(f"No database in {self.mmseqs_dir}, please create first using createdb!")
            
            if not os.path.exists(self.base_db + '.idx.dbtype'):
                raise ValueError(f"No database index in {self.mmseqs_dir}, please create first using createindex for CPU database!")

    # def _get_source_db_path(self) -> str:
    #     """获取用于MSA转换的源数据库路径。"""
    #     db_basename = os.path.basename(self.database_path)
    #     db_name = os.path.splitext(db_basename)[0].replace('.fa', '').replace('.fasta', '')
    #     index_dir = os.path.join(os.path.dirname(self.database_path), f"{db_name}_mmseqs2_index")
    #     return os.path.join(index_dir, "source.fasta")

    @staticmethod
    def _clean_a3m_text(a3m: str) -> str:
        # Remove non-printable characters (like \x00, \u0000, etc.)
        a3m = re.sub(r'\x00', '', a3m)
        a3m = re.sub(r'\u0000', '', a3m)

        # Split content by lines and remove any empty lines (including last row if empty)
        lines = a3m.strip().split('\n')
        lines = [line.replace('\n', '').replace('\r', '').strip() for line in lines if line.strip() != '']

        # Join cleaned lines back into a string
        return '\n'.join(lines)

    def _read_unpacked_a3m(self, base_dir: str, idx: int) -> str:
        unpacked_a3m = os.path.join(base_dir, f"{idx}.a3m")
        if not os.path.exists(unpacked_a3m) or os.path.getsize(unpacked_a3m) == 0:
            return ""
        with open(unpacked_a3m, 'rb') as f:
            a3m = f.read().decode('utf-8', errors='ignore')
        cleaned = self._clean_a3m_text(a3m)
        # Keep the same query header as the single-query path for output stability.
        lines = cleaned.split("\n")
        if lines and lines[0].startswith(">"):
            lines[0] = ">query"
        return "\n".join(lines)

    def _gpu_search_many(
        self,
        query_path: str,
        base_dir: str,
        target_sequences: Sequence[str],
    ) -> list[msa_tool.MsaToolResult]:
        """Search using GPU-enabled MMseqs2 for a batch of query sequences."""
        ## base_db example: /path/to/public_databases/uniprot_all_2021_04_mmseqs2/uniprot_all_2021_04
        
        base_db = self.base_db
        if not base_db:
            logging.error("GPU database not available")
            return [
                msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                for seq in target_sequences
            ]
        
        query_db = os.path.join(base_dir, "qdb")
        result_db = os.path.join(base_dir, "res")
        tmp_dir = os.path.join(base_dir, "tmp")
        
        # Run GPU search with temporary environment variables
        env = os.environ.copy()
        env["CUDA_VISIBLE_DEVICES"] = self.gpu_devices[0]
        logging.info(f"Setting CUDA_VISIBLE_DEVICES={env['CUDA_VISIBLE_DEVICES']} for MMseqs2")
        
        # 1. Create query DB
        try:
            run_mmseqs(self.binary_path,
                       ["createdb", 
                        query_path, 
                        query_db, 
                        "--shuffle", "0"],
                       env=env)
        except subprocess.CalledProcessError:
            logging.error("Create query DB failed")
            return [
                msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                for seq in target_sequences
            ]
        
        # 2. Search
        try:
            run_mmseqs(
                self.binary_path,
                [
                    "search",
                    query_db,
                    base_db,
                    result_db,
                    tmp_dir,
                    "--threads",
                    str(self.n_cpu),
                    "--num-iterations",
                    str(self.num_iter),
                    "--db-load-mode",
                    "2",
                    "-a",
                    "-e",
                    "0.1",
                    "--max-seqs",
                    "10000",
                    "--gpu",
                    "1",
                    "--prefilter-mode",
                    "1",
                ],
                env=env,
            )
        except subprocess.CalledProcessError:
            logging.error("GPU search failed")
            return [
                msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                for seq in target_sequences
            ]
        
        # 3. (normal mode only) mvdb & lndb & expandaln & align & filterresult
        result_for_result2msa = result_db
        if self.mode == "normal":
            try:
                run_mmseqs(
                    self.binary_path,
                    [
                        "mvdb",
                        os.path.join(base_dir, "tmp/latest/profile_1"),
                        os.path.join(base_dir, "prof_res"),
                    ],
                    env=env,
                )

                run_mmseqs(
                    self.binary_path,
                    ["lndb", os.path.join(base_dir, "qdb_h"), os.path.join(base_dir, "prof_res_h")],
                    env=env,
                )
            except subprocess.CalledProcessError:
                logging.error("Move and link DB failed")
                return [
                    msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                    for seq in target_sequences
                ]

            try:
                run_mmseqs(
                    self.binary_path,
                    [
                        "expandaln",
                        query_db,
                        Path(str(base_db) + ".idx"),
                        result_db,
                        Path(str(base_db) + ".idx"),
                        os.path.join(base_dir, "res_exp"),
                        "--db-load-mode",
                        "2",
                        "--threads",
                        str(self.n_cpu),
                        "--expansion-mode",
                        "0",
                        "-e",
                        str(math.inf),
                        "--expand-filter-clusters",
                        "1",
                        "--max-seq-id",
                        "0.95",
                    ],
                    env=env,
                )
            except subprocess.CalledProcessError:
                logging.error("Expand result failed")
                return [
                    msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                    for seq in target_sequences
                ]

            try:
                run_mmseqs(
                    self.binary_path,
                    [
                        "align",
                        os.path.join(base_dir, "prof_res"),
                        Path(str(base_db) + ".idx"),
                        os.path.join(base_dir, "res_exp"),
                        os.path.join(base_dir, "res_exp_realign"),
                        "--db-load-mode",
                        "2",
                        "-e",
                        "10",
                        "--max-accept",
                        "100000",
                        "--threads",
                        str(self.n_cpu),
                        "--alt-ali",
                        "10",
                        "-a",
                    ],
                    env=env,
                )
            except subprocess.CalledProcessError:
                logging.error("Align result failed")
                return [
                    msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                    for seq in target_sequences
                ]

            try:
                run_mmseqs(
                    self.binary_path,
                    [
                        "filterresult",
                        query_db,
                        Path(str(base_db) + ".idx"),
                        os.path.join(base_dir, "res_exp_realign"),
                        os.path.join(base_dir, "res_exp_realign_filter"),
                        "--db-load-mode",
                        "2",
                        "--qid",
                        "0",
                        "--qsc",
                        "0.8",
                        "--diff",
                        "0",
                        "--threads",
                        str(self.n_cpu),
                        "--max-seq-id",
                        "1.0",
                        "--filter-min-enable",
                        "100",
                    ],
                    env=env,
                )
            except subprocess.CalledProcessError:
                logging.error("Filter result failed")
                return [
                    msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                    for seq in target_sequences
                ]

            result_for_result2msa = os.path.join(base_dir, "res_exp_realign_filter")

        # 4. Result2msa
        result_a3m = os.path.join(base_dir, "result.a3m")
        try:
            run_mmseqs(self.binary_path, 
                       ["result2msa", 
                        query_db,
                        Path(str(base_db) + '.idx'),
                        result_for_result2msa,
                        result_a3m,
                        "--msa-format-mode", "6",
                        "--db-load-mode", "2",
                        "--threads", str(self.n_cpu),
                        "--filter-msa", "1",
                        "--filter-min-enable", "1000",
                        "--diff", "3000",
                        "--qid", "0.0,0.2,0.4,0.6,0.8,1.0",
                        "--qsc", "0",
                        "--max-seq-id", "0.95"],
                       env=env)
            
            if not os.path.exists(result_a3m) or os.path.getsize(result_a3m) == 0:
                logging.error("No GPU search results found")
                return [
                    msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                    for seq in target_sequences
                ]
                
        except (subprocess.CalledProcessError, IOError) as e:
            logging.error(f"Result to msa failed: {e}")
            return [
                msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                for seq in target_sequences
            ]
        
        # 5. Unpack .a3m
        try:
            run_mmseqs(self.binary_path, 
                       ["unpackdb", 
                        result_a3m,
                        base_dir,
                        "--unpack-name-mode", "0",
                        "--unpack-suffix", ".a3m"],
                       env=env)
        
        except (subprocess.CalledProcessError, IOError) as e:
            logging.error(f"Unpack msa failed: {e}")
            return [
                msa_tool.MsaToolResult(a3m="", target_sequence=seq, e_value=self.e_value)
                for seq in target_sequences
            ]

        results: list[msa_tool.MsaToolResult] = []
        for idx, seq in enumerate(target_sequences):
            a3m_text = self._read_unpacked_a3m(base_dir, idx)
            results.append(msa_tool.MsaToolResult(a3m=a3m_text, target_sequence=seq, e_value=self.e_value))
        return results
            
    

    def query(self, target_sequence: str) -> msa_tool.MsaToolResult:
        """使用MMseqs2搜索序列数据库。
        Args:
            target_sequence: 目标序列。
        Returns:
            包含比对结果的MsaToolResult对象。
        """
        logging.info('Query sequence: %s', target_sequence)

        return self.query_many([target_sequence])[0]

    def query_many(self, target_sequences: Sequence[str]) -> list[msa_tool.MsaToolResult]:
        """Batch query for multiple sequences in a single MMseqs2 run."""
        if not target_sequences:
            return []

        with tempfile.TemporaryDirectory() as base_dir:
            query_path = os.path.join(base_dir, "query.fasta")
            with open(query_path, "w") as f:
                for i, seq in enumerate(target_sequences):
                    f.write(f">q{i}\n{seq}\n")
            return self._gpu_search_many(query_path, base_dir, target_sequences)
