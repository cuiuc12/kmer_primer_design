#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
引物设计器 / Primer Designer

基于Primer3的引物设计模块，支持热力学参数和特异性验证
Primer design module based on Primer3 with thermodynamic parameters and specificity validation
"""

import os
import re
import sys
import argparse
import shutil
import subprocess
from pathlib import Path
from typing import List, Dict, Tuple, Optional, Any
import logging


class KmerPrimerDesigner:
    """
    K-mer引物设计器 / K-mer Primer Designer
    
    用于设计基于k-mer分析的菌株特异性引物
    Used for designing strain-specific primers based on k-mer analysis
    """
    
    def __init__(self, threads: int = 16, min_len_for_design: int = 100):
        """
        初始化引物设计器 / Initialize primer designer
        
        Args:
            threads (int): 并行线程数 / Number of parallel threads
            min_len_for_design (int): 设计引物的最小序列长度 / Minimum sequence length for primer design
        """
        self.threads = threads
        self.min_len_for_design = min_len_for_design
        self.primer3_settings = self._get_primer3_settings()
        self.logger = logging.getLogger(__name__)
    
    def _get_primer3_settings(self) -> str:
        """
        获取Primer3设置参数 / Get Primer3 settings parameters
        
        Returns:
            str: Primer3设置字符串 / Primer3 settings string
        """
        return """PRIMER_TASK=pick_pcr_primers
PRIMER_PICK_LEFT_PRIMER=1
PRIMER_PICK_RIGHT_PRIMER=1
PRIMER_NUM_RETURN=5
PRIMER_PRODUCT_SIZE_RANGE=80-200
PRIMER_MIN_SIZE=18
PRIMER_OPT_SIZE=20
PRIMER_MAX_SIZE=25
PRIMER_MIN_TM=58.0
PRIMER_OPT_TM=60.0
PRIMER_MAX_TM=62.0
PRIMER_MIN_GC=40.0
PRIMER_MAX_GC=60.0
PRIMER_MAX_POLY_X=4
PRIMER_SELF_ANY_TH=45.0
PRIMER_SELF_END_TH=35.0
PRIMER_MAX_END_STABILITY=9.0
PRIMER_PAIR_MAX_DIFF_TM=2.0
PRIMER_EXPLAIN_FLAG=1
"""
    
    def check_executable(self, name: str) -> None:
        """
        检查可执行文件是否存在 / Check if executable exists
        
        Args:
            name (str): 可执行文件名称 / Executable name
            
        Raises:
            SystemExit: 如果可执行文件不存在 / If executable not found
        """
        if shutil.which(name) is None:
            self.logger.error(f"'{name}' not found in PATH")
            sys.exit(1)
    
    def run_command(self, cmd: List[str], stdin_bytes: Optional[bytes] = None, 
                   capture: bool = False, extra_env: Optional[Dict[str, str]] = None) -> subprocess.CompletedProcess:
        """
        运行系统命令 / Run system command
        
        Args:
            cmd (List[str]): 命令列表 / Command list
            stdin_bytes (Optional[bytes]): 标准输入数据 / Standard input data
            capture (bool): 是否捕获输出 / Whether to capture output
            extra_env (Optional[Dict[str, str]]): 额外环境变量 / Additional environment variables
            
        Returns:
            subprocess.CompletedProcess: 命令执行结果 / Command execution result
            
        Raises:
            SystemExit: 如果命令执行失败 / If command execution fails
        """
        env = os.environ.copy()
        if extra_env:
            env.update(extra_env)
        
        try:
            if capture:
                return subprocess.run(
                    cmd, input=stdin_bytes, check=True,
                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env
                )
            else:
                return subprocess.run(cmd, input=stdin_bytes, check=True, env=env)
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Command failed: {' '.join(cmd)}")
            if e.stdout:
                self.logger.error(e.stdout.decode(errors="ignore"))
            if e.stderr:
                self.logger.error(e.stderr.decode(errors="ignore"))
            sys.exit(1)
    
    def read_fasta(self, path: str) -> List[Tuple[str, str]]:
        """
        读取FASTA文件 / Read FASTA file
        
        Args:
            path (str): FASTA文件路径 / FASTA file path
            
        Returns:
            List[Tuple[str, str]]: (header, sequence)元组列表 / List of (header, sequence) tuples
        """
        entries = []
        header = None
        sequence = []
        
        with open(path) as f:
            for line in f:
                line = line.rstrip("\r\n")
                if not line:
                    continue
                if line.startswith(">"):
                    if header is not None:
                        entries.append((header, "".join(sequence)))
                    header = line[1:].strip()
                    sequence = []
                else:
                    sequence.append(line)
        
        if header is not None:
            entries.append((header, "".join(sequence)))
        
        return entries
    
    def sanitize_header(self, header: str) -> str:
        """
        清理序列头信息 / Sanitize sequence header
        
        Args:
            header (str): 原始头信息 / Original header
            
        Returns:
            str: 清理后的头信息 / Sanitized header
        """
        header = re.sub(r"\s+", "_", header.strip())
        return re.sub(r"[^\w.\-:+=,@|]", "_", header)
    
    def sanitize_sequence(self, sequence: str) -> str:
        """
        清理DNA序列 / Sanitize DNA sequence
        
        Args:
            sequence (str): 原始序列 / Original sequence
            
        Returns:
            str: 清理后的序列 / Sanitized sequence
        """
        return re.sub(r"[^ACGTN]", "", sequence.upper())
    
    def guess_primer3_thermo_path(self) -> Optional[str]:
        """
        猜测Primer3热力学参数路径 / Guess Primer3 thermodynamic parameters path
        
        Returns:
            Optional[str]: 热力学参数路径 / Thermodynamic parameters path
        """
        # 优先使用环境变量 / Prefer environment variable
        thermo_path = os.environ.get("PRIMER_THERMODYNAMIC_PARAMETERS_PATH")
        if thermo_path and Path(thermo_path).exists():
            return thermo_path
        
        # 尝试从CONDA_PREFIX猜测 / Try to guess from CONDA_PREFIX
        conda_prefix = os.environ.get("CONDA_PREFIX")
        if conda_prefix:
            base = Path(conda_prefix) / "share"
            if base.exists():
                for d in sorted(base.glob("primer3*/primer3_config")):
                    if d.exists():
                        return str(d)
        
        # 常见路径 / Common paths
        for path in ("/usr/share/primer3/primer3_config", "/usr/local/share/primer3_config"):
            if Path(path).exists():
                return path
        
        return None
    
    def build_primer3_input(self, candidates: str, output_file: str) -> None:
        """
        构建Primer3输入文件 / Build Primer3 input file
        
        Args:
            candidates (str): 候选序列文件路径 / Candidate sequences file path
            output_file (str): 输出文件路径 / Output file path
            
        Raises:
            SystemExit: 如果没有有效序列 / If no valid sequences
        """
        entries = self.read_fasta(candidates)
        count = 0
        
        with open(output_file, "w") as f:
            for header, sequence in entries:
                clean_header = self.sanitize_header(header)
                clean_sequence = self.sanitize_sequence(sequence)
                
                if len(clean_sequence) < self.min_len_for_design:
                    continue
                
                f.write(f"SEQUENCE_ID={clean_header}\n")
                f.write(f"SEQUENCE_TEMPLATE={clean_sequence}\n")
                f.write(self.primer3_settings)
                f.write("=\n")
                count += 1
        
        if count == 0:
            self.logger.error(f"No valid sequences (>= {self.min_len_for_design} bp) for design")
            sys.exit(1)
    
    def run_primer3(self, input_file: str, output_file: str) -> None:
        """
        运行Primer3 / Run Primer3
        
        Args:
            input_file (str): 输入文件路径 / Input file path
            output_file (str): 输出文件路径 / Output file path
        """
        thermo_path = self.guess_primer3_thermo_path()
        extra_env = {}
        
        if thermo_path:
            extra_env["PRIMER_THERMODYNAMIC_PARAMETERS_PATH"] = thermo_path
        else:
            self.logger.warning("Could not find primer3 thermodynamic parameters; TH metrics may be NA")
        
        result = self.run_command(
            ["primer3_core"],
            stdin_bytes=Path(input_file).read_bytes(),
            capture=True,
            extra_env=extra_env
        )
        
        Path(output_file).write_bytes(result.stdout)
    
    def parse_primer3_output(self, output_file: str) -> List[Dict[str, Any]]:
        """
        解析Primer3输出 / Parse Primer3 output
        
        Args:
            output_file (str): Primer3输出文件路径 / Primer3 output file path
            
        Returns:
            List[Dict[str, Any]]: 引物记录列表 / List of primer records
        """
        lines = Path(output_file).read_text().splitlines()
        records = []
        block = []
        
        def flush_block(block_data):
            """处理数据块 / Process data block"""
            if not block_data:
                return
            
            data = {}
            for line in block_data:
                if "=" in line:
                    key, value = line.split("=", 1)
                    data[key] = value
            
            seq_id = data.get("SEQUENCE_ID", "NA")
            i = 0
            wrote = False
            
            while True:
                left_seq = data.get(f"PRIMER_LEFT_{i}_SEQUENCE")
                right_seq = data.get(f"PRIMER_RIGHT_{i}_SEQUENCE")
                
                if left_seq is None or right_seq is None:
                    break
                
                record = {
                    'seq_id': seq_id,
                    'pair_idx': str(i),
                    'left_seq': left_seq,
                    'right_seq': right_seq,
                    'prod_size': data.get(f"PRIMER_PAIR_{i}_PRODUCT_SIZE", "NA"),
                    'left_tm': data.get(f"PRIMER_LEFT_{i}_TM", "NA"),
                    'right_tm': data.get(f"PRIMER_RIGHT_{i}_TM", "NA"),
                    'left_gc': data.get(f"PRIMER_LEFT_{i}_GC_PERCENT", "NA"),
                    'right_gc': data.get(f"PRIMER_RIGHT_{i}_GC_PERCENT", "NA"),
                    'left_pos': data.get(f"PRIMER_LEFT_{i}", "NA"),
                    'right_pos': data.get(f"PRIMER_RIGHT_{i}", "NA"),
                    'left_self_any': data.get(f"PRIMER_LEFT_{i}_SELF_ANY_TH", "NA"),
                    'left_self_end': data.get(f"PRIMER_LEFT_{i}_SELF_END_TH", "NA"),
                    'right_self_any': data.get(f"PRIMER_RIGHT_{i}_SELF_ANY_TH", "NA"),
                    'right_self_end': data.get(f"PRIMER_RIGHT_{i}_SELF_END_TH", "NA"),
                    'pair_compl_any': data.get(f"PRIMER_PAIR_{i}_COMPL_ANY_TH", "NA"),
                    'pair_compl_end': data.get(f"PRIMER_PAIR_{i}_COMPL_END_TH", "NA"),
                    'left_hairpin': data.get(f"PRIMER_LEFT_{i}_HAIRPIN_TH", "NA"),
                    'right_hairpin': data.get(f"PRIMER_RIGHT_{i}_HAIRPIN_TH", "NA"),
                    'left_end_stab': data.get(f"PRIMER_LEFT_{i}_END_STABILITY", "NA"),
                    'right_end_stab': data.get(f"PRIMER_RIGHT_{i}_END_STABILITY", "NA"),
                }
                
                records.append(record)
                wrote = True
                i += 1
            
            if not wrote:
                left_seq = data.get("PRIMER_LEFT_0_SEQUENCE")
                right_seq = data.get("PRIMER_RIGHT_0_SEQUENCE")
                
                if left_seq and right_seq:
                    records.append({
                        'seq_id': seq_id,
                        'pair_idx': "0",
                        'left_seq': left_seq,
                        'right_seq': right_seq,
                        'prod_size': data.get("PRIMER_PAIR_0_PRODUCT_SIZE", "NA"),
                        'left_tm': data.get("PRIMER_LEFT_0_TM", "NA"),
                        'right_tm': data.get("PRIMER_RIGHT_0_TM", "NA"),
                        'left_gc': data.get("PRIMER_LEFT_0_GC_PERCENT", "NA"),
                        'right_gc': data.get("PRIMER_RIGHT_0_GC_PERCENT", "NA"),
                        'left_pos': data.get("PRIMER_LEFT_0", "NA"),
                        'right_pos': data.get("PRIMER_RIGHT_0", "NA"),
                        'left_self_any': data.get("PRIMER_LEFT_0_SELF_ANY_TH", "NA"),
                        'left_self_end': data.get("PRIMER_LEFT_0_SELF_END_TH", "NA"),
                        'right_self_any': data.get("PRIMER_RIGHT_0_SELF_ANY_TH", "NA"),
                        'right_self_end': data.get("PRIMER_RIGHT_0_SELF_END_TH", "NA"),
                        'pair_compl_any': data.get("PRIMER_PAIR_0_COMPL_ANY_TH", "NA"),
                        'pair_compl_end': data.get("PRIMER_PAIR_0_COMPL_END_TH", "NA"),
                        'left_hairpin': data.get("PRIMER_LEFT_0_HAIRPIN_TH", "NA"),
                        'right_hairpin': data.get("PRIMER_RIGHT_0_HAIRPIN_TH", "NA"),
                        'left_end_stab': data.get("PRIMER_LEFT_0_END_STABILITY", "NA"),
                        'right_end_stab': data.get("PRIMER_RIGHT_0_END_STABILITY", "NA"),
                    })
        
        for line in lines:
            if line == "=":
                flush_block(block)
                block = []
            else:
                block.append(line)
        
        flush_block(block)
        return records
    
    def write_tsv(self, records: List[Dict[str, Any]], output_file: str) -> None:
        """
        写入TSV文件 / Write TSV file
        
        Args:
            records (List[Dict[str, Any]]): 记录列表 / List of records
            output_file (str): 输出文件路径 / Output file path
        """
        headers = [
            "seq_id", "pair_idx", "left_seq", "right_seq", "prod_size",
            "left_tm", "right_tm", "left_gc", "right_gc",
            "left_pos", "right_pos",
            "left_self_any", "left_self_end", "right_self_any", "right_self_end",
            "pair_compl_any", "pair_compl_end",
            "left_hairpin", "right_hairpin",
            "left_end_stab", "right_end_stab"
        ]
        
        with open(output_file, "w") as f:
            f.write("\t".join(headers) + "\n")
            for record in records:
                row = [record.get(key, "") for key in headers]
                f.write("\t".join(row) + "\n")
    
    def _make_blastdb(self, background_fa: str, output_prefix: str) -> None:
        """构建BLAST数据库 / Build BLAST database"""
        nin_file = Path(str(output_prefix) + ".nin")
        nsq_file = Path(str(output_prefix) + ".nsq")
        
        if nin_file.exists() or nsq_file.exists():
            return
        
        self.run_command([
            "makeblastdb", "-in", background_fa, 
            "-dbtype", "nucl", "-out", output_prefix
        ])
    
    def _write_primers_fasta(self, records: List[Dict[str, Any]], output_file: str) -> None:
        """写入引物FASTA文件 / Write primers FASTA file"""
        with open(output_file, "w") as f:
            for record in records:
                seq_id = record["seq_id"]
                pair_idx = record["pair_idx"]
                f.write(f">L|{seq_id}|{pair_idx}\n{record['left_seq']}\n")
                f.write(f">R|{seq_id}|{pair_idx}\n{record['right_seq']}\n")
    
    def _run_blast_short(self, query_fa: str, db_prefix: str, output_tsv: str) -> None:
        """运行BLAST短序列搜索 / Run BLAST short sequence search"""
        cmd = [
            "blastn", "-task", "blastn-short", "-db", db_prefix, "-query", query_fa,
            "-evalue", "1000", "-word_size", "7", "-dust", "no", 
            "-soft_masking", "false", "-ungapped",
            "-num_threads", str(self.threads),
            "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send sstrand qlen",
            "-max_target_seqs", "500000",
        ]
        
        result = self.run_command(cmd, capture=True)
        Path(output_tsv).write_bytes(result.stdout)
    
    def _parse_blast_hits(self, blast_file: str) -> Dict[Tuple[str, str, str], List[Tuple]]:
        """解析BLAST命中结果 / Parse BLAST hit results"""
        hits = {}
        
        with open(blast_file) as f:
            for line in f:
                if not line.strip():
                    continue
                
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 12:
                    continue
                
                qid, sid, pident, length, mismatch, gapopen, qstart, qend, sstart, send, sstrand, qlen = fields[:12]
                pident = float(pident)
                length = int(length)
                qstart = int(qstart)
                qend = int(qend)
                qlen = int(qlen)
                sstart = int(sstart)
                send = int(send)
                
                try:
                    side, seq_id, pair_idx = qid.split("|", 2)
                except ValueError:
                    continue
                
                # 只保留覆盖到3'端且足够长/高身份的命中 / Only keep hits covering 3' end with sufficient length/identity
                if qend != qlen:
                    continue
                if length < min(15, qlen):
                    continue
                if pident < 90.0:
                    continue
                
                key = (side, seq_id, pair_idx)
                hits.setdefault(key, []).append((
                    sid, sstart, send, sstrand, length, pident, qlen, qend
                ))
        
        return hits
    
    def _forms_amplicon(self, hit_left: Tuple, hit_right: Tuple, 
                       min_len: int = 70, max_len: int = 230) -> bool:
        """检查是否形成扩增子 / Check if forms amplicon"""
        sid_left, sstart_left, send_left, strand_left, *_ = hit_left
        sid_right, sstart_right, send_right, strand_right, *_ = hit_right
        
        if sid_left != sid_right:
            return False
        
        end3_left = send_left if strand_left == "plus" else sstart_left
        end3_right = sstart_right if strand_right == "minus" else send_right
        
        if strand_left == "plus" and strand_right == "minus":
            size = end3_right - end3_left + 1
        elif strand_left == "minus" and strand_right == "plus":
            size = end3_left - end3_right + 1
        else:
            return False
        
        return min_len <= size <= max_len
    
    def _filter_specific(self, records: List[Dict[str, Any]], hits: Dict) -> List[Dict[str, Any]]:
        """筛选特异性引物 / Filter specific primers"""
        kept = []
        
        for record in records:
            seq_id = record["seq_id"]
            pair_idx = record["pair_idx"]
            
            left_hits = hits.get(("L", seq_id, pair_idx), [])
            right_hits = hits.get(("R", seq_id, pair_idx), [])
            
            if not left_hits or not right_hits:
                kept.append(record)
                continue
            
            unsafe = False
            for left_hit in left_hits:
                for right_hit in right_hits:
                    if self._forms_amplicon(left_hit, right_hit, 70, 230):
                        unsafe = True
                        break
                if unsafe:
                    break
            
            if not unsafe:
                kept.append(record)
        
        return kept
    
    def design_primers(self, candidates: str, background: str, output_dir: str) -> Tuple[str, str]:
        """
        设计引物 / Design primers
        
        Args:
            candidates (str): 候选序列文件路径 / Candidate sequences file path
            background (str): 背景序列文件路径 / Background sequences file path
            output_dir (str): 输出目录 / Output directory
            
        Returns:
            Tuple[str, str]: (原始引物文件路径, 特异性引物文件路径) / (Raw primers file path, Specific primers file path)
        """
        # 检查必需的可执行文件 / Check required executables
        for exe in ("primer3_core", "makeblastdb", "blastn"):
            self.check_executable(exe)
        
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        candidates_path = Path(candidates).resolve()
        background_path = Path(background).resolve()
        
        if not candidates_path.exists():
            self.logger.error(f"Candidates file not found: {candidates_path}")
            sys.exit(1)
        
        if not background_path.exists():
            self.logger.error(f"Background file not found: {background_path}")
            sys.exit(1)
        
        # 1. 构建Primer3输入 / Build Primer3 input
        p3_input = output_path / "primer3.in"
        self.build_primer3_input(candidates, str(p3_input))
        
        # 2. 运行Primer3 / Run Primer3
        p3_output = output_path / "primer3.out"
        self.run_primer3(str(p3_input), str(p3_output))
        
        # 3. 解析并写入原始引物 / Parse and write raw primers
        records = self.parse_primer3_output(str(p3_output))
        if not records:
            self.logger.error("Primer3 produced no primer pairs. Loosen constraints or check candidates")
            sys.exit(1)
        
        raw_tsv = output_path / "primers_raw.tsv"
        self.write_tsv(records, str(raw_tsv))
        self.logger.info(f"Primer3 designed -> {raw_tsv}")
        
        # 4. 构建背景数据库 / Build background database
        db_prefix = output_path / "bg"
        self._make_blastdb(str(background_path), str(db_prefix))
        
        # 5. BLAST分析 / BLAST analysis
        primers_fa = output_path / "primers_all.fa"
        self._write_primers_fasta(records, str(primers_fa))
        
        blast_output = output_path / "primers_vs_bg.tsv"
        self._run_blast_short(str(primers_fa), str(db_prefix), str(blast_output))
        
        # 6. 筛选特异性引物 / Filter specific primers
        hits = self._parse_blast_hits(str(blast_output))
        specific_records = self._filter_specific(records, hits)
        
        specific_tsv = output_path / "primers_specific.tsv"
        self.write_tsv(specific_records, str(specific_tsv))
        
        self.logger.info(f"Specific pairs -> {specific_tsv}")
        self.logger.info(f"Summary: total={len(records)}, specific={len(specific_records)}, filtered={len(records)-len(specific_records)}")
        
        return str(raw_tsv), str(specific_tsv)


def main():
    """主函数 / Main function"""
    parser = argparse.ArgumentParser(
        description="设计引物并输出热力学信息，再对背景库做特异性筛查 / Design primers with thermodynamic info and background specificity screening"
    )
    parser.add_argument("--candidates", required=True, help="候选序列文件 / Candidate sequences file")
    parser.add_argument("--background", required=True, help="背景序列文件 / Background sequences file")
    parser.add_argument("--outdir", required=True, help="输出目录 / Output directory")
    parser.add_argument("--threads", type=int, default=16, help="并行线程数 / Number of parallel threads")
    parser.add_argument("--minlen_for_design", type=int, default=100, help="设计引物的最小序列长度 / Minimum sequence length for primer design")
    
    args = parser.parse_args()
    
    designer = KmerPrimerDesigner(threads=args.threads, min_len_for_design=args.minlen_for_design)
    designer.design_primers(args.candidates, args.background, args.outdir)


if __name__ == "__main__":
    main()
