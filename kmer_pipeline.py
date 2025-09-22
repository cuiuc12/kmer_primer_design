#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
K-mer引物设计流水线 / K-mer Primer Design Pipeline

整合完整的k-mer引物设计流程，包括背景构建、k-mer分析、引物设计和过滤
Complete k-mer primer design pipeline including background construction, k-mer analysis, primer design and filtering
"""

import os
import sys
import subprocess
import argparse
from pathlib import Path
from typing import List, Dict, Optional, Tuple
import logging


class KmerPrimerPipeline:
    """
    K-mer引物设计流水线 / K-mer Primer Design Pipeline
    
    整合完整的k-mer引物设计流程
    Integrates complete k-mer primer design workflow
    """
    
    def __init__(self, output_dir: str, threads: int = 32, kmer_size: int = 25):
        """
        初始化流水线 / Initialize pipeline
        
        Args:
            output_dir (str): 输出目录 / Output directory
            threads (int): 并行线程数 / Number of parallel threads
            kmer_size (int): K-mer大小 / K-mer size
        """
        self.output_dir = Path(output_dir)
        self.threads = threads
        self.kmer_size = kmer_size
        
        # 创建输出目录 / Create output directory
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        # 设置日志 / Setup logging
        self._setup_logging()
        
        # 检查依赖工具 / Check dependencies
        self._check_dependencies()
    
    def _setup_logging(self):
        """设置日志记录 / Setup logging"""
        log_file = self.output_dir / "kmer_primer_pipeline.log"
        
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=[
                logging.FileHandler(log_file),
                logging.StreamHandler(sys.stdout)
            ]
        )
        
        self.logger = logging.getLogger(__name__)
    
    def _check_dependencies(self):
        """检查必需的工具 / Check required tools"""
        required_tools = [
            'jellyfish', 'bbmap.sh', 'samtools', 'bedtools', 
            'primer3_core', 'makeblastdb', 'blastn'
        ]
        
        missing_tools = []
        for tool in required_tools:
            if not self._check_tool_exists(tool):
                missing_tools.append(tool)
        
        if missing_tools:
            self.logger.error(f"Missing required tools: {', '.join(missing_tools)}")
            self.logger.error("Please install missing tools and try again")
            sys.exit(1)
    
    def _check_tool_exists(self, tool_name: str) -> bool:
        """检查工具是否存在 / Check if tool exists"""
        try:
            subprocess.run([tool_name, '--help'], 
                         capture_output=True, check=True)
            return True
        except (subprocess.CalledProcessError, FileNotFoundError):
            return False
    
    def _run_command(self, cmd: List[str], cwd: Optional[str] = None) -> subprocess.CompletedProcess:
        """
        运行命令 / Run command
        
        Args:
            cmd (List[str]): 命令列表 / Command list
            cwd (Optional[str]): 工作目录 / Working directory
            
        Returns:
            subprocess.CompletedProcess: 命令执行结果 / Command execution result
        """
        self.logger.info(f"Running: {' '.join(cmd)}")
        
        try:
            result = subprocess.run(
                cmd, 
                cwd=cwd,
                capture_output=True, 
                text=True, 
                check=True
            )
            return result
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Command failed: {' '.join(cmd)}")
            self.logger.error(f"Error: {e.stderr}")
            raise
    
    def create_background(self, genome_dir: str, exclude_pattern: str) -> str:
        """
        创建背景基因组文件 / Create background genome file
        
        Args:
            genome_dir (str): 基因组目录 / Genome directory
            exclude_pattern (str): 排除模式 / Exclude pattern
            target_genome (str): 目标基因组文件 / Target genome file
            
        Returns:
            str: 背景文件路径 / Background file path
        """
        self.logger.info("Creating background genome file...")
        
        background_file = self.output_dir / "background.fa"
        
        # 查找所有基因组文件 / Find all genome files
        genome_path = Path(genome_dir)
        genome_files = []
        
        for ext in ['.fna', '.fasta', '.fa']:
            genome_files.extend(genome_path.glob(f"*{ext}"))
            genome_files.extend(genome_path.glob(f"*{ext.upper()}"))
        
        # 过滤掉目标基因组 / Filter out target genome
        filtered_files = []
        for file_path in genome_files:
            if exclude_pattern not in file_path.name:
                filtered_files.append(str(file_path))
        
        if not filtered_files:
            self.logger.error("No background genome files found")
            sys.exit(1)
        
        # 合并背景基因组 / Merge background genomes
        with open(background_file, 'w') as outfile:
            for file_path in filtered_files:
                with open(file_path, 'r') as infile:
                    outfile.write(infile.read())
        
        self.logger.info(f"Background file created: {background_file}")
        return str(background_file)
    
    def run_kmer_analysis(self, target_genome: str, background_file: str) -> str:
        """
        运行K-mer分析 / Run K-mer analysis
        
        Args:
            target_genome (str): 目标基因组文件 / Target genome file
            background_file (str): 背景文件 / Background file
            
        Returns:
            str: 候选序列文件路径 / Candidate sequences file path
        """
        self.logger.info("Running K-mer analysis...")
        
        # 1. 计算目标基因组K-mer / Calculate target genome K-mers
        target_kmer_file = self.output_dir / f"tgt_k{self.kmer_size}.jf"
        self._run_command([
            'jellyfish', 'count', '-m', str(self.kmer_size), 
            '-s', '200M', '-t', str(self.threads), '-C', 
            target_genome, '-o', str(target_kmer_file)
        ])
        
        # 2. 计算背景基因组K-mer / Calculate background genome K-mers
        bg_kmer_file = self.output_dir / f"bg_k{self.kmer_size}.jf"
        self._run_command([
            'jellyfish', 'count', '-m', str(self.kmer_size), 
            '-s', '2G', '-t', str(self.threads), '-C', 
            background_file, '-o', str(bg_kmer_file)
        ])
        
        # 3. 导出K-mer计数 / Export K-mer counts
        target_txt = self.output_dir / f"tgt_k{self.kmer_size}.txt"
        bg_txt = self.output_dir / f"bg_k{self.kmer_size}.txt"
        
        self._run_command(['jellyfish', 'dump', '-c', str(target_kmer_file)], 
                         cwd=str(self.output_dir))
        self._run_command(['jellyfish', 'dump', '-c', str(bg_kmer_file)], 
                         cwd=str(self.output_dir))
        
        # 4. 排序K-mer文件 / Sort K-mer files
        target_sorted = self.output_dir / f"tgt_k{self.kmer_size}.sorted.txt"
        bg_sorted = self.output_dir / f"bg_k{self.kmer_size}.sorted.txt"
        
        self._run_command(['sort', str(target_txt)], cwd=str(self.output_dir))
        self._run_command(['sort', str(bg_txt)], cwd=str(self.output_dir))
        
        # 5. 找到目标特有的K-mer / Find target-specific K-mers
        uniq_txt = self.output_dir / f"uniq_k{self.kmer_size}.txt"
        self._run_command([
            'comm', '-23', str(target_sorted), str(bg_sorted)
        ], cwd=str(self.output_dir))
        
        # 6. 转换为FASTA格式 / Convert to FASTA format
        uniq_fa = self.output_dir / f"uniq_k{self.kmer_size}.fa"
        with open(uniq_fa, 'w') as f:
            with open(uniq_txt, 'r') as infile:
                for i, line in enumerate(infile, 1):
                    kmer = line.strip()
                    f.write(f">kmer{i}\n{kmer}\n")
        
        self.logger.info(f"Unique K-mers saved to: {uniq_fa}")
        return str(uniq_fa)
    
    def map_to_target(self, target_genome: str, kmer_fa: str) -> str:
        """
        将K-mer映射到目标基因组 / Map K-mers to target genome
        
        Args:
            target_genome (str): 目标基因组文件 / Target genome file
            kmer_fa (str): K-mer FASTA文件 / K-mer FASTA file
            
        Returns:
            str: 候选序列文件路径 / Candidate sequences file path
        """
        self.logger.info("Mapping K-mers to target genome...")
        
        # 1. 使用BBMap进行映射 / Use BBMap for mapping
        sam_file = self.output_dir / "uniq_k25.sam"
        self._run_command([
            'bbmap.sh', f'ref={target_genome}', f'in={kmer_fa}', 
            f'out={sam_file}', 'minid=1'
        ], cwd=str(self.output_dir))
        
        # 2. 转换为BAM并排序 / Convert to BAM and sort
        bam_file = self.output_dir / "uniq_k25.bam"
        self._run_command([
            'samtools', 'view', '-bS', str(sam_file)
        ], cwd=str(self.output_dir))
        self._run_command([
            'samtools', 'sort', '-o', str(bam_file)
        ], cwd=str(self.output_dir))
        
        # 3. 转换为BED格式 / Convert to BED format
        bed_file = self.output_dir / "uniq_k25.bed"
        self._run_command([
            'bedtools', 'bamtobed', '-i', str(bam_file)
        ], cwd=str(self.output_dir))
        
        # 4. 聚类连续区域 / Cluster continuous regions
        clusters_bed = self.output_dir / "uniq_clusters.bed"
        self._run_command([
            'bedtools', 'sort', '-i', str(bed_file)
        ], cwd=str(self.output_dir))
        self._run_command([
            'bedtools', 'merge', '-d', '150'
        ], cwd=str(self.output_dir))
        
        # 5. 筛选合适长度的片段 / Filter fragments of appropriate length
        candidates_bed = self.output_dir / "amplicon_candidates.bed"
        with open(candidates_bed, 'w') as f:
            with open(clusters_bed, 'r') as infile:
                for line in infile:
                    fields = line.strip().split('\t')
                    if len(fields) >= 3:
                        start, end = int(fields[1]), int(fields[2])
                        length = end - start
                        if 80 <= length <= 220:
                            f.write(line)
        
        # 6. 提取候选序列 / Extract candidate sequences
        candidates_fa = self.output_dir / "candidates.fa"
        self._run_command([
            'bedtools', 'getfasta', '-fi', target_genome, 
            '-bed', str(candidates_bed), '-fo', str(candidates_fa)
        ], cwd=str(self.output_dir))
        
        self.logger.info(f"Candidate sequences saved to: {candidates_fa}")
        return str(candidates_fa)
    
    def design_primers(self, candidates_fa: str, background_fa: str) -> Tuple[str, str]:
        """
        设计引物 / Design primers
        
        Args:
            candidates_fa (str): 候选序列文件 / Candidate sequences file
            background_fa (str): 背景序列文件 / Background sequences file
            
        Returns:
            Tuple[str, str]: (原始引物文件, 特异性引物文件) / (Raw primers file, Specific primers file)
        """
        self.logger.info("Designing primers...")
        
        # 导入引物设计器 / Import primer designer
        from .primer_designer import KmerPrimerDesigner
        
        designer = KmerPrimerDesigner(threads=self.threads)
        raw_primers, specific_primers = designer.design_primers(
            candidates_fa, background_fa, str(self.output_dir)
        )
        
        return raw_primers, specific_primers
    
    def filter_primers(self, specific_primers: str) -> str:
        """
        过滤引物 / Filter primers
        
        Args:
            specific_primers (str): 特异性引物文件 / Specific primers file
            
        Returns:
            str: 过滤后的引物文件 / Filtered primers file
        """
        self.logger.info("Filtering primers by thermodynamic criteria...")
        
        # 导入热力学过滤器 / Import thermodynamic filter
        from .thermo_filter import ThermoFilter
        
        filtered_primers = self.output_dir / "primers_filtered.tsv"
        
        filter_tool = ThermoFilter()
        filter_tool.filter_primers(
            input_file=specific_primers,
            output_file=str(filtered_primers),
            tm_min=58.0, tm_max=62.0,
            gc_min=40.0, gc_max=60.0,
            prod_min=80, prod_max=200,
            self_any_max=45.0, self_end_max=35.0,
            pair_any_max=45.0, pair_end_max=35.0,
            hairpin_max=47.0,
            require_th=True
        )
        
        self.logger.info(f"Filtered primers saved to: {filtered_primers}")
        return str(filtered_primers)
    
    def run_complete_pipeline(self, target_genome: str, genome_dir: str, 
                            exclude_pattern: str) -> Dict[str, str]:
        """
        运行完整流水线 / Run complete pipeline
        
        Args:
            target_genome (str): 目标基因组文件 / Target genome file
            genome_dir (str): 基因组目录 / Genome directory
            exclude_pattern (str): 排除模式 / Exclude pattern
            
        Returns:
            Dict[str, str]: 结果文件路径字典 / Result file paths dictionary
        """
        self.logger.info("Starting complete K-mer primer design pipeline...")
        
        results = {}
        
        try:
            # 步骤1: 创建背景文件 / Step 1: Create background file
            background_file = self.create_background(genome_dir, exclude_pattern)
            results['background'] = background_file
            
            # 步骤2: K-mer分析 / Step 2: K-mer analysis
            kmer_fa = self.run_kmer_analysis(target_genome, background_file)
            results['kmer_fa'] = kmer_fa
            
            # 步骤3: 映射到目标 / Step 3: Map to target
            candidates_fa = self.map_to_target(target_genome, kmer_fa)
            results['candidates'] = candidates_fa
            
            # 步骤4: 设计引物 / Step 4: Design primers
            raw_primers, specific_primers = self.design_primers(candidates_fa, background_file)
            results['raw_primers'] = raw_primers
            results['specific_primers'] = specific_primers
            
            # 步骤5: 过滤引物 / Step 5: Filter primers
            filtered_primers = self.filter_primers(specific_primers)
            results['filtered_primers'] = filtered_primers
            
            self.logger.info("Pipeline completed successfully!")
            return results
            
        except Exception as e:
            self.logger.error(f"Pipeline failed: {e}")
            raise


def main():
    """主函数 / Main function"""
    parser = argparse.ArgumentParser(
        description="K-mer引物设计流水线 / K-mer Primer Design Pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
使用示例 / Usage Examples:

1. 基本使用 / Basic usage:
   kmer-primer-pipeline -t target.fna -g /path/to/genomes -e target_pattern -o results

2. 自定义参数 / Custom parameters:
   kmer-primer-pipeline -t target.fna -g /path/to/genomes -e target_pattern \\
     -o results --threads 16 --kmer-size 25
        """
    )
    
    # 必需参数 / Required parameters
    parser.add_argument('-t', '--target', required=True,
                       help='目标基因组文件 / Target genome file')
    parser.add_argument('-g', '--genome-dir', required=True,
                       help='基因组目录 / Genome directory')
    parser.add_argument('-e', '--exclude', required=True,
                       help='排除模式 / Exclude pattern')
    parser.add_argument('-o', '--output', required=True,
                       help='输出目录 / Output directory')
    
    # 可选参数 / Optional parameters
    parser.add_argument('--threads', type=int, default=32,
                       help='并行线程数 / Number of parallel threads (default: 32)')
    parser.add_argument('--kmer-size', type=int, default=25,
                       help='K-mer大小 / K-mer size (default: 25)')
    parser.add_argument('--verbose', action='store_true',
                       help='详细输出 / Verbose output')
    
    args = parser.parse_args()
    
    # 设置日志级别 / Set logging level
    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)
    
    # 创建流水线 / Create pipeline
    pipeline = KmerPrimerPipeline(
        output_dir=args.output,
        threads=args.threads,
        kmer_size=args.kmer_size
    )
    
    # 运行流水线 / Run pipeline
    try:
        results = pipeline.run_complete_pipeline(
            target_genome=args.target,
            genome_dir=args.genome_dir,
            exclude_pattern=args.exclude
        )
        
        print("\n🎉 K-mer引物设计流水线完成! / K-mer Primer Design Pipeline Completed!")
        print("📁 结果文件 / Result files:")
        for key, path in results.items():
            print(f"  {key}: {path}")
            
    except Exception as e:
        print(f"\n❌ 流水线失败: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
