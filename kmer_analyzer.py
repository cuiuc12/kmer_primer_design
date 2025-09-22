#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
K-mer分析器 / K-mer Analyzer

用于分析基因组K-mer特征和特异性
Used for analyzing genome K-mer characteristics and specificity
"""

import os
import subprocess
import sys
from pathlib import Path
from typing import List, Dict, Tuple, Optional
import logging


class KmerAnalyzer:
    """
    K-mer分析器 / K-mer Analyzer
    
    用于分析基因组K-mer特征和特异性
    Used for analyzing genome K-mer characteristics and specificity
    """
    
    def __init__(self, kmer_size: int = 25, threads: int = 32):
        """
        初始化K-mer分析器 / Initialize K-mer analyzer
        
        Args:
            kmer_size (int): K-mer大小 / K-mer size
            threads (int): 并行线程数 / Number of parallel threads
        """
        self.kmer_size = kmer_size
        self.threads = threads
        self.logger = logging.getLogger(__name__)
    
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
    
    def count_kmers(self, genome_file: str, output_prefix: str, 
                   hash_size: str = "200M") -> str:
        """
        计算K-mer计数 / Count K-mers
        
        Args:
            genome_file (str): 基因组文件路径 / Genome file path
            output_prefix (str): 输出文件前缀 / Output file prefix
            hash_size (str): 哈希表大小 / Hash table size
            
        Returns:
            str: Jellyfish数据库文件路径 / Jellyfish database file path
        """
        jf_file = f"{output_prefix}_k{self.kmer_size}.jf"
        
        self._run_command([
            'jellyfish', 'count', '-m', str(self.kmer_size),
            '-s', hash_size, '-t', str(self.threads), '-C',
            genome_file, '-o', jf_file
        ])
        
        self.logger.info(f"K-mer counting completed: {jf_file}")
        return jf_file
    
    def dump_kmers(self, jf_file: str, output_file: str) -> str:
        """
        导出K-mer计数 / Dump K-mer counts
        
        Args:
            jf_file (str): Jellyfish数据库文件 / Jellyfish database file
            output_file (str): 输出文件路径 / Output file path
            
        Returns:
            str: 输出文件路径 / Output file path
        """
        self._run_command(['jellyfish', 'dump', '-c', jf_file])
        
        # 重命名输出文件 / Rename output file
        if os.path.exists("jellyfish_dump"):
            os.rename("jellyfish_dump", output_file)
        else:
            # 如果jellyfish没有生成预期文件名，尝试其他方法 / If jellyfish doesn't generate expected filename, try other methods
            with open(output_file, 'w') as f:
                result = self._run_command(['jellyfish', 'dump', '-c', jf_file])
                f.write(result.stdout)
        
        self.logger.info(f"K-mer dump completed: {output_file}")
        return output_file
    
    def sort_kmers(self, input_file: str, output_file: str) -> str:
        """
        排序K-mer文件 / Sort K-mer file
        
        Args:
            input_file (str): 输入文件路径 / Input file path
            output_file (str): 输出文件路径 / Output file path
            
        Returns:
            str: 输出文件路径 / Output file path
        """
        self._run_command(['sort', input_file])
        
        # 重命名输出文件 / Rename output file
        if os.path.exists("sorted"):
            os.rename("sorted", output_file)
        else:
            # 如果sort没有生成预期文件名，尝试其他方法 / If sort doesn't generate expected filename, try other methods
            with open(output_file, 'w') as f:
                result = self._run_command(['sort', input_file])
                f.write(result.stdout)
        
        self.logger.info(f"K-mer sorting completed: {output_file}")
        return output_file
    
    def find_unique_kmers(self, target_file: str, background_file: str, 
                         output_file: str) -> str:
        """
        找到目标特有的K-mer / Find target-specific K-mers
        
        Args:
            target_file (str): 目标K-mer文件 / Target K-mer file
            background_file (str): 背景K-mer文件 / Background K-mer file
            output_file (str): 输出文件路径 / Output file path
            
        Returns:
            str: 输出文件路径 / Output file path
        """
        self._run_command(['comm', '-23', target_file, background_file])
        
        # 重命名输出文件 / Rename output file
        if os.path.exists("comm_output"):
            os.rename("comm_output", output_file)
        else:
            # 如果comm没有生成预期文件名，尝试其他方法 / If comm doesn't generate expected filename, try other methods
            with open(output_file, 'w') as f:
                result = self._run_command(['comm', '-23', target_file, background_file])
                f.write(result.stdout)
        
        self.logger.info(f"Unique K-mers found: {output_file}")
        return output_file
    
    def convert_to_fasta(self, kmer_file: str, output_file: str) -> str:
        """
        将K-mer转换为FASTA格式 / Convert K-mers to FASTA format
        
        Args:
            kmer_file (str): K-mer文件路径 / K-mer file path
            output_file (str): 输出FASTA文件路径 / Output FASTA file path
            
        Returns:
            str: 输出文件路径 / Output file path
        """
        with open(output_file, 'w') as f:
            with open(kmer_file, 'r') as infile:
                for i, line in enumerate(infile, 1):
                    kmer = line.strip()
                    if kmer:  # 跳过空行 / Skip empty lines
                        f.write(f">kmer{i}\n{kmer}\n")
        
        self.logger.info(f"FASTA conversion completed: {output_file}")
        return output_file
    
    def analyze_genome_kmers(self, genome_file: str, output_dir: str) -> Dict[str, str]:
        """
        分析基因组K-mer / Analyze genome K-mers
        
        Args:
            genome_file (str): 基因组文件路径 / Genome file path
            output_dir (str): 输出目录 / Output directory
            
        Returns:
            Dict[str, str]: 结果文件路径字典 / Result file paths dictionary
        """
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        # 计算K-mer / Count K-mers
        jf_file = self.count_kmers(genome_file, str(output_path / "genome"))
        
        # 导出K-mer / Dump K-mers
        txt_file = str(output_path / f"genome_k{self.kmer_size}.txt")
        self.dump_kmers(jf_file, txt_file)
        
        # 排序K-mer / Sort K-mers
        sorted_file = str(output_path / f"genome_k{self.kmer_size}.sorted.txt")
        self.sort_kmers(txt_file, sorted_file)
        
        return {
            'jf_file': jf_file,
            'txt_file': txt_file,
            'sorted_file': sorted_file
        }
    
    def compare_genomes(self, target_genome: str, background_genome: str, 
                       output_dir: str) -> Dict[str, str]:
        """
        比较基因组K-mer / Compare genome K-mers
        
        Args:
            target_genome (str): 目标基因组文件 / Target genome file
            background_genome (str): 背景基因组文件 / Background genome file
            output_dir (str): 输出目录 / Output directory
            
        Returns:
            Dict[str, str]: 结果文件路径字典 / Result file paths dictionary
        """
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        # 分析目标基因组 / Analyze target genome
        target_results = self.analyze_genome_kmers(target_genome, str(output_path / "target"))
        
        # 分析背景基因组 / Analyze background genome
        background_results = self.analyze_genome_kmers(background_genome, str(output_path / "background"))
        
        # 找到目标特有的K-mer / Find target-specific K-mers
        unique_file = str(output_path / f"unique_k{self.kmer_size}.txt")
        self.find_unique_kmers(
            target_results['sorted_file'],
            background_results['sorted_file'],
            unique_file
        )
        
        # 转换为FASTA格式 / Convert to FASTA format
        fasta_file = str(output_path / f"unique_k{self.kmer_size}.fa")
        self.convert_to_fasta(unique_file, fasta_file)
        
        return {
            'target_jf': target_results['jf_file'],
            'target_txt': target_results['txt_file'],
            'target_sorted': target_results['sorted_file'],
            'background_jf': background_results['jf_file'],
            'background_txt': background_results['txt_file'],
            'background_sorted': background_results['sorted_file'],
            'unique_txt': unique_file,
            'unique_fasta': fasta_file
        }
    
    def get_kmer_statistics(self, kmer_file: str) -> Dict[str, int]:
        """
        获取K-mer统计信息 / Get K-mer statistics
        
        Args:
            kmer_file (str): K-mer文件路径 / K-mer file path
            
        Returns:
            Dict[str, int]: 统计信息 / Statistics
        """
        total_kmers = 0
        unique_kmers = 0
        
        with open(kmer_file, 'r') as f:
            for line in f:
                line = line.strip()
                if line:
                    parts = line.split()
                    if len(parts) >= 2:
                        count = int(parts[1])
                        total_kmers += count
                        unique_kmers += 1
        
        return {
            'total_kmers': total_kmers,
            'unique_kmers': unique_kmers,
            'average_count': total_kmers / unique_kmers if unique_kmers > 0 else 0
        }


def main():
    """主函数 / Main function"""
    parser = argparse.ArgumentParser(
        description="K-mer分析工具 / K-mer Analysis Tool"
    )
    
    parser.add_argument('-t', '--target', required=True,
                       help='目标基因组文件 / Target genome file')
    parser.add_argument('-b', '--background', required=True,
                       help='背景基因组文件 / Background genome file')
    parser.add_argument('-o', '--output', required=True,
                       help='输出目录 / Output directory')
    parser.add_argument('-k', '--kmer-size', type=int, default=25,
                       help='K-mer大小 / K-mer size (default: 25)')
    parser.add_argument('--threads', type=int, default=32,
                       help='并行线程数 / Number of parallel threads (default: 32)')
    
    args = parser.parse_args()
    
    # 创建分析器 / Create analyzer
    analyzer = KmerAnalyzer(kmer_size=args.kmer_size, threads=args.threads)
    
    # 比较基因组 / Compare genomes
    results = analyzer.compare_genomes(args.target, args.background, args.output)
    
    print("🎉 K-mer分析完成! / K-mer Analysis Completed!")
    print("📁 结果文件 / Result files:")
    for key, path in results.items():
        print(f"  {key}: {path}")
    
    # 显示统计信息 / Show statistics
    if 'unique_txt' in results:
        stats = analyzer.get_kmer_statistics(results['unique_txt'])
        print(f"\n📊 统计信息 / Statistics:")
        print(f"  总K-mer数 / Total K-mers: {stats['total_kmers']}")
        print(f"  独特K-mer数 / Unique K-mers: {stats['unique_kmers']}")
        print(f"  平均计数 / Average count: {stats['average_count']:.2f}")


if __name__ == "__main__":
    main()
