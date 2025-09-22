#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
K-mer引物设计命令行工具 / K-mer Primer Design CLI Tool

统一的命令行接口，整合完整的k-mer引物设计流程
Unified command-line interface integrating complete k-mer primer design workflow
"""

import argparse
import sys
import logging
from pathlib import Path
from typing import Dict, Any

from .kmer_pipeline import KmerPrimerPipeline
from .thermo_filter import ThermoFilter
from .kmer_analyzer import KmerAnalyzer


def setup_logging(verbose: bool = False):
    """设置日志记录 / Setup logging"""
    level = logging.DEBUG if verbose else logging.INFO
    
    logging.basicConfig(
        level=level,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        handlers=[logging.StreamHandler(sys.stdout)]
    )


def main():
    """主函数 / Main function"""
    parser = argparse.ArgumentParser(
        description="K-mer引物设计工具包 / K-mer Primer Design Toolkit",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
使用示例 / Usage Examples:

1. 完整流水线 / Complete pipeline:
   kmer-primer -t target.fna -g /path/to/genomes -e target_pattern -o results

2. 仅K-mer分析 / K-mer analysis only:
   kmer-primer kmer -t target.fna -b background.fa -o results

3. 仅引物设计 / Primer design only:
   kmer-primer design -c candidates.fa -b background.fa -o results

4. 仅引物过滤 / Primer filtering only:
   kmer-primer filter -i primers.tsv -o filtered_primers.tsv

5. 自定义参数 / Custom parameters:
   kmer-primer -t target.fna -g /path/to/genomes -e target_pattern \\
     -o results --threads 16 --kmer-size 25 --verbose
        """
    )
    
    # 子命令 / Subcommands
    subparsers = parser.add_subparsers(dest='command', help='可用命令 / Available commands')
    
    # 完整流水线命令 / Complete pipeline command
    pipeline_parser = subparsers.add_parser('pipeline', help='完整K-mer引物设计流水线 / Complete K-mer primer design pipeline')
    pipeline_parser.add_argument('-t', '--target', required=True,
                               help='目标基因组文件 / Target genome file')
    pipeline_parser.add_argument('-g', '--genome-dir', required=True,
                               help='基因组目录 / Genome directory')
    pipeline_parser.add_argument('-e', '--exclude', required=True,
                               help='排除模式 / Exclude pattern')
    pipeline_parser.add_argument('-o', '--output', required=True,
                               help='输出目录 / Output directory')
    pipeline_parser.add_argument('--threads', type=int, default=32,
                               help='并行线程数 / Number of parallel threads (default: 32)')
    pipeline_parser.add_argument('--kmer-size', type=int, default=25,
                               help='K-mer大小 / K-mer size (default: 25)')
    pipeline_parser.add_argument('--verbose', action='store_true',
                               help='详细输出 / Verbose output')
    
    # K-mer分析命令 / K-mer analysis command
    kmer_parser = subparsers.add_parser('kmer', help='K-mer分析 / K-mer analysis')
    kmer_parser.add_argument('-t', '--target', required=True,
                            help='目标基因组文件 / Target genome file')
    kmer_parser.add_argument('-b', '--background', required=True,
                            help='背景基因组文件 / Background genome file')
    kmer_parser.add_argument('-o', '--output', required=True,
                            help='输出目录 / Output directory')
    kmer_parser.add_argument('-k', '--kmer-size', type=int, default=25,
                            help='K-mer大小 / K-mer size (default: 25)')
    kmer_parser.add_argument('--threads', type=int, default=32,
                            help='并行线程数 / Number of parallel threads (default: 32)')
    
    # 引物设计命令 / Primer design command
    design_parser = subparsers.add_parser('design', help='引物设计 / Primer design')
    design_parser.add_argument('-c', '--candidates', required=True,
                              help='候选序列文件 / Candidate sequences file')
    design_parser.add_argument('-b', '--background', required=True,
                              help='背景序列文件 / Background sequences file')
    design_parser.add_argument('-o', '--output', required=True,
                              help='输出目录 / Output directory')
    design_parser.add_argument('--threads', type=int, default=16,
                              help='并行线程数 / Number of parallel threads (default: 16)')
    design_parser.add_argument('--min-len', type=int, default=100,
                              help='最小序列长度 / Minimum sequence length (default: 100)')
    
    # 引物过滤命令 / Primer filtering command
    filter_parser = subparsers.add_parser('filter', help='引物过滤 / Primer filtering')
    filter_parser.add_argument('-i', '--input', required=True,
                              help='输入引物文件 / Input primers file')
    filter_parser.add_argument('-o', '--output', required=True,
                              help='输出引物文件 / Output primers file')
    filter_parser.add_argument('--tm-min', type=float, default=58.0,
                              help='最小熔解温度 / Minimum melting temperature (default: 58.0)')
    filter_parser.add_argument('--tm-max', type=float, default=62.0,
                              help='最大熔解温度 / Maximum melting temperature (default: 62.0)')
    filter_parser.add_argument('--gc-min', type=float, default=40.0,
                              help='最小GC含量 / Minimum GC content (default: 40.0)')
    filter_parser.add_argument('--gc-max', type=float, default=60.0,
                              help='最大GC含量 / Maximum GC content (default: 60.0)')
    filter_parser.add_argument('--prod-min', type=int, default=80,
                              help='最小产物长度 / Minimum product length (default: 80)')
    filter_parser.add_argument('--prod-max', type=int, default=200,
                              help='最大产物长度 / Maximum product length (default: 200)')
    filter_parser.add_argument('--self-any-max', type=float, default=45.0,
                              help='最大自二聚体得分 / Maximum self-dimer score (default: 45.0)')
    filter_parser.add_argument('--self-end-max', type=float, default=35.0,
                              help='最大末端二聚体得分 / Maximum end-dimer score (default: 35.0)')
    filter_parser.add_argument('--pair-any-max', type=float, default=45.0,
                              help='最大配对二聚体得分 / Maximum pair-dimer score (default: 45.0)')
    filter_parser.add_argument('--pair-end-max', type=float, default=35.0,
                              help='最大配对末端二聚体得分 / Maximum pair-end-dimer score (default: 35.0)')
    filter_parser.add_argument('--hairpin-max', type=float, default=47.0,
                              help='最大发夹得分 / Maximum hairpin score (default: 47.0)')
    filter_parser.add_argument('--require-th', action='store_true',
                              help='要求热力学参数必须存在 / Require thermodynamic parameters to exist')
    
    args = parser.parse_args()
    
    if not args.command:
        parser.print_help()
        sys.exit(1)
    
    # 设置日志 / Setup logging
    verbose = getattr(args, 'verbose', False)
    setup_logging(verbose)
    
    try:
        if args.command == 'pipeline':
            # 运行完整流水线 / Run complete pipeline
            pipeline = KmerPrimerPipeline(
                output_dir=args.output,
                threads=args.threads,
                kmer_size=args.kmer_size
            )
            
            results = pipeline.run_complete_pipeline(
                target_genome=args.target,
                genome_dir=args.genome_dir,
                exclude_pattern=args.exclude
            )
            
            print("\n🎉 K-mer引物设计流水线完成! / K-mer Primer Design Pipeline Completed!")
            print("📁 结果文件 / Result files:")
            for key, path in results.items():
                print(f"  {key}: {path}")
        
        elif args.command == 'kmer':
            # 运行K-mer分析 / Run K-mer analysis
            analyzer = KmerAnalyzer(kmer_size=args.kmer_size, threads=args.threads)
            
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
        
        elif args.command == 'design':
            # 运行引物设计 / Run primer design
            from .primer_designer import KmerPrimerDesigner
            
            designer = KmerPrimerDesigner(threads=args.threads, min_len_for_design=args.min_len)
            raw_primers, specific_primers = designer.design_primers(
                args.candidates, args.background, args.output
            )
            
            print("🎉 引物设计完成! / Primer Design Completed!")
            print(f"📁 原始引物 / Raw primers: {raw_primers}")
            print(f"📁 特异性引物 / Specific primers: {specific_primers}")
        
        elif args.command == 'filter':
            # 运行引物过滤 / Run primer filtering
            filter_tool = ThermoFilter()
            filter_tool.filter_primers(
                input_file=args.input,
                output_file=args.output,
                tm_min=args.tm_min, tm_max=args.tm_max,
                gc_min=args.gc_min, gc_max=args.gc_max,
                prod_min=args.prod_min, prod_max=args.prod_max,
                self_any_max=args.self_any_max, self_end_max=args.self_end_max,
                pair_any_max=args.pair_any_max, pair_end_max=args.pair_end_max,
                hairpin_max=args.hairpin_max,
                require_th=args.require_th
            )
            
            print("🎉 引物过滤完成! / Primer Filtering Completed!")
            print(f"📁 过滤后引物 / Filtered primers: {args.output}")
        
        else:
            print(f"❌ 未知命令: {args.command}")
            print("❌ Unknown command: {args.command}")
            sys.exit(1)
    
    except KeyboardInterrupt:
        print("\n⚠️ 用户中断操作 / User interrupted operation")
        sys.exit(1)
    except Exception as e:
        print(f"\n❌ 发生错误: {e}")
        print(f"❌ Error occurred: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
