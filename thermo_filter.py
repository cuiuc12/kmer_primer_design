#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
热力学引物过滤器 / Thermodynamic Primer Filter

基于热力学和物理参数过滤引物
Filter primers based on thermodynamic and physical parameters
"""

import sys
import csv
import argparse
import math
from typing import Optional, Dict, Any


class ThermoFilter:
    """
    热力学引物过滤器 / Thermodynamic Primer Filter
    
    用于根据热力学和物理参数过滤引物
    Used to filter primers based on thermodynamic and physical parameters
    """
    
    def __init__(self):
        """初始化过滤器 / Initialize filter"""
        self.header = [
            "seq_id", "pair_idx", "left_seq", "right_seq", "prod_size",
            "left_tm", "right_tm", "left_gc", "right_gc",
            "left_pos", "right_pos",
            "left_self_any", "left_self_end", "right_self_any", "right_self_end",
            "pair_compl_any", "pair_compl_end",
            "left_hairpin", "right_hairpin",
            "left_end_stab", "right_end_stab"
        ]
    
    def parse_number(self, value: Any, default: Optional[float] = None) -> Optional[float]:
        """
        解析数值 / Parse number
        
        Args:
            value (Any): 输入值 / Input value
            default (Optional[float]): 默认值 / Default value
            
        Returns:
            Optional[float]: 解析后的数值 / Parsed number
        """
        if value is None:
            return default
        
        str_value = str(value).strip()
        if str_value == "" or str_value.upper() == "NA":
            return default
        
        try:
            return float(str_value)
        except ValueError:
            return default
    
    def in_range(self, value: Optional[float], min_val: float, max_val: float, 
                 allow_na: bool = True) -> bool:
        """
        检查数值是否在范围内 / Check if value is in range
        
        Args:
            value (Optional[float]): 要检查的值 / Value to check
            min_val (float): 最小值 / Minimum value
            max_val (float): 最大值 / Maximum value
            allow_na (bool): 是否允许NA值 / Whether to allow NA values
            
        Returns:
            bool: 是否在范围内 / Whether in range
        """
        if value is None:
            return allow_na
        return min_val <= value <= max_val
    
    def less_equal(self, value: Optional[float], max_val: float, 
                   allow_na: bool = True) -> bool:
        """
        检查数值是否小于等于阈值 / Check if value is less than or equal to threshold
        
        Args:
            value (Optional[float]): 要检查的值 / Value to check
            max_val (float): 最大值 / Maximum value
            allow_na (bool): 是否允许NA值 / Whether to allow NA values
            
        Returns:
            bool: 是否小于等于阈值 / Whether less than or equal to threshold
        """
        if value is None:
            return allow_na
        return value <= max_val
    
    def greater_equal(self, value: Optional[float], min_val: float, 
                      allow_na: bool = True) -> bool:
        """
        检查数值是否大于等于阈值 / Check if value is greater than or equal to threshold
        
        Args:
            value (Optional[float]): 要检查的值 / Value to check
            min_val (float): 最小值 / Minimum value
            allow_na (bool): 是否允许NA值 / Whether to allow NA values
            
        Returns:
            bool: 是否大于等于阈值 / Whether greater than or equal to threshold
        """
        if value is None:
            return allow_na
        return value >= min_val
    
    def filter_primers(self, input_file: str, output_file: str,
                      tm_min: float = 58.0, tm_max: float = 62.0,
                      gc_min: float = 40.0, gc_max: float = 60.0,
                      prod_min: int = 80, prod_max: int = 200,
                      self_any_max: float = 45.0, self_end_max: float = 35.0,
                      pair_any_max: float = 45.0, pair_end_max: float = 35.0,
                      hairpin_max: float = 47.0,
                      require_th: bool = False) -> None:
        """
        过滤引物 / Filter primers
        
        Args:
            input_file (str): 输入文件路径 / Input file path
            output_file (str): 输出文件路径 / Output file path
            tm_min (float): 最小熔解温度 / Minimum melting temperature
            tm_max (float): 最大熔解温度 / Maximum melting temperature
            gc_min (float): 最小GC含量 / Minimum GC content
            gc_max (float): 最大GC含量 / Maximum GC content
            prod_min (int): 最小产物长度 / Minimum product length
            prod_max (int): 最大产物长度 / Maximum product length
            self_any_max (float): 最大自二聚体得分 / Maximum self-dimer score
            self_end_max (float): 最大末端二聚体得分 / Maximum end-dimer score
            pair_any_max (float): 最大配对二聚体得分 / Maximum pair-dimer score
            pair_end_max (float): 最大配对末端二聚体得分 / Maximum pair-end-dimer score
            hairpin_max (float): 最大发夹得分 / Maximum hairpin score
            require_th (bool): 是否要求热力学参数存在 / Whether to require thermodynamic parameters
        """
        allow_na = not require_th
        
        total_count = 0
        kept_count = 0
        fail_reasons = {}
        
        with open(input_file, newline="") as infile, open(output_file, "w", newline="") as outfile:
            reader = csv.DictReader(infile, delimiter="\t")
            
            # 验证表头 / Validate headers
            missing_headers = [h for h in self.header if h not in reader.fieldnames]
            if missing_headers:
                sys.stderr.write(f"[ERROR] Missing columns: {missing_headers}\n")
                sys.exit(1)
            
            writer = csv.DictWriter(outfile, fieldnames=self.header, delimiter="\t")
            writer.writeheader()
            
            for row in reader:
                total_count += 1
                
                # 解析必要字段 / Parse required fields
                try:
                    prod_size = int(row["prod_size"]) if row["prod_size"].isdigit() else None
                except Exception:
                    prod_size = None
                
                left_tm = self.parse_number(row["left_tm"])
                right_tm = self.parse_number(row["right_tm"])
                left_gc = self.parse_number(row["left_gc"])
                right_gc = self.parse_number(row["right_gc"])
                
                left_self_any = self.parse_number(row["left_self_any"])
                right_self_any = self.parse_number(row["right_self_any"])
                left_self_end = self.parse_number(row["left_self_end"])
                right_self_end = self.parse_number(row["right_self_end"])
                pair_compl_any = self.parse_number(row["pair_compl_any"])
                pair_compl_end = self.parse_number(row["pair_compl_end"])
                left_hairpin = self.parse_number(row["left_hairpin"])
                right_hairpin = self.parse_number(row["right_hairpin"])
                
                def record_failure(reason: str):
                    """记录失败原因 / Record failure reason"""
                    fail_reasons[reason] = fail_reasons.get(reason, 0) + 1
                
                passed = True
                
                # 检查产物长度 / Check product size
                if not self.in_range(prod_size, prod_min, prod_max, allow_na):
                    passed = False
                    record_failure("prod_size")
                
                # 检查熔解温度 / Check melting temperature
                if not self.in_range(left_tm, tm_min, tm_max, allow_na):
                    passed = False
                    record_failure("left_tm")
                if not self.in_range(right_tm, tm_min, tm_max, allow_na):
                    passed = False
                    record_failure("right_tm")
                
                # 检查GC含量 / Check GC content
                if not self.in_range(left_gc, gc_min, gc_max, allow_na):
                    passed = False
                    record_failure("left_gc")
                if not self.in_range(right_gc, gc_min, gc_max, allow_na):
                    passed = False
                    record_failure("right_gc")
                
                # 检查自二聚体 / Check self-dimers
                if not self.less_equal(left_self_any, self_any_max, allow_na):
                    passed = False
                    record_failure("left_self_any")
                if not self.less_equal(right_self_any, self_any_max, allow_na):
                    passed = False
                    record_failure("right_self_any")
                if not self.less_equal(left_self_end, self_end_max, allow_na):
                    passed = False
                    record_failure("left_self_end")
                if not self.less_equal(right_self_end, self_end_max, allow_na):
                    passed = False
                    record_failure("right_self_end")
                
                # 检查配对二聚体 / Check pair-dimers
                if not self.less_equal(pair_compl_any, pair_any_max, allow_na):
                    passed = False
                    record_failure("pair_compl_any")
                if not self.less_equal(pair_compl_end, pair_end_max, allow_na):
                    passed = False
                    record_failure("pair_compl_end")
                
                # 检查发夹结构 / Check hairpin structures
                if not self.less_equal(left_hairpin, hairpin_max, allow_na):
                    passed = False
                    record_failure("left_hairpin")
                if not self.less_equal(right_hairpin, hairpin_max, allow_na):
                    passed = False
                    record_failure("right_hairpin")
                
                if passed:
                    writer.writerow({key: row.get(key, "") for key in self.header})
                    kept_count += 1
        
        # 输出统计信息 / Output statistics
        print(f"[DONE] Filtered primers -> {output_file}")
        print(f"Total: {total_count}, Kept: {kept_count}, Removed: {total_count - kept_count}")
        
        if fail_reasons:
            print("Top failure reasons:")
            for reason, count in sorted(fail_reasons.items(), key=lambda x: -x[1])[:10]:
                print(f"  - {reason}: {count}")


def main():
    """主函数 / Main function"""
    parser = argparse.ArgumentParser(
        description="按热力学/物理阈值过滤引物 / Filter primers by thermodynamic/physical thresholds"
    )
    
    # 必需参数 / Required parameters
    parser.add_argument("--in", dest="infile", required=True,
                       help="输入引物文件 / Input primers file")
    parser.add_argument("--out", dest="outfile", required=True,
                       help="输出引物文件 / Output primers file")
    
    # 物理阈值 / Physical thresholds
    parser.add_argument("--tm-min", type=float, default=58.0,
                       help="最小熔解温度 / Minimum melting temperature")
    parser.add_argument("--tm-max", type=float, default=62.0,
                       help="最大熔解温度 / Maximum melting temperature")
    parser.add_argument("--gc-min", type=float, default=40.0,
                       help="最小GC含量 / Minimum GC content")
    parser.add_argument("--gc-max", type=float, default=60.0,
                       help="最大GC含量 / Maximum GC content")
    parser.add_argument("--prod-min", type=int, default=80,
                       help="最小产物长度 / Minimum product length")
    parser.add_argument("--prod-max", type=int, default=200,
                       help="最大产物长度 / Maximum product length")
    
    # 热力学阈值 / Thermodynamic thresholds
    parser.add_argument("--self-any-max", type=float, default=45.0,
                       help="最大自二聚体得分 / Maximum self-dimer score")
    parser.add_argument("--self-end-max", type=float, default=35.0,
                       help="最大末端二聚体得分 / Maximum end-dimer score")
    parser.add_argument("--pair-any-max", type=float, default=45.0,
                       help="最大配对二聚体得分 / Maximum pair-dimer score")
    parser.add_argument("--pair-end-max", type=float, default=35.0,
                       help="最大配对末端二聚体得分 / Maximum pair-end-dimer score")
    parser.add_argument("--hairpin-max", type=float, default=47.0,
                       help="最大发夹得分 / Maximum hairpin score")
    
    # 其他选项 / Other options
    parser.add_argument("--require-th", action="store_true",
                       help="要求热力学参数必须存在 / Require thermodynamic parameters to exist")
    
    args = parser.parse_args()
    
    # 创建过滤器并运行 / Create filter and run
    filter_tool = ThermoFilter()
    filter_tool.filter_primers(
        input_file=args.infile,
        output_file=args.outfile,
        tm_min=args.tm_min, tm_max=args.tm_max,
        gc_min=args.gc_min, gc_max=args.gc_max,
        prod_min=args.prod_min, prod_max=args.prod_max,
        self_any_max=args.self_any_max, self_end_max=args.self_end_max,
        pair_any_max=args.pair_any_max, pair_end_max=args.pair_end_max,
        hairpin_max=args.hairpin_max,
        require_th=args.require_th
    )


if __name__ == "__main__":
    main()
