#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
K-mer引物设计工具包 / K-mer Primer Design Toolkit

基于k-mer的菌株特异性引物设计工具包，用于设计针对特定菌株的特异性引物
Strain-specific primer design toolkit based on k-mers for designing primers specific to target strains

主要功能 / Main Features:
- K-mer分析 / K-mer analysis
- 引物设计 / Primer design  
- 热力学过滤 / Thermodynamic filtering
- 特异性验证 / Specificity validation

作者 / Author: Strain-Specific Primer Design Team
版本 / Version: 1.0.0
许可证 / License: GPL v3
"""

__version__ = "1.0.0"
__author__ = "Strain-Specific Primer Design Team"
__email__ = "your.email@example.com"
__license__ = "GPL v3"

# 导入主要模块 / Import main modules
from .kmer_pipeline import KmerPrimerPipeline
from .thermo_filter import ThermoFilter
from .kmer_analyzer import KmerAnalyzer

# 定义公共API / Define public API
__all__ = [
    'KmerPrimerPipeline',
    'ThermoFilter', 
    'KmerAnalyzer',
    '__version__',
    '__author__',
    '__email__',
    '__license__'
]
