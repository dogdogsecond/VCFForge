"""
VCFForge 分析模块

提供变异注释解析、样本一致性分析和过滤链管道功能。
"""

from vcfforge.analysis.annotation import (
    AnnotationRecord,
    VariantAnnotator,
)
from vcfforge.analysis.concordance import (
    PairwiseResult,
    ConcordanceAnalyzer,
    SharedVariantAnalysis,
)
from vcfforge.analysis.filter_chain import (
    FilterStep,
    FilterChain,
    FilterConfig,
)
