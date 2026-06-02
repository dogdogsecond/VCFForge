"""
VCFForge - Mojo 生信入门：从零构建 VCF 解析器

这是一个 Mojo 语言学习项目，展示如何用 Mojo 构建一个完整的生物信息学命令行工具。
不是 bcftools 或 pysam 的生产级替代品。

教学示范包括：
- VCF 文本格式的流式解析
- 多维度变异过滤 (QUAL/DP/GQ/MQ/AF)
- 转换/颠换比 (Ti/Tv) 计算
- Hardy-Weinberg 平衡检验
- 等位基因频率分析和 MAF 统计
- 样本一致性分析和亲缘关系估计
- SnpEff/VEP 变异注释解析
- 支持 VCF/TSV/JSON/BED 格式转换
- 过滤链管道管理
"""

from vcfforge.core.variant import VariantType, Genotype, Variant, VariantSet
from vcfforge.core.header import HeaderLineType, HeaderLine, VCFHeader
from vcfforge.core.region import GenomicRegion, RegionSet
from vcfforge.io.vcf_reader import VCFReader, VariantLine, ReaderStats
from vcfforge.io.vcf_writer import VCFWriter, TSVWriter, JSONFormatter
from vcfforge.io.bed_io import BEDReader, BEDWriter, BEDRecord
from vcfforge.filter.quality import (
    FilterResult, FilterStats, QualFilter, DepthFilter,
    GenotypeQualityFilter, MappingQualityFilter, QualityFilterSuite,
)
from vcfforge.filter.genotype import (
    GenotypeClass, GenotypeParser, GenotypeFilter,
    SampleFilter, AlleleBalanceFilter,
)
from vcfforge.filter.annotation import (
    ImpactLevel, AlleleFrequencyFilter, ImpactFilter,
    ConsequenceFilter, CustomInfoFilter,
)
from vcfforge.stats.summary import VariantStats, TiTvCalculator, SampleStats
from vcfforge.stats.frequency import AlleleCount, AlleleFrequencyCalculator, AFDistribution
from vcfforge.stats.hardy_weinberg import HWEResult, HardyWeinbergTest, HWEScreen
from vcfforge.analysis.annotation import AnnotationRecord, VariantAnnotator
from vcfforge.analysis.concordance import ConcordanceAnalyzer, SharedVariantAnalysis
from vcfforge.analysis.filter_chain import FilterStep, FilterChain, FilterConfig
from vcfforge.utils.logger import Logger, LogLevel, Formatter
from vcfforge.utils.string_utils import (
    split_by_tab, split_by_comma, split_by_semicolon, split_by_colon,
    parse_int, parse_float, starts_with, ends_with,
    pad_right, format_float, format_pct,
    extract_alleles, parse_info_field,
)
from vcfforge.cli.main import CLI, CLIArgs


__version__ = "0.2.0"
__author__ = "VCFForge Contributors"
__license__ = "MIT"


fn get_version() -> String:
    """返回VCFForge版本号。"""
    return __version__
