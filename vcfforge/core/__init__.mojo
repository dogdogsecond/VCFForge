"""
VCFForge 核心模块

提供VCF变异记录、头部解析和基因组区间的数据结构。
"""

from vcfforge.core.variant import (
    VariantType,
    Genotype,
    Variant,
    VariantSet,
)
from vcfforge.core.header import (
    HeaderLineType,
    HeaderLine,
    VCFHeader,
    parse_header_line,
    parse_column_header,
    create_default_header,
)
from vcfforge.core.region import (
    GenomicRegion,
    RegionSet,
)
