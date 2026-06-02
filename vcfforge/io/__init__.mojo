"""
VCFForge IO模块

提供VCF和BED文件的读写功能。
"""

from vcfforge.io.vcf_reader import VCFReader, VariantLine, ReaderStats
from vcfforge.io.vcf_writer import VCFWriter, TSVWriter, JSONFormatter
from vcfforge.io.bed_io import BEDReader, BEDWriter, BEDRecord
