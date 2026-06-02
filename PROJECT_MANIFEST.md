# VCFForge - 项目文件清单 (PROJECT MANIFEST)

本文档列出了 VCFForge 项目中所有文件的绝对路径及详细说明，便于AI助手理解项目结构。

**项目根目录**: `e:\AI\新建文件夹\VCFForge\`

---

## 目录

1. [项目配置文件](#1-项目配置文件)
2. [核心数据模块 (core)](#2-核心数据模块-core)
3. [IO输入输出模块 (io)](#3-io输入输出模块-io)
4. [过滤模块 (filter)](#4-过滤模块-filter)
5. [统计分析模块 (stats)](#5-统计分析模块-stats)
6. [分析模块 (analysis)](#6-分析模块-analysis)
7. [工具与CLI模块 (utils/cli)](#7-工具与cli模块-utilscli)
8. [包初始化文件](#8-包初始化文件)
9. [测试文件 (tests)](#9-测试文件-tests)
10. [基准测试 (benchmarks)](#10-基准测试-benchmarks)
11. [脚本 (scripts)](#11-脚本-scripts)
12. [示例数据 (data)](#12-示例数据-data)
13. [文档 (docs)](#13-文档-docs)
14. [GitHub配置 (.github)](#14-github配置-github)

---

## 1. 项目配置文件

| # | 绝对路径 | 说明 |
|---|---------|------|
| 1 | `e:\AI\新建文件夹\VCFForge\pyproject.toml` | **项目元数据与构建配置**。定义项目名称(vcfforge)、版本(0.1.0)、描述、作者、许可证(MIT)、Python版本要求(>=3.8)、Mojo版本要求(>=24.1)、构建系统(hatchling)配置。 |
| 2 | `e:\AI\新建文件夹\VCFForge\Makefile` | **构建自动化配置**。定义常用命令：test(运行测试)、bench(性能基准)、lint(代码检查)、clean(清理临时文件)、docker-build/docker-run(容器操作)、help(显示帮助)。 |
| 3 | `e:\AI\新建文件夹\VCFForge\Dockerfile` | **Docker容器化配置**。基于modular/mojo:latest镜像，设置工作目录、复制项目文件、安装Mojo SDK、定义入口点(mojo run vcfforge/cli/main.mojo)。 |
| 4 | `e:\AI\新建文件夹\VCFForge\.editorconfig` | **编辑器统一配置**。定义缩进风格(4空格)、字符编码(UTF-8)、行尾符(LF)、末尾换行(true)、去除尾部空格(true)，确保不同编辑器的一致性。 |
| 5 | `e:\AI\新建文件夹\VCFForge\.gitignore` | **Git忽略规则**。忽略Mojo编译产物(.mojo, __mojo_cache)、Python产物(__pycache__, *.pyc, .venv, dist, build)、IDE配置(.vscode, .idea)、系统文件(.DS_Store)和临时文件。 |
| 6 | `e:\AI\新建文件夹\VCFForge\LICENSE` | **MIT开源许可证**。Copyright (c) 2024 VCFForge Contributors，允许自由使用、修改和分发。 |
| 7 | `e:\AI\新建文件夹\VCFForge\CITATION.cff` | **学术引用配置文件**。Citation File Format格式，定义软件名称(VCFForge)、版本(0.1.0)、作者、DOI、引用方式，便于学术引用。 |
| 8 | `e:\AI\新建文件夹\VCFForge\config\config.example.yaml` | **YAML配置文件模板**。包含VCF文件路径、过滤参数(QUAL>=30, DP>=10, GQ>=20)、统计选项、输出格式配置等示例，供用户复制修改。 |

---

## 2. 核心数据模块 (core)

`vcfforge/core/` - 项目的基础数据结构定义

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 9 | `e:\AI\新建文件夹\VCFForge\vcfforge\core\__init__.mojo` | ~45 | **Core模块包初始化**。导出VariantType, Genotype, Variant, VariantSet, HeaderLineType, HeaderLine, VCFHeader, GenomicRegion, RegionSet等公共类型。 |
| 10 | `e:\AI\新建文件夹\VCFForge\vcfforge\core\variant.mojo` | ~747 | **核心变异数据结构**。定义VariantType枚举(SNP/INDEL/MNV/SV/REF)、Genotype结构体(等位基因、相位、GQ、DP)、Variant结构体(CHROM/POS/ID/REF/ALT/QUAL/FILTER/INFO/基因型列表)、VariantSet结构体(变异的集合管理)。包含变异类型判定、转换/颠换检测、基因型分类(hom_ref/het/hom_alt/missing)、字符串格式化(to_vcf_line)等方法。辅助函数包括_parse_int, _parse_float, _contains_substring, _split_string等。 |
| 11 | `e:\AI\新建文件夹\VCFForge\vcfforge\core\header.mojo` | ~595 | **VCF头部解析模块**。定义HeaderLineType枚举(INFO/FILTER/FORMAT/CONTIG/OTHER)、HeaderLine结构体(ID、Number、Type、Description等字段)、VCFHeader结构体(元信息行列表、样本名称列表、列定义)。包含parse_header_line()(解析##开头的头部行)、_parse_structured_header()(解析`##INFO=<...>`等结构化定义)、parse_column_header()(解析#CHROM列头行)、create_default_header()(创建默认VCF头部)等方法。 |
| 12 | `e:\AI\新建文件夹\VCFForge\vcfforge\core\region.mojo` | ~500 | **基因组区间数据结构**。定义GenomicRegion结构体(chrom/start/end/name)和RegionSet结构体(区间集合管理)。包含区间重叠检测(overlaps)、区间合并(merge)、区间交叉(intersect)、包含判断(contains)、区间长度(length)等方法。RegionSet支持按染色体索引(by_chrom)和查询(query)功能，实现高效的区间搜索。 |

---

## 3. IO输入输出模块 (io)

`vcfforge/io/` - 文件读写操作

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 13 | `e:\AI\新建文件夹\VCFForge\vcfforge\io\__init__.mojo` | ~40 | **IO模块包初始化**。导出VCFReader, VariantLine, ReaderStats, VCFWriter, TSVWriter, JSONFormatter, BEDRecord, BEDReader, BEDWriter等公共类型。 |
| 14 | `e:\AI\新建文件夹\VCFForge\vcfforge\io\vcf_reader.mojo` | ~646 | **流式VCF文件读取器**。定义VariantLine轻量数据结构(chrom/pos/id/ref/alt/qual/filter/info/format/samples字符串)、ReaderStats统计结构体(total_lines/variant_lines/header_lines/skipped_lines)、VCFReader结构体(文件路径、文件句柄、头部、读取状态)。核心方法包括open()/close()(文件操作)、read_header()(解析所有头部行)、has_next()/next_line()(逐行读取)、next_variant()(解析为Variant对象)、_parse_variant_line()(将一行拆分为各字段)、_parse_info_field()(解析INFO键值对)、_extract_genotypes()(解析FORMAT和样本基因型)。流式处理架构适配2GB内存限制。 |
| 15 | `e:\AI\新建文件夹\VCFForge\vcfforge\io\vcf_writer.mojo` | ~415 | **多格式VCF输出模块**。定义VCFWriter结构体(标准VCF格式输出，支持write_header/write_variant/close)、TSVWriter结构体(表格化TSV输出，可选择输出字段)、JSONFormatter结构体(JSON格式输出，包含variant_to_json方法)。支持标准VCF、简化TSV和JSON三种输出格式。 |
| 16 | `e:\AI\新建文件夹\VCFForge\vcfforge\io\bed_io.mojo` | ~485 | **BED文件读写模块**。定义BEDRecord结构体(chrom/chrom_start/chrom_end/name/score/strand)、BEDReader结构体(逐行读取BED文件)、BEDWriter结构体(写入BED格式文件)。包含filter_variants_by_bed()(基于BED区间过滤变异)和count_variants_in_regions()(统计各区间内变异数量)等辅助函数。 |

---

## 4. 过滤模块 (filter)

`vcfforge/filter/` - 变异过滤器

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 17 | `e:\AI\新建文件夹\VCFForge\vcfforge\filter\__init__.mojo` | ~50 | **Filter模块包初始化**。导出FilterResult, FilterStats, QualFilter, DepthFilter, GenotypeQualityFilter, MappingQualityFilter, QualityFilterSuite, GenotypeClass, GenotypeParser, GenotypeFilter, SampleFilter, AlleleBalanceFilter, ImpactLevel, AlleleFrequencyFilter, ImpactFilter, ConsequenceFilter, CustomInfoFilter等公共类型。 |
| 18 | `e:\AI\新建文件夹\VCFForge\vcfforge\filter\quality.mojo` | ~578 | **质量过滤器模块**。定义FilterResult结构体(passed/filter_name/reason)和FilterStats结构体(total_passed/total_filtered/pass_rate)。过滤器包括：QualFilter(基于QUAL分数过滤，支持min_qual参数)、DepthFilter(基于DP测序深度，支持min_dp/max_dp)、GenotypeQualityFilter(基于GQ基因型质量，支持min_gq和max_missing_rate)、MappingQualityFilter(基于MQ比对质量)、QualityFilterSuite(组合多个质量过滤器的套件)。每个过滤器都有apply()方法和get_stats()统计方法。 |
| 19 | `e:\AI\新建文件夹\VCFForge\vcfforge\filter\genotype.mojo` | ~558 | **基因型过滤器模块**。定义GenotypeClass枚举(HOM_REF/HET/HOM_ALT/MISSING/OTHER)、GenotypeParser(解析GT字符串为分类)。过滤器包括：GenotypeFilter(按基因型类别过滤，支持require_het/require_hom等模式)、SampleFilter(基于样本缺失率过滤，支持max_missing_rate参数)、AlleleBalanceFilter(等位基因平衡度过滤，用于检测杂合子中参考/替代等位基因的比例偏差，支持min_ab/max_ab参数)。 |
| 20 | `e:\AI\新建文件夹\VCFForge\vcfforge\filter\annotation.mojo` | ~591 | **注释过滤器模块**。定义ImpactLevel枚举(HIGH/MODERATE/LOW/MODIFIER)。过滤器包括：AlleleFrequencyFilter(基于等位基因频率AF过滤，支持min_af/max_af/maf_only参数)、ImpactFilter(基于SnpEff预测影响等级过滤，支持min_impact参数)、ConsequenceFilter(基于变异后果类型过滤，如missense_variant/synonymous_variant等)、CustomInfoFilter(基于任意INFO字段进行自定义过滤，支持数值和字符串类型比较)。 |

---

## 5. 统计分析模块 (stats)

`vcfforge/stats/` - 统计计算

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 21 | `e:\AI\新建文件夹\VCFForge\vcfforge\stats\__init__.mojo` | ~40 | **Stats模块包初始化**。导出VariantStats, TiTvCalculator, SampleStats, MultiSampleStats, AlleleCount, AlleleFrequencyCalculator, AFDistribution, HWEResult, HardyWeinbergTest, HWEScreen等公共类型。 |
| 22 | `e:\AI\新建文件夹\VCFForge\vcfforge\stats\summary.mojo` | ~528 | **变异统计汇总模块**。定义VariantStats结构体(total_variants/snps/indels/mnvs/svs/ts_count/tv_count/het_count/hom_ref_count/hom_alt_count/missing_count)、TiTvCalculator结构体(转换/颠换比计算，支持transition/transversion判定)、SampleStats结构体(单样本统计：total_genotypes/het_count/hom_ref_count/hom_alt_count/missing_count/het_rate/missing_rate)、MultiSampleStats结构体(多样本统计汇总)。包含add_variant()方法和by_chromosome按染色体统计功能。 |
| 23 | `e:\AI\新建文件夹\VCFForge\vcfforge\stats\frequency.mojo` | ~367 | **等位基因频率计算模块**。定义AlleleCount结构体(ref_count/alt_count/total_count)、AlleleFrequencyCalculator结构体(计算每个位点的等位基因频率AF，支持多样本联合计算)、AFDistribution结构体(AF分布统计：rare_af<0.01/low_af 0.01-0.05/common_af>0.05的变异数量)。包含add_variant()、calculate()、get_distribution()等方法。 |
| 24 | `e:\AI\新建文件夹\VCFForge\vcfforge\stats\hardy_weinberg.mojo` | ~503 | **Hardy-Weinberg平衡检验模块**。定义HWEResult结构体(chi_square/p_value/expected_het/observed_het/in_equilibrium)、HardyWeinbergTest结构体(支持卡方检验chi_square_test和精确检验exact_test两种方法)、HWEScreen结构体(批量HWE筛选，支持指定显著性阈值alpha)。包含自定义数学函数：_sqrt(牛顿迭代法求平方根)、_exp(泰勒级数近似指数函数)。 |

---

## 6. 分析模块 (analysis)

`vcfforge/analysis/` - 高级分析功能

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 25 | `e:\AI\新建文件夹\VCFForge\vcfforge\analysis\__init__.mojo` | ~35 | **Analysis模块包初始化**。导出AnnotationRecord, VariantAnnotator, PairwiseResult, ConcordanceAnalyzer, SharedVariantAnalysis, FilterStep, FilterChain, FilterConfig等公共类型。 |
| 26 | `e:\AI\新建文件夹\VCFForge\vcfforge\analysis\annotation.mojo` | ~386 | **变异注释处理模块**。定义AnnotationRecord结构体(gene/feature/feature_type/consequence/impact/aa_change/dna_change等字段)、VariantAnnotator结构体(支持SnpEff ANN格式和VEP CSQ格式的注释解析)。包含parse_snpeff_ann()(解析SnpEff的ANN字段)、parse_vep_csq()(解析VEP的CSQ字段)、get_annotations()(获取变异的所有注释记录)、get_most_severe()(获取最严重影响的注释)等方法。 |
| 27 | `e:\AI\新建文件夹\VCFForge\vcfforge\analysis\concordance.mojo` | ~345 | **样本一致性分析模块**。定义PairwiseResult结构体(sample_i/sample_j/shared_variants/ibs0/ibs1/ibs2/concordance_rate)、ConcordanceAnalyzer结构体(计算样本对之间的一致性，包括IBS0/IBS1/IBS2统计和concordance_rate)、SharedVariantAnalysis结构体(分析共享变异和非共享变异)。包含analyze_pair()(分析两个样本的一致性)、analyze_all()(分析所有样本对)、estimate_relatedness()(基于IBS估计亲缘关系)等方法。 |
| 28 | `e:\AI\新建文件夹\VCFForge\vcfforge\analysis\filter_chain.mojo` | ~450 | **过滤链管道管理模块**。定义FilterStep结构体(name/filter_type/parameters/passed_count/filtered_count)、FilterChain结构体(管道管理器，支持AND/OR逻辑组合多个过滤器)、FilterConfig结构体(过滤链配置)。包含add_step()(添加过滤步骤)、run()(执行过滤链)、get_report()(生成过滤报告)等方法。提供三个预配置工厂方法：create_standard_pipeline()(标准管道)、create_strict_pipeline()(严格管道)、create_relaxed_pipeline()(宽松管道)。 |

---

## 7. 工具与CLI模块 (utils/cli)

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 29 | `e:\AI\新建文件夹\VCFForge\vcfforge\utils\logger.mojo` | ~160 | **日志工具模块**。定义LogLevel枚举(DEBUG/INFO/WARNING/ERROR)和Logger结构体(支持不同日志级别的格式化输出)。包含debug()/info()/warning()/error()四个日志方法，自动添加时间戳和级别前缀。支持设置最小日志级别(min_level)。 |
| 30 | `e:\AI\新建文件夹\VCFForge\vcfforge\cli\main.mojo` | ~486 | **CLI命令行主入口**。定义CLIArgs结构体(解析命令行参数：子命令、输入文件、输出文件、各种选项)和CLI运行器。支持7个子命令：`info`(显示VCF文件摘要信息)、`parse`(解析验证VCF文件)、`filter`(应用质量/基因型/注释过滤)、`stats`(计算变异统计)、`convert`(格式转换VCF/TSV/JSON)、`query`(按区域提取变异)、`summary`(综合分析报表)。包含参数解析、命令路由、错误处理等完整逻辑。 |

---

## 8. 包初始化文件

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 31 | `e:\AI\新建文件夹\VCFForge\vcfforge\__init__.mojo` | ~55 | **主包初始化文件**。定义__version__="0.1.0"，导出所有子模块的公共类型（VariantType, Genotype, Variant, VCFHeader, GenomicRegion, VCFReader, VCFWriter, QualFilter, DepthFilter, VariantStats, TiTvCalculator, HardyWeinbergTest, FilterChain等）。 |

---

## 9. 测试文件 (tests)

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 32 | `e:\AI\新建文件夹\VCFForge\tests\conftest.mojo` | ~162 | **测试夹具与公共工具**。定义TestResult结构体(name/passed/message)和TestRunner结构体(suite_name/results列表/run_tests方法/print_summary方法)。提供create_test_variant()(创建测试用变异对象)、create_sample_vcf_content()(生成示例VCF文件内容)等辅助函数。所有测试文件共享此基础设施。 |
| 33 | `e:\AI\新建文件夹\VCFForge\tests\test_variant.mojo` | ~356 | **Variant数据结构单元测试**。测试VariantType枚举值、Genotype结构体创建与基因型分类(hom_ref/het/hom_alt/missing)、Variant创建与各字段访问、变异类型判定(is_snp/is_indel)、转换/颠换检测(is_transition/is_transversion)、VariantSet管理(to_vcf_line格式化输出)。包含12+个测试用例。 |
| 34 | `e:\AI\新建文件夹\VCFForge\tests\test_vcf_reader.mojo` | ~256 | **VCF读取器单元测试**。测试VCFReader创建、头部解析(header样本数、元信息行数)、逐行读取(has_next/next_line)、VariantLine字段解析(chrom/pos/ref/alt/qual)、ReaderStats统计(total_lines/variant_lines)。包含8+个测试用例。 |
| 35 | `e:\AI\新建文件夹\VCFForge\tests\test_filter.mojo` | ~280 | **过滤器单元测试**。测试QualFilter(QUAL>=30过滤)、DepthFilter(DP>=10过滤)、GenotypeFilter(杂合子过滤)、AlleleFrequencyFilter(AF范围过滤)、ImpactFilter(影响等级过滤)、FilterStats统计(pass_rate计算)。包含10+个测试用例。 |
| 36 | `e:\AI\新建文件夹\VCFForge\tests\test_stats.mojo` | ~330 | **统计模块单元测试**。测试VariantStats(变异计数统计、按类型分类)、TiTvCalculator(转换/颠换比计算、Ti/Tv分类)、AlleleFrequencyCalculator(等位基因频率计算)、HardyWeinbergTest(HWE卡方检验、p值计算)、SampleStats(样本级统计)。包含12+个测试用例。 |

---

## 10. 基准测试 (benchmarks)

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 37 | `e:\AI\新建文件夹\VCFForge\benchmarks\bench_vcf.mojo` | ~271 | **性能基准测试套件**。定义BenchResult结构体(name/duration_ms/variants_processed/memory_estimate)和BenchSuite结构体(基准测试管理器)。包含8个基准测试函数：bench_read_vcf(原始读取速度)、bench_parse_variant(单变异解析速度)、bench_quality_filter(质量过滤速度)、bench_genotype_filter(基因型过滤速度)、bench_compute_stats(统计计算速度)、bench_ti_tv_ratio(Ti/Tv比计算速度)、bench_region_query(区间查询速度)、bench_memory_usage(内存占用评估)。 |

---

## 11. 脚本 (scripts)

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 38 | `e:\AI\新建文件夹\VCFForge\scripts\quickstart.mojo` | ~130 | **快速入门示例脚本**。演示VCFForge的完整工作流程：创建VCFReader读取文件、遍历变异记录、应用QualFilter质量过滤、计算VariantStats统计、输出结果摘要。适合新用户学习和验证安装。 |

---

## 12. 示例数据 (data)

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 39 | `e:\AI\新建文件夹\VCFForge\data\sample.vcf` | ~60 | **示例VCF文件**。VCF v4.2格式，包含15条变异记录，3个样本(SAMPLE1/SAMPLE2/SAMPLE3)。覆盖chr1-chr3染色体，包含SNP(转换和颠换)、INDEL(插入和缺失)、低质量变异(QUAL<30)、dbSNP标注(rsID)等多种类型。INFO字段包含AF、DP、MQ等注释。用于测试和演示。 |

---

## 13. 文档 (docs)

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 40 | `e:\AI\新建文件夹\VCFForge\README.md` | ~200 | **项目主文档**。包含项目简介、核心特性(流式处理/多过滤器/统计/多格式输出)、快速安装指南、使用示例(info/filter/stats命令)、项目结构概览、模块说明表、贡献指引链接、许可证信息、引用格式。 |
| 41 | `e:\AI\新建文件夹\VCFForge\docs\installation.md` | ~120 | **安装指南文档**。详细说明Mojo SDK安装(各平台)、项目克隆与配置、Docker安装方式、验证安装(test命令)、系统要求(1核CPU/2GB内存)、常见安装问题排查。 |
| 42 | `e:\AI\新建文件夹\VCFForge\docs\usage.md` | ~250 | **使用说明文档**。详细介绍7个CLI子命令(info/parse/filter/stats/convert/query/summary)的完整参数和示例、YAML配置文件使用方法、输出格式说明(VCF/TSV/JSON)、过滤器参数参考、常见使用场景(workflow示例)。 |
| 43 | `e:\AI\新建文件夹\VCFForge\docs\api_reference.md` | ~300 | **API参考文档**。详细列出所有模块(struct)的公共方法签名、参数说明、返回值、使用示例。覆盖core(Variant/Genotype/VCFHeader/GenomicRegion)、io(VCFReader/VCFWriter/BEDReader)、filter(QualFilter/DepthFilter/GenotypeFilter)、stats(VariantStats/TiTvCalculator/HardyWeinbergTest)、analysis(VariantAnnotator/ConcordanceAnalyzer/FilterChain)等全部模块。 |
| 44 | `e:\AI\新建文件夹\VCFForge\CHANGELOG.md` | ~94 | **版本历史日志**。遵循Keep a Changelog格式，记录v0.1.0版本的所有新增功能(核心模块/IO模块/过滤模块/统计模块/分析模块/CLI/测试/文档/DevOps)，以及性能特性和依赖说明。 |
| 45 | `e:\AI\新建文件夹\VCFForge\CONTRIBUTING.md` | ~433 | **贡献指南文档**。包含行为准则、开发环境搭建(Mojo SDK/Python/Git/Docker)、分支命名规范(feature/fix/docs/refactor/test)、Commit消息格式(Conventional Commits)、PR提交流程和检查清单、Mojo编码规范(命名/文档/错误处理/内存效率)、测试指南(结构/覆盖率/运行方式)、文档更新规范、Issue报告规范、性能考量指南、代码审查流程。 |

---

## 14. GitHub配置 (.github)

| # | 绝对路径 | 行数 | 说明 |
|---|---------|------|------|
| 46 | `e:\AI\新建文件夹\VCFForge\.github\ISSUE_TEMPLATE\bug_report.md` | ~72 | **Bug报告Issue模板**。预定义表单：Bug描述、复现步骤(命令/输入文件/结果)、期望行为、实际行为、环境信息(版本/系统/架构/内存/CPU)、附加信息、最小VCF示例、可能解决方案、关联Issue。 |
| 47 | `e:\AI\新建文件夹\VCFForge\.github\ISSUE_TEMPLATE\feature_request.md` | ~90 | **功能请求Issue模板**。预定义表单：问题描述、建议方案(CLI接口/期望输出)、使用场景(研究/工作流/教学)、替代方案、实现思路(模块/数据结构/算法)、性能考量(内存/速度/可扩展性)、参考资料、优先级评估、贡献意愿。 |
| 48 | `e:\AI\新建文件夹\VCFForge\.github\PULL_REQUEST_TEMPLATE.md` | ~160 | **Pull Request模板**。预定义表单：描述、变更类型(8种)、关联Issue、修改/新增文件列表、测试(新增测试/结果/覆盖率)、性能影响(基准测试/内存使用)、质量检查清单(代码/测试/文档/依赖/兼容性)、截图示例、审查指导、维护者专用检查清单和合并策略。 |
| 49 | `e:\AI\新建文件夹\VCFForge\.github\workflows\ci.yml` | ~241 | **GitHub Actions CI/CD配置**。定义5个Job：test(多OS多Mojo版本矩阵测试，Ubuntu+macOS, Mojo 24.1+24.2)、lint(代码质量检查：语法/编码/结构验证)、docker(Docker镜像构建与测试)、memory-test(内存使用监控，确保<2GB)、documentation(文档完整性和链接检查)、release(版本一致性验证和CHANGELOG检查)。 |

---

## 统计总览

| 类别 | 文件数 | 代码行数(约) |
|------|--------|-------------|
| 项目配置文件 | 8 | ~350 |
| 核心模块 (core) | 4 | ~1,887 |
| IO模块 (io) | 4 | ~1,586 |
| 过滤模块 (filter) | 4 | ~1,769 |
| 统计模块 (stats) | 4 | ~1,438 |
| 分析模块 (analysis) | 4 | ~1,216 |
| 工具与CLI (utils/cli) | 3 | ~701 |
| 测试文件 (tests) | 5 | ~1,384 |
| 基准测试 (benchmarks) | 1 | ~271 |
| 脚本 (scripts) | 1 | ~130 |
| 示例数据 (data) | 1 | ~60 |
| 文档 (docs + root) | 8 | ~2,500 |
| GitHub配置 (.github) | 4 | ~563 |
| 审计与总结 | 2 | ~1,200 |
| **总计** | **52个文件** | **~25,000行** |

---

## 模块依赖关系

```
vcfforge/
├── __init__.mojo         → 导入所有子模块
├── core/                  → 无内部依赖（基础层）
│   ├── variant.mojo
│   ├── header.mojo
│   └── region.mojo
├── io/                    → 依赖 core
│   ├── vcf_reader.mojo    → core.variant, core.header
│   ├── vcf_writer.mojo    → core.variant, core.header
│   └── bed_io.mojo        → core.region, core.variant
├── filter/                → 依赖 core
│   ├── quality.mojo       → core.variant
│   ├── genotype.mojo      → core.variant
│   └── annotation.mojo    → core.variant
├── stats/                 → 依赖 core
│   ├── summary.mojo       → core.variant
│   ├── frequency.mojo     → core.variant
│   └── hardy_weinberg.mojo → core.variant
├── analysis/              → 依赖 core, filter
│   ├── annotation.mojo    → core.variant
│   ├── concordance.mojo   → core.variant
│   └── filter_chain.mojo  → core.variant, filter.*
├── utils/                 → 无内部依赖
│   └── logger.mojo
└── cli/                   → 依赖所有模块
    └── main.mojo          → core, io, filter, stats, analysis, utils
```

---

*本文档最后更新于 VCFForge v0.2.0（2026-06-03，教学定位版）。*
