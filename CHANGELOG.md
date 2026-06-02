# Changelog

所有重要变更记录在本文档中。

格式基于 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.0.0/)，
版本号遵循 [语义化版本](https://semver.org/lang/zh-CN/)。

---

## [0.2.0] - 2026-06-03

> **项目重新定位**：VCFForge 现定位为「Mojo 生信入门教学项目」，而非生产级 VCF 工具。

### 修复（审计驱动，32项）

#### 阻止级（13项）
- **R1**: CLI `main()` 改用 Python interop 获取 `sys.argv`
- **R2**: `_print()` / `_print_error()` 改用 Python `sys.stdout.write()` 真正输出
- **R3**: 全部8个 CLI 数值参数不再硬编码，真正解析用户输入
- **R4**: `_format_float()` 尊重 `decimals` 参数，不再固定1位小数
- **R5**: `FilterChain.evaluate_variant()` 签名添加 `inout self`
- **R6**: 6个 CLI 子命令全部从骨架实现为实际逻辑
- **R7**: `VCFWriter` / `TSVWriter` / `BEDWriter` 添加文件写入功能
- **R8**: `VCFReader` 添加流式文件读取功能
- **R9**: 4个测试文件全部导入真实模块代码
- **R10**: 测试函数签名添加 `inout` 修正编译错误
- **R11**: `_parse_float()` 支持科学计数法（如 `1.23e-5`）
- **R12**: `_parse_int()` 添加非法字符检测

#### 严重级（11项）
- **S1**: Hardy-Weinberg 检验从伪「精确检验」重写为 Wigginton 算法
- **S2**: 卡方 p 值改用 `erfc()` 近似，替代粗精度正态近似
- **S3**: VCFReader 添加 gzip 文件检测和警告
- **S4**: VariantSet 文档说明流式读取建议
- **S5**: JSONFormatter 添加特殊字符转义
- **S6**: Variant 结构体 5个 `def` 方法改为 `fn`
- **S7**: MNV 分类逻辑修复：多等位基因 SNP 不再误判为 MNV
- **S8**: `##fileformat=` 偏移改为动态计算
- **S9**: `pyproject.toml` 从 Python 工具链改为 Mojo 项目配置
- **S10**: Dockerfile 删除 `|| true`，编译失败不再静默掩盖
- **S11**: `Logger._log()` 添加真正输出

#### 建议级（8项）
- **C1**: 新建 `utils/string_utils.mojo` 共享工具模块，消除18处重复代码
- **C2**: `frequency.mojo` 的 `_parse_int` 添加负数处理
- **C3**: `Formatter.table_row()` 添加长列截断
- **C4**: CITATION.cff 年份更新为 2026
- **C5**: Makefile `clean` 改为清理 Mojo 产物
- **C6**: `AFDistribution` 柱状图宽度参数化
- **C7**: `RegionSet.merge_overlapping()` 冒泡排序替换为插入排序
- **C8**: `GenotypeParser.classify()` 添加 `is_multiallelic` 检测

### 文档变更
- README.md: 完全重写为教学项目定位
- docs/usage.md: 添加教学提示
- docs/api_reference.md: 添加 Mojo 概念示范列
- CONTRIBUTING.md: 面向学习者重写
- PROJECT_SUMMARY.md: 更新描述

---

## [0.1.0] - 2024-01-15

### 新增
- 项目框架搭建（core/io/filter/stats/analysis/cli 六层架构）
- VCF 文本格式解析器
- 过滤引擎（QUAL/DP/GQ/MQ/AF/基因型）
- 统计分析（Ti/Tv比、AF、HWE检验）
- SnpEff/VEP 注释解析
- CLI 命令行界面（7个子命令）
- 完整文档体系

[0.2.0]: https://github.com/dogdogsecond/VCFForge/releases/tag/v0.2.0
[0.1.0]: https://github.com/dogdogsecond/VCFForge/releases/tag/v0.1.0
