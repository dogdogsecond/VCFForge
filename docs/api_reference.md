# API 参考

> **教学提示**
> 以下 API 是为展示 Mojo 语言特性而设计的，其设计模式可供 Mojo 学习者参考。
> 不建议在生产代码中直接调用。

## 核心模块 (`vcfforge.core`)

### Variant - 变异记录

| 属性 | 类型 | Mojo 概念示范 |
|------|------|--------------|
| chrom | String | struct 字段定义 |
| pos | Int | 值语义与零安全 |
| id | String | 可空字段惯用法 |
| ref | String | 字符串切片操作 |
| alt | List[String] | 泛型容器 |
| qual | Float64 | 浮点运算 |
| filter | String | 枚举替代模式 |
| info | Dict[String, String] | 键值对容器 |

**关键方法**:
- `variant_type() -> VariantType`: 分类逻辑示范
- `is_transition() / is_transversion()`: 碱基转换检测
- `to_vcf_line() -> String`: 序列化示范

### Genotype - 基因型

| 属性 | 类型 | Mojo 概念示范 |
|------|------|--------------|
| alleles | List[Int] | 索引列表 |
| phased | Bool | 布尔状态管理 |

**关键方法**:
- `from_string(gt_str) -> Genotype`: 工厂模式示范
- `is_homozygous_ref() / is_heterozygous() / is_homozygous_alt()`: 分类逻辑

### VCFHeader - 头部管理

示范如何管理结构化字段定义（INFO/FILTER/FORMAT 的分类存储）。

### GenomicRegion - 基因组区间

示范坐标运算、区间重叠检测、合并/交集算法。

## IO 模块 (`vcfforge.io`)

### VCFReader

示范流式文本解析模式：头部解析 → 列头行 → 逐行变异解析。

### VCFWriter / TSVWriter / JSONFormatter

示范多格式输出器的接口设计。

### BEDReader / BEDWriter

示范 BED 格式的解析与序列化。

## 过滤模块 (`vcfforge.filter`)

### Filter 类层次

| 过滤器 | 对应 VCF 字段 | Mojo 概念示范 |
|--------|---------------|--------------|
| QualFilter | QUAL | 阈值比较 |
| DepthFilter | DP | 区间检查 |
| GenotypeQualityFilter | GQ | 缺失值处理 |
| MappingQualityFilter | MQ | INFO 字段提取 |
| AlleleFrequencyFilter | AF/MAF | 频率计算 |
| ImpactFilter | 注释影响等级 | 字符串分类 |
| FilterChain | 组合 | 管道模式 + AND/OR 逻辑 |

## 统计模块 (`vcfforge.stats`)

| 组件 | 功能 | Mojo 概念示范 |
|------|------|--------------|
| VariantStats | 变异计数 + Ti/Tv 比 | 累加器模式 |
| TiTvCalculator | 按染色体 Ti/Tv | Dict 按组累计 |
| AlleleFrequencyCalculator | AF + MAF | 浮点汇总统计 |
| AFDistribution | 频率直方图 | 分桶算法 |
| HardyWeinbergTest | HWE 检验 | 卡方检验 + erfc 近似 |

## 分析模块 (`vcfforge.analysis`)

| 组件 | 功能 |
|------|------|
| VariantAnnotator | SnpEff ANN / VEP CSQ 解析 |
| ConcordanceAnalyzer | 样本对 IBS0/IBS1/IBS2 分析 |
| FilterChain | 多步骤过滤管道 |