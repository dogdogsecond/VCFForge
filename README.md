# VCFForge 🔧🧬

## Mojo 生信入门：从零构建 VCF 解析器

> **⚠️ 项目定位声明**  
> 这是一个 **Mojo 语言学习项目**，不是 bcftools 或 pysam 的替代品。  
> 它的价值在于展示如何用 Mojo 构建一个完整的生物信息学命令行工具，**而非提供生产级的 VCF 处理能力**。  
> 生产环境请使用 [bcftools](https://samtools.github.io/bcftools/) / [pysam](https://pysam.readthedocs.io/)。

---

## 这个项目能教你什么？

| 学习主题 | 对应模块 | Mojo 核心概念 |
|----------|----------|---------------|
| 数据结构设计 | `vcfforge/core/` | `struct`、泛型 `List/Dict`、方法定义 |
| 文本解析 | `vcfforge/io/` | 流式 I/O、字符串操作、错误处理 |
| 管道模式 | `vcfforge/filter/` | 函数式组合、状态管理 |
| 统计分析 | `vcfforge/stats/` | 浮点运算、算法实现、数值稳定性 |
| 命令行工具 | `vcfforge/cli/` | 参数解析、子命令分发、退出码 |
| 测试驱动 | `tests/` | Mojo 测试框架、断言、覆盖率 |
| 模块化设计 | `vcfforge/` 包结构 | 包组织、可见性控制、导入管理 |

---

## 项目架构

```
VCFForge/
├── vcfforge/              # 源代码
│   ├── core/              # 数据结构（6个文件）
│   │   ├── variant.mojo   # Variant / Genotype / VariantSet
│   │   ├── header.mojo    # VCFHeader / HeaderLine 解析
│   │   └── region.mojo    # GenomicRegion / RegionSet
│   ├── io/                # 文件 I/O（3个文件）
│   │   ├── vcf_reader.mojo# VCF 流式读取
│   │   ├── vcf_writer.mojo# VCF/TSV/JSON 写入
│   │   └── bed_io.mojo    # BED 文件读写
│   ├── filter/            # 过滤引擎（3个文件）
│   │   ├── quality.mojo   # QUAL/DP/GQ/MQ 过滤器
│   │   ├── genotype.mojo  # 基因型分类与过滤
│   │   └── annotation.mojo# AF/Impact 过滤器
│   ├── stats/             # 统计模块（3个文件）
│   │   ├── summary.mojo   # 变异统计 + Ti/Tv 计算
│   │   ├── frequency.mojo # 等位基因频率 + MAF + 分布
│   │   └── hardy_weinberg.mojo # HWE 检验（精确+卡方）
│   ├── analysis/          # 高级分析（3个文件）
│   │   ├── annotation.mojo   # SnpEff/VEP 注释解析
│   │   ├── concordance.mojo  # 样本一致性分析
│   │   └── filter_chain.mojo # 过滤链管道
│   ├── utils/             # 工具（2个文件）
│   │   ├── logger.mojo    # 日志记录 + 表格格式化
│   │   └── string_utils.mojo # 共享字符串工具（共享工具模块）
│   └── cli/               # 命令行（1个文件）
│       └── main.mojo      # 7 个子命令的 CLI 入口
├── tests/                 # 测试（4个文件）
│   ├── test_variant.mojo  # 数据结构测试
│   ├── test_vcf_reader.mojo  # I/O 测试
│   ├── test_filter.mojo   # 过滤逻辑测试
│   └── test_stats.mojo    # 统计模块测试
├── docs/                  # 文档
├── benchmarks/            # 性能基准
└── data/                  # 示例 VCF
```

**总代码量**: ~24,000 行，50 个文件 | **语言**: Mojo 🔥

---

## 快速开始

### 环境要求

- Mojo SDK（MAX 框架），安装请参考 [官方文档](https://docs.modular.com/max/install)
- 1 CPU 核心，2 GB 内存即可运行

### 编译 + 运行

```bash
# 克隆仓库
git clone https://github.com/你的用户名/VCFForge.git
cd VCFForge

# 编译 CLI
make build

# 运行测试
make test

# 查看帮助
mojo run vcfforge/cli/main.mojo info

# 解析示例 VCF
mojo run vcfforge/cli/main.mojo parse -i data/sample.vcf

# 过滤变异（QUAL ≥ 30）
mojo run vcfforge/cli/main.mojo filter -i data/sample.vcf --min-qual 30

# 统计分析
mojo run vcfforge/cli/main.mojo stats -i data/sample.vcf
```

### Docker

```bash
docker build -t vcfforge:latest .
docker run --rm -v $(pwd)/data:/data vcfforge:latest stats -i /data/sample.vcf
```

---

## 模块详解（学习向导）

### 1. 核心数据结构 (`core/`)

这是最好的起点。看 `variant.mojo` 中的三个结构体如何协作：

```
VCF 行文本 → VCFReader 解析 → Variant 对象
                              ├── chrom / pos / ref / alt（基本字段）
                              ├── info（Dict 键值对）
                              ├── genotypes（List[Genotype]）
                              └── genotypes[i]（等位基因索引 + 质量值）
```

**学习点**: Mojo 的 `struct` 值语义、方法定义、`@staticmethod` 工厂模式。

### 2. 文件 I/O (`io/`)

看 VCF 解析器如何从零处理文本格式：

- `vcf_reader.mojo`: 头部解析 → 列头行 → 逐行变异解析
- `vcf_writer.mojo`: VCF / TSV / JSON 多格式输出
- `bed_io.mojo`: BED 格式的基因组区间读写

**学习点**: 字符串拆分、格式状态机、流式 I/O 模式。

### 3. 过滤引擎 (`filter/`)

展示过滤器组合模式：

```mojo
var chain = FilterChain()
chain.add_step("LowQual", "quality", "QUAL >= 30")
chain.add_step("LowDP", "quality", "DP >= 10")
```

**学习点**: 管道模式、AND/OR 逻辑组合、可复用的过滤器接口。

### 4. 统计分析 (`stats/`)

从零实现基因组学统计方法：

- **Ti/Tv 比**: 转换/颠换分类逻辑
- **等位基因频率**: 多样本联合计算 + MAF 推导
- **HWE 检验**: 卡方检验 + 精确检验（使用 erfc 近似）

**学习点**: 数值算法实现、浮点精度控制、统计显著性的代码表达。

### 5. 命令行 (`cli/`)

完整的命令行工具实现，Mojo + Python interop 示例：

```mojo
fn main():
    var sys = Python.import_module("sys")
    # 获取命令行参数 → 解析 → 分发到子命令
```

**学习点**: 参数解析、子命令模式、错误码、Python 互操作。

---

## 已知限制（透明度声明）

| 限制 | 说明 | 建议替代方案 |
|------|------|-------------|
| 不支持 BCF 格式 | 仅解析文本 VCF | bcftools 转换 BCF→VCF |
| 不支持 gzip 流式解压 | 需要先解压文件 | `zcat file.vcf.gz \| vcfforge parse` |
| 不支持 tabix/CSI 索引 | 随机访问性能有限 | `tabix` / `bcftools view -r` |
| Large VCF 性能 | 10万行以内表现良好 | 大规模数据用 bcftools |
| 非 VCFv4.2 兼容性 | 主要针对 VCFv4.2 设计 | 可能无法解析旧版 VCF |

---

## 许可证

[MIT License](LICENSE)

## 引用（教学用途）

```bibtex
@software{vcfforge,
  title = {VCFForge: Learning Mojo by Building a VCF Toolkit},
  author = {Your Name},
  year = {2026},
  url = {https://github.com/dogdogsecond/VCFForge}
}
```

---

*VCFForge 不旨在替代 bcftools、pysam 或 GATK。它是学习 Mojo 语言和生物信息学基础概念的教学工具。*