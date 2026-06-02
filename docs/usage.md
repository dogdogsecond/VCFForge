# 使用说明

> **教学项目提示**
> 本工具为 Mojo 语言学习项目，CLI 功能仅用于演示 Mojo 的字符串解析和命令行处理能力。
> 实际基因数据处理请使用 bcftools 或 pysam。

## 命令行工具

VCFForge 提供 7 个子命令：

### info - 显示软件信息

```bash
mojo run vcfforge/cli/main.mojo info
```

### parse - 解析 VCF 文件

```bash
mojo run vcfforge/cli/main.mojo parse -i data/sample.vcf
mojo run vcfforge/cli/main.mojo parse -i data/sample.vcf -o output.txt
```

### filter - 过滤变异

```bash
# 基本过滤（QUAL ≥ 30，DP 10-500）
mojo run vcfforge/cli/main.mojo filter -i data/sample.vcf -o filtered.vcf

# 自定义参数
mojo run vcfforge/cli/main.mojo filter -i data/sample.vcf \
  --min-qual 30 --min-depth 10 --max-depth 500 \
  --min-gq 20 --min-af 0.01
```

### stats - 统计分析

```bash
mojo run vcfforge/cli/main.mojo stats -i data/sample.vcf
```

输出示例：
```
=== Variant Statistics ===
Total variants:    9
SNPs:              6
INDELs:            2
Ti/Tv ratio:       2.000
HWE deviations:    0 (alpha=0.001)
```

### convert - 格式转换

```bash
mojo run vcfforge/cli/main.mojo convert -i data/sample.vcf -o output.tsv -f tsv
mojo run vcfforge/cli/main.mojo convert -i data/sample.vcf -o output.json -f json
```

### query - 区间查询

```bash
# 按染色体查询
mojo run vcfforge/cli/main.mojo query -i data/sample.vcf --chrom chr1

# 按区间查询
mojo run vcfforge/cli/main.mojo query -i data/sample.vcf --region chr1:100-300
```

### summary - 综合摘要

```bash
mojo run vcfforge/cli/main.mojo summary -i data/sample.vcf
```

## API 编程接口

详见 [API参考](api_reference.md)。

## 配置文件

```bash
cp config/config.example.yaml config/config.yaml
```