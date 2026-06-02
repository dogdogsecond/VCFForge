"""
VCFForge 变异统计汇总模块

提供VCF变异的综合统计分析功能。
包括变异类型统计、转换/颠换比计算和样本级别统计。
"""

from collections import List, Dict


# ============================================================================
# 变异统计汇总
# ============================================================================

struct VariantStats:
    """
    VCF变异综合统计。

    提供全面的变异描述统计信息。

    Attributes:
        total_variants: 总变异数。
        snp_count: SNP数量。
        indel_count: INDEL数量。
        mnv_count: MNV数量。
        sv_count: SV数量。
        transitions: 转换数 (A<->G, C<->T)。
        transversions: 颠换数。
        ti_tv_ratio: 转换/颠换比。
        biallelic_count: 双等位基因变异数。
        multiallelic_count: 多等位基因变异数。
        pass_count: 通过过滤的变异数。
        filtered_count: 被过滤的变异数。
        novel_count: 新变异数 (无dbSNP ID)。
        known_count: 已知变异数。
        chrom_counts: 按染色体统计。
    """

    var total_variants: Int
    var snp_count: Int
    var indel_count: Int
    var mnv_count: Int
    var sv_count: Int
    var transitions: Int
    var transversions: Int
    var ti_tv_ratio: Float64
    var biallelic_count: Int
    var multiallelic_count: Int
    var pass_count: Int
    var filtered_count: Int
    var novel_count: Int
    var known_count: Int
    var chrom_counts: Dict[String, Int]

    fn __init__(inout self):
        """初始化空统计。"""
        self.total_variants = 0
        self.snp_count = 0
        self.indel_count = 0
        self.mnv_count = 0
        self.sv_count = 0
        self.transitions = 0
        self.transversions = 0
        self.ti_tv_ratio = 0.0
        self.biallelic_count = 0
        self.multiallelic_count = 0
        self.pass_count = 0
        self.filtered_count = 0
        self.novel_count = 0
        self.known_count = 0
        self.chrom_counts = Dict[String, Int]()

    fn add_variant(inout self, chrom: String, ref: String, alt: String,
                   filter: String, has_id: Bool, num_alt: Int) -> None:
        """
        添加一条变异到统计中。

        Args:
            chrom: 染色体名称。
            ref: 参考等位基因。
            alt: 第一个替代等位基因。
            filter: 过滤状态。
            has_id: 是否有已知ID。
            num_alt: ALT等位基因数量。
        """
        self.total_variants += 1

        # 变异类型分类
        var vtype: Int = _classify_variant(ref, alt)
        if vtype == 1:
            self.snp_count += 1
            # 计算转换/颠换
            if _is_transition(ref, alt):
                self.transitions += 1
            else:
                self.transversions += 1
        elif vtype == 2:
            self.indel_count += 1
        elif vtype == 3:
            self.mnv_count += 1
        elif vtype == 4:
            self.sv_count += 1

        # 等位基因数
        if num_alt <= 1:
            self.biallelic_count += 1
        else:
            self.multiallelic_count += 1

        # 过滤状态
        if filter == "PASS" or filter == ".":
            self.pass_count += 1
        else:
            self.filtered_count += 1

        # 新/已知
        if has_id:
            self.known_count += 1
        else:
            self.novel_count += 1

        # 染色体统计
        if self.chrom_counts.contains(chrom):
            self.chrom_counts[chrom] = self.chrom_counts[chrom] + 1
        else:
            self.chrom_counts[chrom] = 1

    fn finalize(inout self) -> None:
        """计算最终统计值。"""
        if self.transversions > 0:
            self.ti_tv_ratio = Float64(self.transitions) / Float64(self.transversions)

    fn __str__(self) -> String:
        """返回统计报告。"""
        var result: String = "=== Variant Statistics ===\n"
        result += "Total variants:    " + str(self.total_variants) + "\n"
        result += "SNPs:              " + str(self.snp_count) + "\n"
        result += "INDELs:            " + str(self.indel_count) + "\n"
        result += "MNVs:              " + str(self.mnv_count) + "\n"
        result += "SVs:               " + str(self.sv_count) + "\n"
        result += "Transitions:       " + str(self.transitions) + "\n"
        result += "Transversions:     " + str(self.transversions) + "\n"
        result += "Ti/Tv ratio:       " + _format_float(self.ti_tv_ratio, 3) + "\n"
        result += "Biallelic:         " + str(self.biallelic_count) + "\n"
        result += "Multiallelic:      " + str(self.multiallelic_count) + "\n"
        result += "PASS:              " + str(self.pass_count) + "\n"
        result += "Filtered:          " + str(self.filtered_count) + "\n"
        result += "Known (dbSNP):     " + str(self.known_count) + "\n"
        result += "Novel:             " + str(self.novel_count) + "\n"
        return result


# ============================================================================
# 转换/颠换计算器
# ============================================================================

struct TiTvCalculator:
    """
    转换/颠换比计算器。

    支持全局和按染色体计算。

    Attributes:
        total_ti: 总转换数。
        total_tv: 总颠换数。
        chrom_ti: 按染色体的转换数。
        chrom_tv: 按染色体的颠换数。
    """

    var total_ti: Int
    var total_tv: Int
    var chrom_ti: Dict[String, Int]
    var chrom_tv: Dict[String, Int]

    fn __init__(inout self):
        """初始化计算器。"""
        self.total_ti = 0
        self.total_tv = 0
        self.chrom_ti = Dict[String, Int]()
        self.chrom_tv = Dict[String, Int]()

    fn add_snp(inout self, chrom: String, ref: String, alt: String) -> None:
        """
        添加一个SNP进行统计。

        Args:
            chrom: 染色体。
            ref: 参考碱基。
            alt: 替代碱基。
        """
        if not _is_snp(ref, alt):
            return

        if _is_transition(ref, alt):
            self.total_ti += 1
            if self.chrom_ti.contains(chrom):
                self.chrom_ti[chrom] = self.chrom_ti[chrom] + 1
            else:
                self.chrom_ti[chrom] = 1
        else:
            self.total_tv += 1
            if self.chrom_tv.contains(chrom):
                self.chrom_tv[chrom] = self.chrom_tv[chrom] + 1
            else:
                self.chrom_tv[chrom] = 1

    fn global_ratio(self) -> Float64:
        """计算全局Ti/Tv比。"""
        if self.total_tv == 0:
            return 0.0
        return Float64(self.total_ti) / Float64(self.total_tv)

    fn chrom_ratio(self, chrom: String) -> Float64:
        """
        计算指定染色体的Ti/Tv比。

        Args:
            chrom: 染色体名称。

        Returns:
            Ti/Tv比值。
        """
        var ti: Int = 0
        var tv: Int = 0
        if self.chrom_ti.contains(chrom):
            ti = self.chrom_ti[chrom]
        if self.chrom_tv.contains(chrom):
            tv = self.chrom_tv[chrom]
        if tv == 0:
            return 0.0
        return Float64(ti) / Float64(tv)

    def chroms(self) -> List[String]:
        """获取所有统计的染色体。"""
        var result: List[String] = List[String]()
        for chrom in self.chrom_ti:
            result.append(chrom)
        for chrom in self.chrom_tv:
            if not self.chrom_ti.contains(chrom):
                result.append(chrom)
        return result

    fn total_snps(self) -> Int:
        """返回总SNP数。"""
        return self.total_ti + self.total_tv

    fn __str__(self) -> String:
        """返回统计报告。"""
        var result: String = "=== Ti/Tv Calculator ===\n"
        result += "Total SNPs:        " + str(self.total_snps()) + "\n"
        result += "Transitions:       " + str(self.total_ti) + "\n"
        result += "Transversions:     " + str(self.total_tv) + "\n"
        result += "Global Ti/Tv:      " + _format_float(self.global_ratio(), 3) + "\n"
        return result


# ============================================================================
# 样本级别统计
# ============================================================================

struct SampleStats:
    """
    样本级别统计信息。

    Attributes:
        sample_name: 样本名称。
        total_genotypes: 总基因型数。
        called_genotypes: 非缺失基因型数。
        missing_rate: 缺失率。
        het_count: 杂合数。
        hom_ref_count: 纯合参考数。
        hom_alt_count: 纯合变异数。
        het_rate: 杂合率。
        snp_count: 含SNP的基因型数。
        indel_count: 含INDEL的基因型数。
        mean_depth: 平均深度。
        mean_gq: 平均基因型质量。
    """

    var sample_name: String
    var total_genotypes: Int
    var called_genotypes: Int
    var missing_rate: Float64
    var het_count: Int
    var hom_ref_count: Int
    var hom_alt_count: Int
    var het_rate: Float64
    var snp_count: Int
    var indel_count: Int
    var mean_depth: Float64
    var mean_gq: Float64

    fn __init__(inout self, sample_name: String):
        """初始化样本统计。"""
        self.sample_name = sample_name
        self.total_genotypes = 0
        self.called_genotypes = 0
        self.missing_rate = 0.0
        self.het_count = 0
        self.hom_ref_count = 0
        self.hom_alt_count = 0
        self.het_rate = 0.0
        self.snp_count = 0
        self.indel_count = 0
        self.mean_depth = 0.0
        self.mean_gq = 0.0

    fn add_genotype(inout self, gt_str: String, dp: Int, gq: Int) -> None:
        """
        添加基因型数据到统计。

        Args:
            gt_str: 基因型字符串。
            dp: 深度值。
            gq: 基因型质量值。
        """
        self.total_genotypes += 1

        if gt_str == "./." or gt_str == "." or gt_str == ".|.":
            return

        self.called_genotypes += 1

        # 分类基因型
        var alleles: List[Int] = _parse_alleles(gt_str)
        if len(alleles) >= 2:
            var all_ref: Bool = True
            var all_same: Bool = True
            var first: Int = alleles[0]
            var has_alt: Bool = False
            var has_ref: Bool = False

            for i in range(len(alleles)):
                if alleles[i] == 0:
                    has_ref = True
                else:
                    has_alt = True
                    all_ref = False
                if alleles[i] != first:
                    all_same = False

            if all_ref:
                self.hom_ref_count += 1
            elif has_ref and has_alt:
                self.het_count += 1
            elif all_same and has_alt:
                self.hom_alt_count += 1

        # 累积深度和质量
        if dp > 0:
            self.mean_depth += Float64(dp)
        if gq > 0:
            self.mean_gq += Float64(gq)

    fn finalize(inout self) -> None:
        """计算最终统计值。"""
        if self.total_genotypes > 0:
            self.missing_rate = (Float64(self.total_genotypes - self.called_genotypes) /
                                Float64(self.total_genotypes))

        if self.called_genotypes > 0:
            self.het_rate = Float64(self.het_count) / Float64(self.called_genotypes)
            self.mean_depth = self.mean_depth / Float64(self.called_genotypes)
            self.mean_gq = self.mean_gq / Float64(self.called_genotypes)

    fn __str__(self) -> String:
        """返回统计报告。"""
        var result: String = "=== Sample: " + self.sample_name + " ===\n"
        result += "Total genotypes:   " + str(self.total_genotypes) + "\n"
        result += "Called:            " + str(self.called_genotypes) + "\n"
        result += "Missing rate:      " + _format_pct(self.missing_rate) + "\n"
        result += "Hom Ref:           " + str(self.hom_ref_count) + "\n"
        result += "Het:               " + str(self.het_count) + "\n"
        result += "Hom Alt:           " + str(self.hom_alt_count) + "\n"
        result += "Het rate:          " + _format_pct(self.het_rate) + "\n"
        result += "Mean DP:           " + _format_float(self.mean_depth, 1) + "\n"
        result += "Mean GQ:           " + _format_float(self.mean_gq, 1) + "\n"
        return result


# ============================================================================
# 多样本统计汇总
# ============================================================================

struct MultiSampleStats:
    """
    多样本统计汇总管理器。

    Attributes:
        sample_stats: 各样本的统计。
        total_variants: 总变异数。
        shared_variants: 所有样本共享的变异数。
        unique_variants: 仅一个样本有的变异数。
    """

    var sample_stats: List[SampleStats]
    var total_variants: Int
    var shared_variants: Int
    var unique_variants: Int

    fn __init__(inout self, sample_names: List[String]):
        """初始化多样本统计。"""
        self.sample_stats = List[SampleStats]()
        for i in range(len(sample_names)):
            self.sample_stats.append(SampleStats(sample_names[i]))
        self.total_variants = 0
        self.shared_variants = 0
        self.unique_variants = 0

    fn get_sample(self, index: Int) -> SampleStats:
        """获取样本统计。"""
        return self.sample_stats[index]

    fn finalize_all(inout self) -> None:
        """完成所有统计计算。"""
        for i in range(len(self.sample_stats)):
            self.sample_stats[i].finalize()

    fn __str__(self) -> String:
        """返回汇总报告。"""
        var result: String = "=== Multi-Sample Statistics ===\n"
        result += "Samples:           " + str(len(self.sample_stats)) + "\n"
        result += "Total variants:    " + str(self.total_variants) + "\n"
        result += "\n"
        for i in range(len(self.sample_stats)):
            result += str(self.sample_stats[i])
            result += "\n"
        return result


# ============================================================================
# 辅助函数
# ============================================================================

fn _classify_variant(ref: String, alt: String) -> Int:
    """
    分类变异类型。

    Returns:
        0=REF, 1=SNP, 2=INDEL, 3=MNV, 4=SV
    """
    if len(alt) == 0 or alt == ".":
        return 0
    if alt[0:1] == "<":
        return 4  # SV
    if len(ref) == 1 and len(alt) == 1:
        return 1  # SNP
    if len(ref) == len(alt) and len(ref) > 1:
        return 3  # MNV
    return 2  # INDEL

fn _is_snp(ref: String, alt: String) -> Bool:
    """是否为SNP。"""
    return len(ref) == 1 and len(alt) == 1

fn _is_transition(ref: String, alt: String) -> Bool:
    """是否为转换。"""
    if not _is_snp(ref, alt):
        return False
    if (ref == "A" and alt == "G") or (ref == "G" and alt == "A"):
        return True
    if (ref == "C" and alt == "T") or (ref == "T" and alt == "C"):
        return True
    return False

fn _parse_alleles(gt_str: String) -> List[Int]:
    """解析等位基因索引。"""
    var alleles: List[Int] = List[Int]()
    var current: String = ""
    for i in range(len(gt_str)):
        var ch: String = gt_str[i:i+1]
        if ch == "/" or ch == "|":
            if current == ".":
                alleles.append(-1)
            elif len(current) > 0:
                alleles.append(_parse_int(current))
            current = ""
        else:
            current += ch
    if current == ".":
        alleles.append(-1)
    elif len(current) > 0:
        alleles.append(_parse_int(current))
    return alleles

fn _parse_int(s: String) -> Int:
    """解析整数。"""
    var result: Int = 0
    var negative: Bool = False
    var start: Int = 0
    if len(s) > 0 and s[0:1] == "-":
        negative = True
        start = 1
    for i in range(start, len(s)):
        var ch: Int = ord(s[i:i+1]) - ord("0")
        if ch >= 0 and ch <= 9:
            result = result * 10 + ch
    if negative:
        result = -result
    return result

fn _format_float(val: Float64, decimals: Int) -> String:
    """格式化浮点数。"""
    var multiplier: Float64 = 1.0
    for i in range(decimals):
        multiplier *= 10.0
    var int_val: Int = Int(val * multiplier)
    if int_val < 0:
        int_val = -int_val
    var whole: Int = Int(Float64(int_val) / multiplier)
    var frac: Int = int_val - Int(Float64(whole) * multiplier)
    var frac_str: String = str(frac)
    while len(frac_str) < decimals:
        frac_str = "0" + frac_str
    return str(whole) + "." + frac_str

fn _format_pct(val: Float64) -> String:
    """格式化百分比。"""
    var pct: Int = Int(val * 10000.0)
    if pct < 0:
        pct = 0
    var whole: Int = pct / 100
    var frac: Int = pct - whole * 100
    var frac_str: String = str(frac)
    if frac < 10:
        frac_str = "0" + frac_str
    return str(whole) + "." + frac_str + "%"
