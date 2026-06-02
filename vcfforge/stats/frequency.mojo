"""
VCFForge 等位基因频率计算模块

提供等位基因频率的计算和分布统计功能。
支持多样本联合计算和MAF分析。
"""

from collections import List, Dict


# ============================================================================
# 等位基因计数
# ============================================================================

struct AlleleCount:
    """
    等位基因计数数据。

    Attributes:
        ref_count: 参考等位基因计数。
        alt_count: ALT等位基因计数。
        total_count: 总等位基因数。
        missing_count: 缺失样本数。
    """

    var ref_count: Int
    var alt_count: Int
    var total_count: Int
    var missing_count: Int

    fn __init__(inout self):
        """初始化空计数。"""
        self.ref_count = 0
        self.alt_count = 0
        self.total_count = 0
        self.missing_count = 0

    fn __init__(inout self, ref: Int, alt: Int, missing: Int):
        """使用计数初始化。"""
        self.ref_count = ref
        self.alt_count = alt
        self.total_count = ref + alt
        self.missing_count = missing

    fn allele_frequency(self) -> Float64:
        """计算等位基因频率 (ALT)。"""
        if self.total_count == 0:
            return 0.0
        return Float64(self.alt_count) / Float64(self.total_count)

    fn ref_frequency(self) -> Float64:
        """计算参考等位基因频率。"""
        if self.total_count == 0:
            return 0.0
        return Float64(self.ref_count) / Float64(self.total_count)

    fn minor_allele_frequency(self) -> Float64:
        """
        计算次等位基因频率 (MAF)。

        Returns:
            MAF值 (较小的等位基因频率)。
        """
        var af: Float64 = self.allele_frequency()
        if af > 0.5:
            return 1.0 - af
        return af

    fn __str__(self) -> String:
        """返回计数摘要。"""
        return ("AC=" + str(self.alt_count) + " AN=" + str(self.total_count) +
                " AF=" + _format_float(self.allele_frequency(), 4))


# ============================================================================
# 等位基因频率计算器
# ============================================================================

struct AlleleFrequencyCalculator:
    """
    多样本等位基因频率计算器。

    从一组样本的基因型中计算等位基因频率。

    Attributes:
        total_sites: 处理的位点总数。
        polymorphic_sites: 多态位点数。
        singleton_count: 单例变异数 (仅1个ALT)。
        mean_af: 平均AF。
        mean_maf: 平均MAF。
        af_values: 所有位点的AF值列表。
    """

    var total_sites: Int
    var polymorphic_sites: Int
    var singleton_count: Int
    var mean_af: Float64
    var mean_maf: Float64
    var af_values: List[Float64]

    fn __init__(inout self):
        """初始化计算器。"""
        self.total_sites = 0
        self.polymorphic_sites = 0
        self.singleton_count = 0
        self.mean_af = 0.0
        self.mean_maf = 0.0
        self.af_values = List[Float64]()

    fn count_alleles(self, genotypes: List[String]) -> AlleleCount:
        """
        从基因型列表计算等位基因计数。

        Args:
            genotypes: 各样本的基因型字符串列表。

        Returns:
            AlleleCount 计数结果。
        """
        var ref_count: Int = 0
        var alt_count: Int = 0
        var missing: Int = 0

        for i in range(len(genotypes)):
            var gt: String = genotypes[i]
            if gt == "./." or gt == "." or gt == ".|.":
                missing += 1
                continue

            var alleles: List[Int] = _parse_alleles(gt)
            for j in range(len(alleles)):
                if alleles[j] < 0:
                    missing += 1
                elif alleles[j] == 0:
                    ref_count += 1
                else:
                    alt_count += 1

        return AlleleCount(ref_count, alt_count, missing)

    fn process_variant(inout self, genotypes: List[String]) -> AlleleCount:
        """
        处理一个变异位点。

        计算等位基因计数并更新全局统计。

        Args:
            genotypes: 各样本的基因型列表。

        Returns:
            AlleleCount 结果。
        """
        self.total_sites += 1
        var ac: AlleleCount = self.count_alleles(genotypes)
        var af: Float64 = ac.allele_frequency()

        self.af_values.append(af)

        if ac.alt_count > 0:
            self.polymorphic_sites += 1

        if ac.alt_count == 1:
            self.singleton_count += 1

        return ac

    fn finalize(inout self) -> None:
        """计算最终统计值。"""
        if len(self.af_values) > 0:
            var sum_af: Float64 = 0.0
            var sum_maf: Float64 = 0.0
            for i in range(len(self.af_values)):
                sum_af += self.af_values[i]
                var maf: Float64 = self.af_values[i]
                if maf > 0.5:
                    maf = 1.0 - maf
                sum_maf += maf
            self.mean_af = sum_af / Float64(len(self.af_values))
            self.mean_maf = sum_maf / Float64(len(self.af_values))

    fn polymorphism_rate(self) -> Float64:
        """计算多态率。"""
        if self.total_sites == 0:
            return 0.0
        return Float64(self.polymorphic_sites) / Float64(self.total_sites)

    fn singleton_rate(self) -> Float64:
        """计算单例率。"""
        if self.polymorphic_sites == 0:
            return 0.0
        return Float64(self.singleton_count) / Float64(self.polymorphic_sites)

    fn __str__(self) -> String:
        """返回统计报告。"""
        var result: String = "=== Allele Frequency Statistics ===\n"
        result += "Total sites:       " + str(self.total_sites) + "\n"
        result += "Polymorphic:       " + str(self.polymorphic_sites) + "\n"
        result += "Polymorphism rate: " + _format_pct(self.polymorphism_rate()) + "\n"
        result += "Singletons:        " + str(self.singleton_count) + "\n"
        result += "Singleton rate:    " + _format_pct(self.singleton_rate()) + "\n"
        result += "Mean AF:           " + _format_float(self.mean_af, 4) + "\n"
        result += "Mean MAF:          " + _format_float(self.mean_maf, 4) + "\n"
        return result


# ============================================================================
# AF分布直方图
# ============================================================================

struct AFDistribution:
    """
    等位基因频率分布统计。

    按AF区间统计变异数量。

    Attributes:
        bins: 频率区间列表 (0.0, 0.1, 0.2, ..., 1.0)。
        counts: 各区间的计数。
        total: 总变异数。
    """

    var bins: List[Float64]
    var counts: List[Int]
    var total: Int

    fn __init__(inout self):
        """初始化分布统计（10个等宽区间）。"""
        self.bins = List[Float64]()
        self.counts = List[Int]()
        self.total = 0
        for i in range(11):
            self.bins.append(Float64(i) / 10.0)
            self.counts.append(0)

    fn add(inout self, af: Float64) -> None:
        """
        添加一个AF值到分布。

        Args:
            af: 等位基因频率 (0.0-1.0)。
        """
        self.total += 1
        var bin_idx: Int = Int(af * 10.0)
        if bin_idx >= 10:
            bin_idx = 9
        if bin_idx < 0:
            bin_idx = 0
        self.counts[bin_idx] = self.counts[bin_idx] + 1

    fn get_bin_count(self, bin_idx: Int) -> Int:
        """获取指定区间的计数。"""
        if bin_idx >= 0 and bin_idx < len(self.counts):
            return self.counts[bin_idx]
        return 0

    fn rare_variant_count(self, maf_threshold: Float64) -> Int:
        """
        统计罕见变异数 (MAF低于阈值)。

        Args:
            maf_threshold: MAF阈值。

        Returns:
            罕见变异数。
        """
        var count: Int = 0
        var bin_threshold: Int = Int(maf_threshold * 10.0)
        for i in range(bin_threshold + 1):
            if i < len(self.counts):
                count += self.counts[i]
        return count

    fn common_variant_count(self, maf_threshold: Float64) -> Int:
        """
        统计常见变异数 (MAF高于阈值)。

        Args:
            maf_threshold: MAF阈值。

        Returns:
            常见变异数。
        """
        return self.total - self.rare_variant_count(maf_threshold)

    fn __str__(self) -> String:
        """返回分布报告。"""
        var result: String = "=== AF Distribution ===\n"
        result += "Total: " + str(self.total) + "\n\n"
        for i in range(10):
            var low: String = _format_float(self.bins[i], 1)
            var high: String = _format_float(self.bins[i+1], 1)
            var count: Int = self.counts[i]
            var bar: String = _make_bar(count, self.total)
            result += low + "-" + high + ": " + str(count)
            result += " " + bar + "\n"
        return result


# ============================================================================
# 辅助函数
# ============================================================================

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
    """解析整数（支持负号）。"""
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
        int_val = 0
    var whole: Int = Int(Float64(int_val) / multiplier)
    var frac: Int = int_val - Int(Float64(whole) * multiplier)
    var frac_str: String = str(frac)
    while len(frac_str) < decimals:
        frac_str = "0" + frac_str
    return str(whole) + "." + frac_str

fn _format_pct(val: Float64) -> String:
    """格式化百分比。"""
    var pct: Int = Int(val * 100.0)
    if pct < 0:
        pct = 0
    return str(pct) + "%"

fn _make_bar(count: Int, total: Int) -> String:
    """生成简易柱状图（宽度自适应）。"""
    return _make_bar_with_width(count, total, 30)

fn _make_bar_with_width(count: Int, total: Int, bar_width: Int) -> String:
    """生成指定宽度的简易柱状图。"""
    if total == 0 or bar_width <= 0:
        return ""
    var bar_len: Int = Int(Float64(count) / Float64(total) * Float64(bar_width))
    if bar_len < 0:
        bar_len = 0
    if bar_len > bar_width:
        bar_len = bar_width
    var bar: String = ""
    for i in range(bar_len):
        bar += "#"
    return bar
