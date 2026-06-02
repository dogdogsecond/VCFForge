"""
VCFForge 样本一致性分析模块

提供样本间变异一致性分析和亲缘关系估计功能。
用于多样本VCF文件的比较分析。
"""

from collections import List, Dict


# ============================================================================
# 样本对比较结果
# ============================================================================

struct PairwiseResult:
    """
    两个样本间的比较结果。

    Attributes:
        sample_a: 样本A名称。
        sample_b: 样本B名称。
        shared_variants: 共享变异数。
        unique_a: 仅样本A有的变异数。
        unique_b: 仅样本B有的变异数。
        total_sites: 总比较位点数。
        concordance_rate: 一致性比率。
        discordance_rate: 不一致比率。
        ibs0: IBS0 (完全不同基因型数)。
        ibs1: IBS1 (共享1个等位基因)。
        ibs2: IBS2 (共享2个等位基因)。
    """

    var sample_a: String
    var sample_b: String
    var shared_variants: Int
    var unique_a: Int
    var unique_b: Int
    var total_sites: Int
    var concordance_rate: Float64
    var discordance_rate: Float64
    var ibs0: Int
    var ibs1: Int
    var ibs2: Int

    fn __init__(inout self, sample_a: String, sample_b: String):
        """初始化比较结果。"""
        self.sample_a = sample_a
        self.sample_b = sample_b
        self.shared_variants = 0
        self.unique_a = 0
        self.unique_b = 0
        self.total_sites = 0
        self.concordance_rate = 0.0
        self.discordance_rate = 0.0
        self.ibs0 = 0
        self.ibs1 = 0
        self.ibs2 = 0

    fn __str__(self) -> String:
        """返回比较摘要。"""
        return (self.sample_a + " vs " + self.sample_b +
                ": concordance=" + _format_pct(self.concordance_rate) +
                " shared=" + str(self.shared_variants))


# ============================================================================
# 一致性分析器
# ============================================================================

struct ConcordanceAnalyzer:
    """
    样本间一致性分析器。

    比较多个样本间的基因型一致性。

    Attributes:
        sample_names: 样本名称列表。
        pairwise_results: 样本对比较结果列表。
        total_variants: 分析的总变异数。
    """

    var sample_names: List[String]
    var pairwise_results: List[PairwiseResult]
    var total_variants: Int

    fn __init__(inout self, sample_names: List[String]):
        """
        初始化一致性分析器。

        Args:
            sample_names: 样本名称列表。
        """
        self.sample_names = sample_names
        self.pairwise_results = List[PairwiseResult]()
        self.total_variants = 0

    fn compare_pair(self, gt_a: String, gt_b: String,
                    inout result: PairwiseResult) -> None:
        """
        比较两个基因型。

        Args:
            gt_a: 样本A的基因型。
            gt_b: 样本B的基因型。
            result: 要更新的比较结果。
        """
        result.total_sites += 1

        var a_has_alt: Bool = _has_alt(gt_a)
        var b_has_alt: Bool = _has_alt(gt_b)
        var a_missing: Bool = _is_missing(gt_a)
        var b_missing: Bool = _is_missing(gt_b)

        if a_missing or b_missing:
            return

        if a_has_alt and b_has_alt:
            result.shared_variants += 1
        elif a_has_alt and not b_has_alt:
            result.unique_a += 1
        elif not a_has_alt and b_has_alt:
            result.unique_b += 1

        # 一致性检查
        if gt_a == gt_b:
            result.ibs2 += 1
        elif _share_allele(gt_a, gt_b):
            result.ibs1 += 1
        else:
            result.ibs0 += 1

    fn analyze_all_pairs(inout self,
                         genotypes_by_variant: List[List[String]]) -> None:
        """
        对所有样本对进行分析。

        Args:
            genotypes_by_variant: 每个变异的各样本基因型列表。
        """
        var n: Int = len(self.sample_names)

        # 初始化样本对结果
        for i in range(n):
            for j in range(i + 1, n):
                self.pairwise_results.append(
                    PairwiseResult(self.sample_names[i], self.sample_names[j]))

        # 分析每个变异
        for v in range(len(genotypes_by_variant)):
            var gts: List[String] = genotypes_by_variant[v]
            self.total_variants += 1

            var pair_idx: Int = 0
            for i in range(n):
                for j in range(i + 1, n):
                    if i < len(gts) and j < len(gts):
                        self.compare_pair(gts[i], gts[j],
                                         self.pairwise_results[pair_idx])
                    pair_idx += 1

        # 计算最终比率
        self._finalize()

    fn _finalize(inout self) -> None:
        """计算最终统计值。"""
        for i in range(len(self.pairwise_results)):
            var r = self.pairwise_results[i]
            var comparable: Int = r.ibs0 + r.ibs1 + r.ibs2
            if comparable > 0:
                r.concordance_rate = Float64(r.ibs2) / Float64(comparable)
                r.discordance_rate = Float64(r.ibs0) / Float64(comparable)
            self.pairwise_results[i] = r

    fn get_pair_result(self, sample_a: String, sample_b: String) -> PairwiseResult:
        """
        获取指定样本对的比较结果。

        Args:
            sample_a: 样本A名称。
            sample_b: 样本B名称。

        Returns:
            PairwiseResult 结果。
        """
        for i in range(len(self.pairwise_results)):
            if ((self.pairwise_results[i].sample_a == sample_a and
                 self.pairwise_results[i].sample_b == sample_b) or
                (self.pairwise_results[i].sample_a == sample_b and
                 self.pairwise_results[i].sample_b == sample_a)):
                return self.pairwise_results[i]
        return PairwiseResult("", "")

    fn relatedness_estimate(self, result: PairwiseResult) -> String:
        """
        基于IBS估计样本亲缘关系。

        Args:
            result: 样本对比较结果。

        Returns:
            亲缘关系描述。
        """
        var total: Int = result.ibs0 + result.ibs1 + result.ibs2
        if total == 0:
            return "unknown"

        var ibs0_rate: Float64 = Float64(result.ibs0) / Float64(total)

        # 粗略估计
        if ibs0_rate < 0.01:
            return "identical/MZ_twin"
        elif ibs0_rate < 0.05:
            return "first_degree"
        elif ibs0_rate < 0.15:
            return "second_degree"
        elif ibs0_rate < 0.30:
            return "third_degree"
        else:
            return "unrelated"

    fn __str__(self) -> String:
        """返回分析摘要。"""
        var result: String = "=== Concordance Analysis ===\n"
        result += "Samples: " + str(len(self.sample_names)) + "\n"
        result += "Variants: " + str(self.total_variants) + "\n"
        result += "Pairs: " + str(len(self.pairwise_results)) + "\n\n"
        for i in range(len(self.pairwise_results)):
            result += str(self.pairwise_results[i]) + "\n"
        return result


# ============================================================================
# 样本共享变异分析
# ============================================================================

struct SharedVariantAnalysis:
    """
    共享变异分析器。

    统计各样本间共享和独有的变异。

    Attributes:
        sample_names: 样本名称列表。
        sample_variant_counts: 各样本的变异计数。
        shared_counts: 各共享级别的计数。
    """

    var sample_names: List[String]
    var sample_variant_counts: List[Int]
    var shared_counts: Dict[String, Int]

    fn __init__(inout self, sample_names: List[String]):
        """初始化分析器。"""
        self.sample_names = sample_names
        self.sample_variant_counts = List[Int]()
        for i in range(len(sample_names)):
            self.sample_variant_counts.append(0)
        self.shared_counts = Dict[String, Int]()
        self.shared_counts["all"] = 0

    fn process_variant(self, genotypes: List[String]) -> None:
        """
        处理一个变异的共享情况。

        Args:
            genotypes: 各样本的基因型列表。
        """
        var carriers: List[Int] = List[Int]()

        for i in range(len(genotypes)):
            if i < len(genotypes) and _has_alt(genotypes[i]) and not _is_missing(genotypes[i]):
                carriers.append(i)
                self.sample_variant_counts[i] = self.sample_variant_counts[i] + 1

        var n_carriers: Int = len(carriers)
        var key: String = str(n_carriers)

        if self.shared_counts.contains(key):
            self.shared_counts[key] = self.shared_counts[key] + 1
        else:
            self.shared_counts[key] = 1

        if n_carriers == len(self.sample_names):
            self.shared_counts["all"] = self.shared_counts["all"] + 1

    fn __str__(self) -> String:
        """返回分析摘要。"""
        var result: String = "=== Shared Variant Analysis ===\n"
        for i in range(len(self.sample_names)):
            result += self.sample_names[i] + ": " + str(self.sample_variant_counts[i]) + " variants\n"
        if self.shared_counts.contains("all"):
            result += "\nShared by all: " + str(self.shared_counts["all"]) + "\n"
        return result


# ============================================================================
# 辅助函数
# ============================================================================

fn _has_alt(gt_str: String) -> Bool:
    """检查基因型是否包含ALT等位基因。"""
    if _is_missing(gt_str):
        return False
    for i in range(len(gt_str)):
        var ch: String = gt_str[i:i+1]
        if ch != "0" and ch != "/" and ch != "|" and ch != ".":
            return True
    return False

fn _is_missing(gt_str: String) -> Bool:
    """检查基因型是否缺失。"""
    return gt_str == "./." or gt_str == "." or gt_str == ".|."

fn _share_allele(gt_a: String, gt_b: String) -> Bool:
    """检查两个基因型是否共享至少一个等位基因。"""
    var alleles_a: List[String] = _extract_alleles(gt_a)
    var alleles_b: List[String] = _extract_alleles(gt_b)

    for i in range(len(alleles_a)):
        for j in range(len(alleles_b)):
            if alleles_a[i] != "." and alleles_a[i] == alleles_b[j]:
                return True
    return False

fn _extract_alleles(gt_str: String) -> List[String]:
    """提取等位基因。"""
    var alleles: List[String] = List[String]()
    var current: String = ""
    for i in range(len(gt_str)):
        var ch: String = gt_str[i:i+1]
        if ch == "/" or ch == "|":
            alleles.append(current)
            current = ""
        else:
            current += ch
    alleles.append(current)
    return alleles

fn _format_pct(val: Float64) -> String:
    """格式化百分比。"""
    var pct: Int = Int(val * 100.0)
    if pct < 0:
        pct = 0
    return str(pct) + "%"
