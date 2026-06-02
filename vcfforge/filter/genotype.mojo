"""
VCFForge 基因型过滤模块

提供基于基因型的VCF变异过滤器。
包括基因型类型过滤、样本缺失率过滤和等位基因平衡度过滤。
"""

from collections import List, Dict


# ============================================================================
# 基因型分类
# ============================================================================

struct GenotypeClass:
    """
    基因型分类结果。

    Attributes:
        is_homozygous_ref: 纯合参考 (0/0)。
        is_heterozygous: 杂合 (0/1)。
        is_homozygous_alt: 纯合变异 (1/1)。
        is_missing: 缺失 (./.)。
        is_multiallelic: 多等位基因。
        ploidy: 倍性。
    """

    var is_homozygous_ref: Bool
    var is_heterozygous: Bool
    var is_homozygous_alt: Bool
    var is_missing: Bool
    var is_multiallelic: Bool
    var ploidy: Int

    fn __init__(inout self):
        """初始化。"""
        self.is_homozygous_ref = False
        self.is_heterozygous = False
        self.is_homozygous_alt = False
        self.is_missing = True
        self.is_multiallelic = False
        self.ploidy = 0

    fn __str__(self) -> String:
        """返回分类名称。"""
        if self.is_missing:
            return "MISSING"
        if self.is_homozygous_ref:
            return "HOM_REF"
        if self.is_heterozygous:
            return "HET"
        if self.is_homozygous_alt:
            return "HOM_ALT"
        return "OTHER"


# ============================================================================
# 基因型解析器
# ============================================================================

struct GenotypeParser:
    """
    基因型字符串解析工具。

    解析VCF中的GT字段。
    """

    fn __init__(inout self):
        """初始化。"""
        pass

    @staticmethod
    fn classify(gt_str: String) -> GenotypeClass:
        """
        分类基因型字符串。

        Args:
            gt_str: 基因型字符串 (如 '0/1', '1|1', './.')。

        Returns:
            GenotypeClass 分类结果。
        """
        var result = GenotypeClass()

        if gt_str == "./." or gt_str == ".|." or gt_str == ".":
            result.is_missing = True
            return result

        result.is_missing = False

        # 解析等位基因
        var alleles: List[Int] = List[Int]()
        var phased: Bool = False
        var current: String = ""

        for i in range(len(gt_str)):
            var ch: String = gt_str[i:i+1]
            if ch == "/" or ch == "|":
                if ch == "|":
                    phased = True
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

        result.ploidy = len(alleles)

        # 检查缺失
        var has_missing: Bool = False
        for i in range(len(alleles)):
            if alleles[i] < 0:
                has_missing = True
                break
        if has_missing:
            result.is_missing = True
            return result

        # 判断类型
        if len(alleles) == 0:
            result.is_missing = True
            return result

        var all_ref: Bool = True
        var all_same_alt: Bool = True
        var first_allele: Int = alleles[0]
        var has_alt: Bool = False
        var has_ref: Bool = False
        var max_allele: Int = 0

        for i in range(len(alleles)):
            if alleles[i] == 0:
                has_ref = True
            else:
                has_alt = True
                all_ref = False

            if alleles[i] != first_allele:
                all_same_alt = False

            if alleles[i] > max_allele:
                max_allele = alleles[i]

        # 检查多等位基因（等位基因索引 > 1）
        if max_allele > 1:
            result.is_multiallelic = True

        if all_ref:
            result.is_homozygous_ref = True
        elif all_same_alt and not has_ref:
            result.is_homozygous_alt = True
        elif has_ref and has_alt:
            result.is_heterozygous = True
        else:
            result.is_multiallelic = True

        return result

    @staticmethod
    fn has_alt_allele(gt_str: String) -> Bool:
        """
        检查基因型是否包含ALT等位基因。

        Args:
            gt_str: 基因型字符串。

        Returns:
            True 如果包含ALT。
        """
        var cls: GenotypeClass = GenotypeParser.classify(gt_str)
        if cls.is_missing:
            return False
        return cls.is_heterozygous or cls.is_homozygous_alt or cls.is_multiallelic

    @staticmethod
    fn allele_count(gt_str: String) -> Int:
        """
        计算ALT等位基因数。

        Args:
            gt_str: 基因型字符串。

        Returns:
            ALT等位基因数 (0, 1, 2, ...)。
        """
        var alleles: List[Int] = _parse_alleles(gt_str)
        var count: Int = 0
        for i in range(len(alleles)):
            if alleles[i] > 0:
                count += 1
        return count


# ============================================================================
# 基因型过滤器
# ============================================================================

struct GenotypeFilter:
    """
    基于基因型类型的过滤器。

    可以过滤保留或排除特定基因型类型。

    Attributes:
        keep_hom_ref: 保留纯合参考。
        keep_het: 保留杂合。
        keep_hom_alt: 保留纯合变异。
        skip_missing: 跳过缺失基因型。
        name: 过滤器名称。
        stats_passed: 通过计数。
        stats_failed: 失败计数。
    """

    var keep_hom_ref: Bool
    var keep_het: Bool
    var keep_hom_alt: Bool
    var skip_missing: Bool
    var name: String
    var stats_passed: Int
    var stats_failed: Int

    fn __init__(inout self):
        """初始化默认过滤器（保留所有非缺失基因型）。"""
        self.keep_hom_ref = True
        self.keep_het = True
        self.keep_hom_alt = True
        self.skip_missing = True
        self.name = "GenotypeFilter"
        self.stats_passed = 0
        self.stats_failed = 0

    fn set_keep_only_variant(inout self) -> None:
        """设置为只保留含变异的基因型。"""
        self.keep_hom_ref = False
        self.keep_het = True
        self.keep_hom_alt = True

    fn set_keep_only_het(inout self) -> None:
        """设置为只保留杂合。"""
        self.keep_hom_ref = False
        self.keep_het = True
        self.keep_hom_alt = False

    fn set_keep_only_hom(inout self) -> None:
        """设置为只保留纯合。"""
        self.keep_hom_ref = False
        self.keep_het = False
        self.keep_hom_alt = True

    fn apply(self, gt_str: String) -> Bool:
        """
        对基因型应用过滤。

        Args:
            gt_str: 基因型字符串。

        Returns:
            True 如果通过过滤。
        """
        var cls: GenotypeClass = GenotypeParser.classify(gt_str)

        if cls.is_missing:
            var result: Bool = not self.skip_missing
            self._update_stats(result)
            return result

        if cls.is_homozygous_ref:
            var result: Bool = self.keep_hom_ref
            self._update_stats(result)
            return result

        if cls.is_heterozygous:
            var result: Bool = self.keep_het
            self._update_stats(result)
            return result

        if cls.is_homozygous_alt:
            var result: Bool = self.keep_hom_alt
            self._update_stats(result)
            return result

        self._update_stats(True)
        return True

    fn _update_stats(inout self, passed: Bool) -> None:
        """更新统计。"""
        if passed:
            self.stats_passed += 1
        else:
            self.stats_failed += 1

    fn total(self) -> Int:
        """返回总处理数。"""
        return self.stats_passed + self.stats_failed

    fn pass_rate(self) -> Float64:
        """返回通过率。"""
        var total: Int = self.total()
        if total == 0:
            return 0.0
        return Float64(self.stats_passed) / Float64(total)

    fn summary(self) -> String:
        """返回摘要。"""
        return (self.name + ": " + str(self.stats_passed) + "/" +
                str(self.total()) + " passed")


# ============================================================================
# 样本缺失率过滤器
# ============================================================================

struct SampleFilter:
    """
    基于样本缺失率的过滤器。

    过滤缺失率过高的位点。

    Attributes:
        max_missing_rate: 最大允许缺失率 (0.0-1.0)。
        name: 过滤器名称。
        stats_passed: 通过计数。
        stats_failed: 失败计数。
    """

    var max_missing_rate: Float64
    var name: String
    var stats_passed: Int
    var stats_failed: Int

    fn __init__(inout self, max_missing_rate: Float64):
        """
        初始化样本缺失率过滤器。

        Args:
            max_missing_rate: 最大缺失率 (默认0.1)。
        """
        self.max_missing_rate = max_missing_rate
        self.name = "SampleFilter"
        self.stats_passed = 0
        self.stats_failed = 0

    fn apply(self, genotypes: List[String]) -> Bool:
        """
        对一组样本基因型应用缺失率过滤。

        Args:
            genotypes: 各样本的基因型字符串列表。

        Returns:
            True 如果缺失率在阈值内。
        """
        if len(genotypes) == 0:
            self.stats_passed += 1
            return True

        var missing_count: Int = 0
        for i in range(len(genotypes)):
            var cls: GenotypeClass = GenotypeParser.classify(genotypes[i])
            if cls.is_missing:
                missing_count += 1

        var missing_rate: Float64 = Float64(missing_count) / Float64(len(genotypes))

        if missing_rate <= self.max_missing_rate:
            self.stats_passed += 1
            return True

        self.stats_failed += 1
        return False

    fn count_non_missing(self, genotypes: List[String]) -> Int:
        """
        统计非缺失基因型数量。

        Args:
            genotypes: 基因型列表。

        Returns:
            非缺失数量。
        """
        var count: Int = 0
        for i in range(len(genotypes)):
            var cls: GenotypeClass = GenotypeParser.classify(genotypes[i])
            if not cls.is_missing:
                count += 1
        return count

    fn summary(self) -> String:
        """返回摘要。"""
        var total: Int = self.stats_passed + self.stats_failed
        return (self.name + ": " + str(self.stats_passed) + "/" +
                str(total) + " passed (max_missing=" +
                _format_pct(self.max_missing_rate) + ")")


# ============================================================================
# 等位基因平衡度过滤器
# ============================================================================

struct AlleleBalanceFilter:
    """
    等位基因平衡度过滤器。

    针对杂合基因型，检查ALT等位基因的比例。

    Attributes:
        min_ab: 最低等位基因平衡度。
        max_ab: 最高等位基因平衡度。
        name: 过滤器名称。
        stats_passed: 通过计数。
        stats_failed: 失败计数。
        stats_skipped: 跳过计数。
    """

    var min_ab: Float64
    var max_ab: Float64
    var name: String
    var stats_passed: Int
    var stats_failed: Int
    var stats_skipped: Int

    fn __init__(inout self, min_ab: Float64, max_ab: Float64):
        """
        初始化等位基因平衡度过滤器。

        Args:
            min_ab: 最低平衡度 (默认0.25)。
            max_ab: 最高平衡度 (默认0.75)。
        """
        self.min_ab = min_ab
        self.max_ab = max_ab
        self.name = "AlleleBalanceFilter"
        self.stats_passed = 0
        self.stats_failed = 0
        self.stats_skipped = 0

    fn apply(self, gt_str: String, ref_depth: Int, alt_depth: Int) -> Bool:
        """
        对基因型的等位基因平衡度应用过滤。

        Args:
            gt_str: 基因型字符串。
            ref_depth: 参考等位基因深度。
            alt_depth: ALT等位基因深度。

        Returns:
            True 如果平衡度在范围内或非杂合（跳过）。
        """
        var cls: GenotypeClass = GenotypeParser.classify(gt_str)

        # 仅对杂合基因型检查
        if not cls.is_heterozygous:
            self.stats_skipped += 1
            return True

        var total_depth: Int = ref_depth + alt_depth
        if total_depth == 0:
            self.stats_skipped += 1
            return True

        var ab: Float64 = Float64(alt_depth) / Float64(total_depth)

        if ab >= self.min_ab and ab <= self.max_ab:
            self.stats_passed += 1
            return True

        self.stats_failed += 1
        return False

    fn apply_from_ad(self, gt_str: String, ad_str: String) -> Bool:
        """
        从AD字段应用等位基因平衡度过滤。

        Args:
            gt_str: 基因型字符串。
            ad_str: AD字段 (如 "15,12")。

        Returns:
            True 如果通过过滤。
        """
        var parts: List[String] = _split_by_comma(ad_str)
        if len(parts) < 2:
            self.stats_skipped += 1
            return True

        var ref_depth: Int = _parse_int(parts[0])
        var alt_depth: Int = _parse_int(parts[1])
        return self.apply(gt_str, ref_depth, alt_depth)

    fn total_evaluated(self) -> Int:
        """返回评估的总数（不包括跳过的）。"""
        return self.stats_passed + self.stats_failed

    fn summary(self) -> String:
        """返回摘要。"""
        return (self.name + ": " + str(self.stats_passed) + "/" +
                str(self.total_evaluated()) + " evaluated passed, " +
                str(self.stats_skipped) + " skipped (non-het)")


# ============================================================================
# 辅助函数
# ============================================================================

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

fn _parse_alleles(gt_str: String) -> List[Int]:
    """解析基因型中的等位基因索引。"""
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

fn _split_by_comma(text: String) -> List[String]:
    """按逗号拆分。"""
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == ",":
            parts.append(current)
            current = ""
        else:
            current += text[i:i+1]
    parts.append(current)
    return parts

fn _format_pct(val: Float64) -> String:
    """格式化百分比。"""
    var pct: Int = Int(val * 100.0)
    return str(pct) + "%"
