"""
VCFForge 质量过滤模块

提供基于质量指标的VCF变异过滤器。
包括QUAL分数、测序深度(DP)、基因型质量(GQ)和比对质量(MQ)过滤。
"""

from collections import List, Dict


# ============================================================================
# 过滤结果结构体
# ============================================================================

struct FilterResult:
    """
    单个过滤器的结果。

    Attributes:
        filter_name: 过滤器名称。
        passed: 是否通过过滤。
        reason: 未通过的原因。
        value: 相关数值 (如QUAL分数)。
        threshold: 使用的阈值。
    """

    var filter_name: String
    var passed: Bool
    var reason: String
    var value: Float64
    var threshold: Float64

    fn __init__(inout self, name: String, passed: Bool):
        """初始化过滤结果。"""
        self.filter_name = name
        self.passed = passed
        self.reason = ""
        self.value = 0.0
        self.threshold = 0.0

    fn __init__(inout self, name: String, passed: Bool, reason: String,
                value: Float64, threshold: Float64):
        """使用完整信息初始化。"""
        self.filter_name = name
        self.passed = passed
        self.reason = reason
        self.value = value
        self.threshold = threshold

    fn __str__(self) -> String:
        """返回结果字符串。"""
        var status: String = "PASS"
        if not self.passed:
            status = "FAIL"
        return self.filter_name + ": " + status

    @staticmethod
    fn pass_result(name: String) -> FilterResult:
        """创建通过的结果。"""
        return FilterResult(name, True)

    @staticmethod
    fn fail_result(name: String, reason: String, value: Float64,
                   threshold: Float64) -> FilterResult:
        """创建失败的结果。"""
        return FilterResult(name, False, reason, value, threshold)


# ============================================================================
# 过滤统计
# ============================================================================

struct FilterStats:
    """
    过滤操作统计信息。

    Attributes:
        filter_name: 过滤器名称。
        total_variants: 总变异数。
        passed_variants: 通过过滤的变异数。
        failed_variants: 未通过的变异数。
        pass_rate: 通过率。
    """

    var filter_name: String
    var total_variants: Int
    var passed_variants: Int
    var failed_variants: Int
    var pass_rate: Float64

    fn __init__(inout self, name: String):
        """初始化统计。"""
        self.filter_name = name
        self.total_variants = 0
        self.passed_variants = 0
        self.failed_variants = 0
        self.pass_rate = 0.0

    fn update(inout self, passed: Bool) -> None:
        """更新统计。"""
        self.total_variants += 1
        if passed:
            self.passed_variants += 1
        else:
            self.failed_variants += 1

    fn finalize(inout self) -> None:
        """计算最终统计值。"""
        if self.total_variants > 0:
            self.pass_rate = Float64(self.passed_variants) / Float64(self.total_variants)

    fn __str__(self) -> String:
        """返回统计摘要。"""
        return (self.filter_name + ": " +
                str(self.passed_variants) + "/" + str(self.total_variants) +
                " passed (" + _format_pct(self.pass_rate) + ")")


# ============================================================================
# QUAL质量过滤器
# ============================================================================

struct QualFilter:
    """
    基于QUAL分数的过滤器。

    过滤质量分数低于阈值的变异。

    Attributes:
        min_qual: 最低质量分数阈值。
        name: 过滤器名称。
        stats: 过滤统计。
    """

    var min_qual: Float64
    var name: String
    var stats: FilterStats

    fn __init__(inout self, min_qual: Float64):
        """
        初始化QUAL过滤器。

        Args:
            min_qual: 最低质量分数阈值 (默认30.0)。
        """
        self.min_qual = min_qual
        self.name = "QualFilter"
        self.stats = FilterStats("QualFilter(min=" + _format_float(min_qual, 1) + ")")

    fn apply(self, qual: Float64) -> FilterResult:
        """
        对单个变异的QUAL值应用过滤。

        Args:
            qual: 变异的QUAL分数。

        Returns:
            FilterResult 结果。
        """
        if qual < 0.0:
            # QUAL为缺失值 (.)
            var result = FilterResult.fail_result(
                self.name, "Missing QUAL value", qual, self.min_qual)
            return result

        if qual >= self.min_qual:
            return FilterResult.pass_result(self.name)

        return FilterResult.fail_result(
            self.name,
            "QUAL " + _format_float(qual, 2) + " < " + _format_float(self.min_qual, 1),
            qual, self.min_qual)

    fn apply_with_stats(inout self, qual: Float64) -> FilterResult:
        """应用过滤并更新统计。"""
        var result: FilterResult = self.apply(qual)
        self.stats.update(result.passed)
        return result

    fn get_stats(self) -> FilterStats:
        """获取过滤统计。"""
        var s = self.stats
        s.finalize()
        return s


# ============================================================================
# 深度过滤器
# ============================================================================

struct DepthFilter:
    """
    基于测序深度(DP)的过滤器。

    同时检查最低和最高深度限制。

    Attributes:
        min_depth: 最低深度阈值。
        max_depth: 最高深度阈值。
        name: 过滤器名称。
        stats: 过滤统计。
    """

    var min_depth: Int
    var max_depth: Int
    var name: String
    var stats: FilterStats

    fn __init__(inout self, min_depth: Int, max_depth: Int):
        """
        初始化深度过滤器。

        Args:
            min_depth: 最低深度 (默认10)。
            max_depth: 最高深度 (默认500)。
        """
        self.min_depth = min_depth
        self.max_depth = max_depth
        self.name = "DepthFilter"
        self.stats = FilterStats(
            "DepthFilter(min=" + str(min_depth) + ",max=" + str(max_depth) + ")")

    fn apply(self, depth: Int) -> FilterResult:
        """
        对深度值应用过滤。

        Args:
            depth: 测序深度值。

        Returns:
            FilterResult 结果。
        """
        if depth < 0:
            return FilterResult.fail_result(
                self.name, "Missing DP value", Float64(depth), Float64(self.min_depth))

        if depth < self.min_depth:
            return FilterResult.fail_result(
                self.name,
                "DP " + str(depth) + " < " + str(self.min_depth),
                Float64(depth), Float64(self.min_depth))

        if depth > self.max_depth:
            return FilterResult.fail_result(
                self.name,
                "DP " + str(depth) + " > " + str(self.max_depth),
                Float64(depth), Float64(self.max_depth))

        return FilterResult.pass_result(self.name)

    fn apply_with_stats(inout self, depth: Int) -> FilterResult:
        """应用过滤并更新统计。"""
        var result: FilterResult = self.apply(depth)
        self.stats.update(result.passed)
        return result

    fn apply_from_info(self, info_map: Dict[String, String]) -> FilterResult:
        """
        从INFO字段字典中提取DP并应用过滤。

        Args:
            info_map: INFO字段键值对。

        Returns:
            FilterResult 结果。
        """
        if not info_map.contains("DP"):
            return FilterResult.fail_result(
                self.name, "DP field not found", -1.0, Float64(self.min_depth))
        var dp: Int = _parse_int(info_map["DP"])
        return self.apply(dp)


# ============================================================================
# 基因型质量过滤器
# ============================================================================

struct GenotypeQualityFilter:
    """
    基于基因型质量(GQ)的过滤器。

    Attributes:
        min_gq: 最低GQ阈值。
        name: 过滤器名称。
        stats: 过滤统计。
    """

    var min_gq: Int
    var name: String
    var stats: FilterStats

    fn __init__(inout self, min_gq: Int):
        """
        初始化GQ过滤器。

        Args:
            min_gq: 最低基因型质量 (默认20)。
        """
        self.min_gq = min_gq
        self.name = "GQFilter"
        self.stats = FilterStats("GQFilter(min=" + str(min_gq) + ")")

    fn apply(self, gq: Int) -> FilterResult:
        """
        对GQ值应用过滤。

        Args:
            gq: 基因型质量值。

        Returns:
            FilterResult 结果。
        """
        if gq < 0:
            return FilterResult.fail_result(
                self.name, "Missing GQ value", Float64(gq), Float64(self.min_gq))

        if gq >= self.min_gq:
            return FilterResult.pass_result(self.name)

        return FilterResult.fail_result(
            self.name,
            "GQ " + str(gq) + " < " + str(self.min_gq),
            Float64(gq), Float64(self.min_gq))

    fn apply_with_stats(inout self, gq: Int) -> FilterResult:
        """应用过滤并更新统计。"""
        var result: FilterResult = self.apply(gq)
        self.stats.update(result.passed)
        return result


# ============================================================================
# 比对质量过滤器
# ============================================================================

struct MappingQualityFilter:
    """
    基于比对质量(MQ)的过滤器。

    Attributes:
        min_mq: 最低MQ阈值。
        name: 过滤器名称。
        stats: 过滤统计。
    """

    var min_mq: Float64
    var name: String
    var stats: FilterStats

    fn __init__(inout self, min_mq: Float64):
        """
        初始化MQ过滤器。

        Args:
            min_mq: 最低比对质量 (默认40.0)。
        """
        self.min_mq = min_mq
        self.name = "MQFilter"
        self.stats = FilterStats("MQFilter(min=" + _format_float(min_mq, 1) + ")")

    fn apply(self, mq: Float64) -> FilterResult:
        """
        对MQ值应用过滤。

        Args:
            mq: 比对质量值。

        Returns:
            FilterResult 结果。
        """
        if mq < 0.0:
            return FilterResult.fail_result(
                self.name, "Missing MQ value", mq, self.min_mq)

        if mq >= self.min_mq:
            return FilterResult.pass_result(self.name)

        return FilterResult.fail_result(
            self.name,
            "MQ " + _format_float(mq, 2) + " < " + _format_float(self.min_mq, 1),
            mq, self.min_mq)

    fn apply_with_stats(inout self, mq: Float64) -> FilterResult:
        """应用过滤并更新统计。"""
        var result: FilterResult = self.apply(mq)
        self.stats.update(result.passed)
        return result

    fn apply_from_info(self, info_map: Dict[String, String]) -> FilterResult:
        """
        从INFO字段字典中提取MQ并应用过滤。

        Args:
            info_map: INFO字段键值对。

        Returns:
            FilterResult 结果。
        """
        if not info_map.contains("MQ"):
            return FilterResult.fail_result(
                self.name, "MQ field not found", -1.0, self.min_mq)
        var mq: Float64 = _parse_float(info_map["MQ"])
        return self.apply(mq)


# ============================================================================
# 组合质量过滤器
# ============================================================================

struct QualityFilterSuite:
    """
    组合质量过滤器套件。

    同时应用多种质量过滤器。

    Attributes:
        qual_filter: QUAL过滤器。
        depth_filter: 深度过滤器。
        gq_filter: GQ过滤器。
        mq_filter: MQ过滤器。
        require_all: 是否要求所有过滤器都通过。
    """

    var qual_filter: QualFilter
    var depth_filter: DepthFilter
    var gq_filter: GenotypeQualityFilter
    var mq_filter: MappingQualityFilter
    var require_all: Bool

    fn __init__(inout self, min_qual: Float64, min_depth: Int, max_depth: Int,
                min_gq: Int, min_mq: Float64):
        """
        初始化组合过滤器。

        Args:
            min_qual: 最低QUAL分数。
            min_depth: 最低深度。
            max_depth: 最高深度。
            min_gq: 最低GQ。
            min_mq: 最低MQ。
        """
        self.qual_filter = QualFilter(min_qual)
        self.depth_filter = DepthFilter(min_depth, max_depth)
        self.gq_filter = GenotypeQualityFilter(min_gq)
        self.mq_filter = MappingQualityFilter(min_mq)
        self.require_all = True

    fn apply_all(self, qual: Float64, depth: Int, gq: Int,
                 mq: Float64) -> List[FilterResult]:
        """
        应用所有过滤器。

        Args:
            qual: QUAL分数。
            depth: 测序深度。
            gq: 基因型质量。
            mq: 比对质量。

        Returns:
            过滤结果列表。
        """
        var results: List[FilterResult] = List[FilterResult]()
        results.append(self.qual_filter.apply_with_stats(qual))
        results.append(self.depth_filter.apply_with_stats(depth))
        results.append(self.gq_filter.apply_with_stats(gq))
        results.append(self.mq_filter.apply_with_stats(mq))
        return results

    fn passes_all(self, qual: Float64, depth: Int, gq: Int,
                  mq: Float64) -> Bool:
        """
        检查是否通过所有过滤器。

        Args:
            qual: QUAL分数。
            depth: 测序深度。
            gq: 基因型质量。
            mq: 比对质量。

        Returns:
            True 如果全部通过。
        """
        var results: List[FilterResult] = self.apply_all(qual, depth, gq, mq)
        if self.require_all:
            for i in range(len(results)):
                if not results[i].passed:
                    return False
            return True
        else:
            for i in range(len(results)):
                if results[i].passed:
                    return True
            return False

    fn summary(self) -> String:
        """返回过滤套件摘要。"""
        var result: String = "=== Quality Filter Suite ===\n"
        result += str(self.qual_filter.get_stats()) + "\n"
        result += str(self.depth_filter.stats) + "\n"
        result += str(self.gq_filter.stats) + "\n"
        result += str(self.mq_filter.stats) + "\n"
        return result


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

fn _parse_float(s: String) -> Float64:
    """解析浮点数。"""
    var int_part: String = ""
    var frac_part: String = ""
    var in_frac: Bool = False
    var negative: Bool = False
    var start: Int = 0
    if len(s) > 0 and s[0:1] == "-":
        negative = True
        start = 1
    for i in range(start, len(s)):
        if s[i:i+1] == ".":
            in_frac = True
        elif in_frac:
            frac_part += s[i:i+1]
        else:
            int_part += s[i:i+1]
    var result: Float64 = 0.0
    if len(int_part) > 0:
        result = Float64(_parse_int(int_part))
    if len(frac_part) > 0:
        var frac_val: Float64 = Float64(_parse_int(frac_part))
        var divisor: Float64 = 1.0
        for i in range(len(frac_part)):
            divisor *= 10.0
        result += frac_val / divisor
    if negative:
        result = -result
    return result

fn _format_float(val: Float64, decimals: Int) -> String:
    """格式化浮点数。"""
    var int_val: Int = Int(val * 100.0)
    if int_val < 0:
        int_val = -int_val
    var whole: Int = int_val / 100
    var frac: Int = int_val - whole * 100
    var frac_str: String = str(frac)
    if frac < 10:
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
