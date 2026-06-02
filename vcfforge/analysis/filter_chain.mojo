"""
VCFForge 过滤链管道模块

提供可组合的过滤链管理功能。
支持多过滤器串联、AND/OR逻辑组合和过滤统计报告。
"""

from collections import List, Dict


# ============================================================================
# 过滤步骤记录
# ============================================================================

struct FilterStep:
    """
    过滤链中的单个步骤。

    Attributes:
        name: 步骤名称。
        description: 步骤描述。
        filter_type: 过滤器类型 (quality/genotype/annotation/region)。
        total_input: 输入变异数。
        total_passed: 通过数。
        total_failed: 失败数。
        pass_rate: 通过率。
    """

    var name: String
    var description: String
    var filter_type: String
    var total_input: Int
    var total_passed: Int
    var total_failed: Int
    var pass_rate: Float64

    fn __init__(inout self, name: String, filter_type: String):
        """初始化过滤步骤。"""
        self.name = name
        self.description = ""
        self.filter_type = filter_type
        self.total_input = 0
        self.total_passed = 0
        self.total_failed = 0
        self.pass_rate = 0.0

    fn record(inout self, passed: Bool) -> None:
        """记录一个过滤结果。"""
        self.total_input += 1
        if passed:
            self.total_passed += 1
        else:
            self.total_failed += 1

    fn finalize(inout self) -> None:
        """计算最终统计。"""
        if self.total_input > 0:
            self.pass_rate = Float64(self.total_passed) / Float64(self.total_input)

    fn __str__(self) -> String:
        """返回步骤摘要。"""
        return (self.name + " [" + self.filter_type + "]: " +
                str(self.total_passed) + "/" + str(self.total_input) +
                " passed (" + _format_pct(self.pass_rate) + ")")


# ============================================================================
# 过滤链
# ============================================================================

struct FilterChain:
    """
    过滤链管道管理器。

    管理多个过滤步骤的执行顺序和组合逻辑。

    Attributes:
        steps: 过滤步骤列表。
        logic: 组合逻辑 (AND/OR)。
        total_variants: 总输入变异数。
        passed_variants: 最终通过数。
        failed_variants: 最终失败数。
    """

    var steps: List[FilterStep]
    var logic: String
    var total_variants: Int
    var passed_variants: Int
    var failed_variants: Int

    fn __init__(inout self):
        """初始化过滤链（默认AND逻辑）。"""
        self.steps = List[FilterStep]()
        self.logic = "AND"
        self.total_variants = 0
        self.passed_variants = 0
        self.failed_variants = 0

    fn set_logic(inout self, logic: String) -> None:
        """
        设置组合逻辑。

        Args:
            logic: "AND"（所有必须通过）或 "OR"（任一通过即可）。
        """
        self.logic = logic

    fn add_step(inout self, name: String, filter_type: String,
                description: String) -> Int:
        """
        添加过滤步骤。

        Args:
            name: 步骤名称。
            filter_type: 过滤器类型。
            description: 步骤描述。

        Returns:
            步骤索引。
        """
        var step = FilterStep(name, filter_type)
        step.description = description
        var idx: Int = len(self.steps)
        self.steps.append(step)
        return idx

    fn apply_quality_filter(inout self, step_idx: Int, qual: Float64,
                           min_qual: Float64) -> Bool:
        """
        应用质量过滤器步骤。

        Args:
            step_idx: 步骤索引。
            qual: QUAL值。
            min_qual: 最低质量阈值。

        Returns:
            True 如果通过。
        """
        var passed: Bool = qual >= min_qual
        if step_idx < len(self.steps):
            self.steps[step_idx].record(passed)
        return passed

    fn apply_depth_filter(inout self, step_idx: Int, depth: Int,
                         min_depth: Int, max_depth: Int) -> Bool:
        """
        应用深度过滤器步骤。

        Args:
            step_idx: 步骤索引。
            depth: DP值。
            min_depth: 最低深度。
            max_depth: 最高深度。

        Returns:
            True 如果通过。
        """
        var passed: Bool = depth >= min_depth and depth <= max_depth
        if step_idx < len(self.steps):
            self.steps[step_idx].record(passed)
        return passed

    fn apply_af_filter(inout self, step_idx: Int, af: Float64,
                      min_af: Float64, max_af: Float64) -> Bool:
        """
        应用AF过滤器步骤。

        Args:
            step_idx: 步骤索引。
            af: 等位基因频率。
            min_af: 最低AF。
            max_af: 最高AF。

        Returns:
            True 如果通过。
        """
        var passed: Bool = af >= min_af and af <= max_af
        if step_idx < len(self.steps):
            self.steps[step_idx].record(passed)
        return passed

    fn apply_genotype_filter(inout self, step_idx: Int, gt_str: String,
                            skip_missing: Bool) -> Bool:
        """
        应用基因型过滤器步骤。

        Args:
            step_idx: 步骤索引。
            gt_str: 基因型字符串。
            skip_missing: 是否跳过缺失基因型。

        Returns:
            True 如果通过。
        """
        var passed: Bool = True
        if skip_missing and (gt_str == "./." or gt_str == "."):
            passed = False
        if step_idx < len(self.steps):
            self.steps[step_idx].record(passed)
        return passed

    fn apply_filter_filter(inout self, step_idx: Int, filter_str: String) -> Bool:
        """
        应用FILTER字段过滤步骤。

        Args:
            step_idx: 步骤索引。
            filter_str: FILTER字段值。

        Returns:
            True 如果FILTER为PASS或.。
        """
        var passed: Bool = filter_str == "PASS" or filter_str == "."
        if step_idx < len(self.steps):
            self.steps[step_idx].record(passed)
        return passed

    fn evaluate_variant(inout self, step_results: List[Bool]) -> Bool:
        """
        根据组合逻辑评估变异的最终过滤结果。

        Args:
            step_results: 各步骤的过滤结果列表。

        Returns:
            True 如果变异通过过滤链。
        """
        self.total_variants += 1

        if len(step_results) == 0:
            self.passed_variants += 1
            return True

        var final_pass: Bool = False

        if self.logic == "AND":
            final_pass = True
            for i in range(len(step_results)):
                if not step_results[i]:
                    final_pass = False
                    break
        elif self.logic == "OR":
            final_pass = False
            for i in range(len(step_results)):
                if step_results[i]:
                    final_pass = True
                    break

        if final_pass:
            self.passed_variants += 1
        else:
            self.failed_variants += 1

        return final_pass

    fn finalize(inout self) -> None:
        """完成所有统计计算。"""
        for i in range(len(self.steps)):
            self.steps[i].finalize()

    fn num_steps(self) -> Int:
        """返回步骤数量。"""
        return len(self.steps)

    fn overall_pass_rate(self) -> Float64:
        """计算总通过率。"""
        if self.total_variants == 0:
            return 0.0
        return Float64(self.passed_variants) / Float64(self.total_variants)

    fn generate_filter_string(self) -> String:
        """
        生成用于VCF FILTER字段的过滤标记字符串。

        Returns:
            过滤标记字符串。
        """
        var markers: String = ""
        for i in range(len(self.steps)):
            if self.steps[i].total_failed > 0:
                if len(markers) > 0:
                    markers += ";"
                markers += self.steps[i].name
        if len(markers) == 0:
            return "PASS"
        return markers

    fn summary(self) -> String:
        """返回过滤链完整报告。"""
        var result: String = "=== Filter Chain Report ===\n"
        result += "Logic: " + self.logic + "\n"
        result += "Steps: " + str(len(self.steps)) + "\n\n"

        for i in range(len(self.steps)):
            result += "Step " + str(i + 1) + ": " + str(self.steps[i]) + "\n"

        result += "\n--- Overall ---\n"
        result += "Total variants:    " + str(self.total_variants) + "\n"
        result += "Passed:            " + str(self.passed_variants) + "\n"
        result += "Failed:            " + str(self.failed_variants) + "\n"
        result += "Pass rate:         " + _format_pct(self.overall_pass_rate()) + "\n"
        return result

    @staticmethod
    fn create_standard_pipeline() -> FilterChain:
        """
        创建标准过滤流水线。

        包含: QUAL > 30, DP >= 10, PASS filter。

        Returns:
            预配置的FilterChain。
        """
        var chain = FilterChain()
        chain.set_logic("AND")
        chain.add_step("LowQual", "quality", "QUAL >= 30")
        chain.add_step("LowDP", "quality", "DP >= 10 and DP <= 500")
        chain.add_step("FilterFail", "quality", "FILTER == PASS")
        return chain

    @staticmethod
    fn create_strict_pipeline() -> FilterChain:
        """
        创建严格过滤流水线。

        Returns:
            严格配置的FilterChain。
        """
        var chain = FilterChain()
        chain.set_logic("AND")
        chain.add_step("LowQual", "quality", "QUAL >= 50")
        chain.add_step("LowDP", "quality", "DP >= 20 and DP <= 300")
        chain.add_step("FilterFail", "quality", "FILTER == PASS")
        chain.add_step("LowMQ", "quality", "MQ >= 50")
        return chain

    @staticmethod
    fn create_relaxed_pipeline() -> FilterChain:
        """
        创建宽松过滤流水线。

        Returns:
            宽松配置的FilterChain。
        """
        var chain = FilterChain()
        chain.set_logic("AND")
        chain.add_step("LowQual", "quality", "QUAL >= 10")
        chain.add_step("LowDP", "quality", "DP >= 5")
        return chain


# ============================================================================
# 过滤配置解析
# ============================================================================

struct FilterConfig:
    """
    过滤配置参数。

    Attributes:
        min_qual: 最低QUAL分数。
        min_depth: 最低深度。
        max_depth: 最高深度。
        min_gq: 最低GQ。
        min_mq: 最低MQ。
        min_af: 最低AF。
        max_missing_rate: 最大缺失率。
        require_pass_filter: 要求FILTER为PASS。
    """

    var min_qual: Float64
    var min_depth: Int
    var max_depth: Int
    var min_gq: Int
    var min_mq: Float64
    var min_af: Float64
    var max_missing_rate: Float64
    var require_pass_filter: Bool

    fn __init__(inout self):
        """使用默认值初始化。"""
        self.min_qual = 30.0
        self.min_depth = 10
        self.max_depth = 500
        self.min_gq = 20
        self.min_mq = 40.0
        self.min_af = 0.0
        self.max_missing_rate = 0.1
        self.require_pass_filter = True

    fn to_chain(self) -> FilterChain:
        """
        将配置转换为过滤链。

        Returns:
            根据配置创建的FilterChain。
        """
        var chain = FilterChain()
        chain.set_logic("AND")

        chain.add_step("LowQual", "quality",
                       "QUAL >= " + _format_float(self.min_qual, 1))
        chain.add_step("LowDP", "quality",
                       "DP >= " + str(self.min_depth) + " and <= " + str(self.max_depth))

        if self.require_pass_filter:
            chain.add_step("FilterFail", "quality", "FILTER == PASS")

        return chain

    fn summary(self) -> String:
        """返回配置摘要。"""
        var result: String = "Filter Configuration:\n"
        result += "  min_qual: " + _format_float(self.min_qual, 1) + "\n"
        result += "  min_depth: " + str(self.min_depth) + "\n"
        result += "  max_depth: " + str(self.max_depth) + "\n"
        result += "  min_gq: " + str(self.min_gq) + "\n"
        result += "  min_mq: " + _format_float(self.min_mq, 1) + "\n"
        result += "  min_af: " + _format_float(self.min_af, 3) + "\n"
        result += "  max_missing: " + _format_pct(self.max_missing_rate) + "\n"
        result += "  require_pass: " + str(self.require_pass_filter) + "\n"
        return result


# ============================================================================
# 辅助函数
# ============================================================================

fn _format_float(val: Float64, decimals: Int) -> String:
    """格式化浮点数，尊重decimals参数。"""
    var multiplier: Float64 = 1.0
    for i in range(decimals):
        multiplier *= 10.0
    var scaled: Int = Int(val * multiplier)
    var sign: String = ""
    if scaled < 0:
        sign = "-"
        scaled = -scaled
    var whole: Int = Int(Float64(scaled) / multiplier)
    var frac: Int = scaled - Int(Float64(whole) * multiplier)
    var frac_str: String = str(frac)
    while len(frac_str) < decimals:
        frac_str = "0" + frac_str
    if decimals == 0:
        return sign + str(whole)
    return sign + str(whole) + "." + frac_str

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
