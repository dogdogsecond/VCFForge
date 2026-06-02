"""
VCFForge Hardy-Weinberg平衡检验模块

提供Hardy-Weinberg平衡的精确检验和卡方检验功能。
用于识别偏离HWE的位点。
"""

from collections import List, Dict


# ============================================================================
# HWE检验结果
# ============================================================================

struct HWEResult:
    """
    Hardy-Weinberg检验结果。

    Attributes:
        chrom: 染色体。
        pos: 位置。
        obs_hom_ref: 观测纯合参考数。
        obs_het: 观测杂合数。
        obs_hom_alt: 观测纯合变异数。
        total: 总基因型数。
        expected_hom_ref: 期望纯合参考数。
        expected_het: 期望杂合数。
        expected_hom_alt: 期望纯合变异数。
        af: 等位基因频率。
        chi_square: 卡方统计量。
        p_value: p值。
        is_significant: 是否显著偏离HWE。
    """

    var chrom: String
    var pos: Int
    var obs_hom_ref: Int
    var obs_het: Int
    var obs_hom_alt: Int
    var total: Int
    var expected_hom_ref: Float64
    var expected_het: Float64
    var expected_hom_alt: Float64
    var af: Float64
    var chi_square: Float64
    var p_value: Float64
    var is_significant: Bool

    fn __init__(inout self):
        """初始化空结果。"""
        self.chrom = ""
        self.pos = 0
        self.obs_hom_ref = 0
        self.obs_het = 0
        self.obs_hom_alt = 0
        self.total = 0
        self.expected_hom_ref = 0.0
        self.expected_het = 0.0
        self.expected_hom_alt = 0.0
        self.af = 0.0
        self.chi_square = 0.0
        self.p_value = 1.0
        self.is_significant = False

    fn __str__(self) -> String:
        """返回结果摘要。"""
        var sig: String = "No"
        if self.is_significant:
            sig = "Yes"
        return (self.chrom + ":" + str(self.pos) +
                " chi2=" + _format_float(self.chi_square, 3) +
                " p=" + _format_scientific(self.p_value) +
                " sig=" + sig)


# ============================================================================
# Hardy-Weinberg检验器
# ============================================================================

struct HardyWeinbergTest:
    """
    Hardy-Weinberg平衡检验器。

    支持精确检验和卡方检验。

    Attributes:
        significance_level: 显著性水平 (默认0.001)。
        use_exact_test: 是否使用精确检验 (适用于小样本)。
        min_sample_size: 最小样本量 (低于此值使用精确检验)。
        total_tests: 总检验数。
        significant_count: 显著偏离数。
    """

    var significance_level: Float64
    var use_exact_test: Bool
    var min_sample_size: Int
    var total_tests: Int
    var significant_count: Int

    fn __init__(inout self, alpha: Float64):
        """
        初始化HWE检验器。

        Args:
            alpha: 显著性水平 (默认0.001)。
        """
        self.significance_level = alpha
        self.use_exact_test = False
        self.min_sample_size = 50
        self.total_tests = 0
        self.significant_count = 0

    fn test(self, chrom: String, pos: Int, hom_ref: Int, het: Int,
            hom_alt: Int) -> HWEResult:
        """
        执行HWE检验。

        Args:
            chrom: 染色体。
            pos: 位置。
            hom_ref: 观测纯合参考数。
            het: 观测杂合数。
            hom_alt: 观测纯合变异数。

        Returns:
            HWEResult 检验结果。
        """
        self.total_tests += 1
        var result = HWEResult()
        result.chrom = chrom
        result.pos = pos
        result.obs_hom_ref = hom_ref
        result.obs_het = het
        result.obs_hom_alt = hom_alt
        result.total = hom_ref + het + hom_alt

        if result.total == 0:
            return result

        # 计算等位基因频率
        var total_alleles: Int = result.total * 2
        var ref_alleles: Int = hom_ref * 2 + het
        var alt_alleles: Int = hom_alt * 2 + het

        var p: Float64 = Float64(ref_alleles) / Float64(total_alleles)
        var q: Float64 = Float64(alt_alleles) / Float64(total_alleles)
        result.af = q

        # 计算期望值
        var n: Float64 = Float64(result.total)
        result.expected_hom_ref = n * p * p
        result.expected_het = n * 2.0 * p * q
        result.expected_hom_alt = n * q * q

        # 选择检验方法
        if self.use_exact_test or result.total < self.min_sample_size:
            result.p_value = self._exact_test(hom_ref, het, hom_alt)
        else:
            result.chi_square = self._chi_square_test(
                hom_ref, het, hom_alt,
                result.expected_hom_ref, result.expected_het,
                result.expected_hom_alt)
            result.p_value = self._chi_square_to_pvalue(result.chi_square)

        result.is_significant = result.p_value < self.significance_level

        if result.is_significant:
            self.significant_count += 1

        return result

    fn test_from_genotypes(self, chrom: String, pos: Int,
                           genotypes: List[String]) -> HWEResult:
        """
        从基因型列表执行HWE检验。

        Args:
            chrom: 染色体。
            pos: 位置。
            genotypes: 基因型字符串列表。

        Returns:
            HWEResult 检验结果。
        """
        var hom_ref: Int = 0
        var het: Int = 0
        var hom_alt: Int = 0

        for i in range(len(genotypes)):
            var gt: String = genotypes[i]
            if gt == "./." or gt == "." or gt == ".|.":
                continue

            var alleles: List[Int] = _parse_alleles(gt)
            if len(alleles) < 2:
                continue

            var has_ref: Bool = False
            var has_alt: Bool = False
            var all_ref: Bool = True
            var all_same: Bool = True
            var first: Int = alleles[0]

            for j in range(len(alleles)):
                if alleles[j] == 0:
                    has_ref = True
                else:
                    has_alt = True
                    all_ref = False
                if alleles[j] != first:
                    all_same = False

            if all_ref:
                hom_ref += 1
            elif has_ref and has_alt:
                het += 1
            elif all_same and has_alt:
                hom_alt += 1

        return self.test(chrom, pos, hom_ref, het, hom_alt)

    fn _chi_square_test(self, obs_ref: Int, obs_het: Int, obs_alt: Int,
                        exp_ref: Float64, exp_het: Float64,
                        exp_alt: Float64) -> Float64:
        """
        执行卡方检验。

        Args:
            obs_ref, obs_het, obs_alt: 观测值。
            exp_ref, exp_het, exp_alt: 期望值。

        Returns:
            卡方统计量。
        """
        var chi2: Float64 = 0.0

        if exp_ref > 0.0:
            var diff: Float64 = Float64(obs_ref) - exp_ref
            chi2 += diff * diff / exp_ref

        if exp_het > 0.0:
            var diff: Float64 = Float64(obs_het) - exp_het
            chi2 += diff * diff / exp_het

        if exp_alt > 0.0:
            var diff: Float64 = Float64(obs_alt) - exp_alt
            chi2 += diff * diff / exp_alt

        return chi2

    fn _exact_test(self, hom_ref: Int, het: Int, hom_alt: Int) -> Float64:
        """
        Hardy-Weinberg精确检验。

        使用Wigginton等(2005)的方法，基于精确概率计算。

        Args:
            hom_ref: 纯合参考数。
            het: 杂合数。
            hom_alt: 纯合变异数。

        Returns:
            p值。
        """
        var n: Int = hom_ref + het + hom_alt
        if n == 0:
            return 1.0

        var n_ref: Int = hom_ref * 2 + het
        var n_alt: Int = hom_alt * 2 + het
        var total_alleles: Int = n_ref + n_alt

        if total_alleles == 0:
            return 1.0

        # 计算在HWE下观测到该杂合数或更极端情况的概率
        # 使用对数阶乘避免大数溢出
        var obs_het: Int = het

        # 计算精确概率
        var p_value: Float64 = 0.0
        var prob_obs: Float64 = _hw_probability(n, n_ref, n_alt, obs_het)

        # 累加所有概率 <= prob_obs 的情况
        var min_het: Int = 0
        if n_ref + n_alt > 2 * n:
            min_het = n_ref + n_alt - 2 * n
        # min_het必须与n_ref同奇偶
        if (n_ref % 2) != (min_het % 2):
            min_het += 1

        var max_het: Int = n_ref
        if n_alt < max_het:
            max_het = n_alt

        var h: Int = min_het
        while h <= max_het:
            var prob_h: Float64 = _hw_probability(n, n_ref, n_alt, h)
            if prob_h <= prob_obs + 1e-12:
                p_value += prob_h
            h += 2

        if p_value > 1.0:
            p_value = 1.0
        if p_value < 0.0:
            p_value = 0.0

        return p_value

    fn _chi_square_to_pvalue(self, chi2: Float64) -> Float64:
        """
        将卡方值转换为p值（自由度=1）。

        使用不完全伽马函数的近似，精度优于正态近似。

        Args:
            chi2: 卡方统计量。

        Returns:
            近似的p值。
        """
        if chi2 <= 0.0:
            return 1.0

        # 对于 df=1: p = 2 * (1 - Phi(sqrt(chi2)))
        # 使用互补误差函数 erfc(x) = 2 * (1 - Phi(x*sqrt(2)))
        # 所以 p = erfc(sqrt(chi2/2))
        var z: Float64 = _sqrt(chi2 / 2.0)
        var pvalue: Float64 = _erfc(z)

        if pvalue > 1.0:
            pvalue = 1.0
        if pvalue < 0.0001:
            pvalue = 0.0001

        return pvalue

    fn deviation_rate(self) -> Float64:
        """返回偏离HWE的比率。"""
        if self.total_tests == 0:
            return 0.0
        return Float64(self.significant_count) / Float64(self.total_tests)

    fn __str__(self) -> String:
        """返回检验摘要。"""
        var result: String = "=== Hardy-Weinberg Test Summary ===\n"
        result += "Total tests:       " + str(self.total_tests) + "\n"
        result += "Significant:       " + str(self.significant_count) + "\n"
        result += "Alpha:             " + _format_float(self.significance_level, 4) + "\n"
        result += "Deviation rate:    " + _format_pct(self.deviation_rate()) + "\n"
        return result


# ============================================================================
# HWE批量检验
# ============================================================================

struct HWEScreen:
    """
    HWE批量筛选器。

    对大量位点进行HWE检验并标记偏离位点。

    Attributes:
        alpha: 显著性水平。
        tester: HWE检验器。
        results: 检验结果列表。
    """

    var alpha: Float64
    var tester: HardyWeinbergTest
    var results: List[HWEResult]

    fn __init__(inout self, alpha: Float64):
        """初始化批量筛选器。"""
        self.alpha = alpha
        self.tester = HardyWeinbergTest(alpha)
        self.results = List[HWEResult]()

    fn add_variant(self, chrom: String, pos: Int, hom_ref: Int, het: Int,
                   hom_alt: Int) -> HWEResult:
        """
        添加并检验一个变异。

        Args:
            chrom: 染色体。
            pos: 位置。
            hom_ref: 纯合参考数。
            het: 杂合数。
            hom_alt: 纯合变异数。

        Returns:
            检验结果。
        """
        var result: HWEResult = self.tester.test(chrom, pos, hom_ref, het, hom_alt)
        self.results.append(result)
        return result

    fn get_significant(self) -> List[HWEResult]:
        """获取所有显著偏离HWE的位点。"""
        var sig: List[HWEResult] = List[HWEResult]()
        for i in range(len(self.results)):
            if self.results[i].is_significant:
                sig.append(self.results[i])
        return sig

    fn num_tested(self) -> Int:
        """返回检验总数。"""
        return len(self.results)

    fn num_significant(self) -> Int:
        """返回显著偏离数。"""
        return self.tester.significant_count

    fn __str__(self) -> String:
        """返回筛选摘要。"""
        var result: String = "=== HWE Screen ===\n"
        result += "Tested: " + str(len(self.results)) + "\n"
        result += "Significant: " + str(self.tester.significant_count) + "\n"
        return result


# ============================================================================
# 数学辅助函数
# ============================================================================

fn _sqrt(x: Float64) -> Float64:
    """计算平方根（牛顿法）。"""
    if x <= 0.0:
        return 0.0
    var guess: Float64 = x
    for i in range(20):
        guess = (guess + x / guess) / 2.0
    return guess

fn _exp(x: Float64) -> Float64:
    """计算指数函数 e^x（泰勒级数近似）。"""
    var result: Float64 = 1.0
    var term: Float64 = 1.0
    for i in range(1, 30):
        term *= x / Float64(i)
        result += term
        if term < 0.0001 and term > -0.0001:
            break
    return result

fn _erfc(x: Float64) -> Float64:
    """
    互补误差函数 erfc(x) = 1 - erf(x)。
    使用Abramowitz and Stegun近似，精度约1e-7。
    """
    if x < 0.0:
        return 2.0 - _erfc(-x)
    if x > 6.0:
        return 0.0

    # Abramowitz and Stegun 7.1.26
    var p: Float64 = 0.3275911
    var a1: Float64 = 0.254829592
    var a2: Float64 = -0.284496736
    var a3: Float64 = 1.421413741
    var a4: Float64 = -1.453152027
    var a5: Float64 = 1.061405429

    var t: Float64 = 1.0 / (1.0 + p * x)
    var t2: Float64 = t * t
    var t3: Float64 = t2 * t
    var t4: Float64 = t3 * t
    var t5: Float64 = t4 * t

    var poly: Float64 = a1 * t + a2 * t2 + a3 * t3 + a4 * t4 + a5 * t5
    var result: Float64 = poly * _exp(-x * x)
    return result

fn _hw_probability(n: Int, n_ref: Int, n_alt: Int, het: Int) -> Float64:
    """
    计算在HWE假设下，给定等位基因计数时，观测到指定杂合子数量的概率。
    使用对数阶乘避免溢出。
    """
    var hom_ref: Int = (n_ref - het) / 2
    var hom_alt: Int = (n_alt - het) / 2

    if hom_ref < 0 or hom_alt < 0:
        return 0.0

    # P(het | n, n_ref, n_alt) = 
    #   C(n, hom_ref, het, hom_alt) * 2^het / C(2n, n_ref)
    # 使用对数空间计算
    var log_num: Float64 = _log_factorial(n) - _log_factorial(hom_ref) - _log_factorial(het) - _log_factorial(hom_alt)
    log_num += Float64(het) * 0.693147180559945  # het * ln(2)
    var log_den: Float64 = _log_factorial(2 * n) - _log_factorial(n_ref) - _log_factorial(n_alt)

    var log_prob: Float64 = log_num - log_den
    return _exp(log_prob)

fn _log_factorial(n: Int) -> Float64:
    """计算 ln(n!)，使用Stirling近似。"""
    if n <= 1:
        return 0.0
    if n <= 10:
        var result: Float64 = 0.0
        for i in range(2, n + 1):
            result += _ln(Float64(i))
        return result
    # Stirling's approximation for larger values
    var nf: Float64 = Float64(n)
    return nf * _ln(nf) - nf + 0.5 * _ln(2.0 * 3.14159265358979 * nf)

fn _ln(x: Float64) -> Float64:
    """计算自然对数（使用迭代法）。"""
    if x <= 0.0:
        return -1e18
    # 使用 ln(x) = 2 * atanh((x-1)/(x+1)) 的泰勒级数
    # 先归一化到 [1, 2) 范围
    var shift: Int = 0
    var val: Float64 = x
    while val >= 2.0:
        val = val / 2.71828182845905
        shift += 1
    while val < 1.0:
        val = val * 2.71828182845905
        shift -= 1

    # 现在 val 在 [1, e) 之间
    # 使用 ln(1+u) 的泰勒级数, u = val - 1
    var u: Float64 = val - 1.0
    var result: Float64 = 0.0
    var term: Float64 = u
    for i in range(1, 40):
        result += term / Float64(i)
        term *= -u
    return result + Float64(shift)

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
    for i in range(len(s)):
        var ch: Int = ord(s[i:i+1]) - ord("0")
        if ch >= 0 and ch <= 9:
            result = result * 10 + ch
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

fn _format_scientific(val: Float64) -> String:
    """格式化科学计数法。"""
    if val >= 0.001:
        return _format_float(val, 4)
    if val >= 0.0001:
        return "1.0e-4"
    return "< 1.0e-4"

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
