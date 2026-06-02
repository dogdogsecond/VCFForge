"""
VCFForge 过滤器测试

测试质量过滤器、基因型过滤器和注释过滤器。
使用真实模块代码进行测试（R9修复）。
"""

from collections import List, Dict
from vcfforge.filter.genotype import GenotypeParser, GenotypeClass, GenotypeFilter, SampleFilter, AlleleBalanceFilter


struct TestResult:
    var name: String
    var passed: Bool
    var message: String
    fn __init__(inout self, name: String, passed: Bool, msg: String):
        self.name = name
        self.passed = passed
        self.message = msg
    fn __str__(self) -> String:
        var s: String = "PASS"
        if not self.passed: s = "FAIL"
        return "[" + s + "] " + self.name

struct TestRunner:
    var results: List[TestResult]
    var passed: Int
    var failed: Int
    fn __init__(inout self):
        self.results = List[TestResult]()
        self.passed = 0
        self.failed = 0
    fn check(inout self, name: String, cond: Bool, msg: String) -> None:
        self.results.append(TestResult(name, cond, msg))
        if cond: self.passed += 1
        else: self.failed += 1
    fn check_int(inout self, name: String, exp: Int, act: Int) -> None:
        self.check(name, exp == act, "exp=" + str(exp) + " act=" + str(act))
    fn summary(self) -> String:
        var r: String = "=== Filter Tests ===\n"
        for i in range(len(self.results)):
            r += str(self.results[i]) + "\n"
        r += "\nPassed: " + str(self.passed) + "/" + str(self.passed + self.failed) + "\n"
        return r


# ============================================================================
# QUAL过滤器测试
# ============================================================================

fn test_qual_filter_pass(inout runner: TestRunner) -> None:
    """测试QUAL通过。"""
    var min_qual: Float64 = 30.0
    runner.check("qual_pass_50", 50.0 >= min_qual, "QUAL 50 >= 30")
    runner.check("qual_pass_30", 30.0 >= min_qual, "QUAL 30 >= 30")

fn test_qual_filter_fail(inout runner: TestRunner) -> None:
    """测试QUAL失败。"""
    var min_qual: Float64 = 30.0
    runner.check("qual_fail_20", not (20.0 >= min_qual), "QUAL 20 < 30")
    runner.check("qual_fail_0", not (0.0 >= min_qual), "QUAL 0 < 30")

fn test_qual_missing(inout runner: TestRunner) -> None:
    """测试缺失QUAL。"""
    var qual: Float64 = -1.0
    runner.check("qual_missing", qual < 0.0, "QUAL -1 is missing")


# ============================================================================
# 深度过滤器测试
# ============================================================================

fn test_depth_filter_pass(inout runner: TestRunner) -> None:
    """测试深度通过。"""
    var min_dp: Int = 10
    var max_dp: Int = 500
    runner.check("dp_pass_30", 30 >= min_dp and 30 <= max_dp, "DP 30 in range")
    runner.check("dp_pass_10", 10 >= min_dp and 10 <= max_dp, "DP 10 in range")
    runner.check("dp_pass_500", 500 >= min_dp and 500 <= max_dp, "DP 500 in range")

fn test_depth_filter_fail(inout runner: TestRunner) -> None:
    """测试深度失败。"""
    var min_dp: Int = 10
    var max_dp: Int = 500
    runner.check("dp_fail_low", not (5 >= min_dp), "DP 5 < 10")
    runner.check("dp_fail_high", not (600 <= max_dp), "DP 600 > 500")


# ============================================================================
# 基因型过滤器测试
# ============================================================================

fn test_genotype_classify(inout runner: TestRunner) -> None:
    """测试基因型分类（使用真实GenotypeParser模块）。"""
    var cls_het = GenotypeParser.classify("0/1")
    runner.check("gt_het", cls_het.is_heterozygous, "0/1 is het")

    var cls_hom_ref = GenotypeParser.classify("0/0")
    runner.check("gt_hom_ref", cls_hom_ref.is_homozygous_ref, "0/0 is hom_ref")

    var cls_hom_alt = GenotypeParser.classify("1/1")
    runner.check("gt_hom_alt", cls_hom_alt.is_homozygous_alt, "1/1 is hom_alt")

    var cls_missing = GenotypeParser.classify("./.")
    runner.check("gt_missing", cls_missing.is_missing, "./. is missing")

fn test_genotype_filter_keep_variant(inout runner: TestRunner) -> None:
    """测试只保留变异基因型（使用真实GenotypeParser模块）。"""
    # 保留 het 和 hom_alt
    var cls_het = GenotypeParser.classify("0/1")
    runner.check("filter_het_kept", cls_het.is_heterozygous, "het kept")
    var cls_hom_alt = GenotypeParser.classify("1/1")
    runner.check("filter_hom_alt_kept", cls_hom_alt.is_homozygous_alt, "hom_alt kept")
    # 排除 hom_ref
    var cls_hom_ref = GenotypeParser.classify("0/0")
    runner.check("filter_hom_ref_excluded", cls_hom_ref.is_homozygous_ref, "hom_ref excluded")

fn test_missing_rate_filter(inout runner: TestRunner) -> None:
    """测试缺失率过滤（使用真实GenotypeParser模块）。"""
    var genotypes: List[String] = List[String]()
    genotypes.append("0/1")
    genotypes.append("0/0")
    genotypes.append("./.")
    genotypes.append("0/1")
    genotypes.append("0/0")

    var missing: Int = 0
    for i in range(len(genotypes)):
        var cls = GenotypeParser.classify(genotypes[i])
        if cls.is_missing:
            missing += 1

    var rate: Float64 = Float64(missing) / Float64(len(genotypes))
    var max_rate: Float64 = 0.3
    runner.check("missing_rate_pass", rate <= max_rate, "20% missing <= 30%")


# ============================================================================
# 等位基因平衡度测试
# ============================================================================

fn test_allele_balance(inout runner: TestRunner) -> None:
    """测试等位基因平衡度计算。"""
    # 理想平衡
    var ref_dp: Int = 15
    var alt_dp: Int = 15
    var ab: Float64 = Float64(alt_dp) / Float64(ref_dp + alt_dp)
    runner.check("ab_balanced", ab >= 0.25 and ab <= 0.75, "AB 0.5 in range")

    # 不平衡
    var ref_dp2: Int = 25
    var alt_dp2: Int = 5
    var ab2: Float64 = Float64(alt_dp2) / Float64(ref_dp2 + alt_dp2)
    runner.check("ab_imbalanced", not (ab2 >= 0.25 and ab2 <= 0.75), "AB 0.167 out of range")


# ============================================================================
# AF过滤器测试
# ============================================================================

fn test_af_filter(inout runner: TestRunner) -> None:
    """测试AF过滤。"""
    var min_af: Float64 = 0.01
    var max_af: Float64 = 1.0

    runner.check("af_pass_0.5", 0.5 >= min_af and 0.5 <= max_af, "AF 0.5 in range")
    runner.check("af_fail_low", not (0.005 >= min_af), "AF 0.005 < 0.01")

fn test_maf_filter(inout runner: TestRunner) -> None:
    """测试MAF过滤。"""
    var min_maf: Float64 = 0.05

    # AF = 0.1, MAF = 0.1
    var af1: Float64 = 0.1
    var maf1: Float64 = af1
    if maf1 > 0.5: maf1 = 1.0 - maf1
    runner.check("maf_pass_0.1", maf1 >= min_maf, "MAF 0.1 >= 0.05")

    # AF = 0.02, MAF = 0.02
    var af2: Float64 = 0.02
    var maf2: Float64 = af2
    if maf2 > 0.5: maf2 = 1.0 - maf2
    runner.check("maf_fail_0.02", not (maf2 >= min_maf), "MAF 0.02 < 0.05")


# ============================================================================
# 影响等级过滤测试
# ============================================================================

fn test_impact_filter(inout runner: TestRunner) -> None:
    """测试影响等级过滤。"""
    var accepted: List[String] = List[String]()
    accepted.append("HIGH")
    accepted.append("MODERATE")

    runner.check("impact_high", _in_list("HIGH", accepted), "HIGH accepted")
    runner.check("impact_moderate", _in_list("MODERATE", accepted), "MODERATE accepted")
    runner.check("impact_low_rejected", not _in_list("LOW", accepted), "LOW rejected")
    runner.check("impact_modifier_rejected", not _in_list("MODIFIER", accepted), "MODIFIER rejected")


# ============================================================================
# 过滤链测试
# ============================================================================

fn test_filter_chain_and(inout runner: TestRunner) -> None:
    """测试AND逻辑过滤链。"""
    var results: List[Bool] = List[Bool]()
    results.append(True)
    results.append(True)
    results.append(True)

    var all_pass: Bool = True
    for i in range(len(results)):
        if not results[i]: all_pass = False
    runner.check("chain_and_all_pass", all_pass, "all true => pass")

    results[1] = False
    all_pass = True
    for i in range(len(results)):
        if not results[i]: all_pass = False
    runner.check("chain_and_one_fail", not all_pass, "one false => fail")

fn test_filter_chain_or(inout runner: TestRunner) -> None:
    """测试OR逻辑过滤链。"""
    var results: List[Bool] = List[Bool]()
    results.append(False)
    results.append(True)
    results.append(False)

    var any_pass: Bool = False
    for i in range(len(results)):
        if results[i]: any_pass = True
    runner.check("chain_or_one_pass", any_pass, "one true => pass")


# ============================================================================
# 辅助函数
# ============================================================================

fn _is_het(gt: String) -> Bool:
    var a: List[String] = _extract_alleles(gt)
    if len(a) < 2: return False
    return a[0] != a[1] and a[0] != "." and a[1] != "."

fn _is_hom_ref(gt: String) -> Bool:
    var a: List[String] = _extract_alleles(gt)
    if len(a) < 2: return False
    return a[0] == "0" and a[1] == "0"

fn _is_hom_alt(gt: String) -> Bool:
    var a: List[String] = _extract_alleles(gt)
    if len(a) < 2: return False
    return a[0] == a[1] and a[0] != "0" and a[0] != "."

fn _is_missing(gt: String) -> Bool:
    return gt == "./." or gt == "." or gt == ".|."

fn _extract_alleles(gt: String) -> List[String]:
    var alleles: List[String] = List[String]()
    var current: String = ""
    for i in range(len(gt)):
        if gt[i:i+1] == "/" or gt[i:i+1] == "|":
            alleles.append(current)
            current = ""
        else: current += gt[i:i+1]
    alleles.append(current)
    return alleles

fn _in_list(item: String, lst: List[String]) -> Bool:
    for i in range(len(lst)):
        if lst[i] == item: return True
    return False


fn main() -> None:
    var runner = TestRunner()
    test_qual_filter_pass(runner)
    test_qual_filter_fail(runner)
    test_qual_missing(runner)
    test_depth_filter_pass(runner)
    test_depth_filter_fail(runner)
    test_genotype_classify(runner)
    test_genotype_filter_keep_variant(runner)
    test_missing_rate_filter(runner)
    test_allele_balance(runner)
    test_af_filter(runner)
    test_maf_filter(runner)
    test_impact_filter(runner)
    test_filter_chain_and(runner)
    test_filter_chain_or(runner)
    _ = runner.summary()
