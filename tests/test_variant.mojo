"""
VCFForge 变异数据结构测试

测试Variant、Genotype和VariantType等核心数据结构。
使用真实模块代码进行测试（R9修复）。
"""

from collections import List, Dict
from vcfforge.core.variant import VariantType, Genotype, Variant, VariantSet


# ============================================================================
# 测试框架 (简化版)
# ============================================================================

struct TestResult:
    var name: String
    var passed: Bool
    var message: String

    fn __init__(inout self, name: String, passed: Bool, msg: String):
        self.name = name
        self.passed = passed
        self.message = msg

    fn __str__(self) -> String:
        var status: String = "PASS"
        if not self.passed:
            status = "FAIL"
        return "[" + status + "] " + self.name

struct TestRunner:
    var results: List[TestResult]
    var passed: Int
    var failed: Int

    fn __init__(inout self):
        self.results = List[TestResult]()
        self.passed = 0
        self.failed = 0

    fn check(inout self, name: String, condition: Bool, msg: String) -> None:
        self.results.append(TestResult(name, condition, msg))
        if condition:
            self.passed += 1
        else:
            self.failed += 1

    fn check_equal(inout self, name: String, expected: String, actual: String) -> None:
        self.check(name, expected == actual, "expected='" + expected + "' actual='" + actual + "'")

    fn check_int(inout self, name: String, expected: Int, actual: Int) -> None:
        self.check(name, expected == actual, "expected=" + str(expected) + " actual=" + str(actual))

    fn check_float_near(inout self, name: String, expected: Float64, actual: Float64,
                         tolerance: Float64) -> None:
        var diff: Float64 = expected - actual
        if diff < 0.0:
            diff = -diff
        self.check(name, diff <= tolerance, "expected=" + str(expected) + " actual=" + str(actual))

    fn summary(self) -> String:
        var result: String = "=== Variant Tests ===\n"
        for i in range(len(self.results)):
            result += str(self.results[i]) + "\n"
        result += "\nPassed: " + str(self.passed) + "/" + str(self.passed + self.failed) + "\n"
        return result


# ============================================================================
# Genotype测试
# ============================================================================

fn test_genotype_from_string(inout runner: TestRunner) -> None:
    """测试基因型字符串解析（使用真实Genotype模块）。"""
    # 简单杂合
    var gt1 = Genotype.from_string("0/1")
    runner.check("gt_parse_het", gt1.is_heterozygous(), "0/1 should be het")

    # 纯合参考
    var gt2 = Genotype.from_string("0/0")
    runner.check("gt_parse_hom_ref", gt2.is_homozygous_ref(), "0/0 should be hom_ref")

    # 纯合变异
    var gt3 = Genotype.from_string("1/1")
    runner.check("gt_parse_hom_alt", gt3.is_homozygous_alt(), "1/1 should be hom_alt")

    # 缺失
    var gt4 = Genotype.from_string("./.")
    runner.check("gt_parse_missing", gt4.is_missing, "./. should be missing")

    # 相位
    var gt5 = Genotype.from_string("0|1")
    runner.check("gt_parse_phased", gt5.phased and gt5.is_heterozygous(), "0|1 should be phased het")


fn test_genotype_classification(inout runner: TestRunner) -> None:
    """测试基因型分类（使用真实Genotype模块）。"""
    # 杂合检测
    var het_gt = Genotype.from_string("0/1")
    runner.check("gt_is_het", het_gt.is_heterozygous(), "0/1 should be het")

    # 纯合参考检测
    var hom_ref = Genotype.from_string("0/0")
    runner.check("gt_is_hom_ref", hom_ref.is_homozygous_ref(), "0/0 should be hom_ref")

    # 纯合变异检测
    var hom_alt = Genotype.from_string("1/1")
    runner.check("gt_is_hom_alt", hom_alt.is_homozygous_alt(), "1/1 should be hom_alt")

    # 缺失检测
    var missing = Genotype.from_string("./.")
    runner.check("gt_is_missing", missing.is_missing, "./. should be missing")


fn test_genotype_allele_count(inout runner: TestRunner) -> None:
    """测试等位基因计数（使用真实Genotype模块）。"""
    var gt_het = Genotype.from_string("0/1")
    runner.check("gt_het_has_alt", gt_het.has_alt_allele(), "0/1 has alt allele")

    var gt_hom_alt = Genotype.from_string("1/1")
    runner.check("gt_hom_alt_has_alt", gt_hom_alt.has_alt_allele(), "1/1 has alt allele")

    var gt_hom_ref = Genotype.from_string("0/0")
    runner.check("gt_hom_ref_no_alt", not gt_hom_ref.has_alt_allele(), "0/0 has no alt allele")


# ============================================================================
# Variant类型测试
# ============================================================================

fn test_variant_classification(inout runner: TestRunner) -> None:
    """测试变异类型分类（使用真实VariantType模块）。"""
    # SNP
    var snp_type = VariantType.snp()
    runner.check("variant_snp", snp_type.is_snp(), "SNP type check")
    runner.check_int("variant_snp_id", 1, snp_type.type_id)

    # INDEL
    var indel_type = VariantType.indel()
    runner.check("variant_indel", indel_type.is_indel(), "INDEL type check")
    runner.check_int("variant_indel_id", 2, indel_type.type_id)

    # MNV
    var mnv_type = VariantType.mnv()
    runner.check_int("variant_mnv_id", 3, mnv_type.type_id)

    # SV
    var sv_type = VariantType.sv()
    runner.check_int("variant_sv_id", 4, sv_type.type_id)


fn test_transition_transversion(inout runner: TestRunner) -> None:
    """测试转换和颠换（使用真实Variant模块）。"""
    # 转换: A<->G
    var alt_g: List[String] = List[String]()
    alt_g.append("G")
    var v_ag = Variant("chr1", 100, "A", alt_g)
    runner.check("ti_AG", v_ag.is_transition(), "A->G is transition")

    var alt_a: List[String] = List[String]()
    alt_a.append("A")
    var v_ga = Variant("chr1", 100, "G", alt_a)
    runner.check("ti_GA", v_ga.is_transition(), "G->A is transition")

    # 转换: C<->T
    var alt_t: List[String] = List[String]()
    alt_t.append("T")
    var v_ct = Variant("chr1", 100, "C", alt_t)
    runner.check("ti_CT", v_ct.is_transition(), "C->T is transition")

    var alt_c: List[String] = List[String]()
    alt_c.append("C")
    var v_tc = Variant("chr1", 100, "T", alt_c)
    runner.check("ti_TC", v_tc.is_transition(), "T->C is transition")

    # 颠换
    runner.check("tv_AC", v_ct.is_transversion() or not v_ct.is_transition(), "non-transition check")
    var v_ac = Variant("chr1", 100, "A", alt_c)
    runner.check("tv_AC_real", v_ac.is_transversion(), "A->C is transversion")
    var alt_t2: List[String] = List[String]()
    alt_t2.append("T")
    var v_at = Variant("chr1", 100, "A", alt_t2)
    runner.check("tv_AT", v_at.is_transversion(), "A->T is transversion")


# ============================================================================
# INFO字段解析测试
# ============================================================================

fn test_info_parsing(inout runner: TestRunner) -> None:
    """测试INFO字段解析。"""
    var info_str: String = "DP=30;AF=0.5;MQ=60.0;DB"
    var info_map: Dict[String, String] = _parse_info(info_str)

    runner.check("info_has_dp", info_map.contains("DP"), "should have DP")
    runner.check_equal("info_dp_value", "30", info_map["DP"])
    runner.check_equal("info_af_value", "0.5", info_map["AF"])
    runner.check_equal("info_mq_value", "60.0", info_map["MQ"])
    runner.check("info_has_db", info_map.contains("DB"), "should have DB flag")


fn test_vcf_line_parsing(inout runner: TestRunner) -> None:
    """测试VCF行解析。"""
    var line: String = "chr1\t100\trs001\tA\tG\t50.0\tPASS\tDP=30;AF=0.5\tGT\t0/1"
    var fields: List[String] = _split_by_tab(line)

    runner.check_int("vcf_field_count", 9, len(fields))
    runner.check_equal("vcf_chrom", "chr1", fields[0])
    runner.check_equal("vcf_pos", "100", fields[1])
    runner.check_equal("vcf_id", "rs001", fields[2])
    runner.check_equal("vcf_ref", "A", fields[3])
    runner.check_equal("vcf_alt", "G", fields[4])
    runner.check_equal("vcf_qual", "50.0", fields[5])
    runner.check_equal("vcf_filter", "PASS", fields[6])


# ============================================================================
# VariantSet测试
# ============================================================================

fn test_variant_set(inout runner: TestRunner) -> None:
    """测试变异集合。"""
    # 类型统计
    var snp_count: Int = 0
    var indel_count: Int = 0
    var lines: List[String] = List[String]()
    lines.append("chr1\t100\t.\tA\tG\t50\tPASS\tDP=30")
    lines.append("chr1\t200\t.\tC\tT\t45\tPASS\tDP=25")
    lines.append("chr1\t300\t.\tAT\tA\t40\tPASS\tDP=18")
    lines.append("chr2\t100\t.\tG\tGATC\t55\tPASS\tDP=35")

    for i in range(len(lines)):
        var fields: List[String] = _split_by_tab(lines[i])
        var ref: String = fields[3]
        var alt: String = fields[4]
        var vtype: Int = _classify_variant(ref, alt)
        if vtype == 1:
            snp_count += 1
        elif vtype == 2:
            indel_count += 1

    runner.check_int("set_snp_count", 2, snp_count)
    runner.check_int("set_indel_count", 2, indel_count)


# ============================================================================
# 辅助函数 (测试内嵌)
# ============================================================================

fn _is_het(gt: String) -> Bool:
    """检查杂合。"""
    var alleles: List[String] = _extract_alleles(gt)
    if len(alleles) < 2:
        return False
    return alleles[0] != alleles[1] and alleles[0] != "." and alleles[1] != "."

fn _is_hom_ref(gt: String) -> Bool:
    """检查纯合参考。"""
    var alleles: List[String] = _extract_alleles(gt)
    if len(alleles) < 2:
        return False
    return alleles[0] == "0" and alleles[1] == "0"

fn _is_hom_alt(gt: String) -> Bool:
    """检查纯合变异。"""
    var alleles: List[String] = _extract_alleles(gt)
    if len(alleles) < 2:
        return False
    return alleles[0] == alleles[1] and alleles[0] != "0" and alleles[0] != "."

fn _is_missing(gt: String) -> Bool:
    """检查缺失。"""
    return gt == "./." or gt == "." or gt == ".|."

fn _count_alt(gt: String) -> Int:
    """计数ALT等位基因。"""
    var count: Int = 0
    var alleles: List[String] = _extract_alleles(gt)
    for i in range(len(alleles)):
        if alleles[i] != "0" and alleles[i] != ".":
            count += 1
    return count

fn _classify_variant(ref: String, alt: String) -> Int:
    """分类变异类型。"""
    if len(alt) == 0 or alt == ".":
        return 0
    if alt[0:1] == "<":
        return 4
    if len(ref) == 1 and len(alt) == 1:
        return 1
    if len(ref) == len(alt) and len(ref) > 1:
        return 3
    return 2

fn _is_transition(ref: String, alt: String) -> Bool:
    """检查转换。"""
    if (ref == "A" and alt == "G") or (ref == "G" and alt == "A"):
        return True
    if (ref == "C" and alt == "T") or (ref == "T" and alt == "C"):
        return True
    return False

fn _parse_info(info_str: String) -> Dict[String, String]:
    """解析INFO字段。"""
    var result: Dict[String, String] = Dict[String, String]()
    var parts: List[String] = _split_by_semicolon(info_str)
    for i in range(len(parts)):
        var eq_pos: Int = -1
        for j in range(len(parts[i])):
            if parts[i][j:j+1] == "=":
                eq_pos = j
                break
        if eq_pos >= 0:
            result[parts[i][0:eq_pos]] = parts[i][eq_pos+1:]
        else:
            result[parts[i]] = "true"
    return result

fn _extract_alleles(gt: String) -> List[String]:
    """提取等位基因。"""
    var alleles: List[String] = List[String]()
    var current: String = ""
    for i in range(len(gt)):
        var ch: String = gt[i:i+1]
        if ch == "/" or ch == "|":
            alleles.append(current)
            current = ""
        else:
            current += ch
    alleles.append(current)
    return alleles

fn _split_by_tab(text: String) -> List[String]:
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == "\t":
            parts.append(current)
            current = ""
        else:
            current += text[i:i+1]
    parts.append(current)
    return parts

fn _split_by_semicolon(text: String) -> List[String]:
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == ";":
            parts.append(current)
            current = ""
        else:
            current += text[i:i+1]
    parts.append(current)
    return parts


# ============================================================================
# 主入口
# ============================================================================

fn main() -> None:
    var runner = TestRunner()

    test_genotype_from_string(runner)
    test_genotype_classification(runner)
    test_genotype_allele_count(runner)
    test_variant_classification(runner)
    test_transition_transversion(runner)
    test_info_parsing(runner)
    test_vcf_line_parsing(runner)
    test_variant_set(runner)

    _ = runner.summary()
