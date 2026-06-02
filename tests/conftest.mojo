"""
VCFForge 测试夹具

提供测试用的示例VCF数据和辅助函数。
"""

from collections import List, Dict


# ============================================================================
# 测试数据生成
# ============================================================================

fn create_sample_vcf_lines() -> List[String]:
    """
    创建示例VCF行列表用于测试。

    Returns:
        包含头部和数据行的列表。
    """
    var lines: List[String] = List[String]()

    # 头部
    lines.append("##fileformat=VCFv4.2")
    lines.append("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">")
    lines.append("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">")
    lines.append("##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mapping Quality\">")
    lines.append("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele Count\">")
    lines.append("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total Alleles\">")
    lines.append("##FILTER=<ID=PASS,Description=\"All filters passed\">")
    lines.append("##FILTER=<ID=LowQual,Description=\"Low quality\">")
    lines.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")
    lines.append("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">")
    lines.append("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">")

    # 列头
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\tSAMPLE2\tSAMPLE3")

    # 数据行 - SNP
    lines.append("chr1\t100\trs001\tA\tG\t50.0\tPASS\tDP=30;AF=0.5;MQ=60.0\tGT:DP:GQ\t0/1:15:30\t0/0:20:40\t1/1:10:25")
    lines.append("chr1\t200\trs002\tC\tT\t45.0\tPASS\tDP=25;AF=0.33;MQ=55.0\tGT:DP:GQ\t0/1:12:28\t0/1:18:35\t0/0:22:42")
    lines.append("chr1\t300\t.\tG\tA\t20.0\tLowQual\tDP=8;AF=0.17;MQ=35.0\tGT:DP:GQ\t0/0:5:15\t0/1:8:20\t0/0:12:30")
    lines.append("chr2\t100\trs003\tT\tC\t60.0\tPASS\tDP=40;AF=0.67;MQ=58.0\tGT:DP:GQ\t1/1:20:45\t0/1:15:32\t0/1:18:38")
    lines.append("chr2\t200\t.\tA\tT\t35.0\tPASS\tDP=22;AF=0.50;MQ=52.0\tGT:DP:GQ\t0/1:10:22\t0/0:15:35\t0/1:12:28")

    # INDEL
    lines.append("chr1\t400\t.\tAT\tA\t40.0\tPASS\tDP=18;AF=0.33;MQ=48.0\tGT:DP:GQ\t0/1:8:20\t0/0:12:30\t0/0:15:35")
    lines.append("chr3\t100\trs004\tG\tGATC\t55.0\tPASS\tDP=35;AF=0.50;MQ=62.0\tGT:DP:GQ\t0/1:18:40\t0/1:20:38\t0/0:25:45")

    # 缺失基因型
    lines.append("chr1\t500\t.\tC\tG\t30.0\tPASS\tDP=15;AF=0.25;MQ=45.0\tGT:DP:GQ\t0/1:8:18\t./.:0:0\t0/0:10:25")

    return lines

fn create_snp_variant_line() -> String:
    """创建一个SNP变异行。"""
    return "chr1\t100\trs001\tA\tG\t50.0\tPASS\tDP=30;AF=0.5;MQ=60.0\tGT:DP:GQ\t0/1:15:30"

fn create_indel_variant_line() -> String:
    """创建一个INDEL变异行。"""
    return "chr1\t400\t.\tAT\tA\t40.0\tPASS\tDP=18;AF=0.33;MQ=48.0\tGT:DP:GQ\t0/1:8:20"

fn create_low_quality_variant_line() -> String:
    """创建一个低质量变异行。"""
    return "chr1\t300\t.\tG\tA\t20.0\tLowQual\tDP=8;AF=0.17;MQ=35.0\tGT:DP:GQ\t0/0:5:15"


# ============================================================================
# 测试断言辅助
# ============================================================================

struct TestResult:
    """测试结果。"""

    var test_name: String
    var passed: Bool
    var message: String

    fn __init__(inout self, name: String, passed: Bool, msg: String):
        self.test_name = name
        self.passed = passed
        self.message = msg

    fn __str__(self) -> String:
        var status: String = "PASS"
        if not self.passed:
            status = "FAIL"
        return "[" + status + "] " + self.test_name + ": " + self.message

struct TestSuite:
    """测试套件。"""

    var name: String
    var results: List[TestResult]
    var passed_count: Int
    var failed_count: Int

    fn __init__(inout self, name: String):
        self.name = name
        self.results = List[TestResult]()
        self.passed_count = 0
        self.failed_count = 0

    fn add_result(inout self, name: String, passed: Bool, msg: String) -> None:
        """添加测试结果。"""
        var result = TestResult(name, passed, msg)
        self.results.append(result)
        if passed:
            self.passed_count += 1
        else:
            self.failed_count += 1

    fn assert_equal(inout self, name: String, expected: String, actual: String) -> None:
        """断言字符串相等。"""
        if expected == actual:
            self.add_result(name, True, "equal")
        else:
            self.add_result(name, False, "expected '" + expected + "', got '" + actual + "'")

    fn assert_true(inout self, name: String, value: Bool) -> None:
        """断言为True。"""
        self.add_result(name, value, str(value))

    fn assert_int_equal(inout self, name: String, expected: Int, actual: Int) -> None:
        """断言整数相等。"""
        if expected == actual:
            self.add_result(name, True, "equal")
        else:
            self.add_result(name, False, "expected " + str(expected) + ", got " + str(actual))

    fn total(self) -> Int:
        """返回总测试数。"""
        return self.passed_count + self.failed_count

    fn summary(self) -> String:
        """返回测试摘要。"""
        var result: String = "=== " + self.name + " ===\n"
        for i in range(len(self.results)):
            result += str(self.results[i]) + "\n"
        result += "\nTotal: " + str(self.total()) + " | "
        result += "Passed: " + str(self.passed_count) + " | "
        result += "Failed: " + str(self.failed_count) + "\n"
        return result

    fn all_passed(self) -> Bool:
        """是否全部通过。"""
        return self.failed_count == 0


# ============================================================================
# BED测试数据
# ============================================================================

fn create_sample_bed_lines() -> List[String]:
    """创建示例BED行列表。"""
    var lines: List[String] = List[String]()
    lines.append("chr1\t50\t150\tregion1\t0\t+")
    lines.append("chr1\t250\t350\tregion2\t0\t+")
    lines.append("chr2\t80\t220\tregion3\t0\t+")
    lines.append("chr3\t50\t150\tregion4\t0\t+")
    return lines
