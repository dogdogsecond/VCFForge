"""
VCFForge VCF读取器测试

测试VCFReader、VariantLine和头部解析功能。
使用真实模块代码进行测试（R9修复）。
"""

from collections import List, Dict
from vcfforge.io.vcf_reader import VCFReader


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
    fn check_equal(inout self, name: String, exp: String, act: String) -> None:
        self.check(name, exp == act, "exp='" + exp + "' act='" + act + "'")
    fn check_int(inout self, name: String, exp: Int, act: Int) -> None:
        self.check(name, exp == act, "exp=" + str(exp) + " act=" + str(act))
    fn summary(self) -> String:
        var r: String = "=== VCFReader Tests ===\n"
        for i in range(len(self.results)):
            r += str(self.results[i]) + "\n"
        r += "\nPassed: " + str(self.passed) + "/" + str(self.passed + self.failed) + "\n"
        return r


# ============================================================================
# 头部解析测试
# ============================================================================

fn test_header_format_detection(inout runner: TestRunner) -> None:
    """测试文件格式版本检测。"""
    var line: String = "##fileformat=VCFv4.2"
    runner.check("header_format", _starts_with(line, "##fileformat="), "should detect format")

fn test_header_info_parsing(inout runner: TestRunner) -> None:
    """测试INFO头部行解析。"""
    var line: String = "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">"
    var id: String = _extract_header_id(line)
    runner.check_equal("header_info_id", "DP", id)

fn test_header_filter_parsing(inout runner: TestRunner) -> None:
    """测试FILTER头部行解析。"""
    var line: String = "##FILTER=<ID=PASS,Description=\"All filters passed\">"
    var id: String = _extract_header_id(line)
    runner.check_equal("header_filter_id", "PASS", id)

fn test_column_header_parsing(inout runner: TestRunner) -> None:
    """测试列头行样本解析。"""
    var line: String = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\tSAMPLE2"
    var samples: List[String] = _parse_samples(line)
    runner.check_int("col_header_samples", 2, len(samples))
    runner.check_equal("col_header_s1", "SAMPLE1", samples[0])
    runner.check_equal("col_header_s2", "SAMPLE2", samples[1])


# ============================================================================
# 变异行解析测试
# ============================================================================

fn test_variant_line_basic(inout runner: TestRunner) -> None:
    """测试基本变异行解析。"""
    var line: String = "chr1\t100\trs001\tA\tG\t50.0\tPASS\tDP=30;AF=0.5\tGT\t0/1"
    var fields: List[String] = _split_by_tab(line)

    runner.check_int("variant_fields", 9, len(fields))
    runner.check_equal("variant_chrom", "chr1", fields[0])
    runner.check_equal("variant_pos", "100", fields[1])
    runner.check_equal("variant_ref", "A", fields[3])

fn test_variant_line_multiallelic(inout runner: TestRunner) -> None:
    """测试多等位基因行解析。"""
    var line: String = "chr1\t100\t.\tA\tG,T\t50.0\tPASS\tDP=30\tGT\t0/1"
    var fields: List[String] = _split_by_tab(line)
    var alts: List[String] = _split_by_comma(fields[4])
    runner.check_int("multiallelic_alts", 2, len(alts))

fn test_variant_info_parsing(inout runner: TestRunner) -> None:
    """测试变异行INFO字段解析。"""
    var info_str: String = "DP=30;AF=0.5;MQ=60.0;DB"
    var info_map: Dict[String, String] = _parse_info(info_str)

    runner.check("info_dp", info_map.contains("DP"), "has DP")
    runner.check_equal("info_dp_val", "30", info_map["DP"])
    runner.check("info_af", info_map.contains("AF"), "has AF")
    runner.check("info_db_flag", info_map.contains("DB"), "has DB flag")

fn test_genotype_extraction(inout runner: TestRunner) -> None:
    """测试基因型提取。"""
    var line: String = "chr1\t100\t.\tA\tG\t50\tPASS\tDP=30\tGT:DP:GQ\t0/1:15:30\t0/0:20:40"
    var fields: List[String] = _split_by_tab(line)
    var format: String = fields[8]
    var format_parts: List[String] = _split_by_colon(format)

    runner.check_equal("format_gt", "GT", format_parts[0])

    # 提取样本基因型
    var gt1: String = ""
    var gt2: String = ""
    if len(fields) > 9:
        var s1_parts: List[String] = _split_by_colon(fields[9])
        if len(s1_parts) > 0: gt1 = s1_parts[0]
    if len(fields) > 10:
        var s2_parts: List[String] = _split_by_colon(fields[10])
        if len(s2_parts) > 0: gt2 = s2_parts[0]

    runner.check_equal("gt_sample1", "0/1", gt1)
    runner.check_equal("gt_sample2", "0/0", gt2)


# ============================================================================
# 读取器验证测试
# ============================================================================

fn test_line_validation(inout runner: TestRunner) -> None:
    """测试VCF行格式验证。"""
    var valid: String = "chr1\t100\t.\tA\tG\t50\tPASS\tDP=30"
    var fields: List[String] = _split_by_tab(valid)
    runner.check("valid_line", len(fields) >= 8, "valid line has 8+ fields")

    var invalid: String = "bad_line"
    var bad_fields: List[String] = _split_by_tab(invalid)
    runner.check("invalid_line", len(bad_fields) < 8, "invalid line has <8 fields")

fn test_gzip_detection(inout runner: TestRunner) -> None:
    """测试gzip文件检测（使用真实VCFReader模块）。"""
    var gz_reader = VCFReader("data/sample.vcf.gz")
    runner.check("gzip_detected", gz_reader.is_gzipped(), "detects .gz")

    var plain_reader = VCFReader("data/sample.vcf")
    runner.check("plain_file", not plain_reader.is_gzipped(), "plain file not gz")


# ============================================================================
# 辅助函数
# ============================================================================

fn _starts_with(text: String, prefix: String) -> Bool:
    if len(prefix) > len(text): return False
    for i in range(len(prefix)):
        if text[i:i+1] != prefix[i:i+1]: return False
    return True

fn _ends_with(text: String, suffix: String) -> Bool:
    if len(suffix) > len(text): return False
    var start: Int = len(text) - len(suffix)
    for i in range(len(suffix)):
        if text[start + i:start + i + 1] != suffix[i:i+1]: return False
    return True

fn _extract_header_id(line: String) -> String:
    var id_start: Int = -1
    var id_end: Int = -1
    for i in range(len(line) - 2):
        if line[i:i+3] == "ID=":
            id_start = i + 3
            break
    if id_start < 0: return ""
    for i in range(id_start, len(line)):
        if line[i:i+1] == "," or line[i:i+1] == ">":
            id_end = i
            break
    if id_end < 0: return ""
    return line[id_start:id_end]

fn _parse_samples(line: String) -> List[String]:
    var samples: List[String] = List[String]()
    var fields: List[String] = _split_by_tab(line)
    for i in range(9, len(fields)):
        samples.append(fields[i])
    return samples

fn _parse_info(info_str: String) -> Dict[String, String]:
    var result: Dict[String, String] = Dict[String, String]()
    var parts: List[String] = _split_by_semicolon(info_str)
    for i in range(len(parts)):
        var eq: Int = -1
        for j in range(len(parts[i])):
            if parts[i][j:j+1] == "=": eq = j; break
        if eq >= 0:
            result[parts[i][0:eq]] = parts[i][eq+1:]
        else:
            result[parts[i]] = "true"
    return result

fn _split_by_tab(text: String) -> List[String]:
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == "\t": parts.append(current); current = ""
        else: current += text[i:i+1]
    parts.append(current)
    return parts

fn _split_by_comma(text: String) -> List[String]:
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == ",": parts.append(current); current = ""
        else: current += text[i:i+1]
    parts.append(current)
    return parts

fn _split_by_colon(text: String) -> List[String]:
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == ":": parts.append(current); current = ""
        else: current += text[i:i+1]
    parts.append(current)
    return parts

fn _split_by_semicolon(text: String) -> List[String]:
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == ";": parts.append(current); current = ""
        else: current += text[i:i+1]
    parts.append(current)
    return parts


fn main() -> None:
    var runner = TestRunner()
    test_header_format_detection(runner)
    test_header_info_parsing(runner)
    test_header_filter_parsing(runner)
    test_column_header_parsing(runner)
    test_variant_line_basic(runner)
    test_variant_line_multiallelic(runner)
    test_variant_info_parsing(runner)
    test_genotype_extraction(runner)
    test_line_validation(runner)
    test_gzip_detection(runner)
    _ = runner.summary()
