"""
VCFForge 快速入门脚本

演示VCFForge的基本使用方法。
"""

from collections import List, Dict


fn main() -> None:
    """快速入门演示。"""
    _print("=== VCFForge 快速入门 ===")
    _print("")

    # 1. 显示版本信息
    _print("1. 版本信息")
    _print("   VCFForge v0.1.0")
    _print("")

    # 2. 解析示例VCF
    _print("2. 解析示例VCF数据")
    var sample_lines: List[String] = _get_sample_data()
    _print("   变异数量: " + str(len(sample_lines)))
    _print("")

    # 3. 过滤演示
    _print("3. 质量过滤演示 (QUAL >= 30)")
    var pass_count: Int = 0
    for i in range(len(sample_lines)):
        var fields: List[String] = _split_by_tab(sample_lines[i])
        if len(fields) >= 6 and fields[5] != ".":
            var qual: Float64 = _parse_float(fields[5])
            if qual >= 30.0:
                pass_count += 1
    _print("   通过过滤: " + str(pass_count) + "/" + str(len(sample_lines)))
    _print("")

    # 4. 统计演示
    _print("4. 变异类型统计")
    var snp_count: Int = 0
    var indel_count: Int = 0
    for i in range(len(sample_lines)):
        var fields: List[String] = _split_by_tab(sample_lines[i])
        if len(fields) >= 5:
            var ref: String = fields[3]
            var alt: String = fields[4]
            if len(ref) == 1 and len(alt) == 1:
                snp_count += 1
            else:
                indel_count += 1
    _print("   SNPs: " + str(snp_count))
    _print("   INDELs: " + str(indel_count))
    _print("")

    _print("快速入门完成!")
    _print("使用 vcfforge --help 查看完整帮助信息")


fn _get_sample_data() -> List[String]:
    """获取示例变异数据。"""
    var lines: List[String] = List[String]()
    lines.append("chr1\t100\trs001\tA\tG\t50.0\tPASS\tDP=30")
    lines.append("chr1\t200\trs002\tC\tT\t45.0\tPASS\tDP=25")
    lines.append("chr1\t300\t.\tG\tA\t20.0\tLowQual\tDP=8")
    lines.append("chr2\t100\trs003\tT\tC\t60.0\tPASS\tDP=40")
    lines.append("chr1\t400\t.\tAT\tA\t40.0\tPASS\tDP=18")
    return lines

fn _print(msg: String) -> None:
    """输出信息。"""
    _ = msg

fn _split_by_tab(text: String) -> List[String]:
    var parts: List[String] = List[String]()
    var c: String = ""
    for i in range(len(text)):
        if text[i:i+1] == "\t": parts.append(c); c = ""
        else: c += text[i:i+1]
    parts.append(c)
    return parts

fn _parse_float(s: String) -> Float64:
    var int_part: String = ""
    var frac_part: String = ""
    var in_frac: Bool = False
    var start: Int = 0
    for i in range(start, len(s)):
        if s[i:i+1] == ".": in_frac = True
        elif in_frac: frac_part += s[i:i+1]
        else: int_part += s[i:i+1]
    var result: Float64 = 0.0
    if len(int_part) > 0:
        var v: Int = 0
        for i in range(len(int_part)):
            v = v * 10 + (ord(int_part[i:i+1]) - ord("0"))
        result = Float64(v)
    return result
