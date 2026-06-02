"""
VCFForge 通用字符串和解析工具函数

消除各模块中重复的辅助函数定义（C1修复）。
提供字符串拆分、数值解析等通用功能。
"""

from collections import List, Dict


# ============================================================================
# 字符串拆分函数
# ============================================================================

fn split_by_tab(text: String) -> List[String]:
    """按制表符拆分字符串。"""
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

fn split_by_comma(text: String) -> List[String]:
    """按逗号拆分字符串。"""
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

fn split_by_semicolon(text: String) -> List[String]:
    """按分号拆分字符串。"""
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

fn split_by_colon(text: String) -> List[String]:
    """按冒号拆分字符串。"""
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == ":":
            parts.append(current)
            current = ""
        else:
            current += text[i:i+1]
    parts.append(current)
    return parts


# ============================================================================
# 数值解析函数
# ============================================================================

fn parse_int(s: String) -> Int:
    """
    解析整数（支持负号和空字符串验证）。

    Args:
        s: 整数字符串。

    Returns:
        解析后的整数值。
    """
    var result: Int = 0
    var negative: Bool = False
    var start: Int = 0
    var has_digits: Bool = False
    if len(s) > 0 and s[0:1] == "-":
        negative = True
        start = 1
    for i in range(start, len(s)):
        var ch: Int = ord(s[i:i+1]) - ord("0")
        if ch >= 0 and ch <= 9:
            result = result * 10 + ch
            has_digits = True
    if not has_digits:
        return 0
    if negative:
        result = -result
    return result

fn parse_float(s: String) -> Float64:
    """
    解析浮点数（支持科学计数法和负号）。

    Args:
        s: 浮点数字符串，如 "3.14", "-0.001", "1.5e-3"。

    Returns:
        解析后的浮点数值。
    """
    if len(s) == 0:
        return 0.0

    # 检测科学计数法
    var exp_pos: Int = -1
    for i in range(len(s)):
        var ch: String = s[i:i+1]
        if ch == "e" or ch == "E":
            exp_pos = i
            break

    if exp_pos >= 0:
        var mantissa_str: String = s[0:exp_pos]
        var exp_str: String = s[exp_pos+1:]
        var mantissa: Float64 = _parse_decimal(mantissa_str)
        var exponent: Int = parse_int(exp_str)
        var multiplier: Float64 = 1.0
        if exponent > 0:
            for i in range(exponent):
                multiplier *= 10.0
        elif exponent < 0:
            for i in range(-exponent):
                multiplier /= 10.0
        return mantissa * multiplier

    return _parse_decimal(s)

fn _parse_decimal(s: String) -> Float64:
    """解析十进制浮点数字符串。"""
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
        result = Float64(parse_int(int_part))
    if len(frac_part) > 0:
        var frac_val: Float64 = Float64(parse_int(frac_part))
        var divisor: Float64 = 1.0
        for i in range(len(frac_part)):
            divisor *= 10.0
        result += frac_val / divisor
    if negative:
        result = -result
    return result


# ============================================================================
# 字符串工具函数
# ============================================================================

fn starts_with(text: String, prefix: String) -> Bool:
    """检查字符串是否以指定前缀开头。"""
    if len(prefix) > len(text):
        return False
    for i in range(len(prefix)):
        if text[i:i+1] != prefix[i:i+1]:
            return False
    return True

fn ends_with(text: String, suffix: String) -> Bool:
    """检查字符串是否以指定后缀结尾。"""
    if len(suffix) > len(text):
        return False
    var start: Int = len(text) - len(suffix)
    for i in range(len(suffix)):
        if text[start + i:start + i + 1] != suffix[i:i+1]:
            return False
    return True

fn pad_right(text: String, width: Int) -> String:
    """右填充空格至指定宽度。"""
    var result: String = text
    while len(result) < width:
        result += " "
    return result

fn format_float(val: Float64, decimals: Int) -> String:
    """
    格式化浮点数为指定小数位数。

    Args:
        val: 浮点数值。
        decimals: 小数位数。

    Returns:
        格式化后的字符串。
    """
    var multiplier: Float64 = 1.0
    for i in range(decimals):
        multiplier *= 10.0
    var int_val: Int = Int(val * multiplier)
    if int_val < 0:
        int_val = 0
    var whole: Int = Int(Float64(int_val) / multiplier)
    var frac: Int = int_val - Int(Float64(whole) * multiplier)
    var frac_str: String = str(frac)
    while len(frac_str) < decimals:
        frac_str = "0" + frac_str
    return str(whole) + "." + frac_str

fn format_pct(val: Float64) -> String:
    """格式化百分比值。"""
    var pct: Int = Int(val * 100.0)
    if pct < 0:
        pct = 0
    return str(pct) + "%"


# ============================================================================
# 基因型辅助函数
# ============================================================================

fn extract_alleles(gt: String) -> List[String]:
    """从基因型字符串提取等位基因。"""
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

fn parse_info_field(info_str: String) -> Dict[String, String]:
    """解析VCF INFO字段为键值对字典。"""
    var result: Dict[String, String] = Dict[String, String]()
    var parts: List[String] = split_by_semicolon(info_str)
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
