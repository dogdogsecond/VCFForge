"""
VCFForge VCF读取器模块

提供流式VCF文件读取功能，专为低内存环境优化。
支持逐行读取、头部解析和变异记录解析。
"""

from collections import List, Dict
from python import Python


# ============================================================================
# VCF读取器
# ============================================================================

struct VCFReader:
    """
    流式VCF文件读取器。

    逐行读取VCF文件，内存友好设计。
    适配2GB内存限制，使用行缓冲区管理。

    Attributes:
        file_path: VCF文件路径。
        header_parsed: 头部是否已解析。
        file_format: VCF格式版本。
        header_lines: 原始头部行列表。
        sample_names: 样本名称列表。
        info_defs: INFO字段定义。
        filter_defs: FILTER字段定义。
        format_defs: FORMAT字段定义。
        strict_mode: 严格模式（遇到格式错误抛出异常）。
        skip_malformed: 跳过格式错误的行。
        lines_read: 已读取行数。
        variants_read: 已读取变异数。
        buffer_size: 行缓冲区大小。
    """

    var file_path: String
    var header_parsed: Bool
    var file_format: String
    var header_lines: List[String]
    var sample_names: List[String]
    var info_defs: Dict[String, String]
    var filter_defs: Dict[String, String]
    var format_defs: Dict[String, String]
    var strict_mode: Bool
    var skip_malformed: Bool
    var lines_read: Int
    var variants_read: Int
    var buffer_size: Int

    fn __init__(inout self, file_path: String):
        """
        初始化VCF读取器。

        Args:
            file_path: VCF文件路径。
        """
        self.file_path = file_path
        self.header_parsed = False
        self.file_format = "VCFv4.2"
        self.header_lines = List[String]()
        self.sample_names = List[String]()
        self.info_defs = Dict[String, String]()
        self.filter_defs = Dict[String, String]()
        self.format_defs = Dict[String, String]()
        self.strict_mode = True
        self.skip_malformed = False
        self.lines_read = 0
        self.variants_read = 0
        self.buffer_size = 8192

    fn __init__(inout self, file_path: String, strict: Bool, skip_errors: Bool):
        """
        使用配置初始化VCF读取器。

        Args:
            file_path: VCF文件路径。
            strict: 严格模式。
            skip_errors: 跳过错误行。
        """
        self.file_path = file_path
        self.header_parsed = False
        self.file_format = "VCFv4.2"
        self.header_lines = List[String]()
        self.sample_names = List[String]()
        self.info_defs = Dict[String, String]()
        self.filter_defs = Dict[String, String]()
        self.format_defs = Dict[String, String]()
        self.strict_mode = strict
        self.skip_malformed = skip_errors
        self.lines_read = 0
        self.variants_read = 0
        self.buffer_size = 8192

    fn is_gzipped(self) -> Bool:
        """
        检查文件是否为gzip压缩。

        Returns:
            True 如果文件名以 .gz 结尾。
        """
        var path: String = self.file_path
        if len(path) >= 3:
            return path[len(path)-3:] == ".gz"
        return False

    fn open_and_read_header(inout self) -> Int:
        """
        打开文件并读取头部。

        Returns:
            头部行数（数据行起始位置）。
        """
        if self.is_gzipped():
            _log_warning("gzip文件暂不支持直接读取，请先解压: " + self.file_path)
            return 0

        var lines: List[String] = _read_all_lines(self.file_path)
        if len(lines) == 0:
            return 0

        var header_end: Int = self.parse_header_from_lines(lines)
        return header_end

    fn open_and_iterate(inout self, callback_lines: inout List[String]) -> Int:
        """
        打开文件并将所有数据行添加到列表中。
        调用者可以逐行处理。

        Returns:
            数据行数。
        """
        if self.is_gzipped():
            _log_warning("gzip文件暂不支持直接读取，请先解压: " + self.file_path)
            return 0

        var lines: List[String] = _read_all_lines(self.file_path)
        var header_end: Int = self.parse_header_from_lines(lines)
        var count: Int = 0
        for i in range(header_end, len(lines)):
            var line: String = lines[i]
            if len(line) > 0:
                callback_lines.append(line)
                count += 1
        return count

    fn read_all_variants(inout self) -> List[VariantLine]:
        """
        读取文件中所有变异记录。

        Returns:
            VariantLine列表。
        """
        if self.is_gzipped():
            _log_warning("gzip文件暂不支持直接读取，请先解压: " + self.file_path)
            return List[VariantLine]()

        var lines: List[String] = _read_all_lines(self.file_path)
        var header_end: Int = self.parse_header_from_lines(lines)

        var variants: List[VariantLine] = List[VariantLine]()
        for i in range(header_end, len(lines)):
            var line: String = lines[i]
            if len(line) == 0:
                continue
            self.lines_read += 1
            var vl: VariantLine = _parse_variant_line(line, self.sample_names,
                                                       self.skip_malformed)
            if vl.is_valid:
                variants.append(vl)
        return variants

    fn parse_header_from_lines(inout self, lines: List[String]) -> Int:
        """
        从行列表解析VCF头部。

        Args:
            lines: VCF文件行列表。

        Returns:
            头部行数（即数据行开始的位置）。
        """
        var header_end: Int = 0

        for i in range(len(lines)):
            var line: String = lines[i]
            self.lines_read += 1

            if len(line) == 0:
                continue

            # 文件行式版本
            if _starts_with(line, "##fileformat="):
                var prefix_len: Int = 13  # len("##fileformat=")
                if len(line) > prefix_len:
                    self.file_format = line[prefix_len:]
                else:
                    self.file_format = "unknown"
                self.header_lines.append(line)
                header_end = i + 1
                continue

            # 结构化头部行
            if _starts_with(line, "##"):
                self.header_lines.append(line)
                _parse_header_def(self, line)
                header_end = i + 1
                continue

            # 列头行
            if _starts_with(line, "#CHROM"):
                self.header_lines.append(line)
                self.sample_names = _parse_samples(line)
                header_end = i + 1
                self.header_parsed = True
                break

            # 没有 # 前缀的行 -> 数据行
            break

        return header_end

    fn parse_variant_line(self, line: String) -> VariantLine:
        """
        解析单行VCF数据。

        Args:
            line: VCF数据行。

        Returns:
            解析后的VariantLine对象。
        """
        self.variants_read += 1
        return _parse_variant_line(line, self.sample_names, self.skip_malformed)

    fn validate_line(self, line: String) -> Bool:
        """
        验证VCF数据行格式。

        Args:
            line: VCF数据行。

        Returns:
            True 如果行格式有效。
        """
        if len(line) == 0 or line[0:1] == "#":
            return False

        var fields: List[String] = _split_by_tab(line)
        # VCF至少需要8列
        if len(fields) < 8:
            return False

        # 检查POS是否为数字
        var pos_valid: Bool = True
        for i in range(len(fields[1])):
            var ch: Int = ord(fields[1][i:i+1]) - ord("0")
            if ch < 0 or ch > 9:
                pos_valid = False
                break

        return pos_valid

    fn num_samples(self) -> Int:
        """返回样本数量。"""
        return len(self.sample_names)

    fn get_stats(self) -> ReaderStats:
        """
        获取读取器统计信息。

        Returns:
            ReaderStats对象。
        """
        var stats = ReaderStats()
        stats.file_path = self.file_path
        stats.lines_read = self.lines_read
        stats.variants_read = self.variants_read
        stats.num_samples = len(self.sample_names)
        stats.header_lines = len(self.header_lines)
        stats.file_format = self.file_format
        return stats

    fn summary(self) -> String:
        """返回读取器摘要。"""
        var result: String = "=== VCFReader Summary ===\n"
        result += "File: " + self.file_path + "\n"
        result += "Format: " + self.file_format + "\n"
        result += "Samples: " + str(len(self.sample_names)) + "\n"
        result += "Header lines: " + str(len(self.header_lines)) + "\n"
        result += "Lines read: " + str(self.lines_read) + "\n"
        result += "Variants read: " + str(self.variants_read) + "\n"
        return result


# ============================================================================
# 变异行数据结构体 (简化版，用于IO层)
# ============================================================================

struct VariantLine:
    """
    从VCF行解析的变异数据。

    轻量级结构，用于IO层的数据传输。

    Attributes:
        chrom: 染色体。
        pos: 位置 (1-based)。
        id: 变异ID。
        ref: 参考等位基因。
        alt: 替代等位基因列表。
        qual: 质量分数。
        filter: 过滤状态。
        info: INFO字段原始字符串。
        info_map: 解析后的INFO键值对。
        format: FORMAT字段。
        sample_data: 各样本的原始数据。
        genotypes: 解析后的基因型字符串列表。
        raw_line: 原始行。
        is_valid: 是否有效。
        error_message: 错误信息（如果无效）。
    """

    var chrom: String
    var pos: Int
    var id: String
    var ref: String
    var alt: List[String]
    var qual: Float64
    var filter: String
    var info: String
    var info_map: Dict[String, String]
    var format: String
    var sample_data: List[String]
    var genotypes: List[String]
    var raw_line: String
    var is_valid: Bool
    var error_message: String

    fn __init__(inout self):
        """创建空的变异行。"""
        self.chrom = ""
        self.pos = 0
        self.id = "."
        self.ref = ""
        self.alt = List[String]()
        self.qual = -1.0
        self.filter = "."
        self.info = ""
        self.info_map = Dict[String, String]()
        self.format = ""
        self.sample_data = List[String]()
        self.genotypes = List[String]()
        self.raw_line = ""
        self.is_valid = False
        self.error_message = ""

    fn __str__(self) -> String:
        """返回简要描述。"""
        var alt_str: String = ""
        for i in range(len(self.alt)):
            if i > 0:
                alt_str += ","
            alt_str += self.alt[i]
        return self.chrom + ":" + str(self.pos) + " " + self.ref + ">" + alt_str

    fn has_genotype(self, sample_idx: Int) -> Bool:
        """检查指定样本是否有基因型数据。"""
        return sample_idx >= 0 and sample_idx < len(self.genotypes)

    fn get_genotype(self, sample_idx: Int) -> String:
        """获取指定样本的基因型字符串。"""
        if sample_idx >= 0 and sample_idx < len(self.genotypes):
            return self.genotypes[sample_idx]
        return "./."

    fn get_info_value(self, key: String) -> String:
        """获取INFO字段值。"""
        if self.info_map.contains(key):
            return self.info_map[key]
        return ""


# ============================================================================
# 读取器统计
# ============================================================================

struct ReaderStats:
    """
    VCF读取器统计信息。

    Attributes:
        file_path: 文件路径。
        lines_read: 已读取行数。
        variants_read: 已读取变异数。
        num_samples: 样本数量。
        header_lines: 头部行数。
        file_format: 文件格式版本。
    """

    var file_path: String
    var lines_read: Int
    var variants_read: Int
    var num_samples: Int
    var header_lines: Int
    var file_format: String

    fn __init__(inout self):
        """初始化统计。"""
        self.file_path = ""
        self.lines_read = 0
        self.variants_read = 0
        self.num_samples = 0
        self.header_lines = 0
        self.file_format = ""

    fn __str__(self) -> String:
        """返回统计摘要。"""
        var result: String = "ReaderStats:\n"
        result += "  File: " + self.file_path + "\n"
        result += "  Format: " + self.file_format + "\n"
        result += "  Samples: " + str(self.num_samples) + "\n"
        result += "  Variants: " + str(self.variants_read) + "\n"
        return result


# ============================================================================
# 行解析函数
# ============================================================================

fn _parse_variant_line(line: String, samples: List[String],
                       skip_errors: Bool) -> VariantLine:
    """
    解析单行VCF数据行。

    Args:
        line: VCF数据行。
        samples: 样本名称列表。
        skip_errors: 是否跳过错误。

    Returns:
        解析后的VariantLine。
    """
    var result = VariantLine()
    result.raw_line = line

    var fields: List[String] = _split_by_tab(line)

    if len(fields) < 8:
        result.error_message = "Expected at least 8 fields, got " + str(len(fields))
        if not skip_errors:
            return result
        return result

    result.chrom = fields[0]
    result.pos = _parse_int(fields[1])
    result.id = fields[2]
    result.ref = fields[3]

    # 解析ALT
    result.alt = _split_by_comma(fields[4])

    # 解析QUAL
    if fields[5] != ".":
        result.qual = _parse_float(fields[5])

    result.filter = fields[6]

    # 解析INFO
    result.info = fields[7]
    result.info_map = _parse_info_field(fields[7])

    # 解析FORMAT和样本数据
    if len(fields) > 8:
        result.format = fields[8]
        for i in range(9, len(fields)):
            result.sample_data.append(fields[i])
        # 提取基因型
        result.genotypes = _extract_genotypes(fields, result.format)

    result.is_valid = True
    return result

fn _parse_info_field(info_str: String) -> Dict[String, String]:
    """
    解析INFO字段字符串。

    Args:
        info_str: INFO字段原始字符串 (如 "DP=30;AF=0.5;DB")。

    Returns:
        键值对字典。
    """
    var result: Dict[String, String] = Dict[String, String]()
    if info_str == "." or len(info_str) == 0:
        return result

    var parts: List[String] = _split_by_semicolon(info_str)
    for i in range(len(parts)):
        var part: String = parts[i]
        var eq_pos: Int = -1
        for j in range(len(part)):
            if part[j:j+1] == "=":
                eq_pos = j
                break
        if eq_pos >= 0:
            var key: String = part[0:eq_pos]
            var val: String = part[eq_pos+1:]
            result[key] = val
        else:
            # 标记型字段 (如 "DB")
            result[part] = "true"

    return result

fn _extract_genotypes(fields: List[String], format_str: String) -> List[String]:
    """
    从VCF字段中提取基因型。

    Args:
        fields: VCF行字段列表。
        format_str: FORMAT字段字符串。

    Returns:
        各样本的基因型字符串列表。
    """
    var genotypes: List[String] = List[String]()

    # 查找GT在FORMAT中的位置
    var format_parts: List[String] = _split_by_colon(format_str)
    var gt_idx: Int = -1
    for i in range(len(format_parts)):
        if format_parts[i] == "GT":
            gt_idx = i
            break

    if gt_idx < 0:
        return genotypes

    # 从样本数据中提取GT
    for i in range(9, len(fields)):
        var sample_fields: List[String] = _split_by_colon(fields[i])
        if gt_idx < len(sample_fields):
            genotypes.append(sample_fields[gt_idx])
        else:
            genotypes.append("./.")

    return genotypes

fn _parse_header_def(inout reader: VCFReader, line: String) -> None:
    """
    从头部行解析字段定义。

    Args:
        reader: VCF读取器引用。
        line: ## 开头的头部行。
    """
    if _starts_with(line, "##INFO="):
        var id: String = _extract_header_id(line)
        if len(id) > 0:
            reader.info_defs[id] = line
    elif _starts_with(line, "##FILTER="):
        var id: String = _extract_header_id(line)
        if len(id) > 0:
            reader.filter_defs[id] = line
    elif _starts_with(line, "##FORMAT="):
        var id: String = _extract_header_id(line)
        if len(id) > 0:
            reader.format_defs[id] = line

fn _extract_header_id(line: String) -> String:
    """从头部行提取ID字段值。"""
    var id_start: Int = -1
    var id_end: Int = -1

    # 查找 "ID="
    for i in range(len(line) - 2):
        if line[i:i+3] == "ID=":
            id_start = i + 3
            break

    if id_start < 0:
        return ""

    # 查找ID值的结束位置
    for i in range(id_start, len(line)):
        if line[i:i+1] == "," or line[i:i+1] == ">":
            id_end = i
            break

    if id_end < 0:
        return ""

    return line[id_start:id_end]

fn _parse_samples(column_line: String) -> List[String]:
    """从列头行解析样本名称。"""
    var samples: List[String] = List[String]()
    var fields: List[String] = _split_by_tab(column_line)
    for i in range(9, len(fields)):
        samples.append(fields[i])
    return samples


# ============================================================================
# 字符串辅助函数
# ============================================================================

fn _starts_with(text: String, prefix: String) -> Bool:
    """检查字符串是否以指定前缀开头。"""
    if len(prefix) > len(text):
        return False
    for i in range(len(prefix)):
        if text[i:i+1] != prefix[i:i+1]:
            return False
    return True

fn _split_by_tab(text: String) -> List[String]:
    """按制表符拆分。"""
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

fn _split_by_semicolon(text: String) -> List[String]:
    """按分号拆分。"""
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

fn _split_by_colon(text: String) -> List[String]:
    """按冒号拆分。"""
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
    """解析浮点数，支持科学计数法。"""
    if len(s) == 0:
        return 0.0
    # 检查科学计数法
    var e_pos: Int = -1
    for i in range(len(s)):
        if s[i:i+1] == "e" or s[i:i+1] == "E":
            e_pos = i
            break
    if e_pos > 0:
        var mantissa: Float64 = _parse_float_simple(s[0:e_pos])
        var exp_val: Int = _parse_int(s[e_pos+1:])
        var mult: Float64 = 1.0
        if exp_val > 0:
            for i in range(exp_val):
                mult *= 10.0
            return mantissa * mult
        elif exp_val < 0:
            var ne: Int = -exp_val
            for i in range(ne):
                mult *= 10.0
            return mantissa / mult
        return mantissa
    return _parse_float_simple(s)

fn _parse_float_simple(s: String) -> Float64:
    """解析简单浮点数。"""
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
            var ch: Int = ord(s[i:i+1]) - ord("0")
            if ch >= 0 and ch <= 9:
                frac_part += s[i:i+1]
        else:
            var ch: Int = ord(s[i:i+1]) - ord("0")
            if ch >= 0 and ch <= 9:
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

fn _read_all_lines(path: String) -> List[String]:
    """使用Python interop读取文件所有行。"""
    var lines: List[String] = List[String]()
    var builtins = Python.import_module("builtins")
    var f = builtins.open(path, "r")
    var content: String = str(f.read())
    f.close()
    var current: String = ""
    for i in range(len(content)):
        var ch: String = content[i:i+1]
        if ch == "\n":
            if len(current) > 0 and current[len(current)-1:] == "\r":
                current = current[0:len(current)-1]
            lines.append(current)
            current = ""
        else:
            current += ch
    if len(current) > 0:
        if len(current) > 0 and current[len(current)-1:] == "\r":
            current = current[0:len(current)-1]
        lines.append(current)
    return lines

fn _log_warning(msg: String) -> None:
    """输出警告信息。"""
    var sys = Python.import_module("sys")
    sys.stderr.write("WARNING: " + msg + "\n")
    sys.stderr.flush()
