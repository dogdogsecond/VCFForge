"""
VCFForge VCF写入器模块

提供VCF和TSV格式的输出功能。
支持标准VCF输出和表格化TSV输出。
"""

from collections import List, Dict
from python import Python


# ============================================================================
# VCF写入器
# ============================================================================

struct VCFWriter:
    """
    VCF格式文件写入器。

    输出标准VCF格式文件。

    Attributes:
        output_path: 输出文件路径。
        file_format: VCF格式版本。
        samples: 样本名称列表。
        header_written: 头部是否已写入。
        variants_written: 已写入变异数。
        include_header: 是否包含头部。
    """

    var output_path: String
    var file_format: String
    var samples: List[String]
    var header_written: Bool
    var variants_written: Int
    var include_header: Bool

    fn __init__(inout self, output_path: String):
        """
        初始化VCF写入器。

        Args:
            output_path: 输出文件路径。
        """
        self.output_path = output_path
        self.file_format = "VCFv4.2"
        self.samples = List[String]()
        self.header_written = False
        self.variants_written = 0
        self.include_header = True

    fn __init__(inout self, output_path: String, samples: List[String]):
        """
        使用样本列表初始化。

        Args:
            output_path: 输出文件路径。
            samples: 样本名称列表。
        """
        self.output_path = output_path
        self.file_format = "VCFv4.2"
        self.samples = samples
        self.header_written = False
        self.variants_written = 0
        self.include_header = True

    fn generate_header(self) -> String:
        """
        生成VCF头部文本。

        Returns:
            VCF头部字符串。
        """
        var header: String = "##fileformat=" + self.file_format + "\n"
        header += "##source=VCFForge\n"

        # 基本INFO字段
        header += "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total read depth\">\n"
        header += "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n"
        header += "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n"
        header += "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles\">\n"
        header += "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS mapping quality\">\n"

        # FILTER字段
        header += "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
        header += "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
        header += "##FILTER=<ID=LowDP,Description=\"Low depth\">\n"
        header += "##FILTER=<ID=HighDP,Description=\"High depth\">\n"

        # FORMAT字段
        header += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        header += "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n"
        header += "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
        header += "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
        header += "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">\n"

        # 列头
        header += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        if len(self.samples) > 0:
            header += "\tFORMAT"
            for i in range(len(self.samples)):
                header += "\t" + self.samples[i]
        header += "\n"

        return header

    fn format_variant_line(self, chrom: String, pos: Int, id: String,
                          ref: String, alt: String, qual: Float64,
                          filter: String, info: String,
                          genotypes: List[String]) -> String:
        """
        格式化单条变异记录为VCF行。

        Args:
            chrom: 染色体。
            pos: 位置。
            id: 变异ID。
            ref: 参考等位基因。
            alt: 替代等位基因。
            qual: 质量分数。
            filter: 过滤状态。
            info: INFO字段。
            genotypes: 基因型列表。

        Returns:
            VCF格式行字符串。
        """
        var qual_str: String = "."
        if qual >= 0.0:
            qual_str = _format_float(qual, 2)

        var line: String = (
            chrom + "\t" + str(pos) + "\t" + id + "\t" +
            ref + "\t" + alt + "\t" + qual_str + "\t" +
            filter + "\t" + info
        )

        if len(genotypes) > 0:
            line += "\tGT"
            for i in range(len(genotypes)):
                line += "\t" + genotypes[i]

        return line

    fn summary(self) -> String:
        """返回写入器摘要。"""
        var result: String = "=== VCFWriter Summary ===\n"
        result += "Output: " + self.output_path + "\n"
        result += "Format: " + self.file_format + "\n"
        result += "Samples: " + str(len(self.samples)) + "\n"
        result += "Variants written: " + str(self.variants_written) + "\n"
        return result

    fn write_header(self) -> None:
        """将VCF头部写入文件。"""
        if self.header_written:
            return
        var header: String = self.generate_header()
        _write_text(self.output_path, header, False)
        self.header_written = True

    fn write_variant(self, line: String) -> None:
        """将一条变异行写入文件。"""
        if not self.header_written:
            self.write_header()
        _write_text(self.output_path, line + "\n", True)
        self.variants_written += 1

    fn write_all(self, header: String, variant_lines: List[String]) -> None:
        """一次性写入头部和所有变异行。"""
        var content: String = header
        for i in range(len(variant_lines)):
            content += variant_lines[i] + "\n"
        _write_text(self.output_path, content, False)
        self.variants_written = len(variant_lines)
        self.header_written = True


# ============================================================================
# TSV写入器
# ============================================================================

struct TSVWriter:
    """
    TSV表格化格式写入器。

    将VCF变异记录输出为扁平化的表格格式。

    Attributes:
        output_path: 输出文件路径。
        columns: 要输出的列名列表。
        delimiter: 字段分隔符。
        include_header: 是否输出列头。
        rows_written: 已写入行数。
    """

    var output_path: String
    var columns: List[String]
    var delimiter: String
    var include_header: Bool
    var rows_written: Int

    fn __init__(inout self, output_path: String):
        """初始化TSV写入器。"""
        self.output_path = output_path
        self.columns = _default_columns()
        self.delimiter = "\t"
        self.include_header = True
        self.rows_written = 0

    fn set_columns(inout self, columns: List[String]) -> None:
        """设置输出列。"""
        self.columns = columns

    fn generate_header_line(self) -> String:
        """生成列头行。"""
        var line: String = ""
        for i in range(len(self.columns)):
            if i > 0:
                line += self.delimiter
            line += self.columns[i]
        return line

    fn format_variant_as_tsv(self, chrom: String, pos: Int, id: String,
                             ref: String, alt: String, qual: Float64,
                             filter: String, info_map: Dict[String, String],
                             genotypes: List[String]) -> String:
        """
        将变异记录格式化为TSV行。

        Args:
            chrom: 染色体。
            pos: 位置。
            id: 变异ID。
            ref: 参考等位基因。
            alt: 替代等位基因。
            qual: 质量分数。
            filter: 过滤状态。
            info_map: INFO字段映射。
            genotypes: 基因型列表。

        Returns:
            TSV格式行。
        """
        var values: List[String] = List[String]()

        for i in range(len(self.columns)):
            var col: String = self.columns[i]
            if col == "CHROM":
                values.append(chrom)
            elif col == "POS":
                values.append(str(pos))
            elif col == "ID":
                values.append(id)
            elif col == "REF":
                values.append(ref)
            elif col == "ALT":
                values.append(alt)
            elif col == "QUAL":
                if qual >= 0.0:
                    values.append(_format_float(qual, 2))
                else:
                    values.append(".")
            elif col == "FILTER":
                values.append(filter)
            elif col == "DP":
                values.append(_get_info_or_dot(info_map, "DP"))
            elif col == "AF":
                values.append(_get_info_or_dot(info_map, "AF"))
            elif col == "AC":
                values.append(_get_info_or_dot(info_map, "AC"))
            elif col == "MQ":
                values.append(_get_info_or_dot(info_map, "MQ"))
            elif col == "GT":
                if len(genotypes) > 0:
                    var gt_str: String = ""
                    for j in range(len(genotypes)):
                        if j > 0:
                            gt_str += ","
                        gt_str += genotypes[j]
                    values.append(gt_str)
                else:
                    values.append(".")
            else:
                # 自定义INFO字段
                values.append(_get_info_or_dot(info_map, col))

        var line: String = ""
        for i in range(len(values)):
            if i > 0:
                line += self.delimiter
            line += values[i]
        return line

    fn summary(self) -> String:
        """返回写入器摘要。"""
        var result: String = "=== TSVWriter Summary ===\n"
        result += "Output: " + self.output_path + "\n"
        result += "Columns: " + str(len(self.columns)) + "\n"
        result += "Rows written: " + str(self.rows_written) + "\n"
        return result

    fn write_header_line(self) -> None:
        """将列头写入文件。"""
        var line: String = self.generate_header_line()
        _write_text(self.output_path, line + "\n", False)

    fn write_row(self, line: String) -> None:
        """将一行TSV数据写入文件。"""
        _write_text(self.output_path, line + "\n", True)
        self.rows_written += 1

    fn write_all_rows(self, lines: List[String]) -> None:
        """写入列头和所有数据行。"""
        var content: String = self.generate_header_line() + "\n"
        for i in range(len(lines)):
            content += lines[i] + "\n"
        _write_text(self.output_path, content, False)
        self.rows_written = len(lines)


# ============================================================================
# JSON输出格式化器
# ============================================================================

struct JSONFormatter:
    """
    JSON格式输出器。

    将变异记录转换为JSON格式。

    Attributes:
        pretty_print: 是否美化输出。
        indent: 缩进空格数。
    """

    var pretty_print: Bool
    var indent: Int

    fn __init__(inout self):
        """初始化JSON格式化器。"""
        self.pretty_print = True
        self.indent = 2

    fn format_variant(self, chrom: String, pos: Int, id: String,
                     ref: String, alt: String, qual: Float64,
                     filter: String, info_map: Dict[String, String],
                     genotypes: List[String]) -> String:
        """
        将变异记录格式化为JSON字符串。

        Args:
            chrom: 染色体。
            pos: 位置。
            id: 变异ID。
            ref: 参考等位基因。
            alt: 替代等位基因。
            qual: 质量分数。
            filter: 过滤状态。
            info_map: INFO字段映射。
            genotypes: 基因型列表。

        Returns:
            JSON格式字符串。
        """
        var nl: String = ""
        var sp: String = ""
        if self.pretty_print:
            nl = "\n"
            sp = " "

        var result: String = "{" + nl

        # 基本字段
        result += _json_indent(1, self.indent) + "\"chrom\":" + sp + "\"" + _json_escape(chrom) + "\"," + nl
        result += _json_indent(1, self.indent) + "\"pos\":" + sp + str(pos) + "," + nl
        result += _json_indent(1, self.indent) + "\"id\":" + sp + "\"" + _json_escape(id) + "\"," + nl
        result += _json_indent(1, self.indent) + "\"ref\":" + sp + "\"" + _json_escape(ref) + "\"," + nl
        result += _json_indent(1, self.indent) + "\"alt\":" + sp + "\"" + _json_escape(alt) + "\"," + nl

        if qual >= 0.0:
            result += _json_indent(1, self.indent) + "\"qual\":" + sp + _format_float(qual, 2) + "," + nl
        else:
            result += _json_indent(1, self.indent) + "\"qual\":" + sp + "null," + nl

        result += _json_indent(1, self.indent) + "\"filter\":" + sp + "\"" + _json_escape(filter) + "\"," + nl

        # INFO字段
        result += _json_indent(1, self.indent) + "\"info\":" + sp + "{" + nl
        var info_keys: List[String] = List[String]()
        for key in info_map:
            info_keys.append(key)
        for i in range(len(info_keys)):
            var comma: String = ","
            if i == len(info_keys) - 1:
                comma = ""
            result += _json_indent(2, self.indent) + "\"" + _json_escape(info_keys[i]) + "\":" + sp + "\"" + _json_escape(info_map[info_keys[i]]) + "\"" + comma + nl
        result += _json_indent(1, self.indent) + "}," + nl

        # 基因型
        result += _json_indent(1, self.indent) + "\"genotypes\":" + sp + "["
        for i in range(len(genotypes)):
            if i > 0:
                result += ","
            result += "\"" + _json_escape(genotypes[i]) + "\""
        result += "]" + nl

        result += "}"
        return result


# ============================================================================
# 辅助函数
# ============================================================================

fn _default_columns() -> List[String]:
    """返回默认的TSV输出列。"""
    var cols: List[String] = List[String]()
    cols.append("CHROM")
    cols.append("POS")
    cols.append("ID")
    cols.append("REF")
    cols.append("ALT")
    cols.append("QUAL")
    cols.append("FILTER")
    cols.append("DP")
    cols.append("AF")
    cols.append("GT")
    return cols

fn _get_info_or_dot(info_map: Dict[String, String], key: String) -> String:
    """获取INFO字段值，不存在返回'.'。"""
    if info_map.contains(key):
        return info_map[key]
    return "."

fn _json_indent(level: Int, spaces: Int) -> String:
    """生成JSON缩进。"""
    var result: String = ""
    var total: Int = level * spaces
    for i in range(total):
        result += " "
    return result

fn _format_float(val: Float64, decimals: Int) -> String:
    """格式化浮点数，支持任意小数位数。"""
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

fn _write_text(path: String, text: String, append: Bool) -> None:
    """使用Python interop写入文本到文件。"""
    var builtins = Python.import_module("builtins")
    var mode: String = "w"
    if append:
        mode = "a"
    var f = builtins.open(path, mode)
    f.write(text)
    f.close()

fn _json_escape(s: String) -> String:
    """转义JSON字符串中的特殊字符。"""
    var result: String = ""
    for i in range(len(s)):
        var ch: String = s[i:i+1]
        if ch == "\"":
            result += "\\\""
        elif ch == "\\":
            result += "\\\\"
        elif ch == "\n":
            result += "\\n"
        elif ch == "\t":
            result += "\\t"
        elif ch == "\r":
            result += "\\r"
        else:
            result += ch
    return result
