"""
VCFForge BED文件读写模块

提供BED格式基因组区间文件的读取和写入功能。
用于区间过滤和区域选择。
"""

from collections import List, Dict


# ============================================================================
# BED区间数据结构
# ============================================================================

struct BEDRecord:
    """
    BED格式记录。

    Attributes:
        chrom: 染色体名称。
        start: 起始位置 (0-based, inclusive)。
        end: 结束位置 (0-based, exclusive)。
        name: 区间名称。
        score: 分数。
        strand: 链方向 ('+', '-', '.')。
        thick_start: 粗显示起始。
        thick_end: 粗显示结束。
        item_rgb: 颜色。
        extra_fields: 额外字段。
    """

    var chrom: String
    var start: Int
    var end: Int
    var name: String
    var score: Float64
    var strand: String
    var thick_start: Int
    var thick_end: Int
    var item_rgb: String
    var extra_fields: List[String]

    fn __init__(inout self, chrom: String, start: Int, end: Int):
        """使用基本字段初始化。"""
        self.chrom = chrom
        self.start = start
        self.end = end
        self.name = "."
        self.score = 0.0
        self.strand = "."
        self.thick_start = 0
        self.thick_end = 0
        self.item_rgb = "0"
        self.extra_fields = List[String]()

    fn __init__(inout self, chrom: String, start: Int, end: Int, name: String,
                score: Float64, strand: String):
        """使用完整字段初始化。"""
        self.chrom = chrom
        self.start = start
        self.end = end
        self.name = name
        self.score = score
        self.strand = strand
        self.thick_start = 0
        self.thick_end = 0
        self.item_rgb = "0"
        self.extra_fields = List[String]()

    fn __str__(self) -> String:
        """返回BED记录字符串。"""
        return self.chrom + "\t" + str(self.start) + "\t" + str(self.end) + "\t" + self.name

    fn length(self) -> Int:
        """返回区间长度。"""
        return self.end - self.start

    fn contains_position(self, chrom: String, pos: Int) -> Bool:
        """
        检查区间是否包含指定位置。

        Args:
            chrom: 染色体名称。
            pos: 0-based 位置。

        Returns:
            True 如果位置在区间内。
        """
        return self.chrom == chrom and pos >= self.start and pos < self.end

    fn overlaps_record(self, other: BEDRecord) -> Bool:
        """
        检查是否与另一个BED记录重叠。

        Args:
            other: 另一个BED记录。

        Returns:
            True 如果重叠。
        """
        if self.chrom != other.chrom:
            return False
        return self.start < other.end and other.start < self.end


# ============================================================================
# BED读取器
# ============================================================================

struct BEDReader:
    """
    BED文件读取器。

    支持BED3到BED12格式。

    Attributes:
        file_path: BED文件路径。
        records: 读取的记录列表。
        lines_read: 已读取行数。
        skipped_lines: 跳过的行数。
    """

    var file_path: String
    var records: List[BEDRecord]
    var lines_read: Int
    var skipped_lines: Int

    fn __init__(inout self, file_path: String):
        """初始化BED读取器。"""
        self.file_path = file_path
        self.records = List[BEDRecord]()
        self.lines_read = 0
        self.skipped_lines = 0

    fn parse_line(self, line: String) -> BEDRecord:
        """
        解析单行BED数据。

        Args:
            line: BED格式行。

        Returns:
            解析后的BEDRecord。
        """
        var fields: List[String] = _split_by_tab(line)

        if len(fields) < 3:
            var empty = BEDRecord("", 0, 0)
            empty.name = "INVALID"
            return empty

        var chrom: String = fields[0]
        var start: Int = _parse_int(fields[1])
        var end: Int = _parse_int(fields[2])

        var record = BEDRecord(chrom, start, end)

        if len(fields) > 3:
            record.name = fields[3]
        if len(fields) > 4:
            record.score = _parse_float(fields[4])
        if len(fields) > 5:
            record.strand = fields[5]
        if len(fields) > 6:
            record.thick_start = _parse_int(fields[6])
        if len(fields) > 7:
            record.thick_end = _parse_int(fields[7])
        if len(fields) > 8:
            record.item_rgb = fields[8]

        # 收集额外字段
        for i in range(9, len(fields)):
            record.extra_fields.append(fields[i])

        return record

    fn parse_lines(self, lines: List[String]) -> None:
        """
        解析多行BED数据。

        自动跳过注释行和track/browser行。

        Args:
            lines: BED行列表。
        """
        for i in range(len(lines)):
            self.lines_read += 1
            var line: String = lines[i]

            # 跳过空行
            if len(line) == 0:
                self.skipped_lines += 1
                continue

            # 跳过注释行
            if line[0:1] == "#":
                self.skipped_lines += 1
                continue

            # 跳过track和browser行
            if _starts_with(line, "track") or _starts_with(line, "browser"):
                self.skipped_lines += 1
                continue

            self.records.append(self.parse_line(line))

    fn get_by_chrom(self, chrom: String) -> List[BEDRecord]:
        """
        获取指定染色体的所有记录。

        Args:
            chrom: 染色体名称。

        Returns:
            BED记录列表。
        """
        var results: List[BEDRecord] = List[BEDRecord]()
        for i in range(len(self.records)):
            if self.records[i].chrom == chrom:
                results.append(self.records[i])
        return results

    fn find_overlapping(self, chrom: String, pos: Int) -> List[BEDRecord]:
        """
        查找包含指定位置的所有BED记录。

        Args:
            chrom: 染色体名称。
            pos: 0-based 位置。

        Returns:
            重叠的BED记录列表。
        """
        var results: List[BEDRecord] = List[BEDRecord]()
        for i in range(len(self.records)):
            if self.records[i].contains_position(chrom, pos):
                results.append(self.records[i])
        return results

    fn total_coverage(self) -> Int:
        """
        计算总覆盖碱基数。

        Returns:
            总碱基数。
        """
        var total: Int = 0
        for i in range(len(self.records)):
            total += self.records[i].length()
        return total

    fn chroms(self) -> List[String]:
        """获取所有涉及的染色体。"""
        var result: List[String] = List[String]()
        var seen: Dict[String, Bool] = Dict[String, Bool]()
        for i in range(len(self.records)):
            var chrom: String = self.records[i].chrom
            if not seen.contains(chrom):
                seen[chrom] = True
                result.append(chrom)
        return result

    fn num_records(self) -> Int:
        """返回记录数量。"""
        return len(self.records)

    fn summary(self) -> String:
        """返回读取器摘要。"""
        var result: String = "=== BEDReader Summary ===\n"
        result += "File: " + self.file_path + "\n"
        result += "Records: " + str(len(self.records)) + "\n"
        result += "Lines read: " + str(self.lines_read) + "\n"
        result += "Skipped: " + str(self.skipped_lines) + "\n"
        result += "Coverage: " + str(self.total_coverage()) + " bp\n"
        return result


# ============================================================================
# BED写入器
# ============================================================================

struct BEDWriter:
    """
    BED文件写入器。

    Attributes:
        output_path: 输出文件路径。
        bed_format: BED列数 (3, 4, 5, 6, 12)。
        records_written: 已写入记录数。
        include_track: 是否包含track行。
        track_name: track名称。
    """

    var output_path: String
    var bed_format: Int
    var records_written: Int
    var include_track: Bool
    var track_name: String

    fn __init__(inout self, output_path: String):
        """初始化BED写入器。"""
        self.output_path = output_path
        self.bed_format = 3
        self.records_written = 0
        self.include_track = False
        self.track_name = "vcfforge_regions"

    fn format_record(self, record: BEDRecord) -> String:
        """
        格式化BED记录为字符串。

        Args:
            record: BED记录。

        Returns:
            BED格式行。
        """
        var line: String = record.chrom + "\t" + str(record.start) + "\t" + str(record.end)

        if self.bed_format >= 4:
            line += "\t" + record.name
        if self.bed_format >= 5:
            line += "\t" + _format_float(record.score, 1)
        if self.bed_format >= 6:
            line += "\t" + record.strand

        return line

    fn generate_track_line(self) -> String:
        """生成track头行。"""
        return "track name=\"" + self.track_name + "\" description=\"VCFForge output regions\""

    fn summary(self) -> String:
        """返回写入器摘要。"""
        var result: String = "=== BEDWriter Summary ===\n"
        result += "Output: " + self.output_path + "\n"
        result += "Format: BED" + str(self.bed_format) + "\n"
        result += "Records: " + str(self.records_written) + "\n"
        return result


# ============================================================================
# 区间过滤辅助函数
# ============================================================================

fn filter_variants_by_bed(chroms: List[String], positions: List[Int],
                          bed_records: List[BEDRecord]) -> List[Bool]:
    """
    根据BED区间过滤变异位点。

    Args:
        chroms: 变异染色体列表。
        positions: 变异位置列表 (1-based)。
        bed_records: BED记录列表。

    Returns:
        布尔列表，True表示通过过滤（在区间内）。
    """
    var results: List[Bool] = List[Bool]()

    for i in range(len(chroms)):
        var in_region: Bool = False
        # 转换为0-based位置
        var pos_0based: Int = positions[i] - 1

        for j in range(len(bed_records)):
            if bed_records[j].contains_position(chroms[i], pos_0based):
                in_region = True
                break

        results.append(in_region)

    return results

fn count_variants_in_regions(chroms: List[String], positions: List[Int],
                             bed_records: List[BEDRecord]) -> Dict[String, Int]:
    """
    统计每个BED区间内的变异数量。

    Args:
        chroms: 变异染色体列表。
        positions: 变异位置列表 (1-based)。
        bed_records: BED记录列表。

    Returns:
        区间名称到变异计数的映射。
    """
    var counts: Dict[String, Int] = Dict[String, Int]()

    # 初始化计数
    for i in range(len(bed_records)):
        counts[bed_records[i].name] = 0

    # 统计
    for i in range(len(chroms)):
        var pos_0based: Int = positions[i] - 1
        for j in range(len(bed_records)):
            if bed_records[j].contains_position(chroms[i], pos_0based):
                var name: String = bed_records[j].name
                counts[name] = counts[name] + 1
                break

    return counts


# ============================================================================
# 辅助函数
# ============================================================================

fn _starts_with(text: String, prefix: String) -> Bool:
    """检查字符串前缀。"""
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
    """解析浮点数。"""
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

fn _format_float(val: Float64, decimals: Int) -> String:
    """格式化浮点数。"""
    var multiplier: Float64 = 10.0
    var int_val: Int = Int(val * multiplier)
    if int_val < 0:
        int_val = -int_val
    return str(int_val / 10) + "." + str(int_val - (int_val / 10) * 10)
