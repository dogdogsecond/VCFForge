"""
VCFForge 基因组区间模块

提供基因组区间的数据结构表示和区间操作功能。
支持区间重叠检测、合并和集合管理。
"""

from collections import List, Dict


# ============================================================================
# 基因组区间结构体
# ============================================================================

struct GenomicRegion:
    """
    基因组区间数据结构。

    表示基因组上的一个连续区间 [start, end)。

    Attributes:
        chrom: 染色体名称。
        start: 起始位置 (0-based, inclusive)。
        end: 结束位置 (0-based, exclusive)。
        name: 区间名称 (可选)。
        score: 分数 (可选)。
        strand: 链方向 ('+', '-', '.')。
    """

    var chrom: String
    var start: Int
    var end: Int
    var name: String
    var score: Float64
    var strand: String

    fn __init__(inout self, chrom: String, start: Int, end: Int):
        """使用基本信息初始化区间。"""
        self.chrom = chrom
        self.start = start
        self.end = end
        self.name = ""
        self.score = 0.0
        self.strand = "."

    fn __init__(inout self, chrom: String, start: Int, end: Int, name: String,
                score: Float64, strand: String):
        """使用完整信息初始化区间。"""
        self.chrom = chrom
        self.start = start
        self.end = end
        self.name = name
        self.score = score
        self.strand = strand

    fn __str__(self) -> String:
        """返回区间的字符串表示。"""
        var result: String = self.chrom + ":" + str(self.start) + "-" + str(self.end)
        if len(self.name) > 0:
            result += " (" + self.name + ")"
        return result

    fn __eq__(self, other: GenomicRegion) -> Bool:
        """比较两个区间是否完全相同。"""
        return (self.chrom == other.chrom and
                self.start == other.start and
                self.end == other.end)

    fn length(self) -> Int:
        """返回区间长度。"""
        return self.end - self.start

    fn contains_position(self, pos: Int) -> Bool:
        """
        检查区间是否包含指定位置。

        Args:
            pos: 0-based 位置。

        Returns:
            True 如果位置在区间内。
        """
        return pos >= self.start and pos < self.end

    fn overlaps(self, other: GenomicRegion) -> Bool:
        """
        检查两个区间是否重叠。

        必须在同一条染色体上。

        Args:
            other: 另一个区间。

        Returns:
            True 如果存在重叠。
        """
        if self.chrom != other.chrom:
            return False
        return self.start < other.end and other.start < self.end

    fn overlap_length(self, other: GenomicRegion) -> Int:
        """
        计算两个区间的重叠长度。

        Args:
            other: 另一个区间。

        Returns:
            重叠碱基数，无重叠返回0。
        """
        if not self.overlaps(other):
            return 0
        var overlap_start: Int = self.start
        if other.start > overlap_start:
            overlap_start = other.start
        var overlap_end: Int = self.end
        if other.end < overlap_end:
            overlap_end = other.end
        return overlap_end - overlap_start

    fn merge(self, other: GenomicRegion) -> GenomicRegion:
        """
        合并两个区间（取并集）。

        必须在同一条染色体上。

        Args:
            other: 另一个区间。

        Returns:
            合并后的新区间。
        """
        var new_start: Int = self.start
        if other.start < new_start:
            new_start = other.start
        var new_end: Int = self.end
        if other.end > new_end:
            new_end = other.end
        return GenomicRegion(self.chrom, new_start, new_end)

    fn intersection(self, other: GenomicRegion) -> GenomicRegion:
        """
        计算两个区间的交集。

        Args:
            other: 另一个区间。

        Returns:
            交集区间，无交集返回空区间。
        """
        if not self.overlaps(other):
            return GenomicRegion(self.chrom, 0, 0)
        var new_start: Int = self.start
        if other.start > new_start:
            new_start = other.start
        var new_end: Int = self.end
        if other.end < new_end:
            new_end = other.end
        return GenomicRegion(self.chrom, new_start, new_end)

    fn extend(inout self, bases: Int) -> None:
        """
        向两侧扩展区间。

        Args:
            bases: 扩展碱基数。
        """
        self.start -= bases
        if self.start < 0:
            self.start = 0
        self.end += bases

    fn to_bed_line(self) -> String:
        """
        转换为BED格式行。

        Returns:
            BED格式字符串 (chrom, start, end, name, score, strand)。
        """
        var line: String = self.chrom + "\t" + str(self.start) + "\t" + str(self.end)
        if len(self.name) > 0:
            line += "\t" + self.name
            line += "\t" + str(self.score)
            line += "\t" + self.strand
        return line

    @staticmethod
    fn from_vcf_pos(chrom: String, pos: Int, ref_len: Int = 1) -> GenomicRegion:
        """
        从VCF坐标创建区间。

        VCF使用1-based坐标，此方法转换为0-based。

        Args:
            chrom: 染色体名称。
            pos: VCF位置 (1-based)。
            ref_len: 参考等位基因长度。

        Returns:
            对应的GenomicRegion。
        """
        return GenomicRegion(chrom, pos - 1, pos - 1 + ref_len)

    @staticmethod
    fn from_bed_line(line: String) -> GenomicRegion:
        """
        从BED格式行创建区间。

        Args:
            line: BED格式行。

        Returns:
            解析后的GenomicRegion。
        """
        var fields: List[String] = _split_by_tab(line)
        var chrom: String = fields[0]
        var start: Int = _parse_int(fields[1])
        var end: Int = _parse_int(fields[2])

        var region = GenomicRegion(chrom, start, end)

        if len(fields) > 3:
            region.name = fields[3]
        if len(fields) > 4:
            region.score = _parse_float(fields[4])
        if len(fields) > 5:
            region.strand = fields[5]

        return region


# ============================================================================
# 区间集合
# ============================================================================

struct RegionSet:
    """
    基因组区间集合。

    管理多个基因组区间，支持重叠查询和区间合并。

    Attributes:
        regions: 区间列表。
        chrom_index: 按染色体建立的索引。
    """

    var regions: List[GenomicRegion]
    var chrom_index: Dict[String, List[Int]]

    fn __init__(inout self):
        """初始化空的区间集合。"""
        self.regions = List[GenomicRegion]()
        self.chrom_index = Dict[String, List[Int]]()

    fn __len__(self) -> Int:
        """返回区间数量。"""
        return len(self.regions)

    fn add(inout self, region: GenomicRegion) -> None:
        """
        添加区间到集合。

        自动更新染色体索引。

        Args:
            region: 要添加的区间。
        """
        var idx: Int = len(self.regions)
        self.regions.append(region)

        if self.chrom_index.contains(region.chrom):
            self.chrom_index[region.chrom].append(idx)
        else:
            var indices: List[Int] = List[Int]()
            indices.append(idx)
            self.chrom_index[region.chrom] = indices

    fn get_by_chrom(self, chrom: String) -> List[GenomicRegion]:
        """
        获取指定染色体的所有区间。

        Args:
            chrom: 染色体名称。

        Returns:
            区间列表。
        """
        var results: List[GenomicRegion] = List[GenomicRegion]()
        if self.chrom_index.contains(chrom):
            var indices: List[Int] = self.chrom_index[chrom]
            for i in range(len(indices)):
                results.append(self.regions[indices[i]])
        return results

    fn find_overlapping(self, query: GenomicRegion) -> List[GenomicRegion]:
        """
        查找与查询区间重叠的所有区间。

        Args:
            query: 查询区间。

        Returns:
            重叠区间列表。
        """
        var results: List[GenomicRegion] = List[GenomicRegion]()

        if self.chrom_index.contains(query.chrom):
            var indices: List[Int] = self.chrom_index[query.chrom]
            for i in range(len(indices)):
                var region: GenomicRegion = self.regions[indices[i]]
                if region.overlaps(query):
                    results.append(region)

        return results

    fn contains_position(self, chrom: String, pos: Int) -> Bool:
        """
        检查是否有区间包含指定位置。

        Args:
            chrom: 染色体名称。
            pos: 0-based 位置。

        Returns:
            True 如果有区间包含该位置。
        """
        var query = GenomicRegion(chrom, pos, pos + 1)
        var overlapping: List[GenomicRegion] = self.find_overlapping(query)
        return len(overlapping) > 0

    fn merge_overlapping(inout self) -> Int:
        """
        合并所有重叠的区间。

        Returns:
            被合并掉的区间数量。
        """
        var original_count: Int = len(self.regions)

        # 按染色体分组并排序
        var new_regions: List[GenomicRegion] = List[GenomicRegion]()
        var processed_chroms: Dict[String, Bool] = Dict[String, Bool]()

        for i in range(len(self.regions)):
            var chrom: String = self.regions[i].chrom
            if processed_chroms.contains(chrom):
                continue
            processed_chroms[chrom] = True

            var chrom_regions: List[GenomicRegion] = self.get_by_chrom(chrom)
            # 插入排序 - O(n) 最好情况，O(n²) 最坏情况，但常数因子小
            for a in range(1, len(chrom_regions)):
                var key: GenomicRegion = chrom_regions[a]
                var b: Int = a - 1
                while b >= 0 and chrom_regions[b].start > key.start:
                    chrom_regions[b + 1] = chrom_regions[b]
                    b -= 1
                chrom_regions[b + 1] = key

            # 合并重叠区间
            if len(chrom_regions) > 0:
                var current: GenomicRegion = chrom_regions[0]
                for j in range(1, len(chrom_regions)):
                    if current.overlaps(chrom_regions[j]) or current.end >= chrom_regions[j].start:
                        current = current.merge(chrom_regions[j])
                    else:
                        new_regions.append(current)
                        current = chrom_regions[j]
                new_regions.append(current)

        # 重建索引
        self.regions = new_regions
        self.chrom_index = Dict[String, List[Int]]()
        for i in range(len(self.regions)):
            var chrom: String = self.regions[i].chrom
            if self.chrom_index.contains(chrom):
                self.chrom_index[chrom].append(i)
            else:
                var indices: List[Int] = List[Int]()
                indices.append(i)
                self.chrom_index[chrom] = indices

        return original_count - len(self.regions)

    fn total_length(self) -> Int:
        """
        计算所有区间的总长度。

        Returns:
            总碱基数。
        """
        var total: Int = 0
        for i in range(len(self.regions)):
            total += self.regions[i].length()
        return total

    fn chroms(self) -> List[String]:
        """获取所有涉及的染色体名称。"""
        var result: List[String] = List[String]()
        for chrom in self.chrom_index:
            result.append(chrom)
        return result

    fn clear(inout self) -> None:
        """清空所有区间。"""
        self.regions = List[GenomicRegion]()
        self.chrom_index = Dict[String, List[Int]]()

    fn summary(self) -> String:
        """返回集合摘要。"""
        var result: String = "=== RegionSet Summary ===\n"
        result += "Total regions: " + str(len(self.regions)) + "\n"
        result += "Chromosomes: " + str(len(self.chrom_index)) + "\n"
        result += "Total bases: " + str(self.total_length()) + "\n"
        return result

    @staticmethod
    fn from_bed_lines(lines: List[String]) -> RegionSet:
        """
        从BED行列表创建区间集合。

        Args:
            lines: BED格式行列表。

        Returns:
            填充好的RegionSet。
        """
        var rs = RegionSet()
        for i in range(len(lines)):
            var line: String = lines[i]
            if len(line) > 0 and line[0:1] != "#":
                rs.add(GenomicRegion.from_bed_line(line))
        return rs


# ============================================================================
# 辅助函数
# ============================================================================

fn _split_by_tab(text: String) -> List[String]:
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
