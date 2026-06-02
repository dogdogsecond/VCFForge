"""
VCFForge VCF头部解析模块

提供VCF文件头部行的解析和管理功能。
支持 ##INFO, ##FILTER, ##FORMAT, ##contig 等结构化定义。
"""

from collections import List, Dict


# ============================================================================
# 头部行类型枚举
# ============================================================================

struct HeaderLineType:
    """
    VCF头部行类型。

    Attributes:
        type_id: 类型标识 (0=INFO, 1=FILTER, 2=FORMAT, 3=contig, 4=其他)。
    """

    var type_id: Int
    var name: String

    fn __init__(inout self, type_id: Int, name: String):
        """初始化头部行类型。"""
        self.type_id = type_id
        self.name = name

    @staticmethod
    fn info() -> HeaderLineType:
        """INFO类型。"""
        return HeaderLineType(0, "INFO")

    @staticmethod
    fn filter() -> HeaderLineType:
        """FILTER类型。"""
        return HeaderLineType(1, "FILTER")

    @staticmethod
    fn format() -> HeaderLineType:
        """FORMAT类型。"""
        return HeaderLineType(2, "FORMAT")

    @staticmethod
    fn contig() -> HeaderLineType:
        """contig类型。"""
        return HeaderLineType(3, "contig")

    @staticmethod
    fn other() -> HeaderLineType:
        """其他类型。"""
        return HeaderLineType(4, "OTHER")

    fn __eq__(self, other: HeaderLineType) -> Bool:
        """比较类型。"""
        return self.type_id == other.type_id


# ============================================================================
# 头部行数据结构
# ============================================================================

struct HeaderLine:
    """
    VCF头部行定义。

    表示VCF文件中的一条 ## 开头的头部行。

    Attributes:
        line_type: 行类型 (INFO/FILTER/FORMAT/contig/OTHER)。
        key: 头部行键名 (如 "INFO", "FILTER")。
        id: 定义ID (如 "DP", "PASS")。
        number: Number字段 (如 "1", "A", "R", ".")。
        field_type: Type字段 (如 "Integer", "Float", "String")。
        description: Description字段。
        source: Source字段 (可选)。
        version: Version字段 (可选)。
        extra_fields: 附加字段。
        raw_line: 原始行内容。
    """

    var line_type: HeaderLineType
    var key: String
    var id: String
    var number: String
    var field_type: String
    var description: String
    var source: String
    var version: String
    var extra_fields: Dict[String, String]
    var raw_line: String

    fn __init__(inout self):
        """创建空的头部行。"""
        self.line_type = HeaderLineType.other()
        self.key = ""
        self.id = ""
        self.number = ""
        self.field_type = ""
        self.description = ""
        self.source = ""
        self.version = ""
        self.extra_fields = Dict[String, String]()
        self.raw_line = ""

    fn __init__(inout self, key: String, id: String, field_type: String,
                description: String):
        """使用基本字段初始化。"""
        self.key = key
        self.id = id
        self.field_type = field_type
        self.description = description
        self.number = "."
        self.source = ""
        self.version = ""
        self.extra_fields = Dict[String, String]()
        self.raw_line = ""
        # 设置行类型
        if key == "INFO":
            self.line_type = HeaderLineType.info()
        elif key == "FILTER":
            self.line_type = HeaderLineType.filter()
        elif key == "FORMAT":
            self.line_type = HeaderLineType.format()
        elif key == "contig":
            self.line_type = HeaderLineType.contig()
        else:
            self.line_type = HeaderLineType.other()

    fn __str__(self) -> String:
        """返回头部行的字符串表示。"""
        return self.raw_line

    fn is_info(self) -> Bool:
        """是否为INFO定义。"""
        return self.line_type.type_id == 0

    fn is_filter(self) -> Bool:
        """是否为FILTER定义。"""
        return self.line_type.type_id == 1

    fn is_format(self) -> Bool:
        """是否为FORMAT定义。"""
        return self.line_type.type_id == 2

    fn is_contig(self) -> Bool:
        """是否为contig定义。"""
        return self.line_type.type_id == 3

    fn to_vcf_line(self) -> String:
        """
        将头部行转换为VCF格式字符串。

        Returns:
            VCF格式头部行。
        """
        if self.line_type.type_id == 4:
            # 其他类型: ##key=value
            return "##" + self.key + "=" + self.description

        # 结构化类型: ##key=<ID=..., ...>
        var fields: String = "<ID=" + self.id
        if len(self.number) > 0:
            fields += ",Number=" + self.number
        if len(self.field_type) > 0:
            fields += ",Type=" + self.field_type
        if len(self.description) > 0:
            fields += ",Description=\"" + self.description + "\""
        if len(self.source) > 0:
            fields += ",Source=\"" + self.source + "\""
        if len(self.version) > 0:
            fields += ",Version=\"" + self.version + "\""
        fields += ">"
        return "##" + self.key + "=" + fields


# ============================================================================
# VCF头部管理器
# ============================================================================

struct VCFHeader:
    """
    VCF文件头部管理器。

    管理VCF文件的所有头部信息和样本列表。

    Attributes:
        file_format: VCF文件格式版本 (如 "VCFv4.2")。
        header_lines: 所有头部行列表。
        info_fields: INFO字段定义 (按ID索引)。
        filter_fields: FILTER字段定义 (按ID索引)。
        format_fields: FORMAT字段定义 (按ID索引)。
        contigs: contig定义列表。
        samples: 样本名称列表。
        meta_lines: 非结构化元数据行。
    """

    var file_format: String
    var header_lines: List[HeaderLine]
    var info_fields: Dict[String, HeaderLine]
    var filter_fields: Dict[String, HeaderLine]
    var format_fields: Dict[String, HeaderLine]
    var contigs: List[HeaderLine]
    var samples: List[String]
    var meta_lines: List[String]

    fn __init__(inout self):
        """初始化空的VCF头部。"""
        self.file_format = "VCFv4.2"
        self.header_lines = List[HeaderLine]()
        self.info_fields = Dict[String, HeaderLine]()
        self.filter_fields = Dict[String, HeaderLine]()
        self.format_fields = Dict[String, HeaderLine]()
        self.contigs = List[HeaderLine]()
        self.samples = List[String]()
        self.meta_lines = List[String]()

    fn num_samples(self) -> Int:
        """返回样本数量。"""
        return len(self.samples)

    fn has_info_field(self, field_id: String) -> Bool:
        """检查是否存在指定的INFO字段定义。"""
        return self.info_fields.contains(field_id)

    fn has_filter_field(self, field_id: String) -> Bool:
        """检查是否存在指定的FILTER字段定义。"""
        return self.filter_fields.contains(field_id)

    fn has_format_field(self, field_id: String) -> Bool:
        """检查是否存在指定的FORMAT字段定义。"""
        return self.format_fields.contains(field_id)

    fn get_info_field(self, field_id: String) -> HeaderLine:
        """
        获取INFO字段定义。

        Args:
            field_id: 字段ID。

        Returns:
            对应的HeaderLine，不存在返回空HeaderLine。
        """
        if self.info_fields.contains(field_id):
            return self.info_fields[field_id]
        return HeaderLine()

    fn add_header_line(inout self, line: HeaderLine) -> None:
        """
        添加头部行。

        自动分类到对应的字段字典中。

        Args:
            line: 要添加的头部行。
        """
        self.header_lines.append(line)
        if line.is_info():
            self.info_fields[line.id] = line
        elif line.is_filter():
            self.filter_fields[line.id] = line
        elif line.is_format():
            self.format_fields[line.id] = line
        elif line.is_contig():
            self.contigs.append(line)

    fn add_sample(inout self, sample_name: String) -> None:
        """添加样本名称。"""
        self.samples.append(sample_name)

    fn add_meta_line(inout self, line: String) -> None:
        """添加非结构化元数据行。"""
        self.meta_lines.append(line)

    fn get_sample_index(self, sample_name: String) -> Int:
        """
        获取样本索引。

        Args:
            sample_name: 样本名称。

        Returns:
            样本索引 (0-based)，未找到返回 -1。
        """
        for i in range(len(self.samples)):
            if self.samples[i] == sample_name:
                return i
        return -1

    fn num_info_fields(self) -> Int:
        """返回INFO字段数量。"""
        return len(self.info_fields)

    fn num_filter_fields(self) -> Int:
        """返回FILTER字段数量。"""
        return len(self.filter_fields)

    fn num_format_fields(self) -> Int:
        """返回FORMAT字段数量。"""
        return len(self.format_fields)

    fn num_contigs(self) -> Int:
        """返回contig数量。"""
        return len(self.contigs)

    fn to_vcf_header(self) -> String:
        """
        生成完整的VCF头部文本。

        Returns:
            VCF头部字符串（包含所有 ## 行和 #CHROM 行）。
        """
        var result: String = "##fileformat=" + self.file_format + "\n"

        # 添加元数据行
        for i in range(len(self.meta_lines)):
            result += self.meta_lines[i] + "\n"

        # 添加结构化头部行
        for i in range(len(self.header_lines)):
            result += self.header_lines[i].to_vcf_line() + "\n"

        # 添加列头行
        result += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        if len(self.samples) > 0:
            result += "\tFORMAT"
            for i in range(len(self.samples)):
                result += "\t" + self.samples[i]
        result += "\n"

        return result

    fn summary(self) -> String:
        """返回头部摘要信息。"""
        var result: String = "=== VCF Header Summary ===\n"
        result += "File format: " + self.file_format + "\n"
        result += "Samples: " + str(len(self.samples)) + "\n"
        result += "INFO fields: " + str(len(self.info_fields)) + "\n"
        result += "FILTER fields: " + str(len(self.filter_fields)) + "\n"
        result += "FORMAT fields: " + str(len(self.format_fields)) + "\n"
        result += "Contigs: " + str(len(self.contigs)) + "\n"
        return result


# ============================================================================
# 头部解析函数
# ============================================================================

fn parse_header_line(line: String) -> HeaderLine:
    """
    解析单条VCF头部行。

    Args:
        line: 以 ## 开头的VCF头部行。

    Returns:
        解析后的HeaderLine对象。
    """
    var header = HeaderLine()
    header.raw_line = line

    # 去掉 ## 前缀
    var content: String = ""
    if len(line) > 2 and line[0:2] == "##":
        content = line[2:]
    else:
        return header

    # 查找键值分隔符
    var eq_pos: Int = -1
    for i in range(len(content)):
        if content[i:i+1] == "=":
            eq_pos = i
            break

    if eq_pos < 0:
        return header

    header.key = content[0:eq_pos]
    var value: String = content[eq_pos + 1:]

    # 检查是否为结构化行
    if len(value) > 0 and value[0:1] == "<":
        _parse_structured_header(header, value)
    else:
        header.description = value
        if header.key == "fileformat":
            header.id = value

    return header

fn _parse_structured_header(inout header: HeaderLine, value: String) -> None:
    """
    解析结构化头部行 (如 ##INFO=<ID=DP,...>)。

    Args:
        header: 要填充的HeaderLine对象。
        value: <...> 包裹的值部分。
    """
    # 去掉 < 和 >
    var inner: String = ""
    if len(value) >= 2 and value[0:1] == "<" and value[len(value)-1:len(value)] == ">":
        inner = value[1:len(value)-1]
    else:
        inner = value

    # 解析键值对
    var fields: Dict[String, String] = _parse_header_fields(inner)

    if fields.contains("ID"):
        header.id = fields["ID"]
    if fields.contains("Number"):
        header.number = fields["Number"]
    if fields.contains("Type"):
        header.field_type = fields["Type"]
    if fields.contains("Description"):
        header.description = fields["Description"]
    if fields.contains("Source"):
        header.source = fields["Source"]
    if fields.contains("Version"):
        header.version = fields["Version"]

    # 设置行类型
    if header.key == "INFO":
        header.line_type = HeaderLineType.info()
    elif header.key == "FILTER":
        header.line_type = HeaderLineType.filter()
    elif header.key == "FORMAT":
        header.line_type = HeaderLineType.format()
    elif header.key == "contig":
        header.line_type = HeaderLineType.contig()

fn _parse_header_fields(text: String) -> Dict[String, String]:
    """
    解析头部行中的键值对字段。

    处理引号包裹的值和逗号分隔。

    Args:
        text: 字段内容文本。

    Returns:
        键值对字典。
    """
    var fields: Dict[String, String] = Dict[String, String]()
    var i: Int = 0
    var length: Int = len(text)

    while i < length:
        # 跳过空白
        while i < length and text[i:i+1] == " ":
            i += 1

        # 读取键
        var key: String = ""
        while i < length and text[i:i+1] != "=" and text[i:i+1] != ",":
            key += text[i:i+1]
            i += 1

        if i >= length or text[i:i+1] == ",":
            if len(key) > 0:
                fields[key] = "true"
            i += 1
            continue

        # 跳过 =
        i += 1

        # 读取值
        var val: String = ""
        if i < length and text[i:i+1] == "\"":
            # 引号包裹的值
            i += 1
            while i < length and text[i:i+1] != "\"":
                val += text[i:i+1]
                i += 1
            if i < length:
                i += 1  # 跳过结束引号
        else:
            # 非引号值
            while i < length and text[i:i+1] != ",":
                val += text[i:i+1]
                i += 1

        if len(key) > 0:
            fields[key] = val

        # 跳过逗号
        if i < length and text[i:i+1] == ",":
            i += 1

    return fields

fn parse_column_header(line: String) -> List[String]:
    """
    解析VCF列头行 (#CHROM POS ID ...)。

    Args:
        line: 以 #CHROM 开头的列头行。

    Returns:
        样本名称列表（第9列之后）。
    """
    var samples: List[String] = List[String]()
    var fields: List[String] = _split_by_tab(line)

    # 样本从第10列开始 (索引9)
    for i in range(9, len(fields)):
        samples.append(fields[i])

    return samples

fn create_default_header(samples: List[String]) -> VCFHeader:
    """
    创建带有常用字段定义的默认头部。

    Args:
        samples: 样本名称列表。

    Returns:
        预配置的VCFHeader。
    """
    var header = VCFHeader()

    # 添加常用INFO字段
    var dp_info = HeaderLine("INFO", "DP", "Integer", "Total read depth")
    dp_info.number = "1"
    header.add_header_line(dp_info)

    var af_info = HeaderLine("INFO", "AF", "Float", "Allele frequency")
    af_info.number = "A"
    header.add_header_line(af_info)

    var ac_info = HeaderLine("INFO", "AC", "Integer", "Allele count")
    ac_info.number = "A"
    header.add_header_line(ac_info)

    var an_info = HeaderLine("INFO", "AN", "Integer", "Total alleles")
    an_info.number = "1"
    header.add_header_line(an_info)

    var mq_info = HeaderLine("INFO", "MQ", "Float", "Mapping quality")
    mq_info.number = "1"
    header.add_header_line(mq_info)

    # 添加常用FILTER字段
    var pass_filter = HeaderLine("FILTER", "PASS", "", "All filters passed")
    header.add_header_line(pass_filter)

    var lowqual_filter = HeaderLine("FILTER", "LowQual", "", "Low quality variant")
    header.add_header_line(lowqual_filter)

    # 添加常用FORMAT字段
    var gt_format = HeaderLine("FORMAT", "GT", "String", "Genotype")
    gt_format.number = "1"
    header.add_header_line(gt_format)

    var dp_format = HeaderLine("FORMAT", "DP", "Integer", "Read depth")
    dp_format.number = "1"
    header.add_header_line(dp_format)

    var gq_format = HeaderLine("FORMAT", "GQ", "Integer", "Genotype quality")
    gq_format.number = "1"
    header.add_header_line(gq_format)

    var ad_format = HeaderLine("FORMAT", "AD", "Integer", "Allelic depths")
    ad_format.number = "R"
    header.add_header_line(ad_format)

    # 添加样本
    for i in range(len(samples)):
        header.add_sample(samples[i])

    return header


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
