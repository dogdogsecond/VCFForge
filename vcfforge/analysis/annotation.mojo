"""
VCFForge 变异注释处理模块

提供变异注释的解析和增强功能。
支持SnpEff和VEP注释格式的处理。
"""

from collections import List, Dict


# ============================================================================
# 注释记录
# ============================================================================

struct AnnotationRecord:
    """
    变异注释记录。

    表示一个变异的功能注释信息。

    Attributes:
        allele: 对应的等位基因。
        annotation: 注释类型 (如 missense_variant)。
        impact: 影响等级 (HIGH/MODERATE/LOW/MODIFIER)。
        gene_name: 基因名称。
        gene_id: 基因ID。
        feature_type: 特征类型 (如 transcript)。
        feature_id: 特征ID (如 ENST...)。
        biotype: 生物类型 (如 protein_coding)。
        rank: exon/intron排名。
        hgvs_c: cDNA水平的HGVS命名。
        hgvs_p: 蛋白质水平的HGVS命名。
        cdna_pos: cDNA位置。
        cds_pos: CDS位置。
        protein_pos: 蛋白质位置。
        existing_variation: 已知变异ID。
        extra: 额外字段。
    """

    var allele: String
    var annotation: String
    var impact: String
    var gene_name: String
    var gene_id: String
    var feature_type: String
    var feature_id: String
    var biotype: String
    var rank: String
    var hgvs_c: String
    var hgvs_p: String
    var cdna_pos: String
    var cds_pos: String
    var protein_pos: String
    var existing_variation: String
    var extra: Dict[String, String]

    fn __init__(inout self):
        """创建空的注释记录。"""
        self.allele = ""
        self.annotation = ""
        self.impact = ""
        self.gene_name = ""
        self.gene_id = ""
        self.feature_type = ""
        self.feature_id = ""
        self.biotype = ""
        self.rank = ""
        self.hgvs_c = ""
        self.hgvs_p = ""
        self.cdna_pos = ""
        self.cds_pos = ""
        self.protein_pos = ""
        self.existing_variation = ""
        self.extra = Dict[String, String]()

    fn __str__(self) -> String:
        """返回注释摘要。"""
        return (self.annotation + " [" + self.impact + "] " +
                self.gene_name + " (" + self.hgvs_p + ")")

    fn is_coding(self) -> Bool:
        """是否为编码区变异。"""
        return _contains_substring(self.annotation, "missense") or
               _contains_substring(self.annotation, "nonsense") or
               _contains_substring(self.annotation, "frameshift") or
               _contains_substring(self.annotation, "synonymous") or
               _contains_substring(self.annotation, "stop_") or
               _contains_substring(self.annotation, "start_")

    fn is_splice(self) -> Bool:
        """是否为剪接位点变异。"""
        return _contains_substring(self.annotation, "splice")

    fn is_high_impact(self) -> Bool:
        """是否为高影响变异。"""
        return self.impact == "HIGH"

    fn is_moderate_impact(self) -> Bool:
        """是否为中等影响变异。"""
        return self.impact == "MODERATE"


# ============================================================================
# 变异注释解析器
# ============================================================================

struct VariantAnnotator:
    """
    变异注释解析与增强器。

    支持SnpEff和VEP注释格式的解析。

    Attributes:
        format: 注释格式 (snpeff, vep, unknown)。
        annotations_parsed: 已解析的注释数。
    """

    var format: String
    var annotations_parsed: Int

    fn __init__(inout self):
        """初始化注释解析器。"""
        self.format = "unknown"
        self.annotations_parsed = 0

    fn detect_format(self, info_map: Dict[String, String]) -> String:
        """
        检测注释格式。

        Args:
            info_map: INFO字段映射。

        Returns:
            检测到的格式名称。
        """
        if info_map.contains("ANN"):
            self.format = "snpeff"
            return "snpeff"
        if info_map.contains("CSQ"):
            self.format = "vep"
            return "vep"
        if info_map.contains("EFF"):
            self.format = "snpeff_legacy"
            return "snpeff_legacy"
        self.format = "unknown"
        return "unknown"

    fn parse_snpeff_ann(self, ann_str: String) -> List[AnnotationRecord]:
        """
        解析SnpEff ANN字段。

        ANN格式: Allele|Annotation|Impact|Gene|GeneID|FeatureType|...

        Args:
            ann_str: ANN字段值（可能包含逗号分隔的多条注释）。

        Returns:
            注释记录列表。
        """
        var records: List[AnnotationRecord] = List[AnnotationRecord]()

        # 多条注释用逗号分隔
        var ann_parts: List[String] = _split_by_comma(ann_str)

        for i in range(len(ann_parts)):
            var fields: List[String] = _split_by_pipe(ann_parts[i])

            var rec = AnnotationRecord()
            if len(fields) > 0:
                rec.allele = fields[0]
            if len(fields) > 1:
                rec.annotation = fields[1]
            if len(fields) > 2:
                rec.impact = fields[2]
            if len(fields) > 3:
                rec.gene_name = fields[3]
            if len(fields) > 4:
                rec.gene_id = fields[4]
            if len(fields) > 5:
                rec.feature_type = fields[5]
            if len(fields) > 6:
                rec.feature_id = fields[6]
            if len(fields) > 7:
                rec.biotype = fields[7]
            if len(fields) > 8:
                rec.rank = fields[8]
            if len(fields) > 9:
                rec.hgvs_c = fields[9]
            if len(fields) > 10:
                rec.hgvs_p = fields[10]
            if len(fields) > 11:
                rec.cdna_pos = fields[11]
            if len(fields) > 12:
                rec.cds_pos = fields[12]
            if len(fields) > 13:
                rec.protein_pos = fields[13]
            if len(fields) > 14:
                rec.existing_variation = fields[14]

            records.append(rec)
            self.annotations_parsed += 1

        return records

    fn parse_vep_csq(self, csq_str: String, field_names: List[String]) -> List[AnnotationRecord]:
        """
        解析VEP CSQ字段。

        CSQ格式: Allele|Consequence|IMPACT|SYMBOL|Gene|...

        Args:
            csq_str: CSQ字段值。
            field_names: 字段名称列表（从VCF头部获取）。

        Returns:
            注释记录列表。
        """
        var records: List[AnnotationRecord] = List[AnnotationRecord]()

        var csq_parts: List[String] = _split_by_comma(csq_str)

        for i in range(len(csq_parts)):
            var fields: List[String] = _split_by_pipe(csq_parts[i])

            var rec = AnnotationRecord()

            for j in range(len(fields)):
                if j >= len(field_names):
                    break
                var fname: String = field_names[j]
                var fval: String = fields[j]

                if fname == "Allele":
                    rec.allele = fval
                elif fname == "Consequence":
                    rec.annotation = fval
                elif fname == "IMPACT":
                    rec.impact = fval
                elif fname == "SYMBOL":
                    rec.gene_name = fval
                elif fname == "Gene":
                    rec.gene_id = fval
                elif fname == "Feature_type":
                    rec.feature_type = fval
                elif fname == "Feature":
                    rec.feature_id = fval
                elif fname == "BIOTYPE":
                    rec.biotype = fval
                elif fname == "HGVSc":
                    rec.hgvs_c = fval
                elif fname == "HGVSp":
                    rec.hgvs_p = fval
                elif fname == "EXON":
                    rec.rank = fval
                elif fname == "Existing_variation":
                    rec.existing_variation = fval
                else:
                    rec.extra[fname] = fval

            records.append(rec)
            self.annotations_parsed += 1

        return records

    fn parse_csq_field_names(self, header_line: String) -> List[String]:
        """
        从VCF头部行解析CSQ字段名称。

        Args:
            header_line: ##INFO=<ID=CSQ,...> 行。

        Returns:
            字段名称列表。
        """
        var names: List[String] = List[String]()

        # 查找 Format: 后面的字段定义
        var format_start: Int = -1
        for i in range(len(header_line) - 6):
            if header_line[i:i+7] == "Format:":
                format_start = i + 7
                break

        if format_start < 0:
            return names

        var format_str: String = header_line[format_start:]
        # 去掉末尾的 "> 和 "
        var cleaned: String = ""
        for i in range(len(format_str)):
            var ch: String = format_str[i:i+1]
            if ch == "\"" or ch == ">" or ch == " ":
                continue
            cleaned += ch

        names = _split_by_pipe(cleaned)
        return names

    fn get_most_severe(self, records: List[AnnotationRecord]) -> AnnotationRecord:
        """
        获取最严重的注释记录。

        按HIGH > MODERATE > LOW > MODIFIER排序。

        Args:
            records: 注释记录列表。

        Returns:
            最严重的注释记录。
        """
        if len(records) == 0:
            return AnnotationRecord()

        var best: AnnotationRecord = records[0]
        var best_severity: Int = _impact_severity(best.impact)

        for i in range(1, len(records)):
            var severity: Int = _impact_severity(records[i].impact)
            if severity < best_severity:
                best = records[i]
                best_severity = severity

        return best

    fn summary(self) -> String:
        """返回解析器摘要。"""
        return ("VariantAnnotator: format=" + self.format +
                " parsed=" + str(self.annotations_parsed))


# ============================================================================
# 辅助函数
# ============================================================================

fn _impact_severity(impact: String) -> Int:
    """返回影响严重程度 (0=最高, 3=最低)。"""
    if impact == "HIGH":
        return 0
    if impact == "MODERATE":
        return 1
    if impact == "LOW":
        return 2
    return 3

fn _contains_substring(text: String, query: String) -> Bool:
    """子字符串包含检查。"""
    if len(query) == 0:
        return True
    if len(query) > len(text):
        return False
    for i in range(len(text) - len(query) + 1):
        var found: Bool = True
        for j in range(len(query)):
            if text[i + j] != query[j]:
                found = False
                break
        if found:
            return True
    return False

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

fn _split_by_pipe(text: String) -> List[String]:
    """按管道符拆分。"""
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == "|":
            parts.append(current)
            current = ""
        else:
            current += text[i:i+1]
    parts.append(current)
    return parts
