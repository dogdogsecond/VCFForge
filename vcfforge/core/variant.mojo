"""
VCFForge 变异数据结构模块

提供VCF变异记录的完整数据结构定义。
包含基因型、变异类型枚举和变异记录结构体。
"""

from collections import List, Dict, Optional


# ============================================================================
# 变异类型枚举
# ============================================================================

struct VariantType:
    """
    变异类型分类。

    支持VCF中常见的变异类型分类。

    Attributes:
        type_id: 类型标识 (0=REF, 1=SNP, 2=INDEL, 3=MNV, 4=SV, 5=UNKNOWN)。
        name: 类型名称。
    """

    var type_id: Int
    var name: String

    fn __init__(inout self, type_id: Int, name: String):
        """初始化变异类型。"""
        self.type_id = type_id
        self.name = name

    @staticmethod
    fn ref() -> VariantType:
        """创建REF类型。"""
        return VariantType(0, "REF")

    @staticmethod
    fn snp() -> VariantType:
        """创建SNP类型。"""
        return VariantType(1, "SNP")

    @staticmethod
    fn indel() -> VariantType:
        """创建INDEL类型。"""
        return VariantType(2, "INDEL")

    @staticmethod
    fn mnv() -> VariantType:
        """创建MNV类型。"""
        return VariantType(3, "MNV")

    @staticmethod
    fn sv() -> VariantType:
        """创建SV类型。"""
        return VariantType(4, "SV")

    @staticmethod
    fn unknown() -> VariantType:
        """创建UNKNOWN类型。"""
        return VariantType(5, "UNKNOWN")

    fn __eq__(self, other: VariantType) -> Bool:
        """比较两个变异类型是否相同。"""
        return self.type_id == other.type_id

    fn __str__(self) -> String:
        """返回类型名称。"""
        return self.name

    fn is_snp(self) -> Bool:
        """是否为SNP。"""
        return self.type_id == 1

    fn is_indel(self) -> Bool:
        """是否为INDEL。"""
        return self.type_id == 2


# ============================================================================
# 基因型数据结构
# ============================================================================

struct Genotype:
    """
    样本基因型数据。

    表示单个样本在某个变异位点的基因型信息。

    Attributes:
        alleles: 等位基因索引列表 (0=REF, 1+=ALT, -1=missing)。
        phased: 是否为相位已确定。
        genotype_quality: 基因型质量值 (GQ)。
        depth: 测序深度 (DP)。
        allele_depths: 各等位基因的测序深度 (AD)。
        genotype_likelihoods: 基因型似然值 (PL)。
        is_missing: 是否为缺失基因型。
        format_fields: 附加FORMAT字段。
    """

    var alleles: List[Int]
    var phased: Bool
    var genotype_quality: Int
    var depth: Int
    var allele_depths: List[Int]
    var genotype_likelihoods: List[Int]
    var is_missing: Bool
    var format_fields: Dict[String, String]

    fn __init__(inout self):
        """创建空的基因型。"""
        self.alleles = List[Int]()
        self.phased = False
        self.genotype_quality = -1
        self.depth = 0
        self.allele_depths = List[Int]()
        self.genotype_likelihoods = List[Int]()
        self.is_missing = True
        self.format_fields = Dict[String, String]()

    fn __init__(inout self, alleles: List[Int], phased: Bool):
        """使用等位基因初始化基因型。"""
        self.alleles = alleles
        self.phased = phased
        self.genotype_quality = -1
        self.depth = 0
        self.allele_depths = List[Int]()
        self.genotype_likelihoods = List[Int]()
        self.is_missing = False
        self.format_fields = Dict[String, String]()

    fn __str__(self) -> String:
        """返回基因型的字符串表示 (如 '0/1' 或 '0|1')。"""
        if self.is_missing:
            return "./."
        var sep: String = "/"
        if self.phased:
            sep = "|"
        var result: String = ""
        for i in range(len(self.alleles)):
            if i > 0:
                result += sep
            if self.alleles[i] < 0:
                result += "."
            else:
                result += str(self.alleles[i])
        return result

    fn is_homozygous_ref(self) -> Bool:
        """是否为纯合参考基因型 (0/0)。"""
        if self.is_missing:
            return False
        for i in range(len(self.alleles)):
            if self.alleles[i] != 0:
                return False
        return True

    fn is_heterozygous(self) -> Bool:
        """是否为杂合基因型。"""
        if self.is_missing or len(self.alleles) < 2:
            return False
        var first: Int = self.alleles[0]
        for i in range(1, len(self.alleles)):
            if self.alleles[i] != first:
                return True
        return False

    fn is_homozygous_alt(self) -> Bool:
        """是否为纯合变异基因型 (如 1/1)。"""
        if self.is_missing or len(self.alleles) < 2:
            return False
        var first: Int = self.alleles[0]
        if first <= 0:
            return False
        for i in range(1, len(self.alleles)):
            if self.alleles[i] != first:
                return False
        return True

    fn has_alt_allele(self) -> Bool:
        """是否包含任何ALT等位基因。"""
        if self.is_missing:
            return False
        for i in range(len(self.alleles)):
            if self.alleles[i] > 0:
                return True
        return False

    fn allele_balance(self) -> Float64:
        """
        计算等位基因平衡度。

        仅对杂合基因型有意义。
        返回ALT等位基因深度占总深度的比例。

        Returns:
            等位基因平衡度 (0.0-1.0)，缺失或无效返回 -1.0。
        """
        if self.is_missing or not self.is_heterozygous():
            return -1.0
        if len(self.allele_depths) < 2:
            return -1.0
        var total: Int = 0
        for i in range(len(self.allele_depths)):
            total += self.allele_depths[i]
        if total == 0:
            return -1.0
        var alt_depth: Int = 0
        for i in range(1, len(self.allele_depths)):
            alt_depth += self.allele_depths[i]
        return Float64(alt_depth) / Float64(total)

    fn ploidy(self) -> Int:
        """返回倍性。"""
        return len(self.alleles)

    @staticmethod
    fn from_string(gt_str: String) -> Genotype:
        """
        从字符串解析基因型。

        Args:
            gt_str: 基因型字符串 (如 '0/1', '0|1', './.')。

        Returns:
            解析后的Genotype对象。
        """
        if gt_str == "./." or gt_str == "." or gt_str == ".|.":
            return Genotype()

        var alleles: List[Int] = List[Int]()
        var phased: Bool = False
        var current: String = ""

        for i in range(len(gt_str)):
            var ch: String = gt_str[i:i+1]
            if ch == "/" or ch == "|":
                if ch == "|":
                    phased = True
                if current == ".":
                    alleles.append(-1)
                elif len(current) > 0:
                    alleles.append(_parse_int(current))
                current = ""
            else:
                current += ch

        if current == ".":
            alleles.append(-1)
        elif len(current) > 0:
            alleles.append(_parse_int(current))

        var has_missing: Bool = False
        for i in range(len(alleles)):
            if alleles[i] < 0:
                has_missing = True
                break

        var gt = Genotype(alleles, phased)
        if has_missing:
            gt.is_missing = True
        return gt


# ============================================================================
# 变异记录结构体
# ============================================================================

struct Variant:
    """
    VCF变异记录。

    表示VCF文件中的一条完整变异记录。

    Attributes:
        chrom: 染色体名称。
        pos: 位置 (1-based)。
        id: 变异ID (如 rs号)。
        ref: 参考等位基因。
        alt: 替代等位基因列表。
        qual: 质量分数。
        filter: 过滤状态。
        info: INFO字段键值对。
        genotypes: 各样本的基因型。
        sample_names: 样本名称列表。
        raw_line: 原始VCF行。
    """

    var chrom: String
    var pos: Int
    var id: String
    var ref: String
    var alt: List[String]
    var qual: Float64
    var filter: String
    var info: Dict[String, String]
    var genotypes: List[Genotype]
    var sample_names: List[String]
    var raw_line: String

    fn __init__(inout self):
        """创建空的变异记录。"""
        self.chrom = ""
        self.pos = 0
        self.id = "."
        self.ref = ""
        self.alt = List[String]()
        self.qual = -1.0
        self.filter = "."
        self.info = Dict[String, String]()
        self.genotypes = List[Genotype]()
        self.sample_names = List[String]()
        self.raw_line = ""

    fn __init__(inout self, chrom: String, pos: Int, ref: String, alt: List[String]):
        """使用基本信息初始化变异记录。"""
        self.chrom = chrom
        self.pos = pos
        self.id = "."
        self.ref = ref
        self.alt = alt
        self.qual = -1.0
        self.filter = "."
        self.info = Dict[String, String]()
        self.genotypes = List[Genotype]()
        self.sample_names = List[String]()
        self.raw_line = ""

    fn __str__(self) -> String:
        """返回变异的简要字符串表示。"""
        var alt_str: String = ""
        for i in range(len(self.alt)):
            if i > 0:
                alt_str += ","
            alt_str += self.alt[i]
        return self.chrom + ":" + str(self.pos) + " " + self.ref + ">" + alt_str

    fn variant_type(self) -> VariantType:
        """
        判定变异类型。

        Returns:
            VariantType 枚举值。
        """
        if len(self.alt) == 0:
            return VariantType.ref()

        var first_alt: String = self.alt[0]

        # 检查是否为SV
        if _contains_substring(first_alt, "<") or _contains_substring(first_alt, "["):
            return VariantType.sv()

        # 检查SNP: REF和ALT都是单碱基
        if len(self.ref) == 1 and len(first_alt) == 1:
            # 多等位基因SNP仍然是SNP，不是MNV
            var all_single: Bool = True
            for i in range(len(self.alt)):
                if len(self.alt[i]) != 1:
                    all_single = False
                    break
            if all_single:
                return VariantType.snp()

        # 检查MNV: REF和ALT长度相等且都>1
        if len(self.ref) == len(first_alt) and len(self.ref) > 1:
            return VariantType.mnv()

        # 其他情况为INDEL
        return VariantType.indel()

    fn is_snp(self) -> Bool:
        """是否为SNP。"""
        return self.variant_type().is_snp()

    fn is_indel(self) -> Bool:
        """是否为INDEL。"""
        return self.variant_type().is_indel()

    fn is_transition(self) -> Bool:
        """
        是否为转换 (transition)。

        仅对SNP有意义: A<->G 或 C<->T。

        Returns:
            True 如果为转换，否则 False。
        """
        if not self.is_snp() or len(self.alt) == 0:
            return False
        var r: String = self.ref
        var a: String = self.alt[0]
        # A<->G
        if (r == "A" and a == "G") or (r == "G" and a == "A"):
            return True
        # C<->T
        if (r == "C" and a == "T") or (r == "T" and a == "C"):
            return True
        return False

    fn is_transversion(self) -> Bool:
        """
        是否为颠换 (transversion)。

        Returns:
            True 如果为颠换，否则 False。
        """
        if not self.is_snp():
            return False
        return not self.is_transition()

    fn has_id(self) -> Bool:
        """是否具有有效的变异ID。"""
        return self.id != "." and len(self.id) > 0

    fn num_samples(self) -> Int:
        """返回样本数量。"""
        return len(self.genotypes)

    fn num_alleles(self) -> Int:
        """返回总等位基因数 (REF + ALT)。"""
        return 1 + len(self.alt)

    fn get_info(self, key: String) -> String:
        """
        获取INFO字段值。

        Args:
            key: INFO字段名称。

        Returns:
            字段值，不存在返回空字符串。
        """
        if self.info.contains(key):
            return self.info[key]
        return ""

    fn get_info_float(self, key: String) -> Float64:
        """
        获取INFO字段的浮点数值。

        Args:
            key: INFO字段名称。

        Returns:
            浮点数值，不存在返回 -1.0。
        """
        var val: String = self.get_info(key)
        if len(val) == 0:
            return -1.0
        return _parse_float(val)

    fn get_info_int(self, key: String) -> Int:
        """
        获取INFO字段的整数值。

        Args:
            key: INFO字段名称。

        Returns:
            整数值，不存在返回 -1。
        """
        var val: String = self.get_info(key)
        if len(val) == 0:
            return -1
        return _parse_int(val)

    fn has_filter(self, filter_name: String) -> Bool:
        """
        检查是否包含指定的过滤标记。

        Args:
            filter_name: 过滤标记名称。

        Returns:
            True 如果包含该标记。
        """
        if filter_name == "PASS" and self.filter == "PASS":
            return True
        return _contains_substring(self.filter, filter_name)

    fn passes_filters(self) -> Bool:
        """是否通过所有过滤器。"""
        return self.filter == "PASS" or self.filter == "."

    fn get_genotype(self, sample_index: Int) -> Genotype:
        """
        获取指定样本的基因型。

        Args:
            sample_index: 样本索引 (0-based)。

        Returns:
            Genotype对象，超出范围返回缺失基因型。
        """
        if sample_index < 0 or sample_index >= len(self.genotypes):
            return Genotype()
        return self.genotypes[sample_index]

    fn get_genotype_by_name(self, sample_name: String) -> Genotype:
        """
        通过样本名称获取基因型。

        Args:
            sample_name: 样本名称。

        Returns:
            Genotype对象，未找到返回缺失基因型。
        """
        for i in range(len(self.sample_names)):
            if self.sample_names[i] == sample_name:
                return self.genotypes[i]
        return Genotype()

    fn allele_frequency(self, alt_index: Int = 0) -> Float64:
        """
        从INFO字段获取等位基因频率。

        Args:
            alt_index: ALT等位基因索引 (0-based)。

        Returns:
            等位基因频率，不存在返回 -1.0。
        """
        var af_str: String = self.get_info("AF")
        if len(af_str) == 0:
            return -1.0
        # AF可能是逗号分隔的多值
        var parts: List[String] = _split_string(af_str, ",")
        if alt_index < len(parts):
            return _parse_float(parts[alt_index])
        return -1.0

    fn total_depth(self) -> Int:
        """从INFO字段获取总深度 (DP)。"""
        return self.get_info_int("DP")

    fn to_vcf_line(self) -> String:
        """
        将变异记录转换为VCF格式行。

        Returns:
            VCF格式字符串（不含换行符）。
        """
        var alt_str: String = ""
        if len(self.alt) == 0:
            alt_str = "."
        else:
            for i in range(len(self.alt)):
                if i > 0:
                    alt_str += ","
                alt_str += self.alt[i]

        var qual_str: String = "."
        if self.qual >= 0.0:
            qual_str = str(self.qual)

        var info_str: String = "."
        if len(self.info) > 0:
            info_str = ""
            var first: Bool = True
            for key in self.info:
                if not first:
                    info_str += ";"
                first = False
                var val: String = self.info[key]
                if len(val) > 0:
                    info_str += key + "=" + val
                else:
                    info_str += key

        var line: String = (
            self.chrom + "\t" + str(self.pos) + "\t" + self.id + "\t" +
            self.ref + "\t" + alt_str + "\t" + qual_str + "\t" +
            self.filter + "\t" + info_str
        )

        # 添加基因型数据
        if len(self.genotypes) > 0:
            line += "\tGT"
            for i in range(len(self.genotypes)):
                line += "\t" + str(self.genotypes[i])

        return line


# ============================================================================
# 变异集合
# ============================================================================

struct VariantSet:
    """
    变异记录集合。

    管理多条变异记录，支持基本操作。

    注意 (S4): 当前实现将所有变异记录保存在内存中。
    对于大型VCF文件（>100万变异），建议使用 VCFReader 的流式读取
    方法 (open_and_iterate) 逐行处理，避免内存溢出。
    未来版本计划添加分批加载和磁盘缓存支持。

    Attributes:
        variants: 变异记录列表。
        metadata: 集合元数据。
    """

    var variants: List[Variant]
    var metadata: Dict[String, String]

    fn __init__(inout self):
        """初始化空的变异集合。"""
        self.variants = List[Variant]()
        self.metadata = Dict[String, String]()

    fn __len__(self) -> Int:
        """返回变异数量。"""
        return len(self.variants)

    fn add(inout self, variant: Variant) -> None:
        """添加变异记录。"""
        self.variants.append(variant)

    fn get(self, index: Int) -> Variant:
        """获取指定索引的变异记录。"""
        return self.variants[index]

    fn count_snps(self) -> Int:
        """统计SNP数量。"""
        var count: Int = 0
        for i in range(len(self.variants)):
            if self.variants[i].is_snp():
                count += 1
        return count

    fn count_indels(self) -> Int:
        """统计INDEL数量。"""
        var count: Int = 0
        for i in range(len(self.variants)):
            if self.variants[i].is_indel():
                count += 1
        return count

    fn count_by_chrom(self) -> Dict[String, Int]:
        """按染色体统计变异数量。"""
        var counts: Dict[String, Int] = Dict[String, Int]()
        for i in range(len(self.variants)):
            var chrom: String = self.variants[i].chrom
            if counts.contains(chrom):
                counts[chrom] = counts[chrom] + 1
            else:
                counts[chrom] = 1
        return counts

    fn clear(inout self) -> None:
        """清空所有变异记录。"""
        self.variants = List[Variant]()

    fn summary(self) -> String:
        """返回集合摘要信息。"""
        var result: String = "=== VariantSet Summary ===\n"
        result += "Total variants: " + str(len(self.variants)) + "\n"
        result += "SNPs: " + str(self.count_snps()) + "\n"
        result += "INDELs: " + str(self.count_indels()) + "\n"
        return result


# ============================================================================
# 辅助函数
# ============================================================================

fn _parse_int(s: String) -> Int:
    """将字符串解析为整数，验证输入字符。"""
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
    if negative:
        result = -result
    return result

fn _parse_float(s: String) -> Float64:
    """将字符串解析为浮点数，支持科学计数法。"""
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
        var exp_str: String = s[e_pos+1:]
        var exp_val: Int = _parse_int(exp_str)
        var multiplier: Float64 = 1.0
        if exp_val > 0:
            for i in range(exp_val):
                multiplier *= 10.0
            return mantissa * multiplier
        elif exp_val < 0:
            var neg_exp: Int = -exp_val
            for i in range(neg_exp):
                multiplier *= 10.0
            return mantissa / multiplier
        return mantissa

    return _parse_float_simple(s)

fn _parse_float_simple(s: String) -> Float64:
    """解析简单浮点数（无科学计数法）。"""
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

fn _split_string(text: String, delimiter: String) -> List[String]:
    """按分隔符拆分字符串。"""
    var parts: List[String] = List[String]()
    var current: String = ""
    for i in range(len(text)):
        if text[i:i+1] == delimiter:
            parts.append(current)
            current = ""
        else:
            current += text[i:i+1]
    parts.append(current)
    return parts
