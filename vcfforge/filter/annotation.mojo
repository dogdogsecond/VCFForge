"""
VCFForge 注释过滤模块

提供基于变异注释信息的过滤器。
包括等位基因频率、预测影响和变异后果过滤。
"""

from collections import List, Dict


# ============================================================================
# 影响等级
# ============================================================================

struct ImpactLevel:
    """
    变异影响等级。

    Attributes:
        level_id: 等级标识 (0=HIGH, 1=MODERATE, 2=LOW, 3=MODIFIER)。
        name: 等级名称。
    """

    var level_id: Int
    var name: String

    fn __init__(inout self, level_id: Int, name: String):
        """初始化影响等级。"""
        self.level_id = level_id
        self.name = name

    @staticmethod
    fn high() -> ImpactLevel:
        """HIGH影响等级。"""
        return ImpactLevel(0, "HIGH")

    @staticmethod
    fn moderate() -> ImpactLevel:
        """MODERATE影响等级。"""
        return ImpactLevel(1, "MODERATE")

    @staticmethod
    fn low() -> ImpactLevel:
        """LOW影响等级。"""
        return ImpactLevel(2, "LOW")

    @staticmethod
    fn modifier() -> ImpactLevel:
        """MODIFIER影响等级。"""
        return ImpactLevel(3, "MODIFIER")

    fn __eq__(self, other: ImpactLevel) -> Bool:
        """比较等级。"""
        return self.level_id == other.level_id

    fn severity(self) -> Int:
        """返回严重程度 (0最严重, 3最轻)。"""
        return self.level_id


# ============================================================================
# 等位基因频率过滤器
# ============================================================================

struct AlleleFrequencyFilter:
    """
    基于等位基因频率(AF)的过滤器。

    Attributes:
        min_af: 最低等位基因频率。
        max_af: 最高等位基因频率。
        min_maf: 最低次等位基因频率 (MAF)。
        name: 过滤器名称。
        stats_passed: 通过计数。
        stats_failed: 失败计数。
        stats_no_data: 无数据计数。
    """

    var min_af: Float64
    var max_af: Float64
    var min_maf: Float64
    var name: String
    var stats_passed: Int
    var stats_failed: Int
    var stats_no_data: Int

    fn __init__(inout self, min_af: Float64, max_af: Float64):
        """
        初始化AF过滤器。

        Args:
            min_af: 最低AF (默认0.0)。
            max_af: 最高AF (默认1.0)。
        """
        self.min_af = min_af
        self.max_af = max_af
        self.min_maf = 0.0
        self.name = "AlleleFrequencyFilter"
        self.stats_passed = 0
        self.stats_failed = 0
        self.stats_no_data = 0

    fn set_maf_filter(inout self, min_maf: Float64) -> None:
        """
        设置MAF过滤器。

        Args:
            min_maf: 最低MAF (如 0.05 表示5%)。
        """
        self.min_maf = min_maf

    fn apply(self, af: Float64) -> Bool:
        """
        对AF值应用过滤。

        Args:
            af: 等位基因频率。

        Returns:
            True 如果通过过滤。
        """
        if af < 0.0:
            self.stats_no_data += 1
            return True  # 无数据时默认通过

        if af < self.min_af or af > self.max_af:
            self.stats_failed += 1
            return False

        # MAF过滤
        if self.min_maf > 0.0:
            var maf: Float64 = af
            if maf > 0.5:
                maf = 1.0 - maf
            if maf < self.min_maf:
                self.stats_failed += 1
                return False

        self.stats_passed += 1
        return True

    fn apply_from_info(self, info_map: Dict[String, String]) -> Bool:
        """
        从INFO字段提取AF并应用过滤。

        Args:
            info_map: INFO字段映射。

        Returns:
            True 如果通过过滤。
        """
        if not info_map.contains("AF"):
            self.stats_no_data += 1
            return True
        var af: Float64 = _parse_float(info_map["AF"])
        return self.apply(af)

    fn compute_af_from_counts(self, ac: Int, an: Int) -> Float64:
        """
        从等位基因计数计算AF。

        Args:
            ac: 等位基因计数 (Allele Count)。
            an: 总等位基因数 (Allele Number)。

        Returns:
            计算的AF值。
        """
        if an <= 0:
            return -1.0
        return Float64(ac) / Float64(an)

    fn total_evaluated(self) -> Int:
        """返回评估总数。"""
        return self.stats_passed + self.stats_failed

    fn summary(self) -> String:
        """返回摘要。"""
        var result: String = self.name + ": "
        result += str(self.stats_passed) + "/" + str(self.total_evaluated())
        result += " passed, " + str(self.stats_no_data) + " no data"
        return result


# ============================================================================
# 影响等级过滤器
# ============================================================================

struct ImpactFilter:
    """
    基于预测影响的过滤器。

    过滤保留指定影响等级的变异。

    Attributes:
        accepted_levels: 接受的影响等级列表。
        name: 过滤器名称。
        stats_passed: 通过计数。
        stats_failed: 失败计数。
        stats_no_data: 无数据计数。
    """

    var accepted_levels: List[String]
    var name: String
    var stats_passed: Int
    var stats_failed: Int
    var stats_no_data: Int

    fn __init__(inout self):
        """初始化默认过滤器（接受HIGH和MODERATE）。"""
        self.accepted_levels = List[String]()
        self.accepted_levels.append("HIGH")
        self.accepted_levels.append("MODERATE")
        self.name = "ImpactFilter"
        self.stats_passed = 0
        self.stats_failed = 0
        self.stats_no_data = 0

    fn set_levels(inout self, levels: List[String]) -> None:
        """设置接受的影响等级。"""
        self.accepted_levels = levels

    fn add_level(inout self, level: String) -> None:
        """添加接受的影响等级。"""
        self.accepted_levels.append(level)

    fn apply(self, impact_str: String) -> Bool:
        """
        对影响字符串应用过滤。

        Args:
            impact_str: 影响等级字符串 (如 "HIGH", "MODERATE")。

        Returns:
            True 如果通过过滤。
        """
        if len(impact_str) == 0 or impact_str == ".":
            self.stats_no_data += 1
            return True

        for i in range(len(self.accepted_levels)):
            if impact_str == self.accepted_levels[i]:
                self.stats_passed += 1
                return True

        self.stats_failed += 1
        return False

    fn apply_from_snpeff(self, info_map: Dict[String, String]) -> Bool:
        """
        从SnpEff注释的INFO字段中提取IMPACT并过滤。

        Args:
            info_map: INFO字段映射。

        Returns:
            True 如果通过过滤。
        """
        if not info_map.contains("IMPACT"):
            # 尝试从EFF或ANN字段提取
            if info_map.contains("ANN"):
                var impact: String = _extract_impact_from_ann(info_map["ANN"])
                return self.apply(impact)
            self.stats_no_data += 1
            return True
        return self.apply(info_map["IMPACT"])

    fn total_evaluated(self) -> Int:
        """返回评估总数。"""
        return self.stats_passed + self.stats_failed

    fn summary(self) -> String:
        """返回摘要。"""
        var levels_str: String = ""
        for i in range(len(self.accepted_levels)):
            if i > 0:
                levels_str += ","
            levels_str += self.accepted_levels[i]
        return (self.name + " [" + levels_str + "]: " +
                str(self.stats_passed) + "/" + str(self.total_evaluated()) + " passed")


# ============================================================================
# 变异后果过滤器
# ============================================================================

struct ConsequenceFilter:
    """
    基于变异后果(Consequence)的过滤器。

    根据SnpEff/VEP注释的变异后果类型过滤。

    Attributes:
        accepted_consequences: 接受的后果类型列表。
        rejected_consequences: 排除的后果类型列表。
        name: 过滤器名称。
        stats_passed: 通过计数。
        stats_failed: 失败计数。
    """

    var accepted_consequences: List[String]
    var rejected_consequences: List[String]
    var name: String
    var stats_passed: Int
    var stats_failed: Int

    fn __init__(inout self):
        """初始化后果过滤器。"""
        self.accepted_consequences = List[String]()
        self.rejected_consequences = List[String]()
        self.name = "ConsequenceFilter"
        self.stats_passed = 0
        self.stats_failed = 0

    fn add_accepted(inout self, consequence: String) -> None:
        """添加接受的后果类型。"""
        self.accepted_consequences.append(consequence)

    fn add_rejected(inout self, consequence: String) -> None:
        """添加排除的后果类型。"""
        self.rejected_consequences.append(consequence)

    fn set_coding_only(inout self) -> None:
        """设置为只保留编码区变异。"""
        self.accepted_consequences = List[String]()
        self.accepted_consequences.append("missense_variant")
        self.accepted_consequences.append("nonsense_variant")
        self.accepted_consequences.append("frameshift_variant")
        self.accepted_consequences.append("splice_acceptor_variant")
        self.accepted_consequences.append("splice_donor_variant")
        self.accepted_consequences.append("start_lost")
        self.accepted_consequences.append("stop_gained")
        self.accepted_consequences.append("stop_lost")
        self.accepted_consequences.append("inframe_insertion")
        self.accepted_consequences.append("inframe_deletion")

    fn set_rare_disease(inout self) -> None:
        """设置为罕见疾病研究常用过滤（高影响+中等影响）。"""
        self.accepted_consequences = List[String]()
        self.accepted_consequences.append("missense_variant")
        self.accepted_consequences.append("nonsense_variant")
        self.accepted_consequences.append("frameshift_variant")
        self.accepted_consequences.append("splice_acceptor_variant")
        self.accepted_consequences.append("splice_donor_variant")
        self.accepted_consequences.append("stop_gained")
        self.accepted_consequences.append("stop_lost")
        self.accepted_consequences.append("start_lost")

    fn apply(self, consequence: String) -> Bool:
        """
        对变异后果应用过滤。

        Args:
            consequence: 变异后果字符串。

        Returns:
            True 如果通过过滤。
        """
        if len(consequence) == 0 or consequence == ".":
            self.stats_passed += 1
            return True

        # 检查排除列表
        for i in range(len(self.rejected_consequences)):
            if _contains_substring(consequence, self.rejected_consequences[i]):
                self.stats_failed += 1
                return False

        # 如果接受列表为空，接受所有
        if len(self.accepted_consequences) == 0:
            self.stats_passed += 1
            return True

        # 检查接受列表
        for i in range(len(self.accepted_consequences)):
            if _contains_substring(consequence, self.accepted_consequences[i]):
                self.stats_passed += 1
                return True

        self.stats_failed += 1
        return False

    fn apply_from_ann(self, ann_str: String) -> Bool:
        """
        从SnpEff ANN字段应用过滤。

        ANN格式: Allele|Annotation|...|...

        Args:
            ann_str: ANN字段值。

        Returns:
            True 如果通过过滤。
        """
        var parts: List[String] = _split_by_pipe(ann_str)
        if len(parts) >= 2:
            return self.apply(parts[1])
        self.stats_passed += 1
        return True

    fn summary(self) -> String:
        """返回摘要。"""
        return (self.name + ": " + str(self.stats_passed) + " passed, " +
                str(self.stats_failed) + " failed")


# ============================================================================
# 自定义INFO字段过滤器
# ============================================================================

struct CustomInfoFilter:
    """
    基于自定义INFO字段的过滤器。

    支持数值型和标记型字段过滤。

    Attributes:
        field_name: INFO字段名。
        min_value: 最小值阈值。
        max_value: 最大值阈值。
        require_present: 要求字段存在。
        name: 过滤器名称。
        stats_passed: 通过计数。
        stats_failed: 失败计数。
    """

    var field_name: String
    var min_value: Float64
    var max_value: Float64
    var require_present: Bool
    var name: String
    var stats_passed: Int
    var stats_failed: Int

    fn __init__(inout self, field_name: String, min_val: Float64, max_val: Float64):
        """
        初始化自定义INFO过滤器。

        Args:
            field_name: INFO字段名。
            min_val: 最小值。
            max_val: 最大值。
        """
        self.field_name = field_name
        self.min_value = min_val
        self.max_value = max_val
        self.require_present = False
        self.name = "CustomInfoFilter(" + field_name + ")"
        self.stats_passed = 0
        self.stats_failed = 0

    fn apply(self, info_map: Dict[String, String]) -> Bool:
        """
        对INFO字段应用过滤。

        Args:
            info_map: INFO字段映射。

        Returns:
            True 如果通过过滤。
        """
        if not info_map.contains(self.field_name):
            if self.require_present:
                self.stats_failed += 1
                return False
            self.stats_passed += 1
            return True

        var val_str: String = info_map[self.field_name]

        # 尝试解析为数值
        var val: Float64 = _parse_float(val_str)
        if val >= self.min_value and val <= self.max_value:
            self.stats_passed += 1
            return True

        self.stats_failed += 1
        return False

    fn apply_flag(self, info_map: Dict[String, String]) -> Bool:
        """
        检查标记型字段是否存在。

        Args:
            info_map: INFO字段映射。

        Returns:
            True 如果字段存在。
        """
        if info_map.contains(self.field_name):
            self.stats_passed += 1
            return True
        self.stats_failed += 1
        return False

    fn summary(self) -> String:
        """返回摘要。"""
        var total: Int = self.stats_passed + self.stats_failed
        return (self.name + ": " + str(self.stats_passed) + "/" +
                str(total) + " passed")


# ============================================================================
# 辅助函数
# ============================================================================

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
        result = Float64(_parse_int_helper(int_part))
    if len(frac_part) > 0:
        var frac_val: Float64 = Float64(_parse_int_helper(frac_part))
        var divisor: Float64 = 1.0
        for i in range(len(frac_part)):
            divisor *= 10.0
        result += frac_val / divisor
    if negative:
        result = -result
    return result

fn _parse_int_helper(s: String) -> Int:
    """解析整数辅助函数。"""
    var result: Int = 0
    for i in range(len(s)):
        var ch: Int = ord(s[i:i+1]) - ord("0")
        if ch >= 0 and ch <= 9:
            result = result * 10 + ch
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

fn _split_by_pipe(text: String) -> List[String]:
    """按管道符(|)拆分。"""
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

fn _extract_impact_from_ann(ann_str: String) -> String:
    """
    从SnpEff ANN字段提取IMPACT等级。

    ANN格式中第3个字段(索引2)通常是IMPACT。

    Args:
        ann_str: ANN字段值。

    Returns:
        IMPACT字符串。
    """
    var parts: List[String] = _split_by_pipe(ann_str)
    if len(parts) >= 3:
        return parts[2]
    return ""
