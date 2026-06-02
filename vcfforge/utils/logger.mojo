"""
VCFForge 日志工具模块

提供日志级别管理和格式化输出功能。
支持DEBUG/INFO/WARN/ERROR级别。
"""

from collections import List
from python import Python


# ============================================================================
# 日志级别
# ============================================================================

struct LogLevel:
    """
    日志级别定义。

    Attributes:
        level_id: 级别数值 (0=DEBUG, 1=INFO, 2=WARN, 3=ERROR, 4=SILENT)。
        name: 级别名称。
    """

    var level_id: Int
    var name: String

    fn __init__(inout self, level_id: Int, name: String):
        """初始化日志级别。"""
        self.level_id = level_id
        self.name = name

    @staticmethod
    fn debug() -> LogLevel:
        """DEBUG级别。"""
        return LogLevel(0, "DEBUG")

    @staticmethod
    fn info() -> LogLevel:
        """INFO级别。"""
        return LogLevel(1, "INFO")

    @staticmethod
    fn warn() -> LogLevel:
        """WARN级别。"""
        return LogLevel(2, "WARN")

    @staticmethod
    fn error() -> LogLevel:
        """ERROR级别。"""
        return LogLevel(3, "ERROR")

    @staticmethod
    fn silent() -> LogLevel:
        """SILENT级别（禁用所有输出）。"""
        return LogLevel(4, "SILENT")


# ============================================================================
# 日志记录器
# ============================================================================

struct Logger:
    """
    日志记录器。

    管理日志级别和输出格式。

    Attributes:
        min_level: 最低输出级别。
        prefix: 日志前缀。
        show_timestamp: 是否显示时间戳。
        show_level: 是否显示级别。
        log_count: 日志条目计数。
        error_count: 错误计数。
        warn_count: 警告计数。
    """

    var min_level: Int
    var prefix: String
    var show_timestamp: Bool
    var show_level: Bool
    var log_count: Int
    var error_count: Int
    var warn_count: Int

    fn __init__(inout self):
        """初始化默认日志记录器（INFO级别）。"""
        self.min_level = 1  # INFO
        self.prefix = "VCFForge"
        self.show_timestamp = False
        self.show_level = True
        self.log_count = 0
        self.error_count = 0
        self.warn_count = 0

    fn __init__(inout self, level: Int):
        """使用指定级别初始化。"""
        self.min_level = level
        self.prefix = "VCFForge"
        self.show_timestamp = False
        self.show_level = True
        self.log_count = 0
        self.error_count = 0
        self.warn_count = 0

    fn set_level(inout self, level: Int) -> None:
        """设置最低输出级别。"""
        self.min_level = level

    fn set_prefix(inout self, prefix: String) -> None:
        """设置日志前缀。"""
        self.prefix = prefix

    fn debug(self, message: String) -> None:
        """输出DEBUG级别日志。"""
        self._log(0, "DEBUG", message)

    fn info(self, message: String) -> None:
        """输出INFO级别日志。"""
        self._log(1, "INFO", message)

    fn warn(self, message: String) -> None:
        """输出WARN级别日志。"""
        self.warn_count += 1
        self._log(2, "WARN", message)

    fn error(self, message: String) -> None:
        """输出ERROR级别日志。"""
        self.error_count += 1
        self._log(3, "ERROR", message)

    fn _log(inout self, level: Int, level_name: String, message: String) -> None:
        """内部日志输出方法。"""
        if level < self.min_level:
            return

        self.log_count += 1

        var formatted: String = ""
        if self.show_level:
            formatted += "[" + level_name + "] "
        if len(self.prefix) > 0:
            formatted += self.prefix + ": "
        formatted += message

        # 使用Python interop输出
        var sys = Python.import_module("sys")
        sys.stdout.write(formatted + "\n")
        sys.stdout.flush()

    fn progress(self, current: Int, total: Int, label: String) -> None:
        """
        输出进度信息。

        Args:
            current: 当前进度。
            total: 总量。
            label: 进度标签。
        """
        if total <= 0:
            return
        var pct: Int = Int(Float64(current) / Float64(total) * 100.0)
        if pct > 100:
            pct = 100
        self.info(label + ": " + str(current) + "/" + str(total) +
                  " (" + str(pct) + "%)")

    fn summary(self) -> String:
        """返回日志统计。"""
        var result: String = "Logger: " + str(self.log_count) + " entries"
        if self.warn_count > 0:
            result += ", " + str(self.warn_count) + " warnings"
        if self.error_count > 0:
            result += ", " + str(self.error_count) + " errors"
        return result

    fn has_errors(self) -> Bool:
        """是否有错误日志。"""
        return self.error_count > 0


# ============================================================================
# 格式化输出工具
# ============================================================================

struct Formatter:
    """
    输出格式化工具。

    提供表格和报告的格式化功能。
    """

    fn __init__(inout self):
        """初始化。"""
        pass

    @staticmethod
    fn table_row(columns: List[String], widths: List[Int]) -> String:
        """
        格式化表格行。

        列值超过列宽时截断，不足时右填充空格。

        Args:
            columns: 列值列表。
            widths: 列宽列表。

        Returns:
            格式化的表格行字符串。
        """
        var row: String = ""
        for i in range(len(columns)):
            var col: String = columns[i]
            var width: Int = 0
            if i < len(widths):
                width = widths[i]
            # 截断超过列宽的值
            if width > 0 and len(col) > width:
                col = col[0:width]
            row += _pad_right(col, width)
            if i < len(columns) - 1:
                row += " | "
        return row

    @staticmethod
    fn separator(widths: List[Int]) -> String:
        """
        生成分隔线。

        Args:
            widths: 列宽列表。

        Returns:
            分隔线字符串。
        """
        var sep: String = ""
        for i in range(len(widths)):
            for j in range(widths[i]):
                sep += "-"
            if i < len(widths) - 1:
                sep += "-+-"
        return sep

    @staticmethod
    fn header_banner(title: String) -> String:
        """
        生成标题横幅。

        Args:
            title: 标题文本。

        Returns:
            横幅字符串。
        """
        var line: String = ""
        var width: Int = len(title) + 4
        for i in range(width):
            line += "="
        var banner: String = line + "\n"
        banner += "| " + title + " |\n"
        banner += line + "\n"
        return banner


# ============================================================================
# 辅助函数
# ============================================================================

fn _pad_right(text: String, width: Int) -> String:
    """右填充空格。"""
    var result: String = text
    while len(result) < width:
        result += " "
    return result
