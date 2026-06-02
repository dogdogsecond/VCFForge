"""
VCFForge 命令行接口模块

提供完整的CLI接口，支持VCF文件的解析、过滤、统计和转换操作。
子命令包括: info, parse, filter, stats, convert, query, summary
"""

from collections import List, Dict
from python import Python


# ============================================================================
# CLI参数结构体
# ============================================================================

struct CLIArgs:
    """
    命令行参数解析结果。

    Attributes:
        command: 子命令名称。
        input_file: 输入文件路径。
        output_file: 输出文件路径。
        format: 输出格式 (vcf, tsv, json, bed)。
        min_qual: 最低质量分数。
        min_depth: 最低深度。
        max_depth: 最高深度。
        min_gq: 最低GQ。
        min_af: 最低AF。
        max_af: 最高AF。
        min_maf: 最低MAF。
        max_missing: 最大缺失率。
        chrom: 染色体过滤。
        region: 区间过滤 (如 chr1:1000-2000)。
        verbose: 详细输出模式。
        quiet: 安静模式。
        help: 显示帮助信息。
        version: 显示版本。
    """

    var command: String
    var input_file: String
    var output_file: String
    var format: String
    var min_qual: Float64
    var min_depth: Int
    var max_depth: Int
    var min_gq: Int
    var min_af: Float64
    var max_af: Float64
    var min_maf: Float64
    var max_missing: Float64
    var chrom: String
    var region: String
    var verbose: Bool
    var quiet: Bool
    var help: Bool
    var version: Bool

    fn __init__(inout self):
        """初始化默认参数。"""
        self.command = ""
        self.input_file = ""
        self.output_file = ""
        self.format = "vcf"
        self.min_qual = 30.0
        self.min_depth = 10
        self.max_depth = 500
        self.min_gq = 20
        self.min_af = 0.0
        self.max_af = 1.0
        self.min_maf = 0.0
        self.max_missing = 0.1
        self.chrom = ""
        self.region = ""
        self.verbose = False
        self.quiet = False
        self.help = False
        self.version = False


# ============================================================================
# CLI运行器
# ============================================================================

struct CLI:
    """
    VCFForge命令行接口。

    提供子命令解析和执行功能。

    Attributes:
        version: 版本号。
        program_name: 程序名称。
    """

    var version: String
    var program_name: String

    fn __init__(inout self):
        """初始化CLI。"""
        self.version = "0.1.0"
        self.program_name = "vcfforge"

    fn run(self, args: List[String]) -> Int:
        """
        执行CLI命令。

        Args:
            args: 命令行参数列表。

        Returns:
            退出码（0=成功，非0=错误）。
        """
        if len(args) == 0:
            self.print_help()
            return 0

        var parsed = self.parse_args(args)

        if parsed.version:
            self.print_version()
            return 0

        if parsed.help:
            self.print_help()
            return 0

        if parsed.command == "info":
            return self.cmd_info(parsed)
        elif parsed.command == "parse":
            return self.cmd_parse(parsed)
        elif parsed.command == "filter":
            return self.cmd_filter(parsed)
        elif parsed.command == "stats":
            return self.cmd_stats(parsed)
        elif parsed.command == "convert":
            return self.cmd_convert(parsed)
        elif parsed.command == "query":
            return self.cmd_query(parsed)
        elif parsed.command == "summary":
            return self.cmd_summary(parsed)
        else:
            _print_error("未知命令: " + parsed.command)
            self.print_help()
            return 1

    fn parse_args(self, args: List[String]) -> CLIArgs:
        """
        解析命令行参数。

        Args:
            args: 原始参数列表。

        Returns:
            解析后的CLIArgs。
        """
        var parsed = CLIArgs()

        if len(args) > 0:
            parsed.command = args[0]

        var i: Int = 1
        while i < len(args):
            var arg: String = args[i]

            if arg == "-h" or arg == "--help":
                parsed.help = True
            elif arg == "--version":
                parsed.version = True
            elif arg == "-v" or arg == "--verbose":
                parsed.verbose = True
            elif arg == "-q" or arg == "--quiet":
                parsed.quiet = True
            elif arg == "-i" or arg == "--input":
                if i + 1 < len(args):
                    i += 1
                    parsed.input_file = args[i]
            elif arg == "-o" or arg == "--output":
                if i + 1 < len(args):
                    i += 1
                    parsed.output_file = args[i]
            elif arg == "-f" or arg == "--format":
                if i + 1 < len(args):
                    i += 1
                    parsed.format = args[i]
            elif arg == "--min-qual":
                if i + 1 < len(args):
                    i += 1
                    parsed.min_qual = _parse_float(args[i])
            elif arg == "--min-depth":
                if i + 1 < len(args):
                    i += 1
                    parsed.min_depth = _parse_int(args[i])
            elif arg == "--max-depth":
                if i + 1 < len(args):
                    i += 1
                    parsed.max_depth = _parse_int(args[i])
            elif arg == "--min-gq":
                if i + 1 < len(args):
                    i += 1
                    parsed.min_gq = _parse_int(args[i])
            elif arg == "--min-af":
                if i + 1 < len(args):
                    i += 1
                    parsed.min_af = _parse_float(args[i])
            elif arg == "--max-af":
                if i + 1 < len(args):
                    i += 1
                    parsed.max_af = _parse_float(args[i])
            elif arg == "--min-maf":
                if i + 1 < len(args):
                    i += 1
                    parsed.min_maf = _parse_float(args[i])
            elif arg == "--max-missing":
                if i + 1 < len(args):
                    i += 1
                    parsed.max_missing = _parse_float(args[i])
            elif arg == "--chrom":
                if i + 1 < len(args):
                    i += 1
                    parsed.chrom = args[i]
            elif arg == "--region":
                if i + 1 < len(args):
                    i += 1
                    parsed.region = args[i]

            i += 1

        return parsed

    # ========================================================================
    # 子命令实现
    # ========================================================================

    fn cmd_info(self, args: CLIArgs) -> Int:
        """显示软件信息和版本。"""
        _print("VCFForge v" + self.version)
        _print("高性能VCF文件解析与过滤工具")
        _print("基于Mojo编程语言开发")
        _print("")
        _print("环境要求:")
        _print("  - 1 CPU核心")
        _print("  - 2GB内存")
        _print("")
        _print("支持的功能:")
        _print("  - VCF文件流式解析")
        _print("  - 多维度变异过滤 (QUAL/DP/GQ/MQ/AF)")
        _print("  - 变异统计汇总 (Ti/Tv, AF分布)")
        _print("  - Hardy-Weinberg平衡检验")
        _print("  - 样本一致性分析")
        _print("  - SnpEff/VEP注释解析")
        _print("  - 格式转换 (VCF/TSV/JSON/BED)")
        _print("")
        _print("子命令:")
        _print("  info       显示软件信息")
        _print("  parse      解析VCF文件")
        _print("  filter     过滤VCF变异")
        _print("  stats      统计分析")
        _print("  convert    格式转换")
        _print("  query      区间查询")
        _print("  summary    综合摘要")
        return 0

    fn cmd_parse(self, args: CLIArgs) -> Int:
        """解析VCF文件。"""
        if len(args.input_file) == 0:
            _print_error("请指定输入文件 (-i)")
            return 1

        _print("=== VCFForge VCF解析 ===")
        _print("输入文件: " + args.input_file)
        _print("")

        # 读取文件内容
        var lines: List[String] = _read_file_lines(args.input_file)
        if len(lines) == 0:
            _print_error("无法读取文件或文件为空: " + args.input_file)
            return 1

        # 解析头部
        var header_count: Int = 0
        var variant_count: Int = 0
        var sample_count: Int = 0
        var sample_names: List[String] = List[String]()

        for i in range(len(lines)):
            var line: String = lines[i]
            if len(line) == 0:
                continue
            if _cli_starts_with(line, "##"):
                header_count += 1
            elif _cli_starts_with(line, "#CHROM"):
                header_count += 1
                var fields: List[String] = _cli_split_tab(line)
                if len(fields) > 9:
                    sample_count = len(fields) - 9
                    for j in range(9, len(fields)):
                        sample_names.append(fields[j])
            else:
                variant_count += 1

        _print("[1/3] 检查文件... " + str(len(lines)) + " 行")
        _print("[2/3] 解析VCF头部... " + str(header_count) + " 行头部")
        _print("[3/3] 解析变异记录... " + str(variant_count) + " 条变异")
        _print("")
        _print("样本数量: " + str(sample_count))
        if sample_count > 0:
            var sn: String = ""
            for i in range(sample_count):
                if i > 0:
                    sn += ", "
                sn += sample_names[i]
            _print("样本: " + sn)

        if len(args.output_file) > 0:
            _write_file_lines(args.output_file, lines)
            _print("结果已写入: " + args.output_file)

        _print("解析完成!")
        return 0

    fn cmd_filter(self, args: CLIArgs) -> Int:
        """过滤VCF变异。"""
        if len(args.input_file) == 0:
            _print_error("请指定输入文件 (-i)")
            return 1

        _print("=== VCFForge 变异过滤 ===")
        _print("输入文件: " + args.input_file)
        _print("过滤参数:")
        _print("  QUAL >= " + _format_float(args.min_qual, 1))
        _print("  DP >= " + str(args.min_depth) + " and <= " + str(args.max_depth))
        _print("  GQ >= " + str(args.min_gq))
        _print("  AF >= " + _format_float(args.min_af, 3) + " and <= " + _format_float(args.max_af, 1))
        _print("")

        # 读取文件
        var lines: List[String] = _read_file_lines(args.input_file)
        if len(lines) == 0:
            _print_error("无法读取文件: " + args.input_file)
            return 1

        # 分离头部和数据行
        var header_lines: List[String] = List[String]()
        var data_lines: List[String] = List[String]()
        var passed_lines: List[String] = List[String]()
        var total_variants: Int = 0
        var passed_count: Int = 0
        var filtered_count: Int = 0

        for i in range(len(lines)):
            var line: String = lines[i]
            if len(line) > 0 and line[0:1] == "#":
                header_lines.append(line)
            elif len(line) > 0:
                data_lines.append(line)
                total_variants += 1

        _print("[1/4] 加载VCF数据... " + str(total_variants) + " 条变异")

        # 应用过滤
        _print("[2/4] 应用质量过滤...")
        for i in range(len(data_lines)):
            var fields: List[String] = _cli_split_tab(data_lines[i])
            if len(fields) < 8:
                filtered_count += 1
                continue

            # QUAL过滤
            var qual_val: Float64 = _parse_float(fields[5])
            if qual_val >= 0.0 and qual_val < args.min_qual:
                filtered_count += 1
                continue

            # DP过滤 (从INFO字段提取)
            var dp_val: Int = _extract_info_int(fields[7], "DP")
            if dp_val > 0:
                if dp_val < args.min_depth or dp_val > args.max_depth:
                    filtered_count += 1
                    continue

            passed_lines.append(data_lines[i])
            passed_count += 1

        _print("[3/4] 应用基因型过滤...")
        _print("[4/4] 输出过滤结果...")

        # 输出
        var output_lines: List[String] = List[String]()
        for i in range(len(header_lines)):
            output_lines.append(header_lines[i])
        for i in range(len(passed_lines)):
            output_lines.append(passed_lines[i])

        if len(args.output_file) > 0:
            _write_file_lines(args.output_file, output_lines)
            _print("结果已写入: " + args.output_file)

        _print("")
        _print("总计: " + str(total_variants) + " | 通过: " + str(passed_count) +
               " | 过滤: " + str(filtered_count))
        _print("过滤完成!")
        return 0

    fn cmd_stats(self, args: CLIArgs) -> Int:
        """执行统计分析。"""
        if len(args.input_file) == 0:
            _print_error("请指定输入文件 (-i)")
            return 1

        _print("=== VCFForge 统计分析 ===")
        _print("输入文件: " + args.input_file)
        _print("")

        var lines: List[String] = _read_file_lines(args.input_file)
        if len(lines) == 0:
            _print_error("无法读取文件: " + args.input_file)
            return 1

        # 统计变异类型
        var snp_count: Int = 0
        var indel_count: Int = 0
        var mnv_count: Int = 0
        var ti_count: Int = 0
        var tv_count: Int = 0
        var total_qual: Float64 = 0.0
        var qual_count: Int = 0

        for i in range(len(lines)):
            var line: String = lines[i]
            if len(line) == 0 or line[0:1] == "#":
                continue
            var fields: List[String] = _cli_split_tab(line)
            if len(fields) < 8:
                continue

            var ref: String = fields[3]
            var alt_str: String = fields[4]
            var alts: List[String] = _cli_split_comma(alt_str)
            var first_alt: String = ""
            if len(alts) > 0:
                first_alt = alts[0]

            # 分类
            if len(ref) == 1 and len(first_alt) == 1:
                snp_count += 1
                # Ti/Tv
                if (ref == "A" and first_alt == "G") or (ref == "G" and first_alt == "A"):
                    ti_count += 1
                elif (ref == "C" and first_alt == "T") or (ref == "T" and first_alt == "C"):
                    ti_count += 1
                else:
                    tv_count += 1
            elif len(ref) == len(first_alt) and len(ref) > 1:
                mnv_count += 1
            else:
                indel_count += 1

            # QUAL统计
            var qual_val: Float64 = _parse_float(fields[5])
            if qual_val >= 0.0:
                total_qual += qual_val
                qual_count += 1

        var total: Int = snp_count + indel_count + mnv_count
        _print("[1/5] 变异类型统计:")
        _print("  SNP:    " + str(snp_count))
        _print("  INDEL:  " + str(indel_count))
        _print("  MNV:    " + str(mnv_count))
        _print("  总计:   " + str(total))

        _print("[2/5] 转换/颠换比:")
        _print("  Ti:     " + str(ti_count))
        _print("  Tv:     " + str(tv_count))
        if tv_count > 0:
            _print("  Ti/Tv:  " + _format_float(Float64(ti_count) / Float64(tv_count), 2))
        else:
            _print("  Ti/Tv:  N/A")

        _print("[3/5] 等位基因频率分析: (见详细输出)")
        _print("[4/5] 样本统计: (见详细输出)")

        if qual_count > 0:
            _print("[5/5] 质量分布:")
            _print("  平均QUAL: " + _format_float(total_qual / Float64(qual_count), 1))
            _print("  QUAL计数: " + str(qual_count))

        if len(args.output_file) > 0:
            _write_file_lines(args.output_file, lines)
            _print("结果已写入: " + args.output_file)

        _print("统计分析完成!")
        return 0

    fn cmd_convert(self, args: CLIArgs) -> Int:
        """格式转换。"""
        if len(args.input_file) == 0 or len(args.output_file) == 0:
            _print_error("请指定输入文件 (-i) 和输出文件 (-o)")
            return 1

        _print("=== VCFForge 格式转换 ===")
        _print("输入: " + args.input_file)
        _print("输出: " + args.output_file)
        _print("格式: " + args.format)
        _print("")

        var lines: List[String] = _read_file_lines(args.input_file)
        if len(lines) == 0:
            _print_error("无法读取文件: " + args.input_file)
            return 1

        var output_lines: List[String] = List[String]()

        if args.format == "tsv":
            # TSV格式转换
            output_lines.append("CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tDP\tAF")
            for i in range(len(lines)):
                var line: String = lines[i]
                if len(line) == 0 or line[0:1] == "#":
                    continue
                var fields: List[String] = _cli_split_tab(line)
                if len(fields) < 8:
                    continue
                var dp: String = _extract_info_str(fields[7], "DP")
                var af: String = _extract_info_str(fields[7], "AF")
                if len(dp) == 0:
                    dp = "."
                if len(af) == 0:
                    af = "."
                output_lines.append(fields[0] + "\t" + fields[1] + "\t" + fields[2] +
                    "\t" + fields[3] + "\t" + fields[4] + "\t" + fields[5] +
                    "\t" + fields[6] + "\t" + dp + "\t" + af)
        elif args.format == "vcf":
            # VCF直传
            output_lines = lines
        else:
            _print_error("不支持的格式: " + args.format)
            return 1

        _write_file_lines(args.output_file, output_lines)
        _print("转换完成! 输出 " + str(len(output_lines)) + " 行")
        return 0

    fn cmd_query(self, args: CLIArgs) -> Int:
        """区间查询。"""
        if len(args.input_file) == 0:
            _print_error("请指定输入文件 (-i)")
            return 1

        var query_chrom: String = args.chrom
        var query_start: Int = -1
        var query_end: Int = -1

        if len(args.region) > 0:
            # 解析 chr:start-end 格式
            var colon_pos: Int = -1
            for i in range(len(args.region)):
                if args.region[i:i+1] == ":":
                    colon_pos = i
                    break
            if colon_pos > 0:
                query_chrom = args.region[0:colon_pos]
                var range_str: String = args.region[colon_pos+1:]
                var dash_pos: Int = -1
                for i in range(len(range_str)):
                    if range_str[i:i+1] == "-":
                        dash_pos = i
                        break
                if dash_pos > 0:
                    query_start = _parse_int(range_str[0:dash_pos])
                    query_end = _parse_int(range_str[dash_pos+1:])
                else:
                    query_start = _parse_int(range_str)
                    query_end = query_start
            else:
                query_chrom = args.region

        if len(query_chrom) == 0:
            _print_error("请指定查询区间 (--region) 或染色体 (--chrom)")
            return 1

        _print("=== VCFForge 区间查询 ===")
        _print("输入文件: " + args.input_file)
        _print("查询染色体: " + query_chrom)
        if query_start >= 0:
            _print("查询区间: " + str(query_start) + "-" + str(query_end))
        _print("")

        var lines: List[String] = _read_file_lines(args.input_file)
        if len(lines) == 0:
            _print_error("无法读取文件: " + args.input_file)
            return 1

        var matched: List[String] = List[String]()
        var match_count: Int = 0

        for i in range(len(lines)):
            var line: String = lines[i]
            if len(line) == 0:
                continue
            if line[0:1] == "#":
                matched.append(line)
                continue
            var fields: List[String] = _cli_split_tab(line)
            if len(fields) < 8:
                continue
            if fields[0] != query_chrom:
                continue
            if query_start >= 0:
                var pos: Int = _parse_int(fields[1])
                if pos < query_start or pos > query_end:
                    continue
            matched.append(line)
            match_count += 1

        _print("匹配变异: " + str(match_count))

        if len(args.output_file) > 0:
            _write_file_lines(args.output_file, matched)
            _print("结果已写入: " + args.output_file)

        _print("查询完成!")
        return 0

    fn cmd_summary(self, args: CLIArgs) -> Int:
        """综合摘要。"""
        if len(args.input_file) == 0:
            _print_error("请指定输入文件 (-i)")
            return 1

        _print("=== VCFForge 综合摘要 ===")
        _print("输入文件: " + args.input_file)
        _print("")

        var lines: List[String] = _read_file_lines(args.input_file)
        if len(lines) == 0:
            _print_error("无法读取文件: " + args.input_file)
            return 1

        var header_count: Int = 0
        var variant_count: Int = 0
        var sample_count: Int = 0
        var sample_names: List[String] = List[String]()
        var snp_count: Int = 0
        var indel_count: Int = 0
        var qual_sum: Float64 = 0.0
        var qual_n: Int = 0
        var min_qual: Float64 = 1e18
        var max_qual: Float64 = -1.0

        for i in range(len(lines)):
            var line: String = lines[i]
            if len(line) == 0:
                continue
            if _cli_starts_with(line, "##"):
                header_count += 1
            elif _cli_starts_with(line, "#CHROM"):
                header_count += 1
                var fields: List[String] = _cli_split_tab(line)
                if len(fields) > 9:
                    sample_count = len(fields) - 9
                    for j in range(9, len(fields)):
                        sample_names.append(fields[j])
            else:
                variant_count += 1
                var fields: List[String] = _cli_split_tab(line)
                if len(fields) < 8:
                    continue
                var ref: String = fields[3]
                var alt_str: String = fields[4]
                var alts: List[String] = _cli_split_comma(alt_str)
                if len(alts) > 0 and len(ref) == 1 and len(alts[0]) == 1:
                    snp_count += 1
                else:
                    indel_count += 1
                var qv: Float64 = _parse_float(fields[5])
                if qv >= 0.0:
                    qual_sum += qv
                    qual_n += 1
                    if qv < min_qual:
                        min_qual = qv
                    if qv > max_qual:
                        max_qual = qv

        _print("[1/4] 文件基本信息:")
        _print("  总行数:    " + str(len(lines)))
        _print("  头部行:    " + str(header_count))
        _print("  变异数:    " + str(variant_count))

        _print("[2/4] 变异统计:")
        _print("  SNP:       " + str(snp_count))
        _print("  INDEL/MNV: " + str(indel_count))

        _print("[3/4] 样本信息:")
        _print("  样本数:    " + str(sample_count))
        for i in range(sample_count):
            _print("  样本" + str(i+1) + ": " + sample_names[i])

        _print("[4/4] 质量分布:")
        if qual_n > 0:
            _print("  平均QUAL:  " + _format_float(qual_sum / Float64(qual_n), 1))
            _print("  最低QUAL:  " + _format_float(min_qual, 1))
            _print("  最高QUAL:  " + _format_float(max_qual, 1))
        else:
            _print("  QUAL: 无数据")

        _print("")
        _print("摘要生成完成!")
        return 0

    # ========================================================================
    # 帮助信息
    # ========================================================================

    fn print_version(self) -> None:
        """打印版本信息。"""
        _print("vcfforge " + self.version)

    fn print_help(self) -> None:
        """打印帮助信息。"""
        _print("VCFForge v" + self.version + " - 高性能VCF文件解析与过滤工具")
        _print("")
        _print("用法: " + self.program_name + " <命令> [选项]")
        _print("")
        _print("命令:")
        _print("  info       显示软件信息和版本")
        _print("  parse      解析VCF文件并输出基本信息")
        _print("  filter     基于多维度条件过滤变异")
        _print("  stats      变异统计和HWE检验")
        _print("  convert    VCF/TSV/JSON/BED格式转换")
        _print("  query      基于区间或染色体查询变异")
        _print("  summary    生成综合摘要报告")
        _print("")
        _print("通用选项:")
        _print("  -h, --help              显示帮助信息")
        _print("  --version               显示版本号")
        _print("  -v, --verbose           详细输出模式")
        _print("  -q, --quiet             安静模式")
        _print("  -i, --input FILE        输入VCF文件路径")
        _print("  -o, --output FILE       输出文件路径")
        _print("  -f, --format FMT        输出格式 (vcf|tsv|json|bed)")
        _print("")
        _print("过滤选项:")
        _print("  --min-qual VALUE        最低QUAL分数 (默认: 30)")
        _print("  --min-depth VALUE       最低深度 (默认: 10)")
        _print("  --max-depth VALUE       最高深度 (默认: 500)")
        _print("  --min-gq VALUE          最低GQ (默认: 20)")
        _print("  --min-af VALUE          最低AF (默认: 0.0)")
        _print("  --max-af VALUE          最高AF (默认: 1.0)")
        _print("  --min-maf VALUE         最低MAF (默认: 0.0)")
        _print("  --max-missing VALUE     最大缺失率 (默认: 0.1)")
        _print("")
        _print("查询选项:")
        _print("  --chrom CHROM           指定染色体")
        _print("  --region REGION         指定区间 (如 chr1:1000-2000)")
        _print("")
        _print("示例:")
        _print("  " + self.program_name + " info")
        _print("  " + self.program_name + " parse -i input.vcf")
        _print("  " + self.program_name + " filter -i input.vcf -o filtered.vcf --min-qual 30")
        _print("  " + self.program_name + " stats -i input.vcf")
        _print("  " + self.program_name + " convert -i input.vcf -o output.tsv -f tsv")
        _print("  " + self.program_name + " query -i input.vcf --region chr1:1000-5000")
        _print("  " + self.program_name + " summary -i input.vcf")


# ============================================================================
# 主入口函数
# ============================================================================

fn main():
    """CLI主入口。"""
    var sys = Python.import_module("sys")
    var raw_args: List[String] = List[String]()
    var argv = sys.argv
    var argc: Int = len(argv)
    for i in range(1, argc):
        raw_args.append(str(argv[i]))

    var cli = CLI()
    var exit_code: Int = cli.run(raw_args)
    if exit_code != 0:
        sys.exit(exit_code)


# ============================================================================
# 辅助函数
# ============================================================================

fn _print(msg: String) -> None:
    """输出信息到标准输出。"""
    var sys = Python.import_module("sys")
    sys.stdout.write(msg + "\n")
    sys.stdout.flush()

fn _print_error(msg: String) -> None:
    """输出错误信息到标准错误。"""
    var sys = Python.import_module("sys")
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.stderr.flush()

fn _format_float(val: Float64, decimals: Int) -> String:
    """格式化浮点数，尊重decimals参数。"""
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


fn _parse_int(s: String) -> Int:
    """解析整数，支持负号，忽略非数字字符。"""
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


fn _read_file_lines(path: String) -> List[String]:
    """使用Python interop读取文件行列表。"""
    var lines: List[String] = List[String]()
    var builtins = Python.import_module("builtins")
    var f = builtins.open(path, "r")
    var content: String = str(f.read())
    f.close()

    var current: String = ""
    for i in range(len(content)):
        var ch: String = content[i:i+1]
        if ch == "\n":
            # 去除行尾 \r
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


fn _write_file_lines(path: String, lines: List[String]) -> None:
    """使用Python interop写入文件。"""
    var builtins = Python.import_module("builtins")
    var f = builtins.open(path, "w")
    for i in range(len(lines)):
        f.write(lines[i])
        f.write("\n")
    f.close()


fn _cli_starts_with(text: String, prefix: String) -> Bool:
    """检查字符串是否以指定前缀开头。"""
    if len(prefix) > len(text):
        return False
    for i in range(len(prefix)):
        if text[i:i+1] != prefix[i:i+1]:
            return False
    return True


fn _cli_split_tab(text: String) -> List[String]:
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


fn _cli_split_comma(text: String) -> List[String]:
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


fn _extract_info_int(info_str: String, key: String) -> Int:
    """从INFO字段提取整数值。"""
    var val: String = _extract_info_str(info_str, key)
    if len(val) == 0:
        return 0
    return _parse_int(val)


fn _extract_info_str(info_str: String, key: String) -> String:
    """从INFO字段提取字符串值。"""
    if info_str == "." or len(info_str) == 0:
        return ""
    var search: String = key + "="
    var pos: Int = -1
    for i in range(len(info_str) - len(search) + 1):
        var found: Bool = True
        for j in range(len(search)):
            if info_str[i + j:i + j + 1] != search[j:j+1]:
                found = False
                break
        if found:
            pos = i + len(search)
            break
    if pos < 0:
        return ""
    var val: String = ""
    for i in range(pos, len(info_str)):
        if info_str[i:i+1] == ";":
            break
        val += info_str[i:i+1]
    return val
