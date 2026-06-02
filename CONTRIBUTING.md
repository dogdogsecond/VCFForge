# Contributing to VCFForge

这个项目是一个 **Mojo 语言学习项目**，欢迎所有想通过动手实践学习 Mojo 的贡献者！

## 如何贡献

### 🐛 报告 Bug
- 提交 Issue 时请说明：Mojo 版本、运行环境、复现步骤
- 教学项目的 bug 也是学习机会——欢迎提交 PR 修复

### 💡 改进建议
- 改进现有模块的代码质量
- 优化算法实现（HWE、卡方、字符串解析）
- 增加注释和文档
- 添加新的教学示例

### 📚 增加学习资源
- 添加更多模块级别的代码注释
- 编写教学用的 Jupyter Notebook
- 创建更丰富的示例 VCF 数据

### 🧪 测试
- 增加更多测试用例覆盖边界情况
- 改进测试框架的断言工具

## 开发环境

```bash
# 安装 Mojo SDK
# https://docs.modular.com/max/install

# 克隆
git clone https://github.com/YOUR-USERNAME/VCFForge.git
cd VCFForge

# 运行所有测试
make test

# 运行特定测试
mojo run tests/test_variant.mojo
mojo run tests/test_filter.mojo
```

## 代码规范

- 使用 `fn` 而非 `def` 定义结构体方法（Mojo 严格模式）
- 所有 `inout self` 方法需明确标注
- 私有辅助函数使用 `_` 前缀
- 为每个公开结构体和方法添加文档注释

## 学习资源

- [Mojo 官方文档](https://docs.modular.com/mojo/)
- [Mojo 标准库](https://github.com/modular/mojo)
- [Mojo 社区论坛](https://forum.modular.com/)