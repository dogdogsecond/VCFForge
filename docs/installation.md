# 安装指南

## 系统要求

- **CPU**: 1核心及以上
- **内存**: 2GB及以上
- **操作系统**: Linux/macOS/Windows
- **编程语言**: Mojo

## 安装Mojo

请参考 [Mojo官方文档](https://docs.modular.com/mojo/manual/get-started/) 安装Mojo编程语言。

## 从源码安装

```bash
git clone https://github.com/vcfforge/vcfforge.git
cd vcfforge
make build
```

编译后的二进制文件位于 `bin/vcfforge`。

## Docker安装

```bash
docker build -t vcfforge:latest .
docker run --rm vcfforge:latest info
```

## 验证安装

```bash
vcfforge info
vcfforge --version
make test
```
