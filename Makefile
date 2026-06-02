.PHONY: help build test lint clean docs benchmark docker

help:  ## 显示帮助信息
	@echo "VCFForge - VCF文件解析与过滤工具集"
	@echo ""
	@echo "可用命令:"
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | sort | \
		awk 'BEGIN {FS = ":.*?## "}; {printf "  %-15s %s\n", $$1, $$2}'

build:  ## 编译项目
	mojo build vcfforge/cli/main.mojo -o bin/vcfforge

test:  ## 运行所有测试
	mojo run tests/test_variant.mojo
	mojo run tests/test_vcf_reader.mojo
	mojo run tests/test_filter.mojo
	mojo run tests/test_stats.mojo

test-variant:  ## 运行变异数据结构测试
	mojo run tests/test_variant.mojo

test-reader:  ## 运行VCF读取器测试
	mojo run tests/test_vcf_reader.mojo

test-filter:  ## 运行过滤器测试
	mojo run tests/test_filter.mojo

test-stats:  ## 运行统计模块测试
	mojo run tests/test_stats.mojo

benchmark:  ## 运行性能基准测试
	mojo run benchmarks/bench_vcf.mojo

lint:  ## 运行代码检查
	mojo format --check vcfforge/

format:  ## 格式化代码
	mojo format vcfforge/ tests/ benchmarks/

clean:  ## 清理构建产物
	rm -rf bin/ build/ dist/
	find . -type f -name "*.mojo-binary" -delete

docs:  ## 生成文档
	@echo "文档生成需要额外工具配置"

docker-build:  ## 构建Docker镜像
	docker build -t vcfforge:latest .

docker-run:  ## 运行Docker容器
	docker run --rm -it -v $(PWD)/data:/data vcfforge:latest

release:  ## 创建发布包
	@echo "打包发布版本 v$(shell grep version pyproject.toml | head -1 | cut -d'"' -f2)"

ci: test lint  ## 运行CI检查
	@echo "所有CI检查通过"
