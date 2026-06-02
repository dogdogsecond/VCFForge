# VCFForge Dockerfile
# 基于Mojo运行环境的高性能VCF文件解析与过滤工具

FROM modular/mojo:latest

LABEL maintainer="VCFForge Team"
LABEL description="VCFForge - High-performance VCF parsing and filtering toolkit"
LABEL version="0.1.0"

# 设置工作目录
WORKDIR /app

# 复制项目文件
COPY pyproject.toml ./
COPY Makefile ./
COPY vcfforge/ ./vcfforge/
COPY config/ ./config/
COPY tests/ ./tests/
COPY benchmarks/ ./benchmarks/
COPY data/ ./data/

# 编译CLI (失败时Docker构建将中止)
RUN mojo build vcfforge/cli/main.mojo -o /usr/local/bin/vcfforge

# 设置环境变量
ENV VCFFORGE_HOME=/app
ENV PATH="/usr/local/bin:${PATH}"

# 创建数据目录
RUN mkdir -p /data /output

# 创建非root用户
RUN useradd -m vcfforge && \
    chown -R vcfforge:vcfforge /app
USER vcfforge

# 健康检查
RUN echo "VCFForge v0.1.0 ready"

# 默认入口
ENTRYPOINT ["vcfforge"]
CMD ["info"]
