# The image to run picard-rs in, e.g. as a WDL task's `docker:`. It is not the oracle image
# (tools/oracle), which runs Picard itself.
#
#   docker build -f packaging/Dockerfile -t picard-rs .
#   docker run --rm -v "$PWD":/data -w /data picard-rs picard MarkDuplicates --INPUT in.bam --OUTPUT md.bam --METRICS_FILE m.txt
#
# Every tool is a binary on PATH under its Picard name, and `picard <Tool>` dispatches to them as
# bioconda's `picard` wrapper does. bash is there because Cromwell runs a task's script with it,
# and R with ggplot2 and cowplot because the tools draw their PDF charts with them (docs/plots.md).

# Pinned toolchain: 1.99 and 1.100 miscompile release builds.
FROM rust:1.98.0-bookworm AS build
# isal-sys builds ISA-L with autotools and nasm.
RUN apt-get update -qq \
 && apt-get install -y -qq --no-install-recommends cmake nasm autoconf automake libtool \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . .
RUN cargo build --profile dist --locked \
 && for src in crates/picard-analysis/src/bin/*.rs; do \
      install -D "target/dist/$(basename "$src" .rs)" "/out/$(basename "$src" .rs)"; \
    done \
 && install packaging/picard /out/picard

FROM debian:bookworm-slim
RUN apt-get update -qq \
 && apt-get install -y -qq --no-install-recommends bash ca-certificates procps \
      r-base-core r-cran-ggplot2 r-cran-cowplot \
 && rm -rf /var/lib/apt/lists/* \
 && Rscript -e 'library(ggplot2); library(cowplot)'
COPY --from=build /out/ /usr/local/bin/
COPY LICENSE NOTICE THIRD-PARTY-NOTICES /usr/share/doc/picard-rs/
RUN SortSam --version
CMD ["bash"]
