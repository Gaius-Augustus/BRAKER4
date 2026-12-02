# rustar-aligner (Rust reimplementation of STAR) with samtools, for the
# rustar_index and rustar_align rules of BRAKER4 (rnaseq_aligner = rustar).
#
# Everything is pinned: the rustar commit, the Rust toolchain, the Debian
# base and samtools. A new rustar version means a new image tag and a new
# default rustar_image in the Snakefile and rules/common.smk.
# Build, check and push: see build_push.sh and README.md in this directory.

# ---- rustar build stage ----
FROM rust:1.99.0-bookworm AS rustar_builder

ARG RUSTAR_COMMIT=32fbbc13f6355675dfe87bcced2df04c855ffdd4

RUN apt-get update && apt-get install -y --no-install-recommends \
        pkg-config \
        git \
        ca-certificates \
        curl \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build
RUN git init -q . \
    && git remote add origin https://github.com/scverse/rustar-aligner.git \
    && git fetch -q --depth 1 origin "${RUSTAR_COMMIT}" \
    && git checkout -q FETCH_HEAD \
    && test "$(git rev-parse HEAD)" = "${RUSTAR_COMMIT}"

# Baseline x86-64 target (no target-cpu), so the binary runs on every node.
# --locked: the crates are the ones in the upstream Cargo.lock.
# GIT_SHORT_HASH is read by build.rs and printed by --version.
RUN GIT_SHORT_HASH="$(echo "${RUSTAR_COMMIT}" | cut -c1-7)" \
        cargo build --release --locked \
    && strip target/release/rustar-aligner \
    && cp target/release/rustar-aligner /rustar-aligner

# Licence notices of every crate linked into the binary, generated the way
# the upstream Dockerfile does it (pinned cargo-about, checked by SHA-256).
RUN scripts/third-party-licenses.sh /THIRD_PARTY_LICENSES.md

# ---- samtools build stage ----
FROM debian:bookworm-20261123-slim AS samtools_builder

ARG SAMTOOLS_VERSION=1.21

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        zlib1g-dev \
        libbz2-dev \
        liblzma-dev \
        wget \
        bzip2 \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# No libcurl (remote file access is not needed) and no curses (no tview),
# so the runtime stage needs only zlib, bzip2 and lzma, all in the base.
RUN wget -q https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2 \
    && tar xjf samtools-${SAMTOOLS_VERSION}.tar.bz2 \
    && cd samtools-${SAMTOOLS_VERSION} \
    && ./configure --prefix=/opt/samtools --without-curses --disable-libcurl \
    && make -j"$(nproc)" \
    && make install \
    && cd .. \
    && rm -rf samtools-${SAMTOOLS_VERSION} samtools-${SAMTOOLS_VERSION}.tar.bz2

# ---- runtime stage ----
FROM debian:bookworm-20261123-slim

LABEL maintainer="Katharina Hoff <katharina.hoff@uni-greifswald.de>"
LABEL description="rustar-aligner 0.2.0 (commit 32fbbc1) and samtools 1.21 for BRAKER4"
LABEL org.opencontainers.image.source="https://github.com/scverse/rustar-aligner"
LABEL org.opencontainers.image.revision="32fbbc13f6355675dfe87bcced2df04c855ffdd4"

# procps for ps/top in debugging; bash, awk (mawk), grep (with -P),
# util-linux (flock), coreutils (mktemp, df) and gzip are in the base image.
RUN apt-get update && apt-get install -y --no-install-recommends \
        procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=rustar_builder /rustar-aligner /usr/local/bin/rustar-aligner
COPY --from=samtools_builder /opt/samtools/bin/samtools /usr/local/bin/samtools

# rustar-aligner is MIT licensed; a binary distribution has to carry its
# licence, the notices of ported code (LICENSES/) and of linked crates.
COPY --from=rustar_builder /build/LICENSE /usr/share/doc/rustar-aligner/LICENSE
COPY --from=rustar_builder /build/LICENSES/ /usr/share/doc/rustar-aligner/LICENSES/
COPY --from=rustar_builder /THIRD_PARTY_LICENSES.md /usr/share/doc/rustar-aligner/THIRD_PARTY_LICENSES.md

# Verify installs and the tools the BRAKER4 rules use inside this image
RUN rustar-aligner --version \
    && rustar-aligner --version | grep -q 32fbbc1 \
    && samtools --version | head -1 \
    && echo "ok" | grep -qP "^o" \
    && flock --version \
    && command -v mktemp df awk gzip bash

WORKDIR /data
