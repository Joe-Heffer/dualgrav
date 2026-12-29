# The environment that the results are made in. See docs/code/reproducing.md.
# Base images are pinned by digest. To update one, change the tag and the digest.
FROM ghcr.io/astral-sh/uv:0.11.32@sha256:df4cae8f3a96d175e2e5f992e597550000edbe78fdc2594d5cd8de1a217f504c AS uv

FROM python:3.12-slim-trixie@sha256:df5f432ededef71dda688441d1e57f631b2427541ac6cce5cf65da41745d3f76
LABEL org.opencontainers.image.source="https://github.com/Joe-Heffer/dualgrav" \
      org.opencontainers.image.licenses="MIT"

# GCC compiles the C kernels. git records the commit of each result. Pandoc and XeLaTeX build the paper.
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        gcc \
        git \
        libc6-dev \
        lmodern \
        pandoc \
        texlive-fonts-recommended \
        texlive-latex-extra \
        texlive-latex-recommended \
        texlive-xetex \
    && rm -rf /var/lib/apt/lists/*

COPY --from=uv /uv /usr/local/bin/uv
ENV UV_PYTHON_DOWNLOADS=never UV_LINK_MODE=copy

WORKDIR /dualgrav
COPY . .
RUN uv sync --locked
# The environment is complete, so uv needs no network after this.
ENV UV_OFFLINE=1

CMD ["scripts/reproduce.sh"]
