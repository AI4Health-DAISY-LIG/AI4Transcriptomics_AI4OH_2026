# Python 3.12 (see .python-version) and the exact package versions of uv.lock.
# The code is not copied: mount this folder on /work, so results land on your machine.
#
# From practical/:
#   docker build -t ai4transcriptomics .
#   docker run --rm -v "${PWD}:/work" ai4transcriptomics python scripts/step1_fetch_and_audit.py
FROM python:3.12-slim-bookworm

COPY --from=ghcr.io/astral-sh/uv:0.13.0 /uv /usr/local/bin/uv

# The environment lives outside /work, so it never mixes with a .venv made on the host.
ENV UV_PROJECT_ENVIRONMENT=/opt/venv \
    UV_PYTHON_DOWNLOADS=never \
    UV_LINK_MODE=copy \
    PATH="/opt/venv/bin:$PATH" \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /build
COPY pyproject.toml uv.lock .python-version ./
RUN uv sync --locked --no-dev

WORKDIR /work
