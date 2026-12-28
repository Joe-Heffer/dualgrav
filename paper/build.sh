#!/usr/bin/env bash
set -euo pipefail

# Build HTML, EPUB, and PDF versions of the dualgrav working draft paper.
# Generated outputs are written to paper/build/ (ignored by git).

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${ROOT}/paper/build"
FIG_DIR="${BUILD_DIR}/figures"

BUILD_FIGURES=1
for arg in "$@"; do
  case "${arg}" in
    --no-figures)
      BUILD_FIGURES=0
      ;;
    --help|-h)
      echo "Usage: $0 [--no-figures]"
      echo "  --no-figures  Skip regenerating simulation figures."
      exit 0
      ;;
    *)
      echo "Unknown option: ${arg}" >&2
      exit 2
      ;;
  esac
done

mkdir -p "${FIG_DIR}"

if [[ "${BUILD_FIGURES}" -eq 1 ]]; then
  echo "Generating figures in ${FIG_DIR}..."
  uv run --locked python "${ROOT}/scripts/toy_reference_table.py" --output-dir "${FIG_DIR}"
  uv run --locked python "${ROOT}/scripts/self_gravity_figure.py" --output-dir "${FIG_DIR}"
  uv run --locked python "${ROOT}/scripts/explain_figures.py" --output-dir "${FIG_DIR}"
fi

RESOURCE_PATH="${ROOT}/paper:${BUILD_DIR}:${ROOT}/docs"
COMMON_ARGS=(
  --citeproc
  --number-sections
  --resource-path="${RESOURCE_PATH}"
  --metadata-file="${ROOT}/paper/metadata.yaml"
)

echo "Building HTML..."
pandoc "${ROOT}/paper/paper.md" \
  "${COMMON_ARGS[@]}" \
  --standalone \
  --embed-resources \
  --mathml \
  --toc \
  --css="${ROOT}/paper/style.css" \
  -o "${BUILD_DIR}/dualgrav-paper.html"

echo "Building EPUB..."
pandoc "${ROOT}/paper/paper.md" \
  "${COMMON_ARGS[@]}" \
  --to=epub3 \
  --mathml \
  --toc \
  --css="${ROOT}/paper/style.css" \
  -o "${BUILD_DIR}/dualgrav-paper.epub"

echo "Building PDF..."
pandoc "${ROOT}/paper/paper.md" \
  "${COMMON_ARGS[@]}" \
  --pdf-engine=xelatex \
  --include-in-header="${ROOT}/paper/preamble.tex" \
  -o "${BUILD_DIR}/dualgrav-paper.pdf"

echo "Built outputs:"
ls -lh \
  "${BUILD_DIR}/dualgrav-paper.html" \
  "${BUILD_DIR}/dualgrav-paper.epub" \
  "${BUILD_DIR}/dualgrav-paper.pdf"
