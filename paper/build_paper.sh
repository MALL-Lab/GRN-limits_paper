#!/bin/bash
# Compile the manuscript.
#
# Usage:
#   cd paper && bash build_paper.sh
#
# Output: paper/manuscript.pdf
#
# Compilation reads the LaTeX sources, the figures and the supplementary file
# written by scripts/run_all.py. Run that chain first if any result changed.

set -euo pipefail

# TeX binaries: the directory in TEXBIN, or else the pdflatex on the PATH.
if [ -z "${TEXBIN:-}" ]; then
  if ! command -v pdflatex >/dev/null 2>&1; then
    echo "pdflatex not found: install a TeX distribution or set TEXBIN" >&2
    exit 1
  fi
  TEXBIN="$(dirname "$(command -v pdflatex)")"
fi
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE/latex"

# bibtex does not look inside theme/, and the class declares \bibliographystyle
# {bxv_abbrvnat} without a path, so the .bst has to sit next to the sources.
cp -f theme/bxv_abbrvnat.bst . 2>/dev/null || true

echo "=== Compiling the manuscript ==="
"$TEXBIN/pdflatex" -interaction=nonstopmode -halt-on-error 00_Article_Merge.tex > /dev/null
if grep -rq "citation" ./*.aux 2>/dev/null; then
  echo "=== Bibliography ==="
  "$TEXBIN/bibtex" 00_Article_Merge 2>&1 | grep -E "Warning|Error|error|couldn't" || true
fi

# Repeat until the cross-references converge. With floating figures three fixed
# passes are not always enough, and the PDF would carry stale references while
# the log only warns "Rerun to get cross-references right".
for i in 1 2 3 4; do
  "$TEXBIN/pdflatex" -interaction=nonstopmode -halt-on-error 00_Article_Merge.tex > /dev/null
  if ! grep -q "Rerun to get" 00_Article_Merge.log; then
    break
  fi
  echo "  extra pass $i (cross-references still changing)"
done

if grep -q "Rerun to get" 00_Article_Merge.log; then
  echo "WARNING: the cross-references did not converge after 4 passes"
fi

mv 00_Article_Merge.pdf "$HERE/manuscript.pdf"
echo "=== OK: paper/manuscript.pdf ==="

L=00_Article_Merge.log
n_undef=$(grep -cE "Reference .* undefined|Citation .* undefined" "$L" || true)
n_over=$(grep -c "Overfull" "$L" || true)
n_err=$(grep -c "^!" "$L" || true)
n_pages=$(grep -o "Output written.*(\([0-9]*\) pages" "$L" | grep -o "[0-9]* pages" || echo "?")
echo "    $n_pages | errors: $n_err | overfull: $n_over | unresolved references: $n_undef"

if [ "$n_undef" != "0" ]; then
  echo "WARNING: there are unresolved references or citations"
  grep -E "Reference .* undefined|Citation .* undefined" "$L" | sort -u
fi
