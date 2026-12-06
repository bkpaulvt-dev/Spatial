#!/bin/sh
# Manuscript V8: build deliverables/overleaf_V8 (layout of the Overleaf project: main.tex and supplementary.tex at the top level,
# results/ for macros and supplementary tables, figures/ for figures) from paper/, results/ and docs/figures/.
# Only files that the two documents actually \input or \includegraphics are copied.   sh scripts/package_overleaf_v8.sh
set -e
cd "$(dirname "$0")/.."
D=deliverables/overleaf_V8
[ -n "$D" ] && rm -rf "./$D"; mkdir -p "$D/figures" "$D/results/supp"
for f in main supplementary; do
  sed -e 's#{{../docs/figures/}}#{{figures/}}#' -e 's#\\input{../results/#\\input{results/#g' "paper/$f.tex" > "$D/$f.tex"
done
cp paper/refs.bib paper/supp_labels_v7.tex "$D/"
for f in $(cat "$D/main.tex" "$D/supplementary.tex" | grep -o '\\input{results/[^}]*}' | sed 's#\\input{##; s#}##' | sort -u); do cp "$f" "$D/$f"; done
for f in $(cat paper/main.tex paper/supplementary.tex | grep -o '{[A-Za-z0-9_.-]*\.\(png\|pdf\)}' | tr -d '{}' | sort -u); do cp "docs/figures/$f" "$D/figures/"; done
echo "files: $(find "$D" -type f | wc -l)"; du -sh "$D"
cp docs/figures/nar_graphical_abstract_v8.pdf docs/figures/nar_graphical_abstract_v8.png "$D/figures/"
