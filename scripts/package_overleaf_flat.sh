#!/bin/sh
# Build deliverables/overleaf_package (layout of the Overleaf project: main.tex and supplementary.tex at the top level,
# results/ for macros and supplementary tables, figures/ for figures) from paper/, results/ and docs/figures/.
# Only files that the two documents actually \input or \includegraphics are copied; scripts/package_flatten.py then renames them.   sh scripts/package_overleaf_flat.sh
set -e
cd "$(dirname "$0")/.."
D=deliverables/overleaf_package
[ -n "$D" ] && rm -rf "./$D"; mkdir -p "$D/figures" "$D/results/supp"
for f in main supplementary; do
  sed -e 's#{{../docs/figures/}}#{{figures/}}#' -e 's#\\input{../results/#\\input{results/#g' "paper/$f.tex" > "$D/$f.tex"
done
cp paper/refs.bib paper/supp_labels_v7.tex paper/oup-authoring-template.cls paper/oup-plain.bst paper/nar.bst "$D/"
for f in $(cat "$D/main.tex" "$D/supplementary.tex" | grep -o '\\input{results/[^}]*}' | sed 's#\\input{##; s#}##' | sort -u); do cp "$f" "$D/$f"; done
for f in $(cat paper/main.tex paper/supplementary.tex | grep -o '{[A-Za-z0-9_.-]*\.\(png\|pdf\)}' | tr -d '{}' | sort -u); do cp "docs/figures/$f" "$D/figures/"; done
cp docs/figures/graphical_abstract.pdf docs/figures/graphical_abstract.png "$D/figures/"
cp paper/figure_alt_text.md "$D/"
# one numbers file, supp_labels.tex, no version labels in file names, figures named figure1..7, figureS1..7, graphical_abstract
. scripts/deepmed2_env.sh >/dev/null 2>&1 || true
"${PY:-/mnt/disk/bikashkumar/SpatialBench/env/bin/python}" scripts/package_flatten.py "$D"
sed -i 's/Taken from the "Alt text:" line of each figure legend in paper\/main.tex/Taken from the "Alt text:" line of each figure legend in main.tex/' "$D/figure_alt_text.md"
echo "files: $(find "$D" -type f | wc -l)"; du -sh "$D"
