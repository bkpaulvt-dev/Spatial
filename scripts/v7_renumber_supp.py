"""Manuscript V7 (to-do T116): number the supplementary tables, figures and notes in order of first citation (main text first, then the
supplement itself), reorder their blocks in paper/supplementary.tex and rewrite paper/supp_labels_v7.tex. Idempotent: run after any edit
that adds a citation.   python scripts/v7_renumber_supp.py"""
import os, re
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
P = lambda f: os.path.join(ROOT, "paper", f)
lab = open(P("supp_labels_v7.tex")).read()
defs = re.findall(r"\\newcommand\{\\(S[TFN]\w+)\}\{(S?\d+)\}", lab)
macros = [m for m, _ in defs]; old = dict(defs)
main = open(P("main.tex")).read(); main = main[main.index("\\begin{document}"):]
supp = open(P("supplementary.tex")).read()
head, rest = supp.split("\\begin{document}", 1)
cite = lambda txt: [m for m in re.findall(r"\\(S[TFN][A-Za-z]+)", txt) if m in old]
order = []
for m in cite(main) + cite(rest) + macros:
    if m not in order:
        order.append(m)
new = {}
for kind, pre in (("ST", "S"), ("SF", "S"), ("SN", "")):
    for i, m in enumerate([m for m in order if m.startswith(kind)], 1):
        new[m] = f"{pre}{i}"
inv = {(m[:2], old[m]): m for m in macros}              # (kind, old number) -> macro

# split the body into notes / tables / figures blocks
i_t = rest.index("\\clearpage\\section*{Supplementary Tables}"); i_f = rest.index("\\clearpage\\section*{Supplementary Figures}")
notes_part, tab_part, fig_part = rest[:i_t], rest[i_t:i_f], rest[i_f:]
pre_n, *nblocks = re.split(r"(?=\\subsection\*\{Supplementary Note )", notes_part)
def key_note(b):
    m = re.match(r"\\subsection\*\{Supplementary Note (\\SN\w+|\d+)(?:\{\})?\.", b).group(1)
    return m[1:] if m.startswith("\\") else inv[("SN", m)]
def split_blocks(part, title):
    starts = [mm.start() for mm in re.finditer(r"\\begin\{(table|figure)\}|\\par\\medskip\\noindent\\textbf\{Supplementary Table", part)]
    pre = part[:starts[0]]; blocks = [part[a:b] for a, b in zip(starts, starts[1:] + [None])]
    tail = ""
    if "\\end{document}" in blocks[-1]:
        k = blocks[-1].index("\\end{document}"); tail = blocks[-1][k:]; blocks[-1] = blocks[-1][:k]
    return pre, blocks, tail
def key_block(b, kind, word):
    m = re.search(r"Supplementary " + word + r" (\\S[TF]\w+|S\d+)(?:\{\})?\.", b).group(1)
    return m[1:] if m.startswith("\\") else inv[(kind, m)]
pre_t, tblocks, _ = split_blocks(tab_part, "Tables"); pre_f, fblocks, tail = split_blocks(fig_part, "Figures")
srt = lambda bl, f: sorted(bl, key=lambda b: int(re.sub(r"\D", "", new[f(b)])))
nblocks = srt(nblocks, key_note); tblocks = srt(tblocks, lambda b: key_block(b, "ST", "Table")); fblocks = srt(fblocks, lambda b: key_block(b, "SF", "Figure"))
# captions and headings: use the macros so the numbers follow supp_labels_v7.tex
nblocks = [re.sub(r"^\\subsection\*\{Supplementary Note \d+\.", lambda mm: "\\subsection*{Supplementary Note \\" + key_note(b) + "{}.", b) for b in nblocks]
tblocks = [re.sub(r"(\\textbf\{Supplementary Table )S\d+\.", lambda mm: mm.group(1) + "\\" + key_block(b, "ST", "Table") + ".", b, count=1) for b in tblocks]
fblocks = [re.sub(r"(\\textbf\{Supplementary Figure )S\d+\.", lambda mm: mm.group(1) + "\\" + key_block(b, "SF", "Figure") + ".", b, count=1) for b in fblocks]
body = pre_n + "".join(b if b.endswith("\n\n") else b.rstrip("\n") + "\n\n" for b in nblocks) + pre_t + "".join(tblocks) + pre_f + "".join(fblocks) + tail
# literal cross-references inside the supplement
body = re.sub(r"Supplementary Table~?\s?S(\d+)(?=[ .,;)}])", lambda mm: "Supplementary Table~\\" + inv[("ST", "S" + mm.group(1))] + "{}", body)
open(P("supplementary.tex"), "w").write(head + "\\begin{document}" + body)
with open(P("supp_labels_v7.tex"), "w") as fh:
    fh.write("% Supplementary numbering of manuscript V7, in order of first citation (main text, then supplement); written by\n"
             "% scripts/v7_renumber_supp.py. Macro names are unchanged from earlier versions.\n")
    for m in order:
        fh.write(f"\\newcommand{{\\{m}}}{{{new[m]}}}\n")
for m in order:
    print(f"{m:16s} {old[m]:>4s} -> {new[m]}")
