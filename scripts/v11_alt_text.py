"""Manuscript V11 (copy of v10_alt_text.py): write paper/figure_alt_text.md from the "Alt text:" line of each figure legend in paper/main.tex.

Macros are expanded with the values LaTeX uses (the number files in the order main.tex reads them; a later definition wins).
The graphical-abstract entry is kept from the existing file (it has no legend in main.tex).
    python scripts/v11_alt_text.py
"""
import os, re

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
P = lambda *p: os.path.join(ROOT, *p)
main = open(P("paper", "main.tex")).read()

mac = {}
for f in re.findall(r"^\\input\{\.\./results/([^}]*)\}", main, flags=re.M):
    for name, val in re.findall(r"\\(?:re)?newcommand\{?\\([A-Za-z]+)\}?\{(.*)\}\s*$", open(P("results", f)).read(), flags=re.M):
        mac[name] = val


def plain(t):
    for _ in range(3):                                      # macros may contain macros
        t = re.sub(r"\\([A-Za-z]+)\{\}", lambda m: mac.get(m.group(1), m.group(0)), t)
        t = re.sub(r"\\([A-Za-z]+)(?![A-Za-z{])", lambda m: mac.get(m.group(1), m.group(0)), t)
    t = t.replace("$-$", "−").replace("$\\lambda=$", "λ = ").replace("$\\lambda$", "λ").replace("\\%", "%").replace("~", " ")
    t = re.sub(r"\$([^$]*)\$", r"\1", t).replace("``", "\"").replace("''", "\"").replace("\\_", "_")
    t = re.sub(r"\\textbf\{([^}]*)\}|\\emph\{([^}]*)\}|\\texttt\{([^}]*)\}", lambda m: next(g for g in m.groups() if g is not None), t)
    left = re.findall(r"\\[A-Za-z]+", t)
    assert not left, f"unexpanded LaTeX in alt text: {left}"
    return re.sub(r"\s+", " ", t).strip()


figs = []
for env in re.findall(r"\\begin\{figure\*?\}.*?\\end\{figure\*?\}", main, flags=re.S):
    m = re.search(r"Alt text:(.*?)\}\s*\\label", env, flags=re.S)
    if m:
        figs.append(plain(m.group(1)))
old = open(P("paper", "figure_alt_text.md")).read()
ga = re.search(r"^\*\*Graphical abstract\.\*\*.*$", old, flags=re.M).group(0)
cap = lambda s: s[0].upper() + s[1:]
out = ["# Alternative text for the figures (manuscript V11; paste into the NAR submission system)", "",
       f"Taken from the \"Alt text:\" line of each figure legend in paper/main.tex (figure numbers of V11, {len(figs)} main figures; one sentence each).", "", ga, ""]
for i, t in enumerate(figs, 1):
    out += [f"**Figure {i}.** {cap(t)}", ""]
open(P("paper", "figure_alt_text.md"), "w").write("\n".join(out))
print(f"figure_alt_text.md: graphical abstract + {len(figs)} figures")
