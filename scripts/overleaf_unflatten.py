"""Bring co-author edits made on Overleaf (flattened layout of scripts/package_flatten_v9.py) back into paper/ with the repository's names.

The forward mapping is rebuilt from the CURRENT paper/main.tex and paper/supplementary.tex (the sources the last package was made from):
  results/numbers.tex          <- the \\input lines of the macro files (main.tex and supplementary.tex each keep their own list)
  supp_labels.tex              <- supp_labels_v7.tex
  results/supp/<plain>.tex     <- ../results/supp/<versioned>.tex   (plus RENAMED, file names chosen on Overleaf)
  figures/figureN.pdf          <- the N-th \\includegraphics of main.tex; figures/figureSN.pdf likewise in supplementary.tex
and inverted. Writes paper/main.tex, paper/supplementary.tex and paper/supp_labels_v7.tex; files under results/ on Overleaf are only
compared (they are generated here: edits there must be ported into the generator, which this script lists).
    python scripts/overleaf_unflatten.py <overleaf checkout> [--write]"""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
# table files renamed on Overleaf by the co-author (repository name -> Overleaf name)
RENAMED = {"lottery.tex": "init_starts.tex", "audit.tex": "label_screen.tex"}
plain = lambda f: re.sub(r"_v\d+(?=\.(pdf|png|tex)$)", "", re.sub(r"^(v\d+[a-z]?_|review_)(b\d+[a-z]?_)?", "", f))
flat_table = lambda f: RENAMED.get(f, plain(f))
inc = lambda txt: re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", txt)


def mapping(main, supp):
    m = {}
    for f in re.findall(r"\\input\{\.\./results/supp/([^}]+)\}", main + supp):
        m["results/supp/" + flat_table(f)] = "../results/supp/" + f
    for i, f in enumerate(inc(main), 1):
        m[f"figure{i}.pdf"] = f
    for i, f in enumerate(inc(supp), 1):
        m[f"figureS{i}.pdf"] = f
    return m


def unflatten(txt, mac_lines, m):
    txt = txt.replace("\\graphicspath{{figures/}}", "\\graphicspath{{../docs/figures/}}")
    txt = re.sub(r"\\starts(?=[A-Z])", lambda g: "\\lot", txt)   # V11 package: macro prefix "lot" was renamed to "starts"
    txt = txt.replace("\\input{results/numbers.tex}", "\n".join(mac_lines), 1)
    txt = txt.replace("\\input{supp_labels.tex}", "\\input{supp_labels_v7.tex}")
    for a, b in m.items():
        if a.startswith("results/"):
            txt = txt.replace("{" + a + "}", "{" + b + "}")
        else:
            txt = re.sub(r"(?<=\{)" + re.escape(a) + r"(?=\})", b, txt)
    return txt


def main():
    ol = sys.argv[1]; write = "--write" in sys.argv
    pm, ps = open(os.path.join(ROOT, "paper", "main.tex")).read(), open(os.path.join(ROOT, "paper", "supplementary.tex")).read()
    m = mapping(pm, ps)
    mac = lambda t: [l for l in t.split("\n") if re.fullmatch(r"(\\input\{\.\./results/paper_macros[^}]*\})+", l.strip())]
    om, os_ = open(os.path.join(ol, "main.tex")).read(), open(os.path.join(ol, "supplementary.tex")).read()
    nm, ns = unflatten(om, mac(pm), m), unflatten(os_, mac(ps), m)
    left = sorted(set(re.findall(r"\{(figure S?\d+\.pdf|figureS?\d+\.pdf|results/supp/[^}]+|results/numbers\.tex|supp_labels\.tex)\}", nm + ns)))
    assert not left, f"names not mapped back: {left}"
    # generated files edited on Overleaf: list them (the edit has to go into the generator)
    inv = {v.replace("../", ""): k for k, v in m.items() if k.startswith("results/")}
    changed = []
    for rel, flat in sorted(inv.items()):
        a, b = os.path.join(ROOT, rel), os.path.join(ol, flat)
        if not os.path.exists(b):
            changed.append(f"{flat}: missing on Overleaf")
            continue
        strip = lambda s: [l for l in s.split("\n") if not l.lstrip().startswith("%")]
        if strip(open(a).read()) != strip(open(b).read()):
            changed.append(f"{flat} (repository {rel})")
    print("generated files that differ on Overleaf:", changed or "none")
    if write:
        open(os.path.join(ROOT, "paper", "main.tex"), "w").write(nm)
        open(os.path.join(ROOT, "paper", "supplementary.tex"), "w").write(ns)
        open(os.path.join(ROOT, "paper", "supp_labels_v7.tex"), "w").write(open(os.path.join(ol, "supp_labels.tex")).read())
        print("written: paper/main.tex, paper/supplementary.tex, paper/supp_labels_v7.tex")


if __name__ == "__main__":
    main()
