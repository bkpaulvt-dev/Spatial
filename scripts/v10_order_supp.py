"""Number the supplementary tables by their first citation in the printed main text, as the co-author did on Overleaf (V10).

Reads paper/main.pdf (pdftotext; must be built from the current sources) and paper/supp_labels_v7.tex. Tables cited only in the
supplement keep their relative order after the cited ones. With --write it rewrites the table numbers in paper/supp_labels_v7.tex and
reorders the table blocks of paper/supplementary.tex (a "(continued)" block stays with its table); both documents must then be rebuilt.
Range citations in main.tex (\\STa--\\STb) must stay contiguous; the script stops if a new numbering would break one.
    python scripts/v10_order_supp.py [--write]
"""
import os, re, subprocess, sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "paper")
P = lambda f: os.path.join(ROOT, f)


def printed_order():
    t = subprocess.run(["pdftotext", P("main.pdf"), "-"], capture_output=True, text=True, check=True).stdout
    t = re.sub(r"-\n", "-", t).replace("\n", " ")
    seen = []
    for m in re.finditer(r"Supplementary\s+Tables?\s+(S\d+(?:\s*(?:,|and|–|-|to)\s*S\d+)*)", t):
        s = m.group(1)
        nums = []
        for a, sep, b in re.findall(r"S(\d+)(?:\s*(–|-|to)\s*S(\d+))?", s):
            nums += list(range(int(a), int(b) + 1)) if sep else [int(a)]
        for n in nums:
            if n not in seen:
                seen.append(n)
    return seen


def main(write):
    lab = open(P("supp_labels_v7.tex")).read()
    cur = {k: int(v) for k, v in re.findall(r"\\newcommand\{\\(ST[a-z]+)\}\{S(\d+)\}", lab)}
    by_num = {v: k for k, v in cur.items()}
    assert len(by_num) == len(cur), "two tables share a number"
    seen = [n for n in printed_order() if n in by_num]
    rest = [n for n in sorted(by_num) if n not in seen]
    new = {by_num[n]: i + 1 for i, n in enumerate(seen + rest)}
    moved = {k: (cur[k], new[k]) for k in cur if cur[k] != new[k]}
    print("printed first-citation order:", seen)
    print("not cited in the main text:", rest or "none")
    if not moved:
        print("numbering already follows the printed order"); return
    print("would renumber:", ", ".join(f"{k} S{a}->S{b}" for k, (a, b) in sorted(moved.items(), key=lambda kv: kv[1][0])))
    main_tex = open(P("main.tex")).read()
    for a, b in re.findall(r"\\(ST[a-z]+)\{?\}?\s*--\s*\\(ST[a-z]+)", main_tex):
        if new[b] - new[a] != cur[b] - cur[a] or new[b] < new[a]:
            sys.exit(f"range {a}--{b} would no longer be contiguous; rewrite that citation first")
    if not write:
        print("dry run: pass --write to apply"); return
    for k, n in new.items():
        lab = re.sub(r"(\\newcommand\{\\" + k + r"\}\{S)\d+\}", lambda g: g.group(1) + str(n) + "}", lab)
    s = open(P("supplementary.tex")).read()
    a = s.index("\\section*{Supplementary Tables}") + len("\\section*{Supplementary Tables}")
    b = s.index("\\clearpage\\section*{Supplementary Figures}")
    body = s[a:b]
    # a table set outside a table environment (STmethods, a page-breaking tabular) is the text between two environments: its own block
    blocks = [t for t in re.split(r"(\\begin\{table\}.*?\\end\{table\}\s*)", body, flags=re.S) if t.strip()]
    assert "".join(blocks).strip() == body.strip(), "table blocks do not add up to the section"
    assert all(re.search(r"Supplementary Table \\ST[a-z]+(\{\} \(continued\))?\.", t) for t in blocks), "a block without a table label; reorder by hand"
    groups = []
    for bl in blocks:
        m = re.search(r"Supplementary Table \\(ST[a-z]+)(\{\} \(continued\))?\.", bl)
        if m and m.group(2):
            groups[-1][1].append(bl)
        else:
            groups.append([m.group(1) if m else None, [bl]])
    assert all(g[0] in new for g in groups), [g[0] for g in groups if g[0] not in new]
    groups.sort(key=lambda g: new[g[0]])
    s = s[:a] + "\n" + "".join("".join(g[1]) for g in groups) + s[b:]
    open(P("supp_labels_v7.tex"), "w").write(lab)                  # both files only after every check has passed
    open(P("supplementary.tex"), "w").write(s)
    print("written; rebuild main.tex and supplementary.tex")


if __name__ == "__main__":
    main("--write" in sys.argv)
