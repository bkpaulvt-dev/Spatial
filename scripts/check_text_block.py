"""Pages whose content runs past the text block (margin 2 cm) of a compiled PDF: lowest and right-most word of every page except the page number.
    python scripts/check_text_block.py paper/supplementary.pdf [margin in mm, default 20]"""
import re, subprocess, sys
pdf = sys.argv[1]; m = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
out = subprocess.run(["pdftotext", "-bbox", pdf, "-"], capture_output=True, text=True).stdout
bad = 0
for i, pg in enumerate(re.split(r"<page ", out)[1:], 1):
    w, h = (float(x) for x in re.match(r'width="([\d.]+)" height="([\d.]+)"', pg).groups())
    W = [(float(a), float(b), float(c), float(d), t) for a, b, c, d, t in re.findall(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">(.*?)</word>', pg)]
    W = [x for x in W if not (x[4] == str(i) and abs((x[0] + x[2]) / 2 - w / 2) < 5 and x[3] > h - m * 72 / 25.4)]      # page number
    if not W:
        continue
    low = (max(x[3] for x in W) - (h - m * 72 / 25.4)) * 25.4 / 72; right = (max(x[2] for x in W) - (w - m * 72 / 25.4)) * 25.4 / 72
    if low > 1.0 or right > 1.0:
        bad += 1; print(f"page {i}: {max(low, 0):.1f} mm below, {max(right, 0):.1f} mm right of the text block")
print("pages past the text block:", bad)
