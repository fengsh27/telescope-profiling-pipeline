"""Assemble the multi-panel manuscript figures from the full-cohort run (TARGET_Analysis, 3,155 samples)."""
import os
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import matplotlib.font_manager as fm

BASE = Path(os.environ.get("TARGET_TE_BASE", "."))
RUN = BASE / "TARGET_Analysis"
OUT = BASE / "manuscript_figures"
OUT.mkdir(exist_ok=True)
FONT = ImageFont.truetype(fm.findfont(fm.FontProperties(family="DejaVu Sans", weight="bold")), 90)


def load(cls, name):
    return Image.open(RUN / cls / "Output" / "figures" / f"{name}.png").convert("RGB")


def compose(rows, name, width=3600, pad=60, head=110):
    """Each row is scaled so its panels share one height and fill the full width."""
    placed, y, k = [], pad, 0
    for row in rows:
        h = (width - pad * (len(row) + 1)) / sum(im.width / im.height for im in row)
        x = pad
        for im in row:
            w = int(im.width * h / im.height)
            placed.append((im.resize((w, int(h)), Image.LANCZOS), x, y + head, "abcdefgh"[k]))
            k += 1
            x += w + pad
        y += int(h) + head + pad
    sheet = Image.new("RGB", (width, y), "white")
    draw = ImageDraw.Draw(sheet)
    for im, x, top, label in placed:
        sheet.paste(im, (x, top))
        draw.text((x, top - head), label, fill="black", font=FONT)
    sheet.save(OUT / f"{name}.png", dpi=(300, 300))
    print(name, sheet.size)


def figure1(width=3600, pad=60, head=110, left=1300):
    """Donut on the left, the two workflow panels stacked on the right."""
    donut = load("HERV", "Fig3_HERV_samples_by_cancer_type")
    flows = [load("HERV", "Fig4_HERV_filtering_workflow"), load("LINE", "Fig4_LINE_filtering_workflow")]
    right = width - left - 3 * pad
    flows = [im.resize((right, int(im.height * right / im.width)), Image.LANCZOS) for im in flows]
    donut = donut.resize((left, int(donut.height * left / donut.width)), Image.LANCZOS)
    height = pad + sum(im.height + head + pad for im in flows)
    sheet = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(sheet)
    top = (height - donut.height) // 2
    sheet.paste(donut, (pad, top))
    draw.text((pad, pad), "a", fill="black", font=FONT)
    y = pad
    for im, label in zip(flows, "bc"):
        draw.text((left + 2 * pad, y), label, fill="black", font=FONT)
        sheet.paste(im, (left + 2 * pad, y + head))
        y += im.height + head + pad
    sheet.save(OUT / "Figure1_samples_and_workflow.png", dpi=(300, 300))
    print("Figure1_samples_and_workflow", sheet.size)


figure1()
# Figures 2 and 4 are stacked vertically (a above b), as laid out in the manuscript.
compose([[load("HERV", "Fig2_HERV_genome_map")], [load("LINE", "Fig2_LINE_genome_map")]], "Figure2_profiled_loci",
        width=1800)
compose([[load("HERV", "Fig5_HERV_UMAP_by_cancer_type"), load("LINE", "Fig5_LINE_UMAP_by_cancer_type")],
         [load("HERV", "Fig5b_HERV_UMAP_by_library_mode"), load("LINE", "Fig5b_LINE_UMAP_by_library_mode")]],
        "Figure3_UMAP")
compose([[load("HERV", "Fig6_HERV_associated_loci_per_cancer_type")],
         [load("LINE", "Fig6_LINE_associated_loci_per_cancer_type")]], "Figure4_associated_loci", width=2400)
# Figure 5 is a single panel (cancer-type-associated loci by top cancer type), so it carries no panel label.
fig5 = load("HERV", "Fig7b_HERV_family_and_structure_by_cancer_type")
fig5.save(OUT / "Figure5_HERV_family_and_structure.png", dpi=(300, 300))
print("Figure5_HERV_family_and_structure", fig5.size)

# Figure 6 is the LINE-1 class figure as produced by 04_fig7_line_classes.py.
fig6 = load("LINE", "Fig7_LINE_L1Base_classes")
fig6.save(OUT / "Figure6_LINE_L1Base_classes.png", dpi=(300, 300))
print("Figure6_LINE_L1Base_classes", fig6.size)

# Figure 7 is the LINE-1 class composition by cancer type, in the same bar style as Figure 5.
fig7 = load("LINE", "Fig7b_LINE_class_composition_by_cancer_type")
fig7.save(OUT / "Figure7_LINE_class_by_cancer_type.png", dpi=(300, 300))
print("Figure7_LINE_class_by_cancer_type", fig7.size)
