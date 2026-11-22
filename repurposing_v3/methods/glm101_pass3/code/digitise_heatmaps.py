# Digitise the three published per-sample heatmaps (Fig 2B, Fig S1B, Fig S4B of Budhraja et al. 2024).
# Each cell colour is mapped to the nearest colour of the figure's own MIN-to-MAX colour bar, giving a value in [0, 1].
# The heatmaps are row-scaled by the authors, so only within-row comparisons are meaningful.
# Output: notes/heatmap_values.csv (figure, disease, protein, column label, value, distance to bar colour).
import sys, csv, numpy as np
from PIL import Image

G = sys.argv[1]
FIGS = [
    # figure, disease, image, heatmap x range, colour bar search window (x0, x1, y0, y1), row labels (top to bottom), column labels (left to right)
    ("Fig2B", "PMM2", f"{G}/downloads/pmc_figures/nihms-1993684-f0002.jpg", (1177, 1729), (1860, 1930, 690, 880),
     "HMGCR BACE1 SEMA7A APCDD1L AKR7A3 FDFT1 LDLR CXCL12 CERCAM ANGPTL4 RNF145 SKP2 SQLE ZNF768 TYMS CHCHD2 PAMR1 SEMA5A LUM STC2 CPXM2 CEMIP LAMA4 HSPA5 TNFRSF11B C1R DNAJB9 C1S SEMA3D SSR2".split(),
     ["P1_T", "P2_T", "P3_T", "P1_U", "P2_U", "P3_U"]),
    ("FigS1B", "ALG2", f"{G}/downloads/suppl_images/mmc1_p1_img1.jpg", (891, 1287), (1370, 1410, 455, 600),
     "HMGCR FADS2 FDFT1 SQLE LDLR AKR7A3 CERCAM RNF145 ANLN MSMO1 KIF23 ZNF211 HMGCS1 APOB RACGAP1 SULF1 GNAT3 EIF4EBP1 STC2 ADM FILIP1 SEMA3D LAMA4 SOD2 SSR2 TNFRSF11B C1R SVEP1 SERPINB2 C1S".split(),
     ["P1_T", "P2_T", "P3_T", "P1_U", "P2_U", "P3_U"]),
    ("FigS4B", "ALG11", f"{G}/downloads/suppl_images/mmc1_p4_img1.jpg", (896, 1276), (1370, 1410, 470, 615),
     "HMGCR FADS2 SQLE LDLR RNF145 MSMO1 CERCAM CYP51A1 FADS1 DHCR7 ZNF112 HIGD2A FAR1 SSPN GDAP1 SEMA5A AKR1C3 STAT1 GPNMB ANGPTL2 SNX9 WARS1 VWA5A GNAT3 EIF4EBP1 TNFRSF11B FILIP1 OR1M1 SERPINB2 ALDH1A3".split(),
     ["P1_T", "P2_T", "P1_U", "P2_U"]),
]

def coloured(px):
    return (px.max(-1) - px.min(-1)) > 25

rows_out = []
for fig, dis, path, (c0, c1), bx, prots, cols in FIGS:
    a = np.asarray(Image.open(path).convert("RGB")).astype(float)
    sub = a[:, c0:c1 + 1]
    r = np.where(coloured(sub).mean(1) > 0.5)[0]
    r0, r1 = r.min(), r.max()
    # colour bar: inside the search window, the columns that are mostly saturated, then the rows that are not white
    bx0, bx1, by0, by1 = bx
    win = a[by0:by1, bx0:bx1]
    xs = np.where(((win.max(2) - win.min(2)) > 40).mean(0) > 0.3)[0]
    xc = (xs.min() + xs.max()) // 2 + bx0
    prof = a[by0:by1, xc - 2:xc + 3].mean(1)
    nonwhite = np.where(prof.min(1) < 248)[0]
    y0, y1 = nonwhite.min() + by0 + 4, nonwhite.max() + by0 - 4  # trim the bar outline and JPEG edge pixels
    bar_full = a[y0:y1 + 1, xc - 2:xc + 3].mean(1)  # from MAX (top) to MIN (bottom)
    vals = np.linspace(1.0, 0.0, len(bar_full))
    nr, nc = len(prots), len(cols)
    h = (r1 - r0 + 1) / nr
    w = (c1 - c0 + 1) / nc
    for i, p in enumerate(prots):
        for j, cl in enumerate(cols):
            ya, yb = int(r0 + (i + 0.3) * h), int(r0 + (i + 0.7) * h)
            xa, xb = int(c0 + (j + 0.3) * w), int(c0 + (j + 0.7) * w)
            rgb = a[ya:yb + 1, xa:xb + 1].reshape(-1, 3).mean(0)
            d = np.sqrt(((bar_full - rgb) ** 2).sum(1))
            k = int(d.argmin())
            rows_out.append([fig, dis, p, cl, round(float(vals[k]), 3), round(float(d[k]), 1),
                             round(rgb[0]), round(rgb[1]), round(rgb[2])])
    print(fig, "grid rows", r0, r1, "row height", round(h, 2), "col width", round(w, 2), "bar", y0, y1, "x", xc,
          "bar top rgb", bar_full[0].round(), "bar mid", bar_full[len(bar_full)//2].round(), "bar bottom", bar_full[-1].round())

with open(f"{G}/notes/heatmap_values.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["figure", "disease", "protein", "column", "value_0min_1max", "rgb_distance_to_bar", "r", "g", "b"])
    w.writerows(rows_out)
d = np.array([r[5] for r in rows_out])
print("cells", len(rows_out), "max distance to bar colour", d.max(), "median", np.median(d))
