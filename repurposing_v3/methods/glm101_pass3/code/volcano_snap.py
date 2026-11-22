# Snap eye-placed label positions to the nearest dot centroid on a volcano panel and convert to axis units.
# Input TSV: protein, approx_px_x, approx_px_y (eye-placed on the image). Output: protein, px, py, log2FC, -log10 p, pixels.
import sys, numpy as np
from PIL import Image
from scipy import ndimage
path, spec = sys.argv[1], sys.argv[2]
px0, vx0, px1, vx1, py0, vy0, py1, vy1 = map(float, sys.argv[3:11])
a = np.asarray(Image.open(path).convert('RGB')).astype(int)
r, g, b = a[..., 0], a[..., 1], a[..., 2]
sat = ((r - g) > 60) | (((b - r) > 20) & ((b - g) > 20))  # red or navy dot pixels; black leader lines and grey dots excluded
lab, n = ndimage.label(sat)
for line in open(spec):
    if not line.strip() or line.startswith('#'): continue
    prot, x, y = line.split()[:3]; x, y = int(x), int(y)
    W = 14
    sub = lab[y - W:y + W + 1, x - W:x + W + 1]
    ids = [i for i in np.unique(sub) if i]
    best = None
    for i in ids:
        ys, xs = np.where(lab == i)
        if len(ys) > 400: continue  # a merged cluster or a line, not a single dot
        cy, cx = ys.mean(), xs.mean()
        d = np.hypot(cx - x, cy - y)
        if best is None or d < best[0]: best = (d, cx, cy, len(ys))
    if best is None:
        print(f"{prot}\tNA\tNA\tNA\tNA\t0"); continue
    d, cx, cy, s = best
    fx = vx0 + (cx - px0) * (vx1 - vx0) / (px1 - px0)
    fy = vy0 + (cy - py0) * (vy1 - vy0) / (py1 - py0)
    print(f"{prot}\t{cx:.0f}\t{cy:.0f}\t{fx:.2f}\t{fy:.2f}\t{s}")
