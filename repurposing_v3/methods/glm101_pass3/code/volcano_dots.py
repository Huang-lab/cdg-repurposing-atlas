# List coloured (red or blue) dot centroids of a volcano panel in axis units, given two calibration points per axis.
import sys, numpy as np
from PIL import Image
from scipy import ndimage
path, xmax = sys.argv[1], int(sys.argv[2])
px0, vx0, px1, vx1, py0, vy0, py1, vy1 = map(float, sys.argv[3:11])
a = np.asarray(Image.open(path).convert('RGB')).astype(int)[:, :xmax]
r, g, b = a[..., 0], a[..., 1], a[..., 2]
red = (r > 170) & (g < 110) & (b < 110)
blue = (b > 90) & (r < 110) & (g < 110) & (b - r > 40)
for name, m in [('red', red), ('blue', blue)]:
    lab, n = ndimage.label(m)
    cs = ndimage.center_of_mass(m, lab, range(1, n + 1))
    sz = ndimage.sum(m, lab, range(1, n + 1))
    for (cy, cx), s in zip(cs, sz):
        if s < 4: continue
        x = vx0 + (cx - px0) * (vx1 - vx0) / (px1 - px0)
        y = vy0 + (cy - py0) * (vy1 - vy0) / (py1 - py0)
        print(f"{name}\t{cx:.0f}\t{cy:.0f}\t{x:.2f}\t{y:.2f}\t{int(s)}")
