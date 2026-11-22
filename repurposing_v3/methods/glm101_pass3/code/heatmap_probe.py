# Locate the heatmap grid and colour bar in a figure image (diagnostic only).
import sys, numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
x0 = int(sys.argv[2])  # only search to the right of this x
sub = a[:, x0:]
mx, mn = sub.max(2), sub.min(2)
col = (mx - mn) > 25  # coloured (not grey/white/black)
cols = col.mean(0); rows = col.mean(1)
def runs(v, thr):
    idx = np.where(v > thr)[0]
    if len(idx) == 0: return []
    out=[]; s=idx[0]; p=idx[0]
    for i in idx[1:]:
        if i != p+1: out.append((s,p)); s=i
        p=i
    out.append((s,p)); return out
print('col runs', [(s+x0,e+x0,e-s+1) for s,e in runs(cols, 0.2)])
print('row runs', [(s,e,e-s+1) for s,e in runs(rows, 0.05)])
