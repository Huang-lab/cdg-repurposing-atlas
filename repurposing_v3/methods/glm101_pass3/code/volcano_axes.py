# Find the axes (long dark lines) and the coloured dots of a volcano panel (diagnostic and digitising helper).
import sys, numpy as np
from PIL import Image
from scipy import ndimage
a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
xmax = int(sys.argv[2])
a = a[:, :xmax]
dark = a.max(2) < 90
# horizontal axis: row with the longest dark run
best = (0, 0, 0, 0)
for y in range(a.shape[0]):
    lab, n = ndimage.label(dark[y])
    if n:
        sizes = ndimage.sum(dark[y], lab, range(1, n + 1))
        k = int(np.argmax(sizes))
        if sizes[k] > best[0]:
            xs = np.where(lab == k + 1)[0]; best = (sizes[k], y, xs.min(), xs.max())
print('x axis: y', best[1], 'x from', best[2], 'to', best[3])
bestv = (0, 0, 0, 0)
for x in range(a.shape[1]):
    lab, n = ndimage.label(dark[:, x])
    if n:
        sizes = ndimage.sum(dark[:, x], lab, range(1, n + 1))
        k = int(np.argmax(sizes))
        if sizes[k] > bestv[0]:
            ys = np.where(lab == k + 1)[0]; bestv = (sizes[k], x, ys.min(), ys.max())
print('y axis: x', bestv[1], 'y from', bestv[2], 'to', bestv[3])
# tick marks below the x axis: dark pixels in the 3-12 px below the axis line
yb = best[1]
tick = dark[yb + 3:yb + 12].mean(0) > 0.6
lab, n = ndimage.label(tick)
print('x ticks', [int(np.mean(np.where(lab == i)[0])) for i in range(1, n + 1)])
tick = dark[:, max(0, bestv[1] - 12):bestv[1] - 3].mean(1) > 0.6
lab, n = ndimage.label(tick)
print('y ticks', [int(np.mean(np.where(lab == i)[0])) for i in range(1, n + 1)])
