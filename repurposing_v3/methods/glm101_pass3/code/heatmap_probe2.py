import sys, numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
c0,c1 = int(sys.argv[2]), int(sys.argv[3])
sub=a[:,c0:c1+1]; col=(sub.max(2)-sub.min(2))>25
r=np.where(col.mean(1)>0.5)[0]; print('heatmap rows',r.min(),r.max(),r.max()-r.min()+1)
# colour bar: coloured pixels right of c1+150
right=a[:,c1+150:]; colr=(right.max(2)-right.min(2))>25
ys,xs=np.where(colr); print('bar y',ys.min(),ys.max(),'x',xs.min()+c1+150,xs.max()+c1+150)
