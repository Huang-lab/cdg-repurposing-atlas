# Convert a JATS XML file to plain text (one paragraph per line). Usage: python -I x2t.py in.xml out.txt
import sys,re,xml.etree.ElementTree as ET
try:
    root=ET.parse(sys.argv[1]).getroot()
except Exception as e:
    print('PARSEFAIL',sys.argv[1],e); sys.exit(0)
out=[]
for el in root.iter():
    if el.tag in ('p','title','article-title','td','th','caption'):
        t=' '.join(''.join(el.itertext()).split())
        if t: out.append(t)
open(sys.argv[2],'w').write('\n'.join(out))
print(sys.argv[2],len(out))
