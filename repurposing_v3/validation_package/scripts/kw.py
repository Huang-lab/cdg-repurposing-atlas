# Print sentences containing a regex. Usage: python -I kw.py file regex [max]
import re,sys
t=open(sys.argv[1]).read()
sents=re.split(r'(?<=[.;])\s+(?=[A-Z(])|\n',t)
n=0
for s in sents:
    if re.search(sys.argv[2],s,re.I):
        print('*',s[:500]); n+=1
        if n>=int(sys.argv[3] if len(sys.argv)>3 else 10): break
