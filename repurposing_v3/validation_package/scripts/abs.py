# Write abstract text of a Europe PMC core JSON to text/PMID.abs.txt and print it
import json,sys,re
d=json.load(open(sys.argv[1]))
r=d['resultList']['result']
if not r: print('NOHIT'); sys.exit()
r=r[0]
t=re.sub('<[^>]+>','',r.get('abstractText',''))
open(sys.argv[2],'w').write(r.get('title','')+'\n'+str(r.get('pubYear'))+' '+r.get('doi','')+' '+r.get('journalInfo',{}).get('journal',{}).get('title','')+'\n'+t)
print(r.get('pmid'),r.get('pubYear'),r.get('doi'),r.get('title'));print(t)
