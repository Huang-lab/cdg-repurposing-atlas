# Print search hits: pmid, pmcid, year, title
import json,sys
d=json.load(open(sys.argv[1]))
print(d.get('hitCount'))
for r in d.get('resultList',{}).get('result',[]):
    print(r.get('pmid'),r.get('pmcid'),r.get('pubYear'),r.get('isOpenAccess'),r.get('title','')[:150])
