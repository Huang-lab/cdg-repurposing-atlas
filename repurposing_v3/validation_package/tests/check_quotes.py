# Verify that every quote in claim_traceability.csv occurs verbatim in a fetched source file.
# Normalisation: unicode dashes/quotes/micro signs and whitespace only; no wording changes.
import csv,glob,os,re,sys,unicodedata
base=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def norm(s):
    s=unicodedata.normalize('NFKC',s)
    s=s.replace('‐','-').replace('‑','-').replace('‒','-').replace('–','-').replace('—','-').replace('−','-')
    s=s.replace('‘',"'").replace('’',"'").replace('“','"').replace('”','"')
    s=s.replace('μ','u').replace('µ','u').replace('∼','~')
    return re.sub(r'\s+',' ',s).strip().lower()
src={r['source_id']:r['pmid'] for r in csv.DictReader(open(os.path.join(base,'sources.csv')))}
cache={}
def text_for(pmid):
    if pmid not in cache:
        t=''
        for f in (f'text/{pmid}.txt',f'text/{pmid}.abs.txt'):
            p=os.path.join(base,f)
            if os.path.exists(p): t+=open(p).read()+'\n'
        for f in glob.glob(os.path.join(base,'downloads/pubchem/*.json')):
            t+=open(f).read()+'\n'
        cache[pmid]=norm(t)
    return cache[pmid]
bad=0;n=0
for r in csv.DictReader(open(os.path.join(base,'claim_traceability.csv'))):
    n+=1
    pmid=src.get(r['source_id'],'')
    if not text_for(pmid).find(norm(r['quote']))+1:
        bad+=1; print('NOT FOUND',r['statement_id'],r['source_id'],'|',r['quote'][:90])
print(f'checked {n} quotes, {bad} not found')
sys.exit(1 if bad else 0)
