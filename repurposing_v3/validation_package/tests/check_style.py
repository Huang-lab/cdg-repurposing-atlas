# Check deliverables: no em dash, every source_id used in the text exists, every traceability source_id exists.
import csv,os,re,sys,glob
base=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ids={r['source_id'] for r in csv.DictReader(open(os.path.join(base,'sources.csv')))}
bad=0
files=[f for f in glob.glob(os.path.join(base,'*.md'))+glob.glob(os.path.join(base,'*.csv'))]
for f in files:
    t=open(f).read()
    if os.path.basename(f)=='claim_traceability.csv':
        # Verbatim quotes may contain source punctuation; check only the non-quote columns.
        t=' '.join(r['statement']+' '+r['statement_id']+' '+r['source_id'] for r in csv.DictReader(open(f)))
    if '—' in t or '–' in t:
        print('DASH in',os.path.basename(f)); bad+=1
    for m in set(re.findall(r'\bS\d{2}\b',t)):
        if m not in ids: print('UNKNOWN source id',m,'in',os.path.basename(f)); bad+=1
for r in csv.DictReader(open(os.path.join(base,'claim_traceability.csv'))):
    if r['source_id'] not in ids: print('UNKNOWN traceability source',r['statement_id']); bad+=1
print('style check:',len(files),'files,',bad,'problems')
sys.exit(1 if bad else 0)
