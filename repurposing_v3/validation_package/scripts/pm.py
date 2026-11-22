# Parse PubMed efetch XML: write text/PMID.abs.txt per article, print pmid|year|title|first 150 chars abstract (or full abstract with -f)
import sys,xml.etree.ElementTree as ET,os
full='-f' in sys.argv; outdir=sys.argv[2]
root=ET.parse(sys.argv[1]).getroot()
for a in root.iter('PubmedArticle'):
    pmid=a.findtext('.//PMID'); title=''.join(a.find('.//ArticleTitle').itertext())
    year=a.findtext('.//PubDate/Year') or a.findtext('.//PubDate/MedlineDate') or ''
    ab=' '.join(''.join(x.itertext()) for x in a.iter('AbstractText'))
    doi=''
    for i in a.findall('./PubmedData/ArticleIdList/ArticleId'):
        if i.get('IdType')=='doi': doi=i.text
        if i.get('IdType')=='pmc': pmc=i.text
    open(os.path.join(outdir,pmid+'.abs.txt'),'w').write(title+'\n'+year+' doi:'+doi+'\n'+ab)
    print(pmid,year,doi,title[:140]); 
    if full: print('   ',ab)
