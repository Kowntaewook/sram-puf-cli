"""Reproducible, bounded Crossref title screen. Web review is recorded separately."""
from pathlib import Path
import csv, json, time, re, subprocess
from urllib.parse import urlencode
ROOT=Path(__file__).resolve().parents[1]
QUERIES=[
'SRAM PUF reliability measurement assessment',
'SRAM PUF intra hamming repeatability measurement',
'SRAM PUF number of measurements reliability enrollment',
'physical unclonable functions statistical evaluation sample size',
'SRAM PUF estimation variability experimental design cost',
'SRAM PUF measurement sampling schedule',
'PUF reliability balanced incomplete block',
'PUF quality metrics number devices statistical confidence',
'SRAM PUF longitudinal aging readouts',
]
def get():
    store={}
    counts=[]
    for j,q in enumerate(QUERIES,1):
        params={'query.title':q,'filter':'until-pub-date:2026-12-16','rows':100,'select':'DOI,title,published'}
        u='https://api.crossref.org/works?'+urlencode(params)
        r=json.loads(subprocess.check_output(['curl','-fsSL','--retry','4','--max-time','45',u]))['message']['items']
        counts.append([j,q,len(r),u])
        print(j,len(r),flush=True)
        for i,o in enumerate(r):
            doi=o['DOI'].lower()
            title=' '.join(o.get('title',[]))
            title=re.sub('<[^>]+>','',title).replace('\n',' ')
            year=o.get('published',{}).get('date-parts',[['']])[0][0]
            if doi not in store:store[doi]=[year,title,[]]
            store[doi][2].append(f'Q{j}.{i+1}')
        time.sleep(1.1)
    out=[]
    keys=r'\b(pufs?|sram[- ]?pufs?|physically? un[ -]?clonable|physical un[ -]?clonable)'
    target=r'sampl|budget|allocat|scheduling|schedules?|population|number of|repeated|repetition|variance|confidence|statistic|experiment(al)? design|estimat|block design|temporal|longitudinal|measur|dependen|comparative|cost|evaluati|readout|metrics|lot.to.lot|aging'
    for doi,(year,title,hits) in sorted(store.items()):
        first=bool(re.search(keys,title.lower()))
        second=first and bool(re.search(target,title.lower()))
        out.append([doi,year,title,' '.join(hits),int(first),int(second)])
    for name,cols,rows in [('crossref_queries',['id','query_title','returned','url'],counts),('crossref_screen',['doi','year','title','query_rank','puf_title','candidate'],out)]:
        with (ROOT/'docs'/(name+'.csv')).open('w',newline='') as f:
            w=csv.writer(f);w.writerow(cols);w.writerows(rows)
    print(len(out),sum(z[-2] for z in out),sum(z[-1] for z in out))
if __name__=='__main__':get()
