"""Cross-check using only the Python standard library.
Build nests afresh without relying on the pandas reshaping in analysis.py.
Verify estimates by explicitly visiting alternative partners.
"""
import csv, math, random
from collections import defaultdict
from pathlib import Path
from statistics import mean
base = Path(__file__).resolve().parent
def load_csv(path):
    with (base/path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
data=load_csv('penguins_raw.csv')
pairs=defaultdict(list)
for r in data:
    key=(r['Species'].split()[0],r['Island'],r['studyName'],r['Individual ID'][:-2])
    pairs[key].append(r)
assert len(pairs)==172
byday=defaultdict(list)
for (sp,loc,year,nest),r in pairs.items():
    assert len(r)==2
    if {v['Sex'] for v in r}!={'FEMALE','MALE'} or any(v['Clutch Completion']!='Yes' for v in r): continue
    if any(v[h]=='NA' for v in r for h in ['Delta 15 N (o/oo)','Delta 13 C (o/oo)']): continue
    f,m=sorted(r,key=lambda v:v['Sex'])
    byday[sp,loc,year,f['Date Egg']].append((m,f))
assert sum(map(len,byday.values()))==140
groups={k:z for k,z in byday.items() if len(z)>1}
assert len(groups)==37 and sum(map(len,groups.values()))==106
ref={(v['test'],v['iso']):v for v in load_csv('results/estimates.csv')}
for s in ['main','Adelie','Chinstrap','Gentoo']:
    for iso,col in [('N','Delta 15 N (o/oo)'),('C','Delta 13 C (o/oo)')]:
        obs=[]; other=[]; blocks=[]
        for key,z in groups.items():
            if s!='main' and s!=key[0]:continue
            a=[]
            for i,(m,f) in enumerate(z):
                vals=[abs(float(m[col])-float(h[col])) for _,h in z]
                obs.append(vals[i])
                other.append(mean(v for j,v in enumerate(vals) if j!=i))
                a.append(vals)
            k=len(a)
            blocks.append((k,a,sum(map(sum,a))))
        expected=ref[s,iso]
        delta=mean(other)-mean(obs)
        for key,x in [('same',mean(obs)),('other',mean(other)),('delta',delta)]:
            assert abs(x-float(expected[key]))<1e-9
        # Independent shuffle stream. Agreement is assessed at Monte Carlo precision.
        if s in ['main','Gentoo']:
            rand=random.Random(475)
            b=9999
            extreme=0
            for _ in range(b):
                v=0
                for k,a,total in blocks:
                    ix=list(range(k))
                    rand.shuffle(ix)
                    diag=sum(a[i][j] for i,j in enumerate(ix))
                    v+=(total-diag)/(k-1)-diag
                extreme+=abs(v/len(obs))>=abs(delta)-1e-12
            p=(extreme+1)/(b+1)
            ref_p=float(expected['p'])
            assert abs(p-ref_p)<5*math.sqrt(ref_p*(1-ref_p)*(1/b+1/99999))
            print(s,iso,'delta',round(delta,6),'independent p',p,'reference p',ref_p)
print('Verified 8 sets of same-nest and cross-nest means and contrasts.')
