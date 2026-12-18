"""Isotope contrasts in Palmer penguins. Run with Python, numpy and pandas.
Input is a local, checksum-verified file from the palmerpenguins repository.
No internet access is needed. Run 'python analysis.py' in the unpacked folder.
"""
from pathlib import Path
from hashlib import sha256
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
src = ROOT / 'penguins_raw.csv'
assert sha256(src.read_bytes()).hexdigest() == '144f623143c9360fd77322a4f86acb06dc198814dbd2669724c63e6457b907bd'
SEED, B, R = 20261218, 99999, 20000
species = ['Adelie','Chinstrap','Gentoo']
base = ['species','island','season']
date = base + ['day']
df = pd.read_csv(src)
assert len(df)==344 and df['Stage'].eq('Adult, 1 Egg Stage').all()
df = df.rename(columns={'studyName':'season','Species':'species','Island':'island',
    'Date Egg':'day','Clutch Completion':'clutch','Sex':'sex','Individual ID':'id',
    'Delta 15 N (o/oo)':'N','Delta 13 C (o/oo)':'C'})
df['species'] = df.species.str.split().str[0]
df[['nest','order']] = df.id.str.extract(r'^(N[0-9]+)(A[12])$')
assert df[date+['nest','order','clutch']].notna().all().all()
g = df.groupby(base+['nest'])
assert len(g)==172 and g.size().eq(2).all() and g.order.nunique().eq(2).all()
assert g.day.nunique().eq(1).all() and g.clutch.nunique().eq(1).all()
# Keep every inferred nest in an audit file, including all reasons for exclusion.
rows=[]
for key, z in g:
    t = dict(zip(base+['nest'],key))
    t.update(day=z.day.iloc[0],clutch=z.clutch.iloc[0],
             sex_ok=set(z.sex.dropna())=={'MALE','FEMALE'},
             N_ok=z.N.notna().all(),C_ok=z.C.notna().all())
    for sex in ['MALE','FEMALE']:
        v = z[z.sex.eq(sex)]
        if len(v)==1:
            for k in ['id','N','C']:
                t[k+sex[0]]=v[k].iloc[0]
    rows.append(t)
raw = pd.DataFrame(rows)
raw['valid']=raw.sex_ok & raw.N_ok & raw.C_ok
raw['complete']=raw.valid & raw.clutch.eq('Yes')
raw['n_day'] = raw.groupby(date).complete.transform('sum')
raw['main']=raw.complete & raw.n_day.ge(2)
def save(data, name):
    data.to_csv(OUT/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.10g')
save(raw,'nest_audit')
flow=raw.groupby('species').agg(nests=('nest','size'),sexed=('sex_ok','sum'),
             isotopes_and_sex=('valid','sum'),full_clutch=('complete','sum'),included=('main','sum')).reset_index()
print(flow.to_string(index=False))
save(flow,'flow')
full=raw[raw.complete]
main=raw[raw.main]
assert len(main)>0
print(main.groupby(date).size().value_counts().sort_index())
print(main.groupby(['species','season']).size())
print(main.groupby('species').day.agg(['min','max']))
print('excluded incomplete clutch',raw[raw.valid & ~raw.complete].groupby('species').size())

# Each row of a distance matrix represents a male. Column j contains the
# female of nest j. The diagonal is the originally observed matching.
def parts(data, keys, min_size=2):
    blocks=[]
    for key,z in data.groupby(keys,sort=True):
        n=len(z)
        if n<min_size: continue
        m=z[['NM','CM']].to_numpy()
        f=z[['NF','CF']].to_numpy()
        dist=np.abs(m[:,None,:]-f[None,:,:])
        obs=dist[np.arange(n),np.arange(n)].sum(0)
        off=(dist.sum((0,1))-obs)/(n-1)
        blocks.append((key,n,dist,obs,off))
    return blocks

def holm(p):
    pos=np.argsort(p)
    out=np.empty(len(p))
    out[pos]=np.minimum(1,np.maximum.accumulate(p[pos]*np.arange(len(p),0,-1)))
    return out

summary=[]
def run(label,data,keys,idx,min_size=2,bootstrap=False):
    blocks=parts(data,keys,min_size)
    rng=np.random.default_rng(SEED+idx)
    size=np.array([b[1] for b in blocks])
    n=size.sum()
    within=sum(b[3] for b in blocks)/n
    other=sum(b[4] for b in blocks)/n
    delta=other-within
    null=np.zeros((B,2))
    # Uniform independent permutations of the female vectors within each
    # block. Every matching defines a new diagonal AND its complement.
    for key,k,dist,obs,off in blocks:
        tot=dist.sum((0,1))
        for start in range(0,B,5000):
            end=min(B,start+5000)
            ix=rng.permuted(np.broadcast_to(np.arange(k),(end-start,k)),axis=1)
            diag=dist[np.arange(k)[None,:],ix].sum(1)
            null[start:end]+=(tot-k*diag)/(k-1)
    null/=n
    exceed=(np.abs(null)>=np.abs(delta)-1e-12).sum(0)
    p=(1+exceed)/(1+B)
    lo=hi=[np.nan]*2
    if bootstrap:
        # Resample whole date blocks separately within each species, then
        # combine with the original shares of nests for the three species.
        boot=np.zeros((R,2))
        brng=np.random.default_rng(SEED+1000+idx)
        for s in sorted(data.species.unique()):
            group=[b for b in blocks if b[0][0]==s]
            if not group: continue
            v=np.array([b[4]-b[3] for b in group])
            w=np.array([b[1] for b in group])
            draws=brng.integers(len(w),size=(R,len(w)))
            boot+=v[draws].sum(1)/w[draws].sum(1)[:,None]*w.sum()/n
        lo,hi=np.quantile(boot,[.025,.975],axis=0)
    if label=='main':
        np.save(OUT/'null_main.npy',null)
        np.save(OUT/'bootstrap_main.npy',boot)
        details=[]
        for key,k,dist,obs,off in blocks:
            t=dict(zip(keys,key)); t['n']=k
            for j,iso in enumerate('NC'):
                t[iso+'_same']=obs[j]/k
                t[iso+'_other']=off[j]/k
                t[iso+'_delta']=(off[j]-obs[j])/k
                t[iso+'_omit']=(delta[j]*n-(off[j]-obs[j]))/(n-k)
            details.append(t)
        save(pd.DataFrame(details),'date_blocks')
    for j,iso in enumerate('NC'):
        summary.append(dict(test=label,iso=iso,n=n,blocks=len(blocks),alternatives=sum(size*(size-1)),
               same=within[j],other=other[j],delta=delta[j],reduction=100*delta[j]/other[j],
               low=lo[j],high=hi[j],extreme=exceed[j],p=p[j],holm_main=holm(p)[j] if label=='main' else np.nan,
               null_low=np.quantile(null[:,j],.025),null_high=np.quantile(null[:,j],.975),seed=SEED+idx))

run('main',main,date,0,bootstrap=True)
run('all_clutches',raw[raw.valid],date,1)
run('at_least_three',main,date,2,min_size=3)
run('season_full',full,base,3)
run('season_same_nests',main,base,4)
run('species_same_nests',main,['species'],5)
for i,s in enumerate(species):
    run(s,main[main.species.eq(s)],date,10+i,bootstrap=True)
    run('omit_'+s,main[~main.species.eq(s)],date,20+i)
for i,k in enumerate(sorted(main.season.unique())):
    run('omit_'+k,main[~main.season.eq(k)],date,30+i)
    run('gentoo_omit_'+k,main[main.species.eq('Gentoo') & ~main.season.eq(k)],date,40+i)
gentoo=main[main.species.eq('Gentoo')]
byday=[]
for key,k,dist,obs,off in parts(gentoo,date):
    row=dict(zip(date,key))
    row['n']=k
    for j,iso in enumerate('NC'):
        row[iso+'_delta']=(off[j]-obs[j])/k
        row[iso+'_weighted']=off[j]-obs[j]
    byday.append(row)
v=pd.DataFrame(byday)
for iso in 'NC':
    col=iso+'_weighted'
    v[iso+'_without_day']=(v[col].sum()-v[col])/(v.n.sum()-v.n)
gt=v.groupby('season')[['n','N_weighted','C_weighted']].sum().reset_index()
for iso in 'NC':
    gt[iso+'_delta']=gt[iso+'_weighted']/gt.n
save(gt,'gentoo_seasons')
save(v,'gentoo_days')
print('Gentoo, by season',gt)
print('Gentoo, leave one day out',v.N_without_day.agg(['min','max']))
largest=v.nlargest(2,'N_weighted')
print('Two largest positive contributions', largest.day.tolist(),largest.N_weighted.sum()/v.N_weighted.sum())
print('Post hoc omission of those two dates', (v.N_weighted.sum()-largest.N_weighted.sum())/(v.n.sum()-largest.n.sum()))
out=pd.DataFrame(summary)
mask=out.test.isin(species)
out.loc[mask,'holm_species']=holm(out.loc[mask,'p'].to_numpy())
save(out,'estimates')
print(out.round(6).to_string(index=False))
print('Python',sys.version.split()[0],'numpy',np.__version__,'pandas',pd.__version__)

