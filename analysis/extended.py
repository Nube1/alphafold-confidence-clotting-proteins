"""Extended analyses for the manuscript. Offline; run after analyse.py and study.py.
Writes domains, coverage_all, decomposition, strata_ranges, label_sensitivity, window_sensitivity,
local_agreement, confidence_bins, outliers, discrimination and sites CSV files."""
import numpy as np,csv,json,collections,pathlib
from Bio.SeqUtils import seq1
SEED=20261220; NB=5000
rng=np.random.default_rng(SEED+1)
PRO=[('FVIII','P00451','2R7E','AB'),('FIX','P00740','1RFN','AB'),('VWF','P04275','1AUQ','A')]
def save(f,rows):
    with open(f+'.csv','w',newline='') as h: csv.writer(h).writerows(rows)
def fmt(v): return f'{v:.6f}' if isinstance(v,(float,np.floating)) else v
def mapping(p,chains,seq,w=7,joined=True):
    out={}
    for ch in chains:
        a=[l for l in open(p+'.pdb') if l.startswith('ATOM  ') and l[12:16].strip()=='CA' and l[16] in ' A' and l[21]==ch]
        s=''.join(seq1(l[17:20]) for l in a); X=np.array([[float(l[t:t+8]) for t in (30,38,46)] for l in a])
        ok=np.linalg.norm(np.diff(X,axis=0),axis=1)<4.5
        for i in range(len(s)-w+1):
            q=s[i:i+w]
            if seq.count(q)==1 and (ok[i:i+w-1].all() or not joined):
                j=seq.index(q)
                for k in range(w): out[j+k]=(X[i+k],ch)
    return out
def superpose(a,b,use=None):
    use=np.ones(len(a),bool) if use is None else use
    ma,mb=a[use].mean(0),b[use].mean(0); u,s,v=np.linalg.svd((a[use]-ma).T@(b[use]-mb))
    u[:,-1]*=np.sign(np.linalg.det(u@v)); return np.linalg.norm((a-ma)@(u@v)-(b-mb),axis=1)
def lddt(model,ref,R=15.,same=None):
    """Per-residue C-alpha lDDT (Mariani et al. 2013): fraction of reference C-alpha distances below
    15 A kept within 0.5, 1, 2 and 4 A. `same` restricts to pairs on one chain."""
    dr=np.linalg.norm(ref[:,None]-ref[None],axis=2); dm=np.linalg.norm(model[:,None]-model[None],axis=2)
    inc=(dr<R)&~np.eye(len(ref),dtype=bool)
    if same is not None: inc&=same[:,None]==same[None]
    kept=sum((np.abs(dr-dm)<t) for t in (.5,1,2,4))/4
    n=inc.sum(1); return np.where(n>0,(kept*inc).sum(1)/np.maximum(n,1),np.nan)
def rank(a):
    u,inv,c=np.unique(a,return_inverse=True,return_counts=True); e=np.cumsum(c); return ((e-c+1+e)/2)[inv]
def spearman(a,b): return np.corrcoef(rank(a),rank(b))[0,1]
def auc(p,b): return ((p[:,None]>b[None]).sum()+.5*(p[:,None]==b[None]).sum())/(len(p)*len(b)) if len(p) and len(b) else np.nan
rows=list(csv.DictReader(open('confidence.csv')))
DATA={}
for name,code,pdb,ch in PRO:
    seq=''.join(pathlib.Path(code+'.fasta').read_text().splitlines()[1:]); r=[x for x in rows if x['protein']==name]
    DATA[name]=dict(seq=seq,x=np.array([float(q['score']) for q in r]),prim=np.array([q['experimental_match']=='1' for q in r]),code=code,pdb=pdb,ch=ch)
# --- coverage by every PDB entry (5 A or better) -----------------------------------------------
cov=list(csv.DictReader(open('pdb_observed.csv'))); out=[['protein','definition','entries','covered','percent','mean_in','mean_out','gap']]
for n,d in DATA.items():
    M=np.zeros(len(d['x']),bool); E=set()
    for c in cov:
        if c['protein']==n and not (c['resolution'] and float(c['resolution'])>5):
            M[int(c['start'])-1:int(c['end'])]=True; E.add(c['entry'])
    d['any']=M
    for lab,m,k in (('primary',d['prim'],1),('any PDB entry',M,len(E))):
        out.append([n,lab,k,int(m.sum()),100*m.mean(),d['x'][m].mean(),d['x'][~m].mean(),d['x'][m].mean()-d['x'][~m].mean()])
save('coverage_all',[[fmt(v) for v in q] for q in out])
# --- regions -----------------------------------------------------------------------------------
REG={'FVIII':[('Signal',1,19,0),('A1',20,348,1),('a1 linker',349,398,0),('A2',399,730,1),('a2 linker',731,759,0),('B',760,1667,0),('a3',1668,1712,0),('A3',1713,2039,1),('C1',2040,2188,1),('C2',2193,2345,1)],
     'FIX':[('Signal',1,28,0),('Propeptide',29,46,0),('Gla',47,92,1),('EGF1',93,129,1),('EGF2',130,171,1),('Activation peptide',192,226,0),('Peptidase S1',227,459,1)]}
f=json.load(open('P04275.features.json'))['features']; VN={'VWFA 1; binding site for platelet glycoprotein Ib':'A1','VWFA 2':'A2','VWFA 3; main binding site for collagens type I and III':'A3'}
REG['VWF']=[('Signal',1,22,0)]+[(VN.get(q['description'],q['description'].replace('VWFD ','D-type ').replace('VWFC ','C-type ')),q['location']['start']['value'],q['location']['end']['value'],1) for q in f if q['type']=='Domain']
for n,d in DATA.items():
    d['dom']=np.zeros(len(d['x']),bool); lab=np.array(['Unassigned']*len(d['x']),object)
    for a,s,e,k in REG[n]: lab[s-1:e]=a; d['dom'][s-1:e]=bool(k)
    d['lab']=lab
# --- annotated sites ---------------------------------------------------------------------------
KEY={'Pathogenic':'P','Likely pathogenic':'P','Benign':'B','Likely benign':'B'}
def labels(d,clinvar=True,strict=False):
    v=json.load(open(d['code']+'.var')); L=collections.defaultdict(set)
    for r in v['features']:
        alt=r.get('alternativeSequence','')
        if r['type']!='VARIANT' or len(alt)!=1 or alt not in 'ACDEFGHIKLMNPQRSTVWY' or r['begin']!=r['end']: continue
        j=int(r['begin'])-1
        if not 0<=j<len(d['seq']) or r.get('consequenceType')!='missense' or r.get('wildType')!=d['seq'][j] or alt==d['seq'][j]: continue
        for t in r.get('clinicalSignificances',[]):
            if clinvar and 'ClinVar' not in t['sources']: continue
            L[j].add('U' if strict and t['type'].startswith('Likely') else KEY.get(t['type'],'U'))
    return L
def groups(L,keepU=False):
    if keepU: L={j:t-{'U'} for j,t in L.items()}
    return [np.array(sorted(j for j,t in L.items() if t=={k}),int) for k in 'PB']
site=[['protein','position','category','pLDDT','primary','any_entry','domain','region']]
for n,d in DATA.items():
    L=labels(d); d['P'],d['B']=groups(L); d['L']=L
    for j in sorted(L): site.append([n,j+1,'P' if L[j]=={'P'} else 'B' if L[j]=={'B'} else 'uncertain' if L[j]=={'U'} else 'mixed',d['x'][j],int(d['prim'][j]),int(d['any'][j]),int(d['dom'][j]),d['lab'][j]])
save('sites',site)
out=[['protein','region','start','end','folded','N','mean_pLDDT','percent_primary','percent_any','P','B']]
for n,d in DATA.items():
    for a,s,e,k in REG[n]+[('Unassigned',0,0,0)]:
        m=d['lab']==a
        if m.sum(): out.append([n,a,s,e,k,int(m.sum()),d['x'][m].mean(),100*d['prim'][m].mean(),100*d['any'][m].mean(),int(m[d['P']].sum()),int(m[d['B']].sum())])
save('domains',[[fmt(v) for v in q] for q in out])
# --- composition / within-stratum decomposition (Kitagawa 1955) --------------------------------
def decompose(x,g,P,B):
    """P-B gap = composition (different stratum shares) + within (different stratum means)."""
    tot=x[P].mean()-x[B].mean(); comp=within=0.
    for s in (True,False):
        a,b=P[g[P]==s],B[g[B]==s]; pa,pb=len(a)/len(P),len(b)/len(B)
        if not len(a) and not len(b): continue
        ma=x[a].mean() if len(a) else x[b].mean(); mb=x[b].mean() if len(b) else x[a].mean()
        comp+=(pa-pb)*(ma+mb)/2; within+=(ma-mb)*(pa+pb)/2
    return tot,comp,within
def q(v): return np.nanquantile(v,[.025,.975])
out=[['protein','stratifier','gap','composition','comp_low','comp_high','within','within_low','within_high','percent_composition']]
sr=[['protein','stratifier','stratum','P','B','mean_P','mean_B','difference','low','high']]
for n,d in DATA.items():
    x,P,B=d['x'],d['P'],d['B']
    for nm,g in (('primary entry',d['prim']),('any PDB entry',d['any']),('folded domain',d['dom'])):
        t,c,w=decompose(x,g,P,B); R=np.array([decompose(x,g,rng.choice(P,len(P)),rng.choice(B,len(B))) for _ in range(NB)])
        out.append([n,nm,t,c,*q(R[:,1]),w,*q(R[:,2]),100*c/t])
        for s in (True,False):
            a,b=P[g[P]==s],B[g[B]==s]
            if len(a) and len(b):
                z=rng.choice(x[a],(NB,len(a))).mean(1)-rng.choice(x[b],(NB,len(b))).mean(1)
                sr.append([n,nm,'inside' if s else 'outside',len(a),len(b),x[a].mean(),x[b].mean(),x[a].mean()-x[b].mean(),*q(z)])
            else: sr.append([n,nm,'inside' if s else 'outside',len(a),len(b),x[a].mean() if len(a) else '',x[b].mean() if len(b) else '','','',''])
save('decomposition',[[fmt(v) for v in r] for r in out]); save('strata_ranges',[[fmt(v) for v in r] for r in sr])
# --- label rules -------------------------------------------------------------------------------
out=[['protein','rule','P','B','gap','block_low','block_high','percent_composition_primary','valid']]
for n,d in DATA.items():
    x=d['x']
    for nm,L,kw in (('Main rule',d['L'],{}),('Uncertain labels ignored',d['L'],dict(keepU=True)),('Definite labels only',labels(d,strict=True),{}),('All sources',labels(d,clinvar=False),{}),('Start codon excluded',{j:t for j,t in d['L'].items() if j>0},{})):
        P,B=groups(L,**kw); t,c,w=decompose(x,d['prim'],P,B)
        p=np.zeros(len(x),bool); b=p.copy(); p[P]=1; b[B]=1; z=[]
        for _ in range(NB): # circular 30-residue blocks of (score, label)
            j=((rng.integers(len(x),size=((len(x)+29)//30,1))+np.arange(30)).ravel()[:len(x)])%len(x)
            if p[j].any() and b[j].any(): z.append(x[j][p[j]].mean()-x[j][b[j]].mean())
        out.append([n,nm,len(P),len(B),t,*q(z),100*c/t,len(z)])
save('label_sensitivity',[[fmt(v) for v in r] for r in out])
# --- how well the score separates the two site groups ------------------------------------------
out=[['protein','set','P','B','auc','low','high']]
for n,d in DATA.items():
    x=d['x']
    for nm,g in (('all sites',np.ones(len(x),bool)),('inside primary entry',d['prim']),('outside primary entry',~d['prim']),('inside folded domain',d['dom'])):
        a,b=x[d['P'][g[d['P']]]],x[d['B'][g[d['B']]]]
        z=[auc(rng.choice(a,len(a)),rng.choice(b,len(b))) for _ in range(NB)] if len(a) and len(b) else [np.nan]
        out.append([n,nm,len(a),len(b),auc(a,b),*(q(z) if len(a) and len(b) else (np.nan,np.nan))])
save('discrimination',[[fmt(v) for v in r] for r in out])
# --- mapping window ----------------------------------------------------------------------------
out=[['protein','entry','window','mapped','gap']]
for n,d in DATA.items():
    for w in (5,7,9,11,15):
        m=np.zeros(len(d['x']),bool); m[list(mapping(d['pdb'],d['ch'],d['seq'],w))]=1
        out.append([n,d['pdb'],w,int(m.sum()),d['x'][m].mean()-d['x'][~m].mean()])
save('window_sensitivity',[[fmt(v) for v in r] for r in out])
# --- local agreement ---------------------------------------------------------------------------
la=[['comparison','set','N','rmsd','median','within3','mean_lddt','spearman_pLDDT_lddt','spearman_pLDDT_distance']]
bins=[['comparison','bin','N','rmsd_contribution_percent','median_distance','mean_lddt']]; ol=[['position','chain','pLDDT','distance','lddt','region']]
for nm,n,m1,c1,m2,c2 in (('AF FVIII / 2R7E','FVIII','FVIII','A','2R7E','AB'),('AF FIX / 1RFN','FIX','AF-P00740-F1-model_v6','A','1RFN','AB'),('2R7E / 3CDZ','FVIII','2R7E','AB','3CDZ','AB'),('1RFN / 3LC3','FIX','1RFN','AB','3LC3','AB'),('1AUQ / 1SQ0','VWF','1AUQ','A','1SQ0','A'),('AF FVIII / 3CDZ','FVIII','FVIII','A','3CDZ','AB'),('AF FIX / 3LC3','FIX','AF-P00740-F1-model_v6','A','3LC3','AB')):
    d=DATA[n]; A=mapping(m1,c1,d['seq']); R=mapping(m2,c2,d['seq']); ix=np.array(sorted(set(A)&set(R)))
    a=np.array([A[i][0] for i in ix]); b=np.array([R[i][0] for i in ix]); cc=np.array([R[i][1] for i in ix]); x=d['x'][ix]
    ld=lddt(a,b); af=nm.startswith('AF'); dist=superpose(a,b)
    def add(lab,k):
        e=superpose(a[k],b[k]); la.append([nm,lab,int(k.sum()),np.sqrt((e**2).mean()),np.median(e),(e<=3).mean(),np.nanmean(ld[k]),spearman(x[k],ld[k]) if af else '',spearman(x[k],e) if af else ''])
    add('all',np.ones(len(ix),bool))
    if af:
        for t in (50,70,90): add(f'pLDDT>={t}',x>=t)
        for lo,hi in ((0,50),(50,70),(70,90),(90,101)):
            k=(x>=lo)&(x<hi); bins.append([nm,f'{lo}-{min(hi,100)}',int(k.sum()),100*(dist[k]**2).sum()/(dist**2).sum(),np.median(dist[k]),np.nanmean(ld[k])])
    if n=='FVIII' and af:
        for c in 'AB': add('chain '+c,cc==c)
    if nm=='AF FVIII / 2R7E':
        k=cc=='A'; e=superpose(a[k],b[k]); far=e>10
        add('chain A, residues >10 A removed',np.isin(np.arange(len(ix)),np.flatnonzero(k)[~far]))
        share=100*(e[far]**2).sum()/(e**2).sum(); print('chain A: %d of %d residues beyond 10 A hold %.1f%% of squared deviation; mean pLDDT %.1f, rest %.1f'%(far.sum(),k.sum(),share,x[k][far].mean(),x[k][~far].mean()))
        for i,ee,l,p in zip(ix[k],e,ld[k],x[k]): ol.append([i+1,'A',p,ee,l,d['lab'][i]])
        for dn in ('A1','A2','A3','C1','C2'): add('domain '+dn,d['lab'][ix]==dn)
save('local_agreement',[[fmt(v) for v in r] for r in la]); save('confidence_bins',[[fmt(v) for v in r] for r in bins]); save('outliers',[[fmt(v) for v in r] for r in ol])
