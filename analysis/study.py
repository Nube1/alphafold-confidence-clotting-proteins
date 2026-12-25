import numpy as np,csv,json,collections,pathlib
from Bio.SeqUtils import seq1
rng=np.random.default_rng(20261220)
def save(file,rows):
 with open(file+'.csv','w',newline='') as f:csv.writer(f).writerows(rows)
def mapping(p,chains,seq):
 out={}
 for chain in chains:
  a=[l for l in open(p+'.pdb') if l.startswith('ATOM  ') and l[12:16].strip()=='CA' and l[16] in ' A' and l[21]==chain]
  s=''.join(seq1(l[17:20]) for l in a)
  xyz=np.array([[float(l[t:t+8]) for t in [30,38,46]] for l in a]).reshape(-1,3)
  joined=np.linalg.norm(np.diff(xyz,axis=0),axis=1)<4.5 # consecutive alpha carbons; rejects windows that span an unobserved gap
  for i in range(len(s)-6):
   w=s[i:i+7]
   if seq.count(w)==1 and joined[i:i+6].all():
    j=seq.index(w)
    for k in range(7):
     l=a[i+k];out[j+k]=np.array([float(l[t:t+8]) for t in [30,38,46]])
 return out
def fit(a,b):
 a=a-a.mean(0); b=b-b.mean(0)
 u,s,v=np.linalg.svd(a.T@b)
 u[:,-1]*=np.linalg.det(u@v)
 dist=np.linalg.norm(a@u@v-b,axis=1)
 return np.sqrt(np.mean(dist**2)),np.median(dist),np.mean(dist<=3)
align=[['protein','first','second','chains_second','N','rmsd','median','within3']]
clin=[['protein','P_LP','B_LB','mixed','mean_P','mean_B','difference','low','high','mapped_P','mapped_B']]
strata=[['protein','covered','P','B','difference']]
boot=[['protein','block','gap','low','high','valid']]
for name,code,p,q,ch in [('FVIII','P00451','2R7E','3CDZ','AB'),('FIX','P00740','1RFN','3LC3','AB'),('VWF','P04275','1AUQ','1SQ0','A')]:
 seq=''.join(pathlib.Path(code+'.fasta').read_text().splitlines()[1:])
 rows=[r for r in csv.DictReader(open('confidence.csv')) if r['protein']==name]
 x=np.array([float(r['score']) for r in rows]); y=np.array([int(r['experimental_match']) for r in rows],bool)
 m=mapping(p,ch,seq);assert sorted(m)==list(np.flatnonzero(y))
 for first,second,cs in [(p,q,ch)]+([('FVIII',p,c) for c in ['AB','A','B']] if name=='FVIII' else ([('AF-P00740-F1-model_v6',p,ch)] if name=='FIX' else [])):
  a=mapping(first,'A' if first=='FVIII' else ch,seq);b=mapping(second,cs,seq)
  idx=sorted(set(a)&set(b))
  align.append([name,first,second,cs,len(idx),*fit(np.array([a[i] for i in idx]),np.array([b[i] for i in idx]))])
 for L in [10,30,60]:
  vals=[]
  for _ in range(20):
   j=(rng.integers(len(x),size=(250,(len(x)+L-1)//L,1))+np.arange(L)).reshape(250,-1)[:,:len(x)]%len(x)
   z=x[j]; mask=y[j];n=mask.sum(1);ok=(n>0)&(n<len(x))
   vals.extend(((z*mask).sum(1)[ok]/n[ok]-(z*~mask).sum(1)[ok]/(len(x)-n[ok])).tolist())
  boot.append([name,L,x[y].mean()-x[~y].mean(),*np.quantile(vals,[.025,.975]),len(vals)])
 v=json.load(open(code+'.var'));assert seq==v['sequence']
 labels=collections.defaultdict(set)
 for r in v['features']:
  alt=r.get('alternativeSequence','')
  if r['type']!='VARIANT' or len(alt)!=1 or alt not in 'ACDEFGHIKLMNPQRSTVWY' or r['begin']!=r['end']:continue
  j=int(r['begin'])-1
  if not 0<=j<len(seq) or r.get('consequenceType')!='missense' or r.get('wildType')!=seq[j] or alt==seq[j]:continue
  for t in r.get('clinicalSignificances',[]):
   if 'ClinVar' not in t['sources']:continue
   labels[j].add({'Pathogenic':'P','Likely pathogenic':'P','Benign':'B','Likely benign':'B'}.get(t['type'],'U'))
 g,h=[[i for i,t in labels.items() if t=={k}] for k in 'PB']
 for status in [True,False]:
  gg,hh=[[i for i in ix if y[i]==status] for ix in (g,h)]
  strata.append([name,status,len(gg),len(hh),x[gg].mean()-x[hh].mean()])
 def meanboot(ix):return rng.choice(x[ix],size=(5000,len(ix))).mean(1)
 clin.append([name,len(g),len(h),sum(len(t)>1 for t in labels.values()),x[g].mean(),x[h].mean(),x[g].mean()-x[h].mean(),*np.quantile(meanboot(g)-meanboot(h),[.025,.975]),y[g].mean(),y[h].mean()])
for f,t in [('alignments',align),('annotation',clin),('blocks',boot)]:save(f,t)
save('strata',strata)
