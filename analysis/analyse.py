from pathlib import Path
import json,csv,statistics as st,glob
from collections import defaultdict
def write(name,rows):
 with open(name+'.csv','w',newline='') as f:csv.writer(f).writerows(rows)
aa=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
def atoms(file,chain):
 return [(aa.get(l[17:20],'?'),float(l[60:66])) for l in open(file) if l.startswith('ATOM  ') and l[12:16].strip()=='CA' and l[16] in ' A' and l[21]==chain]
summary=[['protein','N','mean','below50','50_to_lt70','70_to_lt90','90_plus','experimental','mapped','mapped_mean','other_mean']]
data=[['protein','position','score','models','min','max','experimental_match']]
for name,id,pdb,chains in [('FVIII','P00451','2R7E','AB'),('FIX','P00740','1RFN','AB'),('VWF','P04275','1AUQ','A')]:
 seq=''.join(Path(id+'.fasta').read_text().splitlines()[1:])
 scores=defaultdict(list)
 for f in sorted(glob.glob(id+'F*_1.json')):
  s=json.load(open(f))['entity_poly']['pdbx_seq_one_letter_code_can']
  assert seq.count(s)==1
  start=seq.index(s)
  rec=json.load(open(f.replace('_1.','_A.')))
  feature=next(x for x in rec['rcsb_polymer_instance_feature'] if x['type'].endswith('PLDDT'))
  vals=feature['feature_positions'][0]['values']
  assert len(vals)==len(s) and all(0<=x<=100 for x in vals)
  for i,v in enumerate(vals,start):scores[i].append(v)
 assert len(scores)==len(seq)
 if name=='FVIII':
  a=atoms('FVIII.pdb','A');assert ''.join(t[0] for t in a)==seq
  print('FVIII mean absolute score difference',st.mean(abs(t[1]-scores[i][0]) for i,t in enumerate(a)))
 mapped=set()
 for chain in chains:
  s=''.join(t[0] for t in atoms(pdb+'.pdb',chain))
  for i in range(len(s)-6):
   w=s[i:i+7]
   if seq.count(w)==1:
    j=seq.index(w); mapped.update(range(j,j+7))
 x=[st.median(scores[i]) for i in range(len(seq))]
 summary.append([name,len(x),round(st.mean(x),2),*[sum(a<=v<b for v in x) for a,b in [(0,50),(50,70),(70,90),(90,101)]],pdb,len(mapped),round(st.mean(x[i] for i in mapped),2),round(st.mean(v for i,v in enumerate(x) if i not in mapped),2)])
 print(summary[-1])
 for i,v in enumerate(x):data.append([name,i+1,v,len(scores[i]),min(scores[i]),max(scores[i]),int(i in mapped)])
 if name=='VWF':print('alternative mean',st.mean(map(st.mean,scores.values())), 'overlap',sum(len(v)>1 for v in scores.values()))
write('summary',summary);write('confidence',data)
