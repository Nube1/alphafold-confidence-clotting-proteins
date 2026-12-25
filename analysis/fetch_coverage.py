"""Build pdb_observed.csv: reference positions with observed coordinates in every PDB entry that
UniProt lists for the three proteins. Needs network access (data.rcsb.org REST). The cached CSV
is enough to rerun extended.py offline.

Archive alignments are NOT used: for B-domain-deleted factor VIII and for several VWF constructs
the deposited sequence-to-UniProt range runs straight through the deletion. Each entity sequence
is realigned here and only identical residues are kept."""
import json,csv,time,urllib.request,urllib.error
from concurrent.futures import ThreadPoolExecutor
from Bio.Align import PairwiseAligner
BASE='https://data.rcsb.org/rest/v1/core/'
NAMES={'P00451':'FVIII','P00740':'FIX','P04275':'VWF'}
def get(path):
    for t in range(6):
        try: return json.load(urllib.request.urlopen(BASE+path,timeout=60))
        except (urllib.error.URLError,TimeoutError) as e: err=e; time.sleep(1.5*(t+1))
    raise RuntimeError(path) from err
al=PairwiseAligner(mode='global',match_score=2,mismatch_score=-3,open_gap_score=-12,extend_gap_score=-0.01)
al.end_gap_score=0
def entity_map(ref,s):
    m={}
    for (r0,r1),(e0,e1) in zip(*al.align(ref,s)[0].aligned):
        same=[ref[r0+t]==s[e0+t] for t in range(r1-r0)]
        if len(same)>=7 and sum(same)/len(same)>=.6:
            m.update({e0+t+1:r0+t+1 for t,k in enumerate(same) if k})
    return m
def runs(ix):
    out=[]
    for i in sorted(ix):
        if out and i==out[-1][1]+1: out[-1][1]=i
        else: out.append([i,i])
    return out
if __name__=='__main__':
    ref={a:json.load(open(a+'.features.json')) for a in NAMES}
    ids=sorted({p for r in ref.values() for p in r['pdb']})
    with ThreadPoolExecutor(5) as ex:
        entry=dict(zip(ids,ex.map(lambda i:get('entry/'+i),ids)))
        ent=[(i,k) for i in ids for k in entry[i]['rcsb_entry_container_identifiers']['polymer_entity_ids']]
        ents=dict(zip(ent,ex.map(lambda j:get('polymer_entity/%s/%s'%j),ent)))
        jobs=sorted({(i,k,a,r['reference_database_accession']) for (i,k),v in ents.items()
              for r in v.get('rcsb_polymer_entity_align') or [] if r['reference_database_accession'] in NAMES
              for a in v['rcsb_polymer_entity_container_identifiers']['asym_ids']})
        inst=list(ex.map(lambda j:get('polymer_entity_instance/%s/%s'%(j[0],j[2])),jobs))
    rows=[['protein','entry','chain_label','method','resolution','released','start','end']]; cache={}
    for (i,k,a,acc),v in zip(jobs,inst):
        s=ents[(i,k)]['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n','')
        if (acc,s) not in cache: cache[acc,s]=entity_map(ref[acc]['sequence'],s)
        missing={t for f in v.get('rcsb_polymer_instance_feature') or [] if f['type']=='UNOBSERVED_RESIDUE_XYZ'
                 for p in f['feature_positions'] for t in range(p['beg_seq_id'],p['end_seq_id']+1)}
        info=entry[i]['rcsb_entry_info']
        for b,e in runs({r for q,r in cache[acc,s].items() if q not in missing}):
            rows.append([NAMES[acc],i,a,info['experimental_method'],(info.get('resolution_combined') or [''])[0],
                         entry[i]['rcsb_accession_info']['initial_release_date'][:10],b,e])
    csv.writer(open('pdb_observed.csv','w',newline='')).writerows(rows)
    print(len(ids),'entries',len(jobs),'chains',len(rows)-1,'segments')
