"""Checks added in response to review. Run after extended.py. Writes review_status.csv,
uncertainty_extra.csv, fviii_domains_sites.csv, outlier_segments.csv and vwf_fragments.csv, and prints
the outlier and site details quoted in the text."""
import csv, json, collections, numpy as np
exec(open('extended.py').read().split('# --- composition / within-stratum')[0])   # helpers and DATA
rng = np.random.default_rng(SEED + 3)
cov = list(csv.DictReader(open('pdb_observed.csv')))
for n, d in DATA.items():
    M = np.zeros(len(d['x']), bool)
    for c in cov:
        if c['protein'] == n and not (c['resolution'] and float(c['resolution']) > 5): M[int(c['start'])-1:int(c['end'])] = True
    d['any'] = M
STARS = {'practice guideline': 4, 'reviewed by expert panel': 3, 'criteria provided, multiple submitters, no conflicts': 2,
         'criteria provided, single submitter': 1, 'criteria provided, conflicting classifications': 1, 'criteria provided, conflicting interpretations': 1}
KEY = {'Pathogenic': 'P', 'Likely pathogenic': 'P', 'Benign': 'B', 'Likely benign': 'B'}
def labels(d, minstar):
    v = json.load(open(d['code'] + '.var')); L = collections.defaultdict(set); seen = collections.Counter()
    for r in v['features']:
        alt = r.get('alternativeSequence', '')
        if r['type'] != 'VARIANT' or len(alt) != 1 or alt not in 'ACDEFGHIKLMNPQRSTVWY' or r['begin'] != r['end']: continue
        j = int(r['begin']) - 1
        if not 0 <= j < len(d['seq']) or r.get('consequenceType') != 'missense' or r.get('wildType') != d['seq'][j] or alt == d['seq'][j]: continue
        for t in r.get('clinicalSignificances', []):
            if 'ClinVar' not in t['sources']: continue
            rs = (t.get('reviewStatus') or '').lower(); seen[rs] += 1
            if STARS.get(rs, 0) >= minstar: L[j].add(KEY.get(t['type'], 'U'))
    return L, seen
def decomp(x, g, P, B):
    tot = x[P].mean() - x[B].mean(); comp = 0.
    for s in (True, False):
        a, b = P[g[P] == s], B[g[B] == s]
        if not len(a) and not len(b): continue
        ma = x[a].mean() if len(a) else x[b].mean(); mb = x[b].mean() if len(b) else x[a].mean()
        comp += (len(a)/len(P) - len(b)/len(B)) * (ma + mb) / 2
    return tot, comp
def blocks(n, L=30):
    return ((rng.integers(n, size=((n + L - 1)//L, 1)) + np.arange(L)).ravel()[:n]) % n
rs_rows = [['protein', 'minimum_stars', 'P', 'B', 'gap', 'block_low', 'block_high', 'percent_composition_primary', 'percent_composition_domain', 'valid']]
for n, d in DATA.items():
    for ms in (0, 1, 2):
        L, seen = labels(d, ms)
        if ms == 0: print(n, 'review statuses', dict(seen))
        P = np.array(sorted(j for j, t in L.items() if t == {'P'}), int); B = np.array(sorted(j for j, t in L.items() if t == {'B'}), int)
        if len(P) < 3 or len(B) < 3: rs_rows.append([n, ms, len(P), len(B), '', '', '', '', '', '']); continue
        x = d['x']; p = np.zeros(len(x), bool); b = p.copy(); p[P] = 1; b[B] = 1; z = []
        for _ in range(NB):
            j = blocks(len(x))
            if p[j].any() and b[j].any(): z.append(x[j][p[j]].mean() - x[j][b[j]].mean())
        t1, c1 = decomp(x, d['prim'], P, B); t2, c2 = decomp(x, d['dom'], P, B)
        rs_rows.append([n, ms, len(P), len(B), t1, *np.quantile(z, [.025, .975]), 100*c1/t1, 100*c2/t2, len(z)])
save('review_status', [[fmt(v) for v in r] for r in rs_rows])
# archive-wide G with block ranges; Spearman with block ranges
un = [['quantity', 'protein', 'estimate', 'low', 'high', 'valid']]
for n, d in DATA.items():
    x, M = d['x'], d['any']; z = []
    for _ in range(NB):
        j = blocks(len(x)); m = M[j]
        if m.any() and (~m).any(): z.append(x[j][m].mean() - x[j][~m].mean())
    un.append(['archive-wide G (30-residue blocks)', n, x[M].mean() - x[~M].mean(), *np.quantile(z, [.025, .975]), len(z)])
for nm, n, m1, c1, m2, c2 in (('FVIII', 'FVIII', 'FVIII', 'A', '2R7E', 'AB'), ('FIX', 'FIX', 'AF-P00740-F1-model_v6', 'A', '1RFN', 'AB')):
    d = DATA[n]; A = mapping(m1, c1, d['seq']); R = mapping(m2, c2, d['seq']); ix = np.array(sorted(set(A) & set(R)))
    a = np.array([A[i][0] for i in ix]); b = np.array([R[i][0] for i in ix]); ld = lddt(a, b); x = d['x'][ix]
    z = [spearman(x[j], ld[j]) for j in (blocks(len(ix), 30) for _ in range(2000))]
    un.append(['Spearman pLDDT-lDDT (30-residue blocks)', n, spearman(x, ld), *np.quantile(z, [.025, .975]), 2000])
save('uncertainty_extra', [[fmt(v) for v in r] for r in un])
# FVIII sites by region, and details quoted in the text
d = DATA['FVIII']; L = d['L']
rows = [['region', 'positions', 'mean_pLDDT', 'P', 'B', 'mean_P', 'mean_B']]
for reg in ['Signal', 'A1', 'a1 linker', 'A2', 'a2 linker', 'B', 'a3', 'A3', 'C1', 'C2', 'Unassigned']:
    m = d['lab'] == reg; P = [j for j in d['P'] if m[j]]; B = [j for j in d['B'] if m[j]]
    rows.append([reg, int(m.sum()), d['x'][m].mean(), len(P), len(B), d['x'][P].mean() if P else '', d['x'][B].mean() if B else ''])
save('fviii_domains_sites', [[fmt(v) for v in r] for r in rows])
low = (d['x'] < 50) & (d['lab'] != 'B'); print('FVIII low non-B', low.sum(), collections.Counter(d['lab'][low]))
print('FVIII P outside 2R7E', [(j+1, d['lab'][j], round(d['x'][j], 1)) for j in d['P'] if not d['prim'][j]])
print('FVIII B outside B domain', [(j+1, d['lab'][j], round(d['x'][j], 1)) for j in d['B'] if d['lab'][j] != 'B'])
print('B-domain pLDDT range', d['x'][d['lab'] == 'B'].min(), d['x'][d['lab'] == 'B'].max(), d['x'][d['lab'] == 'B'].std())
for n in DATA: print(n, 'mean sd', DATA[n]['x'].mean(), DATA[n]['x'].std())

# FVIII heavy-chain residues more than 10 A from 2R7E after a chain A fit, as runs of consecutive
# residues (Supplementary Table S10). Reads outliers.csv, which extended.py writes.
seg = []
for r in csv.DictReader(open('outliers.csv')):
    if float(r['distance']) <= 10: continue
    if seg and int(r['position']) == int(seg[-1][-1]['position']) + 1: seg[-1].append(r)
    else: seg.append([r])
rows = [['start', 'end', 'n', 'region', 'min_pLDDT', 'max_pLDDT', 'median_distance', 'max_distance']]
for g in seg:
    p = [float(r['pLDDT']) for r in g]; e = [float(r['distance']) for r in g]
    rows.append([g[0]['position'], g[-1]['position'], len(g), g[0]['region'], round(min(p), 2), round(max(p), 2),
                 round(float(np.median(e)), 2), round(max(e), 2)])
save('outlier_segments', rows)
print('outlier segments', len(seg), 'residues', sum(len(g) for g in seg))

# VWF fragment agreement by band (Supplementary Table S8). A position is covered by one to seven
# of the nine overlapping fragment models.
conf = [r for r in csv.DictReader(open('confidence.csv')) if r['protein'] == 'VWF']
most = max(int(r['models']) for r in conf)
rows = [['band', 'positions'] + [f'fragments_{k}' for k in range(1, most + 1)] + ['mean_spread', 'max_spread']]
for lo in range(0, len(conf), 400):
    g = [r for r in conf if lo < int(r['position']) <= lo + 400]
    sp = [float(r['max']) - float(r['min']) for r in g]; k = [int(r['models']) for r in g]
    rows.append([f'{lo+1}-{min(lo+400, len(conf))}', len(g)] + [k.count(j) for j in range(1, most + 1)] + [round(sum(sp)/len(sp), 2), round(max(sp), 2)])
save('vwf_fragments', rows)
print(open('vwf_fragments.csv').read())
