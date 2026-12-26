"""Phenotype-restricted labels, paired block ranges for the decomposition, and the numbering check.
Offline; run after extended.py (reads confidence.csv, pdb_observed.csv and the P*.var snapshots).
Writes phenotype_labels.csv, component_ranges.csv, numbering_check.csv and phenotype_sites.csv.

Three questions are answered here.

1. Which variants belong in the clinical contrast. The main analysis of the manuscript keeps every
   ClinVar missense assertion on the three proteins, whatever indication it was submitted under.
   The restricted rule used here keeps a variant only when its ClinVar indications are consistent
   with a germline inherited disorder of haemostasis in that protein (haemophilia A, haemophilia B,
   von Willebrand disease, and the factor-deficiency, X-linked thrombophilia and warfarin-sensitivity
   terms that name the same gene), or when the submission records no disease term at all. Variants
   whose only indications are unrelated, such as somatic tumour terms or a disorder of another gene,
   are dropped, as are uninformative terms such as "Inborn genetic diseases" and "Not Reported".
   Two further rules are reported. One also drops the gene-level terms "F8-related disorder",
   "F9-related disorder" and "VWF-related disorder", which name the right gene but no phenotype.
   The other demands a positive haemophilia or von Willebrand term: it removes every benign site,
   because benign assertions in this resource are almost always submitted without a disease term.

2. How wide the two components of the decomposition are when the resampling preserves the clustering
   of annotated sites along the sequence. Ranges in Table 6 resample P and B sites independently.
   Here each replicate is a set of circular 30-residue blocks of positions, carrying score, label and
   stratum together, so the composition and within-region components are resampled as a pair. Both
   components are reported in points. The ratio of one to the total is also given, with the replicates
   in which it is undefined or unbounded counted, because the ratio is unstable when the total is near
   zero.

3. Whether the variant positions are on the precursor or the mature sequence. Every retained variant
   is checked against the UniProt precursor sequence, and the number that would instead match after
   subtracting the length of the signal peptide and propeptide is reported.
"""
import collections, csv, json, pathlib, re
import numpy as np

SEED, NB, BLOCK = 20261220, 5000, 30
rng = np.random.default_rng(SEED + 7)
PRO = (('FVIII', 'P00451', 19), ('FIX', 'P00740', 46), ('VWF', 'P04275', 22))
KEY = {'Pathogenic': 'P', 'Likely pathogenic': 'P', 'Benign': 'B', 'Likely benign': 'B'}
# Indications consistent with a germline inherited disorder of haemostasis in each protein.
OWN = {'P00451': r'h[ae]mophilia a\b|hereditary factor viii deficiency|factor viii deficiency|'
                 r'thrombophilia, x-linked, due to factor 8|factor viii \(',
       'P00740': r'h[ae]mophilia b|hereditary factor ix deficiency|'
                 r'thrombophilia, x-linked, due to factor (9|ix)|warfarin sensitivity, x-linked',
       'P04275': r'von willebrand dis'}
# Gene-level terms that name the right gene but no phenotype.
GENE = {'P00451': r'f8-related', 'P00740': r'f9-related', 'P04275': r'vwf-related'}
MINSITES = 10            # a stratum with fewer B sites than this is reported as unsupported


def save(name, rows):
    with open(name + '.csv', 'w', newline='') as h:
        csv.writer(h).writerows([[f'{v:.6f}' if isinstance(v, (float, np.floating)) else v for v in r] for r in rows])


def variants(code, seq):
    """Retained ClinVar missense variants: (position, label, indications)."""
    out = []
    for f in json.load(open(code + '.var'))['features']:
        alt = f.get('alternativeSequence', '')
        if f['type'] != 'VARIANT' or len(alt) != 1 or alt not in 'ACDEFGHIKLMNPQRSTVWY' or f['begin'] != f['end']:
            continue
        j = int(f['begin']) - 1
        if not 0 <= j < len(seq) or f.get('consequenceType') != 'missense' or f.get('wildType') != seq[j] or alt == seq[j]:
            continue
        sig = [t for t in f.get('clinicalSignificances', []) if 'ClinVar' in t['sources']]
        if not sig:
            continue
        names = [s['name'] for s in f.get('association', []) if s.get('disease')]
        out.append((j, {KEY.get(t['type'], 'U') for t in sig}, names, f['wildType']))
    return out


def label_sites(rows, rule, code):
    """Positions whose retained assertions are all P or all B, under one inclusion rule."""
    own, gene = OWN[code], GENE[code]
    L = collections.defaultdict(set); dropped = collections.Counter()
    for j, cls, names, _ in rows:
        hit = any(re.search(own, n, re.I) for n in names)
        if rule == 'restricted':
            keep = not names or hit or any(re.search(gene, n, re.I) for n in names)
        elif rule == 'gene terms dropped':
            keep = not names or hit
        elif rule == 'phenotype only':
            keep = hit
        else:
            keep = True
        if keep:
            L[j] |= cls
        else:
            dropped[','.join(sorted(cls)) or 'none'] += 1
    P = np.array(sorted(j for j, t in L.items() if t == {'P'}), int)
    B = np.array(sorted(j for j, t in L.items() if t == {'B'}), int)
    return P, B, sum(len(t) > 1 for t in L.values()), dropped


def decompose(x, g, P, B):
    """Kitagawa (1955) split of mean(P) - mean(B) into composition and within-region parts."""
    tot = x[P].mean() - x[B].mean(); comp = within = 0.0; onesided = 0
    for s in (True, False):
        a, b = P[g[P] == s], B[g[B] == s]
        pa, pb = len(a) / len(P), len(b) / len(B)
        if not len(a) and not len(b):
            continue
        if not len(a) or not len(b):
            onesided += 1
        ma = x[a].mean() if len(a) else x[b].mean(); mb = x[b].mean() if len(b) else x[a].mean()
        comp += (pa - pb) * (ma + mb) / 2; within += (ma - mb) * (pa + pb) / 2
    return tot, comp, within, onesided


def blocks(n):
    j = (rng.integers(n, size=((n + BLOCK - 1) // BLOCK, 1)) + np.arange(BLOCK)).ravel()[:n]
    return j % n


def paired(x, g, P, B):
    """Circular block resampling of positions, carrying score, label and stratum together."""
    n = len(x); isP = np.zeros(n, bool); isB = np.zeros(n, bool); isP[P] = True; isB[B] = True
    keep = []; empty = 0; onesided = 0
    for _ in range(NB):
        j = blocks(n)
        p = np.flatnonzero(isP[j]); b = np.flatnonzero(isB[j])
        if not len(p) or not len(b):
            empty += 1; continue
        t, c, w, one = decompose(x[j], g[j], p, b)
        onesided += one > 0
        keep.append((t, c, w))
    return np.array(keep), empty, onesided


def q(v):
    return np.nanquantile(v, [.025, .975])


rows = list(csv.DictReader(open('confidence.csv')))
cover = list(csv.DictReader(open('pdb_observed.csv')))
features = {c: json.load(open(c + '.features.json')) for _, c, _ in PRO}
DATA = {}
for name, code, mature in PRO:
    seq = ''.join(pathlib.Path(code + '.fasta').read_text().splitlines()[1:])
    r = [q_ for q_ in rows if q_['protein'] == name]
    x = np.array([float(t['score']) for t in r])
    prim = np.array([t['experimental_match'] == '1' for t in r])
    anyp = np.zeros(len(x), bool)
    for c in cover:
        if c['protein'] == name and not (c['resolution'] and float(c['resolution']) > 5):
            anyp[int(c['start']) - 1:int(c['end'])] = True
    dom = np.array([t['domain'] == '1' for t in csv.DictReader(open('sites.csv'))] ) if False else None
    DATA[name] = dict(seq=seq, code=code, x=x, prim=prim, any=anyp, mature=mature, var=variants(code, seq))
# folded-domain flag, from the regions written by extended.py
dm = {(r['protein'], int(r['position'])): r['domain'] == '1' for r in csv.DictReader(open('sites.csv'))}
reg = {(r['protein'], int(r['position'])): r['region'] for r in csv.DictReader(open('sites.csv'))}
folded = {r['protein']: {} for r in csv.DictReader(open('domains.csv'))}
for r in csv.DictReader(open('domains.csv')):
    if r['region'] != 'Unassigned':
        folded.setdefault(r['protein'], {})[r['region']] = r['folded'] == '1'
for name, _, _ in PRO:
    d = DATA[name]; f = np.zeros(len(d['x']), bool)
    for r in csv.DictReader(open('domains.csv')):
        if r['protein'] == name and r['folded'] == '1' and int(r['start']):
            f[int(r['start']) - 1:int(r['end'])] = True
    d['dom'] = f

# --- 1. labels under the three inclusion rules ---------------------------------------------------
lab = [['protein', 'rule', 'P', 'B', 'mixed', 'dropped_variants', 'dropped_P_or_B', 'gap',
        'composition_primary', 'composition_domain', 'percent_composition_primary']]
sites = [['protein', 'position', 'category', 'pLDDT', 'rule', 'indications']]
for name, code, _ in PRO:
    d = DATA[name]
    for rule in ('main', 'restricted', 'gene terms dropped', 'phenotype only'):
        P, B, mixed, dropped = label_sites(d['var'], rule, code)
        nd = sum(dropped.values()); nl = sum(v for k, v in dropped.items() if k in ('P', 'B'))
        if len(P) and len(B):
            t, c, _, _ = decompose(d['x'], d['prim'], P, B)
            _, c2, _, _ = decompose(d['x'], d['dom'], P, B)
            lab.append([name, rule, len(P), len(B), mixed, nd, nl, t, c, c2, 100 * c / t])
        else:
            lab.append([name, rule, len(P), len(B), mixed, nd, nl, '', '', '', ''])
        if rule == 'restricted':
            d['P'], d['B'] = P, B
            byj = {}
            for j, cls, names, _ in d['var']:
                byj.setdefault(j, set()).update(names)
            for j in list(P) + list(B):
                sites.append([name, j + 1, 'P' if j in set(P.tolist()) else 'B', d['x'][j], rule,
                              '; '.join(sorted(byj.get(j, ['(none recorded)'])))])
save('phenotype_labels', lab)
save('phenotype_sites', sites)

# --- 2. paired block ranges for both components --------------------------------------------------
out = [['protein', 'rule', 'division', 'P', 'B', 'total_points', 'composition_points', 'comp_low', 'comp_high',
        'within_points', 'within_low', 'within_high', 'percent_composition', 'percent_low', 'percent_high',
        'replicates_valid', 'replicates_empty_group', 'replicates_one_sided_stratum', 'smallest_B_stratum',
        'stratum_support']]
for name, code, _ in PRO:
    d = DATA[name]
    for rule in ('main', 'restricted'):
        P, B, *_ = label_sites(d['var'], rule, code)
        for dn, g in (('primary entry', d['prim']), ('any PDB entry', d['any']), ('folded domain', d['dom'])):
            t, c, w, _ = decompose(d['x'], g, P, B)
            R, empty, one = paired(d['x'], g, P, B)
            ratio = 100 * R[:, 1] / R[:, 0]
            small = min(int((g[B] == s).sum()) for s in (True, False))
            out.append([name, rule, dn, len(P), len(B), t, c, *q(R[:, 1]), w, *q(R[:, 2]), 100 * c / t, *q(ratio),
                        len(R), empty, one, small, 'supported' if small >= MINSITES else 'unsupported'])
save('component_ranges', out)

# --- 3. precursor against mature numbering -------------------------------------------------------
# Every retained variant is placed by matching its reference residue to the UniProt precursor
# sequence, which numbers from the initiator methionine. If the submitted positions were instead on
# the mature chain, the same residues would have to match after adding the length of the removed
# signal peptide and propeptide. The second count below shows how often that alternative also fits,
# which is the rate at which the two conventions could be confused.
num = [['protein', 'accession', 'retained_variants', 'match_precursor', 'match_mature_shift',
        'mature_offset', 'mature_chain_starts', 'domain_boundaries_on']]
for name, code, mature in PRO:
    d = DATA[name]; seq = d['seq']
    exact = sum(1 for j, _, _, wt in d['var'] if seq[j] == wt)
    shift = sum(1 for j, _, _, wt in d['var'] if j + mature < len(seq) and seq[j + mature] == wt)
    chain = next(t for t in features[code]['features'] if t['type'] == 'Chain')
    num.append([name, code, len(d['var']), exact, shift, mature,
                chain['location']['start']['value'], 'UniProt precursor numbering'])
save('numbering_check', num)
print(num)

for r in lab[1:]:
    print(r)
for r in out[1:]:
    print(r[:3], 'comp %.1f (%.1f to %.1f)' % tuple(r[6:9]), 'within %.1f (%.1f to %.1f)' % tuple(r[9:12]),
          'valid', r[15], 'empty', r[16], r[19])
