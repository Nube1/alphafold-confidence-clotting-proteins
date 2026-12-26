"""Burial and packing density from the reference models against crystal structures, by pLDDT band.
Run after analyse.py (reads confidence.csv). Writes burial_agreement.csv and burial_confidence.csv.

Many uses of a predicted structure do not need coordinates as such but quantities derived from
them. Two common ones are computed here from the FVIII and FIX reference models and from two
crystal structures of each protein: relative solvent accessibility (RSA), the Shrake-Rupley area of
a residue divided by the maximum for that residue type (Tien et al. 2013), and packing density, the
number of other residues with a C-beta (C-alpha for glycine) within 10 A. Chains A and B of each
crystal entry are used, without ligands, glycans, ions or water, and residues are placed on the
reference sequence as in study.py. The probe radius is 1.40 A and the sphere is discretised with 100
points. matched.py sets out the atom selection, occupancy and construct questions in full and repeats
the comparison on one matched set of residues. A residue is called buried when RSA is below 0.25. Agreement is the
Spearman correlation across residues; ranges are the central 95% of 2,000 resamples of circular
30-residue blocks along the sequence. The two crystal structures of a protein are compared with
each other to show the agreement that experimental error and crystal form allow. VWF is left out
because it has no single reference model. Needs Biopython."""
import csv, pathlib, warnings
import numpy as np
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.SeqUtils import seq1

warnings.filterwarnings('ignore')
SEED, NB, BLOCK, BURIED, PROBE, NPOINTS = 20261220, 2000, 30, .25, 1.40, 100
MAXASA = dict(zip('ARNDCQEGHILKMFPSTWYV', [129, 274, 195, 193, 167, 225, 223, 104, 224, 197, 201, 236, 224, 240, 159, 155, 172, 285, 263, 174]))
BANDS = [('0-50', 0, 50), ('50-70', 50, 70), ('70-90', 70, 90), ('90-100', 90, 101), ('70-100', 70, 101), ('all', 0, 101)]
rng = np.random.default_rng(SEED + 6)


def save(file, rows):
    with open(file + '.csv', 'w', newline='') as f: csv.writer(f).writerows(rows)


def rank(a):
    u, inv, c = np.unique(a, return_inverse=True, return_counts=True); e = np.cumsum(c); return ((e - c + 1 + e) / 2)[inv]


def spearman(a, b): return np.corrcoef(rank(a), rank(b))[0, 1]


def features(name, chains, seq):
    """Reference position (0-based) -> (RSA, packing density) for the residues of one structure."""
    model = PDBParser(QUIET=True).get_structure(name, name + '.pdb')[0]
    for chain in list(model):
        if chain.id not in chains: model.detach_child(chain.id); continue
        for res in list(chain):
            if res.id[0] != ' ' or 'CA' not in res or seq1(res.get_resname()) not in MAXASA: chain.detach_child(res.id)
    ShrakeRupley(probe_radius=PROBE, n_points=NPOINTS).compute(model, level='R')
    res = [r for chain in model for r in chain]
    cb = np.array([(r['CB'] if 'CB' in r else r['CA']).coord for r in res])
    pack = dict(zip(map(id, res), (np.linalg.norm(cb[:, None] - cb[None], axis=2) < 10).sum(1) - 1))
    out = {}
    for chain in model:
        rs = list(chain); s = ''.join(seq1(r.get_resname()) for r in rs)
        joined = np.linalg.norm(np.diff(np.array([r['CA'].coord for r in rs]), axis=0), axis=1) < 4.5
        for i in range(len(s) - 6):
            w = s[i:i + 7]
            if seq.count(w) == 1 and joined[i:i + 6].all():
                j = seq.index(w)
                for k in range(7): out[j + k] = (min(rs[i + k].sasa / MAXASA[seq[j + k]], 1.5), int(pack[id(rs[i + k])]))
    return out


def agreement(a, b, ix):
    ra, rb = (np.array([d[i][0] for i in ix]) for d in (a, b)); pa, pb = (np.array([d[i][1] for i in ix]) for d in (a, b))
    return spearman(ra, rb), spearman(pa, pb), np.mean((ra < BURIED) == (rb < BURIED)), np.median(np.abs(ra - rb))


agree = [['protein', 'comparison', 'band', 'N', 'spearman_rsa', 'rsa_low', 'rsa_high', 'spearman_packing', 'packing_low',
          'packing_high', 'same_burial_class', 'median_abs_rsa_difference', 'valid']]
conf = [['protein', 'band', 'positions', 'observed_in_crystal', 'median_rsa', 'share_buried', 'median_packing',
         'spearman_pLDDT_burial', 'spearman_pLDDT_packing']]
rows = list(csv.DictReader(open('confidence.csv')))
for prot, code, mname, x1, x2 in (('FVIII', 'P00451', 'FVIII', '2R7E', '3CDZ'), ('FIX', 'P00740', 'AF-P00740-F1-model_v6', '1RFN', '3LC3')):
    seq = ''.join(pathlib.Path(code + '.fasta').read_text().splitlines()[1:]); L = len(seq)
    x = np.array([float(r['score']) for r in rows if r['protein'] == prot])
    m, c1, c2 = features(mname, 'A', seq), features(x1, 'AB', seq), features(x2, 'AB', seq)
    assert sorted(m) == list(range(L))
    for label, a, b, bands in ((f'AF {prot} / {x1}', m, c1, BANDS), (f'AF {prot} / {x2}', m, c2, BANDS[-2:]), (f'{x1} / {x2}', c1, c2, BANDS[-1:])):
        for band, lo, hi in bands:
            ix = [i for i in sorted(set(a) & set(b)) if lo <= x[i] < hi]
            if len(ix) < 20: continue
            est = agreement(a, b, ix); inset = np.zeros(L, bool); inset[ix] = True; z = []
            for _ in range(NB):
                j = ((rng.integers(L, size=((L + BLOCK - 1) // BLOCK, 1)) + np.arange(BLOCK)).ravel()[:L]) % L; j = j[inset[j]]
                if len(j) >= 20: z.append(agreement(a, b, j)[:2])
            q = np.nanquantile(np.array(z), [.025, .975], axis=0)
            agree.append([prot, label, band, len(ix), est[0], q[0, 0], q[1, 0], est[1], q[0, 1], q[1, 1], est[2], est[3], len(z)])
    rsa = np.array([m[i][0] for i in range(L)]); pack = np.array([m[i][1] for i in range(L)])
    seen = np.array([i in c1 or i in c2 for i in range(L)])
    for band, lo, hi in BANDS:
        k = (x >= lo) & (x < hi); wide = band in ('all', '70-100')
        conf.append([prot, band, int(k.sum()), int((k & seen).sum()), np.median(rsa[k]), np.mean(rsa[k] < BURIED), np.median(pack[k]),
                     spearman(x[k], -rsa[k]) if wide else '', spearman(x[k], pack[k]) if wide else ''])
for f, t in (('burial_agreement', agree), ('burial_confidence', conf)):
    save(f, [[f'{v:.4g}' if isinstance(v, (float, np.floating)) else v for v in r] for r in t])
for r in agree[1:]: print(f'{r[1]:26s}{r[2]:8s} N={r[3]:5d}  RSA rho {r[4]:.2f} ({r[5]:.2f} to {r[6]:.2f})  packing rho {r[7]:.2f}  same class {100*r[10]:.0f}%')
