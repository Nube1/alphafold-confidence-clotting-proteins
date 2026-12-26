"""Matched-set comparisons for coordinates, burial and packing density.
Offline; run after burial.py (reads confidence.csv and the coordinate files).
Writes matched_burial.csv, construct_sensitivity.csv, matched_lddt.csv and structure_inventory.csv.

The manuscript previously set the agreement between a model and a crystal structure beside the
agreement between two crystal structures. The two figures were computed on different residues, so
their similarity was not evidence that the model matches experiment as closely as two experiments
match each other. Everything here is computed on one matched set of residues: the positions resolved
in the model and in both crystal structures of the protein. Within each band of pLDDT the three
agreements are recomputed on that set, and the difference between the model-crystal agreement and
the crystal-crystal agreement is formed residue by residue inside each resampling replicate, so the
reported range is a range for the paired difference and not for either agreement alone.

How the surface calculation is defined, in full:

  probe radius          1.40 A (Shrake and Rupley 1973, as implemented in Biopython)
  sphere discretisation 100 points a sphere, the Biopython default
  atom selection        all atoms of standard amino-acid residues that carry a C-alpha, hydrogens
                        excluded, as deposited
  alternate locations   the first alternate location of each atom, which is the A conformer in the
                        entries used here
  occupancy             taken as deposited and not used as a weight, so partial-occupancy and
                        zero-occupancy atoms count in full; their number is reported in
                        structure_inventory.csv
  ligands and glycans   removed, with waters, ions, metals and all other heteroatoms, before the
                        surface is computed, so a residue packed against a ligand is scored as more
                        exposed than it is in the crystal
  assembly              the deposited asymmetric-unit coordinates of the named chains, without
                        symmetry mates, so burial at a crystal contact is not represented
  missing side chains   residues whose side-chain atoms are absent are kept, and their area is
                        computed from the atoms present, which raises the apparent exposure; their
                        number is reported in structure_inventory.csv
  reference areas       Tien et al. (2013) theoretical maxima; the ratio is capped at 1.5
  packing density       the number of other residues with a C-beta, or a C-alpha for glycine, within
                        10 A, computed over the same atom selection and reported separately from the
                        relative solvent accessibility throughout

Construct sensitivity separates two further effects: which chains are present when the surface is
computed, and whether the model is trimmed to the residues the crystal resolves.
"""
import csv, pathlib, warnings
import numpy as np
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.SeqUtils import seq1

warnings.filterwarnings('ignore')
SEED, NB, BLOCK, BURIED, PROBE, NPOINTS = 20261220, 2000, 30, .25, 1.40, 100
MAXASA = dict(zip('ARNDCQEGHILKMFPSTWYV',
                  [129, 274, 195, 193, 167, 225, 223, 104, 224, 197, 201, 236, 224, 240, 159, 155, 172, 285, 263, 174]))
SIDECHAIN = {'G': 0, 'A': 1, 'S': 2, 'C': 2, 'T': 3, 'P': 3, 'V': 3, 'I': 4, 'L': 4, 'N': 4, 'D': 4,
             'M': 4, 'Q': 5, 'E': 5, 'K': 5, 'H': 6, 'F': 7, 'R': 7, 'Y': 8, 'W': 10}
BANDS = [('0-50', 0, 50), ('50-70', 50, 70), ('70-90', 70, 90), ('90-100', 90, 101), ('70-100', 70, 101), ('all', 0, 101)]
rng = np.random.default_rng(SEED + 8)
# Segments absent from the crystallised construct: the factor VIII B domain, and for factor IX the
# signal peptide and propeptide, which 1RFN does not contain.
DROP = {'FVIII': ((760, 1667),), 'FIX': ((1, 46),)}


def save(name, rows):
    with open(name + '.csv', 'w', newline='') as h:
        csv.writer(h).writerows([[f'{v:.4g}' if isinstance(v, (float, np.floating)) else v for v in r] for r in rows])


def rank(a):
    u, inv, c = np.unique(a, return_inverse=True, return_counts=True); e = np.cumsum(c); return ((e - c + 1 + e) / 2)[inv]


def spearman(a, b):
    return np.corrcoef(rank(a), rank(b))[0, 1]


def structure(name, chains, drop=()):
    model = PDBParser(QUIET=True).get_structure(name, name + '.pdb')[0]
    kept = []
    for chain in list(model):
        if chain.id not in chains:
            model.detach_child(chain.id); continue
        for res in list(chain):
            cut = any(a <= res.id[1] <= b for a, b in drop)
            if cut or res.id[0] != ' ' or 'CA' not in res or seq1(res.get_resname()) not in MAXASA:
                chain.detach_child(res.id)
            else:
                kept.append(res)
    return model, kept


def features(name, chains, seq, drop=()):
    """Reference position (0-based) -> (RSA, packing density), with the surface definition above.
    `drop` removes residue ranges (1-based, inclusive) from the structure before the surface is
    computed, which is how the full-length model is trimmed to a crystallised construct."""
    model, res = structure(name, chains, drop)
    ShrakeRupley(probe_radius=PROBE, n_points=NPOINTS).compute(model, level='R')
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
                for k in range(7):
                    out[j + k] = (min(rs[i + k].sasa / MAXASA[seq[j + k]], 1.5), int(pack[id(rs[i + k])]))
    return out


def inventory(name, chains):
    """Residues kept, and how many lack side-chain atoms, carry alternate locations, or are built at
    partial or zero occupancy. Occupancies are read from the deposited file."""
    _, res = structure(name, chains)
    short = alt = part = zero = 0
    for r in res:
        aa = seq1(r.get_resname())
        side = sum(1 for a in r if a.get_name() not in ('N', 'CA', 'C', 'O', 'OXT') and a.element != 'H')
        short += side < SIDECHAIN[aa]
        alt += any(a.is_disordered() for a in r)
        occ = [a.get_occupancy() for a in r if a.get_occupancy() is not None]
        part += any(0 < o < 1 for o in occ); zero += any(o == 0 for o in occ)
    return len(res), short, alt, part, zero


def blocks(n, L=BLOCK):
    return ((rng.integers(n, size=((n + L - 1) // L, 1)) + np.arange(L)).ravel()[:n]) % n


def pair_stats(a, b, ix, key):
    k = 0 if key == 'rsa' else 1
    return spearman(np.array([a[i][k] for i in ix]), np.array([b[i][k] for i in ix]))


rows = list(csv.DictReader(open('confidence.csv')))
inv = [['structure', 'chains', 'residues_kept', 'missing_side_chain_atoms', 'residues_with_alternate_locations',
        'residues_with_partial_occupancy', 'residues_with_zero_occupancy_atoms']]
mb = [['protein', 'band', 'N_matched', 'quantity', 'model_vs_x1', 'model_vs_x2', 'x1_vs_x2',
       'paired_difference', 'difference_low', 'difference_high', 'replicates']]
cs = [['protein', 'quantity', 'comparison', 'N', 'estimate', 'median_abs_rsa_difference', 'note']]
ml = [['protein', 'set', 'reference', 'N_matched', 'model_vs_reference', 'x1_vs_x2', 'paired_difference',
       'difference_low', 'difference_high', 'replicates']]

# --- lDDT on a matched set -----------------------------------------------------------------------
def mapping(p, chains, seq):
    out = {}
    for ch in chains:
        a = [l for l in open(p + '.pdb') if l.startswith('ATOM  ') and l[12:16].strip() == 'CA' and l[16] in ' A' and l[21] == ch]
        s = ''.join(seq1(l[17:20]) for l in a); X = np.array([[float(l[t:t + 8]) for t in (30, 38, 46)] for l in a])
        ok = np.linalg.norm(np.diff(X, axis=0), axis=1) < 4.5
        for i in range(len(s) - 6):
            q = s[i:i + 7]
            if seq.count(q) == 1 and ok[i:i + 6].all():
                j = seq.index(q)
                for k in range(7): out[j + k] = X[i + k]
    return out


def lddt(model, ref, R=15.):
    dr = np.linalg.norm(ref[:, None] - ref[None], axis=2); dm = np.linalg.norm(model[:, None] - model[None], axis=2)
    inc = (dr < R) & ~np.eye(len(ref), dtype=bool)
    kept = sum((np.abs(dr - dm) < t) for t in (.5, 1, 2, 4)) / 4
    n = inc.sum(1)
    return np.where(n > 0, (kept * inc).sum(1) / np.maximum(n, 1), np.nan)


for prot, code, mname, mch, x1, x2 in (('FVIII', 'P00451', 'FVIII', 'A', '2R7E', '3CDZ'),
                                       ('FIX', 'P00740', 'AF-P00740-F1-model_v6', 'A', '1RFN', '3LC3')):
    seq = ''.join(pathlib.Path(code + '.fasta').read_text().splitlines()[1:]); L = len(seq)
    x = np.array([float(r['score']) for r in rows if r['protein'] == prot])
    for nm, ch in ((mname, mch), (x1, 'AB'), (x2, 'AB')):
        inv.append([nm, ch, *inventory(nm, ch)])
    m, c1, c2 = (features(n, c, seq) for n, c in ((mname, mch), (x1, 'AB'), (x2, 'AB')))
    matched = sorted(set(m) & set(c1) & set(c2))
    inset = np.zeros(L, bool); inset[matched] = True
    for band, lo, hi in BANDS:
        ix = [i for i in matched if lo <= x[i] < hi]
        if len(ix) < 20:
            continue
        for key in ('rsa', 'packing'):
            e1, e2, ee = (pair_stats(a, b, ix, key) for a, b in ((m, c1), (m, c2), (c1, c2)))
            band_in = np.zeros(L, bool); band_in[ix] = True; z = []
            for _ in range(NB):
                j = blocks(L); j = j[band_in[j]]
                if len(j) >= 20:
                    z.append(pair_stats(m, c1, j, key) - pair_stats(c1, c2, j, key))
            q = np.nanquantile(z, [.025, .975])
            mb.append([prot, band, len(ix), key, e1, e2, ee, e1 - ee, *q, len(z)])
    # construct sensitivity: chains present, and trimming the model to the resolved residues
    one = features(x1, 'A', seq)
    both = {i: c1[i] for i in c1}
    shared = sorted(set(one) & set(both))
    r1 = np.array([one[i][0] for i in shared]); r2 = np.array([both[i][0] for i in shared])
    cs.append([prot, 'rsa', f'{x1} chain A alone against chains A and B', len(shared), spearman(r1, r2),
               np.median(np.abs(r1 - r2)), 'effect of the chains present when the surface is computed'])
    p1 = np.array([one[i][1] for i in shared]); p2 = np.array([both[i][1] for i in shared])
    cs.append([prot, 'packing', f'{x1} chain A alone against chains A and B', len(shared), spearman(p1, p2), '',
               'effect of the chains present when the surface is computed'])
    # Full-construct sensitivity. The crystal entries are of shortened constructs: factor VIII without
    # the B domain, factor IX without the propeptide. The reference model is the full-length chain, so
    # residues at the edge of a deleted segment are buried against neighbours the crystal does not
    # contain. The surface is recomputed from a model trimmed to the crystallised span and compared
    # with the full-length model on the residues both hold.
    trimmed = features(mname, mch, seq, drop=DROP[prot])
    sh = sorted(set(trimmed) & set(m))
    f1 = np.array([m[i][0] for i in sh]); f2 = np.array([trimmed[i][0] for i in sh])
    cs.append([prot, 'rsa', 'full-length model against the model trimmed to the crystallised construct', len(sh),
               spearman(f1, f2), np.median(np.abs(f1 - f2)), 'effect of segments absent from the crystal construct'])
    g1 = np.array([m[i][1] for i in sh], float); g2 = np.array([trimmed[i][1] for i in sh], float)
    cs.append([prot, 'packing', 'full-length model against the model trimmed to the crystallised construct', len(sh),
               spearman(g1, g2), '', 'effect of segments absent from the crystal construct'])
    changed = int((np.abs(f1 - f2) > 0.05).sum())
    cs.append([prot, 'rsa', 'residues whose relative solvent accessibility moves by more than 0.05 on trimming',
               len(sh), changed, '', 'these lie at the edges of the segments the construct omits'])
    seen = np.array([i in c1 or i in c2 for i in range(L)])
    for band, lo, hi in BANDS[:4]:
        k = (x >= lo) & (x < hi)
        cs.append([prot, 'coverage', f'pLDDT {band}', int(k.sum()), int((k & seen).sum()), '',
                   'positions in the band, and how many of them any crystal structure resolves'])
    # matched lDDT
    A, R1, R2 = (mapping(n, c, seq) for n, c in ((mname, mch), (x1, 'AB'), (x2, 'AB')))
    ix = np.array(sorted(set(A) & set(R1) & set(R2)))
    a = np.array([A[i] for i in ix]); b1 = np.array([R1[i] for i in ix]); b2 = np.array([R2[i] for i in ix])
    d1, d2, dd = lddt(a, b2), lddt(a, b1), lddt(b1, b2)
    inset = np.zeros(L, bool); inset[ix] = True; pos = {int(i): k for k, i in enumerate(ix)}
    hi = x[ix] >= 70
    for ref, dmod in ((x1, d2), (x2, d1)):
        z = []
        for _ in range(NB):
            j = blocks(L); j = [pos[int(t)] for t in j if inset[t]]
            if len(j) >= 20:
                z.append(np.nanmean(dmod[j]) - np.nanmean(dd[j]))
        q = np.nanquantile(z, [.025, .975])
        ml.append([prot, 'all matched residues', ref, len(ix), np.nanmean(dmod), np.nanmean(dd),
                   np.nanmean(dmod) - np.nanmean(dd), *q, len(z)])
        ml.append([prot, 'matched residues, pLDDT 70 or more', ref, int(hi.sum()), np.nanmean(dmod[hi]),
                   np.nanmean(dd[hi]), np.nanmean(dmod[hi]) - np.nanmean(dd[hi]), '', '', ''])

for f, t in (('structure_inventory', inv), ('matched_burial', mb), ('construct_sensitivity', cs), ('matched_lddt', ml)):
    save(f, t)
for r in mb[1:] + ml[1:]:
    print(r)
for r in inv[1:] + cs[1:]:
    print(r)
