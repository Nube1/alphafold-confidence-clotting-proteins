"""Bayesian model comparison for P versus B sites (Section 2.7 of the manuscript).
Run after extended.py (reads sites.csv). Writes model_selection.csv, model_weights.csv,
prequential.csv and prior_sensitivity.csv.

Four logistic models of the label (P = 1, B = 0) at annotated positions:
  null      intercept only
  region    folded domain (1) or other (0)
  pLDDT     pLDDT only
  both      region + pLDDT
Models are scored by out-of-sample log predictive density, the quantity that drives
posterior model weights in Mahomane et al. (2026), Eq. (5): log pi_k,t is the prior plus the
summed one-step-ahead log predictive density. The mean per-site difference between two models
estimates their difference in KL divergence from the process that generated the labels.
"""
import csv, numpy as np
SEED = 20261220; NPERM = 200; NB = 5000
rng = np.random.default_rng(SEED + 2)
LAM = np.array([0.1, 1.0, 1.0])            # ridge penalty: weak on intercept, unit on slopes
MODELS = {'null': [0], 'region': [0, 1], 'pLDDT': [0, 2], 'both': [0, 1, 2]}

def design(rows):
    x = np.array([[1.0, float(r['domain']), (float(r['pLDDT']) - 70) / 10] for r in rows])
    y = np.array([r['category'] == 'P' for r in rows], float)
    return x, y

def logpost(b, X, y, lam):
    """Log posterior up to a constant: Bernoulli log likelihood plus Gaussian log prior."""
    eta = X @ b
    return (y * eta - np.logaddexp(0, eta)).sum() - 0.5 * (lam * b * b).sum()

def fit(X, y, lam, b=None):
    """Penalised logistic regression (posterior mode under Gaussian priors) by Newton's method
    with step halving. The log posterior is strictly concave, so halving the step until the
    log posterior rises always reaches the mode. A plain Newton step can overshoot when the
    sites seen so far are nearly all of one label, which happens early in a random ordering.
    Stops when the largest gradient component is below 1e-8 and raises if that is not reached."""
    b = np.zeros(X.shape[1]) if b is None else b.copy()
    f = logpost(b, X, y, lam)
    for _ in range(200):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -35, 35)))
        g = X.T @ (y - p) - lam * b
        if np.abs(g).max() < 1e-8: return b
        H = (X * (p * (1 - p))[:, None]).T @ X + np.diag(lam)
        step = np.linalg.solve(H, g); t = 1.0
        while True:                         # halve until the log posterior rises (1e-10 allows for rounding)
            nb = b + t * step; nf = logpost(nb, X, y, lam)
            if nf >= f + 1e-4 * t * (g @ step) - 1e-10: break
            t /= 2
            if t < 1e-12: raise RuntimeError('posterior mode not reached')
        b, f = nb, nf
    raise RuntimeError('posterior mode not reached')

def logpred(b, x, y):
    p = 1 / (1 + np.exp(-np.clip(x @ b, -35, 35))); p = np.clip(p, 1e-12, 1 - 1e-12)
    return y * np.log(p) + (1 - y) * np.log(1 - p)

def loo(X, y, cols, lam=None):
    lam = LAM if lam is None else lam
    out = np.empty(len(y)); m = np.ones(len(y), bool); b = None
    for i in range(len(y)):
        m[i] = False; b = fit(X[m][:, cols], y[m], lam[cols], b); m[i] = True
        out[i] = logpred(b, X[i, cols], y[i])
    return out

def prequential(X, y, cols, order):
    """One-step-ahead log predictive density along one ordering of the sites."""
    out = np.empty(len(y)); b = np.zeros(len(cols))
    for t, i in enumerate(order):
        if t: b = fit(X[order[:t]][:, cols], y[order[:t]], LAM[cols], b)
        out[t] = logpred(b, X[i, cols], y[i])
    return out

if __name__ == '__main__':
    sites = [r for r in csv.DictReader(open('sites.csv')) if r['category'] in ('P', 'B')]
    summ = [['protein', 'P', 'B', 'comparison', 'elpd_difference', 'per_site_kl_gap', 'low', 'high',
             'posterior_weight_second', 'preq_weight_second_median', 'preq_low', 'preq_high']]
    curves = [['protein', 'model', 'sites', 'median_weight', 'q25', 'q75']]
    loow = [['protein'] + list(MODELS) + ['elpd_' + k for k in MODELS]]
    for prot in ('FVIII', 'FIX', 'VWF'):
        X, y = design([r for r in sites if r['protein'] == prot]); n = len(y)
        L = {k: loo(X, y, c) for k, c in MODELS.items()}
        orders = [rng.permutation(n) for _ in range(NPERM)]
        Q = {k: np.array([np.cumsum(prequential(X, y, c, o)) for o in orders]) for k, c in MODELS.items()}
        # posterior weights over the four models, equal priors, Eq. (5)
        S = np.stack([Q[k] for k in MODELS]); W = np.exp(S - S.max(0)); W /= W.sum(0)
        for j, k in enumerate(MODELS):
            for t in range(n):
                curves.append([prot, k, t + 1, *np.quantile(W[j, :, t], [.5, .25, .75])])
        for a, b in (('null', 'region'), ('null', 'pLDDT'), ('region', 'both'), ('pLDDT', 'both')):
            d = L[b] - L[a]
            boot = rng.choice(d, (NB, n)).mean(1)
            wb = 1 / (1 + np.exp(-d.sum()))                       # two-model weight, equal priors
            pw = 1 / (1 + np.exp(np.clip(Q[a][:, -1] - Q[b][:, -1], -700, 700)))
            summ.append([prot, int(y.sum()), int(n - y.sum()), f'{b} vs {a}', d.sum(), d.mean(),
                         *np.quantile(boot, [.025, .975]), wb, *np.quantile(pw, [.5, .025, .975])])
        e = np.array([L[k].sum() for k in MODELS]); w = np.exp(e - e.max()); loow.append([prot, *(w / w.sum()), *e])
        print(prot, n, {k: round(L[k].sum(), 2) for k in L})
    # Sensitivity of the leave-one-out comparisons to the prior precision on the slopes
    # (Section 2.7). Uses its own generator so that the results above do not depend on it.
    rng2 = np.random.default_rng(SEED + 5)
    prior = [['protein', 'slope_precision', 'comparison', 'per_site_kl_gap', 'low', 'high', 'change_from_precision_1']]
    for prot in ('FVIII', 'FIX', 'VWF'):
        X, y = design([r for r in sites if r['protein'] == prot]); n = len(y); base = {}
        for prec in (1.0, 0.5, 2.0):
            lam = np.array([LAM[0], prec, prec]); L = {k: loo(X, y, c, lam) for k, c in MODELS.items()}
            for a, b in (('null', 'region'), ('null', 'pLDDT'), ('region', 'both'), ('pLDDT', 'both')):
                d = L[b] - L[a]; base.setdefault((a, b), d.mean())
                prior.append([prot, prec, f'{b} vs {a}', d.mean(), *np.quantile(rng2.choice(d, (NB, n)).mean(1), [.025, .975]),
                              d.mean() - base[a, b]])
    for f, rows in (('model_selection', summ), ('prequential', curves), ('model_weights', loow), ('prior_sensitivity', prior)):
        with open(f + '.csv', 'w', newline='') as h:
            csv.writer(h).writerows([[f'{v:.6g}' if isinstance(v, (float, np.floating)) else v for v in r] for r in rows])
