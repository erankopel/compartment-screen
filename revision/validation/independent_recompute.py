"""EXPLORATORY VERIFICATION (30 Nov 2026). Not the registered analysis and not a rerun of it.

An independent second implementation of the registered statistics C1 to C3 (and the CX, MB and AL ratios) on
BANC release 888 with all connections, written without the frozen library: the graph is joined with pandas, the
stationary distribution comes from an Arnoldi eigensolver instead of power iteration, and the conditioned walk and
its Dobrushin coefficient are computed with dense linear algebra. Its purpose is to check that the registered
numbers follow from their definitions. The sets are read from the registered rules (crosswalk_types.json) with
code written here.

    python3 independent_recompute.py <meta.feather> <edgelist.feather> <crosswalk_types.json> <out.json> [dataset]
"""
import json, re, sys, time
import numpy as np, pandas as pd, pyarrow.feather as feather
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigs

meta_path, edge_path, cross_path, out_path = sys.argv[1:5]
t0 = time.time()
cross = json.load(open(cross_path))
meta = feather.read_table(meta_path, columns=['banc_888_id', 'super_class', 'cell_class', 'cell_type']).to_pandas()
meta = meta[meta['super_class'].notna() & ~meta['super_class'].isin(cross['graph_exclude_super_class'])].reset_index(drop=True)
meta['node'] = np.arange(len(meta))
rx = [re.compile(r) for r in cross['EB_family_regex']]
ct = meta['cell_type'].fillna('?').astype(str)
cc = meta['cell_class'].fillna('?').astype(str)
eb = ct.map(lambda t: any(r.match(part.strip()) for part in t.split(',') for r in rx)).to_numpy()
sets = {'EB': eb, 'CX': cc.isin(cross['class_map']['CX']).to_numpy() | eb,
        'MB': cc.isin(cross['class_map']['MB']).to_numpy(), 'AL': cc.isin(cross['class_map']['AL']).to_numpy()}
idmap = pd.Series(meta['node'].to_numpy(), index=meta['banc_888_id'].astype('int64').to_numpy())
E = feather.read_table(edge_path, columns=['pre', 'post', 'count']).to_pandas()
E['i'] = idmap.reindex(E['pre'].astype('int64').to_numpy()).to_numpy()
E['j'] = idmap.reindex(E['post'].astype('int64').to_numpy()).to_numpy()
E = E.dropna(subset=['i', 'j'])
N = len(meta)
A = sp.coo_matrix((E['count'].to_numpy(float), (E['i'].to_numpy(int), E['j'].to_numpy(int))), shape=(N, N)).tocsr()
del E
ncomp, lab = connected_components(A, directed=True, connection='strong')
big = np.argmax(np.bincount(lab))
keep = np.flatnonzero(lab == big)
A = A[keep][:, keep].tocsr()
P = sp.diags(1.0 / np.asarray(A.sum(1)).ravel()) @ A
val, vec = eigs(P.T.tocsc(), k=1, which='LM', tol=1e-13, maxiter=20000)
pi = np.abs(np.real(vec[:, 0])); pi /= pi.sum()
out = {'note': 'EXPLORATORY verification, independent implementation; not the registered analysis', 'graph_nodes': int(N),
       'giant_component': int(len(keep)), 'leading_eigenvalue_of_P': float(np.real(val[0])), 'sets': {}}


def dobrushin(Qc, r):
    M = np.linalg.matrix_power(Qc, r)
    best = 0.0
    for a in range(0, M.shape[0], 64):
        d = 0.5 * np.abs(M[a:a + 64, None, :] - M[None, :, :]).sum(-1)
        best = max(best, float(d.max()))
    return best


for name, mask in sets.items():
    m = mask[keep]
    idx = np.flatnonzero(m)
    Q = P[idx][:, idx].toarray()
    lost = float((pi[idx] * (1.0 - Q.sum(1))).sum() / pi[idx].sum())
    w, V = np.linalg.eig(Q)
    o = np.argsort(-np.abs(w))
    l1, l2 = float(np.real(w[o[0]])), float(np.abs(w[o[1]]))
    rec = {'neurons_in_component': int(len(idx)), 'lost_per_step': lost, 'lambda1': l1, 'lambda2_modulus': l2,
           't_stay': 1 / (1 - l1), 't_relax': 1 / (1 - l2 / l1), 'ratio': (1 / (1 - l1)) / (1 / (1 - l2 / l1))}
    if name == 'EB':
        h = np.abs(np.real(V[:, o[0]]))
        ok = h > 1e-12 * h.max()
        Qh = Q[np.ix_(ok, ok)] * h[ok][None, :] / (l1 * h[ok][:, None])
        Qh /= Qh.sum(1, keepdims=True)
        rec.update({'conditioned_size': int(ok.sum()), 'dobrushin_4': dobrushin(Qh, 4), 'dobrushin_8': dobrushin(Qh, 8),
                    'dobrushin_16': dobrushin(Qh, 16)})
    out['sets'][name] = rec
    print(name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
out['seconds'] = time.time() - t0
json.dump(out, open(out_path, 'w'), indent=1)
