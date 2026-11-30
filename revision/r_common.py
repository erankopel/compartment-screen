"""EXPLORATORY, written on 29 Nov 2026 for the revision of the paper (after the confirmatory run of 14 Nov 2026;
nothing here is confirmatory and nothing was registered). The registered analysis is not rerun.

Shared helpers for r1 to r3: the loader of posthoc/load3.py (registered names-only sets, frozen screen_lib),
predicted transmitters per node in the same node order, and the conditioned walk. ASCII, no em dashes.
"""
import json, os, sys
import numpy as np
import pyarrow.feather as feather

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'posthoc'))
import load3  # noqa: E402  (imports the frozen prereg/screen_lib.py unchanged)
sl = load3.sl
SEED = 20261129
AMINES = ('dopamine', 'serotonin', 'octopamine', 'tyramine')


def transmitters(name):
    """Predicted transmitter of every node, in the node order of load3.load(name). Missing -> 'unknown'."""
    if name == 'male':
        ids = np.load(os.path.join(load3.MALE_DIR, 'neuron_edges.npz'))['body_ids']
        nt = feather.read_table(os.path.join(load3.MALE_DIR, 'body-nt.feather'), columns=['body', 'consensus_nt']).to_pandas()
        nt = nt.drop_duplicates('body').set_index('body').reindex(ids)['consensus_nt']
        out = nt.astype(object).fillna('unknown').astype(str).to_numpy()
        out[out == 'unclear'] = 'unknown'
        return out
    idcol, mp, _ = load3.PATHS[name]
    meta = feather.read_table(mp, columns=[idcol, 'super_class', 'neurotransmitter_predicted']).to_pandas()
    sc = meta['super_class'].astype(object)
    ok = sc.notna() & ~sc.isin(load3.CROSS['graph_exclude_super_class'])
    meta = meta[ok.to_numpy()].copy()
    ids = meta[idcol].astype(str).astype(np.int64).to_numpy()
    order = np.argsort(ids)
    return meta['neurotransmitter_predicted'].iloc[order].astype(object).fillna('unknown').astype(str).to_numpy()


def signs(nt, scheme):
    """Sign of the output of each node. S1 (main): acetylcholine +1; GABA, glutamate, histamine -1; amines and
    unknown 0. S2 (sensitivity): as S1 but glutamate +1 and unknown +1."""
    s = np.zeros(len(nt))
    s[nt == 'acetylcholine'] = 1.0
    s[np.isin(nt, ['gaba', 'histamine'])] = -1.0
    s[nt == 'glutamate'] = -1.0 if scheme == 'S1' else 1.0
    if scheme == 'S2':
        s[nt == 'unknown'] = 1.0
    return s


def chain(d, th, edge_mask=None):
    m = d['w'] >= th
    if edge_mask is not None:
        m &= edge_mask
    return sl.build_chain(d['pre'][m], d['post'][m], d['w'][m], d['N'])


def quasi_stationary(Q, tol=1e-13, maxit=20000):
    v = np.full(Q.shape[0], 1.0 / Q.shape[0])
    for _ in range(maxit):
        vn = v @ Q
        vn /= vn.sum()
        if np.abs(vn - v).sum() < tol:
            return vn
        v = vn
    return v


def distance_curve(Q, nu, starts, tmax=400, stop=0.02):
    """Total variation distance from nu after t steps, for each start; worst case and nu-weighted mean."""
    V = np.zeros((len(starts), Q.shape[0]))
    V[np.arange(len(starts)), starts] = 1.0
    w = nu[starts] / nu[starts].sum()
    worst, mean = [], []
    for t in range(1, tmax + 1):
        V = V @ Q
        dist = 0.5 * np.abs(V - nu[None, :]).sum(axis=1)
        worst.append(float(dist.max())); mean.append(float((w * dist).sum()))
        if worst[-1] < stop:
            break
    return worst, mean


def first_below(curve, eps):
    for t, x in enumerate(curve, start=1):
        if x <= eps:
            return t
    return None


def henrici(Q):
    """Departure from normality, scaled: sqrt(||Q||_F^2 - sum |lambda|^2) / ||Q||_F (0 for a normal matrix)."""
    ev = np.linalg.eigvals(Q)
    fro2 = float((Q * Q).sum())
    return float(np.sqrt(max(fro2 - float((np.abs(ev) ** 2).sum()), 0.0) / fro2)), ev


def dump(obj, path):
    json.dump(obj, open(path, 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
