"""EXPLORATORY (29 Nov 2026, for the revision; not registered; the registered analysis is not rerun).

A2. Walk restricted to excitatory connections: only edges whose presynaptic neuron is predicted cholinergic; the
giant component of that graph; the registered statistics of each set (escape per step, stay and relaxation time,
their ratio, Dobrushin coefficient of the conditioned walk at 8 steps).

A3. Signed linear rate model on the full graph: x(t+1) = x(t) A with A = diag(s) P, P the row-normalised synapse
counts of the walk and s the sign of each presynaptic neuron (r_common.signs, schemes S1 main and S2
sensitivity). For each set M, the slowest mode of the set's own dynamics A_MM: persistence 1/(1 - rho), with
rho the largest eigenvalue modulus, and the internal relaxation 1/(1 - |mu2|/rho), with mu2 the largest modulus
outside the leading eigenvalue and its complex conjugate. A step is one synaptic transmission; its duration in
milliseconds is a separate parameter (revision note A5).

    python3 r2r3_signed.py <banc|male|flywire> [thresholds, default 1 5]
Writes results/r2r3_signed_<data>.json and .log. ASCII, no em dashes.
"""
import os, sys, time
import numpy as np
import r_common as rc

name = sys.argv[1]
ths = [int(x) for x in sys.argv[2:]] or [1, 5]
out = {'note': 'EXPLORATORY, 29 Nov 2026, revision analyses A2 and A3; not registered; registered analysis not rerun',
       'data': name, 'excitatory_walk': {}, 'signed_model': {}}
log = open(os.path.join(rc.HERE, 'results', f'r2r3_signed_{name}.log'), 'w')


def say(s):
    print(s); log.write(s + '\n'); log.flush()


def slow_mode(Ad):
    ev = np.linalg.eigvals(Ad)
    order = np.argsort(-np.abs(ev))
    ev = ev[order]
    rho = float(np.abs(ev[0]))
    top = ev[0]
    rest = [e for e in ev[1:] if not (np.isclose(e, top, atol=1e-10) or np.isclose(e, np.conj(top), atol=1e-10))]
    mu2 = float(np.abs(rest[0])) if rest else 0.0
    return {'rho': rho, 'leading': [float(top.real), float(top.imag)], 'mu2': mu2,
            'persist': 1 / (1 - rho) if rho < 1 else None, 'relax': 1 / (1 - mu2 / rho) if rho > 0 and mu2 < rho else None,
            'ratio': ((1 - mu2 / rho) / (1 - rho)) if (rho < 1 and rho > 0 and mu2 < rho) else None}


t0 = time.time()
d = rc.load3.load(name)
nt = rc.transmitters(name)
say(f'{name}: {d["N"]} nodes, {len(d["w"])} edges; transmitters: ' +
    ', '.join(f'{a} {b}' for a, b in zip(*np.unique(nt, return_counts=True))))
EB = d['sets']['EB']
u, c = np.unique(nt[EB], return_counts=True)
out['EB_transmitters'] = {str(a): int(b) for a, b in zip(u, c)}
say('  EB set by transmitter: ' + ', '.join(f'{a} {b}' for a, b in zip(u, c)))
ach = nt[d['pre']] == 'acetylcholine'
for th in ths:
    # A2
    ch = rc.chain(d, th, edge_mask=ach)
    keep = ch['keep']
    res = {'giant_component': int(ch['n'])}
    say(f'A2 threshold {th}: excitatory-only giant component {ch["n"]} nodes')
    for sname in ('EB', 'CX', 'MB', 'AL'):
        M = d['sets'][sname][keep]
        st = rc.sl.set_stats(ch, M)
        if 'stays' in st:
            st['dobrushin_8'] = rc.sl.dobrushin_conditioned(ch, M, rs=(8,))['8']
            say(f'  {sname:2s} n={st["size"]:5d} escape {st["escape"]:.3f} stays {st["stays"]:6.2f} relax {st["mixes"]:6.2f} '
                f'ratio {st["ratio"]:5.2f} dobrushin8 {st["dobrushin_8"]:.2f}')
        else:
            say(f'  {sname:2s} {st}')
        res[sname] = st
    out['excitatory_walk'][str(th)] = res
    # A3
    ch = rc.chain(d, th)
    keep = ch['keep']
    res = {'giant_component': int(ch['n'])}
    for scheme in ('S1', 'S2'):
        s = rc.signs(nt, scheme)[keep]
        rr = {}
        for sname in ('EB', 'CX', 'MB', 'AL'):
            idx = np.flatnonzero(d['sets'][sname][keep])
            A = (ch['P'][idx][:, idx]).toarray() * s[idx][:, None]
            sm = slow_mode(A)
            sm['size'] = int(len(idx))
            rr[sname] = sm
            say(f'A3 threshold {th} {scheme} {sname:2s} n={len(idx):5d} rho {sm["rho"]:.3f} (leading {sm["leading"][0]:+.3f}'
                f'{sm["leading"][1]:+.3f}i) persist {sm["persist"] if sm["persist"] is None else round(sm["persist"], 2)} '
                f'relax {sm["relax"] if sm["relax"] is None else round(sm["relax"], 2)} ratio {sm["ratio"] if sm["ratio"] is None else round(sm["ratio"], 2)}')
        res[scheme] = rr
    out['signed_model'][str(th)] = res
    rc.dump(out, os.path.join(rc.HERE, 'results', f'r2r3_signed_{name}.json'))
say(f'done in {time.time() - t0:.0f} s')
