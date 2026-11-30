"""EXPLORATORY (29 Nov 2026, for the revision; not registered; the registered analysis is not rerun).

A8. In silico silencing of the EB set, to make the perturbation prediction of the paper concrete. A silenced
neuron passes nothing on: a walker that steps onto it is lost, exactly as if it had left the set. So the EB set
with family X silenced is the set EB minus X under the unchanged walk P (no renormalisation), and its
compartment statistics are those of the frozen set_stats on that smaller set, with the finite-time measure of
r1 and the Dobrushin coefficient of the conditioned walk at 8 steps. As a control, the same number of EB neurons
is removed at random (10 seeded draws), so that a drop caused by size alone can be told from one caused by the
family. Also reported: the composition of the EB set by predicted transmitter and family.

    python3 r5_silencing.py <banc|male|flywire> [thresholds, default 1 5]
Writes results/r5_silencing_<data>.json and .log. ASCII, no em dashes.
"""
import os, sys, time
from collections import Counter
import numpy as np
import r_common as rc

name = sys.argv[1]
ths = [int(x) for x in sys.argv[2:]] or [1, 5]
GROUPS = {'ring neurons (ER)': ['ER'], 'EPG': ['EPG'], 'PEN': ['PEN'], 'PEG': ['PEG'], 'EPG and PEN': ['EPG', 'PEN'],
          'EL and ExR': ['EL', 'ExR'], 'visual input (TuBu, MeTu2, AOTU046, TuTuB)': ['TuBu', 'MeTu2', 'AOTU046', 'TuTuB'],
          'other (LPsP, GLNO)': ['LPsP', 'GLNO']}
NRAND = 10
out = {'note': 'EXPLORATORY, 29 Nov 2026, revision analysis A8 (in silico silencing); not registered; registered '
               'analysis not rerun', 'data': name, 'thresholds': {}}
log = open(os.path.join(rc.HERE, 'results', f'r5_silencing_{name}.log'), 'w')


def say(s):
    print(s); log.write(s + '\n'); log.flush()


def stats(ch, M):
    st = rc.sl.set_stats(ch, M)
    if 'stays' not in st:
        return st
    Q, kept, l1 = rc.load3.conditioned_Q(ch, M)
    nu = rc.quasi_stationary(Q)
    n = Q.shape[0]
    worst, _ = rc.distance_curve(Q, nu, np.arange(n))
    tq = rc.first_below(worst, 0.25)
    st['t_quarter_worst'] = tq
    st['stays_over_tquarter_worst'] = st['stays'] / tq if tq else None
    st['dobrushin_8'] = rc.sl.dobrushin_conditioned(ch, M, rs=(8,))['8']
    return st


def fmt(st):
    if 'stays' not in st:
        return str(st)
    r2 = st['stays_over_tquarter_worst']
    return (f'n={st["size"]:4d} lost {st["escape"]:.3f} stays {st["stays"]:6.2f} relax {st["mixes"]:6.2f} '
            f'ratio {st["ratio"]:5.2f} stays/t1/4 {r2 if r2 is None else round(r2, 2)} dobrushin8 {st["dobrushin_8"]:.2f}')


t0 = time.time()
d = rc.load3.load(name)
nt = rc.transmitters(name)
EBall = d['sets']['EB']
comp = Counter(zip(d['fam'][EBall], nt[EBall]))
out['EB_composition'] = {f'{f}|{t}': int(c) for (f, t), c in sorted(comp.items())}
say(f'{name}: EB {int(EBall.sum())} neurons; by family and predicted transmitter: ' +
    ', '.join(f'{f} {t} {c}' for (f, t), c in sorted(comp.items())))
rng = np.random.default_rng(rc.SEED + 5)
for th in ths:
    ch = rc.chain(d, th)
    keep = ch['keep']
    EB = EBall[keep]
    fam = d['fam'][keep]
    res = {'giant_component': int(ch['n']), 'intact': stats(ch, EB), 'silenced': {}}
    say(f'threshold {th}: giant component {ch["n"]}')
    say(f'  intact                     {fmt(res["intact"])}')
    for g, fams in GROUPS.items():
        X = EB & np.isin(fam, fams)
        k = int(X.sum())
        if k == 0:
            res['silenced'][g] = {'removed': 0}
            say(f'  minus {g}: none in the component')
            continue
        st = stats(ch, EB & ~X)
        draws = []
        idx = np.flatnonzero(EB)
        for _ in range(NRAND):
            R = np.zeros_like(EB)
            R[rng.choice(idx, k, replace=False)] = True
            sr = stats(ch, EB & ~R)
            draws.append({key: sr.get(key) for key in ('ratio', 'stays_over_tquarter_worst', 'dobrushin_8', 'escape')})
        rr = {key: [x[key] for x in draws if x[key] is not None] for key in draws[0]}
        res['silenced'][g] = {'removed': k, 'stats': st, 'random_same_size': draws}
        say(f'  minus {g} ({k}): {fmt(st)}')
        say(f'      random {k} removed, 10 draws: ratio {min(rr["ratio"]):.2f} to {max(rr["ratio"]):.2f}; '
            f'stays/t1/4 {min(rr["stays_over_tquarter_worst"]):.2f} to {max(rr["stays_over_tquarter_worst"]):.2f}; '
            f'dobrushin8 {min(rr["dobrushin_8"]):.2f} to {max(rr["dobrushin_8"]):.2f}')
    out['thresholds'][str(th)] = res
    rc.dump(out, os.path.join(rc.HERE, 'results', f'r5_silencing_{name}.json'))
say(f'done in {time.time() - t0:.0f} s')
