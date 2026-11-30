"""EXPLORATORY (29 Nov 2026, for the revision; not registered; the registered analysis is not rerun).

A1. Finite-time mixing of the walk conditioned to stay in each set, against the spectral relaxation time that the
registered criterion C2 uses. For each set: stay time 1/(1 - lam1) and relaxation time 1/(1 - |lam2|/lam1)
(frozen set_stats); the total variation distance of the conditioned walk from its quasi-stationary distribution
after t steps, worst case over starting neurons (all starts up to 1,600 neurons, else 400 seeded starts) and
mean weighted by the quasi-stationary distribution; the quarter-mixing time; the departure from normality.

    python3 r1_finite_mixing.py <banc|male|flywire> [thresholds, default 1 5]
Writes results/r1_finite_mixing_<data>.json and .log. ASCII, no em dashes.
"""
import os, sys, time
import numpy as np
import r_common as rc

name = sys.argv[1]
ths = [int(x) for x in sys.argv[2:]] or [1, 5]
out = {'note': 'EXPLORATORY, 29 Nov 2026, revision analysis A1; not registered; registered analysis not rerun',
       'data': name, 'thresholds': {}}
log = open(os.path.join(rc.HERE, 'results', f'r1_finite_mixing_{name}.log'), 'w')


def say(s):
    print(s); log.write(s + '\n'); log.flush()


t0 = time.time()
d = rc.load3.load(name)
say(f'{name}: {d["N"]} nodes, {len(d["w"])} edges, loaded in {time.time() - t0:.0f} s')
rng = np.random.default_rng(rc.SEED)
for th in ths:
    ch = rc.chain(d, th)
    keep = ch['keep']
    say(f'threshold {th}: giant component {ch["n"]} nodes (power iterations {ch["iters"]}, delta {ch["delta"]:.1e})')
    res = {}
    for sname in ('EB', 'CX', 'MB', 'AL'):
        M = d['sets'][sname][keep]
        st = rc.sl.set_stats(ch, M)
        if st.get('size', 0) < 3 or 'stays' not in st:
            res[sname] = st; continue
        Q, kept, l1 = rc.load3.conditioned_Q(ch, M)
        nu = rc.quasi_stationary(Q)
        n = Q.shape[0]
        starts = np.arange(n) if n <= 1600 else np.sort(rng.choice(n, 400, replace=False))
        worst, mean = rc.distance_curve(Q, nu, starts)
        dep, ev = rc.henrici(Q)
        evs = np.sort(np.abs(ev))[::-1]
        tq = rc.first_below(worst, 0.25)
        tq_mean = rc.first_below(mean, 0.25)
        r = dict(st)
        r.update({'conditioned_size': int(n), 'starts': int(len(starts)), 'worst_tv': worst[:64], 'mean_tv': mean[:64],
                  't_quarter_worst': tq, 't_quarter_mean': tq_mean, 't_tenth_worst': rc.first_below(worst, 0.1),
                  'second_modulus_conditioned': float(evs[1]), 'henrici': dep,
                  'stays_over_tquarter_worst': (st['stays'] / tq) if tq else None,
                  'stays_over_tquarter_mean': (st['stays'] / tq_mean) if tq_mean else None})
        res[sname] = r
        say(f'  {sname:2s} n={st["size"]:5d} stays {st["stays"]:6.2f}  relax {st["mixes"]:6.2f}  ratio {st["ratio"]:5.2f}  '
            f't1/4 worst {tq}  mean {tq_mean}  stays/t1/4(worst) {r["stays_over_tquarter_worst"] if tq else float("nan"):.2f}  '
            f'henrici {dep:.2f}')
    out['thresholds'][str(th)] = {'giant_component': int(ch['n']), 'sets': res}
    rc.dump(out, os.path.join(rc.HERE, 'results', f'r1_finite_mixing_{name}.json'))
say(f'done in {time.time() - t0:.0f} s')
