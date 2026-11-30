"""EXPLORATORY (29 Nov 2026, for the revision; not registered).

A4. Hold time of the heading label as mutual information rather than as a count of distinguishable positions.
The heading at the start of a standing bout is uniform on the circle; the bump position after t seconds is the
start plus noise. Noise density on the circle: with probability p the position is unrelated to the start
(uniform), otherwise wrapped normal with variance s0^2 + 2 D t. Then I(t) = log2(2 pi) - h(noise), in bits.

Two parameter sets, read from the result files of exploratory/ (published data only):
  pooled  D from the pooled bound of Fig. 4i (an upper bound on D), s0 = 0, p = 0
  fit     the mixture fit to the 445 single bouts (p, s0, D) with the ends of the bootstrap interval of D
Output: I(t) at chosen times; the times at which I falls to 2, 1.5, 1 and 0.5 bits; the information carried at
the hold times of the count-based row (K = 2, 4, 8, 16).

    python3 r4_information.py
Writes results/r4_information.json and .log. ASCII, no em dashes.
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.join(HERE, '..', 'exploratory', 'results')
t8 = json.load(open(os.path.join(EXP, 't8_population_code.json')))
mix = json.load(open(os.path.join(EXP, 't8b_standing_bouts.json')))['mixture']
GRID = np.linspace(-np.pi, np.pi, 40001)[:-1]
DX = GRID[1] - GRID[0]


def wrapped_normal(var):
    s = np.sqrt(var)
    if s < 1.5:
        k = np.arange(-12, 13)
        f = np.exp(-(GRID[:, None] + 2 * np.pi * k[None, :]) ** 2 / (2 * var)).sum(axis=1) / np.sqrt(2 * np.pi * var)
    else:
        n = np.arange(1, 200)
        f = (1 + 2 * (np.exp(-var * n[None, :] ** 2 / 2) * np.cos(n[None, :] * GRID[:, None])).sum(axis=1)) / (2 * np.pi)
    return f / (f.sum() * DX)


def info_bits(var, p):
    if var <= 0:
        return np.inf
    f = (1 - p) * wrapped_normal(var) + p / (2 * np.pi)
    f = np.clip(f, 1e-300, None)
    h = -(f * np.log2(f)).sum() * DX
    return float(np.log2(2 * np.pi) - h)


def curve(D, s0, p, ts):
    return [info_bits(s0 ** 2 + 2 * D * t, p) for t in ts]


def crossing(D, s0, p, level, tmax=2000.0):
    f = lambda t: info_bits(s0 ** 2 + 2 * D * t, p) - level
    if f(1e-6) < 0:
        return 0.0
    lo, hi = 1e-6, tmax
    if f(hi) > 0:
        return None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return 0.5 * (lo + hi)


pooled = t8['diffusion']['pooled bound, Fig. 4i (upper bound on D)']
D_pool = float(pooled['D_rad2_per_s'])
sets = {'pooled': {'D': D_pool, 's0': 0.0, 'p': 0.0},
        'fit': {'D': mix['D_rad2_per_s'], 's0': mix['s0_rad'], 'p': mix['p_unrelated']},
        'fit_D_low': {'D': mix['ci95']['D_rad2_per_s'][0], 's0': mix['s0_rad'], 'p': mix['p_unrelated']},
        'fit_D_high': {'D': mix['ci95']['D_rad2_per_s'][1], 's0': mix['s0_rad'], 'p': mix['p_unrelated']}}
ts = [0.1, 0.5, 1, 2, 5, 7.2, 10, 20, 29, 36, 60, 103]
out = {'note': 'EXPLORATORY, 29 Nov 2026, revision analysis A4; published data only', 'parameters': sets, 'times_s': ts,
       'curves_bits': {}, 'time_to_bits_s': {}, 'bits_at_count_hold_times': {}}
lines = []
for k, v in sets.items():
    out['curves_bits'][k] = curve(v['D'], v['s0'], v['p'], ts)
    out['time_to_bits_s'][k] = {str(lv): crossing(v['D'], v['s0'], v['p'], lv) for lv in (2.0, 1.5, 1.0, 0.5)}
    lines.append(f'{k:10s} D {v["D"]:.4f} s0 {v["s0"]:.3f} p {v["p"]:.3f}  I at t=' +
                 ', '.join(f'{t:g}s:{x:.2f}' for t, x in zip(ts, out['curves_bits'][k])))
    lines.append(f'{"":10s} time to 2 / 1.5 / 1 / 0.5 bits: ' +
                 ' / '.join('n.a.' if out['time_to_bits_s'][k][str(lv)] is None else f'{out["time_to_bits_s"][k][str(lv)]:.1f} s'
                            for lv in (2.0, 1.5, 1.0, 0.5)))
holds = {'pooled': t8['hold_vs_alphabet'] if 'hold_vs_alphabet' in t8 else None}
# count-based hold times of the paper (Table of Sect. 11): K positions held for pi^2 tau_b / (2 K^2), tau_b = 1/D
for k in ('pooled', 'fit'):
    v = sets[k]
    tau = 1.0 / v['D']
    row = {}
    for K in (2, 4, 8, 16):
        t = np.pi ** 2 * tau / (2 * K ** 2)
        row[str(K)] = {'hold_s': t, 'bits_K': float(np.log2(K)), 'mutual_information_bits': info_bits(v['s0'] ** 2 + 2 * v['D'] * t, v['p'])}
    out['bits_at_count_hold_times'][k] = row
    lines.append(f'{k:10s} count-based holds: ' + '; '.join(
        f'K={K}: {r["hold_s"]:.1f} s, {r["bits_K"]:.0f} bits by count, {r["mutual_information_bits"]:.2f} bits of information'
        for K, r in row.items()))
open(os.path.join(HERE, 'results', 'r4_information.log'), 'w').write('\n'.join(lines) + '\n')
json.dump(out, open(os.path.join(HERE, 'results', 'r4_information.json'), 'w'), indent=1)
print('\n'.join(lines))
