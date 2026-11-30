"""Check that the numbers printed in the manuscript follow from the result files. For each table or passage the
expected strings are formatted from the JSON files and searched for in the LaTeX source.
Usage: python3 check_numbers.py <paper dir> <repo dir> <registered results_banc.json> <out.md>"""
import json, os, sys

P, REPO, REG, OUT = sys.argv[1:5]
tex = {f: open(os.path.join(P, f)).read() for f in ('front.tex', 'sec1_4.tex', 'sec5_7.tex', 'sec8.tex', 'sec9_11.tex', 'appendix.tex')}
J = lambda *p: json.load(open(os.path.join(REPO, *p)))
f2 = lambda x: f'{x:.2f}'
checks = []


def need(where, label, s, src):
    ok = s in tex[where]
    checks.append((where, label, s, src, ok))


# Table 2 and Sect. 3: information
r4 = J('revision', 'results', 'r4_information.json')
tt = r4['time_to_bits_s']
for lv, s in (('1.5', '3.4~s'), ('1.0', '6.7~s'), ('0.5', '13.7~s')):
    need('sec1_4.tex', f'pooled bound, time to {lv} bits', f'{tt["pooled"][lv]:.1f}~s', 'r4_information.json')
for lv in ('1.5', '1.0', '0.5'):
    need('sec1_4.tex', f'fit, time to {lv} bits', f'{tt["fit"][lv]:.1f}~s', 'r4_information.json')
    need('sec1_4.tex', f'fit range, {lv} bits', f'{tt["fit_D_high"][lv]:.1f} to {tt["fit_D_low"][lv]:.1f}~s', 'r4_information.json')
need('sec1_4.tex', 'fit, information at start of hold', f'{r4["curves_bits"]["fit"][0]:.1f} bits', 'r4_information.json')
need('appendix.tex', 'count-based 7.2 s carries', f'{r4["bits_at_count_hold_times"]["pooled"]["4"]["mutual_information_bits"]:.2f} bits', 'r4_information.json')

# Table 4: registered result
reg = json.load(open(REG))['runs'][0]
S_ = reg['sets']
need('sec5_7.tex', 'C1 EB', f'{S_["EB"]["escape"]:.3f} (MB {S_["MB"]["escape"]:.3f}, AL {S_["AL"]["escape"]:.3f})', 'results_banc.json')
need('sec5_7.tex', 'C2 EB', f'{S_["EB"]["ratio"]:.3f} (MB {S_["MB"]["ratio"]:.2f}, AL {S_["AL"]["ratio"]:.2f})', 'results_banc.json')
need('sec5_7.tex', 'C3', f'{reg["dobrushin_EB"]["8"]:.3f}', 'results_banc.json')
need('sec5_7.tex', 'C4 mean', f'{reg["exit_EB"]["mean"]:.3f} (MB {reg["exit_MB"]["mean"]:.3f})', 'results_banc.json')
need('sec5_7.tex', 'C4 share', f'{100 * reg["exit_EB"]["share_below_half"]:.0f}\\%', 'results_banc.json')
need('sec5_7.tex', 'giant component', f'{reg["n"]:,}', 'results_banc.json')
need('sec5_7.tex', 'EB in component', f'{S_["EB"]["size"]} of the 595', 'results_banc.json')

# Table 5: threshold sweep (posthoc p1)
rows = {}
for d in ('banc', 'male', 'flywire'):
    x = J('posthoc', 'results', f'p1_sweep_{d}.json')
    rows[d] = x
for th in ('1', '2', '3', '5', '10'):
    vals, dobs = [], []
    for d in ('banc', 'male', 'flywire'):
        x = rows[d]
        r = next(z for z in (x['runs'] if 'runs' in x else x['thresholds'].values()) if str(z.get('threshold', '')) == th) if 'runs' in x else x['thresholds'][th]
        e = r['sets']['EB'] if 'sets' in r else r['EB']
        vals.append(f2(e['ratio']))
        dob = r.get('dobrushin_EB', e.get('dobrushin', {}))
        dobs.append(f2(dob['8']))
    need('sec5_7.tex', f'threshold {th} row', f'{th} & {", ".join(vals)} & {", ".join(dobs)} \\\\', 'posthoc/results/p1_sweep_*.json')

# Table 6: robustness
for i, (d, name) in enumerate((('banc', 'BANC'), ('male', 'male'), ('flywire', 'FlyWire'))):
    r1 = J('revision', 'results', f'r1_finite_mixing_{d}.json')
    r2 = J('revision', 'results', f'r2r3_signed_{d}.json')
    for th in ('1', '5'):
        for s in ('EB', 'CX', 'MB', 'AL'):
            checks.append(('sec5_7.tex', f'Table 6 {name} th{th} {s}', ' '.join([f2(r1['thresholds'][th]['sets'][s]['ratio']), f2(r1['thresholds'][th]['sets'][s]['stays_over_tquarter_worst']),
                           f2(r2['excitatory_walk'][th][s]['ratio']), f2(r2['excitatory_walk'][th][s]['dobrushin_8'])]), 'r1, r2r3', None))

# silencing paragraph
fam = 'EL and ExR'
for d, label in (('male', 'male'), ('flywire', 'FlyWire'), ('banc', 'BANC')):
    r5 = J('revision', 'results', f'r5_silencing_{d}.json')['thresholds']['1']['silenced'][fam]
    rr = [z['ratio'] for z in r5['random_same_size']]
    need('sec8.tex', f'silencing {label} ratio', f2(r5['stats']['ratio']), 'r5_silencing')
    need('sec8.tex', f'silencing {label} random range', f'{min(rr):.2f} to {max(rr):.2f}', 'r5_silencing')
    need('sec8.tex', f'silencing {label} finite-time', f2(r5['stats']['stays_over_tquarter_worst']), 'r5_silencing')

# Table 6 rows are checked by reconstructing each table line from the source and comparing column by column
import re
t6 = tex['sec5_7.tex'][tex['sec5_7.tex'].index('label{tab:robust}'):]
lines = [l for l in t6.split('\n') if re.match(r'\s*(\(.\)[^&]*)?&\s*(EB|CX|MB|AL)\s*&', l)]
table = {}
blk = -1
for l in lines:
    if l.strip().startswith('('):
        blk += 1
    cells = [c.strip().replace('$^*$', '') for c in l.split('&')]
    table[(blk, cells[1])] = [c.replace('\\\\', '').strip() for c in cells[2:8]]
order = [('banc', '1'), ('banc', '5'), ('male', '1'), ('male', '5'), ('flywire', '1'), ('flywire', '5')]
for b, key in enumerate(('ratio', 'tq', 'xr', 'xd')):
    for s in ('EB', 'CX', 'MB', 'AL'):
        exp = []
        for d, th in order:
            r1 = J('revision', 'results', f'r1_finite_mixing_{d}.json')['thresholds'][th]['sets'][s]
            r2 = J('revision', 'results', f'r2r3_signed_{d}.json')['excitatory_walk'][th][s]
            v = {'ratio': r1['ratio'], 'tq': r1['stays_over_tquarter_worst'], 'xr': r2['ratio'], 'xd': r2['dobrushin_8']}[key]
            exp.append(f2(v))
        got = table.get((b, s))
        checks.append(('sec5_7.tex', f'Table 6 block {"abcd"[b]} {s}', ' '.join(exp), 'r1, r2r3', got == exp))
checks = [c for c in checks if c[4] is not None]
with open(OUT, 'w') as f:
    f.write('| File | Item | Expected string | Source | Found |\n|---|---|---|---|---|\n')
    for c in checks:
        f.write(f'| {c[0]} | {c[1]} | `{c[2]}` | {c[3]} | {"yes" if c[4] else "NO"} |\n')
bad = [c for c in checks if not c[4]]
print(len(checks) - len(bad), 'of', len(checks), 'found')
for c in bad:
    print('MISSING', c)
