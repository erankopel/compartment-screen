"""Compare the outputs of the validation reruns (clean copy) with the archived outputs. Byte-identical files are
reported as such; JSON files that differ are compared value by value with run-time fields ignored and floats
compared to a relative tolerance of 1e-9. Usage: python3 compare_reruns.py <rerun repo> <archived repo> <out.md> <rel paths...>"""
import hashlib, json, math, os, sys

RERUN, ARCH, OUT = sys.argv[1:4]
paths = sys.argv[4:]
TIMING = {'wall_s', 'seconds', 'elapsed', 'elapsed_s', 'time_s', 'runtime_s', 't_seconds'}
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()


def diff(a, b, path=''):
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in set(a) | set(b):
            if k in TIMING:
                continue
            if k not in a or k not in b:
                out.append(f'{path}/{k}: missing on one side')
            else:
                out += diff(a[k], b[k], f'{path}/{k}')
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f'{path}: lengths {len(a)} and {len(b)}')
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                out += diff(x, y, f'{path}[{i}]')
    elif isinstance(a, float) or isinstance(b, float):
        try:
            if not (math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-12) or (math.isnan(float(a)) and math.isnan(float(b)))):
                out.append(f'{path}: {a} vs {b}')
        except (TypeError, ValueError):
            out.append(f'{path}: {a} vs {b}')
    elif a != b:
        out.append(f'{path}: {a!r} vs {b!r}')
    return out


rows = []
for rel in paths:
    r, a = os.path.join(RERUN, rel), os.path.join(ARCH, rel)
    if not os.path.exists(r):
        rows.append((rel, 'not rerun', '', '')); continue
    if not os.path.exists(a):
        rows.append((rel, 'no archived file', sha(r)[:16], '')); continue
    if sha(r) == sha(a):
        rows.append((rel, 'identical', sha(r)[:16], sha(a)[:16])); continue
    if rel.endswith('.json'):
        d = diff(json.load(open(r)), json.load(open(a)))
        rows.append((rel, 'same values (run-time fields aside)' if not d else 'DIFFERENT: ' + '; '.join(d[:3]), sha(r)[:16], sha(a)[:16]))
    else:
        import re
        norm = lambda p: re.sub(r'\bin \d+(\.\d+)? ?s\b', 'in X s', open(p).read())
        same = norm(r) == norm(a)
        rows.append((rel, 'same text apart from run times' if same else 'differs (text)', sha(r)[:16], sha(a)[:16]))
with open(OUT, 'w') as f:
    f.write('| Output | Result | sha256 rerun (16) | sha256 archived (16) |\n|---|---|---|---|\n')
    for row in rows:
        f.write('| ' + ' | '.join(row) + ' |\n')
for row in rows:
    print(row[0], '|', row[1])
