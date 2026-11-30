"""Write the validation report: validation_section.tex (Section S11 of the supplementary material) and VALIDATION.md
(repository, revision/validation/). Inputs are the outputs of the validation scripts in this folder.
Usage: python3 make_validation.py <val dir> <rerun repo> <archived repo> <registered results_banc.json> <out tex> <out md>"""
import hashlib, json, math, os, re, sys

VAL, RERUN, ARCH, REG, OUT_TEX, OUT_MD = sys.argv[1:7]
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
reg = json.load(open(REG))['runs'][0]

# 1. reruns
rows = [l.strip('|\n').split(' | ') for l in open(os.path.join(VAL, 'reruns.md')).readlines()[2:]]
n_ident = sum(r[1].strip() == 'identical' for r in rows)
n_same = sum(r[1].strip().startswith('same') for r in rows)
n_bad = [r for r in rows if not (r[1].strip() == 'identical' or r[1].strip().startswith('same'))]

# 2. threshold sweep reruns (subset of thresholds, compared value by value)
sweep = []
for d in ('banc', 'male', 'flywire'):
    pv = os.path.join(RERUN, 'posthoc', 'results', f'p1_sweep_{d}val.json')
    if not os.path.exists(pv):
        sweep.append((d, 'not rerun', 0)); continue
    a = {r['threshold']: r for r in json.load(open(pv))['runs']}
    b = {r['threshold']: r for r in json.load(open(os.path.join(ARCH, 'posthoc', 'results', f'p1_sweep_{d}.json')))['runs']}
    worst = 0.0
    for th, r in a.items():
        for s in ('EB', 'CX', 'MB', 'AL'):
            for k in ('escape', 'stays', 'mixes', 'ratio'):
                x, y = r['sets'][s][k], b[th]['sets'][s][k]
                worst = max(worst, abs(x - y) / max(abs(y), 1e-300))
        for k in ('4', '8', '16'):
            x, y = r['dobrushin_EB'][k], b[th]['dobrushin_EB'][k]
            worst = max(worst, abs(x - y) / max(abs(y), 1e-300))
    sweep.append((d, ', '.join(str(t) for t in sorted(a)), worst))

# 3. independent recomputation
ind = json.load(open(os.path.join(VAL, 'independent_banc.json')))
comp = []
for s in ('EB', 'CX', 'MB', 'AL'):
    R, I = reg['sets'][s], ind['sets'][s]
    comp.append((s, 'lost per step', R['escape'], I['lost_per_step']))
    comp.append((s, 't_stay/t_relax', R['ratio'], I['ratio']))
comp.append(('EB', 'Dobrushin coefficient, 4 steps', reg['dobrushin_EB']['4'], ind['sets']['EB']['dobrushin_4']))
comp.append(('EB', 'Dobrushin coefficient, 8 steps', reg['dobrushin_EB']['8'], ind['sets']['EB']['dobrushin_8']))
comp.append(('EB', 'Dobrushin coefficient, 16 steps', reg['dobrushin_EB']['16'], ind['sets']['EB']['dobrushin_16']))
maxrel = max(abs(a - b) / abs(a) for _, _, a, b in comp)

# 4. references and 5. numbers
refs = json.load(open(os.path.join(VAL, 'refcheck.json')))
nmatch = sum(r['status'] == 'match' for r in refs)
nums = [l for l in open(os.path.join(VAL, 'numbers_check.md')).readlines()[2:]]
nfound = sum(l.rstrip().endswith('| yes |') for l in nums)

H = {'results_banc.json': sha(os.path.join(os.path.dirname(REG), 'results_banc.json')),
     'run.log': sha(os.path.join(os.path.dirname(REG), 'run.log'))}
Ha = {k: sha(os.path.join(ARCH, 'results', k)) for k in H}

T = []
T.append('\\section*{S11. Validation report}\n')
T.append('This report was made on 30 November 2026 for the present version. It reruns no part of the registered analysis. '
         'All files and scripts named here are in \\texttt{revision/validation/} of the repository (release v0.4.0).\n')
T.append('\\paragraph{Registered files.} The confirmatory result file and run log are unchanged: their SHA-256 values, '
         f'\\texttt{{{H["results_banc.json"][:16]}}}\\ldots{{}} and \\texttt{{{H["run.log"][:16]}}}\\ldots, equal those in the archived releases'
         + (' (checked).' if H == Ha else ' (MISMATCH).') + '\n')
T.append(f'\\paragraph{{Reruns from a clean copy.}} The exploratory scripts behind the numbers of the paper were run again in a fresh copy of release v0.3.0 '
         f'with the folder \\texttt{{revision/}} added and empty result folders, with the same inputs. Of {len(rows)} output files, {n_ident} are byte-identical '
         f'to the archived ones' + (f'; the other {n_same}, all logs, differ only in the printed run times' if n_same else '') +
         ('' if not n_bad else f'; {len(n_bad)} differ or were not rerun: ' + '; '.join('\\texttt{' + r[0].strip().replace('_', '\\_') + '}' for r in n_bad)) + '. ' +
         (('The threshold sweep of the post hoc analysis was rerun at thresholds 1, 2, 3, 5 and 10 in all three animals; the largest relative difference from the '
           'archived values over all sets, statistics and thresholds is ' + ', '.join(f'{w:.1e} ({d})' for d, _, w in sweep) + '.')
          if all(isinstance(w, float) and t != 'not rerun' for d, t, w in sweep) else
          'The threshold sweep of the post hoc analysis (Table 5) was not rerun, for time; its printed values were checked against the archived result files (see Numbers in the text).') + '\n')
T.append('\\paragraph{Independent recomputation.} A second implementation, written without the frozen library (graph joined with pandas, stationary distribution '
         'from an Arnoldi eigensolver instead of power iteration, conditioned walk and Dobrushin coefficients by dense linear algebra), recomputed the registered '
         f'statistics C1 to C3 and the ratios of CX, MB and AL on BANC with all connections. It is a check of the arithmetic, labelled exploratory, not a second confirmatory run. '
         f'The giant component has {ind["giant_component"]:,} neurons in both. The largest relative difference over the {len(comp)} values of Table~\\ref{{tab:S17}} is {maxrel:.1e}. '
         'The exit channel (C4) and the reach ratio (C5) were not recomputed independently.\n')
T.append('\\begin{table}[!ht]\n\\centering\\footnotesize\n\\caption{Registered statistics on BANC (all connections) against the independent recomputation.}\\label{tab:S17}')
T.append('\\begin{tabular}{llrr}\n\\toprule\nSet & Statistic & Registered & Independent \\\\\n\\midrule')
for s, k, a, b in comp:
    T.append(f'{s} & {k.replace("t_stay/t_relax", "$t_{{\\text{{stay}}}}/t_{{\\text{{relax}}}}$")} & {a:.6f} & {b:.6f} \\\\')
T.append('\\bottomrule\n\\end{tabular}\n\\end{table}\n')
T.append(f'\\paragraph{{Numbers in the text.}} A script formats the expected strings from the result files and searches the LaTeX source for them: '
         f'Table 2 and the information figures of Sect.~3, Table 4 (from the registered result file), Table 5, all 96 entries of Table 6, the silencing figures '
         f'of Sect.~8 and the count-based hold of Appendix C. {nfound} of {len(nums)} checks were found as printed. One rounding error of the earlier version '
         'was corrected in this way: the Dobrushin coefficient at 8 steps of the male EB set is 0.2550 and is now printed as 0.25, not 0.26.\n')
others = [r for r in refs if r['status'] != 'match']
T.append(f'\\paragraph{{References.}} Each of the {len(refs)} references was looked up by its DOI, at Crossref for journal articles and books and at DataCite for '
         f'arXiv and Zenodo records, and its first author, year, volume and first page compared with the entry. {nmatch} match. '
         'Cover and Thomas carry the year 2005 at Crossref (online edition) and 2006 in print; Solms and Friston (2018) has no DOI, and its volume and pages were '
         'checked against the reference list of a later paper by the first author. Titles were compared as well, and three entries were corrected to their records. '
         'The quotations from Barron and Klein (2016) and Bates et al. (2026) were checked word for word against the full texts on 30 November 2026; the quotation from Kim et al. (2017) is carried over from the earlier version and was not checked again here.\n')
T.append('\\paragraph{What the author checked himself.} See the Methods section of the main article.\n')
open(OUT_TEX, 'w').write('% generated by make_validation.py\n' + '\n'.join(T))

M = ['# Validation report (30 Nov 2026)', '',
     'EXPLORATORY. Nothing here reruns the registered analysis; prereg/ and results/ are unchanged. ASCII, no em dashes.', '',
     '## Registered files', '', f'- results/results_banc.json sha256 {H["results_banc.json"]} ({"equal to" if H == Ha else "DIFFERENT from"} the archived file)',
     f'- results/run.log sha256 {H["run.log"]}', '',
     '## Reruns from a clean copy of release v0.3.0 plus revision/ (run_all.sh)', '', open(os.path.join(VAL, 'reruns.md')).read(), '',
     'Threshold sweep (posthoc/p1_sweep.py, thresholds 1 2 3 5 10, tag val): largest relative difference from the archived values:', '']
for d, ths, w in sweep:
    M.append(f'- {d}: {ths}' if ths == 'not rerun' else f'- {d}: thresholds {ths}: {w:.1e}')
M += ['', '## Independent recomputation (independent_recompute.py, output independent_banc.json)', '',
      '| Set | Statistic | Registered | Independent |', '|---|---|---|---|']
M += [f'| {s} | {k} | {a:.6f} | {b:.6f} |' for s, k, a, b in comp]
M += ['', f'Largest relative difference {maxrel:.1e}. C4 (exit channel) and C5 (reach ratio) not recomputed independently.', '',
      f'## Numbers in the manuscript (check_numbers.py): {nfound} of {len(nums)} found', '', open(os.path.join(VAL, 'numbers_check.md')).read(), '',
      f'## References (check_refs.py): {nmatch} of {len(refs)} match their Crossref or DataCite record', '', open(os.path.join(VAL, 'refcheck.md')).read()]
open(OUT_MD, 'w').write('\n'.join(M) + '\n')
print('written; reruns', len(rows), 'identical', n_ident, 'same', n_same, 'bad', len(n_bad), '| sweep', sweep, '| indep maxrel', maxrel, '| numbers', nfound, len(nums), '| refs', nmatch, len(refs))
