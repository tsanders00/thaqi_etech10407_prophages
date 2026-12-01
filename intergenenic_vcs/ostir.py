# 03_ostir.py | Step 03 | 2026-11-17 | python3 stdlib; OSTIR (version printed) in /tmp/ostir_venv
# Purpose: score each annotated start codon with OSTIR and compare to Step 02 and Bakta.
import json, csv, subprocess, collections, statistics
from concurrent.futures import ProcessPoolExecutor
from ostir import run_ostir            # run with /tmp/ostir_venv/bin/python -I

JSON    = '/mnt/user-data/uploads/daf91417-etec_wt_ragtag_corrected.fna.json'
STEP02  = '/mnt/user-data/outputs/rbs/results/02_sd_dG/sd_dG.tsv'
PIP = '/tmp/ostir_venv/bin/pip'
UP, DOWN    = 35, 35          # nt upstream of start codon / nt from start codon onward
ANTI_SD_LEN = 9               # 3' nt of 16S (same as Step 02)
THREADS     = 4
IN_CSV, RAW, OUT_TSV, OUT_TXT = 'ostir_input.csv', 'ostir_raw.csv', 'ostir_vs_others.tsv', 'ostir_summary.txt'

rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
for p in ('ostir', 'viennarna'):
    print(*[l for l in subprocess.run([PIP, 'show', p], capture_output=True, text=True).stdout.splitlines()
            if l.startswith(('Name', 'Version'))])

d = json.load(open(JSON)); F = d['features']
seqs = {s['id']: s['nt'].upper() for s in d['sequences']}
tails = {f['nt'].upper()[-ANTI_SD_LEN:] for f in F if f['type'] == 'rRNA' and '16S' in (f.get('product') or '')}
assert len(tails) == 1; ANTI = tails.pop(); print('anti-SD (DNA):', ANTI)

# ---- build OSTIR input: strand-aware window, start codon position forced via start=end ----
cds = [f for f in F if f['type'] == 'cds']; ids = set(); start_codon = {}; jobs = []
with open(IN_CSV, 'x', newline='') as o:
    w = csv.writer(o); w.writerow(['id', 'seq', 'start', 'end'])
    for f in cds:
        s = seqs[f['sequence']]; L = len(s)
        if f['strand'] == '+':
            a = f['start'] - 1; lo, hi = max(0, a - UP), min(L, a + DOWN); seg = s[lo:hi]; sp = a - lo + 1
        else:
            b = f['stop']; lo, hi = max(0, b - DOWN), min(L, b + UP); seg = rc(s[lo:hi]); sp = hi - b + 1
        assert seg[sp - 1:sp + 2] == f['nt'][:3].upper(), f.get('locus')   # start codon sits where we say
        loc = f.get('locus') or f.get('id'); assert loc not in ids; ids.add(loc)
        start_codon[loc] = f.get('start_type'); w.writerow([loc, seg, sp, sp]); jobs.append((loc, seg, sp))
print('input rows:', len(cds))

# ---- run OSTIR (anti-SD given explicitly) ----
# same call as the CLI, via the Python API (the CLI needs the ViennaRNA binaries, which are not installed here)
def _one(j): return run_ostir(j[1], start=j[2], end=j[2], name=j[0], aSD=ANTI, threads=1)
with ProcessPoolExecutor(THREADS) as ex: raw = [r for res in ex.map(_one, jobs, chunksize=50) for r in res]
with open(RAW, 'x', newline='') as o:      # keep the raw OSTIR output on disk
    w = csv.DictWriter(o, fieldnames=list(raw[0].keys())); w.writeheader(); w.writerows(raw)
raw = [{k: str(v) for k, v in r.items()} for r in raw]   # downstream code expects strings like the CSV
need = ['name', 'start_codon', 'expression', 'RBS_distance_bp', 'dG_total', 'dG_rRNA:mRNA']
assert all(k in raw[0] for k in need), list(raw[0].keys())   # abort if column names differ
best = {}                                                     # one row per CDS (best expression)
for r in raw:
    if r['name'] not in best or float(r['expression']) > float(best[r['name']]['expression']): best[r['name']] = r
print('OSTIR rows:', len(raw), '| CDS with result:', len(best), '| without:', len(cds) - len(best))
print('missing by start codon:', dict(collections.Counter(start_codon[l] for l in ids if l not in best)))

# ---- merge with Step 02 ----
s2 = {r['locus']: r for r in csv.DictReader(open(STEP02), delimiter='\t')}
F_call = sum(r['sd_call'] == 'yes' for r in s2.values()) / len(s2)   # Step 02 call rate -> same fraction for OSTIR
res = [(l, float(best[l]['dG_rRNA:mRNA'])) for l in best]
srt = sorted(v for _, v in res); CUT = srt[int(F_call * len(srt))]
rows = []
for l, g in res:
    b, r2 = best[l], s2[l]
    rows.append(dict(locus=l, sc=start_codon[l], o_dG=g, o_dist=b['RBS_distance_bp'], o_expr=b['expression'], o_tot=b['dG_total'],
                     o_top=g <= CUT, s2_dG=float(r2['dG']), s2_call=r2['sd_call'] == 'yes', s2_sp=r2['spacing_aligned'],
                     bakta=r2['bakta_rbs_motif'], intact=r2['intact']))
with open(OUT_TSV, 'x') as o:
    o.write('locus\tstart_codon\tostir_dG_rRNA_mRNA\tostir_RBS_distance_bp\tostir_expression\tostir_dG_total\tostir_top\tstep02_dG\tstep02_call\tstep02_spacing_aligned\tbakta_rbs_motif\tintact\n')
    for r in rows:
        o.write('\t'.join(map(str, [r['locus'], r['sc'], r['o_dG'], r['o_dist'], r['o_expr'], r['o_tot'], 'yes' if r['o_top'] else 'no',
                r['s2_dG'], 'yes' if r['s2_call'] else 'no', r['s2_sp'], r['bakta'], r['intact']])) + '\n')

def ranks(v):                                                 # average ranks for ties
    od = sorted(range(len(v)), key=lambda i: v[i]); rk = [0] * len(v); i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[od[j + 1]] == v[od[i]]: j += 1
        for k in range(i, j + 1): rk[od[k]] = (i + j) / 2 + 1
        i = j + 1
    return rk
def spearman(x, y):
    a, b = ranks(x), ranks(y); n = len(x); ma, mb = sum(a) / n, sum(b) / n
    return sum((p - ma) * (q - mb) for p, q in zip(a, b)) / (sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b)) ** .5

out = ['OSTIR dG_rRNA:mRNA top cutoff %.2f (top %.1f%% = Step 02 call rate)' % (CUT, 100 * F_call)]
for name, sub in (('ALL', rows), ('INTACT', [r for r in rows if r['intact'] == 'yes'])):
    t = [r for r in sub if r['o_top']]; hb = lambda r: r['bakta'] not in ('None', '')
    out.append('%s: n=%d | Spearman(OSTIR dG, Step02 dG)=%.3f' % (name, len(sub), spearman([r['o_dG'] for r in sub], [r['s2_dG'] for r in sub])))
    out.append('  OSTIR top vs Step02 call (both, ostir only, step02 only, neither): %d %d %d %d' % (
        sum(r['o_top'] and r['s2_call'] for r in sub), sum(r['o_top'] and not r['s2_call'] for r in sub),
        sum(r['s2_call'] and not r['o_top'] for r in sub), sum(not r['o_top'] and not r['s2_call'] for r in sub)))
    out.append('  median OSTIR dG: Bakta motif yes %.2f | no %.2f' % (statistics.median(r['o_dG'] for r in sub if hb(r)),
                                                                   statistics.median(r['o_dG'] for r in sub if not hb(r))))
    out.append('  OSTIR RBS_distance_bp of top set: ' + str(sorted(collections.Counter(int(float(r['o_dist'])) for r in t).items())))
open(OUT_TXT, 'x').write('\n'.join(out)); print('\n'.join(out))
