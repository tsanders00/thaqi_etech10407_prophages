# 07_bactermfinder.py | Step 07 | 2026-11-17 | python3 stdlib; BacTermFinder run with /tmp/btf_env (py3.9, TF 2.8.0)
# Purpose: score 101-nt windows around the three positions and map them to genome coordinates.
import csv, os, shutil, subprocess, collections
BTF_SRC, BTF_PY = '/tmp/btf_src', '/tmp/btf_env/bin/python'
REG_DIR = '/mnt/user-data/outputs/rbs/results/06_regions'
WORK = '/tmp/btf_work'                      # scratch, deleted at the end
STEP, BATCH, WIN = 1, 10000, 101            # sliding step; iLearnPlus batch size; fixed window size
THRESHOLDS = (0.13, 0.30, 0.47)             # README: F2 / F1 / F0.5 maximising thresholds
MERGE_MIN_OVERLAP = 3                       # README merges windows overlapping >= 3 nt (bedtools -d -3)
OUT_WIN, OUT_INT, OUT_POS, OUT_TXT, OUT_LOG = ('bactermfinder_windows.tsv', 'bactermfinder_intervals.tsv',
    'bactermfinder_positions.tsv', 'bactermfinder_summary.txt', 'genome_scan.log')
rc = lambda x: x[::-1].translate(str.maketrans('ACGT', 'TGCA'))

# ---- run BacTermFinder in a scratch dir (it reads models/iLearnPlus from cwd and calls 'python' from PATH) ----
os.mkdir(WORK)
shutil.copy(f'{REG_DIR}/regions.fasta', f'{WORK}/regions.fasta'); shutil.copy(f'{BTF_SRC}/genome_scan.py', WORK)
os.symlink(f'{BTF_SRC}/iLearnPlus', f'{WORK}/iLearnPlus')
for f in os.listdir(BTF_SRC):
    if f.endswith('.h5'): os.symlink(f'{BTF_SRC}/{f}', f'{WORK}/{f}')
env = dict(os.environ, PATH='/tmp/btf_env/bin:' + os.environ['PATH'])
with open(OUT_LOG, 'x') as lg:
    subprocess.run([BTF_PY, 'genome_scan.py', 'regions.fasta', str(STEP), 'out', str(BATCH)], cwd=WORK, env=env, stdout=lg, stderr=subprocess.STDOUT, check=True)

# ---- read results; check window convention against the real sequences ----
region = {}; name = None
for l in open(f'{REG_DIR}/regions.fasta').read().split('\n'):
    if l.startswith('>'): name = l[1:]; region[name] = ''
    elif l: region[name] += l
key = {r['region_id']: r for r in csv.DictReader(open(f'{REG_DIR}/regions_key.tsv'), delimiter='\t')}
sw = list(csv.DictReader(open(f'{WORK}/out_regions.fasta_sliding_windows.csv')))
mean = list(csv.DictReader(open(f'{WORK}/outregions.fasta_mean.csv')))
print('sliding windows:', len(sw), '| scored windows:', len(mean))
assert len(sw) == len(mean) == len(region) * 2 * (len(next(iter(region.values()))) - WIN + 1) // STEP
sw_by = {(r['u_id'], r['seq_id'], r['start'], r['end'], r['strand']): r for r in sw}
rows = []
for m in mean:
    p = m['SampleName'].split('_'); u, strand, end, start = p[0], p[-1], p[-2], p[-3]; sid = '_'.join(p[1:-3])
    w = sw_by[(u, sid, start, end, strand)]                                  # KeyError = convention mismatch
    s, e = int(start), int(end); assert e - s == WIN
    plus = region[sid][s:e]; assert w['seq'] == (plus if strand == '+' else rc(plus)), m['SampleName']
    rs = int(key[sid]['region_start'])
    rows.append(dict(region=sid, strand=strand, s=s, e=e, g1=rs + s, g2=rs + e - 1, prob=float(m['probability_mean'])))
print('window sequences verified against regions.fasta:', len(rows))
with open(OUT_WIN, 'x') as o:
    o.write('region\tstrand\tgenome_start\tgenome_end\tprobability_mean\n')
    for r in rows: o.write('\t'.join(map(str, [r['region'], r['strand'], r['g1'], r['g2'], '%.4f' % r['prob']])) + '\n')

# ---- merge windows above each threshold (per region, strand) ----
def merge(ws):
    out = []
    for r in sorted(ws, key=lambda r: r['s']):
        if out and r['s'] <= out[-1]['e'] - MERGE_MIN_OVERLAP:
            c = out[-1]; c['e'] = max(c['e'], r['e']); c['ws'].append(r)
        else: out.append(dict(s=r['s'], e=r['e'], ws=[r]))
    return out
ints = []
for sid in region:
    for st in '+-':
        for t in THRESHOLDS:
            for c in merge([r for r in rows if r['region'] == sid and r['strand'] == st and r['prob'] >= t]):
                pk = max(c['ws'], key=lambda r: r['prob']); rs = int(key[sid]['region_start'])
                ints.append(dict(region=sid, strand=st, t=t, s=c['s'], e=c['e'], g1=rs + c['s'], g2=rs + c['e'] - 1, n=len(c['ws']),
                                 mean=sum(r['prob'] for r in c['ws']) / len(c['ws']), peak=pk['prob'], pk1=pk['g1'], pk2=pk['g2']))
with open(OUT_INT, 'x') as o:
    o.write('region\tstrand\tthreshold\tgenome_start\tgenome_end\tn_windows\tmean_prob\tpeak_prob\tpeak_window\n')
    for i in ints: o.write('\t'.join(map(str, [i['region'], i['strand'], i['t'], i['g1'], i['g2'], i['n'], '%.3f' % i['mean'], '%.3f' % i['peak'], '%d-%d' % (i['pk1'], i['pk2'])])) + '\n')

# ---- per position and strand ----
out = ['windows per region/strand: ' + str(dict(collections.Counter((r['region'], r['strand']) for r in rows)))]
with open(OUT_POS, 'x') as o:
    o.write('position\tstrand\tn_covering_windows\tmax_prob\tpeak_window\t' + '\t'.join('n_ge_%.2f' % t for t in THRESHOLDS) + '\tinterval_at_0.30\tdistance_to_nearest_interval_at_0.30\n')
    for sid, k in key.items():
        off = int(k['position_offset_0based'])
        for st in '+-':
            cov = [r for r in rows if r['region'] == sid and r['strand'] == st and r['s'] <= off < r['e']]
            pk = max(cov, key=lambda r: r['prob']); n_t = [sum(r['prob'] >= t for r in cov) for t in THRESHOLDS]
            near = [(0 if i['s'] <= off < i['e'] else min(abs(off - i['s']), abs(off - (i['e'] - 1))), i) for i in ints
                    if i['region'] == sid and i['strand'] == st and i['t'] == 0.30]
            d, i = min(near, key=lambda x: x[0]) if near else (None, None)
            hit = 'yes %d-%d' % (i['g1'], i['g2']) if near and d == 0 else 'no'
            o.write('\t'.join(map(str, [k['position'], st, len(cov), '%.3f' % pk['prob'], '%d-%d' % (pk['g1'], pk['g2'])] + n_t + [hit, d if near else 'none'])) + '\n')
            out.append('%s %s: %d covering windows | max %.3f | n>=%s: %s | interval@0.30: %s | nearest interval dist: %s' % (
                k['position'], st, len(cov), pk['prob'], list(THRESHOLDS), n_t, hit, d if near else 'none'))
out.append('region-wide windows >= thresholds %s: %s' % (list(THRESHOLDS), [sum(r['prob'] >= t for r in rows) for t in THRESHOLDS]))
out.append('merged intervals at 0.30 per region/strand: ' + str(dict(collections.Counter((i['region'], i['strand']) for i in ints if i['t'] == 0.30))))
open(OUT_TXT, 'x').write('\n'.join(out)); print('\n'.join(out))
shutil.rmtree(WORK)                          # delete scratch
