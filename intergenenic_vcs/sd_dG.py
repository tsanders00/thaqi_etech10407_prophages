# 02_sd_dG.py | Step 02 | 2026-11-17 | python3 stdlib + ViennaRNA 2.8.0 (import RNA)
# Purpose: SD presence by anti-SD:mRNA duplex free energy, with dinucleotide-shuffle null.
import json, random, collections
import RNA

JSON = '/mnt/user-data/uploads/daf91417-etec_wt_ragtag_corrected.fna.json'
OUT_TSV, OUT_TXT = 'sd_dG.tsv', 'sd_dG_summary.txt'     # in results/02_sd_dG/
UP_WINDOW     = 20      # nt upstream of start codon folded against the anti-SD
ANTI_SD_LEN   = 9       # 3' nt of 16S used (core pairing region; excludes the GAUC flank)
N_SHUF        = 20      # dinucleotide-shuffled null windows per CDS
NULL_QUANTILE = 0.05    # call = dG at or below this quantile of the null
SEED          = 1
rng = random.Random(SEED)

rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
d = json.load(open(JSON)); F = d['features']
seqs = {s['id']: s['nt'].upper() for s in d['sequences']}

# anti-SD from this genome's own 16S (all copies must agree); 5'->3' as RNA
tails = {f['nt'].upper()[-ANTI_SD_LEN:] for f in F if f['type'] == 'rRNA' and '16S' in (f.get('product') or '')}
assert len(tails) == 1, tails
ANTI = tails.pop().replace('T', 'U'); print('anti-SD (5->3):', ANTI)

def upstream(f):                       # strand-aware, 5'->3' on the mRNA sense strand
    s = seqs[f['sequence']]
    if f['strand'] == '+': a = f['start'] - 1; return s[max(0, a - UP_WINDOW):a]
    return rc(s[f['stop']:f['stop'] + UP_WINDOW])

def duplex(win):
    # duplexfold(s1, s2): s1 5'->3' pairs antiparallel with s2 5'->3'.
    # d.i = 3'-most duplex index in s1; d.j = 5'-most duplex index in s2 (1-based).
    x = RNA.duplexfold(ANTI, win); st = x.structure
    l1 = st.index('&'); l2 = len(st) - l1 - 1
    a = x.i - l1 + 1                   # 5'-most paired index in anti-SD
    m5, m3 = x.j, x.j + l2 - 1         # paired span on mRNA (1-based)
    return x.energy, st, m5, m3, a

def dinuc_shuffle(seq):
    # Altschul-Erickson: random Eulerian walk keeps every dinucleotide count and the first/last base.
    edges = collections.defaultdict(list)
    for p, q in zip(seq, seq[1:]): edges[p].append(q)
    last = seq[-1]
    while True:                        # pick one 'last edge' per vertex; they must lead to the final base
        le = {v: rng.choice(e) for v, e in edges.items() if v != last}
        ok = True
        for v in le:
            seen, u = set(), v
            while u != last:
                if u in seen or u not in le: ok = False; break
                seen.add(u); u = le[u]
            if not ok: break
        if ok: break
    lists = {}
    for v, e in edges.items():
        e = list(e)
        if v != last: e.remove(le[v])
        rng.shuffle(e)
        if v != last: e.append(le[v])
        lists[v] = e
    out, cur = [seq[0]], seq[0]
    for _ in range(len(seq) - 1):
        cur = lists[cur].pop(0); out.append(cur)
    return ''.join(out)

# ---- self-tests: abort if the tools do not behave as assumed ----
t = 'ACGTTGCAAGGAGGTTTACGAT'; s = dinuc_shuffle(t)
dn = lambda x: collections.Counter(zip(x, x[1:]))
assert dn(s) == dn(t) and s[0] == t[0] and s[-1] == t[-1], 'shuffle broke dinucleotide counts'
test = 'CCAAGAGGAGGUAAAAAAAAU'; e, st, m5, m3, a = duplex(test)
core = test.index('AGGAGG') + 1       # 1-based start of the embedded SD
assert e < 0 and m5 <= core + 5 and m3 >= core, ('duplex position check failed', e, st, m5, m3)
print('self-tests passed; example dG %.2f, mRNA span %d-%d' % (e, m5, m3))

# ---- observed + null ----
cds = [f for f in F if f['type'] == 'cds']; print('CDS:', len(cds))
rows, null = [], []
for f in cds:
    up = upstream(f); w = up.replace('T', 'U')
    e, st, m5, m3, a = duplex(w)
    for _ in range(N_SHUF):
        null.append(duplex(dinuc_shuffle(up).replace('T', 'U'))[0])
    L = len(w)
    tr = f.get('truncated') or 'no'; ps = 'yes' if f.get('pseudogene') else 'no'
    rows.append(dict(locus=f.get('locus') or f.get('id'), strand=f['strand'], sc=f.get('start_type'), dG=e, st=st,
                     m5=m5, m3=m3, spacer=L - m3, aligned=L - (m3 + a - 1), bakta=f.get('rbs_motif'),
                     tr=tr, ps=ps, intact='yes' if tr == 'no' and ps == 'no' else 'no', up=up))
null.sort(); CUT = null[int(NULL_QUANTILE * len(null))]
print('null windows:', len(null), '| dG cutoff (5th pct of null): %.2f' % CUT)

with open(OUT_TSV, 'x') as o:
    o.write('locus\tstrand\tstart_codon\tdG\tduplex\tmrna_start\tmrna_end\tspacer_raw\tspacing_aligned\tsd_call\tbakta_rbs_motif\ttruncated\tpseudogene\tintact\tupstream\n')
    for r in rows:
        r['call'] = r['dG'] <= CUT
        o.write('\t'.join(map(str, [r['locus'], r['strand'], r['sc'], '%.2f' % r['dG'], r['st'], r['m5'], r['m3'], r['spacer'],
                r['aligned'], 'yes' if r['call'] else 'no', r['bakta'], r['tr'], r['ps'], r['intact'], r['up']])) + '\n')

# ---- summary: all CDS and intact CDS ----
out = ['null dG cutoff %.2f (n_null=%d, seed=%d)' % (CUT, len(null), SEED), 'anti-SD ' + ANTI]
for name, sub in (('ALL', rows), ('INTACT', [r for r in rows if r['intact'] == 'yes'])):
    c = [r for r in sub if r['call']]
    out.append('%s: n=%d, SD called=%d (%.1f%%; null expectation 5%%)' % (name, len(sub), len(c), 100 * len(c) / len(sub)))
    out.append('  aligned spacing of called: ' + str(sorted(collections.Counter(r['aligned'] for r in c).items())))
    hb = lambda r: r['bakta'] not in (None, '')
    out.append('  vs Bakta motif (called/yes, called/no, notcalled/yes, notcalled/no): %d %d %d %d' % (
        sum(r['call'] and hb(r) for r in sub), sum(r['call'] and not hb(r) for r in sub),
        sum((not r['call']) and hb(r) for r in sub), sum((not r['call']) and not hb(r) for r in sub)))
open(OUT_TXT, 'x').write('\n'.join(out)); print('\n'.join(out))
