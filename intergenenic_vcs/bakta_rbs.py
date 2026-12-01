# 01_bakta_rbs.py | Step 01 | 2026-11-17 | python3 stdlib only
# Purpose: Bakta/Prodigal RBS calls + quality flags, one row per CDS.
import json
JSON = '/mnt/user-data/uploads/daf91417-etec_wt_ragtag_corrected.fna.json'
OUT  = 'bakta_rbs_calls.tsv'          # in results/01_bakta_rbs/

cds = [f for f in json.load(open(JSON))['features'] if f['type'] == 'cds']
print('CDS in:', len(cds))
n = dict(motif=0, trunc=0, pseudo=0, intact=0)
with open(OUT, 'x') as o:             # 'x' = never overwrite
    o.write('locus\tcontig\tstart\tstop\tstrand\tstart_codon\tbakta_rbs_motif\thas_rbs\ttruncated\tpseudogene\tintact\n')
    for f in cds:
        m = f.get('rbs_motif'); has = 'yes' if m not in (None, '') else 'no'
        tr = f.get('truncated') or 'no'            # '5-prime','3-prime','both' or none
        ps = 'yes' if f.get('pseudogene') else 'no'
        intact = 'yes' if (tr == 'no' and ps == 'no') else 'no'   # flag only; nothing is dropped
        n['motif'] += has == 'yes'; n['trunc'] += tr != 'no'; n['pseudo'] += ps == 'yes'; n['intact'] += intact == 'yes'
        o.write('\t'.join(map(str, [f.get('locus') or f.get('id'), f['sequence'], f['start'], f['stop'], f['strand'],
                f.get('start_type'), m, has, tr, ps, intact])) + '\n')
print('rows out:', len(cds), n)
