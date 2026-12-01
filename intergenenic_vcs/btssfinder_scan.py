#!/usr/bin/env python
"""Step 22: bTSSfinder (v1.2016, E. coli models: sigma70/38/32/28/24) on the variant intergenic regions + discrimination control.
Question: does bTSSfinder call promoters at/near the 6 variant rows, and does it call more TSSs upstream of CDS
  starts than inside CDSs (per sigma class)?
Inputs : /tmp/step21/{bTSSfinder, Data/, lib/} (Step 21); Bakta JSON (genome + CDS);
         results/10_final_table/variant_regions_table.csv
Outputs: results/22_btssfinder_scan/{regions_input.fasta, regions_raw.out, control_raw.out, btss_calls.tsv,
         btss_positions.tsv, btss_control.tsv, btss_summary.txt}
Python 3, numpy, pandas. Step 22, 2026-11-22.
"""
import os, re, json, subprocess, shutil
import numpy as np, pandas as pd

BIN = "/tmp/step21/bTSSfinder"; SCR = "/tmp/step22"
JSON_IN = "/mnt/user-data/uploads/daf91417-etec_wt_ragtag_corrected.fna.json"
R = "/mnt/user-data/outputs/rbs/results"; OUT = f"{R}/22_btssfinder_scan"
PAD = 250                       # context added around each intergenic region (model needs ~200 nt upstream of a TSS)
XWIN = 300                      # bTSSfinder TSS search window (vendor default, set explicitly)
CLASSES = ["70", "38", "32", "28", "24"]
SEED = 22; N_SAMPLE = 500; CTRL_LEN = 500; ZONE = (251, 450)   # control zone, 1-based within each 500-nt sequence
PASS_RATIO = 1.5
os.makedirs(OUT, exist_ok=False); os.makedirs(SCR, exist_ok=False)
env = dict(os.environ, LD_LIBRARY_PATH="/tmp/step21/lib", bTSSfinder_Data="/tmp/step21/Data")

j = json.load(open(JSON_IN)); G = j["sequences"][0]["nt"].upper(); L = len(G)
COMP = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(COMP)[::-1]
freq = ",".join(f"{G.count(b) / L:.4f}" for b in "ACGT")
print("genome ACGT frequencies:", freq)

LINE = re.compile(r"sigma(\d+)\(([+-])\):\s+(\d+)\s+Score\s+([-\d.]+)\s+-35 \((\d+)\) (\w+) >>> (\w+) -10 \((\d+)\)")
def run(seqs, tag):
    """seqs: dict id -> sequence (sense orientation). Runs bTSSfinder -h 1, checks box sequences, returns calls."""
    fa = f"{SCR}/{tag}.fasta"
    with open(fa, "w") as f:
        for k, s in seqs.items():   # 60-nt lines: the binary reads at most 500 nt per line
            f.write(f">{k}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n")
    p = subprocess.run([BIN, "-i", fa, "-o", tag, "-h", "1", "-c", "5", "-t", "e", "-x", str(XWIN), "-n", freq],
                       cwd=SCR, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[:500]
    calls, cur, lens = [], None, {}
    for l in open(f"{SCR}/{tag}.out"):
        if l.startswith(">"): cur = l[1:].strip(); continue
        if "Length of Query sequence" in l: lens[cur] = int(l.split()[-1])
        m = LINE.search(l)
        if m:
            cls, st, tss, sc, p35, b35, b10, p10 = m.groups()
            s = seqs[cur]; p35, p10, tss = int(p35), int(p10), int(tss)
            # -35 position = box start; -10 position = box END (found in the failed run); boxes must match the sequence
            p10s = p10 - len(b10) + 1
            assert st == "+" and s[p35 - 1:p35 - 1 + len(b35)] == b35.upper() and s[p10s - 1:p10] == b10.upper(), l
            calls.append(dict(seq=cur, sigma=cls, tss=tss, score=float(sc), m35=p35, m10_start=p10s, box35=b35, box10=b10))
    assert lens == {k: len(v) for k, v in seqs.items()}, "binary read a different sequence length"
    print(f"{tag}: {len(seqs)} sequences, {len(calls)} calls, box check passed")
    return pd.DataFrame(calls), f"{SCR}/{tag}.out"

# ---- 1. variant regions: intergenic +- PAD, forward and reverse complement ----
T10 = pd.read_csv(f"{R}/10_final_table/variant_regions_table.csv")
slices, seqs = {}, {}
for pos, g in T10.groupby("position"):
    a, b = int(g["intergenic_start"].iloc[0]) - PAD, int(g["intergenic_end"].iloc[0]) + PAD
    slices[int(pos)] = (a, b); s = G[a - 1:b]
    seqs[f"pos{pos}plus"] = s; seqs[f"pos{pos}minus"] = rc(s)
C, raw = run(seqs, "regions")
shutil.move(f"{SCR}/regions.fasta", f"{OUT}/regions_input.fasta"); shutil.move(raw, f"{OUT}/regions_raw.out")
# query coordinates -> genome: + query k -> a+k-1 ; - query (reverse complement) k -> b-k+1
def g_of(seq_id, k):
    pos = int(re.match(r"pos(\d+)", seq_id)[1]); a, b = slices[pos]
    return a + k - 1 if seq_id.endswith("plus") else b - k + 1
C["position"] = C["seq"].str.extract(r"pos(\d+)")[0].astype(int)
C["strand"] = np.where(C["seq"].str.endswith("plus"), "+", "-")
C["tss_genome"] = [g_of(s, k) for s, k in zip(C["seq"], C["tss"])]
C["m35_genome"] = [g_of(s, k) for s, k in zip(C["seq"], C["m35"])]
C["span_lo"] = C[["tss_genome", "m35_genome"]].min(axis=1); C["span_hi"] = C[["tss_genome", "m35_genome"]].max(axis=1)
C.to_csv(f"{OUT}/btss_calls.tsv", sep="\t", index=False)

# ---- 2. per variant row and sigma class ----
rows = []
for _, r in T10.iterrows():
    pos, st, ig0, ig1 = int(r["position"]), r["strand"], int(r["intergenic_start"]), int(r["intergenic_end"])
    for cls in CLASSES:
        c = C[(C["position"] == pos) & (C["strand"] == st) & (C["sigma"] == cls) & C["tss_genome"].between(ig0, ig1)]
        d = [0 if lo <= pos <= hi else min(abs(lo - pos), abs(hi - pos)) for lo, hi in zip(c["span_lo"], c["span_hi"])]
        desc = "; ".join(f"TSS {t} span {lo}-{hi} score={s:.2f} dist={dd}"
                         for t, lo, hi, s, dd in zip(c["tss_genome"], c["span_lo"], c["span_hi"], c["score"], d)) or "none"
        rows.append(dict(position=pos, strand=st, sigma=cls, n_calls_in_intergenic=len(c),
                         covers_variant=bool(d and min(d) == 0), nearest_dist=min(d) if d else None, calls=desc))
P = pd.DataFrame(rows); assert len(P) == 6 * len(CLASSES)
P.to_csv(f"{OUT}/btss_positions.tsv", sep="\t", index=False)
print(P.drop(columns="calls").to_string(index=False))

# ---- 3. control: same-layout 500-nt sequences upstream vs inside CDS; count TSSs in zone 251-450 ----
rng = np.random.default_rng(SEED)
cds = [f for f in j["features"] if f["type"] == "cds" and f["stop"] - f["start"] + 1 >= 600
       and f["start"] > 500 and f["stop"] + 500 < L]
pick = rng.choice(len(cds), size=N_SAMPLE, replace=False)
ctrl = {}
for k in pick:
    f = cds[k]; a, b = f["start"], f["stop"]
    if f["strand"] == "+":   # upstream: start-450..start+49 ; internal: start+50..start+549
        up, inn = G[a - 1 - 450:a - 1 + 50], G[a - 1 + 50:a - 1 + 550]
    else:
        up, inn = rc(G[b - 50:b + 450]), rc(G[b - 550:b - 50])
    if set(up + inn) - set("ACGT"): continue
    assert len(up) == len(inn) == CTRL_LEN
    ctrl[f"up{k}"] = up; ctrl[f"in{k}"] = inn
K, raw = run(ctrl, "control"); shutil.move(raw, f"{OUT}/control_raw.out")
n_seg = sum(x.startswith("up") for x in ctrl)
K["set"] = np.where(K["seq"].str.startswith("up"), "upstream", "internal")
Kz = K[K["tss"].between(*ZONE)]
zone_kb = n_seg * (ZONE[1] - ZONE[0] + 1) / 1000
ctl = []
for cls in CLASSES:
    u = int(((Kz["sigma"] == cls) & (Kz["set"] == "upstream")).sum()); i = int(((Kz["sigma"] == cls) & (Kz["set"] == "internal")).sum())
    ctl.append(dict(sigma=cls, segments_per_set=n_seg, upstream_calls=u, internal_calls=i,
                    upstream_per_kb=round(u / zone_kb, 3), internal_per_kb=round(i / zone_kb, 3),
                    ratio=round(u / i, 2) if i else None, passes=bool(i and u / i >= PASS_RATIO)))
CT = pd.DataFrame(ctl); CT.to_csv(f"{OUT}/btss_control.tsv", sep="\t", index=False)
print(CT.to_string(index=False))

with open(f"{OUT}/btss_summary.txt", "w") as f:
    f.write(f"bTSSfinder v1.2016 (Promotech repo 56251ad9); -h 1 on forward and reverse complement; -c 5 -t e -x {XWIN} -n {freq}\n")
    f.write(f"regions: intergenic +- {PAD} nt; calls {len(C)}; control: {n_seg} CDS, zone {ZONE}, seed {SEED}\n\n")
    f.write(CT.to_string(index=False) + "\n\n" + P.to_string(index=False) + "\n")
print("done")
