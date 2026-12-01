#!/usr/bin/env python
# Step 13: place Promotech RF-HOT window scores relative to the 3 variants (both strands, full intergenic region)
# Inputs : results/12_promotech/sequences_predictions.csv; results/06_regions/regions.fasta; results/10_final_table/variant_regions_table.csv
# Outputs: results/13_promotech_placement/{promotech_intervals.tsv, promotech_positions.tsv, promotech_summary.txt}
# Packages: pandas (version printed). Date: 2026-11-18
import os, re
import pandas as pd

R = "/mnt/user-data/outputs/rbs/results"
OUT = f"{R}/13_promotech_placement"
THRESHOLDS = (0.5, 0.6, 0.7)      # 0.5 = Promotech default; 0.6/0.7 = sensitivity
MAIN = 0.5
FLANK, WIN = 500, 40
os.makedirs(OUT, exist_ok=True)
revcomp = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

# ---- load predictions; ID = region|strand|genome_start|genome_end (plus coordinates, 1-based) ----
p = pd.read_csv(f"{R}/12_promotech/sequences_predictions.csv", sep="\t")
p[["region", "strand", "gs", "ge"]] = p.CHROM.str.split("|", expand=True)
p[["gs", "ge"]] = p[["gs", "ge"]].astype(int)
assert len(p) == 5772 and p.PRED.between(0, 1).all(), (len(p), p.PRED.min(), p.PRED.max())
print("windows:", len(p), "| pandas", pd.__version__)

# ---- coordinate check: every window sequence must equal the region slice (rc for '-') ----
regs, name = {}, None
for line in open(f"{R}/06_regions/regions.fasta"):
    line = line.strip()
    if line.startswith(">"): name = line[1:].split()[0]; regs[name] = []
    elif name: regs[name].append(line.upper())
regs = {k: "".join(v) for k, v in regs.items()}
bad = 0
for r in p.itertuples():
    pos = int(re.search(r"(\d+)$", r.region).group(1)); lo = pos - FLANK
    sl = regs[r.region][r.gs - lo: r.gs - lo + WIN]
    bad += (r.SEQ != (sl if r.strand == "+" else revcomp(sl))) or (r.ge - r.gs + 1 != WIN)
assert bad == 0, f"{bad} windows do not match regions.fasta"
print("coordinate check: all windows match regions.fasta")

# ---- merge overlapping/adjacent windows >= threshold into intervals ----
iv = []
for thr in THRESHOLDS:
    for (rg, st), g in p[p.PRED >= thr].groupby(["region", "strand"]):
        g = g.sort_values("gs"); cur = None
        for w in g.itertuples():
            if cur and w.gs <= cur["end"] + 1:
                cur["end"] = max(cur["end"], w.ge); cur["n"] += 1
                if w.PRED > cur["peak"]: cur["peak"], cur["peak_win"] = w.PRED, f"{w.gs}-{w.ge}"
            else:
                if cur: iv.append(cur)
                cur = dict(region=rg, strand=st, thr=thr, start=w.gs, end=w.ge, n=1, peak=w.PRED, peak_win=f"{w.gs}-{w.ge}")
        if cur: iv.append(cur)
I = pd.DataFrame(iv); I.to_csv(f"{OUT}/promotech_intervals.tsv", sep="\t", index=False)
print("intervals per threshold:", I.groupby("thr").size().to_dict(), "| windows >= thr:", {t: int((p.PRED >= t).sum()) for t in THRESHOLDS})

# ---- per variant x strand summary (intergenic bounds from Step 10) ----
T = pd.read_csv(f"{R}/10_final_table/variant_regions_table.csv")
rows = []
for pos in sorted(T.position.unique()):
    ig = T[T.position == pos].iloc[0]; ig_s, ig_e = int(ig.intergenic_start), int(ig.intergenic_end)
    for st in "+-":
        g = p[(p.region == f"pos{pos}") & (p.strand == st)]
        cov = g[(g["gs"] <= pos) & (g["ge"] >= pos)]
        s = I[(I.region == f"pos{pos}") & (I.strand == st) & (I.thr == MAIN)]
        dist = [0 if a <= pos <= b else min(abs(a - pos), abs(b - pos)) for a, b in zip(s.start, s.end)]
        near = s.iloc[min(range(len(dist)), key=dist.__getitem__)] if len(dist) else None
        inig = s[(s.end >= ig_s) & (s.start <= ig_e)]
        rows.append(dict(position=pos, strand=st, intergenic=f"{ig_s}-{ig_e}", region_max=round(g.PRED.max(), 3),
                         max_covering_variant=round(cov.PRED.max(), 3), n_windows_ge_0_5=int((g.PRED >= MAIN).sum()),
                         n_windows_ge_0_6=int((g.PRED >= 0.6).sum()), n_windows_ge_0_7=int((g.PRED >= 0.7).sum()),
                         nearest_interval=None if near is None else f"{near.start}-{near.end} (peak {near.peak:.3f})",
                         nearest_dist=None if near is None else min(dist),
                         intervals_in_intergenic="; ".join(f"{r.start}-{r.end} (peak {r.peak:.3f})" for r in inig.itertuples()) or "none"))
P = pd.DataFrame(rows); P.to_csv(f"{OUT}/promotech_positions.tsv", sep="\t", index=False)
with open(f"{OUT}/promotech_summary.txt", "w") as f:
    f.write(f"pandas {pd.__version__}; Promotech RF-HOT (Step 12); main threshold {MAIN}\n")
    f.write(f"windows={len(p)}; >=0.5:{int((p.PRED>=0.5).sum())} >=0.6:{int((p.PRED>=0.6).sum())} >=0.7:{int((p.PRED>=0.7).sum())}\n")
    f.write(P.to_string(index=False) + "\n")
print(open(f"{OUT}/promotech_summary.txt").read())
