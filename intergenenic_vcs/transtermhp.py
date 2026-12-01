#!/usr/bin/env python
"""Step 15: TransTermHP intrinsic terminators near the three variants.
Question: does an independent intrinsic-terminator predictor call a terminator in the
  intergenic region of each variant/strand, and does it agree with BacTermFinder (Step 07)?
Inputs : Bakta JSON (genome sequence + gene coordinates)
         results/10_final_table/variant_regions_table.csv (intergenic bounds per row)
         results/07_bactermfinder/bactermfinder_intervals.tsv (Step 07 intervals)
Outputs: results/15_transtermhp/{genes.coords, transterm_raw.tt, transterm_all.tsv,
         transterm_positions.tsv, transterm_summary.txt}
Scratch: /tmp/step15/genome.fna (deleted at end)
Software: TransTermHP 2.09 (bioconda, env /tmp/step15/env); Python 3, pandas
Date: 2026-11-19
"""
import os, re, glob, json, subprocess
import pandas as pd

# ---- parameters (all explicit) ----
JSON_IN = "/mnt/user-data/uploads/daf91417-etec_wt_ragtag_corrected.fna.json"
R = "/mnt/user-data/outputs/rbs/results"
OUT = f"{R}/15_transtermhp"
SCR = "/tmp/step15"
ENV = f"{SCR}/env"
GENE_TYPES = {"cds", "tRNA", "rRNA", "tmRNA"}  # gene context for TransTermHP; ncRNA left out (riboswitches carry terminators)
MIN_CONF_PRINT = 0     # ask TransTermHP to print every candidate, so near-misses stay visible
CONF_CALL = 90         # our call threshold (commonly used high-confidence cutoff)
BTF_THR = 0.30         # BacTermFinder interval threshold used in Steps 07/10
STOP_WINDOW = 100      # sanity check: gene 3' end within this many nt before the terminator

os.makedirs(OUT, exist_ok=False)   # refuse to overwrite an earlier run
os.makedirs(SCR, exist_ok=True)

# ---- 1. genome FASTA + gene coords from Bakta JSON ----
# WHY: TransTermHP needs the whole genome and gene positions to score confidence.
j = json.load(open(JSON_IN))
seq = j["sequences"][0]
fna = f"{SCR}/genome.fna"
with open(fna, "w") as f:
    f.write(f">{seq['id']}\n{seq['nt']}\n")
genes = [x for x in j["features"] if x["type"] in GENE_TYPES]
with open(f"{OUT}/genes.coords", "w") as f:
    for g in genes:
        # TransTermHP coords: name, 5' end, 3' end, sequence id (minus-strand genes written start > end)
        a, b = (g["start"], g["stop"]) if g["strand"] == "+" else (g["stop"], g["start"])
        f.write(f"{g['locus']}\t{a}\t{b}\t{g['sequence']}\n")
print("genome length:", seq["length"], "| genes in coords:", len(genes))

# ---- 2. run TransTermHP ----
exp = glob.glob(f"{ENV}/**/expterm.dat", recursive=True)
assert len(exp) == 1, f"expterm.dat not found uniquely: {exp}"
ver = [os.path.basename(p) for p in glob.glob(f"{ENV}/conda-meta/transtermhp-*.json")]
print("package:", ver, "| expterm:", exp[0])
with open(f"{OUT}/transterm_raw.tt", "w") as fo:
    subprocess.run([f"{ENV}/bin/transterm", "-p", exp[0], f"--min-conf={MIN_CONF_PRINT}",
                    fna, f"{OUT}/genes.coords"], stdout=fo, check=True)

# ---- 3. parse TERM lines ----
# expected line: "  TERM 12   3046801 - 3046830   + F   93  -11.5 -3.4 | note"
pat = re.compile(r"^\s*TERM\s+(\d+)\s+(\d+)\s+-\s+(\d+)\s+([+-])\s+(\S+)\s+(\d+)\s+(\S+)\s+(\S+)\s*\|?\s*(.*)$")
rows = []
for line in open(f"{OUT}/transterm_raw.tt"):
    if line.lstrip().startswith("TERM"):
        m = pat.match(line)
        assert m, f"unparsed TERM line: {line!r}"   # stop rather than silently drop lines
        tid, a, b, st, loc, conf, hp, tail, note = m.groups()
        a, b = int(a), int(b)
        rows.append(dict(term_id=int(tid), lo=min(a, b), hi=max(a, b), strand=st, loc=loc,
                         conf=int(conf), hairpin=float(hp), tail=float(tail), note=note.strip()))
T = pd.DataFrame(rows)
T.to_csv(f"{OUT}/transterm_all.tsv", sep="\t", index=False)
called = T[T["conf"] >= CONF_CALL]
print("TERM lines:", len(T), "| conf >=", CONF_CALL, ":", len(called))

# ---- 4. sanity: called terminators should mostly sit just after a same-strand gene end ----
G = pd.DataFrame([dict(strand=g["strand"], end3=g["stop"] if g["strand"] == "+" else g["start"]) for g in genes])
def after_gene(t):
    gs = G[G["strand"] == t["strand"]]["end3"]
    if t["strand"] == "+":
        return ((gs >= t["lo"] - STOP_WINDOW) & (gs <= t["hi"])).any()
    return ((gs >= t["lo"]) & (gs <= t["hi"] + STOP_WINDOW)).any()
frac = called.apply(after_gene, axis=1).mean() if len(called) else float("nan")
print(f"fraction of called terminators within {STOP_WINDOW} nt after a same-strand gene end: {frac:.2f}")

# ---- 5. place terminators per variant row + compare with BacTermFinder ----
reg = pd.read_csv(f"{R}/10_final_table/variant_regions_table.csv")
btf = pd.read_csv(f"{R}/07_bactermfinder/bactermfinder_intervals.tsv", sep="\t")
btf = btf[(btf["threshold"] - BTF_THR).abs() < 1e-9]
out = []
for _, r in reg.iterrows():
    pos, st, ig0, ig1 = r["position"], r["strand"], r["intergenic_start"], r["intergenic_end"]
    sub = T[(T["strand"] == st) & (T["hi"] >= ig0) & (T["lo"] <= ig1)]   # same strand, overlapping intergenic region
    c = sub[sub["conf"] >= CONF_CALL]
    b = btf[(btf["strand"] == st) & (btf["genome_end"] >= ig0) & (btf["genome_start"] <= ig1)]
    def dist(t):   # 0 if the terminator covers the variant, else nt to its nearest edge
        return 0 if t["lo"] <= pos <= t["hi"] else min(abs(t["lo"] - pos), abs(t["hi"] - pos))
    def btf_overlap(t):
        return bool(((b["genome_end"] >= t["lo"]) & (b["genome_start"] <= t["hi"])).any())
    desc = "; ".join(f"{t['lo']}-{t['hi']} conf={t['conf']} dist={dist(t)} BTF_overlap={btf_overlap(t)}"
                     for _, t in c.iterrows()) or "none"
    best = sub.sort_values("conf", ascending=False).head(1)
    out.append(dict(position=pos, strand=st, intergenic=f"{ig0}-{ig1}",
                    n_candidates_any_conf=len(sub), n_called=len(c), called_terminators=desc,
                    variant_covered_by_called=bool((c.apply(dist, axis=1) == 0).any()) if len(c) else False,
                    best_conf_in_region=int(best["conf"].iloc[0]) if len(best) else None,
                    n_btf_intervals=len(b)))
P = pd.DataFrame(out)
assert P.shape[0] == 6, P.shape
P.to_csv(f"{OUT}/transterm_positions.tsv", sep="\t", index=False)
print(P.to_string(index=False))

# ---- 6. summary + cleanup ----
with open(f"{OUT}/transterm_summary.txt", "w") as f:
    f.write(f"package: {ver}\nexpterm: {exp[0]}\ngenes in coords: {len(genes)} ({sorted(GENE_TYPES)})\n")
    f.write(f"TERM lines (min-conf {MIN_CONF_PRINT}): {len(T)}\ncalled (conf >= {CONF_CALL}): {len(called)}\n")
    f.write(f"fraction called within {STOP_WINDOW} nt after same-strand gene end: {frac:.2f}\n\n")
    f.write(P.to_string(index=False) + "\n")
os.remove(fna)   # scratch genome copy
print("done; scratch genome removed")
