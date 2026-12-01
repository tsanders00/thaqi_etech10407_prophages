#!/usr/bin/env python
# Step 12: cut 40-nt windows (both strands) from the 3 variant regions and score with Promotech RF-HOT
# Runs locally (laptop) inside a micromamba env: python 3.8.20, scikit-learn 0.23.1, numpy 1.19.5, pandas 1.1.5,
# joblib 0.16.0, biopython 1.77, progressbar2; Promotech commit 56251ad9; RF-HOT.model (sha256 65d38546...0117b6)
# Inputs : $WD/regions.fasta (Step 06; IDs pos<POS>, 1001 nt, variant at index 500)
# Outputs: $WD/results/{promotech_windows.fasta, sequences_predictions.csv, sequences.log.txt, vendor_check.txt}
# Date: 2026-11-18
import os, sys, re, types

WD        = os.environ["WD"]
SRC       = os.path.join(WD, "src")              # Promotech clone; model path inside it is relative (models/RF-HOT.model)
REGIONS   = os.path.join(WD, "regions.fasta")
OUT       = os.path.join(WD, "results")
WIN, STEP, FLANK = 40, 1, 500
THRESHOLD = 0.5                                   # Promotech default; all probabilities are written anyway
VENDOR_ID, VENDOR_EXPECTED, VENDOR_TOL = "NC_000913.2:2541-2581(+)|POSITIVE", 0.832246, 0.03
os.makedirs(OUT, exist_ok=True)
# Promotech imports tensorflow and skbio at module level; RF-HOT uses neither. Stub them (not installed in the env).
for m in ("tensorflow", "skbio"): sys.modules[m] = types.ModuleType(m)
sys.modules["skbio"].Sequence = object
os.chdir(SRC)                                     # Promotech loads models/ relative to cwd
sys.path.insert(0, SRC)
from sequences.process_sequences import predictSequences
import pandas as pd

def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

# ---- 1. vendor check: Promotech's own example must reproduce its published score ----
vdir = os.path.join(OUT, "vendor")
predictSequences("examples/sequences/test.fasta", out_dir=vdir, threshold=THRESHOLD, model_type="RF-HOT")
v = pd.read_csv(os.path.join(vdir, "sequences_predictions.csv"), sep="\t")
got = float(v.loc[v.CHROM == VENDOR_ID, "PRED"].iloc[0])
ok = abs(got - VENDOR_EXPECTED) <= VENDOR_TOL
open(os.path.join(OUT, "vendor_check.txt"), "w").write("{}\texpected {}\tgot {:.6f}\t{}\n".format(VENDOR_ID, VENDOR_EXPECTED, got, "PASS" if ok else "FAIL"))
print("vendor check:", got, "PASS" if ok else "FAIL")
if not ok:
    sys.exit("Vendor check failed; stopping before scoring our regions.")

# ---- 2. cut windows; ID encodes region|strand|genome start|genome end (1-based, plus coords) ----
regs, name = {}, None
for line in open(REGIONS):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]; regs[name] = []
    elif name:
        regs[name].append(line.upper())
regs = {k: "".join(v) for k, v in regs.items()}
wfa = os.path.join(OUT, "promotech_windows.fasta"); n = 0
with open(wfa, "w") as f:
    for rid, seq in regs.items():
        pos = int(re.search(r"(\d+)$", rid).group(1)); lo = pos - FLANK
        assert len(seq) == 2 * FLANK + 1 and set(seq) <= set("ACGT"), rid
        for k in range(0, len(seq) - WIN + 1, STEP):
            s = seq[k:k + WIN]
            for strand, w in (("+", s), ("-", revcomp(s))):   # '-' window = revcomp of same genome span
                f.write(">{}|{}|{}|{}\n{}\n".format(rid, strand, lo + k, lo + k + WIN - 1, w)); n += 1
print("windows written:", n)                                    # expect 5772

# ---- 3. score all windows with RF-HOT ----
predictSequences(wfa, out_dir=OUT, threshold=THRESHOLD, model_type="RF-HOT")
p = pd.read_csv(os.path.join(OUT, "sequences_predictions.csv"), sep="\t")
print("predictions:", len(p), "| min/median/max:", p.PRED.min(), p.PRED.median(), p.PRED.max(),
      "| >= {}: {}".format(THRESHOLD, int((p.PRED >= THRESHOLD).sum())))
assert len(p) == n, "prediction count != window count"
