"""Group mito reads of SRR6854600 by closest known relative, using DNA identity to species 1/2 as the ruler (never codons).
Keeps reads whose best protein match is species 1/2, or whose DNA aligns to species 1/2 contigs at 84-100%."""
import collections, pickle, sys
from recruit import rc
from Bio import SeqIO
import os
W = "data/hunt/third/"; R = {}
for m in (1, 2):
    p = W + f"r{m}.tsv"
    if os.path.exists(p):
        for l in open(p):
            f = l.rstrip("\n").split("\t")
            if len(f) >= 11: R[f[0], m] = (f[1], float(f[2]), int(f[3]), float(f[5]), f[10])
c = collections.Counter(v[0].split("|")[1] for v in R.values()); print("read hits", len(R), c)
for t in ("species1", "species2", "relA", "mx"):
    h = collections.Counter(int(v[1] // 5 * 5) for v in R.values() if v[0].split("|")[1] == t and v[2] >= 35); print(t, "identity histogram (>=35 aa)", sorted(h.items()))
pickle.dump(R, open(W + "reads.pkl", "wb"))
