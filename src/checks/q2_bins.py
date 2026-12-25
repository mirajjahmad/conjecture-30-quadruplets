"""Group Florida Keys (PRJNA983846) relative contigs into sequence clusters, then profile depth over samples.
No codon information is used. Writes data/q2/clusters.json. PYTHONPATH=src;src/acquire style paths set below."""
import glob, json, sys
from collections import defaultdict
from Bio import SeqIO
sys.path[:0] = ["src/acquire", "src/checks"]
from loganio import stream
from q2_relatives import S
from fsalign.core import revcomp
W = "data/q2"; K = 31
runs = sorted(p.split("/")[-1].split("\\")[-1].split(".")[0] for p in glob.glob("data/logan/raw/SRR249196*.zst"))
rel = {r.id: str(r.seq) for r in SeqIO.parse(W + "/relatives.fa", "fasta") if r.id.startswith("SRR249196")}
S.mmseqs("easy-search", W + "/relatives.fa", W + "/relatives.fa", W + "/rr.tsv", W + "/tmp", "--search-type", "3", "-e", "1e-10", "--format-output", "query,target,pident,alnlen", "-v", "1")
par = {k: k for k in rel}
def fnd(x):
    while par[x] != x: x = par[x]
    return x
for l in open(W + "/rr.tsv"):
    q, t, i, n = l.split("\t")
    if q in rel and t in rel and float(i) >= 97 and int(n) >= 150: par[fnd(q)] = fnd(t)
cl = defaultdict(list)
for k in rel: cl[fnd(k)].append(k)
cl = sorted(cl.values(), key=lambda v: -max(len(rel[k]) for k in v))
reps = [max(v, key=lambda k: len(rel[k])) for v in cl if max(len(rel[k]) for k in v) >= 500]
idx = {}
for r in reps:
    for s in (rel[r], revcomp(rel[r])):
        for i in range(len(s) - K + 1): idx.setdefault(s[i:i + K], r)
size = {r: len(rel[r]) - K + 1 for r in reps}
prof = {r: {} for r in reps}
for a in runs:                                    # k-mer-weighted mean depth of each representative
    acc = defaultdict(float)
    for i, ka, l, s in stream(a):
        for j in range(0, len(s) - K + 1):
            r = idx.get(s[j:j + K])
            if r: acc[r] += ka
    for r in reps: prof[r][a] = round(acc[r] / size[r], 2)
json.dump({"runs": runs, "reps": {r: {"len": len(rel[r]), "members": m, "depth": prof[r]} for r, m in
           ((r, next(v for v in cl if r in v)) for r in reps)}}, open(W + "/clusters.json", "w"), indent=0)
import numpy as np
X = np.array([[prof[r][a] for a in runs] for r in reps])
print("runs", [a[-3:] for a in runs])
for r, x in zip(reps, X): print(r[-12:], len(rel[r]), *[f"{v:.0f}" for v in x])
C = np.corrcoef(np.log2(X + 1)); print("\ncorrelated partners (log depth r>=0.95)")
for i, r in enumerate(reps): print(r[-12:], [(reps[j][-12:], round(C[i, j], 2)) for j in np.argsort(-C[i]) if j != i and C[i, j] >= .95][:9])
