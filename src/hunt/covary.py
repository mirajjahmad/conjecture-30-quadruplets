"""Find other pieces of one organism: contigs whose recovered length across the runs of a study follows the bait's.
usage: python src/hunt/covary.py BAIT_CONTIG RUNLIST [TOP]    No codon information is used."""
import os, sys
import numpy as np
from collections import defaultdict
from Bio import SeqIO
bait, lst = sys.argv[1:3]; top = int(sys.argv[3]) if len(sys.argv) > 3 else 40
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
runs = [r for r in (l.split()[0] for l in open(lst)) if os.path.exists(f"data/hunt/runs/{r}.fa")]
X = []; H = {}
for r in runs:
    for x in SeqIO.parse(f"data/hunt/runs/{r}.fa", "fasta"): X.append((x.id, r, str(x.seq)))
    for l in open(f"data/hunt/runs/{r}.tsv"):
        f = l.rstrip().split("\t"); H.setdefault(f[0], []).append(f"{f[2]} SP{f[4]}/{f[5]} FL{f[8]}/{f[9]} {f[10]} RF{f[12]}/{f[13]}")
X.sort(key=lambda t: -len(t[2])); IX = {}; C = []
for i, r, s in X:
    n = len(s) - 20; h = defaultdict(int)
    for j in range(n):
        if s[j:j + 21] in IX: h[IX[s[j:j + 21]]] += 1
    b = max(h, key=h.get) if h else None
    if b is not None and h[b] >= .4 * n: C[b][1][r] += len(s); C[b][2].append(i)
    else: b = len(C); C.append([i, defaultdict(int, {r: len(s)}), [i], len(s)])
    for t in (s, rc(s)):
        for j in range(n): IX.setdefault(t[j:j + 21], b)
B = next(c for c in C if bait in c[2]); v = lambda c: np.array([min(1, c[1][r] / c[3]) for r in runs])
vb = v(B); print("bait", B[0], B[3], "nt, runs:", {r: round(x, 2) for r, x in zip(runs, vb) if x > 0})
R = []
for c in C:
    if c is B or c[3] < 250: continue
    a = v(c)
    if (a > 0).sum() < 3: continue
    R.append((np.corrcoef(a, vb)[0, 1], (a > 0).sum(), c))
for q, n, c in sorted(R, key=lambda t: -t[0])[:top]: print(f"r={q:.2f} in {n} runs  {c[0]} {c[3]} nt", "; ".join(H.get(c[0], ["-"])))
