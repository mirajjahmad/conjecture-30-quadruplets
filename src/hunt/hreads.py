"""Organism H in raw reads (SRR31175549): (1) read support at every leftover UCU/UCC codon,
(2) assemble all mitochondrial-looking reads to look for the missing genes (nad4, nad5, cox3)."""
import json
from collections import Counter, defaultdict
from Bio import SeqIO
from genomes import seqof, BINS
from assemble import unitigs
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
R = {}
for m in "12":
    for l in open(f"data/hunt/H/r{m}.tsv"):
        f = l.rstrip("\n").split("\t"); R[f[0] + "/" + m] = (f[10], f[1].split("|")[1], float(f[2]))
print(len(R), "reads", Counter(v[1] for v in R.values()))
X = [x for x in json.load(open("data/hunt/place/pieces.json")) if x[0] == "H"]
reads = [v[0] for v in R.values()]
for b, i, g, st, sc, us in X:
    s = seqof(i); s = s if st == "+" else rc(s)
    for p, c, ref, sh in us:
        if c not in ("TCT", "TCC"): continue
        q = next((o for o in (p, p - 1) if s[o:o + 3] == c), None)
        if q is None: print("offset?", i, g, p, c); continue
        L, Rr = s[max(0, q - 14):q], s[q + 3:q + 17]; n = Counter()
        for r in reads:
            for x in (r, rc(r)):
                j = x.find(L)
                while j >= 0:
                    e = x.find(Rr, j + len(L), j + len(L) + len(Rr) + 6)
                    if e >= 0: n[x[j + len(L):e]] += 1
                    j = x.find(L, j + 1)
        print(f"{g} {i} {s[q-9:q]} [{c}] {s[q+3:q+12]} reference residue {ref} | reads across: {dict(n.most_common(5))}")
for k, mc in ((41, 4), (61, 3)):
    U = [u for u in unitigs(reads, k, mc) if u[0] >= 200]
    open(f"data/hunt/H/k{k}.fa", "w", newline="\n").writelines(f">Hk{k}_{j}_d{d:.0f}\n{s}\n" for j, (n, d, s) in enumerate(U)); print(k, len(U), "unitigs", [(u[0], round(u[1])) for u in U[:20]])
