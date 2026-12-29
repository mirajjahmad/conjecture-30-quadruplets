"""Contigs that belong to the whole group (species 1/2 + relA + mx), i.e. beat all 1,090 other genomes.
Same contig in several runs = one cluster (shared 21-mers). Known organisms removed as in collect.py.
usage: python src/hunt/clade.py [MIN_BITS=70] [MARGIN=1.08] [RUNLIST]   writes data/hunt/clade.fa/.json"""
import glob, json, os, sys
from collections import defaultdict
from Bio import SeqIO
from collect import known, rc
mb = float(sys.argv[1]) if len(sys.argv) > 1 else 70; mg = float(sys.argv[2]) if len(sys.argv) > 2 else 1.08
only = {l.split()[0] for l in open(sys.argv[3])} if len(sys.argv) > 3 else None
X = []
for p in glob.glob("data/hunt/runs/*.tsv"):
    a = os.path.basename(p)[:-4]
    if only and a not in only: continue
    S = {r.id: str(r.seq) for r in SeqIO.parse(p[:-3] + "fa", "fasta")}; G = defaultdict(list)
    for l in open(p):
        f = l.rstrip("\n").split("\t"); G[f[0]].append((f[2], *[(float(f[i]), float(f[i + 1]), int(f[i + 2]), f[i + 3]) for i in (3, 7, 11)]))
    for q, v in G.items():
        cl = sum(max(x[1][0], x[2][0]) for x in v); rf = sum(x[3][0] for x in v)
        if cl < mb or cl < mg * rf: continue
        k = known(S[q])
        if k and max(k.values()) >= .5: continue
        X.append(dict(id=q, seq=S[q], genes=v, cl=cl, rf=rf, known=k))
X.sort(key=lambda x: -len(x["seq"])); IX = {}; C = []
for x in X:
    s = x["seq"]; ks = [s[i:i + 21] for i in range(len(s) - 20)]; h = defaultdict(int)
    for k in ks:
        if k in IX: h[IX[k]] += 1
    b = max(h, key=h.get) if h else None
    if b is not None and h[b] >= .3 * len(ks): C[b].append(x)
    else: b = len(C); C.append([x])
    for t in (s, rc(s)):
        for i in range(len(t) - 20): IX.setdefault(t[i:i + 21], b)
if __name__ == "__main__":
    print(len(X), "contigs in", len(C), "clusters")
    C.sort(key=lambda c: -c[0]["cl"])
    for c in C[:int(os.environ.get("TOP", 60))]:
        x = c[0]; print(x["id"], len(x["seq"]), "nt", x["known"] or "", "| also", [f"{y['id']}:{len(y['seq'])}" for y in c[1:]][:6])
        for g, sp, fl, r in x["genes"]: print(f"     {g:6} SP {sp[0]:.0f} b {sp[1]}%/{sp[2]} | FL {fl[0]:.0f} b {fl[1]}%/{fl[2]} {fl[3]} | RF {r[0]:.0f} b {r[1]}%/{r[2]} {r[3]}")
    json.dump(C, open("data/hunt/clade.json", "w"))
    open("data/hunt/clade.fa", "w", newline="\n").writelines(f">{c[0]['id']}\n{c[0]['seq']}\n" for c in C)
