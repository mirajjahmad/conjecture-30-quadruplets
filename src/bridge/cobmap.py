"""Place cob reads on Phytophthora cob coordinates, split by which known sequence they match."""
import pickle, sys
from collections import Counter
from Bio import SeqIO
from cobreads import TG, al
from recruit import rc
REF = next(t for t in TG if t.startswith("REF"))
seq = {r.id: str(r.seq) for r in SeqIO.parse("data/q2/relatives.fa", "fasta")}
E = pickle.load(open("data/bridge/SRR24919644.ends.pkl", "rb"))[0]
known = {"1590": seq["SRR24919650_1590"], "35477": E["35477_right"]}
for n, s in seq.items():
    if n.split("_")[1] not in known: known[n] = s
KS = {}
for n, s in known.items():
    for x in (s, rc(s)):
        for i in range(len(x) - 30): KS.setdefault(x[i:i + 31], n)
def owner(x):
    c = Counter(KS[x[i:i + 31]] for i in range(0, len(x) - 30, 3) if x[i:i + 31] in KS)
    return c.most_common(1)[0][0] if c else "new"
if __name__ == "__main__":
    print("ref length", len(TG[REF]))
    for t in TG:
        A = al.align(TG[REF], TG[t])[0].aligned; print(f"  {t[:20]:20} covers ref aa {A[0][0][0]}-{A[0][-1][1]}")
    for run in sys.argv[1:]:
        H = pickle.load(open(f"data/bridge/{run}.cob.pkl", "rb")); B = {}
        rows = []
        for m, i, fr, t, sc, a, b, p, x in H:
            A = al.align(TG[REF], p)[0]; r = A.aligned[0]; lo, hi = int(r[0][0]), int(r[-1][1])
            idt = sum(u == v for u, v in zip(*[A[0], A[1]])) / max(1, len(A[0]))
            o = owner(x); rows.append((o, lo, hi, idt, m, i, fr, t, sc, p, x))
            for z in range(lo // 20, (hi - 1) // 20 + 1): B.setdefault(o, Counter())[z] += 1
        print(f"\n{run}: {len(H)} cob reads. Reads touching each 20-aa bin of cob")
        print(" " * 22 + "".join(f"{z*20:6}" for z in range(20)))
        for o, c in sorted(B.items(), key=lambda t: -sum(t[1].values())): print(f"{o[-20:]:22}" + "".join(f"{c[z]:6}" for z in range(20)))
        pickle.dump(rows, open(f"data/bridge/{run}.cobmap.pkl", "wb"))
