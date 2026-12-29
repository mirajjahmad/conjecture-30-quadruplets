"""Assemble all cob reads (with mates) from both runs; list unitigs crossing the gap and what they resemble."""
import json, pickle
from collections import Counter
from Bio.Data import CodonTable
from Bio.Seq import Seq
from assemble import unitigs
from cobmap import TG, REF, al, known, owner, seq
from recruit import rc
rows = [r for run in ("SRR24919650", "SRR24919644") for r in pickle.load(open(f"data/bridge/{run}.cobmap.pkl", "rb"))]
reads = [r[-1] for r in rows]
def best(nt):
    o = []
    for x in (nt, rc(nt)):
        for f in range(3):
            p = str(Seq(x[f:len(x) - (len(x) - f) % 3]).translate(table=4)).replace("*", "X")
            o += [(al.score(q, p), t, p) for t, q in TG.items()]
    s, t, p = max(o); A = al.align(TG[t], p)[0]
    R = al.align(TG[REF], p)[0].aligned[0]
    idt = {}
    for u, q in TG.items():
        B = al.align(q, p)[0]
        if B.score > 40: idt[u[:8]] = (round(100 * sum(a == b for a, b in zip(B[0], B[1])) / len(B[0])), len(B[0]))
    return s, t, int(R[0][0]), int(R[-1][1]), idt
for k, m in ((31, 3), (51, 3)):
    U = unitigs(reads, k, m); print(f"\nk={k}: {sum(u[0] >= 150 for u in U)} unitigs >=150 nt; those touching ref aa 112-205, or known pieces")
    for n, d, s in U:
        if n < 150: break
        sc, t, lo, hi, idt = best(s); o = owner(s)
        if (o != "new") or (lo < 200 and hi > 118 and (idt.get("species2", (0,))[0] >= 55 or idt.get("species1", (0,))[0] >= 55)):
            print(f"{n:5} depth {d:6.1f} aa {lo}-{hi} owner {o[-14:]:14} {idt}")
print("\n1590 vs 4646 vs species proteins (identity %, aligned length)")
for a in ("c1590", "c4646"):
    for b in TG:
        if a != b:
            A = al.align(TG[a], TG[b])[0]
            if A.score > 60: print(a, b[:20], round(100 * sum(x == y for x, y in zip(A[0], A[1])) / len(A[0]), 1), len(A[0]), A.score)
P = json.load(open("data/tree/pieces.json"))
for g, v in P.items():
    for p in v:
        if p["tip"] in ("c1590", "c4646", "relA_core", "species2"): print(g, p["tip"], p["gene"], p["contig"], p["span"], p["strand"], "len", len(p["seq"]), "quads", len(p["quad"]), "shifts", p["shifts"], "stops", p["stops"])
for n in known: print(n, len(known[n]), end="; ")
