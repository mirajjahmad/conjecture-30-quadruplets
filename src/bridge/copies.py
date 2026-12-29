"""Inventory of mitochondrial gene copies on Florida Keys contigs: is any gene present twice in the lineage
close to species 1/2? closeness = identity to species 1/2 minus identity to Phytophthora, same aligned stretch."""
import json, sys
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from Bio.Seq import Seq
from cobreads import al
from recruit import rc
P = json.load(open("data/tree/pieces.json"))["phyt"]
Q = {}
for p in P:
    if p["tip"] in ("species1", "species2") and len(p["seq"]) > len(Q.get((p["gene"], p["tip"]), "")): Q[p["gene"], p["tip"]] = p["seq"].replace("*", "X")
import re
for r in SeqIO.parse("data/reference_phytophthora_mito.faa", "fasta"):
    g = re.search(r"\[gene=([^\]]+)\]", r.description)
    if g and (g[1], "species2") in Q: Q[g[1], "REF"] = str(r.seq)
genes = sorted({g for g, _ in Q})
def sc(a, b):
    A = al.align(a, b)[0]; return A.score, round(100 * sum(x == y for x, y in zip(A[0], A[1])) / len(A[0])), int(A.aligned[0][0][0]), int(A.aligned[0][-1][1])
def job(rec):
    n, s = rec; out = []
    fr = [str(Seq(x[f:len(x) - (len(x) - f) % 3]).translate(table=4)) for x in (s, rc(s)) for f in range(3)]
    orfs = [o.replace("*", "X") for p in fr for o in p.split("*") if len(o) >= 60]
    for o in orfs:
        b = max(((al.score(Q[k], o), k[0]) for k in Q), default=(0, ""))
        if b[0] < 90: continue
        g = b[1]; r = {t: sc(Q[g, t], o) for t in ("species1", "species2", "REF") if (g, t) in Q}
        near = r.get("species2") or r["species1"]
        out.append((g, near[2], near[3], n, len(s), max(r[t][1] for t in r if t != "REF"), r.get("REF", (0, 0))[1]))
    return out
if __name__ == "__main__":
    recs = [(r.id, str(r.seq)) for r in SeqIO.parse("data/q2/relatives.fa", "fasta") if r.id.startswith("SRR249196")]
    with ProcessPoolExecutor(12) as ex: R = [x for v in ex.map(job, recs) for x in v]
    print(len(recs), "Florida contigs. gene, aa range (species 2 numbering), contig, length, id to species, id to Phytophthora, difference")
    for g, a, b, n, L, i, j in sorted(R):
        if b - a >= 50: print(f"{g:6} {a:4}-{b:<4} {n:20} {L:5} {i:3} {j:3} {i-j:+4}" + ("  <- close" if i - j >= 5 else ""))
