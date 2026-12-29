"""Are the relative-A pieces one genome? (1) read counts per piece in three samples: one genome => equal ratios.
(2) per-gene share of U/C third positions, in relative A and in the same genes of species 1 and 2."""
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
from recruit import chunks, seqs, rc
seq = {r.id: str(r.seq) for r in SeqIO.parse("data/q2/relatives.fa", "fasta")}
JO = str(next(SeqIO.parse("data/q2/relative_a_joined.fa", "fasta")).seq)
G = {"JOINED": [JO], "cox1/cox2/nad5 (806+208+6427+16313)": [seq[x] for x in ("SRR24919644_806", "SRR24919643_208", "SRR24919644_6427", "SRR24919645_16313")],
     "nad6/nad3/nad2 (5844+15949)": [seq["SRR24919644_5844"], seq["SRR24919645_15949"]], "cox3 (29863)": [seq["SRR24919650_29863"]],
     "other: 4646": [seq["SRR24919644_4646"]], "other: 1548": [seq["SRR24919644_1548"]], "other: 27443 cox2": [seq["SRR24919644_27443"]], "other: 1671-like cox1 11704": [seq["SRR24919650_11704"]]}
IX = {}
for g, v in G.items():
    for s in v:
        for x in (s, rc(s)):
            for i in range(len(x) - 30):
                k = x[i:i + 31]; IX[k] = g if IX.get(k, g) == g else None
size = {g: sum(v == g for v in IX.values()) / 2 for g in G}
def scan(a):
    c = Counter()
    for i, s in seqs(*a):
        h = {IX[s[j:j + 31]] for j in range(0, len(s) - 30, 12) if s[j:j + 31] in IX} - {None}
        if len(h) == 1: c[h.pop()] += 1
    return c
Y = lambda n, b: (n[b + "T"] + n[b + "C"], n[b + "A"] + n[b + "G"])
if __name__ == "__main__":
    runs = ["SRR24919650", "SRR24919644", "SRR24919645"]; D = defaultdict(dict)
    with ProcessPoolExecutor(14) as ex:
        for run in runs:
            c = sum(ex.map(scan, [k for m in (1, 2) for k in chunks(f"data/sra/{run}_{m}.fastq", 96)]), Counter())
            for g in G: D[g][run] = c[g]
    print("reads per piece, reads per kb, and ratio to sample 650")
    for g in G:
        if not size[g]: print(f"  {g:38} no unique sequence"); continue
        a, b, c = (D[g][r] for r in runs)
        print(f"  {g:38} {size[g]:6.0f} nt  {a:5} {b:5} {c:5} | per kb {1000*a/size[g]:6.0f} {1000*b/size[g]:6.0f} {1000*c/size[g]:6.0f} | 644/650 {b/max(a,1):5.2f}  645/650 {c/max(a,1):5.2f}")
    P = [x for x in fasta("data/q2/refs.faa") if x[0].startswith("OUR|sp1") or "MT267870" in x[0] or "MH259702" in x[0]]
    U = Params("unbiased"); T = {}
    src = {"relA": {c: seq[c] for c in ("SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919644_5844", "SRR24919650_29863")} | {"JOINED": JO},
           "sp1": {r.id: str(r.seq) for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta") if r.id.startswith("ERR13828567_")},
           "sp2": {n: s for n, s in seq.items() if n.startswith("SRR12108688")} | {r.id: str(r.seq) for r in SeqIO.parse("data/SRR12108688_276365.fa", "fasta")}}
    with ProcessPoolExecutor(14) as pool:
        for sp, cs in src.items():
            for c, nt in cs.items():
                for a, g in loci([x for r in pool.map(_job, [(c, nt, i, d, s, U) for i, d, s in P]) for x in r]):
                    n = Counter(u.bases for u in codons(a) if len(u.bases) == 3); T.setdefault(a.prot_id.split("|")[-1], {}).setdefault(sp, Counter()).update(n)
    print("\nshare of U/C third positions: GUN, then ACN+CCN+GCN, per gene")
    for g in ("cox1", "cox2", "cox3", "nad5", "nad2", "nad3", "nad6", "cob", "nad1", "nad4", "nad11", "nad9", "nad4L"):
        o = []
        for sp in ("relA", "sp1", "sp2"):
            n = T.get(g, {}).get(sp, Counter()); a = Y(n, "GT"); b = [sum(Y(n, x)[i] for x in ("AC", "CC", "GC")) for i in (0, 1)]
            o.append(f"{sp} {a[0]:3}/{sum(a):<3} {b[0]:3}/{sum(b):<3}")
        print(f"  {g:6}", " | ".join(o))
