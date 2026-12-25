"""Open question 2, step 4: is UCU/UCC avoidance in relative A specific, or shared by every box?
Relative A = Florida contigs grouped by depth profile and sequence overlap, never by codon use.
Scenario 2 adds SRR24919650_1590, which has the same depth profile but may be another organism."""
import json, sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from math import exp, lgamma, log
from Bio import SeqIO
sys.path[:0] = ["src/checks"]
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
from q2_vacancy import stat, BOX, cds, recs
W = "data/q2"
CORE = ["SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919644_5844", "SRR24919650_29863", "SRR24919644_35477"]


def fisher_low(a, b, c, d):
    """One-sided: a/(a+b) lower than c/(c+d)."""
    L = lambda n, k: lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)
    r, k, n = a + b, a + c, a + b + c + d
    return sum(exp(L(k, x) + L(n - k, r - x) - L(n, r)) for x in range(max(0, r + k - n), a + 1))


def show(name, c):
    s = stat(c); print(f"\n{name}: UCY {s['UCY']} v expected {s['expUCY']} (obs/exp {s['obs/exp']}), UCR {s['UCR']}, Y share elsewhere {s['Yshare']}")
    y = lambda b: (c[b + "T"] + c[b + "C"], c[b + "A"] + c[b + "G"])
    print("  Y/R per box:", {b.replace("T", "U") + "N": y(b) for b in ["TC"] + BOX})
    Y, R = (sum(y(b)[i] for b in BOX) for i in (0, 1))
    print("  Fisher one-sided p, UCN v other seven boxes:", f"{fisher_low(*y('TC'), Y, R):.2g}", "| v Ala+Pro+Thr:", f"{fisher_low(*y('TC'), *(sum(y(b)[i] for b in ('AC','CC','GC')) for i in (0,1))):.2g}")
    return s


if __name__ == "__main__":
    seq = {r.id: str(r.seq) for r in SeqIO.parse(W + "/relatives.fa", "fasta")}
    P = [x for x in fasta(W + "/refs.faa") if x[0].startswith("OUR|sp1") or "MT267870" in x[0] or "MH259702" in x[0]]
    U = Params("unbiased"); per = {}; aa1 = {}
    with ProcessPoolExecutor(24) as pool:
        rd = [(r.id, str(r.seq)) for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta") if r.id.startswith("ERR13828567_")]
        for c, nt in [(c, seq[c]) for c in CORE + ["SRR24919650_1590"]] + rd:
            K = loci([x for r in pool.map(_job, [(c, nt, i, d, s, U) for i, d, s in P]) for x in r]); n = Counter()
            for a, g in K:
                # 806 and 208 share the last 105 codons of cox1: count them once
                if c == "SRR24919644_806" and a.prot_id.endswith("|cox1"): continue
                n.update(u.bases for u in codons(a) if len(u.bases) == 3)
            per[c] = n
    A = sum((per[c] for c in CORE), Counter())
    S = {"relative A (core)": show("RELATIVE A, core contigs", A), "relative A + 1590": show("RELATIVE A + 1590", A + per["SRR24919650_1590"]),
         "species 1": show("SPECIES 1", sum((per[c] for c, _ in rd), Counter()))}
    with open(W + "/labyrinthulids.gb", encoding="utf-8") as f:
        for i, o, t, tb, c in map(cds, recs(f, lambda h: "MT267870" in h)): S["Labyrinthula"] = show("LABYRINTHULA MT267870", c)
    D = json.load(open("results/q2-vacancy-2026-12-24.json", encoding="utf-8"))
    print("\nBackground genomes by Y share: n, min, 5%, median obs/exp")
    for lo, hi in ((0, .15), (.15, .2), (.2, .3), (.3, .4), (.4, .5), (.5, 1)):
        v = sorted(r["obs/exp"] for r in D if lo <= r["Yshare"] < hi and r["expUCY"] >= 5)
        if v: print(lo, hi, len(v), v[0], v[int(.05 * len(v))], v[len(v) // 2])
    json.dump(S, open("results/q2-relative-a-2026-12-24.json", "w", newline="\n"), indent=1)
