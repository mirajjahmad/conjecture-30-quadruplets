"""How does each lead read UCU/UCC? usage: python src/hunt/leadcodons.py LEADS.fa [MIN_NT]
Frame-aware alignment that is NOT told about four-base codons ("unbiased"), against water moulds,
diatoms and species 1. Per lead: frame shifts, UCU/UCC read as three bases and what the reference has
there, UCA/UCG and CCN counts. Proteins closest to species 1/2 are judged by hand from this."""
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
P = [x for x in fasta("data/q2/refs.faa") if x[0].startswith("OUR|") or "MT267870" in x[0] or "MH259702" in x[0]]
def one(a):
    c, nt = a; o = []
    for al, g in loci([x for i, d, s in P for x in _job((c, nt, i, d, s, Params("unbiased")))]):
        u = codons(al); n = Counter(x.bases[:2] + ("Y" if x.bases[2] in "TC" else "R") for x in u if len(x.bases) == 3)
        y = Counter(x.ref for x in u if len(x.bases) == 3 and x.bases in ("TCT", "TCC"))
        cc = Counter(x.ref for x in u if len(x.bases) == 3 and x.bases[:2] == "CC")
        sh = [(x.start, x.bases, x.ref) for x in u if x.shift]
        o.append(f"  {al.prot_id.split("|")[-1]:6}{al.strand} {len(u):4} codons vs {al.prot_id[:34]:34} score {al.score:.0f} | shifts {sh} | UCY {n['TCY']} at {dict(y)} | UCR {n['TCR']} | CCN {n['CCY']+n['CCR']} at {dict(cc)}")
    return c, len(nt), o
if __name__ == "__main__":
    m = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    with ProcessPoolExecutor(7) as ex:
        for c, n, o in ex.map(one, [(i, s) for i, _, s in fasta(sys.argv[1]) if len(s) >= m]): print(c, n, "nt", *o, sep="\n")
