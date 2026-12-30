"""Anticodon loops of key tRNAs, re-read in every sample's own contigs. usage: python src/trna/loops.py"""
import re
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from sample import load
from find import rc
# flanks taken from one contig; the anticodon arm itself is left open
P = {"W proline": "AGGTGTAATTGGATGCATA(.{17})AGGTA", "A589 serine": "GCAGAGATGGCTTATTGCG(.{17})AAATTT", "B607/C715 kin serine": "CAGAGCGGCTGAATGAG(.{17})TAAAGT", "relA serine": "CAGAGTGGTTGAATGAG(.{17})TAAGAT",
     "H serine": "GCCTGAGTGGTTTAAAGG(.{17})TGTTAA", "Av serine": "GCCTGAGTGGTTTAAAGGG(.{17})TGATAA", "sp1/2 serine UGA": "GTCCGAG[AG]GGTTTAAAGAG(.{17})AAAGTC", "sp1/2 serine CGA": "GCCTGAG[AG]GGTTGAAAGGG(.{17})TAACTG", "D275 serine": "GACTGAGTGGTTAAAGGTG(.{17})AGGTCA"}
def run(a):
    H, S = load(a); o = []; t = "N".join(s.decode() for s in S)
    for z in (t, rc(t)):
        for n, p in P.items(): o += [(a, n, m) for m in re.findall(p, z)]
    return o
if __name__ == "__main__":
    A = [l.strip() for f in ("auck", "halo") for l in open(f"data/hunt/{f}.txt") if l.strip()] + [f"SRR249196{i}" for i in range(42, 57)] + "SRR6854589 SRR6854590 SRR6854605 SRR6854607 SRR6854715 ERR16680716 SRR27506333 ERR13828555 ERR13828567 SRR22455143 SRR35862876 SRR35862950 SRR35862961 SRR35862902 SRR35862913".split()
    T = defaultdict(set)
    with ProcessPoolExecutor(6) as ex:
        for r in ex.map(run, sorted(set(A))):
            for a, n, m in r: T[n, m].add(a)
    for (n, m), v in sorted(T.items()): print(f"{n:22} {m[:5]}[{m[5:12]}]{m[12:]} in {len(v)} samples: {' '.join(sorted(v)[:12])}")
