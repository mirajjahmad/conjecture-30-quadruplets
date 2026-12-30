"""Four-base units at UCU/UCC, same aligner mode for everyone. Quad mode REWARDS four-base units, so it is the hard test for the relatives.
usage: PYTHONPATH="src;src/hunt;src/tree" BINS=data/hunt/bins13.json python src/checks/samemode.py"""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from ybias import one, R
from genomes import BINS, seqof
if __name__ == "__main__":
    S = [("species1", i, s) for i, s in R("data/species1_mito_contigs.fa").items() if i.startswith("ERR13828567_")]
    S += [("species2", i, s) for p in ("data/SRR12108688_276365.fa", "results/ws-c-2026-12-24-species2-extra-contigs.fa") for i, s in R(p).items()]
    rel = R("data/q2/relatives.fa"); S += [("relA", c, rel[c]) for c in ("SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919644_5844", "SRR24919650_29863")] + [("relA", i, s) for i, s in R("data/q2/relative_a_joined.fa").items()]
    S += [("mx", i, s) for i, s in R("data/hunt/kmer/merged_c1548_c4646_c1509.fa").items()] + [(b, i, seqof(i)) for b, v in BINS.items() for i in v]
    T = defaultdict(Counter)
    with ProcessPoolExecutor(20) as ex:
        for m in ("quad", "unbiased"):
            for o, n in ex.map(one, [(*x, m) for x in S]): T[o][m + "4"] += n["quad"]; T[o][m + "3"] += n["TCT"] + n["TCC"]
    for o, n in T.items(): print(f"{o:10} quad mode: {n['quad4']} of {n['quad4']+n['quad3']} | unbiased mode: {n['unbiased4']} of {n['unbiased4']+n['unbiased3']}")
