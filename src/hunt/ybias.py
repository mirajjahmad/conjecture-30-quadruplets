"""Third-position U/C share in every four-codon box, per organism, on three-base codons only.
Question: is UCU/UCC loss special to serine, or part of a general avoidance of U/C at the third base?"""
import json, os
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from genomes import P
from fsalign.analyse import _job, codons, loci
from fsalign.core import Params
R = lambda p: {r.id: str(r.seq) for r in SeqIO.parse(p, "fasta")}
def one(a):
    o, i, nt, m = a; n = Counter()
    for al, _ in loci([x for p, d, s in P for x in _job((i, nt, p, d, s, Params(m)))]):
        g = al.prot_id.split("|")[-1]
        for u in codons(al):
            if len(u.bases) == 3: n[u.bases] += 1
            elif u.bases[:3] in ("TCT", "TCC"): n["quad"] += 1
    return o, n
if __name__ == "__main__":
    rel = R("data/q2/relatives.fa"); J = []
    J += [("species1", i, s, "quad") for i, s in R("data/species1_mito_contigs.fa").items() if i.startswith("ERR13828567_")]
    J += [("species2", i, s, "quad") for p in ("data/SRR12108688_276365.fa", "results/ws-c-2026-12-24-species2-extra-contigs.fa") for i, s in R(p).items()]
    J += [("relA", c, rel[c], "unbiased") for c in ("SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919644_5844", "SRR24919650_29863")] + [("relA", i, s, "unbiased") for i, s in R("data/q2/relative_a_joined.fa").items()]
    J += [("mx", i, s, "unbiased") for i, s in R("data/hunt/kmer/merged_c1548_c4646_c1509.fa").items()]
    from genomes import BINS, seqof
    J += [(b, i, seqof(i), "unbiased") for b, v in BINS.items() for i in v]
    T = defaultdict(Counter)
    with ProcessPoolExecutor(7) as ex:
        for o, n in ex.map(one, J): T[o].update(n)
    from Bio.Data import CodonTable
    B = "GT GC AC CC GG CT CG TC".split(); print("% U/C at third base (n)".ljust(10), *(f"{b.replace('T','U')}N".rjust(10) for b in B), "  GU+GC+AC+CC", " AGY  quads")
    for o, n in T.items():
        y = {b: n[b + "T"] + n[b + "C"] for b in B}; t = {b: y[b] + n[b + "A"] + n[b + "G"] for b in B}; k = "GT GC AC CC".split()
        print(f"{o:23}", *(f"{100*y[b]/max(1,t[b]):4.0f}/{t[b]:<5}" for b in B), f"  {100*sum(y[b] for b in k)/sum(t[b] for b in k):5.1f}%", f"{n['AGT']+n['AGC']:6} {n['quad']:5}")
    json.dump({o: dict(n) for o, n in T.items()}, open("data/hunt/place/ybias.json", "w"))
