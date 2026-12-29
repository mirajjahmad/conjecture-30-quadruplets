"""In-frame UAG/UAA inside aligned genes, species 1/2 (four-base mode) and mx; and which reference residue sits there."""
from collections import Counter, defaultdict
from Bio import SeqIO
from concurrent.futures import ProcessPoolExecutor
from genomes import P
from fsalign.analyse import _job, codons, loci
from fsalign.core import Params
R = lambda p: {r.id: str(r.seq) for r in SeqIO.parse(p, "fasta")}
REF = [x for x in P if not x[0].startswith("OUR|")]     # outside references only, so species 1/2 cannot vouch for themselves
def one(a):
    o, i, nt, m = a; r = []
    for al, _ in loci([x for p, d, s in REF for x in _job((i, nt, p, d, s, Params(m)))]):
        u = codons(al); r += [(o, x.bases, x.ref) for x in u if x.bases in ("TAG", "TAA")] + [(o, "n", "")] * len(u) + [(o, "pair", "") for x in u if x.shift and "TAG" in x.bases]
    return r
if __name__ == "__main__":
    J = [("species1", i, s, "quad") for i, s in R("data/species1_mito_contigs.fa").items() if i.startswith("ERR13828567_")]
    J += [("species2", i, s, "quad") for p in ("data/SRR12108688_276365.fa", "results/ws-c-2026-12-24-species2-extra-contigs.fa") for i, s in R(p).items()]
    J += [("mx", i, s, "unbiased") for i, s in R("data/hunt/kmer/merged_c1548_c4646_c1509.fa").items()]
    C = defaultdict(Counter)
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(one, J):
            for o, b, x in r: C[o][b if b in ("n", "pair") else b + ":" + x] += 1
    for o, c in C.items(): print(o, dict(c))
