"""List UCU/UCC codons the quad-favouring alignment reads as triplets, and loci not open end to end.
Run from the repo root with PYTHONPATH=src."""
from Bio import SeqIO
from fsalign.analyse import _job, codons, fasta, loci, orfs, oriented, PHYT, TC
from fsalign.core import Params
P = fasta(PHYT); Q = Params("quad")
S = [(r.id, str(r.seq)) for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta") if r.id.startswith("ERR13828567_")]
S += [(r.id, str(r.seq)) for r in SeqIO.parse("results/ws-c-2026-12-24-species2-extra-contigs.fa", "fasta")]
for cid, nt in S:
    kept = loci([x for i, d, s in P for x in _job((cid, nt, i, d, s, Q))])
    for a, g in kept:
        us, seq = codons(a), oriented(nt, a)
        for k, u in enumerate(us):
            if u.bases[:3] in TC and len(u.bases) == 3:
                w = us[max(0, k - 6):k + 7]
                print("TRIPLET", cid, g, "codon", k, "of", len(us), "ref", u.ref, "|",
                      " ".join(f"{x.bases}:{x.aa}/{x.ref}" for x in w))
        print(cid, g, "leftover shifts", [(u.shift, u.bases, u.start - a.start, a.end - a.start) for u in a.shifts])
    for o in orfs(kept, nt, 4):
        if not o["quad_open_to_end"]:
            print("NOT OPEN", cid, o)
