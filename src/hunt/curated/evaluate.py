"""Evaluate contigs with fsalign (unbiased mode, code 4): reading frame and in-frame codon counts, against proteins of species 1/2,
Florida relatives and labyrinthulids. usage: evaluate.py FASTA OUT.json. Codon use is reported, never used to select."""
import json, sys
from collections import Counter
from Bio import SeqIO
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
LAB = ("MT267870", "MH259702", "KU183024", "AF288091", "CM072268", "CM014806", "CM015709", "MK188939", "MK188940")
def evaluate(contigs, U=Params("unbiased", min_score=100)):
    P = [x for x in fasta("data/q2/refs.faa") if x[0].startswith("OUR|sp") or any(a in x[0] for a in LAB)]
    P += [(h, h, s) for h, _, s in fasta("data/hunt/panel.faa") if h.startswith("FL|")]; out = {}
    for c, nt in contigs:
        R = [x for i, d, s in P for x in _job((c, nt, i, d, s, U))]; n = Counter(); G = []
        for a, _ in loci(R):
            cs = [u for u in codons(a)]; n.update(u.bases for u in cs if len(u.bases) == 3)
            G.append(dict(gene=a.prot_id.split("|")[2], best=a.prot_id, identity=round(100 * a.identity, 1), residues=sum(u.kind == "M" for u in a.units), strand=a.strand, start=a.fwd(a.start, a.end)[0], end=a.fwd(a.start, a.end)[1], stops=a.n_stops, shifts=[(u.shift, u.bases) for u in a.shifts]))
        out[c] = dict(len=len(nt), genes=G, UCY=n["TCT"] + n["TCC"], UCR=n["TCA"] + n["TCG"], TCT=n["TCT"], TCC=n["TCC"], AGY=n["AGT"] + n["AGC"], CCN=sum(n["CC" + b] for b in "ACGT"))
    return out
if __name__ == "__main__":
    r = evaluate([(x.id, str(x.seq)) for x in SeqIO.parse(sys.argv[1], "fasta")]); json.dump(r, open(sys.argv[2], "w", newline="\n"), indent=1)
    for c, v in r.items(): print(c, v["len"], {k: v[k] for k in ("UCY", "UCR", "AGY", "CCN")}); [print("   ", g) for g in v["genes"]]
