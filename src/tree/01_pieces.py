"""Tree step 1: decode every tip to protein pieces, remembering which residues are quadruplets.

Species 1/2: quad mode. Florida Keys contigs: unbiased mode. Table 4 for both.
Two alignment panels are compared: 'phyt' (Phytophthora only, what q2_relatives.ours() uses) and 'wide'
(five stramenopile genomes, no Florida contig and no species-1/2 sequence). Codon use is never used.
Run from the repo root with PYTHONPATH=src. Writes data/tree/pieces.json.
"""
import json, os, pickle, sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
sys.path.insert(0, "src/checks")
from q1_power import GENES, norm
from fsalign.analyse import PHYT, _job, codons, fasta, loci
from fsalign.core import Params
WIDE = ["MT267870", "MH259702", "AF288091", "NC_000946", "NC_045089"]
CORE = ["SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919644_5844", "SRR24919650_29863", "SRR24919644_35477"]


def contigs():
    rd = lambda p: [(r.id, str(r.seq)) for r in SeqIO.parse(p, "fasta")]
    fl = dict(rd("data/q2/relatives.fa")); S = {}
    S["species1"] = ("quad", [x for x in rd("data/species1_mito_contigs.fa") if x[0].startswith("ERR13828567_")])
    S["species2"] = ("quad", rd("data/SRR12108688_276365.fa") + rd("results/ws-c-2026-12-24-species2-extra-contigs.fa"))
    S["relA_core"] = ("unbiased", [(c, fl[c]) for c in CORE])
    for t, c in (("c1590", "SRR24919650_1590"), ("c1548", "SRR24919644_1548"), ("c4646", "SRR24919644_4646"), ("c1509", "SRR24919647_1509")):
        S[t] = ("unbiased", [(c, fl[c])])
    return S


if __name__ == "__main__":
    os.makedirs("data/tree", exist_ok=True)
    R = pickle.load(open("data/q2/refprots.pkl", "rb"))
    wide = [(f"{k}|{g}", g, s) for k, (o, t, d) in R.items() if k.split(".")[0] in WIDE for g, s in d.items() if g in GENES]
    panels = {"phyt": fasta(PHYT), "wide": wide}
    out = {}
    with ProcessPoolExecutor(24) as pool:
        for pn, P in panels.items():
            out[pn] = []
            for tip, (mode, cs) in contigs().items():
                p = Params(mode)
                for cid, nt in cs:
                    res = pool.map(_job, [(cid, nt, i, d, s, p) for i, d, s in P], chunksize=4)
                    alns = [(a, i if pn == "wide" else g) for r, (i, d, s) in zip(res, P) for a, g in r]
                    for a, g in loci(alns):
                        g = norm(g.split("|")[-1]) if pn == "wide" else norm(g)
                        if g not in GENES: continue
                        us = codons(a); s, e = a.fwd(a.start, a.end)
                        out[pn].append(dict(tip=tip, gene=g, contig=cid, ref=a.prot_id, score=a.score, span=[s, e], strand=a.strand, ident=round(a.identity, 3),
                            seq="".join("X" if u.shift or u.aa == "*" else u.aa for u in us), quad=[k for k, u in enumerate(us) if u.quad],
                            shifts=sum(bool(u.shift) for u in us), stops=sum(u.aa == "*" for u in us)))
    json.dump(out, open("data/tree/pieces.json", "w", newline="\n"), indent=0)
    for pn, v in out.items():
        print("\nPANEL", pn); D = defaultdict(list)
        for x in v: D[x["tip"], x["gene"]].append(x)
        for (t, g), xs in D.items():
            print(f"{t:10}{g:6}", "; ".join(f"{x['contig'].split('_')[-1]}:{x['span'][0]}-{x['span'][1]}{x['strand']} {len(x['seq'])}aa id{x['ident']} q{len(x['quad'])} fs{x['shifts']} st{x['stops']} [{x['ref'][:9]}]" for x in xs))
