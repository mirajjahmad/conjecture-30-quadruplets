"""tRNA genes in species 1, 2, their relatives and four whole labyrinthulid genomes. usage: python src/trna/ours.py"""
import json, sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from find import F, model
AA = {}
for i, a in enumerate("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"): AA["TCAG"[i//16] + "TCAG"[i//4%4] + "TCAG"[i%4]] = a
from find import rc
aa = lambda ac: AA.get(rc(ac), "?")
R = lambda p, f="fasta": [(r.id, str(r.seq).upper()) for r in SeqIO.parse(p, f)]
def load():
    J = [("species1", i, s) for i, s in R("data/species1_mito_contigs.fa") if i.startswith("ERR13828567_")]
    J += [("species2", i, s) for p in ("data/SRR12108688_276365.fa", "results/ws-c-2026-12-24-species2-extra-contigs.fa") for i, s in R(p)]
    rel = dict(R("data/q2/relatives.fa")); J += [("relA", c, rel[c]) for c in ("SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919644_5844", "SRR24919650_29863")] + [("relA", i, s) for i, s in R("data/q2/relative_a_joined.fa")]
    J += [("mx", i, s) for i, s in R("data/hunt/kmer/merged_c1548_c4646_c1509.fa")]
    J += [(r.description.split("organism=")[1], r.id, str(r.seq).upper()) for r in SeqIO.parse("results/hunt-2026-12-29/new_organisms.fa", "fasta")]
    nm = {"MT267870": "Labyrinthula", "MH259702": "Aurantiochytrium", "AF288091": "Thraustochytrium", "KU183024": "Schizochytrium"}
    J += [(nm[i.split(".")[0]], i, s) for i, s in R("data/hunt/trna_out.gb", "gb") if i.split(".")[0] in nm]
    return J
def run(a): o, i, q, c = a; return o, i, len(q), F(model()).scan(q, c)
if __name__ == "__main__":
    J = load(); T = defaultdict(list); nt = defaultdict(int)
    with ProcessPoolExecutor(20) as ex:
        for o, i, n, H in ex.map(run, [(*j, 6) for j in J]):
            nt[o] += n; T[o] += [{**h, "contig": i, "aa": aa(h["ac"]), "clen": n} for h in H]
    json.dump(T, open("data/trna/ours.json", "w"), indent=1)
    for o, v in T.items():
        seen = {}; [seen.setdefault(h["seq"], h) for h in sorted(v, key=lambda h: -h["score"])]
        print(f"{o:16} {nt[o]:6} nt  {len(seen)} distinct:", " ".join(f"{h['aa']}({h['ac'].replace('T','U')}){'' if h['score']>=14 else '?%.0f'%h['score']}" for h in sorted(seen.values(), key=lambda h: h["aa"] + h["ac"])))
