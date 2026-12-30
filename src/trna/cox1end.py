"""What follows the 3' end of cox1 in each organism? (where A589, Av and a B607 relative carry the serine tRNA)
usage: python src/trna/cox1end.py [GENE]"""
import json, os, subprocess, sys
from ours import load
from find import F, model, rc
from show import fmt
G = sys.argv[1] if len(sys.argv) > 1 else "cox1"
J = load(); from Bio import SeqIO
J += [("cand", r.id, str(r.seq)) for r in SeqIO.parse("data/trna/cand.fa", "fasta")]
Q = {f"q{k}": (o, i, s) for k, (o, i, s) in enumerate(J)}
open("data/trna/tmp/a.fa", "w").write("".join(f">{q}\n{s}\n" for q, (_, _, s) in Q.items()))
subprocess.run([os.path.abspath("data/logan/tools/diamond/diamond.exe"), "blastx", "-q", "data/trna/tmp/a.fa", "-d", "data/trna/all", "-o", "data/trna/tmp/a.tsv", "--query-gencode", "4", "--masking", "0", "--comp-based-stats", "0", "-F", "15", "-e", "1e-3", "-k", "0", "--quiet", "-f", "6", "qseqid", "sseqid", "pident", "bitscore", "qstart", "qend", "sstart", "send", "slen"], check=True)
best = {}; f = F(model())
for l in open("data/trna/tmp/a.tsv"):
    q, s, p, b, qs, qe, ss, se, sl = l.split("\t"); qs, qe, ss, se, sl, b = int(qs), int(qe), int(ss), int(se), int(sl), float(b)
    if s.split("|")[2] == G and sl > (430 if G == "cox1" else 0) and se > sl - 25 and (q not in best or b > best[q][0]): best[q] = (b, qs, qe, sl - se, s, p)
for q, (b, qs, qe, tail, s, p) in best.items():
    o, i, z = Q[q]
    if qs > qe: z, qe = rc(z), len(z) - qe + 1
    d = z[qe:qe + 700]; print(f"{o:14} {i[:26]:26} cox end at {qe} (ref tail {tail} aa, {p}% {s}) then {len(z)-qe} nt left | {d[:260]}")
    for h in f.scan(z[max(0, qe - 60):qe + 700] , 8):
        if h["strand"] == "+" or 1: print("      tRNA at +", h["pos"] - min(60, qe), h["strand"], fmt(h))
