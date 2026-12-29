"""Identity of candidate contigs to every known organism, one by one (species 1, species 2, relA, mx, M2, H, A589, B607, C715, D275, E263, Labyrinthula).
usage: PYTHONPATH="src;src/tree;src/hunt" python src/hunt/curated/versus.py FASTA [GENE_MIN_AA=60]     needs data/hunt/curated/place/pieces.json (place.py pieces)"""
import json, os, subprocess, sys
from collections import defaultdict
from Bio.Seq import Seq
from fsalign.analyse import fasta
import scan
B = scan.BASE; DB = B + "/known"; mn = int(sys.argv[2]) if len(sys.argv) > 2 else 60
if not os.path.exists(DB + ".dmnd"):
    with open(DB + ".faa", "w", newline="\n") as f:
        n = 0
        for h, _, s in fasta("data/hunt/near.faa"):
            c = h.split("|")
            if c[1] in ("species1", "species2", "relA", "mx"): n += 1; f.write(f">{c[1]}|{c[2]}|{n}\n{s}\n")
        for b, i, g, st, sc, us in json.load(open(B + "/place/pieces.json")):
            n += 1; s = "".join(str(Seq(u[1][:3]).translate(table=4)) if len(u[1]) >= 3 else "X" for u in us).replace("*", "X")
            f.write(f">{b}|{g}|{n}\n{s}\n")
        for h, _, s in fasta("data/q2/refs.faa"):
            if "MT267870" in h: n += 1; f.write(f">Labyrinthula|{h.split('|')[-1]}|{n}\n{s}\n")
    subprocess.run([scan.DMND, "makedb", "--in", DB + ".faa", "-d", DB, "--quiet"], check=True)
r = subprocess.run([scan.DMND, "blastx", "-q", sys.argv[1], "-d", DB, "--query-gencode", "4", "--masking", "0", "--comp-based-stats", "0", "-k", "0", "--very-sensitive", "-p", "2", "-e", "1e-3", "--quiet",
    "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "bitscore"], capture_output=True, text=True, check=True).stdout
T = defaultdict(dict)
for l in r.splitlines():
    q, s, pi, ln, b = l.split("\t"); t, g, _ = s.split("|"); k = T[(q, g)]
    if int(ln) >= mn and float(b) > k.get(t, (0,))[0]: k[t] = (float(b), float(pi), int(ln))
for (q, g), k in sorted(T.items()):
    if k: print(q[:34], g, " ".join(f"{t}:{p:.0f}%/{n}({b:.0f})" for t, (b, p, n) in sorted(k.items(), key=lambda x: -x[1][0])))
