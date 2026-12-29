"""Build the protein panel used to hunt for closer relatives: data/hunt/panel.faa
Classes: SP (species 1 and 2), FL (Florida relatives: A merged, c1548, c4646, c1509), RF (17 mito genes from 1,090 genomes),
plus alpha-proteobacterial-like decoys are not needed: RF already sets the bar. Header: CLASS|tip|gene|n"""
import json, os, pickle
from collections import Counter
P = json.load(open("data/tree/pieces.json")); out = []; seen = set()
for pn in ("wide", "phyt"):
    for x in P[pn]:
        t = {"relA_core": "relA", "c1590": "relA"}.get(x["tip"], x["tip"]); c = "SP" if t.startswith("species") else "FL"
        if (t, x["gene"], x["seq"]) not in seen: seen.add((t, x["gene"], x["seq"])); out.append((c, t, x["gene"], x["seq"].replace("*", "X")))
# the joined cob fills relative A's gap
from Bio import SeqIO
from Bio.Seq import Seq
J = next(SeqIO.parse("data/q2/relative_a_joined.fa", "fasta")).seq.reverse_complement()
cob = max((o for f in range(3) for o in str(J[f:len(J) - (len(J) - f) % 3].translate(table=4)).split("*") if "HANGAS" in o or "GWALR" in o or len(o) == 383), key=len)
out.append(("FL", "relA", "cob", cob))
for k, (o, tx, d) in pickle.load(open("data/q2/refprots.pkl", "rb")).items():
    for g, s in d.items(): out.append(("RF", k, g, s))
os.makedirs("data/hunt", exist_ok=True)
with open("data/hunt/panel.faa", "w", newline="\n") as f:
    for i, (c, t, g, s) in enumerate(out): f.write(f">{c}|{t}|{g}|{i}\n{s}\n")
print(Counter(x[0] for x in out)); print("relA cob length", len(cob)); print({(x[1], x[2]): len(x[3]) for x in out if x[0] == "FL"})
