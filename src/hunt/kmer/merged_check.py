"""Independent test of the merged genome (built from Xiamen contigs only): do contigs from other studies cover it and cross the joins?
Output: data/hunt/kmer/merged_check.tsv"""
import os, shutil, subprocess, sys
sys.path.insert(0, os.path.dirname(__file__))
from queries import fasta
from identity import D, MM
G = "data/hunt/kmer/merged_c1548_c4646_c1509.fa"; g = next(iter(fasta(G).values())); Q = f"{D}/mc.fa"; W = f"{D}/tmp_mc"
FL = [f"SRR249196{i}" for i in (43, 44, 45, 46, 47, 49, 50, 52, 53, 55, 56)]; n = 0
with open(Q, "w", newline="\n") as f:
    for a in FL + ["SRR23680744", "SRR6854589"]: f.writelines(f">{q}\n{s}\n" for q, s in fasta(f"{D}/{a}.fa").items())
R = fasta("data/q2/relatives.fa")
with open(f"{D}/mk.fa", "w", newline="\n") as f: f.writelines(f">{k}\n{R[c]}\n" for k, c in (("c4646", "SRR24919644_4646"), ("c1548", "SRR24919644_1548"), ("c1509", "SRR24919647_1509")))
def ms(q):
    subprocess.run([MM, "easy-search", q, G, f"{D}/mc.m8", W, "--search-type", "3", "--threads", "4", "-v", "1", "-s", "7.5", "-e", "1e-5", "--format-output", "query,fident,alnlen,qlen,tstart,tend"], check=True); shutil.rmtree(W, ignore_errors=True)
    return [(x[0], float(x[1]), int(x[2]), int(x[3]), *sorted((int(x[4]), int(x[5])))) for x in map(str.split, open(f"{D}/mc.m8"))]
K = {k[0]: k for k in sorted(ms(f"{D}/mk.fa"), key=lambda x: x[2])}; print({k: v[1:] for k, v in K.items()})
H = [h for h in ms(Q) if h[1] >= .96 and h[2] >= 100]
with open("data/hunt/kmer/merged_check.tsv", "w", newline="\n") as f: f.write("contig\tidentity\taligned\tlength\tstart\tend\n"); f.writelines("\t".join(map(str, h)) + "\n" for h in sorted(H, key=lambda h: h[4]))
for nm, sel in (("Florida", lambda q: q[:11] in FL), ("Botrylloides", lambda q: q.startswith("SRR23680744")), ("Red Sea etc biofilm", lambda q: q.startswith("SRR6854589"))):
    c = [0] * (len(g) + 1); h = [x for x in H if sel(x[0])]
    for x in h:
        for i in range(x[4], x[5] + 1): c[i] = 1
    gaps, s = [], None
    for i in range(1, len(g) + 2):
        z = i <= len(g) and not c[i]
        if z and s is None: s = i
        if not z and s: gaps.append((s, i - 1)); s = None
    print(nm, len(h), "contigs cover", sum(c), "of", len(g), "| gaps", gaps)
    for lo, hi, w in ((K["c4646"][5], K["c1548"][4], "c4646 -> c1548"), (K["c1548"][5], K["c1509"][4], "c1548 -> c1509")): print("  between", w, lo, hi, "longest contigs overlapping the interval:", [(x[0], x[4], x[5], round(x[1], 3)) for x in sorted(h, key=lambda x: -x[2]) if x[4] < hi and x[5] > lo][:5])
for x in ("mc.fa", "mk.fa", "mc.m8"): os.remove(f"{D}/{x}")
