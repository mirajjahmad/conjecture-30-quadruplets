"""Pooled distances for the third close organism in SRR6854600 from unitigs.py output, same positions for all three pairs (ungapped windows).
Output: data/hunt/kmer/third_unitigs.tsv, third_unitigs.fa"""
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
from queries import fasta
from identity import D
from third import SP, best
a = "SRR6854600"; S = fasta(f"{D}/{a}.unitigs.fa")
C = sorted({x[0] for x in map(str.split, open(f"{D}/{a}.unitigs.m8")) if x[1].startswith("species") and float(x[2]) >= .84 and int(x[3]) >= 60})
T = [0] * 5; U = {}
with open("data/hunt/kmer/third_unitigs.tsv", "w", newline="\n") as f, open("data/hunt/kmer/third_unitigs.fa", "w", newline="\n") as g:
    f.write("unitig\tlength\tcompared_nt\tid_species1\tid_species2\tid_species1_v_2\tunlike_both\n")
    for c in C:
        q = S[c]; g.write(f">{c}\n{q}\n"); (i1, s1), (i2, s2) = best(q, SP["species1"]), best(q, SP["species2"])
        if min(i1, i2) < .8: print(c, len(q), "not comparable without gaps, left out"); f.write(f"{c}\t{len(q)}\t-\t-\t-\t-\t-\n"); continue
        v = [(x, y, z) for x, y, z in zip(q, s1, s2) if "-" not in (y, z)]; m = len(v); e1 = sum(x == y for x, y, z in v); e2 = sum(x == z for x, y, z in v); e12 = sum(y == z for x, y, z in v); u = sum(x != y and x != z for x, y, z in v)
        T = [p + q_ for p, q_ in zip(T, (m, e1, e2, e12, u))]; r = [c, len(q), m, f"{e1 / m:.3f}", f"{e2 / m:.3f}", f"{e12 / m:.3f}", u]; print(*r); f.write("\t".join(map(str, r)) + "\n")
    m, e1, e2, e12, u = T; r = ["POOLED", "-", m, f"{e1 / m:.4f}", f"{e2 / m:.4f}", f"{e12 / m:.4f}", u]; print(*r); f.write("\t".join(map(str, r)) + "\n")
