"""Summarise identity/*.m8. Each contig goes to its best lineage (highest bits); c1548, c4646 and c1509 are one genome, so a contig
spanning several of them counts for each. Alignments >= 100 nt only.
  same      >= 97% identity: that organism (or strain) is present
  between   80-97% over >= 150 nt and >= 60% of the contig: candidate different-but-close organism
Output: identity/contig_check.tsv (run x lineage), identity/between.tsv (each candidate contig, with sequence)"""
import glob, os, sys
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
from queries import fasta
from identity import D
b = open(f"{D}/between.tsv", "w", newline="\n"); b.write("run\tcontig\tlength\tbest_match\tidentity\taligned_nt\tref_start\tref_end\tsecond_match\tsequence\n")
with open(f"{D}/contig_check.tsv", "w", newline="\n") as f:
    f.write("run\tlineage\tsame_contigs\tsame_nt\tsame_identity\tbetween_contigs\n")
    for p in sorted(glob.glob(f"{D}/*.m8")):
        a = os.path.basename(p)[:-3]; S = fasta(f"{D}/{a}.fa"); H = defaultdict(dict)
        for l in open(p):
            x = l.split(); k = x[1].split("|")[0]
            if k not in H[x[0]] or float(x[10]) > float(H[x[0]][k][10]): H[x[0]][k] = x
        T = defaultdict(lambda: [0, 0, 0., 0])
        for q, v in H.items():
            o = sorted(v.values(), key=lambda x: -float(x[10])); x = o[0]; i, n = float(x[2]), int(x[3]); t = T[x[1].split("|")[0]]
            if i >= .97 and n >= 100:
                for y in o:
                    k, j, m = y[1].split("|")[0], float(y[2]), int(y[3])
                    if y is x or (j >= .97 and m >= 100 and {k, x[1].split("|")[0]} <= {"c1548", "c4646", "c1509"}): u = T[k]; u[0] += 1; u[1] += m; u[2] += j * m
            elif .80 <= i < .97 and n >= 150 and n >= .6 * int(x[4]):
                t[3] += 1; b.write("\t".join([a, q, x[4], x[1], x[2], x[3], x[7], x[8], f"{o[1][1]} {o[1][2]}" if len(o) > 1 else "-", S[q]]) + "\n")
        for l, t in sorted(T.items()):
            if t[0] or t[3]: f.write(f"{a}\t{l}\t{t[0]}\t{t[1]}\t{t[2] / t[1] if t[1] else 0:.4f}\t{t[3]}\n")
b.close()
