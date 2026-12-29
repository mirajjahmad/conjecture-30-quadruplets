"""c4646 + c1548 + c1509 are one mitochondrial genome: write the linking contig(s), check order/spacing across two runs, locate genes.
Output: data/hunt/kmer/merged_c1548_c4646_c1509.fa , merged_genes.tsv"""
import os, subprocess, sys
sys.path.insert(0, os.path.dirname(__file__))
from queries import fasta
from identity import D, DM
from linkage import rc
a = rc(fasta(f"{D}/SRR20015801.fa")["SRR20015801_3547"]); b = fasta(f"{D}/SRR20015801.fa")["SRR20015801_761859"]; c = rc(fasta(f"{D}/SRR20015799.fa")["SRR20015799_4609"])
assert a[-30:] == b[:30]; j = a + b[30:]; print("SRR20015801_3547", len(a), "+ 761859", len(b), "- 30 =", len(j))
W = {x for x in (a[i:i + 31] for i in range(len(a) - 30))}
pos = {}
for i in range(len(a) - 30): pos.setdefault(a[i:i + 31], i)
sh = [(i, pos[c[i:i + 31]]) for i in range(len(c) - 30) if c[i:i + 31] in pos]; off = sorted({q - p for p, q in sh})
print("SRR20015799_4609 v SRR20015801_3547: shared 31-mers", len(sh), "of", len(c) - 30, "offsets", off[:12], "...", len(off))
P = "data/hunt/kmer/merged_c1548_c4646_c1509.fa"; open(P, "w", newline="\n").write(f">merged_SRR20015801_3547rc+761859 len={len(j)}\n{j}\n")
r = subprocess.run([DM, "blastx", "-q", P, "-d", "data/hunt/near", "--query-gencode", "4", "--masking", "0", "-p", "4", "--quiet", "-k", "0", "-e", "1e-5", "--very-sensitive", "-f", "6", "qstart", "qend", "sseqid", "pident", "length", "evalue"], capture_output=True, text=True)
g = {}
for l in r.stdout.splitlines():
    x = l.split("\t"); k = x[2].split("|")[2]
    if k not in g or float(x[5]) < float(g[k][5]): g[k] = x
with open("data/hunt/kmer/merged_genes.tsv", "w", newline="\n") as f:
    f.write("start\tend\tbest_protein\tidentity\taa\tevalue\n")
    for x in sorted(g.values(), key=lambda x: min(int(x[0]), int(x[1]))): print(*x); f.write("\t".join(x) + "\n")
