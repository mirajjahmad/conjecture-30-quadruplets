"""Reference-free check, independent of fsalign.

Read the reverse complement of the species-2 contig with a rule that one codon pair
(XYT/XYC or XYA/XYG) consumes four bases, and total the DNA in non-overlapping
stop-free walks of at least 600 nt. Stops: TAA, TAG. Run from the repository root.
"""
from itertools import product
from Bio import SeqIO

STOPS = {"TAA", "TAG"}
s = str(next(SeqIO.parse("data/SRR12108688_276365.fa", "fasta")).seq.reverse_complement())
n = len(s)


def cover(fam, min_len=600):
    end = [0] * (n + 5)
    for i in range(n - 1, -1, -1):
        c = s[i:i + 3]
        if len(c) < 3 or c in STOPS:
            end[i] = i
            continue
        j = i + (4 if c in fam else 3)
        end[i] = end[j] if j <= n - 3 else min(j, n)
    used, segs = [False] * n, []
    for i in sorted(range(n), key=lambda i: i - end[i]):
        if end[i] - i < min_len:
            break
        if any(used[i:end[i]:10]):
            continue
        used[i:end[i]] = [True] * (end[i] - i)
        segs.append((i, end[i]))
    return sum(b - a for a, b in segs), sorted(segs)


print("triplet only", cover(set()))
res = []
for a, b in product("ACGT", repeat=2):
    for y in ("TC", "AG"):
        res.append((cover({a + b + y[0], a + b + y[1]})[0], f"{a}{b}{y[0]}/{y[1]}"))
for r in sorted(res, reverse=True):
    print(*r)
