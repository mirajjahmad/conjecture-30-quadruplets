"""Contigs that sit near BOTH species 1 and species 2 but are neither: for each contig in identity/ACC.fa with >= 85% identity over >= 100 nt
to species 1 or 2, compare it position by position with both species in the same window (ungapped, best offset; indels end the window).
class: sp1 / sp2 = >= 97% to that one and closer to it; third = < 97% to both, or farther from each than they are from each other.
Output: data/hunt/kmer/third.tsv"""
import glob, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from queries import fasta
from identity import D
rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
R = fasta(f"{D}/ref.fa"); SP = {l: [x for k, s in R.items() if k.startswith(l) for x in (s, rc(s))] for l in ("species1", "species2")}


def best(q, refs):
    """Best ungapped placement (>= 90% of q inside the reference): (identity, matched reference bases)."""
    b = (0, "")
    for r in refs:
        off = {j - i for i in range(0, len(q) - 11, 3) for j in [r.find(q[i:i + 12])] if j >= 0}
        for o in off:
            i0, i1 = max(0, -o), min(len(q), len(r) - o)
            if i1 - i0 < .9 * len(q): continue
            m = sum(q[i] == r[i + o] for i in range(i0, i1)) / (i1 - i0)
            if m > b[0]: b = (m, "-" * i0 + r[i0 + o:i1 + o] + "-" * (len(q) - i1))
    return b


if __name__ == "__main__":
    rows = []
    for p in sorted(glob.glob(f"{D}/*.m8")):
        a = os.path.basename(p)[:-3]; S = fasta(f"{D}/{a}.fa")
        C = {x[0] for x in map(str.split, open(p)) if x[1].startswith("species") and float(x[2]) >= .85 and int(x[3]) >= 100}
        for c in sorted(C):
            q = S[c]; (i1, s1), (i2, s2) = best(q, SP["species1"]), best(q, SP["species2"])
            if not s1 or not s2: rows.append([a, c, len(q), f"{i1:.3f}", f"{i2:.3f}", "-", "-", "-", "-", "no ungapped window in both"]); continue
            v = [(x, y, z) for x, y, z in zip(q, s1, s2) if y != "-" and z != "-"]; d12 = sum(y != z for _, y, z in v); u = sum(x != y and x != z for x, y, z in v)
            o1 = sum(x == y != z for x, y, z in v); o2 = sum(x == z != y for x, y, z in v)
            k = "sp1" if i1 >= .97 and i1 > i2 else "sp2" if i2 >= .97 and i2 > i1 else "third" if min(i1, i2) >= .8 else "indel or edge, not classed"
            rows.append([a, c, len(q), f"{i1:.3f}", f"{i2:.3f}", f"{1 - d12 / len(v):.3f}", o1, o2, u, k])
    with open("data/hunt/kmer/third.tsv", "w", newline="\n") as f:
        f.write("run\tcontig\tlength\tid_species1\tid_species2\tid_species1_v_2_same_window\tshared_with_1_only\tshared_with_2_only\tunlike_both\tclass\n"); f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    from collections import Counter
    print(Counter((r[0], r[-1]) for r in rows))
    for r in rows:
        if r[-1] == "third" or r[0] == "SRR6854600": print(*r, sep="\t")
