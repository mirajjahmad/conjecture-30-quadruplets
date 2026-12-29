"""Physical linkage between lineages: contigs matching two or more known contigs at >= 95% identity over >= 100 nt, and
exact end overlaps (>= 20 nt, either strand) between the long contigs matching c1548 / c4646 / c1509 in one run.
usage: linkage.py ACC [...]   reads identity/ACC.fa, ACC.m8   writes identity/linkage.tsv (appends rows for the given runs)"""
import os, sys
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
from queries import fasta
from identity import D
rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
if __name__ == "__main__":
    out = open(f"{D}/linkage.tsv", "w", newline="\n"); out.write("run\tkind\tdetail\n")
    def say(*r): print(*r, sep="\t"); out.write("\t".join(map(str, r)) + "\n")
    for a in sys.argv[1:]:
        S = fasta(f"{D}/{a}.fa"); H = defaultdict(dict)
        for l in open(f"{D}/{a}.m8"):
            q, t, i, n, ql, qs, qe, ts, te, ev, b = l.split()
            if float(i) >= .95 and int(n) >= 100: H[q].setdefault(t, (float(i), int(n), int(qs), int(qe), int(ts), int(te)))
        for q, v in H.items():
            if len({t.split("|")[0] for t in v}) > 1: say(a, "one contig, several lineages", f"{q} ({len(S[q])} nt): " + "; ".join(f"{t} {x[0]:.3f} over {x[1]} nt, contig {x[2]}-{x[3]}, query {x[4]}-{x[5]}" for t, x in v.items()))
        L = [q for q, v in H.items() if any(t.split("|")[0] in ("c1548", "c4646", "c1509") for t in v)]; E = {}
        for q in L: E[q, "+"] = S[q]; E[q, "-"] = rc(S[q])
        for (p, x), s in E.items():
            for (q, y), t in E.items():
                if p < q or (p == q and x == y == "+"):
                    for n in range(min(200, len(s) - 1, len(t) - 1), 19, -1):
                        if s[-n:] == t[:n]: say(a, "end overlap", f"{p}{x} [{','.join(H[p])}] -> {q}{y} [{','.join(H[q])}] {n} nt" + (" (circular)" if p == q else "")); break
