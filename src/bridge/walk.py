"""Walk outward from each contig end with recruited reads; report coverage, branches, stop reason.
usage: python src/bridge/walk.py RUN [RUN ...]  (several runs are pooled)"""
import pickle, sys
from collections import Counter
from Bio import SeqIO
from recruit import CONTIGS, rc

def table(reads, k):
    c = Counter()
    for s in reads:
        for x in (s, rc(s)):
            c.update(x[i:i + k] for i in range(len(x) - k + 1))
    return c

def walk(end, c, k, mincov=2, ratio=.2, limit=1500):
    # start from the outermost k-mer with support, trimming up to 60 nt of the contig end
    for trim in range(0, 60):
        x = end[len(end) - k - trim: len(end) - trim]
        if c[x] >= mincov: break
    else: return trim, "", [], "contig end has no read support", []
    out, cov, br, seen = "", [], [], {x}
    while len(out) < limit:
        o = sorted(((c[x[1:] + b], b) for b in "ACGT"), reverse=True)
        if o[0][0] < mincov: return trim, out, cov, f"coverage ran out ({o[0][0]})", br
        if o[1][0] >= mincov and o[1][0] >= ratio * o[0][0]:
            br.append((len(out), o[:2]))
            if o[1][0] >= .5 * o[0][0]: return trim, out, cov, "ambiguous fork", br
        x = x[1:] + o[0][1]
        if x in seen: return trim, out, cov, "repeat loop", br
        seen.add(x); out += o[0][1]; cov.append(o[0][0])
    return trim, out, cov, "limit", br

if __name__ == "__main__":
    seq = {r.id: str(r.seq) for r in SeqIO.parse("data/q2/relatives.fa", "fasta")}
    reads = []
    for run in sys.argv[1:]: reads += pickle.load(open(f"data/bridge/{run}.reads.pkl", "rb")).values()
    for k in (31, 41, 61):
        c = table(reads, k); print(f"\n== k={k}, {len(reads)} reads")
        for n in CONTIGS:
            for side, s in (("right", seq[n]), ("left", rc(seq[n]))):
                t, o, cov, why, br = walk(s, c, k)
                where = ""
                for m in CONTIGS:
                    for d, q in (("+", seq[m]), ("-", rc(seq[m]))):
                        hits = [i for i in range(len(o) - 30) if o[i:i + 31] in q]
                        if len(hits) > 5: where += f" ->{m[-9:]}{d}@{q.find(o[hits[0]:hits[0]+31])}"
                print(f"{n:22} {side:5} trim {t:2} +{len(o):4} nt cov {min(cov, default=0)}-{max(cov, default=0)} {why}; forks {br[-1:]}{where}")
                if ("1590" in n or "35477" in n) and k == 31: print("   ", o[:400])
