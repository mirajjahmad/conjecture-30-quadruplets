"""Join recruited reads: (1) read pairs linking contigs, (2) de Bruijn unitigs at several k.
usage: python src/bridge/assemble.py RUN   -> prints links and unitigs; writes data/bridge/RUN.k*.fa"""
import pickle, sys
from collections import Counter, defaultdict
from Bio import SeqIO
from recruit import CONTIGS, rc


def unitigs(reads, k, mincov):
    c = Counter()
    for s in reads:
        for x in (s, rc(s)):
            c.update(x[i:i + k] for i in range(len(x) - k + 1))
    G = {x for x, v in c.items() if v >= mincov and "N" not in x}
    # clip branches with < 10% of the strongest sibling (sequencing errors)
    out = {}
    def nxt(x):
        v = [(c[x[1:] + b], x[1:] + b) for b in "ACGT" if x[1:] + b in G]
        if not v: return []
        m = max(v)[0]
        return [y for n, y in v if n >= .1 * m]
    N = {x: nxt(x) for x in G}
    P = defaultdict(list)
    for x, v in N.items():
        for y in v: P[y].append(x)
    seen, U = set(), []
    for x in G:
        if x in seen: continue
        path = [x]; loc = {x}
        for step in ("f", "b"):
            y = x
            while True:
                n = N[y] if step == "f" else P[y]
                if len(n) != 1: break
                z = n[0]
                if z in loc or len(P[z] if step == "f" else N[z]) != 1: break
                loc.add(z); path = path + [z] if step == "f" else [z] + path; y = z
        s = path[0] + "".join(p[-1] for p in path[1:])
        seen |= loc | {rc(p) for p in path}
        U.append((len(s), sum(c[p] for p in path) / len(path) / 1, s))
    return sorted(U, reverse=True)


if __name__ == "__main__":
    run = sys.argv[1]; R = pickle.load(open(f"data/bridge/{run}.reads.pkl", "rb"))
    seq = {r.id: str(r.seq) for r in SeqIO.parse("data/q2/relatives.fa", "fasta")}
    idx = defaultdict(set)
    for n in CONTIGS:
        for d, s in (("+", seq[n]), ("-", rc(seq[n]))):
            for i in range(len(s) - 30): idx[s[i:i + 31]].add((n[-6:], d, i))
    def place(s):
        v = Counter((n, d) for i in range(0, len(s) - 30, 5) for n, d, _ in idx.get(s[i:i + 31], ()))
        return {x for x, k in v.items() if k >= 3}
    L = Counter(); ids = {i for i, _ in R}
    for i in ids:
        a, b = place(R.get((i, 1), "")), place(R.get((i, 2), ""))
        for x in {n for n, _ in a}:
            for y in {n for n, _ in b}:
                if x != y: L[tuple(sorted((x, y)))] += 1
    print("pairs", len(ids), "| read pairs linking different contigs:", dict(L.most_common(15)))
    reads = [s for s in R.values()]
    for k, m in ((41, 3), (61, 3), (81, 2)):
        U = unitigs(reads, k, m)
        with open(f"data/bridge/{run}.k{k}.fa", "w", newline="\n") as f:
            for j, (n, d, s) in enumerate(U):
                if n >= 200: f.write(f">{run}_k{k}_{j} len={n} depth={d:.1f}\n{s}\n")
        print(f"\nk={k}: unitigs >=300 nt")
        for j, (n, d, s) in enumerate(U):
            if n < 300: break
            h = {}
            for q in CONTIGS:
                t = [i for i in range(n - 30) for (c, dd, _) in idx.get(s[i:i + 31], ()) if c == q[-6:]]
                if len(t) > 30: h[q[-6:]] = (min(t), max(t) + 31)
            print(j, n, round(d, 1), dict(sorted(h.items(), key=lambda t: t[1])))
