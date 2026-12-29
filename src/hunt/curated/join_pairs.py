"""Read pairs that bridge a join: one mate placed left of it, the other right, facing each other. usage: python src/hunt/curated/join_pairs.py JOINED.fa JOIN_POS R1 R2 [CONTROL_POS...]
Control positions inside a contig show how many bridging pairs to expect."""
import gzip, sys
sys.path.insert(0, "src/tree"); from common import fa
s = next(iter(fa(sys.argv[1]).values())); K = {}
for i in range(len(s) - 30): K.setdefault(s[i:i + 31], i)
rc = lambda x: x[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
def place(l):
    for q, st in ((l, "+"), (rc(l), "-")):
        for i in range(0, len(q) - 30, 15):
            if q[i:i + 31] in K:
                a = K[q[i:i + 31]] - i; x = max(a, 0); y = min(a + len(q), len(s)); m = sum(s[c] == q[c - a] for c in range(x, y))
                return (x, y, st) if y - x >= 40 and m / (y - x) >= 0.97 else None
P = []
with gzip.open(sys.argv[3], "rt") as A, gzip.open(sys.argv[4], "rt") as B:
    for k, (a, b) in enumerate(zip(A, B)):
        if k % 4 == 1 and (p := place(a.strip())) and (q := place(b.strip())): P.append((p, q))
P = [(f, r) for p, q in P for f, r in [(p, q) if p[2] == "+" else (q, p)] if f[2] == "+" and r[2] == "-" and 0 < r[1] - f[0] < 1500]
d = sorted(r[1] - f[0] for f, r in P); print("proper pairs", len(P), "median insert", d[len(d) // 2] if d else None)
for J in map(int, [sys.argv[2], *sys.argv[5:]]):
    w = [(f[0], r[1]) for f, r in P if f[0] < J - 20 and r[1] > J + 20]; print("position", J, "bridging pairs", len(w), w[:8])
