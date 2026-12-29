"""Do raw reads of SRR17458640 cross the join of the two plastic-biofilm contigs? Reads sharing 31-mers with the joined sequence are placed by their first shared 31-mer and compared base by base.
usage: PYTHONPATH="src;src/tree" python -I ... -> python src/hunt/curated/join_reads.py JOINED.fa JOIN_POS R1.fastq.gz R2.fastq.gz"""
import gzip, sys
sys.path.insert(0, "src/tree"); from common import fa
s = next(iter(fa(sys.argv[1]).values())); J = int(sys.argv[2]); K = {}
for i in range(len(s) - 30): K.setdefault(s[i:i + 31], i)
rc = lambda x: x[::-1].translate(str.maketrans("ACGTN", "TGCAN")); cov = [0] * len(s); span = []; n = used = 0
for f in sys.argv[3:]:
    with gzip.open(f, "rt") as h:
        for k, l in enumerate(h):
            if k % 4 != 1: continue
            n += 1; l = l.strip()
            for q in (l, rc(l)):
                p = next(((K[q[i:i + 31]], i) for i in range(0, len(q) - 30, 15) if q[i:i + 31] in K), None)
                if not p: continue
                a = p[0] - p[1]; x = max(a, 0); y = min(a + len(q), len(s)); m = sum(s[c] == q[c - a] for c in range(x, y))
                if y - x >= 60 and m / (y - x) >= 0.97:
                    used += 1
                    for c in range(x, y): cov[c] += 1
                    if x <= J - 15 and y >= J + 15: span.append((x, y, round(m / (y - x), 3)))
                break
print("reads", n, "placed", used, "mean depth", round(sum(cov) / len(s), 2), "bases without a read", cov.count(0)); print("reads crossing", J, len(span)); [print(x) for x in span]
z = [i for i, c in enumerate(cov) if c == 0]; print("gaps", [(i) for i in z if i - 1 not in set(z)][:20])
