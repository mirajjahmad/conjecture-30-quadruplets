"""Find contigs in many samples that contain a given stretch (31-mers, both strands). usage: python src/trna/extend.py LISTFILE NAME=SEQ [NAME=SEQ..]"""
import sys
from concurrent.futures import ProcessPoolExecutor
from sample import load
from find import rc
def run(a):
    acc, Q = a; H, S = load(acc); o = []
    P = [(n, d, k.encode()) for n, s in Q.items() for d, t in (("+", s), ("-", rc(s))) for k in {t[i:i+25] for i in range(0, len(t) - 24, 6)}]
    for h, s in zip(H, S):
        for n, d, k in P:
            if k in s: o.append((acc, n, d, h.decode().split()[0], h.decode().split()[1], s.decode() if d == "+" else rc(s.decode()))); break
    return o
if __name__ == "__main__":
    A = [l.strip() for l in open(sys.argv[1]) if l.strip()]; Q = dict(x.split("=") for x in sys.argv[2:])
    with ProcessPoolExecutor(6) as ex:
        for r in ex.map(run, [(a, Q) for a in A]):
            for x in r: print(*x[:5], len(x[5]), x[5][:1500])
