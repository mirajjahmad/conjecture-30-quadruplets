"""Build the joined contig (35477 extended + 10546 + 1590) and test every position of it against all raw reads.
usage: python src/bridge/join.py RUN [RUN ...]"""
import pickle, sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from Bio.Seq import Seq
from cobreads import TG, al
from recruit import chunks, seqs, rc
seq = {r.id: str(r.seq) for r in SeqIO.parse("data/q2/relatives.fa", "fasta")}
E = pickle.load(open("data/bridge/SRR24919650.ends.pkl", "rb"))[0]["35477_right"]
T5, N = seq["SRR24919645_10546"], seq["SRR24919650_1590"]
assert E[1002:] == T5[:65] and rc(T5)[:2976] == N[549:3525]
J = E[:1002] + T5 + rc(N[:549]); O0, O1 = 1002, 1067
IX = {}
for i in range(len(J) - 24): IX.setdefault(J[i:i + 25], i)
def scan(a):
    out = []
    for i, s in seqs(*a):
        for d, x in (("+", s), ("-", rc(s))):
            h = next((IX[x[j:j + 25]] - j for j in range(0, len(x) - 24, 8) if x[j:j + 25] in IX), None)
            if h is None: continue
            lo, hi = max(0, h), min(len(J), h + len(x)); mm = sum(p != q for p, q in zip(J[lo:hi], x[lo - h:hi - h]))
            out.append((i, d, lo, hi, mm, x, h)); break
    return out
if __name__ == "__main__":
    print("joined length", len(J), "| overlap used at", O0, O1)
    for f in range(3):
        p = str(Seq(rc(J)[f:len(J) - (len(J) - f) % 3]).translate(table=4))
        for o in p.split("*"):
            if len(o) > 50 and al.score(TG["species2"], o.replace("*", "X")) > 400:
                x = al.align(TG["species2"], o)[0]; print("cob in one open frame:", len(o), "aa; covers species 2 cob", x.aligned[0][0][0], "-", x.aligned[0][-1][1], "of", len(TG["species2"]), "identity %.0f%%" % (100 * sum(a == b for a, b in zip(x[0], x[1])) / len(x[0])))
    for run in sys.argv[1:]:
        R = {}
        with ProcessPoolExecutor(16) as ex:
            for m in (1, 2):
                for v in ex.map(scan, chunks(f"data/sra/{run}_{m}.fastq", 96)):
                    for r in v: R[r[0], m] = r[1:]
        good = {k: v for k, v in R.items() if v[3] <= 2 and v[2] - v[1] >= 60}
        cov = [0] * len(J); phys = [0] * len(J)
        for d, lo, hi, mm, x, h in good.values():
            for z in range(lo, hi): cov[z] += 1
        for i in {i for i, _ in good}:
            a, b = good.get((i, 1)), good.get((i, 2))
            if a and b and a[0] != b[0]:
                p, q = min(a[1], b[1]), max(a[2], b[2])
                if q - p < 1200:
                    for z in range(p, q): phys[z] += 1
        sp = [v for v in good.values() if v[1] <= O0 - 15 and v[2] >= O1 + 15]
        print(f"\n{run}: reads {len(good)}; single reads crossing the whole 65-nt overlap with 15+ nt each side: {len(sp)}, mismatches {Counter(v[3] for v in sp)}")
        print("  starts/ends of those reads:", sorted({(v[1], v[2]) for v in sp})[:12])
        print("  read pairs whose fragment crosses the overlap:", min(phys[O0:O1]), "| min read depth in overlap:", min(cov[O0 - 15:O1 + 15]))
        print("  read depth per 100 nt:", [round(sum(cov[z:z + 100]) / 100) for z in range(0, len(J), 100)])
        print("  lowest read depth over 700-1700:", min((cov[z], z) for z in range(700, 1700)), "lowest fragment depth:", min((phys[z], z) for z in range(700, 1700)))
        # disagreement in the crossing zone: reads placed there with > 2 mismatches
        bad = [v for v in R.values() if v[1] < O1 + 100 and v[2] > O0 - 100 and v[3] > 2]
        print("  reads placed in the zone with >2 mismatches (possible other organisms/variants):", len(bad), "vs good", sum(v[1] < O1 + 100 and v[2] > O0 - 100 for v in good.values()))
    with open("data/q2/relative_a_joined.fa", "w", newline="\n") as f: f.write(">relativeA_35477ext+10546+1590\n" + J + "\n")
