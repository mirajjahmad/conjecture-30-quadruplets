"""DNA-level comparison: the 1590 family (1590, 3561, 10546, 1671) against the 35477 family (35477 extended, 21891, 4880)."""
import pickle, json
from Bio import Align, SeqIO
from recruit import rc
seq = {r.id: str(r.seq) for r in SeqIO.parse("data/q2/relatives.fa", "fasta")}
E = pickle.load(open("data/bridge/SRR24919644.ends.pkl", "rb"))[0]; E6 = pickle.load(open("data/bridge/SRR24919650.ends.pkl", "rb"))[0]
A = Align.PairwiseAligner(mode="local", match_score=1, mismatch_score=-2, open_gap_score=-4, extend_gap_score=-1)
F = {k: seq[k] for k in ("SRR24919650_1590", "SRR24919644_3561", "SRR24919645_10546", "SRR24919646_1671", "SRR24919643_5155", "SRR24919646_3091", "SRR24919643_737", "SRR24919650_21891", "SRR24919645_4880")}
F["35477ext"] = E["35477_right"]; F["35477ext650"] = E6["35477_right"]
def cmp(a, b):
    r = []
    for d, y in (("+", F[b]), ("-", rc(F[b]))):
        x = A.align(F[a], y)
        if x.score > 24:
            x = x[0]; m = sum(p == q for p, q in zip(x[0], x[1])); al = x.aligned
            r.append((x.score, d, f"{100*m/len(x[0]):.1f}% of {len(x[0])}", (int(al[0][0][0]), int(al[0][-1][1]), len(F[a])), (int(al[1][0][0]), int(al[1][-1][1]), len(F[b]))))
    return max(r) if r else None
N = list(F)
for i, a in enumerate(N):
    for b in N[i + 1:]:
        r = cmp(a, b)
        if r: print(a[-6:], b[-9:], r)
