"""Find every raw read that encodes cytochrome b, without starting from contig ends.
Six-frame translation (code 4); a frame passes with two non-overlapping 4-aa matches on one diagonal
(or 6 aa in a row) to any cob target, then BLOSUM62 local score >= 60 against the best target.
Known cob regions act as the positive control. Placement is on species-1 coordinates.
usage: python src/bridge/cobreads.py RUN"""
import json, os, pickle, sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.Data import CodonTable
from recruit import chunks, seqs, rc
T = "data/bridge/cob_targets.faa"
tb = CodonTable.unambiguous_dna_by_id[4]; C = dict(tb.forward_table); C.update({s: "*" for s in tb.stop_codons})
IDX = defaultdict(list); TG = {}
for r in SeqIO.parse(T, "fasta"):
    TG[r.id] = str(r.seq).replace("*", "X")
    for i in range(len(r.seq) - 3): IDX[TG[r.id][i:i + 4]].append((r.id, i))
al = Align.PairwiseAligner(mode="local", open_gap_score=-11, extend_gap_score=-1)
al.substitution_matrix = substitution_matrices.load("BLOSUM62")

def scan(a):
    out = []; g = C.get
    for i, s in seqs(*a):
        for d, x in (("+", s), ("-", rc(s))):
            for f in range(3):
                p = "".join([g(x[j:j + 3], "X") for j in range(f, len(x) - 2, 3)])
                D = {}; ok = False
                for j in range(len(p) - 3):
                    for t, k in IDX.get(p[j:j + 4], ()):
                        q = (t, k - j); v = D.get(q)
                        if v is None: D[q] = [j, 1]
                        elif j - v[0] >= 4 or v[1] >= 2: ok = True
                        else: v[1] += 1
                    if ok: break
                if ok:
                    sc, t = max((al.score(q, p), t) for t, q in TG.items())
                    if sc >= 60:
                        A = al.align(TG[t], p)[0].aligned
                        out.append((i, d + str(f), t, sc, int(A[0][0][0]), int(A[0][-1][1]), p, x))
    return out

if __name__ == "__main__":
    run = sys.argv[1]; H = []
    with ProcessPoolExecutor(18) as ex:
        for m in (1, 2):
            for v in ex.map(scan, chunks(f"data/sra/{run}_{m}.fastq", 144)): H += [(m, *h) for h in v]
            print(run, "mate", m, "cob reads so far", len(H), flush=True)
    pickle.dump(H, open(f"data/bridge/{run}.cob.pkl", "wb"))
