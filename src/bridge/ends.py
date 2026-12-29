"""Unfiltered search at the open ends: every read holding any exact 25-mer from the last 60 nt of an end.
usage: python src/bridge/ends.py RUN ROUNDS  -> grows each end round by round, printing coverage and forks"""
import pickle, sys
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from recruit import chunks, seqs, rc
from walk import table, walk
K = 25
def scan(a):
    (path, lo, hi), S, m = a; out = []
    for i, s in seqs(path, lo, hi):
        w = [s[j:j + K] for j in range(0, len(s) - K + 1, 4)]     # any shared stretch of 28+ nt is caught
        for e, ks in S.items():
            if not ks.isdisjoint(w): out.append((e, i, m, s))
    return out
def main(run, rounds):
    seq = {r.id: str(r.seq) for r in SeqIO.parse("data/q2/relatives.fa", "fasta")}
    ends = {"1590_right": seq["SRR24919650_1590"], "1590_left": rc(seq["SRR24919650_1590"]),
            "35477_right": seq["SRR24919644_35477"], "35477_left": rc(seq["SRR24919644_35477"]),
            "5844_right": seq["SRR24919644_5844"], "5844_left": rc(seq["SRR24919644_5844"]),
            "29863_right": seq["SRR24919650_29863"], "29863_left": rc(seq["SRR24919650_29863"])}
    start = {e: len(s) for e, s in ends.items()}; pool = {e: {} for e in ends}; live = set(ends)
    for r in range(rounds):
        S = {}
        for e in live:
            t = ends[e][-60:]; v = {t[i:i + K] for i in range(len(t) - K + 1)}
            S[e] = v | {rc(x) for x in v}
        with ProcessPoolExecutor(16) as p:
            jobs = [(c, S, m) for m in (1, 2) for c in chunks(f"data/sra/{run}_{m}.fastq")]
            for v in p.map(scan, jobs):
                for e, i, m, s in v: pool[e][i, m] = s
        for e in sorted(live):
            t, o, cov, why, br = walk(ends[e], table(pool[e].values(), 31), 31, ratio=.2)
            print(f"round {r+1} {e:12} reads {len(pool[e]):6} trim {t} +{len(o)} cov {cov[:3]}..{cov[-3:]} {why} {br[-1:]}", flush=True)
            if len(o) < 5: live.discard(e)
            else: ends[e] = ends[e][:len(ends[e]) - t] + o
        if not live: break
    for e in ends: print(e, "added", len(ends[e]) - start[e], ends[e][start[e]-20:])
    pickle.dump((ends, start, pool), open(f"data/bridge/{run}.ends.pkl", "wb"))
if __name__ == "__main__": main(sys.argv[1], int(sys.argv[2]))
