"""Recruit read pairs around the Florida Keys relative contigs, growing outwards round by round.
usage: python src/bridge/recruit.py RUN ROUNDS   (needs data/sra/RUN_1.fastq, RUN_2.fastq)
A pair is recruited if either mate shares two or more sampled 31-mers with the growing set.
Low-complexity 31-mers (fewer than 12 distinct 3-mers) are ignored. After each round the
31-mers seen at least 3 times in newly recruited reads join the set. No codon information is used."""
import os, pickle, sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
K, STEP = 31, 16
CONTIGS = ["SRR24919650_1590", "SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919644_5844",
           "SRR24919650_29863", "SRR24919644_35477", "SRR24919645_15949", "SRR24919644_6427"]
_T = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(_T)[::-1]
kms = lambda s: (s[i:i + K] for i in range(len(s) - K + 1))
S = None
complex_ = lambda k: len({k[i:i + 3] for i in range(K - 2)}) >= 12


def init(p):
    global S
    S = pickle.load(open(p, "rb"))


def seqs(path, lo, hi):
    """Records whose header starts in [lo, hi): yields (spot id, seq). Reads the chunk in one go."""
    with open(path, "rb") as f:
        f.seek(lo); b = f.read(hi - lo + 4096)
    L = b.split(b"\n"); k = 0; pos = 0
    if lo:                                       # resync: '@SRR' header two lines above a '+' line
        pos = len(L[0]) + 1; k = 1
        while not (L[k][:4] == b"@SRR" and L[k + 2][:1] == b"+"): pos += len(L[k]) + 1; k += 1
    while pos < hi - lo and k + 3 < len(L):
        h, s, c, q = L[k:k + 4]
        if not h: return
        yield int(h[h.index(b".") + 1:h.index(b" ")]), s.strip().decode()
        pos += len(h) + len(s) + len(c) + len(q) + 4; k += 4


def hit(a):
    path, lo, hi = a; out = []
    for i, s in seqs(path, lo, hi):
        n = len(s) - K
        if n < 0: continue
        if sum(s[j:j + K] in S for j in (*range(0, n, STEP), n)) >= 2: out.append(i)
    return out


def grab(a):
    path, lo, hi, m = a
    return [(i, m, s) for i, s in seqs(path, lo, hi) if i in S]


def chunks(path, n=48):
    z = os.path.getsize(path); e = [z * k // n for k in range(n + 1)]
    return [(path, e[k], e[k + 1]) for k in range(n)]


def main(run, rounds):
    seq = {r.id: str(r.seq) for r in SeqIO.parse("data/q2/relatives.fa", "fasta")}
    ks = set()
    for c in CONTIGS:
        for s in (seq[c], rc(seq[c])): ks.update(k for k in kms(s) if complex_(k))
    F = [f"data/sra/{run}_{m}.fastq" for m in (1, 2)]; ids = set(); reads = {}; tmp = f"data/bridge/{run}.set.pkl"
    cnt = Counter()
    for r in range(rounds):
        pickle.dump(ks, open(tmp, "wb"))
        with ProcessPoolExecutor(16, initializer=init, initargs=(tmp,)) as p:
            new = {i for f in F for v in p.map(hit, chunks(f)) for i in v} - ids
        if not new: break
        if len(new) > 60000: print('round', r + 1, 'would add', len(new), 'pairs: stopping'); break
        pickle.dump(new, open(tmp, "wb"))
        with ProcessPoolExecutor(16, initializer=init, initargs=(tmp,)) as p:
            for k, f in enumerate(F):
                for v in p.map(grab, [(*c, k + 1) for c in chunks(f)]):
                    for i, m, s in v: reads[i, m] = s
        ids |= new
        for i in new:
            for m in (1, 2):
                s = reads.get((i, m), "")
                for x in (s, rc(s)): cnt.update(kms(x))
        ks = ks | {k for k, v in cnt.items() if v >= 3 and k not in ks and complex_(k)}
        print(run, "round", r + 1, "new pairs", len(new), "total", len(ids), "31-mers", len(ks), flush=True)
    pickle.dump(reads, open(f"data/bridge/{run}.reads.pkl", "wb")); os.remove(tmp)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
