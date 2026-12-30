"""Whole samples: (a) walk the Logan assembly graph outwards from each known contig and list tRNA genes on what is reached,
(b) find every tRNA gene in the sample whose anticodon could read a UCN or UAG codon (NGA, CTA).
usage: python src/trna/sample.py WORKERS [ACC ...]   output: data/trna/runs/ACC.json"""
import io, json, os, re, sys, time, urllib.request
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np, zstandard
from Bio import SeqIO
from find import F, model, rc
RAW = "data/logan/raw"; URL = "https://logan-pub.s3.amazonaws.com/c/{0}/{0}.contigs.fa.zst"; OUT = "data/trna/runs"
L = re.compile(rb"L:([+-]):(\d+):([+-])"); HOPS, MAXN = 8, 400
def targets():
    T = defaultdict(dict)
    for r in SeqIO.parse("results/hunt-2026-12-29/new_organisms.fa", "fasta"):
        if re.match(r"[SE]RR\d+_\d+$", r.id): a, i = r.id.split("_"); T[a][int(i)] = r.description.split("=")[1]
    for c in ("SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919644_5844", "SRR24919650_29863", "SRR24919645_10546", "SRR24919650_1590"): a, i = c.split("_"); T[a][int(i)] = "relA"
    for c in ("SRR20015801_3547", "SRR20015801_761859"): a, i = c.split("_"); T[a][int(i)] = "mx"
    for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta"): a, i = r.id.split("_")[:2]; T[a][int(i)] = "species1"
    for r in [*SeqIO.parse("data/SRR12108688_276365.fa", "fasta"), *SeqIO.parse("results/ws-c-2026-12-24-species2-extra-contigs.fa", "fasta")]: a, i = r.id.split("_")[:2]; T[a][int(i)] = "species2"
    return T
CODE = np.full(256, 4, np.uint8)
for k, b in enumerate(b"ACGT"): CODE[b] = k
def loops(x):
    """start of candidate anticodon loops: T33, anticodon NGA or CTA, purine 37, >= 4 of 5 stem pairs (GU allowed)"""
    n = len(x) - 12
    at = lambda k: x[k:k + n]      # stem 0-4, loop 5-11, stem 12-16
    n = len(x) - 17; m = (at(6) == 3) & (at(9) == 0) & ((at(8) == 2) | ((at(7) == 1) & (at(8) == 3))) & ((at(10) == 0) | (at(10) == 2))
    p = np.flatnonzero(m); P = np.zeros((5, 5), np.int8)
    for a, b in ((0, 3), (3, 0), (2, 1), (1, 2), (2, 3), (3, 2)): P[a, b] = 1
    return p[sum(P[x[p + k], x[p + 16 - k]] for k in range(5)) >= 4] + 5
def load(a):
    f = f"{RAW}/{a}.contigs.fa.zst"
    if not os.path.exists(f):
        for t in range(4):
            try:
                with urllib.request.urlopen(URL.format(a), timeout=120) as r, open(f + ".part", "wb") as o:
                    while b := r.read(1 << 22): o.write(b)
                os.replace(f + ".part", f); break
            except Exception as e:
                if t == 3: raise
                time.sleep(5)
    H, S = [], []; s = []
    for l in io.BufferedReader(zstandard.ZstdDecompressor().stream_reader(open(f, "rb"), read_across_frames=True), 1 << 22):
        if l[:1] == b">":
            if H: S.append(b"".join(s))
            H.append(l); s = []
        else: s.append(l.strip())
    S.append(b"".join(s)); return H, S
def run(a):
    t0 = time.time(); T = targets().get(a, {}); H, S = load(a); f = F(model()); idx = {}
    for k, h in enumerate(H): idx[int(h.split(None, 1)[0].rsplit(b"_", 1)[1])] = k
    ka = lambda i: float(re.search(rb"ka:f:([\d.]+)", H[idx[i]]).group(1)); out = {"acc": a, "contigs": len(H), "walk": {}, "ucn": []}
    for i, o in T.items():
        if i not in idx: print(a, i, "missing"); continue
        seen = {i: 0}; q = [i]
        while q and len(seen) < MAXN:
            c = q.pop(0)
            if seen[c] >= HOPS: continue
            for _, b, _ in L.findall(H[idx[c]]):
                b = int(b)
                if b not in seen and b in idx: seen[b] = seen[c] + 1; q.append(b)
        k0 = ka(i); W = []
        for c, d in seen.items():
            s = S[idx[c]].decode(); W.append({"c": c, "hop": d, "len": len(s), "ka": ka(c), "t": [{**h} for h in f.scan(s, 12)] if len(s) >= 70 else []})
        out["walk"][str(i)] = {"org": o, "ka": k0, "len": len(S[idx[i]]), "reached": W}
    # (b) in blocks of contigs
    ids = [int(h.split(None, 1)[0].rsplit(b"_", 1)[1]) for h in H]; k = 0
    while k < len(S):
        n = 0; k1 = k
        while k1 < len(S) and n < 5e7: n += len(S[k1]) + 1; k1 += 1
        blk = b"N".join(S[k:k1]); st = np.cumsum([0] + [len(s) + 1 for s in S[k:k1]])
        for sd in "+-":
            z = blk if sd == "+" else blk.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]
            for i in loops(CODE[np.frombuffer(z, np.uint8)]):
                w = z[max(0, i - 40):i + 80].decode(); h = f.at(w, min(i, 40))
                if h and h["score"] >= 14 and "N" not in h["seq"]:
                    g = i if sd == "+" else len(blk) - 1 - i; c = int(np.searchsorted(st, g, "right")) - 1
                    out["ucn"].append({**h, "strand": sd, "c": ids[k + c], "clen": len(S[k + c]), "ka": ka(ids[k + c])})
        k = k1
    json.dump(out, open(f"{OUT}/{a}.json", "w")); return a, len(H), sum(map(len, S)) / 1e6, len(out["ucn"]), time.time() - t0
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); A = sys.argv[2:] or [a for a in sorted(targets())]; A = [a for a in A if not os.path.exists(f"{OUT}/{a}.json")]
    with ProcessPoolExecutor(int(sys.argv[1]), max_tasks_per_child=1) as ex:
        for f in [ex.submit(run, a) for a in A]:
            try: print("%s contigs %d Mb %.0f UCN/UAG-type tRNA %d, %.0f s" % f.result(), flush=True)
            except Exception as e: print("FAILED", type(e), str(e)[:200], flush=True)
