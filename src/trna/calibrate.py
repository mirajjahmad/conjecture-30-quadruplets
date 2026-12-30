"""Train on annotated stramenopile mt tRNAs from half the genera, test on whole genomes of the other half plus shuffled copies.
usage: python src/trna/calibrate.py"""
import gzip, json, os, random, sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from Bio.Seq import Seq
from find import F, MODEL, train
OK = set("ACGT")
def shuf(q, rng):   # keeps dinucleotide-ish composition: shuffles 2-mers
    x = [q[i:i+2] for i in range(0, len(q), 2)]; rng.shuffle(x); return "".join(x)
def run(a):
    k, q, M, cut = a; return k, F(M).scan(q, cut)
if __name__ == "__main__":
    os.makedirs("data/trna", exist_ok=True); R = {}
    for l in open("data/refseq/trna_features.jsonl", encoding="utf-8"):
        d = json.loads(l)
        if "Stramenopiles" in d["lineage"]: R[d["accession"]] = d
    gen = {}; [gen.setdefault(d["organism"].split()[0], []).append(a) for a, d in R.items()]
    G = sorted(gen); random.Random(1).shuffle(G); tr = set(G[::2]); big = {"Cafeteria", "Cafileria", "Proteromonas"}; tr -= big
    S = sorted({t["seq"].upper() for g in tr for a in gen[g] for t in R[a]["trnas"] if t["seq"] and 60 <= len(t["seq"]) <= 100 and set(t["seq"].upper()) <= OK and t["n_parts"] == 1})
    M = train(S); json.dump(M, open(MODEL, "w")); print("training genera", len(tr), "unique tRNA sequences", len(S), "used", M["n"], flush=True)
    te = [gen[g][0] for g in G if g not in tr][:60]; seq = {}
    for r in SeqIO.parse(gzip.open("data/refseq/mitochondrion.1.genomic.gbff.gz", "rt"), "genbank"):
        if r.id in te:
            try: seq[r.id] = str(r.seq).upper()
            except Exception: print("no sequence", r.id)
        if len(seq) == len(te): break
    json.dump(seq, open("data/trna/test_genomes.json", "w"))
    rng = random.Random(2); J = [(a, q, M, 0) for a, q in seq.items()] + [(a + "_shuf", shuf(q, rng), M, 0) for a, q in seq.items()]
    with ProcessPoolExecutor(24) as ex: H = dict(ex.map(run, J))
    json.dump(H, open("data/trna/test_hits.json", "w"))
    import re
    for cut in (10, 14, 16, 18, 20, 22, 24, 26, 28):
        n = ok = same = extra = 0; ser = [0, 0]
        for a in seq:
            used = set(); hh = [h for h in H[a] if h["score"] >= cut]
            for t in R[a]["trnas"]:
                if t["n_parts"] > 1 or not t["seq"]: continue
                m = re.match(r"\[<?(\d+):>?(\d+)\]", t["location"])
                if not m: continue
                n += 1; s, e = map(int, m.groups()); k = [j for j, h in enumerate(hh) if min(e, h["pos"] + len(h["seq"])) - max(s, h["pos"]) > 45]; used.update(k); ok += bool(k)
                if t["product"] == "tRNA-Ser": ser[0] += 1; ser[1] += bool(k)
            extra += len(hh) - len(used)
        kb = sum(map(len, seq.values())) / 1000; sh = sum(h["score"] >= cut for a in seq for h in H[a + "_shuf"])
        print(f"cut {cut}: found {ok}/{n} annotated ({100*ok/n:.1f}%), serine {ser[1]}/{ser[0]}; extra {extra} in {kb:.0f} kb; shuffled {sh} ({1000*sh/kb/2:.2f} per Mb per strand)")
