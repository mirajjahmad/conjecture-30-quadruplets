"""Open question 2, step 2: is UCU/UCC (UCY) specifically rare, beyond general avoidance of U/C-ending codons?

For each genome: UCY vs UCR compared with NNY vs NNR in the other seven fourfold boxes
(GUN CCN ACN GCN GGN CUN CGN). Expected UCY = UCN total * Y share of those boxes.
Also the smallest UCY count that would NOT count as depleted (power).
Run from the repo root with PYTHONPATH=src.
"""
import glob, gzip, json, os, pickle, sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from io import StringIO
from math import exp, lgamma, log
from Bio import SeqIO
from fsalign.analyse import _job, codons, fasta, loci, PHYT
from fsalign.core import Params
sys.path.insert(0, "src/checks")
BOX = ["GT", "CC", "AC", "GC", "GG", "CT", "CG"]
W = "data/q2"


def stat(c):
    Y = sum(c[b + x] for b in BOX for x in "TC"); R = sum(c[b + x] for b in BOX for x in "AG")
    y, r = c["TCT"] + c["TCC"], c["TCA"] + c["TCG"]
    f = Y / max(1, Y + R); n = y + r
    lp = lambda i: lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1) + i * log(f) + (n - i) * log(1 - f)
    p = min(1.0, sum(exp(lp(i)) for i in range(y + 1))) if n and 0 < f < 1 else 1
    return {"UCY": y, "UCR": r, "AGY": c["AGT"] + c["AGC"], "Yshare": round(f, 3), "expUCY": round(n * f, 1),
            "obs/exp": round(y / (n * f), 3) if n * f else None, "p_low": p}


def cds(txt):
    r = SeqIO.read(StringIO(txt.lstrip()), "genbank"); c = Counter(); seen = set(); t = "1"
    for f in r.features:
        if f.type == "CDS" and "pseudo" not in f.qualifiers:
            try: s = str(f.extract(r.seq)).upper()
            except Exception: continue
            k = s[:60]
            if k in seen or len(s) % 3 > 0 and len(s) < 150: continue
            seen.add(k); t = f.qualifiers.get("transl_table", ["1"])[0]
            o = int(f.qualifiers.get("codon_start", ["1"])[0]) - 1
            c.update(s[i:i + 3] for i in range(o, len(s) - 2, 3))
    return r.id, r.annotations["organism"], r.annotations["taxonomy"], t, c


def recs(f, keep):
    buf = []
    for l in f:
        buf.append(l)
        if l.startswith("//"):
            t = "".join(buf); buf = []
            if keep(t[:8000]): yield t


def aligned(name, contigs, prots, pool):
    """Codon counts from aligned loci. Unbiased mode; in-frame triplets only."""
    U, Q = Params("unbiased"), Params("quad"); c = Counter(); sh = Counter(); q = Counter(); info = []
    for cid, nt in contigs:
        ku = loci([x for r in pool.map(_job, [(cid, nt, i, d, s, U) for i, d, s in prots], chunksize=20) for x in r])
        kq = loci([x for r in pool.map(_job, [(cid, nt, i, d, s, Q) for i, d, s in prots], chunksize=20) for x in r])
        for a, g in ku:
            us = codons(a); c.update(u.bases for u in us if len(u.bases) == 3)
            for u in us: sh[u.shift] += u.shift != 0
            info.append((cid, a.prot_id.split("|")[-1], round(a.identity, 2), len(us)))
        for a, g in kq:
            for u in codons(a):
                if u.bases[:3] in ("TCT", "TCC"): q[len(u.bases)] += 1
    print("\n==", name, stat(c), "| shifts", dict(sh), "| quad-mode UCY lengths", dict(q)); 
    for x in info: print("   ", *x)
    return c


if __name__ == "__main__":
    with ProcessPoolExecutor(24) as pool:
        prots = [x for x in fasta(W + "/refs.faa") if x[0].startswith("OUR") or "MT267870" in x[0] or "MH259702" in x[0]]
        rd = lambda p: [(r.id, str(r.seq)) for r in SeqIO.parse(p, "fasta")]
        rel = [x for x in rd(W + "/relatives.fa")]
        aligned("species 1", [x for x in rd("data/species1_mito_contigs.fa") if x[0].startswith("ERR13828567_")], prots, pool)
        for cid, nt in rel:
            if cid.startswith("SRR24919644"): aligned(cid, [(cid, nt)], prots, pool)
        aligned("other relatives pooled (mixed organisms)", [x for x in rel if not x[0].startswith("SRR24919644")], prots, pool)
        T = []
        with open(W + "/labyrinthulids.gb", encoding="utf-8") as f: T += list(pool.map(cds, recs(f, lambda h: True)))
        with gzip.open(glob.glob("data/refseq/*.gbff.gz")[0], "rt", encoding="utf-8") as f:
            T += list(pool.map(cds, recs(f, lambda h: "Metazoa" not in h), chunksize=8))
    out = [dict(id=i, org=o, group=">".join(t[1:4]), table=tb, codons=sum(c.values()), **stat(c)) for i, o, t, tb, c in T if sum(c.values()) >= 1500]
    json.dump(out, open("results/q2-vacancy-2026-12-24.json", "w", encoding="utf-8", newline="\n"), indent=0)
    print("\nLABYRINTHULIDS")
    for r in out[:9]:
        if "Laby" in r["group"] + r["org"] or "chytr" in r["org"]: print(r)
    st = [r for r in out if "Stramenopiles" in r["group"]]
    print("\nnon-animal genomes", len(out), "stramenopiles", len(st))
    ok = sorted((r for r in out if r["expUCY"] >= 15), key=lambda r: r["obs/exp"])
    print("genomes with >=15 expected UCY:", len(ok), "; obs/exp quantiles", [ok[int(len(ok) * q)]["obs/exp"] for q in (0, .01, .05, .25, .5, .75, .95)])
    for r in ok[:20]: print(r["obs/exp"], r["UCY"], r["expUCY"], r["UCR"], r["Yshare"], "tbl", r["table"], r["org"], "|", r["group"])
