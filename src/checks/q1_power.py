"""Open question 1, feasibility only: are there enough sites to see slower proline loss?

BLIND: never reports whether quadruplet prolines differ between species 1 and 2.
Null = proline mismatch rate in stramenopile pairs (triplet codes) at matched protein identity.
A proline site is 'conserved' if either distant outgroup (Reclinomonas NC_001823, Marchantia
NC_037508 or any Marchantia record present) has proline there, otherwise 'dispensable'.
Run from the repo root with PYTHONPATH=src.
"""
import glob, gzip, json, os, pickle, re, sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import comb
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from fsalign.analyse import _job, fasta, loci, codons, PHYT
from fsalign.core import Params

GENES = "cox1 cox2 cox3 cob atp6 atp9 nad1 nad2 nad3 nad4 nad4L nad5 nad6 nad7 nad9 nad11 rps12".split()
SYN = {"cytb": "cob", "coi": "cox1", "coii": "cox2", "coiii": "cox3", "co1": "cox1", "co2": "cox2", "co3": "cox3"}
CACHE = "data/refseq/q1_proteins.pkl"
PA = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1, end_gap_score=0)
PA.substitution_matrix = substitution_matrices.load("BLOSUM62")


def norm(g):
    g = g.lower().split("_")[0].split("-")[0]
    g = re.sub(r"^nd", "nad", g); g = SYN.get(g, g)
    return "nad4L" if g == "nad4l" else g


def records():
    """Stream only stramenopile and outgroup records out of the GenBank division."""
    for path in glob.glob("data/refseq/*.gbff.gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            buf = []
            for line in f:
                buf.append(line)
                if line.startswith("//"):
                    head = "".join(buf[:80])
                    if "Stramenopiles" in head or "Reclinomonas americana" in head or "Marchantia" in head:
                        yield "".join(buf)
                    buf = []


def proteins():
    if os.path.exists(CACHE):
        return pickle.load(open(CACHE, "rb"))
    from io import StringIO
    out = {}
    for txt in records():
        r = SeqIO.read(StringIO(txt), "genbank")
        d = {}
        for ft in r.features:
            q = ft.qualifiers
            if ft.type == "CDS" and "translation" in q and "gene" in q:
                g = norm(q["gene"][0]); s = q["translation"][0]
                if g in GENES and len(s) > len(d.get(g, "")):
                    d[g] = s
        if len(d) >= 12:
            out[r.id] = (r.annotations["organism"], r.annotations["taxonomy"], d)
    pickle.dump(out, open(CACHE, "wb"))
    return out


def clean(s):
    return "".join(c if c in "ARNDCQEGHILKMFPSTWYV" else "X" for c in s.upper())


def pairs(a, b):
    """Aligned residue index pairs."""
    al = PA.align(clean(a), clean(b))[0]
    return [(i, j) for (s, e), (t, _) in zip(*al.aligned) for i, j in zip(range(s, e), range(t, t + e - s))]


def cons_sites(seq, gene, outs):
    """Residue indices where any outgroup has proline."""
    c = set()
    for o in outs:
        if gene in o:
            c |= {i for i, j in pairs(seq, o[gene]) if o[gene][j] == "P"}
    return c


def compare(args):
    """Control pair -> identity and proline tallies {class: (sites, mismatches)}."""
    ka, kb, A, B, CA = args
    same = tot = 0; t = {"conserved": [0, 0], "dispensable": [0, 0]}
    for g in A:
        if g not in B:
            continue
        for i, j in pairs(A[g], B[g]):
            x, y = A[g][i], B[g][j]
            tot += 1; same += x == y
            if x == "P":
                k = "conserved" if i in CA[g] else "dispensable"
                t[k][0] += 1; t[k][1] += y != "P"
    return ka, kb, same / tot, tot, t


def pbinom(k, n, p):
    return sum(comb(n, i) * p**i * (1 - p)**(n - i) for i in range(k + 1))


def main():
    pr = proteins()
    outs = [d for o, _, d in pr.values() if "Reclinomonas" in o or "Marchantia" in o]
    st = {k: v for k, v in pr.items() if "Stramenopiles" in v[1]}
    print("stramenopile genomes", len(st), "| outgroup records", [o for o, _, d in pr.values() if "Reclinomonas" in o or "Marchantia" in o])

    # --- our two species, quad-decoded ---
    prots = fasta(PHYT); Q = Params("quad")
    def sp(recs):
        L = []
        for cid, nt in recs:
            for a, g in loci([x for i, d, s in prots for x in _job((cid, nt, i, d, s, Q))]):
                us = codons(a)
                L.append((norm(g), cid, "".join(u.aa if u.aa != "*" else "X" for u in us), us))
        return L
    rd = lambda p: [(r.id, str(r.seq)) for r in SeqIO.parse(p, "fasta")]
    s1 = sp([x for x in rd("data/species1_mito_contigs.fa") if x[0].startswith("ERR13828567_")])
    s2 = sp(rd("data/SRR12108688_276365.fa") + rd("results/ws-c-2026-12-24-species2-extra-contigs.fa"))
    n = {"conserved": 0, "dispensable": 0}; ccn = dict(n); same = tot = 0
    for g, cid, a, us in s1:
        cand = [(PA.score(clean(a), clean(b)), b) for h, _, b, _ in s2 if h == g]
        if not cand:
            print("no species-2 partner", g, cid); continue
        b = max(cand)[1]; C = cons_sites(a, g, outs)
        for i, j in pairs(a, b):
            tot += 1; same += a[i] == b[j]
            if a[i] == "P":
                (n if us[i].quad else ccn)["conserved" if i in C else "dispensable"] += 1
    ident = same / tot
    print(f"species 1 v 2: {tot} aligned residues, protein identity {ident:.3f}")
    print("quadruplet prolines testable:", n, "| CCN prolines:", ccn)

    # --- controls ---
    keys = sorted(st); C = {}
    for k in keys:
        C[k] = {g: cons_sites(s, g, outs) for g, s in st[k][2].items()}
    jobs = [(a, b, st[a][2], st[b][2], C[a]) for x, a in enumerate(keys) for b in keys[x + 1:]]
    with ProcessPoolExecutor(24) as pool:
        res = list(pool.map(compare, jobs, chunksize=50))
    out = {"identity": ident, "residues": tot, "quad_sites": n, "ccn_sites": ccn, "windows": {}}
    for w in (0.02, 0.04):
        m = sorted((r for r in res if abs(r[2] - ident) <= w), key=lambda r: abs(r[2] - ident))
        used, ind = set(), []                 # each genus used once
        for r in m:
            ga, gb = (st[k][0].split()[0] for k in r[:2])
            if ga in used or gb in used:
                continue
            used |= {ga, gb}; ind.append(r)
        W = {"pairs": len(m), "independent_pairs": len(ind),
             "names": [f"{st[r[0]][0]} v {st[r[1]][0]} {r[2]:.3f}" for r in ind]}
        for c in n:
            s = sum(r[4][c][0] for r in ind); l = sum(r[4][c][1] for r in ind)
            rates = sorted(r[4][c][1] / r[4][c][0] for r in ind if r[4][c][0])
            if not s: continue
            p0 = l / s; N = n[c]
            crit = max([k for k in range(N + 1) if pbinom(k, N, p0) <= 0.05], default=None)
            pw = {f"{f:g}x": round(pbinom(crit, N, p0 * f), 3) if crit is not None else 0 for f in (0.5, 0.25, 0.1, 0)}
            W[c] = {"control_sites": s, "loss_rate": round(p0, 4), "rate_range": [round(rates[0], 3), round(rates[-1], 3)],
                    "n_quad": N, "expected_losses": round(N * p0, 2), "reject_if_losses_at_most": crit,
                    "power_if_true_rate_is": pw}
        out["windows"][w] = W
    json.dump(out, open(sys.argv[1], "w", encoding="utf-8", newline="\n"), indent=1)
    print(json.dumps(out["windows"], indent=1))


if __name__ == "__main__":
    main()
