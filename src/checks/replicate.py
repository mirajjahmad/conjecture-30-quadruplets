"""Apply the unmodified fsalign analysis (default Params) to contigs it was not developed on.

Sets: species 1 = the 12 ERR13828567 contigs; species 2 extra = 5 contigs not used in WS-A.
Also: reference-free codon-pair scan, and presence of each quadruplet in contigs from an
independent sequencing project. Run from the repo root with PYTHONPATH=src.
"""
import json, sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from Bio import SeqIO
from fsalign.analyse import (_job, conserved, fasta, fisher, leave_one_out, loci, orfs,
                             quad_stats, shift_stats, oriented, binom_tail, PHYT)
from fsalign.core import Params, clean, revcomp

PANEL = "results/ws-a-2026-12-24-second-panel.faa"
U, Q = Params("unbiased"), Params("quad")
STOPS = {"TAA", "TAG"}


def add(d, e):
    for k, v in e.items():
        if isinstance(v, dict):
            add(d.setdefault(k, {}), v)
        elif isinstance(v, (int, float)):
            d[k] = d.get(k, 0) + v


def open_nt(seqs, fam, min_len=450):
    """nt covered by stop-free walks >= min_len, better strand per contig."""
    tot = 0
    for nt in seqs:
        best = 0
        for s in (clean(nt), revcomp(nt)):
            n = len(s); L = [0] * (n + 5)
            for i in range(n - 3, -1, -1):
                if s[i:i + 3] not in STOPS:
                    st = 4 if s[i:i + 3] in fam else 3
                    L[i] = L[i + st] + st
            m = bytearray(n + 5)
            for i in range(n):
                if L[i] >= min_len:
                    m[i:i + L[i]] = b"\1" * L[i]
            best = max(best, sum(m[:n]))
        tot += best
    return tot


def analyse(name, contigs, pool, others):
    prots, panel = fasta(PHYT), fasta(PANEL)
    R = {"contigs": len(contigs), "nt": sum(len(s) for _, s in contigs)}
    sh, qd, co, loo, genes = {}, {}, {}, Counter(), []
    orf = Counter(); sites = []; bg = [0.0, 0]
    for cid, nt in contigs:
        al = {}
        for lab, p in (("u", U), ("q", Q)):
            al[lab] = [x for r in pool.map(_job, [(cid, nt, i, d, s, p) for i, d, s in prots]) for x in r]
            al[lab + "p"] = [x for r in pool.map(_job, [(cid, nt, i, d, s, p) for i, d, s in panel], chunksize=8) for x in r]
        ku, kq = loci(al["u"]), loci(al["q"])
        st = shift_stats(ku, nt)
        n0 = st["aligned_codons"] - st["plus1"] - st["minus1"]
        bg[0] += st["background_strict"] * n0; bg[1] += n0
        add(sh, {k: st[k] for k in ("plus1", "minus1", "near_strict", "elsewhere_strict",
                                    "near_either", "elsewhere_either", "aligned_codons")})
        add(qd, {k: v for k, v in quad_stats(kq).items() if k != "quad_share_of_prolines"})
        add(co, {k: {"sites": v["sites"], "P": v["P"]} for k, v in conserved(kq, al["q"] + al["qp"]).items()})
        loo.update(r[4] for r in leave_one_out(kq, nt, 4))
        for o in orfs(kq, nt, 4):
            orf["loci"] += 1
            orf["triplet_open"] += o["triplet_open_to_end"]; orf["quad_open"] += o["quad_open_to_end"]
        genes += [f"{cid.split('_')[1]}:{g}" for _, g in kq]
        for a, g in kq:
            s = oriented(nt, a)
            for u in a.quads:
                sites.append((cid, a.strand, u.start, s[max(0, u.start - 15):u.start], u.bases, s[u.start + 4:u.start + 19]))
    qd["quad_share_of_prolines"] = round(qd["as_quadruplet"] / (qd["as_quadruplet"] + qd["CCN_triplets"]), 3)
    b = bg[0] / bg[1]
    sh["background_strict"] = round(b, 4)
    sh["p_strict"] = binom_tail(sh["near_strict"], sh["plus1"], b)
    R.update(genes=genes, shifts=sh, quads=qd, conserved=co, leave_one_out=dict(loo), orfs=dict(orf))
    fams = {"triplet": set()}
    for a, c in product("TCAG", repeat=2):
        for y in ("TC", "AG"):
            fams[f"{a}{c}{y[0]}/{y[1]}"] = {a + c + y[0], a + c + y[1]}
    sc = sorted(((open_nt([s for _, s in contigs], f), k) for k, f in fams.items()), reverse=True)
    R["open_nt_ge450"] = {"top5": sc[:5], "triplet": next(v for v, k in sc if k == "triplet")}
    # duplicated sites within the set (same 34-mer seen twice)
    R["distinct_site_contexts"] = len({x[3:] for x in sites}); R["site_contexts"] = len(sites)
    if others:
        pool_s = [t for s in others for t in (clean(s), revcomp(s))]
        c = Counter()
        for _, _, _, l, q, r in sites:
            if len(l) < 15 or len(r) < 15:
                c["too near contig end"] += 1; continue
            seen = set()
            for t in pool_s:
                i = t.find(l)
                while i >= 0:
                    for k in range(0, 8):
                        if t[i + 15 + k:i + 30 + k] == r:
                            seen.add(k)
                    i = t.find(l, i + 1)
            c["exact flanks not found" if not seen else "gap lengths " + ",".join(map(str, sorted(seen)))] += 1
        R["independent_project"] = dict(c)
    return R


if __name__ == "__main__":
    s1 = [(r.id, str(r.seq)) for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta")]
    a = [x for x in s1 if x[0].startswith("ERR13828567_")]
    ys = [s for i, s in s1 if i.startswith("SRR358")]
    e2 = [(r.id, str(r.seq)) for r in SeqIO.parse("results/ws-c-2026-12-24-species2-extra-contigs.fa", "fasta")]
    with ProcessPoolExecutor(16) as pool:
        N = {"species1_ERR13828567": analyse("s1", a, pool, ys), "species2_extra": analyse("s2", e2, pool, None)}
    s = N["species1_ERR13828567"]["shifts"]
    N["fisher_strict_vs_page_sp1"] = fisher(s["near_strict"], s["elsewhere_strict"], 83, 12)
    json.dump(N, open(sys.argv[1], "w", encoding="utf-8", newline="\n"), indent=1)
    print(json.dumps(N, indent=1))
