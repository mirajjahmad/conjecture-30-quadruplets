"""What does the third organism have where species 1/2 have a four-base proline unit? DNA alignment to species 1/2 contigs.
usage: python src/hunt/third/sites.py QUERIES.fa   (prints each quadruplet site covered with 6+ nt either side)"""
import sys
from collections import Counter
from Bio import Align, SeqIO
from fsalign.analyse import _job, codons, fasta, loci, PHYT
from fsalign.core import Params
from concurrent.futures import ProcessPoolExecutor
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
A = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3, open_gap_score=-6, extend_gap_score=-2)
def refs():
    R = [("sp1", r.id, str(r.seq)) for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta") if r.id.startswith("ERR13828567_") or r.id.startswith("SRR35862876")]
    for p in ("data/SRR12108688_276365.fa", "results/ws-c-2026-12-24-species2-extra-contigs.fa"): R += [("sp2", r.id, str(r.seq)) for r in SeqIO.parse(p, "fasta")]
    return R
def units(a):
    """oriented contig + list of (start, bases, aa ref, kind) for every codon in quadruplet mode"""
    c, nt = a; P = [x for x in fasta("data/q2/refs.faa") if "MT267870" in x[0] or x[0].startswith("OUR|sp1")] if False else fasta(PHYT); out = []
    for al, g in loci([x for i, d, s in P for x in _job((c, nt, i, d, s, Params("quad")))]):
        for u in al.units:
            if u.kind == "M" and u.bases: out.append((g, al.strand, u.start, u.bases, u.ref))
    return c, out
if __name__ == "__main__":
    Q = [(r.id, str(r.seq)) for r in SeqIO.parse(sys.argv[1], "fasta")]; R = refs()
    with ProcessPoolExecutor(8) as ex: Un = dict(ex.map(units, [(c, s) for _, c, s in R]))
    tot = Counter(); seen = {}
    for q, s in Q:
        best = None
        for sp, c, t in R:
            for d in "+-":
                x = s if d == "+" else rc(s); sc = A.score(t, x)
                if best is None or sc > best[0]: best = (sc, sp, c, d, x, t)
        sc, sp, c, d, x, t = best; al = A.align(t, x)[0]; ident = sum(a == b for a, b in zip(al[0], al[1])) / len(al[0])
        print(f"{q} {len(s)} nt -> {sp} {c} {d} score {sc:.0f} identity {ident:.2f} over {len(al[0])}")
        m = {}
        for (a, b), (e, f) in zip(*al.aligned):
            for k in range(b - a): m[a + k] = e + k
        L = len(t)
        for g, st, p, bases, ref in Un[c]:
            n = len(bases); pos = list(range(p, p + n)) if st == "+" else [L - 1 - k for k in range(p, p + n)]
            lo, hi = min(pos) - 6, max(pos) + 6
            if lo not in m or hi not in m: continue
            y = x[m[lo]:m[hi] + 1]; z = t[lo:hi + 1]; cod = x[m[min(pos)] if min(pos) in m else m[lo] + 6: (m[max(pos)] if max(pos) in m else m[hi] - 6) + 1]
            if st == "-": y, z, cod = rc(y), rc(z), rc(cod)
            if n == 4 or bases[:2] == "CC": print(f"     {g:6} {'QUAD' if n == 4 else 'CCN '} ref aa {ref}: {sp} {z[:6]} {bases} {z[-6:]} | third {y[:6]} {cod} {y[-6:]}"); tot["quad site" if n == 4 else "CCN site", len(cod), cod[:3] if n == 4 else cod[:2]] += 1
    print(tot)
