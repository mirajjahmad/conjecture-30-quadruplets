"""Frameshift fingerprint from stage-2 HSPs. All coordinates are contig NUCLEOTIDES.

For one contig x protein x strand, HSPs (E < HSP_E) are chained collinearly in both contig
and protein. For consecutive HSPs a -> b:
    offset = (nt from end of a to start of b) - 3 * (aa from end of a to start of b)
offset 0 = same frame, no indel; offset mod 3 == 1 -> net +1, == 2 -> net -1 (or +2).
A step is a "frame switch" if offset mod 3 != 0 and |offset| <= MAXOFF (larger gaps look like
introns / rearrangements, not frameshifts). Codon identity is never consulted.
"""
import collections

HSP_E = 1e-2
MAXOFF = 30
Hsp = collections.namedtuple("Hsp", "prot e bits pid strand q1 q2 t1 t2 tlen frame")


def load_hits(path):
    """contig -> [Hsp]; q1<q2 are nt in transcription orientation (minus strand flipped)."""
    H, lens = collections.defaultdict(list), {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            qs, qe, ql = int(p[6]), int(p[7]), int(p[8])
            strand = "+" if qe >= qs else "-"
            a, b = (qs, qe) if strand == "+" else (ql - qs + 1, ql - qe + 1)
            H[p[0]].append(Hsp(p[1].split("_prot_")[1], float(p[2]), float(p[3]), float(p[4]),
                               strand, a, b, int(p[9]), int(p[10]), int(p[11]), (a - 1) % 3))
            lens[p[0]] = ql
    return H, lens


def chain(hsps):
    """best collinear chain by summed bits"""
    hs = sorted(hsps, key=lambda h: (h.q1, h.t1))
    best = [h.bits for h in hs]; prev = [-1] * len(hs)
    for j, b in enumerate(hs):
        for i in range(j):
            a = hs[i]
            if b.q1 > a.q1 and b.q2 > a.q2 and b.t1 > a.t1 and b.t2 > a.t2 \
               and b.q1 - a.q2 < 3000 and best[i] + b.bits > best[j]:
                best[j], prev[j] = best[i] + b.bits, i
    j = max(range(len(hs)), key=best.__getitem__)
    out = []
    while j >= 0:
        out.append(hs[j]); j = prev[j]
    return out[::-1]


def switches(hsps):
    """per protein: dict prot -> (chain, plus, minus, best strand)"""
    g = collections.defaultdict(list)
    for h in hsps:
        if h.e < HSP_E:
            g[(h.prot, h.strand)].append(h)
    res = {}
    for (prot, strand), hs in g.items():
        c = chain(hs)
        plus = minus = 0
        for a, b in zip(c, c[1:]):
            off = (b.q1 - a.q2 - 1) - 3 * (b.t1 - a.t2 - 1)
            if abs(off) <= MAXOFF and off % 3:
                if off % 3 == 1: plus += 1
                else: minus += 1
        bits = sum(h.bits for h in c)
        if prot not in res or bits > sum(h.bits for h in res[prot][0]):
            res[prot] = (c, plus, minus, strand)
    return res
