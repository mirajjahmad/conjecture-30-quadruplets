"""Local DP alignment of a nucleotide sequence to a protein, codons of 2/3/4 bases.

States (i = bases consumed, j = residues consumed):
  M  a 2-, 3- or 4-base unit ending at i is aligned to residue j
  I  a codon ending at i is inserted (no reference residue)
  D  residue j is skipped (no codon)
Gap of length L costs gap_open + (L-1)*gap_ext (Biopython PairwiseAligner convention).
Stop codons cost `stop` wherever they are read in frame: aligned, inserted, or as the
first triplet of a 4-base unit.

The page does not state its frameshift penalty; `frameshift` is therefore an explicit
parameter (default -12, the gap-opening value) applied equally to 2- and 4-base units.

`fs_residue` says how a 2/4-base unit is scored against its residue:
  first    4-base: first triplet, extra base last; 2-base: best completion of the
           missing LAST base. (default)
  any      best over every position of the extra/missing base
  neutral  always 0 (only the penalty counts)
None of these refers to any particular codon.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import product
import numpy as np
from Bio.Align import substitution_matrices
from Bio.Data import CodonTable

NEG = -10**8
BASES = "ACGTN"
AAS = "ARNDCQEGHILKMFPSTWYVBZX"
AAI = {a: k for k, a in enumerate(AAS)}
QUAD_PREFIXES = ("TCT", "TCC")
_COMP = str.maketrans("ACGTUNacgtun", "TGCAANTGCAAN")


def clean(nt: str) -> str:
    nt = nt.upper().replace("U", "T")
    return "".join(c if c in "ACGT" else "N" for c in nt)


def revcomp(nt: str) -> str:
    return clean(nt).translate(_COMP)[::-1]


@lru_cache(None)
def genetic_code(table: int) -> dict:
    t = CodonTable.unambiguous_dna_by_id[table]
    d = dict(t.forward_table)
    # Codons listed as both sense and stop (tables 27, 28, 31) stay sense.
    for s in t.stop_codons:
        d.setdefault(s, "*")
    return {"".join(c): d.get("".join(c), "X") for c in product(BASES, repeat=3)}


def translate(nt: str, table: int = 4) -> str:
    c = genetic_code(table)
    nt = clean(nt)
    return "".join(c[nt[k:k + 3]] for k in range(0, len(nt) - 2, 3))


@dataclass(frozen=True)
class Params:
    mode: str = "unbiased"        # unbiased | quad
    table: int = 4
    gap_open: int = -12
    gap_ext: int = -1
    stop: int = -20
    frameshift: int = -12
    min_score: int = 160
    fs_residue: str = "first"     # first | any | neutral

    def __post_init__(self):
        if self.mode not in ("unbiased", "quad"):
            raise ValueError(f"bad mode {self.mode}")
        if self.fs_residue not in ("first", "any", "neutral"):
            raise ValueError(f"bad fs_residue {self.fs_residue}")
        if max(self.gap_open, self.gap_ext, self.stop, self.frameshift) > 0:
            raise ValueError("penalties must be <= 0")


@dataclass
class Unit:
    kind: str      # 'M' aligned, 'I' inserted codon, 'D' skipped residue
    start: int     # 0-based start on the oriented strand
    bases: str     # '' for D
    aa: str        # translation ('-' for D)
    ref: str       # reference residue ('-' for I)
    ref_pos: int   # 0-based residue index (for I: index of the next residue)
    shift: int     # +1 / -1 frameshift, 0 otherwise
    quad: bool     # unpenalised TCT/TCC+N unit (quad mode)


@dataclass
class Alignment:
    nt_id: str
    prot_id: str
    strand: str
    nt_len: int
    score: int
    start: int     # oriented strand, 0-based half-open
    end: int
    p_start: int
    p_end: int
    units: list = field(default_factory=list)

    def fwd(self, a: int, b: int):
        """Oriented 0-based half-open interval -> 1-based inclusive contig coordinates."""
        return (a + 1, b) if self.strand == "+" else (self.nt_len - b + 1, self.nt_len - a)

    @property
    def shifts(self):
        return [u for u in self.units if u.shift]

    @property
    def quads(self):
        return [u for u in self.units if u.quad]

    @property
    def n_four_base(self):
        return sum(len(u.bases) == 4 for u in self.units)

    @property
    def n_stops(self):
        return sum(u.aa == "*" for u in self.units)

    @property
    def identity(self):
        m = [u for u in self.units if u.kind == "M"]
        return sum(u.aa == u.ref for u in m) / max(1, len(m))

    @property
    def query_aln(self):
        return "".join(u.aa for u in self.units)

    @property
    def ref_aln(self):
        return "".join(u.ref for u in self.units)


@lru_cache(None)
def _tables(p: Params):
    """Score tables indexed [unit code, residue]; unit codes are base-5 numbers."""
    bl = substitution_matrices.load("BLOSUM62")
    B = np.array([[int(bl[a][b]) for b in AAS] for a in AAS], dtype=np.int64)
    code = genetic_code(p.table)

    def row(aa):
        return np.full(len(AAS), p.stop) if aa == "*" else B[AAI[aa]]

    s3 = np.array([row(code["".join(c)]) for c in product(BASES, repeat=3)])
    ins3 = np.array([p.stop if code["".join(c)] == "*" else 0 for c in product(BASES, repeat=3)])
    s2, s4 = [], []
    for c in product(BASES, repeat=2):
        a, b = c
        if p.fs_residue == "neutral":
            s2.append(np.zeros(len(AAS)))
            continue
        cands = [a + b + n for n in "ACGT"]
        if p.fs_residue == "any":
            cands += [a + n + b for n in "ACGT"] + [n + a + b for n in "ACGT"]
        s2.append(np.max([row(code[x]) for x in cands], axis=0))
    for c in product(BASES, repeat=4):
        u = "".join(c)
        if p.fs_residue == "neutral":
            s4.append(np.zeros(len(AAS)))
            continue
        cands = [u[:3]]
        if p.fs_residue == "any":
            cands += [u[:2] + u[3], u[0] + u[2:], u[1:]]
        s4.append(np.max([row(code[x]) for x in cands], axis=0))
    s2 = np.array(s2, dtype=np.int64) + p.frameshift
    s4 = np.array(s4, dtype=np.int64) + p.frameshift
    isq = np.zeros(625, dtype=bool)
    if p.mode == "quad":
        for k, c in enumerate(product(BASES, repeat=4)):
            if "".join(c[:3]) in QUAD_PREFIXES:
                isq[k] = True
                s4[k] = B[AAI["P"]]          # proline, no frameshift penalty
    return s2, s3, s4, ins3, isq


def _scan(cand, step):
    """X[i] = max(cand[i], X[i-3] + step[i]) for all i, vectorised per phase."""
    n = len(cand)
    m = -(-n // 3)
    c = np.full(m * 3, NEG, dtype=np.int64)
    c[:n] = cand
    s = np.zeros(m * 3, dtype=np.int64)
    s[:n] = step
    c, s = c.reshape(m, 3), s.reshape(m, 3)
    cum = np.cumsum(s, axis=0)
    return (np.maximum.accumulate(c - cum, axis=0) + cum).reshape(-1)[:n]


def _shift(x, k, fill=NEG):
    y = np.full_like(x, fill)
    y[k:] = x[:-k]
    return y


def align(nt: str, prot: str, p: Params = Params(), no_quad_at=()):
    """Best local alignment of the given strand: (score, start, end, p_start, p_end, units).

    `no_quad_at`: 0-based starts at which the free quadruplet reading is withdrawn (the
    unit there is scored as in unbiased mode); used for per-site counterfactuals.
    Returns None if nothing scores above 0.
    """
    nt = clean(nt)
    prot = "".join(a if a in AAI else "X" for a in prot.upper())
    n, m = len(nt), len(prot)
    if n < 4 or m == 0:
        return None
    s2, s3, s4, ins3, isq = _tables(p)
    e = np.array([BASES.index(c) for c in nt], dtype=np.int64)
    # c_k[i] = code of the k bases ending at position i (bases consumed)
    c2 = np.zeros(n + 1, dtype=np.int64); c2[2:] = e[:-1] * 5 + e[1:]
    c3 = np.zeros(n + 1, dtype=np.int64); c3[3:] = (e[:-2] * 5 + e[1:-1]) * 5 + e[2:]
    c4 = np.zeros(n + 1, dtype=np.int64); c4[4:] = c3[3:-1] * 5 + e[3:]
    q = isq[c4]; q[:4] = False
    banned = np.zeros(n + 1, dtype=bool)
    for st in no_quad_at:
        if st + 4 <= n:
            banned[st + 4] = True
    q &= ~banned
    s4_un = _tables(Params(**{**p.__dict__, "mode": "unbiased"}))[2] if banned.any() else None
    istep = ins3[c3]                                 # stop penalty of an inserted codon
    M = np.full((m + 1, n + 1), NEG, dtype=np.int32)
    I = np.full((m + 1, n + 1), NEG, dtype=np.int32)
    D = np.full((m + 1, n + 1), NEG, dtype=np.int32)
    Hp = np.zeros(n + 1, dtype=np.int64)             # max(0, M, I, D) for j-1

    def unit_scores(r):
        a, b, c = s2[c2, r], s3[c3, r], s4[c4, r]
        if s4_un is not None:
            c = np.where(banned, s4_un[c4, r], c)
        a[:2] = NEG; b[:3] = NEG; c[:4] = NEG
        return a, b, c

    memo = {}
    for j in range(1, m + 1):
        r = AAI[prot[j - 1]]
        if r not in memo:
            memo[r] = unit_scores(r)
        a, b, c = memo[r]
        Mj = np.maximum(b + _shift(Hp, 3), np.maximum(a + _shift(Hp, 2), c + _shift(Hp, 4)))
        Dj = np.maximum(M[j - 1].astype(np.int64) + p.gap_open,
                        D[j - 1].astype(np.int64) + p.gap_ext)
        opens = np.maximum(Mj, Dj)                   # an insertion may follow M or D
        cand = _shift(opens, 3) + p.gap_open + istep
        cand[:3] = NEG
        Ij = _scan(cand, istep + p.gap_ext)
        if q.any():
            # An inserted quadruplet costs the same as any other inserted residue.
            op4 = np.where(q, _shift(opens, 4) + p.gap_open, NEG)
            while True:
                c2nd = np.maximum(np.maximum(cand, op4),
                                  np.where(q, _shift(Ij, 4) + p.gap_ext, NEG))
                new = _scan(c2nd, istep + p.gap_ext)
                if np.array_equal(new, Ij):
                    break
                Ij = new
        M[j] = np.maximum(Mj, NEG); I[j] = np.maximum(Ij, NEG); D[j] = np.maximum(Dj, NEG)
        Hp = np.maximum(np.maximum(Mj, Ij), np.maximum(Dj, 0))
    best = int(M.max())
    if best <= 0:
        return None
    j, i = (int(x) for x in np.unravel_index(int(M.argmax()), M.shape))
    end, p_end = i, j
    units, state = [], "M"
    code = genetic_code(p.table)

    def prev_state(i, j, need):
        """Which state supplies `need` at (i, j); aligned units preferred on ties."""
        for name, X in (("M", M), ("D", D), ("I", I)):
            if j > 0 and X[j, i] == need:
                return name
        if need == 0:
            return "stop"
        raise AssertionError("traceback failed")

    while True:
        if state == "M":
            r = AAI[prot[j - 1]]
            a, b, c = memo[r]
            got = int(M[j, i])
            for k, sc in ((3, b), (4, c), (2, a)):   # triplets preferred on ties
                if i < k or sc[i] <= NEG // 2:
                    continue
                h = 0 if j == 1 else max(0, int(M[j-1, i-k]), int(I[j-1, i-k]), int(D[j-1, i-k]))
                if int(sc[i]) + h == got:
                    break
            else:
                raise AssertionError("traceback failed (M)")
            u = nt[i - k:i]
            is_quad = k == 4 and bool(q[i])
            aa = "P" if is_quad else code[u[:3]] if k >= 3 else "X"
            units.append(Unit("M", i - k, u, aa, prot[j - 1], j - 1,
                              0 if k == 3 or is_quad else (1 if k == 4 else -1), is_quad))
            i -= k; j -= 1
            state = "stop" if h == 0 else prev_state(i, j, h)
            if state == "stop":
                break
        elif state == "D":
            got = int(D[j, i])
            units.append(Unit("D", i, "", "-", prot[j - 1], j - 1, 0, False))
            j -= 1
            state = "M" if int(M[j, i]) + p.gap_open == got else "D"
        else:
            got = int(I[j, i])
            for k in (3, 4):
                if i < k or (k == 4 and not q[i]):
                    continue
                w = int(istep[i]) if k == 3 else 0
                hit = next((s for s, X, g in (("M", M, p.gap_open), ("D", D, p.gap_open),
                                              ("I", I, p.gap_ext))
                            if int(X[j, i - k]) + g + w == got), None)
                if hit:
                    break
            else:
                raise AssertionError("traceback failed (I)")
            u = nt[i - k:i]
            units.append(Unit("I", i - k, u, "P" if k == 4 else code[u], "-", j, 0, k == 4))
            i -= k
            state = hit
    units.reverse()
    return best, i, end, j, p_end, units


def rescore(units, p: Params) -> int:
    """Independent re-scoring of a traced alignment (used by the tests)."""
    s2, s3, s4, ins3, _ = _tables(p)
    un4 = _tables(Params(**{**p.__dict__, "mode": "unbiased"}))[2]
    tot, prev = 0, "M"
    for u in units:
        c = 0
        for b in u.bases:
            c = c * 5 + BASES.index(b)
        if u.kind == "M":
            tab = {2: s2, 3: s3, 4: s4 if u.quad else un4}[len(u.bases)]
            tot += int(tab[c, AAI[u.ref]])
        else:
            tot += p.gap_ext if prev == u.kind else p.gap_open
            if u.kind == "I" and len(u.bases) == 3:
                tot += int(ins3[c])
        prev = u.kind
    return tot


def find_alignments(nt_id, nt, prot_id, prot, p: Params = Params(), strands="+-"):
    """All alignments >= min_score on both strands: best first, then recurse on flanks."""
    out = []
    for strand in strands:
        s = clean(nt) if strand == "+" else revcomp(nt)
        todo = [(0, len(s))]
        while todo:
            lo, hi = todo.pop()
            r = align(s[lo:hi], prot, p)
            if r is None or r[0] < p.min_score:
                continue
            sc, a, b, ps, pe, units = r
            for u in units:
                u.start += lo
            out.append(Alignment(nt_id, prot_id, strand, len(s), sc, a + lo, b + lo, ps, pe, units))
            todo += [(lo, lo + a), (lo + b, hi)]
    return sorted(out, key=lambda x: -x.score)
