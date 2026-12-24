"""Run from the repo root: PYTHONPATH=src python -m unittest fsalign.tests.test_fsalign -v"""
import random
import time
import unittest
from fsalign.core import (AAI, BASES, Params, _tables, align, clean, find_alignments, genetic_code,
                          rescore, revcomp)

# One codon per residue; serine is AGT so that TCT/TCC occur only where a test puts them.
CODON = dict(zip("ARNDCQEGHILKMFPSTWYV",
                 "GCA CGT AAT GAT TGT CAA GAA GGT CAT ATT TTA AAA ATG TTT CCA AGT ACA TGG TAT GTA".split()))
AA = "ARNDCQEGHILKMFPSTWYV"


def protein(n, seed, exclude=""):
    r = random.Random(seed)
    return "".join(r.choice([a for a in AA if a not in exclude]) for _ in range(n))


def encode(p):
    return [CODON[a] for a in p]


def brute(nt, prot, p):
    """Plain-loop DP, written separately from the vectorised one; returns the best score."""
    nt = clean(nt)
    s2, s3, s4, ins3, isq = _tables(p)

    def code(u):
        c = 0
        for b in u:
            c = c * 5 + BASES.index(b)
        return c
    NEG = -10**9
    n, m = len(nt), len(prot)
    M, I, D = ([[NEG] * (n + 1) for _ in range(m + 1)] for _ in range(3))
    best = 0
    for j in range(1, m + 1):
        r = AAI[prot[j - 1]]
        for i in range(n + 1):
            for k, t in ((2, s2), (3, s3), (4, s4)):
                if i >= k:
                    h = max(0, M[j-1][i-k], I[j-1][i-k], D[j-1][i-k])
                    M[j][i] = max(M[j][i], int(t[code(nt[i-k:i]), r]) + h)
            D[j][i] = max(M[j-1][i] + p.gap_open, D[j-1][i] + p.gap_ext)
            for k in (3, 4):
                if i >= k:
                    c = code(nt[i-k:i])
                    if k == 4 and not isq[c]:
                        continue
                    w = int(ins3[c]) if k == 3 else 0
                    I[j][i] = max(I[j][i], w + max(M[j][i-k] + p.gap_open, D[j][i-k] + p.gap_open,
                                                  I[j][i-k] + p.gap_ext))
            best = max(best, M[j][i])
    return best


class Mandatory(unittest.TestCase):
    def one(self, nt, prot, **k):
        r = find_alignments("nt", nt, "p", prot, Params(**k), "+")
        self.assertEqual(len(r), 1)
        return r[0]

    def test1_clean_gene(self):
        p = protein(120, 1)
        for mode in ("unbiased", "quad"):
            a = self.one("".join(encode(p)), p, mode=mode)
            self.assertEqual(a.shifts, [])
            self.assertEqual((a.query_aln, a.ref_aln, a.n_four_base), (p, p, 0))
            self.assertEqual((a.start, a.end, a.p_start, a.p_end), (0, 360, 0, 120))

    def test2_one_extra_base_after_tct(self):
        p = protein(60, 2) + "S" + protein(60, 3)
        for x in "ACGT":
            c = encode(p); c[60] = "TCT" + x
            a = self.one("".join(c), p)
            self.assertEqual([(u.start, u.bases, u.shift, u.ref_pos) for u in a.shifts],
                             [(180, "TCT" + x, 1, 60)])
            self.assertEqual(a.query_aln, p)

    def test3_one_deleted_base(self):
        p = protein(60, 4) + "W" + protein(60, 5)
        c = encode(p); c[60] = "TG"
        a = self.one("".join(c), p)
        self.assertEqual([(u.start, u.bases, u.shift, u.ref_pos) for u in a.shifts],
                         [(180, "TG", -1, 60)])
        self.assertEqual((a.end, a.p_end), (362, 121))

    def test4_every_tct_extended(self):
        blocks = [protein(25, 10 + k, exclude="P") for k in range(6)]
        p, c = blocks[0], encode(blocks[0])
        for k, b in enumerate(blocks[1:]):
            p += "P" + b
            c += ["TCT" + "AGTAG"[k]] + encode(b)
        want, pos = [], 0
        for u in c:
            if len(u) == 4:
                want.append((pos, u))
            pos += len(u)
        a = self.one("".join(c), p, mode="quad")
        self.assertEqual(a.shifts, [])
        self.assertEqual(a.n_four_base, 5)
        self.assertEqual([(u.start, u.bases) for u in a.quads], want)
        self.assertEqual(a.query_aln, p)
        a = self.one("".join(c), p, mode="unbiased")
        self.assertEqual([(u.start, u.bases) for u in a.shifts], want)
        self.assertTrue(all(u.shift == 1 for u in a.shifts))

    def test5_stop_penalised(self):
        p = protein(60, 6) + "W" + protein(60, 7)
        good = self.one("".join(encode(p)), p)
        c = encode(p); c[60] = "TAA"
        a = self.one("".join(c), p)
        self.assertEqual((a.n_stops, a.query_aln[60]), (1, "*"))
        self.assertEqual(good.score - a.score, 11 + 20)     # lose W/W = 11, pay 20
        c[60] = "TGA"                                       # Trp in table 4, stop in table 1
        self.assertEqual(self.one("".join(c), p, table=4).score, good.score)
        # Closing the frameshift escape isolates the exact stop cost ...
        a = self.one("".join(c), p, table=1, frameshift=-40)
        self.assertEqual((a.score, a.n_stops), (good.score - 31, 1))
        # ... because at the default -12 a compensating +1/-1 pair (cost 26 here) is cheaper
        # than reading through this stop. Stops can therefore create PAIRED shifts.
        a = self.one("".join(c), p, table=1)
        self.assertEqual((a.score, a.n_stops), (good.score - 26, 0))
        self.assertEqual(sorted(u.shift for u in a.shifts), [-1, 1])


class Extra(unittest.TestCase):
    def test_matches_brute_force_and_rescoring(self):
        r = random.Random(0)
        for t in range(150):
            prot = protein(r.randint(3, 14), 1000 + t)
            u = [r.choice(["TCTA", "TCCG", "TCT", "TA", "TAA"]) if r.random() < .25 else CODON[a]
                 for a in prot]
            if t % 3 == 0:
                u.insert(len(u) // 2, r.choice(["TCTAGCA", "GGTTCCT", "TAA"]))
            nt = "".join(r.choice("ACGT") for _ in range(5)) + "".join(u) + "ACG"
            p = Params(mode=r.choice(["unbiased", "quad"]), gap_open=r.choice([-12, -3]),
                       frameshift=r.choice([-12, -3, 0]), stop=r.choice([-20, -2]),
                       fs_residue=r.choice(["first", "any", "neutral"]))
            got = align(nt, prot, p)
            self.assertEqual(got[0] if got else 0, brute(nt, prot, p))
            if got:
                self.assertEqual(rescore(got[5], p), got[0])
                self.assertEqual("".join(x.bases for x in got[5]), nt[got[1]:got[2]])
                self.assertEqual("".join(x.ref for x in got[5]).replace("-", ""), prot[got[3]:got[4]])

    def test_reverse_strand_coordinates(self):
        p = protein(60, 2) + "S" + protein(60, 3)
        c = encode(p); c[60] = "TCTG"
        contig = "ACGTACG" + revcomp("".join(c)) + "TTGCA"
        a, = find_alignments("nt", contig, "p", p)
        self.assertEqual(a.strand, "-")
        u, = a.shifts
        s, e = a.fwd(u.start, u.start + 4)
        self.assertEqual(revcomp(contig[s - 1:e]), "TCTG")

    def test_no_favouring_of_tct_in_unbiased_tables(self):
        s2, s3, s4, _, isq = _tables(Params())
        self.assertFalse(isq.any())
        for k in range(625):        # every 4-base unit = its first triplet + the same penalty
            self.assertTrue((s4[k] == s3[k // 5] - 12).all())
        self.assertEqual(genetic_code(4)["TGA"], "W")

    def test_stop_not_free_in_insertion(self):
        l, r_ = protein(60, 6), protein(60, 7)
        g = "".join(encode(l)) + "GCA" + "".join(encode(r_))
        b = "".join(encode(l)) + "TAA" + "".join(encode(r_))
        self.assertEqual(align(g, l + r_)[0] - align(b, l + r_)[0], 20)

    def test_speed_40kb_by_400aa(self):
        r = random.Random(1)
        nt = "".join(r.choice("ACGT") for _ in range(40000))
        t = time.time()
        align(nt, protein(400, 9), Params(mode="quad"))
        self.assertLess(time.time() - t, 120)


if __name__ == "__main__":
    unittest.main()
