"""Small tRNA gene finder (Infernal, tRNAscan-SE and ARAGORN do not run on this machine).
Cloverleaf: acceptor 7 | 2 | D stem 3-4, loop 6-13 | 1 | anticodon stem 5, loop 7 | variable 3-24 | T stem 5, loop 7 | acceptor 7 | base 73.
Score = log-odds against the contig's own base composition; pair and base frequencies are learned from annotated stramenopile
mitochondrial tRNAs (train()). No assumption is made about which anticodons exist."""
import json, math, os
from collections import Counter
C = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(C)[::-1]
WC = {"AT", "TA", "GC", "CG"}; GU = {"GT", "TG"}
MODEL = "data/trna/model.json"
def hand():
    pair = {a + b: (1.4 if a + b in WC else .3 if a + b in GU else -1.6) for a in "ACGT" for b in "ACGT"}
    M = {"pair": {k: pair for k in ("acc", "D", "ac", "T")}, "pos": {}, "GG": 1.5, "var": {}}
    for p, w in {"8": {"T": 1.2}, "32": {"C": .5, "T": .8}, "33": {"T": 1.6}, "37": {"A": .8, "G": .6}, "54": {"T": 1}, "55": {"T": 1.2}, "56": {"C": 1.2}, "57": {"A": .5, "G": .5}, "58": {"A": 1.2}}.items():
        M["pos"][p] = {b: w.get(b, -1.5) for b in "ACGT"}
    return M
def model(): return json.load(open(MODEL))
class F:
    def __init__(s, M): s.M = M
    def st(s, k, x, y):  # x 5'->3', y 5'->3' pairing strand
        P = s.M["pair"][k]; return sum(P.get(a + b, -1) for a, b in zip(x, reversed(y)))
    def po(s, p, b): return s.M["pos"].get(p, {}).get(b, 0)
    def at(s, q, i):
        """best cloverleaf with the anticodon loop starting (base 32) at i"""
        n = len(q)
        if i < 25 or i + 40 > n: return None
        a = s.st("ac", q[i-5:i], q[i+7:i+12]) + s.po("32", q[i]) + s.po("33", q[i+1]) + s.po("37", q[i+5]) + s.po("38", q[i+6])
        if a < 0: return None
        T = []
        for v in range(3, 25):
            j = i + 12 + v
            if j + 25 > n: break
            t = s.st("T", q[j:j+5], q[j+12:j+17]) + sum(s.po(str(54 + k), q[j+5+k]) for k in range(7)) + s.M["var"].get(str(v), -1.0 if s.M["var"] else 0)
            if t > 0: T.append((t, v, j))
        if not T: return None
        D = []; e = i - 6   # base 26 at e; D stem 3' strand ends at e
        for ds in (4, 3):
            for dl in range(6, 14):
                b = e - 2 * ds - dl   # first base of D stem 5'
                if b < 9: break
                for g in ((0,) if ds == 4 else (0, 1)):   # 3-bp stem: base 13/22 unpaired is inside the loop
                    lp = q[b+ds:b+ds+dl]; w = s.st("D", q[b:b+ds], q[e-ds:e]) + (s.M["GG"] if "GG" in lp[2:9] else -s.M["GG"] / 2) + s.po("26", q[e]) - (1 if ds == 3 else 0)
                    x = b - 2; D.append((w + s.po("8", q[x]) + s.po("9", q[x+1]), ds, dl, x)); break
        best = None
        for t, v, j in T:
            for d, ds, dl, x in D:
                y = j + 17
                if x < 7: continue
                w = a + t + d + s.st("acc", q[x-7:x], q[y:y+7])
                if best is None or w > best[0]: best = (w, x - 7, y + 8, v, ds, dl)
        if not best: return None
        w, s0, e0, v, ds, dl = best
        return {"score": round(w, 2), "start": s0, "end": min(e0, n), "seq": q[s0:e0], "ac": q[i+2:i+5], "loop": q[i:i+7], "acstem": q[i-5:i] + "/" + q[i+7:i+12], "var": v, "ds": ds, "dl": dl, "i": i - s0, "disc": q[e0-1:e0]}
    def scan(s, q, cut):
        q = q.upper().replace("U", "T"); L = len(q); H = []
        for sd, z in (("+", q), ("-", rc(q))):
            for i in range(25, L - 39):
                if z[i+1] != "T": continue
                h = s.at(z, i)
                if h and h["score"] >= cut:
                    h["strand"] = sd; h["pos"] = h["start"] if sd == "+" else L - h["end"]; H.append(h)
        H.sort(key=lambda h: -h["score"]); K = []
        for h in H:
            if all(h["pos"] + len(h["seq"]) <= k["pos"] + 15 or k["pos"] + len(k["seq"]) <= h["pos"] + 15 for k in K): K.append(h)
        return sorted(K, key=lambda h: h["pos"])
def train(seqs, rounds=3):
    M = hand()
    for r in range(rounds):
        f = F(M); P = {k: Counter() for k in ("acc", "D", "ac", "T")}; B = {}; V = Counter(); gg = n = 0; bg = Counter("".join(seqs)); tot = sum(bg[b] for b in "ACGT"); bg = {b: bg[b] / tot for b in "ACGT"}
        for q in seqs:
            z = [h for i in range(25, len(q) - 39) if (h := f.at(q, i))]
            if not z: continue
            h = max(z, key=lambda h: h["score"])
            if h["start"] > 20 or h["score"] < 8: continue
            s = h["seq"]; i = h["i"]; v, ds, dl = h["var"], h["ds"], h["dl"]; n += 1; V[v] += 1
            def add(k, x, y): P[k].update(a + b for a, b in zip(x, reversed(y)))
            add("acc", s[:7], s[-8:-1]); add("ac", s[i-5:i], s[i+7:i+12]); j = i + 12 + v; add("T", s[j:j+5], s[j+12:j+17]); add("D", s[9:9+ds], s[i-6-ds:i-6]); gg += "GG" in s[9+ds:9+ds+dl][2:9]
            for p, c in (("8", s[7]), ("9", s[8]), ("26", s[i-6]), ("32", s[i]), ("33", s[i+1]), ("37", s[i+5]), ("38", s[i+6]), *((str(54 + k), s[j+5+k]) for k in range(7))): B.setdefault(p, Counter())[c] += 1
        lo = lambda c, k, b, N: math.log((c[k] + .5) / (N + .5 * (16 if len(k) == 2 else 4)) / b)
        M = {"pair": {k: {a + b: lo(c, a + b, bg[a] * bg[b], sum(c.values())) for a in "ACGT" for b in "ACGT"} for k, c in P.items()}, "pos": {p: {b: lo(c, b, bg[b], sum(c.values())) for b in "ACGT"} for p, c in B.items()},
             "GG": math.log(max(gg, 1) / n / .25), "var": {str(v): max(-3, math.log((V[v] + .5) / (n + 11) * 22)) for v in range(3, 25)}, "n": n}
    return M
