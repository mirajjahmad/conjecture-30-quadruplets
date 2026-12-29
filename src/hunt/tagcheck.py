"""Are frame breaks in an organism explained by an in-frame TAG that is really a sense codon?
For each +1/-1 (or -1/+1) pair: re-read the stretch between them in the unshifted frame and look for TAG/TAA.
Also: residues the references have at every TAG (aligned directly or inside such a pair)."""
import json, sys
from collections import Counter
from genomes import seqof
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
X = json.load(open(sys.argv[1])); T = Counter(); res = Counter(); names = set(sys.argv[2].split(","))
for b, i, g, st, sc, us in X:
    if b not in names: continue
    s = seqof(i); s = s if st == "+" else rc(s); off = None
    for o in range(-3, 4):   # coordinate offset between unit starts and sequence
        if all(s[u[0] + o:u[0] + o + len(u[1])] == u[1] for u in us[:40]): off = o; break
    if off is None: print("no offset", i, g); continue
    for u in us:
        if u[1] == "TAG": T[b, "TAG in frame"] += 1; res[b, u[2]] += 1
    k = 0; sh = [j for j, u in enumerate(us) if u[3]]
    while k < len(sh):
        a = sh[k]
        if k + 1 < len(sh) and us[a][3] + us[sh[k + 1]][3] == 0 and sh[k + 1] - a <= 25:
            z = sh[k + 1]; p = us[a][0] + off; e = us[z][0] + off + len(us[z][1]); w = s[p:e]
            c = [w[j:j + 3] for j in range(0, len(w) - 2, 3)]
            T[b, "pair: TAG in unshifted frame" if "TAG" in c else "pair: TAA" if "TAA" in c else "pair: no stop"] += 1; k += 2
        else: T[b, "unpaired"] += 1; k += 1
for k, v in sorted(T.items()): print(k, v)
print("reference residue at in-frame TAG:", {b: Counter({r: v for (n, r), v in res.items() if n == b}).most_common() for b in names})
