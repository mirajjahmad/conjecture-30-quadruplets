"""How full were UCU/UCC (as serine) just before the four-base code? Ancestral reconstruction on the trees.
Trait: logit of UCY/(UCY+UCR), with its counting error. Models: Brownian motion (BM) and Ornstein-Uhlenbeck (OU,
pulls towards a common mean, i.e. works AGAINST a low ancestor here). Species 1/2 are left out of the data
(they already changed) and only mark the node: the point where their branch joins the rest.
Also: least number of empty/used switches (threshold 15%), with that node forced to either state.
usage: python src/hunt/ancestor.py TREEFILE [DROP,DROP]"""
import json, sys
import numpy as np
from Bio import Phylo
Y = json.load(open("data/hunt/place/ybias.json")); Y["M2"] = {"TCT": 20, "TCA": 45, "GTT": 67, "GTA": 124, "CCT": 12, "CCA": 22, "ACT": 15, "ACA": 29, "GCT": 31, "GCA": 50}  # genomes.py codons, bins4
Y.update({k: v for k, v in json.load(open("data/hunt/cds/out.json")).items()})
def counts(t, b=("TC",)):
    c = Y[t]; g = lambda x, z: sum(c.get(x + w, 0) for w in z)
    return sum(g(x, "TC") for x in b), sum(g(x, "AG") for x in b)
def main(path, drop=()):
    T = Phylo.read(path, "newick"); T.root_with_outgroup("Cafeteria")
    tips = [x.name for x in T.get_terminals() if x.name not in ("species1", "species2") and x.name not in drop]
    node = T.get_path(T.common_ancestor("species1", "species2"))
    node = node[-2] if len(node) > 1 else T.root     # where the species 1/2 branch joins the others
    pts = [T.root] + T.get_nonterminals(); tn = {x.name: x for x in T.get_terminals()}
    d = lambda a, b: T.distance(a, b)
    n = len(tips); M = np.array([[d(tn[a], tn[b]) for b in tips] for a in tips]); h = np.array([d(tn[a], node) for a in tips])
    print(path, "| tips", n)
    for lab, box in (("UCN (serine)", ("TC",)), ("GUN+GCN+ACN+CCN", ("GT", "GC", "AC", "CC"))):
        k = np.array([counts(t, box) for t in tips], float); y = np.log((k[:, 0] + .5) / (k[:, 1] + .5)); e = 1 / (k[:, 0] + .5) + 1 / (k[:, 1] + .5)
        for mod in ("BM", "OU"):
            best = None
            for s2 in np.geomspace(.05, 200, 60):
                for al in ([0] if mod == "BM" else np.geomspace(.05, 20, 30)):
                    if mod == "BM":   # covariance relative to the node itself (Gromov product); node value = flat-prior mean
                        C = s2 * (h[:, None] + h[None] - M) / 2 + np.diag(e); c0 = np.zeros(n)
                    else: C = s2 * np.exp(-al * M) + np.diag(e); c0 = s2 * np.exp(-al * h)
                    L, ld = np.linalg.inv(C), np.linalg.slogdet(C)[1]; o = np.ones(n); i = o @ L @ o; mu = o @ L @ y / i; r = y - mu
                    ll = -.5 * (ld + r @ L @ r + np.log(i))
                    if best is None or ll > best[0]:
                        m = mu + c0 @ L @ r; v = (0 if mod == "BM" else s2 - c0 @ L @ c0) + (1 - (c0 @ L @ o)) ** 2 / i
                        best = (ll, m, v, s2, al)
            ll, m, v, s2, al = best; p = lambda x: 100 / (1 + np.exp(-x))
            print(f"  {lab:17} {mod}: before the change {p(m):5.1f}% U/C  (95% {p(m-1.96*v**.5):.1f}-{p(m+1.96*v**.5):.1f})  logL {ll:.1f} s2 {s2:.2g} alpha {al:.2g}")
    st = {t: int(counts(t)[0] / sum(counts(t)) > .15) for t in tips}
    def cost(x, fix):   # Sankoff, equal costs, node forced
        if x.is_terminal(): c = [0, 0] if x.name not in st else [0 if st[x.name] == s else 9e9 for s in (0, 1)]
        else:
            q = [cost(z, fix) for z in x.clades]; c = [sum(min(z[t] + (t != s) for t in (0, 1)) for z in q) for s in (0, 1)]
        if x is node: c = [c[s] if s == fix else 9e9 for s in (0, 1)]
        return c
    print("  switches needed if ancestor EMPTY:", min(cost(T.root, 0)), "| if ancestor USED them:", min(cost(T.root, 1)), "| tip states", "".join(f" {t}:{'used' if s else 'EMPTY'}" for t, s in st.items()))
if __name__ == "__main__": main(sys.argv[1], sys.argv[2].split(",") if len(sys.argv) > 2 else ())
