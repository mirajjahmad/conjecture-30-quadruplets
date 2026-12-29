"""Every sizeable new contig as its own tip: one quick tree per gene, asking which contigs fall with species 1+2.
usage: BINS=<known + one bin per contig> OUT=<dir> python src/hunt/genetrees.py   (after genomes.py codons, align)"""
import os, re
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from Bio import Phylo
from common import *
O = os.environ["OUT"] + "/"; A = fa(O + "all.fa")
pos = {l.split()[1]: [int(z) for z in l.split("=")[1].strip(" ;\n").split("-")] for l in open(O + "all.nex") if "charset" in l}
def job(g):
    a, b = pos[g]; S = {t: s[a - 1:b] for t, s in A.items()}; n = b - a + 1
    S = {t: s for t, s in S.items() if sum(c not in "-X" for c in s) >= max(60, .3 * n)}
    if not {"species1", "species2"} & set(S): return g, None
    wfa(f"{O}gt.{g}.fa", S); iq(["-s", f"{O}gt.{g}.fa", "-m", "LG+F+G4", "-B", "1000", "-alrt", "1000"], f"{O}gt.{g}", 3); return g, len(S)
if __name__ == "__main__":
    G = [g for g in GENES if g in pos and g not in ("atp9", "nad4L", "rps12")]
    with ThreadPoolExecutor(9) as ex: N = dict(ex.map(job, G))
    for g in G:
        if not N[g]: continue
        T = Phylo.read(f"{O}gt.{g}.treefile", "newick"); names = {x.name for x in T.get_terminals()}
        T.root_with_outgroup(next(t for t in ("Cafeteria", "Phytophthora", "Heterosigma") if t in names))
        sp = [t for t in ("species1", "species2") if t in names]; node = T.common_ancestor(*sp) if len(sp) > 1 else next(x for x in T.get_terminals() if x.name == sp[0]); path = T.get_path(node); print(f"\n{g}: {N[g]} tips")
        for up in reversed(path[:-1]):
            m = sorted({x.name for x in up.get_terminals()} - set(sp)); print("   +", up.name or up.confidence, len(m), m[:14])
            if len(m) > 8: break
