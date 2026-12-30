"""Descriptive sensitivity audit from tracked tables. Run from repository root."""
from pathlib import Path
import json
import numpy as np
from Bio import Phylo

folder = Path("results/hunt-2026-12-29")
data = json.loads((folder / "ybias.json").read_text())
focal = ("species1", "species2")
near = list(set(data) - set(focal))
data.update(json.loads((folder / "outgroup_codons.json").read_text()))
# Aggregate counts only, as in ancestor.py. M2 excluded from primary contrasts.
data["M2"] = dict(TCT=20, TCA=45, GTT=67, GTA=124, CCT=12, CCA=22,
                  ACT=15, ACA=29, GCT=31, GCA=50)

def counts(name, boxes):
    return np.array([sum(data[name].get(b+x, 0) for b in boxes for x in ends)
                     for ends in ("TC", "AG")])

def shares(name):
    return [c[0]/c.sum() for c in (counts(name, ["TC"]), counts(name, ["GT","GC","AC","CC"]))]

for name in sorted(near) + list(focal):
    a,b = shares(name)
    print(name, "UCY, background, difference (pp)", *(round(100*x,2) for x in (a,b,a-b)))
for omit in ([], ["Q"], ["H","Av","W","relA"]):
    names = sorted(set(near)-set(omit))
    a,b = np.array([shares(n) for n in names]).T
    print("exclude", omit, "n", len(a), "r", round(np.corrcoef(a,b)[0,1],3),
          "median gap pp", round(100*np.median(a-b),2))
for path in sorted(folder.glob("tree_all*.nwk")):
    tree = Phylo.read(path, "newick")
    tree.root_with_outgroup("Cafeteria")
    target = tree.get_path(tree.common_ancestor(*focal))[-2]
    print(path.name)
    for drop in ([], ["M2"], ["H","Av","W","relA"]):
        for cutoff in (.01,.05,.10,.15,.20,.25):
            def cost(node, forced):
                if node.is_terminal():
                    if node.name in focal or node.name in drop:
                        return [0,0]
                    used = shares(node.name)[0] > cutoff
                    return [1000*int(s != used) for s in (0,1)]
                children = [cost(c,forced) for c in node.clades]
                return [1000 if node is target and s != forced else
                        sum(min(v[s],1+v[1-s]) for v in children) for s in (0,1)]
            print(drop, cutoff, [min(cost(tree.root,s)) for s in (0,1)])
