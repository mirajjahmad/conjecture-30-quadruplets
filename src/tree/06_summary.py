"""Print sister groups in every finished tree."""
import glob, os
from treeio import *
if __name__ == "__main__":
    for p in sorted(glob.glob(D + "/run/*.iqtree")):
        q = p[:-7] + ".treefile"; n = os.path.basename(q)[:-9]
        if n.startswith(("con_", "au_")): continue
        t, r = load(q); al = {x.name for x in t.get_terminals()}
        print(f"\n{n} (outgroup rooted on {len(r or [])} tips)")
        G = [x for x in FLORIDA if x in al]
        print("  sp1+2 | own, sister, parent:", sister(t, SP)); print("  Laby+Florida+sp clade:", sister(t, SP + G + ["Labyrinthula"]))
        print("  Florida+sp clade:", sister(t, SP + G))
        for x in G: print("  ", x, sister(t, [x])[2:])
