"""Where can mx sit? Constrained trees + AU test on the 'all' set (partition model)."""
import importlib
from common import *
T = importlib.import_module("04_tests"); O = "data/hunt/place/"
S = "(species1,species2)"; H = "(relA,B607,C715,A589,H)"
C = {"mx_with_sp12": f"({S},mx)", "mx_with_H_group": f"({H},mx)", "mx_outside_both": f"(({S},{H}),mx)", "mx_with_E263": "(E263,mx)", "mx_with_D275": "(D275,mx)", "mx_outermost": f"(({S},{H},E263,D275),mx)"}
tips = list(fa(O + "all.fa")); P = ["-p", O + "all.lgp.best_scheme.nex"]; tr = [O + "all.lgp"]
for h, c in C.items():
    inn = [t for t in tips if t in c.replace("(", ",").replace(")", ",").split(",")]; g = f"{O}con_{h}.tre"
    open(g, "w", newline="\n").write(f"({c},{','.join(t for t in tips if t not in inn)});\n")
    iq(["-s", O + "all.fa", *P, "-g", g], O + "con_" + h, 8); tr.append(O + "con_" + h)
open(O + "au.in.tre", "w", newline="\n").writelines(open(p + ".treefile").read().strip() + "\n" for p in tr)
iq(["-s", O + "all.fa", *P, "-te", O + "all.lgp.treefile", "-z", O + "au.in.tre", "-zb", "10000", "-au"], O + "au", 8)
for n, r in zip(["best", *C], T.table(O + "au.iqtree")): print(n, r)
