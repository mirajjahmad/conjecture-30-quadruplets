"""Final set (all organisms incl. N, Q, Av, PLA, ELK, LB and the Auckland genomes W, V): two models, then an AU test of what is the sister of species 1+2."""
import re, importlib
from concurrent.futures import ThreadPoolExecutor
from common import *
T = importlib.import_module("04_tests"); O = "data/hunt/place8/"; U = ["-B", "1000", "-alrt", "1000"]
J = {"all.lgp": (["-s", O + "all.fa", "-p", O + "all.nex", "-m", "MFP", "-mset", "LG,mtZOA,cpREV", *U], 14), "all.c20": (["-s", O + "all.fa", "-m", "LG+C20+F+G", *U], 16)}
with ThreadPoolExecutor(2) as ex: list(ex.map(lambda k: iq(J[k][0], O + k, J[k][1]), J))
for k in J: print(k, re.sub(r":[\d.e-]+", "", open(O + k + ".treefile").read()), flush=True)
S = "(species1,species2)"; H = "(relA,B607,C715,A589,H,Av,V)"; F = "(mx,M2,PLA,ELK,N,Q)"
C = {"W_with_sp12": f"({S},W)", "W_with_mxfam": f"({F},W)", "W_with_Hgroup": f"({H},W)", "W_with_sp12_mxfam": f"(({S},{F}),W)", "W_outside_three": f"(({S},{F},{H}),W)",
     "mxfam_with_sp12": f"({S},{F})", "W_mxfam_with_sp12": f"({S},({F},W))"}   # V is only assumed to sit in the H group if the free tree says so
tips = list(fa(O + "all.fa")); P = ["-p", O + "all.lgp.best_scheme.nex"]
def con(h):
    c = C[h]; inn = [t for t in tips if t in c.replace("(", ",").replace(")", ",").split(",")]; g = f"{O}con_{h}.tre"
    open(g, "w", newline="\n").write(f"({c},{','.join(t for t in tips if t not in inn)});\n"); iq(["-s", O + "all.fa", *P, "-g", g], O + "con_" + h, 7)
with ThreadPoolExecutor(4) as ex: list(ex.map(con, C))
open(O + "au.in.tre", "w", newline="\n").writelines(open(p + ".treefile").read().strip() + "\n" for p in [O + "all.lgp", *(O + "con_" + h for h in C)])
iq(["-s", O + "all.fa", *P, "-te", O + "all.lgp.treefile", "-z", O + "au.in.tre", "-zb", "10000", "-au"], O + "au", 16)
for n, r in zip(["best", *C], T.table(O + "au.iqtree")): print(n, r)
