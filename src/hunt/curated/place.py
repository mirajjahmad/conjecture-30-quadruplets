"""Place the curated-source candidates on the existing 17-gene alignment, with the organisms of results/hunt-2026-12-29.
Reuses src/hunt/genomes.py unchanged: this script only writes the pieces file for the new contigs, then runs its 'align' step in our own folder.
usage: PYTHONPATH=src;src/hunt;src/tree python src/hunt/curated/place.py pieces|align|trees|au"""
import importlib, json, os, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
O = "data/hunt/curated/place"; BF = "data/hunt/curated/bins.json"
os.environ["BINS"] = BF; os.environ["OUT"] = O
for p in ("src", "src/hunt", "src/tree"): sys.path.insert(0, os.path.abspath(p))
import genomes as G
from common import fa, iq, wfa
TH = int(os.environ.get("TH", 4)); CAND = "data/hunt/curated/cand2.fa"; NEW = {"ELK": ["NODE_7880_", "NODE_8794_", "NODE_9849_"], "PLA": ["PLA_scaffold_483", "PLA_scaffold_190"]}   # NODE_214393 (atp9, other coverage) left out
def one(a):
    b, i, s = a; G.seqof = lambda _: s; return G.one((b, i))
if __name__ == "__main__":
    os.makedirs(O, exist_ok=True); cmd = sys.argv[1]
    if cmd == "pieces":
        S = fa(CAND); B = {b: [k for k in S if any(x in k for x in v)] for b, v in NEW.items()}
        with ProcessPoolExecutor(2) as ex: X = [y for r in ex.map(one, [(b, i, S[i]) for b, v in B.items() for i in v]) for y in r]
        json.dump(json.load(open("data/hunt/place2/pieces4.json")) + X, open(O + "/pieces.json", "w"))
        json.dump({**json.load(open("data/hunt/bins4.json")), **B}, open(BF, "w"), indent=1)
        for b, i, g, st, sc, us in X: print(b, i[:22], g, len(us), "aa score", round(sc), "shifts", sum(u[3] != 0 for u in us))
    if cmd == "align": subprocess.run([sys.executable, "src/hunt/genomes.py", "align"], check=True)
    if cmd == "trees":
        A = fa(O + "/all.fa"); R = ["-B", "1000", "-alrt", "1000"]
        for n, d in {"all": [], "nomx": ["mx", "M2", "ELK", "PLA"]}.items():
            wfa(f"{O}/{n}.fa", {k: v for k, v in A.items() if k not in d})
            for x, m in (("lgp", ["-p", O + "/all.nex", "-m", "MFP", "-mset", "LG,mtZOA,cpREV"]), ("c20", ["-m", "LG+C20+F+G"])):
                if x == "c20" and (n == "nomx" or len(sys.argv) < 3): continue   # LG+C20 only on request: trees c20
                iq(["-s", f"{O}/{n}.fa", *m, *R], f"{O}/{n}.{x}", TH); print(n, x, re.sub(r":[\d.e-]+", "", open(f"{O}/{n}.{x}.treefile").read().strip()), flush=True)
    if cmd == "au":   # where can the group mx + M2 + ELK + PLA sit?
        T = importlib.import_module("04_tests"); S = "(species1,species2)"; H = "(relA,B607,C715,A589,H)"; M = "(mx,M2,ELK,PLA)"
        C = {"M_with_sp12": f"({S},{M})", "M_with_H_group": f"({H},{M})", "M_outside_both": f"(({S},{H}),{M})", "M_with_E263": f"(E263,{M})", "M_with_D275": f"(D275,{M})", "M_outermost": f"(({S},{H},E263,D275),{M})"}
        tips = list(fa(O + "/all.fa")); P = ["-p", O + "/all.lgp.best_scheme.nex"]; tr = [O + "/all.lgp"]
        for h, c in C.items():
            inn = set(re.findall(r"\w+", c)); g = f"{O}/con_{h}.tre"; open(g, "w", newline="\n").write(f"({c},{','.join(t for t in tips if t not in inn)});\n")
            iq(["-s", O + "/all.fa", *P, "-g", g], f"{O}/con_{h}", TH); tr.append(f"{O}/con_{h}")
        open(O + "/au.in.tre", "w", newline="\n").writelines(open(p + ".treefile").read().strip() + "\n" for p in tr)
        iq(["-s", O + "/all.fa", *P, "-te", O + "/all.lgp.treefile", "-z", O + "/au.in.tre", "-zb", "10000", "-au"], O + "/au", TH)
        for n, r in zip(["best", *C], T.table(O + "/au.iqtree")): print(n, r)
