"""Tree step 8 (after the physical join, results/q2-joined-2026-12-28.md): relA_core and c1590 as ONE tip, relA.
Sets: all tips / without the three small contigs, each with and without relA's doubtful nad2+nad3+nad6 piece (5844).
Same partition scheme and models as main (main.best_scheme.nex), same seed. AU: every Florida tip as direct sister."""
import json
from concurrent.futures import ThreadPoolExecutor
from common import *
import importlib; T = importlib.import_module("04_tests")
R = D + "/run/"; SUP = ["-B", "1000", "-alrt", "1000"]; SMALL = ["c1548", "c4646", "c1509"]
if __name__ == "__main__":
    M = fa(R + "main.fa"); a, b = M.pop("relA_core"), M.pop("c1590")
    sh = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]; print("columns with both halves:", len(sh))
    assert not sh
    M["relA"] = "".join(x if x != "-" else y for x, y in zip(a, b))
    pos = {l.split()[1]: [int(z) for z in l.split("=")[1].strip(" ;\n").split("-")] for l in open(R + "main.nex") if "charset" in l}
    N = dict(M); r = list(N["relA"])
    for g in ("nad2", "nad3", "nad6"): r[pos[g][0] - 1:pos[g][1]] = "-" * (pos[g][1] - pos[g][0] + 1)
    N["relA"] = "".join(r)
    sets = {"mg_all": M, "mg_nosmall": {k: v for k, v in M.items() if k not in SMALL}, "mgx_all": N, "mgx_nosmall": {k: v for k, v in N.items() if k not in SMALL}}
    for n, d in sets.items(): wfa(R + n + ".fa", d); print(n, len(d), "tips; relA residues", sum(c not in "-X" for c in d["relA"]))
    P = ["-p", R + "main.best_scheme.nex"]
    with ThreadPoolExecutor(4) as ex: list(ex.map(lambda n: iq(["-s", R + n + ".fa", *P, *SUP], R + n, 7), sets))
    print("trees done", flush=True)
    res = {}; S = "(species1,species2)"
    for n in ("mg_all", "mgx_all", "mg_nosmall"):
        tips = list(sets[n]); fl = [x for x in ["relA", *SMALL] if x in tips]
        H = {f"sister_{x}": f"({S},{x})" for x in [*fl, "Labyrinthula"]}
        if len(fl) > 1: H["sister_all_Florida"] = f"({S},({','.join(fl)}))"
        jobs = {}
        for h, cl in H.items():
            inn = [t for t in tips if t in cl.replace("(", ",").replace(")", ",").split(",")]; g = f"{R}con_{h}_{n}.tre"
            open(g, "w", newline="\n").write(f"({cl},{','.join(t for t in tips if t not in inn)});\n")
            jobs[h] = (["-s", R + n + ".fa", *P, "-g", g], f"{R}con_{h}_{n}", 5)
        with ThreadPoolExecutor(6) as ex: list(ex.map(lambda j: iq(*j), jobs.values()))
        with open(f"{R}au_{n}.in.tre", "w", newline="\n") as f:
            for p in [R + n, *(j[1] for j in jobs.values())]: f.write(open(p + ".treefile").read().strip() + "\n")
        iq(["-s", R + n + ".fa", *P, "-te", R + n + ".treefile", "-z", f"{R}au_{n}.in.tre", "-zb", "10000", "-au"], f"{R}au_{n}", 16)
        res[n] = dict(zip(["best", *jobs], T.table(f"{R}au_{n}.iqtree"))); json.dump(res, open(D + "/au_merged.json", "w", newline="\n"), indent=1)
        print(n, flush=True)
        for k, v in res[n].items(): print("  ", k, v, flush=True)
    for n in ("mg_all", "mg_nosmall"): iq(["-s", R + n + ".fa", "-m", "LG+C20+F+G", "-ft", R + n + ".treefile", *SUP], R + n + "_c20", 24)
    for n in [*sets, "mg_all_c20", "mg_nosmall_c20"]: print(n, open(R + n + ".treefile").read().strip())
