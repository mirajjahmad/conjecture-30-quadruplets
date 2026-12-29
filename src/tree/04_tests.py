"""Tree step 4: AU tests. Each hypothesis is a constrained ML search listing every tip (so nothing floats
into the tested clade), then all trees are compared on the same matrix and model with 10,000 RELL replicates.
Matrices: main (all tips) and drop_small (without c1548, c4646, c1509). Models: partitioned, and on main
LG+C20+F+G (trees searched with PMSF, then all scored under the full mixture)."""
import json, re
from concurrent.futures import ThreadPoolExecutor
from common import *
R = D + "/run/"; S = "(species1,species2)"
HYP = {  # name: (constrained clade, tips it needs)
    "sister_relA_core": (f"({S},relA_core)", ["relA_core"]),
    "sister_c1590": (f"({S},c1590)", ["c1590"]),
    "sister_c1509": (f"({S},c1509)", ["c1509"]),
    "sister_Labyrinthula": (f"({S},Labyrinthula)", ["Labyrinthula"]),
    "sister_all_Florida": (f"({S},(FLORIDA))", FLORIDA[:2]),
    "clade_sp12_relA_c1590_any_order": (f"({S},relA_core,c1590)", FLORIDA[:2])}


def table(path):
    """Parse the USER TREES block: logL deltaL bp-RELL p-KH p-SH p-WKH p-WSH c-ELW p-AU."""
    t = open(path, encoding="utf-8").read().split("USER TREES")[1]; out = []
    for l in t.split("\n"):
        m = re.match(r"\s*(\d+)\s+(-\d[\d.]*)\s+(.*)", l)
        if m:
            v = [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?", m[3])]
            out.append(dict(logL=float(m[2]), delta=v[0], pAU=v[-1], pSH=v[3]))
    return out


if __name__ == "__main__":
    sets = [("main", ["-p", R + "main.best_scheme.nex"], "part", 6), ("drop_small", ["-p", R + "drop_small.best_scheme.nex"], "part", 6),
            ("main", ["-m", "LG+C20+F+G"], "c20", 10), ("drop_small", ["-m", "LG+C20+F+G"], "c20", 10)]
    res = {}
    for ds, model, mn, th in sets:
        tips = list(fa(R + ds + ".fa")); jobs = {}; al = ["-s", R + ds + ".fa", *model]
        for h, (cl, need) in HYP.items():
            if any(x not in tips for x in need): continue
            cl = cl.replace("FLORIDA", ",".join(x for x in FLORIDA if x in tips))
            inn = set(re.findall(r"\w+", cl)); g = f"{R}con_{h}_{ds}.tre"
            open(g, "w", newline="\n").write(f"({cl},{','.join(t for t in tips if t not in inn)});\n")
            jobs[h] = ([*al, *(["-ft", R + ds + ".treefile"] if mn == "c20" else []), "-g", g], f"{R}con_{h}_{ds}_{mn}", th)
        with ThreadPoolExecutor(5 if mn == "part" else 3) as ex: list(ex.map(lambda j: iq(*j), jobs.values()))
        free = R + ds + ("_c20" if mn == "c20" else "")
        names = ["unconstrained_ML", *jobs]
        with open(f"{R}au_{ds}_{mn}.in.tre", "w", newline="\n") as f:
            for p in [free, *(j[1] for j in jobs.values())]: f.write(open(p + ".treefile").read().strip() + "\n")
        iq([*al, "-te", free + ".treefile", "-z", f"{R}au_{ds}_{mn}.in.tre", "-zb", "10000", "-au"], f"{R}au_{ds}_{mn}", 16)
        res[f"{ds}_{mn}"] = dict(zip(names, table(f"{R}au_{ds}_{mn}.iqtree")))
        json.dump(res, open(D + "/au.json", "w", newline="\n"), indent=1)
        print(ds, mn, flush=True)
        for k, v in res[f"{ds}_{mn}"].items(): print("  ", k, v, flush=True)
