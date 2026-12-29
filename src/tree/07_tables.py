"""Print the markdown tables used in the report: coverage, robustness, AU, gene-by-gene order."""
import json
from treeio import *
R = D + "/run/"
SH = {"relA_core": "relA", "Labyrinthula": "Laby"}
if __name__ == "__main__":
    I = json.load(open(D + "/align_info.json")); G = I["genes"]; T = sum(v["kept"] for v in G.values())
    print("| Tip | " + " | ".join(GENES) + " | Total | % |\n|" + "---|" * (len(GENES) + 3))
    print("| *columns kept* | " + " | ".join(str(G[g]["kept"]) for g in GENES) + f" | {T} | |")
    print("| *quadruplet columns* | " + " | ".join(str(G[g]["masked"]) for g in GENES) + f" | {sum(v['masked'] for v in G.values())} | |")
    tips = SP + FLORIDA + [n for n, _ in REFS.values()]
    for t in tips:
        v = I["coverage"][t]; s = sum(v.values()); print(f"| {t} | " + " | ".join(str(v[g] or "-") for g in GENES) + f" | {s} | {100*s/T:.0f} |")
    print("\n| Run | Sister of sp1+2 | support | Florida+sp clade | + Labyrinthula |\n|---|---|---|---|---|")
    runs = ["main", "mask", "main_c20", "mask_c20", "main_lg4x", "long", "drop_all_florida", "drop_small", "drop_small_c20", "drop_c4646_c20"] + ["drop_" + x for x in FLORIDA] + ["only_" + x for x in FLORIDA] + ["only_relA_core_c20", "only_c1590_c20"] + ["gene_" + g for g in ("cox1", "cob", "nad1", "nad5", "cox3")]
    for n in runs:
        t, _ = load(R + n + ".treefile"); F = [x for x in FLORIDA if x in {y.name for y in t.get_terminals()}]
        a = sister(t, SP); b = sister(t, SP + F); c = sister(t, SP + F + ["Labyrinthula"]); f = lambda z: z[1] if z[0] else "not a clade"
        print(f"| {n} | {', '.join(SH.get(x, x) for x in a[2])} | {a[3]} | {f(b) if F else 'n/a'} | {f(c)} |")
    A = json.load(open(D + "/au.json")); K = list(A); print("\n| Hypothesis | " + " | ".join(K) + " |\n|" + "---|" * (len(K) + 1))
    for h in A[K[0]]: print(f"| {h} | " + " | ".join(f"{A[k][h]['delta']:.1f} / {A[k][h]['pAU']:.2g}" if h in A[k] else "-" for k in K) + " |")
    print("\nstem and pairwise distances (main tree)"); t, _ = load(R + "main.treefile")
    for n in SP + FLORIDA + ["Labyrinthula"]: print(n, round(t.distance(n, "species2"), 2), "terminal", round(next(x for x in t.get_terminals() if x.name == n).branch_length, 3))
    print("sp1+2 stem", next(c.branch_length for c in t.get_nonterminals() if {x.name for x in c.get_terminals()} == set(SP)))
    print("decoding panel used", I["panel"])
