"""Tree step 2: align each gene, merge pieces per tip, trim, mask, concatenate, coverage tables.

- References: MAFFT L-INS-i. Species 1/2 and Florida pieces are then added with --addfragments (L-INS-i style),
  so a fragment never drives the reference alignment.
- Per contig/gene the decoding panel with fewer frameshifts is used, then the longer piece.
- Pieces of one tip are merged column by column: each residue is used once; disagreeing columns become X.
- Trim rule: keep a column if at least half of the reference tips that have the gene have a residue in it.
- Quadruplet mask: drop every column in which species 1 or 2 has a residue read from a four-base unit.
"""
import json, os, pickle
from common import *

if __name__ == "__main__":
    os.makedirs(D + "/aln", exist_ok=True)
    R = {k.split(".")[0]: v for k, v in pickle.load(open("data/q2/refprots.pkl", "rb")).items()}
    allref = {**REFS, **LONG}
    P = json.load(open(D + "/pieces.json")); best = {}
    for pn in ("wide", "phyt"):
        for x in P[pn]:
            # key by contig+gene+strand; overlapping pieces from two panels are the same locus
            k = (x["tip"], x["gene"], x["contig"]); q = (-x["shifts"] - x["stops"], len(x["seq"]))
            if k not in best or q > best[k][0]: best[k] = (q, pn, x)
    pieces = [dict(v[2], panel=v[1]) for v in best.values()]
    sets = {"main": {n for n, _ in REFS.values()}, "long": {n for n, _ in allref.values()}}
    info = {"conflicts": [], "genes": {}, "quads": {}, "panel": {f"{k[0]}|{k[1]}|{k[2]}": v[1] for k, v in best.items()}}
    trimmed = {}; masked = {}; pair = {}
    for g in GENES:
        ref = {n: "".join(c for c in R[a][2][g].upper() if c.isalpha()) for a, (n, _) in allref.items() if g in R[a][2]}
        wfa(f"{D}/aln/{g}.ref.fa", ref)
        mafft(["--localpair", "--maxiterate", "1000", "--quiet", "--anysymbol", os.path.abspath(f"{D}/aln/{g}.ref.fa")], f"{D}/aln/{g}.ref.aln")
        ps = [x for x in pieces if x["gene"] == g]
        wfa(f"{D}/aln/{g}.frag.fa", {f"p{i}": x["seq"] for i, x in enumerate(ps)})
        mafft(["--localpair", "--maxiterate", "1000", "--quiet", "--anysymbol", "--addfragments", os.path.abspath(f"{D}/aln/{g}.frag.fa"), os.path.abspath(f"{D}/aln/{g}.ref.aln")], f"{D}/aln/{g}.all.aln")
        A = fa(f"{D}/aln/{g}.all.aln"); L = len(next(iter(A.values()))); M = {n: A[n] for n in ref}; qcol = set()
        for t in SP + FLORIDA:
            row = ["-"] * L; hit = False; ov = same = 0
            for i, x in enumerate(ps):
                if x["tip"] != t: continue
                hit = True; k = -1; q = set(x["quad"])
                for c, a in enumerate(A[f"p{i}"]):
                    if a == "-": continue
                    k += 1
                    if k in q: qcol.add(c)
                    if row[c] == "-": row[c] = a
                    else:
                        ov += 1; same += row[c].upper() == a.upper()
                        if row[c].upper() != a.upper(): row[c] = "X"
            if ov: info["conflicts"].append([t, g, ov, same])
            if hit: M[t] = "".join(row)
        rr = [n for n in ref if n in sets["main"]]
        keep = [c for c in range(L) if 2 * sum(M[n][c] != "-" for n in rr) >= len(rr)]
        trimmed[g] = {t: "".join(s[c].upper() for c in keep) for t, s in M.items()}
        km = [c for c in keep if c not in qcol]
        masked[g] = {t: "".join(s[c].upper() for c in km) for t, s in M.items()}
        info["genes"][g] = {"aligned": L, "kept": len(keep), "masked": len(keep) - len(km)}
        wfa(f"{D}/aln/{g}.trim.fa", trimmed[g])
    n = lambda s: sum(c not in "-X" for c in s)
    drop = lambda d, names: {g: {t: s for t, s in v.items() if t in names} for g, v in d.items()}
    tips = [x for x, _ in REFS.values()] + SP + FLORIDA

    def write(name, d, names):
        """Concatenated fasta + RAxML-style NEXUS partitions."""
        os.makedirs(D + "/run", exist_ok=True); cat = {t: "" for t in names}; pos = 1; parts = []
        for g in GENES:
            v = d[g]; l = len(next(iter(v.values()))); parts.append((g, pos, pos + l - 1)); pos += l
            for t in names: cat[t] += v.get(t, "-" * l)
        wfa(f"{D}/run/{name}.fa", cat)
        with open(f"{D}/run/{name}.nex", "w", newline="\n") as f:
            f.write("#nexus\nbegin sets;\n" + "".join(f"  charset {g} = {a}-{b};\n" for g, a, b in parts) + "end;\n")
    write("main", trimmed, tips); write("mask", masked, tips); write("long", trimmed, tips + [x for x, _ in LONG.values()])
    for t in FLORIDA: write("drop_" + t, trimmed, [x for x in tips if x != t])
    write("drop_all_florida", trimmed, [x for x in tips if x not in FLORIDA])
    write("drop_small", trimmed, [x for x in tips if x not in ("c1548", "c4646", "c1509")])
    for g in ("cox1", "cob", "nad1", "nad5", "cox3"): wfa(f"{D}/run/gene_{g}.fa", {t: trimmed[g][t] for t in tips if t in trimmed[g] and n(trimmed[g][t]) >= 30})
    info["coverage"] = {t: {g: n(trimmed[g].get(t, "")) for g in GENES} for t in tips + [x for x, _ in LONG.values()]}
    F = SP + FLORIDA
    info["shared"] = {a: {b: {g: s for g in GENES if (s := sum(x not in "-X" and y not in "-X" for x, y in zip(trimmed[g].get(a, ""), trimmed[g].get(b, ""))))} for b in F + ["Labyrinthula"] if b != a} for a in F}
    info["identity"] = {a: {b: [m, k] for b in F + LABY + ["Cafeteria", "Phytophthora"] if b != a for z in [[(x, y) for g in GENES for x, y in zip(trimmed[g].get(a, ""), trimmed[g].get(b, "")) if x not in "-X" and y not in "-X"]] for m, k in [(sum(x == y for x, y in z), len(z))]} for a in F}
    json.dump(info, open(D + "/align_info.json", "w", newline="\n"), indent=1)
    print("columns", info["genes"]); print("total", sum(v["kept"] for v in info["genes"].values()), "quad-masked", sum(v["masked"] for v in info["genes"].values()))
    print("merged overlaps (tip, gene, columns, identical)", info["conflicts"])
    for t in F: print(t, sum(info["coverage"][t].values()), {g: v for g, v in info["coverage"][t].items() if v})
    for a in F: print("shared", a, {b: v for b, v in info["shared"][a].items()})
    for a in F: print("ident", a, {b: f"{m/k:.2f}/{k}" if k else "0" for b, (m, k) in info["identity"][a].items()})
