"""Collect contig x gene rows of all sources that beat the 1,090 reference genomes. Writes data/hunt/curated/rows.tsv, prints a summary.
Rows need: best(SP, FL) bits > RF bits, and that best hit >= 45% identity over >= 60 aa (bacterial homologues win by chance below ~35%)."""
import glob, json, os, sys
B = "data/hunt/curated/"; R = []; ST = {}
for d in glob.glob(B + "scan/*/*.done"):
    s = json.load(open(d)); k = s["src"]; S = ST.setdefault(k, dict(files=0, seqs=0, letters=0, near=0, related=0, chunks=0, ctrl_missed=0, neg=0, kinds=set()))
    S["files"] += 1; S["seqs"] += s["kept"]; S["letters"] += s["size"]; S["near"] += s["near"]; S["related"] += s["related"]; S["chunks"] += s.get("chunks", 1); S["ctrl_missed"] += s["ctrl"] < s["ctrl_n"]; S["neg"] += s["neg"]; S["kinds"].add(s["kind"])
    if not s["related"]: continue
    for l in open(d[:-5] + ".tsv"):
        x = l.rstrip("\n").split("\t"); q, L, g = x[0], int(x[1]), x[2]; sp, fl, rf = [(float(x[i]), float(x[i + 1]), int(x[i + 2]), x[i + 3]) for i in (3, 7, 11)]
        t = max(sp, fl)
        if t[0] > rf[0]: R.append([k, s["id"], q, L, g, *sp, *fl, *rf, "inner" if sp[0] > max(fl[0], rf[0]) else "florida", round(t[0] - rf[0], 1)])
G = [r for r in R if (r[6] >= 45 and r[7] >= 60 or r[10] >= 45 and r[11] >= 60)]
G.sort(key=lambda r: -r[-1])
with open(B + "rows.tsv", "w", newline="\n", encoding="utf-8") as f:
    f.write("source\tfile\tcontig\tlen\tgene\tsp_bits\tsp_id\tsp_aln\tsp_tip\tfl_bits\tfl_id\tfl_aln\tfl_tip\trf_bits\trf_id\trf_aln\trf_tip\tclass\tmargin\n"); f.writelines("\t".join(map(str, r)) + "\n" for r in G)
if __name__ == "__main__":
    for k, v in sorted(ST.items()): print(k, {**v, "letters": f"{v['letters'] / 1e9:.2f}G", "kinds": "/".join(v["kinds"])})
    print(len(R), "rows ahead of RF;", len(G), "pass identity/length;", sum(r[-2] == "inner" for r in G), "of them closest to species 1/2")
    for r in G[:int(sys.argv[1]) if len(sys.argv) > 1 else 40]: print(*r, sep="\t")
