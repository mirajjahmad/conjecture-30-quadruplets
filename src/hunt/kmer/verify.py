"""Recount every number quoted in the report from the files."""
import csv, json, os, sys
from collections import Counter, defaultdict
sys.path.insert(0, os.path.dirname(__file__))
import annotate as A
R = list(csv.DictReader(open(A.RES, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE)); X = A.hits()
assert len(R) == len(X) == len({(r["lineage"], r["run"]) for r in R})
for r in R: assert abs(float(r["best_kmer_coverage"]) - X[r["lineage"], r["run"]]["cov"]) < 1e-9
print("rows", len(R), "distinct runs", len({r["run"] for r in R}), Counter(r["lineage"] for r in R))
S = defaultdict(lambda: defaultdict(list))
for r in R: S[r["lineage"]][r["study"]].append((r["run"], float(r["best_kmer_coverage"])))
for l, v in S.items():
    for s, x in v.items(): print(l, s, len(x), "cov", min(c for _, c in x), "-", max(c for _, c in x))
B = {r["run"]: r["study"] for r in R if r["lineage"] in ("c1548", "c4646", "c1509")}; T = [{r["run"] for r in R if r["lineage"] == l} for l in ("c1548", "c4646", "c1509")]
print("merged organism: union", len(B), Counter(B.values()), "| all three", len(set.intersection(*T)), "| not all three", sorted(set(B) - set.intersection(*T)))
L = [l.rstrip("\n").split("\t") for l in open("data/hunt/kmer/runs_ranked.txt", encoding="utf-8")]; G = {}
for p in os.listdir(A.E):
    if p != "logan_head.tsv":
        for r in csv.DictReader(open(f"{A.E}/{p}", encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE): G[r["run_accession"]] = int(r["base_count"] or 0) / 1e9
print("ranked", len(L), "unique", len({x[0] for x in L}), "two columns", all(len(x) == 2 for x in L), "Gb", min(G[x[0]] for x in L), max(G[x[0]] for x in L), "total Tb", round(sum(G[x[0]] for x in L) / 1e3, 2))
print(Counter(x[1].split(":")[0].split(" PRJ")[0] for x in L))
print("hit runs absent from ranked list:", sorted({r["run"] for r in R} - {x[0] for x in L}))
J = A.led() if hasattr(A, "led") else json.load(open("data/hunt/kmer/logan/ledger.json")); print("submissions", len(J["subs"]), J["subs"][0]["iso"], J["subs"][-1]["iso"], [s["query"] for s in J["subs"]])
for q in sorted(A.LIN):
    p = f"data/hunt/kmer/logan/{q}/{q}.tsv"; print(q, sum(1 for _ in open(p, encoding="utf-8")) - 1 if os.path.exists(p) else open(p.replace(f"{q}/{q}.tsv", f"{q}.status")).read().strip() if os.path.exists(p.replace(f"{q}/{q}.tsv", f"{q}.status")) else "not submitted")
