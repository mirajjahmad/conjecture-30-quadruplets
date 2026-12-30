"""usage: python src/trna/show.py ACC [ACC..]  neighbours reached in the graph with tRNAs, and UCN/UAG-type tRNAs of the sample"""
import json, sys
from ours import aa
def fmt(h): i = h["i"]; s = h["seq"]; v = h["var"]; return f"{h['score']:5} {aa(h['ac'])}({h['ac'].replace('T','U')}) {s[:7]} {s[7:i-5]} {s[i-5:i]}[{s[i:i+2]}-{s[i+2:i+5]}-{s[i+5:i+7]}]{s[i+7:i+12]} {s[i+12:i+12+v]} {s[i+12+v:-8]} {s[-8:-1]} {s[-1]}"
if __name__ == "__main__":
    for a in sys.argv[1:]:
        d = json.load(open(f"data/trna/runs/{a}.json")); print("==", a)
        for i, w in d["walk"].items():
            n = len(w["reached"]); print(f" {w['org']} contig {i} len {w['len']} ka {w['ka']}: reached {n} contigs")
            for r in w["reached"]:
                for h in r["t"]: print(f"    hop {r['hop']} c{r['c']} len {r['len']} ka {r['ka']} {fmt(h)}")
        print("  sample-wide:")
        for h in sorted(d["ucn"], key=lambda h: -h["ka"]): print(f"    c{h['c']} len {h['clen']} ka {h['ka']} {fmt(h)}")
