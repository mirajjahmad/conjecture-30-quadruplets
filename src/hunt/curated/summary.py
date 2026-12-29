"""Per-source totals from the .done files, plus how many contigs pass the report filter (ahead of RF, identity >= 45% over >= 60 aa, not atp9/nad4L alone).
usage: python src/hunt/curated/summary.py"""
import glob, json, os
B = "data/hunt/curated/scan/"
def passed(f):
    w = set()
    for l in open(f):
        c = l.rstrip("\n").split("\t"); sp, fl, rf = float(c[3]), float(c[7]), float(c[11]); k = 3 if sp >= fl else 7
        if max(sp, fl) > rf and float(c[k + 1]) >= 45 and int(c[k + 2]) >= 60 and c[2] not in ("atp9", "nad4L"): w.add(c[0])
    return len(w)
R = {}
for f in glob.glob(B + "*/*.done"):
    s = json.load(open(f)); src = os.path.basename(os.path.dirname(f)); k = f"big/{s['id']}" if src == "big" else src
    if src == "bench": continue
    r = R.setdefault(k, dict(sets=0, seqs=0, gb=0, miss=0, neg=0, rel=0, ok=0)); r["sets"] += len(s.get("sets", [1])); r["seqs"] += s["kept"]; r["gb"] += s["size"] / 1e9
    r["miss"] += (s["ctrl_n"] - s["ctrl"]) if "ctrl_n" in s else s.get("ctrl_missed", 0); r["neg"] += s["neg"]; r["rel"] += s["related"]; r["ok"] += passed(f[:-5] + ".tsv")
print("| source | sets | sequences kept | Gb (or Gaa) | controls missed | reversed found | related | pass filter |\n|---|---|---|---|---|---|---|---|")
for k, r in sorted(R.items()):
    ff = B + k + ".failed.tsv"; n = len({l.split("\t")[0] for l in open(ff)}) if os.path.exists(ff) else 0
    print(f"| {k} | {r['sets']}{f' (+{n} failed)' if n else ''} | {r['seqs']:,} | {r['gb']:.3g} | {r['miss']} | {r['neg']} | {r['rel']} | {r['ok']} |")
