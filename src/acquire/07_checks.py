DATE = __import__("os").environ.get("WSC_DATE") or __import__("datetime").date.today().isoformat()
"""WS-C step 7: checks that do not reuse the thresholds that defined the final set.
Writes results/ws-c-DATE-checks.json and data/logan/screen/ACC.candidates.tsv (all candidates)."""
import collections, importlib.util, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)


def imp(name, f):
    sp = importlib.util.spec_from_file_location(name, HERE + "/" + f)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


S, NR, MB, C5 = imp("s", "02_screen.py"), imp("n", "03_nucl_recruit.py"), imp("m", "04_anchor.py"), imp("c", "05_core.py")
from fingerprint import load_hits, switches
from loganio import stream, gc
SP1, PROJ = C5.SP1, C5.PROJ
W = "data/logan/checks"; os.makedirs(W, exist_ok=True)
final = {r.split("\t")[1]: r.split("\t")[2] for r in open(f"results/ws-c-{DATE}-contigs.tsv").read().splitlines()[1:]}
out = {}

# 1. named IDs from the conjecture
named = {"ERR13828567": [8203, 12891, 10028, 10197], "SRR35862876": [5163, 2222], "SRR35862950": [1237]}
out["named_ids"] = {}
for a, ids in named.items():
    e, r2 = {}, set()
    for l in open(f"data/logan/screen/{a}.hits.tsv"):
        p = l.split("\t"); e[p[0]] = min(e.get(p[0], 9), float(p[2]))
    for t in ("sp2", "r2"):
        r2 |= {l.split("\t")[0] for l in open(f"data/logan/recruit/{t}/{a}.tsv")}
    for i, ka, _, s in stream(a):
        if i in ids:
            n = f"{a}_{i}"
            out["named_ids"][n] = dict(length=len(s), gc=round(gc(s), 1), best_protein_E=e.get(n, "none <= 1"),
                                       nucl_hit_to_sp2_or_core=n in r2, in_final_set=n in final)
        if i > max(ids): break

# 2. identity histogram of every contig vs core bait (HSP >= 100 nt and >= 80% of contig)
out["identity_histogram_vs_core"] = {}
for a in SP1:
    b = {}
    for l in open(f"data/logan/recruit/r2/{a}.tsv"):
        p = l.split("\t"); al = abs(int(p[7]) - int(p[6])) + 1
        if al >= 100 and al >= 0.8 * int(p[8]): b[p[0]] = max(b.get(p[0], 0), float(p[4]))
    c = collections.Counter("<80" if x < 80 else "80-85" if x < 85 else "85-90" if x < 90 else "90-97" if x < 97 else ">=97" for x in b.values())
    out["identity_histogram_vs_core"][a] = {k: c[k] for k in ("<80", "80-85", "85-90", "90-97", ">=97")}

# 3. cross-project identity among contigs chosen ONLY by >= 80% identity to the species-2 contig
seqs = {}
for a in SP1:
    fa = C5.fasta(f"data/logan/recruit/sp2/{a}.fa")
    seqs.update({n: fa[n] for n in MB.anchored(f"data/logan/recruit/sp2/{a}.tsv")})
with open(W + "/anch.fa", "w", newline="\n") as f: f.writelines(f">{n}\n{s}\n" for n, s in seqs.items())
NR.nucl(W + "/anch.fa", W + "/anch.fa", W + "/anch.tsv", W + "/tmp", "1e-5")
best = {}
for l in open(W + "/anch.tsv"):
    p = l.split("\t"); a, b = p[0].rsplit("_", 1)[0], p[1].rsplit("_", 1)[0]; al = int(p[5])
    if PROJ[a] == PROJ[b] or al < 100: continue
    k = (PROJ[a], PROJ[b], p[0])
    if k not in best or al * float(p[4]) > best[k][0] * best[k][1]: best[k] = (al, float(p[4]))
g = collections.defaultdict(list)
for (a, b, _), v in best.items(): g[f"{a}|{b}"].append(v)
out["unconditioned_cross_project"] = {k: dict(contigs=len(v), aligned_nt=sum(x[0] for x in v),
    identity=round(sum(x[0] * x[1] for x in v) / sum(x[0] for x in v), 2), min_identity=min(x[1] for x in v)) for k, v in sorted(g.items())}
s2 = [MB.anchored(f"data/logan/recruit/sp2/{a}.tsv") for a in SP1]
v = [x for d in s2 for x in d.values()]
out["same_contigs_vs_species2"] = dict(contigs=len(v), identity=round(sum(x["id"] * x["aln"] for x in v) / sum(x["aln"] for x in v), 2), max_identity=max(x["id"] for x in v))

# 4. specificity of the frame-switch fingerprint (it was NOT used to define membership)
out["fingerprint_specificity"] = {}
allp = collections.Counter()
for a in SP1:
    H, _ = load_hits(f"data/logan/screen/{a}.hits.tsv"); cand = C5.fasta(f"data/logan/screen/{a}.candidates.fa")
    c = collections.Counter()
    with open(f"data/logan/screen/{a}.candidates.tsv", "w", newline="\n") as f:
        f.write("contig\tlength\tgc\tbest_protein\tevalue\tbits\tswitches\tframes_by_protein\tfinal_tier\n")
        for n, s in cand.items():
            sw = switches(H[n]); k = sum(x[1] + x[2] for x in sw.values()); b = max(H[n], key=lambda h: h.bits)
            fr = ";".join(f"{p}:{x[3]}:{','.join(str(q) for q in sorted({h.frame for h in x[0]}))}" for p, x in sw.items())
            f.write(f"{n}\t{len(s)}\t{gc(s):.1f}\t{b.prot}\t{b.e:g}\t{b.bits:g}\t{k}\t{fr}\t{final.get(n, '')}\n")
            w = "final" if n in final else "other"
            c[w] += 1; c[w + "_ge1"] += k >= 1; c[w + "_ge3"] += k >= 3
    out["fingerprint_specificity"][a] = dict(c); allp.update(c)
out["fingerprint_specificity"]["all"] = dict(allp)

# 5. assembly-graph distance (Logan L: links) from species-2-anchored contigs, ERR13828567
a = "ERR13828567"; links = {i: [b for _, b, _ in L] for i, _, L, _ in stream(a)}
seen = {int(n.rsplit("_", 1)[1]): 0 for n in MB.anchored(f"data/logan/recruit/sp2/{a}.tsv")}
q = collections.deque(seen)
while q:
    i = q.popleft()
    if seen[i] < 12:
        for b in links.get(i, []):
            if b not in seen: seen[b] = seen[i] + 1; q.append(b)
out["graph_distance_ERR13828567"] = {n: seen.get(int(n.rsplit("_", 1)[1]), ">12 or unlinked") for n in final if n.startswith(a)}

# 6. does ERR13828567 alone hold everything? nt of other runs' final contigs with no >=90% match to it
fa = C5.fasta("data/species1_mito_contigs.fa")
with open(W + "/e.fa", "w", newline="\n") as f: f.writelines(f">{n}\n{s}\n" for n, s in fa.items() if n.startswith(a))
with open(W + "/o.fa", "w", newline="\n") as f: f.writelines(f">{n}\n{s}\n" for n, s in fa.items() if not n.startswith(a))
NR.nucl(W + "/o.fa", W + "/e.fa", W + "/oe.tsv", W + "/tmp", "1e-3")
cov = collections.defaultdict(set)
for l in open(W + "/oe.tsv"):
    p = l.split("\t")
    if float(p[4]) >= 90: lo, hi = sorted((int(p[6]), int(p[7]))); cov[p[0]].update(range(lo, hi + 1))
un = {n: len(s) - len(cov[n]) for n, s in fa.items() if not n.startswith(a)}
out["not_in_ERR13828567"] = dict(contigs_wholly_absent=[(n, len(fa[n]), final[n]) for n in un if not cov[n]],
                                 largest_uncovered={n: k for n, k in sorted(un.items(), key=lambda x: -x[1])[:8]})
json.dump(out, open(f"results/ws-c-{DATE}-checks.json", "w", newline="\n"), indent=1)
print(json.dumps(out))
