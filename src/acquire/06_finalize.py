DATE = __import__("os").environ.get("WSC_DATE") or __import__("datetime").date.today().isoformat()
"""WS-C step 6: final species-1 contig set, statistics, gene coverage, cross-run identity.

Tiers (first match wins):
  core      step 5
  recruited >= 97% id to a core contig, HSP >= 100 nt and >= 80% of the contig
  variant   90-97% id to a core contig, same coverage rule (mostly 1-2 SNP bubble alleles)
  anchored  >= 80% id to species-2 SRR12108688_276365 (04_anchor.anchored), not in the above
Outputs: data/species1_mito_contigs.fa, results/ws-c-DATE-{contigs.tsv,hsps.tsv,
summary.json,species2-extra-contigs.fa}
"""
import collections, importlib.util, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)


def imp(name, f):
    sp = importlib.util.spec_from_file_location(name, HERE + "/" + f)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


S, NR, MB, C5 = imp("s", "02_screen.py"), imp("n", "03_nucl_recruit.py"), imp("m", "04_anchor.py"), imp("c", "05_core.py")
from fingerprint import load_hits, switches
from loganio import stream, gc
SP1, PROJ = C5.SP1, C5.PROJ
GENE = {l.split("_prot_")[1].split()[0]: l.split("[gene=")[1].split("]")[0]
        for l in open(S.REF) if l[0] == ">"}
TLEN = {}
for l in open(S.REF):
    if l[0] == ">": k = l.split("_prot_")[1].split()[0]; TLEN[k] = 0
    else: TLEN[k] += len(l.strip())
W = "data/logan/final"; os.makedirs(W, exist_ok=True)

core = json.load(open("data/logan/recruit/core.json"))
tier, ident = {n: "core" for n in core}, {}
for a in SP1:
    best = {}
    for l in open(f"data/logan/recruit/r2/{a}.tsv"):
        p = l.split("\t"); al = abs(int(p[7]) - int(p[6])) + 1
        if al >= 100 and al >= 0.8 * int(p[8]): best[p[0]] = max(best.get(p[0], 0), float(p[4]))
    for n, i in best.items():
        ident[n] = i
        if n not in tier and i >= 90: tier[n] = "recruited" if i >= 97 else "variant"
    for n in MB.anchored(f"data/logan/recruit/sp2/{a}.tsv"):
        tier.setdefault(n, "anchored")

rec = {}
for a in SP1:
    want = {int(n.rsplit("_", 1)[1]): n for n in tier if n.startswith(a + "_")}
    for i, ka, _, s in stream(a):
        if i in want: rec[want[i]] = (ka, s)
assert set(rec) == set(tier)
order = sorted(rec, key=lambda n: (SP1.index(n.rsplit("_", 1)[0]), -len(rec[n][1])))

# protein HSPs for the final set and for the species-2 control, identical search settings
allfa = W + "/all.fa"
with open(allfa, "w", newline="\n") as f:
    f.writelines(f">{n}\n{rec[n][1]}\n" for n in order)
S.search(allfa, W + "/prot.tsv", W + "/tmp")
H, _ = load_hits(W + "/prot.tsv")
H2, L2 = load_hits("data/logan/screen/SRR12108688.hits.tsv")


def summary(hs):
    if not hs: return None
    b = max(hs, key=lambda h: h.bits); sw = switches(hs)
    fr = [f"{GENE[p]}:{len(v[0])}hsp/{len({h.frame for h in v[0]})}fr({v[3]})+{v[1]}/-{v[2]}"
          for p, v in sorted(sw.items(), key=lambda x: x[1][0][0].q1) if min(h.e for h in v[0]) < 1e-5]
    return dict(gene=GENE[b.prot], prot=b.prot, e=b.e, bits=b.bits, pid=b.pid,
                genes=sorted({GENE[h.prot] for h in hs if h.e < 1e-5}), frames=fr,
                switches=sum(v[1] + v[2] for v in sw.values()))


rows = []
for n in order:
    ka, s = rec[n]; x = summary(H.get(n, []))
    sp2 = core.get(n, {}).get("PRJNA642709")
    rows.append(dict(acc=n.rsplit("_", 1)[0], contig=n, tier=tier[n], length=len(s), gc=round(gc(s), 1), depth=ka,
                     best_gene=x and x["gene"], best_prot=x and x["prot"], evalue=x and x["e"], bits=x and x["bits"],
                     genes=",".join(x["genes"]) if x else "", switches=x["switches"] if x else 0,
                     frames=";".join(x["frames"]) if x else "",
                     sp2_ortholog=sp2[0] if sp2 else "", sp2_identity=sp2[1] if sp2 else ""))
with open(f"results/ws-c-{DATE}-contigs.tsv", "w", newline="\n") as f:
    f.write("\t".join(rows[0]) + "\n")
    f.writelines("\t".join("" if v is None else str(v) for v in r.values()) + "\n" for r in rows)
with open(f"results/ws-c-{DATE}-hsps.tsv", "w", newline="\n") as f:
    f.write("contig\tgene\tprotein\tevalue\tbits\tpident\tstrand\tframe\tnt_start\tnt_end\taa_start\taa_end\taa_len\n")
    f.write("# nt coordinates are 1-based in transcription orientation (reverse complement if strand is -)\n")
    for n in order:
        for h in sorted(H.get(n, []), key=lambda h: (h.prot, h.q1)):
            if h.e < 1e-2:
                f.write(f"{n}\t{GENE[h.prot]}\t{h.prot}\t{h.e:g}\t{h.bits:g}\t{h.pid}\t{h.strand}\t{h.frame}\t{h.q1}\t{h.q2}\t{h.t1}\t{h.t2}\t{h.tlen}\n")
with open("data/species1_mito_contigs.fa", "w", newline="\n") as f:
    for r in rows:
        f.write(f">{r['contig']} tier={r['tier']} len={r['length']} gc={r['gc']} ka={r['depth']} genes={r['genes'] or 'none'}\n{rec[r['contig']][1]}\n")


def cover(names, hits):
    """gene -> fraction of reference residues under chained HSPs (E<1e-2; gene needs one E<1e-5)"""
    cov, ok = collections.defaultdict(set), set()
    for n in names:
        for p, v in switches(hits.get(n, [])).items():
            if min(h.e for h in v[0]) < 1e-5: ok.add(p)
            for h in v[0]: cov[p].update(range(h.t1, h.t2 + 1))
    return {GENE[p]: round(100 * len(cov[p]) / TLEN[p]) for p in ok}


SP2SET = sorted({b["PRJNA642709"][0] for b in core.values()})
coverage = {a: cover([r["contig"] for r in rows if r["acc"] == a], H) for a in SP1}
coverage["species1_all"] = cover(list(rec), H)
coverage["species2_276365"] = cover(["SRR12108688_276365"], H2)
coverage["species2_6contigs"] = cover(SP2SET, H2)

# cross-run identity: best HSP >= 150 nt per contig, length-weighted
NR.nucl(allfa, allfa, W + "/ava.tsv", W + "/tmp", "1e-10")
sp2seq = C5.fasta("data/logan/recruit/sp2_partners.fa")
with open(W + "/sp2.fa", "w", newline="\n") as f:
    f.writelines(f">{n}\n{s}\n" for n, s in sp2seq.items())
NR.nucl(allfa, W + "/sp2.fa", W + "/vs2.tsv", W + "/tmp", "1e-10")


def pairs(path, grp):
    best = {}
    for l in open(path):
        p = l.split("\t"); a, b = p[0].rsplit("_", 1)[0], grp(p[1]); al = int(p[5])
        if a == b or al < 150: continue
        k = (a, b, p[0])
        if k not in best or al * float(p[4]) > best[k][0] * best[k][1]: best[k] = (al, float(p[4]))
    out = {}
    for (a, b, _), (al, i) in best.items():
        o = out.setdefault(f"{a}|{b}", [0, 0, 0]); o[0] += al; o[1] += al * i; o[2] += 1
    return {k: dict(aligned_nt=o[0], identity=round(o[1] / o[0], 2), contigs=o[2]) for k, o in sorted(out.items())}


ident_sum = pairs(W + "/ava.tsv", lambda n: n.rsplit("_", 1)[0]); ident_sum.update(pairs(W + "/vs2.tsv", lambda n: "species2"))
stats = {a: json.load(open(f"data/logan/screen/{a}.stats.json")) for a in SP1 + ["SRR12108688"]}
per = {}
for a in SP1:
    rs = [r for r in rows if r["acc"] == a]; cr = [r for r in rs if r["tier"] == "core"]
    w = lambda R, k: round(sum(r[k] * r["length"] for r in R) / max(1, sum(r["length"] for r in R)), 1)
    per[a] = dict(tiers=dict(collections.Counter(r["tier"] for r in rs)), total=len(rs), nt=sum(r["length"] for r in rs),
                  longest=max(r["length"] for r in rs), gc_weighted=w(rs, "gc"),
                  core_gc=w(cr, "gc"), core_gc_range=[min(r["gc"] for r in cr), max(r["gc"] for r in cr)],
                  core_depth=w(cr, "depth"),
                  gc_outside_25_42=[(r["contig"], r["length"], r["gc"], r["tier"]) for r in rs if not 25 <= r["gc"] <= 42])
# rank of the control among all candidates of its own run
cand2 = C5.fasta("data/logan/screen/SRR12108688.candidates.fa")
sw2 = {n: sum(v[1] + v[2] for v in switches(H2[n]).values()) for n in cand2}
ctl = "SRR12108688_276365"
control = dict(rediscovered=ctl in cand2, identical_to_committed=cand2.get(ctl) == C5.fasta("data/SRR12108688_276365.fa")[ctl],
               length=len(cand2[ctl]), gc=round(gc(cand2[ctl]), 1), switches=sw2[ctl],
               runs_max_switches=max(sw2.values()), n_with_switch=sum(v > 0 for v in sw2.values()),
               candidates=len(cand2), **{k: v for k, v in summary(H2[ctl]).items() if k != "switches"})
sp2extra = {n: dict(length=len(sp2seq[n]), gc=round(gc(sp2seq[n]), 1), switches=sw2[n], genes=summary(H2[n])["genes"]) for n in sorted(sp2seq)}
with open(f"results/ws-c-{DATE}-species2-extra-contigs.fa", "w", newline="\n") as f:
    f.writelines(f">{n} genes={','.join(v['genes'])} gc={v['gc']}\n{sp2seq[n]}\n" for n, v in sp2extra.items() if n != ctl)
out = dict(screen=stats, control=control, per_accession=per, coverage=coverage, identity=ident_sum, species2_contigs=sp2extra,
           genes_never_found=sorted(set(GENE.values()) - set(coverage["species1_all"])))
json.dump(out, open(f"results/ws-c-{DATE}-summary.json", "w", newline="\n"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "screen"}, indent=None))
