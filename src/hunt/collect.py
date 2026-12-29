"""Summarise the screen so far. Known organisms are removed by DNA (shared 21-mers), never by codon use.
A lead = contig whose summed bits to species 1/2 beat both the Florida relatives and all references by MARGIN.
usage: python src/hunt/collect.py [MIN_BITS=80] [MARGIN=1.08]   writes data/hunt/leads.fa, data/hunt/leads.json"""
import csv, glob, json, os, sys
from collections import Counter, defaultdict
from Bio import SeqIO
mb = float(sys.argv[1]) if len(sys.argv) > 1 else 80; mg = float(sys.argv[2]) if len(sys.argv) > 2 else 1.08
rc = lambda s: s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
KM = {}
def add(name, s):
    for x in (s, rc(s)):
        for i in range(len(x) - 20): KM.setdefault(x[i:i + 21], name)
for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta"): add("species1", str(r.seq))
for p in ("data/SRR12108688_276365.fa", "results/ws-c-2026-12-24-species2-extra-contigs.fa"):
    for r in SeqIO.parse(p, "fasta"): add("species2", str(r.seq))
add("mx", str(next(SeqIO.parse("data/hunt/kmer/merged_c1548_c4646_c1509.fa", "fasta")).seq))
add("relA", str(next(SeqIO.parse("data/q2/relative_a_joined.fa", "fasta")).seq))
for r in SeqIO.parse("data/q2/relatives.fa", "fasta"):
    if r.id.startswith("SRR249196"): add("florida", str(r.seq))
def known(s):
    c = Counter(KM[s[i:i + 21]] for i in range(len(s) - 20) if s[i:i + 21] in KM); n = max(1, len(s) - 20)
    return {k: round(v / n, 2) for k, v in c.most_common()}
if __name__ == "__main__":
    M = {r["run_accession"]: r for r in csv.DictReader(open("data/hunt/runs.tsv", encoding="utf-8"), delimiter="\t")} if os.path.exists("data/hunt/runs.tsv") else {}
    D = [json.load(open(p)) for p in glob.glob("data/hunt/runs/*.done")]; ok = [d for d in D if "error" not in d]
    print(len(D), "runs done;", len(D) - len(ok), "not in Logan;", round(sum(d["contigs"] for d in ok) / 1e6), "M contigs;", round(sum(d["bp"] for d in ok) / 1e9, 1), "Gb searched")
    who = defaultdict(Counter); leads = []
    for d in ok:
        a = d["acc"]
        if not os.path.exists(f"data/hunt/runs/{a}.tsv"): continue
        S = {r.id: str(r.seq) for r in SeqIO.parse(f"data/hunt/runs/{a}.fa", "fasta")}; G = defaultdict(list)
        for l in open(f"data/hunt/runs/{a}.tsv"):
            q, L, g, sb, si, sl, st, fb, fi, fl, ft, rb, ri, rl, rt = l.rstrip("\n").split("\t")
            G[q].append(dict(gene=g, sp=(float(sb), float(si), int(sl)), fl=(float(fb), float(fi), int(fl), ft), rf=(float(rb), float(ri), int(rl), rt)))
        for q, v in G.items():
            k = known(S[q])
            if k and max(k.values()) >= .5: who[max(k, key=k.get)][a] += len(S[q]); continue
            t = [sum(x[c][0] for x in v) for c in ("sp", "fl", "rf")]
            if t[0] >= mb and t[0] >= mg * max(t[1:]) and max(x["sp"][1] for x in v if x["sp"][2] >= 25 or len(v) == 1) >= 45: leads.append(dict(id=q, len=len(S[q]), bits=t, known=k, genes=v, seq=S[q]))
    t = lambda a: " | ".join((M.get(a, {}).get(c) or "-")[:60] for c in ("scientific_name", "country", "study_title"))
    for w, c in who.items():
        print(f"\n{w}: {len(c)} runs"); [print("   ", a, n, "nt", t(a)) for a, n in c.most_common(25)]
    leads.sort(key=lambda x: -x["bits"][0] + max(x["bits"][1:])); print("\nLEADS:", len(leads), "in", len({x["id"].split("_")[0] for x in leads}), "runs")
    for x in leads[:45]:
        print(f"{x['id']} {x['len']} nt  shared 21-mers {x['known']}  {t(x['id'].split('_')[0])}")
        for g in x["genes"]: print(f"     {g['gene']:6} SP {g['sp'][0]:.0f} b {g['sp'][1]}%/{g['sp'][2]} | FL {g['fl'][0]:.0f} b {g['fl'][1]}%/{g['fl'][2]} {g['fl'][3]} | RF {g['rf'][0]:.0f} b {g['rf'][1]}%/{g['rf'][2]} {g['rf'][3]}")
    json.dump([{k: v for k, v in x.items()} for x in leads], open("data/hunt/leads.json", "w"))
    with open("data/hunt/leads.fa", "w", newline="\n") as f: f.writelines(f">{x['id']}\n{x['seq']}\n" for x in leads)
