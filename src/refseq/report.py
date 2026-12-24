"""Stage 3: write results/ws-b-<date>.md. Every number in the report is computed here.

Usage (repo root): .venv/Scripts/python.exe src/refseq/report.py [--date YYYY-MM-DD]
"""
import argparse
import collections
import csv
import datetime
import os
import hashlib
import json
import math
import random

from anticodon import infer, stem

TSV = "results/ws-b-refseq_trna_pro_pos37.tsv"
FEATS = "data/refseq/trna_pro_features.jsonl"
ALL = "data/refseq/trna_features.jsonl"
C = collections.Counter

ap = argparse.ArgumentParser()
ap.add_argument("--date", default=datetime.date.today().isoformat())
DATE = ap.parse_args().date

R = list(csv.DictReader(open(TSV, encoding="utf-8"), delimiter="\t"))
F = [json.loads(l) for l in open(FEATS, encoding="utf-8")]
raw = [json.loads(l) for l in open(ALL, encoding="utf-8")]
S = [f for f in F if f["status"] == "scored"]
feats_by = collections.defaultdict(list)
for f in F:
    feats_by[f["accession"]].append(f)
out = []


def p(*lines):
    out.extend(lines)


def pct(a, b, d=1):
    return f"{100 * a / b:.{d}f}%" if b else "n/a"


def table(head, rows):
    p("| " + " | ".join(head) + " |", "|" + "---|" * len(head))
    for r in rows:
        p("| " + " | ".join(str(x) for x in r) + " |")
    p("")


def wilson(k, n, z=1.96):
    q = k / n
    mid = (q + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(q * (1 - q) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return f"{100 * max(0, mid - half):.2f}–{100 * (mid + half):.2f}%"


# ---------- aggregates ----------
n_rec = len(R)
has_pro = [r for r in R if r["n_tRNA_Pro"] != "0"]
scored = [r for r in R if r["pos37"]]
cA = lambda rs: sum(r["pos37"] == "A" for r in rs)
animals = [r for r in scored if "Metazoa" in r["lineage"]]
nonanim = [r for r in scored if "Metazoa" not in r["lineage"]]
sizes = C(r["group"] for r in R)
order = [g for g, _ in sizes.most_common()]
stram_all = [r for r in R if r["group"] == "Stramenopiles"]
stram = [r for r in stram_all if r["pos37"]]
laby = [r for r in R if "abyrinthul" in r["lineage"]]
st_dist = C(r["pos37"] for r in stram)
dates = sorted({datetime.datetime.strptime(r["record_date"], "%d-%b-%Y").date() for r in R})

# ---------- validation ----------
V = [f for f in F if f["explicit_idx"] is not None]
n_explicit_any = sum(f["explicit"] is not None for f in F)
bad_explicit = [f for f in F if f["explicit"] is not None and f["explicit_idx"] is None]


def half(f):
    return int(hashlib.md5(f["accession"].encode()).hexdigest(), 16) % 2


def val(rows):
    conf = [f for f in rows if f["inferred_confident"]]
    ok = sum(f["inferred_idx"] == f["explicit_idx"] for f in conf)
    base = sum(f["inferred37"] == f["explicit37"] for f in conf)
    any_ok = sum(f["inferred_idx"] == f["explicit_idx"] for f in rows)
    return [len(rows), f"{any_ok} ({pct(any_ok, len(rows), 2)})", f"{len(conf)} ({pct(len(conf), len(rows))})",
            f"{ok} ({pct(ok, len(conf), 2)})", f"{base} ({pct(base, len(conf), 2)})"]




def variant(**kw):
    conf = [(f, i) for f, i in ((f, infer(f["seq"], **kw)) for f in V) if i and i["confident"]]
    ok = sum(i["idx"] == f["explicit_idx"] for f, i in conf)
    return f"{pct(ok, len(conf), 2)} of {len(conf):,} confident calls"


dis = [f for f in V if f["inferred_confident"] and f["inferred_idx"] != f["explicit_idx"]]
val_conf = [f for f in V if f["inferred_confident"]]
val_acc = sum(f["inferred_idx"] == f["explicit_idx"] for f in val_conf) / len(val_conf)

# decoys: the finder run on tRNAs that are NOT proline, and on shuffled proline tRNAs
rng = random.Random(30)
decoy = C()
decoy_conf = C()
for r in raw:
    for t in r["trnas"]:
        if t["seq"] and 50 <= len(t["seq"]) <= 100 and t["product"].startswith("tRNA-") and t["product"][5:] not in (
                "Pro", "OTHER", "Asx", "Glx", "Xle"):
            if rng.random() < 0.1 and "trnP" not in t["gene"]:
                decoy[t["product"]] += 1
                i = infer(t["seq"])
                decoy_conf[t["product"]] += bool(i and i["confident"])
shuf = [f["seq"] for f in S]
shuf_n = shuf_c = 0
for s in shuf:
    s = "".join(rng.sample(s, len(s)))
    i = infer(s)
    shuf_n += 1
    shuf_c += bool(i and i["confident"])

# ---------- sensitivity ----------
sens = []


def add(name, a, n):
    sens.append([name, a, n, pct(a, n, 2)])


add("**Headline: records, all scored** (mixed-copy records in denominator)", cA(scored), len(scored))
x = [r for r in scored if r["method"] == "explicit"]
add("Records resolved by explicit `/anticodon` only", cA(x), len(x))
x = [r for r in scored if r["method"] == "inferred"]
add("Records resolved by inference only", cA(x), len(x))
x = [f for f in F if f["inferred_confident"]]
add("Features, inference everywhere (explicit qualifiers ignored)", sum(f["inferred37"] == "A" for f in x), len(x))
add("Features (every scored gene copy)", sum(f["pos37"] == "A" for f in S), len(S))
x = [f for f in S if f["anticodon"] == "TGG"]
add("Features, UGG anticodon only", sum(f["pos37"] == "A" for f in x), len(x))
x = [f["pos37"] for f in S] + [f["revcomp37"] for f in F if f["status"] == "wrong_strand_suspect"]
add("Features + suspected wrong-strand annotations read on the other strand", x.count("A"), len(x))
unres = [r for r in has_pro if not r["pos37"]]
add("Lower bound: every unresolved record is not A", cA(scored), len(has_pro))
add("Upper bound: every unresolved record is A", cA(scored) + len(unres), len(has_pro))
gen = collections.defaultdict(list)
for r in scored:
    gen[(r["group"], r["organism"].split()[0])].append(r["pos37"] == "A")
gen_frac = [sum(v) / len(v) for v in gen.values()]
sens.append(["One vote per genus (mean of within-genus fractions)", f"{sum(gen_frac):.1f}", len(gen_frac),
             pct(sum(gen_frac), len(gen_frac), 2)])

# ---------- report ----------
earwig = next(r for r in R if r["accession"].startswith("NC_087585"))
same_loop = [f for f in S if f["loop"] == "GTTGGAG"]
BIG = {"Stramenopiles"} | {g for g in order if g.startswith(("Fungi", "Streptophyta"))} | {"Chlorophyta", "Rhodophyta"}
fungi_plants = [r for r in nonanim if r["group"] in BIG - {"Stramenopiles"}]
protists = [r for r in nonanim if r["group"] not in BIG]  # everything else that is not an animal

p(f"# WS-B: position 37 of mitochondrial proline tRNAs across RefSeq ({DATE})", "",
  "Independent re-test of the `ev-trna` block of Claude Conjecture #30. Generated by `src/refseq/report.py`; "
  "results are computed from the RefSeq download; the page's figures, the file's server date, release number and "
  "checksum are quoted.", "",
  "## Summary", "",
  f"- **The stramenopile claim reproduces.** A37 in **{st_dist['A']} of {len(stram)}** scored stramenopile records "
  f"(page: 0 of 238). All {st_dist['G']} have G37.",
  f"- **\"A37 is common\" is true only of animals.** A37 is in **{cA(scored)} of {len(scored)} records "
  f"({pct(cA(scored), len(scored))})** overall: {cA(animals)} of {len(animals)} animals "
  f"({pct(cA(animals), len(animals))}) but only {cA(nonanim)} of {len(nonanim)} non-animals "
  f"({pct(cA(nonanim), len(nonanim), 2)}).",
  f"- **Outside animals the picture depends on the comparison group.** Fungi, plants, green and red algae: "
  f"{cA(fungi_plants)} of {len(fungi_plants)} ({pct(cA(fungi_plants), len(fungi_plants), 2)}). Remaining protists "
  f"other than stramenopiles: {cA(protists)} of {len(protists)} ({pct(cA(protists), len(protists))}), a small sample "
  "that includes two *Malawimonas* species. So A37 is atypical for a stramenopile and rare outside animals, but it "
  "does occur in scattered protists. If the two protists are not stramenopiles, 0 of 238 is the wrong baseline.",
  "- None of this shows that A37 enables four-base decoding. Its frequency in animals supports the page's own "
  "caveat that A37 is not sufficient.",
  f"- **RefSeq has {len(laby)} labyrinthulid records**, so the comparison says nothing about them. The page's "
  "\"(no labyrinthulids)\" describes the sample; no record had to be excluded.", "")

p("## Data", "",
  f"- File: `mitochondrion.1.genomic.gbff.gz`, "
  f"{os.path.getsize('data/refseq/mitochondrion.1.genomic.gbff.gz'):,} bytes, server date 2026-11-13, RefSeq release 238. "
  "The directory listing shows one GenBank file; `mitochondrion.2.genomic.gbff.gz` returns HTTP 404. "
  "The division is a single file.",
  f"- Records: **{n_rec:,}**, equal to the page's 18,220, so this is very probably the same release "
  f"(the page dates its snapshot 25 Nov 2026). Latest record date: {dates[-1]}.",
  f"- {sum(r['seq_source'] == 'efetch' for r in R)} records with tRNA features ship without inline sequence; theirs "
  "was fetched from NCBI (`fetch_missing.py`).", "")

p("## Yield", "")
st = C(f["status"] for f in F)
table(["Quantity", "Records", "tRNA-Pro features"], [
    ["Total", f"{n_rec:,}", f"{len(F):,}"],
    ["With an annotated tRNA-Pro", f"{len(has_pro):,} ({pct(len(has_pro), n_rec)})", ""],
    ["Confident position 37", f"**{len(scored):,}** ({pct(len(scored), len(has_pro))} of those)",
     f"{st['scored']:,} ({pct(st['scored'], len(F))})"],
    ["… from an explicit `/anticodon` position", f"{sum(r['method'] == 'explicit' for r in scored):,}",
     f"{sum(f['method'] == 'explicit' for f in S):,} ({pct(sum(f['method'] == 'explicit' for f in S), len(S))})"],
    ["… inferred from sequence and stem pairing", f"{sum(r['method'] == 'inferred' for r in scored):,}",
     f"{sum(f['method'] == 'inferred' for f in S):,} ({pct(sum(f['method'] == 'inferred' for f in S), len(S))})"],
])
p("Features not scored:", "")
table(["Reason", "Features"], [
    ["Too short to score (< 50 nt)", st["too_short"]],
    ["Marked partial and unresolved", st["partial_unresolved"]],
    ["No NGG anticodon candidate in the plausible window", st["no_NGG_candidate"]],
    ["Candidate found but stem weak or runner-up too close", st["low_confidence"]],
    ["Reads as a proline tRNA only on the opposite strand (suspected annotation error)",
     st["wrong_strand_suspect"]],
])
p(f"Features carrying GenBank partial markers (`<`/`>`): {sum(f['partial'] for f in F)}, of which "
  f"{sum(f['partial'] and f['status'] == 'scored' for f in F)} were still scorable. "
  "Records without an annotated tRNA-Pro were not searched de novo.", "")

p("## Stramenopiles", "")
table(["", "This study", "Page"], [
    ["Records in RefSeq", len(stram_all), "not stated"],
    ["With annotated tRNA-Pro", sum(r["n_tRNA_Pro"] != "0" for r in stram_all), "not stated"],
    ["Scored", len(stram), 238],
    ["**A37**", f"**{st_dist['A']}**", "**0**"],
    ["G37", st_dist["G"], "not stated"],
    ["C37 / U37 / mixed", f"{st_dist['C']} / {st_dist['T']} / {st_dist['mixed']}", "not stated"],
    ["95% upper limit on A37 (Wilson, assumes independence)", wilson(st_dist["A"], len(stram)).split("–")[1], ""],
])
p(f"Resolved by explicit position: {sum(r['method'] == 'explicit' for r in stram)}; by inference: "
  f"{sum(r['method'] == 'inferred' for r in stram)}. Composition: "
  + ", ".join(f"{k} {v}" for k, v in C(r["lineage"].split("; ")[3] for r in stram).most_common()) + ".", "",
  "Not scored:", "")
table(["Accession", "Organism", "Reason", "Base on opposite strand"], [
    [r["accession"], f"*{r['organism']}*", r["status"].replace("_", " "),
     next((f["revcomp37"] for f in feats_by[r["accession"]] if f["revcomp37"]), "–")]
    for r in stram_all if not r["pos37"]])
p("The page scored 238; it predicted tRNAs with ARAGORN and we used annotations, which can account for a difference "
  "of this size. We cannot identify which records differ, because the page does not list them.", "")

p("## All records by taxonomic group", "",
  "Records with several scored tRNA-Pro copies that disagree are \"mixed\" and stay in the denominator.", "")
rows = []
for g in order:
    rs = [r for r in scored if r["group"] == g]
    c = C(r["pos37"] for r in rs)
    rows.append([g, sizes[g], len(rs), c["G"], c["A"], c["T"], c["C"], c["mixed"], pct(c["A"], len(rs))])
for name, rs in (("**All animals**", animals), ("**All non-animals**", nonanim),
                 ("**All records**", scored)):
    c = C(r["pos37"] for r in rs)
    n0 = n_rec if rs is scored else sum(("Metazoa" in r["lineage"]) == (rs is animals) for r in R)
    rows.append([name, n0, len(rs), c["G"], c["A"], c["T"], c["C"], c["mixed"], f"**{pct(c['A'], len(rs))}**"])
table(["Group", "Records", "Scored", "G37", "A37", "U37", "C37", "Mixed", "A37 share"], rows)

anyA = lambda rs: sum("A" in r["all_pos37"].split(",") for r in rs)
p(f"Records with A37 in at least one scored copy: {anyA(scored)} overall, {anyA(nonanim)} of {len(nonanim)} "
  f"non-animals ({pct(anyA(nonanim), len(nonanim), 2)}).", "")

p("### Where the animal A37 sits", "", "Selected subgroups with at least 10 scored records, by A37 share.", "")
SUB = ["Coleoptera", "Diptera", "Lepidoptera", "Hymenoptera", "Hemiptera", "Orthoptera", "Odonata", "Dermaptera",
       "Blattodea", "Mantodea", "Phasmatodea", "Thysanoptera", "Psocodea", "Malacostraca", "Chelicerata", "Myriapoda",
       "Gastropoda", "Bivalvia", "Cephalopoda", "Polyplacophora", "Mammalia", "Aves", "Actinopterygii", "Chondrichthyes",
       "Anura", "Caudata", "Gymnophiona", "Lepidosauria", "Tunicata"]
rows = []
for k in SUB:
    rs = [r for r in scored if k in r["lineage"].split("; ")]
    if len(rs) >= 10:
        rows.append((cA(rs) / len(rs), [k, len(rs), cA(rs), pct(cA(rs), len(rs))]))
table(["Taxon", "Scored", "A37", "Share"], [r for _, r in sorted(rows, key=lambda t: -t[0])])

p("### Non-animal records with A37 in every scored copy", "")
table(["Accession", "Organism", "Group", "Method", "Loop 32–38", "Stem"], [
    [r["accession"], f"*{r['organism']}*", r["group"], r["method"], r["loop_32_38"].replace("T", "U"),
     r["stem_27_31/39_43"].replace("T", "U")] for r in nonanim if r["pos37"] == "A"])
p("These lineages are scattered, which suggests several independent origins outside animals (no phylogenetic "
  "reconstruction was done). Some plant copies may be plastid-derived. Whether any of these genomes shows "
  "frameshifts at UCU/UCC was not tested here; it would be a direct follow-up.", "")

p("## Spot check: the earwig *Cordax unidentatus* (NC_087585)", "",
  f"Position 37 is **{earwig['pos37']}** ({earwig['method']}; anticodon {earwig['anticodon'].replace('T', 'U')}, "
  f"loop {earwig['loop_32_38'].replace('T', 'U')}, stem {earwig['stem_27_31/39_43'].replace('T', 'U')}). "
  f"Its seven-base anticodon loop is identical to the one the page reports for the protists (GUUGGAG). "
  f"Of {len(S):,} scored tRNA-Pro genes, {len(same_loop)} ha{'s' if len(same_loop) == 1 else 've'} that loop: "
  + ", ".join(f"*{f['organism']}* ({f['accession']})" for f in same_loop) + ". "
  "An exact match to the protists' loop therefore exists in an animal that the page does not list as having "
  "four-base codons. We did not test the earwig's genes for frameshifts. (The page's A37 control contig without "
  "detected frameshifts is a different dataset, SRR7121891.)", "")

p("## Control: anticodon finder against explicit `/anticodon` qualifiers", "",
  f"{n_explicit_any:,} tRNA-Pro features carry a qualifier; {len(V):,} give a usable NGG position. No finder "
  "weight was changed after measuring accuracy on either half. However, the allowed spacing to the tRNA ends was "
  "chosen after seeing where explicit anticodons fall across the whole set, so the halves are a stability check, "
  "not a clean hold-out; accuracy without the spacing term is given below.", "")
table(["Subset", "n", "Same position (all calls)", "Confident calls", "Same position (confident)",
       "Same base 37 (confident)"],
      [["Half A"] + val([f for f in V if half(f) == 0]),
       ["Half B"] + val([f for f in V if half(f) == 1]), ["**All**"] + val(V)]
      + [[g] + val([f for f in V if f["group"] == g]) for g in order if sum(f["group"] == g for f in V) >= 20]
      + [["All non-animals"] + val([f for f in V if f["accession"] in {r["accession"] for r in nonanim}])])
p(f"Confident-call accuracy is {100 * val_acc:.2f}%, above the 95% threshold"
  if val_acc >= .95 else f"**WARNING: accuracy {100 * val_acc:.2f}% is below 95%; inferred values are not reliable**")
out[-1] += (f". Without the spacing term: {variant(spacing=False)}. Without the preference for UGG: {variant(prior=0)}. "
            f"Without either: {variant(prior=0, spacing=False)}. "
            "Only confident calls are used in the results.")
p("", f"All {len(dis)} confident disagreements, with paired bases (of 5) in the implied anticodon stem:", "")
table(["Accession", "Explicit: loop, pairs", "Inferred: loop, pairs", "Base 37 explicit → inferred"], [
    [f["accession"], f"{f['seq'][f['explicit_idx'] - 2:f['explicit_idx'] + 5]}, {sum(stem(f['seq'], f['explicit_idx']))}",
     f"{f['seq'][f['inferred_idx'] - 2:f['inferred_idx'] + 5]}, {sum(stem(f['seq'], f['inferred_idx']))}",
     f"{f['explicit37']} → {f['inferred37']}"] for f in dis])
better = sum(sum(stem(f["seq"], f["inferred_idx"])) > sum(stem(f["seq"], f["explicit_idx"])) for f in dis)
p(f"In {better} of {len(dis)} the inferred position pairs better, which points to off-by-a-few qualifiers rather than "
  "finder errors. The explicit value was still used in the results, as specified.", "",
  f"{len(bad_explicit)} further qualifiers could not serve as truth because the stated anticodon is not NGG "
  f"({', '.join(f'{k} {v}' for k, v in C(f['explicit'] for f in bad_explicit).most_common())}); "
  "these were treated as unannotated.", "",
  "**Decoys.** Confident calls on tRNAs that are not proline (10% random sample, seed 30): "
  f"{sum(decoy_conf.values())} of {sum(decoy.values()):,} ({pct(sum(decoy_conf.values()), sum(decoy.values()), 2)}); "
  "highest: " + ", ".join(f"{k} {pct(decoy_conf[k], decoy[k])}" for k in sorted(
      (k for k in decoy if decoy[k] >= 100), key=lambda k: -decoy_conf[k] / decoy[k])[:3])
  + f". On shuffled tRNA-Pro sequences: {shuf_c} of {shuf_n:,} ({pct(shuf_c, shuf_n, 2)}).", "")

p("## Sensitivity of the global A37 fraction", "")
table(["Definition", "A37", "n", "Share"], sens)
p("RefSeq is dominated by animals, so the overall figure mostly reflects which animals have been sequenced. "
  f"{pct(len(animals), len(scored))} of scored records are animals. The per-group rows are more informative than "
  "the total.", "")

p("## Limitations", "",
  "- Relies on submitters' tRNA annotations. Mis-named, missing or mis-bounded genes are inherited, and "
  f"{n_rec - len(has_pro)} records with no annotated tRNA-Pro were not searched.",
  "- The explicit qualifiers used as truth are themselves mostly software predictions, not experiments, and the "
  "table above shows some are wrong. The accuracy figure measures agreement with them.",
  f"- Only {pct(sum(f['method'] == 'explicit' for f in S), len(S))} of calls are explicit. Arthropods and vertebrates "
  "dominate that set, so accuracy is less well measured in sparsely annotated groups.",
  "- Only NGG anticodons are considered. A proline tRNA with a reassigned or edited anticodon would be missed.",
  "- These are gene sequences. RNA editing and base modification, including whether G37 is actually methylated, are "
  "not visible.",
  "- Records are not phylogenetically independent; the confidence limit is therefore "
  "optimistic. Closely related species are counted separately except in the per-genus row.",
  "- Plant and algal mitochondria can carry plastid-derived tRNA-Pro copies; these are scored like native ones and "
  "may explain some of the \"mixed\" records.",
  f"- Protist sampling is thin: {len(protists)} scored records outside stramenopiles, fungi, plants and red/green "
  f"algae, and none of the {sizes['Alveolata']} alveolate records has an annotated tRNA-Pro.",
  "- Suspected wrong-strand features are excluded from the headline and included only in a sensitivity row.",
  "- The protists' own tRNAs were not re-derived here; their A37 is taken from the page.", "",
  "## Reproduce", "", "```", "curl -o data/refseq/mitochondrion.1.genomic.gbff.gz \\",
  "  https://ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/mitochondrion.1.genomic.gbff.gz",
  "python src/refseq/extract_trna.py    # ~1 min", "python src/refseq/fetch_missing.py   # sequence-less records",
  "python src/refseq/extract_trna.py    # again, now with those sequences",
  "python src/refseq/score_pos37.py     # writes the TSV", "python src/refseq/report.py          # writes this file",
  "```", "",
  "Input SHA-256: `746e340bc7dd1c2a16600b91f017b68a4c1665a15dd56e2ac46b66a421dd4cf8`. "
  f"Per-record data: `{TSV}`.", "")

path = f"results/ws-b-{DATE}.md"
with open(path, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(out))
print(path)
