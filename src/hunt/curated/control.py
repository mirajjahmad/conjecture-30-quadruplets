"""Harder positive control: hide ALL Florida proteins (first-pass database = species 1/2 only, panel = species 1/2 + 1,090 references) and ask
whether the known Florida contigs are still found and still beat the references. Negative: the same contigs reversed.
Writes data/hunt/curated/control.tsv"""
import os, sys, subprocess
sys.path.insert(0, os.path.dirname(__file__)); import scan
from collections import Counter
B = "data/hunt/curated/"; os.makedirs(scan.TMP, exist_ok=True)
for src, dst in (("data/hunt/near.faa", "near_sp"), ("data/hunt/panel.faa", "panel_sp")):
    with open(B + dst + ".faa", "w", newline="\n") as f: f.writelines(f">{h}\n{s}\n" for h, s in scan.fa(src) if h[:2] != "FL")
    subprocess.run([scan.DMND, "makedb", "--in", B + dst + ".faa", "-d", B + dst, "--quiet"], check=True)
K = {"SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919650_29863", "SRR24919650_1590", "SRR24919644_1548", "SRR24919644_4646", "SRR24919647_1509"}
S = {h: s for h, s in scan.fa("data/q2/relatives.fa") if h in K}; S.update({"NEG_" + h: s[::-1] for h, s in list(S.items())}); p = scan.TMP + "/control"
with open(p + ".fa", "w", newline="\n") as f: f.writelines(f">{h}\n{s}\n" for h, s in S.items())
hit = {x[0] for x in scan.dm(p + ".fa", B + "near_sp", p + ".1", "nt", 4, "-e", "1e-6", "-k", "1", *scan.FIRST)}
print("found by species 1/2 proteins alone:", sorted(hit), "of", len(K)); R = scan.compare(p, "nt", 4, {h: S[h] for h in hit}, B + "panel_sp")
with open(B + "control.tsv", "w", newline="\n") as f:
    for (q, g), v in sorted(R.items()):
        a, c = v.get("SP", (0, 0, 0, "-")), v.get("RF", (0, 0, 0, "-")); l = "\t".join(map(str, [q, len(S[q]), g, *a, *c, "AHEAD" if a[0] > c[0] else "behind"])); f.write(l + "\n"); print(l)
# Four-base control: species 1 contigs, with species 1 proteins hidden, so only the other four-base user and the Florida relatives can find them.
for src, dst in (("data/hunt/near.faa", "near_no1"), ("data/hunt/panel.faa", "panel_no1")):
    with open(B + dst + ".faa", "w", newline="\n") as f: f.writelines(f">{h}\n{s}\n" for h, s in scan.fa(src) if "|species1|" not in h)
    subprocess.run([scan.DMND, "makedb", "--in", B + dst + ".faa", "-d", B + dst, "--quiet"], check=True)
S = dict(scan.fa("data/species1_mito_contigs.fa"))
with open(p + ".fa", "w", newline="\n") as f: f.writelines(f">{h}\n{s}\n" for h, s in S.items())
hit = {x[0] for x in scan.dm(p + ".fa", B + "near_no1", p + ".1", "nt", 4, "-e", "1e-6", "-k", "1", *scan.FIRST)}
print("species 1 contigs found without species 1 proteins:", len(hit), "of", len(S)); R = scan.compare(p, "nt", 4, {h: S[h] for h in hit}, B + "panel_no1")
with open(B + "control_fourbase.tsv", "w", newline="\n") as f:
    for (q, g), v in sorted(R.items()):
        a, b, c = [v.get(k, (0, 0, 0, "-")) for k in ("SP", "FL", "RF")]; l = "\t".join(map(str, [q, len(S[q]), g, *a, *b, *c, "AHEAD" if max(a[0], b[0]) > c[0] else "behind"])); f.write(l + "\n"); print(l)
