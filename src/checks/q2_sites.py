"""Relative A, joined genome, with and without the doubtful nad6/nad3/nad2 piece (5844).
For each in-frame UCU/UCC: what do species 1, Labyrinthula/other refs and Phytophthora have at that position?"""
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
from q2_relative_a import fisher_low, W
from q2_vacancy import stat
Y = lambda n, b: (n[b + "T"] + n[b + "C"], n[b + "A"] + n[b + "G"])
if __name__ == "__main__":
    seq = {r.id: str(r.seq) for r in SeqIO.parse(W + "/relatives.fa", "fasta")}
    seq["JOINED"] = str(next(SeqIO.parse("data/q2/relative_a_joined.fa", "fasta")).seq)
    allp = fasta(W + "/refs.faa"); P = [x for x in allp if x[0].startswith("OUR|sp1") or "MT267870" in x[0] or "MH259702" in x[0]]
    # site panel: 40 reference genomes evenly spaced through those carrying nad11 or nad9 (rich, non-animal), relevant genes only
    ids = sorted({x[0].split("|")[1] for x in allp if x[0].startswith("REF|") and x[0].split("|")[-1] in ("nad11", "nad9")})
    pick = set(ids[::max(1, len(ids) // 40)][:40])
    panel = [x for x in allp if x[0].startswith("REF|") and x[0].split("|")[1] in pick and x[0].split("|")[-1] in ("nad1", "nad4", "nad5", "nad11") and x not in P]
    print("site panel:", len(pick), "genomes,", len(panel), "proteins")
    U = Params("unbiased"); per = {}; sites = defaultdict(dict); base = {}
    with ProcessPoolExecutor(14) as pool:
        for c in ("SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919650_29863", "JOINED", "SRR24919644_5844"):
            R = [x for r in pool.map(_job, [(c, seq[c], i, d, s, U) for i, d, s in P]) for x in r]; n = Counter()
            for a, g in loci(R):
                if c == "SRR24919644_806" and a.prot_id.endswith("|cox1"): continue
                for u in codons(a):
                    if len(u.bases) == 3:
                        n[u.bases] += 1
                        if u.bases in ("TCT", "TCC"): base[c, a.strand, u.start] = (a.prot_id.split("|")[-1], u.bases)
            per[c] = n
            R += [x for r in pool.map(_job, [(c, seq[c], i, d, s, U) for i, d, s in (panel if c in ('JOINED', 'SRR24919644_806') else [])]) for x in r]
            for a, _ in R:
                for u in a.units:
                    k = (c, a.strand, u.start)
                    if k in base and u.kind == "M" and len(u.bases) == 3: sites[k][a.prot_id] = u.ref
    for lab, use in (("with 5844", list(per)), ("without 5844", [c for c in per if "5844" not in c])):
        n = sum((per[c] for c in use), Counter()); y, r = Y(n, "TC"); a = [sum(Y(n, b)[i] for b in ("AC", "CC", "GC")) for i in (0, 1)]
        print(f"{lab}: UCU/UCC {y} of {y+r} serine UCN ({100*y/(y+r):.1f}%), Thr+Pro+Ala {a[0]} of {sum(a)} ({100*a[0]/sum(a):.1f}%), one-sided p {fisher_low(y, r, *a):.2g}, obs/exp {stat(n)['obs/exp']}")
    print("\nresidues at each UCU/UCC codon of relative A (all aligned references)")
    tot = Counter()
    for k, (g, b) in sorted(base.items()):
        v = Counter(sites[k].values()); tot[v.most_common(1)[0][0]] += 1; print(f"  {g:6} {b} {k[0][-6:]} @{k[2]}: {dict(v.most_common())}")
    print("most common residue per site:", dict(tot))
