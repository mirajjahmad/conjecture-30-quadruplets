"""Does every sampled close triplet user still use UCU/UCC, and as serine? Uses only positions where species 1/2-independent
references are aligned: site is 'serine' if >=50% of the q2_sites panel (genes without paralogs: cox1, cox3, cob, nad1, atp6) has S."""
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
from q2_relative_a import fisher_low, W
Y = lambda n, b: (n[b + "T"] + n[b + "C"], n[b + "A"] + n[b + "G"])
G = ("cox1", "cox3", "cob", "nad1", "atp6")
if __name__ == "__main__":
    seq = {r.id: str(r.seq) for r in SeqIO.parse(W + "/relatives.fa", "fasta")}; seq["JOINED"] = str(next(SeqIO.parse("data/q2/relative_a_joined.fa", "fasta")).seq)
    allp = fasta(W + "/refs.faa"); P = [x for x in allp if x[0].startswith("OUR|sp1") or "MT267870" in x[0] or "MH259702" in x[0]]
    ids = sorted({x[0].split("|")[1] for x in allp if x[0].startswith("REF|") and x[0].split("|")[-1] in ("nad11", "nad9")}); pick = set(ids[::max(1, len(ids) // 40)][:40])
    panel = [x for x in allp if x[0].startswith("REF|") and x[0].split("|")[1] in pick and x[0].split("|")[-1] in G]
    tips = {"relative A": ["JOINED", "SRR24919644_806", "SRR24919643_208", "SRR24919645_16313", "SRR24919650_29863"], "c1548": ["SRR24919644_1548"], "c4646": ["SRR24919644_4646"], "c1509": ["SRR24919647_1509"]}
    U = Params("unbiased"); out = {}
    with ProcessPoolExecutor(8) as pool:
        for t, cs in tips.items():
            n = Counter(); base = {}; sites = defaultdict(dict)
            for c in cs:
                R = [x for r in pool.map(_job, [(c, seq[c], i, d, s, U) for i, d, s in P]) for x in r]
                for a, g in loci(R):
                    if c == "SRR24919644_806" and a.prot_id.endswith("|cox1"): continue
                    for u in codons(a):
                        if len(u.bases) == 3:
                            n[u.bases] += 1
                            if u.bases in ("TCT", "TCC"): base[c, a.strand, u.start] = (a.prot_id.split("|")[-1], u.bases)
                gs = {g for (cc, _, _), (g, _) in base.items() if cc == c} & set(G)
                for r in pool.map(_job, [(c, seq[c], i, d, s, U) for i, d, s in panel if i.split("|")[-1] in gs]):
                    for a, _ in r:
                        for u in a.units:
                            k = (c, a.strand, u.start)
                            if k in base and u.kind == "M" and base[k][0] == a.prot_id.split("|")[-1]: sites[k][a.prot_id] = u.ref
            y, r = Y(n, "TC"); o = [sum(Y(n, b)[i] for b in ("AC", "CC", "GC")) for i in (0, 1)]
            top = [(base[k], Counter(v.values()).most_common(1)[0], len(v)) for k, v in sites.items() if len(v) >= 10]
            ser = sum(x[1][0] == "S" and x[1][1] >= .5 * x[2] for x in top); pro = sum(x[1][0] == "P" and x[1][1] >= .5 * x[2] for x in top)
            out[t] = dict(ucy=y, ucr=r, y_other=o[0], n_other=sum(o), p=fisher_low(y, r, *o), sites_checked=len(top), serine=ser, proline=pro)
            print(t, out[t])
            for x in top:
                if x[1][0] in "SP" and x[1][1] >= .5 * x[2]: print("    ", x)
    json.dump(out, open("results/q2-others-2026-12-28.json", "w", newline="\n"), indent=1)
