"""Open question 2, step 3: per-contig evidence for the Florida Keys relatives.
Graph neighbourhood (link depth), gene spans, UCY use, codons at species-1 quadruplet positions."""
import json, sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
sys.path[:0] = ["src/acquire", "src/checks"]
from loganio import stream
from q2_vacancy import stat
from q2_relatives import ours
from q1_power import pairs, norm
from fsalign.analyse import _job, codons, fasta, loci, PHYT
from fsalign.core import Params
W = "data/q2"

if __name__ == "__main__":
    G = {i: (ka, l, len(s)) for i, ka, l, s in stream("SRR24919644")}
    print("GRAPH (run 644): neighbour(length, depth)")
    for c in (806, 6427, 5844, 35477, 3561, 1548, 4646, 27973):
        ka, l, n = G[c]
        print(c, n, round(ka), "|", [(a, j, G[j][2], round(G[j][0]), "second:", [(k, G[k][2], round(G[k][0])) for _, k, _ in G[j][1] if k != c][:4]) for a, j, b in l])
    P = [x for x in fasta(W + "/refs.faa") if x[0].startswith("OUR|sp1") or "MT267870" in x[0] or "MH259702" in x[0]]
    U, Q = Params("unbiased"), Params("quad")
    # species-1 units with codons, per gene
    ph = fasta(PHYT); S1 = defaultdict(list)
    for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta"):
        if r.id.startswith("ERR13828567_"):
            for a, g in loci([x for i, d, s in ph for x in _job((r.id, str(r.seq), i, d, s, Q))]): S1[norm(g)].append(codons(a))
    reps = json.load(open(W + "/clusters.json"))["reps"]
    seq = {r.id: str(r.seq) for r in SeqIO.parse(W + "/relatives.fa", "fasta")}
    want = list(reps) + ["SRR24919644_6427", "SRR24919643_208", "SRR24919646_1921", "SRR24919645_15949"]
    memb = {m: k for k, v in reps.items() for m in v["members"]}
    aa = lambda us: "".join(u.aa.replace("*", "X") for u in us)
    genes = defaultdict(list)
    with ProcessPoolExecutor(24) as pool:
        for c in want:
            nt = seq[c]; K = loci([x for r in pool.map(_job, [(c, nt, i, d, s, U) for i, d, s in P]) for x in r])
            cnt = Counter(); prol = Counter(); spans = []; ident = [0, 0]
            for a, g in K:
                us = codons(a); g = a.prot_id.split("|")[-1]
                cnt.update(u.bases for u in us if len(u.bases) == 3)
                best = max(S1.get(g, []), key=lambda v: len(v), default=None)
                for v in S1.get(g, []):
                    p = [(i, j) for i, j in pairs(aa(us), aa(v))]
                    m = sum(us[i].aa == v[j].aa for i, j in p)
                    if len(p) < 40 or m / len(p) < .25: continue
                    ident[0] += m; ident[1] += len(p)
                    for i, j in p:
                        if v[j].quad:
                            b = us[i].bases; prol["CCN" if b[:2] == "CC" else "UCY" if b in ("TCT", "TCC") else us[i].aa] += 1
                spans.append(f"{g}:{len(us)}aa"); genes[g].append((c, aa(us)))
            s = stat(cnt)
            print(f"\n{c} len {len(nt)} cluster {memb.get(c, '-')} id_to_sp1 {ident[0] / max(1, ident[1]):.2f}/{ident[1]} | UCY {s['UCY']} exp {s['expUCY']} UCR {s['UCR']} Yshare {s['Yshare']} p {s['p_low']:.2g} | shifts {sum(bool(u.shift) for a, _ in K for u in a.units)} | at sp1 quads {dict(prol)} | {spans}")
    print("\nSAME GENE ON TWO CONTIGS: overlap, protein identity")
    for g, v in genes.items():
        for x in range(len(v)):
            for y in range(x + 1, len(v)):
                p = pairs(v[x][1], v[y][1]); m = sum(v[x][1][i] == v[y][1][j] for i, j in p)
                if len(p) >= 40 and m / len(p) > .3: print(g, v[x][0][-12:], v[y][0][-12:], len(p), round(m / len(p), 2))
