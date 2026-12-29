"""Q2 recount after the physical join: relative A with 35477+10546+1590 as one contig. Same method as q2_relative_a.py.
Also lists each UCU/UCC codon in relative A with the residues that species 1-independent references carry there."""
import json, sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
sys.path[:0] = ["src/checks"]
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
from q2_relative_a import show, fisher_low, CORE, W
if __name__ == "__main__":
    seq = {r.id: str(r.seq) for r in SeqIO.parse(W + "/relatives.fa", "fasta")}
    seq["JOINED"] = str(next(SeqIO.parse("data/q2/relative_a_joined.fa", "fasta")).seq)
    P = [x for x in fasta(W + "/refs.faa") if x[0].startswith("OUR|sp1") or "MT267870" in x[0] or "MH259702" in x[0]]
    U = Params("unbiased"); per = {}; names = {}
    use = [c for c in CORE if "35477" not in c] + ["JOINED"]
    with ProcessPoolExecutor(12) as pool:
        for c in use:
            K = loci([x for r in pool.map(_job, [(c, seq[c], i, d, s, U) for i, d, s in P]) for x in r]); n = Counter(); gs = []
            for a, g in K:
                if c == "SRR24919644_806" and a.prot_id.endswith("|cox1"): continue
                cs = [u.bases for u in codons(a) if len(u.bases) == 3]; n.update(cs)
                gs.append((a.prot_id, len(cs), sum(x in ("TCT", "TCC") for x in cs), sum(x in ("TCA", "TCG") for x in cs)))
            per[c] = n; names[c] = gs; print(c, gs)
    S = {"joined contig alone": show("JOINED CONTIG", per["JOINED"]), "other core contigs": show("OTHER CORE CONTIGS", sum((per[c] for c in use[:-1]), Counter())),
         "relative A, joined": show("RELATIVE A WITH JOIN", sum(per.values(), Counter()))}
    json.dump(S, open("results/q2-joined-2026-12-28.json", "w", newline="\n"), indent=1)
