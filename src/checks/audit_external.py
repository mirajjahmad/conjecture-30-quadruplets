"""Independent reference panel. From repo root set PYTHONPATH=src."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json, os
from fsalign.analyse import PHYT, fasta, _job, loci, codons
from fsalign.core import Params

root = Path("results/hunt-2026-12-29")
mode = os.getenv("AUDIT_PANEL", "phyt")
panel = fasta(PHYT)
if mode in ("outside","original"):
    panel = [v for v in fasta("results/audit-panel-2026-12-29.faa")
             if "MT267870" in v[0] or "MH259702" in v[0]
             or (mode=="original" and v[0].startswith("OUR|"))]
    assert len(panel) == (66 if mode == "original" else 34)
elif mode != "phyt":
    raise ValueError(mode)
def inputs():
    for name,path in [("species1","data/species1_mito_contigs.fa"),
                      ("species2","data/SRR12108688_276365.fa"),
                      ("species2","results/ws-c-2026-12-24-species2-extra-contigs.fa"),
                      ("mx",root/"mx.fa"),("relA","data/q2/relative_a_joined.fa")]:
        for i,_,s in fasta(str(path)):
            if name != "species1" or i.startswith("ERR13828567_"):
                yield name,i,s
    for i,_,s in fasta("data/q2/relatives.fa"):
        if i in "SRR24919644_806 SRR24919643_208 SRR24919645_16313 SRR24919644_5844 SRR24919650_29863".split():
            yield "relA",i,s
    seq = {i:s for i,_,s in fasta(str(root/"new_organisms.fa"))}
    for name,keys in json.loads((root/"bins.json").read_text()).items():
        for i in keys:
            yield name,i,seq[i]

def tally(item):
    name,i,s = item
    hits = [h for p,d,r in panel for h in _job((i,s,p,d,r,Params("unbiased")))]
    c = Counter()
    for a,g in loci(hits):
        if name=="E263":
            print(i,g,a.prot_id,len(codons(a)),sum(u.bases[:3] in ("TCT","TCC") for u in codons(a)),flush=True)
        for u in codons(a):
            c["units"] += 1
            if u.bases[:3] in ("TCT","TCC"):
                c[len(u.bases)] += 1
                if len(u.bases)==4 and u.ref=="P":
                    c["pro"] += 1
    return name,c

if __name__=="__main__":
    jobs = sorted(inputs(),key=lambda x:-len(x[2]))
    totals = defaultdict(Counter)
    with ProcessPoolExecutor(10) as pool:
        for org,c in pool.map(tally,jobs):
            totals[org].update(c)
    assert {"species1","species2","mx","relA"} <= totals.keys()
    totals["relatives"] = sum((v for k,v in totals.items() if not k.startswith("species")),Counter())
    print("name units UCY3 UCY4 UCY4_opposite_P")
    for name,c in sorted(totals.items()):
        print(name,c["units"],c[3],c[4],c["pro"])
