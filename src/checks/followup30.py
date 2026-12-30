"""PYTHONPATH=src. Run from root. Each scoring condition uses a fresh interpreter."""
import sys
from collections import Counter, defaultdict
from audit_external import inputs
from fsalign.analyse import fasta, PHYT, _job, codons, loci
from fsalign.core import Params, genetic_code
from q1_power import PA, pairs, clean, norm, proteins
from concurrent.futures import ProcessPoolExecutor
mode = sys.argv[1]
if mode=="mask":
    genetic_code(4)["TAG"]="X"
panel = fasta(PHYT) if mode=="q1" else [x for x in fasta("results/audit-panel-2026-12-29.faa") if x[0].startswith("REF|")]
def work(job):
    name,i,s=job
    refs = fasta(PHYT) if name=="E263" else panel
    p=Params("quad" if mode=="q1" else "unbiased")
    return [(name,i,norm(g) if g else a.prot_id.split("|")[-1],codons(a),a.score,a.strand) for a,g in loci([h for pid,d,r in refs for h in _job((i,s,pid,d,r,p))])]
def q1(rows):
    outs=[d for o,_,d in proteins().values() if "Reclinomonas" in o or "Marchantia" in o]
    seq=lambda u:clean("".join(x.aa for x in u))
    C=Counter()
    for n,c,g,u,_,_ in rows:
        if n!="species1":continue
        a=seq(u)
        choices=[seq(v) for m,_,h,v,_,_ in rows if m=="species2" and h==g]
        if not choices:continue
        b=max(choices,key=lambda z:PA.score(a,z))
        for i,j in pairs(a,b):
            if a[i]!="P":continue
            k="quad" if u[i].quad else "CCN"
            def label(s):
                residues=[o[g][l] for o in outs if g in o for t,l in pairs(s,o[g]) if t==i]
                return "P" if "P" in residues else "other" if residues else "gap"
            old,new=label(a),label(a[:i]+"X"+a[i+1:])
            C[k,old,new,b[j]=="P"]+=1
            print(g,c,i,k,old,new,b[j])
    print(C)
if __name__=="__main__":
    names=("species1","species2") if mode=="q1" else ("N","Q","E263","PLA","ELK")
    with ProcessPoolExecutor(8) as pool:
        rows=sum(pool.map(work,[j for j in inputs() if j[0] in names]),[])
    if mode=="q1":q1(rows)
    else:
        for name in names:
            C=Counter()
            for n,i,g,u,score,strand in rows:
                if n!=name:continue
                r=Counter(x.ref for x in u if x.bases=="TAG")
                z=Counter(units=len(u),shifts=sum(bool(x.shift) for x in u),TAA=sum(x.bases=="TAA" for x in u),TAG=sum(r.values()),Y=sum(x.bases in ("TCT","TCC") for x in u),R=sum(x.bases in ("TCA","TCG") for x in u))
                C.update(z);C.update(r)
                print(n,i,g,strand,u[0].start,u[-1].start,score,dict(z),dict(r))
            print("TOTAL",name,dict(C))
