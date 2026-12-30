"""Summarize the followup30 outputs and optional local third-organism screen."""
from collections import Counter,defaultdict
from math import comb
from pathlib import Path
import re,ast
from Bio import SeqIO,Align
from fsalign.analyse import fisher
def lines(k):
    return Path(f"results/followup-{k}-2026-12-29.txt").read_text().splitlines()
genes=defaultdict(Counter)
for line in lines("q1")[:-1]:
    g,c,i,k,old,new,partner=line.split()
    genes[g][k,new]+=1
dist=[1.]
for g,v in genes.items():
    q=v["quad","P"]+v["quad","other"]
    n=sum(v.values()); d=v["quad","other"]+v["CCN","other"]
    probs=[comb(q,x)*comb(n-q,d-x)/comb(n,d) for x in range(d+1)]
    nxt=[0.]*(len(dist)+d)
    for i,a in enumerate(dist):
        for j,b in enumerate(probs):nxt[i+j]+=a*b
    dist=nxt
assert abs(sum(dist)-1)<1e-8
print("masked Fisher",fisher(6,87,6,14),"within-gene exact lower tail",sum(dist[:7]))
for m in ("stop","mask"):
    for n in ("N","Q","PLA","ELK"):
        rows=[(s.split()[2],ast.literal_eval(s[s.index("{"):s.index("}")+1])) for s in lines(m) if s.startswith(n+" ")]
        print(m,n,"genes with TAG",len({g for g,v in rows if v["TAG"]}),"of",len(set(g for g,v in rows)), "hits",len(rows))
seq=SeqIO.to_dict(SeqIO.parse("results/hunt-2026-12-29/new_organisms.fa","fasta"))
a,b=[str(seq[x].seq) for x in ("SRR26321231_8767","SRR26321228_4189")]
al=Align.PairwiseAligner(mode="local",match_score=2,mismatch_score=-3,open_gap_score=-6,extend_gap_score=-1).align(a,b)[0]
print("E263 overlap",al.coordinates[:,[0,-1]],al.counts().identities)
for s in (a[35:2233],a[2435:3956]):
    print("GC",len(s),(s.count("G")+s.count("C"))/len(s))
for include in (False,True):
    t=Counter()
    for s in lines("stop"):
        if not s.startswith("E263 ") or "SRR26321228_4189" in s or ("atp1" in s and not include):continue
        t.update(ast.literal_eval(s[s.index("{"):s.index("}")+1]))
    print("E263 include atp1",include,t)
path=Path("results/followup-biofilm-2026-12-29.txt")
if path.is_file():
    for threshold in (.80,.85,.88,.90,.92):
        hits=set(); sites=defaultdict(list)
        for line in path.read_text().splitlines():
            m=re.search(r"identity ([0-9.]+) over (\d+)",line)
            if m:
                ok=float(m[1])>=threshold and int(m[2])>=60
                name=line.split()[0]
                if ok:hits.add(name)
            elif ok and " QUAD " in line:
                key=(line.split()[0],*line.split("|")[0].split()[-3:])
                sites[key].append(len(line.split("third")[-1].split()[1]))
        print(threshold,"reads",len(hits),"fragments",len({h.split("/")[0] for h in hits}),"contexts",len(sites),"all four",sum(set(v)=={4} for v in sites.values()),"genes",sorted({k[0] for k in sites}))
