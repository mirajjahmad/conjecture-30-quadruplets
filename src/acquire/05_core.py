"""WS-C step 5: codon-blind and frameshift-blind membership test for the species-1 core.

Input = every contig with a mito-protein HSP at E < 1e-5 in any run (step 2). All-vs-all
nucleotide comparison; a contig is CORE if
  (i)  it is linked at >= 97% identity over >= 150 nt across BOTH PRJEB81273 (Italy, sea-bream
       tank) and PRJNA1348496 (Yellow Sea, Ulva) - its own project counts as one side; and
  (ii) its best match in the species-2 run SRR12108688 is >= 80% and < 97% identical over >= 150 nt.
Outputs data/logan/recruit/core.json, core.fa
"""
import collections, importlib.util, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sp = importlib.util.spec_from_file_location("nr", HERE + "/03_nucl_recruit.py")
NR = importlib.util.module_from_spec(sp); sp.loader.exec_module(NR)

SP1 = ["ERR13828567", "ERR13828555", "SRR35862876", "SRR35862950", "SRR35862961", "SRR22455143"]
PROJ = {"ERR13828567": "PRJEB81273", "ERR13828555": "PRJEB81273", "SRR35862876": "PRJNA1348496",
        "SRR35862950": "PRJNA1348496", "SRR35862961": "PRJNA1348496",
        "SRR22455143": "PRJNA904067", "SRR12108688": "PRJNA642709"}
SP2P = "PRJNA642709"


def fasta(p):
    d, n = {}, None
    for l in open(p):
        if l[0] == ">": n = l[1:].split()[0]; d[n] = ""
        else: d[n] += l.strip()
    return d


if __name__ == "__main__":
    d = "data/logan/recruit/cand"; os.makedirs(d, exist_ok=True)
    seqs = {}
    for a in SP1 + ["SRR12108688"]:
        seqs.update(fasta(f"data/logan/screen/{a}.candidates.fa"))
    with open(d + "/all.fa", "w", newline="\n") as f:
        f.writelines(f">{n}\n{s}\n" for n, s in seqs.items())
    NR.nucl(d + "/all.fa", d + "/all.fa", d + "/all.tsv", d + "/tmp", "1e-10")
    best = collections.defaultdict(dict)
    for l in open(d + "/all.tsv"):
        p = l.split("\t"); pid, al = float(p[4]), int(p[5])
        a, b = (PROJ[x.rsplit("_", 1)[0]] for x in p[:2])
        if al < 150 or a == b: continue
        c = best[p[0]].get(b)
        if c is None or pid * al > c[1] * c[2]: best[p[0]][b] = (p[1], pid, al)
    core, reject = {}, collections.Counter()
    for n, b in best.items():
        own = PROJ[n.rsplit("_", 1)[0]]
        if own == SP2P: continue
        linked = {own} | {k for k, v in b.items() if k != SP2P and v[1] >= 97}
        s2 = b.get(SP2P)
        if s2 and 80 <= s2[1] < 97 and {"PRJEB81273", "PRJNA1348496"} <= linked: core[n] = b
        elif s2 and 80 <= s2[1] < 97 and len(linked) > 1: reject["linked, but not across both required projects"] += 1
    print("core per run:", dict(collections.Counter(n.rsplit("_", 1)[0] for n in core)))
    print("species-2-run contigs that core orthologues fall on:",
          dict(collections.Counter(b[SP2P][0] for b in core.values())))
    print("near misses:", dict(reject))
    json.dump(core, open("data/logan/recruit/core.json", "w"), indent=0)
    with open("data/logan/recruit/core.fa", "w", newline="\n") as f:
        f.writelines(f">{n}\n{seqs[n]}\n" for n in core)
    sp2 = {b[SP2P][0] for b in core.values()}
    with open("data/logan/recruit/sp2_partners.fa", "w", newline="\n") as f:
        f.writelines(f">{n}\n{seqs[n]}\n" for n in sorted(sp2))
