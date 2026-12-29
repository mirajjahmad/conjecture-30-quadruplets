"""Multi-gene placement and codon table for the new organisms (bins of contigs).
Bins were made from sample + non-overlapping genes, NOT from codon use or tree position.
usage: python src/hunt/genomes.py codons|align|trees"""
import json, os, re, sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from Bio import SeqIO
from Bio.Seq import Seq
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
from common import D, GENES, REFS, fa, iq, mafft, wfa
BINS = json.load(open(os.environ.get("BINS", "data/hunt/bins.json")))
OUT = "Labyrinthula Aurantiochytrium Schizochytrium Thraustochytrium Saprolegnia Phytophthora Cafeteria Phaeodactylum Ectocarpus Heterosigma".split()
P = [x for x in fasta("data/q2/refs.faa") if x[0].startswith("OUR|") or "MT267870" in x[0] or "MH259702" in x[0]]
O = os.environ.get("OUT", "data/hunt/place")
def seqof(i): return next(str(r.seq) for r in SeqIO.parse(f"data/hunt/runs/{i.split('_')[0]}.fa", "fasta") if r.id == i)
def one(a):
    b, i = a; nt = seqof(i); o = []
    for al, _ in loci([x for p, d, s in P for x in _job((i, nt, p, d, s, Params("unbiased")))]):
        o.append((b, i, al.prot_id.split("|")[-1], al.strand, al.score, [(u.start, u.bases, u.ref, u.shift) for u in codons(al)]))
    return o
def pieces():
    with ProcessPoolExecutor(7) as ex: return [y for r in ex.map(one, [(b, i) for b, v in BINS.items() for i in v]) for y in r]
if __name__ == "__main__":
    os.makedirs(O, exist_ok=True); cmd = sys.argv[1]; pk = O + "/" + os.path.basename(os.environ.get("BINS", "bins.json")).replace("bins", "pieces")
    if cmd == "codons":
        X = pieces(); json.dump(X, open(pk, "w")); T = defaultdict(Counter)
        for b, i, g, st, sc, us in X:
            n = Counter(u[1] for u in us if len(u[1]) == 3); T[b].update(n); T[b]["aa"] += len(us); T[b]["shift"] += sum(u[3] != 0 for u in us)
            print(f"{b:6}{i:22}{g:6}{len(us):4} aa score {sc:6.0f} shifts {[u[1] for u in us if u[3]]} UCY {n['TCT']+n['TCC']} UCR {n['TCA']+n['TCG']}")
        for b, n in T.items():
            f = lambda x: (n[x + "T"] + n[x + "C"], n[x + "A"] + n[x + "G"])
            print(f"{b:6} {n['aa']} aa, {n['shift']} shifts | UCY/UCR {f('TC')} | other Y/R: GUN {f('GT')} CCN {f('CC')} ACN {f('AC')} GCN {f('GC')} GGN {f('GG')} CUN {f('CT')} CGN {f('CG')} | AGY {n['AGT']+n['AGC']}")
    if cmd == "align":
        X = json.load(open(pk)); near = {}
        for h, _, s in fasta("data/hunt/near.faa"):
            c = h.split("|")
            if c[1] in ("species1", "species2", "relA", "mx"): near.setdefault((c[1], c[2]), []).append(s)
        cat = defaultdict(str); part = []; n = 0; tips = [*OUT, "species1", "species2", "relA", "mx", *BINS]
        for g in GENES:
            fr, own = {}, {}
            for (t, gg), v in near.items():
                if gg == g:
                    for k, s in enumerate(sorted(v, key=len, reverse=True)): fr[f"q{len(fr)}"] = s; own[f"q{len(fr)-1}"] = t
            for b, i, gg, st, sc, us in X:
                if gg == g: fr[f"q{len(fr)}"] = "".join(str(Seq(u[1][:3]).translate(table=4)) if len(u[1]) >= 3 else "X" for u in us).replace("*", "X"); own[f"q{len(fr)-1}"] = b
            f = f"{O}/g.{g}.fa"; wfa(f, fr)
            mafft(["--localpair", "--maxiterate", "1000", "--quiet", "--anysymbol", "--addfragments", os.path.abspath(f), os.path.abspath(f"{D}/aln/{g}.ref.aln")], f"{O}/g.{g}.aln")
            A = fa(f"{O}/g.{g}.aln"); L = len(next(iter(A.values()))); M = {t: A[t] for t in OUT if t in A}; cf = Counter()
            for q, t in own.items():
                r = list(M.get(t, "-" * L))
                for c, a in enumerate(A[q]):
                    if a in "-X": continue
                    if r[c] == "-": r[c] = a
                    elif r[c] != a: cf[t] += 1   # first (longest) piece wins; conflicts reported
                M[t] = "".join(r)
            rr = [t for t in OUT if t in A]
            cols = [c for c in range(L) if sum(A[r][c] != "-" for r in rr) * 2 >= len(rr)]
            for t in tips: cat[t] += "".join(M[t][c] for c in cols) if t in M else "-" * len(cols)
            part.append((g, n + 1, n + len(cols))); n += len(cols); print(g, len(cols), "columns; tips", [t for t in tips[10:] if t in M], "conflicts", dict(cf))
        wfa(O + "/all.fa", cat)
        open(O + "/all.nex", "w").write("#nexus\nbegin sets;\n" + "".join(f"  charset {g} = {a}-{b};\n" for g, a, b in part) + "end;\n")
        T = tips[10:]; print("identity % / columns"); print(" " * 9, *(f"{t:>10}" for t in T))
        for a in ["Labyrinthula", *T]: print(f"{a[:9]:9}", *(f"{100*sum(x==y for x,y in z)/max(1,len(z)):5.1f}/{len(z):<4}" for b in T for z in [[(x, y) for x, y in zip(cat[a], cat[b]) if x not in '-X' and y not in '-X']]))
    if cmd == "trees":
        # sets: all tips / without the very long branch mx / also without E263 (few genes); two models each; AU on each set
        A = fa(O + "/all.fa"); S = {"all": [], "nomx": ["mx"], "core": ["mx", "E263"]}; R = ["-B", "1000", "-alrt", "1000"]
        for n, d in S.items(): wfa(f"{O}/{n}.fa", {k: v for k, v in A.items() if k not in d})
        for n in ("nomx", "core", "all"):
            for x, m in (("lgp", ["-p", O + "/all.nex", "-m", "MFP", "-mset", "LG,mtZOA,cpREV"]), ("c20", ["-m", "LG+C20+F+G"])):
                iq(["-s", f"{O}/{n}.fa", *m, *R], f"{O}/{n}.{x}", 8)
                print(n, x, re.sub(r":[\d.e-]+", "", open(f"{O}/{n}.{x}.treefile").read().strip()), flush=True)
