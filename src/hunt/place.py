"""Where do hunt leads branch? One tree per lead group, on the lead's own region only.
usage: python src/hunt/place.py NAME LEADS.fa ID[,ID...] GENE[,GENE...]
References: the alignment used for the main tree; added: species 1, species 2, relA, mx (merged
second Florida organism) and the lead ORF pieces. Columns: at least half of the references present."""
import os, re, sys
from Bio.Seq import Seq
from fsalign.analyse import _job, codons, fasta, loci
from fsalign.core import Params
from common import D, REFS, LONG, fa, iq, mafft, wfa
P = [x for x in fasta("data/q2/refs.faa") if x[0].startswith("OUR|") or "MT267870" in x[0] or "MH259702" in x[0]]
O = "data/hunt/place"
def main(name, path, ids, genes):
    os.makedirs(O, exist_ok=True); S = {i: s for i, _, s in fasta(path)}; piece = {}
    for i in ids:
        for al, g in loci([x for a, d, s in P for x in _job((i, S[i], a, d, s, Params("unbiased")))]):
            g = al.prot_id.split("|")[-1]
            if g in genes: piece[i, g] = "".join(str(Seq(u.bases[:3]).translate(table=4)) if len(u.bases) >= 3 else "X" for u in codons(al)).replace("*", "X")
    near = {}
    for h, _, s in fasta("data/hunt/near.faa"):
        c = h.split("|"); k = (c[1], c[2])
        if c[2] in genes and len(s) > len(near.get(k, "")): near[k] = s
    cat = {}; keepn = {n for n, _ in REFS.values()}; long = {n for n, _ in LONG.values()}
    for g in genes:
        fr = {f"{t}": s for (t, gg), s in near.items() if gg == g} | {i: s for (i, gg), s in piece.items() if gg == g}
        f = f"{O}/{name}.{g}.fa"; wfa(f, fr)
        mafft(["--localpair", "--maxiterate", "1000", "--quiet", "--anysymbol", "--addfragments", os.path.abspath(f), os.path.abspath(f"{D}/aln/{g}.ref.aln")], f"{O}/{name}.{g}.aln")
        A = {k: v for k, v in fa(f"{O}/{name}.{g}.aln").items() if k not in long}; rr = [k for k in A if k in keepn]; L = len(A[rr[0]])
        cols = [c for c in range(L) if sum(A[r][c] != "-" for r in rr) * 2 >= len(rr) and any(A[i][c] != "-" for i in ids if i in A)]
        for t in set(A) | set(cat):
            n = len(next(iter(cat.values()))) if cat else 0
            cat[t] = cat.get(t, "-" * n)
        for t in cat: cat[t] += "".join(A[t][c] for c in cols) if t in A else "-" * len(cols)
        print(g, len(cols), "columns")
    cat = {t: s for t, s in cat.items() if sum(c not in "-X" for c in s) >= 40}
    F = ["species1", "species2", "relA", "mx", *ids, "Labyrinthula"]; F = [t for t in F if t in cat]
    print("identity (shared columns)"); 
    for a in F: print(f"  {a:22}", *(f"{100*sum(x==y for x,y in z)/max(1,len(z)):5.1f}/{len(z):<4}" for b in F for z in [[(x, y) for x, y in zip(cat[a], cat[b]) if x not in '-X' and y not in '-X']]))
    wfa(f"{O}/{name}.fa", cat)
    for m, x in (("LG+F+G4", "lg"), ("LG+C20+F+G", "c20")):
        for e in (f"{O}/{name}.{x}.iqtree",):
            if os.path.exists(e): os.remove(e)
        p = iq(["-s", f"{O}/{name}.fa", "-m", m, "-B", "1000", "-alrt", "1000"], f"{O}/{name}.{x}", 7)
        t = open(p + ".treefile").read().strip(); print(x, re.sub(r":[\d.e-]+", "", t))
if __name__ == "__main__": main(sys.argv[1], sys.argv[2], sys.argv[3].split(","), sys.argv[4].split(","))
