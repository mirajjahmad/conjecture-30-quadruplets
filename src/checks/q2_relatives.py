"""Open question 2, step 1: find close relatives of the two protists among the mito-like contigs.

A contig is a 'relative' candidate if its best protein match (all 17 genes) is species 1/2 rather than
any RefSeq/GenBank mitochondrial protein, by bits. Species 1/2 contigs themselves are removed by
nucleotide identity. Codon use plays no part. Run from the repo root with PYTHONPATH=src.
"""
import glob, gzip, importlib.util, os, pickle, sys
from collections import defaultdict
from io import StringIO
from Bio import SeqIO
from fsalign.analyse import _job, codons, fasta, loci, PHYT
from fsalign.core import Params
sys.path.insert(0, "src/checks")
from q1_power import norm, GENES
sp = importlib.util.spec_from_file_location("screen", "src/acquire/02_screen.py"); S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
W = "data/q2"; os.makedirs(W, exist_ok=True)


def refs():
    """17 genes, one genome per genus, every non-animal genus plus 1 in 200 animal records."""
    p = W + "/refprots.pkl"
    if os.path.exists(p): return pickle.load(open(p, "rb"))
    out, seen, k = {}, set(), 0
    def take(txt):
        r = SeqIO.read(StringIO(txt), "genbank"); d = {}
        for f in r.features:
            q = f.qualifiers
            if f.type == "CDS" and "translation" in q and ("gene" in q):
                g = norm(q["gene"][0])
                if g in GENES and len(q["translation"][0]) > len(d.get(g, "")): d[g] = q["translation"][0]
        return r, d
    def recs(f):
        buf = []
        for l in f:
            buf.append(l)
            if l.startswith("//"): yield "".join(buf); buf = []
    with gzip.open(glob.glob("data/refseq/*.gbff.gz")[0], "rt", encoding="utf-8") as f:
        for txt in recs(f):
            head = txt[:6000]; org = head.split("ORGANISM")[1].split("\n")[0].strip(); gen = org.split()[0]
            if "Metazoa" in head:
                k += 1
                if k % 200: continue
            elif gen in seen: continue
            r, d = take(txt)
            if len(d) >= 5: seen.add(gen); out[r.id] = (org, r.annotations["taxonomy"], d)
    with open(W + "/labyrinthulids.gb", encoding="utf-8") as f:
        for txt in recs(f):
            r, d = take(txt.lstrip())
            if d: out[r.id] = (r.annotations["organism"], r.annotations["taxonomy"], d)
    pickle.dump(out, open(p, "wb")); return out


def ours():
    P, Q, best = fasta(PHYT), Params("quad"), {}
    rd = lambda p: [(r.id, str(r.seq)) for r in SeqIO.parse(p, "fasta")]
    sets = {"sp1": [x for x in rd("data/species1_mito_contigs.fa") if x[0].startswith("ERR13828567_")],
            "sp2": rd("data/SRR12108688_276365.fa") + rd("results/ws-c-2026-12-24-species2-extra-contigs.fa")}
    out = []
    for s, cs in sets.items():
        for cid, nt in cs:
            for a, g in loci([x for i, d, q in P for x in _job((cid, nt, i, d, q, Q))]):
                out.append((s, norm(g), cid, "".join(u.aa.replace("*", "X") for u in codons(a))))
    return out, sets


if __name__ == "__main__":
    R = refs(); O, sets = ours()
    print("reference genomes", len(R), "| our protein pieces", len(O))
    with open(W + "/refs.faa", "w", newline="\n") as f:
        for k, (o, t, d) in R.items():
            for g, s in d.items(): f.write(f">REF|{k}|{g}\n{s}\n")
        for n, (s, g, c, q) in enumerate(O): f.write(f">OUR|{s}.{n}|{g}\n{q}\n")
    with open(W + "/ours.fna", "w", newline="\n") as f:
        for r in SeqIO.parse("data/species1_mito_contigs.fa", "fasta"): f.write(f">{r.id}\n{r.seq}\n")
        for c, s in sets["sp2"]: f.write(f">{c}\n{s}\n")
    seqs = {}
    with open(W + "/cand.fa", "w", newline="\n") as f:
        for p in glob.glob("data/logan/screen/*.candidates.fa"):
            for r in SeqIO.parse(p, "fasta"):
                if len(r) >= 300: seqs[r.id] = str(r.seq); f.write(f">{r.id}\n{r.seq}\n")
    print("candidate contigs >=300 nt", len(seqs))
    T = W + "/tmp"
    S.mmseqs("easy-search", W + "/cand.fa", W + "/ours.fna", W + "/nt.tsv", T, "--search-type", "3", "-e", "1e-10", "--format-output", "query,target,pident,alnlen", "-v", "1")
    own = set()
    for l in open(W + "/nt.tsv"):
        q, t, i, n = l.split("\t")
        if float(i) >= 95 and int(n) >= 100: own.add(q)
    S.mmseqs("easy-search", W + "/cand.fa", W + "/refs.faa", W + "/aa.tsv", T, "--translation-table", "4", "--min-length", "20", "--orf-start-mode", "1", "-s", "7.5", "-e", "1e-5", "--max-seqs", "3000", "--format-output", "query,target,bits,pident,alnlen,evalue", "-v", "1")
    best = defaultdict(dict)
    for l in open(W + "/aa.tsv"):
        q, t, b, i, n, e = l.split("\t"); k = t[:3]
        if float(b) > best[q].get(k, (0,))[0]: best[q][k] = (float(b), t, float(i), int(n))
    rel = [(q, v["OUR"], v.get("REF", (0, "-", 0, 0))) for q, v in best.items() if "OUR" in v and q not in own and v["OUR"][0] > v.get("REF", (0,))[0]]
    rel.sort(key=lambda r: -len(seqs[r[0]]))
    print("own contigs removed", len(own), "| relative candidates", len(rel))
    with open(W + "/relatives.fa", "w", newline="\n") as f:
        for q, a, b in rel: f.write(f">{q}\n{seqs[q]}\n")
    for q, a, b in rel[:45]:
        o = R[b[1].split("|")[1]][0] if b[1] != "-" else "-"
        print(q, len(seqs[q]), "OUR", a[1].split("|")[2], a[0], a[2], a[3], "| REF", b[0], b[2], o)
    c = defaultdict(int)
    for q, _, _ in rel: c[q.split("_")[0]] += 1
    print(dict(c))
