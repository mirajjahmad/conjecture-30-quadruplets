"""Build the k-mer queries: for each source contig the <= 2500 nt window with most protein-coding sequence
(DIAMOND blastx, code 4, v data/hunt/near). Also a scrambled control. Output: data/hunt/kmer/queries/*.fa, queries.tsv"""
import os, random, subprocess
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")); os.chdir(ROOT)
OUT = "data/hunt/kmer/queries"; MAX = 2500
SRC = [  # name, lineage, file, contig
    ("sp1_cox", "species1", "data/species1_mito_contigs.fa", "ERR13828567_96367"),
    ("sp1_nad", "species1", "data/species1_mito_contigs.fa", "ERR13828567_189559"),
    ("sp2_cox", "species2", "results/ws-c-2026-12-24-species2-extra-contigs.fa", "SRR12108688_190618"),
    ("sp2_main", "species2", "data/SRR12108688_276365.fa", "SRR12108688_276365"),
    ("relA_joined", "relA", "data/q2/relative_a_joined.fa", "relativeA_35477ext+10546+1590"),
    ("relA_806", "relA", "data/q2/relatives.fa", "SRR24919644_806"),
    ("relA_208", "relA", "data/q2/relatives.fa", "SRR24919643_208"),
    ("c1548", "c1548", "data/q2/relatives.fa", "SRR24919644_1548"),
    ("c4646", "c4646", "data/q2/relatives.fa", "SRR24919644_4646"),
    ("c1509", "c1509", "data/q2/relatives.fa", "SRR24919647_1509")]


def fasta(p):
    d, h = {}, None
    for l in open(p):
        if l[0] == ">": h = l[1:].split()[0]; d[h] = []
        else: d[h].append(l.strip().upper())
    return {k: "".join(v) for k, v in d.items()}


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); rows = []; S = {n: fasta(f)[c] for n, _, f, c in SRC}
    with open(f"{OUT}/_all.fa", "w", newline="\n") as f: f.writelines(f">{n}\n{s}\n" for n, s in S.items())
    subprocess.run([os.path.abspath("data/logan/tools/diamond/diamond.exe"), "blastx", "-q", f"{OUT}/_all.fa", "-d", "data/hunt/near", "-o", f"{OUT}/_all.tsv", "--query-gencode", "4", "--masking", "0",
                    "-p", "4", "--quiet", "-k", "0", "-e", "1e-5", "--very-sensitive", "-f", "6", "qseqid", "sseqid", "pident", "qstart", "qend"], check=True)
    H = [l.split("\t") for l in open(f"{OUT}/_all.tsv")]
    for n, lin, f, c in SRC:
        s = S[n]; cod = [0] * len(s); g = {}
        for q, t, p, a, b in H:
            if q == n:
                a, b = sorted((int(a) - 1, int(b))); gene = t.split("|")[2]
                for i in range(a, b): cod[i] = 1
                lo, hi = g.get(gene, (a, b)); g[gene] = (min(a, lo), max(b, hi))
        w = min(MAX, len(s)); cs = [0]
        for x in cod: cs.append(cs[-1] + x)
        i = max(range(len(s) - w + 1), key=lambda i: cs[i + w] - cs[i]); q = s[i:i + w]
        genes = ",".join(sorted(k for k, (a, b) in g.items() if min(b, i + w) - max(a, i) > 60))
        open(f"{OUT}/{n}.fa", "w", newline="\n").write(f">{n}\n{q}\n")
        rows.append([n, lin, c, i + 1, i + w, w, cs[i + w] - cs[i], genes, len({q[j:j + 31] for j in range(w - 30)})])
    s = list(fasta(f"{OUT}/sp2_cox.fa")["sp2_cox"]); random.Random(30).shuffle(s)
    open(f"{OUT}/scramble.fa", "w", newline="\n").write(">scramble\n" + "".join(s) + "\n")
    rows.append(["scramble", "control", "sp2_cox shuffled, seed 30", 1, len(s), len(s), 0, "", len(s) - 30])
    with open("data/hunt/kmer/queries.tsv", "w", newline="\n") as f:
        f.write("query\tlineage\tsource\tstart\tend\tlength\tcoding_nt\tgenes\tkmers31\n"); f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    for r in rows: print(*r, sep="\t")
