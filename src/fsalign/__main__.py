"""CLI. From the repo root, with PYTHONPATH=src:
python -m fsalign align --nt contig.fa --prot refs.faa --mode unbiased|quad --out results/ws-a-x.tsv
"""
import argparse
import os
import re
from Bio import SeqIO
from .core import Params, find_alignments

COLS = ["nt_id", "prot_id", "gene", "strand", "nt_start", "nt_end", "prot_start", "prot_end",
        "score", "identity", "n_plus1", "n_minus1", "n_four_base", "n_quad_free", "n_stops",
        "frameshifts", "quads", "query_aln", "ref_aln"]


def gene_of(desc):
    m = re.search(r"\[gene=([^\]]+)\]", desc)
    return m.group(1) if m else ""


def fmt(a, us):
    """contig_start-contig_end:direction:bases:reference residue"""
    return ";".join("{}-{}:{:+d}:{}:{}".format(*a.fwd(u.start, u.start + len(u.bases)),
                                             len(u.bases) - 3, u.bases, u.ref) for u in us)


def row(a, gene):
    s, e = a.fwd(a.start, a.end)
    return [a.nt_id, a.prot_id, gene, a.strand, s, e, a.p_start + 1, a.p_end, a.score,
            f"{a.identity:.4f}", sum(u.shift == 1 for u in a.shifts),
            sum(u.shift == -1 for u in a.shifts), a.n_four_base, len(a.quads), a.n_stops,
            fmt(a, a.shifts), fmt(a, a.quads), a.query_aln, a.ref_aln]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fsalign")
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("align")
    g.add_argument("--nt", required=True)
    g.add_argument("--prot", required=True)
    g.add_argument("--mode", choices=["unbiased", "quad"], default="unbiased")
    g.add_argument("--out", required=True)
    g.add_argument("--table", type=int, default=4)
    g.add_argument("--gap-open", type=int, default=-12)
    g.add_argument("--gap-ext", type=int, default=-1)
    g.add_argument("--stop", type=int, default=-20)
    g.add_argument("--frameshift", type=int, default=-12)
    g.add_argument("--min-score", type=int, default=160)
    g.add_argument("--fs-residue", choices=["first", "any", "neutral"], default="first")
    g.add_argument("--strands", choices=["+-", "+", "-"], default="+-")
    g.add_argument("--force", action="store_true", help="overwrite an existing output")
    a = ap.parse_args(argv)
    if os.path.exists(a.out) and not a.force:
        ap.error(f"{a.out} exists; results are never overwritten without --force")
    p = Params(a.mode, a.table, a.gap_open, a.gap_ext, a.stop, a.frameshift, a.min_score, a.fs_residue)
    with open(a.nt, encoding="utf-8") as f:
        nts = [(r.id, str(r.seq)) for r in SeqIO.parse(f, "fasta")]
    with open(a.prot, encoding="utf-8") as f:
        prots = [(r.id, gene_of(r.description), str(r.seq)) for r in SeqIO.parse(f, "fasta")]
    rows = [(x, g) for nid, nt in nts for pid, g, ps in prots
            for x in find_alignments(nid, nt, pid, ps, p, a.strands)]
    rows.sort(key=lambda t: -t[0].score)
    with open(a.out, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# {p}\n" + "\t".join(COLS) + "\n")
        for x, g in rows:
            f.write("\t".join(map(str, row(x, g))) + "\n")
    print(f"{len(rows)} alignments -> {a.out}")


if __name__ == "__main__":
    main()
