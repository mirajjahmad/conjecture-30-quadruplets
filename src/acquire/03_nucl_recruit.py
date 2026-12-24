"""WS-C step 3: nucleotide homology of EVERY contig to a bait FASTA.

usage: python src/acquire/03_nucl_recruit.py BAIT.fa TAG ACC [ACC ...]
Bait round 1 = the species-2 contig. This selects by overall nucleotide similarity and never
looks at codons, so it is not circular with the UCU/UCC claim. No length filter except
MMseqs2's need for a k=11 double seed.
Outputs data/logan/recruit/TAG/ACC.tsv (HSPs, E<=1e-3) and ACC.fa (hit contigs).
"""
import importlib.util, os, shutil, sys
sp = importlib.util.spec_from_file_location("screen", os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_screen.py"))
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
COLS = "query,target,evalue,bits,pident,alnlen,qstart,qend,qlen,tstart,tend,tlen"


def nucl(q, t, out, tmp, e="1e-3"):
    S.mmseqs("easy-search", q, t, out, tmp, "--search-type", "3", "-k", "11", "-s", "7.5",
             "--strand", "2", "-e", e, "--max-seqs", "1000", "--format-output", COLS, "-v", "1")
    shutil.rmtree(tmp, ignore_errors=True)


def main(bait, tag, accs):
    out = f"data/logan/recruit/{tag}"
    os.makedirs(out, exist_ok=True)
    for acc in accs:
        fa, ot = f"{out}/{acc}.chunk.fa", f"{out}/{acc}.chunk.tsv"
        nh = 0
        with open(f"{out}/{acc}.tsv", "w", newline="\n") as T, open(f"{out}/{acc}.fa", "w", newline="\n") as F:
            def flush(buf):
                with open(fa, "w", newline="\n") as f:
                    f.writelines(f">{n}\n{s}\n" for n, s in buf)
                nucl(fa, bait, ot, f"{out}/tmp_{acc}")
                lines = open(ot).readlines()
                T.writelines(lines)
                names = {l.split("\t")[0] for l in lines}
                F.writelines(f">{n}\n{s}\n" for n, s in buf if n in names)
                return len(names)
            buf, size = [], 0
            for n, s in S.records(f"{S.RAW}/{acc}.contigs.fa.zst"):
                buf.append((n, s)); size += len(s)
                if size >= S.CHUNK:
                    nh += flush(buf); buf, size = [], 0
            if buf:
                nh += flush(buf)
        for p in (fa, ot):
            if os.path.exists(p): os.remove(p)
        print(acc, tag, "contigs hit:", nh, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
