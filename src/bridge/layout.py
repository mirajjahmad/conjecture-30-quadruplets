"""List every read pair near the join: which fragments anchor on unique sequence both sides?
Anchor = 20+ nt outside the 65-nt overlap (positions 1002-1067 of the joined contig). Duplicates (same ends) collapse."""
import pickle, sys
from concurrent.futures import ProcessPoolExecutor
from join import J, O0, O1, scan
from recruit import chunks
if __name__ == "__main__":
    allp = {}
    for run in sys.argv[1:]:
        R = {}
        with ProcessPoolExecutor(16) as ex:
            for m in (1, 2):
                for v in ex.map(scan, chunks(f"data/sra/{run}_{m}.fastq", 96)):
                    for r in v: R[r[0], m] = r[1:]
        print("\n" + run)
        for i in sorted({i for i, _ in R}):
            v = [R.get((i, m)) for m in (1, 2)]; w = [x for x in v if x]
            if not any(x[2] > 930 and x[1] < 1190 for x in w): continue
            lo, hi = min(x[1] for x in w), max(x[2] for x in w)
            L, Rr = lo <= O0 - 20, hi >= O1 + 20
            tag = "BRIDGE" if L and Rr and len(w) == 2 and w[0][0] != w[1][0] and max(x[3] for x in w) <= 3 else ""
            print(f"  {i:9} " + "  ".join(f"{x[0]}{x[1]}-{x[2]} mm{x[3]} (read {len(x[4])})" if x else "unplaced" for x in v), tag)
            if tag: allp[run, i] = (lo, hi)
    print("\nBRIDGE fragments:", allp, "| distinct fragment ends:", len({(k[0], *v) for k, v in allp.items()}))
