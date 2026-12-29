"""Write the contigs with any gene ahead of the reference genomes (identity >= 45% over >= 60 aa) for one or more scan sources.
usage: python src/hunt/curated/pick.py OUT.fa SOURCE_OR_TSV..."""
import glob, os, sys
B = "data/hunt/curated/scan/"; fs = [f for a in sys.argv[2:] for f in ([a] if a.endswith(".tsv") else sorted(glob.glob(B + a + "/*.tsv")))]; n = 0
with open(sys.argv[1], "w", newline="\n") as o:
    for f in fs:
        w = set()
        for l in open(f):
            c = l.rstrip("\n").split("\t"); sp, fl, rf = float(c[3]), float(c[7]), float(c[11]); k = 3 if sp >= fl else 7
            if max(sp, fl) > rf and float(c[k + 1]) >= 45 and int(c[k + 2]) >= 60 and c[2] not in ("atp9", "nad4L"): w.add(c[0])
        on = False
        for l in open(f[:-4] + ".fa"):
            if l[0] == ">": on = l[1:].split()[0] in w; n += on
            if on: o.write(l)
print(n, "contigs")
