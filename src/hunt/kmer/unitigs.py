"""Look deeper in one run: Logan unitigs (keep low-depth sequence that contigs drop). Streams, keeps >= 70 nt, mmseqs nucleotide search v ref.fa.
usage: unitigs.py ACC   Output: identity/ACC.unitigs.m8, ACC.unitigs.fa (matching unitigs only)"""
import io, os, shutil, subprocess, sys, urllib.request
sys.path.insert(0, os.path.dirname(__file__))
from identity import D, MM, ref
import zstandard
a = sys.argv[1]; R = ref(); t = f"{D}/{a}.u.tmp"; n = k = 0
with urllib.request.urlopen(f"https://logan-pub.s3.amazonaws.com/u/{a}/{a}.unitigs.fa.zst", timeout=300) as r, open(t, "wb") as o:
    h, s = None, []
    def put():
        global k
        q = b"".join(s)
        if len(q) >= 70: o.write(h.split(None, 1)[0] + b"\n" + q + b"\n"); k += 1
    for l in io.BufferedReader(zstandard.ZstdDecompressor().stream_reader(r, read_across_frames=True), 1 << 22):
        if l[:1] == b">":
            if h: put()
            h, s = l.rstrip(), []; n += 1
        else: s.append(l.strip())
    put()
print(a, n, "unitigs,", k, ">= 70 nt", flush=True)
subprocess.run([MM, "easy-search", t, R, f"{D}/{a}.unitigs.m8", f"{D}/tmp_u{a}", "--search-type", "3", "--threads", "4", "-v", "1", "-s", "7.5", "-e", "1e-5", "--format-output", "query,target,fident,alnlen,qlen,qstart,qend,tstart,tend,evalue,bits"], check=True)
shutil.rmtree(f"{D}/tmp_u{a}", ignore_errors=True); keep = {l.split("\t")[0] for l in open(f"{D}/{a}.unitigs.m8")}; nm = None
with open(f"{D}/{a}.unitigs.fa", "w", newline="\n") as f:
    for l in open(t):
        if l[0] == ">": nm = l[1:].strip()
        elif nm in keep: f.write(f">{nm}\n{l}")
os.remove(t); print(len(keep), "matching unitigs")
